//! A pass 2 output record (a BAM record block) made ready for noodles' CRAM writer, so that the
//! CRAM holds what htsjdk's CRAM writer (GATK's) would store for the same `SAMRecord`.
//!
//! Implements the "rgatk action" column of the encoding table in
//! docs/superpowers/results/2026-12-markdup-cram.md ("CRAM decode/encode facts"); rows whose
//! action is "None" (lowercase and IUPAC bases, mate attachment, container layout) and
//! the header row (noodles' added `@SQ M5`: an accepted, documented difference) need no code
//! here.
use std::io;

use bstr::BStr;
use noodles::core::Position;
use noodles::sam::alignment::record::{
    Cigar, CigarRef, Data, DataRef, Flags, MappingQuality, QualityScores, QualityScoresRef,
    Sequence, SequenceRef,
};
use noodles::{bam, sam};

use crate::error::MarkDupError;
use crate::tags::{Attributes, TagValue};

const REFERENCE_OFFSET: usize = 0;
const POSITION_OFFSET: usize = 4;
const FLAG_OFFSET: usize = 14;
const MATE_REFERENCE_OFFSET: usize = 20;
const MATE_POSITION_OFFSET: usize = 24;

const PAIRED: u16 = 0x1;
const PROPER_PAIR: u16 = 0x2;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const MATE_REVERSE: u16 = 0x20;
const FIRST_OF_PAIR: u16 = 0x40;
const SECOND_OF_PAIR: u16 = 0x80;

/// BAM CIGAR operation codes (SAM spec 4.2): `S`, `N`.
const OP_S: u32 = 4;
const OP_N: u32 = 3;

/// Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:58
/// (`MISSING_QUALITY_SCORE`, -1 as a byte).
const MISSING_QUALITY_SCORE: u8 = 0xff;

/// Rewrites `block` (one BAM record without `block_size`, as pass 2 writes it) into the record
/// htsjdk's CRAM writer would store, for noodles' writer to encode with `header` (the output
/// header):
///
/// - not paired: 0x2, 0x8, 0x20, 0x40 and 0x80 cleared, no mate reference or position (TLEN
///   kept);
/// - missing QUAL (first byte 0xFF): 0xFF for every base, which both readers decode as `*`;
/// - tags: an `RG` naming no read group of `header` removed, arrays signed, integers in the
///   narrowest type, sorted by name; for a mapped record, `MD` and `NM` equal to what readers
///   compute from the reference removed (`contig`: the bases of the record's reference sequence);
/// - a placed record whose CIGAR consumes read bases but has no SEQ (`*`), that keeps a long
///   CIGAR in a `CG` tag, or that runs past the end of its reference sequence, is refused
///   (`Unsupported`: GATK writes it, rgatk's CRAM writer cannot reproduce it, noodles' writer
///   would panic on the last; BAM output can); one whose CIGAR and SEQ lengths differ is an error
///   (`Cram`), where noodles would panic.
pub fn prepare(
    block: &mut Vec<u8>,
    header: &sam::Header,
    contig: Option<&[u8]>,
) -> Result<(), MarkDupError> {
    let data_start = crate::input::data_offset(block)
        .ok_or_else(|| MarkDupError::Cram("malformed BAM record for CRAM output".to_string()))?;
    let i32_at = |b: &[u8], p: usize| i32::from_le_bytes(b[p..p + 4].try_into().unwrap());
    let mut flags = u16::from_le_bytes([block[FLAG_OFFSET], block[FLAG_OFFSET + 1]]);

    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:135-139
    // (`setProperPair`, `setFirstSegment` and `setLastSegment` only for paired reads) and
    // :170-178 (mate flags, mate reference and mate position only for paired reads; otherwise
    // mate reference -1 and mate position 0). noodles stores FLAG and the mate fields as given.
    if flags & PAIRED == 0 {
        flags &= !(PROPER_PAIR | MATE_UNMAPPED | MATE_REVERSE | FIRST_OF_PAIR | SECOND_OF_PAIR);
        block[FLAG_OFFSET..FLAG_OFFSET + 2].copy_from_slice(&flags.to_le_bytes());
        block[MATE_REFERENCE_OFFSET..MATE_REFERENCE_OFFSET + 4]
            .copy_from_slice(&(-1i32).to_le_bytes());
        block[MATE_POSITION_OFFSET..MATE_POSITION_OFFSET + 4]
            .copy_from_slice(&(-1i32).to_le_bytes());
    }

    let l_read_name = usize::from(block[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([block[12], block[13]]));
    let l_seq = u32::from_le_bytes(block[16..20].try_into().unwrap()) as usize;
    let cigar_at = 32 + l_read_name;
    let ops: Vec<u32> = block[cigar_at..cigar_at + 4 * n_cigar_op]
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| u32::from_le_bytes(*c))
        .collect();

    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:184-196:
    // without qualities, htsjdk stores an all-missing array when the read has features and none
    // otherwise; both readers give `*` either way. noodles needs one score per base (it indexes
    // them while building features, io/writer/record/convert.rs:149, :246, :296), so a missing
    // QUAL is handed over as 0xFF for every base, BAM's own encoding of it (`CramRecord`).
    let qual_at = data_start - l_seq;
    if block.get(qual_at) == Some(&MISSING_QUALITY_SCORE) {
        block[qual_at..data_start].fill(MISSING_QUALITY_SCORE);
    }

    let tags = block.split_off(data_start);
    let mut attrs = Attributes::parse(&tags)
        .map_err(|e| MarkDupError::Cram(format!("record {}: {e}", read_name(block))))?;

    // noodles builds the read features of every placed record (reference and position set,
    // io/writer/record/convert.rs:56-79) against the reference bases.
    let reference = i32_at(block, REFERENCE_OFFSET);
    let position = i32_at(block, POSITION_OFFSET);
    if let (Ok(reference), Ok(position)) = (usize::try_from(reference), u64::try_from(position)) {
        check_placed(block, header, &attrs, &ops, reference, position)?;
    }

    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:198-210
    // with htsjdk/src/main/java/htsjdk/samtools/SAMRecord.java:871-878: the read group is looked
    // up in the header, an unknown one becomes NO_READGROUP_ID, and `RG` is never a stored tag,
    // so an `RG` naming no header read group is lost. noodles would refuse the record
    // (io/writer/record/convert.rs:117-122).
    if let Some(TagValue::Str(rg)) = attrs.get(*b"RG") {
        if !header.read_groups().contains_key(*rg) {
            attrs.remove(*b"RG");
        }
    }
    if flags & UNMAPPED == 0 {
        strip_md_and_nm(block, &mut attrs, &ops, l_seq, contig);
    }
    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/ReadTag.java:164-166
    // (`getValueAsByteArray` writes arrays signed) and :175-233 (integers in the narrowest type,
    // as `Attributes::write`; `H` is already a `byte[]`, `B:c`), then the tag order of
    // htsjdk/src/main/java/htsjdk/samtools/cram/build/CompressionHeaderFactory.java:175-179, :207.
    // noodles stores tags in the order and with the types given (io/writer/record/convert.rs:345-371).
    attrs.make_arrays_signed();
    attrs.write_in_name_order(block);
    Ok(())
}

/// Port of htsjdk 5.0.0
/// htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:203-239: a mapped
/// record's `NM` and `MD` are not stored when readers compute the same values (htslib and htsjdk 5
/// both do); other values are stored as they are. Without a CIGAR or bases nothing is compared and
/// both are dropped.
///
/// Different from htsjdk: both are stored for a read with an insertion after its last aligned
/// base. htsjdk's reader leaves such an insertion out of `NM` when the read ends its slice
/// (`noodles_cram::Record::md_and_nm`), so GATK's own files lose the value.
fn strip_md_and_nm(
    block: &[u8],
    attrs: &mut Attributes,
    ops: &[u32],
    l_seq: usize,
    contig: Option<&[u8]>,
) {
    if attrs.get(*b"MD").is_none() && attrs.get(*b"NM").is_none() {
        return;
    }
    let (mut strip_md, mut strip_nm) = (true, true);
    if let (Some(contig), false, false) = (contig, ops.is_empty(), l_seq == 0) {
        let ends_with_insertion = ops
            .iter()
            .rev()
            .take_while(|&op| !matches!(op & 0xf, 0 | 2 | 3 | 7 | 8))
            .any(|op| op & 0xf == 1);
        if ends_with_insertion {
            return;
        }
        let position = i32::from_le_bytes(
            block[POSITION_OFFSET..POSITION_OFFSET + 4]
                .try_into()
                .unwrap(),
        );
        let sequence = &block[block.len() - l_seq - l_seq.div_ceil(2)..block.len() - l_seq];
        let (md, nm) = calculate_md_and_nm(ops, sequence, contig, position.max(0) as usize);
        if let Some(value) = attrs.get(*b"NM") {
            strip_nm = *value == TagValue::Int(nm);
        }
        if let Some(value) = attrs.get(*b"MD") {
            strip_md = *value == TagValue::Str(md.as_bytes());
        }
    }
    if strip_nm {
        attrs.remove(*b"NM");
    }
    if strip_md {
        attrs.remove(*b"MD");
    }
}

/// Port of htsjdk 5.0.0 htsjdk/src/main/java/htsjdk/samtools/util/SequenceUtil.java:1013-1077
/// (`calculateMdAndNm`): `MD` and `NM` of a read from its CIGAR, its bases (`sequence`, in BAM's
/// 4-bit encoding) and its contig, from the 0-based `position` on.
fn calculate_md_and_nm(
    ops: &[u32],
    sequence: &[u8],
    contig: &[u8],
    position: usize,
) -> (String, i64) {
    let (mut md, mut nm, mut run) = (String::new(), 0i64, 0usize);
    let (mut read, mut reference) = (0usize, position);
    for op in ops {
        let len = (op >> 4) as usize;
        match op & 0xf {
            0 | 7 | 8 => {
                for i in 0..len {
                    let Some(&base) = contig.get(reference + i) else {
                        break;
                    };
                    let at = read + i;
                    let code = (sequence[at / 2] >> if at % 2 == 0 { 4 } else { 0 }) & 0xf;
                    if code == base_code(base) {
                        run += 1;
                    } else {
                        md.push_str(&run.to_string());
                        md.push(char::from(base));
                        run = 0;
                        nm += 1;
                    }
                }
                if reference + len > contig.len() {
                    break;
                }
                read += len;
                reference += len;
            }
            2 => {
                md.push_str(&run.to_string());
                md.push('^');
                run = 0;
                let end = (reference + len).min(contig.len());
                md.extend(
                    contig[reference.min(end)..end]
                        .iter()
                        .map(|&b| char::from(b)),
                );
                if reference + len > contig.len() {
                    break;
                }
                reference += len;
                nm += len as i64;
            }
            1 => {
                read += len;
                nm += len as i64;
            }
            4 => read += len,
            3 => reference += len,
            _ => {}
        }
    }
    md.push_str(&run.to_string());
    (md, nm)
}

/// BAM's 4-bit code of a reference base (`=ACMGRSVTWYHKDBN`), which is also the set of bases it
/// stands for (`SequenceUtil.bases`); 0 for anything else.
fn base_code(base: u8) -> u8 {
    b"=ACMGRSVTWYHKDBN"
        .iter()
        .position(|&b| b == base.to_ascii_uppercase())
        .map_or(if base == b'.' { 15 } else { 0 }, |code| code as u8)
}

/// The checks of a placed record (see `prepare`).
fn check_placed(
    block: &[u8],
    header: &sam::Header,
    attrs: &Attributes,
    ops: &[u32],
    reference: usize,
    position: u64,
) -> Result<(), MarkDupError> {
    let l_seq = u32::from_le_bytes(block[16..20].try_into().unwrap()) as usize;
    let name = || read_name(block);
    // htsjdk replaces a `kS mN` CIGAR by the `CG` tag's and drops the tag
    // (htsjdk/src/main/java/htsjdk/samtools/BAMRecord.java:270-287, :309-353), so its CRAM
    // holds the long CIGAR; a BAM record block cannot carry it to noodles.
    let long_cigar = ops.len() == 2
        && ops[0] & 0xf == OP_S
        && (ops[0] >> 4) as usize == l_seq
        && ops[1] & 0xf == OP_N
        && attrs.get(*b"CG").is_some();
    if long_cigar {
        return Err(MarkDupError::Unsupported(format!(
            "read {}: CRAM output of a read with more than 65535 CIGAR operations (a CG tag) is \
             not supported; write BAM output instead",
            name()
        )));
    }
    let (mut read_len, mut ref_len) = (0u64, 0u64);
    for op in ops {
        let len = u64::from(op >> 4);
        match op & 0xf {
            0 | 7 | 8 => {
                read_len += len;
                ref_len += len;
            }
            1 | 4 => read_len += len,
            2 | 3 => ref_len += len,
            _ => {}
        }
    }
    if read_len > 0 && l_seq == 0 {
        // htsjdk writes read length 0 with an `N` substitution per CIGAR base
        // (htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMRecordReadFeatures.java:74-79);
        // noodles has no public API for that encoding and panics on the empty sequence
        // (io/writer/record/convert.rs:181-199).
        return Err(MarkDupError::Unsupported(format!(
            "read {}: CRAM output of a mapped read without bases (SEQ *) is not supported; \
             write BAM output instead",
            name()
        )));
    }
    if read_len > 0 && read_len != l_seq as u64 {
        return Err(MarkDupError::Cram(format!(
            "read {}: its CIGAR covers {read_len} bases but SEQ has {l_seq}",
            name()
        )));
    }
    let (contig, sq) = header
        .reference_sequences()
        .get_index(reference)
        .ok_or_else(|| {
            MarkDupError::Cram(format!(
                "read {}: reference sequence #{reference} is not in the header",
                name()
            ))
        })?;
    let length = sq.length().get() as u64;
    let end = position + ref_len.max(1);
    if end > length {
        return Err(MarkDupError::Unsupported(format!(
            "read {}: it ends at {end}, past the end of {} (length {length}); CRAM output of such \
             a read is not supported; write BAM output instead",
            name(),
            String::from_utf8_lossy(contig)
        )));
    }
    Ok(())
}

/// A prepared block as noodles' CRAM writer reads it: `bam::RecordRef` in every field but QUAL.
/// noodles' BAM record reports all-0xFF qualities as none
/// (noodles-bam record_ref.rs:186-204), and its CRAM writer then flags a stored quality array
/// but writes nothing, which no reader can decode (io/writer/record/convert.rs:40-50); here the
/// 0xFF bytes are handed over as they are.
pub struct CramRecord<'a> {
    record: bam::RecordRef<'a>,
    quality_scores: &'a [u8],
}

impl<'a> CramRecord<'a> {
    /// The record over `block` (prepared by `prepare`); None if its fixed fields do not fit.
    pub fn new(block: &'a [u8]) -> Option<Self> {
        let data_start = crate::input::data_offset(block)?;
        let l_seq = u32::from_le_bytes(block[16..20].try_into().ok()?) as usize;
        Some(CramRecord {
            record: bam::RecordRef::new(block)?,
            quality_scores: &block[data_start - l_seq..data_start],
        })
    }

    pub fn as_bam(&self) -> &bam::RecordRef<'a> {
        &self.record
    }
}

/// Quality scores as raw bytes.
struct RawQualityScores<'a>(&'a [u8]);

impl QualityScores for RawQualityScores<'_> {
    fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    fn len(&self) -> usize {
        self.0.len()
    }

    fn iter(&self) -> Box<dyn Iterator<Item = io::Result<u8>> + '_> {
        Box::new(self.0.iter().copied().map(Ok))
    }
}

impl sam::alignment::Record for CramRecord<'_> {
    fn name(&self) -> Option<&BStr> {
        sam::alignment::Record::name(&self.record)
    }

    fn flags(&self) -> io::Result<Flags> {
        sam::alignment::Record::flags(&self.record)
    }

    fn reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        header: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        sam::alignment::Record::reference_sequence_id(&self.record, header)
    }

    fn alignment_start(&self) -> Option<io::Result<Position>> {
        sam::alignment::Record::alignment_start(&self.record)
    }

    fn mapping_quality(&self) -> Option<io::Result<MappingQuality>> {
        sam::alignment::Record::mapping_quality(&self.record)
    }

    fn cigar(&self) -> Box<dyn Cigar + '_> {
        sam::alignment::Record::cigar(&self.record)
    }

    fn mate_reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        header: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        sam::alignment::Record::mate_reference_sequence_id(&self.record, header)
    }

    fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        sam::alignment::Record::mate_alignment_start(&self.record)
    }

    fn template_length(&self) -> io::Result<i32> {
        sam::alignment::Record::template_length(&self.record)
    }

    fn sequence(&self) -> Box<dyn Sequence + '_> {
        sam::alignment::Record::sequence(&self.record)
    }

    fn quality_scores(&self) -> Box<dyn QualityScores + '_> {
        Box::new(RawQualityScores(self.quality_scores))
    }

    fn data(&self) -> Box<dyn Data<'_> + '_> {
        sam::alignment::Record::data(&self.record)
    }

    fn cigar_ref(&self) -> CigarRef<'_> {
        self.record.cigar_ref()
    }

    fn sequence_ref(&self) -> SequenceRef<'_> {
        self.record.sequence_ref()
    }

    fn quality_scores_ref(&self) -> QualityScoresRef<'_> {
        QualityScoresRef::Raw(self.quality_scores)
    }

    fn data_ref(&self) -> DataRef<'_> {
        self.record.data_ref()
    }
}

/// A record block's read name (without the NUL).
fn read_name(block: &[u8]) -> String {
    let l = usize::from(block[8]);
    String::from_utf8_lossy(&block[32..32 + l.saturating_sub(1)]).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn header() -> sam::Header {
        let text = "@SQ\tSN:chr1\tLN:100\n@RG\tID:rg1\n";
        sam::io::Reader::new(text.as_bytes()).read_header().unwrap()
    }

    /// A record block at chr1:10 with `cigar` ops and `l_seq` bases.
    fn block(flags: u16, cigar: &[u32], l_seq: usize, quals: &[u8], tags: &[u8]) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes()); // refID
        b.extend_from_slice(&9i32.to_le_bytes()); // pos
        b.push(2); // l_read_name
        b.push(60); // mapq
        b.extend_from_slice(&0u16.to_le_bytes()); // bin
        b.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        b.extend_from_slice(&flags.to_le_bytes());
        b.extend_from_slice(&(l_seq as u32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes()); // next refID
        b.extend_from_slice(&49i32.to_le_bytes()); // next pos
        b.extend_from_slice(&77i32.to_le_bytes()); // tlen
        b.extend_from_slice(b"r\0");
        for op in cigar {
            b.extend_from_slice(&op.to_le_bytes());
        }
        b.extend(std::iter::repeat_n(0x11, l_seq.div_ceil(2)));
        assert_eq!(quals.len(), l_seq);
        b.extend_from_slice(quals);
        b.extend_from_slice(tags);
        b
    }

    fn prepared(mut b: Vec<u8>) -> Result<Vec<u8>, MarkDupError> {
        prepare(&mut b, &header(), Some(&[b'C'; 100])).map(|()| b)
    }

    /// The tags left of `tags` after preparing a read at chr1:10 on a contig of `reference` from
    /// there on; its bases are all `A` (`block`).
    fn stored(flags: u16, cigar: &[u32], l_seq: usize, reference: &[u8], tags: &[u8]) -> Vec<u8> {
        let mut contig = vec![b'C'; 9];
        contig.extend_from_slice(reference);
        contig.resize(100, b'C');
        let mut b = block(flags, cigar, l_seq, &vec![30; l_seq], tags);
        prepare(&mut b, &header(), Some(&contig)).unwrap();
        b.split_off(crate::input::data_offset(&b).unwrap())
    }

    #[test]
    fn md_and_nm_that_readers_compute_are_not_stored() {
        // 2M1D2M1I1M: AA, deleted G, AT, inserted A, A.
        let cigar = [2 << 4, 1 << 4 | 2, 2 << 4, 1 << 4 | 1, 1 << 4];
        let reference = b"AAGATA";
        assert_eq!(
            stored(0, &cigar, 6, reference, b"MDZ2^G1T1\0NMC\x03XAc\x01"),
            b"XAc\x01"
        );
        // A value readers would not compute is stored, whatever the other one is.
        assert_eq!(
            stored(0, &cigar, 6, reference, b"MDZ2^G1T1\0NMC\x02"),
            b"NMc\x02"
        );
        assert_eq!(
            stored(0, &cigar, 6, reference, b"MDZ2^G2T0\0NMC\x03"),
            b"MDZ2^G2T0\0"
        );
        // An unmapped read's are stored as they are.
        assert_eq!(
            stored(0x4, &[], 6, reference, b"MDZ6\0NMC\0"),
            b"MDZ6\0NMc\0"
        );
    }

    #[test]
    fn md_and_nm_of_a_read_ending_with_an_insertion_are_stored() {
        let tags = b"MDZ2\0NMc\x01";
        let insertion_then_clip = [2 << 4, 1 << 4 | 1, 1 << 4 | 4];
        assert_eq!(stored(0, &insertion_then_clip, 4, b"AAAA", tags), tags);
        // One before the last aligned base is computed by every reader.
        let insertion_inside = [1 << 4, 1 << 4 | 1, 1 << 4];
        assert_eq!(stored(0, &insertion_inside, 3, b"AAAA", tags), b"");
    }

    #[test]
    fn md_and_nm_calculation() {
        let bases = [0x18, 0x4f]; // A T G N
        let contig = b"ATGNRA";
        let of = |ops: &[u32], at| calculate_md_and_nm(ops, &bases, contig, at);
        // N against N is a match; an ambiguity code matches only itself.
        assert_eq!(of(&[4 << 4], 0), ("4".to_string(), 0));
        assert_eq!(of(&[4 << 4], 1), ("0T0G0N0R0".to_string(), 4));
        // Past the contig's end nothing is compared.
        assert_eq!(of(&[4 << 4], 5), ("1".to_string(), 0));
        // 1S1M2N2M: clip and skip count nowhere.
        assert_eq!(
            of(&[1 << 4 | 4, 1 << 4, 2 << 4 | 3, 2 << 4], 1),
            ("1R0A0".to_string(), 2)
        );
    }

    const M2: u32 = 2 << 4;

    #[test]
    fn unpaired_reads_lose_pair_flags_and_mate_fields() {
        let b = prepared(block(
            0x2 | 0x8 | 0x20 | 0x40 | 0x80 | 0x10,
            &[M2],
            2,
            &[30, 30],
            b"",
        ))
        .unwrap();
        assert_eq!(u16::from_le_bytes([b[14], b[15]]), 0x10);
        assert_eq!(&b[20..24], &(-1i32).to_le_bytes());
        assert_eq!(&b[24..28], &(-1i32).to_le_bytes());
        assert_eq!(&b[28..32], &77i32.to_le_bytes());
        // Paired: kept.
        let flags = 0x1 | 0x8 | 0x40;
        let b = prepared(block(flags, &[M2], 2, &[30, 30], b"")).unwrap();
        assert_eq!(u16::from_le_bytes([b[14], b[15]]), flags);
        assert_eq!(&b[24..28], &49i32.to_le_bytes());
    }

    #[test]
    fn missing_qualities_are_all_0xff() {
        let at = 32 + 2 + 4 + 1;
        let b = prepared(block(0, &[M2], 2, &[0xff, 7], b"")).unwrap();
        assert_eq!(&b[at..at + 2], &[0xff, 0xff]);
        let b = prepared(block(0, &[M2], 2, &[7, 0xff], b"")).unwrap();
        assert_eq!(&b[at..at + 2], &[7, 0xff]);
    }

    #[test]
    fn tags_rg_dropped_unless_in_header_signed_arrays_name_order() {
        let at = 32 + 2 + 4 + 1 + 2;
        let tags = b"XBBC\x02\0\0\0\x01\xffRGZmissing\0MDZ2\0NMC\x00";
        let b = prepared(block(0, &[M2], 2, &[30, 30], tags)).unwrap();
        // Name order: MD < NM < XB (tag-code order would be MD, XB, NM).
        assert_eq!(&b[at..], b"MDZ2\0NMc\x00XBBc\x02\0\0\0\x01\xff");
        let b = prepared(block(0, &[M2], 2, &[30, 30], b"RGZrg1\0")).unwrap();
        assert_eq!(&b[at..], b"RGZrg1\0");
    }

    #[test]
    fn mapped_seq_star_refused_naming_the_read() {
        let e = prepared(block(0x100, &[M2], 0, &[], b"")).unwrap_err();
        assert!(matches!(e, MarkDupError::Unsupported(_)), "{e:?}");
        assert!(e.to_string().contains("read r:") && e.to_string().contains("BAM output"));
        // Unmapped (no CIGAR) without bases: fine.
        prepared(block(0x4, &[], 0, &[], b"")).unwrap();
    }

    #[test]
    fn long_cigar_refused() {
        let ops = [(2 << 4) | OP_S, (5 << 4) | OP_N];
        let cg = b"CGBI\x01\0\0\0\x20\0\0\0";
        let e = prepared(block(0, &ops, 2, &[30, 30], cg)).unwrap_err();
        assert!(e.to_string().contains("CIGAR operations"), "{e}");
    }

    #[test]
    fn inconsistent_or_overhanging_records_are_errors() {
        let e = prepared(block(0, &[3 << 4], 2, &[30, 30], b"")).unwrap_err();
        assert!(e.to_string().contains("covers 3 bases"), "{e}");
        // 9 + 2 = 11 <= 100 is fine; 9 + 92 = 101 is past the end.
        let e = prepared(block(0, &[M2, (90 << 4) | 2], 2, &[30, 30], b"")).unwrap_err();
        assert!(e.to_string().contains("past the end of chr1"), "{e}");
        assert!(e.to_string().contains("BAM output"), "{e}");
    }
}
