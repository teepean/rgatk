//! A pass 2 output record (a BAM record block) made ready for noodles' CRAM writer, so that the
//! CRAM holds what htsjdk's CRAM writer (GATK's) would store for the same `SAMRecord`.
//!
//! Implements the "rgatk action" column of the encoding table in
//! docs/superpowers/results/2026-12-markdup-cram.md ("CRAM decode/encode facts"); rows whose
//! action is "None" (MD/NM, lowercase and IUPAC bases, mate attachment, container layout) and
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
///   narrowest type, sorted by name;
/// - a placed record whose CIGAR consumes read bases but has no SEQ (`*`), that keeps a long
///   CIGAR in a `CG` tag, or that runs past the end of its reference sequence, is refused
///   (`Unsupported`: GATK writes it, rgatk's CRAM writer cannot reproduce it, noodles' writer
///   would panic on the last; BAM output can); one whose CIGAR and SEQ lengths differ is an error
///   (`Cram`), where noodles would panic.
pub fn prepare(block: &mut Vec<u8>, header: &sam::Header) -> Result<(), MarkDupError> {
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
    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/ReadTag.java:164-166
    // (`getValueAsByteArray` writes arrays signed) and :175-233 (integers in the narrowest type,
    // as `Attributes::write`; `H` is already a `byte[]`, `B:c`), then the tag order of
    // htsjdk/src/main/java/htsjdk/samtools/cram/build/CompressionHeaderFactory.java:175-179, :207.
    // noodles stores tags in the order and with the types given (io/writer/record/convert.rs:345-371).
    attrs.make_arrays_signed();
    attrs.write_in_name_order(block);
    Ok(())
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
        prepare(&mut b, &header()).map(|()| b)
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
