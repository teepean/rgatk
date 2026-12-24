//! A decoded CRAM record as the BAM record htsjdk (GATK's reader) makes of it.
//!
//! Implements the "rgatk action" column of the decoding table in
//! docs/superpowers/results/2026-12-markdup-cram.md ("CRAM decode/encode facts"); rows whose
//! action is "None" (read names, attached mates' TLEN, missing SEQ, multi-ref slices, CRAM 3.1)
//! need no code here.
use noodles::sam::alignment::Record as _;
use noodles::{bam, cram, sam};

use crate::error::MarkDupError;
use crate::tags::{Attributes, TagValue};

const POSITION_OFFSET: usize = 4;
const MAPQ_OFFSET: usize = 9;
const FLAG_OFFSET: usize = 14;
const MATE_REFERENCE_OFFSET: usize = 20;
const MATE_POSITION_OFFSET: usize = 24;

const PAIRED: u16 = 0x1;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const MATE_REVERSE: u16 = 0x20;

/// Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:58
/// (`MISSING_QUALITY_SCORE`, -1 as a byte).
const MISSING_QUALITY_SCORE: u8 = 0xff;
/// Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:59
/// (`DEFAULT_QUALITY_SCORE = '?' - '!'`).
const DEFAULT_QUALITY_SCORE: u8 = b'?' - b'!';

/// BAM-encodes `record` into `dst` (one record block without `block_size`), as htsjdk's
/// `SAMRecord` for it would be encoded:
///
/// - noodles' BAM encoder writes the fields; its 4-bit base encoding maps every base as htsjdk's
///   `SequenceUtil.toBamReadBasesInPlace` does (upper-case, anything outside `=ABCDGHKMNRSTVWY`
///   → `N`; htsjdk/src/main/java/htsjdk/samtools/util/SequenceUtil.java:62-76, :220-224, called
///   at htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMRecordReadFeatures.java:412,
///   :494), and the reference bases come upper-cased from `reference::Reference`;
/// - unmapped or unplaced: MAPQ 0;
/// - not paired: no mate reference or position, 0x8 and 0x20 cleared (TLEN kept);
/// - qualities stored with some 0xFF entries: those become 30 (all 0xFF stays "missing");
/// - tags: one `RG` (the read-group series value wins over a stored `RG`), arrays signed, then
///   htsjdk's order and integer types (`tags::Attributes`, as for BAM input);
/// - mapped: `MD` and `NM` computed from the reference when the CRAM stores none (htsjdk 5).
///
/// `bin` is left as noodles computes it: pass 2 rewrites it for every record.
pub fn encode_as_htsjdk_bam(
    header: &sam::Header,
    record: &cram::Record<'_>,
    dst: &mut Vec<u8>,
) -> Result<(), MarkDupError> {
    dst.clear();
    let mut writer = bam::io::Writer::from(std::mem::take(dst));
    let written = rgatk_common::cram_record::write_as_bam(&mut writer, header, record);
    *dst = writer.into_inner();
    written.map_err(|e| {
        let name = record
            .name()
            .map(|n| String::from_utf8_lossy(n).into_owned())
            .unwrap_or_else(|| "*".to_string());
        MarkDupError::Cram(format!("record {name}: {e}"))
    })?;
    dst.drain(..4); // block_size
    apply_htsjdk_decoding(dst, || record.md_and_nm())
}

fn read_name(block: &[u8]) -> String {
    let l = usize::from(block[8]);
    String::from_utf8_lossy(&block[32..32 + l.saturating_sub(1)]).into_owned()
}

/// The decode-side fixes on a BAM-encoded block (see `encode_as_htsjdk_bam`). `md_and_nm` gives
/// the record's `MD` and `NM` values, where they can be computed.
fn apply_htsjdk_decoding(
    block: &mut Vec<u8>,
    md_and_nm: impl FnOnce() -> Option<(String, usize)>,
) -> Result<(), MarkDupError> {
    let data_start = crate::input::data_offset(block)
        .ok_or_else(|| MarkDupError::Cram("malformed BAM encoding of a CRAM record".into()))?;
    let i32_at = |b: &[u8], p: usize| i32::from_le_bytes(b[p..p + 4].try_into().unwrap());
    let mut flags = u16::from_le_bytes([block[FLAG_OFFSET], block[FLAG_OFFSET + 1]]);

    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:303-306
    // (no reference: no alignment start, MAPQ 0 = NO_MAPPING_QUALITY) and
    // htsjdk/src/main/java/htsjdk/samtools/cram/encoding/reader/CramRecordReader.java:225
    // (CRAM stores no MAPQ for an unmapped read; `mappingQuality` stays 0). noodles has no MAPQ
    // (255) there.
    let unplaced = i32_at(block, 0) == -1;
    if unplaced {
        block[POSITION_OFFSET..POSITION_OFFSET + 4].copy_from_slice(&(-1i32).to_le_bytes());
    }
    if flags & UNMAPPED != 0 || unplaced {
        block[MAPQ_OFFSET] = 0;
    }

    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:319-331:
    // a read that is not paired gets no mate reference and position (TLEN is set from the stored
    // value either way); the mate flags 0x8 and 0x20 are set only in the paired branch, and
    // `copyFlags` (htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:799-810)
    // copies neither, so they are cleared. noodles keeps the stored mate fields and ORs 0x8/0x20
    // in from the CRAM mate flags.
    if flags & PAIRED == 0 {
        block[MATE_REFERENCE_OFFSET..MATE_REFERENCE_OFFSET + 4]
            .copy_from_slice(&(-1i32).to_le_bytes());
        block[MATE_POSITION_OFFSET..MATE_POSITION_OFFSET + 4]
            .copy_from_slice(&(-1i32).to_le_bytes());
        flags &= !(MATE_UNMAPPED | MATE_REVERSE);
        block[FLAG_OFFSET..FLAG_OFFSET + 2].copy_from_slice(&flags.to_le_bytes());
    }

    // Port of htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:418-430
    // (`resolveQualityScores`, scores stored as an array): missing (0xFF) entries become 30; all
    // missing is SAMRecord.NULL_QUALS, which BAM writes as all 0xFF.
    // noodles keeps the 0xFF entries (and gives no QUAL, i.e. all 0xFF, when all are 0xFF).
    let l_seq = u32::from_le_bytes(block[16..20].try_into().unwrap()) as usize;
    let quals = &mut block[data_start - l_seq..data_start];
    if quals.iter().any(|&q| q != MISSING_QUALITY_SCORE) {
        for q in quals.iter_mut().filter(|q| **q == MISSING_QUALITY_SCORE) {
            *q = DEFAULT_QUALITY_SCORE;
        }
    }

    // Tags. Port of
    // htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:335-344:
    // the stored tags are set with `setAttribute`, keeping htsjdk's tag-code order
    // (htsjdk/src/main/java/htsjdk/samtools/SAMBinaryTagAndValue.java:206-230), then `RG` from
    // the read-group id replaces a stored `RG`; noodles yields the stored tags and then the
    // read-group `RG`, so the last value wins (`Attributes::parse`). A stored array arrives as a
    // Java array without its unsigned flag
    // (htsjdk/src/main/java/htsjdk/samtools/cram/structure/ReadTag.java:404-449, `readArray`), so
    // GATK writes it signed (htsjdk/src/main/java/htsjdk/samtools/BinaryTagCodec.java:186-261);
    // `H` is a `byte[]` (`B:c`) and integers take the narrowest type, as `Attributes` does for
    // BAM input.
    let tags = block.split_off(data_start);
    let computed;
    let mut attrs = Attributes::parse(&tags)
        .map_err(|e| MarkDupError::Cram(format!("record {}: {e}", read_name(block))))?;
    // Port of htsjdk 5.0.0
    // htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMCompressionRecord.java:541-603
    // (`restoreBasesAndTags`, called for mapped reads only, Slice.java:584-600): htslib's `cF` tag
    // says which of the two tags the read had none of (1: `MD`, 2: `NM`) and is dropped; a tag that
    // is neither stored nor ruled out is computed.
    if flags & UNMAPPED == 0 {
        let absent = match attrs.remove(*b"cF") {
            Some(TagValue::Int(v)) => v,
            _ => 0,
        };
        let need_md = absent & 1 == 0 && attrs.get(*b"MD").is_none();
        let need_nm = absent & 2 == 0 && attrs.get(*b"NM").is_none();
        if need_md || need_nm {
            computed = md_and_nm();
            if let Some((md, nm)) = &computed {
                if need_md {
                    attrs.insert(*b"MD", TagValue::Str(md.as_bytes()));
                }
                if need_nm {
                    attrs.insert(*b"NM", TagValue::Int(*nm as i64));
                }
            }
        }
    }
    attrs.make_arrays_signed();
    attrs.write(block);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A record block: unpaired, mapped unless `flags` says otherwise, 2 bases.
    fn block(flags: u16, quals: [u8; 2], tags: &[u8]) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes()); // refID
        b.extend_from_slice(&9i32.to_le_bytes()); // pos
        b.push(2); // l_read_name
        b.push(255); // mapq
        b.extend_from_slice(&0u16.to_le_bytes()); // bin
        b.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        b.extend_from_slice(&flags.to_le_bytes());
        b.extend_from_slice(&2u32.to_le_bytes()); // l_seq
        b.extend_from_slice(&1i32.to_le_bytes()); // next refID
        b.extend_from_slice(&499i32.to_le_bytes()); // next pos
        b.extend_from_slice(&77i32.to_le_bytes()); // tlen
        b.extend_from_slice(b"r\0");
        b.extend_from_slice(&(2u32 << 4).to_le_bytes()); // 2M
        b.push(0x12); // AC
        b.extend_from_slice(&quals);
        b.extend_from_slice(tags);
        b
    }

    fn decoded(mut b: Vec<u8>) -> Vec<u8> {
        apply_htsjdk_decoding(&mut b, || None).unwrap();
        b
    }

    /// The tags of a decoded block whose computed values are `MD:Z:2`, `NM:i:0`.
    fn decoded_tags(flags: u16, tags: &[u8]) -> Vec<u8> {
        let mut b = block(flags, [30, 30], tags);
        apply_htsjdk_decoding(&mut b, || Some(("2".to_string(), 0))).unwrap();
        b.split_off(32 + 2 + 4 + 1 + 2)
    }

    #[test]
    fn md_and_nm_are_added_when_not_stored() {
        // Tag codes (little-endian i16): MD 0x444d < NM 0x4d4e.
        assert_eq!(decoded_tags(0, b""), b"MDZ2\0NMc\0");
        assert_eq!(decoded_tags(0, b"NMC\x05"), b"MDZ2\0NMc\x05");
        assert_eq!(decoded_tags(0, b"MDZ1A0\0"), b"MDZ1A0\0NMc\0");
        assert_eq!(decoded_tags(UNMAPPED, b""), b"");
    }

    #[test]
    fn htslibs_cf_tag_rules_md_and_nm_out() {
        assert_eq!(decoded_tags(0, b"cFC\x01"), b"NMc\0");
        assert_eq!(decoded_tags(0, b"cFC\x02"), b"MDZ2\0");
        assert_eq!(decoded_tags(0, b"cFC\x03"), b"");
        assert_eq!(decoded_tags(UNMAPPED, b"cFC\x03"), b"cFc\x03");
    }

    #[test]
    fn unpaired_reads_lose_mate_fields_and_mate_flags() {
        let b = decoded(block(0x40 | 0x20 | 0x8 | 0x2, [30, 30], b""));
        assert_eq!(u16::from_le_bytes([b[14], b[15]]), 0x40 | 0x2);
        assert_eq!(&b[20..24], &(-1i32).to_le_bytes());
        assert_eq!(&b[24..28], &(-1i32).to_le_bytes());
        assert_eq!(&b[28..32], &77i32.to_le_bytes());
        // Paired: kept.
        let b = decoded(block(0x1 | 0x8 | 0x20, [30, 30], b""));
        assert_eq!(u16::from_le_bytes([b[14], b[15]]), 0x1 | 0x8 | 0x20);
        assert_eq!(&b[20..24], &1i32.to_le_bytes());
    }

    #[test]
    fn unmapped_reads_get_mapq_zero() {
        assert_eq!(decoded(block(0x4, [30, 30], b""))[9], 0);
        assert_eq!(decoded(block(0, [30, 30], b""))[9], 255);
    }

    #[test]
    fn missing_qualities_become_30_unless_all_missing() {
        let at = 32 + 2 + 4 + 1;
        assert_eq!(&decoded(block(0, [0xff, 7], b""))[at..at + 2], &[30, 7]);
        assert_eq!(
            &decoded(block(0, [0xff, 0xff], b""))[at..at + 2],
            &[0xff, 0xff]
        );
    }

    #[test]
    fn tags_one_rg_signed_arrays_htsjdk_order() {
        let tags = b"RGZstored\0XBBC\x02\0\0\0\x01\xffXJC\x64RGZseries\0";
        let b = decoded(block(0, [30, 30], tags));
        let at = 32 + 2 + 4 + 1 + 2;
        // Tag codes (little-endian i16): XB 0x4258 < RG 0x4752 < XJ 0x4a58.
        assert_eq!(&b[at..], b"XBBc\x02\0\0\0\x01\xffRGZseries\0XJc\x64");
    }
}
