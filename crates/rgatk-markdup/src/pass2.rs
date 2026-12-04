//! Pass 2: copy the input to the output, marking duplicates, editing `DT` and `PG`, and dropping
//! removed duplicates.
use std::borrow::Cow;
use std::collections::HashMap;
use std::fs::File;
use std::io::{self, Read, Write};
use std::path::Path;

use noodles::bam;
use noodles::sam;
use noodles::sam::alignment::record::Flags;
use noodles::sam::header::record::value::map::header::tag as hd_key;
use noodles::sam::header::record::value::map::program::tag as pg_key;
use noodles::sam::header::record::value::map::{self, Program};
use noodles::sam::header::record::value::Map;

use crate::args::{RecordEdits, TaggingPolicy};
use crate::cancel::CancelFlag;
use crate::error::MarkDupError;
use crate::library::LibraryIdGenerator;
use crate::pg::chain_pg_ids;
use crate::record::{self, BamRecord, HeaderInfo, RecordScratch};
use crate::run_date::ReadGroupRunDates;
use crate::tags::{Attributes, TagValue};

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:234 (`NO_SUCH_INDEX`).
const NO_SUCH_INDEX: i64 = i64::MAX;

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:123
/// (`DUPLICATE_TYPE_TAG`).
const DUPLICATE_TYPE_TAG: [u8; 2] = *b"DT";
/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:127
/// (`DUPLICATE_TYPE_LIBRARY`, `DuplicateType.LIBRARY.code()`).
const DUPLICATE_TYPE_LIBRARY: &[u8] = b"LB";

/// Fields of the `@PG` records this run adds.
#[derive(Debug, Clone)]
pub struct ProgramInfo<'a> {
    /// `ID` (`PROGRAM_RECORD_ID`, made unique); None: no `@PG` is added and records' `PG` tags
    /// are left as they are.
    pub record_id: Option<&'a str>,
    /// `PN`.
    pub name: &'a str,
    /// `VN`.
    pub version: &'a str,
    /// `CL`.
    pub command_line: &'a str,
}

/// What pass 2 changes in the output header.
#[derive(Debug, Clone)]
pub struct HeaderChanges<'a> {
    /// `@RG DT` values as htsjdk writes them back.
    pub run_dates: &'a ReadGroupRunDates,
    /// `PG` values seen in pass 1 (one new `@PG` each).
    pub pg_ids_seen: &'a [Option<String>],
    pub program: &'a ProgramInfo<'a>,
    /// `@CO` lines appended after the input's (`COMMENT`).
    pub comments: &'a [String],
    /// Replaces the header's `@HD SO` (an assumed sort order).
    pub sort_order: Option<&'a str>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct Pass2Summary {
    pub records_written: u64,
    pub duplicates: u64,
    /// Duplicates skipped by `REMOVE_DUPLICATES` (counted in `duplicates`, not written).
    pub records_removed: u64,
}

/// Previous `PG` value -> new `PG` value (bytes as stored in BAM).
struct ChainedPgIds {
    for_absent: Option<Vec<u8>>,
    by_value: HashMap<Vec<u8>, Vec<u8>>,
}

impl ChainedPgIds {
    fn get(&self, pg: Option<&[u8]>) -> Option<&[u8]> {
        match pg {
            None => self.for_absent.as_deref(),
            Some(v) => self.by_value.get(v).map(Vec::as_slice),
        }
    }
}

/// htsjdk keeps BAM strings as ISO-8859-1 Java strings (see `record::latin1`); invert it.
fn latin1_bytes(s: &str) -> Vec<u8> {
    s.chars().map(|c| c as u32 as u8).collect()
}

/// Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:132
/// (`getChainedPgIds`): appends one `@PG` per `PG` value seen in pass 1 to `header` and returns
/// the record-level mapping.
fn add_chained_program_records(
    header: &mut sam::Header,
    pg_ids_seen: &[Option<String>],
    program: &ProgramInfo,
    record_id: &str,
) -> Result<ChainedPgIds, MarkDupError> {
    let existing: Vec<String> = header
        .programs()
        .as_ref()
        .keys()
        .map(|id| record::latin1(id.as_ref()))
        .collect();
    // A tab or newline would end the header field / line.
    let command_line: String = program
        .command_line
        .chars()
        .map(|c| {
            if c == '\t' || c == '\n' || c == '\r' {
                ' '
            } else {
                c
            }
        })
        .collect();
    let mut chained = ChainedPgIds {
        for_absent: None,
        by_value: HashMap::new(),
    };
    for new_pg in chain_pg_ids(&existing, pg_ids_seen, record_id) {
        let mut builder = Map::<Program>::builder()
            .insert(pg_key::NAME, latin1_bytes(program.name))
            .insert(pg_key::VERSION, program.version)
            .insert(pg_key::COMMAND_LINE, command_line.as_str());
        if let Some(prev) = &new_pg.previous {
            builder = builder.insert(pg_key::PREVIOUS_PROGRAM_ID, latin1_bytes(prev));
        }
        let map = builder
            .build()
            .map_err(|e| MarkDupError::Bam(format!("building @PG record: {e}")))?;
        let id = latin1_bytes(&new_pg.id);
        header
            .programs_mut()
            .as_mut()
            .insert(id.clone().into(), map);
        match new_pg.previous {
            None => chained.for_absent = Some(id),
            Some(prev) => {
                chained.by_value.insert(latin1_bytes(&prev), id);
            }
        }
    }
    Ok(chained)
}

/// htsjdk's `SAMFileHeader.CURRENT_VERSION`, the `VN` of an `@HD` it creates
/// (htsjdk/src/main/java/htsjdk/samtools/SAMFileHeader.java:108).
const HTSJDK_HEADER_VERSION: (u32, u32) = (1, 6);

/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMFileHeader.java:257 (`setSortOrder`): sets
/// `@HD SO`; a header without `@HD` gets one with htsjdk's current version.
fn set_sort_order(header: &mut sam::Header, sort_order: &str) {
    let (major, minor) = HTSJDK_HEADER_VERSION;
    header
        .header_mut()
        .get_or_insert_with(|| Map::<map::Header>::new(map::header::Version::new(major, minor)))
        .other_fields_mut()
        .insert(hd_key::SORT_ORDER, latin1_bytes(sort_order).into());
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMFileHeader.java:335 (`addComment`): the
/// `@CO<TAB>` prefix is added unless the comment already has it.
fn add_comment(header: &mut sam::Header, comment: &str) {
    let text = comment.strip_prefix("@CO\t").unwrap_or(comment);
    header.comments_mut().push(latin1_bytes(text).into());
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:256 (`doWork`, the
/// output loop from line 338) for coordinate-sorted input in flow mode (no barcodes,
/// `TAG_DUPLICATE_SET_MEMBERS=false`, no optical duplicates, so `REMOVE_SEQUENCING_DUPLICATES`
/// and `TAGGING_POLICY=OpticalOnly` change nothing).
///
/// Reads `input` again and writes it to `output` (a BAM): the header with `header_changes`
/// applied (sort order, `@RG DT`, comments, and the chained `@PG` records unless
/// `program.record_id` is None), and every record, in Java's order, with:
/// - metrics: `add_read` for its library, `add_duplicate` when flagged;
/// - 0x400 set for record indexes in `duplicate_indexes` (ascending) and cleared otherwise;
/// - `DT` removed (`edits.clear_dt`), then `DT:Z:LB` on duplicates (`TaggingPolicy::All`);
/// - duplicates skipped (`edits.remove_duplicates`), after the metrics and the record index;
/// - with a `program.record_id` and `edits.add_pg_tag_to_reads`: `PG` set to the chained id of
///   its current value, or removed when there is no mapping; otherwise `PG` is kept.
///
/// Records are copied as raw BAM blocks: only FLAG and the auxiliary data change, every other
/// byte (including `bin` and a `CG` tag) is kept as read.
///
/// Unlike Java, placed records must be in non-decreasing (reference, position) order and none
/// may follow an unplaced one (`NotCoordinateSorted`).
pub fn write_marked<I>(
    input: &Path,
    output: &Path,
    duplicate_indexes: I,
    libraries: &mut LibraryIdGenerator,
    header_changes: &HeaderChanges,
    edits: &RecordEdits,
    cancel: &CancelFlag,
) -> Result<Pass2Summary, MarkDupError>
where
    I: IntoIterator<Item = Result<i64, MarkDupError>>,
{
    let file = File::open(input).map_err(|source| MarkDupError::PathIo {
        action: "cannot open input",
        path: input.to_path_buf(),
        source,
    })?;
    let mut reader = crate::bam_io::reader(file);
    let header = reader.read_header()?;
    let info = HeaderInfo::new(&header);
    let reference_lengths: Vec<usize> = header
        .reference_sequences()
        .values()
        .map(|r| r.length().get())
        .collect();

    // MarkDuplicates.doWork (line 287): the header with an assumed sort order, then the
    // comments (:305), then the chained @PG records (:308).
    let mut out_header = header.clone();
    if let Some(so) = header_changes.sort_order {
        set_sort_order(&mut out_header, so);
    }
    header_changes.run_dates.apply(&mut out_header);
    for comment in header_changes.comments {
        add_comment(&mut out_header, comment);
    }
    let chained = match header_changes.program.record_id {
        Some(id) => Some(add_chained_program_records(
            &mut out_header,
            header_changes.pg_ids_seen,
            header_changes.program,
            id,
        )?),
        None => None,
    };

    let out_file = File::create(output).map_err(|source| MarkDupError::PathIo {
        action: "cannot create output",
        path: output.to_path_buf(),
        source,
    })?;
    let mut writer = crate::bam_io::writer(out_file);
    writer.write_header(&out_header)?;

    let mut duplicate_indexes = duplicate_indexes.into_iter();
    let mut next_index = || -> Result<i64, MarkDupError> {
        duplicate_indexes
            .next()
            .transpose()
            .map(|v| v.unwrap_or(NO_SUCH_INDEX))
    };

    let mut order = CoordinateOrder::default();
    let mut scratch = RecordScratch::new();
    let mut block: Vec<u8> = Vec::new();
    let mut out_block: Vec<u8> = Vec::new();
    let mut summary = Pass2Summary::default();
    let mut record_in_file_index: i64 = 0;
    let mut next_duplicate_index = next_index()?;

    while read_block(reader.get_mut(), &mut block)? {
        cancel.check_every(record_in_file_index as u64)?;
        let data_start = data_offset(&block).ok_or_else(|| {
            MarkDupError::Bam(format!("malformed BAM record #{record_in_file_index}"))
        })?;
        let rec = bam::RecordRef::new(&block).expect("data_offset checked the length");
        order.check(&rec, &info)?;

        let flags = rec.flags();
        let unmapped = flags.is_unmapped();
        let secondary_or_supplementary = flags.is_secondary() || flags.is_supplementary();
        let paired = flags.is_segmented();
        let mate_unmapped = flags.is_mate_unmapped();

        // AbstractMarkDuplicatesCommandLineProgram.addReadToLibraryMetrics (line 207).
        let library = libraries.library_name(record::rg_tag(&rec)?);
        let known_fragment = scratch.is_single_end_read_known_fragment(&rec)?;
        let metrics = libraries.metrics_for(&library);
        metrics.add_read(
            unmapped,
            secondary_or_supplementary,
            paired,
            mate_unmapped,
            known_fragment,
        );

        // nextIndexIfNeeded (MarkDuplicates.java:935), coordinate order.
        if record_in_file_index > next_duplicate_index {
            next_duplicate_index = next_index()?;
        }
        let is_duplicate = record_in_file_index == next_duplicate_index;
        let mut new_flags = flags;
        if is_duplicate {
            new_flags.insert(Flags::DUPLICATE);
            metrics.add_duplicate(
                unmapped,
                secondary_or_supplementary,
                paired,
                mate_unmapped,
                known_fragment,
            );
            summary.duplicates += 1;
        } else {
            new_flags.remove(Flags::DUPLICATE);
        }

        let tag_error = |e: String| {
            MarkDupError::Bam(format!(
                "record {}: {e}",
                String::from_utf8_lossy(record::read_name(&rec))
            ))
        };
        // htsjdk decodes the attributes (BAMRecord.decodeAttributes, resolving a long CIGAR from
        // CG), CLEAR_DT removes DT, TAGGING_POLICY sets it, setAttribute(PG, ..) sets or removes
        // PG, and BAMRecordCodec.encode puts a long CIGAR back into CG and re-encodes every tag.
        let mut attrs = Attributes::parse(&block[data_start..]).map_err(tag_error)?;
        // Port of MarkDuplicates.java:365-367.
        if edits.clear_dt {
            attrs.remove(DUPLICATE_TYPE_TAG);
        }
        // Port of MarkDuplicates.java:369-375. isOpticalDuplicate is always false in flow mode
        // (no optical duplicate indexes without pairs, MarkDuplicates.java:905), so only `All`
        // tags, and only with LB.
        if edits.tagging_policy == TaggingPolicy::All && is_duplicate {
            attrs.insert(DUPLICATE_TYPE_TAG, TagValue::Str(DUPLICATE_TYPE_LIBRARY));
        }

        // Port of MarkDuplicates.java:415-419: the index moves on before a removed duplicate is
        // skipped (its metrics are already counted).
        record_in_file_index += 1;
        if edits.remove_duplicates && is_duplicate {
            summary.records_removed += 1;
            continue;
        }

        // Port of MarkDuplicates.java:423-425: with PROGRAM_RECORD_ID not null and
        // ADD_PG_TAG_TO_READS, rec.setAttribute("PG", chainedPgIds.get(rec.getStringAttribute("PG"))).
        let new_pg = match &chained {
            Some(c) if edits.add_pg_tag_to_reads => Some(c.get(record::pg_tag_bytes(&rec)?)),
            _ => None,
        };
        let long_cigar = take_long_cigar(&block, &mut attrs).map_err(tag_error)?;
        match new_pg {
            Some(Some(v)) => attrs.insert(*b"PG", TagValue::Str(v)),
            Some(None) => {
                attrs.remove(*b"PG");
            }
            None => {}
        }
        if let Some((count, payload)) = long_cigar {
            // BinaryCigarCodec.encode gives an int[]: written as a signed array (B:i).
            attrs.insert(
                *b"CG",
                TagValue::Array {
                    width: 4,
                    float: false,
                    unsigned: false,
                    count,
                    payload,
                },
            );
        }
        out_block.clear();
        out_block.extend_from_slice(&block[..data_start]);
        out_block[FLAG_OFFSET..FLAG_OFFSET + 2].copy_from_slice(&new_flags.bits().to_le_bytes());
        normalize_sequence_and_qualities(&mut out_block);
        let bin = indexing_bin(&out_block, &reference_lengths).map_err(tag_error)?;
        out_block[BIN_OFFSET..BIN_OFFSET + 2].copy_from_slice(&bin.to_le_bytes());
        attrs.write(&mut out_block);

        let block_size = u32::try_from(out_block.len())
            .map_err(|_| MarkDupError::Bam("record too large for BAM".to_string()))?;
        let w = writer.get_mut();
        w.write_all(&block_size.to_le_bytes())?;
        w.write_all(&out_block)?;
        summary.records_written += 1;
    }
    crate::bam_io::finish(writer)?;
    Ok(summary)
}

/// Offset of FLAG in a BAM record block (after `block_size`).
const FLAG_OFFSET: usize = 14;
/// Offset of `bin` in a BAM record block.
const BIN_OFFSET: usize = 10;

/// Rewrites SEQ and QUAL of a record block (fixed part, name and CIGAR before them) as htsjdk
/// re-encodes them: the unused low nibble after an odd-length sequence is 0
/// (htsjdk/src/main/java/htsjdk/samtools/SAMUtils.java:128 `bytesToCompressedBases`), and
/// qualities starting with 0xFF are missing and written as all 0xFF
/// (htsjdk/src/main/java/htsjdk/samtools/BAMRecord.java:421 `decodeBaseQualities`,
/// BAMRecordCodec.encode). Valid input is unchanged.
fn normalize_sequence_and_qualities(block: &mut [u8]) {
    let l_seq = u32::from_le_bytes(block[16..20].try_into().unwrap()) as usize;
    let n_cigar_op = usize::from(u16::from_le_bytes([block[12], block[13]]));
    let seq_at = 32 + usize::from(block[8]) + 4 * n_cigar_op;
    let qual_at = seq_at + l_seq.div_ceil(2);
    if l_seq % 2 == 1 {
        block[qual_at - 1] &= 0xf0;
    }
    let quals = &mut block[qual_at..qual_at + l_seq];
    if quals.first() == Some(&0xff) {
        quals.fill(0xff);
    }
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/GenomicIndexUtil.java:37 (`BIN_GENOMIC_SPAN`).
const BIN_GENOMIC_SPAN: i32 = 512 * 1024 * 1024;

/// Port of htsjdk/src/main/java/htsjdk/samtools/GenomicIndexUtil.java:110 (`regionToBin`), Java
/// `int` arithmetic.
#[allow(clippy::eq_op)] // ((1 << 3) - 1) / 7 is kept as written in Java
fn region_to_bin(beg: i32, end: i32) -> i32 {
    let end = end.wrapping_sub(1);
    if beg >> 14 == end >> 14 {
        return ((1 << 15) - 1) / 7 + (beg >> 14);
    }
    if beg >> 17 == end >> 17 {
        return ((1 << 12) - 1) / 7 + (beg >> 17);
    }
    if beg >> 20 == end >> 20 {
        return ((1 << 9) - 1) / 7 + (beg >> 20);
    }
    if beg >> 23 == end >> 23 {
        return ((1 << 6) - 1) / 7 + (beg >> 23);
    }
    if beg >> 26 == end >> 26 {
        return ((1 << 3) - 1) / 7 + (beg >> 26);
    }
    0
}

/// The `bin` htsjdk writes for the (already rewritten) record `block`: port of
/// htsjdk/src/main/java/htsjdk/samtools/BAMRecordCodec.java:143 (`encode`: 0 without an alignment
/// start or on a reference longer than `BIN_GENOMIC_SPAN`, `warnIfReferenceIsTooLargeForBinField`
/// :239) and htsjdk/src/main/java/htsjdk/samtools/SAMRecord.java:1695 (`computeIndexingBin`, with
/// `getAlignmentEnd` :610). Err where Java throws.
fn indexing_bin(block: &[u8], reference_lengths: &[usize]) -> Result<u16, String> {
    let i32_at = |p: usize| i32::from_le_bytes(block[p..p + 4].try_into().unwrap());
    let reference = i32_at(0);
    // getAlignmentStart(): stored 0-based pos + 1; NO_ALIGNMENT_START is 0.
    let alignment_start = i32_at(4).wrapping_add(1);
    if alignment_start == 0 {
        return Ok(0);
    }
    let too_large = usize::try_from(reference)
        .ok()
        .and_then(|r| reference_lengths.get(r))
        .is_some_and(|&len| len > BIN_GENOMIC_SPAN as usize);
    if too_large {
        return Ok(0);
    }
    let flags = u16::from_le_bytes([block[FLAG_OFFSET], block[FLAG_OFFSET + 1]]);
    let start0 = alignment_start - 1;
    let mut alignment_end = if flags & 0x4 != 0 {
        0 // getAlignmentEnd() is NO_ALIGNMENT_START for unmapped reads
    } else {
        let at = 32 + usize::from(block[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([block[12], block[13]]));
        let mut reference_length: i32 = 0;
        for i in 0..n_cigar_op {
            let v = u32::from_le_bytes(block[at + 4 * i..at + 4 * i + 4].try_into().unwrap());
            match v & 0xf {
                0 | 2 | 3 | 7 | 8 => {
                    reference_length = reference_length.wrapping_add((v >> 4) as i32)
                }
                1 | 4 | 5 | 6 => {}
                o => return Err(format!("invalid CIGAR operator {o}")),
            }
        }
        alignment_start
            .wrapping_add(reference_length)
            .wrapping_sub(1)
    };
    if alignment_end <= 0 {
        alignment_end = start0 + 1;
    }
    if start0 > BIN_GENOMIC_SPAN || alignment_end > BIN_GENOMIC_SPAN {
        return Err("Read position too high for BAI bin indexing.".to_string());
    }
    Ok((region_to_bin(start0, alignment_end) & 0xffff) as u16)
}

/// Largest record block accepted (256 MiB): bounds the allocation for a corrupt `block_size`.
const MAX_BLOCK_SIZE: usize = 256 << 20;

/// Reads one record block (without `block_size`) into `buf`; false at end of file.
fn read_block(r: &mut impl Read, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
    let mut len = [0u8; 4];
    let mut got = 0;
    while got < len.len() {
        match r.read(&mut len[got..]) {
            Ok(0) if got == 0 => return Ok(false),
            Ok(0) => return Err(MarkDupError::Bam("truncated BAM record".to_string())),
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e.into()),
        }
    }
    let block_size = u32::from_le_bytes(len) as usize;
    if block_size > MAX_BLOCK_SIZE {
        return Err(MarkDupError::Bam(format!(
            "BAM record block of {block_size} bytes exceeds the {MAX_BLOCK_SIZE}-byte limit (corrupt input?)"
        )));
    }
    buf.resize(block_size, 0);
    r.read_exact(buf).map_err(|e| match e.kind() {
        io::ErrorKind::UnexpectedEof => MarkDupError::Bam("truncated BAM record".to_string()),
        _ => e.into(),
    })?;
    Ok(true)
}

/// Start of the auxiliary data in a record block, if the fixed fields fit in it (which makes
/// every `bam::RecordRef` accessor in bounds).
fn data_offset(block: &[u8]) -> Option<usize> {
    if block.len() < 32 {
        return None;
    }
    let l_read_name = usize::from(block[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([block[12], block[13]]));
    let l_seq = u32::from_le_bytes(block[16..20].try_into().ok()?) as usize;
    let off = 32usize
        .checked_add(l_read_name)?
        .checked_add(n_cigar_op.checked_mul(4)?)?
        .checked_add(l_seq.div_ceil(2))?
        .checked_add(l_seq)?;
    (off <= block.len()).then_some(off)
}

/// Tracks coordinate order of placed records (reference index != -1).
#[derive(Default)]
struct CoordinateOrder {
    last_placed: Option<(i32, i32)>,
    seen_unplaced: bool,
}

impl CoordinateOrder {
    fn check(&mut self, rec: &impl BamRecord, info: &HeaderInfo) -> Result<(), MarkDupError> {
        let reference = record::reference_index(rec)?;
        if reference == -1 {
            self.seen_unplaced = true;
            return Ok(());
        }
        let position = record::alignment_start(rec)?;
        let name = || String::from_utf8_lossy(record::read_name(rec)).into_owned();
        let at =
            |r: i32, p: i32| format!("{}:{p}", String::from_utf8_lossy(info.reference_name(r)));
        if self.seen_unplaced {
            return Err(MarkDupError::NotCoordinateSorted {
                detail: format!(
                    "record {} at {} follows the unplaced unmapped reads",
                    name(),
                    at(reference, position)
                ),
            });
        }
        if let Some((r, p)) = self.last_placed {
            if (reference, position) < (r, p) {
                return Err(MarkDupError::NotCoordinateSorted {
                    detail: format!(
                        "record {} at {} follows a record at {}",
                        name(),
                        at(reference, position),
                        at(r, p)
                    ),
                });
            }
        }
        self.last_placed = Some((reference, position));
        Ok(())
    }
}

/// The CG operations of a long CIGAR: (count, little-endian bytes).
type LongCigar<'a> = (u32, Cow<'a, [u8]>);

/// Port of htsjdk/src/main/java/htsjdk/samtools/BAMRecord.java:270 (`getCigar`), :295
/// (`isSentinelCigar`) and :309 (`extractCigarFromCGAttribute`): when the stored CIGAR is the
/// long-CIGAR sentinel `<l_seq>S<m>N` (or any `S` length when l_seq is 0) and a `CG` tag exists,
/// the real CIGAR is taken from `CG` and `CG` is removed. Returns the CG ops (count, bytes) for
/// BAMRecordCodec.encode to put back, since such a CIGAR always has more than 65535 operations.
/// The CIGAR bytes in the block stay the sentinel, which is what htsjdk's `makeSentinelCigar`
/// writes again. Err where Java throws.
fn take_long_cigar<'a>(
    block: &[u8],
    attrs: &mut Attributes<'a>,
) -> Result<Option<LongCigar<'a>>, String> {
    const OP_N: u32 = 3;
    const OP_S: u32 = 4;
    let n_cigar_op = u16::from_le_bytes([block[12], block[13]]);
    if n_cigar_op != 2 {
        return Ok(None);
    }
    let l_seq = u32::from_le_bytes([block[16], block[17], block[18], block[19]]);
    let at = 32 + usize::from(block[8]);
    let op = |i: usize| u32::from_le_bytes(block[at + 4 * i..at + 4 * i + 4].try_into().unwrap());
    let (op0, op1) = (op(0), op(1));
    let sentinel = op1 & 0xf == OP_N && op0 & 0xf == OP_S && (op0 >> 4 == l_seq || l_seq == 0);
    if !sentinel || attrs.get(*b"CG").is_none() {
        return Ok(None);
    }
    let (count, payload) = match attrs.get(*b"CG") {
        Some(TagValue::Array {
            width: 4,
            float: false,
            count,
            payload,
            ..
        }) => (*count, payload.clone()),
        _ => return Err("CG tag is not an integer array".to_string()),
    };
    let (mut read_len, mut ref_len) = (0u64, 0u64);
    for chunk in payload.as_chunks::<4>().0 {
        let v = u32::from_le_bytes(*chunk);
        let len = u64::from(v >> 4);
        match v & 0xf {
            0 | 7 | 8 => {
                read_len += len;
                ref_len += len;
            }
            1 | 4 => read_len += len,
            2 | 3 => ref_len += len,
            5 | 6 => {}
            o => return Err(format!("invalid CIGAR operator {o} in CG tag")),
        }
    }
    if count <= MAX_CIGAR_OPERATORS {
        return Err(format!(
            "Only Cigar with > {MAX_CIGAR_OPERATORS} operators should be placed in CG tag. Found {count} operators."
        ));
    }
    if ref_len != u64::from(op1 >> 4) {
        return Err(
            "Sentinel cigar and CG cigar should have the same reference length".to_string(),
        );
    }
    if read_len != u64::from(op0 >> 4) {
        return Err("Sentinel cigar and CG cigar should have the same read length".to_string());
    }
    attrs.remove(*b"CG");
    Ok(Some((count, payload)))
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/BAMRecord.java:57 (`MAX_CIGAR_OPERATORS`).
const MAX_CIGAR_OPERATORS: u32 = 0xffff;

#[cfg(test)]
mod tests {
    use super::*;

    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::header::record::value::map::header::tag as hd_key;

    const HEADER_SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
@RG\tID:rg1\tSM:s1\tLB:lib1\n@PG\tID:pgA\tPN:aligner\n@CO\texisting\n";

    /// SAM text with `HEADER_SAM` (minus its `@HD` line when `hd` is None, else with `SO:hd`)
    /// and records r1 (`PG:Z:pgA`, `DT:Z:LB`) and r2 (no `PG`), as a BAM in `dir`.
    fn input_bam(dir: &Path, hd: Option<&str>) -> std::path::PathBuf {
        let mut text = match hd {
            Some(so) => HEADER_SAM.replace("SO:coordinate", &format!("SO:{so}")),
            None => HEADER_SAM.split_once('\n').unwrap().1.to_string(),
        };
        text.push_str(
            "r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\tPG:Z:pgA\tDT:Z:LB\n",
        );
        text.push_str("r2\t0\tchr1\t200\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\n");
        let mut r = sam::io::Reader::new(text.as_bytes());
        let h = r.read_header().unwrap();
        let path = dir.join("in.bam");
        let mut w = bam::io::Writer::new(File::create(&path).unwrap());
        w.write_header(&h).unwrap();
        for rec in r.record_bufs(&h) {
            w.write_alignment_record(&h, &rec.unwrap()).unwrap();
        }
        w.try_finish().unwrap();
        path
    }

    /// Runs `write_marked` (no duplicates) and returns the output header and each record's
    /// (name, PG, DT) tags.
    fn marked(
        input: &Path,
        program: &ProgramInfo,
        comments: &[String],
        sort_order: Option<&str>,
    ) -> (sam::Header, Vec<(String, Option<String>, bool)>) {
        let (h, records, _, _) = marked_with(
            input,
            program,
            comments,
            sort_order,
            &[],
            &RecordEdits::default(),
        );
        (
            h,
            records
                .into_iter()
                .map(|r| (r.name, r.pg, r.dt.is_some()))
                .collect(),
        )
    }

    /// One output record of `marked_with`.
    #[derive(Debug, PartialEq)]
    struct OutRecord {
        name: String,
        duplicate: bool,
        pg: Option<String>,
        dt: Option<String>,
    }

    /// Runs `write_marked` with `duplicates` (ascending record indexes) and `edits`; returns the
    /// output header, its records, the summary and the library metrics (one per library).
    fn marked_with(
        input: &Path,
        program: &ProgramInfo,
        comments: &[String],
        sort_order: Option<&str>,
        duplicates: &[i64],
        edits: &RecordEdits,
    ) -> (
        sam::Header,
        Vec<OutRecord>,
        Pass2Summary,
        Vec<crate::metrics::FlowDuplicationMetrics>,
    ) {
        let output = input.with_file_name("out.bam");
        let header = bam::io::Reader::new(File::open(input).unwrap())
            .read_header()
            .unwrap();
        let run_dates = ReadGroupRunDates::from_header(&header).unwrap();
        let mut libraries = LibraryIdGenerator::new(&HeaderInfo::new(&header).library_pairs());
        let pg_ids_seen = [Some("pgA".to_string()), None];
        let summary = write_marked(
            input,
            &output,
            duplicates.iter().map(|&i| Ok(i)),
            &mut libraries,
            &HeaderChanges {
                run_dates: &run_dates,
                pg_ids_seen: if program.record_id.is_some() {
                    &pg_ids_seen
                } else {
                    &[]
                },
                program,
                comments,
                sort_order,
            },
            edits,
            &CancelFlag::new(),
        )
        .unwrap();
        let mut reader = bam::io::Reader::new(File::open(&output).unwrap());
        let out_header = reader.read_header().unwrap();
        let records = reader
            .records()
            .map(|r| {
                let r = r.unwrap();
                let tag = |t: [u8; 2]| {
                    r.data().get(&t).map(|v| match v.unwrap() {
                        noodles::sam::alignment::record::data::field::Value::String(s) => {
                            s.to_string()
                        }
                        v => panic!("{v:?}"),
                    })
                };
                OutRecord {
                    name: r.name().unwrap().to_string(),
                    duplicate: r.flags().is_duplicate(),
                    pg: tag(*b"PG"),
                    dt: tag(*b"DT"),
                }
            })
            .collect();
        (out_header, records, summary, libraries.into_metrics())
    }

    fn pg_field(header: &sam::Header, id: &str, key: [u8; 2]) -> Option<String> {
        let map = header.programs().as_ref().get(id.as_bytes())?;
        map.other_fields().get(&key).map(|v| v.to_string())
    }

    fn default_program<'a>() -> ProgramInfo<'a> {
        ProgramInfo {
            record_id: Some("MarkDuplicates"),
            name: "MarkDuplicates",
            version: "v",
            command_line: "cl",
        }
    }

    #[test]
    fn pg_record_uses_custom_name_version_cl() {
        let dir = tempfile::tempdir().unwrap();
        let input = input_bam(dir.path(), Some("coordinate"));
        let program = ProgramInfo {
            record_id: Some("MD2"),
            name: "MyMD",
            version: "9.9",
            command_line: "custom\tline",
        };
        let (h, records) = marked(&input, &program, &[], None);
        let ids: Vec<String> = h
            .programs()
            .as_ref()
            .keys()
            .map(|k| k.to_string())
            .collect();
        assert_eq!(ids.len(), 3, "{ids:?}");
        assert_eq!(ids[0], "pgA");
        let mut by_previous = std::collections::HashMap::new();
        for id in &ids[1..] {
            assert!(id.starts_with("MD2"), "{id}");
            assert_eq!(pg_field(&h, id, *b"PN").as_deref(), Some("MyMD"));
            assert_eq!(pg_field(&h, id, *b"VN").as_deref(), Some("9.9"));
            assert_eq!(pg_field(&h, id, *b"CL").as_deref(), Some("custom line"));
            by_previous.insert(pg_field(&h, id, *b"PP"), id.clone());
        }
        let after_pg_a = by_previous.get(&Some("pgA".to_string())).cloned();
        let after_none = by_previous.get(&None).cloned();
        assert!(
            after_pg_a.is_some() && after_none.is_some(),
            "{by_previous:?}"
        );
        assert_eq!(
            records,
            vec![
                ("r1".to_string(), after_pg_a, false),
                ("r2".to_string(), after_none, false),
            ]
        );
    }

    #[test]
    fn pg_null_adds_no_program_and_keeps_pg_tags() {
        let dir = tempfile::tempdir().unwrap();
        let input = input_bam(dir.path(), Some("coordinate"));
        let program = ProgramInfo {
            record_id: None,
            ..default_program()
        };
        let (h, records) = marked(&input, &program, &[], None);
        let ids: Vec<String> = h
            .programs()
            .as_ref()
            .keys()
            .map(|k| k.to_string())
            .collect();
        assert_eq!(ids, ["pgA"]);
        // PG untouched, DT still cleared.
        assert_eq!(
            records,
            vec![
                ("r1".to_string(), Some("pgA".to_string()), false),
                ("r2".to_string(), None, false),
            ]
        );
    }

    fn record(name: &str, duplicate: bool, pg: Option<&str>, dt: Option<&str>) -> OutRecord {
        OutRecord {
            name: name.to_string(),
            duplicate,
            pg: pg.map(str::to_string),
            dt: dt.map(str::to_string),
        }
    }

    #[test]
    fn tagging_all_sets_dt_lb_after_clear() {
        let dir = tempfile::tempdir().unwrap();
        let input = input_bam(dir.path(), Some("coordinate"));
        let program = ProgramInfo {
            record_id: None,
            ..default_program()
        };
        // r1 carries DT:Z:LB and is not a duplicate; r2 has no DT and is one.
        let run = |clear_dt, tagging_policy| {
            let edits = RecordEdits {
                clear_dt,
                tagging_policy,
                ..RecordEdits::default()
            };
            marked_with(&input, &program, &[], None, &[1], &edits).1
        };
        assert_eq!(
            run(true, TaggingPolicy::All),
            [
                record("r1", false, Some("pgA"), None),
                record("r2", true, None, Some("LB")),
            ]
        );
        assert_eq!(
            run(false, TaggingPolicy::All),
            [
                record("r1", false, Some("pgA"), Some("LB")),
                record("r2", true, None, Some("LB")),
            ]
        );
        // No optical duplicates in flow mode: OpticalOnly tags nothing.
        for (clear_dt, r1_dt) in [(true, None), (false, Some("LB"))] {
            assert_eq!(
                run(clear_dt, TaggingPolicy::OpticalOnly),
                [
                    record("r1", false, Some("pgA"), r1_dt),
                    record("r2", true, None, None),
                ]
            );
        }
    }

    #[test]
    fn remove_duplicates_skips_record_but_counts_metrics() {
        let dir = tempfile::tempdir().unwrap();
        let input = input_bam(dir.path(), Some("coordinate"));
        let edits = RecordEdits {
            remove_duplicates: true,
            ..RecordEdits::default()
        };
        let (_, records, summary, metrics) =
            marked_with(&input, &default_program(), &[], None, &[0], &edits);
        assert_eq!(records.len(), 1);
        assert_eq!(records[0].name, "r2");
        assert_eq!(
            summary,
            Pass2Summary {
                records_written: 1,
                duplicates: 1,
                records_removed: 1,
            }
        );
        assert_eq!(metrics.len(), 1);
        assert_eq!(metrics[0].unpaired_reads_examined, 2);
        assert_eq!(metrics[0].unpaired_read_duplicates, 1);
    }

    #[test]
    fn add_pg_tag_false_keeps_pg_tags_but_adds_program_records() {
        let dir = tempfile::tempdir().unwrap();
        let input = input_bam(dir.path(), Some("coordinate"));
        let edits = RecordEdits {
            add_pg_tag_to_reads: false,
            ..RecordEdits::default()
        };
        let (h, records, _, _) = marked_with(&input, &default_program(), &[], None, &[], &edits);
        assert_eq!(h.programs().as_ref().len(), 3);
        assert_eq!(
            records,
            [
                record("r1", false, Some("pgA"), None),
                record("r2", false, None, None),
            ]
        );
    }

    #[test]
    fn comments_appended_after_existing() {
        let dir = tempfile::tempdir().unwrap();
        let input = input_bam(dir.path(), Some("coordinate"));
        let comments = ["first".to_string(), "@CO\tsecond".to_string()];
        let (h, _) = marked(&input, &default_program(), &comments, None);
        let got: Vec<String> = h.comments().iter().map(|c| c.to_string()).collect();
        assert_eq!(got, ["existing", "first", "second"]);
    }

    #[test]
    fn assumed_sort_order_is_written_to_the_header() {
        let dir = tempfile::tempdir().unwrap();
        let so = |h: &sam::Header| {
            h.header()
                .and_then(|m| m.other_fields().get(&hd_key::SORT_ORDER))
                .map(|v| v.to_string())
        };
        for hd in [Some("unsorted"), None] {
            let input = input_bam(dir.path(), hd);
            let (h, _) = marked(&input, &default_program(), &[], Some("coordinate"));
            assert_eq!(so(&h).as_deref(), Some("coordinate"), "{hd:?}");
            let version = h.header().unwrap().version();
            assert_eq!((version.major(), version.minor()), (1, 6), "{hd:?}");
            // Without an assumption the header's own order is kept.
            let (h, _) = marked(&input, &default_program(), &[], None);
            assert_eq!(so(&h).as_deref(), hd, "{hd:?}");
        }
    }

    /// A record block with reference 0, 0-based `pos`, `flag` and CIGAR `ops`.
    fn placed_block(pos: i32, flag: u16, ops: &[(u32, u32)]) -> Vec<u8> {
        let mut b = block(ops, 0);
        b[4..8].copy_from_slice(&pos.to_le_bytes());
        b[FLAG_OFFSET..FLAG_OFFSET + 2].copy_from_slice(&flag.to_le_bytes());
        b
    }

    #[test]
    fn sequence_padding_and_missing_qualities_as_htsjdk_writes_them() {
        // l_seq 3: seq bytes [0x12, 0x4f] (padding nibble f), quals [0xff, 0x05, 0x06].
        let mut b = block(&[(0, 3)], 3);
        b.extend_from_slice(&[0x12, 0x4f, 0xff, 0x05, 0x06]);
        normalize_sequence_and_qualities(&mut b);
        assert_eq!(&b[b.len() - 5..], &[0x12, 0x40, 0xff, 0xff, 0xff]);
        // Valid record: unchanged.
        let mut b = block(&[(0, 4)], 4);
        b.extend_from_slice(&[0x12, 0x48, 30, 30, 0xff, 30]);
        let before = b.clone();
        normalize_sequence_and_qualities(&mut b);
        assert_eq!(b, before);
    }

    #[test]
    fn region_to_bin_matches_sam_spec_reg2bin() {
        assert_eq!(region_to_bin(0, 1), 4681);
        assert_eq!(region_to_bin(999, 1039), 4681);
        assert_eq!(region_to_bin(16383, 16385), 585);
        assert_eq!(region_to_bin(0, 1 << 29), 0);
        assert_eq!(region_to_bin(-1, 0), 4680); // pos -1, as samtools computes for unplaced reads
        assert_eq!(region_to_bin(5, 5), 4681); // empty span: end - 1 < beg
    }

    #[test]
    fn indexing_bin_as_htsjdk_writes_it() {
        let lens = [100_000usize, 1 << 30];
        // Unplaced (pos -1): 0, not the 4680 samtools writes.
        assert_eq!(indexing_bin(&placed_block(-1, 4, &[]), &lens), Ok(0));
        // Mapped 40M at 1000 (1-based): [999, 1039).
        assert_eq!(
            indexing_bin(&placed_block(999, 0, &[(0, 40)]), &lens),
            Ok(4681)
        );
        // Mapped across a 16 kb boundary.
        assert_eq!(
            indexing_bin(
                &placed_block(16380, 0, &[(4, 3), (0, 10), (1, 2), (2, 5)]),
                &lens
            ),
            Ok(585)
        );
        // Placed unmapped: one-base span at its position.
        assert_eq!(
            indexing_bin(&placed_block(20000, 4, &[(0, 40)]), &lens),
            Ok(4682)
        );
        // Mapped without reference bases: end = start - 1, so regionToBin(16384, 16384) looks at
        // 16383 and lands in the 128 kb bin (htsjdk's result, not the 16 kb one).
        assert_eq!(
            indexing_bin(&placed_block(16384, 0, &[(4, 4)]), &lens),
            Ok(585)
        );
        assert_eq!(
            indexing_bin(&placed_block(100, 0, &[(4, 4)]), &lens),
            Ok(4681)
        );
        // Mapped at position 1 with no reference bases: end 0 -> one-base span.
        assert_eq!(
            indexing_bin(&placed_block(0, 0, &[(4, 4)]), &lens),
            Ok(4681)
        );
        // Reference longer than 2^29: 0.
        let mut b = placed_block(999, 0, &[(0, 40)]);
        b[0..4].copy_from_slice(&1i32.to_le_bytes());
        assert_eq!(indexing_bin(&b, &lens), Ok(0));
        // Beyond BIN_GENOMIC_SPAN on a short reference: Java throws.
        assert!(indexing_bin(&placed_block(1 << 29, 0, &[(0, 40)]), &lens).is_err());
        assert!(indexing_bin(&placed_block(999, 0, &[(9, 40)]), &lens).is_err());
    }

    #[test]
    fn oversized_block_is_rejected_before_allocating() {
        let mut buf = Vec::new();
        let src = (MAX_BLOCK_SIZE as u32 + 1).to_le_bytes();
        let err = read_block(&mut &src[..], &mut buf).unwrap_err();
        assert!(err.to_string().contains("exceeds"), "{err}");
        assert!(buf.capacity() < 1024);
        assert!(!read_block(&mut &b""[..], &mut buf).unwrap());
        assert!(read_block(&mut &b"\x01\0"[..], &mut buf).is_err());
    }

    /// Builds a block with the given CIGAR ops (op, len) and l_seq, no name/seq data checks.
    fn block(ops: &[(u32, u32)], l_seq: u32) -> Vec<u8> {
        let mut b = vec![0u8; 32];
        b[8] = 2;
        b[12..14].copy_from_slice(&(ops.len() as u16).to_le_bytes());
        b[16..20].copy_from_slice(&l_seq.to_le_bytes());
        b.extend_from_slice(b"*\0");
        for (op, len) in ops {
            b.extend_from_slice(&(len << 4 | op).to_le_bytes());
        }
        b
    }

    fn cg(ops: &[(u32, u32)], unsigned: bool) -> Vec<u8> {
        let mut v = b"CGB".to_vec();
        v.push(if unsigned { b'I' } else { b'i' });
        v.extend_from_slice(&(ops.len() as u32).to_le_bytes());
        for (op, len) in ops {
            v.extend_from_slice(&(len << 4 | op).to_le_bytes());
        }
        v
    }

    #[test]
    fn long_cigar_is_taken_from_cg() {
        // 70000 x (1M 1I): read length 140000, reference length 70000.
        let ops: Vec<(u32, u32)> = (0..140_000)
            .map(|i| (if i % 2 == 0 { 0 } else { 1 }, 1))
            .collect();
        let b = block(&[(4, 140_000), (3, 70_000)], 140_000);
        let data = cg(&ops, true);
        let mut attrs = Attributes::parse(&data).unwrap();
        let (count, payload) = take_long_cigar(&b, &mut attrs).unwrap().unwrap();
        assert_eq!(count, 140_000);
        assert_eq!(payload.len(), 4 * 140_000);
        assert!(attrs.get(*b"CG").is_none());
        // Not a sentinel: CG stays an ordinary tag.
        let mut attrs = Attributes::parse(&data).unwrap();
        assert!(take_long_cigar(&block(&[(0, 10)], 10), &mut attrs)
            .unwrap()
            .is_none());
        assert!(attrs.get(*b"CG").is_some());
        // Reference length mismatch, too few ops, non-integer CG: Java throws.
        let mut attrs = Attributes::parse(&data).unwrap();
        assert!(take_long_cigar(&block(&[(4, 140_000), (3, 5)], 140_000), &mut attrs).is_err());
        let short = cg(&[(0, 10)], false);
        let mut attrs = Attributes::parse(&short).unwrap();
        assert!(take_long_cigar(&block(&[(4, 10), (3, 10)], 10), &mut attrs).is_err());
        let mut attrs = Attributes::parse(b"CGZx\0").unwrap();
        assert!(take_long_cigar(&block(&[(4, 10), (3, 10)], 10), &mut attrs).is_err());
    }

    #[test]
    fn data_offset_bounds() {
        let mut b = vec![0u8; 34];
        b[8] = 2; // name "*\0"
        assert_eq!(data_offset(&b), Some(34));
        b[16] = 3; // l_seq 3 needs 2 + 3 more bytes
        assert_eq!(data_offset(&b), None);
        b.extend_from_slice(&[0; 5]);
        assert_eq!(data_offset(&b), Some(39));
        assert_eq!(data_offset(&[0; 31]), None);
    }
}
