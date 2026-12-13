//! Pass 2: copy the input to the output, marking duplicates, editing `DT` and `PG`, and dropping
//! removed duplicates.
use std::borrow::Cow;
use std::collections::HashMap;
use std::sync::Mutex;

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
use crate::input::{data_offset, OpenedInput, RecordBlocks};
use crate::library::{LibraryIdGenerator, LibraryNames};
use crate::metrics::FlowDuplicationMetrics;
use crate::output::RecordSink;
use crate::par::ordered_map;
use crate::pg::chain_pg_ids;
use crate::record::{self, BamRecord, HeaderInfo, RecordScratch};
use crate::run_date::ReadGroupRunDates;
use crate::tags::{Attributes, TagValue};
use crate::threads::Threads;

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

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Pass2Summary {
    pub records_written: u64,
    pub duplicates: u64,
    /// Duplicates skipped by `REMOVE_DUPLICATES` (counted in `duplicates`, not written).
    pub records_removed: u64,
    /// The MD5 of the output's bytes when the sink's file hashed them
    /// (`output::OutputFile::with_md5`).
    pub output_md5: Option<String>,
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

/// The `@HD VN` of a header cloned by htsjdk: `SAMFileHeader.clone()` (SAMFileHeader.java:396-406)
/// re-parses the text written by `SAMTextHeaderCodec.writeHDLine(false)`
/// (SAMTextHeaderCodec.java:492-511), which puts `VN = CURRENT_VERSION` (SAMFileHeader.java:107-109)
/// first and keeps the other `@HD` attributes in order; MarkDuplicates.java:287 clones the input
/// header. A header without `@HD` gets one.
fn set_header_version(header: &mut sam::Header) {
    let (major, minor) = HTSJDK_HEADER_VERSION;
    let version = map::header::Version::new(major, minor);
    *header
        .header_mut()
        .get_or_insert_with(|| Map::<map::Header>::new(version))
        .version_mut() = version;
}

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

/// Records per chunk of pass-2 work handed to a worker thread. Smaller than pass 1's chunks:
/// each chunk in flight holds its input and its output, and `ordered_map` keeps up to
/// 2 × threads of them; at 256 records the peak RSS of the 10 Mb gate stays where pass 1 put it
/// (4096-record chunks raised it from ~150-200 MB to ~330 MB, 1024 to ~250 MB) at the same speed.
pub const PASS2_CHUNK: usize = 256;

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:256 (`doWork`, the
/// output loop from line 338) for coordinate-sorted input in flow mode (no barcodes,
/// `TAG_DUPLICATE_SET_MEMBERS=false`, no optical duplicates, so `REMOVE_SEQUENCING_DUPLICATES`
/// and `TAGGING_POLICY=OpticalOnly` change nothing).
///
/// Reads `source` (the input, opened again) and writes it to `sink` (BAM or CRAM,
/// `output::create_sink`), which it finishes: the header with
/// `header_changes` applied (sort order, `@RG DT`, comments, and the chained `@PG` records unless
/// `program.record_id` is None), and every record, in Java's order, with:
/// - metrics: `add_read` for its library, `add_duplicate` when flagged;
/// - 0x400 set for record indexes in `duplicate_indexes` (ascending) and cleared otherwise;
/// - `DT` removed (`edits.clear_dt`), then `DT:Z:LB` on duplicates (`TaggingPolicy::All`);
/// - duplicates skipped (`edits.remove_duplicates`), after the metrics and the record index;
/// - with a `program.record_id` and `edits.add_pg_tag_to_reads`: `PG` set to the chained id of
///   its current value, or removed when there is no mapping; otherwise `PG` is kept.
///
/// Records are copied as raw BAM blocks (`bam::RecordRef` over each block of `source`): only
/// FLAG, `bin`, the SEQ padding nibble, missing QUAL and the auxiliary data are rewritten as
/// htsjdk writes them; every other byte (including a `CG` tag) is kept as read. For CRAM input
/// the blocks are `cram_decode`'s htsjdk-equivalent encoding; a CRAM sink re-encodes each block
/// (`cram_encode::prepare`).
///
/// Unlike Java, placed records must be in non-decreasing (reference, position) order and none
/// may follow an unplaced one (`NotCoordinateSorted`).
///
/// The records are rewritten on `threads` threads in chunks of [`PASS2_CHUNK`]; the output, the
/// metrics and the error of a bad input are those of the sequential loop for any thread count
/// (`write_marked_chunked`). `cancel` is polled once per chunk (`Interrupted`).
#[allow(clippy::too_many_arguments)]
pub fn write_marked<I>(
    source: OpenedInput,
    sink: Box<dyn RecordSink>,
    duplicate_indexes: I,
    libraries: &mut LibraryIdGenerator,
    header_changes: &HeaderChanges,
    edits: &RecordEdits,
    threads: Threads,
    cancel: &CancelFlag,
) -> Result<Pass2Summary, MarkDupError>
where
    I: IntoIterator<Item = Result<i64, MarkDupError>>,
    I::IntoIter: Send,
{
    write_marked_chunked(
        source,
        sink,
        duplicate_indexes,
        libraries,
        header_changes,
        edits,
        threads,
        cancel,
        PASS2_CHUNK,
    )
}

/// `write_marked` in chunks of `chunk` records (tests use small chunks).
///
/// Chunks of the input go through `par::ordered_map` on `threads` threads. The producer
/// (`Pass2Chunks`) reads `chunk` record blocks and the duplicate indexes the sequential loop
/// takes for them (`Pass2Chunk::duplicate_indexes`: the records it flags). A worker
/// (`rewrite_chunk`) does each record's work that the record alone decides: its library (from
/// `RG`), metrics, FLAG, tags and output block, into the chunk's own metrics and output buffer,
/// stopping at the first record with an error. The calling thread (`Collector`) takes the
/// chunks in file order, checks the coordinate order of their records as the sequential loop
/// does (before the rest of a record's work), writes the output to the sink, and merges the
/// metrics by library (`FlowDuplicationMetrics::merge`, plain sums). An error is reported
/// after the output of every record before it was written, as the sequential loop does, so a
/// sink's own earlier failure still wins (`RecordSink::abandon`). With one thread nothing is
/// started.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_marked_chunked<I>(
    source: OpenedInput,
    mut sink: Box<dyn RecordSink>,
    duplicate_indexes: I,
    libraries: &mut LibraryIdGenerator,
    header_changes: &HeaderChanges,
    edits: &RecordEdits,
    threads: Threads,
    cancel: &CancelFlag,
    chunk: usize,
) -> Result<Pass2Summary, MarkDupError>
where
    I: IntoIterator<Item = Result<i64, MarkDupError>>,
    I::IntoIter: Send,
{
    let OpenedInput {
        header,
        blocks: input,
    } = source;
    // The sink may still be encoding records it was given (CRAM batches on other threads):
    // on an error, it reports an earlier record's failure first (`RecordSink::abandon`).
    let written = (|| -> Result<Pass2Summary, MarkDupError> {
        let info = HeaderInfo::new(&header);
        let reference_lengths = reference_lengths(&header);
        let (out_header, chained) = output_header(&header, header_changes)?;
        sink.write_header(&out_header)?;

        let pool = Pool::default();
        let ctx = RewriteContext {
            editor: Editor {
                edits: *edits,
                chained: chained.as_ref(),
                reference_lengths: &reference_lengths,
            },
            libraries: libraries.names(),
            pool: &pool,
        };
        let mut collector = Collector {
            sink: sink.as_mut(),
            info: &info,
            order: CoordinateOrder::default(),
            libraries,
            summary: Pass2Summary::default(),
            ctx: &ctx,
        };
        let ctx = &ctx;
        ordered_map(
            threads,
            cancel,
            Pass2Chunks::new(input, duplicate_indexes.into_iter(), chunk, &pool),
            |chunk| rewrite_chunk(chunk, ctx),
            |rewritten| collector.collect(rewritten),
        )?;
        Ok(collector.summary)
    })();
    match written {
        Ok(mut summary) => {
            summary.output_md5 = sink.finish()?;
            Ok(summary)
        }
        Err(e) => Err(sink.abandon(e)),
    }
}

/// The length of every reference sequence of `header`, by index.
fn reference_lengths(header: &sam::Header) -> Vec<usize> {
    header
        .reference_sequences()
        .values()
        .map(|r| r.length().get())
        .collect()
}

/// The output header and, unless `program.record_id` is None, the `PG` mapping of its new
/// `@PG` records. Port of MarkDuplicates.doWork (line 287): the header with an assumed sort
/// order, then the comments (:305), then the chained @PG records (:308).
fn output_header(
    header: &sam::Header,
    header_changes: &HeaderChanges,
) -> Result<(sam::Header, Option<ChainedPgIds>), MarkDupError> {
    let mut out_header = header.clone();
    set_header_version(&mut out_header);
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
    Ok((out_header, chained))
}

/// What the metrics need of a record. Port of
/// picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:207
/// (`addReadToLibraryMetrics`) and MarkDuplicates.java:380 (`addDuplicateReadToMetrics`).
#[derive(Debug, Clone, Copy)]
struct ReadFacts {
    unmapped: bool,
    secondary_or_supplementary: bool,
    paired: bool,
    mate_unmapped: bool,
    known_fragment: bool,
}

impl ReadFacts {
    /// The facts of `rec` (`isSingleEndReadKnownFragment` may fail, as Java's does).
    fn of(rec: &bam::RecordRef, scratch: &mut RecordScratch) -> Result<ReadFacts, MarkDupError> {
        let flags = rec.flags();
        Ok(ReadFacts {
            unmapped: flags.is_unmapped(),
            secondary_or_supplementary: flags.is_secondary() || flags.is_supplementary(),
            paired: flags.is_segmented(),
            mate_unmapped: flags.is_mate_unmapped(),
            known_fragment: scratch.is_single_end_read_known_fragment(rec)?,
        })
    }

    fn add_read(&self, metrics: &mut FlowDuplicationMetrics) {
        metrics.add_read(
            self.unmapped,
            self.secondary_or_supplementary,
            self.paired,
            self.mate_unmapped,
            self.known_fragment,
        );
    }

    fn add_duplicate(&self, metrics: &mut FlowDuplicationMetrics) {
        metrics.add_duplicate(
            self.unmapped,
            self.secondary_or_supplementary,
            self.paired,
            self.mate_unmapped,
            self.known_fragment,
        );
    }
}

/// The record edits of the output loop (MarkDuplicates.java:365-425).
#[derive(Clone, Copy)]
struct Editor<'a> {
    edits: RecordEdits,
    chained: Option<&'a ChainedPgIds>,
    reference_lengths: &'a [usize],
}

impl Editor<'_> {
    /// Appends the output of record `block` (`data_start` from `input::data_offset`, `rec` over
    /// it) to `out`, `block_size`-prefixed, with FLAG `flags`: false when it is a removed
    /// duplicate (nothing appended). On an error nothing is appended.
    fn write(
        &self,
        block: &[u8],
        data_start: usize,
        rec: &bam::RecordRef,
        flags: Flags,
        is_duplicate: bool,
        out: &mut Vec<u8>,
    ) -> Result<bool, MarkDupError> {
        let edits = &self.edits;
        let tag_error = |e: String| {
            MarkDupError::Bam(format!(
                "record {}: {e}",
                String::from_utf8_lossy(record::read_name(rec))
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
        // skipped (its metrics are already counted; the caller counts the index).
        if edits.remove_duplicates && is_duplicate {
            return Ok(false);
        }

        // Port of MarkDuplicates.java:423-425: with PROGRAM_RECORD_ID not null and
        // ADD_PG_TAG_TO_READS, rec.setAttribute("PG", chainedPgIds.get(rec.getStringAttribute("PG"))).
        let new_pg = match self.chained {
            Some(c) if edits.add_pg_tag_to_reads => Some(c.get(record::pg_tag_bytes(rec)?)),
            _ => None,
        };
        // BAMRecordCodec.encode (BAMRecordCodec.java:110-121) writes the CIGAR through
        // BinaryCigarCodec, which throws "Unrecognized CigarOperator" for a code above 8
        // (CigarOperator.java:130-145); a long CIGAR in CG is checked in `take_long_cigar`, only where htsjdk decodes it.
        let raw_cigar = block
            .get(32 + usize::from(block[8])..)
            .map(|b| {
                let n = usize::from(u16::from_le_bytes([block[12], block[13]]));
                &b[..(4 * n).min(b.len())]
            })
            .unwrap_or(&[]);
        let cigar_error = |c| record::cigar_code_error(record::read_name(rec), c);
        record::check_cigar_codes(raw_cigar).map_err(cigar_error)?;
        let long_cigar = take_long_cigar(block, &mut attrs).map_err(tag_error)?;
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
        // The bin of the rewritten record: FLAG's 0x400 and the SEQ / QUAL normalisation do not
        // change what `indexing_bin` reads.
        let bin = indexing_bin(&block[..data_start], self.reference_lengths).map_err(tag_error)?;

        let start = out.len();
        out.extend_from_slice(&[0; 4]);
        out.extend_from_slice(&block[..data_start]);
        let fixed = &mut out[start + 4..];
        fixed[FLAG_OFFSET..FLAG_OFFSET + 2].copy_from_slice(&flags.bits().to_le_bytes());
        normalize_sequence_and_qualities(fixed);
        fixed[BIN_OFFSET..BIN_OFFSET + 2].copy_from_slice(&bin.to_le_bytes());
        attrs.write(out);
        let Ok(block_size) = u32::try_from(out.len() - start - 4) else {
            out.truncate(start);
            return Err(MarkDupError::Bam("record too large for BAM".to_string()));
        };
        out[start..start + 4].copy_from_slice(&block_size.to_le_bytes());
        Ok(true)
    }
}

/// The error of a record block too short for its fields.
fn malformed(index: i64) -> MarkDupError {
    MarkDupError::Bam(format!("malformed BAM record #{index}"))
}

/// The records of a buffer of `block_size`-prefixed record blocks (as `Pass2Chunks` and
/// `Editor::write` build them).
fn prefixed_blocks(mut buf: &[u8]) -> impl Iterator<Item = &[u8]> {
    std::iter::from_fn(move || {
        let (len, rest) = buf.split_first_chunk::<4>()?;
        let (block, rest) = rest.split_at(u32::from_le_bytes(*len) as usize);
        buf = rest;
        Some(block)
    })
}

/// Consecutive records of the input, as a worker rewrites them.
pub(crate) struct Pass2Chunk {
    /// File index of the first record.
    first_index: i64,
    /// The records, each a BAM record block preceded by its `block_size`.
    blocks: Vec<u8>,
    /// File indexes of the chunk's records the sequential loop flags as duplicates (ascending,
    /// each once).
    duplicate_indexes: Vec<i64>,
}

/// A chunk rewritten by `rewrite_chunk`.
pub(crate) struct RewrittenChunk {
    /// The chunk, handed back for the coordinate-order check and the buffer pool.
    input: Pass2Chunk,
    /// The output of its records `..done`, each `block_size`-prefixed (removed duplicates
    /// left out).
    out: Vec<u8>,
    /// Metrics of records `..done`, one per library, in first-seen order.
    metrics: Vec<FlowDuplicationMetrics>,
    duplicates: u64,
    written: u64,
    removed: u64,
    /// Records worked on: all of the chunk's, or those before the record with `error`.
    done: usize,
    /// The error of record `done` (the first in the chunk; its coordinate order is not checked
    /// yet).
    error: Option<MarkDupError>,
}

/// What a worker needs besides the chunk.
struct RewriteContext<'a> {
    editor: Editor<'a>,
    libraries: LibraryNames,
    pool: &'a Pool,
}

/// A worker's part of pass 2: every record of `chunk` as the sequential loop handles it after
/// its coordinate-order check, stopping at the first error.
fn rewrite_chunk(chunk: Pass2Chunk, ctx: &RewriteContext) -> RewrittenChunk {
    let mut rewritten = RewrittenChunk {
        out: ctx.pool.buffer(),
        metrics: Vec::new(),
        duplicates: 0,
        written: 0,
        removed: 0,
        done: 0,
        error: None,
        input: Pass2Chunk {
            first_index: chunk.first_index,
            blocks: Vec::new(),
            duplicate_indexes: Vec::new(),
        },
    };
    rewrite_records(&chunk, usize::MAX, ctx, &mut rewritten);
    rewritten.input = chunk;
    rewritten
}

/// Rewrites the first `limit` records of `chunk` into `r` (`out`, `metrics`, counts, `done`,
/// `error`).
fn rewrite_records(chunk: &Pass2Chunk, limit: usize, ctx: &RewriteContext, r: &mut RewrittenChunk) {
    let mut scratch = RecordScratch::new();
    // RG value -> index in `r.metrics`.
    let mut libraries: Vec<(Option<Vec<u8>>, usize)> = Vec::new();
    let mut flagged = chunk.duplicate_indexes.iter().copied().peekable();
    for (k, block) in prefixed_blocks(&chunk.blocks).take(limit).enumerate() {
        let index = chunk.first_index + k as i64;
        let mut record = || -> Result<(), MarkDupError> {
            let data_start = data_offset(block).ok_or_else(|| malformed(index))?;
            let rec = bam::RecordRef::new(block).expect("data_offset checked the length");
            // AbstractMarkDuplicatesCommandLineProgram.addReadToLibraryMetrics (line 207).
            let rg = record::rg_tag(&rec)?;
            let library = match libraries.iter().find(|(v, _)| v.as_deref() == rg) {
                Some(&(_, i)) => i,
                None => {
                    let name = ctx.libraries.library_name(rg);
                    let i = match r.metrics.iter().position(|m| m.library == name) {
                        Some(i) => i,
                        None => {
                            r.metrics.push(FlowDuplicationMetrics {
                                library: name,
                                ..Default::default()
                            });
                            r.metrics.len() - 1
                        }
                    };
                    libraries.push((rg.map(<[u8]>::to_vec), i));
                    i
                }
            };
            let facts = ReadFacts::of(&rec, &mut scratch)?;
            let metrics = &mut r.metrics[library];
            facts.add_read(metrics);

            // nextIndexIfNeeded (MarkDuplicates.java:935), as `Pass2Chunks` replayed it.
            while flagged.next_if(|&d| d < index).is_some() {}
            let is_duplicate = flagged.peek() == Some(&index);
            let mut flags = rec.flags();
            if is_duplicate {
                flags.insert(Flags::DUPLICATE);
                facts.add_duplicate(metrics);
                r.duplicates += 1;
            } else {
                flags.remove(Flags::DUPLICATE);
            }
            if ctx
                .editor
                .write(block, data_start, &rec, flags, is_duplicate, &mut r.out)?
            {
                r.written += 1;
            } else {
                r.removed += 1;
            }
            Ok(())
        };
        if let Err(e) = record() {
            r.error = Some(e);
            return;
        }
        r.done = k + 1;
    }
}

/// Buffers of chunks and their output the collector is done with, for the next chunks (as
/// pass 1's pool: allocating them anew for every chunk keeps freed large blocks resident on
/// macOS).
#[derive(Default)]
struct Pool {
    buffers: Mutex<Vec<Vec<u8>>>,
}

impl Pool {
    /// Most buffers kept (more than `ordered_map` has in flight at 16 threads).
    const KEEP: usize = 40;

    fn buffer(&self) -> Vec<u8> {
        self.buffers.lock().expect("pool").pop().unwrap_or_default()
    }

    /// Takes back a buffer (emptied).
    fn give(&self, mut buffer: Vec<u8>) {
        buffer.clear();
        let mut kept = self.buffers.lock().expect("pool");
        if kept.len() < Self::KEEP {
            kept.push(buffer);
        }
    }
}

/// The input's records in chunks, each with the duplicate indexes the sequential loop takes
/// for its records. An error reading the input comes after the chunk of the records read
/// before it; an error reading the duplicate indexes comes instead of the chunk that needs
/// them.
struct Pass2Chunks<'p, D> {
    input: Box<dyn RecordBlocks>,
    duplicate_indexes: D,
    /// The sequential loop's `next_duplicate_index`; None before the first is read.
    next_duplicate: Option<i64>,
    size: usize,
    next_index: i64,
    block: Vec<u8>,
    pool: &'p Pool,
    error: Option<MarkDupError>,
    done: bool,
}

impl<'p, D: Iterator<Item = Result<i64, MarkDupError>>> Pass2Chunks<'p, D> {
    fn new(
        input: Box<dyn RecordBlocks>,
        duplicate_indexes: D,
        size: usize,
        pool: &'p Pool,
    ) -> Pass2Chunks<'p, D> {
        Pass2Chunks {
            input,
            duplicate_indexes,
            next_duplicate: None,
            size: size.max(1),
            next_index: 0,
            block: Vec::new(),
            pool,
            error: None,
            done: false,
        }
    }

    /// The next duplicate index (`NO_SUCH_INDEX` after the last).
    fn read_duplicate_index(&mut self) -> Result<i64, MarkDupError> {
        self.duplicate_indexes
            .next()
            .transpose()
            .map(|v| v.unwrap_or(NO_SUCH_INDEX))
    }

    /// The records of `start..end` the sequential loop flags: it reads the first index before
    /// the first record, then at each record reads the next one if the record's index is past
    /// the current one (nextIndexIfNeeded, MarkDuplicates.java:935: one index per record), and
    /// flags the record if its index equals the current one.
    fn flagged(&mut self, start: i64, end: i64) -> Result<Vec<i64>, MarkDupError> {
        let mut flagged = Vec::new();
        let mut current = match self.next_duplicate {
            Some(d) => d,
            None => self.read_duplicate_index()?,
        };
        let mut i = start;
        while i < end {
            if i > current {
                current = self.read_duplicate_index()?;
            }
            if i == current {
                flagged.push(i);
            }
            // Records before `current` neither read an index nor are flagged.
            i = if current > i { current.min(end) } else { i + 1 };
        }
        self.next_duplicate = Some(current);
        Ok(flagged)
    }
}

impl<D: Iterator<Item = Result<i64, MarkDupError>>> Iterator for Pass2Chunks<'_, D> {
    type Item = Result<Pass2Chunk, MarkDupError>;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(e) = self.error.take() {
            return Some(Err(e));
        }
        if self.done {
            return None;
        }
        let mut blocks = self.pool.buffer();
        let mut n = 0usize;
        while n < self.size {
            match self.input.next_block(&mut self.block) {
                Ok(true) => {
                    // A block's size was read from a 4-byte field.
                    let size = u32::try_from(self.block.len()).expect("a BAM block size");
                    blocks.extend_from_slice(&size.to_le_bytes());
                    blocks.extend_from_slice(&self.block);
                    n += 1;
                }
                Ok(false) => {
                    self.done = true;
                    break;
                }
                Err(e) => {
                    self.done = true;
                    if n == 0 {
                        self.pool.give(blocks);
                        return Some(Err(e));
                    }
                    self.error = Some(e);
                    break;
                }
            }
        }
        if n == 0 {
            self.pool.give(blocks);
            return None;
        }
        let first_index = self.next_index;
        self.next_index += n as i64;
        match self.flagged(first_index, self.next_index) {
            Ok(duplicate_indexes) => Some(Ok(Pass2Chunk {
                first_index,
                blocks,
                duplicate_indexes,
            })),
            Err(e) => {
                self.done = true;
                self.error = None;
                self.pool.give(blocks);
                Some(Err(e))
            }
        }
    }
}

/// The sequential part of pass 2, on the calling thread: takes the rewritten chunks in file
/// order.
struct Collector<'a> {
    sink: &'a mut dyn RecordSink,
    info: &'a HeaderInfo,
    order: CoordinateOrder,
    libraries: &'a mut LibraryIdGenerator,
    summary: Pass2Summary,
    ctx: &'a RewriteContext<'a>,
}

impl Collector<'_> {
    fn collect(&mut self, rewritten: RewrittenChunk) -> Result<(), MarkDupError> {
        let RewrittenChunk {
            input,
            out,
            metrics,
            duplicates,
            written,
            removed,
            done,
            error,
        } = rewritten;
        // The sequential loop checks a record's coordinate order after reading it (a block too
        // short for its fields fails first) and before the rest of its work: so for the
        // records worked on, and the one with the worker's error.
        let checked = done + usize::from(error.is_some());
        for (k, block) in prefixed_blocks(&input.blocks).take(checked).enumerate() {
            if data_offset(block).is_none() {
                break; // the worker's error
            }
            let rec = bam::RecordRef::new(block).expect("data_offset checked the length");
            if let Err(e) = self.order.check(&rec, self.info) {
                // The records before it are written first, as the sequential loop writes them.
                if k < done {
                    let mut before = RewrittenChunk {
                        out: Vec::new(),
                        metrics: Vec::new(),
                        duplicates: 0,
                        written: 0,
                        removed: 0,
                        done: 0,
                        error: None,
                        input: Pass2Chunk {
                            first_index: input.first_index,
                            blocks: Vec::new(),
                            duplicate_indexes: Vec::new(),
                        },
                    };
                    rewrite_records(&input, k, self.ctx, &mut before);
                    debug_assert!(before.error.is_none() && before.done == k);
                    self.sink.write_blocks(&before.out)?;
                } else {
                    self.sink.write_blocks(&out)?;
                }
                return Err(e);
            }
        }
        self.sink.write_blocks(&out)?;
        if let Some(e) = error {
            return Err(e);
        }
        for m in &metrics {
            self.libraries.metrics_for(&m.library).merge(m);
        }
        self.summary.duplicates += duplicates;
        self.summary.records_written += written;
        self.summary.records_removed += removed;
        self.ctx.pool.give(input.blocks);
        self.ctx.pool.give(out);
        Ok(())
    }
}

/// The sequential output loop `write_marked_chunked` must equal: each record read, checked,
/// counted and written in turn.
#[cfg(test)]
fn write_marked_sequential<I>(
    source: OpenedInput,
    mut sink: Box<dyn RecordSink>,
    duplicate_indexes: I,
    libraries: &mut LibraryIdGenerator,
    header_changes: &HeaderChanges,
    edits: &RecordEdits,
    cancel: &CancelFlag,
) -> Result<Pass2Summary, MarkDupError>
where
    I: IntoIterator<Item = Result<i64, MarkDupError>>,
{
    use crate::cancel::CancelCheck;
    let OpenedInput {
        header,
        blocks: mut input,
    } = source;
    let written = (|| -> Result<Pass2Summary, MarkDupError> {
        let info = HeaderInfo::new(&header);
        let reference_lengths = reference_lengths(&header);
        let (out_header, chained) = output_header(&header, header_changes)?;
        sink.write_header(&out_header)?;
        let editor = Editor {
            edits: *edits,
            chained: chained.as_ref(),
            reference_lengths: &reference_lengths,
        };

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
        let mut out: Vec<u8> = Vec::new();
        let mut summary = Pass2Summary::default();
        let mut record_in_file_index: i64 = 0;
        let mut next_duplicate_index = next_index()?;

        while input.next_block(&mut block)? {
            cancel.check_every(record_in_file_index as u64)?;
            let data_start = data_offset(&block).ok_or_else(|| malformed(record_in_file_index))?;
            let rec = bam::RecordRef::new(&block).expect("data_offset checked the length");
            order.check(&rec, &info)?;

            let library = libraries.library_name(record::rg_tag(&rec)?);
            let facts = ReadFacts::of(&rec, &mut scratch)?;
            let metrics = libraries.metrics_for(&library);
            facts.add_read(metrics);

            if record_in_file_index > next_duplicate_index {
                next_duplicate_index = next_index()?;
            }
            let is_duplicate = record_in_file_index == next_duplicate_index;
            let mut flags = rec.flags();
            if is_duplicate {
                flags.insert(Flags::DUPLICATE);
                facts.add_duplicate(metrics);
                summary.duplicates += 1;
            } else {
                flags.remove(Flags::DUPLICATE);
            }
            record_in_file_index += 1;
            out.clear();
            if editor.write(&block, data_start, &rec, flags, is_duplicate, &mut out)? {
                sink.write_block(&out[4..])?;
                summary.records_written += 1;
            } else {
                summary.records_removed += 1;
            }
        }
        Ok(summary)
    })();
    match written {
        Ok(mut summary) => {
            summary.output_md5 = sink.finish()?;
            Ok(summary)
        }
        Err(e) => Err(sink.abandon(e)),
    }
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
    // CigarOperator.java:130-145: decoding the CG ops throws before any length check.
    record::check_cigar_codes(&payload).map_err(|c| format!("Unrecognized CigarOperator: {c}"))?;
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

    use std::fs::File;
    use std::path::Path;

    use noodles::sam::alignment::io::Write as _;
    use noodles::sam::header::record::value::map::header::tag as hd_key;

    const HEADER_SAM: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
@RG\tID:rg1\tSM:s1\tLB:lib1\n@PG\tID:pgA\tPN:aligner\n@CO\texisting\n";

    #[test]
    fn output_header_rewrites_hd_version_as_htsjdk_clone() {
        // SAMFileHeader.clone() -> SAMTextHeaderCodec.writeHDLine(false): VN = CURRENT_VERSION
        // first, the other @HD attributes kept in order; a header without @HD gets "@HD\tVN:1.6".
        for (input, first_line) in [
            (
                "@HD\tVN:1.4\tSO:coordinate\tGO:none\n@SQ\tSN:c\tLN:10\n",
                "@HD\tVN:1.6\tSO:coordinate\tGO:none",
            ),
            (
                "@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:c\tLN:10\n",
                "@HD\tVN:1.6\tSO:coordinate",
            ),
            ("@SQ\tSN:c\tLN:10\n", "@HD\tVN:1.6"),
        ] {
            let header: sam::Header = input.parse().unwrap();
            let run_dates = ReadGroupRunDates::from_header(&header).unwrap();
            let program = ProgramInfo {
                record_id: None,
                name: "MarkDuplicates",
                version: "1",
                command_line: "",
            };
            let changes = HeaderChanges {
                run_dates: &run_dates,
                pg_ids_seen: &[],
                program: &program,
                comments: &[],
                sort_order: None,
            };
            let (out, _) = output_header(&header, &changes).unwrap();
            let mut w = sam::io::Writer::new(Vec::new());
            w.write_header(&out).unwrap();
            let text = String::from_utf8(w.into_inner()).unwrap();
            assert_eq!(text.lines().next().unwrap(), first_line);
        }
    }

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
        let sink = crate::output::create_sink(
            File::create(&output).unwrap(),
            crate::output::OutputFormat::Bam,
            None,
            None,
            crate::threads::Threads::available(),
            &crate::cancel::CancelFlag::new(),
        )
        .unwrap();
        let summary = write_marked(
            crate::input::open_input(
                input,
                crate::input::InputFormat::Bam,
                None,
                crate::threads::Threads::available(),
                &crate::cancel::CancelFlag::new(),
            )
            .unwrap(),
            sink,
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
            crate::threads::Threads::available(),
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
                output_md5: None,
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
    fn write_refuses_cigar_op_9_unless_removed() {
        // 1M2B1M: op 9 is not a CigarOperator htsjdk can encode.
        let mut b = block(&[(0, 1), (9, 2), (0, 1)], 2);
        b[14..16].copy_from_slice(&0x4u16.to_le_bytes());
        b.extend_from_slice(&[0x11, 30, 30]); // SEQ "AA", QUAL
        let rec = bam::RecordRef::new(&b).unwrap();
        let data_start = crate::input::data_offset(&b).unwrap();
        let editor = |remove_duplicates| Editor {
            edits: RecordEdits {
                remove_duplicates,
                ..RecordEdits::default()
            },
            chained: None,
            reference_lengths: &[],
        };
        let mut out = Vec::new();
        let e = editor(false)
            .write(&b, data_start, &rec, rec.flags(), false, &mut out)
            .unwrap_err();
        assert!(
            e.to_string().contains("Unrecognized CigarOperator: 9"),
            "{e}"
        );
        assert!(out.is_empty());
        assert!(!editor(true)
            .write(&b, data_start, &rec, rec.flags(), true, &mut out)
            .unwrap());
    }

    #[test]
    fn write_ignores_junk_cg_on_ordinary_cigar_but_refuses_it_on_sentinel() {
        // htsjdk decodes CG only for a sentinel CIGAR (BAMRecord.java:278-279): on 2M the tag
        // is an ordinary attribute, whatever its codes.
        let junk = cg(&[(9, 1), (0, 1)], true);
        let write = |ops: &[(u32, u32)]| {
            let mut b = block(ops, 2);
            b.extend_from_slice(&[0x11, 30, 30]); // SEQ "AA", QUAL
            let data_start = crate::input::data_offset(&b).unwrap();
            b.extend_from_slice(&junk);
            let rec = bam::RecordRef::new(&b).unwrap();
            let editor = Editor {
                edits: RecordEdits::default(),
                chained: None,
                reference_lengths: &[],
            };
            let mut out = Vec::new();
            editor.write(&b, data_start, &rec, rec.flags(), false, &mut out)
        };
        assert!(write(&[(0, 2)]).unwrap());
        // A sentinel CIGAR does decode CG: op 9 fails, with the same message.
        let e = write(&[(4, 2), (3, 1)]).unwrap_err();
        assert!(
            e.to_string().contains("Unrecognized CigarOperator: 9"),
            "{e}"
        );
    }

    // ---- Chunked (parallel) pass 2 against the sequential loop ----

    use std::sync::{Arc, Mutex};

    use crate::args::FlowArgs;
    use crate::input::InputFormat;
    use crate::metrics::FlowDuplicationMetrics;
    use crate::threads::Threads;

    /// Everything a pass-2 run handed its sink.
    #[derive(Debug, Default, PartialEq)]
    struct Recorded {
        header: Option<sam::Header>,
        /// Every record written, `block_size`-prefixed, in order.
        records: Vec<u8>,
        finished: bool,
        abandoned: bool,
    }

    /// A sink that keeps what it is given.
    struct RecordingSink(Arc<Mutex<Recorded>>);

    impl RecordSink for RecordingSink {
        fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError> {
            let mut r = self.0.lock().unwrap();
            assert!(r.header.is_none() && r.records.is_empty());
            r.header = Some(header.clone());
            Ok(())
        }

        fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError> {
            let mut r = self.0.lock().unwrap();
            r.records
                .extend_from_slice(&(block.len() as u32).to_le_bytes());
            r.records.extend_from_slice(block);
            Ok(())
        }

        fn write_blocks(&mut self, prefixed: &[u8]) -> Result<(), MarkDupError> {
            self.0.lock().unwrap().records.extend_from_slice(prefixed);
            Ok(())
        }

        fn finish(self: Box<Self>) -> Result<Option<String>, MarkDupError> {
            self.0.lock().unwrap().finished = true;
            Ok(None)
        }

        fn abandon(self: Box<Self>, error: MarkDupError) -> MarkDupError {
            self.0.lock().unwrap().abandoned = true;
            error
        }
    }

    /// How pass 2 runs: the sequential loop, or in chunks of `chunk` records on `threads`
    /// threads.
    #[derive(Debug, Clone, Copy)]
    enum Mode {
        Sequential,
        Chunked { chunk: usize, threads: usize },
    }

    /// What a pass-2 run gave: the sink's view, and the summary and metrics or the error.
    #[derive(Debug, PartialEq)]
    struct Pass2Run {
        sink: Recorded,
        result: Result<(Pass2Summary, Vec<FlowDuplicationMetrics>), String>,
    }

    fn run_pass2(
        input: &Path,
        duplicates: &[i64],
        pg_ids_seen: &[Option<String>],
        (program, edits): &(ProgramInfo, RecordEdits),
        mode: Mode,
    ) -> Pass2Run {
        let cancel = CancelFlag::new();
        let threads = match mode {
            Mode::Sequential => Threads::ONE,
            Mode::Chunked { threads, .. } => Threads::new(threads).unwrap(),
        };
        let source =
            crate::input::open_input(input, InputFormat::Bam, None, threads, &cancel).unwrap();
        let run_dates = ReadGroupRunDates::from_header(&source.header).unwrap();
        let mut libraries =
            LibraryIdGenerator::new(&HeaderInfo::new(&source.header).library_pairs());
        let recorded = Arc::new(Mutex::new(Recorded::default()));
        let sink = Box::new(RecordingSink(Arc::clone(&recorded)));
        let comments = ["c1".to_string()];
        let header_changes = HeaderChanges {
            run_dates: &run_dates,
            pg_ids_seen: if program.record_id.is_some() {
                pg_ids_seen
            } else {
                &[]
            },
            program,
            comments: &comments,
            sort_order: None,
        };
        let indexes = duplicates.iter().map(|&i| Ok(i));
        let result = match mode {
            Mode::Sequential => write_marked_sequential(
                source,
                sink,
                indexes,
                &mut libraries,
                &header_changes,
                edits,
                &cancel,
            ),
            Mode::Chunked { chunk, .. } => write_marked_chunked(
                source,
                sink,
                indexes,
                &mut libraries,
                &header_changes,
                edits,
                threads,
                &cancel,
                chunk,
            ),
        };
        let result = result
            .map(|s| (s, libraries.into_metrics()))
            .map_err(|e| e.to_string());
        let sink = std::mem::take(&mut *recorded.lock().unwrap());
        Pass2Run { sink, result }
    }

    /// The option sets that change what pass 2 does to records.
    fn edit_variants() -> Vec<(ProgramInfo<'static>, RecordEdits)> {
        let edits = RecordEdits::default();
        vec![
            (default_program(), edits),
            (
                default_program(),
                RecordEdits {
                    remove_duplicates: true,
                    ..edits
                },
            ),
            (
                default_program(),
                RecordEdits {
                    tagging_policy: TaggingPolicy::All,
                    clear_dt: false,
                    ..edits
                },
            ),
            (
                default_program(),
                RecordEdits {
                    add_pg_tag_to_reads: false,
                    tagging_policy: TaggingPolicy::All,
                    ..edits
                },
            ),
            (
                ProgramInfo {
                    record_id: None,
                    ..default_program()
                },
                RecordEdits {
                    remove_duplicates: true,
                    tagging_policy: TaggingPolicy::All,
                    ..edits
                },
            ),
        ]
    }

    fn golden_inputs() -> Vec<std::path::PathBuf> {
        let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/golden/markdup");
        let mut v: Vec<_> = std::fs::read_dir(dir)
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| p.to_string_lossy().ends_with(".sorted.bam"))
            .collect();
        v.sort();
        v
    }

    fn record_count(input: &Path) -> i64 {
        let mut r = bam::io::Reader::new(File::open(input).unwrap());
        r.read_header().unwrap();
        r.records().count() as i64
    }

    /// Pass 1 and the duplicate sets with the wgsextract arguments: the duplicate indexes and
    /// the `PG` values seen. None if pass 1 fails on `input`.
    fn real_duplicates(input: &Path) -> Option<(Vec<i64>, Vec<Option<String>>)> {
        let cancel = CancelFlag::new();
        let mut args = crate::MarkDupArgs::new(input.into(), "unused".into(), "unused".into());
        args.flow = FlowArgs {
            use_end_in_unpaired_reads: true,
            use_unpaired_clipped_end: true,
            ..FlowArgs::default()
        };
        args.threads = Threads::ONE;
        let source =
            crate::input::open_input(input, InputFormat::Bam, None, Threads::ONE, &cancel).ok()?;
        let pass1 = crate::pass1::build_read_ends(source, &args).ok()?;
        let mut sorter = crate::sorting::ExternalSorter::new(
            1_000_000,
            &[],
            i64::cmp as fn(&i64, &i64) -> std::cmp::Ordering,
        );
        crate::dupsets::generate_duplicate_indexes(pass1.fragments, &args.flow, &mut sorter)
            .ok()?;
        let indexes = sorter.finish().ok()?.collect::<Result<Vec<_>, _>>().ok()?;
        Some((indexes, pass1.pg_ids_seen))
    }

    /// Writes SAM text as a BAM.
    fn sam_to_bam(path: &Path, text: &str) {
        let mut r = sam::io::Reader::new(text.as_bytes());
        let h = r.read_header().unwrap();
        let mut w = bam::io::Writer::new(File::create(path).unwrap());
        w.write_header(&h).unwrap();
        for rec in r.record_bufs(&h) {
            w.write_alignment_record(&h, &rec.unwrap()).unwrap();
        }
        w.try_finish().unwrap();
    }

    /// A coordinate-sorted input of 9,000 placed records (three per position, unmapped placed
    /// ones, secondaries, both strands) with read groups of two libraries and one without `LB`,
    /// some without `RG`, three `PG` values and some `DT`, then 600 unplaced unmapped reads:
    /// several 4096-record chunks.
    fn synthetic_bam(path: &Path) {
        let mut text = String::from(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
@RG\tID:rg1\tSM:s\tLB:libA\n@RG\tID:rg2\tSM:s\tLB:libB\n@RG\tID:rg3\tSM:s\tLB:libA\n\
@RG\tID:rg4\tSM:s\n@PG\tID:pgA\tPN:a\n@PG\tID:pgB\tPN:b\n",
        );
        for i in 0..9_000 {
            let flag = match i % 13 {
                0 => 4,
                3 => 256,
                5 | 8 => 16,
                _ => 0,
            };
            let cigar = if flag == 4 { "*" } else { "10M" };
            let mut tags = String::new();
            if i % 9 != 4 {
                tags.push_str(&format!("\tRG:Z:rg{}", 1 + i % 4));
            }
            match i % 3 {
                0 => tags.push_str("\tPG:Z:pgA"),
                1 => tags.push_str("\tPG:Z:pgB"),
                _ => {}
            }
            if i % 5 == 0 {
                tags.push_str("\tDT:Z:SQ");
            }
            text.push_str(&format!(
                "r{i}\t{flag}\tchr1\t{}\t60\t{cigar}\t*\t0\t0\tACGTACGTAC\tIIIII#IIII{tags}\n",
                100 + i / 3
            ));
        }
        for i in 0..600 {
            text.push_str(&format!(
                "u{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg2\n"
            ));
        }
        sam_to_bam(path, &text);
    }

    /// Duplicate index streams for an input of `n` records besides the real one: every third
    /// record, one with repeated values and values past the end (the sequential loop takes one
    /// value per record), and every record.
    fn duplicate_patterns(n: i64, real: Vec<i64>) -> Vec<Vec<i64>> {
        let mut repeats = vec![0, 0, 1, 4, 4, 4, 5, 4095, 4096, 4096, 4097];
        repeats.extend([n - 2, n - 1, n - 1, n + 5]);
        repeats.retain(|&i| i >= 0);
        repeats.sort();
        vec![
            real,
            (0..n).filter(|i| i % 3 == 1).collect(),
            repeats,
            (0..n).collect(),
        ]
    }

    /// Every golden fixture and a several-chunk input, every option set that changes records,
    /// several duplicate index streams: pass 2 in chunks of 1, 3, 256 and 4096 records on 1 and 4
    /// threads gives the sink the same header and records, and the same summary and metrics (or
    /// the same error), as the sequential loop.
    #[test]
    fn rewrite_chunk_equals_sequential() {
        let dir = tempfile::tempdir().unwrap();
        let mut inputs = golden_inputs();
        assert!(inputs.len() >= 16, "{inputs:?}");
        let synthetic = dir.path().join("synthetic.bam");
        synthetic_bam(&synthetic);
        inputs.push(synthetic.clone());
        let variants = edit_variants();
        let mut compared = 0;
        for input in &inputs {
            let n = record_count(input);
            let (real, pg_ids_seen) = real_duplicates(input).unwrap_or_default();
            if input == &synthetic {
                assert!(real.len() > 500, "{}", real.len());
            }
            for duplicates in duplicate_patterns(n, real) {
                for variant in &variants {
                    let sequential =
                        run_pass2(input, &duplicates, &pg_ids_seen, variant, Mode::Sequential);
                    for chunk in [1, 3, PASS2_CHUNK, 4096] {
                        for threads in [1, 4] {
                            let mode = Mode::Chunked { chunk, threads };
                            let chunked =
                                run_pass2(input, &duplicates, &pg_ids_seen, variant, mode);
                            assert!(
                                chunked == sequential,
                                "{}: {mode:?} {:?} differs: {:?} vs {:?}",
                                input.display(),
                                variant.1,
                                chunked.result,
                                sequential.result,
                            );
                            compared += 1;
                        }
                    }
                }
            }
        }
        assert!(compared > 1000, "{compared}");
    }

    /// A record block: `name`, reference 0 at 0-based `pos`, `flag`, CIGAR `ops` (op, len),
    /// `l_seq` bases (code 1) with qualities 30, then the raw auxiliary data `aux`.
    fn record_block(
        name: &str,
        pos: i32,
        flag: u16,
        ops: &[(u32, u32)],
        l_seq: u32,
        aux: &[u8],
    ) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(&pos.to_le_bytes());
        b.push(name.len() as u8 + 1);
        b.push(60);
        b.extend_from_slice(&4680u16.to_le_bytes());
        b.extend_from_slice(&(ops.len() as u16).to_le_bytes());
        b.extend_from_slice(&flag.to_le_bytes());
        b.extend_from_slice(&l_seq.to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(name.as_bytes());
        b.push(0);
        for (op, len) in ops {
            b.extend_from_slice(&(len << 4 | op).to_le_bytes());
        }
        b.extend(std::iter::repeat_n(0x11u8, l_seq.div_ceil(2) as usize));
        b.extend(std::iter::repeat_n(30u8, l_seq as usize));
        b.extend_from_slice(aux);
        b
    }

    /// Writes record blocks as a BAM with one 100 kb reference.
    fn blocks_to_bam(path: &Path, blocks: &[Vec<u8>]) {
        use std::io::Write as _;
        let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n"
            .parse()
            .unwrap();
        let mut w = bam::io::Writer::new(File::create(path).unwrap());
        w.write_header(&header).unwrap();
        for b in blocks {
            let inner = w.get_mut();
            inner.write_all(&(b.len() as u32).to_le_bytes()).unwrap();
            inner.write_all(b).unwrap();
        }
        w.try_finish().unwrap();
    }

    /// The records of an input, cancelling `cancel` once `after` of them were read.
    struct CancellingBlocks {
        inner: Box<dyn RecordBlocks>,
        read: usize,
        after: usize,
        cancel: CancelFlag,
    }

    impl RecordBlocks for CancellingBlocks {
        fn next_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
            self.read += 1;
            if self.read == self.after {
                self.cancel.cancel();
            }
            self.inner.next_block(buf)
        }
    }

    /// Ctrl-C in the middle of pass 2: `Interrupted`, the sink abandoned (its temporary file
    /// is then removed by the run), with any chunk size and thread count.
    #[test]
    fn cancel_mid_pass2_is_interrupted() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("synthetic.bam");
        synthetic_bam(&input);
        for (chunk, threads) in [(PASS2_CHUNK, 1), (PASS2_CHUNK, 4), (3, 4), (4096, 2)] {
            let cancel = CancelFlag::new();
            let threads = Threads::new(threads).unwrap();
            let source =
                crate::input::open_input(&input, InputFormat::Bam, None, threads, &cancel).unwrap();
            let header = source.header.clone();
            let source = OpenedInput {
                header: source.header,
                blocks: Box::new(CancellingBlocks {
                    inner: source.blocks,
                    read: 0,
                    after: 5_000,
                    cancel: cancel.clone(),
                }),
            };
            let run_dates = ReadGroupRunDates::from_header(&header).unwrap();
            let mut libraries = LibraryIdGenerator::new(&HeaderInfo::new(&header).library_pairs());
            let recorded = Arc::new(Mutex::new(Recorded::default()));
            let program = default_program();
            let result = write_marked_chunked(
                source,
                Box::new(RecordingSink(Arc::clone(&recorded))),
                std::iter::empty(),
                &mut libraries,
                &HeaderChanges {
                    run_dates: &run_dates,
                    pg_ids_seen: &[],
                    program: &program,
                    comments: &[],
                    sort_order: None,
                },
                &RecordEdits::default(),
                threads,
                &cancel,
                chunk,
            );
            assert!(
                matches!(result, Err(MarkDupError::Interrupted)),
                "chunk {chunk}, {threads:?}: {result:?}"
            );
            let r = recorded.lock().unwrap();
            assert!(r.abandoned && !r.finished, "chunk {chunk}, {threads:?}");
        }
    }

    /// Faults pass 2 meets in a record, in the order the sequential loop meets them.
    #[derive(Debug, Clone, Copy, PartialEq)]
    enum Fault {
        /// A block too short for its fixed fields (before the order check).
        Malformed,
        /// Placed before the previous record (the order check).
        OutOfOrder,
        /// `RG` not a string (the library, after the order check).
        RgNotString,
        /// A long-CIGAR sentinel with a `CG` that is not an integer array (the tags).
        BadCg,
        /// Out of order and `RG` not a string: the order check comes first.
        OutOfOrderRgNotString,
    }

    /// 9,000 records at increasing positions with `faults` at their indexes.
    fn faulty_bam(path: &Path, faults: &[(usize, Fault)]) {
        let blocks: Vec<Vec<u8>> = (0..9_000)
            .map(|i| {
                let name = format!("f{i}");
                let pos = 1_000 + i as i32 / 2;
                let rg = b"RGZrg1\0".as_slice();
                match faults.iter().find(|(at, _)| *at == i).map(|(_, f)| *f) {
                    None => record_block(&name, pos, 0, &[(0, 10)], 10, rg),
                    Some(Fault::Malformed) => vec![0; 20],
                    Some(Fault::OutOfOrder) => record_block(&name, 5, 0, &[(0, 10)], 10, rg),
                    Some(Fault::RgNotString) => {
                        record_block(&name, pos, 0, &[(0, 10)], 10, b"RGi\x05\0\0\0")
                    }
                    Some(Fault::BadCg) => {
                        record_block(&name, pos, 0, &[(4, 10), (3, 5)], 10, b"CGZx\0")
                    }
                    Some(Fault::OutOfOrderRgNotString) => {
                        record_block(&name, 5, 0, &[(0, 10)], 10, b"RGi\x05\0\0\0")
                    }
                }
            })
            .collect();
        blocks_to_bam(path, &blocks);
    }

    /// Inputs with faults across chunk boundaries, alone and two together in either order:
    /// chunked pass 2 reports the error the sequential loop reports, after giving the sink the
    /// same records first (so a CRAM sink's earlier failure would still win, as it does
    /// sequentially), at every chunk size and thread count, with and without removed
    /// duplicates.
    #[test]
    fn chunked_errors_equal_sequential() {
        use Fault::*;
        let dir = tempfile::tempdir().unwrap();
        let cases: Vec<Vec<(usize, Fault)>> = vec![
            vec![(5_000, OutOfOrder)],
            vec![(4_096, BadCg)],
            vec![(4_097, RgNotString)],
            vec![(4_500, Malformed)],
            vec![(1, OutOfOrder), (2, Malformed)],
            vec![(4_999, OutOfOrder), (5_000, BadCg)],
            vec![(4_999, BadCg), (5_000, OutOfOrder)],
            vec![(4_100, OutOfOrder), (8_000, RgNotString)],
            vec![(4_100, RgNotString), (4_101, OutOfOrder)],
            vec![(5_000, OutOfOrderRgNotString)],
            vec![(5_000, Malformed), (5_001, OutOfOrder)],
            vec![(8_999, OutOfOrder)],
        ];
        let variants: Vec<_> = edit_variants().into_iter().take(2).collect();
        for (k, faults) in cases.iter().enumerate() {
            let input = dir.path().join(format!("faulty{k}.bam"));
            faulty_bam(&input, faults);
            let duplicates: Vec<i64> = (0..9_000).filter(|i| i % 3 == 1).collect();
            for (v, variant) in variants.iter().enumerate() {
                let sequential = run_pass2(&input, &duplicates, &[], variant, Mode::Sequential);
                // Removed duplicates are skipped before their CG is read: a removed BadCg
                // record is no error.
                if v == 0 {
                    assert!(sequential.result.is_err(), "{faults:?}");
                    assert!(sequential.sink.abandoned && !sequential.sink.finished);
                }
                for chunk in [1, 3, PASS2_CHUNK, 4096] {
                    for threads in [1, 4] {
                        let mode = Mode::Chunked { chunk, threads };
                        let chunked = run_pass2(&input, &duplicates, &[], variant, mode);
                        assert!(
                            chunked == sequential,
                            "{faults:?} {mode:?} {:?}: {:?} vs {:?} ({} vs {} bytes written)",
                            variant.1,
                            chunked.result,
                            sequential.result,
                            chunked.sink.records.len(),
                            sequential.sink.records.len(),
                        );
                    }
                }
            }
        }
    }
}
