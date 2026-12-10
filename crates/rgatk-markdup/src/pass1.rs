//! Pass 1: read the coordinate-sorted input and build sorted fragment read ends.
use std::cmp::Ordering;
use std::sync::Mutex;

use noodles::bam;

use crate::args::FlowArgs;
use crate::cancel::{CancelCheck, CancelFlag};
use crate::error::MarkDupError;
use crate::flow::{flow_duplicate_score, read_end_coordinate};
use crate::input::{data_offset, OpenedInput, RecordBlocks};
use crate::library::LibraryIdGenerator;
use crate::par::ordered_map;
use crate::read_ends::{compare_md, ReadEnds, F, R};
use crate::read_name::ReadNameParser;
use crate::record::{self, HeaderInfo, RecordScratch};
use crate::sorting::{ExternalSorter, SortedIter};
use crate::MarkDupArgs;

/// The read-end comparator as a nameable fn pointer.
pub type ReadEndsCmp = fn(&ReadEnds, &ReadEnds) -> Ordering;

pub struct Pass1 {
    /// Fragment read ends in `compare_md` order.
    pub fragments: SortedIter<ReadEnds, ReadEndsCmp>,
    /// `PG` values seen (None = record without `PG`), unique, in first-seen order.
    pub pg_ids_seen: Vec<Option<String>>,
    pub libraries: LibraryIdGenerator,
    /// Records processed before the first unplaced unmapped record.
    pub records_seen: u64,
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:475
/// (buildSortedReadEndLists, coordinate order, useBarcodes = false) with the flow-mode
/// buildReadEnds (MarkDuplicatesForFlowHelper.java:168 over MarkDuplicates.java:653).
///
/// Reads `source` (the input's header and record blocks); uses `args.flow`,
/// `max_read_ends_in_ram`, `tmp_dirs`, `threads`, `cancel` and `assume_coordinate_sorted`.
///
/// The header must say `SO:coordinate` unless `args.assume_coordinate_sorted` (Java fails later,
/// at picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:299, after reading the
/// input once). After the first unplaced unmapped record the rest of the file is scanned without
/// building ends or touching PG / library state; a mapped or placed record there is
/// `NotCoordinateSorted`, whatever order is assumed. `cancel` is polled every
/// `cancel::CHECK_INTERVAL` records (`Interrupted`).
///
/// The per-record work runs on `args.threads` threads in chunks of [`PASS1_CHUNK`] records;
/// the result, and the error of a bad input, are the same for any thread count
/// (`build_read_ends_chunked`).
pub fn build_read_ends(source: OpenedInput, args: &MarkDupArgs) -> Result<Pass1, MarkDupError> {
    build_read_ends_chunked(source, args, PASS1_CHUNK)
}

/// Records per chunk of pass-1 work handed to a worker thread.
pub const PASS1_CHUNK: usize = 4096;

/// `build_read_ends` in chunks of `chunk` records (tests use small chunks).
///
/// Chunks of the input go through `par::ordered_map` on `args.threads` threads. A worker
/// computes per record only what the record and the header decide (`analyse_chunk`): whether
/// pass 1 skips it, stops at it (the first unplaced unmapped record) or builds its read ends
/// (all fields but `library_id`, with the worker's own `ReadNameParser`, whose cache only
/// memoises), its `RG` and `PG` values, or its error. The calling thread then replays the
/// sequential loop over these in file order (`Collector`): the `PG` first-seen order, library
/// ids (`LibraryIdGenerator::library_id`, first come first numbered), the unplaced-unmapped
/// tail rule on the raw records, and the first error the sequential loop would raise. So the
/// read ends, `pg_ids_seen`, the library ids, `records_seen` and the error do not depend on the
/// thread count or the chunk size. With one thread nothing is started.
pub(crate) fn build_read_ends_chunked(
    source: OpenedInput,
    args: &MarkDupArgs,
    chunk: usize,
) -> Result<Pass1, MarkDupError> {
    let (flow, cancel) = (&args.flow, &args.cancel);
    let OpenedInput {
        header,
        blocks: input,
    } = source;
    let info = HeaderInfo::new(&header);
    if !args.assume_coordinate_sorted && info.sort_order() != Some(b"coordinate".as_slice()) {
        return Err(MarkDupError::NotCoordinateSorted {
            detail: format!(
                "header sort order is {}, expected coordinate",
                info.sort_order()
                    .map(|s| String::from_utf8_lossy(s).into_owned())
                    .unwrap_or_else(|| "unset".to_string())
            ),
        });
    }

    let pool = Pool::default();
    let mut collector = Collector {
        sorter: ExternalSorter::new(
            args.max_read_ends_in_ram,
            &args.tmp_dirs,
            compare_md as ReadEndsCmp,
        )
        .with_cancel(cancel.clone())
        .with_threads(args.threads),
        libraries: LibraryIdGenerator::new(&info.library_pairs()),
        pg_seen_raw: Vec::new(),
        pg_ids_seen: Vec::new(),
        index: 0,
        tail: None,
        cancel,
        pool: &pool,
    };
    let (info, pool) = (&info, &pool);
    ordered_map(
        args.threads,
        cancel,
        Chunks::new(input, chunk, pool),
        |chunk| analyse_chunk(chunk, info, flow, pool),
        |analysed| collector.collect(analysed),
    )?;

    let Collector {
        sorter,
        libraries,
        pg_ids_seen,
        index,
        ..
    } = collector;
    Ok(Pass1 {
        fragments: sorter.finish()?,
        pg_ids_seen,
        libraries,
        records_seen: index as u64,
    })
}

/// Consecutive record blocks of the input.
struct Chunk {
    /// File index of the first record.
    first: i64,
    data: Vec<u8>,
    /// Where each record's block ends in `data`.
    ends: Vec<usize>,
}

impl Chunk {
    fn len(&self) -> usize {
        self.ends.len()
    }

    fn block(&self, k: usize) -> &[u8] {
        let start = if k == 0 { 0 } else { self.ends[k - 1] };
        &self.data[start..self.ends[k]]
    }
}

/// Buffers of chunks and outcomes the collector is done with, for the next chunks. Allocating
/// them anew for every chunk made macOS's allocator keep hundreds of MB of freed large blocks
/// resident (peak RSS of the 10 Mb gate 90 MB → 400 MB).
#[derive(Default)]
struct Pool {
    chunks: Mutex<Vec<(Vec<u8>, Vec<usize>)>>,
    outcomes: Mutex<Vec<Vec<Outcome>>>,
}

impl Pool {
    /// Most buffers of each kind kept (more than `ordered_map` has in flight at 16 threads).
    const KEEP: usize = 40;

    fn chunk_buffers(&self) -> (Vec<u8>, Vec<usize>) {
        self.chunks.lock().expect("pool").pop().unwrap_or_default()
    }

    fn outcome_buffer(&self) -> Vec<Outcome> {
        self.outcomes
            .lock()
            .expect("pool")
            .pop()
            .unwrap_or_default()
    }

    /// Takes back a chunk's buffers (emptied).
    fn give(&self, chunk: Chunk, mut outcomes: Vec<Outcome>) {
        let Chunk {
            mut data, mut ends, ..
        } = chunk;
        data.clear();
        ends.clear();
        outcomes.clear();
        let mut chunks = self.chunks.lock().expect("pool");
        if chunks.len() < Self::KEEP {
            chunks.push((data, ends));
        }
        drop(chunks);
        let mut kept = self.outcomes.lock().expect("pool");
        if kept.len() < Self::KEEP {
            kept.push(outcomes);
        }
    }
}

/// The input's record blocks in chunks. An error reading the input comes after the chunk of the
/// records read before it, as the sequential loop would meet it.
struct Chunks<'p> {
    input: Box<dyn RecordBlocks>,
    size: usize,
    next_index: i64,
    block: Vec<u8>,
    pool: &'p Pool,
    error: Option<MarkDupError>,
    done: bool,
}

impl<'p> Chunks<'p> {
    fn new(input: Box<dyn RecordBlocks>, size: usize, pool: &'p Pool) -> Chunks<'p> {
        Chunks {
            input,
            size: size.max(1),
            next_index: 0,
            block: Vec::new(),
            pool,
            error: None,
            done: false,
        }
    }
}

impl Iterator for Chunks<'_> {
    type Item = Result<Chunk, MarkDupError>;

    fn next(&mut self) -> Option<Self::Item> {
        if let Some(e) = self.error.take() {
            return Some(Err(e));
        }
        if self.done {
            return None;
        }
        let (data, ends) = self.pool.chunk_buffers();
        let mut chunk = Chunk {
            first: self.next_index,
            data,
            ends,
        };
        while chunk.len() < self.size {
            match self.input.next_block(&mut self.block) {
                Ok(true) => {
                    chunk.data.extend_from_slice(&self.block);
                    chunk.ends.push(chunk.data.len());
                }
                Ok(false) => {
                    self.done = true;
                    break;
                }
                Err(e) => {
                    self.done = true;
                    if chunk.len() == 0 {
                        return Some(Err(e));
                    }
                    self.error = Some(e);
                    break;
                }
            }
        }
        if chunk.len() == 0 {
            return None;
        }
        self.next_index += chunk.len() as i64;
        Some(Ok(chunk))
    }
}

/// What pass 1 does with a record, as far as the record and the header decide it.
enum Step {
    /// Passed over: unmapped but placed, secondary or supplementary.
    Skip,
    /// The first unplaced unmapped record: the rest of the file is the tail.
    Tail,
    /// A primary mapped read: its read ends without `library_id`, and its `RG` (an index into
    /// `Analysed::rgs`).
    Ends(ReadEnds, u32),
}

struct Outcome {
    /// The record's `PG` value, an index into `Analysed::pgs`.
    pg: u32,
    step: Step,
}

/// A chunk worked on: the outcomes of its first records, up to and including the first `Tail`,
/// or up to the first record with an error.
struct Analysed {
    chunk: Chunk,
    outcomes: Vec<Outcome>,
    /// The error of the record after the outcomes.
    error: Option<MarkDupError>,
    /// Distinct `PG` values (raw bytes; None = no `PG`), in first-seen order.
    pgs: Vec<Option<Vec<u8>>>,
    /// Distinct `RG` values of the read ends, in first-seen order.
    rgs: Vec<Option<Vec<u8>>>,
}

/// A worker's part of pass 1: every record of `chunk` as the sequential loop sees it before the
/// tail, stopping at the first `Tail` or error.
fn analyse_chunk(chunk: Chunk, info: &HeaderInfo, flow: &FlowArgs, pool: &Pool) -> Analysed {
    let mut parser = ReadNameParser::new();
    let mut scratch = RecordScratch::new();
    let mut outcomes = pool.outcome_buffer();
    let mut error = None;
    let (mut pgs, mut rgs) = (Vec::new(), Vec::new());
    for k in 0..chunk.len() {
        let index = chunk.first + k as i64;
        let rec = (chunk.block(k), index);
        match analyse_record(
            rec,
            info,
            flow,
            &mut parser,
            &mut scratch,
            &mut pgs,
            &mut rgs,
        ) {
            Ok(outcome) => {
                let tail = matches!(outcome.step, Step::Tail);
                outcomes.push(outcome);
                if tail {
                    break;
                }
            }
            Err(e) => {
                error = Some(e);
                break;
            }
        }
    }
    Analysed {
        chunk,
        outcomes,
        error,
        pgs,
        rgs,
    }
}

/// One record (`block`, file index) of the sequential loop before the tail, without the state
/// it updates. Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:475
/// (the per-record part of buildSortedReadEndLists).
fn analyse_record(
    (block, index): (&[u8], i64),
    info: &HeaderInfo,
    flow: &FlowArgs,
    parser: &mut ReadNameParser,
    scratch: &mut RecordScratch,
    pgs: &mut Vec<Option<Vec<u8>>>,
    rgs: &mut Vec<Option<Vec<u8>>>,
) -> Result<Outcome, MarkDupError> {
    let rec = record_ref(block, index)?;
    // pgIdsSeen.add(rec.getStringAttribute("PG")) for every record, before the break.
    let pg = intern(pgs, record::pg_tag_bytes(&rec)?);
    let flags = rec.flags();
    let step = if flags.is_unmapped() {
        if record::reference_index(&rec)? == -1 {
            // Unmapped reads with no coordinate: nothing more for pass 1 (coordinate order).
            Step::Tail
        } else {
            // Unmapped but placed with the mapped reads: skip.
            Step::Skip
        }
    } else if !(flags.is_secondary() || flags.is_supplementary()) {
        let (ends, rg) = build_flow_read_ends(&rec, info, index, flow, parser, scratch)?;
        Step::Ends(ends, intern(rgs, rg))
    } else {
        Step::Skip
    };
    Ok(Outcome { pg, step })
}

/// The index of `value` in `list`, added at the end if new.
fn intern(list: &mut Vec<Option<Vec<u8>>>, value: Option<&[u8]>) -> u32 {
    let i = match list.iter().position(|v| v.as_deref() == value) {
        Some(i) => i,
        None => {
            list.push(value.map(<[u8]>::to_vec));
            list.len() - 1
        }
    };
    i as u32
}

/// The sequential part of pass 1, on the calling thread: replays the loop over the analysed
/// chunks in file order.
struct Collector<'a> {
    sorter: ExternalSorter<ReadEnds, ReadEndsCmp>,
    libraries: LibraryIdGenerator,
    // HashSet in Java; kept unique in first-seen order (raw bytes; latin-1 decoding is injective).
    pg_seen_raw: Vec<Option<Vec<u8>>>,
    pg_ids_seen: Vec<Option<String>>,
    /// Records before the tail: the file index of the next record until the tail is reached.
    index: i64,
    /// Once the tail is reached: its records checked so far.
    tail: Option<u64>,
    cancel: &'a CancelFlag,
    pool: &'a Pool,
}

impl Collector<'_> {
    fn collect(&mut self, analysed: Analysed) -> Result<(), MarkDupError> {
        let Analysed {
            chunk,
            mut outcomes,
            error,
            pgs,
            rgs,
        } = analysed;
        self.replay(&chunk, &mut outcomes, error, &pgs, &rgs)?;
        self.pool.give(chunk, outcomes);
        Ok(())
    }

    /// The sequential loop over one analysed chunk (see `Analysed`).
    fn replay(
        &mut self,
        chunk: &Chunk,
        outcomes: &mut Vec<Outcome>,
        error: Option<MarkDupError>,
        pgs: &[Option<Vec<u8>>],
        rgs: &[Option<Vec<u8>>],
    ) -> Result<(), MarkDupError> {
        let mut done = 0;
        if self.tail.is_none() {
            let mut pg_noted = vec![false; pgs.len()];
            let mut library_ids: Vec<Option<i16>> = vec![None; rgs.len()];
            for outcome in outcomes.drain(..) {
                self.cancel.check_every(self.index as u64)?;
                done += 1;
                let pg = outcome.pg as usize;
                if !pg_noted[pg] {
                    pg_noted[pg] = true;
                    let raw = pgs[pg].as_deref();
                    if !self.pg_seen_raw.iter().any(|s| s.as_deref() == raw) {
                        self.pg_seen_raw.push(raw.map(<[u8]>::to_vec));
                        self.pg_ids_seen.push(raw.map(record::latin1));
                    }
                }
                match outcome.step {
                    Step::Skip => {}
                    Step::Tail => {
                        self.tail = Some(0);
                        break;
                    }
                    Step::Ends(mut ends, rg) => {
                        let rg = rg as usize;
                        let libraries = &mut self.libraries;
                        ends.library_id = *library_ids[rg]
                            .get_or_insert_with(|| libraries.library_id(rgs[rg].as_deref()));
                        self.sorter.add(ends)?;
                    }
                }
                self.index += 1;
            }
            if self.tail.is_none() {
                // The worker stopped early only at an error, which comes next in file order.
                return match error {
                    Some(e) => Err(e),
                    None => {
                        debug_assert_eq!(done, chunk.len());
                        Ok(())
                    }
                };
            }
        }
        // After the first unplaced unmapped record: the rest must be unplaced unmapped too.
        let tail = self.tail.as_mut().expect("the tail was reached");
        for k in done..chunk.len() {
            self.cancel.check_every(*tail)?;
            let rec = record_ref(chunk.block(k), self.index + *tail as i64)?;
            *tail += 1;
            if !rec.flags().is_unmapped() || record::reference_index(&rec)? != -1 {
                return Err(MarkDupError::NotCoordinateSorted {
                    detail: format!(
                        "record {} follows the unplaced unmapped reads",
                        String::from_utf8_lossy(record::read_name(&rec))
                    ),
                });
            }
        }
        Ok(())
    }
}

/// A record block as a `bam::RecordRef`, after checking its fixed fields fit (record number
/// `index` in the error).
fn record_ref(block: &[u8], index: i64) -> Result<bam::RecordRef<'_>, MarkDupError> {
    data_offset(block)
        .and_then(|_| bam::RecordRef::new(block))
        .ok_or_else(|| MarkDupError::Bam(format!("malformed BAM record #{index}")))
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:168
/// (buildReadEnds) over picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:653,
/// without `libraryId`: the caller sets it from the returned `RG` value, in file order
/// (`libraryIdGenerator.getLibraryId` has no error and no other effect, so where it runs among
/// this function's steps does not matter).
fn build_flow_read_ends<'r>(
    rec: &'r bam::RecordRef<'_>,
    info: &HeaderInfo,
    index: i64,
    flow: &FlowArgs,
    parser: &mut ReadNameParser,
    scratch: &mut RecordScratch,
) -> Result<(ReadEnds, Option<&'r [u8]>), MarkDupError> {
    // --- MarkDuplicates.buildReadEnds ---
    let flags = rec.flags();
    let rg = record::rg_tag(rec)?;
    let r = scratch.flow_read(rec, info)?;
    let mut ends = ReadEnds {
        read1_reference_index: record::reference_index(rec)?,
        read1_coordinate: if r.reverse {
            r.unclipped_end
        } else {
            r.unclipped_start
        },
        orientation: if r.reverse { R } else { F },
        read1_index_in_file: index,
        ..Default::default()
    };
    // The base DuplicateScoringStrategy score is computed here in Java (no side effects) and
    // overwritten by the flow score below; skipped.
    let paired_with_mapped_mate = flags.is_segmented() && !flags.is_mate_unmapped();
    if paired_with_mapped_mate {
        ends.read2_reference_index = record::mate_reference_index(rec)?;
    }
    if parser.add_location_information(r.name, &mut ends) {
        ends.read_group = info.read_group_index(rg);
    }

    // --- flow-mode adjustments ---
    if paired_with_mapped_mate {
        return Err(MarkDupError::PairedReadInFlowMode {
            read: record::describe(rec, info)?,
        });
    }
    ends.read1_coordinate = read_end_coordinate(&r, !r.reverse, true, flow)?;
    if flow.use_end_in_unpaired_reads {
        ends.read2_coordinate = read_end_coordinate(&r, r.reverse, false, flow)?;
    }
    ends.score = flow_duplicate_score(&r, ends.read2_coordinate, flow)?;
    Ok((ends, rg))
}

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    use noodles::sam::alignment::io::Write as _;
    use noodles::{bam, sam};

    use super::*;
    use crate::cancel::CancelFlag;
    use crate::input::{open_input, InputFormat};
    use crate::threads::Threads;

    fn golden_dir() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/golden/markdup")
    }

    fn wgse() -> FlowArgs {
        FlowArgs {
            use_end_in_unpaired_reads: true,
            use_unpaired_clipped_end: true,
            unpaired_end_uncertainty: 0,
            ..Default::default()
        }
    }

    /// Writes SAM text as a BAM in `dir`.
    fn sam_to_bam(dir: &Path, name: &str, text: &str) -> PathBuf {
        let mut r = sam::io::Reader::new(text.as_bytes());
        let h = r.read_header().unwrap();
        let p = dir.join(name);
        let mut w = bam::io::Writer::new(std::fs::File::create(&p).unwrap());
        w.write_header(&h).unwrap();
        for rec in r.record_bufs(&h) {
            w.write_alignment_record(&h, &rec.unwrap()).unwrap();
        }
        w.try_finish().unwrap();
        p
    }

    const HDR: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
@SQ\tSN:chr2\tLN:100000\n@RG\tID:rg1\tSM:s\tLB:lib1\tFO:TGCA\n@RG\tID:rg2\tSM:s\tLB:lib2\n\
@RG\tID:rg3\tSM:s\n@RG\tID:rg4\tSM:s\tLB:lib1\n";

    /// A SAM line with 10 bases; `qual` `*` or 10 qualities; `tags` tab-separated.
    fn line(name: &str, flag: u16, at: (&str, u32), cigar: &str, qual: &str, tags: &str) -> String {
        let (rname, pos) = at;
        let mut l =
            format!("{name}\t{flag}\t{rname}\t{pos}\t60\t{cigar}\t*\t0\t0\tACGTACGTAC\t{qual}");
        if !tags.is_empty() {
            l.push('\t');
            l.push_str(tags);
        }
        l.push('\n');
        l
    }

    fn tags(rg: Option<&str>, pg: Option<&str>, extra: &str) -> String {
        let mut v: Vec<String> = Vec::new();
        if let Some(rg) = rg {
            v.push(format!("RG:Z:{rg}"));
        }
        if let Some(pg) = pg {
            v.push(format!("PG:Z:{pg}"));
        }
        if !extra.is_empty() {
            v.push(extra.to_string());
        }
        v.join("\t")
    }

    /// 90 placed records mixing primary, reverse, secondary, supplementary, placed unmapped and
    /// duplicate-flagged reads, read groups of four libraries (one not in the header, one
    /// without LB), `PG` ids appearing over time, parseable and repeated read names, clips and
    /// `tm` tags; then six unplaced unmapped reads with new `PG` ids.
    fn synthetic_sam() -> String {
        let mut s = HDR.to_string();
        for i in 0..90u32 {
            let flag = [0u16, 16, 256, 0, 2048 | 16, 4, 1024][i as usize % 7];
            let rname = if i < 60 { "chr1" } else { "chr2" };
            let pos = 100 + (i % 60) * 3;
            let rg = [
                Some("rg2"),
                Some("rg1"),
                None,
                Some("rg3"),
                Some("rg4"),
                Some("nope"),
            ][(i as usize * 5 / 7) % 6];
            let pg = match i % 5 {
                0 => None,
                1 => Some("pgA".to_string()),
                _ => Some(format!("pg{}", i / 10)),
            };
            let name = match i % 3 {
                0 => format!("H:R:{}:{i}:{}", i % 4, i * 2),
                1 => format!("H:R:{}:{}:{}", (i - 1) % 4, i - 1, (i - 1) * 2),
                _ => format!("plain{i}"),
            };
            let tm = match i % 8 {
                0 => "tm:Z:A",
                4 => "tm:Z:Q",
                _ => "",
            };
            let cigar = if flag & 4 != 0 {
                "*"
            } else if i % 4 == 0 {
                "2S8M"
            } else {
                "10M"
            };
            s.push_str(&line(
                &name,
                flag,
                (rname, pos),
                cigar,
                "IIIIIIIIII",
                &tags(rg, pg.as_deref(), tm),
            ));
        }
        for i in 0..6 {
            s.push_str(&line(
                &format!("u{i}"),
                4,
                ("*", 0),
                "*",
                "IIIIIIIIII",
                &tags(Some("rg1"), Some(&format!("pgTail{i}")), ""),
            ));
        }
        s
    }

    /// What pass 1 gives: fragments in order, `PG` ids, library ids, records seen; or the error.
    type Summary = Result<(Vec<ReadEnds>, Vec<Option<String>>, Vec<(i16, String)>, u64), String>;

    fn summary(input: &Path, flow: &FlowArgs, n: usize, chunk: usize, in_ram: usize) -> Summary {
        let tmp = tempfile::tempdir().unwrap();
        let args = MarkDupArgs {
            flow: flow.clone(),
            max_read_ends_in_ram: in_ram,
            tmp_dirs: vec![tmp.path().to_path_buf()],
            threads: Threads::new(n).unwrap(),
            ..MarkDupArgs::new(input.to_path_buf(), PathBuf::new(), PathBuf::new())
        };
        let cancel = CancelFlag::new();
        let run = || -> Result<_, MarkDupError> {
            let source = open_input(input, InputFormat::Bam, None, args.threads, &cancel)?;
            let p = build_read_ends_chunked(source, &args, chunk)?;
            let fragments = p.fragments.collect::<Result<Vec<_>, _>>()?;
            Ok((
                fragments,
                p.pg_ids_seen,
                p.libraries.assigned_ids(),
                p.records_seen,
            ))
        };
        let out = run().map_err(|e| e.to_string());
        assert_eq!(std::fs::read_dir(tmp.path()).unwrap().count(), 0);
        out
    }

    /// Every golden fixture (two flow argument sets) and the synthetic input give what one thread
    /// gives in default chunks, at 1, 3 and 8 threads, in chunks of 3 records and the default,
    /// with and without read-end spills.
    #[test]
    fn pass1_identical_across_threads() {
        let dir = tempfile::tempdir().unwrap();
        let mut inputs: Vec<PathBuf> = std::fs::read_dir(golden_dir())
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| p.to_string_lossy().ends_with(".sorted.bam"))
            .collect();
        inputs.sort();
        assert!(inputs.len() >= 16, "{inputs:?}");
        inputs.push(sam_to_bam(dir.path(), "synthetic.bam", &synthetic_sam()));
        let mut ok = 0;
        for input in &inputs {
            for flow in [wgse(), FlowArgs::default()] {
                let one = summary(input, &flow, 1, PASS1_CHUNK, 1_000_000);
                ok += one.is_ok() as usize;
                for n in [1, 3, 8] {
                    for chunk in [3, PASS1_CHUNK] {
                        for in_ram in [1_000_000, 4] {
                            let got = summary(input, &flow, n, chunk, in_ram);
                            assert!(
                                got == one,
                                "{}: {n} threads, chunk {chunk}, {in_ram} in RAM: {got:?}\n\
                                 one thread: {one:?}",
                                input.display()
                            );
                        }
                    }
                }
            }
        }
        assert!(ok >= 28, "{ok}");
        let synthetic = summary(inputs.last().unwrap(), &wgse(), 1, PASS1_CHUNK, 1_000_000);
        let (fragments, pgs, libraries, seen) = synthetic.unwrap();
        assert_eq!(seen, 90);
        assert!(fragments.len() > 40, "{}", fragments.len());
        assert_eq!(pgs.len(), 2 + 9 + 1, "{pgs:?}");
        assert_eq!(libraries.len(), 3, "{libraries:?}");
    }

    /// New `PG` ids and libraries first seen at and around chunk boundaries keep their file
    /// order; secondary reads see `PG` but assign no library; the first unplaced read's `PG` is
    /// seen, later ones not.
    #[test]
    fn pg_and_library_order_across_chunk_boundary() {
        let dir = tempfile::tempdir().unwrap();
        let q = "IIIIIIIIII";
        let text = [
            line(
                "r0",
                0,
                ("chr1", 100),
                "10M",
                q,
                &tags(Some("rg2"), Some("pgB"), ""),
            ),
            line(
                "r1",
                256,
                ("chr1", 101),
                "10M",
                q,
                &tags(Some("rg3"), None, ""),
            ),
            line(
                "r2",
                0,
                ("chr1", 102),
                "10M",
                q,
                &tags(Some("rg1"), Some("pgA"), ""),
            ),
            line(
                "r3",
                16,
                ("chr1", 103),
                "10M",
                q,
                &tags(Some("rg3"), Some("pgC"), ""),
            ),
            line(
                "r4",
                0,
                ("chr1", 104),
                "10M",
                q,
                &tags(Some("rg4"), Some("pgB"), ""),
            ),
            line(
                "r5",
                0,
                ("chr1", 105),
                "10M",
                q,
                &tags(None, Some("pgD"), ""),
            ),
            line(
                "u0",
                4,
                ("*", 0),
                "*",
                q,
                &tags(Some("rg2"), Some("pgE"), ""),
            ),
            line(
                "u1",
                4,
                ("*", 0),
                "*",
                q,
                &tags(Some("rg2"), Some("pgF"), ""),
            ),
        ]
        .concat();
        let p = sam_to_bam(dir.path(), "t.bam", &format!("{HDR}{text}"));
        let some = |s: &str| Some(s.to_string());
        for n in [1, 3, 8] {
            for chunk in [1, 2, 3, 4, 5, PASS1_CHUNK] {
                let (fragments, pgs, libraries, seen) =
                    summary(&p, &wgse(), n, chunk, 1_000_000).unwrap();
                let mut ids: Vec<(i64, i16)> = fragments
                    .iter()
                    .map(|e| (e.read1_index_in_file, e.library_id))
                    .collect();
                ids.sort();
                assert_eq!(ids, [(0, 1), (2, 2), (3, 3), (4, 2), (5, 3)], "{n}/{chunk}");
                assert_eq!(
                    pgs,
                    [
                        some("pgB"),
                        None,
                        some("pgA"),
                        some("pgC"),
                        some("pgD"),
                        some("pgE")
                    ]
                );
                assert_eq!(
                    libraries,
                    [
                        (1, "lib2".to_string()),
                        (2, "lib1".to_string()),
                        (3, "Unknown Library".to_string())
                    ]
                );
                assert_eq!(seen, 6);
            }
        }
    }

    /// The error is the one the sequential loop raises first, whatever the threads and chunks:
    /// a mapped read without qualities after the unplaced reads is `NotCoordinateSorted` (pass 1
    /// would never build its ends), one before them is `MissingQualities`, and an earlier bad
    /// record wins over a later one.
    #[test]
    fn error_parity_after_unmapped_tail() {
        let dir = tempfile::tempdir().unwrap();
        let q = "IIIIIIIIII";
        let ok = |i: u32| line(&format!("r{i}"), 0, ("chr1", 100 + i), "10M", q, "RG:Z:rg1");
        let noqual = |name: &str| line(name, 0, ("chr1", 900), "10M", "*", "RG:Z:rg1");
        let unplaced = |i: u32| line(&format!("u{i}"), 4, ("*", 0), "*", q, "RG:Z:rg1");
        let cases: Vec<(String, &str)> = vec![
            (
                [ok(0), unplaced(0), noqual("late")].concat(),
                "record late follows the unplaced unmapped reads",
            ),
            (
                [
                    ok(0),
                    ok(1),
                    ok(2),
                    unplaced(0),
                    unplaced(1),
                    unplaced(2),
                    noqual("late"),
                ]
                .concat(),
                "record late follows the unplaced unmapped reads",
            ),
            (
                [
                    ok(0),
                    unplaced(0),
                    unplaced(1),
                    noqual("late"),
                    noqual("later"),
                ]
                .concat(),
                "record late follows the unplaced unmapped reads",
            ),
            (
                [ok(0), noqual("early"), ok(1), unplaced(0), noqual("late")].concat(),
                "MissingQualities",
            ),
            (
                [
                    ok(0),
                    ok(1),
                    ok(2),
                    ok(3),
                    noqual("early"),
                    noqual("second"),
                ]
                .concat(),
                "MissingQualities",
            ),
        ];
        for (k, (records, want)) in cases.iter().enumerate() {
            let p = sam_to_bam(dir.path(), &format!("e{k}.bam"), &format!("{HDR}{records}"));
            let one = summary(&p, &wgse(), 1, PASS1_CHUNK, 1_000_000);
            let err = one.clone().expect_err("must fail");
            if *want == "MissingQualities" {
                assert!(err.contains("early"), "case {k}: {err}");
            } else {
                assert!(err.contains(want), "case {k}: {err}");
            }
            for n in [1, 3, 8] {
                for chunk in [1, 2, 3, 4, PASS1_CHUNK] {
                    assert_eq!(
                        summary(&p, &wgse(), n, chunk, 1_000_000),
                        one,
                        "case {k}, {n} threads, chunk {chunk}"
                    );
                }
            }
        }
    }
}
