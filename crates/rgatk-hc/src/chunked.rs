// Ported from GATK 4.6.2.0 AssemblyRegionIterator.java, IntervalAlignmentContextIterator.java, LocusIteratorByState.java and PushToPullIterator.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The chunked reader: [`find_regions`](crate::find_regions) on a reader thread whose
//! per-position work (the locus pileups and `isActive`) runs on the run's workers, in chunks of
//! interval positions ([`crate::activity_chunk`], pushed as side jobs,
//! [`crate::par::SideJobs`]). It hands out the same regions, with the same reads and indices,
//! makes the same downsampler draws and fails with the same error at the same point in region
//! order as the sequential reader, which stays the one-thread path and the oracle.
//!
//! # The reader loop
//!
//! Per shard, the reader drives a [`ReadFront`] instead of the pull chain: it submits the
//! filtered reads to the downsampler in input order, and the front says at which point of the
//! sequential reader's loop each submit happens ([`ReadFront::next_submit`]) and where a
//! malformed read is collected. Arrived reads go to the region loader's cache (all of them) and
//! to the reads that later chunks may need (the good ones). Then:
//!
//! - **Chunks.** The interval positions are cut into chunks `[a, b)` of [`Chunking::positions`],
//!   cut at interval ends, holding the good reads with `start < b` and `end ≥ a` in arrival
//!   order. A chunk is closed once every read starting before `b` has arrived
//!   ([`ReadFront::final_before`]) and `b` is within the (test-capped) reference; a shorter one is
//!   closed when the reader can read no further (the input is done, or stopped at an error) or a
//!   run-ahead bound is reached. At most [`Chunking::chunks_in_flight`] are in flight.
//! - **The gate.** The cutter ([`crate::regions::Cutter`]) runs iteration `q` (the reference
//!   check, the chunk result, the profile, the cutting and the loads, which hand regions to the
//!   sink) once nothing the sequential reader does at or before `q` is still unknown: when `q`
//!   is before the next submit's iteration, or the input is done, or the first error is at `q`
//!   and before the next submit (that iteration reaches the error and returns). Errors are kept
//!   sorted by [`Point`]: a `Setup` or `Pre` one at `q` is returned before the reference check, a
//!   `Post` one after the chunk result and before the step. So regions are emitted, and errors
//!   reported, in the sequential reader's order. Every read a load at `q` needs has arrived by
//!   then (the sequential reader has pulled it at or before `q`), and at the last locus the
//!   input is done.
//! - **Reading.** The reader reads the next input item unless the input is done, or the next
//!   submit comes after the first known error (nothing read later can come first), or a
//!   run-ahead bound is reached while the gate is open. The bounds are the positions between the
//!   cutter and the reads' frontier ([`Chunking::ahead_positions`]) and the reads in the loader's
//!   cache ([`Chunking::ahead_reads`]). They are soft while the gate holds the cutter: the
//!   cutter cannot move until more is read, and it then holds the reads the sequential reader
//!   holds at that iteration.
//! - **Waiting.** The reader takes a chunk's result without waiting when it is ready; it waits
//!   for it only when it cannot read on (a bound is reached, or the input is done or stopped) or
//!   while it catches the cutter up for a draw. It waits for nothing else besides the draw
//!   itself: chunk jobs need nothing from the reader once pushed (`par.rs`'s no-deadlock rule),
//!   and the sink's waits, and the draw's, are `run_ordered`'s own.
//! - **Draws in VCF mode** ([`RngMode::Barrier`]). The downsampler's draws for a start group G
//!   must come after the ordered stage's draws (the QD fix-ups) for the regions the sequential
//!   reader has emitted before G's submits, and before those of the next region. Those submits
//!   are at one point `p` ([`ReadFront::next_submit`] does not move until a read of the next
//!   group is submitted), and the regions emitted before it, `N_G`, are those of the iterations
//!   before `p.at`. So before a submit that draws ([`ReadFront::would_draw`]), the reader closes
//!   the chunks up to [`ReadFront::final_before`] (G: every read starting before it has arrived),
//!   runs the cutter through every interval locus before `p.at`, waiting for chunk results (for
//!   a `Setup` or `Pre` point there is none in the shard: every earlier shard has drained), and
//!   then submits; the draw ([`crate::par::ReaderRandom`]) waits until the ordered stage has
//!   finished the `N_G` regions handed out. The gate holds the cutter below `p.at` until a read
//!   of the next group is submitted, after G's last draw, so region `N_G` is emitted after every
//!   draw of G, which all happen under one `N_G`. While the gate holds, the run-ahead bounds are
//!   soft (above): the reader then holds the reads the sequential reader holds at `p`.
//!
//! A shard ends with the cutter's finish before the next shard is queried, so the cutter drains
//! at every shard end. In GVCF mode ([`RngMode::ReaderOnly`]) the reader's draws never wait, and
//! the cutter is not caught up for them.

use std::collections::VecDeque;
use std::sync::Arc;
use std::time::{Duration, Instant};

use rgatk_common::reference::Reference;

use crate::activity_chunk::{
    chunk_job_with_mbq, ActivityChunk, ChunkOutcome, ChunkSlot, PositionActivity,
};
use crate::flow::EngineMode;
use crate::par::{RngMode, SideJobs};
use crate::pileup::ReadSamples;
use crate::read_front::{Phase, Point, ReadFront};
use crate::regions::{
    ref_base_at, samples_from_header, Cutter, ReaderHooks, RegionRunStats, RegionSink, RunRandom,
    TraceEvent, ASSEMBLY_REGION_PADDING,
};
use crate::{
    failing_hc_filter_in, iupac_transform, padded, DownsampleEvent, HcError, HcRead, Interval,
    ReadSource,
};

/// How the chunked reader cuts positions and how far it runs ahead. 0 in a field means its
/// default; any value, 1 included, gives the same output.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Chunking {
    /// Positions per chunk (at most; chunks are cut at interval ends): 1024.
    pub positions: usize,
    /// The most chunks pushed and not yet consumed by the cutter: 4 × the workers.
    pub chunks_in_flight: usize,
    /// How far the reads' frontier may be ahead of the cutter, in positions: 65,536.
    pub ahead_positions: usize,
    /// The most reads in the region loader's cache: 262,144.
    pub ahead_reads: usize,
}

impl Chunking {
    pub const DEFAULT_POSITIONS: usize = 1024;
    pub const DEFAULT_CHUNKS_PER_WORKER: usize = 4;
    pub const DEFAULT_AHEAD_POSITIONS: usize = 1 << 16;
    pub const DEFAULT_AHEAD_READS: usize = 1 << 18;

    /// Every field set: a 0 replaced by its default for `workers` workers.
    pub fn resolved(self, workers: usize) -> Chunking {
        let or = |v: usize, default: usize| if v == 0 { default } else { v };
        Chunking {
            positions: or(self.positions, Self::DEFAULT_POSITIONS),
            chunks_in_flight: or(
                self.chunks_in_flight,
                Self::DEFAULT_CHUNKS_PER_WORKER * workers.max(1),
            ),
            ahead_positions: or(self.ahead_positions, Self::DEFAULT_AHEAD_POSITIONS),
            ahead_reads: or(self.ahead_reads, Self::DEFAULT_AHEAD_READS),
        }
    }
}

/// What the chunked reader works with besides the traversal's inputs.
#[derive(Debug, Clone, Copy)]
pub struct FrontEnd<'a> {
    /// The run's workers, for the chunk jobs.
    pub side: SideJobs<'a>,
    pub chunking: Chunking,
    /// Who draws from the run's generator.
    pub mode: RngMode,
}

/// What the chunked reader did (`RGATK_HC_STATS`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct ChunkStats {
    /// Chunks pushed, and their positions.
    pub chunks: u64,
    pub positions: u64,
    /// How often, and how long in all, the reader waited for a chunk's result.
    pub waits: u64,
    pub wait_time: Duration,
    /// How many start groups' draws the reader held until the cutter caught up (VCF mode).
    pub catch_ups: u64,
    /// The most chunks in flight at once.
    pub max_in_flight: usize,
    /// The most reads in the region loader's cache at once.
    pub max_cached_reads: usize,
}

/// [`find_regions`](crate::find_regions) with the per-position work on the workers of `front`:
/// the same regions with their reads and indices, downsample events and errors, and in
/// [`RngMode::Barrier`] the same draws after the same regions. `hooks` gives the reference cap
/// ([`ReaderHooks::contig_len_cap`]); in [`RngMode::Barrier`] its trace receives a
/// [`TraceEvent::Draw`] for each start group's first drawing submit, as the sequential reader's
/// does (no other event).
///
/// This is normal mode: [`find_regions_chunked_in`] with [`EngineMode::Normal`].
#[allow(clippy::too_many_arguments)]
pub fn find_regions_chunked(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
    front: &FrontEnd<'_>,
    hooks: &mut ReaderHooks<'_>,
) -> Result<(RegionRunStats, ChunkStats), HcError> {
    find_regions_chunked_in(
        source,
        reference,
        intervals,
        sample_ploidy,
        &EngineMode::Normal,
        rng,
        sink,
        front,
        hooks,
    )
}

/// [`find_regions_chunked`] under `mode`, as [`crate::regions::find_regions_in`] is
/// [`find_regions`](crate::find_regions) under it: the reader's filters keep reads of mapping
/// quality at least `mode.read_filter_min_mq()`, and every chunk job computes `isActive` with
/// `mode.min_base_quality()`.
#[allow(clippy::too_many_arguments)]
pub fn find_regions_chunked_in(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    mode: &EngineMode,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
    front: &FrontEnd<'_>,
    hooks: &mut ReaderHooks<'_>,
) -> Result<(RegionRunStats, ChunkStats), HcError> {
    let samples = samples_from_header(source.header());
    if samples.len() > 1 {
        return Err(HcError::MultipleSamples { samples });
    }
    let chunking = front.chunking.resolved(front.side.workers());
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let mut stats = RegionRunStats::default();
    let mut chunk_stats = ChunkStats::default();
    let mut rest = intervals;
    while let Some(first) = rest.first() {
        let n = rest.iter().take_while(|i| i.contig == first.contig).count();
        let (shard, tail) = rest.split_at(n);
        rest = tail;
        let name = names.get(first.contig).ok_or_else(|| {
            HcError::Interval(format!(
                "contig index {} is not in the reference dictionary",
                first.contig
            ))
        })?;
        run_shard_chunked(
            source,
            reference,
            name,
            shard,
            sample_ploidy,
            rng,
            sink,
            &mut stats,
            &mut chunk_stats,
            front.side,
            chunking,
            front.mode,
            match hooks.trace.as_mut() {
                Some(trace) => Some(&mut **trace),
                None => None,
            },
            hooks.contig_len_cap,
            mode,
        )?;
    }
    Ok((stats, chunk_stats))
}

/// One shard: the setup in `run_shard`'s order (contig check, contig length, intervals,
/// reference, query), then the reader loop (module documentation). `engine` gives the filters'
/// mapping-quality minimum and the chunk jobs' base-quality minimum.
#[allow(clippy::too_many_arguments)]
fn run_shard_chunked(
    source: &mut ReadSource,
    reference: &Reference,
    name: &str,
    shard: &[Interval],
    sample_ploidy: usize,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
    stats: &mut RegionRunStats,
    chunk_stats: &mut ChunkStats,
    side: SideJobs<'_>,
    chunking: Chunking,
    mode: RngMode,
    trace: Option<&mut (dyn FnMut(TraceEvent) + Send + '_)>,
    contig_len_cap: Option<usize>,
    engine: &EngineMode,
) -> Result<(), HcError> {
    let (min_mq, mbq) = (engine.read_filter_min_mq(), engine.min_base_quality());
    let contig = shard[0].contig;
    let header = source.header().clone();
    let samples = ReadSamples::from_header(&header);
    let reads_id = source
        .reads_contig(contig)
        .ok_or_else(|| HcError::ContigNotInReads {
            contig: name.to_string(),
        })?;
    let contig_len = usize::from(header.reference_sequences()[reads_id].length()) as i32;
    let intervals = padded(shard, 0, contig_len);
    let padded_intervals = padded(&intervals, ASSEMBLY_REGION_PADDING, contig_len);
    let ref_bases: Arc<[u8]> = reference.contig_bases_shared(name)?;
    let ref_len = match contig_len_cap {
        Some(cap) => cap.min(ref_bases.len()),
        None => ref_bases.len(),
    };
    let last_locus = intervals.last().expect("non-empty shard").end;
    let query = source.query(contig, &padded_intervals)?;
    let mut input = query.filter_map(|r| match r {
        Err(e) => Some(Err(e)),
        Ok(mut read) => match iupac_transform(&mut read) {
            Err(e) => Some(Err(e)),
            Ok(()) => failing_hc_filter_in(&read, &header, min_mq)
                .is_none()
                .then_some(Ok(read)),
        },
    });
    let first = intervals[0].start;
    let reader = ShardReader {
        front: ReadFront::new(&intervals).with_samples(samples),
        cutter: Cutter::new(
            contig,
            reads_id,
            contig_len,
            last_locus,
            Arc::clone(&ref_bases),
            sink,
            stats,
        ),
        intervals,
        last_locus,
        contig_ref: ref_bases,
        ref_len,
        name,
        ploidy: sample_ploidy,
        mbq,
        side,
        chunking,
        mode,
        trace,
        drew: None,
        catching_up: false,
        stats: chunk_stats,
        live: VecDeque::new(),
        inflight: VecDeque::new(),
        ready: None,
        next_chunk: Some((0, first)),
        next_iter: (0, first),
        errors: Vec::new(),
        input_done: false,
    };
    let events = reader.run(&mut input, rng)?;
    stats.downsample_events.extend(events.iter().map(|e| {
        // The downsampler sees reads-header indices; RegionRunStats holds reference ones.
        debug_assert_eq!(e.contig, reads_id);
        DownsampleEvent { contig, ..*e }
    }));
    Ok(())
}

/// A chunk pushed to the workers: its first position and its slot.
struct InFlight {
    start: i32,
    slot: Arc<ChunkSlot>,
}

/// A chunk's result taken from its slot, consumed position by position.
struct Ready {
    start: i32,
    values: Vec<PositionActivity>,
}

/// What a run of the cutter did.
enum Cut {
    /// It ran the shard's last locus.
    Done,
    /// It ran at least one iteration.
    Stepped,
    /// It ran none.
    Idle,
}

/// One shard's chunked reader (module documentation).
struct ShardReader<'s, 'r, 't> {
    front: ReadFront,
    cutter: Cutter<'s>,
    /// The shard's merged unpadded intervals.
    intervals: Vec<Interval>,
    last_locus: i32,
    contig_ref: Arc<[u8]>,
    /// The reference bases the activity's reference check sees (the test cap applied).
    ref_len: usize,
    name: &'r str,
    ploidy: usize,
    /// `isActive`'s `--min-base-quality-score`, which every chunk job carries.
    mbq: u8,
    side: SideJobs<'r>,
    chunking: Chunking,
    /// Who draws: in [`RngMode::Barrier`] the cutter catches up before a draw.
    mode: RngMode,
    /// The test trace ([`ReaderHooks::trace`]): the draw points, in [`RngMode::Barrier`].
    trace: Option<&'r mut (dyn FnMut(TraceEvent) + Send + 't)>,
    /// The start of the last group that drew.
    drew: Option<i32>,
    /// The cutter is being caught up for a draw: chunks are closed short and their results
    /// waited for.
    catching_up: bool,
    stats: &'r mut ChunkStats,
    /// Arrived reads that LIBS can collect and that may reach a chunk not yet closed, in arrival
    /// order (sorted by start).
    live: VecDeque<Arc<HcRead>>,
    /// The chunks pushed and not yet taken, in position order.
    inflight: VecDeque<InFlight>,
    /// The taken chunk the cutter is in.
    ready: Option<Ready>,
    /// The first interval locus in no chunk, with its interval's index; None when every locus
    /// is in one.
    next_chunk: Option<(usize, i32)>,
    /// The cutter's next locus, with its interval's index.
    next_iter: (usize, i32),
    /// The errors known, sorted by the point at which the sequential reader raises them.
    errors: Vec<(Point, HcError)>,
    /// The input is at its end, or failed.
    input_done: bool,
}

impl ShardReader<'_, '_, '_> {
    /// The reader loop; the shard's downsample events (reads-header contigs) once its last
    /// region is handed out.
    fn run(
        mut self,
        input: &mut dyn Iterator<Item = Result<HcRead, HcError>>,
        rng: &mut dyn RunRandom,
    ) -> Result<Vec<DownsampleEvent>, HcError> {
        loop {
            let mut progressed = false;
            if self.reading() && !(self.gate_open() && self.bound_reached()) {
                self.read_one(input, rng)?;
                progressed = true;
            }
            progressed |= self.close_chunks();
            match self.run_cutter()? {
                Cut::Done => break,
                Cut::Stepped => progressed = true,
                Cut::Idle => {}
            }
            if !progressed {
                // Unreachable: a closed gate means the reader can read, and an open one that a
                // chunk is in flight or can be closed (or that the iteration fails first).
                return Err(HcError::Internal(format!(
                    "the chunked reader stalled at {}:{}",
                    self.name, self.next_iter.1
                )));
            }
        }
        let events = self.front.events().to_vec();
        self.cutter.finish()?;
        Ok(events)
    }

    /// Whether the reader may read on: the input is not done, and the next submit comes no
    /// later than the first known error (a fill comes before a collection at the same pull).
    fn reading(&self) -> bool {
        !self.input_done
            && self
                .errors
                .first()
                .is_none_or(|(p, _)| self.front.next_submit() <= *p)
    }

    /// Whether the cutter may run its next iteration: nothing the sequential reader does at or
    /// before it is unknown, or it reaches the first error.
    fn gate_open(&self) -> bool {
        let q = self.next_iter.1;
        let next = self.front.next_submit();
        self.input_done
            || q < next.at
            || self
                .errors
                .first()
                .is_some_and(|(p, _)| p.at == q && *p < next)
    }

    /// Whether a run-ahead bound is reached: the reads' frontier is `ahead_positions` or more
    /// past the cutter, or the loader caches `ahead_reads` or more reads.
    fn bound_reached(&self) -> bool {
        let ahead = i64::from(self.front.final_before()) - i64::from(self.next_iter.1);
        ahead >= self.chunking.ahead_positions as i64
            || self.cutter.cached_reads() >= self.chunking.ahead_reads
    }

    /// Records an error at `point`, keeping the errors sorted.
    fn error(&mut self, point: Point, error: HcError) {
        let i = self.errors.partition_point(|(p, _)| *p <= point);
        self.errors.insert(i, (point, error));
    }

    /// Reads one input item into the front, and takes in the reads that arrive. Before a submit
    /// that draws, the draw rule (module documentation); an error there (of an iteration before
    /// the draw's, or the run stopping) is returned.
    fn read_one(
        &mut self,
        input: &mut dyn Iterator<Item = Result<HcRead, HcError>>,
        rng: &mut dyn RunRandom,
    ) -> Result<(), HcError> {
        let at = self.front.next_submit();
        let failed = match input.next() {
            None => {
                self.input_done = true;
                self.front.finish().err()
            }
            Some(Err(e)) => Some(e),
            Some(Ok(read)) => {
                if self.mode == RngMode::Barrier && self.front.would_draw(&read) {
                    self.before_draw(&read)?;
                }
                self.front.submit(read, rng).err()
            }
        };
        if let Some(e) = failed {
            self.input_done = true;
            self.error(at, e);
        }
        for arrived in self.front.take_arrived() {
            self.cutter.cache().push_back(Arc::clone(&arrived.read));
            if let Some((point, e)) = arrived.malformed {
                self.error(point, e);
            }
            if !arrived.fails {
                self.live.push_back(arrived.read);
            }
        }
        self.stats.max_cached_reads = self.stats.max_cached_reads.max(self.cutter.cached_reads());
        Ok(())
    }

    /// The draw rule (module documentation), before submitting `read`, which draws: the cutter
    /// runs every interval locus before the submit's point, so that the draw sees the regions the
    /// sequential reader has handed out there. A group's later draws find it caught up.
    fn before_draw(&mut self, read: &HcRead) -> Result<(), HcError> {
        let p = self.front.next_submit();
        if self.next_iter.1 > p.at {
            // Unreachable: the gate holds the cutter at or before every submit's point.
            return Err(HcError::Internal(format!(
                "the chunked reader's cutter is at {}:{}, past the draw at {}",
                self.name, self.next_iter.1, p.at
            )));
        }
        self.catching_up = true;
        let caught = self.catch_up(p.at);
        self.catching_up = false;
        caught?;
        if self.drew != Some(read.start) {
            self.drew = Some(read.start);
            self.stats.catch_ups += 1;
            if let Some(trace) = self.trace.as_mut() {
                trace(TraceEvent::Draw {
                    start: read.start,
                    at: p.at,
                    regions: self.cutter.regions_emitted(),
                });
            }
        }
        Ok(())
    }

    /// Runs the cutter through every interval locus before `at`, closing chunks short and
    /// waiting for their results. Every read starting before `at` has arrived (the drawing
    /// group starts after it), so every chunk it needs can be closed.
    fn catch_up(&mut self, at: i32) -> Result<(), HcError> {
        while self.next_iter.1 < at {
            let closed = self.close_chunks();
            match self.run_cutter()? {
                Cut::Stepped => {}
                Cut::Idle if closed => {}
                // Unreachable: the gate is open below `at`, before the last locus.
                Cut::Done | Cut::Idle => {
                    return Err(HcError::Internal(format!(
                        "the chunked reader stalled at {}:{} catching up for a draw at {at}",
                        self.name, self.next_iter.1
                    )));
                }
            }
        }
        Ok(())
    }

    /// Closes the chunks that can be closed (module documentation); whether any was.
    fn close_chunks(&mut self) -> bool {
        let limit = i64::from(self.front.final_before()).min(self.ref_len as i64 + 1);
        let shorter = self.catching_up || !self.reading() || self.bound_reached();
        let mut closed = false;
        while let Some((iv, a)) = self.next_chunk {
            if self.inflight.len() >= self.chunking.chunks_in_flight {
                break;
            }
            let iv_end = i64::from(self.intervals[iv].end);
            let full = (i64::from(a) + self.chunking.positions as i64).min(iv_end + 1);
            let b = full.min(limit);
            if b <= i64::from(a) || (b < full && !shorter) {
                break;
            }
            self.push_chunk(a, b as i32);
            closed = true;
            self.next_chunk = if b == iv_end + 1 {
                self.intervals.get(iv + 1).map(|next| (iv + 1, next.start))
            } else {
                Some((iv, b as i32))
            };
        }
        closed
    }

    /// Pushes the chunk `[a, b)` to the workers, with the good reads overlapping it in arrival
    /// order; the reads that end before `b` reach no later chunk and are let go.
    fn push_chunk(&mut self, a: i32, b: i32) {
        let mut reads = Vec::new();
        let mut keep = Vec::new();
        while self.live.front().is_some_and(|r| r.start < b) {
            let read = self.live.pop_front().expect("front");
            if read.end >= a {
                reads.push(Arc::clone(&read));
            }
            if read.end >= b {
                keep.push(read);
            }
        }
        for read in keep.into_iter().rev() {
            self.live.push_front(read);
        }
        let (job, slot) = chunk_job_with_mbq(
            ActivityChunk {
                start: a,
                end: b - 1,
                reads,
                contig_ref: Arc::clone(&self.contig_ref),
                ploidy: self.ploidy,
            },
            self.mbq,
        );
        // A push refused (the run stopped) leaves `Dropped` in the slot, seen when it is taken.
        self.side.push(job);
        self.inflight.push_back(InFlight { start: a, slot });
        self.stats.chunks += 1;
        self.stats.positions += (b - a) as u64;
        self.stats.max_in_flight = self.stats.max_in_flight.max(self.inflight.len());
    }

    /// Runs the cutter while its gate is open and the results are there (or worth waiting for).
    fn run_cutter(&mut self) -> Result<Cut, HcError> {
        let mut stepped = false;
        while self.gate_open() {
            let (iv, q) = self.next_iter;
            // The first locus's pull, and the shard's setup, come before the reference check.
            if self
                .errors
                .first()
                .is_some_and(|(p, _)| (p.at, p.phase) <= (q, Phase::Pre))
            {
                return Err(self.errors.remove(0).1);
            }
            ref_base_at(&self.contig_ref[..self.ref_len], self.name, q)?;
            let Some(activity) = self.result_at(q)? else {
                break;
            };
            // The look-ahead pulls (and at the last locus the drain) come before the step.
            if self.errors.first().is_some_and(|(p, _)| p.at <= q) {
                return Err(self.errors.remove(0).1);
            }
            self.cutter.step(activity.state(q))?;
            stepped = true;
            if q == self.last_locus {
                return Ok(Cut::Done);
            }
            self.next_iter = if q < self.intervals[iv].end {
                (iv, q + 1)
            } else {
                (iv + 1, self.intervals[iv + 1].start)
            };
        }
        Ok(if stepped { Cut::Stepped } else { Cut::Idle })
    }

    /// The activity at `q` (the cutter's next locus): from the taken chunk, or the next chunk's
    /// slot. None when that chunk is not closed yet, or not done and the reader can read on
    /// instead of waiting (it never can while catching up for a draw).
    fn result_at(&mut self, q: i32) -> Result<Option<PositionActivity>, HcError> {
        loop {
            if let Some(ready) = &self.ready {
                if let Some(v) = usize::try_from(q - ready.start)
                    .ok()
                    .and_then(|k| ready.values.get(k))
                {
                    return Ok(Some(*v));
                }
                self.ready = None;
            }
            let Some(next) = self.inflight.front() else {
                return Ok(None);
            };
            if next.start != q {
                // Unreachable: chunks are cut from the cutter's loci in order and consumed in
                // order. Never use another position's activity.
                return Err(HcError::Internal(format!(
                    "the chunked reader's next chunk starts at {}:{}, not at its next locus {q}",
                    self.name, next.start
                )));
            }
            let outcome = match next.slot.try_take() {
                Some(outcome) => outcome,
                None if !self.catching_up && self.reading() && !self.bound_reached() => {
                    return Ok(None)
                }
                None => {
                    let t = Instant::now();
                    let outcome = next.slot.wait();
                    self.stats.waits += 1;
                    self.stats.wait_time += t.elapsed();
                    outcome
                }
            };
            let taken = self.inflight.pop_front().expect("front");
            match outcome {
                ChunkOutcome::Done(Ok(values)) => {
                    self.ready = Some(Ready {
                        start: taken.start,
                        values,
                    });
                }
                // Unreachable (malformed reads are in no chunk): reported at its first position.
                ChunkOutcome::Done(Err(e)) => return Err(e),
                ChunkOutcome::Panicked(panic) => panic.resume(),
                ChunkOutcome::Dropped => return Err(HcError::Interrupted),
            }
        }
    }
}
