// Ported from GATK 4.6.2.0 AssemblyRegionIterator.java, IntervalAlignmentContextIterator.java, AssemblyRegion.java, AssemblyRegionWalker.java, MultiIntervalLocalReadShard.java, PushToPullIterator.java, ReadCachingIterator.java, IntervalUtils.java, ReadUtils.java and AssemblyRegionArgumentCollection.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The `AssemblyRegionWalker` traversal up to the assembly regions (AssemblyRegionWalker.java:
//! 157-207 with `AssemblyRegionIterator`): one shard per contig holding all of its intervals, the
//! shard's reads (query over the intervals padded by 100 → IUPAC transform → HC read filters →
//! positional downsampler), locus pileups over the unpadded intervals, `isActive` at every locus,
//! the band-pass activity profile, and regions filled with their reads.
//!
//! The run's mode ([`EngineMode`]) sets the read filters' mapping-quality minimum and `isActive`'s
//! `--min-base-quality-score` ([`find_regions_in`]); nothing else here depends on it.
//!
//! Reads are pulled lazily, in the order GATK pulls them: the downsampler is driven as
//! `PushToPullIterator` (one read ahead; a whole start group filled when its cache runs dry) and a
//! read is taken only when the locus iterator asks for one, including the one-locus look-ahead of
//! `IntervalAlignmentContextIterator` (the reads up to the next locus's pileup are in before a
//! locus is acted on, [`LocusIterator::look_ahead`]). A region is handed to the sink after
//! the next region of the shard has been loaded (or the shard has ended), as
//! `AssemblyRegionIterator.next` loads region i+1 before the walker applies region i.
//!
//! Memory is bounded by the reads overlapping the profile window (about 400 loci) plus the padded
//! spans of the pending regions; the reference is held one contig at a time, shared by the
//! contig's regions (`AssemblyRegion::contig_ref`).

use std::cell::RefCell;
use std::collections::VecDeque;
use std::iter::Peekable;
use std::sync::Arc;

use noodles::sam;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
use rgatk_common::reference::Reference;
use rgatk_java::random::JavaRandom;

use crate::downsample::MAX_READS_PER_ALIGNMENT_START;
use crate::flow::EngineMode;
use crate::pileup::{LocusIterator, LocusPoll, ReadSamples};
use crate::profile::{BandPassActivityProfile, RegionSpan};
use crate::read_front::Phase;
use crate::{
    failing_hc_filter_in, is_active, iupac_transform, padded, ActivityState, DownsampleEvent,
    HcError, HcRead, Interval, PositionalDownsampler, ReadSource,
};

/// `--min-assembly-region-size` default.
pub const MIN_ASSEMBLY_REGION_SIZE: i32 = 50;
/// `--max-assembly-region-size` default.
pub const MAX_ASSEMBLY_REGION_SIZE: i32 = 300;
/// `--assembly-region-padding` default (also the shard's read-query padding).
pub const ASSEMBLY_REGION_PADDING: i32 = 100;
/// `--min-base-quality-score` default (normal mode; `EngineMode::min_base_quality`).
pub const MIN_BASE_QUALITY_SCORE: u8 = 10;

/// An assembly region with its reads (GATK `AssemblyRegion` as the iterator hands it out).
#[derive(Clone)]
pub struct AssemblyRegion {
    /// The active span; `span.contig` indexes the reference dictionary.
    pub span: RegionSpan,
    /// The same contig as an index into the reads header, the index space of the reads'
    /// `HcRead::contig` and `mate_contig`: the two differ when the reads header orders its
    /// contigs unlike the reference dictionary or lacks some of them (GATK matches contigs by
    /// name, SequenceDictionaryUtils.java:110-112). Every constructor takes it; the reader
    /// passes the index [`crate::reads::ReadSource::reads_contig`] gives, the one place the two
    /// are matched.
    pub reads_contig: usize,
    /// The span padded by 100 on both sides, clipped to the contig
    /// (`IntervalUtils.trimIntervalToContig`, AssemblyRegion.java:88-95).
    pub padded_start: i32,
    pub padded_end: i32,
    /// The reads overlapping the padded span: those of the previous region first, then the newly
    /// read ones, each in arrival order (AssemblyRegionIterator.java:192-225).
    pub reads: Vec<Arc<HcRead>>,
    /// The whole contig as `Reference::contig_bases` gives it (index 0 is position 1;
    /// upper-cased, IUPAC codes as `N`, as GATK's walker reference and `referenceReader`, both
    /// `CachingIndexedFastaSequenceFile`s, present it), shared by the contig's regions; empty
    /// for a region built with [`AssemblyRegion::new`].
    pub contig_ref: Arc<[u8]>,
}

impl std::fmt::Debug for AssemblyRegion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("AssemblyRegion")
            .field("span", &self.span)
            .field("reads_contig", &self.reads_contig)
            .field("padded_start", &self.padded_start)
            .field("padded_end", &self.padded_end)
            .field("reads", &self.reads)
            .field("contig_ref_len", &self.contig_ref.len())
            .finish()
    }
}

impl AssemblyRegion {
    /// A region without reads or reference, padded by [`ASSEMBLY_REGION_PADDING`] within a
    /// contig of `contig_len` bases; `reads_contig` is [`AssemblyRegion::reads_contig`] (the
    /// span's contig in the reads header, which need not equal `span.contig`).
    pub fn new(span: RegionSpan, reads_contig: usize, contig_len: i32) -> Self {
        AssemblyRegion {
            span,
            reads_contig,
            padded_start: padded_start(&span),
            padded_end: padded_end(&span, contig_len),
            reads: Vec::new(),
            contig_ref: Arc::from(Vec::new()),
        }
    }

    /// A region without reads on the contig `contig_ref` (its length is the contig's);
    /// `reads_contig` as in [`AssemblyRegion::new`].
    pub fn with_reference(span: RegionSpan, reads_contig: usize, contig_ref: Arc<[u8]>) -> Self {
        let mut region = AssemblyRegion::new(span, reads_contig, contig_ref.len() as i32);
        region.contig_ref = contig_ref;
        region
    }

    /// `getPaddedSpan().overlaps(read)` for a read of the region's contig.
    fn overlaps(&self, read: &HcRead) -> bool {
        read.start <= self.padded_end && read.end >= self.padded_start
    }
}

/// The start of `span` padded by [`ASSEMBLY_REGION_PADDING`], clipped to the contig
/// (`IntervalUtils.trimIntervalToContig`).
fn padded_start(span: &RegionSpan) -> i32 {
    (span.start - ASSEMBLY_REGION_PADDING).max(1)
}

/// The end of `span` padded by [`ASSEMBLY_REGION_PADDING`], clipped to a contig of `contig_len`
/// bases.
fn padded_end(span: &RegionSpan, contig_len: i32) -> i32 {
    span.end
        .saturating_add(ASSEMBLY_REGION_PADDING)
        .min(contig_len)
}

/// What a [`find_regions`] run saw.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RegionRunStats {
    pub regions: usize,
    pub active: usize,
    /// Every alignment start at which the downsampler drew, in order.
    pub downsample_events: Vec<DownsampleEvent>,
}

/// `ReadUtils.getSamplesFromHeader` (ReadUtils.java:1082-1094): the distinct `SM` values of the
/// read groups, sorted.
pub fn samples_from_header(header: &sam::Header) -> Vec<String> {
    let mut samples: Vec<String> = header
        .read_groups()
        .values()
        .filter_map(|rg| rg.other_fields().get(&rg_tag::SAMPLE))
        .map(|s| s.to_string())
        .collect();
    samples.sort();
    samples.dedup();
    samples
}

/// The traversal intervals without `-L`: every contig of the **reads** header, in its order
/// (`IntervalUtils.getAllIntervalsForReference(readsHeader dictionary)`, AssemblyRegionWalker.java:
/// 83), each as an interval on the reference contig of the same name. A contig the reference
/// lacks is skipped unless a read there passes the HaplotypeCaller filters, which GATK would
/// fail on when it fetches the contig's bases.
pub fn whole_contigs_in_reads_order(
    source: &mut ReadSource,
    reference: &Reference,
) -> Result<Vec<Interval>, HcError> {
    whole_contigs_in_reads_order_in(source, reference, &EngineMode::Normal)
}

/// [`whole_contigs_in_reads_order`] under `mode`, whose read filters (its mapping-quality minimum)
/// decide whether a contig the reference lacks has a read GATK piles up.
pub fn whole_contigs_in_reads_order_in(
    source: &mut ReadSource,
    reference: &Reference,
    mode: &EngineMode,
) -> Result<Vec<Interval>, HcError> {
    check_reads_only_contigs(source, reference, mode, false)?;
    Ok(reads_order_contigs(source, reference))
}

/// The traversal intervals of [`whole_contigs_in_reads_order`] without the checks of
/// [`check_reads_only_contigs`]: GVCF mode runs them later, after the GQ bands, where GATK's
/// traversal would meet the contig.
pub fn reads_order_contigs(source: &ReadSource, reference: &Reference) -> Vec<Interval> {
    let dict = reference.dictionary();
    source
        .header()
        .reference_sequences()
        .iter()
        .filter_map(|(name, rs)| {
            let name = String::from_utf8_lossy(name);
            let contig = dict.iter().position(|(n, _)| *n == name)?;
            Some(Interval {
                contig,
                start: 1,
                end: usize::from(rs.length()) as i32,
            })
        })
        .collect()
}

/// The checks GATK's traversal makes on the reads-header contigs the reference lacks, in the
/// reads header's order. Such a contig passes GATK's dictionary check (BAM); GATK fails once a
/// read there passes its filters ([`HcError::ContigNotInReference`], when the read's pileup
/// fetches the contig's bases; `mode` gives the filters' mapping-quality minimum). In GVCF mode
/// (`gvcf`) GATK processes every region, inactive ones included, and fetches each one's
/// reference (`AssemblyRegion.getAssemblyRegionReference`), so such a contig fails even without
/// reads ([`HcError::MissingContigInReference`]). Oracle cases: tests/golden/hc/dict/.
pub fn check_reads_only_contigs(
    source: &mut ReadSource,
    reference: &Reference,
    mode: &EngineMode,
    gvcf: bool,
) -> Result<(), HcError> {
    let dict = reference.dictionary();
    let names: Vec<String> = source
        .header()
        .reference_sequences()
        .keys()
        .map(|name| String::from_utf8_lossy(name).into_owned())
        .collect();
    for (id, name) in names.into_iter().enumerate() {
        if dict.iter().any(|(n, _)| *n == name) {
            continue;
        }
        let dictionary = || dict.iter().map(|(n, _)| n.clone()).collect();
        if source.has_filtered_reads_in(id, mode.read_filter_min_mq())? {
            return Err(HcError::ContigNotInReference {
                contig: name,
                dictionary: dictionary(),
            });
        }
        if gvcf {
            return Err(HcError::MissingContigInReference {
                contig: name,
                dictionary: dictionary(),
            });
        }
    }
    Ok(())
}

/// What the positional downsampler draws through: the run's one `java.util.Random`
/// (`Utils.getRandomGenerator()`, seeded `GATK_RANDOM_SEED`). With one thread it is the
/// [`JavaRandom`] itself (or a [`CellRandom`] when the sink draws from it too); with several, the
/// reader's handle of `par::SharedRandom`, whose draw waits until every region already handed to
/// the sink has been through the ordered stage, so the generator sees GATK's sequence of draws.
pub trait RunRandom {
    /// `Random.nextInt(bound)`.
    fn next_int_bounded(&mut self, bound: i32) -> i32;
}

impl RunRandom for JavaRandom {
    fn next_int_bounded(&mut self, bound: i32) -> i32 {
        JavaRandom::next_int_bounded(self, bound)
    }
}

/// The run's generator shared on one thread between the downsampler (through this handle) and a
/// sink that draws from it too (`RefCell::borrow_mut`, never held across a call into
/// [`find_regions`]).
pub struct CellRandom<'a>(pub &'a RefCell<JavaRandom>);

impl RunRandom for CellRandom<'_> {
    fn next_int_bounded(&mut self, bound: i32) -> i32 {
        self.0.borrow_mut().next_int_bounded(bound)
    }
}

/// One event of the sequential reader's trace ([`ReaderHooks::trace`], test-only): the points
/// of `run_shard`'s loop at which it submits reads, draws and fails, to check
/// [`crate::read_front::ReadFront`] against.
#[doc(hidden)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraceEvent {
    /// A read submitted to the downsampler: its start, at the loop's point.
    Submit { start: i32, at: i32, phase: Phase },
    /// A start group's first submit that draws, with the regions emitted so far (over the
    /// run).
    Draw { start: i32, at: i32, regions: usize },
    /// The shard failed, at the loop's point (errors before the read pipeline count as its
    /// `Setup`).
    Error { at: i32, phase: Phase },
}

/// Test hooks into the sequential reader ([`find_regions_traced`]); the default is none.
#[doc(hidden)]
#[derive(Default)]
pub struct ReaderHooks<'a> {
    /// Receives every [`TraceEvent`] of the sequential reader, or the chunked reader's
    /// [`TraceEvent::Draw`] events in VCF mode (`crate::chunked`); `Send`, so that hooks can go to
    /// a reader thread.
    pub trace: Option<&'a mut (dyn FnMut(TraceEvent) + Send)>,
    /// Truncates each shard's reference bases (for the activity's reference check) to this
    /// many, so that a test reaches the past-the-reference-end error, which the interval checks
    /// make unreachable otherwise.
    pub contig_len_cap: Option<usize>,
}

/// Where `run_shard`'s loop is, set by the loop and read by the read pipeline's fills: the
/// interval locus and phase (`read_front::Point` without the pull), and the regions emitted so
/// far over the run. It reports to the trace, if any.
struct LoopPoint<'t> {
    at: i32,
    phase: Phase,
    regions: usize,
    trace: Option<&'t mut (dyn FnMut(TraceEvent) + Send)>,
    /// The (contig, start) of the last group traced as drawing.
    drew: Option<(usize, i32)>,
}

impl LoopPoint<'_> {
    /// `read` is about to be submitted to `downsampler`.
    fn submitting(&mut self, read: &HcRead, downsampler: &PositionalDownsampler) {
        let Some(trace) = self.trace.as_mut() else {
            return;
        };
        trace(TraceEvent::Submit {
            start: read.start,
            at: self.at,
            phase: self.phase,
        });
        let group = (read.contig, read.start);
        if downsampler.would_draw(read) && self.drew != Some(group) {
            self.drew = Some(group);
            trace(TraceEvent::Draw {
                start: read.start,
                at: self.at,
                regions: self.regions,
            });
        }
    }

    fn failed(&mut self) {
        if let Some(trace) = self.trace.as_mut() {
            trace(TraceEvent::Error {
                at: self.at,
                phase: self.phase,
            });
        }
    }
}

/// The shard read stream after the filters: `MultiIntervalLocalReadShard.iterator`'s
/// `ReadsDownsamplingIterator` (a `PushToPullIterator`, PushToPullIterator.java) over the
/// filtered reads, one element ahead. It carries the loop's current point.
struct ReadPipeline<'p, 't, I: Iterator<Item = Result<HcRead, HcError>>> {
    input: Peekable<I>,
    downsampler: PositionalDownsampler,
    cached: VecDeque<HcRead>,
    next: Option<HcRead>,
    point: &'p mut LoopPoint<'t>,
}

impl<'p, 't, I: Iterator<Item = Result<HcRead, HcError>>> ReadPipeline<'p, 't, I> {
    /// The constructor advances to the first element.
    fn new(
        input: I,
        point: &'p mut LoopPoint<'t>,
        rng: &mut dyn RunRandom,
    ) -> Result<Self, HcError> {
        let mut p = ReadPipeline {
            input: input.peekable(),
            downsampler: PositionalDownsampler::new(MAX_READS_PER_ALIGNMENT_START),
            cached: VecDeque::new(),
            next: None,
            point,
        };
        p.advance(rng)?;
        Ok(p)
    }

    /// `advanceToNextElement`.
    fn advance(&mut self, rng: &mut dyn RunRandom) -> Result<(), HcError> {
        if self.cached.is_empty() {
            self.fill_cache(rng)?;
        }
        self.next = self.cached.pop_front();
        Ok(())
    }

    /// `fillCache`: submit reads until a start group is finalized; signal the end of input
    /// when there are no more reads.
    fn fill_cache(&mut self, rng: &mut dyn RunRandom) -> Result<(), HcError> {
        while self.input.peek().is_some() && !self.downsampler.has_ready() {
            let read = self.input.next().expect("peeked")?;
            self.point.submitting(&read, &self.downsampler);
            self.downsampler.submit(read, rng)?;
        }
        if self.input.peek().is_none() {
            self.downsampler.finish()?;
        }
        self.cached.extend(self.downsampler.drain_ready());
        Ok(())
    }

    /// `ReadStateManager`'s `PeekableIterator` taking one read through `ReadCachingIterator`:
    /// the next read into the locus iterator and the region read cache, or the end of the shard.
    fn feed(
        &mut self,
        libs: &mut LocusIterator<Arc<HcRead>>,
        cache: &mut VecDeque<Arc<HcRead>>,
        rng: &mut dyn RunRandom,
    ) -> Result<(), HcError> {
        match self.next(rng)? {
            Some(read) => {
                // ReadCachingIterator: the region read cache keeps its own handle of the one
                // stored read.
                let read = Arc::new(read);
                cache.push_back(Arc::clone(&read));
                libs.push(read);
            }
            None => libs.finish(),
        }
        Ok(())
    }

    /// `next`: the next downsampled read, `None` at the end of the shard.
    fn next(&mut self, rng: &mut dyn RunRandom) -> Result<Option<HcRead>, HcError> {
        let read = self.next.take();
        if read.is_some() {
            self.advance(rng)?;
        }
        Ok(read)
    }
}

/// The consumer of [`find_regions`]' regions: GATK's `AssemblyRegionWalker.apply`. It receives
/// each region with its index in traversal order (0, 1, 2, ... over the whole run). The walker
/// applies region i after region i+1 has been loaded, so when the sink is called for region i the
/// downsampler has drawn from the run's generator for every read pulled so far, and has drawn
/// nothing for later reads: a consumer that draws (HaplotypeCaller's QD fix-up) for region i
/// before its next return, or (threads) before any later downsampler draw, draws in GATK's order.
pub type RegionSink<'a> = crate::par::Sink<'a, AssemblyRegion>;

/// Regions of one shard on their way out: fills each loaded region with its reads and hands
/// the previous one to the sink (`AssemblyRegionIterator.next` / `fillNextAssemblyRegionWithReads`).
struct RegionLoader<'s> {
    contig_len: i32,
    /// The shard's contig in the reads header ([`AssemblyRegion::reads_contig`]).
    reads_contig: usize,
    contig_ref: Arc<[u8]>,
    /// `readCache` plus `ReadCachingIterator`'s cache: every read the locus iterator has taken
    /// and no region has consumed yet, in arrival order.
    cache: VecDeque<Arc<HcRead>>,
    /// `previousRegionReads`.
    previous_reads: Option<Vec<Arc<HcRead>>>,
    /// The loaded region not yet handed out.
    held: Option<AssemblyRegion>,
    sink: &'s mut RegionSink<'s>,
    stats: &'s mut RegionRunStats,
}

impl RegionLoader<'_> {
    fn load(&mut self, span: RegionSpan) -> Result<(), HcError> {
        let mut region = AssemblyRegion::new(span, self.reads_contig, self.contig_len);
        region.contig_ref = Arc::clone(&self.contig_ref);
        if let Some(previous) = &self.previous_reads {
            for read in previous {
                if region.overlaps(read) {
                    region.reads.push(Arc::clone(read));
                }
            }
        }
        while let Some(front) = self.cache.front() {
            // IntervalUtils.isAfter(read, paddedSpan): the read starts after the padded end.
            if front.start > region.padded_end {
                break;
            }
            let read = self.cache.pop_front().expect("front");
            if region.overlaps(&read) {
                region.reads.push(read);
            }
        }
        debug_assert!(region.reads.windows(2).all(|w| w[0].start <= w[1].start));
        self.previous_reads = Some(region.reads.clone());
        if let Some(out) = self.held.replace(region) {
            self.emit(out)?;
        }
        Ok(())
    }

    fn emit(&mut self, region: AssemblyRegion) -> Result<(), HcError> {
        let index = self.stats.regions as u64;
        self.stats.regions += 1;
        if region.span.active {
            self.stats.active += 1;
        }
        (self.sink)(region, index)
    }

    fn finish(&mut self) -> Result<(), HcError> {
        if let Some(out) = self.held.take() {
            self.emit(out)?;
        }
        Ok(())
    }
}

/// The reference base at `pos` (1-based) of the contig `name`, whose bases are `ref_bases`
/// (index 0 is position 1); past the end of the reference contig is an error.
pub(crate) fn ref_base_at(ref_bases: &[u8], name: &str, pos: i32) -> Result<u8, HcError> {
    ref_bases.get((pos - 1) as usize).copied().ok_or_else(|| {
        HcError::Interval(format!(
            "{name}:{pos} is past the end of the reference contig"
        ))
    })
}

/// The part of `AssemblyRegionIterator.loadNextAssemblyRegion` (AssemblyRegionIterator.java:
/// 119-190) after a locus's activity is known: one shard's band-pass activity profile, the
/// regions popped from it and not yet loaded, and the [`RegionLoader`] that fills them with
/// reads and hands them to the sink. It is fed one [`ActivityState`] per interval locus, in
/// locus order, by whichever reader drives the shard.
pub(crate) struct Cutter<'s> {
    contig_len: i32,
    last_locus: i32,
    profile: BandPassActivityProfile,
    /// Regions popped from the profile and not yet loaded, in order.
    pending: VecDeque<RegionSpan>,
    loader: RegionLoader<'s>,
}

impl<'s> Cutter<'s> {
    /// A cutter for the shard on `contig` (a reference-dictionary index; `reads_contig` is the
    /// same contig's reads-header index, [`AssemblyRegion::reads_contig`]; `contig_len` bases,
    /// from the reads header) whose last interval locus is `last_locus`; `contig_ref` is the
    /// contig's reference, shared by its regions.
    pub(crate) fn new(
        contig: usize,
        reads_contig: usize,
        contig_len: i32,
        last_locus: i32,
        contig_ref: Arc<[u8]>,
        sink: &'s mut RegionSink<'s>,
        stats: &'s mut RegionRunStats,
    ) -> Cutter<'s> {
        Cutter {
            contig_len,
            last_locus,
            profile: BandPassActivityProfile::new(contig, contig_len),
            pending: VecDeque::new(),
            loader: RegionLoader {
                contig_len,
                reads_contig,
                contig_ref,
                cache: VecDeque::new(),
                previous_reads: None,
                held: None,
                sink,
                stats,
            },
        }
    }

    /// The loader's read cache: every read pulled and not yet consumed by a region, in arrival
    /// order. The reader appends each read here as it pulls it.
    pub(crate) fn cache(&mut self) -> &mut VecDeque<Arc<HcRead>> {
        &mut self.loader.cache
    }

    /// The number of reads in [`Cutter::cache`].
    pub(crate) fn cached_reads(&self) -> usize {
        self.loader.cache.len()
    }

    /// The regions handed to the sink so far, over the whole run (earlier shards included):
    /// the index the next emitted region gets.
    pub(crate) fn regions_emitted(&self) -> usize {
        self.loader.stats.regions
    }

    /// One interval locus, `state.pos`, after its activity: pop the profile before adding the
    /// locus (forced at an `-L` gap), add it, and load at most one pending region whose padded
    /// span the locus is past (loading region i+1 hands region i to the sink). At the last locus
    /// the profile is closed by a forced pop and every pending region is loaded.
    ///
    /// Every read a load needs must be in [`Cutter::cache`] first: the reads starting at or
    /// before the next locus's context, and at the last locus every read of the shard.
    pub(crate) fn step(&mut self, state: ActivityState) -> Result<(), HcError> {
        let pos = state.pos;
        // Pop before adding the locus; a locus that does not follow the profile forces
        // conversion (an -L gap).
        if !self.profile.is_empty() {
            let force = pos != self.profile.end() + 1;
            self.pending.extend(self.profile.pop_ready(
                force,
                MAX_ASSEMBLY_REGION_SIZE,
                MIN_ASSEMBLY_REGION_SIZE,
            ));
        }
        self.profile.add(state);
        // A pending region is ready once the locus is past its padded span; one per locus.
        let mut next_region = None;
        if let Some(front) = self.pending.front() {
            if pos > padded_end(front, self.contig_len) {
                next_region = self.pending.pop_front();
            }
        }
        if pos == self.last_locus {
            // Out of loci: close the profile.
            if !self.profile.is_empty() {
                self.pending.extend(self.profile.pop_ready(
                    true,
                    MAX_ASSEMBLY_REGION_SIZE,
                    MIN_ASSEMBLY_REGION_SIZE,
                ));
            }
            if next_region.is_none() {
                next_region = self.pending.pop_front();
            }
        }
        if let Some(span) = next_region {
            self.loader.load(span)?;
        }
        if pos == self.last_locus {
            while let Some(span) = self.pending.pop_front() {
                self.loader.load(span)?;
            }
        }
        Ok(())
    }

    /// The end of the shard: hands the last loaded region to the sink.
    pub(crate) fn finish(mut self) -> Result<(), HcError> {
        self.loader.finish()
    }
}

/// `AssemblyRegionWalker.traverse` up to `apply`: the assembly regions of `intervals` (sorted and
/// merged as `parse_intervals` gives them, or [`whole_contigs_in_reads_order`] without `-L`),
/// each handed to `sink` with its reads and its index, in traversal order. Consecutive intervals on one contig
/// form one shard (`IntervalUtils.groupIntervalsByContig`). No intervals: nothing is traversed.
///
/// `sample_ploidy` is `--sample-ploidy` (activity uses at least 2); `rng` is the run's
/// `Utils.getRandomGenerator()` ([`RunRandom`]). Input whose header has more than one sample is rejected.
///
/// This is normal mode: [`find_regions_in`] with [`EngineMode::Normal`].
pub fn find_regions(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
) -> Result<RegionRunStats, HcError> {
    find_regions_in(
        source,
        reference,
        intervals,
        sample_ploidy,
        &EngineMode::Normal,
        rng,
        sink,
    )
}

/// [`find_regions`] under `mode`: the read filters keep reads of mapping quality at least
/// `mode.read_filter_min_mq()` and `isActive` skips bases of quality at most
/// `mode.min_base_quality()` (HaplotypeCallerEngine.java:694-698). The sequential reader, the
/// one-thread path; the chunked reader is [`crate::chunked::find_regions_chunked_in`].
///
/// `ReferenceConfidenceModel`'s `flowBasedModel` term of the skip rule (deletions skipped too)
/// is left out: `isActive`'s deletion quality is the constant 30, above any `-mbq` a run accepts
/// (0 or 10), so it never skips one (R1 §1.5).
pub fn find_regions_in(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    mode: &EngineMode,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
) -> Result<RegionRunStats, HcError> {
    traverse(
        source,
        reference,
        intervals,
        sample_ploidy,
        mode,
        rng,
        sink,
        &mut ReaderHooks::default(),
    )
}

/// [`find_regions`] with test hooks: a trace of the loop's points ([`TraceEvent`]) and a cap on
/// the reference bases each shard checks.
#[doc(hidden)]
pub fn find_regions_traced(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
    hooks: &mut ReaderHooks<'_>,
) -> Result<RegionRunStats, HcError> {
    traverse(
        source,
        reference,
        intervals,
        sample_ploidy,
        &EngineMode::Normal,
        rng,
        sink,
        hooks,
    )
}

/// The sequential traversal under `mode`, with `hooks`.
#[allow(clippy::too_many_arguments)]
fn traverse(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    mode: &EngineMode,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
    hooks: &mut ReaderHooks<'_>,
) -> Result<RegionRunStats, HcError> {
    let samples = samples_from_header(source.header());
    if samples.len() > 1 {
        return Err(HcError::MultipleSamples { samples });
    }
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let mut stats = RegionRunStats::default();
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
        let mut point = LoopPoint {
            at: shard[0].start,
            phase: Phase::Setup,
            regions: stats.regions,
            trace: match hooks.trace.as_mut() {
                Some(trace) => Some(&mut **trace),
                None => None,
            },
            drew: None,
        };
        let result = run_shard(
            source,
            reference,
            name,
            shard,
            sample_ploidy,
            rng,
            sink,
            &mut stats,
            &mut point,
            hooks.contig_len_cap,
            mode,
        );
        if result.is_err() {
            point.failed();
        }
        result?;
    }
    Ok(stats)
}

/// One `MultiIntervalLocalReadShard` through `AssemblyRegionIterator`
/// (`loadNextAssemblyRegion`, AssemblyRegionIterator.java:119-190). `point` follows the loop
/// (`read_front::Phase`); `contig_len_cap` is [`ReaderHooks::contig_len_cap`]; `mode` gives the
/// read filters' mapping-quality minimum and `isActive`'s base-quality minimum.
#[allow(clippy::too_many_arguments)]
fn run_shard(
    source: &mut ReadSource,
    reference: &Reference,
    name: &str,
    shard: &[Interval],
    sample_ploidy: usize,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
    stats: &mut RegionRunStats,
    point: &mut LoopPoint<'_>,
    contig_len_cap: Option<usize>,
    mode: &EngineMode,
) -> Result<(), HcError> {
    let (min_mq, mbq) = (mode.read_filter_min_mq(), mode.min_base_quality());
    let contig = shard[0].contig;
    let header = source.header().clone();
    let reads_id = source
        .reads_contig(contig)
        .ok_or_else(|| HcError::ContigNotInReads {
            contig: name.to_string(),
        })?;
    // GATK takes contig lengths from the reads header (profile, padded spans, shard flanks).
    let contig_len = usize::from(header.reference_sequences()[reads_id].length()) as i32;
    // MultiIntervalLocalReadShard.java:48-62: the intervals sorted and merged, and padded by 100.
    let intervals = padded(shard, 0, contig_len);
    let padded_intervals = padded(&intervals, ASSEMBLY_REGION_PADDING, contig_len);
    // read into the shared buffer directly: the contig is never held twice
    point.at = intervals[0].start;
    let ref_bases: Arc<[u8]> = reference.contig_bases_shared(name)?;
    let checked_bases = match contig_len_cap {
        Some(cap) => &ref_bases[..cap.min(ref_bases.len())],
        None => &ref_bases[..],
    };
    let last_locus = intervals.last().expect("non-empty shard").end;

    let query = source.query(contig, &padded_intervals)?;
    // Pre-filter IUPAC transformer on every read, then the HC read filters.
    let filtered = query.filter_map(|r| match r {
        Err(e) => Some(Err(e)),
        Ok(mut read) => match iupac_transform(&mut read) {
            Err(e) => Some(Err(e)),
            Ok(()) => failing_hc_filter_in(&read, &header, min_mq)
                .is_none()
                .then_some(Ok(read)),
        },
    });
    let mut pipeline = ReadPipeline::new(filtered, point, rng)?;
    // The first locus's pull (the only next_locus that pulls).
    pipeline.point.phase = Phase::Pre;
    let mut libs: LocusIterator<Arc<HcRead>> =
        LocusIterator::new(&intervals).with_samples(ReadSamples::from_header(&header));
    let mut cutter = Cutter::new(
        contig,
        reads_id,
        contig_len,
        last_locus,
        Arc::clone(&ref_bases),
        sink,
        stats,
    );
    loop {
        pipeline.point.regions = cutter.regions_emitted();
        let (pos, pileup) = match libs.next_locus()? {
            LocusPoll::NeedReads => {
                pipeline.feed(&mut libs, cutter.cache(), rng)?;
                continue;
            }
            LocusPoll::Done => break,
            LocusPoll::Ready(pos, pileup) => (pos, pileup),
        };
        // isActive reads the pileup's reads, which the look-ahead below moves on from; it draws
        // nothing and depends on nothing below, so it runs first here.
        pipeline.point.at = pos;
        let ref_base = ref_base_at(checked_bases, name, pos)?;
        let state = is_active(pos, &pileup, libs.reads(), ref_base, sample_ploidy, mbq);
        // IntervalAlignmentContextIterator.next has moved LocusIteratorByState on to the next
        // interval locus before AssemblyRegionIterator gets this locus
        // (AssemblyRegionIterator.java:123): the reads starting there are pulled, and the
        // downsampler has drawn for them, before any region is loaded or applied below.
        pipeline.point.phase = Phase::Post;
        while !libs.look_ahead()? {
            pipeline.feed(&mut libs, cutter.cache(), rng)?;
        }
        if pos == last_locus {
            // Out of loci: drain the read stream into the cache before the cutter closes the
            // profile and loads the remaining regions. (The pop, the add and the pending-front
            // check that the cutter does first read no reads, so draining here, before them, is
            // the same as draining just before the last loads.)
            while let Some(read) = pipeline.next(rng)? {
                cutter.cache().push_back(Arc::new(read));
            }
        }
        cutter.step(state)?;
        if pos == last_locus {
            break;
        }
        pipeline.point.phase = Phase::Pre;
    }
    cutter.finish()?;
    stats
        .downsample_events
        .extend(pipeline.downsampler.events().iter().map(|e| {
            // The downsampler sees reads-header indices; RegionRunStats holds reference ones.
            // A shard's reads all lie on its one contig.
            debug_assert_eq!(e.contig, reads_id);
            DownsampleEvent { contig, ..*e }
        }));
    Ok(())
}
