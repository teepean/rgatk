// Ported from GATK 4.6.2.0 AssemblyRegionIterator.java, IntervalAlignmentContextIterator.java, AssemblyRegion.java, AssemblyRegionWalker.java, MultiIntervalLocalReadShard.java, PushToPullIterator.java, ReadCachingIterator.java, IntervalUtils.java, ReadUtils.java and AssemblyRegionArgumentCollection.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The `AssemblyRegionWalker` traversal up to the assembly regions (AssemblyRegionWalker.java:
//! 157-207 with `AssemblyRegionIterator`): one shard per contig holding all of its intervals, the
//! shard's reads (query over the intervals padded by 100 → IUPAC transform → HC read filters →
//! positional downsampler), locus pileups over the unpadded intervals, `isActive` at every locus,
//! the band-pass activity profile, and regions filled with their reads.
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
use crate::pileup::{LocusIterator, LocusPoll};
use crate::profile::{BandPassActivityProfile, RegionSpan};
use crate::{
    is_active, iupac_transform, padded, passes_hc_filters, DownsampleEvent, HcError, HcRead,
    Interval, PositionalDownsampler, ReadSource,
};

/// `--min-assembly-region-size` default.
pub const MIN_ASSEMBLY_REGION_SIZE: i32 = 50;
/// `--max-assembly-region-size` default.
pub const MAX_ASSEMBLY_REGION_SIZE: i32 = 300;
/// `--assembly-region-padding` default (also the shard's read-query padding).
pub const ASSEMBLY_REGION_PADDING: i32 = 100;
/// `--min-base-quality-score` default.
pub const MIN_BASE_QUALITY_SCORE: u8 = 10;

/// An assembly region with its reads (GATK `AssemblyRegion` as the iterator hands it out).
#[derive(Clone)]
pub struct AssemblyRegion {
    pub span: RegionSpan,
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
            .field("padded_start", &self.padded_start)
            .field("padded_end", &self.padded_end)
            .field("reads", &self.reads)
            .field("contig_ref_len", &self.contig_ref.len())
            .finish()
    }
}

impl AssemblyRegion {
    /// A region without reads or reference, padded by [`ASSEMBLY_REGION_PADDING`] within a
    /// contig of `contig_len` bases.
    pub fn new(span: RegionSpan, contig_len: i32) -> Self {
        AssemblyRegion {
            span,
            padded_start: (span.start - ASSEMBLY_REGION_PADDING).max(1),
            padded_end: span
                .end
                .saturating_add(ASSEMBLY_REGION_PADDING)
                .min(contig_len),
            reads: Vec::new(),
            contig_ref: Arc::from(Vec::new()),
        }
    }

    /// A region without reads on the contig `contig_ref` (its length is the contig's).
    pub fn with_reference(span: RegionSpan, contig_ref: Arc<[u8]>) -> Self {
        let mut region = AssemblyRegion::new(span, contig_ref.len() as i32);
        region.contig_ref = contig_ref;
        region
    }

    /// `getPaddedSpan().overlaps(read)` for a read of the region's contig.
    fn overlaps(&self, read: &HcRead) -> bool {
        read.start <= self.padded_end && read.end >= self.padded_start
    }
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
    let dict = reference.dictionary();
    let mut out = Vec::new();
    let contigs: Vec<(String, i32)> = source
        .header()
        .reference_sequences()
        .iter()
        .map(|(name, rs)| {
            (
                String::from_utf8_lossy(name).into_owned(),
                usize::from(rs.length()) as i32,
            )
        })
        .collect();
    for (id, (name, length)) in contigs.into_iter().enumerate() {
        // A reads contig the reference lacks passes GATK's dictionary check (BAM); GATK fails
        // only once a read there passes its filters (oracle cases in tests/golden/hc/dict/).
        let Some(contig) = dict.iter().position(|(n, _)| *n == name) else {
            if source.has_filtered_reads(id)? {
                return Err(HcError::ContigNotInReference {
                    contig: name,
                    dictionary: dict.iter().map(|(n, _)| n.clone()).collect(),
                });
            }
            continue;
        };
        out.push(Interval {
            contig,
            start: 1,
            end: length,
        });
    }
    Ok(out)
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

/// The shard read stream after the filters: `MultiIntervalLocalReadShard.iterator`'s
/// `ReadsDownsamplingIterator` (a `PushToPullIterator`, PushToPullIterator.java) over the
/// filtered reads, one element ahead.
struct ReadPipeline<I: Iterator<Item = Result<HcRead, HcError>>> {
    input: Peekable<I>,
    downsampler: PositionalDownsampler,
    cached: VecDeque<HcRead>,
    next: Option<HcRead>,
}

impl<I: Iterator<Item = Result<HcRead, HcError>>> ReadPipeline<I> {
    /// The constructor advances to the first element.
    fn new(input: I, rng: &mut dyn RunRandom) -> Result<Self, HcError> {
        let mut p = ReadPipeline {
            input: input.peekable(),
            downsampler: PositionalDownsampler::new(MAX_READS_PER_ALIGNMENT_START),
            cached: VecDeque::new(),
            next: None,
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
        libs: &mut LocusIterator,
        cache: &mut VecDeque<Arc<HcRead>>,
        rng: &mut dyn RunRandom,
    ) -> Result<(), HcError> {
        match self.next(rng)? {
            Some(read) => {
                // ReadCachingIterator: the region read cache keeps its own handle.
                cache.push_back(Arc::new(read.clone()));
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
pub type RegionSink<'a> = dyn FnMut(AssemblyRegion, u64) -> Result<(), HcError> + 'a;

/// Regions of one shard on their way out: fills each loaded region with its reads and hands
/// the previous one to the sink (`AssemblyRegionIterator.next` / `fillNextAssemblyRegionWithReads`).
struct RegionLoader<'s> {
    contig_len: i32,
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
        let mut region = AssemblyRegion::new(span, self.contig_len);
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

/// `AssemblyRegionWalker.traverse` up to `apply`: the assembly regions of `intervals` (sorted and
/// merged as `parse_intervals` gives them, or [`whole_contigs_in_reads_order`] without `-L`),
/// each handed to `sink` with its reads and its index, in traversal order. Consecutive intervals on one contig
/// form one shard (`IntervalUtils.groupIntervalsByContig`). No intervals: nothing is traversed.
///
/// `sample_ploidy` is `--sample-ploidy` (activity uses at least 2); `rng` is the run's
/// `Utils.getRandomGenerator()` ([`RunRandom`]). Input whose header has more than one sample is rejected.
pub fn find_regions(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    sample_ploidy: usize,
    rng: &mut dyn RunRandom,
    sink: &mut RegionSink<'_>,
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
        run_shard(
            source,
            reference,
            name,
            shard,
            sample_ploidy,
            rng,
            sink,
            &mut stats,
        )?;
    }
    Ok(stats)
}

/// One `MultiIntervalLocalReadShard` through `AssemblyRegionIterator`
/// (`loadNextAssemblyRegion`, AssemblyRegionIterator.java:119-190).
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
) -> Result<(), HcError> {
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
    let ref_bases: Arc<[u8]> = reference.contig_bases_shared(name)?;
    let last_locus = intervals.last().expect("non-empty shard").end;

    let query = source.query(contig, &padded_intervals)?;
    // Pre-filter IUPAC transformer on every read, then the HC read filters.
    let filtered = query.filter_map(|r| match r {
        Err(e) => Some(Err(e)),
        Ok(mut read) => match iupac_transform(&mut read) {
            Err(e) => Some(Err(e)),
            Ok(()) => passes_hc_filters(&read, &header).then_some(Ok(read)),
        },
    });
    let mut pipeline = ReadPipeline::new(filtered, rng)?;
    let mut libs = LocusIterator::new(&intervals);
    let mut profile = BandPassActivityProfile::new(contig, contig_len);
    let mut pending: VecDeque<RegionSpan> = VecDeque::new();
    let mut loader = RegionLoader {
        contig_len,
        contig_ref: Arc::clone(&ref_bases),
        cache: VecDeque::new(),
        previous_reads: None,
        held: None,
        sink,
        stats,
    };
    loop {
        let (pos, pileup) = match libs.next_locus()? {
            LocusPoll::NeedReads => {
                pipeline.feed(&mut libs, &mut loader.cache, rng)?;
                continue;
            }
            LocusPoll::Done => break,
            LocusPoll::Ready(pos, pileup) => (pos, pileup),
        };
        // isActive reads the pileup's reads, which the look-ahead below moves on from; it draws
        // nothing and depends on nothing below, so it runs first here.
        let ref_base = *ref_bases.get((pos - 1) as usize).ok_or_else(|| {
            HcError::Interval(format!(
                "{name}:{pos} is past the end of the reference contig"
            ))
        })?;
        let state = is_active(
            pos,
            &pileup,
            libs.reads(),
            ref_base,
            sample_ploidy,
            MIN_BASE_QUALITY_SCORE,
        );
        // IntervalAlignmentContextIterator.next has moved LocusIteratorByState on to the next
        // interval locus before AssemblyRegionIterator gets this locus
        // (AssemblyRegionIterator.java:123): the reads starting there are pulled, and the
        // downsampler has drawn for them, before any region is loaded or applied below.
        while !libs.look_ahead()? {
            pipeline.feed(&mut libs, &mut loader.cache, rng)?;
        }
        // Pop before adding the locus; a locus that does not follow the profile forces
        // conversion (an -L gap).
        if !profile.is_empty() {
            let force = pos != profile.end() + 1;
            pending.extend(profile.pop_ready(
                force,
                MAX_ASSEMBLY_REGION_SIZE,
                MIN_ASSEMBLY_REGION_SIZE,
            ));
        }
        profile.add(state);
        // A pending region is ready once the locus is past its padded span; one per locus.
        let mut next_region = None;
        if let Some(front) = pending.front() {
            if pos > AssemblyRegion::new(*front, contig_len).padded_end {
                next_region = pending.pop_front();
            }
        }
        if pos == last_locus {
            // Out of loci: drain the read stream into the cache and close the profile.
            while let Some(read) = pipeline.next(rng)? {
                loader.cache.push_back(Arc::new(read));
            }
            if !profile.is_empty() {
                pending.extend(profile.pop_ready(
                    true,
                    MAX_ASSEMBLY_REGION_SIZE,
                    MIN_ASSEMBLY_REGION_SIZE,
                ));
            }
            if next_region.is_none() {
                next_region = pending.pop_front();
            }
        }
        if let Some(span) = next_region {
            loader.load(span)?;
        }
        if pos == last_locus {
            while let Some(span) = pending.pop_front() {
                loader.load(span)?;
            }
            break;
        }
    }
    loader.finish()?;
    loader
        .stats
        .downsample_events
        .extend(pipeline.downsampler.events().iter().map(|e| {
            // The downsampler sees reads-header indices; RegionRunStats holds reference ones.
            // A shard's reads all lie on its one contig.
            debug_assert_eq!(e.contig, reads_id);
            DownsampleEvent { contig, ..*e }
        }));
    Ok(())
}
