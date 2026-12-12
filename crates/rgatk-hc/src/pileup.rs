// Ported from GATK 4.6.2.0 LocusIteratorByState.java, ReadStateManager.java, SamplePartitioner.java, PerSampleReadStateManager.java, AlignmentStateMachine.java, IntervalAlignmentContextIterator.java, PileupElement.java, ReadUtils.java, SAMRecordToGATKReadAdapter.java, AssemblyRegionIterator.java and AssemblyBasedCallerUtils.java (getPileupsOverReference) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Locus pileups as HaplotypeCaller's `AssemblyRegionIterator` builds them
//! (AssemblyRegionIterator.java:93-97): `LocusIteratorByState(reads, DownsamplingMethod.NONE,
//! samples, header, includeReadsWithDeletionAtLoci = true)` wrapped in an
//! `IntervalAlignmentContextIterator` over the shard's unpadded intervals, so every locus of the
//! intervals gets a pileup, empty where nothing covers it.
//!
//! - Deletions are included (as `PileupElement.isDeletion`); soft-clipped and inserted bases never
//!   are; `N` (reference skip) elements are left out (LocusIteratorByState.java:300-302).
//! - A base inside the adaptor of a read with a well-defined fragment is left out
//!   (`ReadUtils.isBaseInsideAdaptor`, LocusIteratorByState.java:304, :337-339).
//! - Element order is read arrival order (`PerSampleReadStateManager.readStatesByAlignmentStart`
//!   appends and removes in place), i.e. the positional downsampler's output order.
//!
//! One sample is assumed: GATK keeps one read-state list per sample and concatenates them in
//! sample order, which for a single sample is plain arrival order. A read whose sample is not the
//! header's (its read group is not in the header, or has no `SM`) fails where `LocusIteratorByState`
//! takes it in, as `SamplePartitioner.submitRead` fails ([`ReadSamples`]; the traversal's iterator
//! checks, [`LocusIterator::with_samples`]).
//!
//! The iterator is fed incrementally (one contig, reads in coordinate order): `push` reads, poll
//! `next_locus` until it answers `NeedReads`, push more, and `finish` after the last read. A locus
//! is produced only once every read that can start at or before it has been pushed (a read
//! starting after it has arrived, or `finish` was called), so the output never depends on how the
//! input was batched. Only the reads overlapping the current locus, plus those pushed ahead of it,
//! are held.
//!
//! Reads are asked for exactly when GATK's iterators pull them: `IntervalAlignmentContextIterator`
//! holds `LocusIteratorByState`'s next non-empty context, and before handing out a locus it has
//! already moved that context on to the next interval locus. `next_locus` produces the pileup;
//! `look_ahead`, called once the pileup has been used, does the moving on, so a caller that acts
//! on the locus afterwards (the activity profile, region hand-off, QD draws) sees the reads GATK's
//! `AssemblyRegionIterator` has seen at that point.

use std::borrow::Borrow;
use std::collections::VecDeque;
use std::sync::Arc;

use noodles::sam;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

use crate::{CigarOp, HcError, HcRead, Interval};

/// The read groups whose reads `LocusIteratorByState`'s `SamplePartitioner` takes: those of the
/// header naming a sample (`SM`). The partitioner is built with the header's samples, and
/// `submitRead` fails (`IllegalStateException`) for a read whose sample, `ReadUtils.getSampleName`
/// (its read group's `SM`), is not one of them: a read group absent from the header or without
/// `SM` gives Java's `null`. (The `HasReadGroup` filter has already dropped reads without `RG`.)
#[derive(Debug, Clone, Default)]
pub struct ReadSamples {
    /// The IDs, in header order.
    ids: Arc<[Vec<u8>]>,
}

impl ReadSamples {
    pub fn from_header(header: &sam::Header) -> Self {
        ReadSamples {
            ids: header
                .read_groups()
                .iter()
                .filter(|(_, rg)| rg.other_fields().get(&rg_tag::SAMPLE).is_some())
                .map(|(id, _)| id.to_vec())
                .collect(),
        }
    }

    /// `SamplePartitioner.submitRead`'s check of `read`: its `RG` (a String) names a read group
    /// with a sample, else GATK's error (sample `null`: with one sample, a read group of the
    /// header with `SM` always names it).
    pub fn check(&self, read: &HcRead) -> Result<(), HcError> {
        let known = match read.data.get(b"RG") {
            Some(Value::String(id)) => self.ids.iter().any(|k| k.as_slice() == id.as_slice()),
            _ => false,
        };
        if known {
            Ok(())
        } else {
            Err(HcError::UnknownReadSample { sample: None })
        }
    }
}

const PAIRED: u16 = 0x1;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;

/// `PileupElement.DELETION_BASE` (`'D'`).
pub const DELETION_BASE: u8 = b'D';
/// `PileupElement.DELETION_QUAL`.
pub const DELETION_QUAL: u8 = 16;
/// `ReadUtils.DEFAULT_ADAPTOR_SIZE`.
const DEFAULT_ADAPTOR_SIZE: i32 = 100;

/// One read at one locus (GATK `PileupElement`, with its accessors evaluated).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PileupElement {
    /// Index of the read in [`LocusIterator::reads`] when the pileup was produced.
    pub read: usize,
    /// `getOffset`: the read offset of the base; for a deletion, the offset of the last base
    /// before it.
    pub offset: usize,
    /// `getBase`: [`DELETION_BASE`] for a deletion.
    pub base: u8,
    /// `getQual`: [`DELETION_QUAL`] for a deletion (raw, as stored: Java reads it as a signed byte).
    pub qual: u8,
    pub is_deletion: bool,
    /// `isBeforeDeletionStart`.
    pub before_deletion: bool,
    /// `isAfterDeletionEnd`.
    pub after_deletion: bool,
    /// `isBeforeInsertion`.
    pub before_insertion: bool,
    /// `isAfterInsertion`.
    pub after_insertion: bool,
    /// `isNextToSoftClip`.
    pub next_to_soft_clip: bool,
}

/// What [`LocusIterator::next_locus`] has to say.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LocusPoll {
    /// The pileup of the next interval locus (empty where nothing covers it). `read` indexes
    /// [`LocusIterator::reads`] until the next `look_ahead` or `next_locus`.
    Ready(i32, Vec<PileupElement>),
    /// More reads (or `finish`) are needed before the next locus is known.
    NeedReads,
    /// Every interval locus has been produced.
    Done,
}

/// `AlignmentStateMachine`: one read stepped along the reference.
#[derive(Debug, Clone, Copy)]
struct ReadState {
    /// `currentCigarElementOffset`.
    cigar_index: isize,
    /// `offsetIntoCurrentCigarElement`.
    offset_in_element: i64,
    /// `readOffset`.
    read_offset: i64,
    /// `genomeOffset`.
    genome_offset: i64,
    /// `currentElement`.
    current: Option<(CigarOp, u32)>,
}

fn malformed(read: &HcRead, what: &str) -> HcError {
    HcError::MalformedRead {
        read: read.name_str(),
        message: format!(
            "{what}. Cigar: {}. Although the SAM spec technically permits such reads, this is \
             often indicative of malformed files.",
            cigar_string(&read.cigar)
        ),
    }
}

fn cigar_string(cigar: &[(CigarOp, u32)]) -> String {
    cigar
        .iter()
        .map(|&(op, n)| {
            let c = match op {
                CigarOp::Match => 'M',
                CigarOp::Insertion => 'I',
                CigarOp::Deletion => 'D',
                CigarOp::Skip => 'N',
                CigarOp::SoftClip => 'S',
                CigarOp::HardClip => 'H',
                CigarOp::Pad => 'P',
                CigarOp::SequenceMatch => '=',
                CigarOp::SequenceMismatch => 'X',
            };
            format!("{n}{c}")
        })
        .collect()
}

impl ReadState {
    /// `initializeAsLeftEdge`.
    fn new() -> Self {
        ReadState {
            cigar_index: -1,
            offset_in_element: -1,
            read_offset: -1,
            genome_offset: -1,
            current: None,
        }
    }

    /// `getGenomePosition`.
    fn genome_position(&self, read: &HcRead) -> i64 {
        i64::from(read.start) + self.genome_offset
    }

    /// `stepForwardOnGenome` (AlignmentStateMachine.java:255-338): advance to the next
    /// reference base (M, =, X, D or N); `None` past the end of the read.
    fn step(&mut self, read: &HcRead) -> Result<Option<CigarOp>, HcError> {
        loop {
            let at_element_end = match self.current {
                None => true,
                Some((_, len)) => self.offset_in_element + 1 >= i64::from(len),
            };
            if at_element_end {
                self.cigar_index += 1;
                if (self.cigar_index as usize) < read.cigar.len() {
                    self.current = Some(read.cigar[self.cigar_index as usize]);
                    self.offset_in_element = -1;
                    // Re-check the new element's length (guards zero-length elements).
                    continue;
                }
                if matches!(self.current, Some((CigarOp::Deletion, _))) {
                    return Err(malformed(read, "read ends with deletion"));
                }
                self.offset_in_element = 0;
                self.read_offset = read.bases.len() as i64;
                self.current = None;
                self.genome_offset += 1;
                return Ok(None);
            }
            self.offset_in_element += 1;
            let (op, len) = self.current.expect("current cigar element");
            match op {
                CigarOp::HardClip | CigarOp::Pad => self.offset_in_element = i64::from(len),
                CigarOp::Insertion | CigarOp::SoftClip => {
                    self.offset_in_element = i64::from(len);
                    self.read_offset += i64::from(len);
                }
                CigarOp::Deletion => {
                    if self.read_offset < 0 {
                        return Err(malformed(read, "read starts with deletion"));
                    }
                    self.genome_offset += 1;
                    return Ok(Some(op));
                }
                CigarOp::Skip => {
                    self.genome_offset += 1;
                    return Ok(Some(op));
                }
                CigarOp::Match | CigarOp::SequenceMatch | CigarOp::SequenceMismatch => {
                    self.read_offset += 1;
                    self.genome_offset += 1;
                    return Ok(Some(op));
                }
            }
        }
    }

    /// `makePileupElement` and the `PileupElement` accessors (PileupElement.java).
    fn element(&self, read_index: usize, read: &HcRead) -> PileupElement {
        let (op, len) = self.current.expect("not an edge state");
        let ci = self.cigar_index as usize;
        let cigar = &read.cigar;
        let is_deletion = op == CigarOp::Deletion;
        let at_start = self.offset_in_element == 0;
        let at_end = self.offset_in_element == i64::from(len) - 1;
        let prev_op = ci.checked_sub(1).map(|i| cigar[i].0);
        let next_op = cigar.get(ci + 1).map(|e| e.0);
        let offset = self.read_offset as usize;
        PileupElement {
            read: read_index,
            offset,
            base: if is_deletion {
                DELETION_BASE
            } else {
                read.bases[offset]
            },
            qual: if is_deletion {
                DELETION_QUAL
            } else {
                read.quals[offset]
            },
            is_deletion,
            before_deletion: !is_deletion
                && at_end
                && next_on_genome(cigar, ci, true) == Some(CigarOp::Deletion),
            after_deletion: !is_deletion
                && at_start
                && next_on_genome(cigar, ci, false) == Some(CigarOp::Deletion),
            before_insertion: at_end && next_op == Some(CigarOp::Insertion),
            after_insertion: at_start && prev_op == Some(CigarOp::Insertion),
            next_to_soft_clip: (at_start && prev_op == Some(CigarOp::SoftClip))
                || (at_end && next_op == Some(CigarOp::SoftClip)),
        }
    }
}

/// `PileupElement.getNearestOnGenomeCigarElement`: the operator of the nearest M, =, X or D
/// element after (`forward`) or before element `ci`.
fn next_on_genome(cigar: &[(CigarOp, u32)], ci: usize, forward: bool) -> Option<CigarOp> {
    let on_genome = |op: CigarOp| {
        matches!(
            op,
            CigarOp::Match | CigarOp::SequenceMatch | CigarOp::SequenceMismatch | CigarOp::Deletion
        )
    };
    if forward {
        cigar[ci + 1..]
            .iter()
            .map(|e| e.0)
            .find(|&op| on_genome(op))
    } else {
        cigar[..ci]
            .iter()
            .rev()
            .map(|e| e.0)
            .find(|&op| on_genome(op))
    }
}

/// `GATKRead.mateIsUnmapped` (SAMRecordToGATKReadAdapter.java:456-462) of a paired read.
fn mate_is_unmapped(read: &HcRead) -> bool {
    read.flags & MATE_UNMAPPED != 0 || read.mate_contig.is_none() || read.mate_start.is_none()
}

/// `ReadUtils.hasWellDefinedFragmentSize` (ReadUtils.java:547-575).
fn has_well_defined_fragment_size(read: &HcRead) -> bool {
    if read.template_len == 0 || read.flags & PAIRED == 0 {
        return false;
    }
    if read.is_unmapped() || mate_is_unmapped(read) {
        return false;
    }
    let reverse = read.flags & REVERSE != 0;
    if reverse == (read.flags & MATE_REVERSE != 0) {
        return false;
    }
    let mate_start = read.mate_start.unwrap_or(0);
    if reverse {
        read.end > mate_start
    } else {
        read.start <= mate_start.wrapping_add(read.template_len)
    }
}

/// `ReadUtils.CANNOT_COMPUTE_ADAPTOR_BOUNDARY`.
const CANNOT_COMPUTE_ADAPTOR_BOUNDARY: i32 = i32::MIN;

/// `ReadUtils.getAdaptorBoundary` (ReadUtils.java:527-536), in Java `int` arithmetic.
fn adaptor_boundary(read: &HcRead) -> i32 {
    if !has_well_defined_fragment_size(read) {
        CANNOT_COMPUTE_ADAPTOR_BOUNDARY
    } else if read.flags & REVERSE != 0 {
        read.mate_start.unwrap_or(0).wrapping_sub(1)
    } else {
        read.start.wrapping_add(read.template_len.wrapping_abs())
    }
}

/// `ReadUtils.isBaseInsideAdaptor` (ReadUtils.java:1066-1072): `pos` (reference coordinate) is
/// in the adaptor of a read with a well-defined fragment of at most 100 bases (the signed
/// `TLEN` is compared, so a negative one always qualifies).
pub fn is_base_inside_adaptor(read: &HcRead, pos: i32) -> bool {
    let boundary = adaptor_boundary(read);
    if boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY || read.template_len > DEFAULT_ADAPTOR_SIZE {
        return false;
    }
    if read.flags & REVERSE != 0 {
        pos <= boundary
    } else {
        pos >= boundary
    }
}

/// The positions at which `read` has a pileup element: `[start, end]` minus the half-line
/// [`is_base_inside_adaptor`] excludes (forward reads: `pos >= boundary`; reverse reads:
/// `pos <= boundary`). `None` when that is empty.
///
/// Exact for a read that passed the HaplotypeCaller filters: it has no `N` element, so every
/// position of `[start, end]` carries an M/=/X base or a deletion, and the span is contiguous.
pub fn context_span(read: &HcRead) -> Option<(i32, i32)> {
    debug_assert!(
        read.cigar.iter().all(|&(op, _)| op != CigarOp::Skip),
        "a read with an N element has no contiguous context"
    );
    let (mut lo, mut hi) = (i64::from(read.start), i64::from(read.end));
    let boundary = adaptor_boundary(read);
    if boundary != CANNOT_COMPUTE_ADAPTOR_BOUNDARY && read.template_len <= DEFAULT_ADAPTOR_SIZE {
        if read.flags & REVERSE != 0 {
            lo = lo.max(i64::from(boundary) + 1);
        } else {
            hi = hi.min(i64::from(boundary) - 1);
        }
    }
    (lo <= hi).then_some((lo as i32, hi as i32))
}

/// The error `LocusIterator` raises when it takes `read` in (`ReadStateManager.collectPendingReads`
/// stepping the read onto its first reference base): a read whose first reference element is a
/// deletion, as a leading pad lets through the filters (`1P2D50M`). `None` for any other read.
pub fn first_step_error(read: &HcRead) -> Option<HcError> {
    ReadState::new().step(read).err()
}

/// One position's pileup from [`pileups_over_span`]: the elements, and for each the read's CIGAR
/// element index and offset into that element (`PileupElement.getCurrentCigarOffset` and
/// `getOffsetInCurrentCigar`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SpanPileup {
    pub elements: Vec<PileupElement>,
    pub cigar_positions: Vec<(usize, usize)>,
}

/// `AssemblyBasedCallerUtils.getPileupsOverReference` (AssemblyBasedCallerUtils.java:579-602)
/// after its sort: a fresh `LocusIteratorByState(reads, NO_DOWNSAMPLING, samples, header,
/// includeReadsWithDeletionAtLoci = true)` over `reads`, which must already be in
/// `ReadCoordinateComparator` order, giving one pileup per position of `start..=end` (empty where
/// nothing covers it). Element `read` fields index `reads`.
///
/// As in [`LocusIterator`]: deletions are included, `N` elements and bases inside the read's
/// adaptor are not, and elements come in read order (LocusIteratorByState's per-sample state list
/// keeps arrival order, so a position's elements are the covering reads in input order).
///
/// Every read is stepped to its end, so a read starting or ending with a deletion is the
/// `MalformedRead` error wherever it lies (GATK raises it once its iterator reaches the read).
pub fn pileups_over_span<R: Borrow<HcRead>>(
    reads: &[R],
    start: i32,
    end: i32,
) -> Result<Vec<SpanPileup>, HcError> {
    let len = usize::try_from(i64::from(end) - i64::from(start) + 1).unwrap_or(0);
    let mut out = vec![SpanPileup::default(); len];
    for_each_element(reads, start, end, |at, state, element| {
        let p = &mut out[at];
        p.elements.push(element);
        p.cigar_positions
            .push((state.cigar_index as usize, state.offset_in_element as usize));
    })?;
    Ok(out)
}

/// The elements of [`pileups_over_span`], without the CIGAR positions, into `out`: one pileup
/// per position of `start..=end` (empty where nothing covers it), the same elements in the same
/// order. `out` is cleared first and its pileups' buffers reused. On an error `out` holds
/// whatever was built before it.
pub fn pileup_elements_over_span<R: Borrow<HcRead>>(
    reads: &[R],
    start: i32,
    end: i32,
    out: &mut Vec<Vec<PileupElement>>,
) -> Result<(), HcError> {
    let len = usize::try_from(i64::from(end) - i64::from(start) + 1).unwrap_or(0);
    out.truncate(len);
    out.iter_mut().for_each(Vec::clear);
    out.resize_with(len, Vec::new);
    for_each_element(reads, start, end, |at, _, element| out[at].push(element))
}

/// The stepping loop of [`pileups_over_span`]: each read in order stepped to its end, and `each`
/// called with the index in `start..=end`, the read's state and the element, for every element
/// on that span. A malformed read is an error wherever it lies.
fn for_each_element<R: Borrow<HcRead>>(
    reads: &[R],
    start: i32,
    end: i32,
    mut each: impl FnMut(usize, &ReadState, PileupElement),
) -> Result<(), HcError> {
    for (i, read) in reads.iter().enumerate() {
        let read = read.borrow();
        let mut state = ReadState::new();
        while state.step(read)?.is_some() {
            let pos = state.genome_position(read);
            if pos < i64::from(start) || pos > i64::from(end) {
                continue;
            }
            if excluded(&state, read, pos as i32) {
                continue;
            }
            each(
                (pos - i64::from(start)) as usize,
                &state,
                state.element(i, read),
            );
        }
    }
    Ok(())
}

/// An `N` element, or a base inside the read's adaptor: left out of the pileup.
fn excluded(state: &ReadState, read: &HcRead, pos: i32) -> bool {
    let op = state.current.expect("live state").0;
    op == CigarOp::Skip || is_base_inside_adaptor(read, pos)
}

/// `LocusIteratorByState` + `IntervalAlignmentContextIterator` over one contig.
///
/// `R` is how a read is held: owned (`HcRead`, the default) or shared (`Arc<HcRead>`, as the
/// region traversal stores each read once for the pileups and the region read cache).
#[derive(Debug)]
pub struct LocusIterator<R: Borrow<HcRead> = HcRead> {
    /// Unpadded intervals of the contig, sorted and disjoint.
    intervals: Vec<Interval>,
    /// Interval of the next locus to produce.
    interval: usize,
    /// Next locus to produce.
    locus: i32,
    /// Pushed reads not yet taken in (`ReadStateManager.iterator`).
    pending: VecDeque<R>,
    /// Reads with a live state, in arrival order (`readStatesByAlignmentStart`).
    reads: Vec<R>,
    states: Vec<ReadState>,
    /// `IntervalAlignmentContextIterator.currentAlignmentContext` when it is a real
    /// `LocusIteratorByState` context: the states sit at this position, where their pileup is
    /// not empty, and have not stepped past it yet (so [`LocusIterator::reads`] still indexes the
    /// pileup produced there).
    held: Option<i64>,
    last_pushed_start: Option<i32>,
    finished: bool,
    /// The sample check of the reads taken in ([`LocusIterator::with_samples`]); none: every
    /// read is taken.
    samples: Option<ReadSamples>,
}

impl<R: Borrow<HcRead>> LocusIterator<R> {
    /// An iterator over every locus of `intervals`: the unpadded intervals of one contig, sorted
    /// and disjoint (as `parse_intervals` and `whole_contigs` produce them).
    pub fn new(intervals: &[Interval]) -> Self {
        for w in intervals.windows(2) {
            assert!(
                w[0].contig == w[1].contig && w[0].end < w[1].start,
                "intervals must be on one contig, sorted and disjoint"
            );
        }
        assert!(intervals.iter().all(|i| i.start >= 1 && i.start <= i.end));
        LocusIterator {
            intervals: intervals.to_vec(),
            interval: 0,
            locus: intervals.first().map_or(0, |i| i.start),
            pending: VecDeque::new(),
            reads: Vec::new(),
            states: Vec::new(),
            held: None,
            last_pushed_start: None,
            finished: false,
            samples: None,
        }
    }

    /// The iterator with `SamplePartitioner`'s check: taking in a read whose sample is not the
    /// header's fails ([`ReadSamples::check`]), before any read taken in at that locus is stepped
    /// (`ReadStateManager.collectPendingReads` submits them all first).
    pub fn with_samples(mut self, samples: ReadSamples) -> Self {
        self.samples = Some(samples);
        self
    }

    /// Adds the next read of the contig (coordinate order, after filters and downsampling).
    pub fn push(&mut self, read: R) {
        assert!(!self.finished, "push after finish");
        self.last_pushed_start = Some(read.borrow().start);
        self.pending.push_back(read);
    }

    /// No more reads will be pushed.
    pub fn finish(&mut self) {
        self.finished = true;
    }

    /// The reads the elements of the last produced pileup index (until `look_ahead`).
    pub fn reads(&self) -> &[R] {
        &self.reads
    }

    /// Every read that can start at or before `pos` has been pushed.
    fn complete_through(&self, pos: i64) -> bool {
        self.finished || self.last_pushed_start.is_some_and(|s| i64::from(s) > pos)
    }

    /// `PerSampleReadStateManager.updateReadStates`: step every state, dropping finished reads.
    ///
    /// GATK steps the read states as soon as it has built a context, so a read ending in a
    /// deletion fails one context earlier in GATK than here (no pull or RNG effect).
    fn step_states(&mut self) -> Result<(), HcError> {
        let mut keep = Vec::with_capacity(self.states.len());
        for (state, read) in self.states.iter_mut().zip(&self.reads) {
            keep.push(state.step(read.borrow())?.is_some());
        }
        let mut k = keep.iter();
        self.states.retain(|_| *k.next().unwrap());
        let mut k = keep.iter();
        self.reads.retain(|_| *k.next().unwrap());
        Ok(())
    }

    /// The position the next `LocusIteratorByState` step works on: that of the live states, else
    /// the start of the next pending read.
    fn libs_position(&self) -> Option<i64> {
        match self.states.first() {
            Some(s) => Some(s.genome_position(self.reads[0].borrow())),
            None => self.pending.front().map(|r| i64::from(r.borrow().start)),
        }
    }

    /// `ReadStateManager.collectPendingReads` at `pos`: take in the pending reads starting there
    /// (with [`LocusIterator::with_samples`], each checked first: `SamplePartitioner.submitRead`),
    /// each stepped onto its first reference base (reads that never reach one are dropped).
    fn collect_pending(&mut self, pos: i64) -> Result<(), HcError> {
        if let Some(samples) = &self.samples {
            // submitRead, for each read of the locus, before any state is made
            for read in &self.pending {
                let read: &HcRead = read.borrow();
                if i64::from(read.start) != pos {
                    break;
                }
                samples.check(read)?;
            }
        }
        while self
            .pending
            .front()
            .is_some_and(|r| i64::from(r.borrow().start) == pos)
        {
            let read = self.pending.pop_front().unwrap();
            let mut state = ReadState::new();
            if state.step(read.borrow())?.is_some() {
                self.states.push(state);
                self.reads.push(read);
            }
        }
        Ok(())
    }

    /// The `LocusIteratorByState` pileup at `pos` (LocusIteratorByState.java:285-326).
    fn pileup(&self, pos: i32) -> Vec<PileupElement> {
        let mut out = Vec::with_capacity(self.states.len());
        for (i, (state, read)) in self.states.iter().zip(&self.reads).enumerate() {
            let read = read.borrow();
            if excluded(state, read, pos) {
                continue;
            }
            out.push(state.element(i, read));
        }
        out
    }

    /// Moves to the next interval locus.
    fn advance_locus(&mut self) {
        let iv = &self.intervals[self.interval];
        if self.locus < iv.end {
            self.locus += 1;
        } else {
            self.interval += 1;
            if let Some(next) = self.intervals.get(self.interval) {
                self.locus = next.start;
            }
        }
    }

    /// `IntervalAlignmentContextIterator.advanceAlignmentContextToCurrentInterval`
    /// (IntervalAlignmentContextIterator.java:93-109) over `LocusIteratorByState.next`
    /// (`lazyLoadNextAlignmentContext`, LocusIteratorByState.java:285-326): moves the states to
    /// their first non-empty pileup at or after `target`, taking in the reads that start at each
    /// position on the way. `Ok(false)`: more reads (or `finish`) are needed first. `Ok(true)`:
    /// there, or out of reads (`held` is `None`).
    fn advance_context(&mut self, target: i64) -> Result<bool, HcError> {
        loop {
            if let Some(held) = self.held {
                if held >= target {
                    return Ok(true);
                }
                // updateReadStates: GATK steps right after building the pileup; stepping here,
                // when the next one is wanted, keeps `reads` valid for the last pileup.
                self.step_states()?;
                self.held = None;
            }
            let Some(pos) = self.libs_position() else {
                return Ok(self.finished);
            };
            if !self.complete_through(pos) {
                return Ok(false);
            }
            self.collect_pending(pos)?;
            if self.states.is_empty() {
                // Every read starting here was dropped; look again.
                continue;
            }
            let pos32 = pos as i32;
            if self
                .states
                .iter()
                .zip(&self.reads)
                .all(|(state, read)| excluded(state, read.borrow(), pos32))
            {
                // No element: LocusIteratorByState produces no context here and moves on.
                self.step_states()?;
            } else {
                self.held = Some(pos);
            }
        }
    }

    /// The pileup of the next interval locus, or what is needed first
    /// (`IntervalAlignmentContextIterator.next`, IntervalAlignmentContextIterator.java:57-87:
    /// the held context if it is at the locus, else an empty pileup).
    ///
    /// Call [`LocusIterator::look_ahead`] after using the pileup, as GATK has done by the time
    /// `AssemblyRegionIterator` sees the locus.
    pub fn next_locus(&mut self) -> Result<LocusPoll, HcError> {
        if self.interval >= self.intervals.len() {
            return Ok(LocusPoll::Done);
        }
        let locus = self.locus;
        if !self.advance_context(i64::from(locus))? {
            return Ok(LocusPoll::NeedReads);
        }
        let elements = if self.held == Some(i64::from(locus)) {
            self.pileup(locus)
        } else {
            // Nothing covers the locus (IntervalAlignmentContextIterator's empty context).
            Vec::new()
        };
        self.advance_locus();
        Ok(LocusPoll::Ready(locus, elements))
    }

    /// The read look-ahead of `IntervalAlignmentContextIterator.next`: before it hands out a
    /// locus, GATK's iterator moves on to the next interval locus and, if the context it holds is
    /// before that locus, advances `LocusIteratorByState` to its first context at or after it
    /// (IntervalAlignmentContextIterator.java:66-69, 72-82, 93-101), taking in every read that
    /// starts up to that context and peeking at the next one. After the last locus it pulls
    /// nothing (`currentInterval` is null).
    ///
    /// `Ok(false)`: push more reads (or `finish`) and call again. The elements of the pileup
    /// [`LocusIterator::next_locus`] just produced no longer index [`LocusIterator::reads`]
    /// once this has been called.
    pub fn look_ahead(&mut self) -> Result<bool, HcError> {
        if self.interval >= self.intervals.len() {
            return Ok(true);
        }
        self.advance_context(i64::from(self.locus))
    }
}
