// Ported from GATK 4.6.2.0 LocusIteratorByState.java, ReadStateManager.java, PerSampleReadStateManager.java, AlignmentStateMachine.java, IntervalAlignmentContextIterator.java, PileupElement.java, ReadUtils.java, SAMRecordToGATKReadAdapter.java and AssemblyRegionIterator.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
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
//! sample order, which for a single sample is plain arrival order.
//!
//! The iterator is fed incrementally (one contig, reads in coordinate order): `push` reads, poll
//! `next_locus` until it answers `NeedReads`, push more, and `finish` after the last read. A locus
//! is produced only once every read that can start at or before it has been pushed (a read
//! starting after it has arrived, or `finish` was called), so the output never depends on how the
//! input was batched. Only the reads overlapping the current locus, plus those pushed ahead of it,
//! are held.

use std::collections::VecDeque;

use crate::{CigarOp, HcError, HcRead, Interval};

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
    /// [`LocusIterator::reads`] until the next `push` or `next_locus`.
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

/// `LocusIteratorByState` + `IntervalAlignmentContextIterator` over one contig.
#[derive(Debug)]
pub struct LocusIterator {
    /// Unpadded intervals of the contig, sorted and disjoint.
    intervals: Vec<Interval>,
    /// Interval of the next locus to produce.
    interval: usize,
    /// Next locus to produce.
    locus: i32,
    /// Pushed reads not yet taken in (`ReadStateManager.iterator`).
    pending: VecDeque<HcRead>,
    /// Reads with a live state, in arrival order (`readStatesByAlignmentStart`).
    reads: Vec<HcRead>,
    states: Vec<ReadState>,
    /// The states have produced the current position and must step before the next.
    must_step: bool,
    last_pushed_start: Option<i32>,
    finished: bool,
}

impl LocusIterator {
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
            must_step: false,
            last_pushed_start: None,
            finished: false,
        }
    }

    /// Adds the next read of the contig (coordinate order, after filters and downsampling).
    pub fn push(&mut self, read: HcRead) {
        assert!(!self.finished, "push after finish");
        self.last_pushed_start = Some(read.start);
        self.pending.push_back(read);
    }

    /// No more reads will be pushed.
    pub fn finish(&mut self) {
        self.finished = true;
    }

    /// The reads the elements of the last produced pileup index.
    pub fn reads(&self) -> &[HcRead] {
        &self.reads
    }

    /// Every read that can start at or before `pos` has been pushed.
    fn complete_through(&self, pos: i64) -> bool {
        self.finished || self.last_pushed_start.is_some_and(|s| i64::from(s) > pos)
    }

    /// `PerSampleReadStateManager.updateReadStates`: step every state, dropping finished reads.
    fn step_states(&mut self) -> Result<(), HcError> {
        let mut keep = Vec::with_capacity(self.states.len());
        for (state, read) in self.states.iter_mut().zip(&self.reads) {
            keep.push(state.step(read)?.is_some());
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
            Some(s) => Some(s.genome_position(&self.reads[0])),
            None => self.pending.front().map(|r| i64::from(r.start)),
        }
    }

    /// `ReadStateManager.collectPendingReads` at `pos`: take in the pending reads starting there,
    /// each stepped onto its first reference base (reads that never reach one are dropped).
    fn collect_pending(&mut self, pos: i64) -> Result<(), HcError> {
        while self
            .pending
            .front()
            .is_some_and(|r| i64::from(r.start) == pos)
        {
            let read = self.pending.pop_front().unwrap();
            let mut state = ReadState::new();
            if state.step(&read)?.is_some() {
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
            let op = state.current.expect("live state").0;
            if op == CigarOp::Skip || is_base_inside_adaptor(read, pos) {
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

    /// The pileup of the next interval locus, or what is needed first.
    pub fn next_locus(&mut self) -> Result<LocusPoll, HcError> {
        loop {
            if self.interval >= self.intervals.len() {
                return Ok(LocusPoll::Done);
            }
            if self.must_step {
                self.step_states()?;
                self.must_step = false;
            }
            let locus = self.locus;
            let Some(pos) = self.libs_position() else {
                if !self.finished {
                    return Ok(LocusPoll::NeedReads);
                }
                // No more data: every remaining locus is empty.
                self.advance_locus();
                return Ok(LocusPoll::Ready(locus, Vec::new()));
            };
            if pos > i64::from(locus) {
                // Nothing covers the locus (IntervalAlignmentContextIterator's empty context).
                self.advance_locus();
                return Ok(LocusPoll::Ready(locus, Vec::new()));
            }
            if !self.complete_through(pos) {
                return Ok(LocusPoll::NeedReads);
            }
            self.collect_pending(pos)?;
            if self.states.is_empty() {
                // Every read starting here was dropped; look again.
                continue;
            }
            self.must_step = true;
            if pos == i64::from(locus) {
                let elements = self.pileup(locus);
                self.advance_locus();
                return Ok(LocusPoll::Ready(locus, elements));
            }
            // A position before the locus (padding or a gap between intervals): step past it.
        }
    }
}
