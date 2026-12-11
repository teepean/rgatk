// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java (isActive) and LocusIteratorByState.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Activity chunks: the per-position work of HaplotypeCaller's traversal (the locus pileups and
//! `HaplotypeCallerEngine.isActive`) over a run of interval positions, as a side job on the
//! workers ([`crate::par::SideJobs`]).
//!
//! The pileup at a position is the reads with `start ≤ pos ≤ end`, in arrival order (the
//! positional downsampler's output order), minus those inside their adaptor there; it depends on
//! nothing else `LocusIteratorByState` carries (its look-ahead only decides when reads are
//! pulled). So a chunk `[start, end]` needs only the reads overlapping it, in arrival order, and
//! [`crate::pileup::pileup_elements_over_span`] gives the same elements in the same order as
//! [`crate::pileup::LocusIterator`]: `is_active` adds them up in the same order, bit for bit.
//!
//! The band-pass profile needs two numbers per position ([`PositionActivity`]): the probability,
//! and for `HIGH_QUALITY_SOFT_CLIPS` only `min(value as i32, 100)` (`ActivityProfile.processState`
//! takes `Double.intValue` and caps it at the propagation distance, at most 100; `Normal` acts as
//! 0).

use std::cell::RefCell;
use std::fmt;
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};

use rgatk_common::panic::{catch_quietly, Caught};

use crate::activity::{is_active, ActivityKind, ActivityState};
use crate::par::SideJob;
use crate::pileup::{pileup_elements_over_span, PileupElement};
use crate::regions::MIN_BASE_QUALITY_SCORE;
use crate::{HcError, HcRead};

/// The most soft-clip copies the profile can use: `MAX_PROB_PROPAGATION_DISTANCE` (50) plus the
/// largest filter size (50).
const MAX_SOFT_CLIPS: i32 = 100;

/// A worker's pileup buffers are kept for its next chunk unless they hold more elements than
/// this (about 6 MiB): a deep chunk does not pin its memory to the worker for the rest of the run.
const SCRATCH_KEEP_ELEMENTS: usize = 1 << 18;

thread_local! {
    /// The pileups of this thread's chunks, reused from one to the next.
    static SCRATCH: RefCell<Vec<Vec<PileupElement>>> = const { RefCell::new(Vec::new()) };
}

/// What the activity profile uses of a position's [`ActivityState`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PositionActivity {
    pub prob: f64,
    /// `min(value as i32, 100)` for `HighQualitySoftClips(value)`; 0 for `Normal`.
    pub soft_clips: u8,
}

impl PositionActivity {
    /// The summary of `state`.
    pub fn of(state: &ActivityState) -> Self {
        let soft_clips = match state.kind {
            // `value` is above 6.0 (`AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD`), so this is 6..=100.
            ActivityKind::HighQualitySoftClips(value) => (value as i32).clamp(0, MAX_SOFT_CLIPS),
            ActivityKind::Normal => 0,
        };
        PositionActivity {
            prob: state.prob,
            soft_clips: soft_clips as u8,
        }
    }

    /// A state at `pos` that the profile treats as the one summarised.
    pub fn state(self, pos: i32) -> ActivityState {
        ActivityState {
            pos,
            prob: self.prob,
            kind: if self.soft_clips > 0 {
                ActivityKind::HighQualitySoftClips(f64::from(self.soft_clips))
            } else {
                ActivityKind::Normal
            },
        }
    }
}

/// A run of interval positions `[start, end]` to compute the activity of.
#[derive(Debug, Clone)]
pub struct ActivityChunk {
    pub start: i32,
    /// Inclusive; `[start, end]` lies inside one interval and inside the reference contig.
    pub end: i32,
    /// The reads with `start ≤ self.end` and `end ≥ self.start`, in arrival order, none
    /// malformed.
    pub reads: Vec<Arc<HcRead>>,
    /// The contig's reference bases (index 0 is position 1).
    pub contig_ref: Arc<[u8]>,
    /// `--sample-ploidy`.
    pub ploidy: usize,
}

/// The activity of every position of `chunk`, in position order: what `is_active` gives on the
/// `LocusIterator`'s pileups. An empty pileup gives `(0.0, 0)`. Normal mode's
/// `--min-base-quality-score` ([`chunk_activity_with_mbq`]).
pub fn chunk_activity(chunk: &ActivityChunk) -> Result<Vec<PositionActivity>, HcError> {
    chunk_activity_with_mbq(chunk, MIN_BASE_QUALITY_SCORE)
}

/// [`chunk_activity`] with `is_active`'s `--min-base-quality-score` at `mbq` (the run's mode,
/// `crate::flow::EngineMode::min_base_quality`).
pub fn chunk_activity_with_mbq(
    chunk: &ActivityChunk,
    mbq: u8,
) -> Result<Vec<PositionActivity>, HcError> {
    SCRATCH.with_borrow_mut(|pileups| {
        pileup_elements_over_span(&chunk.reads, chunk.start, chunk.end, pileups)?;
        let mut out = Vec::with_capacity(pileups.len());
        let mut kept = 0;
        for (pos, elements) in (chunk.start..=chunk.end).zip(pileups.iter()) {
            let ref_base = chunk
                .contig_ref
                .get((pos - 1) as usize)
                .copied()
                .ok_or_else(|| {
                    HcError::Internal(format!(
                        "an activity chunk at {pos} is past the end of its reference"
                    ))
                })?;
            let state = is_active(pos, elements, &chunk.reads, ref_base, chunk.ploidy, mbq);
            out.push(PositionActivity::of(&state));
            kept += elements.capacity();
        }
        if kept > SCRATCH_KEEP_ELEMENTS {
            *pileups = Vec::new();
        }
        Ok(out)
    })
}

/// What became of a chunk job.
pub enum ChunkOutcome {
    /// It ran: the chunk's activity or its error.
    Done(Result<Vec<PositionActivity>, HcError>),
    /// It panicked; raise it again where its turn comes.
    Panicked(Caught),
    /// It was dropped unrun: the run stopped.
    Dropped,
}

impl fmt::Debug for ChunkOutcome {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ChunkOutcome::Done(result) => f.debug_tuple("Done").field(result).finish(),
            ChunkOutcome::Panicked(_) => f.write_str("Panicked(..)"),
            ChunkOutcome::Dropped => f.write_str("Dropped"),
        }
    }
}

/// The one-shot slot a chunk job fills; its reader takes the outcome once.
#[derive(Default)]
pub struct ChunkSlot {
    outcome: Mutex<Option<ChunkOutcome>>,
    filled: Condvar,
}

impl ChunkSlot {
    /// The lock; a panic while it was held (none can happen under it) would not matter.
    fn lock(&self) -> MutexGuard<'_, Option<ChunkOutcome>> {
        self.outcome.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn fill(&self, outcome: ChunkOutcome) {
        let mut slot = self.lock();
        debug_assert!(slot.is_none(), "a chunk slot filled twice");
        *slot = Some(outcome);
        drop(slot);
        self.filled.notify_all();
    }

    /// Waits until the job has run or been dropped, and takes its outcome. Every job fills its
    /// slot exactly once (see [`chunk_job`]), so this returns unless the outcome was taken
    /// already.
    pub fn wait(&self) -> ChunkOutcome {
        let mut slot = self.lock();
        loop {
            if let Some(outcome) = slot.take() {
                return outcome;
            }
            slot = self
                .filled
                .wait(slot)
                .unwrap_or_else(PoisonError::into_inner);
        }
    }

    /// The outcome if the job has run or been dropped (taken), None if not yet.
    pub fn try_take(&self) -> Option<ChunkOutcome> {
        self.lock().take()
    }
}

/// Fills its slot with [`ChunkOutcome::Dropped`] when dropped unfilled: the job holding it was
/// dropped unrun (or unwound past it).
struct FillOnDrop(Option<Arc<ChunkSlot>>);

impl FillOnDrop {
    fn fill(mut self, outcome: ChunkOutcome) {
        if let Some(slot) = self.0.take() {
            slot.fill(outcome);
        }
    }
}

impl Drop for FillOnDrop {
    fn drop(&mut self) {
        if let Some(slot) = self.0.take() {
            slot.fill(ChunkOutcome::Dropped);
        }
    }
}

/// `chunk` as a side job, and the slot it fills: with its activity (or error) once it has run,
/// with its panic if it panicked (caught: the job itself never panics), or with
/// [`ChunkOutcome::Dropped`] if the job is dropped unrun. The chunk's reads are released before
/// the slot is filled. Normal mode's `--min-base-quality-score` ([`chunk_job_with_mbq`]).
pub fn chunk_job(chunk: ActivityChunk) -> (SideJob, Arc<ChunkSlot>) {
    chunk_job_with_mbq(chunk, MIN_BASE_QUALITY_SCORE)
}

/// [`chunk_job`] whose activity is [`chunk_activity_with_mbq`] at `mbq`.
pub fn chunk_job_with_mbq(chunk: ActivityChunk, mbq: u8) -> (SideJob, Arc<ChunkSlot>) {
    let slot = Arc::new(ChunkSlot::default());
    let fill = FillOnDrop(Some(Arc::clone(&slot)));
    let job: SideJob = Box::new(move || {
        let outcome = match catch_quietly(|| chunk_activity_with_mbq(&chunk, mbq)) {
            Ok(result) => ChunkOutcome::Done(result),
            Err(panic) => ChunkOutcome::Panicked(panic),
        };
        drop(chunk);
        fill.fill(outcome);
    });
    (job, slot)
}
