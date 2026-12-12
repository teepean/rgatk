// Ported from GATK 4.6.2.0 PushToPullIterator.java, LocusIteratorByState.java, ReadStateManager.java, SamplePartitioner.java, IntervalAlignmentContextIterator.java and ReadsDownsamplingIterator.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The read front: for one shard, the point of the sequential reader's loop (`run_shard` in
//! `regions.rs`) at which each input read is submitted to the positional downsampler, and at
//! which a malformed read is collected, computed from the reads alone.
//!
//! A reader that runs ahead of the pileups (the chunked reader) drives a [`ReadFront`] instead of
//! the pull chain: it submits reads in input order, and before each submit it knows the point at
//! which the sequential reader would make it ([`ReadFront::next_submit`]). That tells it when a
//! downsampler draw must wait, and where a read-stream error belongs in region order.
//!
//! # Points
//!
//! A [`Point`] is an iteration of `run_shard`'s loop (`at`, an interval locus) and a phase:
//! - [`Phase::Setup`]: `ReadPipeline::new`, before any locus;
//! - [`Phase::Pre`]: the first locus's `next_locus` pull, before its reference check;
//! - [`Phase::Post`]: the look-ahead pulls (and at the last locus the drain), after `is_active`
//!   and before the cutter's step.
//!
//! Within one phase, `pull` is the arrival index (0-based, downsampler output order) of the read
//! whose pull triggers the point, and a fill (`collect: false`) comes before a collection at the
//! same pull: the fill runs inside the pull, and `LocusIteratorByState` collects after it.
//!
//! # The rules
//!
//! `PushToPullIterator` holds one read ahead and a cache of one finalized start group, so the
//! downsampler is filled (the submits of a group's reads after its first, and the next group's
//! first read) exactly when the **last read of the previous group is pulled**. The shard's first
//! group and the next group's first read are submitted in `Setup`.
//!
//! `LocusIteratorByState` pulls read r_j when it needs every read starting at or before a
//! position `c ≥ start(r_{j-1})` (`complete_through`), and it walks positions up to the context
//! it stops at: at the first locus, the first context position `≥ f`; in the look-ahead at locus
//! q, the first context position `≥ t(q)`, the next interval locus. The context positions E are
//! the union of the arrived reads' [`context_span`]s (`[start, end]` minus the adaptor half-line;
//! the filters leave no `N`). So the pull of a read needing `c ≥ x` happens at the first
//! iteration whose demand reaches x, which is decided by `e = max{E < x}`:
//!
//! ```text
//! point(x):  e = spans.max_below(x)
//!            if e is None or e < f:  (f, Pre)
//!            q = greatest interval locus ≤ e
//! fill(x)    = point(x) with at = min(q, l), phase Post        (when e ≥ f)
//! collect(s) = point(s) when e < f; (q, Post) when q < l; None when q ≥ l
//! ```
//!
//! - After a submit that finalizes a group, the next submit is at `fill(X)`, X the start of the
//!   second-to-last read arrived (none: −∞, the first locus's pull), `pull` the last read's index.
//! - A malformed read at start s (the `1P2D…` case, [`first_step_error`]) fails when LIBS
//!   collects it: at `collect(s)`, with `pull` the index of the read after its group (LIBS needs
//!   a read starting after s first), `u64::MAX` for the shard's last group. At the last locus the
//!   rest of the stream is drained past LIBS, so a read LIBS has not collected by the iteration
//!   before is never collected, and the sequential reader reports no error for it.
//! - A read whose sample is not the header's ([`ReadSamples::check`], with
//!   [`ReadFront::with_samples`]) fails at the same point: `SamplePartitioner.submitRead` runs as
//!   LIBS collects the group, for every read of it before any is stepped, so the group's first
//!   such read gives the error, before any malformed read of the group.
//!
//! The rules are checked against a trace of the sequential reader on every fixture
//! (`tests/read_front.rs`, `read_front_predicts_sequential_submits`).

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::downsample::MAX_READS_PER_ALIGNMENT_START;
use crate::pileup::{context_span, first_step_error, ReadSamples};
use crate::regions::RunRandom;
use crate::{DownsampleEvent, HcError, HcRead, Interval, PositionalDownsampler};

/// Where in an iteration of the sequential reader's loop a point is (in this order).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Phase {
    /// `ReadPipeline::new`: the shard's first downsampler fill, before any locus.
    Setup,
    /// The first locus's `next_locus` pull, before its reference check.
    Pre,
    /// The look-ahead pulls, or the last locus's drain: after `is_active`, before the cutter.
    Post,
}

/// A point of the sequential reader's loop, ordered by its fields in this order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Point {
    /// The interval locus of the iteration.
    pub at: i32,
    pub phase: Phase,
    /// The arrival index of the read whose pull triggers the point (0 in `Setup`).
    pub pull: u64,
    /// A collection by LIBS (after the pull), not a downsampler fill (inside it).
    pub collect: bool,
}

/// The context positions of the reads arrived so far: the union of their [`context_span`]s, as
/// merged disjoint spans.
#[derive(Debug, Clone, Default)]
pub struct ContextSpans {
    /// start → end (inclusive), disjoint and not abutting.
    spans: BTreeMap<i32, i32>,
}

impl ContextSpans {
    pub fn new() -> ContextSpans {
        ContextSpans::default()
    }

    /// Adds the positions `lo..=hi`.
    pub fn add(&mut self, lo: i32, hi: i32) {
        debug_assert!(lo <= hi);
        let (mut lo, mut hi) = (lo, hi);
        // Merge every span that overlaps or abuts [lo, hi]: they are the last ones starting at
        // or before hi + 1.
        while let Some((&s, &e)) = self.spans.range(..=hi.saturating_add(1)).next_back() {
            if e.saturating_add(1) < lo {
                break;
            }
            self.spans.remove(&s);
            lo = lo.min(s);
            hi = hi.max(e);
        }
        self.spans.insert(lo, hi);
    }

    /// The greatest context position below `x`.
    pub fn max_below(&self, x: i32) -> Option<i32> {
        let (_, &e) = self.spans.range(..x).next_back()?;
        Some(e.min(x - 1))
    }

    /// Drops the spans ending before `x`, except the greatest of them: [`ContextSpans::max_below`]
    /// of any `x' ≥ x` is unchanged.
    pub fn prune_before(&mut self, x: i32) {
        let ended: Vec<i32> = self
            .spans
            .iter()
            .take_while(|(_, &e)| e < x)
            .map(|(&s, _)| s)
            .collect();
        if let Some((_, older)) = ended.split_last() {
            for s in older {
                self.spans.remove(s);
            }
        }
    }

    /// The number of spans held.
    pub fn len(&self) -> usize {
        self.spans.len()
    }

    pub fn is_empty(&self) -> bool {
        self.spans.is_empty()
    }
}

/// A read the downsampler finalized, in output order.
#[derive(Debug)]
pub struct Arrived {
    pub read: Arc<HcRead>,
    /// For a read LIBS fails on ([`first_step_error`]): where the sequential reader collects it,
    /// and the error. `None` for a good read, and for a malformed one it never collects.
    pub malformed: Option<(Point, HcError)>,
    /// LIBS fails on the read wherever it collects it: it is in no pileup, whether or not
    /// `malformed` says where it is collected.
    pub fails: bool,
}

/// One shard's downsampler, driven in input order, with the point of each submit (module
/// documentation).
#[derive(Debug)]
pub struct ReadFront {
    /// The shard's merged unpadded intervals.
    intervals: Vec<Interval>,
    first: i32,
    last: i32,
    downsampler: PositionalDownsampler,
    spans: ContextSpans,
    /// The point of the next submit.
    next: Point,
    /// Reads arrived so far.
    arrived: u64,
    /// The starts of the second-to-last and the last read arrived.
    last_starts: [Option<i32>; 2],
    out: Vec<Arrived>,
    /// The start of the last read submitted (the open group's).
    open: Option<i32>,
    finished: bool,
    /// `SamplePartitioner`'s check ([`ReadFront::with_samples`]); none: every read is taken.
    samples: Option<ReadSamples>,
}

impl ReadFront {
    /// A front for the shard over `intervals`, its merged unpadded intervals (sorted, disjoint,
    /// on one contig, not empty).
    pub fn new(intervals: &[Interval]) -> ReadFront {
        assert!(!intervals.is_empty(), "a shard has intervals");
        for w in intervals.windows(2) {
            assert!(
                w[0].contig == w[1].contig && w[0].end < w[1].start,
                "intervals must be on one contig, sorted and disjoint"
            );
        }
        let first = intervals[0].start;
        ReadFront {
            intervals: intervals.to_vec(),
            first,
            last: intervals[intervals.len() - 1].end,
            downsampler: PositionalDownsampler::new(MAX_READS_PER_ALIGNMENT_START),
            spans: ContextSpans::new(),
            next: Point {
                at: first,
                phase: Phase::Setup,
                pull: 0,
                collect: false,
            },
            arrived: 0,
            last_starts: [None, None],
            out: Vec::new(),
            open: None,
            finished: false,
            samples: None,
        }
    }

    /// The front of a sequential reader whose locus iterator checks the reads' samples
    /// ([`crate::pileup::LocusIterator::with_samples`]).
    pub fn with_samples(mut self, samples: ReadSamples) -> Self {
        self.samples = Some(samples);
        self
    }

    /// Where the sequential reader submits the next input read, or raises the next input
    /// item's error.
    pub fn next_submit(&self) -> Point {
        self.next
    }

    /// Whether submitting `read` next draws from the generator.
    pub fn would_draw(&self, read: &HcRead) -> bool {
        self.downsampler.would_draw(read)
    }

    /// Submits the next input read (it passed the filters) to the downsampler.
    pub fn submit(&mut self, read: HcRead, rng: &mut dyn RunRandom) -> Result<(), HcError> {
        assert!(!self.finished, "submit after finish");
        let start = read.start;
        self.downsampler.submit(read, rng)?;
        self.open = Some(start);
        if self.downsampler.has_ready() {
            self.absorb(true);
        }
        Ok(())
    }

    /// The end of the shard's input: the open group arrives.
    pub fn finish(&mut self) -> Result<(), HcError> {
        assert!(!self.finished, "finish twice");
        self.downsampler.finish()?;
        self.finished = true;
        self.open = None;
        self.absorb(false);
        Ok(())
    }

    /// The reads finalized since the last call, in output order.
    pub fn take_arrived(&mut self) -> Vec<Arrived> {
        std::mem::take(&mut self.out)
    }

    /// Every read starting before this has arrived: the open group's start (`i32::MIN` before
    /// the first submit), `i32::MAX` after [`ReadFront::finish`].
    pub fn final_before(&self) -> i32 {
        if self.finished {
            i32::MAX
        } else {
            self.open.unwrap_or(i32::MIN)
        }
    }

    /// The downsampler's events (contigs are reads-header indices).
    pub fn events(&self) -> &[DownsampleEvent] {
        self.downsampler.events()
    }

    /// Takes in the group the downsampler finalized; `more`: a read of the next group has been
    /// submitted (else this is the shard's last group).
    fn absorb(&mut self, more: bool) {
        let group: Vec<HcRead> = self.downsampler.drain_ready().collect();
        let after = self.arrived + group.len() as u64;
        // LIBS collects a read once a read starting after it is in: the next group's first.
        let collect_pull = if more { after } else { u64::MAX };
        // submitRead runs for the whole group before any read is stepped: the group's first read
        // of an unknown sample fails first, and then nothing else of the group is reported
        let sample_error = self.samples.as_ref().and_then(|samples| {
            group
                .iter()
                .enumerate()
                .find_map(|(k, read)| samples.check(read).err().map(|e| (k, e)))
        });
        let mut sample_error = sample_error.map(|(k, e)| (k, Some(e)));
        let mut malformed = Vec::new();
        for (k, read) in group.into_iter().enumerate() {
            let step_error = first_step_error(&read);
            let unknown_sample = self
                .samples
                .as_ref()
                .is_some_and(|samples| samples.check(&read).is_err());
            let fails = unknown_sample || step_error.is_some();
            let error = match sample_error.as_mut() {
                Some((at, e)) if *at == k => e.take(),
                Some(_) => None,
                None => step_error,
            };
            if !fails {
                if let Some((lo, hi)) = context_span(&read) {
                    self.spans.add(lo, hi);
                }
            }
            self.last_starts = [self.last_starts[1], Some(read.start)];
            malformed.push(error);
            self.out.push(Arrived {
                read: Arc::new(read),
                malformed: None,
                fails,
            });
        }
        self.arrived = after;
        // The group's own spans start at its start, so they change no max_below at or before it.
        let n = malformed.len();
        let base = self.out.len() - n;
        for (k, error) in malformed.into_iter().enumerate() {
            if let Some(error) = error {
                let start = self.out[base + k].read.start;
                let point = self.collect_point(start, collect_pull);
                self.out[base + k].malformed = point.map(|p| (p, error));
            }
        }
        if more {
            let x = self.last_starts[0];
            self.next = self.fill_point(x, after - 1);
            if let Some(x) = x {
                // Later fills ask at or after x, later collections at or after the next group.
                self.spans.prune_before(x);
            }
        }
    }

    /// The greatest interval locus at or before the greatest context position below `x`, or
    /// `None` when that position is before the first locus (or there is none, or `x` is −∞).
    fn locus_before(&self, x: Option<i32>) -> Option<i32> {
        let e = self.spans.max_below(x?)?;
        if e < self.first {
            return None;
        }
        let i = self.intervals.partition_point(|iv| iv.start <= e) - 1;
        Some(e.min(self.intervals[i].end))
    }

    /// `fill(x)`: the pull of a read that needs every read starting at or before `x`.
    fn fill_point(&self, x: Option<i32>, pull: u64) -> Point {
        let (at, phase) = match self.locus_before(x) {
            None => (self.first, Phase::Pre),
            Some(q) => (q.min(self.last), Phase::Post),
        };
        Point {
            at,
            phase,
            pull,
            collect: false,
        }
    }

    /// `collect(s)`: where LIBS takes in a read starting at `s`; `None` if it never does.
    fn collect_point(&self, s: i32, pull: u64) -> Option<Point> {
        let (at, phase) = match self.locus_before(Some(s)) {
            None => (self.first, Phase::Pre),
            Some(q) if q < self.last => (q, Phase::Post),
            Some(_) => return None,
        };
        Some(Point {
            at,
            phase,
            pull,
            collect: true,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spans_merge_overlapping_and_abutting() {
        let mut s = ContextSpans::new();
        s.add(10, 20);
        s.add(30, 40);
        s.add(21, 25); // abuts the first
        assert_eq!(s.len(), 2);
        s.add(26, 29); // joins both
        assert_eq!(s.len(), 1);
        assert_eq!(s.max_below(100), Some(40));
        s.add(50, 50);
        s.add(5, 60); // swallows everything
        assert_eq!(s.len(), 1);
        assert_eq!(s.max_below(5), None);
        assert_eq!(s.max_below(6), Some(5));
        assert_eq!(s.max_below(61), Some(60));
        assert_eq!(s.max_below(1000), Some(60));
    }

    #[test]
    fn max_below_is_the_greatest_position_below() {
        let mut s = ContextSpans::new();
        s.add(10, 20);
        s.add(30, 40);
        assert_eq!(s.max_below(10), None);
        assert_eq!(s.max_below(11), Some(10));
        assert_eq!(s.max_below(25), Some(20));
        assert_eq!(s.max_below(30), Some(20));
        assert_eq!(s.max_below(35), Some(34));
    }

    #[test]
    fn prune_keeps_the_greatest_ended_span() {
        let mut s = ContextSpans::new();
        for k in 0..5 {
            s.add(k * 10, k * 10 + 5);
        }
        s.prune_before(33);
        // 0-5, 10-15 dropped; 20-25 kept (greatest ended), 30-35 and 40-45 kept.
        assert_eq!(s.len(), 3);
        assert_eq!(s.max_below(30), Some(25));
        assert_eq!(s.max_below(33), Some(32));
        assert_eq!(s.max_below(100), Some(45));
    }
}
