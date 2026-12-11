// Ported from GATK 4.6.2.0 PositionalDownsampler.java, ReservoirDownsampler.java, ReadCoordinateComparator.java, ReadUtils.java and PushToPullIterator.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `PositionalDownsampler` (AssemblyRegionWalker.java:143-145: one per shard, 50 reads per
//! alignment start, random replacement) over a `ReservoirDownsampler`.
//!
//! Draws come from the run's single `java.util.Random(47382911)` (`Utils.getRandomGenerator()`),
//! passed in by the caller as a [`RunRandom`]: one `nextInt(t)` for the t-th read at a start, t > 50, drawn when that
//! read is submitted. To reproduce GATK's interleaving of these draws with other users of the
//! generator, drive it as `PushToPullIterator.fillCache` (PushToPullIterator.java) does: submit
//! reads while `has_ready()` is false, then `drain_ready()`; at the end of the shard `finish()`
//! and drain.

use std::collections::VecDeque;

use crate::regions::RunRandom;
use crate::{HcError, HcRead};

/// `--max-reads-per-alignment-start` default (AssemblyRegionArgumentCollection.java).
pub const MAX_READS_PER_ALIGNMENT_START: usize = 50;

/// One alignment start at which the reservoir overflowed: `reads_seen` reads arrived, `draws`
/// (`reads_seen - max_per_start`) random numbers were drawn, `max_per_start` reads were kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
///
/// `contig` is an index into the **reads** header's sequence dictionary when the downsampler
/// produces the event ([`PositionalDownsampler::events`], read-side `HcRead::contig`). Once
/// `run_shard` copies events into `RegionRunStats::downsample_events` it is remapped to the
/// **reference** dictionary index, the space of `RegionSpan::contig`.
pub struct DownsampleEvent {
    pub contig: usize,
    pub start: i32,
    pub reads_seen: usize,
    pub draws: usize,
}

/// GATK's `PositionalDownsampler` with `nonRandomDownsamplingMode` false.
#[derive(Debug)]
pub struct PositionalDownsampler {
    target: usize,
    /// `ReservoirDownsampler.reservoir`: output in slot order.
    reservoir: Vec<HcRead>,
    /// `ReservoirDownsampler.totalReadsSeen`.
    total_reads_seen: usize,
    /// Assigned (contig, start) of the reads in the reservoir.
    reservoir_position: Option<(usize, i32)>,
    /// Assigned (contig, start) and name of `previousRead`.
    previous: Option<(usize, i32, Vec<u8>)>,
    finalized: VecDeque<HcRead>,
    events: Vec<DownsampleEvent>,
}

impl PositionalDownsampler {
    /// `new PositionalDownsampler(targetCoverage, header)` (PositionalDownsampler.java:39-49).
    pub fn new(max_per_start: usize) -> Self {
        assert!(max_per_start > 0, "targetCoverage must be > 0");
        PositionalDownsampler {
            target: max_per_start,
            reservoir: Vec::with_capacity(max_per_start),
            total_reads_seen: 0,
            reservoir_position: None,
            previous: None,
            finalized: VecDeque::new(),
            events: Vec::new(),
        }
    }

    /// Whether [`PositionalDownsampler::submit`] of `read` would draw from the generator: the read
    /// is at the previous read's position (so no group is finalized first), has an assigned
    /// position, and the reservoir has seen `max_per_start` reads or more there. No side effects.
    ///
    /// The previous read's position is the reservoir's, except after a read without an assigned
    /// position, which never enters the reservoir; `submit` compares with the previous read.
    pub fn would_draw(&self, read: &HcRead) -> bool {
        read.start != 0
            && self
                .previous
                .as_ref()
                .is_some_and(|(contig, start, _)| (*contig, *start) == (read.contig, read.start))
            && self.reservoir_position == Some((read.contig, read.start))
            && self.total_reads_seen >= self.target
    }

    /// PositionalDownsampler.java:59-79 (`submit`). An error where GATK throws: a read that
    /// starts before the previous one (`IllegalStateException`).
    pub fn submit(&mut self, read: HcRead, rng: &mut dyn RunRandom) -> Result<(), HcError> {
        self.handle_positional_change(&read)?;
        self.previous = Some((read.contig, read.start, read.name.clone()));
        // ReadUtils.readHasNoAssignedPosition (ReadUtils.java:193-199): every HcRead has a
        // contig, so only a start of 0 passes through undownsampled.
        if read.start == 0 {
            self.finalized.push_back(read);
            return Ok(());
        }
        // ReservoirDownsampler.java:105-130 (`submit`).
        self.total_reads_seen += 1;
        if self.reservoir.is_empty() {
            self.reservoir_position = Some((read.contig, read.start));
        }
        if self.total_reads_seen <= self.target {
            self.reservoir.push(read);
        } else {
            let slot = rng.next_int_bounded(self.total_reads_seen as i32);
            if (slot as usize) < self.target {
                self.reservoir[slot as usize] = read;
            }
        }
        Ok(())
    }

    /// PositionalDownsampler.java:81-95 with `ReadCoordinateComparator.compareCoordinates`
    /// (ReadCoordinateComparator.java:64-81): only a result of exactly 1 is an error, as in GATK.
    fn handle_positional_change(&mut self, read: &HcRead) -> Result<(), HcError> {
        let Some((contig, start, name)) = &self.previous else {
            return Ok(());
        };
        let ref_diff = *contig as i64 - read.contig as i64;
        let cmp = if ref_diff != 0 {
            ref_diff
        } else {
            match start.cmp(&read.start) {
                std::cmp::Ordering::Less => -1,
                std::cmp::Ordering::Equal => 0,
                std::cmp::Ordering::Greater => 1,
            }
        };
        if cmp == 1 {
            return Err(HcError::UnsortedReads {
                earlier: String::from_utf8_lossy(name).into_owned(),
                later: read.name_str(),
            });
        }
        if cmp != 0 {
            self.finalize_reservoir(true)?;
        }
        Ok(())
    }

    /// PositionalDownsampler.java:97-111 (`finalizeReservoir`).
    fn finalize_reservoir(&mut self, expect_finalized_items: bool) -> Result<(), HcError> {
        if expect_finalized_items && self.reservoir.is_empty() {
            return Err(HcError::DownsamplerState);
        }
        if self.total_reads_seen > self.target {
            let (contig, start) = self.reservoir_position.unwrap_or((0, 0));
            self.events.push(DownsampleEvent {
                contig,
                start,
                reads_seen: self.total_reads_seen,
                draws: self.total_reads_seen - self.target,
            });
        }
        self.finalized.extend(self.reservoir.drain(..));
        self.total_reads_seen = 0;
        self.reservoir_position = None;
        self.previous = None;
        Ok(())
    }

    /// `hasFinalizedItems`: reads ready to be consumed.
    pub fn has_ready(&self) -> bool {
        !self.finalized.is_empty()
    }

    /// `consumeFinalizedItems`: the finalized reads, in order.
    pub fn drain_ready(&mut self) -> impl Iterator<Item = HcRead> + '_ {
        self.finalized.drain(..)
    }

    /// `signalEndOfInput`: the reads at the last start become ready.
    pub fn finish(&mut self) -> Result<(), HcError> {
        self.finalize_reservoir(false)
    }

    /// Every start at which reads were drawn for, in order.
    pub fn events(&self) -> &[DownsampleEvent] {
        &self.events
    }
}
