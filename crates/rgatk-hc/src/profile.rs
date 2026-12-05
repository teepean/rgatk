// Ported from GATK 4.6.2.0 ActivityProfile.java, BandPassActivityProfile.java, ActivityProfileState.java and MathUtils.java and AssemblyRegionIterator.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The band-pass activity profile of one shard (one contig), as `AssemblyRegionIterator` builds
//! it (AssemblyRegionIterator.java:90): `BandPassActivityProfile(maxProbPropagationDistance = 50,
//! activeProbThreshold = 0.002, MAX_FILTER_SIZE = 50, DEFAULT_SIGMA = 17.0, adaptive filter size)`.
//!
//! - Each locus state with probability > 0 is spread over the Gaussian kernel around its locus
//!   (BandPassActivityProfile.java:127-146); taps off the contig are dropped
//!   (ActivityProfile.java:126-135); a zero state is added as it is.
//! - A `HIGH_QUALITY_SOFT_CLIPS` state is first expanded into `2n + 1` copies, `n =
//!   min((int) value, 100)`, of which those on the contig are kept (ActivityProfile.java:222-239);
//!   the band-pass then spreads **every** copy around the original locus (it uses
//!   `justAddedState.getLoc()`), so the kernel is added once per kept copy at the same place.
//! - Contributions before the profile start are dropped, the others summed onto the existing
//!   states in arrival order or appended (ActivityProfile.java:188-203).
//! - Regions are popped from the front (ActivityProfile.java:269-467).

use std::collections::VecDeque;

use crate::gatk_math::normal_distribution;
use crate::{ActivityKind, ActivityState};

/// `BandPassActivityProfile.MAX_FILTER_SIZE`.
pub const MAX_FILTER_SIZE: i32 = 50;
/// `BandPassActivityProfile.MIN_PROB_TO_KEEP_IN_FILTER`.
const MIN_PROB_TO_KEEP_IN_FILTER: f64 = 1e-5;
/// `BandPassActivityProfile.DEFAULT_SIGMA`.
pub const DEFAULT_SIGMA: f64 = 17.0;
/// `--max-prob-propagation-distance` default (AssemblyRegionArgumentCollection.java).
pub const MAX_PROB_PROPAGATION_DISTANCE: i32 = 50;
/// `--active-probability-threshold` default (AssemblyRegionArgumentCollection.java).
pub const ACTIVE_PROB_THRESHOLD: f64 = 0.002;

/// The span of an assembly region: 1-based closed, `contig` a reference-dictionary index.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RegionSpan {
    pub contig: usize,
    pub start: i32,
    pub end: i32,
    pub active: bool,
}

/// GATK's `BandPassActivityProfile` over one contig.
#[derive(Debug, Clone)]
pub struct BandPassActivityProfile {
    contig: usize,
    contig_len: i32,
    filter_size: i32,
    kernel: Vec<f64>,
    /// `stateList` probabilities; index 0 is at `start`.
    states: VecDeque<f64>,
    /// `regionStartLoc` (`None` when null).
    start: Option<i32>,
    /// `regionStopLoc`: the last added locus.
    stop: i32,
}

/// `BandPassActivityProfile.makeKernel` (BandPassActivityProfile.java:69-76) with
/// `MathUtils.normalizeSumToOne` (MathUtils.java:772-780; the sum is taken in index order).
fn make_kernel(filter_size: i32, sigma: f64) -> Vec<f64> {
    let band_size = 2 * filter_size + 1;
    let kernel: Vec<f64> = (0..band_size)
        .map(|i| normal_distribution(f64::from(filter_size), sigma, f64::from(i)))
        .collect();
    let mut sum = 0.0;
    for v in &kernel {
        sum += v;
    }
    assert!(
        sum >= 0.0,
        "Values in probability array sum to a negative number {sum}"
    );
    kernel.into_iter().map(|x| x / sum).collect()
}

/// `BandPassActivityProfile.determineFilterSize` (BandPassActivityProfile.java:57-67).
fn determine_filter_size(kernel: &[f64], min_prob_to_keep: f64) -> i32 {
    let middle = (kernel.len() as i32 - 1) / 2;
    let mut filter_end = middle;
    while filter_end > 0 {
        if kernel[(filter_end - 1) as usize] < min_prob_to_keep {
            break;
        }
        filter_end -= 1;
    }
    middle - filter_end
}

impl BandPassActivityProfile {
    /// The profile of a shard on reference contig `contig` of length `contig_len` (GATK takes the
    /// length from the reads header).
    pub fn new(contig: usize, contig_len: i32) -> Self {
        let full = make_kernel(MAX_FILTER_SIZE, DEFAULT_SIGMA);
        let filter_size = determine_filter_size(&full, MIN_PROB_TO_KEEP_IN_FILTER);
        BandPassActivityProfile {
            contig,
            contig_len,
            filter_size,
            kernel: make_kernel(filter_size, DEFAULT_SIGMA),
            states: VecDeque::new(),
            start: None,
            stop: 0,
        }
    }

    /// `getFilteredSize`: the kernel half-width.
    pub fn filter_size(&self) -> i32 {
        self.filter_size
    }

    /// `getKernel`: the normalised Gaussian kernel (`2 * filter_size + 1` taps).
    pub fn kernel(&self) -> &[f64] {
        &self.kernel
    }

    /// `getMaxProbPropagationDistance`: 50 + the filter size.
    pub fn max_prob_propagation_distance(&self) -> i32 {
        MAX_PROB_PROPAGATION_DISTANCE + self.filter_size
    }

    /// `isEmpty`.
    pub fn is_empty(&self) -> bool {
        self.states.is_empty()
    }

    /// `getEnd`: the last added locus. Only meaningful when the profile is not empty.
    pub fn end(&self) -> i32 {
        self.stop
    }

    /// `getProbabilitiesAsArray`: the state probabilities from the profile start.
    pub fn probabilities(&self) -> impl ExactSizeIterator<Item = f64> + '_ {
        self.states.iter().copied()
    }

    /// `getLocForOffset` (ActivityProfile.java:126-135): the locus, if on the contig.
    fn loc_for_offset(&self, pos: i32, offset: i32) -> Option<i32> {
        let p = pos + offset;
        (p >= 1 && p <= self.contig_len).then_some(p)
    }

    /// `ActivityProfile.add` (ActivityProfile.java:158-176). Panics where GATK throws: a locus
    /// not immediately after the last one.
    pub fn add(&mut self, state: ActivityState) {
        let pos = state.pos;
        if self.start.is_none() {
            self.start = Some(pos);
        } else {
            assert!(
                self.stop == pos - 1,
                "Bad add call to ActivityProfile: loc {pos} not immediately after last loc {}",
                self.stop
            );
        }
        self.stop = pos;
        // ActivityProfile.processState (222-239): the states the band-pass then spreads.
        let copies = match state.kind {
            ActivityKind::HighQualitySoftClips(value) => {
                // Double.intValue, then Math.min with the propagation distance.
                let n = (value as i32).min(self.max_prob_propagation_distance());
                (-n..=n)
                    .filter(|&i| self.loc_for_offset(pos, i).is_some())
                    .count()
            }
            ActivityKind::Normal => 1,
        };
        // BandPassActivityProfile.processState (127-146): every copy has the state's
        // probability and is centred on the state's own locus.
        let prob = state.prob;
        for _ in 0..copies {
            if prob > 0.0 {
                for i in -self.filter_size..=self.filter_size {
                    if let Some(loc) = self.loc_for_offset(pos, i) {
                        let p = prob * self.kernel[(i + self.filter_size) as usize];
                        self.incorporate(loc, p);
                    }
                }
            } else {
                self.incorporate(pos, prob);
            }
        }
    }

    /// `incorporateSingleState` (ActivityProfile.java:188-203).
    fn incorporate(&mut self, loc: i32, prob: f64) {
        let start = self.start.expect("profile start");
        let position = i64::from(loc) - i64::from(start);
        assert!(
            position <= self.states.len() as i64,
            "Must add state contiguous to existing states: adding {loc}"
        );
        if position >= 0 {
            let position = position as usize;
            if position < self.states.len() {
                self.states[position] += prob;
            } else {
                self.states.push_back(prob);
            }
        }
    }

    /// `popReadyAssemblyRegions(padding, minRegionSize, maxRegionSize, forceConversion)`
    /// (ActivityProfile.java:269-285): every region that is ready, in order.
    pub fn pop_ready(&mut self, force: bool, max_region: i32, min_region: i32) -> Vec<RegionSpan> {
        assert!(
            min_region > 0,
            "minRegionSize must be >= 1 but got {min_region}"
        );
        assert!(
            max_region > 0,
            "maxRegionSize must be >= 1 but got {max_region}"
        );
        let mut regions = Vec::new();
        while let Some(r) = self.pop_next(force, max_region, min_region) {
            regions.push(r);
        }
        regions
    }

    /// `popNextReadyAssemblyRegion` (ActivityProfile.java:302-333).
    fn pop_next(&mut self, force: bool, max_region: i32, min_region: i32) -> Option<RegionSpan> {
        let start = self.start?;
        if self.states.is_empty() {
            return None;
        }
        if force {
            // Drop the kernel tail past the last added locus (getSpan().size()).
            let span = (self.stop - start + 1) as usize;
            self.states.truncate(span);
        }
        let active = self.states[0] > ACTIVE_PROB_THRESHOLD;
        let end = self.find_end_of_region(active, min_region, max_region, force)?;
        self.states.drain(..=end);
        if self.states.is_empty() {
            self.start = None;
        } else {
            self.start = Some(start + end as i32 + 1);
        }
        Some(RegionSpan {
            contig: self.contig,
            start,
            end: start + end as i32,
            active,
        })
    }

    /// `findEndOfRegion` (ActivityProfile.java:355-371): the index of the region's last state,
    /// `None` when the region is not finished yet.
    fn find_end_of_region(
        &self,
        active: bool,
        min_region: i32,
        max_region: i32,
        force: bool,
    ) -> Option<usize> {
        if !force
            && (self.states.len() as i64)
                < i64::from(max_region) + i64::from(self.max_prob_propagation_distance())
        {
            return None;
        }
        let mut end = self.find_first_activity_boundary(active, max_region);
        if active && end == max_region {
            end = self.find_best_cut_site(end, min_region);
        }
        Some((end - 1) as usize)
    }

    /// `findBestCutSite` (ActivityProfile.java:384-400): the lowest strict local minimum in
    /// `[min_region - 1, end)`, scanning down from `end - 1` (ties keep the higher index); `end`
    /// when there is none.
    fn find_best_cut_site(&self, end: i32, min_region: i32) -> i32 {
        assert!(
            end >= min_region,
            "endOfActiveRegion must be >= minRegionSize"
        );
        let mut min_i = end - 1;
        let mut min_p = f64::MAX;
        let mut i = min_i;
        while i >= min_region - 1 {
            let cur = self.states[i as usize];
            if cur < min_p && self.is_minimum(i) {
                min_p = cur;
                min_i = i;
            }
            i -= 1;
        }
        min_i + 1
    }

    /// `findFirstActivityBoundary` (ActivityProfile.java:416-430).
    fn find_first_activity_boundary(&self, active: bool, max_region: i32) -> i32 {
        let n = self.states.len() as i64;
        let mut end: i32 = 0;
        while i64::from(end) < n && end < max_region {
            if (self.states[end as usize] > ACTIVE_PROB_THRESHOLD) != active {
                break;
            }
            end += 1;
        }
        end
    }

    /// `isMinimum` (ActivityProfile.java:452-467): `p[i] <= p[i + 1] && p[i] < p[i - 1]`, never
    /// at either end of the state list.
    fn is_minimum(&self, index: i32) -> bool {
        let i = index as usize;
        if i == self.states.len() - 1 || index < 1 {
            return false;
        }
        let p = self.states[i];
        p <= self.states[i + 1] && p < self.states[i - 1]
    }
}
