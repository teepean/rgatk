// Ported from GATK 4.6.2.0 BaseEdge.java and MultiSampleEdge.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The assembly-graph edges. GATK edges compare by identity; here identity is the graph's
//! [`EdgeId`](super::digraph::EdgeId). Multiplicities are Java `int`s: additions wrap.

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

use super::base_graph::GraphEdge;

/// `BaseEdge`: a multiplicity (observation count) and whether the edge is on the reference path.
#[derive(Clone, Debug)]
pub struct BaseEdge {
    multiplicity: i32,
    is_ref: bool,
}

impl BaseEdge {
    /// `new BaseEdge(isRef, multiplicity)`; panics if `multiplicity < 0` (GATK's
    /// `IllegalArgumentException`, never reached by HaplotypeCaller).
    pub fn new(is_ref: bool, multiplicity: i32) -> Self {
        assert!(
            multiplicity >= 0,
            "multiplicity must be >= 0 but got {multiplicity}"
        );
        BaseEdge {
            multiplicity,
            is_ref,
        }
    }

    /// `makeOREdge`: a new edge with `multiplicity`, a reference edge if any of `edges` is.
    pub fn make_or_edge<'a, E: GraphEdge + 'a>(
        edges: impl IntoIterator<Item = &'a E>,
        multiplicity: i32,
    ) -> BaseEdge {
        let any_ref = edges.into_iter().any(|e| e.is_ref());
        BaseEdge::new(any_ref, multiplicity)
    }
}

/// `BaseEdge.EDGE_MULTIPLICITY_ORDER`: decreasing multiplicity.
pub fn edge_multiplicity_order<E: GraphEdge>(a: &E, b: &E) -> Ordering {
    b.multiplicity().cmp(&a.multiplicity())
}

impl GraphEdge for BaseEdge {
    fn multiplicity(&self) -> i32 {
        self.multiplicity
    }

    fn set_multiplicity(&mut self, value: i32) {
        self.multiplicity = value;
    }

    fn inc_multiplicity(&mut self, incr: i32) {
        assert!(incr >= 0, "incr must be >= 0 but got {incr}");
        self.multiplicity = self.multiplicity.wrapping_add(incr);
    }

    fn is_ref(&self) -> bool {
        self.is_ref
    }

    fn set_is_ref(&mut self, is_ref: bool) {
        self.is_ref = is_ref;
    }

    fn copy(&self) -> Self {
        BaseEdge::new(self.is_ref, self.multiplicity)
    }
}

/// `MultiSampleEdge`: a `BaseEdge` that also keeps the largest per-sample multiplicities, the
/// smallest of which (`getPruningMultiplicity`) is what chain pruning compares.
///
/// GATK keeps them in a `PriorityQueue<Integer>` and only ever `peek`s or `poll`s its minimum;
/// equal `Integer`s are indistinguishable, so a plain min-heap gives the same answers (Java's
/// tie order among equal elements cannot be observed here). GATK's `referencePathIndexes` list
/// belongs to the junction-tree mode and is not ported.
#[derive(Clone, Debug)]
pub struct MultiSampleEdge {
    base: BaseEdge,
    current_single_sample_multiplicity: i32,
    single_sample_capacity: usize,
    single_sample_multiplicities: BinaryHeap<Reverse<i32>>,
}

impl MultiSampleEdge {
    /// `new MultiSampleEdge(isRef, multiplicity, singleSampleCapacity)`; panics if
    /// `single_sample_capacity == 0`.
    pub fn new(is_ref: bool, multiplicity: i32, single_sample_capacity: usize) -> Self {
        assert!(
            single_sample_capacity > 0,
            "singleSampleCapacity must be > 0 but found: {single_sample_capacity}"
        );
        let mut single_sample_multiplicities =
            BinaryHeap::with_capacity(single_sample_capacity + 1);
        single_sample_multiplicities.push(Reverse(multiplicity));
        MultiSampleEdge {
            base: BaseEdge::new(is_ref, multiplicity),
            current_single_sample_multiplicity: multiplicity,
            single_sample_capacity,
            single_sample_multiplicities,
        }
    }

    /// `flushSingleSampleMultiplicity`: records the current sample's count (keeping only the
    /// `singleSampleCapacity` largest) and resets it to 0.
    pub fn flush_single_sample_multiplicity(&mut self) {
        self.single_sample_multiplicities
            .push(Reverse(self.current_single_sample_multiplicity));
        if self.single_sample_multiplicities.len() == self.single_sample_capacity + 1 {
            self.single_sample_multiplicities.pop(); // remove the lowest multiplicity
        }
        self.current_single_sample_multiplicity = 0;
    }

    /// `getCurrentSingleSampleMultiplicity`.
    pub fn current_single_sample_multiplicity(&self) -> i32 {
        self.current_single_sample_multiplicity
    }
}

impl GraphEdge for MultiSampleEdge {
    fn multiplicity(&self) -> i32 {
        self.base.multiplicity
    }

    fn set_multiplicity(&mut self, value: i32) {
        self.base.multiplicity = value;
    }

    /// Also counts towards the current sample.
    fn inc_multiplicity(&mut self, incr: i32) {
        self.base.inc_multiplicity(incr);
        self.current_single_sample_multiplicity =
            self.current_single_sample_multiplicity.wrapping_add(incr);
    }

    fn is_ref(&self) -> bool {
        self.base.is_ref
    }

    fn set_is_ref(&mut self, is_ref: bool) {
        self.base.is_ref = is_ref;
    }

    /// The smallest kept per-sample multiplicity.
    fn pruning_multiplicity(&self) -> i32 {
        self.single_sample_multiplicities
            .peek()
            .expect("never empty: the constructor adds one")
            .0
    }

    /// A fresh edge with the same total and reference flag (per-sample history not copied, as
    /// GATK).
    fn copy(&self) -> Self {
        MultiSampleEdge::new(
            self.base.is_ref,
            self.base.multiplicity,
            self.single_sample_capacity,
        )
    }
}
