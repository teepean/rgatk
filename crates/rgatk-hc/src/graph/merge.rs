// Ported from GATK 4.6.2.0 VertexBasedTransformer.java, MergeDiamonds.java, MergeTails.java, MergeCommonSuffices.java and SharedSequenceMerger.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The merging half of `SeqGraph.simplifyGraph`:
//!
//! - [`VertexBasedTransformer`]: tries a transformation seeded on each vertex in `vertexSet()`
//!   order, restarting the scan from the first vertex after every success, until a full scan
//!   changes nothing.
//! - [`MergeDiamonds`]: `A -> x + S_i + y -> Z` becomes `A -> x -> S_i -> y -> Z`.
//! - [`MergeTails`]: `A -> x + S_i + y` (sinks) becomes `A -> x -> S_i -> y`, given a common
//!   suffix of at least [`MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES`] bases.
//! - [`MergeCommonSuffices`] / [`SharedSequenceMerger`]: incoming vertices of a vertex that all
//!   hold the same sequence are merged into it.

use super::base_graph::{GraphEdge, GraphVertex};
use super::digraph::VertexId;
use super::seq_graph::SeqGraph;
use super::split::SharedVertexSequenceSplitter;
use super::vertex::SeqVertex;
use crate::error::HcError;

/// `MergeTails.MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES`.
pub const MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES: usize = 10;

/// GATK's `VertexBasedTransformer`.
pub trait VertexBasedTransformer {
    /// `tryToTransform(v)`: transform the graph seeded on `v`; true if it changed. A false
    /// return leaves the graph untouched (true of every GATK transformer). Only
    /// [`MergeCommonSuffices`] can fail (see [`SharedSequenceMerger::merge`]).
    fn try_to_transform(&mut self, graph: &mut SeqGraph, v: VertexId) -> Result<bool, HcError>;

    /// `transformUntilComplete`: true if any transformation happened.
    fn transform_until_complete(&mut self, graph: &mut SeqGraph) -> Result<bool, HcError> {
        let mut did_at_least_one_transform = false;
        loop {
            // GATK iterates vertexSet() live and breaks at the first success; a failed try does
            // not touch the graph, so a snapshot visits the same vertices.
            let vertices: Vec<VertexId> = graph.vertices().collect();
            let mut found = false;
            for v in vertices {
                if self.try_to_transform(graph, v)? {
                    found = true;
                    break;
                }
            }
            if !found {
                return Ok(did_at_least_one_transform);
            }
            did_at_least_one_transform = true;
        }
    }
}

/// GATK's `MergeDiamonds`.
#[derive(Debug, Default)]
pub struct MergeDiamonds {
    dont_modify_graph_even_if_possible: bool,
}

impl MergeDiamonds {
    pub fn new() -> Self {
        Self::default()
    }

    /// `setDontModifyGraphEvenIfPossible` (tests): report a transformable seed without
    /// transforming.
    pub fn set_dont_modify_graph_even_if_possible(&mut self) {
        self.dont_modify_graph_even_if_possible = true;
    }
}

impl VertexBasedTransformer for MergeDiamonds {
    fn try_to_transform(&mut self, graph: &mut SeqGraph, top: VertexId) -> Result<bool, HcError> {
        Ok(self.merge_diamond(graph, top))
    }
}

impl MergeDiamonds {
    fn merge_diamond(&mut self, graph: &mut SeqGraph, top: VertexId) -> bool {
        let middles = graph.outgoing_vertices_of(top);
        // we can only merge if there's at least two middle nodes
        if middles.len() <= 1 {
            return false;
        }
        let mut bottom: Option<VertexId> = None;
        for &mi in &middles {
            // all nodes must have at least 1 connection, and only 1 incoming node, the root
            if graph.out_degree(mi) < 1 || graph.in_degree(mi) != 1 {
                return false;
            }
            // make sure that all outgoing vertices of mi go only to the bottom node
            for &e in graph.outgoing(mi) {
                let mt = graph.edge_target(e);
                match bottom {
                    None => bottom = Some(mt),
                    Some(b) if b != mt => return false,
                    Some(_) => {}
                }
            }
        }
        let bottom = bottom.expect("every middle has an outgoing vertex");
        // bottom has some connections coming in from other nodes, don't allow
        if graph.in_degree(bottom) != middles.len() {
            return false;
        }
        if self.dont_modify_graph_even_if_possible {
            return true;
        }
        let mut splitter = SharedVertexSequenceSplitter::new(graph, middles);
        splitter.meets_min_mergable_sequence_for_either_prefix_or_suffix(1)
            && splitter.split_and_update(graph, Some(top), Some(bottom))
    }
}

/// GATK's `MergeTails`.
#[derive(Debug, Default)]
pub struct MergeTails {
    dont_modify_graph_even_if_possible: bool,
}

impl MergeTails {
    pub fn new() -> Self {
        Self::default()
    }

    /// `setDontModifyGraphEvenIfPossible` (tests).
    pub fn set_dont_modify_graph_even_if_possible(&mut self) {
        self.dont_modify_graph_even_if_possible = true;
    }
}

impl VertexBasedTransformer for MergeTails {
    fn try_to_transform(&mut self, graph: &mut SeqGraph, top: VertexId) -> Result<bool, HcError> {
        Ok(self.merge_tails(graph, top))
    }
}

impl MergeTails {
    fn merge_tails(&mut self, graph: &mut SeqGraph, top: VertexId) -> bool {
        let tails = graph.outgoing_vertices_of(top);
        if tails.len() <= 1 {
            return false;
        }
        if tails
            .iter()
            .any(|&t| !graph.is_sink(t) || graph.in_degree(t) > 1)
        {
            return false;
        }
        if self.dont_modify_graph_even_if_possible {
            return true;
        }
        let mut splitter = SharedVertexSequenceSplitter::new(graph, tails);
        splitter.meets_min_mergable_sequence_for_suffix(
            MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES,
        ) && splitter.split_and_update(graph, Some(top), None)
    }
}

/// GATK's `MergeCommonSuffices`: [`SharedSequenceMerger::merge`] seeded on each vertex.
#[derive(Debug, Default)]
pub struct MergeCommonSuffices;

impl MergeCommonSuffices {
    pub fn new() -> Self {
        MergeCommonSuffices
    }
}

impl VertexBasedTransformer for MergeCommonSuffices {
    fn try_to_transform(
        &mut self,
        graph: &mut SeqGraph,
        bottom: VertexId,
    ) -> Result<bool, HcError> {
        SharedSequenceMerger::merge(graph, bottom)
    }
}

/// GATK's `SharedSequenceMerger`.
pub struct SharedSequenceMerger;

impl SharedSequenceMerger {
    /// `merge(graph, v)`: if the incoming vertices of `v` all hold the same sequence, lead only
    /// to `v` and are not sources, replaces them and `v` by one vertex `prev + v`. Their incoming
    /// edges are copied to it in order; a copy whose source already has an edge to the new
    /// vertex is refused (its multiplicity is lost, as in GATK). Panics if `v` is not in `graph`.
    ///
    /// When `v`'s only predecessor is `v` itself (its only edge in and out is a self-loop), GATK
    /// merges the vertex into itself forever, each round leaving a vertex of twice the sequence
    /// with the same self-loop, until a `NegativeArraySizeException`; rgatk returns
    /// [`HcError::Graph`] there, leaving the graph untouched. Every other case is GATK's.
    pub fn merge(graph: &mut SeqGraph, v: VertexId) -> Result<bool, HcError> {
        assert!(
            graph.contains_vertex(v),
            "graph doesn't contain vertex {v:?}"
        );
        let prevs = graph.incoming_vertices_of(v);
        if !can_merge(graph, v, &prevs) {
            return Ok(false);
        }
        if prevs == [v] {
            return Err(HcError::Graph(format!(
                "SharedSequenceMerger would merge a self-looped vertex of sequence {} into \
                 itself forever (GATK runs out of memory)",
                String::from_utf8_lossy(graph.vertex(v).sequence())
            )));
        }
        let mut seq = graph.vertex(prevs[0]).sequence().to_vec();
        seq.extend_from_slice(graph.vertex(v).sequence());
        let new_v = graph.add_vertex(SeqVertex::new(seq));
        let mut edges_to_remove = Vec::new();
        for &prev in &prevs {
            for prev_in in graph.incoming(prev).to_vec() {
                let source = graph.edge_source(prev_in);
                let copy = graph.edge(prev_in).copy();
                graph.add_edge(source, new_v, copy);
                edges_to_remove.push(prev_in);
            }
        }
        for e in graph.outgoing(v).to_vec() {
            let target = graph.edge_target(e);
            let copy = graph.edge(e).copy();
            graph.add_edge(new_v, target, copy);
        }
        graph.remove_all_vertices(prevs);
        graph.remove_vertex(v);
        graph.remove_all_edges(edges_to_remove);
        Ok(true)
    }
}

/// `canMerge`.
fn can_merge(graph: &SeqGraph, v: VertexId, incoming_vertices: &[VertexId]) -> bool {
    let Some(&first) = incoming_vertices.first() else {
        return false;
    };
    let first = graph.vertex(first);
    incoming_vertices.iter().all(|&prev| {
        let prev_outs = graph.outgoing(prev);
        // same sequence as the first; prev -> v the only edge from prev (no cycles); not a source
        graph.vertex(prev).seq_equals(first)
            && prev_outs.len() == 1
            && graph.edge_target(prev_outs[0]) == v
            && graph.in_degree(prev) != 0
    })
}
