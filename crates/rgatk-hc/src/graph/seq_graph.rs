// Ported from GATK 4.6.2.0 SeqGraph.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `SeqGraph`: a [`BaseGraph`] of [`SeqVertex`] and [`BaseEdge`]. Its kmer size is
//! informational (the kmer of the read-threading graph it came from).
//!
//! [`simplify_graph`](SeqGraph::simplify_graph) is `simplifyGraph`: zip the linear chains, then
//! run rounds of `MergeDiamonds`, `MergeTails`, `SplitCommonSuffices`, `MergeCommonSuffices`
//! (see [`merge`](super::merge) and [`split`](super::split)) and `zipLinearChains` until a round
//! changes nothing; from the 7th round on it stops when a round leaves the graph
//! [`graph_equals`](BaseGraph::graph_equals) to the previous one, and it fails after 101 rounds.
//! Not ported: the DOT debugging output (`printGraphSimplification` is disabled in GATK; the
//! `debugMeMark.dot` file GATK writes before its infinite-loop exception).

use super::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use super::digraph::VertexId;
use super::edge::BaseEdge;
use super::merge::{MergeCommonSuffices, MergeDiamonds, MergeTails, VertexBasedTransformer};
use super::split::SplitCommonSuffices;
use super::vertex::SeqVertex;
use crate::error::HcError;

/// `MAX_REASONABLE_SIMPLIFICATION_CYCLES`.
const MAX_REASONABLE_SIMPLIFICATION_CYCLES: usize = 100;

/// `SeqGraph`; construct with `SeqGraph::new(kmer_size)`.
pub type SeqGraph = BaseGraph<SeqVertex, BaseEdge>;

impl BaseGraph<SeqVertex, BaseEdge> {
    /// `SeqGraph.MyEdgeFactory.createEdge`: a non-reference edge of multiplicity 1 (what GATK's
    /// two-argument `addEdge(source, target)` adds).
    pub fn new_edge() -> BaseEdge {
        BaseEdge::new(false, 1)
    }

    /// `addEdges(start, remaining...)`: a [`new_edge`](Self::new_edge) between each consecutive
    /// pair of `path`.
    pub fn add_edges(&mut self, path: &[VertexId]) {
        self.add_edges_with(Self::new_edge, path);
    }

    /// `simplifyGraph()`: [`simplify_graph_cycles`](Self::simplify_graph_cycles) with Java's
    /// `Integer.MAX_VALUE` cycles.
    pub fn simplify_graph(&mut self) -> Result<(), HcError> {
        self.simplify_graph_cycles(i32::MAX as usize)
    }

    /// `simplifyGraph(maxCycles)`: `HcError::Graph` (GATK's `IllegalStateException`, message
    /// verbatim) when round 101 is reached.
    pub fn simplify_graph_cycles(&mut self, max_cycles: usize) -> Result<(), HcError> {
        // start off with one round of zipping of chains for performance reasons
        self.zip_linear_chains();
        let mut prev_graph: Option<SeqGraph> = None;
        for i in 0..max_cycles {
            if i > MAX_REASONABLE_SIMPLIFICATION_CYCLES {
                return Err(HcError::Graph(format!(
                    "Infinite loop detected in simplification routines for kmer graph {}",
                    self.kmer_size()
                )));
            }
            if !self.simplify_graph_once()? {
                break; // no simplification algorithm could run, so stop
            }
            // five cycles before looking for an unchanged graph (the algorithms looping endlessly)
            if i > 5 {
                if prev_graph
                    .as_ref()
                    .is_some_and(|prev| Self::graph_equals(prev, self))
                {
                    break;
                }
                prev_graph = Some(self.clone());
            }
        }
        Ok(())
    }

    /// `simplifyGraphOnce`: one round of every algorithm (all run); true if any did work.
    fn simplify_graph_once(&mut self) -> Result<bool, HcError> {
        let mut did_some_work = false;
        did_some_work |= MergeDiamonds::new().transform_until_complete(self)?;
        did_some_work |= MergeTails::new().transform_until_complete(self)?;
        did_some_work |= SplitCommonSuffices::new().transform_until_complete(self)?;
        did_some_work |= MergeCommonSuffices::new().transform_until_complete(self)?;
        did_some_work |= self.zip_linear_chains();
        Ok(did_some_work)
    }

    /// `zipLinearChains`: merges every chain `v1 -> v2 -> ...` (each link the only outgoing edge
    /// of its source and the only incoming edge of its target, all vertices reference or all
    /// not) into one vertex; the chain starts are collected first, in `vertexSet()` order. True
    /// if any chain had two or more vertices.
    pub fn zip_linear_chains(&mut self) -> bool {
        let zip_starts: Vec<VertexId> = self
            .vertices()
            .filter(|&v| self.is_linear_chain_start(v))
            .collect();
        let mut merged_one = false;
        for zip_start in zip_starts {
            let linear_chain = self.trace_linear_chain(zip_start);
            merged_one |= self.merge_linear_chain_vertex(&linear_chain).is_some();
        }
        merged_one
    }

    /// `isLinearChainStart`: out-degree 1, and in-degree other than 1 or a single incoming
    /// vertex with out-degree above 1.
    pub fn is_linear_chain_start(&self, source: VertexId) -> bool {
        self.out_degree(source) == 1
            && (self.in_degree(source) != 1
                || self.out_degree(self.edge_source(self.incoming(source)[0])) > 1)
    }

    /// `traceLinearChain`: the chain from `zip_start` (always at least `zip_start`).
    pub fn trace_linear_chain(&self, zip_start: VertexId) -> Vec<VertexId> {
        let mut linear_chain = vec![zip_start];
        let mut last_is_ref = self.is_reference_node(zip_start);
        let mut last = zip_start;
        // cannot extend a chain from last if last has multiple outgoing branches
        while self.out_degree(last) == 1 {
            let target = self.edge_target(self.outgoing(last)[0]);
            // cannot zip up a target with multiple incoming nodes or a cycle to the last node
            if self.in_degree(target) != 1 || last == target {
                break;
            }
            let target_is_ref = self.is_reference_node(target);
            if last_is_ref != target_is_ref {
                break; // both our isRef states must be equal
            }
            linear_chain.push(target);
            last = target;
            last_is_ref = target_is_ref;
        }
        linear_chain
    }

    /// `mergeLinearChainVertex`: replaces a chain of two or more vertices by one vertex holding
    /// their bases (copies of the last vertex's outgoing and then the first vertex's incoming
    /// edges attach it, appended last); `None` for a single vertex. Panics on an empty chain.
    pub fn merge_linear_chain_vertex(&mut self, linear_chain: &[VertexId]) -> Option<VertexId> {
        assert!(
            !linear_chain.is_empty(),
            "BUG: cannot have linear chain with 0 elements but got {linear_chain:?}"
        );
        let first = linear_chain[0];
        let last = linear_chain[linear_chain.len() - 1];
        if first == last {
            return None; // only one element in the chain, cannot be extended
        }
        let seq: Vec<u8> = linear_chain
            .iter()
            .flat_map(|&v| self.vertex(v).sequence().iter().copied())
            .collect();
        let added_vertex = self.add_vertex(SeqVertex::new(seq));
        // GATK iterates the live edge sets; neither loop changes the set it iterates
        for e in self.outgoing(last).to_vec() {
            let target = self.edge_target(e);
            let copy = self.edge(e).copy();
            self.add_edge(added_vertex, target, copy);
        }
        for e in self.incoming(first).to_vec() {
            let source = self.edge_source(e);
            let copy = self.edge(e).copy();
            self.add_edge(source, added_vertex, copy);
        }
        self.remove_all_vertices(linear_chain.iter().copied());
        Some(added_vertex)
    }
}
