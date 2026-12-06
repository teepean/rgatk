// Ported from GATK 4.6.2.0 ChainPruner.java and LowWeightChainPruner.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `LowWeightChainPruner` (`ChainPruner.pruneLowWeightChains` with the low-weight rule):
//! split the graph into maximal linear chains and remove every chain whose edges are all
//! non-reference with a pruning multiplicity below the prune factor, then the vertices left
//! without edges.
//!
//! GATK's pruner calls `removeAllEdges` and `removeSingletonOrphanVertices` on whatever graph it
//! is given, and the read-threading graph overrides the latter. [`PrunableGraph`] carries that
//! choice: a plain [`BaseGraph`] uses `BaseGraph`'s orphan removal, a [`ReadThreadingGraph`] its
//! own (which also keeps its kmer map in step).

use std::collections::{HashSet, VecDeque};

use super::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use super::digraph::{EdgeId, VertexId};
use super::edge::MultiSampleEdge;
use super::path::Path;
use super::read_threading::ReadThreadingGraph;
use super::vertex::MultiDeBruijnVertex;

/// A graph the chain pruner runs on: read access to the [`BaseGraph`] and the two mutations it
/// makes, dispatched as GATK's overrides are.
pub trait PrunableGraph {
    type V: GraphVertex;
    type E: GraphEdge;
    /// The graph to read.
    fn base_graph(&self) -> &BaseGraph<Self::V, Self::E>;
    /// `removeAllEdges`.
    fn prune_edges(&mut self, edges: &[EdgeId]);
    /// `removeSingletonOrphanVertices` (as overridden).
    fn prune_orphans(&mut self);
}

impl<V: GraphVertex, E: GraphEdge> PrunableGraph for BaseGraph<V, E> {
    type V = V;
    type E = E;
    fn base_graph(&self) -> &BaseGraph<V, E> {
        self
    }
    fn prune_edges(&mut self, edges: &[EdgeId]) {
        self.remove_all_edges(edges.iter().copied());
    }
    fn prune_orphans(&mut self) {
        self.remove_singleton_orphan_vertices();
    }
}

impl PrunableGraph for ReadThreadingGraph {
    type V = MultiDeBruijnVertex;
    type E = MultiSampleEdge;
    fn base_graph(&self) -> &BaseGraph<MultiDeBruijnVertex, MultiSampleEdge> {
        self.graph()
    }
    fn prune_edges(&mut self, edges: &[EdgeId]) {
        self.remove_all_edges(edges.iter().copied());
    }
    fn prune_orphans(&mut self) {
        ReadThreadingGraph::remove_singleton_orphan_vertices(self);
    }
}

/// `LowWeightChainPruner(pruneFactor).pruneLowWeightChains(graph)`: removes the edges of every
/// chain from [`find_all_chains`] made only of non-reference edges with pruning multiplicity
/// below `min_prune_factor`, then the singleton orphans.
pub fn prune_low_weight_chains<G: PrunableGraph>(graph: &mut G, min_prune_factor: u32) {
    let chains = find_all_chains(graph);
    let g = graph.base_graph();
    let to_remove: Vec<Path> = chains
        .into_iter()
        .filter(|chain| {
            chain.edges().iter().all(|&e| {
                let x = g.edge(e);
                (x.pruning_multiplicity() as i64) < min_prune_factor as i64 && !x.is_ref()
            })
        })
        .collect();
    for chain in &to_remove {
        graph.prune_edges(chain.edges());
    }
    graph.prune_orphans();
}

/// `ChainPruner.findAllChains`: starting from the sources (vertex order) and then from each
/// chain's end the first time it is reached, one chain per outgoing edge, extended while its
/// last vertex has exactly one outgoing and at most one incoming edge and is not the chain's
/// first vertex. Cycles no source reaches yield no chain.
pub fn find_all_chains<G: PrunableGraph>(graph: &G) -> Vec<Path> {
    let g = graph.base_graph();
    let mut chain_starts: VecDeque<VertexId> = g.sources().into();
    let mut already_seen: HashSet<VertexId> = chain_starts.iter().copied().collect();
    let mut chains = Vec::new();
    while let Some(chain_start) = chain_starts.pop_front() {
        for &out_edge in g.outgoing(chain_start) {
            let chain = find_chain(g, out_edge);
            let chain_end = chain.last_vertex();
            chains.push(chain);
            if already_seen.insert(chain_end) {
                chain_starts.push_back(chain_end);
            }
        }
    }
    chains
}

/// `findChain`: the linear path starting with `start_edge`.
fn find_chain<V: GraphVertex, E: GraphEdge>(g: &BaseGraph<V, E>, start_edge: EdgeId) -> Path {
    let mut edges = vec![start_edge];
    let first_vertex = g.edge_source(start_edge);
    let mut last_vertex = g.edge_target(start_edge);
    loop {
        let out = g.outgoing(last_vertex);
        if out.len() != 1 || g.in_degree(last_vertex) > 1 || last_vertex == first_vertex {
            break;
        }
        edges.push(out[0]);
        last_vertex = g.edge_target(out[0]);
    }
    Path::from_parts(edges, last_vertex)
}
