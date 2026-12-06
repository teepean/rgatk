// Ported from GATK 4.6.2.0 BaseGraph.java, BaseVertex.java, BaseEdge.java and AbstractReadThreadingGraph.java (getHeaviestIncomingEdge / getHeaviestOutgoingEdge) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `BaseGraph<V, E>`: the operations the local assembler (read-threading graph, sequence
//! graph, k-best haplotypes) runs on top of the jgrapht-ordered [`DiGraph`].
//!
//! [`BaseGraph`] dereferences to its [`DiGraph`], as GATK's `BaseGraph` extends
//! `DefaultDirectedGraph`, so `vertices()`, `add_edge()`, `outgoing()` and the rest are called
//! on it directly. Vertices and edges plug in through the [`GraphVertex`] (GATK `BaseVertex`)
//! and [`GraphEdge`] (GATK `BaseEdge`'s overridable surface) traits.
//!
//! Not ported (debugging or unreached in normal mode): `printGraph` and the DOT writer,
//! `subsetToNeighbors` / `subsetToRefSource` (only used to print), `neighboringVerticesOf`,
//! `toString`. Java's `clone()` shares edge objects with the original; [`Clone`] copies them
//! (see the [`digraph`](super::digraph) module docs for why that is unobservable).

use std::collections::HashSet;
use std::ops::{Deref, DerefMut};

use rgatk_java::priority_queue::stream_max_by;

use super::digraph::{DiGraph, EdgeId, VertexId};
use super::edge::BaseEdge;
use super::seq_graph::SeqGraph;
use super::vertex::SeqVertex;
use crate::error::HcError;

/// GATK `BaseVertex`: a vertex that holds bases.
pub trait GraphVertex: Clone {
    /// `getSequence`: all bases of the vertex.
    fn sequence(&self) -> &[u8];

    /// `getAdditionalSequence(isSource)`: the bases this vertex adds to a path through it. The
    /// base implementation is the whole sequence; kmer vertices add only their last base unless
    /// they are a source.
    fn additional_sequence(&self, is_source: bool) -> &[u8] {
        let _ = is_source;
        self.sequence()
    }

    /// `seqEquals`: same bases (regardless of identity).
    fn seq_equals(&self, other: &Self) -> bool {
        self.sequence() == other.sequence()
    }
}

/// GATK `BaseEdge` as subclassed (`MultiSampleEdge` overrides `incMultiplicity`,
/// `getPruningMultiplicity` and `copy`).
pub trait GraphEdge: Clone {
    /// `getMultiplicity`: the number of observations of this edge.
    fn multiplicity(&self) -> i32;
    /// `setMultiplicity`.
    fn set_multiplicity(&mut self, value: i32);
    /// `incMultiplicity(incr)`; panics if `incr < 0` (GATK's `IllegalArgumentException`).
    fn inc_multiplicity(&mut self, incr: i32);
    /// `isRef`: is this edge on the reference path?
    fn is_ref(&self) -> bool;
    /// `setIsRef`.
    fn set_is_ref(&mut self, is_ref: bool);
    /// `getPruningMultiplicity`: the multiplicity the pruning algorithms compare.
    fn pruning_multiplicity(&self) -> i32 {
        self.multiplicity()
    }
    /// `copy()`: a new edge with the same reference flag and multiplicity.
    fn copy(&self) -> Self;
    /// `add(edge)` (final in GATK): sums the multiplicities (without `incMultiplicity`'s
    /// per-sample bookkeeping) and ORs the reference flags.
    fn add(&mut self, other: &Self) {
        self.set_multiplicity(self.multiplicity().wrapping_add(other.multiplicity()));
        self.set_is_ref(self.is_ref() || other.is_ref());
    }
}

/// GATK `BaseGraph<V, E>`: a jgrapht-ordered directed graph plus the kmer size it was built with.
#[derive(Clone, Debug)]
pub struct BaseGraph<V, E> {
    graph: DiGraph<V, E>,
    kmer_size: usize,
}

impl<V, E> Deref for BaseGraph<V, E> {
    type Target = DiGraph<V, E>;
    fn deref(&self) -> &DiGraph<V, E> {
        &self.graph
    }
}

impl<V, E> DerefMut for BaseGraph<V, E> {
    fn deref_mut(&mut self) -> &mut DiGraph<V, E> {
        &mut self.graph
    }
}

impl<V: GraphVertex, E: GraphEdge> BaseGraph<V, E> {
    /// An empty graph; panics if `kmer_size == 0` (GATK validates `kmerSize > 0`).
    pub fn new(kmer_size: usize) -> Self {
        assert!(kmer_size > 0, "kmerSize must be > 0 but got {kmer_size}");
        BaseGraph {
            graph: DiGraph::new(),
            kmer_size,
        }
    }

    /// `getKmerSize`.
    pub fn kmer_size(&self) -> usize {
        self.kmer_size
    }

    fn any_ref(&self, edges: &[EdgeId]) -> bool {
        edges.iter().any(|&e| self.edge(e).is_ref())
    }

    /// `isReferenceNode`: touches a reference edge, or is the only vertex of the graph.
    pub fn is_reference_node(&self, v: VertexId) -> bool {
        if self.any_ref(self.incoming(v)) || self.any_ref(self.outgoing(v)) {
            return true;
        }
        self.vertex_count() == 1
    }

    /// `isSource`: in-degree 0.
    pub fn is_source(&self, v: VertexId) -> bool {
        self.in_degree(v) == 0
    }

    /// `isSink`: out-degree 0.
    pub fn is_sink(&self, v: VertexId) -> bool {
        self.out_degree(v) == 0
    }

    /// `getSources`, in `vertexSet()` order.
    pub fn sources(&self) -> Vec<VertexId> {
        self.vertices().filter(|&v| self.is_source(v)).collect()
    }

    /// `getSinks`, in `vertexSet()` order.
    pub fn sinks(&self) -> Vec<VertexId> {
        self.vertices().filter(|&v| self.is_sink(v)).collect()
    }

    /// `toSequenceGraph`: one `SeqVertex` per vertex (holding its additional sequence: the whole
    /// kmer for a source, else its last base), added in `vertexSet()` order, and a copy of every
    /// edge in `edgeSet()` order. The copies are `BaseEdge`s carrying the reference flag and
    /// multiplicity (GATK copies `MultiSampleEdge`s, whose extra per-sample state the sequence
    /// graph never reads).
    pub fn to_sequence_graph(&self) -> SeqGraph {
        let mut seq_graph = SeqGraph::new(self.kmer_size);
        let mut map: Vec<Option<VertexId>> = vec![None; self.vertex_index_bound()];
        for dv in self.vertices() {
            let sv = SeqVertex::new(self.additional_sequence(dv));
            map[dv.index()] = Some(seq_graph.add_vertex(sv));
        }
        for e in self.edges() {
            let src = map[self.edge_source(e).index()].unwrap();
            let tgt = map[self.edge_target(e).index()].unwrap();
            let x = self.edge(e);
            seq_graph.add_edge(src, tgt, BaseEdge::new(x.is_ref(), x.multiplicity()));
        }
        seq_graph
    }

    /// `getAdditionalSequence(v)`: `v`'s additional sequence given whether it is a source here.
    pub fn additional_sequence(&self, v: VertexId) -> &[u8] {
        self.vertex(v).additional_sequence(self.is_source(v))
    }

    /// `isRefSource`: no incoming reference edge and an outgoing one (or the only vertex).
    pub fn is_ref_source(&self, v: VertexId) -> bool {
        if self.any_ref(self.incoming(v)) {
            return false;
        }
        if self.any_ref(self.outgoing(v)) {
            return true;
        }
        self.vertex_count() == 1
    }

    /// `isRefSink`: no outgoing reference edge and an incoming one (or the only vertex).
    pub fn is_ref_sink(&self, v: VertexId) -> bool {
        if self.any_ref(self.outgoing(v)) {
            return false;
        }
        if self.any_ref(self.incoming(v)) {
            return true;
        }
        self.vertex_count() == 1
    }

    /// `getReferenceSourceVertex`: the first reference source in `vertexSet()` order.
    pub fn reference_source_vertex(&self) -> Option<VertexId> {
        self.vertices().find(|&v| self.is_ref_source(v))
    }

    /// `getReferenceSinkVertex`: the first reference sink in `vertexSet()` order.
    pub fn reference_sink_vertex(&self) -> Option<VertexId> {
        self.vertices().find(|&v| self.is_ref_sink(v))
    }

    /// `getNextReferenceVertex(v)`: the target of `v`'s first outgoing reference edge.
    pub fn next_reference_vertex(&self, v: VertexId) -> Option<VertexId> {
        self.next_reference_vertex_with(v, false, None)
    }

    /// `getNextReferenceVertex(v, allowNonRefPaths, blacklistedEdge)`: the target of `v`'s first
    /// outgoing reference edge; failing that, with `allow_non_ref_paths`, the target of the only
    /// outgoing edge other than `blacklisted_edge`, if there is exactly one.
    pub fn next_reference_vertex_with(
        &self,
        v: VertexId,
        allow_non_ref_paths: bool,
        blacklisted_edge: Option<EdgeId>,
    ) -> Option<VertexId> {
        let outgoing = self.outgoing(v);
        if outgoing.is_empty() {
            return None;
        }
        if let Some(&e) = outgoing.iter().find(|&&e| self.edge(e).is_ref()) {
            return Some(self.edge_target(e));
        }
        if !allow_non_ref_paths {
            return None;
        }
        let mut edges = outgoing
            .iter()
            .filter(|&&e| Some(e) != blacklisted_edge)
            .take(2);
        match (edges.next(), edges.next()) {
            (Some(&e), None) => Some(self.edge_target(e)),
            _ => None,
        }
    }

    /// `getPrevReferenceVertex(v)`: the first source of `v`'s incoming edges that is a reference
    /// node.
    pub fn prev_reference_vertex(&self, v: VertexId) -> Option<VertexId> {
        self.incoming(v)
            .iter()
            .map(|&e| self.edge_source(e))
            .find(|&u| self.is_reference_node(u))
    }

    /// `getReferenceBytes(from, to, includeStart, includeStop)`: the bases along the reference
    /// path from `from` to `to`; `None` (Java `null`) if nothing was appended. Loops forever on a
    /// reference cycle that misses `to`, as GATK does.
    pub fn reference_bytes(
        &self,
        from: VertexId,
        to: VertexId,
        include_start: bool,
        include_stop: bool,
    ) -> Option<Vec<u8>> {
        let mut bytes: Option<Vec<u8>> = None;
        let mut append = |b: &[u8]| bytes.get_or_insert_with(Vec::new).extend_from_slice(b);
        if include_start {
            append(self.additional_sequence(from));
        }
        let mut v = self.next_reference_vertex(from);
        while let Some(x) = v {
            if x == to {
                break;
            }
            append(self.additional_sequence(x));
            v = self.next_reference_vertex(x);
        }
        if include_stop && v == Some(to) {
            append(self.additional_sequence(to));
        }
        bytes
    }

    /// `addVertices`: adds each vertex in order.
    pub fn add_vertices(&mut self, vertices: impl IntoIterator<Item = V>) -> Vec<VertexId> {
        vertices.into_iter().map(|v| self.add_vertex(v)).collect()
    }

    /// `addEdges(template, start, remaining...)`: an edge from `make()` between each consecutive
    /// pair of `path` (refused, as `add_edge`, where one exists).
    pub fn add_edges_with(&mut self, mut make: impl FnMut() -> E, path: &[VertexId]) {
        for w in path.windows(2) {
            self.add_edge(w[0], w[1], make());
        }
    }

    /// `outgoingVerticesOf`: targets of `v`'s outgoing edges in their order.
    pub fn outgoing_vertices_of(&self, v: VertexId) -> Vec<VertexId> {
        // no parallel edges, so the targets are already distinct (GATK's LinkedHashSet)
        self.outgoing(v)
            .iter()
            .map(|&e| self.edge_target(e))
            .collect()
    }

    /// `incomingVerticesOf`: sources of `v`'s incoming edges in their order.
    pub fn incoming_vertices_of(&self, v: VertexId) -> Vec<VertexId> {
        self.incoming(v)
            .iter()
            .map(|&e| self.edge_source(e))
            .collect()
    }

    /// `cleanNonRefPaths`: removes the non-reference edges leading into the reference source and
    /// out of the reference sink (transitively, stopping at reference edges), then
    /// [`remove_singleton_orphan_vertices`](Self::remove_singleton_orphan_vertices) (this
    /// `BaseGraph` version, which is what GATK runs on a `SeqGraph`). GATK walks an identity
    /// `HashSet`; the set of removed edges does not depend on that order, nor does the result.
    pub fn clean_non_ref_paths(&mut self) {
        let (Some(source), Some(_)) =
            (self.reference_source_vertex(), self.reference_sink_vertex())
        else {
            return;
        };
        let mut to_check: Vec<EdgeId> = self.incoming(source).to_vec();
        while let Some(e) = to_check.pop() {
            if !self.contains_edge(e) || self.edge(e).is_ref() {
                continue;
            }
            to_check.extend_from_slice(self.incoming(self.edge_source(e)));
            self.remove_edge(e);
        }
        if let Some(sink) = self.reference_sink_vertex() {
            let mut to_check: Vec<EdgeId> = self.outgoing(sink).to_vec();
            while let Some(e) = to_check.pop() {
                if !self.contains_edge(e) || self.edge(e).is_ref() {
                    continue;
                }
                to_check.extend_from_slice(self.outgoing(self.edge_target(e)));
                self.remove_edge(e);
            }
        }
        self.remove_singleton_orphan_vertices();
    }

    /// `removeSingletonOrphanVertices` (the `BaseGraph` version; GATK's read-threading graph
    /// overrides it): removes every vertex with no edges that is not a reference source.
    pub fn remove_singleton_orphan_vertices(&mut self) {
        let to_remove: Vec<VertexId> = self
            .vertices()
            .filter(|&v| {
                self.in_degree(v) == 0 && self.out_degree(v) == 0 && !self.is_ref_source(v)
            })
            .collect();
        self.remove_all_vertices(to_remove);
    }

    /// Vertices reachable from `start` following incoming and/or outgoing edges
    /// (`BaseGraphIterator`; its visiting order never reaches output), by slot index.
    fn reachable(
        &self,
        start: VertexId,
        follow_incoming: bool,
        follow_outgoing: bool,
    ) -> Vec<bool> {
        let mut seen = vec![false; self.vertex_index_bound()];
        let mut stack = vec![start];
        seen[start.index()] = true;
        while let Some(v) = stack.pop() {
            let mut visit = |w: VertexId| {
                if !seen[w.index()] {
                    seen[w.index()] = true;
                    stack.push(w);
                }
            };
            if follow_incoming {
                for &e in self.incoming(v) {
                    visit(self.edge_source(e));
                }
            }
            if follow_outgoing {
                for &e in self.outgoing(v) {
                    visit(self.edge_target(e));
                }
            }
        }
        seen
    }

    /// `removeVerticesNotConnectedToRefRegardlessOfEdgeDirection`: removes every vertex not
    /// connected to the reference source by edges in either direction (every vertex if there is
    /// no reference source).
    pub fn remove_vertices_not_connected_to_ref_regardless_of_edge_direction(&mut self) {
        let keep = match self.reference_source_vertex() {
            Some(ref_v) => self.reachable(ref_v, true, true),
            None => vec![false; self.vertex_index_bound()],
        };
        let to_remove: Vec<VertexId> = self.vertices().filter(|v| !keep[v.index()]).collect();
        self.remove_all_vertices(to_remove);
    }

    /// `removePathsNotConnectedToRef`: keeps only the vertices on a directed path from the
    /// reference source to the reference sink. GATK's `IllegalStateException`s become
    /// [`HcError::Graph`]: no reference source or sink (graph untouched), or more than one sink
    /// or source left afterwards (graph already pruned; the message lists the vertices'
    /// sequences where GATK prints identity-hashed names).
    pub fn remove_paths_not_connected_to_ref(&mut self) -> Result<(), HcError> {
        let (Some(source), Some(sink)) =
            (self.reference_source_vertex(), self.reference_sink_vertex())
        else {
            return Err(HcError::Graph(
                "Graph must have ref source and sink vertices".to_string(),
            ));
        };
        let from_source = self.reachable(source, false, true);
        let from_sink = self.reachable(sink, true, false);
        let to_remove: Vec<VertexId> = self
            .vertices()
            .filter(|v| !(from_source[v.index()] && from_sink[v.index()]))
            .collect();
        self.remove_all_vertices(to_remove);

        let sinks = self.sinks();
        if sinks.len() > 1 {
            return Err(HcError::Graph(format!(
                "Should have eliminated all but the reference sink, but found {}",
                self.sequence_list(&sinks)
            )));
        }
        let sources = self.sources();
        if sources.len() > 1 {
            return Err(HcError::Graph(format!(
                "Should have eliminated all but the reference source, but found {}",
                self.sequence_list(&sources)
            )));
        }
        Ok(())
    }

    fn sequence_list(&self, vs: &[VertexId]) -> String {
        let names: Vec<String> = vs
            .iter()
            .map(|&v| String::from_utf8_lossy(self.vertex(v).sequence()).into_owned())
            .collect();
        format!("[{}]", names.join(", "))
    }

    /// `BaseGraph.graphEquals(g1, g2)`: same vertex and edge counts, every vertex of `g1` has a
    /// vertex of `g2` with the same bases, and every edge of either graph has an edge in the
    /// other whose source and target have the same bases.
    pub fn graph_equals(g1: &Self, g2: &Self) -> bool {
        if g1.vertex_count() != g2.vertex_count() || g1.edge_count() != g2.edge_count() {
            return false;
        }
        let seqs2: HashSet<&[u8]> = g2.vertices().map(|v| g2.vertex(v).sequence()).collect();
        if !g1
            .vertices()
            .all(|v| seqs2.contains(g1.vertex(v).sequence()))
        {
            return false;
        }
        fn ends<V: GraphVertex, E>(g: &BaseGraph<V, E>, e: EdgeId) -> (&[u8], &[u8]) {
            (
                g.vertex(g.edge_source(e)).sequence(),
                g.vertex(g.edge_target(e)).sequence(),
            )
        }
        let edges1: HashSet<(&[u8], &[u8])> = g1.edges().map(|e| ends(g1, e)).collect();
        let edges2: HashSet<(&[u8], &[u8])> = g2.edges().map(|e| ends(g2, e)).collect();
        g1.edges().all(|e| edges2.contains(&ends(g1, e)))
            && g2.edges().all(|e| edges1.contains(&ends(g2, e)))
    }

    /// `incomingEdgeOf`: the single incoming edge of `v`, `None` if there is none. Panics if
    /// there are several (GATK's `IllegalArgumentException`; its callers check the degree first).
    pub fn incoming_edge_of(&self, v: VertexId) -> Option<EdgeId> {
        singleton_edge(self.incoming(v))
    }

    /// `outgoingEdgeOf`: the single outgoing edge of `v`, `None` if there is none. Panics if
    /// there are several.
    pub fn outgoing_edge_of(&self, v: VertexId) -> Option<EdgeId> {
        singleton_edge(self.outgoing(v))
    }

    /// `addOrUpdateEdge`: adds `e` as `source -> target`, or [`GraphEdge::add`]s it to the edge
    /// already there.
    pub fn add_or_update_edge(&mut self, source: VertexId, target: VertexId, e: E) {
        match self.get_edge(source, target) {
            Some(prev) => self.edge_mut(prev).add(&e),
            None => {
                self.add_edge(source, target, e);
            }
        }
    }

    /// `containsAllVertices`.
    pub fn contains_all_vertices(&self, vertices: impl IntoIterator<Item = VertexId>) -> bool {
        vertices.into_iter().all(|v| self.contains_vertex(v))
    }

    /// `AbstractReadThreadingGraph.getHeaviestIncomingEdge`: the only incoming edge, else the
    /// first incoming edge of greatest multiplicity (`Stream.max`); `None` if there is none
    /// (GATK would throw `NoSuchElementException`).
    pub fn heaviest_incoming_edge(&self, v: VertexId) -> Option<EdgeId> {
        self.heaviest(self.incoming(v))
    }

    /// `AbstractReadThreadingGraph.getHeaviestOutgoingEdge`: as
    /// [`heaviest_incoming_edge`](Self::heaviest_incoming_edge) for outgoing edges.
    pub fn heaviest_outgoing_edge(&self, v: VertexId) -> Option<EdgeId> {
        self.heaviest(self.outgoing(v))
    }

    fn heaviest(&self, edges: &[EdgeId]) -> Option<EdgeId> {
        if edges.len() == 1 {
            return Some(edges[0]);
        }
        let weight = |e: &EdgeId| self.edge(*e).multiplicity();
        stream_max_by(edges, |a: &EdgeId, b: &EdgeId| weight(a).cmp(&weight(b))).copied()
    }
}

fn singleton_edge(edges: &[EdgeId]) -> Option<EdgeId> {
    assert!(
        edges.len() <= 1,
        "Cannot get a single incoming edge for a vertex with multiple incoming edges {edges:?}"
    );
    edges.first().copied()
}
