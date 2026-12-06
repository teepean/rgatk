// Ported from GATK 4.6.2.0 Path.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `Path<V, E>`: a walk through a [`BaseGraph`] as its edges in order plus its last
//! vertex. GATK's `Path` keeps a reference to its graph; this one is graph-free and the methods
//! that need the graph take it, so k-best search can store paths while borrowing the graph
//! freely. Constructors that GATK validates panic on the same conditions (an edge not in the
//! graph, or not contiguous with the path): these are programming errors, never data-dependent.

use super::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use super::digraph::{EdgeId, VertexId};
use crate::cigar::Cigar;
use crate::cigar_utils::calculate_cigar;
use crate::error::HcError;
use crate::sw::{SwOverhang, SwParameters};

/// `Path`: `edges` in order, ending at `last_vertex` (with no edges, the path is that vertex).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Path {
    edges: Vec<EdgeId>,
    last_vertex: VertexId,
}

impl Path {
    /// `new Path(initialVertex, graph)`: the path of just `initial_vertex`; panics if it is not
    /// in `graph`.
    pub fn new<V, E>(initial_vertex: VertexId, graph: &BaseGraph<V, E>) -> Path {
        assert!(
            graph.contains_vertex(initial_vertex),
            "Vertex {initial_vertex:?} must be part of graph"
        );
        Path {
            edges: Vec::new(),
            last_vertex: initial_vertex,
        }
    }

    /// `new Path(edgesInOrder, lastVertex, graph)`: no validation.
    pub fn from_parts(edges: Vec<EdgeId>, last_vertex: VertexId) -> Path {
        Path { edges, last_vertex }
    }

    /// `new Path(p, edge)`: this path extended by `edge`, which must leave its last vertex.
    pub fn extended<V, E>(&self, edge: EdgeId, graph: &BaseGraph<V, E>) -> Path {
        assert!(
            graph.contains_edge(edge),
            "Graph must contain edge {edge:?} but it doesn't"
        );
        assert!(
            graph.edge_source(edge) == self.last_vertex,
            "Edges added to path must be contiguous."
        );
        let mut edges = Vec::with_capacity(self.edges.len() + 1);
        edges.extend_from_slice(&self.edges);
        edges.push(edge);
        Path {
            edges,
            last_vertex: graph.edge_target(edge),
        }
    }

    /// `new Path(p, edges)`: this path extended by the non-empty contiguous `edges`.
    pub fn extended_by<V, E>(&self, edges: &[EdgeId], graph: &BaseGraph<V, E>) -> Path {
        assert!(!edges.is_empty(), "Edge cannot be null");
        for &e in edges {
            assert!(
                graph.contains_edge(e),
                "Graph must contain edge {e:?} but it doesn't"
            );
        }
        let mut tmp = self.last_vertex;
        for &e in edges {
            assert!(
                graph.edge_source(e) == tmp,
                "Edges added to path must be contiguous."
            );
            tmp = graph.edge_target(e);
        }
        let mut all = Vec::with_capacity(self.edges.len() + edges.len());
        all.extend_from_slice(&self.edges);
        all.extend_from_slice(edges);
        Path {
            edges: all,
            last_vertex: tmp,
        }
    }

    /// `new Path(edge, p)`: this path with `edge` prepended; `edge` must enter its first vertex.
    pub fn prepended<V, E>(&self, edge: EdgeId, graph: &BaseGraph<V, E>) -> Path {
        assert!(
            graph.contains_edge(edge),
            "Graph must contain edge {edge:?} but it doesn't"
        );
        assert!(
            graph.edge_target(edge) == self.first_vertex(graph),
            "Edges added to path must be contiguous."
        );
        let mut edges = Vec::with_capacity(self.edges.len() + 1);
        edges.push(edge);
        edges.extend_from_slice(&self.edges);
        Path {
            edges,
            last_vertex: self.last_vertex,
        }
    }

    /// `length()`: the number of edges.
    pub fn len(&self) -> usize {
        self.edges.len()
    }

    /// No edges (a single-vertex path).
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }

    /// `pathsAreTheSame`: same edges.
    pub fn paths_are_the_same(&self, other: &Path) -> bool {
        self.edges == other.edges
    }

    /// `containsVertex`.
    pub fn contains_vertex<V, E>(&self, v: VertexId, graph: &BaseGraph<V, E>) -> bool {
        v == self.first_vertex(graph) || self.edges.iter().any(|&e| graph.edge_target(e) == v)
    }

    /// `getEdges`.
    pub fn edges(&self) -> &[EdgeId] {
        &self.edges
    }

    /// `getLastEdge` (`None` for a path without edges, where GATK throws).
    pub fn last_edge(&self) -> Option<EdgeId> {
        self.edges.last().copied()
    }

    /// `getVertices`: the first vertex, then each edge's target.
    pub fn vertices<V, E>(&self, graph: &BaseGraph<V, E>) -> Vec<VertexId> {
        let mut result = Vec::with_capacity(self.edges.len() + 1);
        result.push(self.first_vertex(graph));
        result.extend(self.edges.iter().map(|&e| graph.edge_target(e)));
        result
    }

    /// `getLastVertex`.
    pub fn last_vertex(&self) -> VertexId {
        self.last_vertex
    }

    /// `getFirstVertex`.
    pub fn first_vertex<V, E>(&self, graph: &BaseGraph<V, E>) -> VertexId {
        match self.edges.first() {
            None => self.last_vertex,
            Some(&e) => graph.edge_source(e),
        }
    }

    /// `getBases`: the first vertex's full additional sequence (as a source), then each edge
    /// target's non-source additional sequence.
    pub fn bases<V: GraphVertex, E>(&self, graph: &BaseGraph<V, E>) -> Vec<u8> {
        let Some(&first) = self.edges.first() else {
            return graph
                .vertex(self.last_vertex)
                .additional_sequence(true)
                .to_vec();
        };
        let mut bases = graph
            .vertex(graph.edge_source(first))
            .additional_sequence(true)
            .to_vec();
        for &e in &self.edges {
            bases.extend_from_slice(
                graph
                    .vertex(graph.edge_target(e))
                    .additional_sequence(false),
            );
        }
        bases
    }

    /// `calculateCigar(refSeq, aligner, pathToReferenceSWParameters)`: the path's bases aligned
    /// to `ref_seq` with soft-clipped overhangs (`CigarUtils.calculateCigar`); `None` if no
    /// reasonable alignment exists.
    pub fn calculate_cigar<V: GraphVertex, E: GraphEdge>(
        &self,
        graph: &BaseGraph<V, E>,
        ref_seq: &[u8],
        path_to_reference_sw_parameters: &SwParameters,
    ) -> Result<Option<Cigar>, HcError> {
        calculate_cigar(
            ref_seq,
            &self.bases(graph),
            path_to_reference_sw_parameters,
            SwOverhang::SoftClip,
        )
    }
}
