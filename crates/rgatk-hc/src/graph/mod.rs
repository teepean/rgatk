//! The local-assembly graphs: a directed graph that iterates as jgrapht 1.1.0's
//! `DefaultDirectedGraph` (the order GATK 4.6.2.0's assembler walks, which decides the
//! haplotypes), GATK's `BaseGraph` operations on it, and the vertex, edge and path types.
//!
//! - [`digraph`]: [`DiGraph`](digraph::DiGraph) with stable [`VertexId`](digraph::VertexId) /
//!   [`EdgeId`](digraph::EdgeId) handles (GATK's identity-equal vertex and edge objects).
//! - [`base_graph`]: [`BaseGraph`](base_graph::BaseGraph) and the
//!   [`GraphVertex`](base_graph::GraphVertex) / [`GraphEdge`](base_graph::GraphEdge) traits.
//! - [`vertex`]: `SeqVertex`, `MultiDeBruijnVertex`; [`edge`]: `BaseEdge`, `MultiSampleEdge`.
//! - [`path`]: `Path`; [`seq_graph`]: `SeqGraph` and its simplification (`simplifyGraph`,
//!   `zipLinearChains`), whose transformers live in [`merge`] and [`split`], with the
//!   prefix / suffix helpers of [`graph_utils`].
//! - [`kbest`]: `GraphBasedKBestHaplotypeFinder`, the best source-to-sink paths.
//! - [`kmer`]: `Kmer`; [`read_threading`]: `ReadThreadingGraph`, the de Bruijn graph the reads
//!   are threaded into; [`chain_pruner`]: low-weight chain pruning; [`adaptive_pruner`]: the
//!   adaptive chain pruning of flow mode; [`dangling`]: dangling-end recovery.

pub mod adaptive_pruner;
pub mod base_graph;
pub mod chain_pruner;
pub mod dangling;
pub mod digraph;
pub mod edge;
pub mod graph_utils;
pub mod kbest;
pub mod kmer;
pub mod merge;
pub mod path;
pub mod read_threading;
pub mod seq_graph;
pub mod split;
pub mod vertex;

pub use adaptive_pruner::{prune_adaptive, AdaptivePruning, PruneOutcome};
pub use base_graph::{BaseGraph, GraphEdge, GraphVertex};
pub use chain_pruner::{find_all_chains, prune_low_weight_chains, PrunableGraph};
pub use dangling::DanglingChainMergeHelper;
pub use digraph::{DiGraph, EdgeId, VertexId};
pub use edge::{BaseEdge, MultiSampleEdge};
pub use kmer::Kmer;
pub use path::Path;
pub use read_threading::ReadThreadingGraph;
pub use seq_graph::SeqGraph;
pub use vertex::{MultiDeBruijnVertex, SeqVertex};
