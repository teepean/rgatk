// Ported from GATK 4.6.2.0 SharedVertexSequenceSplitter.java, CommonSuffixSplitter.java and SplitCommonSuffices.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The splitting half of `SeqGraph.simplifyGraph`:
//!
//! - [`SharedVertexSequenceSplitter`]: pulls the common prefix and suffix out of a set of middle
//!   vertices (used by `MergeDiamonds` and `MergeTails`).
//! - [`CommonSuffixSplitter`]: splits the common suffix off the incoming vertices of a vertex.
//! - [`SplitCommonSuffices`]: the [`VertexBasedTransformer`] running `CommonSuffixSplitter` on
//!   each vertex at most once.
//!
//! GATK's `HashSet`s here (`alreadySplit`, `safeToSplit`'s `outgoingOfBot`) are only asked for
//! membership, so their iteration order never reaches the graph.

use std::collections::HashSet;

use super::base_graph::{GraphEdge, GraphVertex};
use super::digraph::{EdgeId, VertexId};
use super::edge::BaseEdge;
use super::graph_utils::min_kmer_length;
use super::graph_utils::{common_maximum_prefix_length, common_maximum_suffix_length, get_kmers};
use super::merge::VertexBasedTransformer;
use super::seq_graph::SeqGraph;
use super::vertex::SeqVertex;
use crate::error::HcError;

/// `SharedVertexSequenceSplitter`: replaces middle vertices `V_i = prefix + seq_i + suffix`
/// (all reached from one `top` and / or leading to one `bottom`) by `prefix -> seq_i -> suffix`,
/// keeping every path and its weights.
///
/// GATK builds the split in a separate `SeqGraph` and then adds the very same vertex and edge
/// objects to the outer graph. Here the split graph holds copies, and `update_graph` maps its
/// ids to the outer graph's; an edge object added twice (the prefix -> suffix edge is both an
/// outgoing edge of the prefix and an incoming edge of the suffix) is refused the second time,
/// as jgrapht refuses an edge object it already holds before it checks the endpoints (measured
/// in jshell on the GATK jar).
#[derive(Clone, Debug)]
pub struct SharedVertexSequenceSplitter {
    to_splits: Vec<VertexId>,
    prefix_v: SeqVertex,
    suffix_v: SeqVertex,
    split: Option<Split>,
}

#[derive(Clone, Debug)]
struct Split {
    graph: SeqGraph,
    prefix: VertexId,
    suffix: VertexId,
    /// Split-graph ids, in `toSplits` order.
    new_middles: Vec<VertexId>,
    /// Outer-graph edges.
    edges_to_remove: Vec<EdgeId>,
}

impl SharedVertexSequenceSplitter {
    /// `new SharedVertexSequenceSplitter(graph, toSplitsArg)`. Panics if there are fewer than two
    /// vertices or one is not in `graph` (GATK's `IllegalArgumentException`; its callers never do
    /// this).
    pub fn new(graph: &SeqGraph, to_splits: Vec<VertexId>) -> Self {
        assert!(
            to_splits.len() > 1,
            "Can only split at least 2 vertices but only got {to_splits:?}"
        );
        assert!(
            graph.contains_all_vertices(to_splits.iter().copied()),
            "graph doesn't contain all of the vertices to split"
        );
        let (prefix_v, suffix_v) =
            common_prefix_and_suffix_of_vertices(to_splits.iter().map(|&v| graph.vertex(v)));
        SharedVertexSequenceSplitter {
            to_splits,
            prefix_v,
            suffix_v,
            split: None,
        }
    }

    /// `splitAndUpdate`: [`split`](Self::split) then [`update_graph`](Self::update_graph); always
    /// true.
    pub fn split_and_update(
        &mut self,
        outer: &mut SeqGraph,
        top: Option<VertexId>,
        bottom: Option<VertexId>,
    ) -> bool {
        self.split(outer);
        self.update_graph(outer, top, bottom);
        true
    }

    /// `meetsMinMergableSequenceForEitherPrefixOrSuffix`.
    pub fn meets_min_mergable_sequence_for_either_prefix_or_suffix(&self, min: usize) -> bool {
        self.meets_min_mergable_sequence_for_prefix(min)
            || self.meets_min_mergable_sequence_for_suffix(min)
    }

    /// `meetsMinMergableSequenceForPrefix`: the common prefix has at least `min` bases.
    pub fn meets_min_mergable_sequence_for_prefix(&self, min: usize) -> bool {
        self.prefix_v.len() >= min
    }

    /// `meetsMinMergableSequenceForSuffix`: the common suffix has at least `min` bases.
    pub fn meets_min_mergable_sequence_for_suffix(&self, min: usize) -> bool {
        self.suffix_v.len() >= min
    }

    /// `split`: builds the split graph `prefix -> remaining_i -> suffix` (or one
    /// `prefix -> suffix` edge summing the weights of the vertices that are all prefix and
    /// suffix) from the middles of `outer`.
    pub fn split(&mut self, outer: &SeqGraph) {
        let mut graph = SeqGraph::new(outer.kmer_size());
        let prefix = graph.add_vertex(self.prefix_v.clone());
        let suffix = graph.add_vertex(self.suffix_v.clone());
        let mut new_middles = Vec::new();
        let mut edges_to_remove = Vec::new();
        for &mid in &self.to_splits {
            let to_mid = process_edge_to_remove(
                outer,
                mid,
                outer.incoming_edge_of(mid),
                &mut edges_to_remove,
            );
            let from_mid = process_edge_to_remove(
                outer,
                mid,
                outer.outgoing_edge_of(mid),
                &mut edges_to_remove,
            );
            let remaining = outer
                .vertex(mid)
                .without_prefix_and_suffix(self.prefix_v.sequence(), self.suffix_v.sequence());
            match remaining {
                Some(remaining) => {
                    let r = graph.add_vertex(remaining);
                    new_middles.push(r);
                    graph.add_edge(prefix, r, to_mid);
                    graph.add_edge(r, suffix, from_mid);
                }
                None => {
                    let mut e = to_mid.copy();
                    e.add(&from_mid);
                    graph.add_or_update_edge(prefix, suffix, e);
                }
            }
        }
        self.split = Some(Split {
            graph,
            prefix,
            suffix,
            new_middles,
            edges_to_remove,
        });
    }

    /// `updateGraph(top, bot)`: replaces the middles of `outer` by the split, linked in at `top`
    /// (whose outgoing edges reached every middle) and `bot` (reached from every middle); either
    /// may be `None`, not both. Panics on GATK's `IllegalArgumentException` /
    /// `IllegalStateException` preconditions (never violated by its callers).
    pub fn update_graph(
        &mut self,
        outer: &mut SeqGraph,
        top: Option<VertexId>,
        bot: Option<VertexId>,
    ) {
        assert!(
            outer.contains_all_vertices(self.to_splits.iter().copied()),
            "graph doesn't contain all of the original vertices to split"
        );
        assert!(
            top.is_some() || bot.is_some(),
            "Cannot update graph without at least one top or bot vertex, but both were null"
        );
        assert!(
            top.is_none_or(|t| outer.contains_vertex(t)),
            "top {top:?} not found in graph"
        );
        assert!(
            bot.is_none_or(|b| outer.contains_vertex(b)),
            "bot {bot:?} not found in graph"
        );
        let s = self
            .split
            .as_ref()
            .expect("Cannot call updateGraph until split() has been called");
        let sg = &s.graph;

        outer.remove_all_vertices(self.to_splits.iter().copied());
        outer.remove_all_edges(s.edges_to_remove.iter().copied());

        // split-graph vertex -> outer vertex, once it is in the outer graph
        let mut vmap: Vec<Option<VertexId>> = vec![None; sg.vertex_index_bound()];
        for &m in &s.new_middles {
            vmap[m.index()] = Some(outer.add_vertex(sg.vertex(m).clone()));
        }

        let has_prefix_suffix_edge = sg.get_edge(s.prefix, s.suffix).is_some();
        let has_only_prefix_suffix_edges = has_prefix_suffix_edge && sg.out_degree(s.prefix) == 1;
        let need_prefix_node =
            !self.prefix_v.is_empty() || (top.is_none() && !has_only_prefix_suffix_edges);
        let need_suffix_node =
            !self.suffix_v.is_empty() || (bot.is_none() && !has_only_prefix_suffix_edges);

        // addPrefixNodeAndEdges / addSuffixNodeAndEdges
        if need_prefix_node {
            let p = outer.add_vertex(self.prefix_v.clone());
            vmap[s.prefix.index()] = Some(p);
            if let Some(top) = top {
                let e =
                    BaseEdge::make_or_edge(sg.outgoing(s.prefix).iter().map(|&e| sg.edge(e)), 1);
                outer.add_edge(top, p, e);
            }
        }
        if need_suffix_node {
            let x = outer.add_vertex(self.suffix_v.clone());
            vmap[s.suffix.index()] = Some(x);
            if let Some(bot) = bot {
                let e =
                    BaseEdge::make_or_edge(sg.incoming(s.suffix).iter().map(|&e| sg.edge(e)), 1);
                outer.add_edge(x, bot, e);
            }
        }
        let top_for_connect = if need_prefix_node {
            vmap[s.prefix.index()]
        } else {
            top
        };
        let bot_for_connect = if need_suffix_node {
            vmap[s.suffix.index()]
        } else {
            bot
        };

        // the outer id each split-graph edge object went to
        let mut added: Vec<Option<EdgeId>> = vec![None; sg.edge_index_bound()];
        let mut add_edge_object =
            |outer: &mut SeqGraph, e: EdgeId, src: Option<VertexId>, tgt: Option<VertexId>| {
                if added[e.index()].is_some_and(|x| outer.contains_edge(x)) {
                    return; // jgrapht: an edge object already in the graph is refused
                }
                let src = src.expect("no such vertex in graph");
                let tgt = tgt.expect("no such vertex in graph");
                if let Some(x) = outer.add_edge(src, tgt, sg.edge(e).clone()) {
                    added[e.index()] = Some(x);
                }
            };

        // addEdgesFromTopNode
        if let Some(top_for_connect) = top_for_connect {
            for &e in sg.outgoing(s.prefix) {
                let target = sg.edge_target(e);
                if target == s.suffix {
                    // going straight from prefix -> suffix
                    if bot_for_connect.is_some() {
                        add_edge_object(outer, e, Some(top_for_connect), bot_for_connect);
                    }
                } else {
                    add_edge_object(outer, e, Some(top_for_connect), vmap[target.index()]);
                }
            }
        }
        // addEdgesToBottomNode
        if let Some(bot_for_connect) = bot_for_connect {
            for &e in sg.incoming(s.suffix) {
                let source = sg.edge_source(e);
                add_edge_object(outer, e, vmap[source.index()], Some(bot_for_connect));
            }
        }
    }

    /// `getPrefixV`: the common prefix (possibly empty).
    pub fn prefix_v(&self) -> &SeqVertex {
        &self.prefix_v
    }

    /// `getSuffixV`: the common suffix (possibly empty).
    pub fn suffix_v(&self) -> &SeqVertex {
        &self.suffix_v
    }

    /// `getSplitGraph`: `None` until [`split`](Self::split).
    pub fn split_graph(&self) -> Option<&SeqGraph> {
        self.split.as_ref().map(|s| &s.graph)
    }

    /// The prefix vertex's id in the split graph. Panics before [`split`](Self::split).
    pub fn split_prefix(&self) -> VertexId {
        self.split.as_ref().expect("split() not called").prefix
    }

    /// The suffix vertex's id in the split graph. Panics before [`split`](Self::split).
    pub fn split_suffix(&self) -> VertexId {
        self.split.as_ref().expect("split() not called").suffix
    }

    /// `getNewMiddles`: the remaining middles' ids in the split graph. Panics before
    /// [`split`](Self::split).
    pub fn new_middles(&self) -> &[VertexId] {
        &self.split.as_ref().expect("split() not called").new_middles
    }
}

/// `processEdgeToRemove`: a copy of `e`, scheduling `e` for removal, or, without an edge, a
/// new 0-multiplicity edge that is a reference edge if `v` is a reference node.
fn process_edge_to_remove(
    outer: &SeqGraph,
    v: VertexId,
    e: Option<EdgeId>,
    edges_to_remove: &mut Vec<EdgeId>,
) -> BaseEdge {
    match e {
        None => BaseEdge::new(outer.is_reference_node(v), 0),
        Some(e) => {
            edges_to_remove.push(e);
            outer.edge(e).copy()
        }
    }
}

/// `SharedVertexSequenceSplitter.commonPrefixAndSuffixOfVertices`: the longest common prefix,
/// then the longest common suffix of what the prefix leaves of the shortest sequence, both taken
/// from the first vertex. Panics on no vertices.
pub fn common_prefix_and_suffix_of_vertices<'a>(
    middle_vertices: impl IntoIterator<Item = &'a SeqVertex>,
) -> (SeqVertex, SeqVertex) {
    let kmers = get_kmers(middle_vertices);
    let min = min_kmer_length(&kmers);
    let prefix_len = common_maximum_prefix_length(&kmers);
    let suffix_len = common_maximum_suffix_length(&kmers, min - prefix_len);
    let kmer = kmers[0];
    (
        SeqVertex::new(&kmer[..prefix_len]),
        SeqVertex::new(&kmer[kmer.len() - suffix_len..]),
    )
}

/// GATK's `CommonSuffixSplitter`: replaces each incoming vertex `x + S` of a vertex by
/// `x -> S`, with a copy of the shared suffix `S` per incoming vertex (the partner
/// `SharedSequenceMerger` puts the copies back together).
pub struct CommonSuffixSplitter;

impl CommonSuffixSplitter {
    /// `split(graph, v)`: true if the incoming vertices of `v` were split. Panics if `v` is not
    /// in `graph`.
    pub fn split(graph: &mut SeqGraph, v: VertexId) -> bool {
        assert!(
            graph.contains_vertex(v),
            "graph doesn't contain vertex v {v:?}"
        );
        let to_split = graph.incoming_vertices_of(v);
        let Some(template) = common_suffix_of(graph, v, &to_split) else {
            return false;
        };
        let mut edges_to_remove = Vec::new();
        for &mid in &to_split {
            // my own copy of the suffix
            let suffix_v = graph.add_vertex(template.clone());
            let prefix_v = graph.vertex(mid).without_suffix(template.sequence());
            let out = graph
                .outgoing_edge_of(mid)
                .expect("safeToSplit: one outgoing edge");
            let incoming_target = match prefix_v {
                // this node is entirely explained by suffix
                None => suffix_v,
                Some(prefix_v) => {
                    let p = graph.add_vertex(prefix_v);
                    let is_ref = graph.edge(out).is_ref();
                    graph.add_edge(p, suffix_v, BaseEdge::new(is_ref, 1));
                    edges_to_remove.push(out);
                    p
                }
            };
            let out_target = graph.edge_target(out);
            let out_copy = graph.edge(out).copy();
            graph.add_edge(suffix_v, out_target, out_copy);
            for in_e in graph.incoming(mid).to_vec() {
                let source = graph.edge_source(in_e);
                let copy = graph.edge(in_e).copy();
                graph.add_edge(source, incoming_target, copy);
                edges_to_remove.push(in_e);
            }
        }
        graph.remove_all_vertices(to_split);
        graph.remove_all_edges(edges_to_remove);
        true
    }
}

/// `commonSuffix(graph, v, toSplit)`: the suffix to split off, or `None` if splitting is unsafe
/// or useless.
fn common_suffix_of(graph: &SeqGraph, v: VertexId, to_split: &[VertexId]) -> Option<SeqVertex> {
    if to_split.len() < 2 || !safe_to_split(graph, v, to_split) {
        return None;
    }
    let template = common_suffix(to_split.iter().map(|&x| graph.vertex(x)));
    if template.is_empty()
        || would_eliminate_ref_source(graph, &template, to_split)
        || all_vertices_are_the_common_suffix(graph, &template, to_split)
    {
        return None;
    }
    Some(template)
}

/// `wouldEliminateRefSource`: the first reference source among `to_splits` is all suffix.
fn would_eliminate_ref_source(
    graph: &SeqGraph,
    common: &SeqVertex,
    to_splits: &[VertexId],
) -> bool {
    for &t in to_splits {
        if graph.is_ref_source(t) {
            return graph.vertex(t).len() == common.len();
        }
    }
    false
}

/// `allVerticesAreTheCommonSuffix`.
fn all_vertices_are_the_common_suffix(
    graph: &SeqGraph,
    common: &SeqVertex,
    to_splits: &[VertexId],
) -> bool {
    to_splits
        .iter()
        .all(|&t| graph.vertex(t).len() == common.len())
}

/// `safeToSplit`: every vertex to split has its single outgoing edge to `bot`, is not `bot`, and
/// is not an outgoing vertex of `bot`.
fn safe_to_split(graph: &SeqGraph, bot: VertexId, to_merge: &[VertexId]) -> bool {
    let outgoing_of_bot: HashSet<VertexId> = graph.outgoing_vertices_of(bot).into_iter().collect();
    for &m in to_merge {
        // m == bot => don't allow self cycles in the graph
        if m == bot || graph.out_degree(m) != 1 || !graph.outgoing_vertices_of(m).contains(&bot) {
            return false;
        }
        // forbid cycles from bottom -> mid
        if outgoing_of_bot.contains(&m) {
            return false;
        }
    }
    true
}

/// `commonSuffix(middleVertices)`: the longest suffix all sequences share, from the first.
fn common_suffix<'a>(middle_vertices: impl IntoIterator<Item = &'a SeqVertex>) -> SeqVertex {
    let kmers = get_kmers(middle_vertices);
    let min = min_kmer_length(&kmers);
    let suffix_len = common_maximum_suffix_length(&kmers, min);
    let kmer = kmers[0];
    SeqVertex::new(&kmer[kmer.len() - suffix_len..])
}

/// GATK's `SplitCommonSuffices`: [`CommonSuffixSplitter::split`] seeded on each vertex, at most
/// once per vertex for the life of the transformer.
#[derive(Debug, Default)]
pub struct SplitCommonSuffices {
    already_split: HashSet<VertexId>,
}

impl SplitCommonSuffices {
    pub fn new() -> Self {
        Self::default()
    }
}

impl VertexBasedTransformer for SplitCommonSuffices {
    fn try_to_transform(
        &mut self,
        graph: &mut SeqGraph,
        bottom: VertexId,
    ) -> Result<bool, HcError> {
        if !self.already_split.insert(bottom) {
            return Ok(false);
        }
        Ok(CommonSuffixSplitter::split(graph, bottom))
    }
}
