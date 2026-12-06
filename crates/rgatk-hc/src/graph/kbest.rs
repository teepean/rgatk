// Ported from GATK 4.6.2.0 GraphBasedKBestHaplotypeFinder.java, KBestHaplotypeFinder.java and KBestHaplotype.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `GraphBasedKBestHaplotypeFinder`: the best-scoring source-to-sink paths of an assembly
//! graph.
//!
//! - Cycles (`CycleDetector`) are cut first, on a copy of the graph: a depth-first walk from each
//!   source in `outgoingEdgesOf` order marks every edge into an already visited vertex (GATK's
//!   "parent" set is never unwound, so it is a visited set) and every vertex that reaches no
//!   sink; both are removed from a clone. Vertex and edge ids survive the clone, so the paths
//!   are valid in the input graph too.
//! - The search is GATK's: a `java.util.PriorityQueue` ([`JavaPriorityQueue`]) ordered by score
//!   (descending, `Double.compare`) and then by the bases (descending, `BASES_COMPARATOR`), each
//!   vertex expanded at most `max` times, a path complete when it reaches a sink. An extension by
//!   an edge of multiplicity `m` out of a vertex whose outgoing edges total `total` adds
//!   `log10(m) - log10(total)` (fdlibm `log10`, Java's operation order).
//! - `KBestHaplotype.isReference` starts false and is only ever and-ed, so it is always false.

use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::HashSet;

use rgatk_java::jmath;
use rgatk_java::priority_queue::JavaPriorityQueue;

use super::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use super::digraph::{EdgeId, VertexId};
use super::path::Path;
use super::seq_graph::SeqGraph;
use crate::error::HcError;
use crate::haplotype::Haplotype;

/// `KBestHaplotype`: a path, its bases (cached; GATK recomputes them in every comparison) and
/// its score.
#[derive(Clone, Debug)]
pub struct KBestHaplotype {
    path: Path,
    bases: Vec<u8>,
    score: f64,
    is_reference: bool,
}

impl KBestHaplotype {
    /// `score()`.
    pub fn score(&self) -> f64 {
        self.score
    }

    /// `isReference()`: always false (see the module notes).
    pub fn is_reference(&self) -> bool {
        self.is_reference
    }

    /// The path through the finder's graph.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// `getBases()`.
    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    /// `haplotype()`: a haplotype of the path's bases with its score.
    pub fn haplotype(&self) -> Haplotype {
        let mut h = Haplotype::new(&self.bases, self.is_reference);
        h.score = self.score;
        h
    }
}

/// Java `Double.compare` (all NaNs equal and above everything, -0.0 below 0.0).
fn java_double_compare(a: f64, b: f64) -> Ordering {
    let key = |x: f64| -> i64 {
        let bits = if x.is_nan() {
            0x7ff8_0000_0000_0000u64
        } else {
            x.to_bits()
        } as i64;
        // order the IEEE bit patterns as signed integers: flip the magnitude of negatives
        if bits < 0 {
            bits ^ 0x7fff_ffff_ffff_ffff
        } else {
            bits
        }
    };
    key(a).cmp(&key(b))
}

/// `BaseUtils.BASES_COMPARATOR`: signed bytes lexicographically, then length.
fn bases_cmp(a: &[u8], b: &[u8]) -> Ordering {
    for (&x, &y) in a.iter().zip(b) {
        let c = (x as i8).cmp(&(y as i8));
        if c != Ordering::Equal {
            return c;
        }
    }
    a.len().cmp(&b.len())
}

/// `K_BEST_HAPLOTYPE_COMPARATOR`: score descending, then bases descending.
fn k_best_cmp(a: &KBestHaplotype, b: &KBestHaplotype) -> Ordering {
    java_double_compare(b.score, a.score).then_with(|| bases_cmp(&b.bases, &a.bases))
}

/// GATK's `GraphBasedKBestHaplotypeFinder` over a graph (borrowed, or a cycle-free copy).
pub struct GraphBasedKBestHaplotypeFinder<'g, V: GraphVertex, E: GraphEdge> {
    graph: Cow<'g, BaseGraph<V, E>>,
    sources: Vec<VertexId>,
    sinks: Vec<VertexId>,
}

impl<'g, V: GraphVertex, E: GraphEdge> GraphBasedKBestHaplotypeFinder<'g, V, E> {
    /// `new GraphBasedKBestHaplotypeFinder(graph, sources, sinks)` (duplicates dropped, first
    /// occurrence kept, as the Java sets). `HcError::Graph` when a source or sink is not in the
    /// graph (GATK's `IllegalArgumentException`) or when cutting the cycles leaves no path or
    /// removes nothing (its `IllegalStateException`s).
    pub fn new(
        graph: &'g BaseGraph<V, E>,
        sources: Vec<VertexId>,
        sinks: Vec<VertexId>,
    ) -> Result<Self, HcError> {
        let dedup = |vs: Vec<VertexId>| {
            let mut seen = HashSet::new();
            vs.into_iter()
                .filter(|v| seen.insert(*v))
                .collect::<Vec<_>>()
        };
        let sources = dedup(sources);
        let sinks = dedup(sinks);
        if !graph.contains_all_vertices(sources.iter().copied()) {
            return Err(HcError::Graph("source does not belong to the graph".into()));
        }
        if !graph.contains_all_vertices(sinks.iter().copied()) {
            return Err(HcError::Graph("sink does not belong to the graph".into()));
        }
        let graph = if graph.has_cycles() {
            Cow::Owned(remove_cycles_and_vertices_that_dont_lead_to_sinks(
                graph, &sources, &sinks,
            )?)
        } else {
            Cow::Borrowed(graph)
        };
        Ok(GraphBasedKBestHaplotypeFinder {
            graph,
            sources,
            sinks,
        })
    }

    /// The single-source, single-sink constructor (`findBestPaths` passes the reference source
    /// and sink).
    pub fn with_source_sink(
        graph: &'g BaseGraph<V, E>,
        source: VertexId,
        sink: VertexId,
    ) -> Result<Self, HcError> {
        Self::new(graph, vec![source], vec![sink])
    }

    /// The constructor over all of the graph's sources and sinks (`vertexSet()` order).
    pub fn all(graph: &'g BaseGraph<V, E>) -> Result<Self, HcError> {
        Self::new(graph, graph.sources(), graph.sinks())
    }

    /// The graph searched: the input graph, or its copy without the cycle edges and the
    /// vertices that reach no sink.
    pub fn graph(&self) -> &BaseGraph<V, E> {
        &self.graph
    }

    pub fn sources(&self) -> &[VertexId] {
        &self.sources
    }

    pub fn sinks(&self) -> &[VertexId] {
        &self.sinks
    }

    /// `findBestHaplotypes(maxNumberOfHaplotypes)`: at most `max` paths, best first.
    pub fn find_best_haplotypes(&self, max: usize) -> Vec<KBestHaplotype> {
        let graph: &BaseGraph<V, E> = &self.graph;
        let mut result = Vec::new();
        let mut queue = JavaPriorityQueue::new(k_best_cmp);
        for &source in &self.sources {
            let path = Path::new(source, graph);
            let bases = path.bases(graph);
            queue.add(KBestHaplotype {
                path,
                bases,
                score: 0.0,
                is_reference: false,
            });
        }
        let mut is_sink = vec![false; graph.vertex_index_bound()];
        for &s in &self.sinks {
            is_sink[s.index()] = true;
        }
        let mut vertex_counts = vec![0usize; graph.vertex_index_bound()];
        while result.len() < max {
            let Some(path_to_extend) = queue.poll() else {
                break;
            };
            let vertex_to_extend = path_to_extend.path.last_vertex();
            if is_sink[vertex_to_extend.index()] {
                result.push(path_to_extend);
                continue;
            }
            let count = &mut vertex_counts[vertex_to_extend.index()];
            let expand = *count < max;
            *count += 1;
            if !expand {
                continue;
            }
            let outgoing = graph.outgoing(vertex_to_extend);
            let total_outgoing_multiplicity = outgoing
                .iter()
                .fold(0i32, |t, &e| t.wrapping_add(graph.edge(e).multiplicity()));
            for &e in outgoing {
                queue.add(extend(
                    graph,
                    &path_to_extend,
                    e,
                    total_outgoing_multiplicity,
                ));
            }
        }
        result
    }

    /// `findBestHaplotypes()`: every path (`Integer.MAX_VALUE`).
    pub fn find_all(&self) -> Vec<KBestHaplotype> {
        self.find_best_haplotypes(i32::MAX as usize)
    }
}

/// `new KBestHaplotype(p, edge, totalOutgoingMultiplicity)`.
fn extend<V: GraphVertex, E: GraphEdge>(
    graph: &BaseGraph<V, E>,
    p: &KBestHaplotype,
    edge: EdgeId,
    total_outgoing_multiplicity: i32,
) -> KBestHaplotype {
    let path = p.path.extended(edge, graph);
    let mut bases = Vec::with_capacity(p.bases.len() + 1);
    bases.extend_from_slice(&p.bases);
    bases.extend_from_slice(
        graph
            .vertex(graph.edge_target(edge))
            .additional_sequence(false),
    );
    KBestHaplotype {
        path,
        bases,
        score: p.score
            + compute_log_penalty_score(
                graph.edge(edge).multiplicity(),
                total_outgoing_multiplicity,
            ),
        // `isReference &= edge.isRef()` on a field that starts false
        is_reference: false,
    }
}

/// `KBestHaplotype.computeLogPenaltyScore`.
pub fn compute_log_penalty_score(edge_multiplicity: i32, total_outgoing_multiplicity: i32) -> f64 {
    jmath::log10(f64::from(edge_multiplicity))
        - jmath::log10(f64::from(total_outgoing_multiplicity))
}

/// `removeCyclesAndVerticesThatDontLeadToSinks`.
fn remove_cycles_and_vertices_that_dont_lead_to_sinks<V: GraphVertex, E: GraphEdge>(
    original: &BaseGraph<V, E>,
    sources: &[VertexId],
    sinks: &[VertexId],
) -> Result<BaseGraph<V, E>, HcError> {
    let mut edges_to_remove: HashSet<EdgeId> = HashSet::new();
    let mut vertices_to_remove: HashSet<VertexId> = HashSet::new();
    let sink_set: HashSet<VertexId> = sinks.iter().copied().collect();
    let mut found_some_path = false;
    for &source in sources {
        let mut parent_vertices = HashSet::new();
        found_some_path = find_guilty_vertices_and_edges_to_remove_cycles(
            original,
            source,
            &sink_set,
            &mut edges_to_remove,
            &mut vertices_to_remove,
            &mut parent_vertices,
        ) || found_some_path;
    }
    if !found_some_path {
        let names = |vs: &[VertexId]| {
            vs.iter()
                .map(|&v| String::from_utf8_lossy(original.vertex(v).sequence()).into_owned())
                .collect::<Vec<_>>()
                .join(", ")
        };
        return Err(HcError::Graph(format!(
            "could not find any path from the source vertex to the sink vertex after removing \
             cycles: [{}] => [{}]",
            names(sources),
            names(sinks)
        )));
    }
    if edges_to_remove.is_empty() && vertices_to_remove.is_empty() {
        return Err(HcError::Graph(
            "cannot find a way to remove the cycles".into(),
        ));
    }
    let mut result = original.clone();
    // removal order does not change the order of what is left
    result.remove_all_edges(edges_to_remove);
    result.remove_all_vertices(vertices_to_remove);
    Ok(result)
}

/// `findGuiltyVerticesAndEdgesToRemoveCycles`, iteratively: true if `start` reaches a sink.
fn find_guilty_vertices_and_edges_to_remove_cycles<V: GraphVertex, E: GraphEdge>(
    graph: &BaseGraph<V, E>,
    start: VertexId,
    sinks: &HashSet<VertexId>,
    edges_to_remove: &mut HashSet<EdgeId>,
    vertices_to_remove: &mut HashSet<VertexId>,
    parent_vertices: &mut HashSet<VertexId>,
) -> bool {
    struct Frame {
        vertex: VertexId,
        next_edge: usize,
        reaches_sink: bool,
    }
    if sinks.contains(&start) {
        return true;
    }
    parent_vertices.insert(start);
    let mut stack = vec![Frame {
        vertex: start,
        next_edge: 0,
        reaches_sink: false,
    }];
    loop {
        let top = stack.last_mut().expect("non-empty until the start returns");
        let outgoing = graph.outgoing(top.vertex);
        if top.next_edge < outgoing.len() {
            let edge = outgoing[top.next_edge];
            top.next_edge += 1;
            let child = graph.edge_target(edge);
            if parent_vertices.contains(&child) {
                edges_to_remove.insert(edge);
            } else if sinks.contains(&child) {
                top.reaches_sink = true;
            } else {
                parent_vertices.insert(child);
                stack.push(Frame {
                    vertex: child,
                    next_edge: 0,
                    reaches_sink: false,
                });
            }
            continue;
        }
        let done = stack.pop().expect("non-empty");
        if !done.reaches_sink {
            vertices_to_remove.insert(done.vertex);
        }
        match stack.last_mut() {
            Some(parent) => parent.reaches_sink |= done.reaches_sink,
            None => return done.reaches_sink,
        }
    }
}

/// `new GraphBasedKBestHaplotypeFinder<>(graph, source, sink).findBestHaplotypes(max)`, as
/// `ReadThreadingAssembler.findBestPaths` runs it.
pub fn find_best_haplotypes(
    graph: &SeqGraph,
    source: VertexId,
    sink: VertexId,
    max: usize,
) -> Result<Vec<KBestHaplotype>, HcError> {
    Ok(
        GraphBasedKBestHaplotypeFinder::with_source_sink(graph, source, sink)?
            .find_best_haplotypes(max),
    )
}
