// Ported from GATK 4.6.2.0 AbstractReadThreadingGraph.java and ReadThreadingGraph.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `ReadThreadingGraph` (with `AbstractReadThreadingGraph`): the de Bruijn graph the
//! local assembler threads the reference and the reads into, before pruning, dangling-end
//! recovery ([`dangling`](super::dangling)) and conversion to a [`SeqGraph`].
//!
//! # GATK's overrides without virtual dispatch
//!
//! GATK's graph *is* a `BaseGraph`, and `AbstractReadThreadingGraph` overrides two of its
//! methods: `removeVertex` (also drop the vertex's kmer from `kmerToVertexMap`) and
//! `removeSingletonOrphanVertices` (no reference-source exemption). Every inherited removal
//! (`removeAllVertices`, `removePathsNotConnectedToRef`, ...) dispatches to the overridden
//! `removeVertex`; that was checked black-box in jshell on the GATK jar (jgrapht 1.1.0's
//! `removeAllVertices` calls the subclass's `removeVertex` once per element, `removeVertex(null)`
//! returns false). Here [`ReadThreadingGraph`] owns its [`BaseGraph`] and dereferences to it
//! **read-only**, so every mutation goes through a method of this type that reproduces the
//! override: [`remove_vertex`](ReadThreadingGraph::remove_vertex) and
//! [`remove_all_vertices`](ReadThreadingGraph::remove_all_vertices) directly, and the inherited
//! `BaseGraph` removals by noting which vertices they removed and dropping those vertices' kmers.
//! The map entry goes with the removed vertex's *kmer*, as GATK, even where the map points at
//! another vertex of that kmer (a read that meets the reference source's kmer away from the
//! reference start gets a second vertex for it; pruning that duplicate drops the reference
//! source's kmer). `isLowQualityGraph` reads the map's size after pruning, so this decides
//! which kmer sizes the assembler accepts.
//!
//! The kmer map and the non-unique kmer set are only looked up and counted (their iteration
//! order never reaches output), so they are hash containers. Not ported: debugging state (read
//! names on vertices, `additionalInfo`, the `referencePath` list only the junction-tree graph
//! reads, DOT output) and `clone` (GATK's shallow clone would share the kmer map; normal mode
//! never clones the read-threading graph).

use std::collections::{HashMap, HashSet};
use std::ops::Deref;
use std::sync::Arc;

use super::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use super::digraph::{EdgeId, VertexId};
use super::edge::MultiSampleEdge;
use super::kmer::Kmer;
use super::seq_graph::SeqGraph;
use super::vertex::MultiDeBruijnVertex;
use crate::error::HcError;
use crate::reads::HcRead;

/// `AbstractReadThreadingGraph.ANONYMOUS_SAMPLE`: the sample of sequences added without one
/// (the reference).
pub const ANONYMOUS_SAMPLE: &str = "XXX_UNNAMED_XXX";

/// `SequenceForKmers`: bases `[start, stop)` of `sequence` to thread, with a weight.
#[derive(Clone, Debug)]
struct SequenceForKmers {
    sequence: Arc<[u8]>,
    start: usize,
    stop: usize,
    count: i32,
    is_ref: bool,
}

/// GATK `ReadThreadingGraph`: a `BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>` built by
/// threading sequences kmer by kmer. Dereferences (read-only) to the [`BaseGraph`].
#[derive(Debug)]
pub struct ReadThreadingGraph {
    pub(super) graph: BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>,
    /// `pending`: per sample (LinkedHashMap order), the sequences added before building.
    pending: Vec<(String, Vec<SequenceForKmers>)>,
    /// `kmerToVertexMap`: the unique kmers and their vertex.
    kmer_to_vertex: HashMap<Kmer, VertexId>,
    /// `nonUniqueKmers` (computed by `buildGraphIfNecessary`).
    non_unique_kmers: HashSet<Kmer>,
    ref_source: Option<Kmer>,
    already_built: bool,
    min_base_quality: u8,
    num_pruning_samples: usize,
    pub(super) min_matching_bases_to_dangling_end_recovery: i32,
    pub(super) max_mismatches_in_dangling_head: i32,
    increase_counts_through_branches: bool,
    start_threading_only_at_existing_vertex: bool,
}

impl Deref for ReadThreadingGraph {
    type Target = BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>;
    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}

impl ReadThreadingGraph {
    /// The graph `ReadThreadingAssembler.createGraph` builds in normal mode:
    /// `new ReadThreadingGraph(kmerSize, false, minBaseQualityToUseInAssembly, 1, -1)` (one
    /// pruning sample; the legacy dangling-head merge). HaplotypeCaller passes 10. Panics if
    /// `kmer_size == 0` (GATK's `IllegalArgumentException`).
    pub fn new(kmer_size: usize, min_base_quality: u8) -> Self {
        Self::with_options(kmer_size, min_base_quality, 1, -1)
    }

    /// `new ReadThreadingGraph(kmerSize, false, minBaseQualityToUseInAssembly,
    /// numPruningSamples, numDanglingMatchingPrefixBases)`.
    pub fn with_options(
        kmer_size: usize,
        min_base_quality: u8,
        num_pruning_samples: usize,
        num_dangling_matching_prefix_bases: i32,
    ) -> Self {
        assert!(kmer_size > 0, "bad minkKmerSize {kmer_size}");
        ReadThreadingGraph {
            graph: BaseGraph::new(kmer_size),
            pending: Vec::new(),
            kmer_to_vertex: HashMap::new(),
            non_unique_kmers: HashSet::new(),
            ref_source: None,
            already_built: false,
            min_base_quality,
            num_pruning_samples,
            min_matching_bases_to_dangling_end_recovery: num_dangling_matching_prefix_bases,
            max_mismatches_in_dangling_head: -1,
            increase_counts_through_branches: false,
            start_threading_only_at_existing_vertex: false,
        }
    }

    /// The underlying graph (also reachable through `Deref`).
    pub fn graph(&self) -> &BaseGraph<MultiDeBruijnVertex, MultiSampleEdge> {
        &self.graph
    }

    /// `setThreadingStartOnlyAtExistingVertex` (the assembler passes `!recoverDanglingBranches`,
    /// false).
    pub fn set_threading_start_only_at_existing_vertex(&mut self, value: bool) {
        self.start_threading_only_at_existing_vertex = value;
    }

    /// `setMinMatchingBasesToDanglingEndRecovery` (tests; -1 selects the legacy merges).
    pub fn set_min_matching_bases_to_dangling_end_recovery(&mut self, value: i32) {
        self.min_matching_bases_to_dangling_end_recovery = value;
    }

    /// `setMaxMismatchesInDanglingHead` (tests; GATK never sets it otherwise).
    pub fn set_max_mismatches_in_dangling_head(&mut self, value: i32) {
        self.max_mismatches_in_dangling_head = value;
    }

    /// `setIncreaseCountsThroughBranches` (tests).
    pub fn set_increase_counts_through_branches(&mut self, value: bool) {
        self.increase_counts_through_branches = value;
    }

    /// The `MyEdgeFactory.createEdge(isRef, multiplicity)` edge.
    pub(super) fn new_edge(&self, is_ref: bool, multiplicity: i32) -> MultiSampleEdge {
        MultiSampleEdge::new(is_ref, multiplicity, self.num_pruning_samples)
    }

    // ---------------------------------------------------------------------------------------
    // Adding sequences.
    // ---------------------------------------------------------------------------------------

    /// `addSequence("ref", refHaplotype.getBases(), 1, true)`: the reference, in the anonymous
    /// sample.
    pub fn add_sequence_ref(&mut self, bases: &[u8]) -> Result<(), HcError> {
        self.add_sequence(bases, true)
    }

    /// `addSequence(sequence, isRef)`: all of `bases`, weight 1, in the anonymous sample.
    pub fn add_sequence(&mut self, bases: &[u8], is_ref: bool) -> Result<(), HcError> {
        self.add_sequence_for_sample(ANONYMOUS_SAMPLE, bases.into(), 0, bases.len(), 1, is_ref)
    }

    /// `addSequence(seqName, sampleName, sequence, start, stop, count, isRef)`. GATK's
    /// `IllegalStateException` (graph already built) and `IllegalArgumentException`s (bad range
    /// or count) become [`HcError::Graph`].
    fn add_sequence_for_sample(
        &mut self,
        sample: &str,
        sequence: Arc<[u8]>,
        start: usize,
        stop: usize,
        count: i32,
        is_ref: bool,
    ) -> Result<(), HcError> {
        if self.already_built {
            return Err(HcError::Graph(
                "Attempting to add sequence to a graph that has already been built".into(),
            ));
        }
        if stop < start {
            return Err(HcError::Graph(format!("Invalid stop {stop}")));
        }
        if count <= 0 {
            return Err(HcError::Graph(format!("Invalid count {count}")));
        }
        let seq = SequenceForKmers {
            sequence,
            start,
            stop,
            count,
            is_ref,
        };
        match self.pending.iter_mut().find(|(s, _)| s == sample) {
            Some((_, list)) => list.push(seq),
            None => self.pending.push((sample.to_string(), vec![seq])),
        }
        Ok(())
    }

    /// `addRead(read, header)` with the read's sample: every maximal run of usable bases (not
    /// `N`, quality at least the minimum) at least one kmer long is queued, weight 1. A read
    /// with fewer qualities than bases fails as GATK's array index does.
    pub fn add_read(&mut self, read: &HcRead, sample: &str) -> Result<(), HcError> {
        let sequence: Arc<[u8]> = read.bases.as_slice().into();
        let qualities = &read.quals;
        let kmer_size = self.kmer_size();
        let mut last_good: Option<usize> = None;
        for end in 0..=sequence.len() {
            let usable = if end == sequence.len() {
                false
            } else {
                let qual = *qualities.get(end).ok_or_else(|| {
                    HcError::Graph(format!(
                        "Index {end} out of bounds for length {}",
                        qualities.len()
                    ))
                })?;
                self.base_is_usable_for_assembly(sequence[end], qual)
            };
            if !usable {
                if let Some(start) = last_good {
                    if end - start >= kmer_size {
                        self.add_sequence_for_sample(
                            sample,
                            sequence.clone(),
                            start,
                            end,
                            1,
                            false,
                        )?;
                    }
                }
                last_good = None;
            } else if last_good.is_none() {
                last_good = Some(end);
            }
        }
        Ok(())
    }

    /// `baseIsUsableForAssembly`: not `N` and quality at least the minimum (Java signed bytes).
    fn base_is_usable_for_assembly(&self, base: u8, qual: u8) -> bool {
        base != b'N' && (qual as i8) >= (self.min_base_quality as i8)
    }

    // ---------------------------------------------------------------------------------------
    // Building.
    // ---------------------------------------------------------------------------------------

    /// `buildGraphIfNecessary`: find the non-unique kmers of the queued sequences, thread each
    /// sample's sequences in order and then flush every edge's per-sample count, and drop the
    /// queue. A second reference sequence is GATK's `IllegalStateException`, as
    /// [`HcError::Graph`].
    pub fn build_graph_if_necessary(&mut self) -> Result<(), HcError> {
        if self.already_built {
            return Ok(());
        }
        let kmer_size = self.kmer_size();
        let mut non_unique = HashSet::new();
        for (_, seqs) in &self.pending {
            for s in seqs {
                non_unique.extend(non_unique_kmers_of(&s.sequence[..], s.stop, kmer_size));
            }
        }
        self.non_unique_kmers = non_unique;

        let pending = std::mem::take(&mut self.pending);
        for (_, seqs) in &pending {
            for s in seqs {
                self.thread_sequence(s)?;
            }
            let edges: Vec<EdgeId> = self.graph.edges().collect();
            for e in edges {
                self.graph.edge_mut(e).flush_single_sample_multiplicity();
            }
        }
        self.already_built = true;
        Ok(())
    }

    /// Has `build_graph_if_necessary` run?
    pub fn is_built(&self) -> bool {
        self.already_built
    }

    /// `ReadThreadingGraph.determineNonUniqueKmers` over the whole of `sequence`: each kmer seen
    /// again, once per repeat, in order. `ReadThreadingAssembler.createGraph` skips a kmer size
    /// for which the reference has any.
    pub fn determine_non_unique_kmers(sequence: &[u8], kmer_size: usize) -> Vec<Kmer> {
        non_unique_kmers_of(sequence, sequence.len(), kmer_size)
    }

    /// `findStart`: 0 for the reference, else the first kmer in `[start, stop - kmerSize)`
    /// (the last full kmer is never a start) that may start a thread.
    fn find_start(&self, s: &SequenceForKmers) -> Option<usize> {
        if s.is_ref {
            return Some(0);
        }
        let k = self.kmer_size();
        (s.start..s.stop.saturating_sub(k))
            .find(|&i| self.is_threading_start(&s.sequence[i..i + k]))
    }

    /// `ReadThreadingGraph.isThreadingStart`.
    fn is_threading_start(&self, kmer: &[u8]) -> bool {
        if self.start_threading_only_at_existing_vertex {
            self.kmer_to_vertex.contains_key(kmer)
        } else {
            !self.non_unique_kmers.contains(kmer)
        }
    }

    /// `threadSequence`.
    fn thread_sequence(&mut self, s: &SequenceForKmers) -> Result<(), HcError> {
        let Some(start_pos) = self.find_start(s) else {
            return Ok(());
        };
        let k = self.kmer_size();
        let seq = &s.sequence[..];
        if start_pos + k > seq.len() {
            return Err(HcError::Graph(format!(
                "start + length {} must be <= bases.length {} but got {start_pos} with length {k}",
                start_pos + k,
                seq.len()
            )));
        }
        let starting = self.get_or_create_kmer_vertex(&seq[start_pos..start_pos + k]);
        let original = self.graph.vertex(starting).sequence().to_vec();
        self.increase_counts_in_matched_kmers(s.count, starting, &original, k as i32 - 2);

        if s.is_ref {
            if let Some(prev) = &self.ref_source {
                return Err(HcError::Graph(format!(
                    "Found two refSources! prev: {prev:?}, new: {}",
                    self.graph.vertex(starting).sequence_string()
                )));
            }
            self.ref_source = Some(Kmer::from_range(seq, s.start, k));
        }

        let mut vertex = starting;
        for i in start_pos + 1..=s.stop.saturating_sub(k) {
            vertex = self.extend_chain_by_one(vertex, seq, i, s.count, s.is_ref)?;
        }
        Ok(())
    }

    /// `increaseCountsInMatchedKmers`: walk back from `vertex` along incoming edges whose source
    /// ends with the base `offset` of `original` (only through vertices with one incoming edge,
    /// unless counting through branches), adding `count` to each edge.
    fn increase_counts_in_matched_kmers(
        &mut self,
        count: i32,
        vertex: VertexId,
        original: &[u8],
        offset: i32,
    ) {
        if offset == -1 {
            return;
        }
        let incoming = self.graph.incoming(vertex).to_vec();
        for e in incoming {
            let prev = self.graph.edge_source(e);
            let suffix = self.graph.vertex(prev).suffix();
            if suffix == original[offset as usize]
                && (self.increase_counts_through_branches || self.graph.in_degree(vertex) == 1)
            {
                self.graph.edge_mut(e).inc_multiplicity(count);
                self.increase_counts_in_matched_kmers(count, prev, original, offset - 1);
            }
        }
    }

    /// `getOrCreateKmerVertex`.
    fn get_or_create_kmer_vertex(&mut self, kmer: &[u8]) -> VertexId {
        match self.get_kmer_vertex(kmer, true) {
            Some(v) => v,
            None => self.create_vertex(kmer),
        }
    }

    /// `getKmerVertex(kmer, allowRefSource)`: the kmer's unique vertex (never the reference
    /// source's kmer unless allowed).
    fn get_kmer_vertex(&self, kmer: &[u8], allow_ref_source: bool) -> Option<VertexId> {
        if !allow_ref_source && self.ref_source.as_ref().is_some_and(|r| r.bases() == kmer) {
            return None;
        }
        self.kmer_to_vertex.get(kmer).copied()
    }

    /// `createVertex` and `ReadThreadingGraph.trackKmer`: a new vertex, entered in the kmer map
    /// if its kmer is unique and not there yet.
    fn create_vertex(&mut self, kmer: &[u8]) -> VertexId {
        let v = self
            .graph
            .add_vertex(MultiDeBruijnVertex::new(kmer.to_vec()));
        if !self.non_unique_kmers.contains(kmer) && !self.kmer_to_vertex.contains_key(kmer) {
            self.kmer_to_vertex.insert(Kmer::new(kmer), v);
        }
        v
    }

    /// `extendChainByOne`: follow `prev`'s first outgoing edge whose target ends with the next
    /// base (adding `count`), else merge into the kmer's unique vertex or create one, joined by
    /// a new edge. Merging the reference into an existing unique vertex is GATK's
    /// `IllegalStateException`.
    fn extend_chain_by_one(
        &mut self,
        prev: VertexId,
        sequence: &[u8],
        kmer_start: usize,
        count: i32,
        is_ref: bool,
    ) -> Result<VertexId, HcError> {
        let k = self.kmer_size();
        let next_base = sequence[kmer_start + k - 1];
        let matched = self
            .graph
            .outgoing(prev)
            .iter()
            .copied()
            .find(|&e| self.graph.vertex(self.graph.edge_target(e)).suffix() == next_base);
        if let Some(e) = matched {
            self.graph.edge_mut(e).inc_multiplicity(count);
            return Ok(self.graph.edge_target(e));
        }

        let kmer = &sequence[kmer_start..kmer_start + k];
        let merge = self.get_kmer_vertex(kmer, false);
        if is_ref {
            if let Some(m) = merge {
                return Err(HcError::Graph(format!(
                    "Found a unique vertex to merge into the reference graph {} -> {}",
                    self.graph.vertex(prev).sequence_string(),
                    self.graph.vertex(m).sequence_string()
                )));
            }
        }
        let next = match merge {
            Some(m) => m,
            None => self.create_vertex(kmer),
        };
        let edge = self.new_edge(is_ref, count);
        self.graph.add_edge(prev, next, edge);
        Ok(next)
    }

    // ---------------------------------------------------------------------------------------
    // Queries.
    // ---------------------------------------------------------------------------------------

    /// `ReadThreadingGraph.isLowQualityGraph`: more than one non-unique kmer per four kmers in
    /// the kmer map. Meaningful once built (GATK's set is null before).
    pub fn is_low_quality_graph(&self) -> bool {
        self.non_unique_kmers.len() * 4 > self.kmer_to_vertex.len()
    }

    /// `getNonUniqueKmers`.
    pub fn non_unique_kmers(&self) -> &HashSet<Kmer> {
        &self.non_unique_kmers
    }

    /// `kmerToVertexMap.size()`.
    pub fn kmer_map_len(&self) -> usize {
        self.kmer_to_vertex.len()
    }

    /// `findKmer`: the vertex the kmer map holds for `kmer`.
    pub fn find_kmer(&self, kmer: &[u8]) -> Option<VertexId> {
        self.kmer_to_vertex.get(kmer).copied()
    }

    /// `ReadThreadingGraph.toSequenceGraph`: builds the graph if necessary, then
    /// [`BaseGraph::to_sequence_graph`] (vertex order kept; a source's vertex holds its whole
    /// kmer, every other vertex its last base).
    pub fn to_sequence_graph(&mut self) -> Result<SeqGraph, HcError> {
        self.build_graph_if_necessary()?;
        Ok(self.graph.to_sequence_graph())
    }

    // ---------------------------------------------------------------------------------------
    // Mutations (the removeVertex override reaches every vertex removal).
    // ---------------------------------------------------------------------------------------

    /// `AbstractReadThreadingGraph.removeVertex`: removes the vertex (and its edges) and, if it
    /// was there, its kmer from the kmer map.
    pub fn remove_vertex(&mut self, v: VertexId) -> bool {
        match self.graph.remove_vertex(v) {
            Some(data) => {
                self.kmer_to_vertex.remove(data.sequence());
                true
            }
            None => false,
        }
    }

    /// `removeAllVertices`: [`remove_vertex`](Self::remove_vertex) on each; true if any was
    /// removed.
    pub fn remove_all_vertices(&mut self, vs: impl IntoIterator<Item = VertexId>) -> bool {
        let mut changed = false;
        for v in vs {
            changed |= self.remove_vertex(v);
        }
        changed
    }

    /// `removeEdge(e)` (not overridden): true if it was there.
    pub fn remove_edge(&mut self, e: EdgeId) -> bool {
        self.graph.remove_edge(e).is_some()
    }

    /// `removeAllEdges` (not overridden): true if any was removed.
    pub fn remove_all_edges(&mut self, es: impl IntoIterator<Item = EdgeId>) -> bool {
        self.graph.remove_all_edges(es)
    }

    /// `AbstractReadThreadingGraph.removeSingletonOrphanVertices`: removes every vertex with no
    /// edges (no reference-source exemption, unlike `BaseGraph`'s).
    pub fn remove_singleton_orphan_vertices(&mut self) {
        let to_remove: Vec<VertexId> = self
            .graph
            .vertices()
            .filter(|&v| self.graph.in_degree(v) == 0 && self.graph.out_degree(v) == 0)
            .collect();
        self.remove_all_vertices(to_remove);
    }

    /// Runs an inherited `BaseGraph` operation, then drops the kmer of every vertex it removed
    /// (GATK dispatches each of its `removeVertex` calls to the override; the map's final
    /// content does not depend on their order).
    fn with_removal_hook<R>(
        &mut self,
        op: impl FnOnce(&mut BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>) -> R,
    ) -> R {
        let before: Vec<(VertexId, Vec<u8>)> = self
            .graph
            .vertices()
            .map(|v| (v, self.graph.vertex(v).sequence().to_vec()))
            .collect();
        let result = op(&mut self.graph);
        for (v, kmer) in before {
            if !self.graph.contains_vertex(v) {
                self.kmer_to_vertex.remove(kmer.as_slice());
            }
        }
        result
    }

    /// `BaseGraph.removePathsNotConnectedToRef` on this graph.
    pub fn remove_paths_not_connected_to_ref(&mut self) -> Result<(), HcError> {
        self.with_removal_hook(|g| g.remove_paths_not_connected_to_ref())
    }

    /// `BaseGraph.removeVerticesNotConnectedToRefRegardlessOfEdgeDirection` on this graph.
    pub fn remove_vertices_not_connected_to_ref_regardless_of_edge_direction(&mut self) {
        self.with_removal_hook(|g| {
            g.remove_vertices_not_connected_to_ref_regardless_of_edge_direction()
        })
    }

    /// `BaseGraph.cleanNonRefPaths` on this graph, whose final `removeSingletonOrphanVertices`
    /// is the override. `BaseGraph`'s version only spares an orphan that is the graph's single
    /// vertex (the only orphan `isRefSource` accepts), so following it with the override gives
    /// the overriding result.
    pub fn clean_non_ref_paths(&mut self) {
        self.with_removal_hook(|g| g.clean_non_ref_paths());
        self.remove_singleton_orphan_vertices();
    }

    /// `addEdge(source, target, edge)` (the dangling-end merges): `None` if the edge exists.
    pub(super) fn add_edge(
        &mut self,
        source: VertexId,
        target: VertexId,
        edge: MultiSampleEdge,
    ) -> Option<EdgeId> {
        self.graph.add_edge(source, target, edge)
    }
}

/// `determineNonUniqueKmers(seqForKmers, kmerSize)`: kmers starting at 0 (not the sequence's
/// start: a read run's check also sees the bases before it) through `stop - kmerSize`, each
/// repeat listed.
fn non_unique_kmers_of(sequence: &[u8], stop: usize, kmer_size: usize) -> Vec<Kmer> {
    let mut all: HashSet<&[u8]> = HashSet::new();
    let mut non_unique = Vec::new();
    if stop < kmer_size {
        return non_unique;
    }
    for i in 0..=stop - kmer_size {
        let kmer = &sequence[i..i + kmer_size];
        if !all.insert(kmer) {
            non_unique.push(Kmer::new(kmer));
        }
    }
    non_unique
}
