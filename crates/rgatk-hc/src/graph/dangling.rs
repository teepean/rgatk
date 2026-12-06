// Ported from GATK 4.6.2.0 AbstractReadThreadingGraph.java (dangling-end recovery) and AlignmentUtils.java (removeTrailingDeletions) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Dangling-end recovery on the [`ReadThreadingGraph`]: a non-reference chain that ends (tail)
//! or starts (head) without rejoining the reference is aligned against the reference path with
//! Smith-Waterman (`STANDARD_NGS`, leading-indel overhang) and, if the alignment is simple
//! enough, joined to it by a new edge of multiplicity 1.
//!
//! The walk to the reference (`findPath`) skips edges whose pruning multiplicity is below the
//! prune factor: the path collected so far is dropped and the walk goes on, so only the part of
//! the chain nearest the reference survives. With `numDanglingMatchingPrefixBases = -1` (normal
//! mode) tails need one matching suffix base and heads use the legacy prefix merge
//! (`bestPrefixMatchLegacy`); the newer merges are ported for GATK's unit tests.
//!
//! GATK's `IllegalStateException`s / `IllegalArgumentException`s and Java index failures on
//! these paths become [`HcError::Graph`]. Where GATK would walk a reference path round a cycle
//! until it runs out of memory, the walk stops with an error. The loop warning GATK prints to
//! stderr is not printed.

use std::collections::HashSet;

use super::base_graph::{GraphEdge, GraphVertex};
use super::digraph::{EdgeId, VertexId};
use super::read_threading::ReadThreadingGraph;
use super::vertex::MultiDeBruijnVertex;
use crate::cigar::{consumes_read, consumes_reference, read_length, reference_length, Cigar};
use crate::error::HcError;
use crate::reads::CigarOp;
use crate::sw::{self, SwOverhang, STANDARD_NGS};

/// `MAX_CIGAR_COMPLEXITY`.
const MAX_CIGAR_COMPLEXITY: usize = 3;

/// `DanglingChainMergeHelper`: a dangling path, the reference path it was aligned to (both
/// starting at their common vertex), their bases as aligned, and the CIGAR (trailing deletion
/// removed).
#[derive(Clone, Debug)]
pub struct DanglingChainMergeHelper {
    pub dangling_path: Vec<VertexId>,
    pub reference_path: Vec<VertexId>,
    pub dangling_path_string: Vec<u8>,
    pub reference_path_string: Vec<u8>,
    pub cigar: Cigar,
}

/// `cigarIsOkayToMerge`: one to three elements, starting / ending with `M` where required.
pub fn cigar_is_okay_to_merge(
    cigar: &[(CigarOp, u32)],
    require_first_element_m: bool,
    require_last_element_m: bool,
) -> bool {
    let n = cigar.len();
    if n == 0 || n > MAX_CIGAR_COMPLEXITY {
        return false;
    }
    if require_first_element_m && cigar[0].0 != CigarOp::Match {
        return false;
    }
    if require_last_element_m && cigar[n - 1].0 != CigarOp::Match {
        return false;
    }
    true
}

/// `longestSuffixMatch(seq, kmer, seqStart)`: how many of `kmer`'s last bases match `seq`
/// ending at `seq_start`.
pub fn longest_suffix_match(seq: &[u8], kmer: &[u8], seq_start: i32) -> i32 {
    for len in 1..=kmer.len() as i32 {
        let seq_i = seq_start - len + 1;
        let kmer_i = kmer.len() as i32 - len;
        if seq_i < 0 || seq[seq_i as usize] != kmer[kmer_i as usize] {
            return len - 1;
        }
    }
    kmer.len() as i32
}

/// `AlignmentUtils.removeTrailingDeletions`.
fn remove_trailing_deletions(mut cigar: Cigar) -> Cigar {
    if cigar.last().is_some_and(|&(op, _)| op == CigarOp::Deletion) {
        cigar.pop();
    }
    cigar
}

/// Java `List.get(index)`.
fn at(path: &[VertexId], index: i64) -> Result<VertexId, HcError> {
    if index < 0 || index >= path.len() as i64 {
        return Err(HcError::Graph(format!(
            "Index {index} out of bounds for length {}",
            path.len()
        )));
    }
    Ok(path[index as usize])
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Direction {
    Downwards,
    Upwards,
}

impl ReadThreadingGraph {
    /// `recoverDanglingTails(pruneFactor, minDanglingBranchLength, false, ...)` (normal mode:
    /// `recoverAllDanglingBranches` false): every vertex without outgoing edges that is not the
    /// reference sink, in vertex order.
    pub fn recover_dangling_tails(
        &mut self,
        prune_factor: u32,
        min_dangling_branch_length: usize,
    ) -> Result<(), HcError> {
        self.recover_dangling_tails_with(prune_factor, min_dangling_branch_length, false)
    }

    /// `recoverDanglingTails` with `recoverAll`.
    pub fn recover_dangling_tails_with(
        &mut self,
        prune_factor: u32,
        min_dangling_branch_length: usize,
        recover_all: bool,
    ) -> Result<(), HcError> {
        if !self.is_built() {
            return Err(HcError::Graph(
                "recoverDanglingTails requires the graph be already built".into(),
            ));
        }
        // tail merges only add edges, so the vertex set GATK iterates does not change
        let vertices: Vec<VertexId> = self.vertices().collect();
        for v in vertices {
            if self.out_degree(v) == 0 && !self.is_ref_sink(v) {
                self.recover_dangling_tail(
                    v,
                    prune_factor,
                    min_dangling_branch_length,
                    recover_all,
                )?;
            }
        }
        Ok(())
    }

    /// `recoverDanglingHeads(pruneFactor, minDanglingBranchLength, false, ...)`: every vertex
    /// without incoming edges that is not the reference source (listed first, in vertex order).
    pub fn recover_dangling_heads(
        &mut self,
        prune_factor: u32,
        min_dangling_branch_length: usize,
    ) -> Result<(), HcError> {
        self.recover_dangling_heads_with(prune_factor, min_dangling_branch_length, false)
    }

    /// `recoverDanglingHeads` with `recoverAll`.
    pub fn recover_dangling_heads_with(
        &mut self,
        prune_factor: u32,
        min_dangling_branch_length: usize,
        recover_all: bool,
    ) -> Result<(), HcError> {
        if !self.is_built() {
            return Err(HcError::Graph(
                "recoverDanglingHeads requires the graph be already built".into(),
            ));
        }
        let heads: Vec<VertexId> = self
            .vertices()
            .filter(|&v| self.in_degree(v) == 0 && !self.is_ref_source(v))
            .collect();
        for v in heads {
            self.recover_dangling_head(v, prune_factor, min_dangling_branch_length, recover_all)?;
        }
        Ok(())
    }

    /// `recoverDanglingTail`: 1 if merged.
    fn recover_dangling_tail(
        &mut self,
        vertex: VertexId,
        prune_factor: u32,
        min_dangling_branch_length: usize,
        recover_all: bool,
    ) -> Result<i32, HcError> {
        if self.out_degree(vertex) != 0 {
            return Err(HcError::Graph(format!(
                "Attempting to recover a dangling tail for {} but it has out-degree > 0",
                self.vertex(vertex).sequence_string()
            )));
        }
        match self.generate_cigar_against_downwards_reference_path(
            vertex,
            prune_factor,
            min_dangling_branch_length,
            recover_all,
        )? {
            Some(h) if cigar_is_okay_to_merge(&h.cigar, false, true) => {
                self.merge_dangling_tail(&h)
            }
            _ => Ok(0),
        }
    }

    /// `recoverDanglingHead`: 1 if merged.
    fn recover_dangling_head(
        &mut self,
        vertex: VertexId,
        prune_factor: u32,
        min_dangling_branch_length: usize,
        recover_all: bool,
    ) -> Result<i32, HcError> {
        if self.in_degree(vertex) != 0 {
            return Err(HcError::Graph(format!(
                "Attempting to recover a dangling head for {} but it has in-degree > 0",
                self.vertex(vertex).sequence_string()
            )));
        }
        match self.generate_cigar_against_upwards_reference_path(
            vertex,
            prune_factor,
            min_dangling_branch_length,
            recover_all,
        )? {
            Some(mut h) if cigar_is_okay_to_merge(&h.cigar, true, false) => {
                if self.min_matching_bases_to_dangling_end_recovery >= 0 {
                    self.merge_dangling_head(&mut h)
                } else {
                    self.merge_dangling_head_legacy(&mut h)
                }
            }
            _ => Ok(0),
        }
    }

    /// `mergeDanglingTail`: joins the dangling path to the reference after their longest common
    /// suffix (at least `numDanglingMatchingPrefixBases`, or one base in legacy mode). 1 if an
    /// edge was added (or already there), 0 if not.
    pub fn merge_dangling_tail(&mut self, h: &DanglingChainMergeHelper) -> Result<i32, HcError> {
        let elements = &h.cigar;
        let Some(&(last_op, last_len)) = elements.last() else {
            return Err(HcError::Graph("Index -1 out of bounds for length 0".into()));
        };
        if last_op != CigarOp::Match {
            return Err(HcError::Graph("The last Cigar element must be an M".into()));
        }
        let last_ref_index = reference_length(elements) - 1;
        let matching_suffix = longest_suffix_match(
            &h.reference_path_string,
            &h.dangling_path_string,
            last_ref_index,
        )
        .min(last_len as i32);
        let min_matching = self.min_matching_bases_to_dangling_end_recovery;
        if if min_matching >= 0 {
            matching_suffix < min_matching
        } else {
            matching_suffix == 0
        } {
            return Ok(0);
        }
        let alt_index_to_merge = (read_length(elements) - matching_suffix - 1).max(0);

        // a left-aligned leading deletion that takes in the common ancestor, the rest matching
        // the reference suffix: merge one reference vertex further down
        let first_is_deletion = elements[0].0 == CigarOp::Deletion;
        let must_handle_leading_deletion =
            first_is_deletion && elements[0].1 as i32 + matching_suffix == last_ref_index + 1;
        let ref_index_to_merge =
            last_ref_index - matching_suffix + 1 + must_handle_leading_deletion as i32;

        // the whole tail an insertion: merging back to the ancestor would make a cycle
        if ref_index_to_merge == 0 {
            return Ok(0);
        }
        let from = at(&h.dangling_path, alt_index_to_merge as i64)?;
        let to = at(&h.reference_path, ref_index_to_merge as i64)?;
        let edge = self.new_edge(false, 1);
        self.add_edge(from, to, edge);
        Ok(1)
    }

    /// `mergeDanglingHeadLegacy`: joins the reference to the dangling path at the last
    /// mismatch of their (reversed) prefixes, extending the dangling path with reference bases
    /// if it is too short. 1 if merged.
    pub fn merge_dangling_head_legacy(
        &mut self,
        h: &mut DanglingChainMergeHelper,
    ) -> Result<i32, HcError> {
        let elements = h.cigar.clone();
        let Some(&(first_op, first_len)) = elements.first() else {
            return Err(HcError::Graph("Index 0 out of bounds for length 0".into()));
        };
        if first_op != CigarOp::Match {
            return Err(HcError::Graph(
                "The first Cigar element must be an M".into(),
            ));
        }
        let indexes_to_merge = self.best_prefix_match_legacy(
            &h.reference_path_string,
            &h.dangling_path_string,
            first_len as i64,
        );
        if indexes_to_merge <= 0 {
            return Ok(0);
        }
        // we can't push back the reference path
        if indexes_to_merge >= h.reference_path.len() as i64 - 1 {
            return Ok(0);
        }
        // but we can manipulate the dangling path if we need to
        if indexes_to_merge >= h.dangling_path.len() as i64
            && !self.extend_dangling_path_against_reference(
                h,
                indexes_to_merge - h.dangling_path.len() as i64 + 2,
                &elements,
            )?
        {
            return Ok(0);
        }
        let from = at(&h.reference_path, indexes_to_merge + 1)?;
        let to = at(&h.dangling_path, indexes_to_merge)?;
        let edge = self.new_edge(false, 1);
        self.add_edge(from, to, edge);
        Ok(1)
    }

    /// `mergeDanglingHead` (`numDanglingMatchingPrefixBases >= 0`): as the legacy merge but at
    /// the end of the matching run the CIGAR's trailing `M` elements give
    /// (`bestPrefixMatch`), so indels are handled. 1 if merged.
    pub fn merge_dangling_head(
        &mut self,
        h: &mut DanglingChainMergeHelper,
    ) -> Result<i32, HcError> {
        let elements = h.cigar.clone();
        let Some(&(first_op, _)) = elements.first() else {
            return Err(HcError::Graph("Index 0 out of bounds for length 0".into()));
        };
        if first_op != CigarOp::Match {
            return Err(HcError::Graph(
                "The first Cigar element must be an M".into(),
            ));
        }
        let (ref_idx, read_idx) =
            self.best_prefix_match(&elements, &h.reference_path_string, &h.dangling_path_string);
        if ref_idx <= 0 || read_idx <= 0 {
            return Ok(0);
        }
        if ref_idx >= h.reference_path.len() as i64 - 1 {
            return Ok(0);
        }
        if read_idx >= h.dangling_path.len() as i64
            && !self.extend_dangling_path_against_reference(
                h,
                read_idx - h.dangling_path.len() as i64 + 2,
                &elements,
            )?
        {
            return Ok(0);
        }
        let from = at(&h.reference_path, ref_idx + 1)?;
        let to = at(&h.dangling_path, read_idx)?;
        let edge = self.new_edge(false, 1);
        self.add_edge(from, to, edge);
        Ok(1)
    }

    /// `generateCigarAgainstDownwardsReferencePath`: the dangling tail ending at `vertex` (from
    /// its lowest common ancestor with the rest of the graph), the reference path down from that
    /// ancestor (not following the tail's first edge), and their alignment; `None` if there is
    /// no such tail, it hangs off the reference source, or it is shorter than
    /// `max(1, min_dangling_branch_length)` vertices past the ancestor.
    pub fn generate_cigar_against_downwards_reference_path(
        &self,
        vertex: VertexId,
        prune_factor: u32,
        min_dangling_branch_length: usize,
        recover_all: bool,
    ) -> Result<Option<DanglingChainMergeHelper>, HcError> {
        let min_tail_path_length = min_dangling_branch_length.max(1);
        let Some(alt_path) =
            self.find_path_upwards_to_lowest_common_ancestor(vertex, prune_factor, !recover_all)
        else {
            return Ok(None);
        };
        if self.is_ref_source(alt_path[0]) || alt_path.len() < min_tail_path_length + 1 {
            return Ok(None);
        }
        let blacklisted = self.heaviest_incoming_edge(alt_path[1]);
        let ref_path = self.reference_path(alt_path[0], Direction::Downwards, blacklisted)?;
        let ref_bases = self.bases_for_path(&ref_path, false);
        let alt_bases = self.bases_for_path(&alt_path, false);
        let alignment = sw::align(
            &ref_bases,
            &alt_bases,
            &STANDARD_NGS,
            SwOverhang::LeadingIndel,
        )?;
        Ok(Some(DanglingChainMergeHelper {
            dangling_path: alt_path,
            reference_path: ref_path,
            dangling_path_string: alt_bases,
            reference_path_string: ref_bases,
            cigar: remove_trailing_deletions(alignment.cigar),
        }))
    }

    /// `generateCigarAgainstUpwardsReferencePath`: the dangling head starting at `vertex` (from
    /// the reference vertex it reaches), the reference path up from there, and the alignment of
    /// their bases read backwards (sources spelt in full, reversed); `None` if there is no such
    /// head, it reaches the reference sink, or it is shorter than `min_dangling_branch_length`
    /// vertices past the reference vertex.
    pub fn generate_cigar_against_upwards_reference_path(
        &self,
        vertex: VertexId,
        prune_factor: u32,
        min_dangling_branch_length: usize,
        recover_all: bool,
    ) -> Result<Option<DanglingChainMergeHelper>, HcError> {
        let Some(alt_path) = self.find_path_downwards_to_highest_common_descendant_of_reference(
            vertex,
            prune_factor,
            !recover_all,
        ) else {
            return Ok(None);
        };
        if self.is_ref_sink(alt_path[0]) || alt_path.len() < min_dangling_branch_length + 1 {
            return Ok(None);
        }
        let ref_path = self.reference_path(alt_path[0], Direction::Upwards, None)?;
        let ref_bases = self.bases_for_path(&ref_path, true);
        let alt_bases = self.bases_for_path(&alt_path, true);
        let alignment = sw::align(
            &ref_bases,
            &alt_bases,
            &STANDARD_NGS,
            SwOverhang::LeadingIndel,
        )?;
        Ok(Some(DanglingChainMergeHelper {
            dangling_path: alt_path,
            reference_path: ref_path,
            dangling_path_string: alt_bases,
            reference_path_string: ref_bases,
            cigar: remove_trailing_deletions(alignment.cigar),
        }))
    }

    /// `findPathUpwardsToLowestCommonAncestor`.
    fn find_path_upwards_to_lowest_common_ancestor(
        &self,
        vertex: VertexId,
        prune_factor: u32,
        give_up_at_branch: bool,
    ) -> Option<Vec<VertexId>> {
        let source = |g: &Self, e: EdgeId| g.edge_source(e);
        if give_up_at_branch {
            self.find_path(
                vertex,
                prune_factor,
                |g, v| g.in_degree(v) != 1 || g.out_degree(v) >= 2,
                |g, v| g.out_degree(v) > 1,
                |g, v| g.incoming_edge_of(v),
                source,
            )
        } else {
            self.find_path(
                vertex,
                prune_factor,
                |g, v| g.has_incident_ref_edge(v) || g.in_degree(v) == 0,
                |g, v| g.out_degree(v) > 1 && g.has_incident_ref_edge(v),
                |g, v| g.heaviest_incoming_edge(v),
                source,
            )
        }
    }

    /// `findPathDownwardsToHighestCommonDescendantOfReference` (the path from the reference
    /// vertex back to `vertex`).
    fn find_path_downwards_to_highest_common_descendant_of_reference(
        &self,
        vertex: VertexId,
        prune_factor: u32,
        give_up_at_branch: bool,
    ) -> Option<Vec<VertexId>> {
        let target = |g: &Self, e: EdgeId| g.edge_target(e);
        if give_up_at_branch {
            self.find_path(
                vertex,
                prune_factor,
                |g, v| g.is_reference_node(v) || g.out_degree(v) != 1,
                |g, v| g.is_reference_node(v),
                |g, v| g.outgoing_edge_of(v),
                target,
            )
        } else {
            self.find_path(
                vertex,
                prune_factor,
                |g, v| g.is_reference_node(v) || g.out_degree(v) == 0,
                |g, v| g.is_reference_node(v),
                |g, v| g.heaviest_outgoing_edge(v),
                target,
            )
        }
    }

    /// `hasIncidentRefEdge`: an incoming reference edge (GATK checks only incoming ones).
    fn has_incident_ref_edge(&self, v: VertexId) -> bool {
        self.incoming(v).iter().any(|&e| self.edge(e).is_ref())
    }

    /// `findPath`: walks from `vertex` until `done`, collecting the vertices (the last one
    /// first). An edge whose pruning multiplicity is below `prune_factor` discards the vertices
    /// collected so far (they count as visited) and is not added itself; returning to a
    /// collected or visited vertex abandons the walk. The path, if `return_path` accepts its last
    /// vertex.
    fn find_path(
        &self,
        vertex: VertexId,
        prune_factor: u32,
        done: impl Fn(&Self, VertexId) -> bool,
        return_path: impl Fn(&Self, VertexId) -> bool,
        next_edge: impl Fn(&Self, VertexId) -> Option<EdgeId>,
        next_node: impl Fn(&Self, EdgeId) -> VertexId,
    ) -> Option<Vec<VertexId>> {
        // `reversed` holds GATK's LinkedList back to front (addFirst = push)
        let mut reversed: Vec<VertexId> = Vec::new();
        let mut in_path: HashSet<VertexId> = HashSet::new();
        let mut visited: HashSet<VertexId> = HashSet::new();
        let mut v = vertex;
        while !done(self, v) {
            // the predicates leave `v` with the edge they ask for
            let edge = next_edge(self, v).expect("findPath: the vertex has a next edge");
            if (self.edge(edge).pruning_multiplicity() as i64) < prune_factor as i64 {
                visited.extend(reversed.drain(..));
                in_path.clear();
            } else {
                reversed.push(v);
                in_path.insert(v);
            }
            v = next_node(self, edge);
            if in_path.contains(&v) || visited.contains(&v) {
                // GATK: "Dangling End recovery killed because of a loop (findPath)"
                return None;
            }
        }
        reversed.push(v);
        if return_path(self, v) {
            reversed.reverse();
            Some(reversed)
        } else {
            None
        }
    }

    /// `getReferencePath(start, direction, blacklistedEdge)`: from `start` along
    /// `getNextReferenceVertex(v, true, blacklisted)` (down) or `getPrevReferenceVertex` (up)
    /// until there is none. GATK would loop until out of memory on a cycle; this stops with an
    /// error once the path is longer than the graph.
    fn reference_path(
        &self,
        start: VertexId,
        direction: Direction,
        blacklisted_edge: Option<EdgeId>,
    ) -> Result<Vec<VertexId>, HcError> {
        let mut path = Vec::new();
        let mut v = Some(start);
        while let Some(x) = v {
            if path.len() > self.vertex_count() {
                return Err(HcError::Graph(
                    "getReferencePath: the reference path loops (GATK runs out of memory)".into(),
                ));
            }
            path.push(x);
            v = match direction {
                Direction::Downwards => self.next_reference_vertex_with(x, true, blacklisted_edge),
                Direction::Upwards => self.prev_reference_vertex(x),
            };
        }
        Ok(path)
    }

    /// `getBasesForPath(path, expandSource)`: each vertex's last base, or with `expand_source`
    /// a source's whole kmer reversed.
    pub fn bases_for_path(&self, path: &[VertexId], expand_source: bool) -> Vec<u8> {
        let mut out = Vec::with_capacity(path.len() + self.kmer_size());
        for &v in path {
            let vertex: &MultiDeBruijnVertex = self.vertex(v);
            if expand_source && self.is_source(v) {
                out.extend(vertex.sequence().iter().rev());
            } else {
                out.push(vertex.suffix());
            }
        }
        out
    }

    /// `bestPrefixMatchLegacy(path1, path2, maxIndex)`: over the first `max_index` positions,
    /// the last mismatching index, `-1` once the mismatches exceed `getMaxMismatchesLegacy`.
    fn best_prefix_match_legacy(&self, path1: &[u8], path2: &[u8], max_index: i64) -> i64 {
        let max_mismatches = self.max_mismatches_legacy(max_index);
        let mut mismatches = 0;
        let mut last_good_index = -1;
        for index in 0..max_index {
            if path1[index as usize] != path2[index as usize] {
                mismatches += 1;
                if mismatches > max_mismatches {
                    return -1;
                }
                last_good_index = index;
            }
        }
        last_good_index
    }

    /// `getMaxMismatchesLegacy(lengthOfDanglingBranch)`: the preset maximum, else one per kmer
    /// length of branch (at least 1).
    fn max_mismatches_legacy(&self, length_of_dangling_branch: i64) -> i64 {
        if self.max_mismatches_in_dangling_head > 0 {
            self.max_mismatches_in_dangling_head as i64
        } else {
            (length_of_dangling_branch / self.kmer_size() as i64).max(1)
        }
    }

    /// `bestPrefixMatch(cigarElements, path1, path2)`: walking back over the trailing
    /// read-and-reference elements, the offsets into `path1` and `path2` just before the first
    /// mismatch from the end; `(-1, -1)` if fewer than `numDanglingMatchingPrefixBases` matched.
    fn best_prefix_match(
        &self,
        elements: &[(CigarOp, u32)],
        path1: &[u8],
        path2: &[u8],
    ) -> (i64, i64) {
        let min_matching = self.min_matching_bases_to_dangling_end_recovery as i64;
        let mut ref_idx: i64 = elements
            .iter()
            .filter(|&&(op, _)| consumes_reference(op))
            .map(|&(_, n)| n as i64)
            .sum::<i64>()
            - 1;
        let mut read_idx = path2.len() as i64 - 1;
        'cigar: for &(op, len) in elements.iter().rev() {
            if !(consumes_read(op) && consumes_reference(op)) {
                break;
            }
            for _ in 0..len {
                if path1[ref_idx as usize] != path2[read_idx as usize] {
                    break 'cigar;
                }
                ref_idx -= 1;
                read_idx -= 1;
            }
        }
        let matches = path2.len() as i64 - 1 - read_idx;
        if matches < min_matching {
            (-1, -1)
        } else {
            (ref_idx, read_idx)
        }
    }

    /// `extendDanglingPathAgainstReference`: replaces the dangling path's source by a chain of
    /// `num_nodes_to_extend` new vertices that prepend the leading bases of the reference vertex
    /// the CIGAR puts opposite it (each new edge with the old source edge's multiplicity); false
    /// if that reference vertex is past the reference path.
    fn extend_dangling_path_against_reference(
        &mut self,
        h: &mut DanglingChainMergeHelper,
        num_nodes_to_extend: i64,
        elements: &[(CigarOp, u32)],
    ) -> Result<bool, HcError> {
        let index_of_last_dangling_node = h.dangling_path.len() as i64 - 1;
        let offset_for_ref_end_to_dangling_end: i64 = elements
            .iter()
            .map(|&(op, n)| {
                (if consumes_reference(op) { n as i64 } else { 0 })
                    - (if consumes_read(op) { n as i64 } else { 0 })
            })
            .sum();
        let index_of_ref_node_to_use =
            index_of_last_dangling_node + offset_for_ref_end_to_dangling_end + num_nodes_to_extend;
        if index_of_ref_node_to_use >= h.reference_path.len() as i64 {
            return Ok(false);
        }

        let dangling_source = at(&h.dangling_path, index_of_last_dangling_node)?;
        h.dangling_path.pop();
        let ref_source_sequence = self
            .vertex(at(&h.reference_path, index_of_ref_node_to_use)?)
            .sequence()
            .to_vec();
        if num_nodes_to_extend > ref_source_sequence.len() as i64 {
            return Err(HcError::Graph(format!(
                "Index {} out of bounds for length {}",
                ref_source_sequence.len(),
                ref_source_sequence.len()
            )));
        }
        let n = num_nodes_to_extend.max(0) as usize;
        let mut sequence_to_extend = ref_source_sequence[..n].to_vec();
        sequence_to_extend.extend_from_slice(self.vertex(dangling_source).sequence());

        // clean up the source and edge
        let source_edge = self
            .heaviest_outgoing_edge(dangling_source)
            .ok_or_else(|| {
                HcError::Graph("extendDanglingPathAgainstReference: No value present".into())
            })?;
        let source_multiplicity = self.edge(source_edge).multiplicity();
        let mut prev_v = self.edge_target(source_edge);
        self.remove_edge(source_edge);

        // extend the path
        let k = self.kmer_size();
        for i in (1..=n).rev() {
            let new_v = self.graph.add_vertex(MultiDeBruijnVertex::new(
                sequence_to_extend[i..i + k].to_vec(),
            ));
            let mut edge = self.new_edge(false, 1);
            edge.set_multiplicity(source_multiplicity);
            self.add_edge(new_v, prev_v, edge);
            h.dangling_path.push(new_v);
            prev_v = new_v;
        }
        Ok(true)
    }
}
