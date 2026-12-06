// Ported from GATK 4.6.2.0 BaseVertex.java, SeqVertex.java and MultiDeBruijnVertex.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The assembly-graph vertices.
//!
//! GATK's `SeqVertex` and `MultiDeBruijnVertex` (constructed with `mergeIdenticalNodes = false`,
//! the only form normal mode builds) compare by identity; here identity is the graph's
//! [`VertexId`](super::digraph::VertexId), so these types hold only their bases. Not ported:
//! the debugging `additionalInfo` string (it only reaches DOT output), `hasAmbiguousSequence`
//! (unused by HaplotypeCaller), the value-equal `mergeIdenticalNodes = true` form (GATK's unit
//! tests only) and the `MultiDeBruijnVertex` read-name list (disabled in GATK).

use super::base_graph::GraphVertex;

/// `SeqVertex`: a run of bases in a sequence graph.
#[derive(Clone, Debug)]
pub struct SeqVertex {
    sequence: Vec<u8>,
}

impl SeqVertex {
    pub fn new(sequence: impl Into<Vec<u8>>) -> Self {
        SeqVertex {
            sequence: sequence.into(),
        }
    }

    pub fn len(&self) -> usize {
        self.sequence.len()
    }

    /// `isEmpty`: a structural vertex with no bases.
    pub fn is_empty(&self) -> bool {
        self.sequence.is_empty()
    }

    /// `getSequenceString` (`new String(bytes)`; bases are ASCII).
    pub fn sequence_string(&self) -> String {
        String::from_utf8_lossy(&self.sequence).into_owned()
    }

    /// `withoutSuffix`: a new vertex without the last `suffix.len()` bases, or `None` if that
    /// leaves nothing.
    pub fn without_suffix(&self, suffix: &[u8]) -> Option<SeqVertex> {
        let prefix_size = self.sequence.len() as isize - suffix.len() as isize;
        (prefix_size > 0).then(|| SeqVertex::new(&self.sequence[..prefix_size as usize]))
    }

    /// `withoutPrefixAndSuffix`: a new vertex without the first `prefix.len()` and last
    /// `suffix.len()` bases, or `None` if that leaves nothing.
    pub fn without_prefix_and_suffix(&self, prefix: &[u8], suffix: &[u8]) -> Option<SeqVertex> {
        let start = prefix.len();
        let length = self.sequence.len() as isize - suffix.len() as isize - prefix.len() as isize;
        (length > 0).then(|| SeqVertex::new(&self.sequence[start..start + length as usize]))
    }
}

impl GraphVertex for SeqVertex {
    fn sequence(&self) -> &[u8] {
        &self.sequence
    }
}

/// `MultiDeBruijnVertex`: one kmer of a read-threading graph (several vertices may hold the same
/// kmer).
#[derive(Clone, Debug)]
pub struct MultiDeBruijnVertex {
    sequence: Vec<u8>,
}

impl MultiDeBruijnVertex {
    pub fn new(kmer: impl Into<Vec<u8>>) -> Self {
        MultiDeBruijnVertex {
            sequence: kmer.into(),
        }
    }

    /// `getKmerSize`: the length of the kmer.
    pub fn kmer_size(&self) -> usize {
        self.sequence.len()
    }

    /// `getSuffix`: the last base of the kmer.
    pub fn suffix(&self) -> u8 {
        self.sequence[self.sequence.len() - 1]
    }

    /// `getSequenceString`.
    pub fn sequence_string(&self) -> String {
        String::from_utf8_lossy(&self.sequence).into_owned()
    }
}

impl GraphVertex for MultiDeBruijnVertex {
    fn sequence(&self) -> &[u8] {
        &self.sequence
    }

    /// A source contributes its whole kmer, any other vertex only its last base.
    fn additional_sequence(&self, is_source: bool) -> &[u8] {
        if is_source {
            &self.sequence
        } else {
            &self.sequence[self.sequence.len() - 1..]
        }
    }
}
