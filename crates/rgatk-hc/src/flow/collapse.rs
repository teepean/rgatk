// Ported from GATK 4.6.2.0 LongHomopolymerHaplotypeCollapsingEngine.java (needsCollapsing) and
// AssemblyBasedCallerUtils.java (assembleReads' collapse threshold) (Copyright Broad Institute,
// Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by
// rgatk contributors, 2026.

//! Whether flow mode's long-homopolymer collapsing engine exists for a region.
//!
//! `assembleReads` (AssemblyBasedCallerUtils.java:366-377) takes the collapse size from the
//! header under the mode (`--flow-assembly-collapse-hmer-size -1`: the largest `mc` of the read
//! groups, [`collapse_hmer_size`](super::read_group::collapse_hmer_size)), and builds the engine
//! only when that size is above 0 and the reference over the region's padded span has a run of
//! more than that many equal bases. Assembly itself is not collapsed in 4.6.2.0: the engine acts
//! after the likelihoods (plan 3c-1b), so here it is only recorded.

/// `LongHomopolymerHaplotypeCollapsingEngine.needsCollapsing(bases, hmerSizeThreshold)`
/// (LongHomopolymerHaplotypeCollapsingEngine.java:102-131): true once a base equals the one
/// before it for the `t`-th time in a row, that is, for a run of at least `t + 1` equal bases.
/// The scan starts from the base 0, as GATK's does.
pub fn needs_collapsing(bases: &[u8], t: i32) -> bool {
    let mut last_base = 0u8;
    let mut base_same_count = 0i32;
    for &base in bases {
        if base == last_base {
            base_same_count += 1;
            if base_same_count >= t {
                return true;
            }
        } else {
            last_base = base;
            base_same_count = 0;
        }
    }
    false
}

/// What flow mode's assembly of a region recorded for the steps after it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlowAssembly {
    /// The collapse size: the largest `mc` of the header's read groups (0 without a flow one).
    pub collapse_hmer_size: i32,
    /// The collapsing engine exists: the size is above 0 and the padded span's reference needs
    /// collapsing ([`needs_collapsing`]).
    pub collapsing: bool,
    /// The adaptive pruner stopped at its variant cap with tied chains queued, for one of the
    /// region's kmer graphs (`PruneOutcome::tied_at_cut_off`): the documented divergence.
    pub pruner_tied_at_cut_off: bool,
}

impl FlowAssembly {
    /// The record for a region whose padded-span reference is `ref_bases`, under collapse size
    /// `collapse_hmer_size`.
    pub fn new(collapse_hmer_size: i32, ref_bases: &[u8], pruner_tied_at_cut_off: bool) -> Self {
        FlowAssembly {
            collapse_hmer_size,
            collapsing: collapse_hmer_size > 0 && needs_collapsing(ref_bases, collapse_hmer_size),
            pruner_tied_at_cut_off,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn needs_collapsing_finds_runs_longer_than_the_threshold() {
        // a run of t + 1 equal bases is needed
        assert!(!needs_collapsing(b"ACAAAG", 3));
        assert!(needs_collapsing(b"ACAAAAG", 3));
        assert!(needs_collapsing(b"AAAA", 3));
        assert!(!needs_collapsing(b"AAA", 3));
        assert!(!needs_collapsing(b"", 1));
        assert!(needs_collapsing(b"GG", 1));
        assert!(!needs_collapsing(b"ACGT", 1));
        // mc 20: 21 equal bases
        let mut r = b"C".repeat(5);
        r.extend(b"T".repeat(20));
        r.extend(b"G");
        assert!(!needs_collapsing(&r, 20));
        r.insert(10, b'T');
        assert!(needs_collapsing(&r, 20));
        // GATK starts from the byte 0, so a leading 0 byte counts as a repeat
        assert!(needs_collapsing(&[0, 0], 2));
        // a threshold of 0 or below is met by any repeat (never asked: the size must be above 0)
        assert!(needs_collapsing(b"AA", 0));
        let f = FlowAssembly::new(0, b"AAAAAAAAAAAAAAAAAAAAAAAA", false);
        assert!(!f.collapsing);
        assert!(FlowAssembly::new(12, &b"A".repeat(13), true).collapsing);
        assert!(!FlowAssembly::new(12, &b"A".repeat(12), false).collapsing);
    }
}
