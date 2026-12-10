// Ported from GATK 4.6.2.0 ReferenceConfidenceModel.java (makeReferenceConfidenceVariantContext:
// the shape of a reference-confidence site) (Copyright Broad Institute, Inc.; Apache License 2.0,
// see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `-ERC GVCF` output: the GQ bands, the items the reference-confidence model and the caller
//! hand to the block writer, GATK's block combiner (`GVCFWriter` / `GVCFBlockCombiner` /
//! `HomRefBlock`), the GVCF region stage ([`region`]) and the ordered output stage ([`output`]).

mod bands;
mod combiner;
pub mod output;
pub mod region;

pub use bands::{
    gvcf_block_header_line, parse_partitions, GvcfOptions, DEFAULT_GQ_BANDS, MAX_GENOTYPE_QUAL,
};
pub(crate) use combiner::gq_from_pls;
pub use combiner::GvcfBlockCombiner;

use crate::variant::VariantContext;

/// A PL vector of at most 3 values, without a heap allocation (a reference site has ploidy 1 or
/// 2: 2 or 3 genotypes).
#[derive(Clone, Copy, PartialEq, Eq, Default)]
pub struct PlVec {
    len: u8,
    values: [i32; 3],
}

impl PlVec {
    /// The PLs `pl`; `None` when there are more than 3.
    pub fn from_slice(pl: &[i32]) -> Option<PlVec> {
        if pl.len() > 3 {
            return None;
        }
        let mut values = [0; 3];
        values[..pl.len()].copy_from_slice(pl);
        Some(PlVec {
            len: pl.len() as u8,
            values,
        })
    }

    /// The values.
    pub fn as_slice(&self) -> &[i32] {
        &self.values[..usize::from(self.len)]
    }
}

impl std::ops::Deref for PlVec {
    type Target = [i32];
    fn deref(&self) -> &[i32] {
        self.as_slice()
    }
}

impl std::fmt::Debug for PlVec {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.as_slice().fmt(f)
    }
}

/// One reference-confidence site as `ReferenceConfidenceModel.makeReferenceConfidenceVariantContext`
/// builds it: `[ref_base, <NON_REF>]` at `pos` (start = stop), genotype `ploidy` × REF with
/// `pl`, `gq` and `dp`, no QUAL, no filters, no INFO.
///
/// `gq` is the model's GQ, uncapped (the writer caps it at 99); `-1` is htsjdk's missing GQ and
/// `dp == -1` its missing DP.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RefSite {
    pub contig: usize,
    pub pos: i32,
    pub ref_base: u8,
    pub ploidy: u8,
    pub pl: PlVec,
    pub gq: i32,
    pub dp: i32,
}

/// One item for the GVCF writer, in output order: a reference-confidence site, or a record (a
/// call; a record that passes GATK's reference-site test is merged into blocks like a site).
/// The record is boxed: a region's items are mostly sites.
#[derive(Clone, Debug, PartialEq)]
pub enum GvcfItem {
    Site(RefSite),
    Record(Box<VariantContext>),
}
