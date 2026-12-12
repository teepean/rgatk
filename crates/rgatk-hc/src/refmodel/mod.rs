// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java (the model's flags), ReferenceConfidenceModel.java (calculateRefConfidence, makeReferenceConfidenceVariantContext, doIndelRefConfCalc, addGenotypeData, getGLwithWorstGQ, getIndelPLs, initializeIndelPLCache), RefVsAnyResult.java, AssemblyBasedCallerUtils.java (getPileupsOverReference), GATKVariantContextUtils.java (getOverlappingVariantContext, calculateGQFromPLs) and QualityUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// GQ log10 and the PL conversion port htsjdk 4.2.0 GenotypeLikelihoods.java (MIT) through
// `calling` and `gatk_math`.
//! HaplotypeCaller's reference-confidence model with default arguments:
//! `ReferenceConfidenceModel.calculateRefConfidence` (ReferenceConfidenceModel.java:207-264) over
//! one section (an inactive region, a flank, or a variant span), with no priors.
//!
//! The model is built as HaplotypeCallerEngine.java:310-317 builds it: indel size 10, deletion
//! quality 30, and the [`RefModelFlags`] of the mode: in normal mode soft-clipped bases used and
//! not flow-based; under `--flow-mode ADVANCED` flow-based and soft-clipped bases not used
//! (`--override-fragment-softclip-check true`). The base-quality threshold stays 6 in both.

mod indel_informative;

use std::sync::{Arc, OnceLock};

use rgatk_java::jmath;

use crate::activity::calc_genotype_likelihoods_of_ref_vs_any_in;
use crate::calling::gq_log10_from_likelihoods;
use crate::flow::EngineMode;
use crate::gatk_math::{
    approximate_log10_sum_log10, pls_from_log10, qual_to_error_prob_log10, qual_to_prob_log10,
};
use crate::gvcf::{gq_from_pls, GvcfItem, PlVec, RefSite};
use crate::pileup::pileups_over_span;
use crate::read_order::read_coordinate_cmp;
use crate::variant::VariantContext;
use crate::{HcError, HcRead};

use indel_informative::{calc_n_reads_with_no_plausible_indels, MAX_N_INDEL_INFORMATIVE_READS};

/// `ReferenceConfidenceModel.BASE_QUAL_THRESHOLD`: the reference model's minimum base quality
/// (an element is used only above it).
const BASE_QUAL_THRESHOLD: u8 = 6;
/// `--indel-size-to-eliminate-in-ref-model` default (`indelInformativeDepthIndelSize`).
const INDEL_INFORMATIVE_DEPTH_INDEL_SIZE: usize = 10;
/// `ReferenceConfidenceModel.INDEL_ERROR_RATE`.
const INDEL_ERROR_RATE: f64 = -4.5;
/// `ReferenceConfidenceModel.IDX_HOM_REF`.
const IDX_HOM_REF: usize = 0;
/// The largest ploidy a [`RefSite`] holds (3 PLs).
const MAX_PLOIDY: usize = 2;

/// The `ReferenceConfidenceModel` constructor's `flowBasedModel` and `useSoftClippedBases`
/// (HaplotypeCallerEngine.java:310-317): the two fields that change what
/// `calcGenotypeLikelihoodsOfRefVsAny` counts (ReferenceConfidenceModel.java:416-426, 463-471).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RefModelFlags {
    /// `flowBasedModel`: the likelihood engine is `FlowBased`.
    pub flow_based_model: bool,
    /// `useSoftClippedBases`: `!--override-fragment-softclip-check`.
    pub use_soft_clipped_bases: bool,
}

impl RefModelFlags {
    /// Normal mode: soft-clipped bases used, not flow-based.
    pub const NORMAL: RefModelFlags = RefModelFlags {
        flow_based_model: false,
        use_soft_clipped_bases: true,
    };
    /// `--flow-mode ADVANCED`: the `FlowBased` engine and `--override-fragment-softclip-check
    /// true`, both from the mode (rgatk accepts neither option at another value under it).
    pub const FLOW: RefModelFlags = RefModelFlags {
        flow_based_model: true,
        use_soft_clipped_bases: false,
    };

    /// The flags of a run in `mode`.
    pub fn of(mode: &EngineMode) -> RefModelFlags {
        match mode {
            EngineMode::Normal => RefModelFlags::NORMAL,
            EngineMode::Flow(_) => RefModelFlags::FLOW,
        }
    }
}

/// One section of a region for the model: `span` (1-based, inclusive) is where records are made,
/// `padded_span` what `ref_bases` covers (`refHaplotype`, the padded span's reference), and
/// `reads` the section's reads (`readLikelihoods.sampleEvidence(0)`) in any order.
#[derive(Debug, Clone, Copy)]
pub struct RefSection<'a> {
    pub contig: usize,
    pub span: (i32, i32),
    pub padded_span: (i32, i32),
    pub ref_bases: &'a [u8],
    pub reads: &'a [Arc<HcRead>],
}

/// One position of the model's output: a reference-confidence site with its genotype's AD
/// (`[refDepth, nonRefDepth]`, which the GVCF blocks do not write), or the call (index into the
/// `calls` given) that starts there.
#[derive(Debug, Clone, PartialEq)]
pub enum RefModelItem {
    Site { site: RefSite, ad: [i32; 2] },
    Call(usize),
}

/// `QualityUtils.qualToProbLog10`/`qualToErrorProbLog10` of `INDEL_QUAL`
/// (`(byte) Math.round(INDEL_ERROR_RATE * -10.0)` = 45): the no-indel and indel likelihoods.
fn indel_likelihoods() -> (f64, f64) {
    let indel_qual = jmath::round(INDEL_ERROR_RATE * -10.0) as u8;
    (
        qual_to_prob_log10(indel_qual),
        qual_to_error_prob_log10(indel_qual),
    )
}

/// `initializeIndelPLCache(ploidy)` (ReferenceConfidenceModel.java:356-381): GATK's static cache
/// of the indel log10 likelihoods for 0..=40 informative reads.
fn indel_pl_cache(ploidy: usize) -> &'static [Vec<f64>] {
    static CACHE: [OnceLock<Vec<Vec<f64>>>; MAX_PLOIDY + 1] =
        [const { OnceLock::new() }; MAX_PLOIDY + 1];
    CACHE[ploidy].get_or_init(|| {
        let (no_indel_likelihood, indel_likelihood) = indel_likelihoods();
        let denominator = -jmath::log10(ploidy as f64);
        let mut result = Vec::with_capacity(MAX_N_INDEL_INFORMATIVE_READS + 1);
        result.push(vec![0.0; ploidy + 1]);
        for n in 1..=MAX_N_INDEL_INFORMATIVE_READS {
            let n = n as f64;
            let mut pls = vec![0.0; ploidy + 1];
            pls[0] = n * no_indel_likelihood;
            for (alt_count, pl) in pls.iter_mut().enumerate().skip(1) {
                let ref_likelihood_accum =
                    no_indel_likelihood + jmath::log10((ploidy - alt_count) as f64);
                let alt_likelihood_accum = indel_likelihood + jmath::log10(alt_count as f64);
                *pl = n
                    * (approximate_log10_sum_log10(ref_likelihood_accum, alt_likelihood_accum)
                        + denominator);
            }
            result.push(pls);
        }
        result
    })
}

/// `getGQForHomRef`: htsjdk `GenotypeLikelihoods.getGQLog10FromLikelihoods(0, gls)`.
fn gq_for_hom_ref(gls: &[f64]) -> f64 {
    gq_log10_from_likelihoods(IDX_HOM_REF, gls)
}

/// `GATKVariantContextUtils.getOverlappingVariantContext(pos, calls)`: the call on `contig`
/// overlapping `pos` with the largest start, the first one winning ties.
fn overlapping_call<C: AsRef<VariantContext>>(
    contig: usize,
    pos: i32,
    calls: &[C],
) -> Option<usize> {
    let mut best: Option<usize> = None;
    for (k, vc) in calls.iter().map(AsRef::as_ref).enumerate() {
        if vc.contig == contig
            && vc.start <= pos
            && pos <= vc.end
            && best.is_none_or(|b| vc.start > calls[b].as_ref().start)
        {
            best = Some(k);
        }
    }
    best
}

/// `calculateRefConfidence(refHaplotype, [refHaplotype, ...], paddedReferenceLoc, region,
/// readLikelihoods, ploidyModel, calls)` without priors (ReferenceConfidenceModel.java:207-264),
/// with the reference sites' AD kept.
///
/// - The pileups are `getPileupsOverReference`: the reads re-sorted by `ReadCoordinateComparator`
///   through a fresh no-downsampling `LocusIteratorByState` with deletions included and adaptor
///   bases dropped, one per span position.
/// - At each position the overlapping call with the largest start (`getOverlappingVariantContext`)
///   is output if it starts there; otherwise a reference site, even inside a deletion call.
/// - A site's SNP likelihoods are `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, 6,
///   null, readsWereRealigned = true)` capped by hom-ref; its indel likelihoods come from the
///   indel PL cache for the indel-informative read count (at most 40); the one with the worse
///   hom-ref GQ is used (`getGLwithWorstGQ`: the indel one only when strictly worse), giving the
///   PLs (`getAsPLs`) and the GQ (`calculateGQFromPLs`, uncapped).
///
/// Errors: a reference that is not the padded span's length (GATK's `validateArg`), a ploidy other
/// than 1 or 2 (rgatk's [`RefSite`] holds at most 3 PLs), a malformed read (`MalformedRead`).
///
/// This is the normal-mode model, [`ref_confidence_items_in`] with [`RefModelFlags::NORMAL`].
pub fn ref_confidence_items(
    section: &RefSection<'_>,
    calls: &[VariantContext],
    ploidy: usize,
) -> Result<Vec<RefModelItem>, HcError> {
    ref_confidence_items_in(section, calls, ploidy, RefModelFlags::NORMAL)
}

/// [`ref_confidence_items`] with the model's `flags`: each site's SNP likelihoods are
/// [`calc_genotype_likelihoods_of_ref_vs_any_in`] at that position with `flags` (under
/// [`RefModelFlags::FLOW`]: the flow deletion quality and skip, and the `os`/`oe` skip). The
/// indel-informativeness count is the same in both (it has no flow branch and no skips).
///
/// Errors, besides [`ref_confidence_items`]'s: under `FLOW`, an element past the quality skip
/// whose read lacks `os`, or (when `os` does not skip it) `oe` (GATK's `GATKException`).
pub fn ref_confidence_items_in(
    section: &RefSection<'_>,
    calls: &[VariantContext],
    ploidy: usize,
    flags: RefModelFlags,
) -> Result<Vec<RefModelItem>, HcError> {
    ref_confidence_items_of_in(section, calls, ploidy, flags)
}

/// [`ref_confidence_items`] over anything holding the calls (the region stage's finished calls,
/// without cloning their records).
pub(crate) fn ref_confidence_items_of<C: AsRef<VariantContext>>(
    section: &RefSection<'_>,
    calls: &[C],
    ploidy: usize,
) -> Result<Vec<RefModelItem>, HcError> {
    ref_confidence_items_of_in(section, calls, ploidy, RefModelFlags::NORMAL)
}

/// [`ref_confidence_items_in`] over anything holding the calls.
pub(crate) fn ref_confidence_items_of_in<C: AsRef<VariantContext>>(
    section: &RefSection<'_>,
    calls: &[C],
    ploidy: usize,
    flags: RefModelFlags,
) -> Result<Vec<RefModelItem>, HcError> {
    if !(1..=MAX_PLOIDY).contains(&ploidy) {
        return Err(HcError::Usage(format!(
            "the reference-confidence model supports ploidy 1 or 2, not {ploidy}"
        )));
    }
    let (span_start, span_end) = section.span;
    let (padded_start, padded_end) = section.padded_span;
    if !(padded_start <= span_start && span_start <= span_end && span_end <= padded_end) {
        return Err(HcError::Internal(format!(
            "reference-confidence span {span_start}-{span_end} is not inside the padded span \
             {padded_start}-{padded_end}"
        )));
    }
    let ref_bases = section.ref_bases;
    let padded_len = i64::from(padded_end) - i64::from(padded_start) + 1;
    if ref_bases.len() as i64 != padded_len {
        return Err(HcError::Gvcf(format!(
            "refHaplotype {} and activeRegion location size {} are different",
            ref_bases.len(),
            i64::from(span_end) - i64::from(span_start) + 1
        )));
    }

    let mut reads: Vec<&HcRead> = section.reads.iter().map(|r| r.as_ref()).collect();
    reads.sort_by(|a, b| read_coordinate_cmp(a, b));
    let pileups = pileups_over_span(&reads, span_start, span_end)?;
    let global_ref_offset = (span_start - padded_start) as usize;
    let indel_cache = indel_pl_cache(ploidy);
    let mut read_cache = vec![None; reads.len()];

    let mut out = Vec::with_capacity(pileups.len());
    for (offset, pileup) in pileups.iter().enumerate() {
        let pos = span_start + offset as i32;
        if let Some(k) = overlapping_call(section.contig, pos, calls) {
            if calls[k].as_ref().start == pos {
                out.push(RefModelItem::Call(k));
                continue;
            }
        }
        // makeReferenceConfidenceVariantContext (ReferenceConfidenceModel.java:268-299).
        let ref_offset = offset + global_ref_offset;
        let ref_base = ref_bases[ref_offset];
        let hom_ref_calc = calc_genotype_likelihoods_of_ref_vs_any_in(
            ploidy,
            &pileup.elements,
            &reads,
            ref_base,
            BASE_QUAL_THRESHOLD,
            None,
            true,
            flags,
            pos,
        )?;
        // doIndelRefConfCalc (ReferenceConfidenceModel.java:301-317).
        let snp_gls = hom_ref_calc.genotype_likelihoods_capped_by_hom_ref();
        let n_indel_informative_reads = calc_n_reads_with_no_plausible_indels(
            pileup,
            &reads,
            &mut read_cache,
            ref_offset,
            ref_bases,
            INDEL_INFORMATIVE_DEPTH_INDEL_SIZE,
        );
        let indel_gls = &indel_cache[n_indel_informative_reads.min(MAX_N_INDEL_INFORMATIVE_READS)];
        let least_confidence_gls: &[f64] = if gq_for_hom_ref(indel_gls) > gq_for_hom_ref(&snp_gls) {
            indel_gls
        } else {
            &snp_gls
        };
        // addGenotypeData.
        let pl = pls_from_log10(least_confidence_gls);
        let gq = gq_from_pls(&pl)?;
        out.push(RefModelItem::Site {
            site: RefSite {
                contig: section.contig,
                pos,
                // Allele.create(refBase, true) upper-cases.
                ref_base: ref_base.to_ascii_uppercase(),
                ploidy: ploidy as u8,
                pl: PlVec::from_slice(&pl).expect("ploidy <= 2"),
                gq,
                dp: hom_ref_calc.dp(),
            },
            ad: hom_ref_calc.ad(),
        });
    }
    Ok(out)
}

/// [`ref_confidence_items`] as GVCF items: each site as a [`GvcfItem::Site`], each call (cloned)
/// as a [`GvcfItem::Record`].
pub fn calculate_ref_confidence(
    section: &RefSection<'_>,
    calls: &[VariantContext],
    ploidy: usize,
) -> Result<Vec<GvcfItem>, HcError> {
    Ok(ref_confidence_items(section, calls, ploidy)?
        .into_iter()
        .map(|item| match item {
            RefModelItem::Site { site, .. } => GvcfItem::Site(site),
            RefModelItem::Call(k) => GvcfItem::Record(Box::new(calls[k].clone())),
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indel_pl_cache_shapes() {
        for ploidy in 1..=2 {
            let c = indel_pl_cache(ploidy);
            assert_eq!(c.len(), MAX_N_INDEL_INFORMATIVE_READS + 1);
            assert!(c.iter().all(|v| v.len() == ploidy + 1));
            assert!(c[0].iter().all(|&v| v == 0.0));
        }
    }

    #[test]
    fn overlapping_call_prefers_largest_start_then_first() {
        let vc = |start: i32, end: i32| {
            let mut v = VariantContext::new(
                0,
                start,
                start,
                vec![
                    crate::variant::Allele::create(b"A", true).unwrap(),
                    crate::variant::Allele::create(b"C", false).unwrap(),
                ],
            )
            .unwrap();
            v.end = end;
            v
        };
        let calls = [vc(10, 20), vc(12, 14), vc(12, 13), vc(5, 30)];
        assert_eq!(overlapping_call(0, 13, &calls), Some(1));
        assert_eq!(overlapping_call(0, 15, &calls), Some(0));
        assert_eq!(overlapping_call(0, 25, &calls), Some(3));
        assert_eq!(overlapping_call(0, 31, &calls), None);
        assert_eq!(overlapping_call(1, 13, &calls), None);
    }
}
