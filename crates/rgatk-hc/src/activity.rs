// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java, ReferenceConfidenceModel.java, RefVsAnyResult.java, AlignmentUtils.java, GenotypingEngine.java and ActivityProfileState.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The PL round trip ports htsjdk 4.2.0 (MIT) GenotypeBuilder.java and GenotypeLikelihoods.java
// through `gatk_math`.
//! `HaplotypeCallerEngine.isActive` (HaplotypeCallerEngine.java:661-725) for one sample in normal
//! mode: no force-calling alleles, no pileup detection, no custom ploidy regions.
//!
//! The per-locus likelihoods are `ReferenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny`
//! (ReferenceConfidenceModel.java:399-435, 473-510) with `readsWereRealigned = false` and the
//! non-flow model. They are stored as PLs in a `Genotype` and read back
//! (`GenotypeBuilder.PL(double[])`, `getLikelihoods().getAsVector()`), so the activity
//! probability is computed from integer PLs, by
//! `GenotypingEngine.calculateSingleSampleRefVsAnyActiveStateProfileValue`.

use std::borrow::Borrow;

use rgatk_java::jmath;

use crate::gatk_math::{
    approximate_log10_sum_log10, biallelic_non_ref_posterior, gls_from_pls, log10_count,
    log10_one_third, pls_from_log10, qual_to_error_prob_log10, qual_to_prob_log10, RunningAverage,
};
use crate::pileup::PileupElement;
use crate::{CigarOp, HcRead};

/// `HaplotypeCallerEngine.MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY`.
const MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY: usize = 2;
/// `HaplotypeCallerEngine.AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD`.
const AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD: f64 = 6.0;
/// `ReferenceConfidenceModel.HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD`.
pub const HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD: u8 = 28;
/// `--ref-model-del-quality` default (`refModelDeletionQuality`), the quality every deletion gets
/// in active-region detection.
const REF_MODEL_DELETION_QUALITY: i8 = 30;

/// `ActivityProfileState.Type` (`NONE` or `HIGH_QUALITY_SOFT_CLIPS` with its result value).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ActivityKind {
    Normal,
    /// The mean number of high-quality soft-clipped bases of the alt reads next to a soft clip.
    HighQualitySoftClips(f64),
}

/// `ActivityProfileState` of one locus.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ActivityState {
    pub pos: i32,
    pub prob: f64,
    pub kind: ActivityKind,
}

/// `AlignmentUtils.countHighQualitySoftClips` (AlignmentUtils.java:486-513): soft-clipped bases
/// anywhere in the read whose quality, as Java's signed byte, exceeds `qual_threshold`.
pub fn count_high_quality_soft_clips(read: &HcRead, qual_threshold: u8) -> i32 {
    let threshold = qual_threshold as i8;
    assert!(threshold >= 0, "Expected qualThreshold to be positive");
    let mut n = 0;
    let mut align_pos = 0usize;
    for &(op, len) in &read.cigar {
        let len = len as usize;
        if op == CigarOp::SoftClip {
            for q in &read.quals[align_pos..align_pos + len] {
                if (*q as i8) > threshold {
                    n += 1;
                }
            }
            align_pos += len;
        } else if op.consumes_read() {
            align_pos += len;
        }
    }
    n
}

/// `ReferenceConfidenceModel.isAltBeforeAssembly`.
fn is_alt_before_assembly(p: &PileupElement, ref_base: u8) -> bool {
    p.base != ref_base
        || p.is_deletion
        || p.before_deletion
        || p.after_deletion
        || p.before_insertion
        || p.after_insertion
        || p.next_to_soft_clip
}

/// `ReferenceConfidenceModel.isAltAfterAssembly` (ReferenceConfidenceModel.java:507-509): a
/// different base or a deletion (insertion and soft-clip adjacency do not count).
fn is_alt_after_assembly(p: &PileupElement, ref_base: u8) -> bool {
    p.base != ref_base || p.is_deletion
}

/// `RefVsAnyResult` (with `ReferenceConfidenceResult`'s depths): the log10 likelihoods of
/// 0..=ploidy alt copies and the counts of the elements that were used.
#[derive(Debug, Clone, PartialEq)]
pub struct RefVsAnyResult {
    pub genotype_likelihoods: Vec<f64>,
    pub ref_depth: i32,
    pub non_ref_depth: i32,
}

impl RefVsAnyResult {
    /// `getAD()`: `[refDepth, nonRefDepth]`.
    pub fn ad(&self) -> [i32; 2] {
        [self.ref_depth, self.non_ref_depth]
    }

    /// `getDP()`: `refDepth + nonRefDepth`.
    pub fn dp(&self) -> i32 {
        self.ref_depth + self.non_ref_depth
    }

    /// `getGenotypeLikelihoodsCappedByHomRefLikelihood()`: each likelihood capped by the hom-ref
    /// one (`Math.min(gl[i], gl[0])`).
    pub fn genotype_likelihoods_capped_by_hom_ref(&self) -> Vec<f64> {
        let hom_ref = self.genotype_likelihoods[0];
        self.genotype_likelihoods
            .iter()
            .map(|&gl| jmath::min(gl, hom_ref))
            .collect()
    }
}

/// `ReferenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, mbq,
/// hqSoftClips, readsWereRealigned)` with the non-flow model and `useSoftClippedBases = true`
/// (ReferenceConfidenceModel.java:399-435, 473-510): the log10 likelihoods of 0..=ploidy alt
/// copies, summed per element in pileup order, and the ref/non-ref depths. `reads` is what the
/// elements' `read` indexes.
///
/// An element is skipped when it is not a deletion and its quality, as a Java signed byte, is at
/// most `mbq` (so qualities 128-255 are always skipped); deletions count at quality 30.
/// `reads_were_realigned` picks the alt test: `isAltAfterAssembly` (the reference model) or
/// `isAltBeforeAssembly` (`isActive`). Alt elements next to a soft clip add their read's
/// high-quality soft-clip count to `hq_soft_clips` when it is given.
pub fn calc_genotype_likelihoods_of_ref_vs_any<R: Borrow<HcRead>>(
    ploidy: usize,
    pileup: &[PileupElement],
    reads: &[R],
    ref_base: u8,
    mbq: u8,
    mut hq_soft_clips: Option<&mut RunningAverage>,
    reads_were_realigned: bool,
) -> RefVsAnyResult {
    let likelihood_count = ploidy + 1;
    let log10_ploidy = log10_count(ploidy);
    let log10_one_third = log10_one_third();
    let min_base_qual = mbq as i8;
    let mut result = RefVsAnyResult {
        genotype_likelihoods: vec![0.0; likelihood_count],
        ref_depth: 0,
        non_ref_depth: 0,
    };
    let mut read_count: i32 = 0;
    for p in pileup {
        let qual: i8 = if p.is_deletion {
            REF_MODEL_DELETION_QUALITY
        } else {
            p.qual as i8
        };
        if qual <= min_base_qual && !p.is_deletion {
            continue;
        }
        read_count += 1;
        // applyPileupElementRefVsNonRefLikelihoodAndCount (ReferenceConfidenceModel.java:473-500).
        let is_alt = if reads_were_realigned {
            is_alt_after_assembly(p, ref_base)
        } else {
            is_alt_before_assembly(p, ref_base)
        };
        let q = qual as u8;
        let (reference_likelihood, non_ref_likelihood) = if is_alt {
            result.non_ref_depth += 1;
            (
                qual_to_error_prob_log10(q) + log10_one_third,
                qual_to_prob_log10(q),
            )
        } else {
            result.ref_depth += 1;
            (
                qual_to_prob_log10(q),
                qual_to_error_prob_log10(q) + log10_one_third,
            )
        };
        let gls = &mut result.genotype_likelihoods;
        gls[0] += reference_likelihood + log10_ploidy;
        gls[likelihood_count - 1] += non_ref_likelihood + log10_ploidy;
        let mut j = likelihood_count as i64 - 2;
        for (i, gl) in gls
            .iter_mut()
            .enumerate()
            .take(likelihood_count - 1)
            .skip(1)
        {
            *gl += approximate_log10_sum_log10(
                reference_likelihood + log10_count(j as usize),
                non_ref_likelihood + log10_count(i),
            );
            j -= 1;
        }
        if is_alt && p.next_to_soft_clip {
            if let Some(hq) = hq_soft_clips.as_deref_mut() {
                hq.add(f64::from(count_high_quality_soft_clips(
                    reads[p.read].borrow(),
                    HQ_BASE_QUALITY_SOFTCLIP_THRESHOLD,
                )));
            }
        }
    }
    let denominator = f64::from(read_count) * log10_ploidy;
    for gl in &mut result.genotype_likelihoods {
        *gl -= denominator;
    }
    result
}

/// `HaplotypeCallerEngine.isActive` for one sample at `pos`: `pileup` is the locus pileup,
/// `reads` what its elements index (owned or shared, `Borrow<HcRead>`), `ref_base` the reference
/// base (as GATK's `ReferenceContext` gives it, upper case), `sample_ploidy` the `--sample-ploidy`
/// (activity uses at least 2) and `mbq` the `--min-base-quality-score`.
pub fn is_active<R: Borrow<HcRead>>(
    pos: i32,
    pileup: &[PileupElement],
    reads: &[R],
    ref_base: u8,
    sample_ploidy: usize,
    mbq: u8,
) -> ActivityState {
    if pileup.is_empty() {
        return ActivityState {
            pos,
            prob: 0.0,
            kind: ActivityKind::Normal,
        };
    }
    // initializeActiveRegionEvaluationGenotyperEngine (HaplotypeCallerEngine.java:444).
    let ploidy = sample_ploidy.max(MINIMUM_PUTATIVE_PLOIDY_FOR_ACTIVE_REGION_DISCOVERY);
    let mut hq_soft_clips = RunningAverage::new();
    let gls = calc_genotype_likelihoods_of_ref_vs_any(
        ploidy,
        pileup,
        reads,
        ref_base,
        mbq,
        Some(&mut hq_soft_clips),
        false,
    )
    .genotype_likelihoods;
    // GenotypeBuilder.PL(double[]) then getLikelihoods().getAsVector().
    let quantised = gls_from_pls(&pls_from_log10(&gls));
    let prob = biallelic_non_ref_posterior(&quantised, ploidy);
    let mean = hq_soft_clips.mean();
    ActivityState {
        pos,
        prob,
        kind: if mean > AVERAGE_HQ_SOFTCLIPS_HQ_BASES_THRESHOLD {
            ActivityKind::HighQualitySoftClips(mean)
        } else {
            ActivityKind::Normal
        },
    }
}
