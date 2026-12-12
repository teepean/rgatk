// Ported from GATK 4.6.2.0 PairHMMLikelihoodCalculationEngine.java, ReadLikelihoodCalculationEngine.java, StandardPairHMMInputScoreImputator.java, PairHMM.java (computeLog10Likelihoods), ReadUtils.java (base insertion and deletion qualities) and GATKVariantContextUtils.java (findNumberOfRepetitions) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `PairHMMLikelihoodCalculationEngine.computeReadLikelihoods` as HaplotypeCaller runs it in
//! normal mode (`AssemblyBasedCallerUtils.createLikelihoodCalculationEngine` with the default
//! arguments): GCP 10, no DRAGstr, `--pcr-indel-model CONSERVATIVE`, base-quality threshold 18,
//! global mismapping −4.5 (`45 · −0.1`), symmetric normalisation, base qualities capped to the
//! mapping quality, soft-clipped bases kept (`modifySoftclippedBases = !softClipLowQualityEnds`),
//! no dynamic disqualification, expected error rate 0.02.
//!
//! Per read (`modifyReadQualities`, in the reads' order): the base qualities, the insertion and
//! deletion gap-open penalties (the `BI`/`BD` tags, or 45), the PCR error model (each GOP but the
//! last base's capped by the tandem-repeat length at that base), then the minimum qualities
//! (quality capped to MQ, below 18 → 6; GOPs below 6 → 6), every comparison on Java's signed
//! bytes. Then every read against every haplotype in the [`crate::pairhmm::PairHmm`],
//! `normalizeLikelihoods(-4.5, true)` and `filterPoorlyModeledEvidence` with
//! `log10MinTrueLikelihood(0.02, true)` over the HMM read length.
//!
//! A heavy region's reads × haplotypes matrix is cut into units of consecutive whole reads
//! ([`LikelihoodSplit`]) that the run's idle workers help compute ([`crate::help::run_chunks`]).
//! Every (read, haplotype) value is a pure function of the pair, so the matrix is the same
//! whoever computes which unit.

use std::ops::Range;
use std::sync::Arc;

use crate::clipping::{base_deletion_qualities, base_insertion_qualities};
use crate::error::HcError;
use crate::gatk_math::{fast_round, qual_to_error_prob_log10};
use crate::haplotype::Haplotype;
use crate::help::{run_chunks, Helpers};
use crate::likelihoods::AlleleLikelihoods;
use crate::pairhmm::{compute_likelihoods, PairHmm};
use crate::reads::HcRead;
use crate::trimmer::find_number_of_repetitions;
use rgatk_java::jmath;

/// `ReadLikelihoodCalculationEngine.MAX_STR_UNIT_LENGTH`.
pub const MAX_STR_UNIT_LENGTH: usize = 8;
/// `ReadLikelihoodCalculationEngine.MAX_REPEAT_LENGTH`.
pub const MAX_REPEAT_LENGTH: usize = 20;
/// `--pair-hmm-gap-continuation-penalty` default (`gcpHMM`).
pub const CONSTANT_GCP: u8 = 10;
/// `PairHMM.BASE_QUALITY_SCORE_THRESHOLD` (`--base-quality-score-threshold`).
pub const BASE_QUALITY_SCORE_THRESHOLD: u8 = 18;
/// `QualityUtils.MIN_USABLE_Q_SCORE`.
pub const MIN_USABLE_Q_SCORE: u8 = 6;
/// `--phred-scaled-global-read-mismapping-rate` default.
pub const PHRED_SCALED_GLOBAL_READ_MISMAPPING_RATE: u8 = 45;
/// `ReadLikelihoodCalculationEngine.DEFAULT_EXPECTED_ERROR_RATE_PER_BASE`.
pub const DEFAULT_EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;
/// `PairHMMLikelihoodCalculationEngine.PCRErrorModel.CONSERVATIVE.getRateFactor()`.
pub const CONSERVATIVE_RATE_FACTOR: f64 = 3.0;
/// `pcrIndelErrorModelCache` for CONSERVATIVE: `getErrorModelAdjustedQual(rl, 3.0)` for repeat
/// lengths 0..=20 (`tests/read_likelihoods.rs` checks it against GATK and against
/// [`error_model_adjusted_qual`]).
pub const PCR_CONSERVATIVE_INDEL_GOP: [u8; MAX_REPEAT_LENGTH + 1] = [
    40, 40, 40, 40, 39, 39, 39, 39, 39, 38, 38, 38, 37, 37, 37, 36, 36, 35, 34, 33, 33,
];

/// `log10globalReadMismappingRate`: `QualityUtils.qualToErrorProbLog10(45)` (−4.5).
pub fn log10_global_read_mismapping_rate() -> f64 {
    qual_to_error_prob_log10(PHRED_SCALED_GLOBAL_READ_MISMAPPING_RATE)
}

/// `PairHMMLikelihoodCalculationEngine.getErrorModelAdjustedQual(repeatLength, rateFactor)`:
/// `(byte) max(10, fastRound(40.0 - Math.exp(repeatLength / (rateFactor * Math.PI)) + 1.0))`.
pub fn error_model_adjusted_qual(repeat_length: i32, rate_factor: f64) -> u8 {
    // MIN_ADJUSTED_QSCORE = 10, INITIAL_QSCORE = 40.0
    let q = fast_round(
        40.0 - jmath::exp(f64::from(repeat_length) / (rate_factor * std::f64::consts::PI)) + 1.0,
    );
    10.max(q) as u8
}

/// `ReadLikelihoodCalculationEngine.findTandemRepeatUnits(readBases, offset)`
/// (ReadLikelihoodCalculationEngine.java:193-253), verbatim: the repeat unit and the repeat
/// length (capped at 20) around the boundary after `offset`.
///
/// GATK's quirks are kept: the backward search keeps the count of the **last** unit length it
/// tried when no unit repeats; when the backward and forward units differ, the backward count is
/// recomputed as the trailing repeats of the forward unit over `bases[0..=offset]`.
pub fn find_tandem_repeat_units(read_bases: &[u8], offset: usize) -> (Vec<u8>, usize) {
    let mut max_bw = 0;
    let mut best_bw_repeat_unit: Vec<u8> = vec![read_bases[offset]];
    for str_len in 1..=MAX_STR_UNIT_LENGTH {
        // edge case: if candidate tandem repeat unit falls beyond edge of read, skip
        if offset + 1 < str_len {
            break;
        }
        // get backward repeat unit and # repeats
        let unit = &read_bases[offset + 1 - str_len..offset + 1];
        max_bw = find_number_of_repetitions(unit, &read_bases[..offset + 1], false);
        if max_bw > 1 {
            best_bw_repeat_unit = unit.to_vec();
            break;
        }
    }
    let mut best_repeat_unit = best_bw_repeat_unit.clone();
    let mut max_rl = max_bw;

    if offset + 1 < read_bases.len() {
        let mut best_fw_repeat_unit: Vec<u8> = vec![read_bases[offset + 1]];
        let mut max_fw = 0;
        for str_len in 1..=MAX_STR_UNIT_LENGTH {
            // edge case: if candidate tandem repeat unit falls beyond edge of read, skip
            if offset + str_len + 1 > read_bases.len() {
                break;
            }
            // get forward repeat unit and # repeats
            let unit = &read_bases[offset + 1..offset + 1 + str_len];
            max_fw = find_number_of_repetitions(unit, &read_bases[offset + 1..], true);
            if max_fw > 1 {
                best_fw_repeat_unit = unit.to_vec();
                break;
            }
        }
        // if FW repeat unit = BW repeat unit it means we're in the middle of a tandem repeat -
        // add FW and BW components
        if best_fw_repeat_unit == best_bw_repeat_unit {
            max_rl = max_bw + max_fw;
            best_repeat_unit = best_fw_repeat_unit;
        } else {
            // the backward unit may still be part of the forward unit's repeat
            let test_string = &read_bases[..offset + 1];
            max_bw = find_number_of_repetitions(&best_fw_repeat_unit, test_string, false);
            max_rl = max_fw + max_bw;
            best_repeat_unit = best_fw_repeat_unit;
        }
    }
    (best_repeat_unit, (max_rl as usize).min(MAX_REPEAT_LENGTH))
}

/// `applyPCRErrorModel(readBases, readInsQuals, readDelQuals)` with CONSERVATIVE: every GOP but
/// the last base's becomes `min(gop, PCR_CONSERVATIVE_INDEL_GOP[repeat length])` (unsigned).
/// GOP arrays shorter than the bases are GATK's `ArrayIndexOutOfBoundsException`.
pub fn apply_pcr_error_model(
    read_bases: &[u8],
    read_ins_quals: &mut [u8],
    read_del_quals: &mut [u8],
) -> Result<(), HcError> {
    for i in 1..read_bases.len() {
        let repeat_length = find_tandem_repeat_units(read_bases, i - 1).1;
        let cap = PCR_CONSERVATIVE_INDEL_GOP[repeat_length];
        let (Some(ins), Some(del)) = (read_ins_quals.get_mut(i - 1), read_del_quals.get_mut(i - 1))
        else {
            return Err(HcError::Likelihoods(format!(
                "ArrayIndexOutOfBoundsException: Index {} out of bounds for length {}",
                i - 1,
                read_ins_quals.len().min(read_del_quals.len())
            )));
        };
        *ins = (*ins).min(cap);
        *del = (*del).min(cap);
    }
    Ok(())
}

/// `capMinimumReadQualities` (PHLCE:307-316) with the cap to MQ on: per base, the quality becomes
/// `(byte) min(q & 0xff, mappingQuality)`, then 6 when below 18; a GOP below 6 becomes 6. The
/// comparisons are on Java's signed bytes, so a value above 127 becomes 6.
pub fn cap_minimum_read_qualities(
    mapping_quality: u8,
    read_quals: &mut [u8],
    read_ins_quals: &mut [u8],
    read_del_quals: &mut [u8],
) -> Result<(), HcError> {
    let too_low = |v: u8, min: u8| (v as i8) < (min as i8);
    for (i, qual) in read_quals.iter_mut().enumerate() {
        let q = (*qual).min(mapping_quality);
        *qual = if too_low(q, BASE_QUALITY_SCORE_THRESHOLD) {
            MIN_USABLE_Q_SCORE
        } else {
            q
        };
        let (Some(ins), Some(del)) = (read_ins_quals.get_mut(i), read_del_quals.get_mut(i)) else {
            return Err(HcError::Likelihoods(format!(
                "ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",
                read_ins_quals.len().min(read_del_quals.len())
            )));
        };
        if too_low(*ins, MIN_USABLE_Q_SCORE) {
            *ins = MIN_USABLE_Q_SCORE;
        }
        if too_low(*del, MIN_USABLE_Q_SCORE) {
            *del = MIN_USABLE_Q_SCORE;
        }
    }
    Ok(())
}

pub use crate::pairhmm::HmmRead;

/// `modifyReadQualities` for one read (PHLCE:283-305) and the imputator's penalties.
pub fn modify_read_qualities(read: &HcRead) -> Result<HmmRead, HcError> {
    let bases = read.bases.clone();
    let mut quals = read.quals.clone();
    let mut ins = base_insertion_qualities(read)?;
    let mut del = base_deletion_qualities(read)?;
    apply_pcr_error_model(&bases, &mut ins, &mut del)?;
    cap_minimum_read_qualities(read.mapq, &mut quals, &mut ins, &mut del)?;
    // createQualityModifiedRead
    if !(quals.len() == bases.len() && ins.len() == bases.len() && del.len() == bases.len()) {
        return Err(HcError::Likelihoods(format!(
            "Read bases and read quality arrays aren't the same size: Bases: {} vs Base Q's: {} \
             vs Insert Q's: {} vs Delete Q's: {}.",
            bases.len(),
            quals.len(),
            ins.len(),
            del.len()
        )));
    }
    // the GOPs go through the processed read's BI/BD tags (SAMUtils.phredToFastq); they are at
    // most 93 here (a capped value, or the last base's tag value, which came from FASTQ)
    let gcp = vec![CONSTANT_GCP; bases.len()];
    Ok(HmmRead {
        bases,
        quals,
        ins_gop: ins,
        del_gop: del,
        gcp,
    })
}

/// `log10MinTrueLikelihood(maximumErrorPerBase, capLikelihoods)` for a read whose HMM qualities
/// have `hmm_read_length` entries: `min(2, ceil(len · rate))` (uncapped without
/// `cap_likelihoods`) errors at −4 each. With the defaults: −4 for reads up to 50 bases, −8 above.
pub fn log10_min_true_likelihood(
    hmm_read_length: usize,
    maximum_error_per_base: f64,
    cap_likelihoods: bool,
) -> f64 {
    let errors = (hmm_read_length as f64 * maximum_error_per_base).ceil();
    let max_errors_for_read = if cap_likelihoods {
        jmath::min(2.0, errors)
    } else {
        errors
    };
    max_errors_for_read * -4.0
}

/// Where a region's read likelihoods are split into units for the helpers.
///
/// The work of a region is `Σ_r len(read_r) · Σ_h len(hap_h)`, in PairHMM cells. A region is
/// split when its work is at least `min_work`; its units are then consecutive whole reads, each
/// with work at least `unit_work` except the last. `min_work: 0, unit_work: 1` splits every
/// region with two or more reads into one read per unit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct LikelihoodSplit {
    pub min_work: u64,
    pub unit_work: u64,
}

impl Default for LikelihoodSplit {
    /// 8 million and 1 million PairHMM cells: about 10 ms and 1 ms of the scalar loop, about a
    /// third of that with the vectorised kernel that computes them now.
    fn default() -> Self {
        LikelihoodSplit {
            min_work: 8_000_000,
            unit_work: 1_000_000,
        }
    }
}

impl LikelihoodSplit {
    /// The units of a region whose reads have `read_lengths` bases, against haplotypes of
    /// `haplotype_bases` bases in all: ranges of read indexes, in order, covering every read (one
    /// range when the region is not split, none without reads).
    pub fn units(
        &self,
        read_lengths: impl IntoIterator<Item = usize>,
        haplotype_bases: usize,
    ) -> Vec<Range<usize>> {
        let per_base = haplotype_bases as u64;
        let mut units = Vec::new();
        let (mut start, mut reads, mut unit_work, mut total) = (0, 0, 0u64, 0u64);
        for (r, len) in read_lengths.into_iter().enumerate() {
            let work = (len as u64).saturating_mul(per_base);
            total = total.saturating_add(work);
            unit_work = unit_work.saturating_add(work);
            reads = r + 1;
            if unit_work >= self.unit_work {
                units.push(start..reads);
                (start, unit_work) = (reads, 0);
            }
        }
        if total < self.min_work {
            // Not split: one unit of every read.
            units.clear();
            start = 0;
        }
        if start < reads {
            units.push(start..reads);
        }
        units
    }
}

/// The units the matrix of [`compute_read_likelihoods_with`] is computed in: `split`'s, or with
/// no helpers (one thread, or [`compute_read_likelihoods`]) one unit of every read, as there is
/// nobody to share it with (the PairHMM gets the whole region in one call).
pub(crate) fn matrix_units(
    helpers: &Helpers<'_>,
    split: LikelihoodSplit,
    read_lengths: impl IntoIterator<Item = usize>,
    haplotype_bases: usize,
) -> Vec<Range<usize>> {
    let split = if helpers.is_none() {
        LikelihoodSplit {
            min_work: u64::MAX,
            unit_work: u64::MAX,
        }
    } else {
        split
    };
    split.units(read_lengths, haplotype_bases)
}

/// `PairHMMLikelihoodCalculationEngine.computeReadLikelihoods(haplotypes, ..., reads, true)` in
/// normal mode: the likelihood of every read given every haplotype (alleles are the haplotypes'
/// indexes; the reference index is the first reference haplotype), normalised and with the
/// poorly modelled reads moved to the filtered evidence. `reads` are the genotyping region's reads
/// in their order (`TrimmedAssembly::reads`); the collection shares them.
pub fn compute_read_likelihoods(
    haplotypes: &[Haplotype],
    reads: &[Arc<HcRead>],
) -> Result<AlleleLikelihoods<usize>, HcError> {
    compute_read_likelihoods_with(
        haplotypes,
        reads,
        &Helpers::none(),
        LikelihoodSplit::default(),
    )
}

/// [`compute_read_likelihoods`] with the run's idle workers: the reads' qualities are prepared
/// here first (their errors come first), then the matrix is computed in the units of `split`
/// ([`run_chunks`]: the first error in (read, haplotype) order, whoever computed it), then
/// normalised and filtered here. With [`Helpers::none`] the matrix is one unit whatever `split`
/// says. Equal to [`compute_read_likelihoods`] bit for bit.
pub fn compute_read_likelihoods_with(
    haplotypes: &[Haplotype],
    reads: &[Arc<HcRead>],
    helpers: &Helpers<'_>,
    split: LikelihoodSplit,
) -> Result<AlleleLikelihoods<usize>, HcError> {
    let reference_index = haplotypes.iter().position(|h| h.is_ref);
    let mut result = AlleleLikelihoods::new(
        (0..haplotypes.len()).collect(),
        reference_index,
        reads.iter().cloned(),
    );
    let processed: Vec<HmmRead> = reads
        .iter()
        .map(|r| modify_read_qualities(r))
        .collect::<Result<_, _>>()?;
    // PairHMM.computeLog10Likelihoods: reads outer, haplotypes inner
    let h = haplotypes.len();
    let units = Arc::new(matrix_units(
        helpers,
        split,
        processed.iter().map(|r| r.bases.len()),
        haplotypes.iter().map(|hap| hap.bases.len()).sum(),
    ));
    let rows = {
        let haps: Arc<[Vec<u8>]> = haplotypes.iter().map(|hap| hap.bases.clone()).collect();
        let processed = Arc::new(processed);
        let units = Arc::clone(&units);
        run_chunks(helpers, units.len(), move |u| {
            let reads = &processed[units[u].clone()];
            let hap_bases: Vec<&[u8]> = haps.iter().map(Vec::as_slice).collect();
            let mut out = vec![0.0; reads.len() * hap_bases.len()];
            compute_likelihoods(&mut PairHmm::new(), &hap_bases, reads, &mut out)?;
            Ok(out)
        })?
    };
    for (unit, out) in units.iter().zip(&rows) {
        for (i, r) in unit.clone().enumerate() {
            for a in 0..h {
                result.set(a, r, out[i * h + a]);
            }
        }
    }
    result.normalize_likelihoods(log10_global_read_mismapping_rate(), true)?;
    // filterPoorlyModeledEvidence(result, false, 0.02, 1.0): the HMMQuals length is the read's
    // base-quality count
    result.filter_poorly_modeled_evidence(|read| {
        log10_min_true_likelihood(read.quals.len(), DEFAULT_EXPECTED_ERROR_RATE_PER_BASE, true)
    })?;
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::help::WorkQueue;

    /// With no helpers (one thread, `compute_read_likelihoods`) the matrix is one unit whatever
    /// the split says; with a run's helpers it is cut as the split says.
    #[test]
    fn the_matrix_is_split_only_with_helpers() {
        let every_read = LikelihoodSplit {
            min_work: 0,
            unit_work: 1,
        };
        let reads = [5, 5, 5];
        let one: Vec<Range<usize>> = std::iter::once(0..3).collect();
        assert_eq!(matrix_units(&Helpers::none(), every_read, reads, 10), one);
        let huge = [100_000; 300];
        let default = LikelihoodSplit::default();
        assert_eq!(
            matrix_units(&Helpers::none(), default, huge, 10_000).len(),
            1
        );
        assert!(matrix_units(&Helpers::none(), every_read, [], 10).is_empty());
        let queue = WorkQueue::<()>::new();
        let helpers = queue.helpers();
        assert_eq!(
            matrix_units(&helpers, every_read, reads, 10),
            vec![0..1, 1..2, 2..3]
        );
        assert_eq!(matrix_units(&helpers, default, huge, 10_000).len(), 300);
    }
}
