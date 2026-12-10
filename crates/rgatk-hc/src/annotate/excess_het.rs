// Ported from GATK 4.6.2.0 ExcessHet.java, PedigreeAnnotation.java, GenotypeUtils.java, GenotypeCounts.java and MathUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// Also ported: Picard (MIT) MathUtil.indexOfMax; htsjdk 4.2.0 (MIT) GenotypeLikelihoods
// (PLsToGLs, calculatePLindex, getAllelePair, getPLIndicesOfAlleles) and
// VariantContext.getGLIndicesOfAlternateAllele; Apache Commons Math 3.5 (Apache License 2.0)
// StatUtils.sum (a left-to-right sum from 0).
//! `ExcessHet`: INFO ExcessHet, the phred-scaled exact-test p-value for excess heterozygosity
//! over the (rounded) diploid genotype counts. With one sample it is written for a called diploid
//! genotype and absent otherwise (ploidy 1, no-call).

use rgatk_java::jformat::format_fixed;
use rgatk_java::jmath;

use super::{err, genotype_type, is_called, is_variant, GenotypeType};
use crate::af_calculator::log10_sum_log10;
use crate::error::HcError;
use crate::variant::{Genotype, InfoValue, VariantContext};

pub const EXCESS_HET_KEY: &str = "ExcessHet";
const MIN_NEEDED_VALUE: f64 = 1.0E-16;

/// `ExcessHet.PHRED_SCALED_MIN_P_VALUE = -10.0 * Math.log10(MIN_NEEDED_VALUE)`.
pub fn phred_scaled_min_p_value() -> f64 {
    -10.0 * jmath::log10(MIN_NEEDED_VALUE)
}

/// `GenotypeUtils.isDiploidWithLikelihoods`.
fn is_diploid_with_likelihoods(g: &Genotype) -> bool {
    g.pl.is_some() && g.alleles.len() == 2
}

/// `GenotypeUtils.isCalledAndDiploidWithLikelihoodsOrWithGQ`.
fn is_called_and_diploid_with_likelihoods_or_with_gq(g: &Genotype) -> bool {
    is_called(g) && g.alleles.len() == 2 && (g.pl.is_some() || g.gq.is_some())
}

/// `MathUtils.fastRound`: `(int) (d ± 0.5)`.
fn fast_round(d: f64) -> i32 {
    if d > 0.0 {
        (d + 0.5) as i32
    } else {
        (d - 0.5) as i32
    }
}

/// `MathUtils.normalizeFromLog10ToLinearSpace`: `10^(x - log10SumLog10(array))`.
fn normalize_from_log10_to_linear_space(array: &[f64]) -> Result<Vec<f64>, HcError> {
    let log10_sum = log10_sum_log10(array)?;
    Ok(array
        .iter()
        .map(|&x| jmath::pow(10.0, x - log10_sum))
        .collect())
}

/// `MathUtils.normalizeSumToOne`.
#[allow(clippy::neg_cmp_op_on_partial_ord)] // the Java test: a NaN sum fails it
fn normalize_sum_to_one(array: &[f64]) -> Result<Vec<f64>, HcError> {
    if array.is_empty() {
        return Ok(Vec::new());
    }
    let mut sum = 0.0;
    for &x in array {
        sum += x;
    }
    if !(sum >= 0.0) {
        return Err(err(format!(
            "Values in probability array sum to a negative number {sum}"
        )));
    }
    Ok(array.iter().map(|&x| x / sum).collect())
}

/// Picard `MathUtil.indexOfMax(double[])`: the first strict maximum.
fn index_of_max(nums: &[f64]) -> usize {
    let mut max = nums[0];
    let mut index = 0;
    for (i, &x) in nums.iter().enumerate().skip(1) {
        if x > max {
            max = x;
            index = i;
        }
    }
    index
}

/// htsjdk `GenotypeLikelihoods.calculatePLindex(a1, a2)` for `a1 <= a2`.
fn pl_index(a1: usize, a2: usize) -> usize {
    a2 * (a2 + 1) / 2 + a1
}

/// htsjdk `GenotypeLikelihoods.getAllelePair(plIndex)` (diploid).
fn allele_pair(pl_index: usize) -> (usize, usize) {
    let mut a2 = 0;
    while (a2 + 1) * (a2 + 2) / 2 <= pl_index {
        a2 += 1;
    }
    (pl_index - a2 * (a2 + 1) / 2, a2)
}

fn get(v: &[f64], i: usize) -> Result<f64, HcError> {
    v.get(i)
        .copied()
        .ok_or_else(|| err(format!("Index {i} out of bounds for length {}", v.len())))
}

/// `GenotypeUtils.computeDiploidGenotypeCounts(vc, genotypes, true)` for the one genotype:
/// `(homozygous reference, heterozygous with the reference, no reference)` counts, each the
/// `fastRound` of the genotype's normalised likelihoods (biallelic: as they are; multi-allelic:
/// the best alternate's ref/het/hom triple renormalised, or one no-reference genotype when the
/// most likely genotype has no reference allele), the `[0,0,X]`/`[X,0,0]` ties special-cased.
pub fn diploid_genotype_counts(
    vc: &VariantContext,
    g: &Genotype,
) -> Result<(f64, f64, f64), HcError> {
    let (mut refs, mut hets, mut homs) = (0.0f64, 0.0f64, 0.0f64);
    if !is_diploid_with_likelihoods(g) && !is_called_and_diploid_with_likelihoods_or_with_gq(g) {
        return Ok((refs, hets, homs));
    }
    let Some(pl) = &g.pl else {
        if genotype_type(g) == GenotypeType::HomRef {
            return Ok((1.0, 0.0, 0.0));
        }
        return Err(err("Genotype has no likelihoods"));
    };
    // GenotypeLikelihoods.fromPLs(pl).getAsVector(): pl / -10.0
    let gls: Vec<f64> = pl.iter().map(|&p| f64::from(p) / -10.0).collect();
    let normalized = normalize_from_log10_to_linear_space(&gls)?;
    let biallelic = if vc.alleles.len() > 2 {
        let (a1, a2) = allele_pair(index_of_max(&normalized));
        if a1 != 0 && a2 != 0 {
            return Ok((refs, hets, homs + 1.0));
        }
        let mut max_likelihood = get(&normalized, 1)?;
        let mut het_index = 1;
        let mut var_index = 2;
        for alt in 1..vc.alleles.len() {
            // getGLIndicesOfAlternateAllele(alt) = getPLIndicesOfAlleles(0, alt)
            let het = pl_index(0, alt);
            if get(&normalized, het)? > max_likelihood {
                max_likelihood = get(&normalized, het)?;
                het_index = het;
                var_index = pl_index(alt, alt);
            }
        }
        normalize_sum_to_one(&[
            get(&normalized, 0)?,
            get(&normalized, het_index)?,
            get(&normalized, var_index)?,
        ])?
    } else {
        normalized
    };
    let ref_l = get(&biallelic, 0)?;
    let het_l = get(&biallelic, 1)?;
    let var_l = get(&biallelic, 2)?;
    refs += f64::from(fast_round(ref_l));
    if ref_l != het_l {
        hets += f64::from(fast_round(het_l));
    }
    if var_l != het_l {
        homs += f64::from(fast_round(var_l));
    }
    Ok((refs, hets, homs))
}

/// `ExcessHet.exactTest(hetCount, refCount, homCount)`: the Hardy-Weinberg exact test's
/// probability of at least the observed heterozygotes (Wigginton et al.), from the mode outwards
/// until a term falls below `1e-16`, clamped to `[0, 1]`.
pub fn exact_test(het_count: i32, ref_count: i32, hom_count: i32) -> Result<f64, HcError> {
    if het_count < 0 {
        return Err(err("Het count cannot be less than 0"));
    }
    if ref_count < 0 {
        return Err(err("Ref count cannot be less than 0"));
    }
    if hom_count < 0 {
        return Err(err("Hom count cannot be less than 0"));
    }
    let (obs_hom_r, obs_hom_c) = if ref_count < hom_count {
        (ref_count, hom_count)
    } else {
        (hom_count, ref_count)
    };
    let rare_copies = 2 * obs_hom_r + het_count;
    let n = het_count + obs_hom_c + obs_hom_r;
    let mut probs = vec![0.0f64; (rare_copies + 1) as usize];
    let nf = f64::from(n);
    let mut mid = (f64::from(rare_copies) * (2.0 * nf - f64::from(rare_copies)) / (2.0 * nf - 1.0))
        .floor() as i32;
    if mid % 2 != rare_copies % 2 {
        mid += 1;
    }
    let bad = |i: i32| {
        err(format!(
            "Index {i} out of bounds for length {}",
            rare_copies + 1
        ))
    };
    if mid < 0 || mid > rare_copies {
        return Err(bad(mid));
    }
    probs[mid as usize] = 1.0;
    let mut mysum = 1.0;

    let mut curr_hets = mid;
    let mut curr_hom_r = (rare_copies - mid) / 2;
    let mut curr_hom_c = n - curr_hets - curr_hom_r;
    while curr_hets >= 2 {
        let h = f64::from(curr_hets);
        let potential = probs[curr_hets as usize] * h * (h - 1.0)
            / (4.0 * (f64::from(curr_hom_r) + 1.0) * (f64::from(curr_hom_c) + 1.0));
        if potential < MIN_NEEDED_VALUE {
            break;
        }
        probs[(curr_hets - 2) as usize] = potential;
        mysum += probs[(curr_hets - 2) as usize];
        curr_hets -= 2;
        curr_hom_r += 1;
        curr_hom_c += 1;
    }

    curr_hets = mid;
    curr_hom_r = (rare_copies - mid) / 2;
    curr_hom_c = n - curr_hets - curr_hom_r;
    while curr_hets <= rare_copies - 2 {
        let h = f64::from(curr_hets);
        let potential =
            probs[curr_hets as usize] * 4.0 * f64::from(curr_hom_r) * f64::from(curr_hom_c)
                / ((h + 2.0) * (h + 1.0));
        if potential < MIN_NEEDED_VALUE {
            break;
        }
        probs[(curr_hets + 2) as usize] = potential;
        mysum += probs[(curr_hets + 2) as usize];
        curr_hets += 2;
        curr_hom_r -= 1;
        curr_hom_c -= 1;
    }

    let right_pval = probs[het_count as usize] / mysum;
    if het_count == rare_copies {
        return Ok(jmath::max(0.0, jmath::min(1.0, right_pval)));
    }
    // StatUtils.sum(Arrays.copyOfRange(probs, hetCount + 1, probs.length))
    let mut tail = 0.0;
    for &p in &probs[(het_count + 1) as usize..] {
        tail += p;
    }
    Ok(jmath::max(0.0, jmath::min(1.0, right_pval + tail / mysum)))
}

/// `ExcessHet.calculateEH(GenotypeCounts(refs, hets, homs), sampleCount)`: the counts cast to
/// `int`; below `10e-60` the p-value gives `PHRED_SCALED_MIN_P_VALUE`, else
/// `-10 * log10(p) + 0.0`.
pub fn calculate_eh(
    refs: f64,
    hets: f64,
    homs: f64,
    sample_count: i32,
) -> Result<(i32, f64), HcError> {
    let pval = exact_test(hets as i32, refs as i32, homs as i32)?;
    if pval < 10e-60 {
        return Ok((sample_count, phred_scaled_min_p_value()));
    }
    Ok((sample_count, -10.0 * jmath::log10(pval) + 0.0))
}

/// `ExcessHet.annotate` (no founders: every genotype): absent without a genotype or alternates,
/// or when the genotype is not a called diploid with likelihoods or GQ; else
/// `String.format("%.4f", eh)`.
pub fn excess_het(vc: &VariantContext) -> Result<Option<InfoValue>, HcError> {
    let Some(g) = &vc.genotype else {
        return Ok(None);
    };
    if !is_variant(vc) {
        return Ok(None);
    }
    let (refs, hets, homs) = diploid_genotype_counts(vc, g)?;
    let sample_count = i32::from(is_called_and_diploid_with_likelihoods_or_with_gq(g));
    let (samples, eh) = calculate_eh(refs, hets, homs, sample_count)?;
    if samples < 1 {
        return Ok(None);
    }
    Ok(Some(InfoValue::Str(format_fixed(eh, 4))))
}
