// Ported from GATK 4.6.2.0 AlleleFrequencyCalculator.java, AFCalculationResult.java, Dirichlet.java, MathUtils.java, QualityUtils.java and GenotypeCalculationArgumentCollection.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's allele-frequency calculator (`AlleleFrequencyCalculator.calculate`) for the one sample
//! of HaplotypeCaller (normal and GVCF mode), with the default `GenotypeCalculationArgumentCollection`
//! pseudocounts, and the parts of `AFCalculationResult` `calculateGenotypes` reads.
//!
//! The genotype likelihoods are the sample genotype's `getLikelihoods().getAsVector()`, i.e.
//! `-PL / 10` from the integer PLs ([`crate::gatk_math::gls_from_pls`]), never the raw GLs.
//!
//! The calculation, in GATK's operation order:
//! 1. prior pseudocounts per allele: the reference `0.001 / 0.01^2`, an alternate as long as the
//!    reference (a `*` too when the reference has one base) `0.001 *` that, any other alternate
//!    `1.25e-4 *` that — `<NON_REF>` included (symbolic, `length()` 0), whatever the site
//!    (AlleleFrequencyCalculator.java:175);
//! 2. starting from flat log10 frequencies `-log10(n)`, the expectation-maximisation loop: the
//!    effective allele counts (`sum_g posterior(g) * count_a(g)`, summed in log space with the
//!    exact two-term `log10SumLog10`), then the frequencies as the Dirichlet mean weights of
//!    prior + counts, until no count moves by more than 0.1;
//! 3. `log10PNoVariant`: the normalised posterior of hom-ref, or with a `*` allele
//!    `min(0, log10 sum)` over the genotypes made only of the reference and `*`;
//! 4. per alternate the log10 posterior that it is absent (`min(0, log10 sum)` over the genotypes
//!    without it), except for a biallelic site without `*`, where it is `log10PNoVariant`;
//! 5. the MLE counts: the final effective counts rounded (`(int) Math.round`).
//!
//! GATK's exceptions (inconsistent PL length, a single allele, invalid Dirichlet parameters, a
//! NaN/infinite `log10SumLog10`, an invalid `log10PNoVariant`) are `HcError::Genotyping`.

use rgatk_java::jmath;

use crate::error::HcError;
use crate::genotype_counts::{allele_counts_to_index, genotype_count, GenotypeAlleleCounts};
use crate::variant::Allele;

/// `AlleleFrequencyCalculator.THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE`.
const THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE: f64 = 0.1;
/// `AFCalculationResult.EPSILON`.
const EPSILON: f64 = 1.0e-10;
/// `GenotypeCalculationArgumentCollection` defaults.
const SNP_HETEROZYGOSITY: f64 = 1e-3;
const INDEL_HETEROZYGOSITY: f64 = 1.0 / 8000.0;
const HETEROZYGOSITY_STANDARD_DEVIATION: f64 = 0.01;

fn err(msg: impl Into<String>) -> HcError {
    HcError::Genotyping(msg.into())
}

/// `AlleleFrequencyCalculator.makeCalculator(defaults)`: `(refPseudocount, snpPseudocount,
/// indelPseudocount)`.
pub fn default_pseudocounts() -> (f64, f64, f64) {
    let ref_pseudocount = SNP_HETEROZYGOSITY / jmath::pow(HETEROZYGOSITY_STANDARD_DEVIATION, 2.0);
    let snp_pseudocount = SNP_HETEROZYGOSITY * ref_pseudocount;
    let indel_pseudocount = INDEL_HETEROZYGOSITY * ref_pseudocount;
    (ref_pseudocount, snp_pseudocount, indel_pseudocount)
}

/// The `AFCalculationResult` of one site.
#[derive(Clone, Debug, PartialEq)]
pub struct AfResult {
    /// `log10ProbOnlyRefAlleleExists()`.
    pub log10_p_no_variant: f64,
    /// `getLog10PosteriorOfAlleleAbsent(alt)` for each alternate allele, in allele order.
    pub log10_p_absent_per_alt: Vec<f64>,
    /// `getAlleleCountsOfMLE()`: one per alternate allele.
    pub mle_counts: Vec<i32>,
}

impl AfResult {
    /// `passesThreshold(alt, phredScaleQualThreshold)`: `log10PAbsent + 1e-10 <
    /// qualToErrorProbLog10(threshold)`; `alt` indexes the alternate alleles (0 = the first alt).
    pub fn passes_threshold(&self, alt: usize, phred_scale_qual_threshold: f64) -> bool {
        self.log10_p_absent_per_alt[alt] + EPSILON
            < qual_to_error_prob_log10(phred_scale_qual_threshold)
    }
}

/// `QualityUtils.qualToErrorProbLog10(double)`: `qual * -0.1` (GATK rejects a negative quality;
/// callers pass the constant 30).
fn qual_to_error_prob_log10(qual: f64) -> f64 {
    qual * -0.1
}

/// `MathUtils.maxElementIndex`: the first index of the maximum by `>` (NaN never wins).
pub(crate) fn max_element_index(array: &[f64]) -> usize {
    let mut max_i = 0;
    for i in 1..array.len() {
        if array[i] > array[max_i] {
            max_i = i;
        }
    }
    max_i
}

/// `MathUtils.log10SumLog10(double[])`: `-inf` for an empty array; an error where GATK throws.
pub(crate) fn log10_sum_log10(log10_values: &[f64]) -> Result<f64, HcError> {
    if log10_values.is_empty() {
        return Ok(f64::NEG_INFINITY);
    }
    let max_element_index = max_element_index(log10_values);
    let max_value = log10_values[max_element_index];
    if max_value == f64::NEG_INFINITY {
        return Ok(max_value);
    }
    let mut sum = 1.0;
    for (i, &cur_val) in log10_values.iter().enumerate() {
        if i == max_element_index || cur_val == f64::NEG_INFINITY {
            continue;
        }
        sum += jmath::pow(10.0, cur_val - max_value);
    }
    if sum.is_nan() || sum == f64::INFINITY {
        return Err(err("log10 p: Values must be non-infinite and non-NAN"));
    }
    Ok(max_value + if sum != 1.0 { jmath::log10(sum) } else { 0.0 })
}

/// `MathUtils.log10SumLog10(double a, double b)` (exact, no table).
fn log10_sum_log10_pair(a: f64, b: f64) -> f64 {
    if a > b {
        a + jmath::log10(1.0 + jmath::pow(10.0, b - a))
    } else {
        b + jmath::log10(1.0 + jmath::pow(10.0, a - b))
    }
}

/// `MathUtils.normalizeLog10(array)` in place: subtract `log10SumLog10(array)`.
pub(crate) fn normalize_log10(array: &mut [f64]) -> Result<(), HcError> {
    let log10_sum = log10_sum_log10(array)?;
    for x in array.iter_mut() {
        *x -= log10_sum;
    }
    Ok(())
}

/// `Dirichlet(alpha).log10MeanWeights()` with the constructor's checks.
fn dirichlet_log10_mean_weights(alpha: &[f64]) -> Result<Vec<f64>, HcError> {
    if alpha.is_empty() {
        return Err(err("Dirichlet parameters must have at least one element"));
    }
    if !alpha.iter().all(|&x| x >= 0.0) {
        return Err(err("Dirichlet parameters may not be negative"));
    }
    if !alpha.iter().all(|x| x.is_finite()) {
        return Err(err("Dirichlet parameters must be finite"));
    }
    let mut sum = 0.0;
    for &a in alpha {
        sum += a;
    }
    Ok(alpha.iter().map(|&x| jmath::log10(x / sum)).collect())
}

/// `log10NormalizedGenotypePosteriors(g, log10AlleleFrequencies)` for a genotype with
/// likelihoods.
fn log10_normalized_genotype_posteriors(
    gls: &[f64],
    ploidy: usize,
    log10_allele_frequencies: &[f64],
) -> Result<Vec<f64>, HcError> {
    let allele_count = log10_allele_frequencies.len();
    let n = genotype_count(ploidy, allele_count)?;
    if gls.len() != n {
        return Err(err(
            "Ploidy, allele count, and genotype likelihoods are inconsistent",
        ));
    }
    let mut posteriors = vec![0.0; n];
    for gac in GenotypeAlleleCounts::iterate(ploidy, allele_count)? {
        posteriors[gac.index()] = gac.compute_log10_combination_count()
            + gls[gac.index()]
            + gac.sum_over_allele_indices_and_counts(|index, count| {
                count as f64 * log10_allele_frequencies[index]
            });
    }
    normalize_log10(&mut posteriors)?;
    Ok(posteriors)
}

/// `effectiveAlleleCounts`: `10^(log10 sum_g posterior(g) * count_a(g))` per allele.
fn effective_allele_counts(
    gls: &[f64],
    ploidy: usize,
    log10_allele_frequencies: &[f64],
) -> Result<Vec<f64>, HcError> {
    let num_alleles = log10_allele_frequencies.len();
    let mut log10_result = vec![f64::NEG_INFINITY; num_alleles];
    let posteriors = log10_normalized_genotype_posteriors(gls, ploidy, log10_allele_frequencies)?;
    for gac in GenotypeAlleleCounts::iterate(ploidy, num_alleles)? {
        let p = posteriors[gac.index()];
        gac.for_each_allele_index_and_count(|a, count| {
            log10_result[a] = log10_sum_log10_pair(log10_result[a], p + jmath::log10(count as f64));
        });
    }
    Ok(log10_result
        .into_iter()
        .map(|x| jmath::pow(10.0, x))
        .collect())
}

/// `AlleleFrequencyCalculator.calculate(vc, ploidy)` for one sample whose genotype has `ploidy`
/// alleles and the log10 likelihoods `gls_from_integer_pls` (`-PL / 10`, VCF genotype order over
/// `alleles`; `alleles[0]` is the reference).
pub fn calculate(
    gls_from_integer_pls: &[f64],
    alleles: &[Allele],
    ploidy: usize,
) -> Result<AfResult, HcError> {
    let num_alleles = alleles.len();
    if num_alleles <= 1 {
        return Err(err(
            "VariantContext has only a single reference allele, but getLog10PNonRef requires at least alternate allele",
        ));
    }
    let gls = gls_from_integer_pls;
    let ref_length = alleles[0].length();
    let (ref_pc, snp_pc, indel_pc) = default_pseudocounts();
    let prior_pseudocounts: Vec<f64> = alleles
        .iter()
        .map(|a| {
            if a.is_reference() {
                ref_pc
            } else if a.length() == ref_length {
                snp_pc
            } else {
                indel_pc
            }
        })
        .collect();

    let mut allele_counts = vec![0.0; num_alleles];
    let flat_log10_allele_frequency = -jmath::log10(num_alleles as f64);
    let mut log10_allele_frequencies = vec![flat_log10_allele_frequency; num_alleles];

    let mut allele_counts_maximum_difference = f64::INFINITY;
    while allele_counts_maximum_difference > THRESHOLD_FOR_ALLELE_COUNT_CONVERGENCE {
        let new_allele_counts = effective_allele_counts(gls, ploidy, &log10_allele_frequencies)?;
        // Arrays.stream(ebeSubtract(old, new)).map(Math::abs).max(): Math.max reduction
        allele_counts_maximum_difference = (0..num_alleles)
            .map(|i| (allele_counts[i] - new_allele_counts[i]).abs())
            .reduce(jmath::max)
            .expect("at least two alleles");
        allele_counts = new_allele_counts;
        let posterior_pseudocounts: Vec<f64> = prior_pseudocounts
            .iter()
            .zip(&allele_counts)
            .map(|(&p, &c)| p + c)
            .collect();
        log10_allele_frequencies = dirichlet_log10_mean_weights(&posterior_pseudocounts)?;
    }

    let mut log10_p_of_zero_counts_by_allele = vec![0.0; num_alleles];
    let mut log10_p_no_variant = 0.0;
    let span_del_index = alleles.iter().position(Allele::is_span_del);
    let spanning_deletion_present = span_del_index.is_some();

    let posteriors = log10_normalized_genotype_posteriors(gls, ploidy, &log10_allele_frequencies)?;
    match span_del_index {
        None => log10_p_no_variant += posteriors[0],
        Some(sd) => {
            let mut non_variant = Vec::with_capacity(ploidy + 1);
            for n in 0..=ploidy {
                non_variant.push(posteriors[allele_counts_to_index(&[0, ploidy - n, sd, n])?]);
            }
            log10_p_no_variant += jmath::min(0.0, log10_sum_log10(&non_variant)?);
        }
    }
    let biallelic_without_span_del = num_alleles == 2 && !spanning_deletion_present;
    if !biallelic_without_span_del {
        let mut absent: Vec<Vec<f64>> = vec![Vec::new(); num_alleles];
        for gac in GenotypeAlleleCounts::iterate(ploidy, num_alleles)? {
            let p = posteriors[gac.index()];
            gac.for_each_absent_allele_index(|a| absent[a].push(p), num_alleles);
        }
        for (a, buffer) in absent.iter().enumerate() {
            let log10_p_no_allele = jmath::min(0.0, log10_sum_log10(buffer)?);
            log10_p_of_zero_counts_by_allele[a] += log10_p_no_allele;
        }
    } else {
        log10_p_of_zero_counts_by_allele[1] = log10_p_no_variant;
    }

    // MathUtils.isValidLog10Probability (`result <= 0.0`, false for NaN) in the
    // AFCalculationResult constructor
    let valid_log10_probability = log10_p_no_variant <= 0.0;
    if !valid_log10_probability {
        return Err(err("log10 posterior must be a valid log probability"));
    }
    Ok(AfResult {
        log10_p_no_variant,
        log10_p_absent_per_alt: log10_p_of_zero_counts_by_allele[1..].to_vec(),
        mle_counts: allele_counts[1..]
            .iter()
            .map(|&x| jmath::round(x) as i32)
            .collect(),
    })
}
