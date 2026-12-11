// Ported from GATK 4.6.2.0 QualityUtils.java, MathUtils.java, NaturalLogUtils.java, Mutect2Engine.java, DigammaCache.java, IntToDoubleFunctionCache.java, AlleleFrequencyCalculator.java, GenotypeCalculationArgumentCollection.java and HomoSapiensConstants.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// `pls_from_log10` and `gls_from_pls` port htsjdk 4.2.0 GenotypeLikelihoods.java (MIT).
// `commons_median` ports Apache Commons Math 3.5 Percentile.java (EstimationType.LEGACY, quantile 50) (Copyright The Apache Software Foundation; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE).
//! The GATK numeric helpers HaplotypeCaller's activity step uses, bit-identical to GATK 4.6.2.0
//! on Java 17 (checked against the JVM by `tests/gatk_math.rs`).
//!
//! Every `Math.*` call goes through `rgatk_java::jmath`, Commons Math through
//! `rgatk_java::commons_math`, in the Java operation order. Where GATK throws (an
//! `ArrayIndexOutOfBoundsException` or `IllegalArgumentException`), these functions panic,
//! except the flow-mode quality and log-likelihood-ratio math (`error_prob_to_qual`,
//! `log_likelihood_ratio`), which returns GATK's message as an [`HcError`].

use crate::error::HcError;
use rgatk_java::commons_math::{
    combinatorics::binomial_coefficient_log,
    fast_math,
    gamma::{digamma, log_gamma},
};
use rgatk_java::{jformat, jmath};
use std::sync::{LazyLock, OnceLock};

/// `QualityUtils.MAX_QUAL`: the caches hold qualities `0..=254`.
const MAX_QUAL: usize = 254;

struct QualCaches {
    prob_log10: [f64; MAX_QUAL + 1],
}

fn qual_caches() -> &'static QualCaches {
    static C: OnceLock<QualCaches> = OnceLock::new();
    C.get_or_init(|| {
        let mut prob_log10 = [0.0; MAX_QUAL + 1];
        for (i, p) in prob_log10.iter_mut().enumerate() {
            // qualToErrorProbCache[i] = qualToErrorProb((double) i) = Math.pow(10.0, qual / -10.0)
            let err = jmath::pow(10.0, i as f64 / -10.0);
            *p = jmath::log10(1.0 - err);
        }
        QualCaches { prob_log10 }
    })
}

/// `QualityUtils.qualToProbLog10(byte)`: `log10(1 - 10^(-q/10))` from the static cache.
///
/// Panics for `q == 255`, where GATK's cache lookup throws `ArrayIndexOutOfBoundsException`.
pub fn qual_to_prob_log10(q: u8) -> f64 {
    let i = q as usize;
    assert!(
        i <= MAX_QUAL,
        "Index {i} out of bounds for length {} (QualityUtils.qualToProbLog10)",
        MAX_QUAL + 1
    );
    qual_caches().prob_log10[i]
}

/// `QualityUtils.qualToErrorProbLog10(byte)`: `(double) (q & 0xFF) * -0.1` (no cache).
pub fn qual_to_error_prob_log10(q: u8) -> f64 {
    q as f64 * -0.1
}

/// `MathUtils.LOG10_ONE_THIRD = -Math.log10(3.0)` (computed once).
pub fn log10_one_third() -> f64 {
    static V: OnceLock<f64> = OnceLock::new();
    *V.get_or_init(|| -jmath::log10(3.0))
}

/// `MathUtils.LOG10_E = Math.log10(Math.E)` (computed once).
fn log10_e() -> f64 {
    static V: OnceLock<f64> = OnceLock::new();
    *V.get_or_init(|| jmath::log10(std::f64::consts::E))
}

/// Counts whose `log10` [`log10_count`] keeps in a table.
const LOG10_COUNT_CACHE: usize = 64;

/// `Math.log10((double) k)`: the same bits as `jmath::log10(k as f64)`, from a table for
/// `k <= 64` (the activity math takes it once per pileup element).
pub fn log10_count(k: usize) -> f64 {
    static T: OnceLock<Vec<f64>> = OnceLock::new();
    let t = T.get_or_init(|| {
        (0..=LOG10_COUNT_CACHE)
            .map(|i| jmath::log10(i as f64))
            .collect()
    });
    t.get(k).copied().unwrap_or_else(|| jmath::log10(k as f64))
}

/// Ploidies whose [`posterior_prior_term`]s are kept in a table.
const PRIOR_TERM_CACHE: usize = 16;

/// `MathUtils.logToLog10(binomialCoefficientLog(ploidy, n) + Gamma.logGamma(n + snpPseudocount) +
/// Gamma.logGamma(ploidy - n + refPseudocount))`, the per-genotype term of
/// [`biallelic_non_ref_posterior`] with the default pseudocounts: it depends only on `ploidy`
/// and `n`, so it comes from a table for ploidies up to 16 (same bits as computing it).
pub fn posterior_prior_term(ploidy: usize, n: usize) -> f64 {
    fn compute(ploidy: usize, n: usize) -> f64 {
        let (ref_pseudocount, snp_pseudocount) = default_pseudocounts();
        let (p, n) = (ploidy as i32, n as i32);
        log_to_log10(
            binomial_coefficient_log(p, n)
                + log_gamma(n as f64 + snp_pseudocount)
                + log_gamma((p - n) as f64 + ref_pseudocount),
        )
    }
    static T: OnceLock<Vec<Vec<f64>>> = OnceLock::new();
    let t = T.get_or_init(|| {
        (0..=PRIOR_TERM_CACHE)
            .map(|p| (0..=p).map(|n| compute(p, n)).collect())
            .collect()
    });
    match t.get(ploidy).and_then(|row| row.get(n)) {
        Some(&v) => v,
        None => compute(ploidy, n),
    }
}

/// `MathUtils.logToLog10(ln) = ln * LOG10_E`.
fn log_to_log10(ln: f64) -> f64 {
    ln * log10_e()
}

// MathUtils.JacobianLogTable
const MAX_TOLERANCE: f64 = 8.0;
const TABLE_STEP: f64 = 0.0001;
const INV_STEP: f64 = 1.0 / TABLE_STEP;

/// `MathUtils.JacobianLogTable.cache`: `cache[k] = Math.log10(1.0 + Math.pow(10.0, -k * TABLE_STEP))`
/// for `k` in `0 .. (int) (MAX_TOLERANCE / TABLE_STEP) + 1` (80001 entries).
pub fn jacobian_log_table() -> &'static [f64] {
    static T: OnceLock<Vec<f64>> = OnceLock::new();
    T.get_or_init(|| {
        let len = (MAX_TOLERANCE / TABLE_STEP) as i32 + 1;
        (0..len)
            .map(|k| jmath::log10(1.0 + jmath::pow(10.0, (-k) as f64 * TABLE_STEP)))
            .collect()
    })
}

/// `MathUtils.fastRound(double)`: `(d > 0.0) ? (int) (d + 0.5d) : (int) (d - 0.5d)` (Java's
/// saturating `(int)` cast, NaN to 0, is Rust's `as i32`).
pub fn fast_round(d: f64) -> i32 {
    if d > 0.0 {
        (d + 0.5) as i32
    } else {
        (d - 0.5) as i32
    }
}

/// `MathUtils.approximateLog10SumLog10(double a, double b)`: `log10(10^a + 10^b)` through the
/// Jacobian table, ignoring the smaller term when the difference is not below 8.0.
pub fn approximate_log10_sum_log10(a: f64, b: f64) -> f64 {
    // this code works only when a <= b so we flip them if the order is opposite
    if a > b {
        return approximate_log10_sum_log10(b, a);
    } else if a == f64::NEG_INFINITY {
        return b;
    }
    let diff = b - a;
    b + if diff < MAX_TOLERANCE {
        jacobian_log_table()[fast_round(diff * INV_STEP) as usize]
    } else {
        0.0
    }
}

fn well_formed_double(v: f64) -> bool {
    !v.is_infinite() && !v.is_nan()
}

/// `MathUtils.normalDistribution(mean, sd, x)`:
/// `Math.exp(-(x - mean)*(x-mean)/ (2.0 * sd * sd)) / (sd * ROOT_TWO_PI)`.
///
/// Panics where GATK throws: `sd < 0` or a non-finite argument.
pub fn normal_distribution(mean: f64, sd: f64, x: f64) -> f64 {
    assert!(sd >= 0.0, "sd: Standard deviation of normal must be >= 0");
    assert!(
        well_formed_double(mean) && well_formed_double(sd) && well_formed_double(x),
        "mean, sd, or, x : Normal parameters must be well formatted (non-INF, non-NAN)"
    );
    // ROOT_TWO_PI = Math.sqrt(2.0 * Math.PI); sqrt is correctly rounded in both languages.
    let root_two_pi = (2.0 * std::f64::consts::PI).sqrt();
    jmath::exp(-(x - mean) * (x - mean) / (2.0 * sd * sd)) / (sd * root_two_pi)
}

/// `MathUtils.RunningAverage`: Welford's running mean (and sum of squares).
#[derive(Clone, Debug, Default)]
pub struct RunningAverage {
    mean: f64,
    s: f64,
    obs_count: i64,
}

impl RunningAverage {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add(&mut self, obs: f64) {
        self.obs_count += 1;
        let old_mean = self.mean;
        self.mean += (obs - self.mean) / self.obs_count as f64;
        self.s += (obs - old_mean) * (obs - self.mean);
    }

    pub fn mean(&self) -> f64 {
        self.mean
    }

    pub fn observation_count(&self) -> i64 {
        self.obs_count
    }
}

/// `MathUtils.maxElementIndex(double[])`: first index of the maximum by `>` (NaN never wins).
fn max_element_index(array: &[f64]) -> usize {
    assert!(!array.is_empty(), "array may not be empty");
    let mut max_i = 0;
    for i in 1..array.len() {
        if array[i] > array[max_i] {
            max_i = i;
        }
    }
    max_i
}

/// `MathUtils.log10SumLog10(double[])`; panics where GATK throws `IllegalArgumentException`.
fn log10_sum_log10(log10_values: &[f64]) -> f64 {
    if log10_values.is_empty() {
        return f64::NEG_INFINITY;
    }
    let max_element_index = max_element_index(log10_values);
    let max_value = log10_values[max_element_index];
    if max_value == f64::NEG_INFINITY {
        return max_value;
    }
    let mut sum = 1.0;
    for (i, &cur_val) in log10_values.iter().enumerate() {
        if i == max_element_index || cur_val == f64::NEG_INFINITY {
            continue;
        }
        let scaled_val = cur_val - max_value;
        sum += jmath::pow(10.0, scaled_val);
    }
    assert!(
        !(sum.is_nan() || sum == f64::INFINITY),
        "log10 p: Values must be non-infinite and non-NAN"
    );
    max_value + if sum != 1.0 { jmath::log10(sum) } else { 0.0 }
}

/// The `refPseudocount` and `snpPseudocount` of `AlleleFrequencyCalculator.makeCalculator` with the
/// default `GenotypeCalculationArgumentCollection` (snp heterozygosity 1e-3, heterozygosity
/// standard deviation 0.01).
fn default_pseudocounts() -> (f64, f64) {
    static V: OnceLock<(f64, f64)> = OnceLock::new();
    *V.get_or_init(|| {
        const SNP_HETEROZYGOSITY: f64 = 1e-3;
        const HETEROZYGOSITY_STANDARD_DEVIATION: f64 = 0.01;
        let ref_pseudocount =
            SNP_HETEROZYGOSITY / jmath::pow(HETEROZYGOSITY_STANDARD_DEVIATION, 2.0);
        let snp_pseudocount = SNP_HETEROZYGOSITY * ref_pseudocount;
        (ref_pseudocount, snp_pseudocount)
    })
}

/// `AlleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(gls, true)` on the
/// default calculator (`GenotypingEngine.calculateSingleSampleRefVsAnyActiveStateProfileValue`):
/// the posterior probability that a biallelic genotype is non-ref, where `gls[n]` is the log10
/// likelihood of `n` alt copies. The calculation uses `gls.len() - 1` as the ploidy, as GATK does;
/// `ploidy` must agree with it.
///
/// Panics where GATK throws (`log10SumLog10` on NaN or `+inf` sums).
pub fn biallelic_non_ref_posterior(gls: &[f64], ploidy: usize) -> f64 {
    assert_eq!(
        gls.len(),
        ploidy + 1,
        "need ploidy + 1 genotype likelihoods"
    );
    if max_element_index(gls) == 0 {
        return 0.0;
    }
    let log10_unnormalized_posteriors: Vec<f64> = (0..=ploidy)
        .map(|n| gls[n] + posterior_prior_term(ploidy, n))
        .collect();
    if max_element_index(&log10_unnormalized_posteriors) == 0 {
        return 0.0;
    }
    // 1 - normalizeFromLog10ToLinearSpace(posteriors)[0]
    let log10_sum = log10_sum_log10(&log10_unnormalized_posteriors);
    1.0 - jmath::pow(10.0, log10_unnormalized_posteriors[0] - log10_sum)
}

/// htsjdk `GenotypeLikelihoods.fromLog10Likelihoods(gls).getAsPLs()`:
/// `(int) Math.round(Math.min(-10 * (GL - max), Integer.MAX_VALUE))`.
pub fn pls_from_log10(gls: &[f64]) -> Vec<i32> {
    let adjust = gls.iter().fold(f64::NEG_INFINITY, |a, &l| jmath::max(a, l));
    gls.iter()
        .map(|&gl| jmath::round(jmath::min(-10.0 * (gl - adjust), i32::MAX as f64)) as i32)
        .collect()
}

/// htsjdk `GenotypeLikelihoods.fromPLs(pls).getAsVector()`: `pl / -10.0`.
pub fn gls_from_pls(pls: &[i32]) -> Vec<f64> {
    pls.iter().map(|&pl| pl as f64 / -10.0).collect()
}

/// Commons Math 3.5 `Median` (`Percentile(50)`, `EstimationType.LEGACY`) of `sorted` (ascending,
/// no NaN): NaN for none, the value for one; otherwise `pos = 0.5 * (n + 1)` and, for
/// `1 <= pos < n`, `lower + (pos - floor(pos)) * (upper - lower)` with `lower`/`upper` the
/// values at 1-based ranks `floor(pos)` and `floor(pos) + 1` (`EstimationType.estimate`).
pub fn commons_median(sorted: &[f64]) -> f64 {
    commons_median_select(sorted.len() as u64, |k| sorted[k as usize])
}

/// [`commons_median`] of `n` values given by `select(k)`, the value of 0-based rank `k` in
/// ascending order (Commons Math's `KthSelector.select`).
pub(crate) fn commons_median_select(n: u64, mut select: impl FnMut(u64) -> f64) -> f64 {
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return select(0);
    }
    // LEGACY index(p, length): p * (length + 1) with p = 50 / 100d.
    let pos = 0.5 * (n as f64 + 1.0);
    let fpos = pos.floor();
    let int_pos = fpos as u64;
    let dif = pos - fpos;
    if pos < 1.0 {
        return select(0);
    }
    if pos >= n as f64 {
        return select(n - 1);
    }
    let lower = select(int_pos - 1);
    let upper = select(int_pos);
    lower + dif * (upper - lower)
}

// ---------------------------------------------------------------------------------------------
// Flow mode: the qual tables, errorProbToQual and Mutect2Engine.logLikelihoodRatio (the
// AdaptiveChainPruner's chain log odds)
// ---------------------------------------------------------------------------------------------

/// `QualityUtils.MAX_SAM_QUAL_SCORE` (htsjdk `SAMUtils.MAX_PHRED_SCORE`): `errorProbToQual`'s cap.
pub const MAX_SAM_QUAL_SCORE: u8 = 93;

/// `NaturalLogUtils.PHRED_TO_LOG_ERROR_PROB_FACTOR = -Math.log(10)/10`.
static PHRED_TO_LOG_ERROR_PROB_FACTOR: LazyLock<f64> = LazyLock::new(|| -jmath::log(10.0) / 10.0);

/// `NaturalLogUtils.LOG1MEXP_THRESHOLD = Math.log(0.5)`.
static LOG1MEXP_THRESHOLD: LazyLock<f64> = LazyLock::new(|| jmath::log(0.5));

/// `QualityUtils.qualToErrorProb(byte)` for qualities `0..=93`: the first 94 entries of
/// `qualToErrorProbCache`, built once as `QualityUtils`'s static block builds them,
/// `qualToErrorProb((double) i) = Math.pow(10.0, i / -10.0)`.
pub static QUAL_TO_ERROR_PROB: LazyLock<[f64; 94]> = LazyLock::new(|| {
    let mut t = [0.0; 94];
    for (i, p) in t.iter_mut().enumerate() {
        *p = jmath::pow(10.0, i as f64 / -10.0);
    }
    t
});

/// `NaturalLogUtils.qualToLogProb(byte)` for qualities `0..=93`: the first 94 entries of
/// `qualToLogProbCache`, built once as `NaturalLogUtils` builds them,
/// `log1mexp(qualToLogErrorProb((double) n))`. Entry 0 is `-inf`.
pub static QUAL_TO_LOG_PROB: LazyLock<[f64; 94]> = LazyLock::new(|| {
    let mut t = [0.0; 94];
    for (n, p) in t.iter_mut().enumerate() {
        *p = log1mexp(qual_to_log_error_prob(n as f64));
    }
    t
});

/// `NaturalLogUtils.qualToLogErrorProb(double)`: `qual * PHRED_TO_LOG_ERROR_PROB_FACTOR` (GATK
/// validates `qual >= 0.0`; every caller here passes a quality byte, which always is).
fn qual_to_log_error_prob(qual: f64) -> f64 {
    qual * *PHRED_TO_LOG_ERROR_PROB_FACTOR
}

/// `NaturalLogUtils.log1mexp(a)`: `log(1 - exp(a))` (Maechler 2012). NaN for `a > 0`, `-inf` at
/// 0, `Math.log1p(-Math.exp(a))` below `Math.log(0.5)`, `Math.log(-Math.expm1(a))` from there up
/// (qualities 1 to 3 take the `expm1` branch).
pub fn log1mexp(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a < *LOG1MEXP_THRESHOLD {
        jmath::log1p(-jmath::exp(a))
    } else {
        jmath::log(-jmath::expm1(a))
    }
}

/// `QualityUtils.boundQual(int, byte)`: `(byte) (Math.max(Math.min(qual, maxQual & 0xFF), 1) &
/// 0xFF)`.
pub fn bound_qual(q: i32, max: u8) -> u8 {
    q.min(i32::from(max)).max(1) as u8
}

/// `QualityUtils.errorProbToQual(double)` (`MAX_SAM_QUAL_SCORE` cap), as an unsigned byte:
/// `Utils.validateArg(MathUtils.isValidProbability(p))`, then
/// `boundQual((int) (double) Math.round(-10.0 * Math.log10(p)), 93)`. `p = 0` gives `+inf`,
/// which `Math.round` takes to `Long.MAX_VALUE` and the `(int)` cast saturates (Rust's `as`
/// saturates the same way, NaN to 0): qual 93.
///
/// Errors: `p` outside `[0, 1]` or NaN, with GATK's `IllegalArgumentException` message, as
/// [`HcError::Assembly`] (GATK reaches it from the `AdaptiveChainPruner`).
pub fn error_prob_to_qual(p: f64) -> Result<u8, HcError> {
    if !(0.0..=1.0).contains(&p) {
        return Err(HcError::Assembly(format!(
            "errorRate must be good probability but got {}",
            jformat::double_to_string(p)
        )));
    }
    let d = jmath::round(-10.0 * jmath::log10(p)) as f64;
    Ok(bound_qual(d as i32, MAX_SAM_QUAL_SCORE))
}

/// `MathUtils.fastBernoulliEntropy(p)`: the Pade approximation of the Bernoulli entropy,
/// `product * (11 + 33 * product) / (2 + 20 * product)` with `product = p * (1 - p)`.
pub fn fast_bernoulli_entropy(p: f64) -> f64 {
    let product = p * (1.0 - p);
    product * (11.0 + 33.0 * product) / (2.0 + 20.0 * product)
}

/// `MathUtils.digamma(int)`: GATK's `DigammaCache` stores exactly `Gamma.digamma(n)`, so the
/// cache only adds `IntToDoubleFunctionCache.get`'s argument check.
fn digamma_int(i: i32) -> Result<f64, HcError> {
    if i < 0 {
        return Err(HcError::Assembly(format!(
            "Cache doesn't apply to negative number {i}"
        )));
    }
    Ok(digamma(f64::from(i)))
}

/// `Mutect2Engine.logLikelihoodRatio(int refCount, int altCount, double errorProbability)`
/// (Mutect2Engine.java:655-658): `errorProbToQual(errorProbability)`, then the flat-prior
/// `logLikelihoodRatio(refCount, [qual], altCount)` (lines 621-647).
///
/// Errors: those of [`error_prob_to_qual`], and GATK's `DigammaCache` message for a negative
/// count.
pub fn log_likelihood_ratio(
    ref_count: i32,
    alt_count: i32,
    error_probability: f64,
) -> Result<f64, HcError> {
    let qual = error_prob_to_qual(error_probability)?;
    log_likelihood_ratio_quals(ref_count, &[qual], alt_count)
}

/// `Mutect2Engine.logLikelihoodRatio(nRef, altQuals, repeatFactor, Optional.empty())`
/// (Mutect2Engine.java:621-647), for qualities `0..=93` (`errorProbToQual`'s range).
fn log_likelihood_ratio_quals(
    n_ref: i32,
    alt_quals: &[u8],
    repeat_factor: i32,
) -> Result<f64, HcError> {
    let n_alt = repeat_factor.wrapping_mul(alt_quals.len() as i32);
    let n = n_ref.wrapping_add(n_alt);

    let f_tilde_ratio =
        fast_math::exp(digamma_int(n_ref.wrapping_add(1))? - digamma_int(n_alt.wrapping_add(1))?);

    let mut read_sum = 0.0;
    for &qual in alt_quals {
        let epsilon = QUAL_TO_ERROR_PROB[usize::from(qual)];
        let z_bar_alt = (1.0 - epsilon) / (1.0 - epsilon + epsilon * f_tilde_ratio);
        let log_epsilon = qual_to_log_error_prob(f64::from(qual));
        let log_one_minus_epsilon = QUAL_TO_LOG_PROB[usize::from(qual)];
        read_sum +=
            z_bar_alt * (log_one_minus_epsilon - log_epsilon) + fast_bernoulli_entropy(z_bar_alt);
    }

    let beta_entropy =
        -jmath::log(f64::from(n.wrapping_add(1))) - binomial_coefficient_log(n, n_alt);
    Ok(beta_entropy + read_sum * f64::from(repeat_factor))
}
