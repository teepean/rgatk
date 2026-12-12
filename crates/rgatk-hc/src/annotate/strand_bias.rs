// Ported from GATK 4.6.2.0 StrandBiasBySample.java, StrandBiasTest.java, FisherStrand.java, StrandOddsRatio.java, FisherExactTest.java, QualityUtils.java and MathUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Strand bias: FORMAT SB (`StrandBiasBySample`, `-ERC GVCF`), INFO FS (`FisherStrand`) and SOR (`StrandOddsRatio`) from the 2x2 table of
//! reference/alternate reads by strand (`StrandBiasTest.getContingencyTable`), and the
//! whole-coverage table of flow mode's allele filtering (`getContingencyTableWrtAll`).

use rgatk_java::commons_math::distribution::HypergeometricDistribution;
use rgatk_java::jformat::format_fixed;
use rgatk_java::jmath;

use super::{err, is_called, is_variant};
use crate::af_calculator::log10_sum_log10;
use crate::error::HcError;
use crate::likelihoods::{AlleleLikelihoods, ReferenceFlag};
use crate::read_order::is_reverse;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

/// FORMAT `SB`.
pub const STRAND_BIAS_BY_SAMPLE_KEY: &str = "SB";
pub const FISHER_STRAND_KEY: &str = "FS";
pub const STRAND_ODDS_RATIO_KEY: &str = "SOR";
/// `FisherStrand.MIN_PVALUE`.
pub const MIN_PVALUE: f64 = 1e-320;
const FS_MIN_COUNT: i32 = 2;
const SOR_MIN_COUNT: i32 = 0;
/// `FisherStrand.TARGET_TABLE_SIZE`.
const TARGET_TABLE_SIZE: f64 = 200.0;
/// `FisherExactTest.REL_ERR = 1 - 10e-7`.
const REL_ERR: f64 = 1.0 - 10e-7;
const SOR_PSEUDOCOUNT: f64 = 1.0;

/// A 2x2 table: `[ref, alt][forward, reverse]`.
pub type Table = [[i32; 2]; 2];

/// `getContingencyTable(likelihoods, vc, minCount)` for the one sample: every read whose best
/// allele over **all** the likelihood alleles (ties towards the reference) is informative and is
/// the call's reference (bases only) or one of its alternates adds one to its strand's cell; the
/// sample's table counts only when its total exceeds `min_count`.
pub fn contingency_table(
    likelihoods: &AlleleLikelihoods<Allele>,
    vc: &VariantContext,
    min_count: i32,
) -> Table {
    let reference = vc.reference();
    let alts = vc.alternate_alleles();
    let mut sample = [0i32; 4];
    for ba in likelihoods.best_alleles_breaking_ties_ref() {
        if !ba.is_informative() {
            continue;
        }
        let Some(a) = ba.allele else { continue };
        let allele = &likelihoods.alleles[a];
        let matches_ref = allele.equals_ignore_ref_state(reference);
        let matches_alt = alts.contains(allele);
        if matches_ref || matches_alt {
            let offset = if matches_ref { 0 } else { 2 };
            let forward = !is_reverse(&likelihoods.evidence[ba.evidence]);
            sample[offset + if forward { 0 } else { 1 }] += 1;
        }
    }
    let mut table = [[0i32; 2]; 2];
    if sample[0] + sample[1] + sample[2] + sample[3] > min_count {
        table[0][0] += sample[0];
        table[0][1] += sample[1];
        table[1][0] += sample[2];
        table[1][1] += sample[3];
    }
    table
}

/// `getContingencyTableWrtAll(likelihoods, notAllele, [alt], minCount)` (StrandBiasTest.java:151-233)
/// for the one sample, as flow mode's allele filtering calls it: every read whose best allele
/// (ties towards the reference-flagged alleles, `bestAllelesBreakingTies`) is informative and is
/// `not_allele` (row 0) or `alt` (row 1) adds one to its strand's cell; the sample's table counts
/// only when its total exceeds `min_count`; then row 1 is added into row 0, so row 0 holds every
/// counted read.
pub fn contingency_table_wrt_all<A: ReferenceFlag>(
    likelihoods: &AlleleLikelihoods<A>,
    not_allele: usize,
    alt: usize,
    min_count: i32,
) -> Table {
    let mut sample = [0i32; 4];
    let best =
        likelihoods.best_alleles_breaking_ties(|_, a| if a.is_reference() { 1.0 } else { 0.0 });
    for ba in best {
        if !ba.is_informative() {
            continue;
        }
        let Some(a) = ba.allele else { continue };
        let matches_ref = a == not_allele;
        if matches_ref || a == alt {
            let offset = if matches_ref { 0 } else { 2 };
            let forward = !is_reverse(&likelihoods.evidence[ba.evidence]);
            let cell = &mut sample[offset + if forward { 0 } else { 1 }];
            *cell = cell.wrapping_add(1);
        }
    }
    let mut table = [[0i32; 2]; 2];
    let total = sample[0]
        .wrapping_add(sample[1])
        .wrapping_add(sample[2])
        .wrapping_add(sample[3]);
    if total > min_count {
        table[0][0] = sample[0];
        table[0][1] = sample[1];
        table[1][0] = sample[2];
        table[1][1] = sample[3];
    }
    let [ref_row, alt_row] = &mut table;
    for (r, a) in ref_row.iter_mut().zip(alt_row.iter()) {
        *r = r.wrapping_add(*a);
    }
    table
}

/// `FisherStrand.normalizeContingencyTable`: a table summing to more than 400 is scaled to sum to
/// at most 200 by `(int) (cell / (sum / 200.0))`; the sum overflowing `int` is GATK's
/// `ArithmeticException`.
pub fn normalize_contingency_table(t: &Table) -> Result<Table, HcError> {
    let overflow = || err("integer overflow");
    let sum = t[0][0]
        .checked_add(t[0][1])
        .and_then(|s| s.checked_add(t[1][0]))
        .and_then(|s| s.checked_add(t[1][1]))
        .ok_or_else(overflow)?;
    if f64::from(sum) <= TARGET_TABLE_SIZE * 2.0 {
        return Ok(*t);
    }
    let norm = f64::from(sum) / TARGET_TABLE_SIZE;
    let cell = |x: i32| (f64::from(x) / norm) as i32;
    Ok([
        [cell(t[0][0]), cell(t[0][1])],
        [cell(t[1][0]), cell(t[1][1])],
    ])
}

/// `MathUtils.LOG10_E = Math.log10(Math.E)`.
fn log10_e() -> f64 {
    jmath::log10(std::f64::consts::E)
}

/// `FisherExactTest.twoSidedPValue(table)` (R's `fisher.test`): over the hypergeometric support,
/// the sum of the probabilities no greater than the observed one (relative tolerance `1e-6` in
/// log space), as `10^log10SumLog10` of `ln * LOG10_E`, at most 1; 1 when the support has one
/// value.
pub fn fisher_two_sided_p_value(x: &Table) -> Result<f64, HcError> {
    let m = x[0][0].wrapping_add(x[0][1]);
    let n = x[1][0].wrapping_add(x[1][1]);
    let k = x[0][0].wrapping_add(x[1][0]);
    let lo = 0.max(k.wrapping_sub(n));
    let hi = k.min(m);
    if hi + 1 - lo <= 1 {
        return Ok(1.0);
    }
    let dist = HypergeometricDistribution::new(m.wrapping_add(n), m, k);
    let logds: Vec<f64> = (lo..=hi).map(|i| dist.log_probability(i)).collect();
    let threshold = logds[(x[0][0] - lo) as usize] * REL_ERR;
    let log10_e = log10_e();
    let log10ds: Vec<f64> = logds
        .iter()
        .filter(|&&d| d <= threshold)
        .map(|&d| d * log10_e)
        .collect();
    let p = jmath::pow(10.0, log10_sum_log10(&log10ds)?);
    Ok(jmath::min(p, 1.0))
}

/// `FisherStrand.pValueForContingencyTable`: normalise, then the two-sided p-value.
pub fn p_value_for_contingency_table(t: &Table) -> Result<f64, HcError> {
    fisher_two_sided_p_value(&normalize_contingency_table(t)?)
}

/// `QualityUtils.phredScaleErrorRate(x)` = `phredScaleLog10ErrorRate(Math.log10(x))`:
/// `abs(-10 * max(log10, log10(Double.MIN_VALUE)))`; a log10 above 0 (or NaN) is GATK's
/// `IllegalArgumentException`.
#[allow(clippy::neg_cmp_op_on_partial_ord)] // the Java test: NaN fails it
pub fn phred_scale_error_rate(error_rate: f64) -> Result<f64, HcError> {
    let log10 = jmath::log10(error_rate);
    if !(log10 <= 0.0) {
        return Err(err(format!(
            "errorRateLog10 must be good probability but got {log10}"
        )));
    }
    let min_log10_scaled_qual = jmath::log10(f64::from_bits(1));
    Ok((-10.0 * jmath::max(log10, min_log10_scaled_qual)).abs())
}

/// `FisherStrand.makeValueObjectForAnnotation(pValue)`:
/// `String.format("%.3f", phredScaleErrorRate(Math.max(pValue, 1e-320)))`.
pub fn fisher_strand_value(p_value: f64) -> Result<String, HcError> {
    Ok(format_fixed(
        phred_scale_error_rate(jmath::max(p_value, MIN_PVALUE))?,
        3,
    ))
}

/// `StrandOddsRatio.calculateSOR(table)`: with every cell + 1,
/// `ln(t00/t01 * t11/t10 + t01/t00 * t10/t11) + ln(min/max of the ref row) - ln(min/max of the
/// alt row)`.
pub fn calculate_sor(t: &Table) -> f64 {
    let t00 = f64::from(t[0][0]) + SOR_PSEUDOCOUNT;
    let t01 = f64::from(t[0][1]) + SOR_PSEUDOCOUNT;
    let t11 = f64::from(t[1][1]) + SOR_PSEUDOCOUNT;
    let t10 = f64::from(t[1][0]) + SOR_PSEUDOCOUNT;
    let ratio = (t00 / t01) * (t11 / t10) + (t01 / t00) * (t10 / t11);
    let ref_ratio = jmath::min(t00, t01) / jmath::max(t00, t01);
    let alt_ratio = jmath::min(t10, t11) / jmath::max(t10, t11);
    jmath::log(ratio) + jmath::log(ref_ratio) - jmath::log(alt_ratio)
}

/// `StrandOddsRatio.formattedValue`: `String.format("%.3f", sor)`.
pub fn sor_value(sor: f64) -> String {
    format_fixed(sor, 3)
}

/// `FisherStrand.annotate` (the likelihood branch: HaplotypeCaller genotypes carry no SB):
/// absent for a call without alternates; the table needs more than 2 reads.
pub fn fisher_strand(
    vc: &VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
) -> Result<Option<InfoValue>, HcError> {
    if !is_variant(vc) {
        return Ok(None);
    }
    let table = contingency_table(likelihoods, vc, FS_MIN_COUNT);
    let p = p_value_for_contingency_table(&table)?;
    Ok(Some(InfoValue::Str(fisher_strand_value(p)?)))
}

/// `StrandOddsRatio.annotate`: absent for a call without alternates; any table counts.
pub fn strand_odds_ratio(
    vc: &VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
) -> Option<InfoValue> {
    if !is_variant(vc) {
        return None;
    }
    let table = contingency_table(likelihoods, vc, SOR_MIN_COUNT);
    Some(InfoValue::Str(sor_value(calculate_sor(&table))))
}

/// `StrandBiasTest.getContingencyTableFromSB` for the one sample: the genotype's `SB`
/// (`[refF, refR, altF, altR]`) counts only when its sum exceeds `min_count`.
pub fn table_from_sb(sb: &[i32], min_count: i32) -> Table {
    let mut table = [[0i32; 2]; 2];
    if sb.len() < 4 {
        return table;
    }
    let sum = sb[..4].iter().fold(0i32, |a, &x| a.wrapping_add(x));
    if sum > min_count {
        table[0][0] = sb[0];
        table[0][1] = sb[1];
        table[1][0] = sb[2];
        table[1][1] = sb[3];
    }
    table
}

/// `FisherStrand.annotate` from the genotype's FORMAT `SB` (GenotypeGVCFs, no likelihoods): absent
/// without alternates or without `SB`; the table needs more than 2 reads.
pub fn fisher_strand_from_sb(vc: &VariantContext) -> Result<Option<InfoValue>, HcError> {
    let Some(sb) = vc.genotype.as_ref().and_then(|g| g.sb.as_ref()) else {
        return Ok(None);
    };
    if !is_variant(vc) {
        return Ok(None);
    }
    let table = table_from_sb(sb, FS_MIN_COUNT);
    let p = p_value_for_contingency_table(&table)?;
    Ok(Some(InfoValue::Str(fisher_strand_value(p)?)))
}

/// `StrandOddsRatio.annotate` from the genotype's FORMAT `SB`: absent without alternates or
/// without `SB`; any table counts.
pub fn strand_odds_ratio_from_sb(vc: &VariantContext) -> Option<InfoValue> {
    let sb = vc.genotype.as_ref().and_then(|g| g.sb.as_ref())?;
    if !is_variant(vc) {
        return None;
    }
    let table = table_from_sb(sb, SOR_MIN_COUNT);
    Some(InfoValue::Str(sor_value(calculate_sor(&table))))
}

/// `StrandBiasBySample.annotate`: for a called genotype, `getContingencyTable(likelihoods, vc, 0,
/// [sample])` flattened `[0][0], [0][1], [1][0], [1][1]`; nothing for a genotype that is not
/// called. A `<NON_REF>` alternate allele never matches a read's best allele.
pub fn strand_bias_by_sample(
    vc: &VariantContext,
    g: &Genotype,
    likelihoods: &AlleleLikelihoods<Allele>,
) -> Option<Vec<i32>> {
    if !is_called(g) {
        return None;
    }
    let t = contingency_table(likelihoods, vc, 0);
    Some(vec![t[0][0], t[0][1], t[1][0], t[1][1]])
}
