// Ported from GATK 4.6.2.0 GenotypeLikelihoodCalculator.java and IndependentSampleGenotypesModel.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods` as
//! `IndependentSampleGenotypesModel` calls it (normal mode: one sample, no FRD/DRAGEN).
//!
//! Per genotype: one distinct allele sums the allele's read log10 likelihoods; two distinct
//! alleles use `approximateLog10SumLog10` per read minus `readCount * log10(ploidy)`; more
//! distinct alleles (possible only for ploidy above 2 with more than 2 alleles) go through the
//! per-read rescaled linear-space path. All sums run left to right in GATK's order.

use rgatk_java::jmath;

use crate::error::HcError;
use crate::gatk_math::approximate_log10_sum_log10;
use crate::genotype_counts::{genotype_count, GenotypeAlleleCounts};
use crate::likelihoods::AlleleLikelihoods;

/// The log10 genotype likelihoods (VCF genotype order) of a `values[allele][read]` matrix.
pub fn compute_log10_genotype_likelihoods_from_rows(
    ploidy: usize,
    rows: &[Vec<f64>],
    read_count: usize,
) -> Result<Vec<f64>, HcError> {
    let allele_count = rows.len();
    let triallelic_possible = allele_count > 2 && ploidy > 2;

    // Rescaled non-log likelihoods and the correction (only for the multiallelic path).
    let rescaled: Option<(Vec<Vec<f64>>, f64)> = if triallelic_possible {
        Some(rescaled_non_log_likelihoods(rows, read_count))
    } else {
        None
    };
    let mut per_read_buffer = vec![0.0f64; if triallelic_possible { read_count } else { 0 }];

    let mut result = vec![0.0f64; genotype_count(ploidy, allele_count)?];
    for gac in GenotypeAlleleCounts::iterate(ploidy, allele_count)? {
        let component_count = gac.distinct_allele_count();
        let gi = gac.index();
        if component_count == 1 {
            // homozygous case: sum over reads of log P(read|A)
            let allele = gac.pairs()[0].0;
            let mut s = 0.0;
            for v in &rows[allele][..read_count] {
                s += v;
            }
            result[gi] = s;
        } else if component_count == 2 {
            let (a1, count1) = gac.pairs()[0];
            let (a2, _) = gac.pairs()[1];
            let l1 = &rows[a1];
            let l2 = &rows[a2];
            let log10_count1 = jmath::log10(count1 as f64);
            let log10_count2 = jmath::log10((ploidy - count1) as f64);
            let mut s = 0.0;
            for r in 0..read_count {
                s += approximate_log10_sum_log10(l1[r] + log10_count1, l2[r] + log10_count2);
            }
            result[gi] = s - read_count as f64 * jmath::log10(ploidy as f64);
        } else {
            let (resc, log10_rescaling) = rescaled
                .as_ref()
                .expect("more than two distinct alleles implies the multiallelic path");
            per_read_buffer.iter_mut().for_each(|v| *v = 0.0);
            gac.for_each_allele_index_and_count(|a, f| {
                for (b, x) in per_read_buffer.iter_mut().zip(&resc[a]) {
                    *b += f as f64 * x;
                }
            });
            let mut s = 0.0;
            for b in &per_read_buffer[..read_count] {
                s += jmath::log10(*b);
            }
            result[gi] = s - read_count as f64 * jmath::log10(ploidy as f64) + log10_rescaling;
        }
    }
    Ok(result)
}

/// `rescaledNonLogLikelihoods`: subtract each read's maximum (`FastMath.max`, NaN-propagating),
/// then `Math.pow(10, x)`; the correction is the sum of the maxima.
fn rescaled_non_log_likelihoods(rows: &[Vec<f64>], read_count: usize) -> (Vec<Vec<f64>>, f64) {
    let mut maxima = vec![f64::NEG_INFINITY; read_count];
    for row in rows {
        for r in 0..read_count {
            maxima[r] = jmath::max(maxima[r], row[r]);
        }
    }
    let mut data: Vec<Vec<f64>> = rows.iter().map(|row| row[..read_count].to_vec()).collect();
    for row in data.iter_mut() {
        for r in 0..read_count {
            row[r] -= maxima[r];
        }
    }
    let mut scale = 0.0;
    for m in &maxima {
        scale += m;
    }
    for row in data.iter_mut() {
        for v in row.iter_mut() {
            *v = jmath::pow(10.0, *v);
        }
    }
    (data, scale)
}

/// `GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods(ploidy, matrix)`: the log10
/// likelihood of every genotype (VCF order) given the sample's read likelihoods.
pub fn compute_log10_genotype_likelihoods<A>(
    ploidy: usize,
    matrix: &AlleleLikelihoods<A>,
) -> Result<Vec<f64>, HcError> {
    compute_log10_genotype_likelihoods_from_rows(ploidy, &matrix.values, matrix.evidence_count())
}
