// Ported from GATK 4.6.2.0 DRAGENGenotypesModel.java, GenotypeLikelihoodCalculatorDRAGEN.java, DRAGENMappingQualityReadTransformer.java and ReadUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Flow mode's genotype likelihoods: `DRAGENGenotypesModel(applyBQD = false, applyFRD = true,
//! allelePadding = 2, maxEffectiveDepthAdjustment = 0, dragstrParams = null)`, the model
//! `HaplotypeCallerGenotypingEngine` picks under `--apply-frd` (HCGE:76-78), for one sample.
//!
//! 1. **Read containers** (DGM:98-128). Every genotyping read, with its index in the matrix, and
//!    every read of the **shared** filtered evidence as it stands at this moment (index −1: the
//!    disqualified reads, see [`crate::likelihoods`]), each with its offset: the read index of
//!    `variant_offset` (`getReadIndexForReferenceCoordinate` from the soft start; −1 when not
//!    found). They go into a forward and a reverse list by strand.
//! 2. **Sorts** (DGM:127-128, 256-295). Each list is sorted stably (`List.sort`) by its feather
//!    end, descending, then by the base quality at the offset, ascending (0 at offset −1, the
//!    signed byte otherwise), with GATK's `int` subtraction comparators (wrapping here as Java's
//!    `int` does). Forward: `(softStart − unclippedStart) + offset`; reverse: `(unclippedEnd −
//!    softEnd) + (length − offset)`. The FRD list is the forward list, then the reverse one: that
//!    is the order of every FRD sum.
//! 3. **Baseline** (DGM:135): [`compute_log10_genotype_likelihoods`], then every genotype raised
//!    to the FRD value with Java `Math.max` (DGM:164-173).
//! 4. **FRD** (GLCD:221-303). For every foreign allele `f`, the reference included: each
//!    container's `pf = phredMQ(MQ) * -0.1 + adj` (`adj` 0 for the reference, else `34.77 *
//!    -0.1`: no DRAGstr, so the SNP and indel priors are both 34.77); the critical values are
//!    the distinct `pf` sorted ascending (`HashSet<Double>`, `Double::compareTo`). For every
//!    other allele `g`, the homozygous genotype `g…g` gets the best of three strand models
//!    (forward, reverse, both; strict `<`, forward first) and is raised to it with `Math.max`.
//! 5. **Strand model** (GLCD:318-400): over the critical values in order, `beta = min(Σ ratio /
//!    count, 0.5)` with Java `Math.min` (`0/0` is NaN when no scored read matches the strand,
//!    and is never consumed: the second loop then uses no `beta`), then `t + Σ` of the per-read
//!    terms; the maximum with strict `>`. Disqualified reads set critical values but are never
//!    scored. No reads at all give −∞.
//!
//! Every sum runs left to right in container order, in `f64`, without fused multiply-add.

use std::sync::Arc;

use rgatk_java::jcompare::double_compare;
use rgatk_java::jmath;

use crate::error::HcError;
use crate::gatk_math::approximate_log10_sum_log10;
use crate::genotype_counts::{allele_counts_to_index, genotype_count};
use crate::genotype_likelihoods::compute_log10_genotype_likelihoods;
use crate::likelihoods::AlleleLikelihoods;
use crate::read_order::{
    is_reverse, read_index_for_ref, soft_end, soft_start, unclipped_end, unclipped_start,
};
use crate::reads::HcRead;
use crate::variant::Allele;

/// `DRAGENGenotypesModel.FLAT_SNP_HET_PRIOR`: the SNP het prior, and the indel one without
/// DRAGstr (`api`, DGM:76-88).
pub const FLAT_SNP_HET_PRIOR: f64 = 34.77;

/// `DragenReadContainer`'s `indexInLikelihoodsObject` of a disqualified read.
const DISQUALIFIED: i32 = -1;

/// `DRAGENMappingQualityReadTransformer.mQTableX` / `mQTableY`.
const MQ_TABLE_X: [i32; 6] = [0, 30, 60, 100, 200, 256];
const MQ_TABLE_Y: [i32; 6] = [0, 30, 40, 45, 50, 50];

/// `DRAGENMappingQualityReadTransformer.mapMappingQualityToPhredLikelihoodScore(mq)`
/// (DRAGENMappingQualityReadTransformer.java:30-40): piecewise linear on the table, `1.0 *
/// (int) / (int)` then `int + double * int`. Every `u8` is in the table (GATK throws only above
/// 256).
pub fn phred_mq(mq: u8) -> f64 {
    let val = i32::from(mq);
    for i in 1..MQ_TABLE_X.len() {
        if val <= MQ_TABLE_X[i] {
            let xfactor = 1.0 * f64::from(val - MQ_TABLE_X[i - 1])
                / f64::from(MQ_TABLE_X[i] - MQ_TABLE_X[i - 1]);
            return f64::from(MQ_TABLE_Y[i - 1])
                + xfactor * f64::from(MQ_TABLE_Y[i] - MQ_TABLE_Y[i - 1]);
        }
    }
    unreachable!("an u8 mapping quality is at most 255, within the table")
}

/// `DRAGENGenotypesModel.DragenReadContainer`: a read, the offset of the variant in it, its
/// index in the likelihoods (−1 for a disqualified read) and, while FRD runs, its `pf`.
struct Container {
    read: Arc<HcRead>,
    index: i32,
    reverse: bool,
    /// The sort's base quality: `hasValidBaseQuality() ? getBaseQuality() : 0`, the quality a
    /// signed byte; `Err` with GATK's message when the offset is past the qualities (GATK throws
    /// only when a comparison reaches it).
    bq: Result<i32, String>,
    forward_feather_end: i32,
    reverse_feather_end: i32,
    phred_pf: f64,
}

impl Container {
    fn new(read: &Arc<HcRead>, variant_offset: i32, index: i32) -> Self {
        let r = &**read;
        // getReadIndexForReferenceCoordinate(read, variantOffset).getLeft()
        let offset = read_index_for_ref(r, variant_offset).map_or(-1, |(i, _)| i);
        let length = r.bases.len() as i32;
        let bq = if offset == -1 {
            Ok(0)
        } else {
            // GATKRead.getBaseQuality(offset): a byte array read
            match usize::try_from(offset).ok().and_then(|o| r.quals.get(o)) {
                Some(&q) => Ok(i32::from(q as i8)),
                None => Err(format!(
                    "java.lang.ArrayIndexOutOfBoundsException: Index {offset} out of bounds for length {}",
                    r.quals.len()
                )),
            }
        };
        let forward_feather_end = soft_start(r)
            .wrapping_sub(unclipped_start(r))
            .wrapping_add(offset);
        let reverse_feather_end = unclipped_end(r)
            .wrapping_sub(soft_end(r))
            .wrapping_add(length.wrapping_sub(offset));
        Container {
            read: Arc::clone(read),
            index,
            reverse: is_reverse(r),
            bq,
            forward_feather_end,
            reverse_feather_end,
            phred_pf: 0.0,
        }
    }

    fn is_disqualified(&self) -> bool {
        self.index == DISQUALIFIED
    }
}

/// GATK's comparator result `diffVal` (an `int`): `read2.featherEnd - read1.featherEnd`, then on
/// zero `bq1 - bq2`, as a sort order (negative = `a` first).
fn feather_order(a_end: i32, b_end: i32, a_bq: i32, b_bq: i32) -> std::cmp::Ordering {
    let mut diff = b_end.wrapping_sub(a_end);
    if diff == 0 {
        diff = a_bq.wrapping_sub(b_bq);
    }
    diff.cmp(&0)
}

/// `strand.sort(new ReadFeatherEnd…Comparator())`: a stable sort by `feather_end` with GATK's
/// comparator. A container whose base quality cannot be read throws in GATK exactly when the
/// sort compares it on a feather-end tie, which any comparison sort does iff another container
/// of the list has its feather end: that is GATK's exception.
fn sort_by_feather_end(
    list: &mut [Container],
    feather_end: impl Fn(&Container) -> i32,
) -> Result<(), HcError> {
    for (i, c) in list.iter().enumerate() {
        if let Err(e) = &c.bq {
            let end = feather_end(c);
            if list
                .iter()
                .enumerate()
                .any(|(j, o)| j != i && feather_end(o) == end)
            {
                return Err(HcError::Flow(e.clone()));
            }
        }
    }
    let bq = |c: &Container| *c.bq.as_ref().unwrap_or(&0);
    list.sort_by(|a, b| feather_order(feather_end(a), feather_end(b), bq(a), bq(b)));
    Ok(())
}

/// The likelihood row of allele `a` for a scored container.
fn row_value(likelihoods: &AlleleLikelihoods<Allele>, allele: usize, c: &Container) -> f64 {
    likelihoods.get(allele, c.index as usize)
}

/// `computeFRDModelForStrandData` (GLCD:318-400): the best `LPsi` over the critical values for
/// the homozygous allele `g` and the foreign allele `f`, on the scored containers matching
/// `pred`. GATK also returns the `pf` used; with `maxEffectiveDepthAdjustment` 0 it is unused.
fn frd_model_for_strand(
    likelihoods: &AlleleLikelihoods<Allele>,
    g: usize,
    f: usize,
    containers: &[Container],
    pred: impl Fn(&Container) -> bool,
    critical: &[f64],
) -> f64 {
    if containers.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut max_lpspi = f64::NEG_INFINITY;
    for &t in critical {
        let mut ratio = 0.0f64;
        let mut denom = 0.0f64;
        let mut local_max = f64::NEG_INFINITY;
        for c in containers {
            if c.is_disqualified() {
                continue;
            }
            if pred(c) {
                let lpd_f = if c.phred_pf + 0.0000001 <= t {
                    f64::NEG_INFINITY
                } else {
                    row_value(likelihoods, f, c)
                };
                let lp_gt = row_value(likelihoods, g, c);
                ratio += jmath::pow(10.0, lpd_f - approximate_log10_sum_log10(lpd_f, lp_gt));
                denom += 1.0;
            }
        }
        // 0/0 is NaN when no scored read matches; it is never consumed below
        let beta = jmath::min(ratio / denom, 0.5);
        let log10_beta = jmath::log10(beta);
        let log10_not_beta = jmath::log10(1.0 - beta);
        let mut cumulative = 0.0f64;
        for c in containers {
            if c.is_disqualified() {
                continue;
            }
            let lg = row_value(likelihoods, g, c);
            if pred(c) {
                let lpd_f = if c.phred_pf + 0.0000001 <= t {
                    f64::NEG_INFINITY
                } else {
                    row_value(likelihoods, f, c)
                };
                cumulative += approximate_log10_sum_log10(log10_beta + lpd_f, log10_not_beta + lg);
            } else {
                cumulative += lg;
            }
        }
        let lpsi = t + cumulative;
        local_max = jmath::max(local_max, lpsi);
        if local_max > max_lpspi {
            max_lpspi = jmath::max(max_lpspi, local_max);
        }
    }
    max_lpspi
}

/// `computeCriticalValues` (GLCD:411-445): sets every container's `pf` and returns the distinct
/// values (`Double.equals`: raw bits, NaN folded) sorted by `Double::compareTo`.
fn critical_values(containers: &mut [Container], prior_adjustment: f64) -> Vec<f64> {
    let mut values: Vec<f64> = Vec::with_capacity(containers.len());
    for c in containers.iter_mut() {
        let v = phred_mq(c.read.mapq) * -0.1 + prior_adjustment;
        c.phred_pf = v;
        values.push(v);
    }
    values.sort_by(|a, b| double_compare(*a, *b));
    values.dedup_by(|a, b| double_compare(*a, *b) == std::cmp::Ordering::Equal);
    values
}

/// `calculateFRDLikelihoods` (GLCD:221-303) with `maxEffectiveDepthForHetAdjustment` 0: −∞ but
/// for the homozygous genotypes FRD reaches.
fn frd_likelihoods(
    ploidy: usize,
    likelihoods: &AlleleLikelihoods<Allele>,
    containers: &mut [Container],
) -> Result<Vec<f64>, HcError> {
    let allele_count = likelihoods.number_of_alleles();
    let mut out = vec![f64::NEG_INFINITY; genotype_count(ploidy, allele_count)?];
    for f in 0..allele_count {
        // isIndel picks the indel prior or the SNP one; both are FLAT_SNP_HET_PRIOR here
        let adjustment = if f == 0 {
            0.0
        } else {
            FLAT_SNP_HET_PRIOR * -0.1
        };
        let critical = critical_values(containers, adjustment);
        for g in 0..allele_count {
            if g == f {
                continue;
            }
            let index_for_gt = allele_counts_to_index(&[g, ploidy])?;
            let forward =
                frd_model_for_strand(likelihoods, g, f, containers, |c| !c.reverse, &critical);
            let reverse =
                frd_model_for_strand(likelihoods, g, f, containers, |c| c.reverse, &critical);
            let both = frd_model_for_strand(likelihoods, g, f, containers, |_| true, &critical);
            let mut best = forward;
            if best < reverse {
                best = reverse;
            }
            if best < both {
                best = both;
            }
            out[index_for_gt] = jmath::max(out[index_for_gt], best);
        }
    }
    Ok(out)
}

/// The log10 genotype likelihoods (VCF genotype order) of one event under flow mode's
/// `DRAGENGenotypesModel` with FRD (see the module documentation). `likelihoods` is the event's
/// marginalised, retained likelihoods (its filtered evidence the region's shared list as it
/// stands); `variant_offset` is `getVariantCallingSubsetApplied().getStart() + allelePadding`
/// (the widened site's start plus 2).
pub fn dragen_log10_genotype_likelihoods(
    ploidy: usize,
    likelihoods: &AlleleLikelihoods<Allele>,
    variant_offset: i32,
) -> Result<Vec<f64>, HcError> {
    let mut forward: Vec<Container> = Vec::new();
    let mut reverse: Vec<Container> = Vec::new();
    let scored = likelihoods
        .evidence
        .iter()
        .enumerate()
        .map(|(i, read)| Container::new(read, variant_offset, i as i32));
    let filtered = likelihoods.filtered_evidence();
    let disqualified = filtered
        .iter()
        .map(|read| Container::new(read, variant_offset, DISQUALIFIED));
    for c in scored.chain(disqualified) {
        if c.reverse {
            reverse.push(c);
        } else {
            forward.push(c);
        }
    }
    sort_by_feather_end(&mut forward, |c| c.forward_feather_end)?;
    sort_by_feather_end(&mut reverse, |c| c.reverse_feather_end)?;

    let mut gls = compute_log10_genotype_likelihoods(ploidy, likelihoods)?;
    let mut containers = forward;
    containers.append(&mut reverse);
    let frd = frd_likelihoods(ploidy, likelihoods, &mut containers)?;
    if gls.len() != frd.len() {
        return Err(HcError::Genotyping(
            "Baseline likelihoods table mismatches in length to FRD likelihoods tabble".into(),
        ));
    }
    for (gl, f) in gls.iter_mut().zip(&frd) {
        *gl = jmath::max(*gl, *f);
    }
    Ok(gls)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn feather_order_is_gatk_subtraction() {
        use std::cmp::Ordering::*;
        // descending feather end
        assert_eq!(feather_order(5, 3, 0, 0), Less);
        assert_eq!(feather_order(3, 5, 0, 0), Greater);
        // ascending BQ on a tie
        assert_eq!(feather_order(4, 4, 10, 20), Less);
        assert_eq!(feather_order(4, 4, -56, 20), Less);
        assert_eq!(feather_order(4, 4, 7, 7), Equal);
        // int overflow wraps as Java's does
        assert_eq!(feather_order(i32::MIN, 1, 0, 0), Less);
    }
}
