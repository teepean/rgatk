// Ported from GATK 4.6.2.0 QualByDepth.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `QualByDepth`: INFO QD, the call's QUAL over the depth of its variant genotypes, with GATK's
//! random fix-up of values ≥ 35.

use rgatk_java::jformat::format_fixed;
use rgatk_java::random::JavaRandom;

use super::{genotype_type, GenotypeType};
use crate::likelihoods::AlleleLikelihoods;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

pub const QUAL_BY_DEPTH_KEY: &str = "QD";
/// `QualByDepth.MAX_QD_BEFORE_FIXING`.
pub const MAX_QD_BEFORE_FIXING: f64 = 35.0;
/// `QualByDepth.IDEAL_HIGH_QD`.
pub const IDEAL_HIGH_QD: f64 = 30.0;
const JITTER_SIGMA: f64 = 3.0;

/// `fixTooHighQD(QD)`: `QD` when below 35, else `30 + nextGaussian() * 3` from the run's
/// generator (`Utils.getRandomGenerator()`). NaN is not below 35, so it draws too.
pub fn fix_too_high_qd(qd: f64, rng: &mut JavaRandom) -> f64 {
    if qd < MAX_QD_BEFORE_FIXING {
        qd
    } else {
        IDEAL_HIGH_QD + rng.next_gaussian() * JITTER_SIGMA
    }
}

/// `getDepth(genotypes, likelihoods)` for the one genotype: a het or hom-var genotype adds its
/// AD total when non-zero (and to the AD-restricted depth when the non-reference part exceeds 1),
/// otherwise the likelihoods' evidence count; the AD-restricted depth wins when positive.
pub fn depth(g: &Genotype, likelihoods: &AlleleLikelihoods<Allele>) -> i32 {
    let mut depth = 0i32;
    let mut ad_restricted = 0i32;
    if matches!(genotype_type(g), GenotypeType::Het | GenotypeType::HomVar) {
        let mut counted = false;
        if let Some(ad) = &g.ad {
            // (int) MathUtils.sum(int[]), a long sum
            let total = ad.iter().map(|&x| i64::from(x)).sum::<i64>() as i32;
            if total != 0 {
                if total.wrapping_sub(ad[0]) > 1 {
                    ad_restricted = ad_restricted.wrapping_add(total);
                }
                depth = depth.wrapping_add(total);
                counted = true;
            }
        }
        if !counted {
            depth = depth.wrapping_add(likelihoods.evidence_count() as i32);
        }
    }
    if ad_restricted > 0 {
        depth = ad_restricted;
    }
    depth
}

/// `QualByDepth.annotate`: absent without QUAL, without a genotype or at depth 0; else
/// `String.format("%.2f", fixTooHighQD(qual / depth))` with `qual = -10 * log10PError`.
///
/// `vc.qual` is htsjdk's `getPhredScaledQual()` (`log10PError * -10 + 0.0`), equal to
/// `-10.0 * log10PError` bit for bit except that a QUAL of `+0.0` came from `log10PError` `+0.0`
/// (calling adds `0.0` to it), for which GATK's product is `-0.0`.
pub fn qual_by_depth(
    vc: &VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
    rng: &mut JavaRandom,
) -> Option<InfoValue> {
    let q = vc.qual?;
    let g = vc.genotype.as_ref()?;
    let depth = depth(g, likelihoods);
    if depth == 0 {
        return None;
    }
    let qual = if q == 0.0 { -0.0 } else { q };
    let qd = fix_too_high_qd(qual / depth as f64, rng);
    Some(InfoValue::Str(format_fixed(qd, 2)))
}
