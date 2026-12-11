// Ported from GATK 4.6.2.0 QualByDepth.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `QualByDepth`: INFO QD, the call's QUAL over the depth of its variant genotypes, with GATK's
//! random fix-up of values ≥ 35.
//!
//! Split in two for the stages of `call_region`: [`qd_value`] (everything but the draw, a pure
//! function of the call) and [`QdValue::resolve`] (`fixTooHighQD` and the formatting, drawing
//! from the run's generator in the ordered stage).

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
        draw_high_qd(rng)
    }
}

/// The `else` branch of `fixTooHighQD`: `30 + nextGaussian() * 3`.
fn draw_high_qd(rng: &mut JavaRandom) -> f64 {
    IDEAL_HIGH_QD + rng.next_gaussian() * JITTER_SIGMA
}

/// A call's QD before `fixTooHighQD`'s draw.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum QdValue {
    /// No QD key: `QualByDepth` writes nothing (no QUAL, no genotype, depth 0), or `-AX
    /// QualByDepth`.
    None,
    /// QD below 35: written as is.
    Fixed(f64),
    /// QD ≥ 35 or NaN: `fixTooHighQD` replaces it with a draw.
    NeedsFixup,
}

impl QdValue {
    /// The raw QD `qd` as `fixTooHighQD` will treat it.
    pub fn of(qd: f64) -> QdValue {
        if qd < MAX_QD_BEFORE_FIXING {
            QdValue::Fixed(qd)
        } else {
            QdValue::NeedsFixup
        }
    }

    /// The INFO value GATK writes: `String.format("%.2f", fixTooHighQD(QD))`, drawing one
    /// `nextGaussian` from `rng` for [`QdValue::NeedsFixup`].
    pub fn resolve(self, rng: &mut JavaRandom) -> Option<InfoValue> {
        let qd = match self {
            QdValue::None => return None,
            QdValue::Fixed(qd) => qd,
            QdValue::NeedsFixup => draw_high_qd(rng),
        };
        Some(InfoValue::Str(format_fixed(qd, 2)))
    }
}

/// `getDepth(genotypes, likelihoods)` for the one genotype: a het or hom-var genotype adds its
/// AD total when non-zero (and to the AD-restricted depth when the non-reference part exceeds 1),
/// otherwise `fallback()`; the AD-restricted depth wins when positive.
fn depth_with(g: &Genotype, fallback: impl FnOnce() -> i32) -> i32 {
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
            depth = depth.wrapping_add(fallback());
        }
    }
    if ad_restricted > 0 {
        depth = ad_restricted;
    }
    depth
}

/// `getDepth` with the likelihoods: the fallback is the likelihoods' evidence count.
pub fn depth(g: &Genotype, likelihoods: &AlleleLikelihoods<Allele>) -> i32 {
    depth_with(g, || likelihoods.evidence_count() as i32)
}

/// `getDepth` with `likelihoods == null` (GenotypeGVCFs): the fallback is FORMAT DP, 0 when absent.
pub fn depth_without_likelihoods(g: &Genotype) -> i32 {
    depth_with(g, || g.dp.unwrap_or(0))
}

/// `QualByDepth.annotate` up to `fixTooHighQD`: [`QdValue::None`] without QUAL, without a
/// genotype or at depth 0; else `qual / depth` with `qual = -10 * log10PError`.
///
/// `vc.qual` is htsjdk's `getPhredScaledQual()` (`log10PError * -10 + 0.0`), equal to
/// `-10.0 * log10PError` bit for bit except that a QUAL of `+0.0` came from `log10PError` `+0.0`
/// (calling adds `0.0` to it), for which GATK's product is `-0.0`.
pub fn qd_value(vc: &VariantContext, likelihoods: &AlleleLikelihoods<Allele>) -> QdValue {
    let (Some(q), Some(g)) = (vc.qual, vc.genotype.as_ref()) else {
        return QdValue::None;
    };
    let depth = depth(g, likelihoods);
    if depth == 0 {
        return QdValue::None;
    }
    let qual = if q == 0.0 { -0.0 } else { q };
    QdValue::of(qual / depth as f64)
}

/// `QualByDepth.annotate` with null likelihoods (GenotypeGVCFs) up to `fixTooHighQD`: as
/// [`qd_value`] with the depth of [`depth_without_likelihoods`] (AD, else FORMAT DP).
pub fn qd_value_without_likelihoods(vc: &VariantContext) -> QdValue {
    let (Some(q), Some(g)) = (vc.qual, vc.genotype.as_ref()) else {
        return QdValue::None;
    };
    let depth = depth_without_likelihoods(g);
    if depth == 0 {
        return QdValue::None;
    }
    let qual = if q == 0.0 { -0.0 } else { q };
    QdValue::of(qual / depth as f64)
}

/// `QualByDepth.annotate`: absent without QUAL, without a genotype or at depth 0; else
/// `String.format("%.2f", fixTooHighQD(qual / depth))` ([`qd_value`] then
/// [`QdValue::resolve`]).
pub fn qual_by_depth(
    vc: &VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
    rng: &mut JavaRandom,
) -> Option<InfoValue> {
    qd_value(vc, likelihoods).resolve(rng)
}
