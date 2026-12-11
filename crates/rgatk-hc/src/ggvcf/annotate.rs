// Ported from GATK 4.6.2.0 GenotypeGVCFsEngine.java, VariantAnnotatorEngine.java and RMSMappingQuality.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GenotypeGVCFs' annotations of a re-genotyped record and its genotype cleanup (recon §6.6, §7):
//!
//! - `finalizeAnnotations`: `RAW_MQandDP` becomes `MQ`, and the raw key goes;
//! - `annotateContext` with no likelihoods: AC/AN/AF, ExcessHet, FS and SOR from FORMAT `SB`, and
//!   the QD (returned unresolved, the ordered stage draws its fix-up). BaseQRankSum, MQRankSum,
//!   ReadPosRankSum, DP and MQ stay as the merger left them;
//! - `cleanupGenotypeAnnotations(createRefGTs = false, keepSB = false)`.

use crate::annotate::mapping_quality::{finalize_raw_mq, RAW_RMS_MAPPING_QUALITY_KEY};
use crate::annotate::qual_by_depth::{qd_value_without_likelihoods, QdValue};
use crate::annotate::{counts, excess_het, genotype_type, mapping_quality, strand_bias};
use crate::annotate::{is_variant, GenotypeType};
use crate::error::HcError;
use crate::variant::{InfoValue, VariantContext};

/// `GenotypeGVCFs.PHASED_HOM_VAR_STRING`.
pub const PHASED_HOM_VAR_STRING: &str = "1|1";

/// Annotates a kept record as GenotypeGVCFs does, then cleans its genotype. Returns the record
/// and its QD before `fixTooHighQD` (the QD key is not set).
pub fn annotate_and_clean(mut vc: VariantContext) -> Result<(VariantContext, QdValue), HcError> {
    // finalizeAnnotations
    if let Some(raw) = vc.info.remove(RAW_RMS_MAPPING_QUALITY_KEY) {
        let text = match raw {
            InfoValue::Str(s) => s,
            // the merger writes the raw value as a String
            other => {
                return Err(HcError::GvcfMerge(format!(
                    "Bad input: malformed {RAW_RMS_MAPPING_QUALITY_KEY} annotation: {other:?}"
                )))
            }
        };
        vc.info.insert(
            mapping_quality::RMS_MAPPING_QUALITY_KEY.to_string(),
            finalize_raw_mq(&text)?,
        );
    }

    // annotateContext, likelihoods == null
    let mut added: Vec<(&'static str, InfoValue)> = counts::chromosome_counts(&vc);
    if let Some(v) = excess_het::excess_het(&vc)? {
        added.push((excess_het::EXCESS_HET_KEY, v));
    }
    if let Some(v) = strand_bias::fisher_strand_from_sb(&vc)? {
        added.push((strand_bias::FISHER_STRAND_KEY, v));
    }
    if let Some(v) = strand_bias::strand_odds_ratio_from_sb(&vc) {
        added.push((strand_bias::STRAND_ODDS_RATIO_KEY, v));
    }
    let qd = qd_value_without_likelihoods(&vc);
    for (k, v) in added {
        vc.info.insert(k.to_string(), v);
    }

    cleanup_genotype(&mut vc);
    Ok((vc, qd))
}

/// `cleanupGenotypeAnnotations(vc, createRefGTs = false, keepSB = false)` on the one genotype.
fn cleanup_genotype(vc: &mut VariantContext) {
    let variant = is_variant(vc);
    let n_alleles = vc.alleles.len();
    let Some(g) = vc.genotype.as_mut() else {
        return;
    };
    let mut depth = g.dp.unwrap_or(0);
    if let Some(min_dp) = g.min_dp.take() {
        g.dp = Some(min_dp);
        depth = min_dp;
    }
    g.sb = None;
    if genotype_type(g) == GenotypeType::HomVar && g.pgt.is_some() {
        g.pgt = Some(PHASED_HOM_VAR_STRING.to_string());
    }
    if g.ad.is_none() && variant && depth > 0 {
        let mut ad = vec![0; n_alleles];
        ad[0] = depth;
        g.ad = Some(ad);
    }
}
