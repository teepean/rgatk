// Ported from GATK 4.6.2.0 RMSMappingQuality.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `RMSMappingQuality`: INFO MQ (VCF mode, `annotate`) and INFO RAW_MQandDP (`-ERC GVCF`,
//! `annotateRawData`).

use rgatk_java::jformat::format_fixed;

use crate::likelihoods::AlleleLikelihoods;
use crate::variant::{Allele, InfoValue};

pub const RMS_MAPPING_QUALITY_KEY: &str = "MQ";
/// `GATKVCFConstants.RAW_RMS_MAPPING_QUALITY_KEY`.
pub const RAW_RMS_MAPPING_QUALITY_KEY: &str = "RAW_MQandDP";
/// `QualityUtils.MAPPING_QUALITY_UNAVAILABLE`.
pub const MAPPING_QUALITY_UNAVAILABLE: u8 = 255;

/// Absent without evidence; else `String.format("%.2f", Math.sqrt(sumOfSquares / (double) n))`
/// over every read of the annotation likelihoods (MQ-filtered ones included) whose MQ is not 255,
/// in `long` arithmetic. Every MQ 255 gives `0 / 0.0` = NaN, printed `NaN`.
pub fn rms_mapping_quality(likelihoods: &AlleleLikelihoods<Allele>) -> Option<InfoValue> {
    if likelihoods.evidence_count() < 1 {
        return None;
    }
    let mut square_sum: i64 = 0;
    let mut reads: i64 = 0;
    for r in &likelihoods.evidence {
        let mq = i64::from(r.mapq);
        if r.mapq != MAPPING_QUALITY_UNAVAILABLE {
            square_sum += mq * mq;
            reads += 1;
        }
    }
    // Math.sqrt is correctly rounded, as is f64::sqrt
    let rms = (square_sum as f64 / reads as f64).sqrt();
    Some(InfoValue::Str(format_fixed(rms, 2)))
}

/// `annotateRawData`: absent without evidence; else `String.format("%d,%d", sumOfSquares, n)` over
/// the same reads as [`rms_mapping_quality`] (every read of the annotation likelihoods whose MQ is
/// not 255), `0,0` when every MQ is 255.
pub fn raw_mapping_quality(likelihoods: &AlleleLikelihoods<Allele>) -> Option<InfoValue> {
    if likelihoods.evidence_count() == 0 {
        return None;
    }
    let mut square_sum: i64 = 0;
    let mut reads: i64 = 0;
    for r in &likelihoods.evidence {
        if r.mapq != MAPPING_QUALITY_UNAVAILABLE {
            let mq = i64::from(r.mapq);
            square_sum += mq * mq;
            reads += 1;
        }
    }
    Some(InfoValue::Str(format!("{square_sum},{reads}")))
}
