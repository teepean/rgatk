// Ported from GATK 4.6.2.0 RMSMappingQuality.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `RMSMappingQuality`: INFO MQ (VCF mode, `annotate`), INFO RAW_MQandDP (`-ERC GVCF`,
//! `annotateRawData`), and the parsing of a RAW_MQandDP value (`parseRawDataString`, GenotypeGVCFs).

use rgatk_java::jformat::format_fixed;
use rgatk_java::jparse::parse_long;

use crate::error::HcError;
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

/// `RMSMappingQuality.NUM_LIST_ENTRIES`.
const NUM_LIST_ENTRIES: usize = 2;

/// `parseRawDataString(raw)`: the sum of squared MQs and the depth of a RAW_MQandDP value.
/// `raw.trim()` with every `[` and `]` removed is split as `split(", *")` (at each comma and the
/// spaces after it; trailing empty fields dropped), and each of the two fields is a
/// `Long.parseLong`. Another number of fields is GATK's `Raw value for annotation has N values,
/// expected 2`; a field that is not a `long` is `malformed RAW_MQandDP annotation: <raw>` (both
/// `UserException.BadInput`).
pub fn parse_raw_mq(raw: &str) -> Result<(i64, i64), HcError> {
    let stripped: String = raw
        .trim_matches(|c: char| c <= ' ')
        .chars()
        .filter(|&c| c != '[' && c != ']')
        .collect();
    let mut parsed: Vec<&str> = if stripped.contains(',') {
        stripped
            .split(',')
            .enumerate()
            .map(|(i, f)| if i == 0 { f } else { f.trim_start_matches(' ') })
            .collect()
    } else {
        // no match: the whole string is the one field, even when empty
        vec![stripped.as_str()]
    };
    if stripped.contains(',') {
        while parsed.last() == Some(&"") {
            parsed.pop();
        }
    }
    if parsed.len() != NUM_LIST_ENTRIES {
        return Err(HcError::GvcfMerge(format!(
            "Bad input: Raw value for annotation has {} values, expected {NUM_LIST_ENTRIES}",
            parsed.len()
        )));
    }
    let malformed = || {
        HcError::GvcfMerge(format!(
            "Bad input: malformed {RAW_RMS_MAPPING_QUALITY_KEY} annotation: {raw}"
        ))
    };
    let square_sum = parse_long(parsed[0]).ok_or_else(malformed)?;
    let total_dp = parse_long(parsed[1]).ok_or_else(malformed)?;
    Ok((square_sum, total_dp))
}

/// `RMSMappingQuality.finalizeRawData` for one merged record: `MQ = String.format("%.2f",
/// Math.sqrt(sumSq / (double) depth))` with no depth guard (depth 0 gives `NaN` or `Infinity`).
pub fn finalize_raw_mq(raw: &str) -> Result<InfoValue, HcError> {
    let (square_sum, depth) = parse_raw_mq(raw)?;
    let rms = (square_sum as f64 / depth as f64).sqrt();
    Ok(InfoValue::Str(format_fixed(rms, 2)))
}
