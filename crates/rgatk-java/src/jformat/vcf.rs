// Written for rgatk from docs/superpowers/research/2026-12-05-java-behaviour-specs/formatter.md
// section 6, which quotes htsjdk 4.2.0 htsjdk.variant.vcf.VCFEncoder (MIT licence, Copyright (c)
// The Broad Institute); no OpenJDK source consulted.

//! htsjdk 4.2.0 `VCFEncoder.formatVCFDouble` and `VCFEncoder.formatQualValue`.

use super::{format_fixed, format_sci};

/// htsjdk 4.2.0 `VCFEncoder.formatVCFDouble(double)`: `%.2f` for d >= 1 (and NaN), `%.3f` for
/// 0.01 <= d < 1, `%.3e` below 0.01 (every negative value included), except `0.00` (unsigned)
/// when |d| < 1e-20. All comparisons are IEEE (false for NaN).
pub fn vcf_format_double(d: f64) -> String {
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 {
                format_sci(d, 3)
            } else {
                "0.00".to_owned()
            }
        } else {
            format_fixed(d, 3)
        }
    } else {
        format_fixed(d, 2)
    }
}

/// htsjdk 4.2.0 `VCFEncoder.formatQualValue(double)`: `%.2f` with a trailing `.00` removed
/// (`30.00` -> `30`, `-0.00` -> `-0`).
pub fn vcf_format_qual(qual: f64) -> String {
    let mut s = format_fixed(qual, 2);
    if s.ends_with(".00") {
        s.truncate(s.len() - 3);
    }
    s
}
