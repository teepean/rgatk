// Ported from GATK 4.6.2.0 ChromosomeCounts.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The counts are htsjdk 4.2.0 (MIT) VariantContextUtils.calculateChromosomeCounts and
// VariantContext.getCalledChrCount.
//! `ChromosomeCounts`: INFO AN, AC and AF from the called genotype.

use crate::variant::{InfoValue, VariantContext};

pub const ALLELE_NUMBER_KEY: &str = "AN";
pub const ALLELE_COUNT_KEY: &str = "AC";
pub const ALLELE_FREQUENCY_KEY: &str = "AF";

/// `ChromosomeCounts.annotate` = `calculateChromosomeCounts(vc, new LinkedHashMap<>(), true,
/// emptySet)`: nothing without a genotype or when every allele is a no-call (AN 0, the stale
/// values removed from the fresh map); else AN (the called alleles) and, with alternates, per
/// alternate AC (called alleles equal to it) and AF = `(double) AC / AN` — a single `Integer` /
/// `Double` for one alternate, a list otherwise (the genotype is never filtered).
pub fn chromosome_counts(vc: &VariantContext) -> Vec<(&'static str, InfoValue)> {
    let Some(g) = &vc.genotype else {
        return Vec::new();
    };
    let an = g.alleles.iter().filter(|a| a.is_some()).count() as i32;
    if an == 0 {
        return Vec::new();
    }
    let mut out = vec![(ALLELE_NUMBER_KEY, InfoValue::Int(an))];
    if vc.alleles.len() > 1 {
        let counts: Vec<i32> = (1..vc.alleles.len())
            .map(|i| g.alleles.iter().filter(|&&a| a == Some(i)).count() as i32)
            .collect();
        let freqs: Vec<f64> = counts.iter().map(|&c| c as f64 / an as f64).collect();
        if counts.len() == 1 {
            out.push((ALLELE_COUNT_KEY, InfoValue::Int(counts[0])));
            out.push((ALLELE_FREQUENCY_KEY, InfoValue::Double(freqs[0])));
        } else {
            out.push((ALLELE_COUNT_KEY, InfoValue::IntList(counts)));
            out.push((ALLELE_FREQUENCY_KEY, InfoValue::DoubleList(freqs)));
        }
    }
    out
}
