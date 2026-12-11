// Ported from GATK 4.6.2.0 GenotypeGVCFsEngine.java (regenotypeVC, addGenotypingAnnotations), GenotypingEngine.java (calculateGenotypes, recordDeletions) and GATKVariantContextUtils.java (isProperlyPolymorphic) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE), and from htsjdk 4.2.0 VariantContext.java (isPolymorphicInSamples) (MIT licence, Copyright (c) The Broad Institute). Changes: translated to Rust by rgatk contributors, 2026.

//! GenotypeGVCFs' re-genotyping of one merged record (`GenotypeGVCFsEngine.regenotypeVC`, recon §4
//! steps 2–8, §5.3–5.4), up to the annotations:
//!
//! 1. **gate 1**: the record must be variant with INFO `DP` above 0;
//! 2. `calculateGenotypes` ([`calculate_genotypes_vc`] in [`CallingMode::GenotypeGvcfs`], at the
//!    genotype's own ploidy) against the upstream-deletion queue, which is only read; no call
//!    drops the record;
//! 3. the call's deletions (`recordDeletions`, from the untrimmed merged record and the call's
//!    alleles) are returned for the caller to record, whatever follows;
//! 4. `isProperlyPolymorphic`, else dropped;
//! 5. the merged INFO plus the genotyper's `MLEAC`/`MLEAF` (`addGenotypingAnnotations`), then
//!    `reverseTrimAlleles`; `subsetAlleleSpecificFormatFields` changes nothing for a
//!    HaplotypeCaller gVCF (recon §6.5);
//! 6. **gate 2**: polymorphic in the sample with INFO `DP` above 0, else dropped.
//!
//! `finalizeAnnotations` (MQ from RAW_MQandDP), the annotations and the genotype cleanup come
//! after, on the returned record.

use super::merge::{attribute_as_int, DEPTH_KEY};
use crate::calling::{
    calculate_genotypes_vc, reverse_trim_alleles, CallingMode, MLE_ALLELE_COUNT_KEY,
    MLE_ALLELE_FREQUENCY_KEY,
};
use crate::error::HcError;
use crate::output_stage::{deletion_sizes, UpstreamDeletions};
use crate::variant::{Allele, VariantContext};

/// What [`regenotype`] made of a merged record.
// The record is moved on, not stored in bulk: boxing it would only add an allocation per call.
#[allow(clippy::large_enum_variant)]
#[derive(Clone, Debug, PartialEq)]
pub enum Genotyped {
    /// Gate 1 or calculateGenotypes dropped it: recordDeletions never ran.
    Skipped,
    /// recordDeletions ran with these sizes (deletion_sizes(merged, call.alleles));
    /// the record is None when isProperlyPolymorphic or gate 2 dropped it.
    Called {
        deletion_sizes: Vec<i32>,
        record: Option<VariantContext>,
    },
}

/// `GATKVCFConstants.isSpanningDeletion`: `*` or the deprecated `<*:DEL>`.
pub fn is_spanning_deletion(a: &Allele) -> bool {
    a.is_span_del() || (!a.is_ref && a.bases == b"<*:DEL>")
}

/// `GATKVariantContextUtils.isProperlyPolymorphic(vc)`.
fn is_properly_polymorphic(vc: &VariantContext) -> bool {
    let alts = vc.alternate_alleles();
    match alts.len() {
        0 => false,
        1 => !(is_spanning_deletion(&alts[0]) || alts[0].is_symbolic()),
        _ => !(is_spanning_deletion(&alts[0]) && alts[1].is_non_ref()),
    }
}

/// htsjdk `isPolymorphicInSamples()`: variant, and some called allele of the genotype is not the
/// reference (`getCalledChrCount(ref) != getCalledChrCount()`).
fn is_polymorphic_in_samples(vc: &VariantContext) -> bool {
    if vc.alleles.len() < 2 {
        return false;
    }
    match &vc.genotype {
        None => true,
        Some(g) => {
            let called = g.alleles.iter().filter(|a| a.is_some()).count();
            let reference = g.alleles.iter().filter(|a| **a == Some(0)).count();
            called != reference
        }
    }
}

/// Some allele of `merged` is `*`: its call reads the upstream-deletion queue.
pub fn has_span_del(merged: &VariantContext) -> bool {
    merged.alleles.iter().any(Allele::is_span_del)
}

/// Gate 1 (`regenotypeVC`): `isVariant() && getAttributeAsInt(DP, 0) > 0`.
pub fn passes_gate_one(merged: &VariantContext) -> Result<bool, HcError> {
    Ok(merged.alleles.len() >= 2 && attribute_as_int(merged, DEPTH_KEY)? > 0)
}

/// Re-genotypes `merged` (see the module documentation) against `deletions`, which it only
/// reads.
pub fn regenotype(
    merged: &VariantContext,
    deletions: &UpstreamDeletions,
) -> Result<Genotyped, HcError> {
    if !passes_gate_one(merged)? {
        return Ok(Genotyped::Skipped);
    }
    // Every genotype has its own ploidy (defaultPloidy only stands in for ploidy 0, which a
    // decoded genotype never has).
    let ploidy = merged.genotype.as_ref().map_or(0, |g| g.alleles.len());
    let Some(call) = calculate_genotypes_vc(merged, ploidy, deletions, CallingMode::GenotypeGvcfs)?
    else {
        return Ok(Genotyped::Skipped);
    };
    let deletion_sizes = deletion_sizes(merged, &call.alleles);
    if !is_properly_polymorphic(&call) {
        return Ok(Genotyped::Called {
            deletion_sizes,
            record: None,
        });
    }
    // addGenotypingAnnotations: the merged INFO, then the genotyper's MLEAC and MLEAF
    let mut annotated = call;
    let mut info = merged.info.clone();
    for key in [MLE_ALLELE_COUNT_KEY, MLE_ALLELE_FREQUENCY_KEY] {
        if let Some(v) = annotated.info.remove(key) {
            info.insert(key.to_owned(), v);
        }
    }
    annotated.info = info;
    let trimmed = reverse_trim_alleles(&annotated)?;
    // gate 2: isPolymorphicInSamples() && getAttributeAsInt(DP, 0) > 0
    let record = (is_polymorphic_in_samples(&trimmed)
        && attribute_as_int(&trimmed, DEPTH_KEY)? > 0)
        .then_some(trimmed);
    Ok(Genotyped::Called {
        deletion_sizes,
        record,
    })
}
