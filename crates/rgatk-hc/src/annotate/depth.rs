// Ported from GATK 4.6.2.0 DepthPerAlleleBySample.java, DepthPerSampleHC.java and Coverage.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Depth annotations: FORMAT AD (`DepthPerAlleleBySample`), FORMAT DP (`DepthPerSampleHC`) and
//! INFO DP (`Coverage`).

use rgatk_java::hash_order::JavaHashOrder;

use super::{err, is_called};
use crate::error::HcError;
use crate::likelihoods::AlleleLikelihoods;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

/// INFO and FORMAT `DP`.
pub const DEPTH_KEY: &str = "DP";

fn list_text(alleles: &[Allele]) -> String {
    format!(
        "[{}]",
        alleles
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    )
}

/// `likelihoods.marginalize(alleles.stream().collect(Collectors.toMap(a -> a, Arrays::asList)))`:
/// each call allele maps to itself, the new alleles in the iteration order of that `HashMap`
/// (default capacity, keys inserted in call order, hashed by `Allele.hashCode`). An allele the
/// likelihoods lack is GATK's "not a subset" `IllegalArgumentException`.
pub fn marginalize_to_call_alleles(
    vc: &VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
) -> Result<AlleleLikelihoods<Allele>, HcError> {
    let mut old = Vec::with_capacity(vc.alleles.len());
    for a in &vc.alleles {
        match likelihoods.alleles.iter().position(|b| b == a) {
            Some(i) => old.push(i),
            None => {
                return Err(err(format!(
                    "VC alleles {} not a  subset of AlleleLikelihoods alleles {}",
                    list_text(&vc.alleles),
                    list_text(&likelihoods.alleles)
                )))
            }
        }
    }
    let mut order = JavaHashOrder::new();
    for (i, a) in vc.alleles.iter().enumerate() {
        order
            .insert(a.java_hash_code(), i)
            .map_err(|_| err("allele map order depends on identity hash codes"))?;
    }
    let mapping: Vec<(Allele, Vec<usize>)> = order
        .iter()
        .map(|&i| (vc.alleles[i].clone(), vec![old[i]]))
        .collect();
    likelihoods.marginalize(&mapping)
}

/// The genotype annotations of `annotateGenotypes`, for a called genotype only:
///
/// - `DepthPerAlleleBySample`: AD = per call allele (reference first) the reads whose best allele
///   after [`marginalize_to_call_alleles`], ties broken towards the reference
///   (`bestAllelesBreakingTies`), is informative (confidence > 0.2) and that allele;
/// - `DepthPerSampleHC`: DP = 0 without evidence, else the number of those informative reads.
///
/// So the MQ-filtered reads (likelihood 0 for every allele) never count.
pub fn annotate_genotype(
    vc: &VariantContext,
    g: &mut Genotype,
    likelihoods: &AlleleLikelihoods<Allele>,
) -> Result<(), HcError> {
    if !is_called(g) {
        return Ok(());
    }
    let sub = marginalize_to_call_alleles(vc, likelihoods)?;
    let best = sub.best_alleles_breaking_ties_ref();
    let mut counts = vec![0i32; vc.alleles.len()];
    let mut informative = 0;
    for ba in best.iter().filter(|b| b.is_informative()) {
        let a = ba
            .allele
            .ok_or_else(|| err("informative read without a best allele"))?;
        let i = vc
            .alleles
            .iter()
            .position(|x| *x == sub.alleles[a])
            .ok_or_else(|| err("best allele not among the call's alleles"))?;
        counts[i] += 1;
        informative += 1;
    }
    g.ad = Some(counts);
    g.dp = Some(if likelihoods.evidence_count() == 0 {
        0
    } else {
        informative
    });
    Ok(())
}

/// `Coverage`: INFO DP = `String.format("%d", evidenceCount())` (every read of the annotation
/// likelihoods, the MQ-filtered ones included); absent without evidence.
pub fn coverage(likelihoods: &AlleleLikelihoods<Allele>) -> Option<InfoValue> {
    let n = likelihoods.evidence_count();
    (n > 0).then(|| InfoValue::Str(n.to_string()))
}
