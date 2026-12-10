// Ported from GATK 4.6.2.0 VariantAnnotatorEngine.java, StandardAnnotation.java, StandardHCAnnotation.java, InbreedingCoeff.java and HaplotypeCallerEngine.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// Genotype types follow htsjdk 4.2.0 (MIT) Genotype.java (`determineType`).
//! The annotations HaplotypeCaller writes in normal VCF mode: `VariantAnnotatorEngine.annotateContext`
//! with the default groups `StandardAnnotation` + `StandardHCAnnotation`
//! (`HaplotypeCallerEngine.getStandardHaplotypeCallerAnnotationGroups`), raw annotations off (VCF
//! mode), no dbSNP or comparison inputs.
//!
//! The default set, as barclay's `ClassFinder` discovers it in the oracle jar (the jsh prints it):
//! `BaseQualityRankSumTest`, `ChromosomeCounts`, `Coverage`, `DepthPerAlleleBySample`,
//! `DepthPerSampleHC`, `ExcessHet`, `FisherStrand`, `InbreedingCoeff`,
//! `MappingQualityRankSumTest`, `QualByDepth`, `RMSMappingQuality`, `ReadPosRankSumTest`,
//! `StrandOddsRatio`. `InbreedingCoeff` needs at least 10 samples and HaplotypeCaller genotypes
//! one, so it never writes anything and is not ported.
//!
//! Order. `annotateContext` first runs the genotype annotations (AD, then FORMAT DP; they write
//! different fields) and then every INFO annotation on the genotype-annotated call, each
//! `putAll` into a copy of the call's attributes (MLEAC/MLEAF from calling). The INFO
//! annotations write disjoint keys, read none of each other's output, and only `QualByDepth`
//! draws from the run's generator, so their relative order cannot reach the output; they run here
//! in the discovery order above. INFO keys are printed sorted by the VCF writer.

pub mod counts;
pub mod depth;
pub mod excess_het;
pub mod mapping_quality;
pub mod qual_by_depth;
pub mod rank_sum;
pub mod strand_bias;

use rgatk_java::random::JavaRandom;

use crate::error::HcError;
use crate::likelihoods::AlleleLikelihoods;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

fn err(msg: impl Into<String>) -> HcError {
    HcError::Genotyping(msg.into())
}

/// htsjdk `GenotypeType` of the record's one genotype.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypeType {
    NoCall,
    HomRef,
    Het,
    HomVar,
    Unavailable,
    Mixed,
}

/// htsjdk `Genotype.determineType`, on allele indexes into a call whose allele 0 is the
/// reference and whose alleles are distinct (so index equality is `Allele.equals`).
pub fn genotype_type(g: &Genotype) -> GenotypeType {
    if g.alleles.is_empty() {
        return GenotypeType::Unavailable;
    }
    let mut saw_no_call = false;
    let mut saw_multiple = false;
    let mut first: Option<usize> = None;
    for a in &g.alleles {
        match (a, first) {
            (None, _) => saw_no_call = true,
            (Some(i), None) => first = Some(*i),
            (Some(i), Some(f)) => {
                if *i != f {
                    saw_multiple = true;
                }
            }
        }
    }
    match (saw_no_call, first) {
        (true, None) => GenotypeType::NoCall,
        (true, Some(_)) => GenotypeType::Mixed,
        (false, None) => GenotypeType::Unavailable, // unreachable: alleles were non-empty
        (false, Some(f)) => {
            if saw_multiple {
                GenotypeType::Het
            } else if f == 0 {
                GenotypeType::HomRef
            } else {
                GenotypeType::HomVar
            }
        }
    }
}

/// htsjdk `Genotype.isCalled`: neither `NO_CALL` nor `UNAVAILABLE`.
pub fn is_called(g: &Genotype) -> bool {
    !matches!(
        genotype_type(g),
        GenotypeType::NoCall | GenotypeType::Unavailable
    )
}

/// htsjdk `VariantContext.isVariant`: the type is not `NO_VARIATION`, i.e. there is an
/// alternate allele.
pub fn is_variant(vc: &VariantContext) -> bool {
    vc.alleles.len() > 1
}

/// `VariantAnnotatorEngine.annotateContext(call, features, ref, likelihoods, a -> true)` as
/// `HaplotypeCallerGenotypingEngine.makeAnnotatedCall` runs it on the **untrimmed** call, with the
/// default HaplotypeCaller annotations: FORMAT AD and DP, then INFO AC/AF/AN, BaseQRankSum, DP,
/// ExcessHet, FS, MQ, MQRankSum, QD, ReadPosRankSum and SOR, each only where GATK writes it. The
/// call's existing INFO (MLEAC/MLEAF) is kept. String-valued annotations are stored as
/// [`InfoValue::Str`] already formatted as GATK formats them; AC/AN are `Int`(`List`), AF
/// `Double`(`List`) for the writer's `formatVCFDouble`.
///
/// `likelihoods` is the event's annotation likelihoods (all merged alleles; the MQ-filtered reads
/// at likelihood 0 at the end). `rng` is the run's generator: `QualByDepth` draws one
/// `nextGaussian` exactly when GATK does (QD ≥ 35). `ploidy` must be the genotype's ploidy.
pub fn annotate(
    vc: VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
    rng: &mut JavaRandom,
    ploidy: usize,
) -> Result<VariantContext, HcError> {
    let (mut vc, qd) = annotate_except_qd(vc, likelihoods, ploidy)?;
    if let Some(v) = qd.resolve(rng) {
        vc.info
            .insert(qual_by_depth::QUAL_BY_DEPTH_KEY.to_string(), v);
    }
    Ok(vc)
}

/// [`annotate`] without the QD key: every other annotation written, and the call's QD before
/// `fixTooHighQD` ([`qual_by_depth::qd_value`], computed on the genotype-annotated call as GATK
/// computes it). No random generator: the caller resolves the QD
/// ([`qual_by_depth::QdValue::resolve`]) where GATK draws, or drops it for `-AX QualByDepth`.
/// The INFO annotations write disjoint keys, so the QD key inserted afterwards gives the same
/// record.
pub fn annotate_except_qd(
    vc: VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
    ploidy: usize,
) -> Result<(VariantContext, qual_by_depth::QdValue), HcError> {
    let mut vc = annotate_genotypes(vc, likelihoods, ploidy, false)?;

    // addInfoAnnotations on the genotype-annotated call
    let mut added: Vec<(&'static str, InfoValue)> = Vec::new();
    let mut put = |key: &'static str, v: Option<InfoValue>| {
        if let Some(v) = v {
            added.push((key, v));
        }
    };
    put(
        rank_sum::BASE_QUAL_RANK_SUM_KEY,
        rank_sum::rank_sum(rank_sum::RankSumKind::BaseQuality, &vc, likelihoods)?,
    );
    for (k, v) in counts::chromosome_counts(&vc) {
        put(k, Some(v));
    }
    put(depth::DEPTH_KEY, depth::coverage(likelihoods));
    put(excess_het::EXCESS_HET_KEY, excess_het::excess_het(&vc)?);
    put(
        strand_bias::FISHER_STRAND_KEY,
        strand_bias::fisher_strand(&vc, likelihoods)?,
    );
    put(
        rank_sum::MAP_QUAL_RANK_SUM_KEY,
        rank_sum::rank_sum(rank_sum::RankSumKind::MappingQuality, &vc, likelihoods)?,
    );
    let qd = qual_by_depth::qd_value(&vc, likelihoods);
    put(
        mapping_quality::RMS_MAPPING_QUALITY_KEY,
        mapping_quality::rms_mapping_quality(likelihoods),
    );
    put(
        rank_sum::READ_POS_RANK_SUM_KEY,
        rank_sum::rank_sum(rank_sum::RankSumKind::ReadPosition, &vc, likelihoods)?,
    );
    put(
        strand_bias::STRAND_ODDS_RATIO_KEY,
        strand_bias::strand_odds_ratio(&vc, likelihoods),
    );
    for (k, v) in added {
        vc.info.insert(k.to_string(), v);
    }
    Ok((vc, qd))
}

/// `annotateGenotypes`: DepthPerAlleleBySample and DepthPerSampleHC, and in GVCF mode
/// StrandBiasBySample, on the call's one genotype.
fn annotate_genotypes(
    mut vc: VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
    ploidy: usize,
    gvcf: bool,
) -> Result<VariantContext, HcError> {
    if let Some(mut g) = vc.genotype.take() {
        if g.alleles.len() != ploidy {
            return Err(err(format!(
                "genotype ploidy {} at {}:{} is not the calling ploidy {ploidy}",
                g.alleles.len(),
                vc.contig,
                vc.start
            )));
        }
        depth::annotate_genotype(&vc, &mut g, likelihoods)?;
        if gvcf {
            g.sb = strand_bias::strand_bias_by_sample(&vc, &g, likelihoods);
        }
        vc.genotype = Some(g);
    }
    Ok(vc)
}

/// [`annotate`] for `-ERC GVCF` (`HaplotypeCallerEngine.filterReferenceConfidenceAnnotations`
/// and an engine with `useRaw`): the default set without `ChromosomeCounts`, `FisherStrand`,
/// `StrandOddsRatio` and `QualByDepth`, with FORMAT SB (`StrandBiasBySample`) and the reducible
/// `RMSMappingQuality` as `annotateRawData`'s INFO `RAW_MQandDP` instead of `MQ`. There is no QD,
/// so nothing draws from the run's generator. The call carries `<NON_REF>` last; `likelihoods` are
/// its annotation likelihoods.
pub fn annotate_gvcf(
    vc: VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
    ploidy: usize,
) -> Result<VariantContext, HcError> {
    let mut vc = annotate_genotypes(vc, likelihoods, ploidy, true)?;
    let mut added: Vec<(&'static str, InfoValue)> = Vec::new();
    let mut put = |key: &'static str, v: Option<InfoValue>| {
        if let Some(v) = v {
            added.push((key, v));
        }
    };
    put(
        rank_sum::BASE_QUAL_RANK_SUM_KEY,
        rank_sum::rank_sum(rank_sum::RankSumKind::BaseQuality, &vc, likelihoods)?,
    );
    put(depth::DEPTH_KEY, depth::coverage(likelihoods));
    put(excess_het::EXCESS_HET_KEY, excess_het::excess_het(&vc)?);
    put(
        rank_sum::MAP_QUAL_RANK_SUM_KEY,
        rank_sum::rank_sum(rank_sum::RankSumKind::MappingQuality, &vc, likelihoods)?,
    );
    put(
        mapping_quality::RAW_RMS_MAPPING_QUALITY_KEY,
        mapping_quality::raw_mapping_quality(likelihoods),
    );
    put(
        rank_sum::READ_POS_RANK_SUM_KEY,
        rank_sum::rank_sum(rank_sum::RankSumKind::ReadPosition, &vc, likelihoods)?,
    );
    for (k, v) in added {
        vc.info.insert(k.to_string(), v);
    }
    Ok(vc)
}
