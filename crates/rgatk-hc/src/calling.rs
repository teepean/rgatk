// Ported from GATK 4.6.2.0 GenotypingEngine.java, HaplotypeCallerGenotypingEngine.java, HaplotypeCallerEngine.java, MinimalGenotypingEngine.java, GenotypeGVCFsEngine.java (createMinimalArgs), AlleleSubsettingUtils.java, GATKVariantContextUtils.java and AlignmentUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// `gq_log10_from_likelihoods` ports htsjdk 4.2.0 GenotypeLikelihoods.java and GeneralUtils.java,
// the GQ of `genotype_log10_p_error` htsjdk GenotypeBuilder.java (Copyright The Broad Institute;
// MIT License).
//! Calling one site: `GenotypingEngine.calculateGenotypes` as normal-mode HaplotypeCaller runs it
//! (`EMIT_VARIANTS_ONLY`, `--standard-min-confidence-threshold-for-calling` 30,
//! `--max-alternate-alleles` 6, `USE_PLS_TO_ASSIGN`, no given alleles, no reference confidence, no
//! posteriors), plus the allele subsetting and genotype assignment it uses and the reverse trim
//! `makeAnnotatedCall` applies.
//!
//! [`calculate_genotypes_vc`], in GATK's order:
//! 1. `cannotBeGenotyped`: more than 50 alleles, or a genotype without PLs, gives no call;
//! 2. more than 6 alternates: the alleles kept by `calculateMostLikelyAlleles` (the GL difference
//!    between the most likely genotype and hom-ref, credited to that genotype's alternates; the
//!    6 best by a stable descending sort) and the genotype subset to them
//!    (`BEST_MATCH_TO_ORIGINAL`: PLs re-derived from the subset GLs, the no-call kept);
//! 3. the allele-frequency calculation ([`crate::af_calculator`]) on the (reduced) site from the
//!    genotype's integer PLs;
//! 4. per alternate: plausible iff `passesThreshold(alt, 30)`; a `*` not covered by an emitted
//!    upstream deletion ([`UpstreamDeletions`]) is spurious; output = plausible and not spurious;
//! 5. no call when no alternate is output (monomorphic) or QUAL `-10 * log10PNoVariant` is below
//!    30, or when the only output alternate is `*`;
//! 6. the call: the reference plus the output alternates, QUAL, the genotype subset from the
//!    original site's genotype to them (`USE_PLS_TO_ASSIGN`: argmax of the subset GLs, a no-call
//!    when hom-ref is not better than the next genotype by more than 0.1, GQ from the GLs), and the
//!    INFO `MLEAC` / `MLEAF` (`min(1, AC / AN)` with AN the called alleles of the genotype).
//!
//! In GVCF mode ([`CallingMode::Gvcf`]: `-ERC GVCF`, the site carries `<NON_REF>` last) the
//! settings `HaplotypeCallerEngine.validateAndInitializeArgs` makes (HaplotypeCallerEngine.java:
//! 387-393) and `forceKeepAllele` (HaplotypeCallerGenotypingEngine.java:90-93) change steps 2-6:
//! - step 2 counts `<NON_REF>` among the alternates, but `calculateMostLikelyAlleles` does not
//!   (it keeps `<NON_REF>` besides the 6 best proper alternates);
//! - step 4: the threshold is -0.0 and every alternate that is not a spurious `*` is output,
//!   plausible or not (so `<NON_REF>` always is);
//! - step 5: the confidence is `log10ProbOnlyRefAlleleExists` at every site
//!   (`annotateAllSitesWithPLs`); a site is dropped only when it is monomorphic and its first
//!   output alternate is not `<NON_REF>` (a site whose only real alternates were spurious `*`
//!   comes out as REF + `<NON_REF>`); a `*` never stands alone; never `LowQual`;
//! - step 6: a most likely genotype containing `<NON_REF>` becomes hom-ref with all-zero PLs
//!   (its GQ is still the margin of that genotype, `makeGenotypeCall`), and `MLEAC`/`MLEAF` cover
//!   `<NON_REF>`.
//!
//! GenotypeGVCFs ([`CallingMode::GenotypeGvcfs`]: its sites have no `<NON_REF>`) runs steps 1-6
//! as normal mode does, threshold 30 and no `annotateAllSitesWithPLs`, except that step 6 assigns
//! with `PREFER_PLS` ([`CallingMode::assignment_method`]: all-zero PLs keep the original alleles)
//! and the subset genotype keeps its phased flag and FORMAT attributes ([`subset_alleles`]). The
//! ploidy is the genotype's own.
//!
//! GATK records the call's deletions (`recordDeletions`) inside `calculateGenotypes`, after step 5;
//! here the ordered stage does it ([`crate::output_stage::OutputStage::emit_region`]) from the
//! call's deletion sizes (taken from the untrimmed call), in event order: for a `*` event once
//! `finish_event` has returned the annotated and trimmed call (the annotations read no queue, so
//! the order is GATK's), for any other event (genotyped and annotated in the region stage, where
//! the queue is never read) when its finished record is reached.

use rgatk_java::jcompare::double_compare;
use rgatk_java::jmath;

use crate::af_calculator::{self, max_element_index};
use crate::cigar_utils::{normalize_alleles, IndexRange};
use crate::error::HcError;
use crate::gatk_math::{gls_from_pls, pls_from_log10};
use crate::genotype_counts::{allele_counts_to_index, genotype_count, GenotypeAlleleCounts};
use crate::genotyping::EventCall;
use crate::output_stage::UpstreamDeletions;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

/// `--max-alternate-alleles` default.
pub const MAX_ALTERNATE_ALLELES: usize = 6;
/// `--standard-min-confidence-threshold-for-calling` default.
pub const STANDARD_CONFIDENCE_FOR_CALLING: f64 = 30.0;
/// htsjdk `GenotypeLikelihoods.MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED`.
pub const MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED: usize = 50;
/// `GATKVariantContextUtils.SUM_GL_THRESH_NOCALL`.
pub const SUM_GL_THRESH_NOCALL: f64 = -0.1;
/// `GATKVCFConstants.MLE_ALLELE_COUNT_KEY`.
pub const MLE_ALLELE_COUNT_KEY: &str = "MLEAC";
/// `GATKVCFConstants.MLE_ALLELE_FREQUENCY_KEY`.
pub const MLE_ALLELE_FREQUENCY_KEY: &str = "MLEAF";
/// `GATKVCFConstants.LOW_QUAL_FILTER_NAME`.
pub const LOW_QUAL_FILTER_NAME: &str = "LowQual";
/// htsjdk `CommonInfo.NO_LOG10_PERROR`.
const NO_LOG10_PERROR: f64 = 1.0;

fn err(msg: impl Into<String>) -> HcError {
    HcError::Genotyping(msg.into())
}

/// The reference-confidence mode genotyping and calling run in (`--emit-ref-confidence`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CallingMode {
    /// `-ERC NONE`: plain VCF calling.
    #[default]
    Normal,
    /// `-ERC GVCF`: `<NON_REF>` on every event, threshold -0.0, every allele kept.
    Gvcf,
    /// GenotypeGVCFs' engine (`GenotypeGVCFsEngine.createMinimalArgs(false)`): threshold 30,
    /// `annotateAllSitesWithPLs` false, `PREFER_PLS`. Its sites never carry `<NON_REF>` (the
    /// merger removed it).
    GenotypeGvcfs,
}

impl CallingMode {
    /// `--standard-min-confidence-threshold-for-calling`: 30, or -0.0 in GVCF mode (set by
    /// `HaplotypeCallerEngine.validateAndInitializeArgs` whatever the user gave).
    pub fn standard_confidence_for_calling(self) -> f64 {
        match self {
            CallingMode::Normal | CallingMode::GenotypeGvcfs => STANDARD_CONFIDENCE_FOR_CALLING,
            CallingMode::Gvcf => -0.0,
        }
    }

    /// `annotateAllSitesWithPLs`: forced on in GVCF mode.
    pub fn annotate_all_sites_with_pls(self) -> bool {
        self == CallingMode::Gvcf
    }

    /// `HaplotypeCallerGenotypingEngine.forceKeepAllele(allele)`: `<NON_REF>`, or any allele
    /// with a reference-confidence mode. GenotypeGVCFs (`MinimalGenotypingEngine.forceKeepAllele`:
    /// `annotateAllSitesWithPLs`, false) keeps only `<NON_REF>`, which its sites never have.
    pub fn force_keep_allele(self, allele: &Allele) -> bool {
        allele.is_non_ref() || self == CallingMode::Gvcf
    }

    /// `--genotype-assignment-method`: `PREFER_PLS` for GenotypeGVCFs, HaplotypeCaller's default
    /// `USE_PLS_TO_ASSIGN` otherwise.
    pub fn assignment_method(self) -> GenotypeAssignmentMethod {
        match self {
            CallingMode::GenotypeGvcfs => GenotypeAssignmentMethod::PreferPls,
            CallingMode::Normal | CallingMode::Gvcf => GenotypeAssignmentMethod::UsePlsToAssign,
        }
    }
}

/// `GenotypeAssignmentMethod`: the methods HaplotypeCaller and GenotypeGVCFs use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GenotypeAssignmentMethod {
    /// `USE_PLS_TO_ASSIGN` (HaplotypeCaller's default `--genotype-assignment-method`).
    UsePlsToAssign,
    /// `BEST_MATCH_TO_ORIGINAL` (the max-alt-alleles reduction, the merger's informative
    /// genotypes).
    BestMatchToOriginal,
    /// `PREFER_PLS` (GenotypeGVCFs): `USE_PLS_TO_ASSIGN`, except that non-informative (or absent)
    /// likelihoods keep the original alleles.
    PreferPls,
    /// `SET_TO_NO_CALL` (the merger's non-informative genotypes): a no-call, every other field
    /// kept.
    SetToNoCall,
}

/// `GenotypingEngine.passesCallThreshold`: `conf >= 30`.
pub fn passes_call_threshold(conf: f64) -> bool {
    conf >= STANDARD_CONFIDENCE_FOR_CALLING
}

/// `GATKVariantContextUtils.noAllelesOrFirstAlleleIsNotNonRef(altAlleles)`.
fn no_alleles_or_first_allele_is_not_non_ref(alt_alleles: &[Allele]) -> bool {
    alt_alleles.first().is_none_or(|a| !a.is_non_ref())
}

/// htsjdk `GenotypeBuilder.log10PError(v)` as a GQ: `None` for `NO_LOG10_PERROR` (1.0), else
/// `(int) Math.round(v * -10)`.
pub fn genotype_log10_p_error(v: f64) -> Option<i32> {
    if v == NO_LOG10_PERROR {
        None
    } else {
        Some(jmath::round(v * -10.0) as i32)
    }
}

/// htsjdk `GenotypeLikelihoods.getGQLog10FromLikelihoods(i, likelihoods)`: minus the margin of the
/// chosen genotype over the best other one; when another genotype is more likely, `log10(1 - p)`
/// of the chosen genotype's normalised probability.
pub fn gq_log10_from_likelihoods(i_of_chosen_genotype: usize, likelihoods: &[f64]) -> f64 {
    let mut qual = f64::NEG_INFINITY;
    for (i, &l) in likelihoods.iter().enumerate() {
        if i == i_of_chosen_genotype {
            continue;
        }
        if l >= qual {
            qual = l;
        }
    }
    qual = likelihoods[i_of_chosen_genotype] - qual;
    if qual < 0.0 {
        // GeneralUtils.normalizeFromLog10(likelihoods) (linear space)
        let max_value = likelihoods[max_element_index(likelihoods)];
        let normalized: Vec<f64> = likelihoods
            .iter()
            .map(|&l| jmath::pow(10.0, l - max_value))
            .collect();
        let mut sum = 0.0;
        for &x in &normalized {
            sum += x;
        }
        let chosen = normalized[i_of_chosen_genotype] / sum;
        jmath::log10(1.0 - chosen)
    } else {
        -qual
    }
}

/// `GATKVariantContextUtils.isInformative`: `sum(gls) < -0.1` (left-to-right sum).
pub fn is_informative(gls: &[f64]) -> bool {
    let mut s = 0.0;
    for &g in gls {
        s += g;
    }
    s < SUM_GL_THRESH_NOCALL
}

/// For each allele of `new_alleles`, its index in `original` (`IndexedAlleleList.permutation`).
fn permutation(original: &[Allele], new_alleles: &[Allele]) -> Result<Vec<usize>, HcError> {
    new_alleles
        .iter()
        .map(|a| {
            original.iter().position(|o| o == a).ok_or_else(|| {
                err(format!(
                    "allele {a} is not one of the original alleles (permutation)"
                ))
            })
        })
        .collect()
}

/// `AlleleSubsettingUtils.subsettedPLIndices(ploidy, originalAlleles, newAlleles)`: for each
/// genotype over the new alleles, the index of the same genotype over the original alleles;
/// `new_to_old[i]` is the original index of new allele `i`.
pub fn subsetted_pl_indices(
    ploidy: usize,
    original_allele_count: usize,
    new_to_old: &[usize],
) -> Result<Vec<usize>, HcError> {
    let mut result = vec![0usize; genotype_count(ploidy, new_to_old.len())?];
    for old in GenotypeAlleleCounts::iterate(ploidy, original_allele_count)? {
        let contains_only_new = old.pairs().iter().all(|&(a, _)| new_to_old.contains(&a));
        if contains_only_new {
            let mut counts = Vec::with_capacity(2 * new_to_old.len());
            for (new_index, &old_index) in new_to_old.iter().enumerate() {
                counts.push(new_index);
                counts.push(old.allele_count_for(old_index));
            }
            result[allele_counts_to_index(&counts)?] = old.index();
        }
    }
    Ok(result)
}

/// `MathUtils.scaleLogSpaceArrayForNumericalStability`: subtract the (first) maximum.
fn scale_log_space_array(array: &mut [f64]) {
    let max_value = array[max_element_index(array)];
    for x in array.iter_mut() {
        *x -= max_value;
    }
}

/// `GATKVariantContextUtils.bestMatchToOriginalGT`: each original allele kept if it is one of
/// `alleles_to_use` (or a no-call), else the reference. Returns indexes into `alleles_to_use`.
fn best_match_to_original_gt(
    original: &Genotype,
    original_alleles: &[Allele],
    alleles_to_use: &[Allele],
) -> Vec<Option<usize>> {
    original
        .alleles
        .iter()
        .map(|a| {
            a.map(|i| {
                alleles_to_use
                    .iter()
                    .position(|u| *u == original_alleles[i])
                    .unwrap_or(0)
            })
        })
        .collect()
}

/// `Genotype.isHomRef()`: every allele called and the reference.
fn is_hom_ref(g: &Genotype) -> bool {
    !g.alleles.is_empty() && g.alleles.iter().all(|a| *a == Some(0))
}

/// `Genotype.isNoCall()`: every allele a no-call.
fn is_no_call(g: &Genotype) -> bool {
    !g.alleles.is_empty() && g.alleles.iter().all(Option::is_none)
}

/// `GATKVariantContextUtils.makeGenotypeCall` for the methods of [`GenotypeAssignmentMethod`]:
/// sets the alleles (indexes into `alleles_to_use`) and, for `USE_PLS_TO_ASSIGN` / `PREFER_PLS`
/// with alternates, the GQ of `gb`.
///
/// Except for `SET_TO_NO_CALL`, an original hom-ref or no-call with GQ 0 first becomes a no-call,
/// and with DP 0 too is stripped to its GT (`noPL().noDP().noAD().noGQ().noAttributes()`: the
/// FORMAT attributes `MIN_DP`, `SB`, `PGT`, `PID` and `PS` go as well). With `USE_PLS_TO_ASSIGN`,
/// a most likely genotype containing `<NON_REF>` becomes hom-ref with all-zero PLs (GVCF mode);
/// the GQ that follows (`log10PError(gq)` after the `log10PError(0)`) is still that genotype's
/// margin. `PREFER_PLS` keeps the original alleles (`bestMatchToOriginalGT`) when the likelihoods
/// are absent or not informative, else assigns as `USE_PLS_TO_ASSIGN`.
pub fn make_genotype_call(
    ploidy: usize,
    gb: &mut Genotype,
    method: GenotypeAssignmentMethod,
    genotype_likelihoods: Option<&[f64]>,
    alleles_to_use: &[Allele],
    original: &Genotype,
    original_alleles: &[Allele],
) -> Result<(), HcError> {
    if method != GenotypeAssignmentMethod::SetToNoCall
        && (is_hom_ref(original) || is_no_call(original))
        && original.gq == Some(0)
    {
        gb.alleles = vec![None; ploidy];
        if original.dp == Some(0) {
            gb.pl = None;
            gb.dp = None;
            gb.ad = None;
            gb.gq = None;
            gb.min_dp = None;
            gb.sb = None;
            gb.pgt = None;
            gb.pid = None;
            gb.ps = None;
            return Ok(());
        }
    }
    match method {
        GenotypeAssignmentMethod::SetToNoCall => gb.alleles = vec![None; ploidy],
        GenotypeAssignmentMethod::UsePlsToAssign | GenotypeAssignmentMethod::PreferPls => {
            match genotype_likelihoods {
                Some(gls)
                    if method == GenotypeAssignmentMethod::UsePlsToAssign
                        || is_informative(gls) =>
                {
                    let max_likelihood_index = max_element_index(gls);
                    let allele_counts =
                        GenotypeAlleleCounts::from_index(ploidy, max_likelihood_index)?;
                    let gq = gq_log10_from_likelihoods(max_likelihood_index, gls);
                    let final_alleles = allele_counts.allele_indices();
                    let non_ref = alleles_to_use.iter().position(Allele::is_non_ref);
                    if non_ref.is_some_and(|n| final_alleles.contains(&n)) {
                        // the reference is allelesToUse's first reference allele
                        let reference = alleles_to_use
                            .iter()
                            .position(Allele::is_reference)
                            .ok_or_else(|| {
                                err("no reference allele to assign (makeGenotypeCall)")
                            })?;
                        gb.alleles = vec![Some(reference); ploidy];
                        gb.pl = Some(vec![0; gls.len()]);
                        gb.gq = genotype_log10_p_error(0.0);
                    } else if max_likelihood_index == 0 && gq > SUM_GL_THRESH_NOCALL {
                        gb.alleles = vec![None; ploidy];
                    } else {
                        gb.alleles = final_alleles.into_iter().map(Some).collect();
                    }
                    if alleles_to_use.len() > 1 {
                        gb.gq = genotype_log10_p_error(gq);
                    }
                }
                _ => {
                    gb.alleles =
                        best_match_to_original_gt(original, original_alleles, alleles_to_use)
                }
            }
        }
        GenotypeAssignmentMethod::BestMatchToOriginal => {
            let pl0 = original.pl.as_ref().map(|p| p[0]);
            if original.gq == Some(0) && (pl0.is_none() || pl0 == Some(0)) {
                gb.alleles = vec![None; ploidy];
            } else {
                gb.alleles = best_match_to_original_gt(original, original_alleles, alleles_to_use);
            }
        }
    }
    Ok(())
}

/// `AlleleSubsettingUtils.subsetAlleles` for one genotype of `ploidy` (no allele-length
/// annotations): the PLs re-derived from the GLs (`-PL/10`) of the kept genotypes scaled to a
/// maximum of 0, the GQ kept only if the genotype had one, the call by `method`, the AD subset.
/// The phased flag and the FORMAT attributes (`MIN_DP`, `SB`, `PGT`, `PID`, `PS`) are copied
/// unchanged (`new GenotypeBuilder(g)` and the extended attributes; SB is not re-subset).
/// `alleles_to_keep[0]` must be the reference.
pub fn subset_alleles(
    g: &Genotype,
    ploidy: usize,
    original_alleles: &[Allele],
    alleles_to_keep: &[Allele],
    method: GenotypeAssignmentMethod,
) -> Result<Genotype, HcError> {
    if alleles_to_keep.is_empty() {
        return Err(err("must keep at least one allele"));
    }
    if !alleles_to_keep[0].is_reference() {
        return Err(err("First allele must be the reference allele"));
    }
    let new_to_old = permutation(original_alleles, alleles_to_keep)?;
    let indices = subsetted_pl_indices(ploidy, original_alleles.len(), &new_to_old)?;
    let expected = genotype_count(ploidy, original_alleles.len())?;

    let mut new_likelihoods: Option<Vec<f64>> = None;
    let mut new_log10_gq = f64::NEG_INFINITY;
    if let Some(pl) = &g.pl {
        let original_likelihoods = gls_from_pls(pl);
        if original_likelihoods.len() == expected {
            let mut v: Vec<f64> = indices.iter().map(|&i| original_likelihoods[i]).collect();
            scale_log_space_array(&mut v);
            if v.len() > 1 {
                new_log10_gq = gq_log10_from_likelihoods(max_element_index(&v), &v);
            } else {
                new_log10_gq = g.gq.unwrap_or(-1) as f64 / -10.0;
            }
            new_likelihoods = Some(v);
        }
    } else if let Some(gq) = g.gq {
        new_log10_gq = -0.1 * gq as f64;
    }

    // new GenotypeBuilder(g).noPL().noGQ().noAttributes().attributes(g's extended attributes)
    let mut gb = Genotype {
        alleles: g.alleles.clone(),
        pl: None,
        ad: g.ad.clone(),
        dp: g.dp,
        gq: None,
        min_dp: g.min_dp,
        sb: g.sb.clone(),
        phased: g.phased,
        pgt: g.pgt.clone(),
        pid: g.pid.clone(),
        ps: g.ps,
    };
    if new_log10_gq != f64::NEG_INFINITY && g.gq.is_some() {
        gb.gq = genotype_log10_p_error(new_log10_gq);
    }
    // gb.PL(double[]): GenotypeLikelihoods.fromLog10Likelihoods(...).getAsPLs()
    let Some(new_likelihoods) = new_likelihoods else {
        return Err(err(
            "the genotype has no likelihoods of the expected length to subset",
        ));
    };
    gb.pl = Some(pls_from_log10(&new_likelihoods));
    make_genotype_call(
        ploidy,
        &mut gb,
        method,
        Some(&new_likelihoods),
        alleles_to_keep,
        g,
        original_alleles,
    )?;
    if let (Some(ad), true) = (&g.ad, gb.ad.is_some()) {
        // getNewAlleleBasedReadCountAnnotation: <NON_REF> loses its count
        let mut new_ad: Vec<i32> = new_to_old.iter().map(|&o| ad[o]).collect();
        if let Some(n) = alleles_to_keep.iter().position(Allele::is_non_ref) {
            new_ad[n] = 0;
        }
        gb.ad = Some(new_ad);
    }
    Ok(gb)
}

/// `AlleleSubsettingUtils.calculateMostLikelyAlleles(vc, ploidy, numAltAllelesToKeep, false)`
/// for one genotype with `pls` and no `<NON_REF>` allele: the indexes of the alleles kept, in
/// allele order (the reference first).
pub fn calculate_most_likely_alleles(
    allele_count: usize,
    pls: &[i32],
    ploidy: usize,
    num_alt_alleles_to_keep: usize,
) -> Result<Vec<usize>, HcError> {
    calculate_most_likely_alleles_with_non_ref(
        allele_count,
        None,
        pls,
        ploidy,
        num_alt_alleles_to_keep,
    )
}

/// [`calculate_most_likely_alleles`] for a site whose `<NON_REF>` allele (if any) is at
/// `non_ref_index`: `<NON_REF>` is not a proper alternate (it is not counted against
/// `num_alt_alleles_to_keep`) and is always kept (`filterToMaxNumberOfAltAllelesBasedOnScores`).
pub fn calculate_most_likely_alleles_with_non_ref(
    allele_count: usize,
    non_ref_index: Option<usize>,
    pls: &[i32],
    ploidy: usize,
    num_alt_alleles_to_keep: usize,
) -> Result<Vec<usize>, HcError> {
    if ploidy == 0 {
        return Err(err(format!(
            "default ploidy must be > 0 but defaultPloidy={ploidy}"
        )));
    }
    if num_alt_alleles_to_keep == 0 {
        return Err(err(
            "numAltAllelesToKeep must be > 0, but numAltAllelesToKeep=0",
        ));
    }
    let number_of_alleles_that_arent_proper_alts = if non_ref_index.is_some() { 2 } else { 1 };
    if num_alt_alleles_to_keep >= allele_count - number_of_alleles_that_arent_proper_alts {
        return Ok((0..allele_count).collect());
    }
    // calculateLikelihoodSums(vc, ploidy, false)
    let gls = gls_from_pls(pls);
    let mut likelihood_sums = vec![0.0; allele_count];
    let best = max_element_index(&gls);
    let diff = (gls[best] - gls[0]).abs();
    let most_likely = GenotypeAlleleCounts::from_index(ploidy, best)?;
    for (allele, sum) in likelihood_sums.iter_mut().enumerate().skip(1) {
        if most_likely.contains_allele(allele) {
            *sum += diff;
        }
    }
    // filterToMaxNumberOfAltAllelesBasedOnScores: stable sort by Double.compare, descending
    let mut alts: Vec<usize> = (1..allele_count)
        .filter(|&n| Some(n) != non_ref_index)
        .collect();
    alts.sort_by(|&a, &b| double_compare(likelihood_sums[b], likelihood_sums[a]));
    alts.truncate(num_alt_alleles_to_keep);
    Ok((0..allele_count)
        .filter(|&i| i == 0 || Some(i) == non_ref_index || alts.contains(&i))
        .collect())
}

/// [`calculate_genotypes_vc`] on the context GATK builds for an event
/// (`EventCall::vc_with_genotype`: the merged site with a no-call genotype carrying the PLs), in
/// the event's mode.
pub fn calculate_genotypes(
    call: &EventCall,
    ploidy: usize,
    upstream_deletions: &UpstreamDeletions,
) -> Result<Option<VariantContext>, HcError> {
    calculate_genotypes_vc(
        &call.vc_with_genotype(ploidy),
        ploidy,
        upstream_deletions,
        call.mode,
    )
}

/// `GenotypingEngine.calculateGenotypes(vc, gpc, [])` (see the module documentation) with the
/// settings of `mode`. `vc` has one genotype of `ploidy` alleles with PLs; the deletions are only
/// read.
pub fn calculate_genotypes_vc(
    vc: &VariantContext,
    ploidy: usize,
    upstream_deletions: &UpstreamDeletions,
    mode: CallingMode,
) -> Result<Option<VariantContext>, HcError> {
    let Some(g) = vc.genotype.as_ref() else {
        return Ok(None);
    };
    // cannotBeGenotyped
    if vc.alleles.len() > MAX_DIPLOID_ALT_ALLELES_THAT_CAN_BE_GENOTYPED {
        return Ok(None);
    }
    let Some(pl) = g.pl.as_ref() else {
        return Ok(None);
    };

    let mut reduced_alleles: Vec<Allele> = vc.alleles.clone();
    let mut reduced_pl: Vec<i32> = pl.clone();
    if MAX_ALTERNATE_ALLELES < vc.alleles.len() - 1 {
        let non_ref_index = vc.alleles.iter().position(Allele::is_non_ref);
        let keep: Vec<Allele> = calculate_most_likely_alleles_with_non_ref(
            vc.alleles.len(),
            non_ref_index,
            pl,
            ploidy,
            MAX_ALTERNATE_ALLELES,
        )?
        .into_iter()
        .map(|i| vc.alleles[i].clone())
        .collect();
        // keep has at least 1 + MAX_ALTERNATE_ALLELES alleles, never the reference alone
        let reduced = subset_alleles(
            g,
            ploidy,
            &vc.alleles,
            &keep,
            GenotypeAssignmentMethod::BestMatchToOriginal,
        )?;
        reduced_alleles = keep;
        reduced_pl = reduced.pl.unwrap_or_default();
    }

    let af = af_calculator::calculate(&gls_from_pls(&reduced_pl), &reduced_alleles, ploidy)?;

    // calculateOutputAlleleSubset
    let threshold = mode.standard_confidence_for_calling();
    let alternative_allele_count = reduced_alleles.len() - 1;
    let mut output_alts: Vec<Allele> = Vec::new();
    let mut mle_counts: Vec<i32> = Vec::new();
    let mut site_is_monomorphic = true;
    for (i, allele) in reduced_alleles.iter().enumerate().skip(1) {
        let is_non_ref_which_is_lone_alt_allele =
            alternative_allele_count == 1 && allele.is_non_ref();
        let is_plausible = af.passes_threshold(i - 1, threshold);
        let is_spurious_spanning_deletion = allele.is_spanning_deletion()
            && !upstream_deletions.is_vc_covered_by_deletion(vc.contig, vc.start);
        let to_output =
            (is_plausible || mode.force_keep_allele(allele) || is_non_ref_which_is_lone_alt_allele)
                && !is_spurious_spanning_deletion;
        site_is_monomorphic &= !(is_plausible && !is_spurious_spanning_deletion);
        if to_output {
            output_alts.push(allele.clone());
            mle_counts.push(af.mle_counts[i - 1]);
        }
    }

    // passesEmitThreshold: EMIT_VARIANTS_ONLY needs a polymorphic site, whose confidence is
    // log10ProbOnlyRefAlleleExists. A monomorphic site passes only with a first output alternate
    // <NON_REF>; its confidence is then log10ProbOnlyRefAlleleExists too (annotateAllSitesWithPLs,
    // which GVCF mode sets and whose <NON_REF> it needs), so log10ProbVariantPresent is never
    // used.
    let first_alt_is_not_non_ref = no_alleles_or_first_allele_is_not_non_ref(&output_alts);
    if site_is_monomorphic && first_alt_is_not_non_ref {
        return Ok(None);
    }
    if site_is_monomorphic && !mode.annotate_all_sites_with_pls() {
        return Err(err(
            "a monomorphic site with <NON_REF> first is only called in GVCF mode (log10ProbVariantPresent is not ported)",
        ));
    }
    let log10_confidence = af.log10_p_no_variant + 0.0;
    let phred_scaled_confidence = (-10.0 * log10_confidence) + 0.0;
    let passes_emit_threshold = !site_is_monomorphic && phred_scaled_confidence >= threshold;
    if !passes_emit_threshold && first_alt_is_not_non_ref {
        return Ok(None);
    }
    if output_alts.len() == 1 && output_alts[0].is_span_del() {
        return Ok(None);
    }
    // passesCallThreshold: below it GATK sets LowQual. In normal mode every call here passed
    // the same threshold to be emitted; in GVCF mode the threshold is -0.0 and the confidence is
    // never negative.
    let passes_call_threshold = phred_scaled_confidence >= threshold;

    let mut output_alleles = Vec::with_capacity(1 + output_alts.len());
    output_alleles.push(vc.reference().clone());
    output_alleles.extend(output_alts);
    // output_alleles has an alternate (a polymorphic site, or <NON_REF>): subsetAlleles, never
    // subsetToRefOnly
    let genotype = subset_alleles(
        g,
        ploidy,
        &vc.alleles,
        &output_alleles,
        mode.assignment_method(),
    )?;

    // composeCallAttributes: MLEAC, MLEAF = min(1, AC / AN)
    let an = genotype.alleles.iter().filter(|a| a.is_some()).count() as i64;
    let mle_frequencies: Vec<f64> = mle_counts
        .iter()
        .map(|&ac| jmath::min(1.0, ac as f64 / an as f64))
        .collect();

    let mut call = VariantContext::new(vc.contig, vc.start, vc.end, output_alleles)?;
    if !passes_call_threshold {
        call.filters = Some(vec![LOW_QUAL_FILTER_NAME.to_string()]);
    }
    call.genotype = Some(genotype);
    // getPhredScaledQual() = log10PError * -10 + 0.0
    call.qual = Some((log10_confidence * -10.0) + 0.0);
    call.info.insert(
        MLE_ALLELE_COUNT_KEY.to_string(),
        InfoValue::IntList(mle_counts),
    );
    call.info.insert(
        MLE_ALLELE_FREQUENCY_KEY.to_string(),
        InfoValue::DoubleList(mle_frequencies),
    );
    Ok(Some(call))
}

/// `GATKVariantContextUtils.reverseTrimAlleles` (`trimAlleles(vc, false, true)`): removes the
/// bases shared at the end of every allele (`*` and symbolic alleles excepted), keeping at least
/// one base; unchanged when some allele other than `*` has one base. The genotype keeps its allele
/// indexes; INFO, QUAL and filters are kept.
pub fn reverse_trim_alleles(vc: &VariantContext) -> Result<VariantContext, HcError> {
    if vc.alleles.len() <= 1
        || vc
            .alleles
            .iter()
            .any(|a| a.length() == 1 && !a.is_span_del())
    {
        return Ok(vc.clone());
    }
    let trimmable = |a: &Allele| !a.is_symbolic() && !a.is_span_del();
    let sequences: Vec<&[u8]> = vc
        .alleles
        .iter()
        .filter(|a| trimmable(a))
        .map(|a| a.bases.as_slice())
        .collect();
    let mut ranges: Vec<IndexRange> = vc
        .alleles
        .iter()
        .filter(|a| trimmable(a))
        .map(|a| IndexRange::new(0, a.length() as i32))
        .collect();
    let (left, right) = normalize_alleles(&sequences, &mut ranges, 0, true)?;
    let end_trim = right;
    let start_trim = -left;
    let empty_allele = ranges.iter().any(|r| r.size() == 0);
    let restore_one_base_at_end = empty_allele && start_trim == 0;
    let end_bases_to_clip = if restore_one_base_at_end {
        end_trim - 1
    } else {
        end_trim
    };
    // trimAlleles(vc, -1, endBasesToClip)
    if end_bases_to_clip == 0 {
        return Ok(vc.clone());
    }
    let rev_trim = end_bases_to_clip as usize;
    let mut alleles = Vec::with_capacity(vc.alleles.len());
    for a in &vc.alleles {
        if !trimmable(a) {
            alleles.push(a.clone());
        } else {
            let end = a.length().checked_sub(rev_trim).ok_or_else(|| {
                err(format!(
                    "reverse trimming {rev_trim} bases from allele {a} (Arrays.copyOfRange)"
                ))
            })?;
            alleles.push(Allele::create(&a.bases[..end], a.is_ref)?);
        }
    }
    let start = vc.start;
    let stop = start + alleles[0].length() as i32 - 1;
    let mut out = VariantContext::new(vc.contig, start, stop, alleles)?;
    out.genotype = vc.genotype.clone();
    out.info = vc.info.clone();
    out.qual = vc.qual;
    out.filters = vc.filters.clone();
    Ok(out)
}
