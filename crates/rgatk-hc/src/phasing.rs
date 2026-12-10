// Ported from GATK 4.6.2.0 AssemblyBasedCallerUtils.java (phaseCalls, constructHaplotypeMapping,
// constructPhaseSetMapping, constructPhaseGroups, phaseVC and their helpers, PhaseGroup) and
// HaplotypeCallerGenotypingEngine.java (calledHaplotypes) (Copyright Broad Institute, Inc.;
// Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk
// contributors, 2026.
// The genotype type test follows htsjdk 4.2.0 (MIT) Genotype.determineType.
//! Physical phasing: `AssemblyBasedCallerUtils.phaseCalls` (AssemblyBasedCallerUtils.java:
//! 728-1000), which `HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods` runs on a
//! region's annotated calls when physical phasing is on (HaplotypeCallerGenotypingEngine.java:
//! 290): `-ERC GVCF` at ploidy 2 (HaplotypeCallerEngine.java:378-397), before `callRegion` builds
//! the variant span's reference model.
//!
//! Haplotypes are indexes into `event_maps` (the region's genotyping haplotypes, each with its
//! `EventMap`). GATK keeps them in `HashSet<Haplotype>`s, equal by bases (Haplotype.java:164-174);
//! a region's trimmed haplotypes have distinct bases (`AssemblyResultSet.trimTo` merges
//! duplicates), so a haplotype is its index. The sets are only compared by size, `containsAll`,
//! `retainAll` and an empty intersection, so their iteration order never matters; ordered sets
//! are used here.

use std::collections::BTreeSet;

use crate::error::HcError;
use crate::events::EventMap;
use crate::variant::{Allele, Genotype, VariantContext};

/// `AssemblyBasedCallerUtils.PhaseGroup`: the `PGT` description and the index of the genotype
/// allele that must be the site-specific alternate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum PhaseGroup {
    Phase01,
    Phase10,
}

impl PhaseGroup {
    fn description(self) -> &'static str {
        match self {
            PhaseGroup::Phase01 => "0|1",
            PhaseGroup::Phase10 => "1|0",
        }
    }

    fn alt_allele_index(self) -> usize {
        match self {
            PhaseGroup::Phase01 => 1,
            PhaseGroup::Phase10 => 0,
        }
    }

    fn opposite(self) -> PhaseGroup {
        match self {
            PhaseGroup::Phase01 => PhaseGroup::Phase10,
            PhaseGroup::Phase10 => PhaseGroup::Phase01,
        }
    }
}

/// `Allele.UNSPECIFIED_ALTERNATE_ALLELE_STRING` (`<*>`), which `isNonRefAllele` also accepts.
const UNSPECIFIED_ALTERNATE: &[u8] = b"<*>";

/// `isSiteSpecificAltAllele`: not the reference, not `<NON_REF>` (nor `<*>`), not `*`.
fn is_site_specific_alt_allele(a: &Allele) -> bool {
    !(a.is_ref || a.is_non_ref() || a.bases == UNSPECIFIED_ALTERNATE || a.is_span_del())
}

/// `phaseCalls(calls, calledHaplotypes)`: `called_haplotypes` are indexes into `event_maps`.
/// Each phase group of two or more calls gets, on every genotype of each member, `phased`, `PID`
/// `<start>_<REF>_<ALT0>` and `PS` `<start>` of the group's first call, and `PGT` of the member's
/// phase; a het genotype whose allele at the phase's alternate index is not the call's
/// site-specific alternate is reversed. Calls in no group are returned unchanged.
pub fn phase_calls(
    calls: Vec<VariantContext>,
    called_haplotypes: &BTreeSet<usize>,
    event_maps: &[EventMap],
) -> Result<Vec<VariantContext>, HcError> {
    if let Some(&h) = called_haplotypes.iter().find(|&&h| h >= event_maps.len()) {
        return Err(HcError::Internal(format!(
            "called haplotype {h} of {} haplotypes",
            event_maps.len()
        )));
    }
    // construct a mapping from alternate allele to the set of haplotypes that contain that allele
    let haplotype_map = construct_haplotype_mapping(&calls, called_haplotypes, event_maps);
    // construct a mapping from call to phase set ID
    let phase_set_mapping = construct_phase_set_mapping(&haplotype_map);
    let mut ids: Vec<usize> = phase_set_mapping.iter().flatten().map(|p| p.0).collect();
    ids.sort_unstable();
    ids.dedup();
    let unique_counter_end_value = ids.len();
    construct_phase_groups(calls, &phase_set_mapping, unique_counter_end_value)
}

/// `constructHaplotypeMapping`: per call, the called haplotypes whose events include one at the
/// call's start with the call's site-specific alternate allele; empty unless the call has exactly
/// one site-specific alternate.
fn construct_haplotype_mapping(
    calls: &[VariantContext],
    called_haplotypes: &BTreeSet<usize>,
    event_maps: &[EventMap],
) -> Vec<BTreeSet<usize>> {
    calls
        .iter()
        .map(|call| {
            let mut site_specific = call
                .alternate_alleles()
                .iter()
                .filter(|a| is_site_specific_alt_allele(a));
            // don't try to phase if there is not exactly 1 alternate allele
            let (Some(alt), None) = (site_specific.next(), site_specific.next()) else {
                return BTreeSet::new();
            };
            // Event.altAllele() equals the call's alternate: the same bases, both non-reference
            called_haplotypes
                .iter()
                .copied()
                .filter(|&h| {
                    event_maps[h]
                        .events()
                        .any(|e| e.start == call.start && e.alt_allele == alt.bases)
                })
                .collect()
        })
        .collect()
}

/// `constructPhaseSetMapping`: per call, its phase set ID and phase, or None; all None when the
/// region is unphasable (a comp already mapped while its call is not).
fn construct_phase_set_mapping(
    haplotype_map: &[BTreeSet<usize>],
) -> Vec<Option<(usize, PhaseGroup)>> {
    // count the total number of alternate haplotypes
    let haplotypes_with_called_variants: BTreeSet<usize> =
        haplotype_map.iter().flatten().copied().collect();
    let total_available_haplotypes = haplotypes_with_called_variants.len();

    let num_calls = haplotype_map.len();
    let mut mapping: Vec<Option<(usize, PhaseGroup)>> = vec![None; num_calls];
    let mut unique_counter = 0;

    // use the haplotype mapping to connect variants that are always/never present on the same
    // haplotypes
    for i in 0..num_calls.saturating_sub(1) {
        let haplotypes_with_call = &haplotype_map[i];
        if haplotypes_with_call.is_empty() {
            continue;
        }
        // NB: not necessarily a homozygous genotype (the reference haplotype is not considered)
        let call_is_on_all_alt_haps = haplotypes_with_call.len() == total_available_haplotypes;
        // the call's haplotypes still available for phasing downstream
        let mut call_haplotypes_available_for_phasing = haplotypes_with_call.clone();

        for j in i + 1..num_calls {
            let haplotypes_with_comp = &haplotype_map[j];
            if haplotypes_with_comp.is_empty() {
                continue;
            }
            let comp_is_on_all_alt_haps = haplotypes_with_comp.len() == total_available_haplotypes;

            if haplotypes_with_call == haplotypes_with_comp
                || (call_is_on_all_alt_haps
                    && haplotypes_with_comp.is_subset(&call_haplotypes_available_for_phasing))
                || comp_is_on_all_alt_haps
            {
                if mapping[i].is_none() {
                    // the comp in phase with another variant but not with the call: unphasable
                    if mapping[j].is_some() {
                        return vec![None; num_calls];
                    }
                    // "0|1" even for homozygous variants
                    mapping[i] = Some((unique_counter, PhaseGroup::Phase01));
                    mapping[j] = Some((unique_counter, PhaseGroup::Phase01));
                    // narrow the call's haplotypes to the comp's for further phasing
                    call_haplotypes_available_for_phasing
                        .retain(|h| haplotypes_with_comp.contains(h));
                    unique_counter += 1;
                } else if mapping[j].is_none() {
                    // part of an existing group: that group's ID and phase
                    mapping[j] = mapping[i];
                }
            } else if haplotypes_with_call.len() + haplotypes_with_comp.len()
                == total_available_haplotypes
                && haplotypes_with_call.is_disjoint(haplotypes_with_comp)
            {
                // the variants are apart on *all* alternate haplotypes
                match mapping[i] {
                    None => {
                        // the comp in phase with another variant but not with the call:
                        // unphasable
                        if mapping[j].is_some() {
                            return vec![None; num_calls];
                        }
                        mapping[i] = Some((unique_counter, PhaseGroup::Phase01));
                        mapping[j] = Some((unique_counter, PhaseGroup::Phase10));
                        unique_counter += 1;
                    }
                    // part of an existing group: that group's ID, the opposite phase
                    Some((id, phase)) => {
                        if mapping[j].is_none() {
                            mapping[j] = Some((id, phase.opposite()));
                        }
                    }
                }
            }
        }
    }
    mapping
}

/// `constructPhaseGroups`: the calls of each group ID below `index_to`, in call order, phased
/// with the first one's unique ID and start. A group of fewer than 2 calls is GATK's
/// `IllegalStateException`.
fn construct_phase_groups(
    mut calls: Vec<VariantContext>,
    mapping: &[Option<(usize, PhaseGroup)>],
    index_to: usize,
) -> Result<Vec<VariantContext>, HcError> {
    for count in 0..index_to {
        let members: Vec<(usize, PhaseGroup)> = mapping
            .iter()
            .enumerate()
            .filter_map(|(k, m)| match *m {
                Some((id, phase)) if id == count => Some((k, phase)),
                _ => None,
            })
            .collect();
        if members.len() < 2 {
            return Err(HcError::Internal(
                "Somehow we have a group of phased variants that has fewer than 2 members"
                    .to_owned(),
            ));
        }
        // a unique ID based on the leftmost one; the phase set is its position
        let first = &calls[members[0].0];
        let unique_id = create_unique_id(first);
        let phase_set_id = first.start;
        for &(k, phase) in &members {
            phase_vc(&mut calls[k], &unique_id, phase, phase_set_id);
        }
    }
    Ok(calls)
}

/// `createUniqueID`: `<start>_<REF>_<first ALT>` from display strings (the first alternate may be
/// `*`).
fn create_unique_id(vc: &VariantContext) -> String {
    let alt0 = vc
        .alternate_alleles()
        .first()
        .map(Allele::display_string)
        .unwrap_or_default();
    format!("{}_{}_{}", vc.start, vc.reference().display_string(), alt0)
}

/// htsjdk `Genotype.isHet()`: no no-call allele, and two alleles differ.
fn is_het(g: &Genotype) -> bool {
    let Some(first) = g.alleles.first() else {
        return false;
    };
    g.alleles.iter().all(Option::is_some) && g.alleles.iter().any(|a| a != first)
}

/// `phaseVC`: every genotype phased with the attributes; a het genotype reversed when its allele
/// at the phase's alternate index is not site-specific.
fn phase_vc(vc: &mut VariantContext, id: &str, phase: PhaseGroup, phase_set_id: i32) {
    let alleles = &vc.alleles;
    if let Some(g) = vc.genotype.as_mut() {
        if is_het(g) {
            // is_het holds at least two called alleles; read through get() all the same
            let at = g.alleles.get(phase.alt_allele_index()).copied().flatten();
            if !at
                .and_then(|ix| alleles.get(ix))
                .is_some_and(is_site_specific_alt_allele)
            {
                g.alleles.reverse();
            }
        }
        g.phased = true;
        g.pid = Some(id.to_owned());
        g.pgt = Some(phase.description().to_owned());
        g.ps = Some(phase_set_id);
    }
}
