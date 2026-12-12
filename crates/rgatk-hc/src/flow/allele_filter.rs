// Ported from GATK 4.6.2.0 AlleleFiltering.java, AlleleFilteringHC.java, OccurrenceMatrix.java,
// InverseAllele.java, BaseUtils.java, AlleleLikelihoods.java (removeAllelesToSubset) and
// HaplotypeCallerEngine.java (Copyright Broad Institute, Inc.; Apache License 2.0, see
// LICENSE-APACHE-2.0 and NOTICE), and htsjdk 4.2.0 SimpleAllele.java (hashCode; MIT). Changes:
// translated to Rust by rgatk contributors, 2026.

//! Flow mode's allele filtering (`--flow-filter-alleles`, GATK's `AlleleFilteringHC
//! .filterAlleles`, run by `HaplotypeCallerEngine.callRegion` after the likelihoods and the
//! homopolymer uncollapse): haplotypes that contribute weak or strand-biased alleles are dropped
//! before genotyping.
//!
//! 1. Each haplotype's events are rebuilt from its CIGAR (`buildEventMapsForHaplotypes`,
//!    `maxMnpDistance` 0).
//! 2. Two events are linked when no haplotype carries both and their starts are at most 3 apart,
//!    or at most 20 apart with the reference haplotype carrying either one giving sequences equal
//!    up to one homopolymer length ([`equal_up_to_hmer_change`]). The connected sets (every event
//!    in one, singletons too) come from a union-find; their order does not matter, since every set
//!    starts again from all haplotypes and the outputs are unions.
//! 3. Per set, until nothing is removed: the active alleles (events of the set on the active
//!    haplotypes, in the active `HashSet`'s iteration order, first occurrence kept; the set is
//!    `new HashSet<>(readLikelihoods.alleles())`); per allele
//!    the reads marginalised to {allele, its inverse} (the haplotypes carrying it, the others), its
//!    RPL (`min(PL[1] - PL[0], PL[2] - PL[0])` of `[inverse, allele]` genotyped at the RPL ploidy)
//!    and SOR (the whole-coverage strand table); candidates by RPL above -30 or SOR above 3; any
//!    candidate flags every active allele's start as suspicious; the first candidate's
//!    haplotypes are disabled when more than one allele is active, or when the only one has
//!    RPL >= 0. They leave the active set by `activeHaplotypes.removeAll(list)`, the list being
//!    the active haplotypes carrying the allele in the likelihoods' order: `AbstractSet
//!    .removeAll` calls `remove` per list element when the set is larger than the list, and
//!    otherwise (the list holds every active haplotype) removes through the set's iterator, which
//!    leaves a tree bin's order otherwise alone ([`JavaHashOrder::remove_all`]).
//! 4. The kept haplotypes go into a `HashSet`, then a `HashMap` (`removeAllelesToSubset`), and the
//!    likelihoods are marginalised in that map's order: **the haplotype order genotyping sees is
//!    Java `HashMap` iteration order**, modelled by [`JavaHashOrder`] with GATK's
//!    `Haplotype.hashCode` (`Arrays.hashCode(getBases())`).
//!
//! Tree bins (9 or more haplotypes in one bin of a table of 64 or more) are modelled, from the
//! clean-room spec `hashmap-tree-bins.md`. The one case that stays an error is haplotypes with
//! equal hash codes but different bases meeting in a tree bin: `Haplotype` is not
//! self-comparable, so Java orders them by identity hash codes, which no run reproduces. That is
//! `HcError::Internal`, never a guess. With `RGATK_HC_STATS=1` a region whose allele filtering
//! treeified a bin is named on stderr (`RGATK_HC_STATS flow allele filter tree bin at …`, in the
//! order the workers finish).
//!
//! GATK's `InverseAllele` is [`FilterAllele::Inverse`], a reference-flagged allele; the order of
//! the two-allele map (`HashMap` of the alternate `Allele` and its `InverseAllele`) is modelled
//! too, since it decides the best allele of a read with a NaN likelihood.

use std::collections::{BTreeSet, HashMap};

use rgatk_java::arrays_hash_code_bytes;
use rgatk_java::hash_order::{JavaHashOrder, Nondeterministic};

use crate::annotate::strand_bias::{calculate_sor, contingency_table_wrt_all, Table};
use crate::error::HcError;
use crate::events::{event_map_from_haplotype_with_mnp_distance, Event};
use crate::flow::{FILTER_ALLELES_QUAL_THRESHOLD, FILTER_ALLELES_SOR_THRESHOLD};
use crate::gatk_math::pls_from_log10;
use crate::genotype_likelihoods::compute_log10_genotype_likelihoods_from_rows;
use crate::haplotype::Haplotype;
use crate::likelihoods::{AlleleLikelihoods, ReferenceFlag};
use crate::profile::RegionSpan;

/// The two alleles of an allele's matrix (`getAlleleLikelihoodMatrix`): `Alt` is the event's
/// alternate allele, `Inverse` GATK's `InverseAllele.of(alt, true)`, flagged as the reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FilterAllele {
    Inverse,
    Alt,
}

impl ReferenceFlag for FilterAllele {
    fn is_reference(&self) -> bool {
        matches!(self, FilterAllele::Inverse)
    }
}

/// The ploidy of the RPL genotyping: the sample ploidy, but at least 2 (GATK reads `PL[2]`, so
/// it fails at ploidy 1; rgatk's rule for `--sample-ploidy 1` is to filter as a diploid).
pub fn rpl_ploidy(sample_ploidy: usize) -> usize {
    sample_ploidy.max(2)
}

/// The next homopolymer of `bases` from `*at`: its base and length (`BaseUtils.HmerIterator`).
fn next_hmer(bases: &[u8], at: &mut usize) -> (u8, usize) {
    let base = bases[*at];
    let start = *at;
    *at += 1;
    while *at < bases.len() && bases[*at] == base {
        *at += 1;
    }
    (base, *at - start)
}

/// `BaseUtils.equalUpToHmerChange(a, b)` (BaseUtils.java:360-428): walking both homopolymer by
/// homopolymer, every pair has the same base, at most one pair differs in length, and both end
/// together. The lengths are boxed `Integer`s compared with `==` (identity), so equal lengths of
/// 128 or more (outside the `Integer` cache) count as a difference.
pub fn equal_up_to_hmer_change(a: &[u8], b: &[u8]) -> bool {
    let (mut i, mut j) = (0, 0);
    let mut acceptable_diff_found = false;
    while i < a.len() && j < b.len() {
        let (b1, l1) = next_hmer(a, &mut i);
        let (b2, l2) = next_hmer(b, &mut j);
        if b1 != b2 {
            return false;
        }
        if l1 == l2 && l1 <= 127 {
            continue;
        }
        if acceptable_diff_found {
            return false;
        }
        acceptable_diff_found = true;
    }
    (i < a.len()) == (j < b.len())
}

/// `identifyBadAlleles(rpls, sors, alleles, qualThreshold, sorThreshold)` (AlleleFiltering.java
/// :284-318), as indexes into the alleles: the indexes stably sorted by RPL; from the end, while
/// the RPL is above `-qual_threshold` (worst first; among equal RPLs the later index first); then
/// from the end over all, those with SOR above `sor_threshold` not yet listed.
pub fn identify_bad_alleles(
    rpl: &[i32],
    sor: &[f64],
    qual_threshold: f64,
    sor_threshold: f64,
) -> Vec<usize> {
    let mut order: Vec<usize> = (0..rpl.len()).collect();
    order.sort_by_key(|&i| rpl[i]);
    let threshold = -qual_threshold;
    let mut result = Vec::new();
    for &i in order.iter().rev() {
        if f64::from(rpl[i]) > threshold {
            result.push(i);
        } else {
            break;
        }
    }
    for &i in order.iter().rev() {
        if sor[i] > sor_threshold && !result.contains(&i) {
            result.push(i);
        }
    }
    result
}

/// What allele filtering hands on.
#[derive(Debug)]
pub struct AlleleFilterOutcome {
    /// The kept haplotypes' likelihoods (`removeAllelesToSubset`): the alleles index the
    /// `haplotypes` given to [`filter_alleles`], in Java `HashMap` order; the reference index is
    /// the reference haplotype's place. The reads are the input's and the filtered evidence is
    /// shared with it, as GATK's `marginalize` shares it.
    pub likelihoods: AlleleLikelihoods<usize>,
    /// `suspiciousLocations`: the starts of the active alleles of every iteration that had a
    /// candidate (`SUSP_NOISY_ADJACENT_TP_VARIANT`).
    pub suspicious: BTreeSet<i32>,
    /// The number of haplotypes before filtering (`ASSEMBLED_HAPS`).
    pub assembled_haps: usize,
    /// The number removed (`setFilteredHaplotypeCount`, `FILTERED_HAPS`).
    pub filtered_haps: usize,
}

/// What genotyping and the annotations need of an [`AlleleFilterOutcome`] besides its
/// likelihoods.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AlleleFilterSummary {
    /// [`AlleleFilterOutcome::suspicious`].
    pub suspicious: BTreeSet<i32>,
    /// [`AlleleFilterOutcome::assembled_haps`].
    pub assembled_haps: usize,
    /// [`AlleleFilterOutcome::filtered_haps`].
    pub filtered_haps: usize,
}

/// One active allele of one iteration, as GATK's debug log shows it.
#[derive(Clone, Debug)]
pub struct FilterAlleleStats {
    pub event: Event,
    /// The active haplotypes carrying the event, and the others.
    pub alt_haplotypes: usize,
    pub not_haplotypes: usize,
    /// The `[inverse, allele]` genotype PLs.
    pub pls: Vec<i32>,
    pub rpl: i32,
    pub table: Table,
    pub sor: f64,
}

/// One iteration of an allele set: its active alleles in order, and the allele removed.
#[derive(Clone, Debug)]
pub struct FilterIteration {
    pub alleles: Vec<FilterAlleleStats>,
    pub removed: Option<Event>,
}

/// A haplotype as a `HashSet`/`HashMap` key: GATK's `equals` on the haplotype; `pos` is its
/// place in the likelihoods' allele list.
#[derive(Clone, Copy, Debug)]
struct HapKey<'a> {
    pos: usize,
    hap: &'a Haplotype,
}

impl PartialEq for HapKey<'_> {
    fn eq(&self, other: &Self) -> bool {
        self.hap == other.hap
    }
}

impl Eq for HapKey<'_> {}

/// A likelihood allele that keeps its reference flag through `marginalize`.
#[derive(Clone, Copy, Debug)]
struct Kept {
    allele: usize,
    is_ref: bool,
}

impl ReferenceFlag for Kept {
    fn is_reference(&self) -> bool {
        self.is_ref
    }
}

/// Disjoint sets over `0..n` (union by smaller root, path halving).
struct DisjointSets {
    parent: Vec<usize>,
}

impl DisjointSets {
    fn new(n: usize) -> Self {
        DisjointSets {
            parent: (0..n).collect(),
        }
    }

    fn root(&mut self, mut x: usize) -> usize {
        while self.parent[x] != x {
            self.parent[x] = self.parent[self.parent[x]];
            x = self.parent[x];
        }
        x
    }

    fn join(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.root(a), self.root(b));
        if ra != rb {
            let (lo, hi) = if ra < rb { (ra, rb) } else { (rb, ra) };
            self.parent[hi] = lo;
        }
    }
}

/// `filterAlleles(readLikelihoods, paddedRefLoc.start, suspiciousLocations)` with the event maps
/// built first, as HaplotypeCallerEngine.java:926-938 runs it. `likelihoods.alleles` index
/// `haplotypes` (the trimmed or uncollapsed list); `full_ref` starts at `padded_ref_loc.0`.
/// `rpl_ploidy` is the RPL genotyping's ploidy ([`rpl_ploidy`]); below 2 it is GATK's
/// `ArrayIndexOutOfBoundsException`. Haplotypes with equal hash codes meeting in a `HashMap`
/// tree bin (an order that depends on identity hash codes) are `HcError::Internal` naming
/// `contig_name:region.start-region.end`.
pub fn filter_alleles(
    likelihoods: &AlleleLikelihoods<usize>,
    haplotypes: &[Haplotype],
    full_ref: &[u8],
    padded_ref_loc: (i32, i32),
    rpl_ploidy: usize,
    region: &RegionSpan,
    contig_name: &str,
) -> Result<AlleleFilterOutcome, HcError> {
    run(
        likelihoods,
        haplotypes,
        full_ref,
        padded_ref_loc,
        rpl_ploidy,
        region,
        contig_name,
        None,
    )
}

/// [`filter_alleles`], also returning every set's iterations (the sets in rgatk's order, which
/// need not be GATK's: the sets are independent).
pub fn filter_alleles_traced(
    likelihoods: &AlleleLikelihoods<usize>,
    haplotypes: &[Haplotype],
    full_ref: &[u8],
    padded_ref_loc: (i32, i32),
    rpl_ploidy: usize,
    region: &RegionSpan,
    contig_name: &str,
) -> Result<(AlleleFilterOutcome, Vec<Vec<FilterIteration>>), HcError> {
    let mut trace = Vec::new();
    let outcome = run(
        likelihoods,
        haplotypes,
        full_ref,
        padded_ref_loc,
        rpl_ploidy,
        region,
        contig_name,
        Some(&mut trace),
    )?;
    Ok((outcome, trace))
}

fn npe() -> HcError {
    HcError::Flow("java.lang.NullPointerException".into())
}

#[allow(clippy::too_many_arguments)]
fn run(
    likelihoods: &AlleleLikelihoods<usize>,
    haplotypes: &[Haplotype],
    full_ref: &[u8],
    padded_ref_loc: (i32, i32),
    rpl_ploidy: usize,
    region: &RegionSpan,
    contig_name: &str,
    mut trace: Option<&mut Vec<Vec<FilterIteration>>>,
) -> Result<AlleleFilterOutcome, HcError> {
    let tree_bin = |_: Nondeterministic| {
        HcError::Internal(format!(
            "Java HashMap tree bin with equal hash codes in allele filtering at {contig_name}:{}-{} \
             (the order depends on identity hash codes)",
            region.start, region.end
        ))
    };
    let mut treeifies = 0;
    let haps: Vec<&Haplotype> = likelihoods
        .alleles
        .iter()
        .map(|&a| {
            haplotypes.get(a).ok_or_else(|| {
                HcError::Internal(format!("haplotype {a} of the likelihoods does not exist"))
            })
        })
        .collect::<Result<_, _>>()?;
    let n = haps.len();
    let hashes: Vec<i32> = haps.iter().map(|h| h.java_hash_code()).collect();
    let key = |p: usize| HapKey {
        pos: p,
        hap: haps[p],
    };

    // 1. each haplotype's events (columns: the distinct events, by Event.equals)
    let mut columns: Vec<Event> = Vec::new();
    let mut column_of: HashMap<(i32, Vec<u8>, Vec<u8>), usize> = HashMap::new();
    let mut hap_events: Vec<Vec<usize>> = Vec::with_capacity(n);
    for h in &haps {
        let map = event_map_from_haplotype_with_mnp_distance(h, full_ref, padded_ref_loc.0, 0)?;
        let mut cols = Vec::new();
        for e in map.events() {
            let id = (e.start, e.ref_allele.clone(), e.alt_allele.clone());
            let c = *column_of.entry(id).or_insert_with(|| {
                columns.push(e.clone());
                columns.len() - 1
            });
            cols.push(c);
        }
        hap_events.push(cols);
    }
    let m = columns.len();

    // 2. the sets: events never on one haplotype, close or equal up to an hmer change
    let mut carriers: Vec<Vec<bool>> = vec![vec![false; n]; m];
    for (p, cols) in hap_events.iter().enumerate() {
        for &c in cols {
            carriers[c][p] = true;
        }
    }
    let ref_hap = haps.iter().find(|h| h.is_ref).copied();
    let mut sets = DisjointSets::new(m);
    for i in 0..m {
        for j in i + 1..m {
            if (0..n).any(|p| carriers[i][p] && carriers[j][p]) {
                continue;
            }
            let distance = (columns[i].start - columns[j].start).abs();
            if distance > 20 {
                continue;
            }
            // filterSameUpToHmerPairs runs on every pair within 20, the close ones included
            let same_up_to_hmer = same_up_to_hmer(ref_hap, &columns[i], &columns[j])?;
            if distance <= 3 || same_up_to_hmer {
                sets.join(i, j);
            }
        }
    }
    let mut set_of_root: HashMap<usize, usize> = HashMap::new();
    let mut set_of: Vec<usize> = Vec::with_capacity(m);
    for c in 0..m {
        let r = sets.root(c);
        let next = set_of_root.len();
        set_of.push(*set_of_root.entry(r).or_insert(next));
    }
    let set_count = set_of_root.len();

    // 3. per set, remove weak alleles
    let mut disabled = vec![false; n];
    let mut suspicious = BTreeSet::new();
    for set in 0..set_count {
        // new HashSet<>(readLikelihoods.alleles())
        let mut active: JavaHashOrder<HapKey<'_>> = JavaHashOrder::for_hash_set_copy(n);
        for (p, &hash) in hashes.iter().enumerate() {
            active.insert(hash, key(p)).map_err(tree_bin)?;
        }
        treeifies += active.treeifies();
        let mut iterations = Vec::new();
        loop {
            let mut active_alleles: Vec<usize> = Vec::new();
            for k in active.iter() {
                for &c in &hap_events[k.pos] {
                    if set_of[c] == set && !active_alleles.contains(&c) {
                        active_alleles.push(c);
                    }
                }
            }
            let active_pos: Vec<usize> = (0..n)
                .filter(|&p| active.contains(hashes[p], &key(p)))
                .collect();
            let mut stats = Vec::with_capacity(active_alleles.len());
            for &c in &active_alleles {
                let (with, without): (Vec<usize>, Vec<usize>) =
                    active_pos.iter().partition(|&&p| carriers[c][p]);
                stats.push(allele_stats(
                    likelihoods,
                    &columns[c],
                    with,
                    without,
                    rpl_ploidy,
                )?);
            }
            let rpls: Vec<i32> = stats.iter().map(|s| s.rpl).collect();
            let sors: Vec<f64> = stats.iter().map(|s| s.sor).collect();
            let candidates = identify_bad_alleles(
                &rpls,
                &sors,
                FILTER_ALLELES_QUAL_THRESHOLD,
                FILTER_ALLELES_SOR_THRESHOLD,
            );
            let stringent = identify_bad_alleles(&rpls, &sors, 1.0, f64::from(i32::MAX));
            if !candidates.is_empty() {
                for &c in &active_alleles {
                    suspicious.insert(columns[c].start);
                }
            }
            let active_count = active_alleles.len();
            // filterLoneAlleles is false
            let remove = (!candidates.is_empty() && active_count > 1)
                || (active_count == 1 && !stringent.is_empty());
            let mut removed = None;
            if remove {
                if candidates.is_empty() {
                    return Err(HcError::Internal(
                        "The thresholds for stringent allele filtering should always be higher \
                         than for the relaxed one"
                            .into(),
                    ));
                }
                let victim = active_alleles[candidates[0]];
                // alleleHaplotypeMap.get(candidateToDisable): the active haplotypes carrying it,
                // in the likelihoods' order
                let to_remove: Vec<(i32, HapKey<'_>)> = active_pos
                    .iter()
                    .filter(|&&p| carriers[victim][p])
                    .map(|&p| (hashes[p], key(p)))
                    .collect();
                for (_, k) in &to_remove {
                    for (q, d) in disabled.iter_mut().enumerate() {
                        if haps[q] == k.hap {
                            *d = true;
                        }
                    }
                }
                active.remove_all(&to_remove);
                removed = Some(columns[victim].clone());
            }
            if trace.is_some() {
                iterations.push(FilterIteration {
                    alleles: stats,
                    removed,
                });
            }
            if !remove {
                break;
            }
        }
        if let Some(t) = trace.as_deref_mut() {
            t.push(iterations);
        }
    }

    // 4. the kept haplotypes: a HashSet, then removeAllelesToSubset's HashMap
    let mut eventual: JavaHashOrder<HapKey<'_>> = JavaHashOrder::new();
    for p in (0..n).filter(|&p| !disabled[p]) {
        eventual.insert(hashes[p], key(p)).map_err(tree_bin)?;
    }
    let subset = eventual.reinsert_copy().map_err(tree_bin)?;
    treeifies += eventual.treeifies() + subset.treeifies();
    if treeifies > 0 && crate::run::stats_wanted() {
        eprintln!(
            "RGATK_HC_STATS flow allele filter tree bin at {contig_name}:{}-{}",
            region.start, region.end
        );
    }
    let mapping: Vec<(Kept, Vec<usize>)> = subset
        .iter()
        .map(|k| {
            let kept = Kept {
                allele: likelihoods.alleles[k.pos],
                is_ref: k.hap.is_ref,
            };
            (kept, vec![k.pos])
        })
        .collect();
    let kept = likelihoods.marginalize(&mapping)?.map_alleles(|k| k.allele);
    let filtered_haps = n - kept.number_of_alleles();
    Ok(AlleleFilterOutcome {
        likelihoods: kept,
        suspicious,
        assembled_haps: n,
        filtered_haps,
    })
}

/// `filterSameUpToHmerPairs` for one pair: the reference haplotype with each event inserted
/// (`insertAllele`), equal up to an hmer change. No reference haplotype, or an insertion that
/// gives `null`, is GATK's `NullPointerException`.
fn same_up_to_hmer(ref_hap: Option<&Haplotype>, a: &Event, b: &Event) -> Result<bool, HcError> {
    let r = ref_hap.ok_or_else(npe)?;
    let left = r.insert_allele(&a.ref_allele, &a.alt_allele, a.start)?;
    let right = r.insert_allele(&b.ref_allele, &b.alt_allele, b.start)?;
    match (left, right) {
        (Some(l), Some(r)) => Ok(equal_up_to_hmer_change(&l.bases, &r.bases)),
        _ => Err(npe()),
    }
}

/// htsjdk `SimpleAllele.hashCode` (`Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)`) of a
/// non-reference allele and of its `InverseAllele` (`31 * super.hashCode() + internal.hashCode()`,
/// `super` being a reference allele of the same bases).
fn filter_allele_hashes(alt: &[u8]) -> (i32, i32) {
    let bases = arrays_hash_code_bytes(alt);
    let alt_hash = bases.wrapping_mul(31).wrapping_add(1237);
    let inverse_super = bases.wrapping_mul(31).wrapping_add(1231);
    (
        alt_hash,
        inverse_super.wrapping_mul(31).wrapping_add(alt_hash),
    )
}

/// One allele's matrix, RPL and SOR: `getAlleleLikelihoodMatrix` (the `HashMap` of the alternate
/// allele, inserted first, and its inverse), `AlleleFilteringHC.getAlleleLikelihoodVsInverse`
/// and `getAlleleSOR`.
fn allele_stats(
    likelihoods: &AlleleLikelihoods<usize>,
    event: &Event,
    with: Vec<usize>,
    without: Vec<usize>,
    rpl_ploidy: usize,
) -> Result<FilterAlleleStats, HcError> {
    let (alt_hash, inverse_hash) = filter_allele_hashes(&event.alt_allele);
    let mut order: JavaHashOrder<FilterAllele> = JavaHashOrder::new();
    let two_keys = |_: Nondeterministic| {
        HcError::Internal("a two-key HashMap order depends on identity hash codes".into())
    };
    order
        .insert(alt_hash, FilterAllele::Alt)
        .map_err(two_keys)?;
    order
        .insert(inverse_hash, FilterAllele::Inverse)
        .map_err(two_keys)?;
    let (alt_haplotypes, not_haplotypes) = (with.len(), without.len());
    let (mut with, mut without) = (Some(with), Some(without));
    let mapping: Vec<(FilterAllele, Vec<usize>)> = order
        .iter()
        .map(|&a| {
            let group = match a {
                FilterAllele::Alt => with.take(),
                FilterAllele::Inverse => without.take(),
            };
            (a, group.unwrap_or_default())
        })
        .collect();
    let matrix = likelihoods.marginalize(&mapping)?;
    let index = |a: FilterAllele| matrix.alleles.iter().position(|&x| x == a).unwrap_or(0);
    let (alt, inverse) = (index(FilterAllele::Alt), index(FilterAllele::Inverse));

    // IndependentSampleGenotypesModel on [notAllele, allele]
    let rows = [matrix.values[inverse].clone(), matrix.values[alt].clone()];
    let gls =
        compute_log10_genotype_likelihoods_from_rows(rpl_ploidy, &rows, matrix.evidence_count())?;
    let pls = pls_from_log10(&gls);
    if pls.len() < 3 {
        // `pls[1]` is read first, then `pls[2]`
        let index = if pls.len() < 2 { 1 } else { 2 };
        return Err(HcError::Flow(format!(
            "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {}",
            pls.len()
        )));
    }
    let rpl = pls[1].wrapping_sub(pls[0]).min(pls[2].wrapping_sub(pls[0]));

    let table = contingency_table_wrt_all(&matrix, inverse, alt, 1);
    let sor = calculate_sor(&table);
    Ok(FilterAlleleStats {
        event: event.clone(),
        alt_haplotypes,
        not_haplotypes,
        pls,
        rpl,
        table,
        sor,
    })
}
