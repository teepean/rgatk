// Ported from GATK 4.6.2.0 AlleleLikelihoods.java and LikelihoodMatrix.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `AlleleLikelihoods<GATKRead, A>` for one sample (normal mode genotypes one sample): the
//! log10 likelihood of every read (the evidence) given every allele, `values[allele][read]` as
//! GATK lays it out, plus the reads removed as poorly modelled (the filtered evidence).
//!
//! **Filtered evidence is shared as GATK shares it.** `marginalize` hands the new object the same
//! outer `filteredEvidenceBySampleIndex` list (AlleleLikelihoods.java:741-748), and both
//! `retainEvidence` (`set` on that list, :1194) and `filterPoorlyModeledEvidence` (`add` to its
//! element, :1363-1369) write through it. So a per-event `marginalize` + `retain_evidence` shrinks
//! the filtered evidence of the haplotype likelihoods it came from, and every later event sees
//! only what earlier events left (`likelihood-genotyping.md` §2.3). Here the one sample's filtered
//! list is an `Arc<Mutex<..>>` cloned by `marginalize`, so writes through either object are seen
//! by both. Nothing else shares state: `marginalize` copies the values.
//!
//! **Reads are shared, never copied.** The evidence and the filtered evidence hold
//! `Arc<HcRead>`: `marginalize`, `Clone`, `add_evidence` and the filtered list only clone the
//! pointers, as GATK's lists hold references to the same `GATKRead` objects.
//!
//! **`<NON_REF>`** (GVCF mode, AlleleLikelihoods.java:956-1009):
//! [`AlleleLikelihoods::add_non_reference_allele`] appends the `<NON_REF>` row (−∞, as
//! `addMissingAlleles` fills it) and [`AlleleLikelihoods::update_non_ref_allele_likelihoods`]
//! sets it per read to the Commons Math `Median` of the other likelihoods strictly below the
//! read's best ([`crate::gatk_math::commons_median`]), or to the best when that median is NaN.
//!
//! Not ported (unused in normal mode): `groupEvidence`, `contaminationDownsampling`,
//! `addMissingAlleles` (but for `<NON_REF>`), `switchToNaturalLog` (the informative threshold is the log10 one), `removeAllelesToSubset`,
//! `changeAlleles`, and the evidence-to-index cache (an implementation detail; `add_evidence`
//! builds the equivalent read set where it needs it).

use std::collections::HashSet;
use std::hash::{Hash, Hasher};
use std::sync::{Arc, Mutex, MutexGuard};

use rgatk_java::jmath;

use crate::error::HcError;
use crate::gatk_math::commons_median;
use crate::reads::HcRead;
use crate::variant::Allele;

/// `AlleleLikelihoods.LOG_10_INFORMATIVE_THRESHOLD`.
pub const LOG_10_INFORMATIVE_THRESHOLD: f64 = 0.2;

/// An allele that knows whether it is the reference (htsjdk `Allele.isReference`), needed where a
/// new likelihood collection finds its reference allele (`findReferenceAllele`).
pub trait ReferenceFlag {
    fn is_reference(&self) -> bool;
}

impl ReferenceFlag for crate::haplotype::Haplotype {
    fn is_reference(&self) -> bool {
        self.is_ref
    }
}

/// `AlleleLikelihoods.BestAllele`: the best allele for one read and its confidence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BestAllele {
    /// The read's index in the evidence.
    pub evidence: usize,
    /// `None` when there is no candidate allele (GATK's `null`).
    pub allele: Option<usize>,
    /// GATK's `second_best_allele`: index 0 when no other allele was a candidate (GATK starts
    /// the search with `secondBestIndex = 0`); `None` only together with `allele`.
    pub second_best_allele: Option<usize>,
    pub likelihood: f64,
    pub second_best_likelihood: f64,
    /// `likelihood == secondBestLikelihood ? 0 : likelihood - secondBestLikelihood`.
    pub confidence: f64,
}

impl BestAllele {
    /// `isInformative()`: `confidence > 0.2`.
    pub fn is_informative(&self) -> bool {
        self.confidence > LOG_10_INFORMATIVE_THRESHOLD
    }
}

/// Read likelihoods given alleles for one sample (GATK's `AlleleLikelihoods` with one sample).
///
/// `values[a][r]` is the log10 likelihood of `evidence[r]` given `alleles[a]`; every `values[a]`
/// has `evidence.len()` entries. The fields are public for reading; change them only through the
/// methods, which keep the shapes in step.
///
/// `Clone` shares the reads (pointer copies) and gives the copy its own filtered list holding
/// the same reads; only [`AlleleLikelihoods::marginalize`] shares the filtered list itself.
#[derive(Debug)]
pub struct AlleleLikelihoods<A> {
    pub alleles: Vec<A>,
    /// `referenceAlleleIndex` (`None` = GATK's `MISSING_INDEX`).
    pub reference_index: Option<usize>,
    pub evidence: Vec<Arc<HcRead>>,
    pub values: Vec<Vec<f64>>,
    filtered: Arc<Mutex<Vec<Arc<HcRead>>>>,
}

impl<A: Clone> Clone for AlleleLikelihoods<A> {
    fn clone(&self) -> Self {
        AlleleLikelihoods {
            alleles: self.alleles.clone(),
            reference_index: self.reference_index,
            evidence: self.evidence.clone(),
            values: self.values.clone(),
            filtered: Arc::new(Mutex::new(self.filtered_evidence())),
        }
    }
}

/// A read as a hash-set key with GATK's read equality (`GATKRead.equals`: every field), hashed on
/// a subset of the fields that equal reads share.
struct ReadKey(Arc<HcRead>);

impl PartialEq for ReadKey {
    fn eq(&self, other: &Self) -> bool {
        *self.0 == *other.0
    }
}

// Reads compare by `PartialEq`; a read that is not equal to itself (a NaN float tag) is never
// found in the set, exactly as `Vec::contains` would not find it.
impl Eq for ReadKey {}

impl Hash for ReadKey {
    fn hash<H: Hasher>(&self, state: &mut H) {
        let r = &*self.0;
        r.name.hash(state);
        r.flags.hash(state);
        r.contig.hash(state);
        r.start.hash(state);
        r.end.hash(state);
        r.bases.hash(state);
    }
}

fn err(msg: impl Into<String>) -> HcError {
    HcError::Likelihoods(msg.into())
}

impl<A> AlleleLikelihoods<A> {
    /// `new AlleleLikelihoods(samples, alleles, evidenceBySample)`: every likelihood 0, no
    /// filtered evidence. `reference_index` is GATK's `findReferenceAllele` (the first reference
    /// allele) as the caller knows it. The evidence is reads or shared reads (`Arc<HcRead>`, kept
    /// as they are).
    pub fn new<I>(alleles: Vec<A>, reference_index: Option<usize>, evidence: I) -> Self
    where
        I: IntoIterator,
        I::Item: Into<Arc<HcRead>>,
    {
        let evidence: Vec<Arc<HcRead>> = evidence.into_iter().map(Into::into).collect();
        let values = vec![vec![0.0; evidence.len()]; alleles.len()];
        AlleleLikelihoods {
            alleles,
            reference_index,
            evidence,
            values,
            filtered: Arc::new(Mutex::new(Vec::new())),
        }
    }

    /// Like [`AlleleLikelihoods::new`] for alleles that carry their reference flag.
    pub fn with_alleles<I>(alleles: Vec<A>, evidence: I) -> Self
    where
        A: ReferenceFlag,
        I: IntoIterator,
        I::Item: Into<Arc<HcRead>>,
    {
        let reference_index = alleles.iter().position(ReferenceFlag::is_reference);
        Self::new(alleles, reference_index, evidence)
    }

    pub fn number_of_alleles(&self) -> usize {
        self.alleles.len()
    }

    /// `evidenceCount()` / `sampleEvidenceCount(0)`.
    pub fn evidence_count(&self) -> usize {
        self.evidence.len()
    }

    /// `sampleMatrix(0).get(a, r)`.
    pub fn get(&self, allele: usize, read: usize) -> f64 {
        self.values[allele][read]
    }

    /// `sampleMatrix(0).set(a, r, value)`.
    pub fn set(&mut self, allele: usize, read: usize, value: f64) {
        self.values[allele][read] = value;
    }

    fn filtered_lock(&self) -> MutexGuard<'_, Vec<Arc<HcRead>>> {
        // a poisoned lock only means another holder panicked; the list itself is intact
        self.filtered.lock().unwrap_or_else(|e| e.into_inner())
    }

    /// `filteredSampleEvidence(0)`: the reads removed as poorly modelled (as the shared list now
    /// stands; see the module documentation).
    pub fn filtered_evidence(&self) -> Vec<Arc<HcRead>> {
        self.filtered_lock().clone()
    }

    /// The same collection as a second object sharing its reads **and** its filtered list: what
    /// an identity [`AlleleLikelihoods::marginalize`] gives (the maximum over one allele is that
    /// allele's value), for code that holds GATK's one object in two places.
    pub fn shared_copy(&self) -> Self
    where
        A: Clone,
    {
        AlleleLikelihoods {
            alleles: self.alleles.clone(),
            reference_index: self.reference_index,
            evidence: self.evidence.clone(),
            values: self.values.clone(),
            filtered: Arc::clone(&self.filtered),
        }
    }

    /// The same collection with each allele replaced by `f(allele)` (GATK's `changeAlleles`, a
    /// positional replacement): the values, the evidence, the reference index and the filtered
    /// list (shared) are kept.
    pub fn map_alleles<B>(self, f: impl FnMut(A) -> B) -> AlleleLikelihoods<B> {
        AlleleLikelihoods {
            alleles: self.alleles.into_iter().map(f).collect(),
            reference_index: self.reference_index,
            evidence: self.evidence,
            values: self.values,
            filtered: self.filtered,
        }
    }

    /// The number of reads in [`AlleleLikelihoods::filtered_evidence`].
    pub fn filtered_evidence_count(&self) -> usize {
        self.filtered_lock().len()
    }

    /// Whether `other` shares this collection's filtered evidence (one came from the other by
    /// [`AlleleLikelihoods::marginalize`] or [`AlleleLikelihoods::shared_copy`]).
    pub fn shares_filtered_evidence_with<B>(&self, other: &AlleleLikelihoods<B>) -> bool {
        Arc::ptr_eq(&self.filtered, &other.filtered)
    }

    /// `normalizeLikelihoods(maximumLikelihoodDifferenceCap, symmetricallyNormalizeAllelesToReference)`
    /// (AlleleLikelihoods.java:416-458): per read, every likelihood below the best one plus the
    /// (negative) cap is raised to it. Despite GATK's javadoc nothing is shifted to 0. The best
    /// allele may be the reference only when `symmetric`. No-op with a cap of −∞ or fewer than two
    /// alleles; a cap that is not negative is GATK's `IllegalArgumentException`.
    pub fn normalize_likelihoods(
        &mut self,
        maximum_likelihood_difference_cap: f64,
        symmetric: bool,
    ) -> Result<(), HcError> {
        if !(maximum_likelihood_difference_cap < 0.0 && !maximum_likelihood_difference_cap.is_nan())
        {
            return Err(err(
                "the minimum reference likelihood fall must be negative",
            ));
        }
        if maximum_likelihood_difference_cap == f64::NEG_INFINITY || self.alleles.len() <= 1 {
            return Ok(());
        }
        for r in 0..self.evidence.len() {
            let best = self.search_best_allele(r, symmetric, None);
            let worst_likelihood_cap = best.likelihood + maximum_likelihood_difference_cap;
            for a in 0..self.alleles.len() {
                if self.values[a][r] < worst_likelihood_cap {
                    self.values[a][r] = worst_likelihood_cap;
                }
            }
        }
        Ok(())
    }

    /// `searchBestAllele(sampleIndex, evidenceIndex, canBeReference, priorities)`
    /// (AlleleLikelihoods.java:505-561), verbatim: ties keep the lower index; with `priorities`,
    /// an uninformative best (within 0.2 of the second best) is replaced by the allele of highest
    /// priority among those within 0.2 of it.
    pub fn search_best_allele(
        &self,
        r: usize,
        can_be_reference: bool,
        priorities: Option<&[f64]>,
    ) -> BestAllele {
        let allele_count = self.alleles.len();
        if allele_count == 0
            || (allele_count == 1 && self.reference_index == Some(0) && !can_be_reference)
        {
            return BestAllele {
                evidence: r,
                allele: None,
                second_best_allele: None,
                likelihood: f64::NEG_INFINITY,
                second_best_likelihood: f64::NEG_INFINITY,
                confidence: 0.0, // -Infinity == -Infinity
            };
        }
        let v = &self.values;
        let mut best_index = if can_be_reference || self.reference_index != Some(0) {
            0
        } else {
            1
        };
        let mut second_best_index = 0;
        let mut best_likelihood = v[best_index][r];
        let mut second_best_likelihood = f64::NEG_INFINITY;
        for (a, row) in v.iter().enumerate().skip(best_index + 1) {
            if !can_be_reference && self.reference_index == Some(a) {
                continue;
            }
            let candidate = row[r];
            if candidate > best_likelihood {
                second_best_index = best_index;
                best_index = a;
                second_best_likelihood = best_likelihood;
                best_likelihood = candidate;
            } else if candidate > second_best_likelihood {
                second_best_index = a;
                second_best_likelihood = candidate;
            }
        }
        if let Some(priorities) = priorities {
            if best_likelihood - second_best_likelihood < LOG_10_INFORMATIVE_THRESHOLD {
                let mut best_priority = priorities[best_index];
                let mut second_best_priority = priorities[second_best_index];
                for a in 0..allele_count {
                    let candidate = v[a][r];
                    if a == best_index
                        || (!can_be_reference && self.reference_index == Some(a))
                        || best_likelihood - candidate > LOG_10_INFORMATIVE_THRESHOLD
                    {
                        continue;
                    }
                    let candidate_priority = priorities[a];
                    if candidate_priority > best_priority {
                        second_best_index = best_index;
                        best_index = a;
                        second_best_priority = best_priority;
                        best_priority = candidate_priority;
                    } else if candidate_priority > second_best_priority {
                        second_best_index = a;
                        second_best_priority = candidate_priority;
                    }
                }
            }
        }
        let likelihood = v[best_index][r];
        let second_best_likelihood = if second_best_index != best_index {
            v[second_best_index][r]
        } else {
            f64::NEG_INFINITY
        };
        BestAllele {
            evidence: r,
            allele: Some(best_index),
            second_best_allele: Some(second_best_index),
            likelihood,
            second_best_likelihood,
            confidence: if likelihood == second_best_likelihood {
                0.0
            } else {
                likelihood - second_best_likelihood
            },
        }
    }

    /// `searchBestAllele(0, r, true)`: the best allele of read `r` over all alleles, ties to the
    /// lowest index.
    pub fn best_allele(&self, r: usize) -> BestAllele {
        self.search_best_allele(r, true, None)
    }

    /// `bestAllelesBreakingTies(tieBreakingPriority)`: every read's best allele, the reference
    /// allowed, uninformative ties broken by `priority(allele index, allele)` (higher wins).
    pub fn best_alleles_breaking_ties(
        &self,
        mut priority: impl FnMut(usize, &A) -> f64,
    ) -> Vec<BestAllele> {
        let priorities: Vec<f64> = self
            .alleles
            .iter()
            .enumerate()
            .map(|(i, a)| priority(i, a))
            .collect();
        (0..self.evidence.len())
            .map(|r| self.search_best_allele(r, true, Some(&priorities)))
            .collect()
    }

    /// `bestAllelesBreakingTies()`: ties broken in favour of the reference allele
    /// (`a.isReference() ? 1.0 : 0`).
    pub fn best_alleles_breaking_ties_ref(&self) -> Vec<BestAllele> {
        let reference = self.reference_index;
        self.best_alleles_breaking_ties(|i, _| if Some(i) == reference { 1.0 } else { 0.0 })
    }

    /// `maximumLikelihoodOverAllAlleles(0, r)`: the largest value by `>` from −∞ (NaN never wins).
    pub fn maximum_likelihood_over_all_alleles(&self, r: usize) -> f64 {
        let mut result = f64::NEG_INFINITY;
        for row in &self.values[..self.alleles.len()] {
            if row[r] > result {
                result = row[r];
            }
        }
        result
    }

    /// `filterPoorlyModeledEvidence(log10MinTrueLikelihood)` (AlleleLikelihoods.java:1351-1376):
    /// reads whose best likelihood is below `log10_min_true_likelihood(read)` are removed and
    /// appended, in order, to the (shared) filtered evidence. GATK's `IllegalArgumentException`
    /// for a collection without alleles is an error.
    pub fn filter_poorly_modeled_evidence(
        &mut self,
        log10_min_true_likelihood: impl Fn(&HcRead) -> f64,
    ) -> Result<(), HcError> {
        if self.alleles.is_empty() {
            return Err(err(
                "unsupported for read-likelihood collections with no alleles",
            ));
        }
        let remove: Vec<usize> = (0..self.evidence.len())
            .filter(|&r| {
                self.maximum_likelihood_over_all_alleles(r)
                    < log10_min_true_likelihood(&self.evidence[r])
            })
            .collect();
        {
            let mut filtered = self.filtered_lock();
            filtered.extend(remove.iter().map(|&r| Arc::clone(&self.evidence[r])));
        }
        self.remove_evidence_by_index(&remove);
        Ok(())
    }

    /// `removeEvidenceByIndex`: `remove` sorted, without duplicates.
    fn remove_evidence_by_index(&mut self, remove: &[usize]) {
        if remove.is_empty() {
            return;
        }
        let mut k = 0;
        let mut keep = Vec::with_capacity(self.evidence.len());
        for r in 0..self.evidence.len() {
            if k < remove.len() && remove[k] == r {
                k += 1;
            } else {
                keep.push(r);
            }
        }
        let old = std::mem::take(&mut self.evidence);
        self.evidence = old
            .into_iter()
            .enumerate()
            .filter(|(r, _)| keep.binary_search(r).is_ok())
            .map(|(_, e)| e)
            .collect();
        for row in &mut self.values {
            *row = keep.iter().map(|&r| row[r]).collect();
        }
    }

    /// `retainEvidence(predicate)` (AlleleLikelihoods.java:1179-1196): reads failing `predicate`
    /// are removed with their likelihoods, and the (shared) filtered evidence is replaced by its
    /// reads that pass it.
    pub fn retain_evidence(&mut self, mut predicate: impl FnMut(&HcRead) -> bool) {
        let remove: Vec<usize> = (0..self.evidence.len())
            .filter(|&r| !predicate(&self.evidence[r]))
            .collect();
        self.remove_evidence_by_index(&remove);
        let mut filtered = self.filtered_lock();
        let kept: Vec<Arc<HcRead>> = filtered.drain(..).filter(|r| predicate(r)).collect();
        *filtered = kept;
    }

    /// `addEvidence({sample: reads}, initialLikelihood)` (AlleleLikelihoods.java:870-890): each
    /// read not equal to one already in the evidence (nor to an earlier read of `reads`) is
    /// appended with `initial_likelihood` for every allele. The lookup is GATK's evidence-index
    /// map (`evidenceIndexBySampleIndex`, keyed by read equality) as a hash set.
    pub fn add_evidence(&mut self, reads: &[Arc<HcRead>], initial_likelihood: f64) {
        if reads.is_empty() {
            return;
        }
        let mut seen: HashSet<ReadKey> = self
            .evidence
            .iter()
            .map(|r| ReadKey(Arc::clone(r)))
            .collect();
        for read in reads {
            if seen.insert(ReadKey(Arc::clone(read))) {
                self.evidence.push(Arc::clone(read));
            }
        }
        let new_count = self.evidence.len();
        for row in &mut self.values {
            row.resize(new_count, initial_likelihood);
        }
    }

    /// `changeEvidence(evidenceReplacements)` with GATK's map given in evidence order:
    /// `replacements[r]` replaces `evidence[r]`; likelihoods are kept.
    ///
    /// GATK keys the map by read equality (`realignReadsToTheirBestHaplotype` puts every read),
    /// so equal reads get the replacement of the last of them. Equal reads have equal likelihoods
    /// and equal realignments, so the positional replacement is the same. A length that is not the
    /// evidence count is an error.
    pub fn change_evidence(&mut self, replacements: Vec<Arc<HcRead>>) -> Result<(), HcError> {
        if replacements.len() != self.evidence.len() {
            return Err(err(format!(
                "changeEvidence: {} replacements for {} reads",
                replacements.len(),
                self.evidence.len()
            )));
        }
        self.evidence = replacements;
        Ok(())
    }

    /// `marginalize(newToOldAlleleMap)` (AlleleLikelihoods.java:718-806): a new collection with
    /// the alleles `mapping[i].0` in the given order (the map's key order), each read's likelihood
    /// for new allele `i` the `DoubleStream.max()` (Java `Math.max`: NaN wins, −0.0 < 0.0) over
    /// the old alleles `mapping[i].1` (a `BitSet`: duplicates ignored), −∞ when it has none. The
    /// values are copies, the evidence shares `self`'s reads; the filtered evidence is **shared**
    /// with `self`. An old index out of range is GATK's "missing old allele"
    /// `IllegalArgumentException`.
    pub fn marginalize<B>(
        &self,
        mapping: &[(B, Vec<usize>)],
    ) -> Result<AlleleLikelihoods<B>, HcError>
    where
        B: ReferenceFlag + Clone,
    {
        self.marginalize_with_evidence(mapping, &self.evidence)
    }

    /// [`AlleleLikelihoods::marginalize`] followed by
    /// [`AlleleLikelihoods::change_evidence`]`(evidence)`, without first copying `self`'s
    /// evidence: `evidence[r]` stands for read `r`. A length that is not the evidence count is an
    /// error.
    pub fn marginalize_with_evidence<B>(
        &self,
        mapping: &[(B, Vec<usize>)],
        evidence: &[Arc<HcRead>],
    ) -> Result<AlleleLikelihoods<B>, HcError>
    where
        B: ReferenceFlag + Clone,
    {
        if evidence.len() != self.evidence.len() {
            return Err(err(format!(
                "changeEvidence: {} replacements for {} reads",
                evidence.len(),
                self.evidence.len()
            )));
        }
        let old_count = self.alleles.len();
        let mut values = Vec::with_capacity(mapping.len());
        for (_, old) in mapping {
            let mut set: Vec<usize> = Vec::with_capacity(old.len());
            for &o in old {
                if o >= old_count {
                    return Err(err(format!(
                        "missing old allele {o} in likelihood collection "
                    )));
                }
                set.push(o);
            }
            set.sort_unstable();
            set.dedup();
            let row: Vec<f64> = (0..self.evidence.len())
                .map(|r| {
                    set.iter()
                        .map(|&o| self.values[o][r])
                        .reduce(jmath::max)
                        .unwrap_or(f64::NEG_INFINITY)
                })
                .collect();
            values.push(row);
        }
        let alleles: Vec<B> = mapping.iter().map(|(b, _)| b.clone()).collect();
        let reference_index = alleles.iter().position(ReferenceFlag::is_reference);
        Ok(AlleleLikelihoods {
            alleles,
            reference_index,
            evidence: evidence.to_vec(),
            values,
            filtered: Arc::clone(&self.filtered),
        })
    }
}

impl AlleleLikelihoods<Allele> {
    /// `addNonReferenceAllele(nonRefAllele)`: anything but `<NON_REF>` is GATK's
    /// `IllegalArgumentException`; nothing happens when the alleles already hold it; otherwise
    /// `<NON_REF>` is appended with every read at −∞ (`addMissingAlleles`) and then
    /// [`AlleleLikelihoods::update_non_ref_allele_likelihoods`] over all alleles runs.
    pub fn add_non_reference_allele(&mut self, non_ref_allele: Allele) -> Result<(), HcError> {
        if !non_ref_allele.is_non_ref() {
            return Err(err("the non-ref allele is not valid"));
        }
        if self.alleles.contains(&non_ref_allele) {
            return Ok(());
        }
        self.alleles.push(non_ref_allele);
        self.values
            .push(vec![f64::NEG_INFINITY; self.evidence.len()]);
        self.update_non_ref_allele_likelihoods(None);
        Ok(())
    }

    /// `updateNonRefAlleleLikelihoods(allelesToConsider)` (`None`: every allele): nothing without
    /// a `<NON_REF>` allele. Per read, the best allele (`searchBestAllele(s, r, true)`, the
    /// `<NON_REF>` row included); then the likelihoods of the alleles other than `<NON_REF>` that
    /// are strictly below the best, not NaN and among `alleles_to_consider` (`Allele.equals`),
    /// in allele order; `<NON_REF>` becomes their Commons Math `Median` (LEGACY: NaN for none, and
    /// NaN by arithmetic when the interpolated pair holds a −∞), or when that is NaN the best
    /// likelihood — NaN instead when the alleles other than `<NON_REF>` number at most one.
    pub fn update_non_ref_allele_likelihoods(&mut self, alleles_to_consider: Option<&[Allele]>) {
        let Some(non_ref_index) = self.alleles.iter().position(Allele::is_non_ref) else {
            return;
        };
        let allele_count = self.alleles.len();
        let non_symbolic_allele_count = allele_count - 1;
        let considered: Vec<bool> = self
            .alleles
            .iter()
            .map(|a| alleles_to_consider.is_none_or(|c| c.contains(a)))
            .collect();
        let mut qualified: Vec<f64> = Vec::with_capacity(non_symbolic_allele_count);
        for r in 0..self.evidence.len() {
            let best = self.search_best_allele(r, true, None);
            qualified.clear();
            for (i, row) in self.values.iter().enumerate() {
                let allele_likelihood = row[r];
                if i != non_ref_index
                    && allele_likelihood < best.likelihood
                    && !allele_likelihood.is_nan()
                    && considered[i]
                {
                    qualified.push(allele_likelihood);
                }
            }
            // Percentile works on a sorted copy (KthSelector); no NaN is left to order
            qualified.sort_by(|x, y| x.total_cmp(y));
            let non_ref_likelihood = commons_median(&qualified);
            self.values[non_ref_index][r] = if !non_ref_likelihood.is_nan() {
                non_ref_likelihood
            } else if non_symbolic_allele_count <= 1 {
                f64::NAN
            } else {
                best.likelihood
            };
        }
    }
}
