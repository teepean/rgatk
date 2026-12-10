// Ported from GATK 4.6.2.0 GenotypeAlleleCounts.java, GenotypeIndexCalculator.java and IndexRange.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Genotypes as allele counts, in the VCF genotype order for any ploidy (`GenotypeAlleleCounts`)
//! and the genotype index arithmetic (`GenotypeIndexCalculator`).
//!
//! A genotype is a list of `(allele index, count)` pairs sorted by allele index with counts above
//! 0. Genotypes are ordered as the VCF specification orders them (`0/0, 0/1, 1/1, 0/2, ...`); the
//! successor is computed in place by [`GenotypeAlleleCounts::increase`] or as a new value by
//! [`GenotypeAlleleCounts::next`].
//!
//! GATK throws `IllegalArgumentException` for bad arguments and commons-math
//! `MathArithmeticException` for an overflowing binomial; here the former are `HcError::Genotyping`
//! and an overflowing genotype count is also an `HcError::Genotyping` (its message differs).
//! `log10_combination_count` uses commons-math `FastMath.log` through `factorial_log`, never
//! `Math.log10`.

use rgatk_java::commons_math::{combinatorics, fast_math};
use rgatk_java::jmath;

use crate::error::HcError;

/// `MathUtils.LOG10_E = Math.log10(Math.E)`.
fn log10_e() -> f64 {
    jmath::log10(std::f64::consts::E)
}

/// `MathUtils.logToLog10(ln)`: `ln * LOG10_E`.
pub fn log_to_log10(ln: f64) -> f64 {
    ln * log10_e()
}

fn bad(msg: String) -> HcError {
    HcError::Genotyping(msg)
}

/// A genotype as sorted `(allele index, count)` pairs.
#[derive(Clone, Debug)]
pub struct GenotypeAlleleCounts {
    ploidy: usize,
    index: usize,
    /// Sorted by allele index; counts at least 1; empty only for ploidy 0.
    counts: Vec<(usize, usize)>,
    log10_combination_count: Option<f64>,
}

impl PartialEq for GenotypeAlleleCounts {
    /// `equals`: same ploidy and same counts (the index is not compared).
    fn eq(&self, other: &Self) -> bool {
        self.ploidy == other.ploidy && self.counts == other.counts
    }
}

impl GenotypeAlleleCounts {
    fn make(ploidy: usize, index: usize, counts: Vec<(usize, usize)>) -> Self {
        GenotypeAlleleCounts {
            ploidy,
            index,
            counts,
            log10_combination_count: None,
        }
    }

    /// `first(ploidy)`: the genotype with all copies of allele 0 (index 0).
    pub fn first(ploidy: usize) -> Self {
        if ploidy == 0 {
            Self::make(0, 0, Vec::new())
        } else {
            Self::make(ploidy, 0, vec![(0, ploidy)])
        }
    }

    pub fn ploidy(&self) -> usize {
        self.ploidy
    }

    /// Position in the VCF genotype order.
    pub fn index(&self) -> usize {
        self.index
    }

    pub fn distinct_allele_count(&self) -> usize {
        self.counts.len()
    }

    /// The `(allele index, count)` pairs, sorted by allele index.
    pub fn pairs(&self) -> &[(usize, usize)] {
        &self.counts
    }

    /// `increase()`: this genotype becomes its successor.
    pub fn increase(&mut self) {
        // if the ploidy is zero there is only one possible genotype.
        if self.counts.is_empty() {
            return;
        }
        if self.counts.len() == 1 {
            if self.ploidy == 1 {
                self.counts[0].0 += 1;
            } else {
                let a = self.counts[0].0;
                self.counts = vec![(0, self.ploidy - 1), (a + 1, 1)];
            }
        } else {
            let (allele0, freq0) = self.counts[0];
            let allele0_plus1 = allele0 + 1;
            let consecutive = allele0_plus1 == self.counts[1].0;
            if freq0 == 1 {
                if consecutive {
                    self.counts.remove(0);
                    self.counts[0].1 += 1;
                } else {
                    self.counts[0].0 = allele0_plus1;
                }
            } else if consecutive {
                self.counts[0] = (0, freq0 - 1);
                self.counts[1].1 += 1;
            } else {
                self.counts[0] = (0, freq0 - 1);
                self.counts.insert(1, (allele0_plus1, 1));
            }
        }
        self.index += 1;
        self.log10_combination_count = None;
    }

    /// `next()`: the successor as a new value.
    pub fn next(&self) -> Self {
        let mut n = self.clone();
        n.increase();
        n
    }

    /// `iterable(ploidy, alleleCount)`: every genotype in index order.
    pub fn iterate(ploidy: usize, allele_count: usize) -> Result<GenotypeIter, HcError> {
        let total = genotype_count(ploidy, allele_count)?;
        Ok(GenotypeIter {
            current: Self::first(ploidy),
            produced: 0,
            total,
        })
    }

    /// The genotype at `index` for the given ploidy (inverse of [`allele_counts_to_index`]).
    pub fn from_index(ploidy: usize, index: usize) -> Result<Self, HcError> {
        let mut remaining = index;
        let mut alleles = Vec::with_capacity(ploidy);
        for n in (1..=ploidy).rev() {
            // largest allele a with indexOfFirstGenotypeWithAllele(n, a) <= remaining
            let mut a = 0usize;
            loop {
                let next_first = index_of_first_genotype_with_allele(n, a + 1)?;
                if next_first > remaining as i64 {
                    break;
                }
                a += 1;
            }
            remaining -= index_of_first_genotype_with_allele(n, a)? as usize;
            alleles.push(a);
        }
        alleles.reverse();
        let mut counts: Vec<(usize, usize)> = Vec::new();
        for a in alleles {
            match counts.last_mut() {
                Some(last) if last.0 == a => last.1 += 1,
                _ => counts.push((a, 1)),
            }
        }
        Ok(Self::make(ploidy, index, counts))
    }

    /// `log10CombinationCount()`: `logToLog10(factorialLog(ploidy) - sum_n factorialLog(count_n))`,
    /// the sum left to right, `FastMath.log` inside `factorialLog`.
    pub fn log10_combination_count(&mut self) -> f64 {
        if let Some(v) = self.log10_combination_count {
            return v;
        }
        let v = self.compute_log10_combination_count();
        self.log10_combination_count = Some(v);
        v
    }

    /// The same value without caching (for shared references).
    pub fn compute_log10_combination_count(&self) -> f64 {
        let mut sum = 0.0;
        for &(_, c) in &self.counts {
            sum += combinatorics::factorial_log(c as i32);
        }
        log_to_log10(combinatorics::factorial_log(self.ploidy as i32) - sum)
    }

    /// `alleleIndexAt(rank)`.
    pub fn allele_index_at(&self, rank: usize) -> Result<usize, HcError> {
        self.counts.get(rank).map(|p| p.0).ok_or_else(|| {
            bad(format!(
                "the requested rank {rank} is out of range [0,{})",
                self.counts.len()
            ))
        })
    }

    /// `alleleCountAt(rank)`.
    pub fn allele_count_at(&self, rank: usize) -> Result<usize, HcError> {
        self.counts
            .get(rank)
            .map(|p| p.1)
            .ok_or_else(|| bad("the rank is out of range".to_string()))
    }

    /// `alleleRankFor(index)`: the rank, or `-insertion point - 1` as GATK's binary search
    /// returns it (its recursion restarts the left branch at 0, which gives the same answers).
    pub fn allele_rank_for(&self, index: usize) -> i64 {
        match self.counts.binary_search_by(|p| p.0.cmp(&index)) {
            Ok(r) => r as i64,
            Err(ins) => -(ins as i64) - 1,
        }
    }

    pub fn contains_allele(&self, index: usize) -> bool {
        self.allele_rank_for(index) >= 0
    }

    /// `alleleCountFor(index)`: 0 when absent.
    pub fn allele_count_for(&self, index: usize) -> usize {
        let r = self.allele_rank_for(index);
        if r < 0 {
            0
        } else {
            self.counts[r as usize].1
        }
    }

    /// `maximumAlleleIndex()`: -1 for ploidy 0.
    pub fn maximum_allele_index(&self) -> i64 {
        self.counts.last().map_or(-1, |p| p.0 as i64)
    }

    /// `minimumAlleleIndex()`: -1 for ploidy 0.
    pub fn minimum_allele_index(&self) -> i64 {
        self.counts.first().map_or(-1, |p| p.0 as i64)
    }

    /// `forEachAlleleIndexAndCount`.
    pub fn for_each_allele_index_and_count(&self, mut f: impl FnMut(usize, usize)) {
        for &(a, c) in &self.counts {
            f(a, c);
        }
    }

    /// `forEachAbsentAlleleIndex(action, alleleCount)`.
    pub fn for_each_absent_allele_index(&self, mut f: impl FnMut(usize), allele_count: usize) {
        let mut present = 0usize;
        for n in 0..allele_count {
            if present < self.counts.len() && n == self.counts[present].0 {
                present += 1;
                continue;
            }
            f(n);
        }
    }

    /// `sumOverAlleleIndicesAndCounts`: left to right.
    pub fn sum_over_allele_indices_and_counts(&self, f: impl Fn(usize, usize) -> f64) -> f64 {
        let mut s = 0.0;
        for &(a, c) in &self.counts {
            s += f(a, c);
        }
        s
    }

    /// The allele indices with repeats, e.g. `[0, 0, 2]` (`asAlleleList` on `0..n`).
    pub fn allele_indices(&self) -> Vec<usize> {
        let mut v = Vec::with_capacity(self.ploidy);
        for &(a, c) in &self.counts {
            v.extend(std::iter::repeat_n(a, c));
        }
        v
    }

    /// `toUnphasedGenotypeString()`: `"0/0/1"`, empty for ploidy 0.
    pub fn to_unphased_genotype_string(&self) -> String {
        self.allele_indices()
            .iter()
            .map(|a| a.to_string())
            .collect::<Vec<_>>()
            .join("/")
    }

    /// `compareTo`: by ploidy when the ploidies differ, else by index.
    pub fn compare(&self, other: &Self) -> std::cmp::Ordering {
        if self.ploidy == other.ploidy {
            self.index.cmp(&other.index)
        } else {
            self.ploidy.cmp(&other.ploidy)
        }
    }
}

/// Iterator over all genotypes of a ploidy and allele count, in VCF order (clones of the running
/// genotype; GATK hands out the one mutated object).
pub struct GenotypeIter {
    current: GenotypeAlleleCounts,
    produced: usize,
    total: usize,
}

impl Iterator for GenotypeIter {
    type Item = GenotypeAlleleCounts;
    fn next(&mut self) -> Option<Self::Item> {
        if self.produced >= self.total {
            return None;
        }
        if self.produced > 0 {
            self.current.increase();
        }
        self.produced += 1;
        Some(self.current.clone())
    }
}

/// `indexOfFirstGenotypeWithAllele(ploidy, allele)`: `C(ploidy + allele - 1, allele - 1)`, 0 for
/// allele 0. An overflowing binomial is an error (GATK: `MathArithmeticException`).
pub fn index_of_first_genotype_with_allele(ploidy: usize, allele: usize) -> Result<i64, HcError> {
    if allele == 0 {
        return Ok(0);
    }
    let n = ploidy + allele - 1;
    let k = allele - 1;
    if n > i32::MAX as usize {
        return Err(bad("the number of genotypes is too large".to_string()));
    }
    // commons-math throws on long overflow; screen with the double value (exact up to 2^53,
    // beyond which any long result is far above the int limit anyway).
    if combinatorics::binomial_coefficient_double(n as i32, k as i32) >= 9.0e18 {
        return Err(bad(format!("overflow in binomial coefficient ({n}, {k})")));
    }
    Ok(combinatorics::binomial_coefficient(n as i32, k as i32))
}

/// `genotypeCount(ploidy, alleleCount)`; an error when the count does not fit an `int`.
pub fn genotype_count(ploidy: usize, allele_count: usize) -> Result<usize, HcError> {
    let r = index_of_first_genotype_with_allele(ploidy, allele_count)?;
    if r >= i32::MAX as i64 {
        return Err(bad(format!(
            "the number of genotypes is too large for ploidy {ploidy} and {allele_count} alleles: approx. {}",
            combinatorics::binomial_coefficient_double(
                (ploidy + allele_count - 1) as i32,
                allele_count as i32 - 1
            )
        )));
    }
    Ok(r as usize)
}

fn calculate_index(alleles: &mut [usize]) -> Result<usize, HcError> {
    let ploidy = alleles.len();
    // traverse alleles from highest to lowest index
    alleles.sort_unstable();
    let mut sum: i32 = 0;
    for n in 0..ploidy {
        let allele = alleles[ploidy - n - 1];
        sum = sum.wrapping_add(index_of_first_genotype_with_allele(ploidy - n, allele)? as i32);
    }
    Ok(sum as usize)
}

/// `allelesToIndex(alleles...)`: the index of the genotype made of these alleles (any order).
pub fn alleles_to_index(alleles: &[usize]) -> Result<usize, HcError> {
    if alleles.is_empty() {
        return Ok(0);
    }
    calculate_index(&mut alleles.to_vec())
}

/// `alleleCountsToIndex(alleleCountArray...)`: the argument is `[allele, count, allele, count...]`.
pub fn allele_counts_to_index(allele_counts: &[usize]) -> Result<usize, HcError> {
    if allele_counts.len() & 1 != 0 {
        return Err(bad("the allele counts array cannot have odd length".into()));
    }
    let mut container = Vec::new();
    for p in allele_counts.chunks(2) {
        container.extend(std::iter::repeat_n(p[0], p[1]));
    }
    calculate_index(&mut container)
}

/// `computeMaxAcceptableAlleleCount(ploidy, maxGenotypeCount)`.
pub fn compute_max_acceptable_allele_count(
    ploidy: usize,
    max_genotype_count: i32,
) -> Result<usize, HcError> {
    if ploidy == 1 {
        return Ok(max_genotype_count as usize);
    }
    if ploidy == 0 {
        // GATK divides by zero in double arithmetic here; no caller uses ploidy 0.
        return Err(bad("ploidy 0 has no maximum allele count".into()));
    }
    let p = ploidy as i32;
    let log_max = jmath::log(max_genotype_count as f64);
    let x = fast_math::exp((combinatorics::factorial_log(p) + log_max) / p as f64);
    let lower = fast_math::floor(x) as i32 - p - 1;
    let upper = fast_math::ceil(x) as i32;
    let mut a = upper;
    while a >= lower {
        let log_gt_cnt = combinatorics::binomial_coefficient_log(p + a - 1, a - 1);
        if log_max >= log_gt_cnt {
            return Ok(a as usize);
        }
        a -= 1;
    }
    Err(bad(
        "This method must have implemented its search wrong.".into()
    ))
}

/// `newToOldGenotypeMap(ploidy, newToOldAlleleMap)`: for every genotype over the new alleles,
/// the index of the same genotype over the old alleles.
pub fn new_to_old_genotype_map(
    ploidy: usize,
    new_to_old_allele_map: &[usize],
) -> Result<Vec<usize>, HcError> {
    let n = genotype_count(ploidy, new_to_old_allele_map.len())?;
    let mut result = vec![0usize; n];
    for gac in GenotypeAlleleCounts::iterate(ploidy, new_to_old_allele_map.len())? {
        let mut container = Vec::with_capacity(ploidy);
        gac.for_each_allele_index_and_count(|a, c| {
            container.extend(std::iter::repeat_n(new_to_old_allele_map[a], c));
        });
        result[gac.index()] = calculate_index(&mut container)?;
    }
    Ok(result)
}
