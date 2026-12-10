// Ported from GATK 4.6.2.0 RankSumTest.java, BaseQualityRankSumTest.java, MappingQualityRankSumTest.java, ReadPosRankSumTest.java, MannWhitneyU.java and ReadUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// MannWhitneyU's permutation histogram is htsjdk 4.2.0 (MIT) Histogram.java; its rounding is
// Apache Commons Math 3.5 FastMath.round.
//! Rank sum tests: INFO BaseQRankSum, MQRankSum and ReadPosRankSum (`RankSumTest` over
//! `MannWhitneyU`, alternate against reference, `FIRST_DOMINATES`).

use std::collections::BTreeMap;

use rgatk_java::commons_math::distribution::NormalDistribution;
use rgatk_java::commons_math::fast_math;
use rgatk_java::jcompare::double_compare;
use rgatk_java::jformat::format_fixed;
use rgatk_java::jmath;

use super::err;
use crate::cigar::{consumes_read, is_clipping};
use crate::error::HcError;
use crate::likelihoods::AlleleLikelihoods;
use crate::read_order::{read_end, read_index_for_ref, read_start, soft_end, soft_start};
use crate::reads::{CigarOp, HcRead};
use crate::variant::{Allele, InfoValue, VariantContext};

pub const BASE_QUAL_RANK_SUM_KEY: &str = "BaseQRankSum";
pub const MAP_QUAL_RANK_SUM_KEY: &str = "MQRankSum";
pub const READ_POS_RANK_SUM_KEY: &str = "ReadPosRankSum";
/// `MannWhitneyU.MINIMUM_NORMAL_N`: below it in both series the test is exact.
pub const MINIMUM_NORMAL_N: usize = 10;
const MAPPING_QUALITY_UNAVAILABLE: u8 = 255;

/// `MannWhitneyU.Result`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MwuResult {
    pub u: f64,
    pub z: f64,
    pub p: f64,
    pub median_shift: f64,
}

/// `MannWhitneyU.calculateRank` on sorted series: the merged ranks (`float`, 1-based; on equal
/// values series 1 first), tie bands averaged in `float`, and the tie band sizes.
fn calculate_rank(s1: &[f64], s2: &[f64]) -> (Vec<(f64, f32, u8)>, Vec<usize>) {
    let n = s1.len() + s2.len();
    let mut ranks: Vec<(f64, f32, u8)> = Vec::with_capacity(n);
    let (mut i, mut j) = (0, 0);
    for r in 0..n {
        // `ranks[r++] = new Rank(v, r, s)`: the index is evaluated (and r incremented) first
        let rank = (r + 1) as f32;
        if i >= s1.len() {
            ranks.push((s2[j], rank, 2));
            j += 1;
        } else if j >= s2.len() || s1[i] <= s2[j] {
            ranks.push((s1[i], rank, 1));
            i += 1;
        } else {
            ranks.push((s2[j], rank, 2));
            j += 1;
        }
    }
    let mut ties = Vec::new();
    let mut i = 0;
    while i < n {
        let mut rank = ranks[i].1;
        let mut count = 1;
        let mut j = i + 1;
        while j < n && ranks[j].0 == ranks[i].0 {
            rank += ranks[j].1;
            count += 1;
            j += 1;
        }
        if count > 1 {
            rank /= count as f32;
            for r in &mut ranks[i..i + count] {
                r.1 = rank;
            }
            ties.push(count);
        }
        i += count;
    }
    (ranks, ties)
}

/// `transformTies`: the sum of `count^3 - count` over tie bands not spanning every rank.
fn transform_ties(num_of_ranks: usize, ties: &[usize]) -> f64 {
    let mut s = 0.0;
    for &c in ties {
        if c != num_of_ranks {
            s += jmath::pow(c as f64, 3.0) - c as f64;
        }
    }
    s
}

/// `calculateZ(u, n1, n2, nties, FIRST_DOMINATES)`: continuity correction −0.5, dropped when
/// `nties` is 0; `int` products as Java computes them.
fn calculate_z(u: f64, n1: i32, n2: i32, nties: f64) -> f64 {
    let m = f64::from(n1.wrapping_mul(n2)) / 2.0;
    let correction = if nties == 0.0 { 0.0 } else { -0.5 };
    let n = n1.wrapping_add(n2);
    let sigma = ((f64::from(n1.wrapping_mul(n2)) / 12.0)
        * (f64::from(n.wrapping_add(1)) - nties / f64::from(n.wrapping_mul(n - 1))))
    .sqrt();
    (u - m - correction) / sigma
}

fn median(data: &[f64]) -> f64 {
    let len = data.len();
    let mid = len / 2;
    if len.is_multiple_of(2) {
        (data[mid] + data[mid - 1]) / 2.0
    } else {
        data[mid]
    }
}

/// `permutationTest(series1, series2, u)`: the share of the C(n1+n2, n1) ways to assign the ranks
/// to series 1 whose `2U` is below the observed one, ties at it counted half. GATK enumerates the
/// distinct permutations into a `Histogram<Long>` of `FastMath.round(2U)`; every rank here is a
/// half-integer and every count an integer (n1, n2 < 10), so the histogram is built exactly by
/// counting subsets per doubled rank sum (identical counts, all sums exact in `double`).
fn permutation_test(ranks: &[(f64, f32, u8)], n1: usize, u: f64) -> Result<f64, HcError> {
    let doubled: Vec<i64> = ranks
        .iter()
        .map(|r| {
            let d = 2.0 * f64::from(r.1);
            if d.fract() != 0.0 {
                Err(err(format!("rank {} is not a half-integer", r.1)))
            } else {
                Ok(d as i64)
            }
        })
        .collect::<Result<_, _>>()?;
    let max_sum: i64 = doubled.iter().sum();
    let width = max_sum as usize + 1;
    // ways[k][s]: subsets of size k of the ranks seen so far with doubled rank sum s
    let mut ways = vec![vec![0f64; width]; n1 + 1];
    ways[0][0] = 1.0;
    for &d in &doubled {
        for k in (1..=n1).rev() {
            for s in (d as usize..width).rev() {
                let add = ways[k - 1][s - d as usize];
                if add != 0.0 {
                    ways[k][s] += add;
                }
            }
        }
    }
    // 2 * newU = 2 * rankSum - n1 (n1 + 1)
    let offset = (n1 * (n1 + 1)) as i64;
    let mut histogram: BTreeMap<i64, f64> = BTreeMap::new();
    for (s, &c) in ways[n1].iter().enumerate() {
        if c != 0.0 {
            *histogram.entry(s as i64 - offset).or_insert(0.0) += c;
        }
    }
    let key = fast_math::round(2.0 * u);
    let at = histogram
        .get(&key)
        .ok_or_else(|| err("MannWhitneyU: the observed U is not in the permutation histogram"))?;
    let mut smaller = at / 2.0;
    for (&id, &c) in &histogram {
        if id < key {
            smaller += c;
        }
    }
    let count: f64 = histogram.values().sum();
    Ok(smaller / count)
}

/// `new MannWhitneyU().test(series1, series2, FIRST_DOMINATES)`: NaN everywhere when a series is
/// empty; `u` = U of series 1 from `float` rank sums; the normal approximation with continuity
/// correction when either series has at least 10 values, else the exact permutation p-value and
/// `z = NormalDistribution(0, 1).inverseCumulativeProbability(p)`.
pub fn mann_whitney_u(series1: &[f64], series2: &[f64]) -> Result<MwuResult, HcError> {
    let (n1, n2) = (series1.len(), series2.len());
    if n1 == 0 || n2 == 0 {
        // new Result(Float.NaN, ...) widened to double
        let nan = f64::from(f32::NAN);
        return Ok(MwuResult {
            u: nan,
            z: nan,
            p: nan,
            median_shift: nan,
        });
    }
    // Arrays.sort(double[]) sorts the callers' arrays in place
    let mut s1 = series1.to_vec();
    let mut s2 = series2.to_vec();
    s1.sort_by(|a, b| double_compare(*a, *b));
    s2.sort_by(|a, b| double_compare(*a, *b));
    let (ranks, ties) = calculate_rank(&s1, &s2);
    let nties = transform_ties(ranks.len(), &ties);
    // R1 as a float sum in rank order (R2 and U2 only serve the other test types)
    let mut r1 = 0f32;
    for r in ranks.iter().filter(|r| r.2 == 1) {
        r1 += r.1;
    }
    let n1d = n1 as f64;
    let u = f64::from(r1) - ((n1d * (n1d + 1.0)) / 2.0);
    let normal = NormalDistribution::new(0.0, 1.0);
    let (z, p) = if n1 >= MINIMUM_NORMAL_N || n2 >= MINIMUM_NORMAL_N {
        let z = calculate_z(u, n1 as i32, n2 as i32, nties);
        let p = 2.0 * normal.cumulative_probability(0.0 + z * 1.0);
        (z, p / 2.0)
    } else {
        let p = permutation_test(&ranks, n1, u)?;
        (normal.inverse_cumulative_probability(p), p)
    };
    Ok(MwuResult {
        u,
        z,
        p,
        median_shift: (median(&s1) - median(&s2)).abs(),
    })
}

/// The three rank sum annotations.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RankSumKind {
    BaseQuality,
    MappingQuality,
    ReadPosition,
}

/// `RankSumTest.isUsableRead` (MQ neither 0 nor 255), and for `ReadPosRankSumTest` also a soft
/// span reaching `[vc.start, vc.end + 1]`.
fn is_usable_read(kind: RankSumKind, read: &HcRead, vc: &VariantContext) -> bool {
    let base = read.mapq != 0 && read.mapq != MAPPING_QUALITY_UNAVAILABLE;
    match kind {
        RankSumKind::ReadPosition => {
            base && soft_start(read) <= vc.end + 1 && soft_end(read) >= vc.start
        }
        _ => base,
    }
}

/// `ReadUtils.getReadBaseQualityAtReferenceCoordinate(read, vc.getStart())`: the (signed byte)
/// quality of the read base at the site, none outside `[start, end]` or in a deletion.
fn read_base_quality(read: &HcRead, vc: &VariantContext) -> Option<f64> {
    let at = vc.start;
    if at < read_start(read) || read_end(read) < at {
        return None;
    }
    match read_index_for_ref(read, at) {
        Some((i, op)) if consumes_read(op) => {
            read.quals.get(i as usize).map(|&q| f64::from(q as i8))
        }
        _ => None,
    }
}

/// `ReadPosRankSumTest.getReadPosition`: 0 for a read starting just after the site with an
/// insertion as its first unclipped element; else the distance of the site's read index (hard
/// clips counted) from the nearer read end; none when the site is not in the read.
fn read_position(read: &HcRead, vc: &VariantContext) -> Option<f64> {
    if read_start(read) == vc.end + 1
        && read
            .cigar
            .iter()
            .map(|&(op, _)| op)
            .find(|&op| !is_clipping(op))
            == Some(CigarOp::Insertion)
    {
        return Some(0.0);
    }
    let (offset, _) = read_index_for_ref(read, vc.start)?;
    let hard = |e: Option<&(CigarOp, u32)>| match e {
        Some(&(CigarOp::HardClip, n)) => n as i32,
        _ => 0,
    };
    let leading = hard(read.cigar.first());
    let trailing = hard(read.cigar.last());
    let left = leading + offset;
    let right = read.bases.len() as i32 - 1 - offset + trailing;
    Some(f64::from(left.min(right)))
}

fn element(kind: RankSumKind, read: &HcRead, vc: &VariantContext) -> Option<f64> {
    match kind {
        RankSumKind::BaseQuality => read_base_quality(read, vc),
        RankSumKind::MappingQuality => Some(f64::from(read.mapq)),
        RankSumKind::ReadPosition => read_position(read, vc),
    }
}

/// `RankSumTest.annotate`: absent without a genotype; reads whose best allele over all the
/// likelihood alleles (ties towards the reference) is informative and that are usable give their
/// value (never −∞) to the reference series when that allele is the reference, else to the
/// alternate series when the call has it; absent when both series are empty or z is NaN, else
/// `String.format("%.3f", z)` of `MannWhitneyU(alt, ref)`.
pub fn rank_sum(
    kind: RankSumKind,
    vc: &VariantContext,
    likelihoods: &AlleleLikelihoods<Allele>,
) -> Result<Option<InfoValue>, HcError> {
    if vc.genotype.is_none() {
        return Ok(None);
    }
    let mut ref_values = Vec::new();
    let mut alt_values = Vec::new();
    for ba in likelihoods.best_alleles_breaking_ties_ref() {
        let read = &likelihoods.evidence[ba.evidence];
        if !(ba.is_informative() && is_usable_read(kind, read, vc)) {
            continue;
        }
        let Some(a) = ba.allele else { continue };
        let allele = &likelihoods.alleles[a];
        if let Some(v) = element(kind, read, vc) {
            if v != f64::NEG_INFINITY {
                if allele.is_ref {
                    ref_values.push(v);
                } else if vc.alleles.contains(allele) {
                    alt_values.push(v);
                }
            }
        }
    }
    if ref_values.is_empty() && alt_values.is_empty() {
        return Ok(None);
    }
    let z = mann_whitney_u(&alt_values, &ref_values)?.z;
    Ok((!z.is_nan()).then(|| InfoValue::Str(format_fixed(z, 3))))
}
