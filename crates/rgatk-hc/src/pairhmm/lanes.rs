// Ported from GATK 4.6.2.0 LoglessPairHMM.java, N2MemoryPairHMM.java, PairHMM.java, PairHMMModel.java, QualityUtils.java and MathUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The PairHMM with several haplotypes of one read side by side, one per vector lane.
//!
//! Every lane is its own matrix and runs exactly the scalar loop's arithmetic for its cells (the
//! same products and sums in the same order, no FMA, subnormals kept), so each lane's result has
//! the bits of [`super::scalar_sum`]. What vectorisation buys is independence: the deletion
//! recurrence `d[j] = m[j-1]·MD + d[j-1]·DD` is a chain of dependent operations along a row, and
//! L lanes run L such chains at once.
//!
//! The haplotypes of a call are sorted by length and grouped L at a time; a short last group is
//! padded with copies of a real haplotype. In a group every lane runs to the longest
//! haplotype's length. A shorter lane's extra columns never feed its own cells (cell `j` reads
//! only columns `<= j`), and its final sum takes only its columns `1..=len` by selecting, never
//! by multiplying with a mask: an extra column may hold Inf or NaN (a zero-length haplotype's
//! row 0 is `INITIAL_CONDITION / 0 = +Inf`).

#![cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(dead_code, unused_variables)
)] // only the scalar level exists on other targets

use super::{
    finish, prepare_read, HmmRead, Level, PairHmm, Row, DELETION_TO_DELETION, INDEL_TO_MATCH,
    INITIAL_CONDITION, INSERTION_TO_INSERTION, MATCH_TO_DELETION, MATCH_TO_INSERTION,
    MATCH_TO_MATCH,
};
use crate::error::HcError;

/// Lanes per group at each level: one vector register of `f64` on x86-64. On a Ryzen 9 9950X (Ultima 10 Mb,
/// 32 threads, user + system CPU) the scalar loop took 719 s, SSE2 × 2 325 s, AVX2 × 4 226 s and
/// AVX-512 × 8 215 s; two registers per lane group was slower at every level (SSE2 × 4 350 s,
/// AVX2 × 8 250 s, AVX-512 × 16 1,136 s).
#[cfg(target_arch = "x86_64")]
const SSE2_LANES: usize = 2;
#[cfg(target_arch = "x86_64")]
const AVX2_LANES: usize = 4;
#[cfg(target_arch = "x86_64")]
const AVX512_LANES: usize = 8;
/// On an Apple M5 (Ultima 10 Mb) NEON × 2 took 220.1 s at one thread and 39.5 s at ten, × 4
/// 196.9 s and 38.3 s, × 8 267.2 s and 51.5 s: two registers per group pays on arm64.
#[cfg(target_arch = "aarch64")]
const NEON_LANES: usize = 4;

/// The six rolling rows (M, I, D; previous and current), `L` values per column.
#[derive(Default)]
pub(super) struct Mats {
    v: [Vec<f64>; 6],
}

impl Mats {
    fn rows<const L: usize>(&mut self, w: usize) -> [&mut [[f64; L]]; 6] {
        self.v.each_mut().map(|v| {
            v.clear();
            v.resize(w * L, 0.0);
            v.as_chunks_mut::<L>().0
        })
    }
}

/// The lanes kernel's scratch, owned by [`PairHmm`].
#[derive(Default)]
pub(super) struct LaneBufs {
    mats: Mats,
    /// Haplotype indexes sorted by length, padded to a multiple of L.
    order: Vec<usize>,
    /// Every group's bases, interleaved `[column][lane]`, group after group.
    bases: Vec<u8>,
    /// Per group: start in `bases` and column count (the longest length in the group).
    spans: Vec<(usize, usize)>,
}

/// One level's kernel: the final sums of a group's lanes.
type Kernel<const L: usize> = unsafe fn(&[Row], &[[u8; L]], &[usize; L], &mut Mats) -> [f64; L];

/// [`super::compute_likelihoods_at`] for a lanes level.
///
/// # Safety
///
/// The CPU must have `level`'s instruction set.
pub(super) unsafe fn compute(
    level: Level,
    scratch: &mut PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead],
    out: &mut [f64],
) -> Result<(), HcError> {
    // SAFETY: passed on from the caller, who guarantees `level`'s instruction set.
    unsafe {
        match level {
            #[cfg(target_arch = "x86_64")]
            Level::Sse2 => drive::<SSE2_LANES>(sums_base, scratch, haplotypes, reads, out),
            #[cfg(target_arch = "x86_64")]
            Level::Avx2 => drive::<AVX2_LANES>(sums_avx2, scratch, haplotypes, reads, out),
            #[cfg(target_arch = "x86_64")]
            Level::Avx512 => drive::<AVX512_LANES>(sums_avx512, scratch, haplotypes, reads, out),
            #[cfg(target_arch = "aarch64")]
            Level::Neon => drive::<NEON_LANES>(sums_base, scratch, haplotypes, reads, out),
            _ => unreachable!("PairHMM level {level:?} has no lanes kernel on this target"),
        }
    }
}

/// Groups the haplotypes, then per read: prepare it, run every group, and turn the sums into
/// results in haplotype order (so the first error is the pairwise loop's).
///
/// # Safety
///
/// `kernel` must be callable on this CPU.
unsafe fn drive<const L: usize>(
    kernel: Kernel<L>,
    scratch: &mut PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead],
    out: &mut [f64],
) -> Result<(), HcError> {
    let nh = haplotypes.len();
    let PairHmm { rows, lanes, .. } = scratch;
    let LaneBufs {
        mats,
        order,
        bases,
        spans,
    } = lanes;

    order.clear();
    order.extend(0..nh);
    order.sort_by_key(|&h| haplotypes[h].len());
    let last = *order.last().expect("at least one haplotype");
    order.resize(nh.div_ceil(L) * L, last);
    bases.clear();
    spans.clear();
    for group in order.as_chunks::<L>().0 {
        // sorted ascending: the last lane is the longest
        let w = haplotypes[group[L - 1]].len();
        spans.push((bases.len(), w));
        for j in 0..w {
            for &h in group {
                bases.push(haplotypes[h].get(j).copied().unwrap_or(b'A'));
            }
        }
    }

    for (read, row_out) in reads.iter().zip(out.chunks_exact_mut(nh)) {
        prepare_read(
            &read.bases,
            &read.quals,
            &read.ins_gop,
            &read.del_gop,
            &read.gcp,
            rows,
        )?;
        for (gi, (group, &(start, w))) in order
            .as_chunks::<L>()
            .0
            .iter()
            .zip(spans.iter())
            .enumerate()
        {
            let hb = bases[start..start + w * L].as_chunks::<L>().0;
            let lens: [usize; L] = std::array::from_fn(|k| haplotypes[group[k]].len());
            // SAFETY: passed on from the caller.
            let sums = unsafe { kernel(rows, hb, &lens, mats) };
            for (k, &h) in group.iter().enumerate() {
                if gi * L + k < nh {
                    row_out[h] = sums[k];
                }
            }
        }
        for (o, hap) in row_out.iter_mut().zip(haplotypes) {
            *o = finish(*o, hap, &read.bases)?;
        }
    }
    Ok(())
}

/// The kernel. `haps[j - 1][k]` is lane `k`'s base at column `j`; `lens[k]` is lane `k`'s
/// haplotype length (`<= haps.len()`).
#[inline(always)]
#[allow(clippy::needless_range_loop)] // lane-wise index loops are what vectorises
fn lane_sums<const L: usize>(
    rows: &[Row],
    haps: &[[u8; L]],
    lens: &[usize; L],
    b: &mut Mats,
) -> [f64; L] {
    let w = haps.len() + 1;
    let [mut mp, mut ip, mut dp, mut mc, mut ic, mut dc] = b.rows::<L>(w);
    // Row 0: deletionMatrix[0][j] = INITIAL_CONDITION / haplotypeBases.length for all j;
    // matchMatrix[0] and insertionMatrix[0] stay zero (`rows` zeroed them).
    let mut init = [0.0; L];
    for k in 0..L {
        init[k] = INITIAL_CONDITION / lens[k] as f64;
    }
    dp.fill(init);

    for row in rows {
        let tr = row.tr;
        let x = row.base;
        let x_n = x == b'N';
        let (mm, im) = (tr[MATCH_TO_MATCH], tr[INDEL_TO_MATCH]);
        let (mi, ii) = (tr[MATCH_TO_INSERTION], tr[INSERTION_TO_INSERTION]);
        let (md, dd) = (tr[MATCH_TO_DELETION], tr[DELETION_TO_DELETION]);
        let (match_prior, mismatch_prior) = (row.match_prior, row.mismatch_prior);
        // column 0 of every matrix is zero
        mc[0] = [0.0; L];
        ic[0] = [0.0; L];
        dc[0] = [0.0; L];
        // the previous row's column j - 1 (carried) and column j, and the current row's j - 1
        let (mut m_diag, mut i_diag, mut d_diag) = (mp[0], ip[0], dp[0]);
        let mut m_left = [0.0; L];
        let mut d_left = [0.0; L];
        let prev = mp[1..].iter().zip(&ip[1..]).zip(&dp[1..]);
        let cur = mc[1..]
            .iter_mut()
            .zip(ic[1..].iter_mut())
            .zip(dc[1..].iter_mut());
        for ((y, ((m_up, i_up), d_up)), ((mcj, icj), dcj)) in haps.iter().zip(prev).zip(cur) {
            let mut m = [0.0; L];
            let mut i = [0.0; L];
            let mut d = [0.0; L];
            for k in 0..L {
                // initializePriors: x == y || x == 'N' || y == 'N' (`|`, not `||`: no branches)
                let is_match = (x == y[k]) | x_n | (y[k] == b'N');
                let prior = if is_match {
                    match_prior
                } else {
                    mismatch_prior
                };
                m[k] = prior * (m_diag[k] * mm + i_diag[k] * im + d_diag[k] * im);
                i[k] = m_up[k] * mi + i_up[k] * ii;
                d[k] = m_left[k] * md + d_left[k] * dd;
            }
            *mcj = m;
            *icj = i;
            *dcj = d;
            (m_diag, i_diag, d_diag) = (*m_up, *i_up, *d_up);
            m_left = m;
            d_left = d;
        }
        std::mem::swap(&mut mp, &mut mc);
        std::mem::swap(&mut ip, &mut ic);
        std::mem::swap(&mut dp, &mut dc);
    }

    // after the last swap the final row is in mp/ip; each lane sums its own columns 1..=len in
    // ascending order (adding an exact +0.0 past its end, which leaves a non-negative sum as is)
    let mut sum = [0.0; L];
    for (j, (m, i)) in mp.iter().zip(ip.iter()).enumerate().skip(1) {
        for k in 0..L {
            let add = m[k] + i[k];
            sum[k] += if j <= lens[k] { add } else { 0.0 };
        }
    }
    sum
}

/// The baseline levels (SSE2 on x86-64, NEON on aarch64): no extra instruction set.
///
/// # Safety
///
/// None needed; `unsafe` only to share the [`Kernel`] type.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
unsafe fn sums_base<const L: usize>(
    rows: &[Row],
    haps: &[[u8; L]],
    lens: &[usize; L],
    b: &mut Mats,
) -> [f64; L] {
    lane_sums(rows, haps, lens, b)
}

/// # Safety
///
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn sums_avx2(
    rows: &[Row],
    haps: &[[u8; AVX2_LANES]],
    lens: &[usize; AVX2_LANES],
    b: &mut Mats,
) -> [f64; AVX2_LANES] {
    lane_sums(rows, haps, lens, b)
}

/// # Safety
///
/// The CPU must have AVX-512F.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn sums_avx512(
    rows: &[Row],
    haps: &[[u8; AVX512_LANES]],
    lens: &[usize; AVX512_LANES],
    b: &mut Mats,
) -> [f64; AVX512_LANES] {
    lane_sums(rows, haps, lens, b)
}
