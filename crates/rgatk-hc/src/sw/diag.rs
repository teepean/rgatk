// Ported from GATK 4.6.2.0 SmithWatermanJavaAligner.java, SmithWatermanAlignmentConstants.java and Utils.java lastIndexOf (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `SmithWatermanJavaAligner`'s matrix computed along anti-diagonals, several cells per vector.
//!
//! Cell `(i, j)` reads only `(i-1, j-1)`, `(i-1, j)` (the vertical gap state of column `j`) and
//! `(i, j-1)` (the horizontal gap state of row `i`), all on the two previous anti-diagonals
//! `d - 1` and `d - 2` (`d = i + j`). So the cells of one anti-diagonal are independent, and each
//! is computed with exactly the scalar loop's integer operations and comparisons (strict `>` in
//! the gap updates; ties diagonal, then right, then down). Every cell therefore has the scalar
//! value and backtrack, and the traceback reads the same matrix.
//!
//! Every diagonal is stored by row `i`, so a cell's neighbours sit at `i - 1` and `i`, and the
//! alternate is stored reversed so that its base for `(i, d - i)` is contiguous in `i` too.

#![cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(dead_code, unused_variables)
)] // only the scalar level exists on other targets

use super::{Backtrack, Matrices, SwOverhang, SwParameters, LOW_INIT_VALUE, MATRIX_MIN_CUTOFF};
use crate::pairhmm::Level;

/// [`super::align_at`]'s matrices for a vector level.
///
/// # Safety
///
/// The CPU must have `level`'s instruction set.
pub(super) unsafe fn matrices(
    level: Level,
    reference: &[u8],
    alternate: &[u8],
    n: usize,
    m: usize,
    overhang: SwOverhang,
    p: &SwParameters,
) -> Matrices {
    match level {
        // SAFETY: passed on from the caller, who guarantees the instruction set.
        #[cfg(target_arch = "x86_64")]
        Level::Avx2 => unsafe { run_avx2(reference, alternate, n, m, overhang, p) },
        // SAFETY: as above.
        #[cfg(target_arch = "x86_64")]
        Level::Avx512 => unsafe { run_avx512(reference, alternate, n, m, overhang, p) },
        #[cfg(target_arch = "aarch64")]
        Level::Neon => run(reference, alternate, n, m, overhang, p),
        _ => unreachable!("Smith-Waterman level {level:?} has no vector kernel on this target"),
    }
}

/// # Safety
///
/// The CPU must have AVX2.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn run_avx2(
    reference: &[u8],
    alternate: &[u8],
    n: usize,
    m: usize,
    overhang: SwOverhang,
    p: &SwParameters,
) -> Matrices {
    run(reference, alternate, n, m, overhang, p)
}

/// # Safety
///
/// The CPU must have AVX-512F.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f")]
unsafe fn run_avx512(
    reference: &[u8],
    alternate: &[u8],
    n: usize,
    m: usize,
    overhang: SwOverhang,
    p: &SwParameters,
) -> Matrices {
    run(reference, alternate, n, m, overhang, p)
}

/// The edge scores of row 0 (`len = m`) or column 0 (`len = n`): zero, or for the `Indel` and
/// `LeadingIndel` overhangs `open` at 1 and then `extend` added per step (wrapping, as GATK).
fn edge(len: usize, overhang: SwOverhang, p: &SwParameters) -> Vec<i32> {
    let mut e = vec![0i32; len];
    if (overhang == SwOverhang::Indel || overhang == SwOverhang::LeadingIndel) && len > 1 {
        let mut current = p.gap_open_penalty;
        e[1] = current;
        for v in e.iter_mut().skip(2) {
            current = current.wrapping_add(p.gap_extend_penalty);
            *v = current;
        }
    }
    e
}

/// One anti-diagonal state, indexed by row `i`.
struct Diag {
    /// Score.
    h: Vec<i32>,
    /// Vertical gap score and length (`bestGapV`, `gapSizeV` of the cell's column).
    v: Vec<i32>,
    kv: Vec<i32>,
    /// Horizontal gap score and length (`bestGapH`, `gapSizeH` of the cell's row).
    z: Vec<i32>,
    kz: Vec<i32>,
}

impl Diag {
    fn new(n: usize) -> Self {
        Diag {
            h: vec![0; n],
            v: vec![0; n],
            kv: vec![0; n],
            z: vec![0; n],
            kz: vec![0; n],
        }
    }
}

#[inline(always)]
fn run(
    reference: &[u8],
    alternate: &[u8],
    n: usize,
    m: usize,
    overhang: SwOverhang,
    p: &SwParameters,
) -> Matrices {
    let row0 = edge(m, overhang, p);
    let col0 = edge(n, overhang, p);
    let alt_rev: Vec<u8> = alternate.iter().rev().copied().collect();
    let mut cur = Diag::new(n);
    let mut d1 = Diag::new(n);
    let mut h2 = vec![0i32; n];
    let mut bt = vec![0i32; (n - 1) * (m - 1)];
    let mut offsets = vec![0usize; n + m - 1];
    let mut last_col = vec![0i32; n];
    let mut last_row = vec![0i32; m];
    let mut written = 0;

    for d in 0..n + m - 1 {
        // the edge cells of this diagonal: (0, d) and (d, 0)
        if d < m {
            cur.h[0] = row0[d];
            cur.v[0] = LOW_INIT_VALUE;
            cur.kv[0] = 0;
        }
        if d < n {
            cur.h[d] = col0[d];
            cur.z[d] = LOW_INIT_VALUE;
            cur.kz[d] = 0;
        }
        offsets[d] = written;
        if d >= 2 {
            let i_lo = 1.max(d.saturating_sub(m - 1));
            let i_hi = (n - 1).min(d - 1);
            if i_lo <= i_hi {
                let len = i_hi - i_lo + 1;
                let a = i_lo + (m - 1) - d; // alt_rev index of row i_lo
                cells(
                    &reference[i_lo - 1..i_hi],
                    &alt_rev[a..a + len],
                    &h2[i_lo - 1..i_hi],
                    &d1,
                    i_lo,
                    &mut cur,
                    &mut bt[written..written + len],
                    p,
                );
                written += len;
            }
        }
        if d >= m - 1 && d - (m - 1) >= 1 && d - (m - 1) < n {
            let i = d - (m - 1);
            last_col[i] = cur.h[i];
        }
        if d >= n - 1 && d - (n - 1) >= 1 && d - (n - 1) < m {
            last_row[d - (n - 1)] = cur.h[n - 1];
        }
        // rotate: d becomes d - 1, and the old d - 1 scores become d - 2; the buffers left in
        // `cur` (old d - 2 scores, old d - 1 gap states) are overwritten before they are read
        std::mem::swap(&mut d1, &mut cur);
        std::mem::swap(&mut h2, &mut cur.h);
    }
    debug_assert_eq!(written, bt.len());
    Matrices {
        last_col,
        last_row,
        bt: Backtrack::Diag { v: bt, offsets, m },
    }
}

/// The interior cells of one diagonal, rows `i_lo..i_lo + bt.len()`: the scalar loop's body
/// written with selects. `refs[k]`, `alts[k]` and `diag[k]` belong to row `i_lo + k`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
#[allow(clippy::needless_range_loop)] // index loops over equal-length slices vectorise
fn cells(
    refs: &[u8],
    alts: &[u8],
    diag: &[i32],
    prev: &Diag,
    i_lo: usize,
    cur: &mut Diag,
    bt: &mut [i32],
    p: &SwParameters,
) {
    let len = bt.len();
    let (open, extend) = (p.gap_open_penalty, p.gap_extend_penalty);
    let (w_match, w_mismatch) = (p.match_value, p.mismatch_penalty);
    // up (i - 1, j) and left (i, j - 1) on the previous diagonal
    let (up_h, up_v, up_kv) = (
        &prev.h[i_lo - 1..i_lo - 1 + len],
        &prev.v[i_lo - 1..i_lo - 1 + len],
        &prev.kv[i_lo - 1..i_lo - 1 + len],
    );
    let (left_h, left_z, left_kz) = (
        &prev.h[i_lo..i_lo + len],
        &prev.z[i_lo..i_lo + len],
        &prev.kz[i_lo..i_lo + len],
    );
    let refs = &refs[..len];
    let alts = &alts[..len];
    let diag = &diag[..len];
    let h = &mut cur.h[i_lo..i_lo + len];
    let v = &mut cur.v[i_lo..i_lo + len];
    let kv = &mut cur.kv[i_lo..i_lo + len];
    let z = &mut cur.z[i_lo..i_lo + len];
    let kz = &mut cur.kz[i_lo..i_lo + len];
    for k in 0..len {
        let step_diag = diag[k].wrapping_add(if refs[k] == alts[k] {
            w_match
        } else {
            w_mismatch
        });
        // bestGapV: open from above beats the extended gap only if strictly greater
        let pv = up_h[k].wrapping_add(open);
        let ev = up_v[k].wrapping_add(extend);
        let open_v = pv > ev;
        let step_down = if open_v { pv } else { ev };
        let kd = if open_v { 1 } else { up_kv[k].wrapping_add(1) };
        // bestGapH: likewise from the left
        let ph = left_h[k].wrapping_add(open);
        let eh = left_z[k].wrapping_add(extend);
        let open_h = ph > eh;
        let step_right = if open_h { ph } else { eh };
        let ki = if open_h {
            1
        } else {
            left_kz[k].wrapping_add(1)
        };
        // priority: diagonal, right, down
        let diag_best = (step_diag >= step_down) & (step_diag >= step_right);
        let right_best = step_right >= step_down;
        let step = if diag_best {
            step_diag
        } else if right_best {
            step_right
        } else {
            step_down
        };
        let b = if diag_best {
            0
        } else if right_best {
            ki.wrapping_neg()
        } else {
            kd
        };
        h[k] = MATRIX_MIN_CUTOFF.max(step);
        v[k] = step_down;
        kv[k] = kd;
        z[k] = step_right;
        kz[k] = ki;
        bt[k] = b;
    }
}
