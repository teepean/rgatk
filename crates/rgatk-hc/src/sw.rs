// Ported from GATK 4.6.2.0 SmithWatermanJavaAligner.java, SmithWatermanAlignmentConstants.java and Utils.java lastIndexOf (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's pure-Java Smith-Waterman aligner (`SmithWatermanJavaAligner`): linear gap costs, ties
//! broken diagonal, then horizontal, then vertical, and the overhang strategies. Pure `i32`
//! arithmetic, as GATK. Input is assumed upper-case.

use crate::cigar::Cigar;
use crate::error::HcError;
use crate::pairhmm::{available_levels, default_level, Level};
use crate::reads::CigarOp;

mod diag;

/// `SWParameters`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SwParameters {
    pub match_value: i32,
    pub mismatch_penalty: i32,
    pub gap_open_penalty: i32,
    pub gap_extend_penalty: i32,
}

/// `SmithWatermanAlignmentConstants.ORIGINAL_DEFAULT`.
pub const ORIGINAL_DEFAULT: SwParameters = SwParameters {
    match_value: 3,
    mismatch_penalty: -1,
    gap_open_penalty: -4,
    gap_extend_penalty: -3,
};
/// `SmithWatermanAlignmentConstants.STANDARD_NGS` (dangling-end recovery).
pub const STANDARD_NGS: SwParameters = SwParameters {
    match_value: 25,
    mismatch_penalty: -50,
    gap_open_penalty: -110,
    gap_extend_penalty: -6,
};
/// `SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS` (haplotype to reference).
pub const NEW_SW_PARAMETERS: SwParameters = SwParameters {
    match_value: 200,
    mismatch_penalty: -150,
    gap_open_penalty: -260,
    gap_extend_penalty: -11,
};
/// `SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS`.
pub const ALIGNMENT_TO_BEST_HAPLOTYPE: SwParameters = SwParameters {
    match_value: 10,
    mismatch_penalty: -15,
    gap_open_penalty: -30,
    gap_extend_penalty: -5,
};

/// `SWOverhangStrategy`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SwOverhang {
    SoftClip,
    Indel,
    LeadingIndel,
    Ignore,
}

/// `SmithWatermanAlignment`: the CIGAR of the alternate against the reference and the
/// alternate's start offset on the reference.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SwAlignment {
    pub cigar: Cigar,
    pub offset: i32,
}

/// `Utils.lastIndexOf`: the last index of `query` in `reference`, or -1.
pub fn last_index_of(reference: &[u8], query: &[u8]) -> i32 {
    let ql = query.len();
    let mut r = reference.len() as i64 - ql as i64;
    while r >= 0 {
        let ru = r as usize;
        if reference[ru..ru + ql] == *query {
            return r as i32;
        }
        r -= 1;
    }
    -1
}

/// `MATRIX_MIN_CUTOFF = (int) -1.0e8`.
const MATRIX_MIN_CUTOFF: i32 = -100_000_000;
/// `lowInitValue = Integer.MIN_VALUE / 2`: the initial best gap scores.
const LOW_INIT_VALUE: i32 = i32::MIN / 2;

#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    Match,
    Insertion,
    Deletion,
    Clip,
}

/// `SmithWatermanJavaAligner.align`. GATK's `IllegalArgumentException` for an empty sequence
/// is `HcError::Cigar` with GATK's message.
pub fn align(
    reference: &[u8],
    alternate: &[u8],
    parameters: &SwParameters,
    overhang: SwOverhang,
) -> Result<SwAlignment, HcError> {
    align_at(default_level(), reference, alternate, parameters, overhang)
}

/// [`align`] with a forced matrix kernel (tests and timing): `Level::Scalar` and `Level::Sse2` are
/// the row-major loop, every other level the anti-diagonal kernel. Every level gives the same
/// alignment.
///
/// # Panics
///
/// If `level` is not in [`available_levels`].
#[doc(hidden)]
pub fn align_at(
    level: Level,
    reference: &[u8],
    alternate: &[u8],
    parameters: &SwParameters,
    overhang: SwOverhang,
) -> Result<SwAlignment, HcError> {
    assert!(
        available_levels().contains(&level),
        "Smith-Waterman level {level:?} is not available on this CPU"
    );
    if reference.is_empty() || alternate.is_empty() {
        return Err(HcError::Cigar(
            "Non-null, non-empty sequences are required for the Smith-Waterman calculation".into(),
        ));
    }

    // avoid running full Smith-Waterman if there is an exact match of alternate in reference
    let mut match_index = -1;
    if overhang == SwOverhang::SoftClip || overhang == SwOverhang::Ignore {
        match_index = last_index_of(reference, alternate);
    }
    if match_index != -1 {
        return Ok(SwAlignment {
            cigar: vec![(CigarOp::Match, alternate.len() as u32)],
            offset: match_index,
        });
    }

    let n = reference.len() + 1;
    let m = alternate.len() + 1;
    let mats = match level {
        // SSE2 alone has no 32-bit signed max or blend (SSE4.1), and the anti-diagonal kernel
        // measured slower there than the row-major loop (Ultima 10 Mb, 32 threads: +21 s CPU)
        Level::Scalar | Level::Sse2 => {
            scalar_matrices(reference, alternate, n, m, overhang, parameters)
        }
        // SAFETY: `level` is in `available_levels()` (asserted above), which lists a level only
        // when this CPU has its instruction set.
        _ => unsafe { diag::matrices(level, reference, alternate, n, m, overhang, parameters) },
    };
    Ok(calculate_cigar(&mats, n, m, overhang))
}

/// What the traceback reads: the scores of the last column and the last row, and the backtrack
/// of every interior cell.
struct Matrices {
    /// `last_col[i]`: the score at `(i, m - 1)` (index 0 unused).
    last_col: Vec<i32>,
    /// `last_row[j]`: the score at `(n - 1, j)` (index 0 unused).
    last_row: Vec<i32>,
    bt: Backtrack,
}

/// The backtrack matrix: `0` diagonal, `-k` a horizontal gap of `k`, `+k` a vertical gap of `k`.
#[cfg_attr(
    not(any(target_arch = "x86_64", target_arch = "aarch64")),
    allow(dead_code)
)] // `Diag` is built only by the vector levels
enum Backtrack {
    /// `v[i * ncol + j]`.
    RowMajor { v: Vec<i32>, ncol: usize },
    /// Anti-diagonal-major: the interior cells of diagonal `d = i + j` from row
    /// `i_lo(d) = max(1, d - (m - 1))` up, starting at `offsets[d]`.
    Diag {
        v: Vec<i32>,
        offsets: Vec<usize>,
        m: usize,
    },
}

impl Backtrack {
    fn get(&self, i: usize, j: usize) -> i32 {
        match self {
            Backtrack::RowMajor { v, ncol } => v[i * ncol + j],
            Backtrack::Diag { v, offsets, m } => {
                let d = i + j;
                let i_lo = 1.max(d.saturating_sub(m - 1));
                v[offsets[d] + (i - i_lo)]
            }
        }
    }
}

/// `SmithWatermanJavaAligner`'s row-major matrix, as [`Matrices`].
fn scalar_matrices(
    reference: &[u8],
    alternate: &[u8],
    n: usize,
    m: usize,
    overhang: SwOverhang,
    p: &SwParameters,
) -> Matrices {
    let mut sw = vec![0i32; n * m];
    let mut btrack = vec![0i32; n * m];
    calculate_matrix(
        reference,
        alternate,
        &mut sw,
        &mut btrack,
        n,
        m,
        overhang,
        p,
    );
    Matrices {
        last_col: (0..n).map(|i| sw[i * m + m - 1]).collect(),
        last_row: sw[(n - 1) * m..].to_vec(),
        bt: Backtrack::RowMajor { v: btrack, ncol: m },
    }
}

#[allow(clippy::too_many_arguments)]
fn calculate_matrix(
    reference: &[u8],
    alternate: &[u8],
    sw: &mut [i32],
    btrack: &mut [i32],
    nrow: usize,
    ncol: usize,
    overhang: SwOverhang,
    p: &SwParameters,
) {
    let low_init_value = LOW_INIT_VALUE;
    let mut best_gap_v = vec![low_init_value; ncol + 1];
    let mut gap_size_v = vec![0i32; ncol + 1];
    let mut best_gap_h = vec![low_init_value; nrow + 1];
    let mut gap_size_h = vec![0i32; nrow + 1];

    // initialize the edges with gap penalties to keep track of indels at the edges of alignments
    if overhang == SwOverhang::Indel || overhang == SwOverhang::LeadingIndel {
        sw[1] = p.gap_open_penalty;
        let mut current = p.gap_open_penalty;
        for cell in sw.iter_mut().take(ncol).skip(2) {
            current = current.wrapping_add(p.gap_extend_penalty);
            *cell = current;
        }
        sw[ncol] = p.gap_open_penalty;
        current = p.gap_open_penalty;
        for i in 2..nrow {
            current = current.wrapping_add(p.gap_extend_penalty);
            sw[i * ncol] = current;
        }
    }

    let w_open = p.gap_open_penalty;
    let w_extend = p.gap_extend_penalty;
    let w_match = p.match_value;
    let w_mismatch = p.mismatch_penalty;

    for i in 1..nrow {
        let a_base = reference[i - 1];
        for j in 1..ncol {
            let b_base = alternate[j - 1];
            let step_diag = sw[(i - 1) * ncol + j - 1].wrapping_add(if a_base == b_base {
                w_match
            } else {
                w_mismatch
            });

            let mut prev_gap = sw[(i - 1) * ncol + j].wrapping_add(w_open);
            best_gap_v[j] = best_gap_v[j].wrapping_add(w_extend);
            if prev_gap > best_gap_v[j] {
                best_gap_v[j] = prev_gap;
                gap_size_v[j] = 1;
            } else {
                gap_size_v[j] += 1;
            }
            let step_down = best_gap_v[j];
            let kd = gap_size_v[j];

            prev_gap = sw[i * ncol + j - 1].wrapping_add(w_open);
            best_gap_h[i] = best_gap_h[i].wrapping_add(w_extend);
            if prev_gap > best_gap_h[i] {
                best_gap_h[i] = prev_gap;
                gap_size_h[i] = 1;
            } else {
                gap_size_h[i] += 1;
            }
            let step_right = best_gap_h[i];
            let ki = gap_size_h[i];

            // priority: step diagonal, step right, step down
            let diag_highest_or_equal = step_diag >= step_down && step_diag >= step_right;
            if diag_highest_or_equal {
                sw[i * ncol + j] = MATRIX_MIN_CUTOFF.max(step_diag);
                btrack[i * ncol + j] = 0;
            } else if step_right >= step_down {
                sw[i * ncol + j] = MATRIX_MIN_CUTOFF.max(step_right);
                btrack[i * ncol + j] = -ki; // negative = horizontal
            } else {
                sw[i * ncol + j] = MATRIX_MIN_CUTOFF.max(step_down);
                btrack[i * ncol + j] = kd; // positive = vertical
            }
        }
    }
}

fn make_element(state: State, length: i32) -> (CigarOp, u32) {
    let op = match state {
        State::Match => CigarOp::Match,
        State::Insertion => CigarOp::Insertion,
        State::Deletion => CigarOp::Deletion,
        State::Clip => CigarOp::SoftClip,
    };
    (op, length as u32)
}

fn calculate_cigar(mats: &Matrices, nrow: usize, ncol: usize, overhang: SwOverhang) -> SwAlignment {
    let ref_length = (nrow - 1) as i32;
    let alt_length = (ncol - 1) as i32;

    let mut p1: i32 = 0;
    let mut p2: i32;
    let mut maxscore = i32::MIN;
    let mut segment_length: i32 = 0;

    if overhang == SwOverhang::Indel {
        p1 = ref_length;
        p2 = alt_length;
    } else {
        // largest score on the rightmost column; >= so that of equal scores the one closer to
        // the diagonal wins
        p2 = alt_length;
        for i in 1..nrow as i32 {
            let cur = mats.last_col[i as usize];
            if cur >= maxscore {
                p1 = i;
                maxscore = cur;
            }
        }
        // now a larger score on the bottom-most row
        if overhang != SwOverhang::LeadingIndel {
            for j in 1..ncol as i32 {
                let cur = mats.last_row[j as usize];
                if cur > maxscore || (cur == maxscore && (ref_length - j).abs() < (p1 - p2).abs()) {
                    p1 = ref_length;
                    p2 = j;
                    maxscore = cur;
                    segment_length = alt_length - j;
                }
            }
        }
    }
    let mut lce: Vec<(CigarOp, u32)> = Vec::with_capacity(5);
    if segment_length > 0 && overhang == SwOverhang::SoftClip {
        lce.push(make_element(State::Clip, segment_length));
        segment_length = 0;
    }

    let mut state = State::Match;
    loop {
        let btr = mats.bt.get(p1 as usize, p2 as usize);
        let mut step_length = 1;
        let new_state = if btr > 0 {
            step_length = btr;
            State::Deletion
        } else if btr < 0 {
            step_length = -btr;
            State::Insertion
        } else {
            State::Match
        };
        match new_state {
            State::Match => {
                p1 -= 1;
                p2 -= 1;
            }
            State::Insertion => p2 -= step_length,
            State::Deletion => p1 -= step_length,
            State::Clip => unreachable!(),
        }
        if new_state == state {
            segment_length += step_length;
        } else {
            if segment_length > 0 {
                lce.push(make_element(state, segment_length));
            }
            segment_length = step_length;
            state = new_state;
        }
        if !(p1 > 0 && p2 > 0) {
            break;
        }
    }

    let alignment_offset = if overhang == SwOverhang::SoftClip {
        lce.push(make_element(state, segment_length));
        if p2 > 0 {
            lce.push(make_element(State::Clip, p2));
        }
        p1
    } else if overhang == SwOverhang::Ignore {
        lce.push(make_element(state, segment_length + p2));
        p1 - p2
    } else {
        lce.push(make_element(state, segment_length));
        if p1 > 0 {
            lce.push(make_element(State::Deletion, p1));
        } else if p2 > 0 {
            lce.push(make_element(State::Insertion, p2));
        }
        0
    };
    lce.reverse();
    SwAlignment {
        cigar: lce,
        offset: alignment_offset,
    }
}
