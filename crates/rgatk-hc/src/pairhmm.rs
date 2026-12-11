// Ported from GATK 4.6.2.0 LoglessPairHMM.java, N2MemoryPairHMM.java, PairHMM.java, PairHMMModel.java, QualityUtils.java and MathUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `LoglessPairHMM`, the double-precision Java implementation that
//! `PairHMM.Implementation.FASTEST_AVAILABLE` resolves to on macOS arm64 (GKL's native libraries
//! are x86_64 only), bit for bit.
//!
//! In HaplotypeCaller `recacheReadValues` is always `true` and the haplotype start index is
//! always 0, so every (read, haplotype) likelihood is a pure function of its inputs: the
//! transitions and priors are recomputed per call and the only state GATK keeps between calls
//! (row 0 of the deletion matrix) is a function of the haplotype length. This port therefore
//! keeps two rolling rows per matrix and no state that can affect a result; the arithmetic and
//! its order are exactly GATK's (no FMA, no reassociation, IEEE subnormals).

use crate::error::HcError;
use crate::gatk_math::approximate_log10_sum_log10;
use rgatk_java::{jformat, jmath};
use std::sync::OnceLock;

/// `LoglessPairHMM.INITIAL_CONDITION = Math.pow(2, 1020)` (bits `0x7fb0000000000000`).
pub const INITIAL_CONDITION: f64 = f64::from_bits(0x7fb0_0000_0000_0000);
/// `LoglessPairHMM.INITIAL_CONDITION_LOG10 = Math.log10(INITIAL_CONDITION)`
/// (bits `0x407330cf3d4eda85`; `tests/pairhmm.rs` checks it against `jmath::log10`).
pub const INITIAL_CONDITION_LOG10: f64 = f64::from_bits(0x4073_30cf_3d4e_da85);
/// `LoglessPairHMM.TRISTATE_CORRECTION`.
const TRISTATE_CORRECTION: f64 = 3.0;

/// `QualityUtils.MAX_QUAL`.
const MAX_QUAL: usize = 254;

struct Tables {
    /// `QualityUtils.qualToErrorProbCache`: `Math.pow(10.0, q / -10.0)` (a division, not `* -0.1`).
    err: [f64; MAX_QUAL + 1],
    /// `QualityUtils.qualToProb(byte)`: `1.0 - qualToErrorProb(q)`.
    prob: [f64; MAX_QUAL + 1],
    /// `PairHMMModel.matchToMatchProb`: the triangular table, `(max * (max + 1)) / 2 + min`.
    match_to_match: Vec<f64>,
}

fn tables() -> &'static Tables {
    static T: OnceLock<Tables> = OnceLock::new();
    T.get_or_init(|| {
        let mut err = [0.0; MAX_QUAL + 1];
        let mut prob = [0.0; MAX_QUAL + 1];
        for q in 0..=MAX_QUAL {
            err[q] = jmath::pow(10.0, q as f64 / -10.0);
            prob[q] = 1.0 - err[q];
        }
        // PairHMMModel: LN10 = Math.log(10), INV_LN10 = 1.0 / LN10
        let inv_ln10 = 1.0 / jmath::log(10.0);
        let mut mm = vec![0.0; ((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1];
        let mut offset = 0;
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                let log10_sum = approximate_log10_sum_log10(-0.1 * i as f64, -0.1 * j as f64);
                // Math.log1p(-Math.min(1, Math.pow(10, log10Sum))) * INV_LN10
                let log10_mm =
                    jmath::log1p(-jmath::min(1.0, jmath::pow(10.0, log10_sum))) * inv_ln10;
                mm[offset + j] = jmath::pow(10.0, log10_mm);
            }
            offset += i + 1;
        }
        Tables {
            err,
            prob,
            match_to_match: mm,
        }
    })
}

/// `QualityUtils.qualToErrorProb(byte)`: `qualToErrorProbCache[q & 0xff]`.
///
/// Qualities above 254 do not exist in GATK's cache (`ArrayIndexOutOfBoundsException`); this
/// panics for 255.
pub fn qual_to_error_prob(q: u8) -> f64 {
    tables().err[q as usize]
}

/// `QualityUtils.qualToProb(byte)`: `1.0 - qualToErrorProb(q)`.
pub fn qual_to_prob(q: u8) -> f64 {
    tables().prob[q as usize]
}

/// `PairHMMModel.matchToMatchProb(int insQual, int delQual)`: the probability that neither an
/// insertion nor a deletion starts here.
pub fn match_to_match_prob(ins_qual: u32, del_qual: u32) -> f64 {
    let (min_qual, max_qual) = if ins_qual <= del_qual {
        (ins_qual, del_qual)
    } else {
        (del_qual, ins_qual)
    };
    if MAX_QUAL < max_qual as usize {
        1.0 - jmath::pow(
            10.0,
            approximate_log10_sum_log10(-0.1 * min_qual as f64, -0.1 * max_qual as f64),
        )
    } else {
        let max = max_qual as usize;
        tables().match_to_match[((max * (max + 1)) >> 1) + min_qual as usize]
    }
}

// Transition slots (PairHMMModel).
const MATCH_TO_MATCH: usize = 0;
const INDEL_TO_MATCH: usize = 1;
const MATCH_TO_INSERTION: usize = 2;
const INSERTION_TO_INSERTION: usize = 3;
const MATCH_TO_DELETION: usize = 4;
const DELETION_TO_DELETION: usize = 5;

/// The PairHMM inputs of one processed read (GATK's quality-modified read and the
/// `StandardPairHMMInputScoreImputator`'s penalties).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HmmRead {
    pub bases: Vec<u8>,
    /// The HMM base qualities (GATK's `HMMQuals` transient attribute).
    pub quals: Vec<u8>,
    pub ins_gop: Vec<u8>,
    pub del_gop: Vec<u8>,
    /// `constantGCP` for every base.
    pub gcp: Vec<u8>,
}

/// What the matrix pass needs from one read position: the transitions of `qualToTransProbs`, the
/// read base, and the two priors of `initializePriors`.
#[derive(Clone, Copy, Debug, Default)]
struct Row {
    tr: [f64; 6],
    base: u8,
    /// `qualToProb(q)`.
    match_prior: f64,
    /// `qualToErrorProb(q) / TRISTATE_CORRECTION`.
    mismatch_prior: f64,
}

/// The six rolling rows of the scalar matrix pass.
#[derive(Default)]
struct ScalarBufs {
    m_prev: Vec<f64>,
    i_prev: Vec<f64>,
    d_prev: Vec<f64>,
    m_cur: Vec<f64>,
    i_cur: Vec<f64>,
    d_cur: Vec<f64>,
}

/// The `LoglessPairHMM`. Holds only scratch buffers; every result is a pure function of the
/// arguments of the call.
#[derive(Default)]
pub struct PairHmm {
    rows: Vec<Row>,
    scalar: ScalarBufs,
    lanes: lanes::LaneBufs,
}

fn err(msg: String) -> HcError {
    HcError::PairHmm(msg)
}

/// GATK's validation of one read's arrays (the lengths, then `qualToTransProbs`'s signed-byte
/// checks per position), then the transitions and priors of every read position into `rows`.
fn prepare_read(
    read: &[u8],
    quals: &[u8],
    ins_gop: &[u8],
    del_gop: &[u8],
    gcp: &[u8],
    rows: &mut Vec<Row>,
) -> Result<(), HcError> {
    let n = read.len();
    for (what, len) in [
        ("read quals", quals.len()),
        ("read insertion quals", ins_gop.len()),
        ("read deletion quals", del_gop.len()),
        ("overall GCP", gcp.len()),
    ] {
        if len != n {
            let msg = match what {
                "read quals" => "Read bases and read quals aren't the same size",
                "overall GCP" => "Read bases and overall GCP aren't the same size",
                "read insertion quals" => {
                    "Read bases and read insertion quals aren't the same size"
                }
                _ => "Read bases and read deletion quals aren't the same size",
            };
            return Err(err(format!("{msg}: {n} vs {len}")));
        }
    }
    let t = tables();

    // PairHMMModel.qualToTransProbs (signed-byte checks, in GATK's order per read position)
    rows.clear();
    for i in 0..n {
        let (ins, del, g) = (ins_gop[i], del_gop[i], gcp[i]);
        if (ins as i8) < 0 {
            return Err(err(format!(
                "insert quality cannot less than 0: {}",
                ins as i8
            )));
        }
        if (del as i8) < 0 {
            return Err(err(format!(
                "deletion quality cannot be less than 0: {}",
                del as i8
            )));
        }
        if (g as i8) < 0 {
            return Err(err(format!("gcp cannot be less than 0: {}", g as i8)));
        }
        let mut tr = [0.0; 6];
        tr[MATCH_TO_MATCH] = match_to_match_prob(ins as u32, del as u32);
        tr[MATCH_TO_INSERTION] = t.err[ins as usize];
        tr[MATCH_TO_DELETION] = t.err[del as usize];
        tr[INDEL_TO_MATCH] = t.prob[g as usize];
        tr[INSERTION_TO_INSERTION] = t.err[g as usize];
        tr[DELETION_TO_DELETION] = tr[INSERTION_TO_INSERTION];
        rows.push(Row {
            tr,
            base: read[i],
            ..Row::default()
        });
    }
    // initializePriors, after all the transitions (a quality of 255 panics only once the
    // signed-byte checks have passed, as in GATK, where the priors come second)
    for (row, &q) in rows.iter_mut().zip(quals) {
        row.match_prior = t.prob[q as usize];
        row.mismatch_prior = t.err[q as usize] / TRISTATE_CORRECTION;
    }
    Ok(())
}

/// `LoglessPairHMM.subComputeReadLikelihoodGivenHaplotypeLog10`'s matrix pass and
/// `finalSumProbabilities` for one haplotype, on prepared rows.
fn scalar_sum(rows: &[Row], hap: &[u8], b: &mut ScalarBufs) -> f64 {
    let h = hap.len();
    let w = h + 1;
    for v in [
        &mut b.m_prev,
        &mut b.i_prev,
        &mut b.d_prev,
        &mut b.m_cur,
        &mut b.i_cur,
        &mut b.d_cur,
    ] {
        v.clear();
        v.resize(w, 0.0);
    }
    // Row 0: deletionMatrix[0][j] = INITIAL_CONDITION / haplotypeBases.length for all j;
    // matchMatrix[0] and insertionMatrix[0] stay zero.
    let initial_value = INITIAL_CONDITION / h as f64;
    b.d_prev.fill(initial_value);

    for row in rows {
        let tr = row.tr;
        let x = row.base;
        // column 0 of every matrix is never written: zero
        b.m_cur[0] = 0.0;
        b.i_cur[0] = 0.0;
        b.d_cur[0] = 0.0;
        for j in 1..w {
            let y = hap[j - 1];
            // initializePriors: x == y || x == 'N' || y == 'N' ? qualToProb : qualToErrorProb / 3.0
            let prior = if x == y || x == b'N' || y == b'N' {
                row.match_prior
            } else {
                row.mismatch_prior
            };
            let m = prior
                * (b.m_prev[j - 1] * tr[MATCH_TO_MATCH]
                    + b.i_prev[j - 1] * tr[INDEL_TO_MATCH]
                    + b.d_prev[j - 1] * tr[INDEL_TO_MATCH]);
            b.m_cur[j] = m;
            b.i_cur[j] =
                b.m_prev[j] * tr[MATCH_TO_INSERTION] + b.i_prev[j] * tr[INSERTION_TO_INSERTION];
            b.d_cur[j] =
                b.m_cur[j - 1] * tr[MATCH_TO_DELETION] + b.d_cur[j - 1] * tr[DELETION_TO_DELETION];
        }
        std::mem::swap(&mut b.m_prev, &mut b.m_cur);
        std::mem::swap(&mut b.i_prev, &mut b.i_cur);
        std::mem::swap(&mut b.d_prev, &mut b.d_cur);
    }

    // after the last swap the final row is in *_prev
    let mut final_sum = 0.0;
    for j in 1..w {
        final_sum += b.m_prev[j] + b.i_prev[j];
    }
    final_sum
}

/// `Math.log10(finalSum) - INITIAL_CONDITION_LOG10` and GATK's check of the result (`<= 0`;
/// `-Infinity` is valid).
fn finish(sum: f64, hap: &[u8], read: &[u8]) -> Result<f64, HcError> {
    let result = jmath::log10(sum) - INITIAL_CONDITION_LOG10;
    // Utils.validate(result <= 0.0 ...), then isValidLog10Probability (result <= 0.0)
    if result.is_nan() || result > 0.0 {
        return Err(err(format!(
            "PairHMM Log Probability cannot be greater than 0: haplotype: {}, read: {}, \
             result: {}, PairHMM: LoglessPairHMM",
            String::from_utf8_lossy(hap),
            String::from_utf8_lossy(read),
            jformat::format_fixed(result, 6)
        )));
    }
    Ok(result)
}

impl PairHmm {
    pub fn new() -> Self {
        Self::default()
    }

    /// `PairHMM.computeReadLikelihoodGivenHaplotypeLog10` with `recacheReadValues = true`:
    /// `LoglessPairHMM.subComputeReadLikelihoodGivenHaplotypeLog10` plus GATK's validation (the
    /// array lengths, the result `<= 0`; `-Infinity` is valid).
    pub fn compute_read_likelihood_given_haplotype_log10(
        &mut self,
        hap: &[u8],
        read: &[u8],
        quals: &[u8],
        ins_gop: &[u8],
        del_gop: &[u8],
        gcp: &[u8],
    ) -> Result<f64, HcError> {
        let sum = self.final_sum_probabilities(hap, read, quals, ins_gop, del_gop, gcp)?;
        finish(sum, hap, read)
    }

    /// The probability sum before `Math.log10` (`finalSumProbabilities`), after the same input
    /// validation.
    pub fn final_sum_probabilities(
        &mut self,
        hap: &[u8],
        read: &[u8],
        quals: &[u8],
        ins_gop: &[u8],
        del_gop: &[u8],
        gcp: &[u8],
    ) -> Result<f64, HcError> {
        prepare_read(read, quals, ins_gop, del_gop, gcp, &mut self.rows)?;
        Ok(scalar_sum(&self.rows, hap, &mut self.scalar))
    }
}

/// A PairHMM kernel: the scalar loop, or the lanes kernel at one instruction-set level. Every
/// level gives the same bits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Level {
    Scalar,
    /// x86-64 baseline (SSE2).
    Sse2,
    Avx2,
    Avx512,
    /// aarch64 baseline (NEON).
    Neon,
}

/// The levels this CPU can run, worst first (detected once); the last is the one
/// [`compute_likelihoods`] uses.
#[doc(hidden)]
pub fn available_levels() -> &'static [Level] {
    static V: OnceLock<Vec<Level>> = OnceLock::new();
    V.get_or_init(|| {
        #[allow(unused_mut)]
        let mut v = vec![Level::Scalar];
        #[cfg(target_arch = "x86_64")]
        {
            v.push(Level::Sse2);
            if std::arch::is_x86_feature_detected!("avx2") {
                v.push(Level::Avx2);
            }
            // with AVX2 as well: a virtual machine may hide AVX2 while exposing AVX-512F
            if std::arch::is_x86_feature_detected!("avx512f")
                && std::arch::is_x86_feature_detected!("avx2")
            {
                v.push(Level::Avx512);
            }
        }
        #[cfg(target_arch = "aarch64")]
        v.push(Level::Neon);
        v
    })
}

/// The level [`compute_likelihoods`] uses: the best one this CPU has.
#[doc(hidden)]
pub fn default_level() -> Level {
    *available_levels()
        .last()
        .expect("Scalar is always available")
}

/// `PairHMM.computeLog10Likelihoods`: the log10 likelihood of every read given every haplotype,
/// into `out[r * haplotypes.len() + h]`. Reads are validated and results checked in (read,
/// haplotype) order, so the error returned is the first one GATK's loop would throw; what `out`
/// holds after an error is unspecified. With no haplotypes nothing is validated.
///
/// # Panics
///
/// If `out.len() != reads.len() * haplotypes.len()`, or for a base quality of 255.
pub fn compute_likelihoods(
    scratch: &mut PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead],
    out: &mut [f64],
) -> Result<(), HcError> {
    compute_likelihoods_at(default_level(), scratch, haplotypes, reads, out)
}

/// [`compute_likelihoods`] with a forced kernel level (tests and timing).
///
/// # Panics
///
/// As [`compute_likelihoods`], and if `level` is not in [`available_levels`].
#[doc(hidden)]
pub fn compute_likelihoods_at(
    level: Level,
    scratch: &mut PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead],
    out: &mut [f64],
) -> Result<(), HcError> {
    assert!(
        available_levels().contains(&level),
        "PairHMM level {level:?} is not available on this CPU"
    );
    let nh = haplotypes.len();
    assert_eq!(
        out.len(),
        reads.len() * nh,
        "out must hold reads x haplotypes values"
    );
    if nh == 0 {
        return Ok(());
    }
    match level {
        Level::Scalar => {
            for (read, row_out) in reads.iter().zip(out.chunks_exact_mut(nh)) {
                prepare_read(
                    &read.bases,
                    &read.quals,
                    &read.ins_gop,
                    &read.del_gop,
                    &read.gcp,
                    &mut scratch.rows,
                )?;
                for (hap, o) in haplotypes.iter().zip(row_out.iter_mut()) {
                    *o = finish(
                        scalar_sum(&scratch.rows, hap, &mut scratch.scalar),
                        hap,
                        &read.bases,
                    )?;
                }
            }
            Ok(())
        }
        // SAFETY (all lanes levels): `level` is in `available_levels()` (asserted above), which
        // lists a level only when this CPU has its instruction set.
        _ => unsafe { lanes::compute(level, scratch, haplotypes, reads, out) },
    }
}

mod lanes;
