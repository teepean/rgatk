// Ported from GATK 4.6.2.0 SmithWatermanJavaAligner.java and SmithWatermanAlignmentConstants.java (test inputs only; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `sw::align_at` at every matrix kernel this CPU has against the scalar row-major loop
//! (`Level::Scalar`, itself checked against GATK in `tests/sw.rs`): the same CIGAR and offset, or
//! the same error, for every parameter set and overhang.

mod common;

use common::{XorShift64, SEED};
use rgatk_hc::cigar::cigar_string;
use rgatk_hc::pairhmm::{available_levels, Level};
use rgatk_hc::sw::{
    align_at, SwOverhang, SwParameters, ALIGNMENT_TO_BEST_HAPLOTYPE, NEW_SW_PARAMETERS,
    ORIGINAL_DEFAULT, STANDARD_NGS,
};

const PARAMS: [SwParameters; 4] = [
    ORIGINAL_DEFAULT,
    STANDARD_NGS,
    NEW_SW_PARAMETERS,
    ALIGNMENT_TO_BEST_HAPLOTYPE,
];
const OVERHANGS: [SwOverhang; 4] = [
    SwOverhang::SoftClip,
    SwOverhang::Indel,
    SwOverhang::LeadingIndel,
    SwOverhang::Ignore,
];

/// Every level against the scalar loop for one pair, under the given parameters and overhangs.
fn check(r: &[u8], a: &[u8], params: &[SwParameters], overhangs: &[SwOverhang], ctx: &str) {
    for p in params {
        for &oh in overhangs {
            let want = align_at(Level::Scalar, r, a, p, oh).map_err(|e| e.to_string());
            for &level in available_levels() {
                let got = align_at(level, r, a, p, oh).map_err(|e| e.to_string());
                assert_eq!(
                    got,
                    want,
                    "{ctx} {level:?} {p:?} {oh:?} ref {} alt {}",
                    String::from_utf8_lossy(r),
                    String::from_utf8_lossy(a)
                );
            }
        }
    }
}

fn rnd(g: &mut XorShift64, n: u64) -> u64 {
    (g.next_u64() >> 1) % n
}

fn bases(g: &mut XorShift64, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rnd(g, 4) as usize]).collect()
}

fn periodic(unit: &[u8], len: usize) -> Vec<u8> {
    (0..len).map(|i| unit[i % unit.len()]).collect()
}

/// Pairs of 1–1,200 bases: near-identical with SNPs, with indels of 1–300 bases, unrelated,
/// periodic (many tied paths and end cells), and substrings (the exact-match shortcut).
fn gen_pair(g: &mut XorShift64) -> (Vec<u8>, Vec<u8>) {
    let max = if rnd(g, 4) == 0 { 1200 } else { 400 };
    let rl = 1 + rnd(g, max) as usize;
    let mut r = match rnd(g, 4) {
        0 => {
            let unit_len = 1 + rnd(g, 4) as usize;
            let unit = bases(g, unit_len);
            periodic(&unit, rl)
        }
        _ => bases(g, rl),
    };
    let mut a = match rnd(g, 6) {
        0 => {
            let al = 1 + rnd(g, 400) as usize;
            bases(g, al)
        }
        1 => {
            // a substring, sometimes mutated
            let s = rnd(g, rl as u64) as usize;
            let e = s + 1 + rnd(g, (rl - s) as u64) as usize;
            let mut a = r[s..e].to_vec();
            if rnd(g, 2) == 0 {
                let k = rnd(g, a.len() as u64) as usize;
                a[k] = b"ACGT"[rnd(g, 4) as usize];
            }
            a
        }
        2 | 3 => {
            // indels of 1-300 bases
            let mut a = r.clone();
            for _ in 0..1 + rnd(g, 3) {
                let at = rnd(g, a.len() as u64 + 1) as usize;
                let max = if rnd(g, 3) == 0 { 300 } else { 12 };
                let len = 1 + rnd(g, max) as usize;
                if rnd(g, 2) == 0 || a.len() <= len + 1 {
                    let ins = bases(g, len);
                    a.splice(at..at, ins);
                } else {
                    let at = at.min(a.len() - len);
                    a.drain(at..at + len);
                }
            }
            a
        }
        _ => {
            // SNPs
            let mut a = r.clone();
            for b in a.iter_mut() {
                if rnd(g, 20) == 0 {
                    *b = b"ACGT"[rnd(g, 4) as usize];
                }
            }
            a
        }
    };
    if rnd(g, 8) == 0 {
        std::mem::swap(&mut r, &mut a);
    }
    (r, a)
}

fn run_pairs(n: usize) {
    let mut g = XorShift64::new(SEED);
    for k in 0..n {
        let (r, a) = gen_pair(&mut g);
        check(&r, &a, &PARAMS, &OVERHANGS, &format!("pair {k}"));
    }
    common::report_levels(&format!("Smith-Waterman, {n} pairs"));
}

#[test]
fn every_level_matches_scalar() {
    run_pairs(300);
}

#[test]
#[ignore = "long: run with --release -- --ignored"]
fn every_level_matches_scalar_long() {
    run_pairs(100_000);
}

#[test]
fn extreme_shapes_match_scalar() {
    let mut g = XorShift64::new(SEED ^ 0x51);
    for (rl, al) in [
        (1, 1),
        (1, 500),
        (500, 1),
        (2, 3),
        (17, 400),
        (400, 17),
        (15, 16),
        (16, 15),
        (33, 33),
    ] {
        let r = bases(&mut g, rl);
        let a = bases(&mut g, al);
        check(&r, &a, &PARAMS, &OVERHANGS, &format!("{rl}x{al}"));
        // and a near copy, so the alignment is not trivial
        let mut a2 = r.clone();
        a2.truncate(al.max(1));
        check(&r, &a2, &PARAMS, &OVERHANGS, &format!("{rl}x{al} copy"));
    }
}

#[test]
fn end_cell_ties_match_scalar() {
    // equal maxima on the last row and the last column, at many positions
    let r = periodic(b"ACGT", 120);
    let overhangs = [
        SwOverhang::SoftClip,
        SwOverhang::LeadingIndel,
        SwOverhang::Ignore,
    ];
    for a in [
        periodic(b"ACGT", 20),
        [periodic(b"ACGT", 20), b"A".to_vec()].concat(),
        periodic(b"CGTA", 21),
        periodic(b"AC", 30),
    ] {
        check(&r, &a, &PARAMS, &overhangs, "periodic");
        check(&a, &r, &PARAMS, &overhangs, "periodic swapped");
    }
    let rev: Vec<u8> = r.iter().rev().copied().collect();
    check(&r, &rev, &PARAMS, &overhangs, "reversed");
}

#[test]
fn cutoff_and_wrapping_match_scalar() {
    // Penalties of 10^6 to 3·10^8: scores fall below MATRIX_MIN_CUTOFF (-1e8, the clamp fires)
    // and the Indel edge ramps wrap around i32 (Java int arithmetic).
    let mut g = XorShift64::new(SEED ^ 0xc0);
    for k in 0..2000 {
        let mut pen = || -(1_000_000 + rnd(&mut g, 300_000_000) as i32);
        let (mismatch, open, extend) = (pen(), pen(), pen());
        let p = SwParameters {
            match_value: 1 + rnd(&mut g, 50_000_000) as i32,
            mismatch_penalty: mismatch,
            gap_open_penalty: open,
            gap_extend_penalty: extend,
        };
        let rl = 1 + rnd(&mut g, 30) as usize;
        let al = 1 + rnd(&mut g, 30) as usize;
        let r = bases(&mut g, rl);
        let a = bases(&mut g, al);
        check(&r, &a, &[p], &OVERHANGS, &format!("huge case {k}"));
    }
}

/// The smallest inputs (found by mutating each tie rule) whose alignment depends on it.
#[test]
fn hand_built_ties_match_scalar() {
    for (r, a, p, oh, want) in [
        // step_right == step_down: right (insertion) wins
        (
            "CAT",
            "TC",
            ALIGNMENT_TO_BEST_HAPLOTYPE,
            SwOverhang::Indel,
            "2D1M1I",
        ),
        // a vertical gap where open == extended (`pv == ev`): the gap is extended
        ("ATTA", "T", ORIGINAL_DEFAULT, SwOverhang::Indel, "1D1M2D"),
        // the same for a horizontal gap (`ph == eh`)
        ("G", "TGGC", ORIGINAL_DEFAULT, SwOverhang::Indel, "1I1M2I"),
    ] {
        for &level in available_levels() {
            let x = align_at(level, r.as_bytes(), a.as_bytes(), &p, oh).unwrap();
            assert_eq!(
                (cigar_string(&x.cigar), x.offset),
                (want.to_string(), 0),
                "{r} {a} {level:?}"
            );
        }
    }
}

#[test]
#[should_panic(expected = "not available on this CPU")]
fn forcing_an_unavailable_level_panics() {
    #[cfg(target_arch = "aarch64")]
    let level = Level::Avx2;
    #[cfg(not(target_arch = "aarch64"))]
    let level = Level::Neon;
    let _ = align_at(
        level,
        b"ACGT",
        b"AGT",
        &ORIGINAL_DEFAULT,
        SwOverhang::SoftClip,
    );
}
