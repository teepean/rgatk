// Ported from GATK 4.6.2.0 LoglessPairHMM.java, PairHMM.java, PairHMMModel.java, QualityUtils.java and MathUtils.java (test inputs only; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::pairhmm` against GATK 4.6.2.0's `LoglessPairHMM` (double precision, the
//! implementation `FASTEST_AVAILABLE` resolves to on macOS arm64): the quality and
//! match-to-match tables, 400 explicit random cases (`tests/data/pairhmm_probe.tsv`, a subset
//! of the plan-0 probe) with Java's pre-log sums and results, the four hand vectors, and a
//! digest over 50,000 generated cases (`tests/data/pairhmm_digests.tsv`, written by
//! `scripts/oracle/hc-pairhmm-fixtures.jsh`, whose generator `gen_case` twins draw for draw).

mod common;

use common::{fixture, Fnv64, XorShift64, SEED};
use rgatk_hc::pairhmm::{
    match_to_match_prob, qual_to_error_prob, qual_to_prob, PairHmm, INITIAL_CONDITION,
    INITIAL_CONDITION_LOG10,
};
use rgatk_hc::HcError;
use rgatk_java::jmath;

fn hexf(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap())
}

fn hex_bytes(s: &str) -> Vec<u8> {
    (0..s.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&s[i..i + 2], 16).unwrap())
        .collect()
}

fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

fn probe() -> Vec<Vec<String>> {
    fixture("pairhmm_probe.tsv")
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

#[test]
fn constants_match_java() {
    assert_eq!(INITIAL_CONDITION.to_bits(), 0x7fb0_0000_0000_0000);
    assert_eq!(
        INITIAL_CONDITION.to_bits(),
        jmath::pow(2.0, 1020.0).to_bits()
    );
    assert_eq!(INITIAL_CONDITION_LOG10.to_bits(), 0x4073_30cf_3d4e_da85);
    assert_eq!(
        INITIAL_CONDITION_LOG10.to_bits(),
        jmath::log10(INITIAL_CONDITION).to_bits()
    );
}

#[test]
fn quality_tables_match_java_bit_for_bit() {
    let mut n = 0;
    for f in probe() {
        if f[0] == "err" {
            let q: u8 = f[1].parse().unwrap();
            assert!(same(qual_to_error_prob(q), hexf(&f[2])), "err {q}");
            assert!(same(qual_to_prob(q), hexf(&f[3])), "prob {q}");
            n += 1;
        }
    }
    assert_eq!(n, 255);
}

#[test]
fn match_to_match_table_matches_java_bit_for_bit() {
    let mut n = 0;
    for f in probe() {
        if f[0] == "mm" {
            let (i, d): (u32, u32) = (f[1].parse().unwrap(), f[2].parse().unwrap());
            let want = hexf(&f[3]);
            assert!(same(match_to_match_prob(i, d), want), "mm {i} {d}");
            assert!(same(match_to_match_prob(d, i), want), "mm {d} {i}");
            n += 1;
        }
    }
    assert_eq!(n, 101 * 102 / 2);
}

#[test]
fn match_to_match_table_values_from_the_research_notes() {
    for ((i, d), bits) in [
        ((45, 45), 0x3fefff7b5d4d5b21u64),
        ((40, 40), 0x3feffe5c91d14e3c),
        ((40, 45), 0x3feffeebf78f54ae),
        ((30, 30), 0x3fefef9db22d0e56),
        ((10, 10), 0x3fe999999999999a),
        ((6, 6), 0x3fdfd90cf0451f6b),
    ] {
        assert_eq!(match_to_match_prob(i, d).to_bits(), bits, "mm {i} {d}");
    }
}

#[test]
fn explicit_cases_match_java_bit_for_bit() {
    let mut hmm = PairHmm::new();
    let mut n = 0;
    for f in probe() {
        if f[0] != "case" {
            continue;
        }
        let (hap, read) = (f[1].as_bytes(), f[2].as_bytes());
        let (q, ins, del) = (hex_bytes(&f[3]), hex_bytes(&f[4]), hex_bytes(&f[5]));
        let gcp = vec![10u8; read.len()];
        let (want_sum, want_res) = (hexf(&f[6]), hexf(&f[7]));
        let sum = hmm
            .final_sum_probabilities(hap, read, &q, &ins, &del, &gcp)
            .unwrap();
        assert!(same(sum, want_sum), "case {n}: pre-log sum");
        let res = hmm
            .compute_read_likelihood_given_haplotype_log10(hap, read, &q, &ins, &del, &gcp)
            .unwrap();
        assert!(same(res, want_res), "case {n}: result");
        n += 1;
    }
    assert_eq!(n, 400);
}

/// The four hand vectors of `normal-mode-pairhmm.md` §7: BQ 30 with `q[0] = 6` and
/// `q[last] = 20`, `ins[2] = 25`, `del[3] = 16`, other GOPs 45, GCP 10.
fn hand(hap: &str, read: &str) -> f64 {
    let n = read.len();
    let mut q = vec![30u8; n];
    q[0] = 6;
    q[n - 1] = 20;
    let mut ins = vec![45u8; n];
    ins[2] = 25;
    let mut del = vec![45u8; n];
    del[3] = 16;
    let gcp = vec![10u8; n];
    PairHmm::new()
        .compute_read_likelihood_given_haplotype_log10(
            hap.as_bytes(),
            read.as_bytes(),
            &q,
            &ins,
            &del,
            &gcp,
        )
        .unwrap()
}

#[test]
fn hand_vector_perfect_match() {
    let r = hand("ACGTACGTACGTACGTACGT", "ACGTACGTAC");
    assert_eq!(r.to_bits(), 0xbff0_4084_d5c3_6000);
}

#[test]
fn hand_vector_one_mismatch() {
    let r = hand("ACGTACGTACGTACGTACGT", "ACGTTCGTAC");
    assert_eq!(r.to_bits(), 0xc011_f2e6_02e3_e9c0);
}

#[test]
fn hand_vector_deletion_in_read() {
    let r = hand("AAAAAAAAAACCCCCCCCCC", "AAAAAAAACCCCC");
    assert_eq!(r.to_bits(), 0xbff7_b4a4_7b44_1600);
}

#[test]
fn hand_vector_read_with_n() {
    let r = hand("ACGTACGTACGTACGTACGTACGTACGTACGT", "GTACGTACNTACG");
    assert_eq!(r.to_bits(), 0xbfef_fb25_99bc_a800);
}

#[test]
fn result_is_a_pure_function_of_the_inputs() {
    // A reused HMM (previous haplotype lengths, stale matrices) gives the same bits as a fresh one.
    let mut reused = PairHmm::new();
    let mut g = XorShift64::new(SEED ^ 0x55);
    for _ in 0..40 {
        let c = gen_case(&mut g);
        let a = run(&mut reused, &c).unwrap();
        let b = run(&mut PairHmm::new(), &c).unwrap();
        assert!(same(a, b));
    }
}

#[test]
fn validation_errors() {
    let mut hmm = PairHmm::new();
    let (h, r) = (b"ACGTACGT".as_slice(), b"ACGT".as_slice());
    let ok = [30u8; 4];
    let g = [45u8; 4];
    let c = [10u8; 4];
    assert!(hmm
        .compute_read_likelihood_given_haplotype_log10(h, r, &ok, &g, &g, &c)
        .is_ok());
    for bad in [
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok[..3], &g, &g, &c),
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok, &g[..3], &g, &c),
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok, &g, &g[..3], &c),
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok, &g, &g, &c[..3]),
        // a signed-negative GOP/GCP quality (PairHMMModel.qualToTransProbs throws)
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok, &[200, 45, 45, 45], &g, &c),
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok, &g, &[45, 45, 128, 45], &c),
        hmm.compute_read_likelihood_given_haplotype_log10(h, r, &ok, &g, &g, &[10, 255, 10, 10]),
    ] {
        assert!(matches!(bad, Err(HcError::PairHmm(_))), "{bad:?}");
    }
}

#[test]
fn underflow_gives_negative_infinity() {
    // A long all-A read of Q60 against an all-C haplotype underflows below -630 (the GCP is
    // high so that insertion-only paths are not cheap).
    let r = vec![b'A'; 300];
    let h = vec![b'C'; 300];
    let q = vec![60u8; 300];
    let g = vec![45u8; 300];
    let c = vec![40u8; 300];
    let res = PairHmm::new()
        .compute_read_likelihood_given_haplotype_log10(&h, &r, &q, &g, &g, &c)
        .unwrap();
    assert_eq!(res, f64::NEG_INFINITY);
}

// ---------------------------------------------------------------------------------------------
// Generator (Java twin in scripts/oracle/hc-pairhmm-fixtures.jsh). rnd(g, n) = ((draw >>> 1) % n).
// ---------------------------------------------------------------------------------------------

fn rnd(g: &mut XorShift64, n: u64) -> u64 {
    (g.next_u64() >> 1) % n
}

struct Case {
    hap: Vec<u8>,
    read: Vec<u8>,
    q: Vec<u8>,
    ins: Vec<u8>,
    del: Vec<u8>,
    gcp: Vec<u8>,
}

fn run(hmm: &mut PairHmm, c: &Case) -> Result<f64, HcError> {
    hmm.compute_read_likelihood_given_haplotype_log10(&c.hap, &c.read, &c.q, &c.ins, &c.del, &c.gcp)
}

fn gen_case(g: &mut XorShift64) -> Case {
    let hl = 20 + rnd(g, 601) as usize;
    let rl = 10 + rnd(g, 381) as usize;
    let mut hap: Vec<u8> = (0..hl).map(|_| b"ACGT"[rnd(g, 4) as usize]).collect();
    for b in hap.iter_mut() {
        if rnd(g, 300) == 0 {
            *b = b'N';
        }
    }
    let kind = rnd(g, 10);
    let mut read: Vec<u8> = Vec::new();
    if kind == 0 {
        // unrelated read
        for _ in 0..rl {
            read.push(b"ACGT"[rnd(g, 4) as usize]);
        }
    } else {
        // a mutated substring of the haplotype
        let len = rl.min(hl);
        let s = rnd(g, (hl - len + 1) as u64) as usize;
        for &b in &hap[s..s + len] {
            let m = rnd(g, 200);
            if m < 4 {
                read.push(b"ACGT"[rnd(g, 4) as usize]); // mismatch (or silent)
            } else if m == 4 {
                read.push(b'N');
            } else if m == 5 {
                // base deleted from the read
            } else if m == 6 {
                read.push(b);
                read.push(b"ACGT"[rnd(g, 4) as usize]); // insertion after the base
            } else {
                read.push(b);
            }
        }
        if read.is_empty() {
            read.push(b'A');
        }
    }
    let n = read.len();
    let mode = rnd(g, 3);
    let const_q = 6 + rnd(g, 55) as u8;
    let q: Vec<u8> = (0..n)
        .map(|_| match mode {
            0 => 6 + rnd(g, 55) as u8,
            1 => const_q,
            _ => 60,
        })
        .collect();
    let ins: Vec<u8> = (0..n).map(|_| 6 + rnd(g, 40) as u8).collect();
    let del: Vec<u8> = (0..n).map(|_| 6 + rnd(g, 40) as u8).collect();
    // unrelated reads get a high GCP so that gap-only paths are expensive enough to underflow
    let gcp_val = if kind == 0 { 25 + rnd(g, 21) as u8 } else { 10 };
    Case {
        hap,
        read,
        q,
        ins,
        del,
        gcp: vec![gcp_val; n],
    }
}

const N_CASES: usize = 50_000;

fn digests() -> std::collections::BTreeMap<String, (usize, String)> {
    fixture("pairhmm_digests.tsv")
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), (f[1].parse().unwrap(), f[2].to_string()))
        })
        .collect()
}

#[test]
fn pairhmm_digest_matches_gatk() {
    let d = digests();
    let (n, want) = d["pairhmm"].clone();
    let (n_inf, _) = d["pairhmm_neginf"].clone();
    assert_eq!(n, N_CASES);
    let mut g = XorShift64::new(SEED);
    let mut hmm = PairHmm::new();
    let mut fnv = Fnv64::new();
    let mut neg_inf = 0;
    for _ in 0..n {
        let c = gen_case(&mut g);
        let r = run(&mut hmm, &c).unwrap();
        if r == f64::NEG_INFINITY {
            neg_inf += 1;
        }
        fnv.f64(r);
    }
    assert!(neg_inf > 0, "the generator must reach -Infinity");
    assert_eq!(neg_inf, n_inf);
    assert_eq!(format!("{:016x}", fnv.finish()), want);
}
