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
    available_levels, compute_likelihoods, compute_likelihoods_at, match_to_match_prob,
    qual_to_error_prob, qual_to_prob, HmmRead, PairHmm, INITIAL_CONDITION, INITIAL_CONDITION_LOG10,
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

// ---------------------------------------------------------------------------------------------
// The batch entry point `compute_likelihoods`.
// ---------------------------------------------------------------------------------------------

fn gen_seq(g: &mut XorShift64) -> Vec<u8> {
    let len = 1 + rnd(g, 300) as usize;
    (0..len)
        .map(|_| {
            if rnd(g, 40) == 0 {
                b'N'
            } else {
                b"ACGT"[rnd(g, 4) as usize]
            }
        })
        .collect()
}

fn gen_hmm_read(g: &mut XorShift64) -> HmmRead {
    let bases = gen_seq(g);
    let n = bases.len();
    HmmRead {
        quals: (0..n).map(|_| rnd(g, 94) as u8).collect(),
        // modify_read_qualities: GOPs up to 93 after the PCR model and caps, gcp constant 10
        ins_gop: (0..n).map(|_| 2 + rnd(g, 92) as u8).collect(),
        del_gop: (0..n).map(|_| 2 + rnd(g, 92) as u8).collect(),
        gcp: vec![10; n],
        bases,
    }
}

struct Region {
    haps: Vec<Vec<u8>>,
    reads: Vec<HmmRead>,
}

impl Region {
    fn hap_refs(&self) -> Vec<&[u8]> {
        self.haps.iter().map(|h| h.as_slice()).collect()
    }
}

fn gen_region(g: &mut XorShift64) -> Region {
    let nh = 1 + rnd(g, 4) as usize;
    let nr = 1 + rnd(g, 8) as usize;
    Region {
        haps: (0..nh).map(|_| gen_seq(g)).collect(),
        reads: (0..nr).map(|_| gen_hmm_read(g)).collect(),
    }
}

fn batch(hmm: &mut PairHmm, haps: &[&[u8]], reads: &[HmmRead]) -> Result<Vec<f64>, HcError> {
    let mut out = vec![f64::NAN; reads.len() * haps.len()];
    compute_likelihoods(hmm, haps, reads, &mut out)?;
    Ok(out)
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

#[test]
fn batch_equals_single_pairs() {
    let mut g = XorShift64::new(SEED);
    let mut single = PairHmm::new();
    for _ in 0..20 {
        let reg = gen_region(&mut g);
        let haps = reg.hap_refs();
        let out = batch(&mut PairHmm::new(), &haps, &reg.reads).unwrap();
        for (r, rd) in reg.reads.iter().enumerate() {
            for (h, hap) in haps.iter().enumerate() {
                let want = single
                    .compute_read_likelihood_given_haplotype_log10(
                        hap,
                        &rd.bases,
                        &rd.quals,
                        &rd.ins_gop,
                        &rd.del_gop,
                        &rd.gcp,
                    )
                    .unwrap();
                assert!(same(out[r * haps.len() + h], want), "read {r} hap {h}");
            }
        }
    }
}

/// The region computed as consecutive chunks of whole reads ending at `cuts` (and the end),
/// each chunk through `scratch()`.
fn chunked(scratch: &mut dyn FnMut() -> PairHmm, reg: &Region, cuts: &[usize]) -> Vec<u64> {
    let haps = reg.hap_refs();
    let mut all = Vec::new();
    let mut start = 0;
    for &end in cuts.iter().chain(std::iter::once(&reg.reads.len())) {
        let mut hmm = scratch();
        all.extend(bits(
            &batch(&mut hmm, &haps, &reg.reads[start..end]).unwrap(),
        ));
        start = end;
    }
    all
}

#[test]
fn batch_is_independent_of_chunking_and_scratch() {
    let mut g = XorShift64::new(SEED ^ 0x55);
    // one scratch, dirtied by an unrelated call on longer sequences, then reused throughout
    let long = HmmRead {
        bases: vec![b'C'; 500],
        quals: vec![30; 500],
        ins_gop: vec![45; 500],
        del_gop: vec![45; 500],
        gcp: vec![10; 500],
    };
    let long_hap = vec![b'C'; 700];
    let mut reused = PairHmm::new();
    batch(
        &mut reused,
        &[long_hap.as_slice()],
        std::slice::from_ref(&long),
    )
    .unwrap();

    for _ in 0..50 {
        let reg = gen_region(&mut g);
        let n = reg.reads.len();
        let haps = reg.hap_refs();
        let whole = bits(&batch(&mut PairHmm::new(), &haps, &reg.reads).unwrap());
        let mut plans: Vec<Vec<usize>> = (1..n).map(|s| vec![s]).collect();
        for _ in 0..3 {
            plans.push((1..n).filter(|_| rnd(&mut g, 2) == 0).collect());
        }
        for cuts in &plans {
            assert_eq!(
                chunked(&mut PairHmm::new, &reg, cuts),
                whole,
                "fresh {cuts:?}"
            );
            // chunks of the reused scratch: borrow it for each chunk in turn
            let mut start = 0;
            let mut got = Vec::new();
            for &end in cuts.iter().chain(std::iter::once(&n)) {
                got.extend(bits(
                    &batch(&mut reused, &haps, &reg.reads[start..end]).unwrap(),
                ));
                start = end;
            }
            assert_eq!(got, whole, "reused {cuts:?}");
        }
        assert_eq!(
            bits(&batch(&mut reused, &haps, &reg.reads).unwrap()),
            whole,
            "reused whole"
        );
    }
}

fn failing_read() -> HmmRead {
    HmmRead {
        bases: b"AAAAAAAAAA".to_vec(),
        quals: vec![40; 10],
        ins_gop: vec![0; 10],
        del_gop: vec![0; 10],
        gcp: vec![40; 10],
    }
}

#[test]
fn batch_returns_the_first_error_in_read_haplotype_order() {
    let mut g = XorShift64::new(SEED ^ 0xAA);
    let mut reads: Vec<HmmRead> = (0..8).map(|_| gen_hmm_read(&mut g)).collect();
    reads[3] = failing_read();
    reads[5] = failing_read();
    // a different message (the read's bases appear in it), so the two errors differ
    reads[5].bases = b"AAAAAAAAAC".to_vec();
    let hap_a = b"AAAAAAAAAA".to_vec();
    let haps: Vec<&[u8]> = vec![&hap_a];

    // the pairwise loop's first error
    let mut single = PairHmm::new();
    let mut want = None;
    'outer: for rd in &reads {
        for h in &haps {
            if let Err(e) = single.compute_read_likelihood_given_haplotype_log10(
                h,
                &rd.bases,
                &rd.quals,
                &rd.ins_gop,
                &rd.del_gop,
                &rd.gcp,
            ) {
                want = Some(format!("{e:?}"));
                break 'outer;
            }
        }
    }
    let want = want.expect("the failing input must fail");
    assert!(want.contains("read: AAAAAAAAAA"), "{want}");

    let mut out = vec![0.0; reads.len() * haps.len()];
    let e = compute_likelihoods(&mut PairHmm::new(), &haps, &reads, &mut out).unwrap_err();
    assert!(matches!(e, HcError::PairHmm(_)));
    assert_eq!(format!("{e:?}"), want);

    // a chunk boundary between reads 3 and 5: the chunk holding read 3 gives the same error
    let mut out = vec![0.0; 4 * haps.len()];
    let e = compute_likelihoods(&mut PairHmm::new(), &haps, &reads[..4], &mut out).unwrap_err();
    assert_eq!(format!("{e:?}"), want);
    // the chunk holding read 5 alone gives its own
    let mut out = vec![0.0; 4 * haps.len()];
    let e5 = compute_likelihoods(&mut PairHmm::new(), &haps, &reads[4..], &mut out).unwrap_err();
    assert_ne!(format!("{e5:?}"), want);
}

#[test]
#[should_panic]
fn batch_panics_on_a_wrong_out_length() {
    let mut g = XorShift64::new(SEED);
    let reg = gen_region(&mut g);
    let haps = reg.hap_refs();
    let mut out = vec![0.0; reg.reads.len() * haps.len() + 1];
    let _ = compute_likelihoods(&mut PairHmm::new(), &haps, &reg.reads, &mut out);
}

/// One pair through `compute_likelihoods_at` (one read, one haplotype per call).
fn run_at(level: rgatk_hc::pairhmm::Level, hmm: &mut PairHmm, c: &Case) -> Result<f64, HcError> {
    let read = HmmRead {
        bases: c.read.clone(),
        quals: c.q.clone(),
        ins_gop: c.ins.clone(),
        del_gop: c.del.clone(),
        gcp: c.gcp.clone(),
    };
    let mut out = [0.0];
    compute_likelihoods_at(level, hmm, &[&c.hap], std::slice::from_ref(&read), &mut out)?;
    Ok(out[0])
}

#[test]
fn probe_and_digest_at_every_level() {
    let d = digests();
    let (n, want) = d["pairhmm"].clone();
    let (n_inf, _) = d["pairhmm_neginf"].clone();
    for &level in available_levels() {
        let mut hmm = PairHmm::new();
        let mut cases = 0;
        for f in probe() {
            if f[0] != "case" {
                continue;
            }
            let c = Case {
                hap: f[1].as_bytes().to_vec(),
                read: f[2].as_bytes().to_vec(),
                q: hex_bytes(&f[3]),
                ins: hex_bytes(&f[4]),
                del: hex_bytes(&f[5]),
                gcp: vec![10u8; f[2].len()],
            };
            let res = run_at(level, &mut hmm, &c).unwrap();
            assert!(same(res, hexf(&f[7])), "{level:?} probe case {cases}");
            cases += 1;
        }
        assert_eq!(cases, 400);

        let mut g = XorShift64::new(SEED);
        let mut fnv = Fnv64::new();
        let mut neg_inf = 0;
        for _ in 0..n {
            let r = run_at(level, &mut hmm, &gen_case(&mut g)).unwrap();
            neg_inf += usize::from(r == f64::NEG_INFINITY);
            fnv.f64(r);
        }
        assert_eq!(neg_inf, n_inf, "{level:?}");
        assert_eq!(format!("{:016x}", fnv.finish()), want, "{level:?} digest");
    }
    common::report_levels("PairHMM probe and GATK digest");
}
