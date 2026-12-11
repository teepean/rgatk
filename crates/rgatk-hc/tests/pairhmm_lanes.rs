// Ported from GATK 4.6.2.0 LoglessPairHMM.java and PairHMM.java (test inputs only; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `pairhmm::compute_likelihoods` at every kernel level this CPU has, against the pairwise loop
//! (`compute_read_likelihood_given_haplotype_log10` per read and haplotype, reads outer), bit
//! for bit, including which error comes first. The pairwise loop is itself checked against
//! GATK in `tests/pairhmm.rs`.

mod common;

use common::{XorShift64, SEED};
use rgatk_hc::pairhmm::{
    available_levels, compute_likelihoods, compute_likelihoods_at, default_level, HmmRead, Level,
    PairHmm,
};

/// The pairwise loop, read-major: the reference every test compares against.
fn pairwise(haps: &[&[u8]], reads: &[HmmRead]) -> Result<Vec<f64>, String> {
    let mut hmm = PairHmm::new();
    let mut v = Vec::new();
    for r in reads {
        for h in haps {
            v.push(
                hmm.compute_read_likelihood_given_haplotype_log10(
                    h, &r.bases, &r.quals, &r.ins_gop, &r.del_gop, &r.gcp,
                )
                .map_err(|e| e.to_string())?,
            );
        }
    }
    Ok(v)
}

fn at(level: Level, haps: &[&[u8]], reads: &[HmmRead]) -> Result<Vec<f64>, String> {
    let mut out = vec![0.0; haps.len() * reads.len()];
    compute_likelihoods_at(level, &mut PairHmm::new(), haps, reads, &mut out)
        .map_err(|e| e.to_string())?;
    Ok(out)
}

/// Bits equal, or both errors with the same message.
fn assert_same(got: Result<Vec<f64>, String>, want: Result<Vec<f64>, String>, ctx: &str) {
    match (got, want) {
        (Ok(g), Ok(w)) => {
            assert_eq!(g.len(), w.len(), "{ctx}: length");
            for (i, (a, b)) in g.iter().zip(&w).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "{ctx}: value {i}: {a:e} vs {b:e}");
            }
        }
        (Err(g), Err(w)) => assert_eq!(g, w, "{ctx}: error"),
        (g, w) => panic!("{ctx}: got {g:?}, want {w:?}"),
    }
}

fn check_all_levels(haps: &[Vec<u8>], reads: &[HmmRead], ctx: &str) {
    let hs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
    let want = pairwise(&hs, reads);
    for &level in available_levels() {
        assert_same(
            at(level, &hs, reads),
            want.clone(),
            &format!("{ctx} {level:?}"),
        );
    }
}

fn read(bases: &[u8], q: u8, gop: u8, gcp: u8) -> HmmRead {
    let n = bases.len();
    HmmRead {
        bases: bases.to_vec(),
        quals: vec![q; n],
        ins_gop: vec![gop; n],
        del_gop: vec![gop; n],
        gcp: vec![gcp; n],
    }
}

/// hap = read = 10 × 'A', Q40, GOPs 0, GCP 40: the pre-log sum is 8.5e307 > INITIAL_CONDITION,
/// so GATK throws "Log Probability cannot be greater than 0".
fn overflow_read() -> HmmRead {
    read(b"AAAAAAAAAA", 40, 0, 40)
}

fn rnd(g: &mut XorShift64, n: u64) -> u64 {
    (g.next_u64() >> 1) % n
}

fn bases(g: &mut XorShift64, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| {
            if rnd(g, 100) == 0 {
                b'N'
            } else {
                b"ACGT"[rnd(g, 4) as usize]
            }
        })
        .collect()
}

#[test]
fn first_error_matches_pairwise_loop() {
    let mut g = XorShift64::new(SEED ^ 0xe1);
    let h3: Vec<Vec<u8>> = (0..3).map(|_| bases(&mut g, 40)).collect();
    // (a) the second read's quals are one short
    let ok = read(&bases(&mut g, 30), 30, 45, 10);
    let mut short = read(&bases(&mut g, 30), 30, 45, 10);
    short.quals.pop();
    check_all_levels(&h3, &[ok.clone(), short], "quals one short");
    // (b) a result > 0 after valid pairs
    let haps = vec![bases(&mut g, 50), b"AAAAAAAAAA".to_vec()];
    let want = pairwise(
        &haps.iter().map(|h| h.as_slice()).collect::<Vec<_>>(),
        &[ok.clone(), overflow_read()],
    );
    assert!(
        want.as_ref()
            .is_err_and(|e| e.contains("cannot be greater than 0")),
        "{want:?}"
    );
    check_all_levels(&haps, &[ok.clone(), overflow_read()], "result > 0");
    // (b2) two failing haplotypes of one read, the longer first: the error is the first in
    // haplotype order, not in the kernel's length order
    let haps = vec![
        bases(&mut g, 50),
        b"AAAAAAAAAAA".to_vec(),
        b"AAAAAAAAAA".to_vec(),
    ];
    let want = pairwise(
        &haps.iter().map(|h| h.as_slice()).collect::<Vec<_>>(),
        &[overflow_read()],
    );
    assert!(
        want.as_ref()
            .is_err_and(|e| e.contains("haplotype: AAAAAAAAAAA,")),
        "{want:?}"
    );
    let ten: [&[u8]; 1] = [b"AAAAAAAAAA"];
    assert!(pairwise(&ten, &[overflow_read()]).is_err());
    check_all_levels(&haps, &[overflow_read()], "two failing haplotypes");
    // (c) a signed-negative deletion GOP at position 3
    let mut neg = read(&bases(&mut g, 20), 30, 45, 10);
    neg.del_gop[3] = 200;
    check_all_levels(&h3, &[ok, neg], "negative del GOP");
}

#[test]
fn no_haplotypes_validates_nothing() {
    let mut bad = read(b"ACGTACGT", 30, 45, 10);
    bad.quals.pop();
    for &level in available_levels() {
        let mut out = Vec::new();
        compute_likelihoods_at(level, &mut PairHmm::new(), &[], &[bad.clone()], &mut out).unwrap();
        assert!(out.is_empty());
    }
}

#[test]
fn zero_length_haplotype_and_read() {
    let haps = vec![b"".to_vec(), b"ACGT".to_vec()];
    let reads = vec![read(b"", 30, 45, 10), read(b"ACGTA", 30, 45, 10)];
    check_all_levels(&haps, &reads, "zero lengths");
}

#[test]
#[should_panic(expected = "out must hold")]
fn wrong_out_length_panics() {
    let haps: [&[u8]; 2] = [b"ACGT", b"ACGA"];
    let reads = [read(b"ACG", 30, 45, 10), read(b"CGT", 30, 45, 10)];
    let mut out = vec![0.0; 3];
    let _ = compute_likelihoods(&mut PairHmm::new(), &haps, &reads, &mut out);
}

#[test]
fn padding_lane_inf_nan_does_not_leak() {
    // The zero-length haplotype's row 0 is INITIAL_CONDITION / 0 = +Inf, so its padding columns
    // go Inf/NaN; a final sum that multiplied by a 0/1 mask would come out NaN.
    let mut g = XorShift64::new(SEED ^ 0x9a);
    let haps = vec![b"".to_vec(), bases(&mut g, 60), bases(&mut g, 3)];
    let reads: Vec<HmmRead> = (0..3)
        .map(|_| read(&bases(&mut g, 40), 30, 45, 10))
        .collect();
    check_all_levels(&haps, &reads, "padding Inf/NaN");
    let hs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
    for &level in available_levels() {
        let out = at(level, &hs, &reads).unwrap();
        for r in 0..reads.len() {
            assert_eq!(out[r * hs.len()], f64::NEG_INFINITY, "{level:?}");
        }
    }
}

#[test]
fn results_do_not_depend_on_grouping() {
    let mut g = XorShift64::new(SEED ^ 0x77);
    let haps: Vec<Vec<u8>> = (0..9)
        .map(|_| {
            let n = 1 + rnd(&mut g, 120) as usize;
            bases(&mut g, n)
        })
        .collect();
    let reads: Vec<HmmRead> = (0..4)
        .map(|_| {
            let n = 1 + rnd(&mut g, 100) as usize;
            read(&bases(&mut g, n), 30, 45, 10)
        })
        .collect();
    let hs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
    let rev: Vec<&[u8]> = hs.iter().rev().copied().collect();
    let nh = hs.len();
    for &level in available_levels() {
        let whole = at(level, &hs, &reads).unwrap();
        let mut per_read = Vec::new();
        for r in &reads {
            per_read.extend(at(level, &hs, std::slice::from_ref(r)).unwrap());
        }
        let reversed = at(level, &rev, &reads).unwrap();
        let unreversed: Vec<f64> = (0..reads.len())
            .flat_map(|r| (0..nh).map(move |h| (r, h)))
            .map(|(r, h)| reversed[r * nh + (nh - 1 - h)])
            .collect();
        for (name, v) in [("per read", &per_read), ("reversed", &unreversed)] {
            assert_same(
                Ok(v.clone()),
                Ok(whole.clone()),
                &format!("{name} {level:?}"),
            );
        }
    }
}

#[test]
fn best_level_is_available() {
    let levels = available_levels();
    assert_eq!(levels[0], Level::Scalar);
    assert_eq!(default_level(), *levels.last().unwrap());
    #[cfg(target_arch = "x86_64")]
    {
        assert!(levels.contains(&Level::Sse2));
        assert_eq!(
            levels.contains(&Level::Avx2),
            std::arch::is_x86_feature_detected!("avx2")
        );
        assert_eq!(
            levels.contains(&Level::Avx512),
            std::arch::is_x86_feature_detected!("avx512f")
        );
        assert!(!levels.contains(&Level::Neon));
    }
    #[cfg(target_arch = "aarch64")]
    assert_eq!(levels, &[Level::Scalar, Level::Neon]);
    report(&format!("PairHMM levels on this CPU: {levels:?}"));
}

/// Writes to the real stderr: `eprintln!` is captured by the test harness, so CI logs would
/// not show which levels a runner exercised.
fn report(msg: &str) {
    use std::io::Write;
    let all = [
        Level::Scalar,
        Level::Sse2,
        Level::Avx2,
        Level::Avx512,
        Level::Neon,
    ];
    let skipped: Vec<Level> = all
        .into_iter()
        .filter(|l| !available_levels().contains(l))
        .collect();
    let _ = writeln!(std::io::stderr(), "{msg} (skipped: {skipped:?})");
}

/// Mixed batches: 1–4 reads of 1–300 bases, 0–19 haplotypes of 0–400 bases (half the batches
/// with lengths within ±3 of each other), 1 % N, qualities from {0, 1, 6..60, 93}, GOPs mostly
/// 6–45 and GCP 10 or 25–45 (in 1 read of 10 GOPs and GCP from {0, 1, 46..127}), and in 1 batch
/// of 20 the overflow read with its all-A haplotype.
fn gen_batch(g: &mut XorShift64) -> (Vec<Vec<u8>>, Vec<HmmRead>) {
    let nh = rnd(g, 20) as usize;
    let close = rnd(g, 2) == 0;
    let base_len = rnd(g, 398) as usize + 3;
    let mut haps: Vec<Vec<u8>> = (0..nh)
        .map(|_| {
            let n = if close {
                base_len + rnd(g, 7) as usize - 3
            } else {
                rnd(g, 401) as usize
            };
            bases(g, n)
        })
        .collect();
    let nr = 1 + rnd(g, 4) as usize;
    let mut reads: Vec<HmmRead> = (0..nr)
        .map(|_| {
            let n = 1 + rnd(g, 300) as usize;
            let b = bases(g, n);
            let quals = (0..n)
                .map(|_| match rnd(g, 10) {
                    0 => 0,
                    1 => 1,
                    2 => 93,
                    _ => 6 + rnd(g, 55) as u8,
                })
                .collect();
            // the edges: 0, 1 and above GATK's usual 45 (up to the signed-byte limit 127)
            let edges = rnd(g, 10) == 0;
            let gop = |g: &mut XorShift64| {
                if edges {
                    match rnd(g, 3) {
                        0 => 0,
                        1 => 1,
                        _ => 46 + rnd(g, 82) as u8,
                    }
                } else {
                    6 + rnd(g, 40) as u8
                }
            };
            let ins_gop = (0..n).map(|_| gop(g)).collect();
            let del_gop = (0..n).map(|_| gop(g)).collect();
            let gcp = if edges {
                gop(g)
            } else if rnd(g, 4) == 0 {
                25 + rnd(g, 21) as u8
            } else {
                10
            };
            HmmRead {
                bases: b,
                quals,
                ins_gop,
                del_gop,
                gcp: vec![gcp; n],
            }
        })
        .collect();
    if rnd(g, 20) == 0 {
        // the overflow read, and the all-A haplotype that makes it overflow
        let at = rnd(g, nr as u64) as usize;
        reads[at] = overflow_read();
        let at = rnd(g, haps.len() as u64 + 1) as usize;
        haps.insert(at, b"AAAAAAAAAA".to_vec());
    }
    (haps, reads)
}

/// A fixed batch with lanes at the edges of the double range, in mixed-length groups: read
/// A×154 at Q60 (GOP 45, GCP 40) against C×154 has a subnormal pre-log sum (result ≈ −618.9),
/// A×160 against C×154 underflows to 0 (−Infinity), the zero-length haplotype is −Infinity, and
/// A×154 is a normal result.
fn edge_batch() -> (Vec<Vec<u8>>, Vec<HmmRead>) {
    let haps = vec![
        vec![b'C'; 154],
        Vec::new(),
        vec![b'A'; 154],
        vec![b'C'; 100],
        bases(&mut XorShift64::new(SEED ^ 0xed), 37),
    ];
    let reads = vec![
        read(&[b'A'; 154], 60, 45, 40),
        read(&[b'A'; 160], 60, 45, 40),
    ];
    (haps, reads)
}

/// Results between the smallest normal and the smallest subnormal sum, after
/// `- INITIAL_CONDITION_LOG10`: about −630.4 to −614.7.
fn is_subnormal_result(v: f64) -> bool {
    v > -630.4 && v < -614.7
}

fn run_batches(n: usize) {
    let mut g = XorShift64::new(SEED);
    let (mut errors, mut subnormal, mut underflow) = (0, 0, 0);
    for b in 0..=n {
        let (haps, reads) = if b == 0 {
            edge_batch()
        } else {
            gen_batch(&mut g)
        };
        let hs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
        let want = pairwise(&hs, &reads);
        match &want {
            Err(_) => errors += 1,
            Ok(v) => {
                for (k, &x) in v.iter().enumerate() {
                    subnormal += usize::from(is_subnormal_result(x));
                    // -Infinity from a real underflow, not from a zero-length haplotype
                    underflow +=
                        usize::from(x == f64::NEG_INFINITY && !hs[k % hs.len()].is_empty());
                }
            }
        }
        for &level in available_levels() {
            assert_same(
                at(level, &hs, &reads),
                want.clone(),
                &format!("batch {b} {level:?}"),
            );
        }
    }
    assert!(errors > 0, "the generator must reach the > 0 error");
    assert!(subnormal > 0, "a lane must end with a subnormal sum");
    assert!(underflow > 0, "a lane must underflow to -Infinity");
    report(&format!(
        "{n} batches + the edge batch ({errors} with an error, {subnormal} subnormal and \
         {underflow} underflowed results) at {:?}",
        available_levels()
    ));
}

#[test]
fn edge_batch_is_what_it_claims() {
    let (haps, reads) = edge_batch();
    let hs: Vec<&[u8]> = haps.iter().map(|h| h.as_slice()).collect();
    let v = pairwise(&hs, &reads).unwrap();
    let nh = hs.len();
    assert!(is_subnormal_result(v[0]), "A154 vs C154: {}", v[0]);
    assert_eq!(v[1], f64::NEG_INFINITY);
    assert!(v[2] > -10.0, "A154 vs A154: {}", v[2]);
    assert_eq!(v[nh], f64::NEG_INFINITY, "A160 vs C154 underflows");
}

#[test]
fn every_level_matches_pairwise_loop() {
    run_batches(300);
}

#[test]
#[ignore = "long: run with --release -- --ignored"]
fn every_level_matches_pairwise_loop_long() {
    run_batches(100_000);
}
