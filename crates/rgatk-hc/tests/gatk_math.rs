//! `rgatk_hc::gatk_math` against the real GATK 4.6.2.0 / htsjdk methods: explicit cases in
//! `tests/data/gatk_math_values.tsv` and digests over generated inputs in
//! `tests/data/gatk_math_digests.tsv` (both written by `scripts/oracle/hc-fixtures.jsh`, whose
//! generators the functions below twin draw for draw).

mod common;

use common::{f64_hex, f64_hex_list, fixture, hex, same_f64, u01, Fnv64, XorShift64, SEED};
use rgatk_hc::gatk_math::{
    approximate_log10_sum_log10, biallelic_non_ref_posterior, fast_round, gls_from_pls,
    jacobian_log_table, log10_one_third, normal_distribution, pls_from_log10,
    qual_to_error_prob_log10, qual_to_prob_log10, RunningAverage,
};
use std::panic::{catch_unwind, UnwindSafe};

/// `Some(hex)` of the result, or `None` where the call panics (GATK throws: "EXC").
fn try_hex(f: impl FnOnce() -> f64 + UnwindSafe) -> String {
    catch_unwind(f).map_or_else(|_| "EXC".to_string(), hex)
}

fn hex_list(v: &[f64]) -> String {
    v.iter().map(|&d| hex(d)).collect::<Vec<_>>().join(",")
}

fn int_list(v: &[i32]) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn running_means(obs: &[f64]) -> Vec<f64> {
    let mut ra = RunningAverage::new();
    obs.iter()
        .map(|&o| {
            ra.add(o);
            ra.mean()
        })
        .collect()
}

#[test]
fn explicit_values_match_gatk() {
    let text = fixture("gatk_math_values.tsv");
    let mut bad = Vec::new();
    let mut seen = std::collections::BTreeMap::<&str, usize>::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        *seen.entry(f[0]).or_default() += 1;
        let (want, got) = match f[0] {
            "LOG10_ONE_THIRD" => (f[1].to_string(), hex(log10_one_third())),
            "jacobianCacheLength" => (f[1].to_string(), jacobian_log_table().len().to_string()),
            "jacobianCacheDigest" => {
                let mut d = Fnv64::new();
                jacobian_log_table().iter().for_each(|&v| d.f64(v));
                (f[1].to_string(), format!("{:016x}", d.finish()))
            }
            "jacobianCache" => {
                let k: usize = f[1].parse().unwrap();
                (f[2].to_string(), hex(jacobian_log_table()[k]))
            }
            "qualToProbLog10" => {
                let q: u8 = f[1].parse().unwrap();
                (f[2].to_string(), try_hex(move || qual_to_prob_log10(q)))
            }
            "qualToErrorProbLog10" => {
                let q: u8 = f[1].parse().unwrap();
                (f[2].to_string(), hex(qual_to_error_prob_log10(q)))
            }
            "fastRound" => (f[2].to_string(), fast_round(f64_hex(f[1])).to_string()),
            "approximateLog10SumLog10" => {
                let (a, b) = (f64_hex(f[1]), f64_hex(f[2]));
                (f[3].to_string(), hex(approximate_log10_sum_log10(a, b)))
            }
            "normalDistribution" => {
                let (m, s, x) = (f64_hex(f[1]), f64_hex(f[2]), f64_hex(f[3]));
                (
                    f[4].to_string(),
                    try_hex(move || normal_distribution(m, s, x)),
                )
            }
            "RunningAverage" => {
                let obs = f64_hex_list(f[1]);
                let got = if obs.is_empty() {
                    hex(RunningAverage::new().mean())
                } else {
                    hex_list(&running_means(&obs))
                };
                (f[2].to_string(), got)
            }
            "biallelic" => {
                let p: usize = f[1].parse().unwrap();
                let gls = f64_hex_list(f[2]);
                (
                    f[3].to_string(),
                    try_hex(move || biallelic_non_ref_posterior(&gls, p)),
                )
            }
            "pls" => (
                f[2].to_string(),
                int_list(&pls_from_log10(&f64_hex_list(f[1]))),
            ),
            "gls" => {
                let pls: Vec<i32> = f[1].split(',').map(|x| x.parse().unwrap()).collect();
                (f[2].to_string(), hex_list(&gls_from_pls(&pls)))
            }
            other => panic!("unknown section {other}"),
        };
        let ok = if want.len() == 16 && got.len() == 16 {
            same_f64(f64_hex(&want), f64_hex(&got))
        } else {
            want == got
        };
        if !ok {
            bad.push(format!("{line}\n  rust: {got}"));
        }
    }
    // Every section is present, so an empty or truncated fixture cannot pass.
    for (s, min) in [
        ("qualToProbLog10", 256),
        ("qualToErrorProbLog10", 256),
        ("approximateLog10SumLog10", 1000),
        ("normalDistribution", 101),
        ("RunningAverage", 7),
        ("biallelic", 1000),
        ("pls", 10),
        ("gls", 5),
        ("fastRound", 10),
        ("jacobianCache", 10),
    ] {
        assert!(
            seen.get(s).copied().unwrap_or(0) >= min,
            "section {s}: {seen:?}"
        );
    }
    assert!(
        bad.is_empty(),
        "{} mismatches:\n{}",
        bad.len(),
        bad[..bad.len().min(20)].join("\n")
    );
}

// ---------------------------------------------------------------------------------------------
// Generators: twins of the jsh generators, same draw order.
// ---------------------------------------------------------------------------------------------

fn log_sum_pair(g: &mut XorShift64) -> (f64, f64) {
    let cat = (g.next_u64() >> 61) as i32;
    match cat {
        0 => {
            let a = -u01(g.next_u64()) * 30.0;
            let b = -u01(g.next_u64()) * 30.0;
            (a, b)
        }
        1 => {
            let a = -u01(g.next_u64()) * 1000.0;
            let b = -u01(g.next_u64()) * 1000.0;
            (a, b)
        }
        2 => {
            let a = -u01(g.next_u64()) * 100.0;
            (a, a)
        }
        3 => {
            let a = -u01(g.next_u64()) * 100.0;
            let d = 8.0 + (u01(g.next_u64()) - 0.5) * f64::from_bits(0x3F50_0000_0000_0000); // 2^-10
            (a, a - d)
        }
        4 => {
            let a = -((g.next_u64() >> 60) as f64);
            let k = (u01(g.next_u64()) * 80001.0) as i32;
            let j = (g.next_u64() >> 62) as i64 - 2;
            let d = f64::from_bits((((k as f64 + 0.5) * 1e-4).to_bits() as i64 + j) as u64);
            (a, a - d)
        }
        5 => {
            let sub = (g.next_u64() >> 62) as i32;
            let r = -u01(g.next_u64()) * 100.0;
            match sub {
                0 => (f64::NEG_INFINITY, r),
                1 => (r, f64::NEG_INFINITY),
                2 => (f64::NEG_INFINITY, f64::NEG_INFINITY),
                _ => (f64::INFINITY, r),
            }
        }
        6 => {
            let a = f64::from_bits(g.next_u64());
            let b = f64::from_bits(g.next_u64());
            (a, b)
        }
        _ => {
            let a = -((g.next_u64() >> 54) as f64) / 10.0;
            let b = -((g.next_u64() >> 54) as f64) / 10.0;
            (a, b)
        }
    }
}

fn normal_triple(g: &mut XorShift64, i: usize) -> (f64, f64, f64) {
    if i & 1 == 0 {
        let fs = (g.next_u64() >> 58) as i32;
        let sigma = u01(g.next_u64()) * 50.0 + 0.5;
        let x = (g.next_u64() >> 57) as i32;
        return (fs as f64, sigma, x as f64);
    }
    let mean = (u01(g.next_u64()) - 0.5) * 2000.0;
    let sd = u01(g.next_u64()) * 100.0;
    let x = mean + (u01(g.next_u64()) - 0.5) * sd * 20.0;
    (mean, sd, x)
}

fn running_seq(g: &mut XorShift64) -> Vec<f64> {
    let len = 1 + (g.next_u64() >> 58) as usize;
    let ints = g.next_u64() >> 63 == 0;
    (0..len)
        .map(|_| {
            if ints {
                (g.next_u64() >> 59) as f64
            } else {
                (u01(g.next_u64()) - 0.5) * 1e6
            }
        })
        .collect()
}

fn gl_vector(g: &mut XorShift64, p: usize) -> Vec<f64> {
    let mode = g.next_u64() >> 62;
    (0..=p)
        .map(|_| match mode {
            0 => -u01(g.next_u64()) * 4.0,
            1 => -u01(g.next_u64()) * 1000.0,
            2 => (g.next_u64() >> 56) as f64 / -10.0,
            _ => {
                if g.next_u64() >> 62 == 0 {
                    f64::NEG_INFINITY
                } else {
                    -u01(g.next_u64()) * 50.0
                }
            }
        })
        .collect()
}

fn pl_gl_vector(g: &mut XorShift64) -> Vec<f64> {
    let len = 1 + ((g.next_u64() >> 32) % 10) as usize;
    (0..len)
        .map(|_| match g.next_u64() >> 62 {
            0 => -u01(g.next_u64()) * 100.0,
            1 => -u01(g.next_u64()) * 1e9,
            2 => f64::from_bits(g.next_u64()),
            _ => f64::NEG_INFINITY,
        })
        .collect()
}

#[test]
fn explicit_generated_prefix_matches_generator() {
    // The first 1000 approximateLog10SumLog10 lines after the hand-picked ones are the first
    // 1000 generated pairs: pins the Rust generator twin to the Java one input by input.
    let text = fixture("gatk_math_values.tsv");
    let lines: Vec<&str> = text
        .lines()
        .filter(|l| l.starts_with("approximateLog10SumLog10\t"))
        .collect();
    let gen = &lines[lines.len() - 1000..];
    let mut g = XorShift64::new(SEED);
    for (i, l) in gen.iter().enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        let (a, b) = log_sum_pair(&mut g);
        assert_eq!(
            (hex(a), hex(b)),
            (f[1].to_string(), f[2].to_string()),
            "pair {i}"
        );
    }
    let bl: Vec<&str> = text
        .lines()
        .filter(|l| l.starts_with("biallelic\t"))
        .collect();
    let gen = &bl[bl.len() - 1000..];
    for p in 1..=4usize {
        let mut g = XorShift64::new(SEED + p as u64);
        for (i, l) in gen[(p - 1) * 250..p * 250].iter().enumerate() {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(
                hex_list(&gl_vector(&mut g, p)),
                f[2],
                "ploidy {p} vector {i}"
            );
        }
    }
}

#[test]
fn digests_match_gatk() {
    let text = fixture("gatk_math_digests.tsv");
    let mut checked = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let n: usize = f[1].parse().unwrap();
        let mut d = Fnv64::new();
        match f[0] {
            "approximateLog10SumLog10" => {
                let mut g = XorShift64::new(SEED);
                for _ in 0..n {
                    let (a, b) = log_sum_pair(&mut g);
                    d.f64(approximate_log10_sum_log10(a, b));
                }
            }
            "normalDistribution" => {
                let mut g = XorShift64::new(SEED);
                for i in 0..n {
                    let (m, s, x) = normal_triple(&mut g, i);
                    d.f64(normal_distribution(m, s, x));
                }
            }
            "RunningAverage" => {
                let mut g = XorShift64::new(SEED);
                for _ in 0..n {
                    let s = running_seq(&mut g);
                    let mut ra = RunningAverage::new();
                    for o in s {
                        ra.add(o);
                        d.f64(ra.mean());
                    }
                    d.i64(ra.observation_count());
                }
            }
            "plRoundTrip" => {
                let mut g = XorShift64::new(SEED);
                for _ in 0..n {
                    let pls = pls_from_log10(&pl_gl_vector(&mut g));
                    pls.iter().for_each(|&x| d.i64(x as i64));
                    gls_from_pls(&pls).iter().for_each(|&x| d.f64(x));
                }
            }
            "glsFromPls" => {
                let mut g = XorShift64::new(SEED);
                for _ in 0..n {
                    d.f64(gls_from_pls(&[g.next_u64() as i32])[0]);
                }
            }
            s if s.starts_with("biallelic") => {
                let p: usize = s["biallelic".len()..].parse().unwrap();
                let mut g = XorShift64::new(SEED + 100 + p as u64);
                for _ in 0..n {
                    let v = gl_vector(&mut g, p);
                    d.f64(biallelic_non_ref_posterior(&v, p));
                }
            }
            other => panic!("unknown digest section {other}"),
        }
        assert_eq!(format!("{:016x}", d.finish()), f[2], "digest {}", f[0]);
        checked += 1;
    }
    assert_eq!(checked, 9);
}

#[test]
fn running_average_starts_empty() {
    let ra = RunningAverage::default();
    assert_eq!(ra.observation_count(), 0);
    assert_eq!(ra.mean().to_bits(), 0.0f64.to_bits());
}
