//! `rgatk_java::commons_math` against Apache Commons Math 3.5 on the oracle JVM (the copy bundled
//! in the GATK 4.6.2.0 jar), fixtures from `scripts/oracle/java-fixtures-hc.jsh` (section "Task 3:
//! commons_math").
//!
//! `commons_math_values.tsv` holds explicit lines `fn\targs...\tresult` (double args/results as
//! raw-bit hex, ints and longs decimal, a Java exception as `EXC:<SimpleClassName>`, which the
//! Rust port raises as a panic whose message starts with `<SimpleClassName>:`).
//! `commons_math_digests.tsv` holds `fn\tdomain\tcount\tdigest` lines: XorShift64 inputs from
//! `SEED`, exact grids named by the domain, and the FastMath tables (`table` lines).
mod common;

use common::{f64_hex, hex, same_f64, u01, Fnv64, XorShift64, SEED};
use rgatk_java::commons_math::distribution::{HypergeometricDistribution, NormalDistribution};
use rgatk_java::commons_math::{combinatorics, erf, fast_math, gamma};
use std::panic::{catch_unwind, AssertUnwindSafe};

/// A Java result: a double, or a long (`FastMath.round`, `binomialCoefficient`).
#[derive(Clone, Copy)]
enum Out {
    F(f64),
    L(i64),
}

fn call1(f: &str, x: f64) -> f64 {
    match f {
        "fast_math.log" => fast_math::log(x),
        "fast_math.exp" => fast_math::exp(x),
        "fast_math.log1p" => fast_math::log1p(x),
        "fast_math.sin" => fast_math::sin(x),
        "fast_math.floor" => fast_math::floor(x),
        "fast_math.ceil" => fast_math::ceil(x),
        "fast_math.rint" => fast_math::rint(x),
        "log_gamma" => gamma::log_gamma(x),
        "digamma" => gamma::digamma(x),
        "log_gamma1p" => gamma::log_gamma1p(x),
        "gamma" => gamma::gamma(x),
        "erf" => erf::erf(x),
        "erfc" => erf::erfc(x),
        "erf_inv" => erf::erf_inv(x),
        _ => panic!("unknown fn {f}"),
    }
}

fn call2(f: &str, a: f64, b: f64) -> f64 {
    match f {
        "fast_math.pow" => fast_math::pow(a, b),
        "regularized_gamma_p" => gamma::regularized_gamma_p(a, b),
        "regularized_gamma_q" => gamma::regularized_gamma_q(a, b),
        _ => panic!("unknown fn {f}"),
    }
}

fn int(s: &str) -> i32 {
    s.parse().unwrap_or_else(|e| panic!("{s}: {e}"))
}

fn hyper(n_pop: i32, m: i32, n: i32, x: i32) -> f64 {
    HypergeometricDistribution::new(n_pop, m, n).log_probability(x)
}

/// Evaluates one explicit line's call (`p` = fn and args, without the result field).
fn eval(p: &[&str]) -> Out {
    match p[0] {
        "fast_math.round" => Out::L(fast_math::round(f64_hex(p[1]))),
        "factorial_log" => Out::F(combinatorics::factorial_log(int(p[1]))),
        "binomial_coefficient" => Out::L(combinatorics::binomial_coefficient(int(p[1]), int(p[2]))),
        "binomial_coefficient_log" => Out::F(combinatorics::binomial_coefficient_log(
            int(p[1]),
            int(p[2]),
        )),
        "hyper" => Out::F(hyper(int(p[1]), int(p[2]), int(p[3]), int(p[4]))),
        "normal_cdf" => Out::F(
            NormalDistribution::new(f64_hex(p[1]), f64_hex(p[2]))
                .cumulative_probability(f64_hex(p[3])),
        ),
        "normal_inv" => Out::F(
            NormalDistribution::new(f64_hex(p[1]), f64_hex(p[2]))
                .inverse_cumulative_probability(f64_hex(p[3])),
        ),
        f if p.len() == 2 => Out::F(call1(f, f64_hex(p[1]))),
        f => Out::F(call2(f, f64_hex(p[1]), f64_hex(p[2]))),
    }
}

/// Runs `f`, turning a panic into the Java exception name it stands for (the panic message up
/// to the first `:`).
fn java_call(f: impl FnOnce() -> Out) -> Result<Out, String> {
    catch_unwind(AssertUnwindSafe(f)).map_err(|e| {
        let msg = e
            .downcast_ref::<String>()
            .cloned()
            .or_else(|| e.downcast_ref::<&str>().map(|s| s.to_string()))
            .unwrap_or_default();
        msg.split(':').next().unwrap_or_default().to_string()
    })
}

/// Checks every explicit line whose fn satisfies `family`; returns the number of lines checked.
fn check_values(family: impl Fn(&str) -> bool) -> usize {
    let text = common::fixture("commons_math_values.tsv");
    let mut failures = Vec::new();
    let mut n = 0;
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        if !family(p[0]) {
            continue;
        }
        n += 1;
        let (call, want) = (&p[..p.len() - 1], p[p.len() - 1]);
        let got = java_call(|| eval(call));
        let ok = match (&got, want.strip_prefix("EXC:")) {
            (Err(name), Some(want_name)) => name == want_name,
            (Ok(Out::L(v)), None) => want.parse::<i64>() == Ok(*v),
            (Ok(Out::F(v)), None) => same_f64(*v, f64_hex(want)),
            _ => false,
        };
        if !ok && failures.len() < 30 {
            let got_s = match got {
                Ok(Out::F(v)) => hex(v),
                Ok(Out::L(v)) => v.to_string(),
                Err(name) => format!("EXC:{name}"),
            };
            failures.push(format!("{}: got {got_s} want {want}", call.join(" ")));
        }
    }
    assert!(
        failures.is_empty(),
        "{} mismatches (first {}):\n{}",
        failures.len(),
        failures.len(),
        failures.join("\n")
    );
    n
}

/// One XorShift64-drawn input, exactly as `cmRandomInput` in the jsh.
fn random_input(domain: &str, g: &mut XorShift64) -> Vec<f64> {
    let raw_non_neg = |g: &mut XorShift64| f64::from_bits(g.next_u64() & 0x7fff_ffff_ffff_ffff);
    match domain {
        "raw" => vec![raw_non_neg(g)],
        "near1" => vec![1.0 + (u01(g.next_u64()) - 0.5) * f64::from_bits(0x3EB0_0000_0000_0000)], // 2^-20
        "raw-signed" => vec![f64::from_bits(g.next_u64())],
        "[-745,710]" => vec![-745.0 + u01(g.next_u64()) * 1455.0],
        "[-1,1]" => vec![-1.0 + u01(g.next_u64()) * 2.0],
        "[-1000,1000]" => vec![-1000.0 + u01(g.next_u64()) * 2000.0],
        "(0,200]" => vec![200.0 - u01(g.next_u64()) * 200.0],
        "[-200,200]" => vec![-200.0 + u01(g.next_u64()) * 400.0],
        "general" => {
            let x = raw_non_neg(g);
            vec![x, -50.0 + u01(g.next_u64()) * 100.0]
        }
        "[0,300]^2" => {
            let x = u01(g.next_u64()) * 300.0;
            vec![x, u01(g.next_u64()) * 300.0]
        }
        "N<=100000" => {
            let n_pop = 1 + (u01(g.next_u64()) * 100000.0) as i32;
            let m = (u01(g.next_u64()) * (n_pop + 1) as f64) as i32;
            let n = (u01(g.next_u64()) * (n_pop + 1) as f64) as i32;
            let (lo, hi) = (0.max(m - (n_pop - n)), n.min(m));
            let x = lo - 1 + (u01(g.next_u64()) * (hi - lo + 3) as f64) as i32;
            vec![n_pop as f64, m as f64, n as f64, x as f64]
        }
        _ => panic!("unknown random domain {domain}"),
    }
}

/// Recomputes the digest of one `commons_math_digests.tsv` line; returns (count, digest).
fn digest(f: &str, domain: &str) -> (u64, u64) {
    let mut h = Fnv64::new();
    let mut count = 0u64;
    if let Some(grid) = domain.strip_prefix("k/") {
        // "k/<div>:<lo>..<hi>": x = k / div for every k in lo..=hi.
        let (div, range) = grid.split_once(':').unwrap();
        let (lo, hi) = range.split_once("..").unwrap();
        let div = int(div) as f64;
        let normal = NormalDistribution::new(0.0, 1.0);
        for k in int(lo)..=int(hi) {
            let x = k as f64 / div;
            h.f64(match f {
                "normal_cdf" => normal.cumulative_probability(x),
                "normal_inv" => normal.inverse_cumulative_probability(x),
                _ => call1(f, x),
            });
            count += 1;
        }
        return (count, h.finish());
    }
    match domain {
        "200i/60,200j/60:1..60" => {
            for i in 1..=60 {
                for j in 1..=60 {
                    h.f64(call2(f, 200.0 * i as f64 / 60.0, 200.0 * j as f64 / 60.0));
                    count += 1;
                }
            }
        }
        "n:0..2000/7,k:0..n/13" => {
            for n in (0..=2000).step_by(7) {
                for k in (0..=n).step_by(13) {
                    h.f64(combinatorics::binomial_coefficient_log(n, k));
                    count += 1;
                }
            }
        }
        "N:1..200,m:0..N,n:0..N/5,x:-1..n+1" => {
            for n_pop in 1..=200 {
                for m in 0..=n_pop {
                    for n in (0..=n_pop).step_by(5) {
                        let d = HypergeometricDistribution::new(n_pop, m, n);
                        for x in -1..=n + 1 {
                            h.f64(d.log_probability(x));
                            count += 1;
                        }
                    }
                }
            }
        }
        _ => {
            let mut g = XorShift64::new(SEED);
            for _ in 0..1_000_000 {
                let v = random_input(domain, &mut g);
                match f {
                    "fast_math.round" => h.i64(fast_math::round(v[0])),
                    "hyper" => h.f64(hyper(v[0] as i32, v[1] as i32, v[2] as i32, v[3] as i32)),
                    _ if v.len() == 2 => h.f64(call2(f, v[0], v[1])),
                    _ => h.f64(call1(f, v[0])),
                }
                count += 1;
            }
        }
    }
    (count, h.finish())
}

/// Checks every digest line whose (fn, domain) satisfies `select`; returns the number checked.
fn check_digests(select: impl Fn(&str, &str) -> bool) -> usize {
    let text = common::fixture("commons_math_digests.tsv");
    let mut failures = Vec::new();
    let mut n = 0;
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        let (f, domain) = (p[0], p[1]);
        if f == "table" || !select(f, domain) {
            continue;
        }
        n += 1;
        let want_count: u64 = p[2].parse().unwrap();
        let want = u64::from_str_radix(p[3], 16).unwrap();
        let (count, got) = digest(f, domain);
        if count != want_count || got != want {
            failures.push(format!(
                "{f}/{domain}: {count} inputs digest {got:016x}, want {want_count} {want:016x}"
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    n
}

#[test]
fn fast_math_matches() {
    let n = check_values(|f| f.starts_with("fast_math."));
    assert_eq!(n, 675 * 8 + 6 + 165 + 304, "explicit lines");
    let d = check_digests(|f, _| f.starts_with("fast_math."));
    assert_eq!(d, 10, "digest lines");
}

/// Every FastMath table (the literal arrays `FastMathLiteralArrays` loads, and the tables declared
/// in `FastMath` itself) equals the JVM's, read there by reflection.
#[test]
fn fast_math_tables_match() {
    use fast_math::tables as t;
    let text = common::fixture("commons_math_digests.tsv");
    let mut n = 0;
    for line in text.lines().filter(|l| l.starts_with("table\t")) {
        let p: Vec<&str> = line.split('\t').collect();
        let mut h = Fnv64::new();
        let f64s = |h: &mut Fnv64, v: &[f64]| {
            v.iter().for_each(|&x| h.f64(x));
            v.len()
        };
        let rows = |h: &mut Fnv64, v: &[[f64; 2]]| {
            v.iter().flatten().for_each(|&x| h.f64(x));
            2 * v.len()
        };
        let longs = |h: &mut Fnv64, v: &[u64]| {
            v.iter().for_each(|&x| h.i64(x as i64));
            v.len()
        };
        let count = match p[1] {
            "EXP_INT_TABLE_A" => f64s(&mut h, &t::EXP_INT_TABLE_A),
            "EXP_INT_TABLE_B" => f64s(&mut h, &t::EXP_INT_TABLE_B),
            "EXP_FRAC_TABLE_A" => f64s(&mut h, &t::EXP_FRAC_TABLE_A),
            "EXP_FRAC_TABLE_B" => f64s(&mut h, &t::EXP_FRAC_TABLE_B),
            "LN_MANT" => rows(&mut h, &t::LN_MANT),
            "LN_QUICK_COEF" => rows(&mut h, &t::LN_QUICK_COEF),
            "LN_HI_PREC_COEF" => rows(&mut h, &t::LN_HI_PREC_COEF),
            "SINE_TABLE_A" => f64s(&mut h, &t::SINE_TABLE_A),
            "SINE_TABLE_B" => f64s(&mut h, &t::SINE_TABLE_B),
            "COSINE_TABLE_A" => f64s(&mut h, &t::COSINE_TABLE_A),
            "COSINE_TABLE_B" => f64s(&mut h, &t::COSINE_TABLE_B),
            "EIGHTHS" => f64s(&mut h, &t::EIGHTHS),
            "RECIP_2PI" => longs(&mut h, &t::RECIP_2PI),
            "PI_O_4_BITS" => longs(&mut h, &t::PI_O_4_BITS),
            other => panic!("unknown table {other}"),
        };
        assert_eq!(count.to_string(), p[2], "{} length", p[1]);
        assert_eq!(format!("{:016x}", h.finish()), p[3], "{} contents", p[1]);
        n += 1;
    }
    assert_eq!(n, 14, "table lines");
}

#[test]
fn gamma_matches() {
    let fams = [
        "log_gamma",
        "digamma",
        "log_gamma1p",
        "gamma",
        "regularized_gamma_p",
        "regularized_gamma_q",
    ];
    let n = check_values(|f| fams.contains(&f));
    assert_eq!(n, 1458 * 2 + 912 + 1461 + 400 * 2, "explicit lines");
    let d = check_digests(|f, _| fams.contains(&f));
    assert_eq!(d, 9, "digest lines");
}

#[test]
fn erf_matches() {
    let fams = ["erf", "erfc", "erf_inv"];
    let n = check_values(|f| fams.contains(&f));
    assert_eq!(n, 1104 * 2 + 1167, "explicit lines");
    let d = check_digests(|f, _| fams.contains(&f));
    assert_eq!(d, 4, "digest lines");
}

#[test]
fn combinatorics_matches() {
    let fams = [
        "factorial_log",
        "binomial_coefficient",
        "binomial_coefficient_log",
    ];
    let n = check_values(|f| fams.contains(&f));
    assert_eq!(n, 1006 + 2570 + 3709, "explicit lines");
    let d = check_digests(|f, _| fams.contains(&f));
    assert_eq!(d, 1, "digest lines");
}

#[test]
fn hypergeometric_matches() {
    let n = check_values(|f| f == "hyper");
    assert_eq!(n, 23833, "explicit lines");
    let d = check_digests(|f, domain| f == "hyper" && domain == "N<=100000");
    assert_eq!(d, 1, "digest lines");
}

/// The plan's full hypergeometric grid (population 1..=200, every number of successes, sample
/// sizes step 5, every x in -1..=sample+1: 42,592,970 calls; about 7 s in a debug build).
#[test]
fn hypergeometric_full_grid_matches() {
    let d = check_digests(|f, domain| f == "hyper" && domain != "N<=100000");
    assert_eq!(d, 1, "digest lines");
}

#[test]
fn normal_matches() {
    let fams = ["normal_cdf", "normal_inv"];
    let n = check_values(|f| fams.contains(&f));
    assert_eq!(n, 1421 + 1194, "explicit lines");
    let d = check_digests(|f, _| fams.contains(&f));
    assert_eq!(d, 2, "digest lines");
}

/// Interface pins: the default epsilon (`10e-15`) and iteration cap of the two-argument
/// `regularizedGamma*` overloads, `FastMath.round` ties and the `Gamma` constants.
#[test]
fn commons_math_pins() {
    assert_eq!(fast_math::round(2.5), 3);
    assert_eq!(fast_math::round(-2.5), -2);
    assert_eq!(fast_math::round(f64::NAN), 0);
    assert_eq!(fast_math::PI.to_bits(), std::f64::consts::PI.to_bits());
    let (a, x) = (3.7, 2.2);
    assert_eq!(
        gamma::regularized_gamma_p(a, x).to_bits(),
        gamma::regularized_gamma_p_with(a, x, 10e-15, i32::MAX).to_bits()
    );
    assert_eq!(
        gamma::regularized_gamma_q(a, 9.0).to_bits(),
        gamma::regularized_gamma_q_with(a, 9.0, 1e-14, i32::MAX).to_bits()
    );
}
