//! `rgatk_java::jmath` against the oracle JVM (JDK 17.0.21 arm64), fixtures from
//! `scripts/oracle/java-fixtures-hc.jsh` (section "Task 1: jmath").
mod common;

use common::{f64_hex, hex, same_f64, u01, Fnv64, XorShift64, SEED};
use rgatk_java::jmath;

fn call1(f: &str, x: f64) -> f64 {
    match f {
        "log" => jmath::log(x),
        "log10" => jmath::log10(x),
        "exp" => jmath::exp(x),
        "log1p" => jmath::log1p(x),
        "expm1" => jmath::expm1(x),
        _ => panic!("unknown fn {f}"),
    }
}

fn call2(f: &str, x: f64, y: f64) -> f64 {
    match f {
        "pow" => jmath::pow(x, y),
        "max" => jmath::max(x, y),
        "min" => jmath::min(x, y),
        _ => panic!("unknown fn {f}"),
    }
}

/// Every line of `jmath_specials.tsv` (`fn\tin1\t[in2]\tout`, raw-bit hex) matches bit for bit
/// (NaN = both NaN; `round` compares the `long` exactly).
#[test]
fn specials_match_java() {
    let text = common::fixture("jmath_specials.tsv");
    let mut n = 0;
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        let f = p[0];
        if f == "round" {
            assert_eq!(p.len(), 3, "{line}");
            let want = u64::from_str_radix(p[2], 16).unwrap() as i64;
            assert_eq!(jmath::round(f64_hex(p[1])), want, "round({})", p[1]);
        } else if p.len() == 3 {
            let got = call1(f, f64_hex(p[1]));
            let want = f64_hex(p[2]);
            assert!(
                same_f64(got, want),
                "{f}({}) = {} want {}",
                p[1],
                hex(got),
                p[2]
            );
        } else {
            assert_eq!(p.len(), 4, "{line}");
            let got = call2(f, f64_hex(p[1]), f64_hex(p[2]));
            let want = f64_hex(p[3]);
            assert!(
                same_f64(got, want),
                "{f}({}, {}) = {} want {}",
                p[1],
                p[2],
                hex(got),
                p[3]
            );
        }
        n += 1;
    }
    assert!(n > 4000, "only {n} lines");
}

/// One generated input: `(x, Some(y))` for two-argument functions.
type Input = (f64, Option<f64>);

/// Regenerates the inputs of one (fn, domain) digest line exactly as the jsh does: each line
/// restarts `XorShift64` at `SEED`; `pow/general` draws x then y per input.
fn input(f: &str, domain: &str, g: &mut XorShift64) -> Input {
    match (f, domain) {
        (_, "raw") => (f64::from_bits(g.next_u64() & 0x7fff_ffff_ffff_ffff), None),
        (_, "near1") => (
            1.0 + (u01(g.next_u64()) - 0.5) * f64::from_bits(0x3EB0_0000_0000_0000),
            None,
        ), // 2^-20
        (_, "[-745,710]") => (-745.0 + u01(g.next_u64()) * 1455.0, None),
        (_, "[-1,1]") => (-1.0 + u01(g.next_u64()) * 2.0, None),
        ("pow", "pow10") => (10.0, Some(-400.0 + u01(g.next_u64()) * 800.0)),
        ("pow", "general") => {
            let x = f64::from_bits(g.next_u64() & 0x7fff_ffff_ffff_ffff);
            (x, Some(-50.0 + u01(g.next_u64()) * 100.0))
        }
        ("round", "raw-signed") => (f64::from_bits(g.next_u64()), None),
        _ => panic!("unknown digest domain {f}/{domain}"),
    }
}

/// Every line of `jmath_digests.tsv` (`fn\tdomain\tcount\tdigest`): regenerate the inputs with
/// `XorShift64`, fold each output with `Fnv64` (`f64`, or `i64` for `round`), compare digests.
///
/// Debugging a mismatch: rerun with `RGATK_DUMP_MISMATCH=1`; for every mismatching line the
/// test writes the first 1000 inputs and Rust outputs to
/// `target/tmp/jmath_dump_<fn>_<domain>.tsv` (same `fn\tin1\t[in2]\tout` format as the
/// specials) and names the path in the failure message. `RGATK_DUMP_MISMATCH=<n>` with `n > 1`
/// dumps the first `n` inputs instead (rare mismatches may need `1000000`, about 40-60 MB). Then
/// find the index of the first input whose output differs from Java with
///   jshell -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
///     -R--add-opens=java.base/java.util=ALL-UNNAMED \
///     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar \
///     -R-Djmath.check=<dump path> scripts/oracle/java-fixtures-hc.jsh
#[test]
fn digests_match_java() {
    let dump_n: usize = match std::env::var("RGATK_DUMP_MISMATCH")
        .ok()
        .and_then(|v| v.parse().ok())
    {
        Some(1) => 1000,
        Some(n) => n,
        None => 0,
    };
    let dump = dump_n > 0;
    let text = common::fixture("jmath_digests.tsv");
    let mut failures = Vec::new();
    let mut n = 0;
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        let (f, domain, count) = (p[0], p[1], p[2].parse::<usize>().unwrap());
        let want = u64::from_str_radix(p[3], 16).unwrap();
        let mut g = XorShift64::new(SEED);
        let mut h = Fnv64::new();
        let mut rows = Vec::new();
        for i in 0..count {
            let (x, y) = input(f, domain, &mut g);
            let out_hex = if f == "round" {
                let r = jmath::round(x);
                h.i64(r);
                format!("{:016x}", r as u64)
            } else {
                let r = match y {
                    Some(y) => call2(f, x, y),
                    None => call1(f, x),
                };
                h.f64(r);
                hex(r)
            };
            if i < dump_n {
                let ys = y.map(|y| format!("\t{}", hex(y))).unwrap_or_default();
                rows.push(format!("{f}\t{}{ys}\t{out_hex}", hex(x)));
            }
        }
        if h.finish() != want {
            let mut msg = format!(
                "{f}/{domain}: digest {:016x} want {want:016x} (rerun with RGATK_DUMP_MISMATCH=1)",
                h.finish()
            );
            if dump {
                let safe: String = domain
                    .chars()
                    .map(|c| if c.is_ascii_alphanumeric() { c } else { '_' })
                    .collect();
                let path = format!("{}/jmath_dump_{f}_{safe}.tsv", env!("CARGO_TARGET_TMPDIR"));
                std::fs::write(&path, rows.join("\n") + "\n").unwrap();
                msg = format!(
                    "{f}/{domain}: digest mismatch; first {} inputs dumped to {path}",
                    rows.len()
                );
            }
            failures.push(msg);
        }
        n += 1;
    }
    assert_eq!(n, 12, "digest lines");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// Pins "Math == StrictMath on the oracle JVM": every line of `jmath_math_digests.tsv`
/// (`Math.<fn>\tdomain\tcount\tdigest`, same inputs through `java.lang.Math`) equals its
/// `StrictMath` twin in `jmath_digests.tsv`. GATK calls `Math.*`; `jmath` implements the fdlibm
/// `StrictMath` algorithms, so `digests_match_java` plus this test cover the `Math.*` calls.
#[test]
fn math_digests_equal_strictmath() {
    let strict = common::fixture("jmath_digests.tsv");
    let math = common::fixture("jmath_math_digests.tsv");
    let mut n = 0;
    for line in math.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        assert_eq!(p.len(), 4, "{line}");
        let f = p[0].strip_prefix("Math.").expect("fn starts with Math.");
        let twin = format!("{f}\t{}\t{}\t", p[1], p[2]);
        let s = strict
            .lines()
            .find(|l| l.starts_with(&twin))
            .unwrap_or_else(|| panic!("no StrictMath line for {line}"));
        assert_eq!(&s[twin.len()..], p[3], "Math.{f}/{} != StrictMath", p[1]);
        n += 1;
    }
    assert_eq!(n, 11, "Math digest lines");
}

/// Interface pins from the plan: `Math.max/min` zero and NaN handling, `Math.round` ties.
#[test]
fn math_semantics_pins() {
    assert_eq!(jmath::max(-0.0, 0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(jmath::max(0.0, -0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(jmath::min(-0.0, 0.0).to_bits(), (-0.0f64).to_bits());
    assert_eq!(jmath::min(0.0, -0.0).to_bits(), (-0.0f64).to_bits());
    assert!(jmath::max(f64::NAN, 1.0).is_nan() && jmath::max(1.0, f64::NAN).is_nan());
    assert!(jmath::min(f64::NAN, 1.0).is_nan() && jmath::min(1.0, f64::NAN).is_nan());
    assert_eq!(jmath::round(0.49999999999999994), 0);
    assert_eq!(jmath::round(-2.5), -2);
    assert_eq!(jmath::round(2.5), 3);
    assert_eq!(jmath::round(f64::NAN), 0);
    assert_eq!(jmath::round(f64::INFINITY), i64::MAX);
    assert_eq!(jmath::round(f64::NEG_INFINITY), i64::MIN);
}

/// The shared harness itself: FNV-1a 64 published vectors ("" and "a"), `str` appends `0x0A`
/// after the UTF-8 bytes, and xorshift64 is a fixed sequence from `SEED`.
#[test]
fn harness_vectors() {
    assert_eq!(Fnv64::new().finish(), 0xcbf2_9ce4_8422_2325);
    let mut h = Fnv64::new();
    h.bytes(b"a");
    assert_eq!(h.finish(), 0xaf63_dc4c_8601_ec8c);
    let mut h = Fnv64::new();
    h.str("a");
    assert_eq!(h.finish(), 0x089b_dc07_b544_e7b2);
    let mut h = Fnv64::new();
    h.str("é");
    assert_eq!(h.finish(), 0x5feb_2d1c_1dfb_0cb1);
    let (mut a, mut b) = (Fnv64::new(), Fnv64::new());
    a.f64(f64::NAN);
    b.f64(f64::from_bits(0xfff0_0000_0000_0001));
    assert_eq!(a.finish(), b.finish(), "all NaNs fold alike");
    let mut g = XorShift64::new(SEED);
    let first = g.next_u64();
    let mut s = SEED;
    s ^= s << 13;
    s ^= s >> 7;
    s ^= s << 17;
    assert_eq!(first, s);
    assert_ne!(g.next_u64(), first);
}
