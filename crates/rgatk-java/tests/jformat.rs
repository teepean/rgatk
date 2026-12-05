//! `rgatk_java::jformat` against the oracle JVM (JDK 17.0.21 arm64, htsjdk 4.2.0 from the GATK
//! 4.6.2.0 jar), fixtures from `scripts/oracle/java-fixtures-hc.jsh` (section "Task 5: jformat").
//!
//! `jformat_values.tsv` columns: v_hex, Double.toString, %.2f, %.3f, %.3e, formatVCFDouble,
//! formatQualValue. `jformat_digests.tsv`: `category\tcount\tdigest`, Fnv64 over all seven strings
//! of every value of the category (the generators below are twins of the jsh ones).
//! `jformat_precision_digests.tsv` (jsh section "Plan 1b Task 6"): `category\tconversion\tcount\t
//! digest`, Fnv64 over the one string `String.format(Locale.US, conversion, v)` of every value, for
//! the conversions `%.0f`, `%.1f`, `%.4f` (ExcessHet) and `%.6f`.
mod common;

use common::{f64_hex, hex, special_doubles, u01, Fnv64, XorShift64, SEED};
use rgatk_java::jformat::{
    double_to_string, format_fixed, format_sci, vcf_format_double, vcf_format_qual,
};

/// The seven strings of one value, in fixture column order.
fn row(v: f64) -> [String; 7] {
    [
        hex(v),
        double_to_string(v),
        format_fixed(v, 2),
        format_fixed(v, 3),
        format_sci(v, 3),
        vcf_format_double(v),
        vcf_format_qual(v),
    ]
}

/// Fixture rows (header skipped): the value and its seven columns.
fn fixture_rows() -> Vec<(f64, Vec<String>)> {
    let text = common::fixture("jformat_values.tsv");
    let mut lines = text.lines();
    assert_eq!(
        lines.next(),
        Some("v_hex\tDouble.toString\t%.2f\t%.3f\t%.3e\tformatVCFDouble\tformatQualValue")
    );
    let rows: Vec<(f64, Vec<String>)> = lines
        .map(|l| {
            let p: Vec<String> = l.split('\t').map(str::to_owned).collect();
            assert_eq!(p.len(), 7, "{l}");
            (f64_hex(&p[0]), p)
        })
        .collect();
    assert!(rows.len() > 14_000, "only {} rows", rows.len());
    rows
}

/// Compares one fixture column against `f`; panics listing the first mismatches and their count.
fn check_column(col: usize, name: &str, f: impl Fn(f64) -> String) {
    let mut bad = Vec::new();
    let rows = fixture_rows();
    for (v, p) in &rows {
        let got = f(*v);
        if got != p[col] {
            bad.push(format!("{name}({}) = {got:?} want {:?}", p[0], p[col]));
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {} mismatches, first: {:#?}",
        bad.len(),
        rows.len(),
        &bad[..bad.len().min(10)]
    );
}

#[test]
fn double_to_string_matches_java() {
    check_column(1, "Double.toString", double_to_string);
}

#[test]
fn format_fixed_matches_java() {
    check_column(2, "%.2f", |v| format_fixed(v, 2));
    check_column(3, "%.3f", |v| format_fixed(v, 3));
}

#[test]
fn format_sci_matches_java() {
    check_column(4, "%.3e", |v| format_sci(v, 3));
}

#[test]
fn vcf_double_matches_htsjdk() {
    check_column(5, "formatVCFDouble", vcf_format_double);
}

#[test]
fn vcf_qual_matches_htsjdk() {
    check_column(6, "formatQualValue", vcf_format_qual);
}

/// Literal cases, Java values from `jformat_values.tsv`.
#[test]
fn literal_cases() {
    // The Java digit string of 1.005 is "1005" (not the binary value 1.00499999999999989...),
    // and rounding at the requested digit goes half up.
    assert_eq!(format_fixed(1.005, 2), "1.01");
    assert_eq!(format_fixed(-0.0, 2), "-0.00");
    assert_eq!(format_fixed(0.005, 2), "0.01");
    assert_eq!(format_fixed(9.995, 2), "10.00");
    assert_eq!(format_sci(-0.0, 3), "-0.000e+00");
    assert_eq!(format_sci(1e-5, 3), "1.000e-05");
    assert_eq!(vcf_format_double(9.9995e-5), "1.000e-04");
    assert_eq!(vcf_format_double(9.999999999999998e-21), "0.00");
    assert_eq!(vcf_format_double(-0.0), "0.00");
    assert_eq!(vcf_format_double(0.0099999), "1.000e-02");
    assert_eq!(vcf_format_double(0.01), "0.010");
    assert_eq!(vcf_format_qual(30.0), "30");
    assert_eq!(vcf_format_qual(-1e-20), "-0");
    assert_eq!(vcf_format_qual(f64::NAN), "NaN");
    assert_eq!(double_to_string(1e-20), "1.0E-20");
    assert_eq!(double_to_string(9.9995e-5), "9.9995E-5");
    assert_eq!(double_to_string(-0.0), "-0.0");
    // JDK <= 18 digit strings, not the shortest (1.0E23 / 4.9E-324 vs 5e-324).
    assert_eq!(double_to_string(1e23), "9.999999999999999E22");
    assert_eq!(double_to_string(f64::from_bits(1)), "4.9E-324");
    // Big-number path, non-strict high test (B + M == 10*S): rounds up to ...28E26, not ...278E26.
    assert_eq!(
        double_to_string(f64::from_bits(0x4560_0000_0061_f086)),
        "1.547425051312128E26"
    );
    assert_eq!(format_fixed(f64::NEG_INFINITY, 2), "-Infinity");
    assert_eq!(format_sci(f64::NAN, 3), "NaN");
}

/// The jsh `jfLiterals()`.
fn literals() -> Vec<f64> {
    vec![
        9.995,
        99.995,
        0.9995,
        9.9995e-5,
        0.0099999,
        0.01,
        1.0 - f64::from_bits(0x3CA0_0000_0000_0000), // 1 - 2^-53
        1e-20,
        1e-20f64.next_down(),
        -1e-20,
        1.005,
        -0.0,
        30.0,
        0.005,
        0.0005,
        0.995,
        -0.005,
        -9.995,
        1e-21,
        -1e-21,
        2.675,
        0.125,
        1e7,
        1e-3,
        100000.0,
        0.1,
        0.2,
        0.3,
    ]
}

/// The jsh `jfBigTies()`: values on the big-number path where B + M == 10*S exactly, so the
/// big-number stopping test (non-strict high test, unlike the long path's strict one) decides the
/// last digit.
fn big_ties() -> Vec<f64> {
    [
        0x4560_0000_0061_f086u64,
        0x4560_0000_0634_0e40,
        0x4560_0000_31db_ed33,
        0x4560_0001_0c23_47f2,
        0x4560_0003_e3bb_cbc4,
        0x4560_0019_34b3_a86b,
        0x4560_0060_4298_87ed,
        0x4560_0326_cd89_4301,
        0x4560_069e_fb36_2cda,
        0x4560_17f7_df96_be17,
        0x47b5_2d02_c7e1_4af6,
        0x47bd_a56a_4b08_35bf,
        0xc560_0000_0061_f086,
    ]
    .into_iter()
    .map(f64::from_bits)
    .collect()
}

/// The jsh `jfPow10()`: nextDown, value, nextUp of 1e-25..=1e25.
fn pow10() -> Vec<f64> {
    let mut a = Vec::new();
    for k in -25..=25 {
        let d: f64 = format!("1e{k}").parse().unwrap();
        a.extend([d.next_down(), d, d.next_up()]);
    }
    a
}

const TIES: usize = 600_006;

/// The jsh `jfTie(j)`.
fn tie(j: usize) -> f64 {
    let k = (j / 6) as f64;
    let a = k / 1000.0 + 0.0005;
    let b = k / 100.0 + 0.005;
    match j % 6 {
        0 => a,
        1 => a.next_up(),
        2 => a.next_down(),
        3 => b,
        4 => b.next_up(),
        _ => b.next_down(),
    }
}

/// The jsh `JF_RANGES` / `jfAnnot`.
const RANGES: [(f64, f64); 8] = [
    (0.0, 100000.0),
    (0.0, 40.0),
    (0.0, 300.0),
    (0.0, 20.0),
    (0.0, 70.0),
    (0.0, 1.0),
    (-20.0, 20.0),
    (0.0, 200.0),
];

fn annot(i: usize, g: &mut XorShift64) -> f64 {
    let (lo, hi) = RANGES[i % 8];
    lo + u01(g.next_u64()) * (hi - lo)
}

fn fold(f: &mut Fnv64, v: f64) {
    for s in row(v) {
        f.str(&s);
    }
}

fn digest_lines() -> Vec<(String, usize, u64)> {
    common::fixture("jformat_digests.tsv")
        .lines()
        .map(|l| {
            let p: Vec<&str> = l.split('\t').collect();
            assert_eq!(p.len(), 3, "{l}");
            (
                p[0].to_owned(),
                p[1].parse().unwrap(),
                u64::from_str_radix(p[2], 16).unwrap(),
            )
        })
        .collect()
}

fn digest_of(values: impl IntoIterator<Item = f64>) -> (usize, u64) {
    let mut f = Fnv64::new();
    let mut n = 0;
    for v in values {
        fold(&mut f, v);
        n += 1;
    }
    (n, f.finish())
}

/// Digests of the categories whose values are all explicit rows too (cheap in debug).
#[test]
fn explicit_digests_match_java() {
    let want = digest_lines();
    for (cat, vals) in [
        ("specials", special_doubles()),
        ("literals", literals()),
        ("bigties", big_ties()),
        ("pow10", pow10()),
    ] {
        let line = want.iter().find(|l| l.0 == cat).expect(cat);
        assert_eq!(digest_of(vals), (line.1, line.2), "{cat}");
    }
}

/// Every digest line: the explicit categories, all 600,006 tie values, and the first 50,000 and
/// 1,000,000 raw-bit and annotation-range values (2,000,000 generated values in all).
#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "about 2.6M values x 6 conversions; run with --release"
)]
fn digests_match_java() {
    let want = digest_lines();
    let mut got = Vec::new();
    for (cat, vals) in [
        ("specials", special_doubles()),
        ("literals", literals()),
        ("bigties", big_ties()),
        ("pow10", pow10()),
    ] {
        let (n, d) = digest_of(vals);
        got.push((cat.to_owned(), n, d));
    }
    let (n, d) = digest_of((0..TIES).map(tie));
    got.push(("ties".to_owned(), n, d));
    for cat in ["raw", "annot"] {
        let mut g = XorShift64::new(SEED);
        let mut f = Fnv64::new();
        for i in 0..1_000_000 {
            let v = if cat == "raw" {
                f64::from_bits(g.next_u64())
            } else {
                annot(i, &mut g)
            };
            fold(&mut f, v);
            if i + 1 == 50_000 {
                got.push((cat.to_owned(), 50_000, f.finish()));
            }
        }
        got.push((cat.to_owned(), 1_000_000, f.finish()));
    }
    let order = |v: &mut Vec<(String, usize, u64)>| v.sort();
    let mut want = want;
    order(&mut want);
    order(&mut got);
    assert_eq!(got, want);
}

/// One line of `jformat_precision_digests.tsv`: category, precision N of `%.Nf`, count, digest.
fn precision_digest_lines() -> Vec<(String, usize, usize, u64)> {
    let lines: Vec<_> = common::fixture("jformat_precision_digests.tsv")
        .lines()
        .map(|l| {
            let p: Vec<&str> = l.split('\t').collect();
            assert_eq!(p.len(), 4, "{l}");
            let n = p[1]
                .strip_prefix("%.")
                .and_then(|c| c.strip_suffix('f'))
                .unwrap_or_else(|| panic!("conversion {l}"));
            (
                p[0].to_owned(),
                n.parse().unwrap(),
                p[2].parse().unwrap(),
                u64::from_str_radix(p[3], 16).unwrap(),
            )
        })
        .collect();
    // 4 conversions x (4 explicit categories, ties, annot 50000, annot 1000000).
    assert_eq!(lines.len(), 28);
    lines
}

/// Fnv64 over `format_fixed(v, precision)` of every value.
fn precision_digest_of(values: impl IntoIterator<Item = f64>, precision: usize) -> (usize, u64) {
    let mut f = Fnv64::new();
    let mut n = 0;
    for v in values {
        f.str(&format_fixed(v, precision));
        n += 1;
    }
    (n, f.finish())
}

/// The first `n` values of the jsh annotation-range generator.
fn annot_values(n: usize) -> impl Iterator<Item = f64> {
    let mut g = XorShift64::new(SEED);
    (0..n).map(move |i| annot(i, &mut g))
}

/// Precision digests of the explicit categories and the first 50,000 annotation-range values
/// (cheap in debug).
#[test]
fn explicit_precision_digests_match_java() {
    let want = precision_digest_lines();
    for precision in [0, 1, 4, 6] {
        for (cat, vals) in [
            ("specials", special_doubles()),
            ("literals", literals()),
            ("bigties", big_ties()),
            ("pow10", pow10()),
        ] {
            let line = want
                .iter()
                .find(|l| l.0 == cat && l.1 == precision)
                .expect(cat);
            assert_eq!(
                precision_digest_of(vals, precision),
                (line.2, line.3),
                "{cat} %.{precision}f"
            );
        }
        let line = want
            .iter()
            .find(|l| l.0 == "annot" && l.1 == precision && l.2 == 50_000)
            .expect("annot 50000");
        assert_eq!(
            precision_digest_of(annot_values(50_000), precision),
            (line.2, line.3),
            "annot %.{precision}f"
        );
    }
}

/// Every precision digest line: the explicit categories, all 600,006 tie values and the first
/// 50,000 and 1,000,000 annotation-range values, for each of `%.0f`, `%.1f`, `%.4f`, `%.6f`.
#[test]
#[cfg_attr(
    debug_assertions,
    ignore = "about 1.6M values x 4 conversions; run with --release"
)]
fn precision_digests_match_java() {
    let mut want = precision_digest_lines();
    let mut got = Vec::new();
    for precision in [0, 1, 4, 6] {
        for (cat, vals) in [
            ("specials", special_doubles()),
            ("literals", literals()),
            ("bigties", big_ties()),
            ("pow10", pow10()),
        ] {
            let (n, d) = precision_digest_of(vals, precision);
            got.push((cat.to_owned(), precision, n, d));
        }
        let (n, d) = precision_digest_of((0..TIES).map(tie), precision);
        got.push(("ties".to_owned(), precision, n, d));
        let mut f = Fnv64::new();
        for (i, v) in annot_values(1_000_000).enumerate() {
            f.str(&format_fixed(v, precision));
            if i + 1 == 50_000 {
                got.push(("annot".to_owned(), precision, 50_000, f.finish()));
            }
        }
        got.push(("annot".to_owned(), precision, 1_000_000, f.finish()));
    }
    want.sort();
    got.sort();
    assert_eq!(got, want);
}

/// `%.0f`, `%.1f`, `%.4f`, `%.6f` literal cases (black-box JDK 17.0.21 `String.format(Locale.US, ..)`).
#[test]
fn precision_literal_cases() {
    // (v, %.0f, %.1f, %.4f, %.6f)
    let cases: [(f64, &str, &str, &str, &str); 14] = [
        (0.5, "1", "0.5", "0.5000", "0.500000"),
        (2.5, "3", "2.5", "2.5000", "2.500000"),
        (-0.5, "-1", "-0.5", "-0.5000", "-0.500000"),
        (-0.0, "-0", "-0.0", "-0.0000", "-0.000000"),
        (0.05, "0", "0.1", "0.0500", "0.050000"),
        (0.45, "0", "0.5", "0.4500", "0.450000"),
        (99.95, "100", "100.0", "99.9500", "99.950000"),
        (5e-5, "0", "0.0", "0.0001", "0.000050"),
        (5e-7, "0", "0.0", "0.0000", "0.000001"),
        (1.00005, "1", "1.0", "1.0001", "1.000050"),
        (0.49999999999999994, "0", "0.5", "0.5000", "0.500000"),
        (123.456789, "123", "123.5", "123.4568", "123.456789"),
        (-1e-300, "-0", "-0.0", "-0.0000", "-0.000000"),
        (
            1e23,
            "99999999999999990000000",
            "99999999999999990000000.0",
            "99999999999999990000000.0000",
            "99999999999999990000000.000000",
        ),
    ];
    for (v, p0, p1, p4, p6) in cases {
        assert_eq!(format_fixed(v, 0), p0, "%.0f {v:e}");
        assert_eq!(format_fixed(v, 1), p1, "%.1f {v:e}");
        assert_eq!(format_fixed(v, 4), p4, "%.4f {v:e}");
        assert_eq!(format_fixed(v, 6), p6, "%.6f {v:e}");
    }
}

/// Power-of-two significands, where the error bound is halved (`double-to-string.md` section 5.2);
/// the fixture categories above do not distinguish this rule. Black-box JDK 17.0.21 values.
#[test]
fn power_of_two_literal_cases() {
    for (bits, to_string, sci) in [
        (0x0000_0000_0000_0020u64, "1.58E-322", "1.580e-322"),
        (0x0000_0000_0000_0080, "6.32E-322", "6.320e-322"),
        (0x0000_0000_0000_0800, "1.0118E-320", "1.012e-320"),
        (0x0000_0000_0400_0000, "3.31561842E-316", "3.316e-316"),
        (0x3cb0_0000_0000_0000, "2.220446049250313E-16", "2.220e-16"),
        (0x7fe0_0000_0000_0000, "8.98846567431158E307", "8.988e+307"),
    ] {
        let v = f64::from_bits(bits);
        assert_eq!(double_to_string(v), to_string, "{bits:016x}");
        assert_eq!(format_sci(v, 3), sci, "{bits:016x}");
    }
}
