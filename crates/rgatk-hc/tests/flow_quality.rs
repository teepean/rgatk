//! `rgatk_hc::gatk_math`'s flow-mode quality and log-likelihood-ratio math against GATK 4.6.2.0:
//! `tests/data/flow_quality.tsv`, written by `scripts/oracle/hc-flow-fixtures.jsh` (section
//! "quality"). Doubles are compared by raw bits, NaN folded by `common::java_bits`.

mod common;

use common::{f64_hex, fixture, java_bits};
use rgatk_hc::gatk_math::{
    bound_qual, error_prob_to_qual, fast_bernoulli_entropy, log1mexp, log_likelihood_ratio,
    QUAL_TO_ERROR_PROB, QUAL_TO_LOG_PROB,
};
use rgatk_java::jmath;

/// The rows of `flow_quality.tsv` whose first column is `section`, split on tabs.
fn rows(section: &str) -> Vec<Vec<String>> {
    fixture("flow_quality.tsv")
        .lines()
        .filter(|l| l.split('\t').next() == Some(section))
        .map(|l| l.split('\t').skip(1).map(str::to_string).collect())
        .collect()
}

#[test]
fn quality_tables_match_gatk() {
    for (section, table) in [
        ("qualToErrorProb", &*QUAL_TO_ERROR_PROB),
        ("qualToLogProb", &*QUAL_TO_LOG_PROB),
    ] {
        let rows = rows(section);
        assert_eq!(rows.len(), 94, "{section} rows");
        for (q, row) in rows.iter().enumerate() {
            assert_eq!(row[0], q.to_string(), "{section} row order");
            let want = f64_hex(&row[1]);
            assert_eq!(
                java_bits(table[q]),
                java_bits(want),
                "{section}[{q}] = {:016x} want {}",
                java_bits(table[q]),
                row[1]
            );
        }
    }
}

#[test]
fn error_prob_to_qual_matches_gatk() {
    let rows = rows("errorProbToQual");
    assert!(rows.len() >= 65, "only {} errorProbToQual rows", rows.len());
    for row in &rows {
        let p = f64_hex(&row[0]);
        match (row[1].as_str(), error_prob_to_qual(p)) {
            ("EXC", Err(_)) => {}
            ("EXC", Ok(q)) => panic!("errorProbToQual({}) = {q}, GATK throws", row[0]),
            (want, Ok(q)) => assert_eq!(q.to_string(), want, "errorProbToQual({})", row[0]),
            (want, Err(e)) => panic!("errorProbToQual({}) = Err({e}), want {want}", row[0]),
        }
    }
    // The plan's pins: +Inf phred saturates to 93; 0.001 is Q30; NaN fails GATK's validateArg.
    assert_eq!(error_prob_to_qual(0.0).unwrap(), 93);
    assert_eq!(error_prob_to_qual(0.001).unwrap(), 30);
    let err = error_prob_to_qual(f64::NAN).unwrap_err();
    assert!(
        err.to_string()
            .contains("errorRate must be good probability but got NaN"),
        "{err}"
    );
    // QualityUtils.boundQual: max(min(q, maxQual & 0xff), 1).
    assert_eq!(bound_qual(i32::MAX, 93), 93);
    assert_eq!(bound_qual(i32::MIN, 93), 1);
    assert_eq!(bound_qual(0, 93), 1);
    assert_eq!(bound_qual(40, 93), 40);
    assert_eq!(bound_qual(300, 255), 255);
}

#[test]
fn llr_matches_gatk() {
    let rows = rows("logLikelihoodRatio");
    assert_eq!(rows.len(), 41 * 41 * 6, "logLikelihoodRatio rows");
    let mut bad = Vec::new();
    for row in &rows {
        let (r, a): (i32, i32) = (row[0].parse().unwrap(), row[1].parse().unwrap());
        let p = f64_hex(&row[2]);
        let got = log_likelihood_ratio(r, a, p)
            .map(|v| format!("{:016x}", java_bits(v)))
            .unwrap_or_else(|_| "EXC".to_string());
        let want = if row[3] == "EXC" {
            "EXC".to_string()
        } else {
            format!("{:016x}", java_bits(f64_hex(&row[3])))
        };
        if got != want {
            bad.push(format!("llr({r}, {a}, {}) = {got} want {want}", row[2]));
        }
    }
    assert!(
        bad.is_empty(),
        "{} mismatches, first: {:?}",
        bad.len(),
        &bad[..bad.len().min(5)]
    );
}

/// `NaturalLogUtils.log1mexp`: NaN above 0, -inf at 0, `log(-expm1(a))` for
/// `Math.log(0.5) <= a < 0` (the qual 1..3 entries of `qualToLogProb`) and `log1p(-exp(a))` below.
#[test]
fn log1mexp_takes_expm1_below_ln_half() {
    let factor = -jmath::log(10.0) / 10.0;
    let threshold = jmath::log(0.5);
    for q in 1..=3u8 {
        let a = f64::from(q) * factor;
        assert!(a >= threshold, "q = {q} takes the expm1 branch");
        let want = jmath::log(-jmath::expm1(a));
        assert_eq!(log1mexp(a).to_bits(), want.to_bits(), "log1mexp(q = {q})");
        assert_eq!(QUAL_TO_LOG_PROB[q as usize].to_bits(), want.to_bits());
    }
    let a4 = 4.0 * factor;
    assert!(a4 < threshold, "q = 4 takes the log1p branch");
    let want4 = jmath::log1p(-jmath::exp(a4));
    assert_eq!(log1mexp(a4).to_bits(), want4.to_bits());
    // The branch point itself takes expm1 (`a < threshold` is false).
    assert_eq!(
        log1mexp(threshold).to_bits(),
        jmath::log(-jmath::expm1(threshold)).to_bits()
    );
    assert!(log1mexp(1e-300).is_nan());
    assert!(log1mexp(f64::NAN).is_nan());
    assert_eq!(log1mexp(0.0), f64::NEG_INFINITY);
    assert_eq!(log1mexp(-0.0), f64::NEG_INFINITY);
    assert_eq!(log1mexp(f64::NEG_INFINITY).to_bits(), (-0.0f64).to_bits());
}

/// `MathUtils.fastBernoulliEntropy`: `p(1-p)(11 + 33 p(1-p)) / (2 + 20 p(1-p))`, 0 at both ends.
#[test]
fn fast_bernoulli_entropy_pins() {
    assert_eq!(fast_bernoulli_entropy(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(fast_bernoulli_entropy(1.0).to_bits(), 0.0f64.to_bits());
    let product: f64 = 0.5 * (1.0 - 0.5);
    let want = product * (11.0 + 33.0 * product) / (2.0 + 20.0 * product);
    assert_eq!(fast_bernoulli_entropy(0.5).to_bits(), want.to_bits());
}
