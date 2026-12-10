//! `AlleleFrequencyCalculator.calculate` against GATK 4.6.2.0 on the explicit synthetic sites of
//! `scripts/oracle/hc-calling-fixtures.jsh` (`calling_syn_values.tsv`: ploidy 1-2, 2-9 alleles,
//! with and without `*`, from integer PLs; the whole 20,000-site stream is digested by
//! `tests/calling.rs`), plus the calculator's rules.

mod common;

use common::fixture;
use rgatk_hc::af_calculator::{calculate, default_pseudocounts, AfResult};
use rgatk_hc::gatk_math::gls_from_pls;
use rgatk_hc::variant::Allele;

fn parse_allele(s: &str) -> Allele {
    if s == "*" {
        Allele::span_del()
    } else if let Some(b) = s.strip_suffix('*') {
        Allele::create(b.as_bytes(), true).unwrap()
    } else {
        Allele::create(s.as_bytes(), false).unwrap()
    }
}

fn bits(d: f64) -> String {
    format!("{:016x}", common::java_bits(d))
}

fn alleles(s: &str) -> Vec<Allele> {
    s.split(',').map(parse_allele).collect()
}

#[test]
fn explicit_sites_match_gatk() {
    let mut n = 0;
    let mut with_star = 0;
    for line in fixture("calling_syn_values.tsv").lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let t: Vec<&str> = f[2].split(' ').collect();
        let ploidy: usize = t[0].parse().unwrap();
        let al = alleles(t[3]);
        assert_eq!(t[4], "P");
        let pls: Vec<i32> = t[5].split(',').map(|p| p.parse().unwrap()).collect();
        assert_eq!((t[6], t[7]), ("|", "AF"));
        let r = calculate(&gls_from_pls(&pls), &al, ploidy).unwrap();
        let got = format!(
            "{} {} {}",
            bits(r.log10_p_no_variant),
            r.log10_p_absent_per_alt
                .iter()
                .map(|&d| bits(d))
                .collect::<Vec<_>>()
                .join(","),
            r.mle_counts
                .iter()
                .map(|c| c.to_string())
                .collect::<Vec<_>>()
                .join(",")
        );
        assert_eq!(got, t[8..11].join(" "), "site {}", f[1]);
        n += 1;
        if al.iter().any(Allele::is_span_del) {
            with_star += 1;
        }
    }
    assert_eq!(n, 300);
    assert!(with_star > 50, "{with_star}");
}

#[test]
fn pseudocounts_are_gatks_defaults() {
    let (r, s, i) = default_pseudocounts();
    // 0.001 / Math.pow(0.01, 2), times 0.001 and 1/8000
    assert_eq!(r, 0.001 / rgatk_java::jmath::pow(0.01, 2.0));
    assert_eq!(s, 0.001 * r);
    assert_eq!(i, (1.0 / 8000.0) * r);
}

#[test]
fn biallelic_absent_is_no_variant() {
    let r = calculate(&gls_from_pls(&[300, 0, 400]), &alleles("A*,C"), 2).unwrap();
    assert_eq!(r.log10_p_absent_per_alt, [r.log10_p_no_variant]);
    assert_eq!(r.mle_counts, [1]);
    assert!(r.passes_threshold(0, 30.0));
    // a strong hom-ref site: monomorphic
    let r = calculate(&gls_from_pls(&[0, 300, 900]), &alleles("A*,C"), 2).unwrap();
    assert!(!r.passes_threshold(0, 30.0));
    assert_eq!(r.mle_counts, [0]);
}

#[test]
fn threshold_has_gatks_epsilon() {
    // passesThreshold: log10PAbsent + 1e-10 < 30 * -0.1 (= -3.0000000000000004)
    let t = 30.0 * -0.1;
    let at = |x: f64| AfResult {
        log10_p_no_variant: x,
        log10_p_absent_per_alt: vec![x],
        mle_counts: vec![1],
    };
    assert!(!at(t - 0.5e-10).passes_threshold(0, 30.0));
    assert!(at(t - 2e-10).passes_threshold(0, 30.0));
}

#[test]
fn span_del_counts_as_non_variant() {
    // only '*': every genotype of ref and '*' is non-variant, so log10PNoVariant is capped at 0
    let r = calculate(&gls_from_pls(&[900, 0, 900]), &alleles("A*,*"), 2).unwrap();
    assert_eq!(r.log10_p_no_variant, 0.0);
    // with '*' the per-allele absence is computed even for two alleles
    assert!(r.log10_p_absent_per_alt[0] < -3.0);
}

#[test]
fn errors() {
    assert!(calculate(&[0.0], &alleles("A*"), 2).is_err());
    assert!(calculate(&[0.0, -1.0], &alleles("A*,C"), 2).is_err());
}
