//! The activity math's cached constants are bit-identical to computing them afresh with the same
//! `jmath` / Commons Math calls, so caching cannot change any likelihood or posterior.
use rgatk_hc::gatk_math::{log10_count, log10_one_third, posterior_prior_term};
use rgatk_java::commons_math::{combinatorics::binomial_coefficient_log, gamma::log_gamma};
use rgatk_java::jmath;

#[test]
fn cached_constants_match_fresh_computation() {
    assert_eq!(log10_one_third().to_bits(), (-jmath::log10(3.0)).to_bits());
    let reference = 1e-3 / jmath::pow(0.01, 2.0);
    let snp = 1e-3 * reference;
    let log10_e = jmath::log10(std::f64::consts::E);
    for ploidy in 1..=12usize {
        for k in 0..=ploidy {
            assert_eq!(
                log10_count(k).to_bits(),
                jmath::log10(k as f64).to_bits(),
                "log10({k})"
            );
        }
        let p = ploidy as i32;
        for n in 0..=p {
            let fresh = (binomial_coefficient_log(p, n)
                + log_gamma(n as f64 + snp)
                + log_gamma((p - n) as f64 + reference))
                * log10_e;
            assert_eq!(
                posterior_prior_term(ploidy, n as usize).to_bits(),
                fresh.to_bits(),
                "ploidy {ploidy}, n {n}"
            );
        }
    }
    // Beyond any cache: still the same values.
    assert_eq!(log10_count(1000).to_bits(), jmath::log10(1000.0).to_bits());
    assert_eq!(
        posterior_prior_term(40, 3).to_bits(),
        ((binomial_coefficient_log(40, 3) + log_gamma(3.0 + snp) + log_gamma(37.0 + reference))
            * log10_e)
            .to_bits()
    );
}
