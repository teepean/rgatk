// Ported from Apache Commons Math 3.5 `distribution/HypergeometricDistribution.java`, `distribution/SaddlePointExpansion.java`, `distribution/NormalDistribution.java`,
// Copyright 2001-2015 The Apache Software Foundation, licensed under the Apache License 2.0
// (see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `org.apache.commons.math3.distribution` (Commons Math 3.5): `HypergeometricDistribution`
//! (`logProbability`, through the package-private `SaddlePointExpansion`) and
//! `NormalDistribution` (`cumulativeProbability` and its own `inverseCumulativeProbability`).
//! Neither method touches the distributions' random generator, so none is kept. Line numbers
//! refer to the 3.5 source files named on each item. Java exceptions are panics whose message
//! starts with the Java exception's simple class name.

// The Java decimal constants are kept verbatim.
#![allow(clippy::excessive_precision, clippy::unreadable_literal)]

use super::{erf, fast_math, gamma};
use std::sync::LazyLock;

/// `MathUtils.TWO_PI` (`util/MathUtils.java` line 41): `2 * FastMath.PI`.
const TWO_PI: f64 = 2.0 * fast_math::PI;

/// A hypergeometric distribution (`HypergeometricDistribution.java`).
#[derive(Clone, Copy, Debug)]
pub struct HypergeometricDistribution {
    number_of_successes: i32,
    population_size: i32,
    sample_size: i32,
}

impl HypergeometricDistribution {
    /// `HypergeometricDistribution(int, int, int)` (lines 67-117, through the `RandomGenerator`
    /// overload, whose generator `logProbability` never uses).
    pub fn new(population_size: i32, number_of_successes: i32, sample_size: i32) -> Self {
        if population_size <= 0 {
            panic!("NotStrictlyPositiveException: population size ({population_size})");
        }
        if number_of_successes < 0 {
            panic!("NotPositiveException: number of successes ({number_of_successes})");
        }
        if sample_size < 0 {
            panic!("NotPositiveException: number of samples ({sample_size})");
        }

        if number_of_successes > population_size {
            panic!(
                "NumberIsTooLargeException: number of successes ({number_of_successes}) must be less than or equal to population size ({population_size})"
            );
        }
        if sample_size > population_size {
            panic!(
                "NumberIsTooLargeException: sample size ({sample_size}) must be less than or equal to population size ({population_size})"
            );
        }

        HypergeometricDistribution {
            number_of_successes,
            population_size,
            sample_size,
        }
    }

    /// `getDomain(n, m, k)` (lines 144-198): `[max(0, m - (n - k)), min(k, m)]`.
    fn domain(&self) -> (i32, i32) {
        let (n, m, k) = (
            self.population_size,
            self.number_of_successes,
            self.sample_size,
        );
        (0.max(m.wrapping_sub(n.wrapping_sub(k))), k.min(m))
    }

    /// `HypergeometricDistribution.logProbability(int)` (lines 207-228).
    pub fn log_probability(&self, x: i32) -> f64 {
        let (lo, hi) = self.domain();
        if x < lo || x > hi {
            f64::NEG_INFINITY
        } else {
            let p = self.sample_size as f64 / self.population_size as f64;
            let q = self.population_size.wrapping_sub(self.sample_size) as f64
                / self.population_size as f64;
            let p1 = log_binomial_probability(x, self.number_of_successes, p, q);
            let p2 = log_binomial_probability(
                self.sample_size.wrapping_sub(x),
                self.population_size.wrapping_sub(self.number_of_successes),
                p,
                q,
            );
            let p3 = log_binomial_probability(self.sample_size, self.population_size, p, q);
            p1 + p2 - p3
        }
    }
}

/// `SaddlePointExpansion.HALF_LOG_2_PI` (`SaddlePointExpansion.java` line 48):
/// `0.5 * FastMath.log(MathUtils.TWO_PI)`.
static HALF_LOG_2_PI: LazyLock<f64> = LazyLock::new(|| 0.5 * fast_math::log(TWO_PI));

/// `SaddlePointExpansion.EXACT_STIRLING_ERRORS` (`SaddlePointExpansion.java` lines 51-82):
/// exact Stirling expansion error for z = 0, 0.5, ..., 15.
const EXACT_STIRLING_ERRORS: [f64; 31] = [
    0.0,                           // 0.0
    0.1534264097200273452913848,   // 0.5
    0.0810614667953272582196702,   // 1.0
    0.0548141210519176538961390,   // 1.5
    0.0413406959554092940938221,   // 2.0
    0.03316287351993628748511048,  // 2.5
    0.02767792568499833914878929,  // 3.0
    0.02374616365629749597132920,  // 3.5
    0.02079067210376509311152277,  // 4.0
    0.01848845053267318523077934,  // 4.5
    0.01664469118982119216319487,  // 5.0
    0.01513497322191737887351255,  // 5.5
    0.01387612882307074799874573,  // 6.0
    0.01281046524292022692424986,  // 6.5
    0.01189670994589177009505572,  // 7.0
    0.01110455975820691732662991,  // 7.5
    0.010411265261972096497478567, // 8.0
    0.009799416126158803298389475, // 8.5
    0.009255462182712732917728637, // 9.0
    0.008768700134139385462952823, // 9.5
    0.008330563433362871256469318, // 10.0
    0.007934114564314020547248100, // 10.5
    0.007573675487951840794972024, // 11.0
    0.007244554301320383179543912, // 11.5
    0.006942840107209529865664152, // 12.0
    0.006665247032707682442354394, // 12.5
    0.006408994188004207068439631, // 13.0
    0.006171712263039457647532867, // 13.5
    0.005951370112758847735624416, // 14.0
    0.005746216513010115682023589, // 14.5
    0.005554733551962801371038690, // 15.0
];

/// `SaddlePointExpansion.getStirlingError` (`SaddlePointExpansion.java` lines 106-126): the
/// error of Stirling's series at z.
fn get_stirling_error(z: f64) -> f64 {
    if z < 15.0 {
        let z2 = 2.0 * z;
        if fast_math::floor(z2) == z2 {
            EXACT_STIRLING_ERRORS[z2 as i32 as usize]
        } else {
            gamma::log_gamma(z + 1.0) - (z + 0.5) * fast_math::log(z) + z - *HALF_LOG_2_PI
        }
    } else {
        let z2 = z * z;
        (0.083333333333333333333
            - (0.00277777777777777777778
                - (0.00079365079365079365079365
                    - (0.000595238095238095238095238 - 0.0008417508417508417508417508 / z2) / z2)
                    / z2)
                / z2)
            / z
    }
}

/// `SaddlePointExpansion.getDeviancePart` (`SaddlePointExpansion.java` lines 144-165): the
/// deviance term `x log(x / mu) + mu - x`, by its series when x is close to mu.
fn get_deviance_part(x: f64, mu: f64) -> f64 {
    if fast_math::abs(x - mu) < 0.1 * (x + mu) {
        let d = x - mu;
        let mut v = d / (x + mu);
        let mut s1 = v * d;
        let mut s = f64::NAN;
        let mut ej = 2.0 * x * v;
        v *= v;
        let mut j: i32 = 1;
        while s1 != s {
            s = s1;
            ej *= v;
            s1 = s + ej / ((j * 2) + 1) as f64;
            j += 1;
        }
        s1
    } else {
        x * fast_math::log(x / mu) + mu - x
    }
}

/// `SaddlePointExpansion.logBinomialProbability` (`SaddlePointExpansion.java` lines 177-199):
/// log of the binomial probability mass at x for n trials, success probability p, q = 1 - p.
fn log_binomial_probability(x: i32, n: i32, p: f64, q: f64) -> f64 {
    let (xf, nf) = (x as f64, n as f64);
    if x == 0 {
        if p < 0.1 {
            -get_deviance_part(nf, nf * q) - nf * p
        } else {
            nf * fast_math::log(q)
        }
    } else if x == n {
        if q < 0.1 {
            -get_deviance_part(nf, nf * p) - nf * q
        } else {
            nf * fast_math::log(p)
        }
    } else {
        let n_minus_x = n.wrapping_sub(x) as f64;
        let ret = get_stirling_error(nf)
            - get_stirling_error(xf)
            - get_stirling_error(n_minus_x)
            - get_deviance_part(xf, nf * p)
            - get_deviance_part(n_minus_x, nf * q);
        let f = (TWO_PI * xf * n_minus_x) / nf;
        -0.5 * fast_math::log(f) + ret
    }
}

/// `NormalDistribution.SQRT2` (`NormalDistribution.java` line 44): `FastMath.sqrt(2.0)`.
fn sqrt2() -> f64 {
    fast_math::sqrt(2.0)
}

/// A normal distribution (`NormalDistribution.java`).
#[derive(Clone, Copy, Debug)]
pub struct NormalDistribution {
    mean: f64,
    standard_deviation: f64,
}

impl NormalDistribution {
    /// `NormalDistribution(double, double)` (lines 83-149, through the `RandomGenerator`
    /// overload; neither the generator nor the solver accuracy is used by the methods kept).
    pub fn new(mean: f64, sd: f64) -> Self {
        if sd <= 0.0 {
            panic!("NotStrictlyPositiveException: standard deviation ({sd})");
        }
        NormalDistribution {
            mean,
            standard_deviation: sd,
        }
    }

    /// `NormalDistribution.cumulativeProbability(double)` (lines 189-195): via `Erf.erf`; 0 or 1
    /// beyond 40 standard deviations.
    pub fn cumulative_probability(&self, x: f64) -> f64 {
        let dev = x - self.mean;
        if fast_math::abs(dev) > 40.0 * self.standard_deviation {
            return if dev < 0.0 { 0.0 } else { 1.0 };
        }
        0.5 * (1.0 + erf::erf(dev / (self.standard_deviation * sqrt2())))
    }

    /// `NormalDistribution.inverseCumulativeProbability(double)` (lines 200-206): 3.5's own
    /// override via `Erf.erfInv`.
    #[allow(clippy::manual_range_contains)] // kept as the Java test (NaN passes it)
    pub fn inverse_cumulative_probability(&self, p: f64) -> f64 {
        if p < 0.0 || p > 1.0 {
            panic!("OutOfRangeException: {p} out of [0, 1] range");
        }
        self.mean + self.standard_deviation * sqrt2() * erf::erf_inv(2.0 * p - 1.0)
    }
}
