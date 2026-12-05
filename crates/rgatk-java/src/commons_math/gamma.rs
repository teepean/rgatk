// Ported from Apache Commons Math 3.5 `special/Gamma.java`, `util/ContinuedFraction.java`, `util/Precision.java`,
// Copyright 2001-2015 The Apache Software Foundation, licensed under the Apache License 2.0
// (see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `org.apache.commons.math3.special.Gamma` (Commons Math 3.5), with the `ContinuedFraction`
//! and `Precision.equals` it uses. Line numbers refer to `special/Gamma.java`,
//! `util/ContinuedFraction.java` and `util/Precision.java` of the 3.5 source. Java exceptions are
//! panics whose message starts with the Java exception's simple class name.

// The Java decimal constants are kept verbatim.
#![allow(
    clippy::excessive_precision,
    clippy::unreadable_literal,
    clippy::approx_constant
)]

use super::fast_math;
use std::sync::LazyLock;

/// `Gamma.GAMMA` (line 58): the Euler-Mascheroni constant.
pub const GAMMA: f64 = 0.577215664901532860606512090082;

/// `Gamma.LANCZOS_G` (line 65).
pub const LANCZOS_G: f64 = 607.0 / 128.0;

/// `DEFAULT_EPSILON` (line 68): `10e-15`, the epsilon of the two-argument
/// `regularizedGammaP/Q` overloads (which also pass `Integer.MAX_VALUE` iterations).
const DEFAULT_EPSILON: f64 = 10e-15;

/// `LANCZOS` (lines 71-87): Lanczos coefficients.
const LANCZOS: [f64; 15] = [
    0.99999999999999709182,
    57.156235665862923517,
    -59.597960355475491248,
    14.136097974741747174,
    -0.49191381609762019978,
    0.33994649984811888699e-4,
    0.46523628927048575665e-4,
    -0.98374475304879564677e-4,
    0.15808870322491248884e-3,
    -0.21026444172410488319e-3,
    0.21743961811521264320e-3,
    -0.16431810653676389022e-3,
    0.84418223983852743293e-4,
    -0.26190838401581408670e-4,
    0.36899182659531622704e-5,
];

/// `HALF_LOG_2_PI` (line 90): `0.5 * FastMath.log(2.0 * FastMath.PI)`, computed at class init.
static HALF_LOG_2_PI: LazyLock<f64> = LazyLock::new(|| 0.5 * fast_math::log(2.0 * fast_math::PI));

/// `SQRT_TWO_PI` (line 93).
const SQRT_TWO_PI: f64 = 2.506628274631000502;

/// `C_LIMIT`, `S_LIMIT` (lines 97, 100): limits for switching algorithm in digamma.
const C_LIMIT: f64 = 49.0;
const S_LIMIT: f64 = 1e-5;

// The constants of invGamma1pm1 (lines 108-213), from NSWC Library of Mathematics Subroutines
// DGAM1.
const INV_GAMMA1P_M1_A0: f64 = 0.611609510448141581788E-08;
const INV_GAMMA1P_M1_A1: f64 = 0.624730830116465516210E-08;
const INV_GAMMA1P_M1_B1: f64 = 0.203610414066806987300E+00;
const INV_GAMMA1P_M1_B2: f64 = 0.266205348428949217746E-01;
const INV_GAMMA1P_M1_B3: f64 = 0.493944979382446875238E-03;
const INV_GAMMA1P_M1_B4: f64 = -0.851419432440314906588E-05;
const INV_GAMMA1P_M1_B5: f64 = -0.643045481779353022248E-05;
const INV_GAMMA1P_M1_B6: f64 = 0.992641840672773722196E-06;
const INV_GAMMA1P_M1_B7: f64 = -0.607761895722825260739E-07;
const INV_GAMMA1P_M1_B8: f64 = 0.195755836614639731882E-09;
const INV_GAMMA1P_M1_P0: f64 = 0.6116095104481415817861E-08;
const INV_GAMMA1P_M1_P1: f64 = 0.6871674113067198736152E-08;
const INV_GAMMA1P_M1_P2: f64 = 0.6820161668496170657918E-09;
const INV_GAMMA1P_M1_P3: f64 = 0.4686843322948848031080E-10;
const INV_GAMMA1P_M1_P4: f64 = 0.1572833027710446286995E-11;
const INV_GAMMA1P_M1_P5: f64 = -0.1249441572276366213222E-12;
const INV_GAMMA1P_M1_P6: f64 = 0.4343529937408594255178E-14;
const INV_GAMMA1P_M1_Q1: f64 = 0.3056961078365221025009E+00;
const INV_GAMMA1P_M1_Q2: f64 = 0.5464213086042296536016E-01;
const INV_GAMMA1P_M1_Q3: f64 = 0.4956830093825887312020E-02;
const INV_GAMMA1P_M1_Q4: f64 = 0.2692369466186361192876E-03;
const INV_GAMMA1P_M1_C: f64 = -0.422784335098467139393487909917598E+00;
const INV_GAMMA1P_M1_C0: f64 = 0.577215664901532860606512090082402E+00;
const INV_GAMMA1P_M1_C1: f64 = -0.655878071520253881077019515145390E+00;
const INV_GAMMA1P_M1_C2: f64 = -0.420026350340952355290039348754298E-01;
const INV_GAMMA1P_M1_C3: f64 = 0.166538611382291489501700795102105E+00;
const INV_GAMMA1P_M1_C4: f64 = -0.421977345555443367482083012891874E-01;
const INV_GAMMA1P_M1_C5: f64 = -0.962197152787697356211492167234820E-02;
const INV_GAMMA1P_M1_C6: f64 = 0.721894324666309954239501034044657E-02;
const INV_GAMMA1P_M1_C7: f64 = -0.116516759185906511211397108401839E-02;
const INV_GAMMA1P_M1_C8: f64 = -0.215241674114950972815729963053648E-03;
const INV_GAMMA1P_M1_C9: f64 = 0.128050282388116186153198626328164E-03;
const INV_GAMMA1P_M1_C10: f64 = -0.201348547807882386556893914210218E-04;
const INV_GAMMA1P_M1_C11: f64 = -0.125049348214267065734535947383309E-05;
const INV_GAMMA1P_M1_C12: f64 = 0.113302723198169588237412962033074E-05;
const INV_GAMMA1P_M1_C13: f64 = -0.205633841697760710345015413002057E-06;

/// `Gamma.logGamma` (lines 243-267): log of Gamma(x) for x > 0, NaN otherwise.
pub fn log_gamma(x: f64) -> f64 {
    if x.is_nan() || (x <= 0.0) {
        f64::NAN
    } else if x < 0.5 {
        log_gamma1p(x) - fast_math::log(x)
    } else if x <= 2.5 {
        log_gamma1p((x - 0.5) - 0.5)
    } else if x <= 8.0 {
        let n = fast_math::floor(x - 1.5) as i32;
        let mut prod = 1.0;
        for i in 1..=n {
            prod *= x - i as f64;
        }
        log_gamma1p(x - (n + 1) as f64) + fast_math::log(prod)
    } else {
        let sum = lanczos(x);
        let tmp = x + LANCZOS_G + 0.5;
        ((x + 0.5) * fast_math::log(tmp)) - tmp + *HALF_LOG_2_PI + fast_math::log(sum / x)
    }
}

/// `Gamma.regularizedGammaP(double, double)` (lines 277-279): epsilon `10e-15`, at most
/// `Integer.MAX_VALUE` iterations.
pub fn regularized_gamma_p(a: f64, x: f64) -> f64 {
    regularized_gamma_p_with(a, x, DEFAULT_EPSILON, i32::MAX)
}

/// `Gamma.regularizedGammaP(double, double, double, int)` (lines 309-348): P(a, x) by its
/// series, or `1 - Q(a, x)` when x >= a + 1.
pub fn regularized_gamma_p_with(a: f64, x: f64, epsilon: f64, max_iterations: i32) -> f64 {
    if a.is_nan() || x.is_nan() || (a <= 0.0) || (x < 0.0) {
        f64::NAN
    } else if x == 0.0 {
        0.0
    } else if x >= a + 1.0 {
        // Use regularizedGammaQ because it should converge faster in this case.
        1.0 - regularized_gamma_q_with(a, x, epsilon, max_iterations)
    } else {
        // Calculate series.
        let mut n = 0.0; // current element index
        let mut an = 1.0 / a; // n-th element in the series
        let mut sum = an; // partial sum
        while fast_math::abs(an / sum) > epsilon && n < max_iterations as f64 && sum < f64::INFINITY
        {
            // Compute next element in the series.
            n += 1.0;
            an *= x / (a + n);

            // Update partial sum.
            sum += an;
        }
        if n >= max_iterations as f64 {
            panic!("MaxCountExceededException: illegal state: maximal count ({max_iterations}) exceeded");
        } else if sum.is_infinite() {
            1.0
        } else {
            fast_math::exp(-x + (a * fast_math::log(x)) - log_gamma(a)) * sum
        }
    }
}

/// `Gamma.regularizedGammaQ(double, double)` (lines 358-360): epsilon `10e-15`, at most
/// `Integer.MAX_VALUE` iterations.
pub fn regularized_gamma_q(a: f64, x: f64) -> f64 {
    regularized_gamma_q_with(a, x, DEFAULT_EPSILON, i32::MAX)
}

/// `Gamma.regularizedGammaQ(double, double, double, int)` (lines 387-421): Q(a, x) by its
/// continued fraction, or `1 - P(a, x)` when x < a + 1.
pub fn regularized_gamma_q_with(a: f64, x: f64, epsilon: f64, max_iterations: i32) -> f64 {
    if a.is_nan() || x.is_nan() || (a <= 0.0) || (x < 0.0) {
        f64::NAN
    } else if x == 0.0 {
        1.0
    } else if x < a + 1.0 {
        // Use regularizedGammaP because it should converge faster in this case.
        1.0 - regularized_gamma_p_with(a, x, epsilon, max_iterations)
    } else {
        // Create continued fraction: getA(n, x) = ((2.0 * n) + 1.0) - a + x,
        // getB(n, x) = n * (a - n).
        let cf = continued_fraction_evaluate(
            |n, x| ((2.0 * n as f64) + 1.0) - a + x,
            |n, _| n as f64 * (a - n as f64),
            x,
            epsilon,
            max_iterations,
        );
        let ret = 1.0 / cf;
        fast_math::exp(-x + (a * fast_math::log(x)) - log_gamma(a)) * ret
    }
}

/// `Gamma.digamma` (lines 444-461). Java recurses `digamma(x + 1) - 1 / x` until x is in
/// (0, 1e-5] or >= 49; this evaluates the same chain iteratively, subtracting in the same order.
/// Where Java's recursion cannot end (x NaN, -inf, or so negative that `x + 1 == x`) it throws
/// `StackOverflowError`; so does this port, and also past 10,000,000 steps (Java's stack gives
/// out long before that; its exact depth depends on the JVM's thread stack size).
pub fn digamma(x: f64) -> f64 {
    let mut chain: Vec<f64> = Vec::new();
    let mut x = x;
    let base = loop {
        if x > 0.0 && x <= S_LIMIT {
            // Use method 5 from Bernardo AS103, accurate to O(x).
            break -GAMMA - 1.0 / x;
        }

        if x >= C_LIMIT {
            // Use method 4 (accurate to O(1/x^8)).
            let inv = 1.0 / (x * x);
            //            1       1        1         1
            // log(x) -  --- - ------ + ------- - -------
            //           2 x   12 x^2   120 x^4   252 x^6
            break fast_math::log(x)
                - 0.5 / x
                - inv * ((1.0 / 12.0) + inv * (1.0 / 120.0 - inv / 252.0));
        }

        let next = x + 1.0;
        if next.is_nan() || next <= x || chain.len() >= 10_000_000 {
            panic!("StackOverflowError: Gamma.digamma({x}) recursion does not terminate");
        }
        chain.push(x);
        x = next;
    };
    chain.iter().rev().fold(base, |acc, &xi| acc - 1.0 / xi)
}

/// `Gamma.lanczos` (lines 511-517): the Lanczos approximation sum.
pub fn lanczos(x: f64) -> f64 {
    let mut sum = 0.0;
    for i in (1..LANCZOS.len()).rev() {
        sum += LANCZOS[i] / (x + i as f64);
    }
    sum + LANCZOS[0]
}

/// `Gamma.invGamma1pm1` (lines 531-611): 1 / Gamma(1 + x) - 1 for -0.5 <= x <= 1.5.
pub fn inv_gamma1pm1(x: f64) -> f64 {
    if x < -0.5 {
        panic!("NumberIsTooSmallException: {x} is smaller than the minimum (-0.5)");
    }
    if x > 1.5 {
        panic!("NumberIsTooLargeException: {x} is larger than the maximum (1.5)");
    }

    let t = if x <= 0.5 { x } else { (x - 0.5) - 0.5 };
    if t < 0.0 {
        let a = INV_GAMMA1P_M1_A0 + t * INV_GAMMA1P_M1_A1;
        let mut b = INV_GAMMA1P_M1_B8;
        b = INV_GAMMA1P_M1_B7 + t * b;
        b = INV_GAMMA1P_M1_B6 + t * b;
        b = INV_GAMMA1P_M1_B5 + t * b;
        b = INV_GAMMA1P_M1_B4 + t * b;
        b = INV_GAMMA1P_M1_B3 + t * b;
        b = INV_GAMMA1P_M1_B2 + t * b;
        b = INV_GAMMA1P_M1_B1 + t * b;
        b = 1.0 + t * b;

        let mut c = INV_GAMMA1P_M1_C13 + t * (a / b);
        c = INV_GAMMA1P_M1_C12 + t * c;
        c = INV_GAMMA1P_M1_C11 + t * c;
        c = INV_GAMMA1P_M1_C10 + t * c;
        c = INV_GAMMA1P_M1_C9 + t * c;
        c = INV_GAMMA1P_M1_C8 + t * c;
        c = INV_GAMMA1P_M1_C7 + t * c;
        c = INV_GAMMA1P_M1_C6 + t * c;
        c = INV_GAMMA1P_M1_C5 + t * c;
        c = INV_GAMMA1P_M1_C4 + t * c;
        c = INV_GAMMA1P_M1_C3 + t * c;
        c = INV_GAMMA1P_M1_C2 + t * c;
        c = INV_GAMMA1P_M1_C1 + t * c;
        c = INV_GAMMA1P_M1_C + t * c;
        if x > 0.5 {
            t * c / x
        } else {
            x * ((c + 0.5) + 0.5)
        }
    } else {
        let mut p = INV_GAMMA1P_M1_P6;
        p = INV_GAMMA1P_M1_P5 + t * p;
        p = INV_GAMMA1P_M1_P4 + t * p;
        p = INV_GAMMA1P_M1_P3 + t * p;
        p = INV_GAMMA1P_M1_P2 + t * p;
        p = INV_GAMMA1P_M1_P1 + t * p;
        p = INV_GAMMA1P_M1_P0 + t * p;

        let mut q = INV_GAMMA1P_M1_Q4;
        q = INV_GAMMA1P_M1_Q3 + t * q;
        q = INV_GAMMA1P_M1_Q2 + t * q;
        q = INV_GAMMA1P_M1_Q1 + t * q;
        q = 1.0 + t * q;

        let mut c = INV_GAMMA1P_M1_C13 + (p / q) * t;
        c = INV_GAMMA1P_M1_C12 + t * c;
        c = INV_GAMMA1P_M1_C11 + t * c;
        c = INV_GAMMA1P_M1_C10 + t * c;
        c = INV_GAMMA1P_M1_C9 + t * c;
        c = INV_GAMMA1P_M1_C8 + t * c;
        c = INV_GAMMA1P_M1_C7 + t * c;
        c = INV_GAMMA1P_M1_C6 + t * c;
        c = INV_GAMMA1P_M1_C5 + t * c;
        c = INV_GAMMA1P_M1_C4 + t * c;
        c = INV_GAMMA1P_M1_C3 + t * c;
        c = INV_GAMMA1P_M1_C2 + t * c;
        c = INV_GAMMA1P_M1_C1 + t * c;
        c = INV_GAMMA1P_M1_C0 + t * c;

        if x > 0.5 {
            (t / x) * ((c - 0.5) - 0.5)
        } else {
            x * c
        }
    }
}

/// `Gamma.logGamma1p` (lines 624-635): log Gamma(1 + x) for -0.5 <= x <= 1.5.
pub fn log_gamma1p(x: f64) -> f64 {
    if x < -0.5 {
        panic!("NumberIsTooSmallException: {x} is smaller than the minimum (-0.5)");
    }
    if x > 1.5 {
        panic!("NumberIsTooLargeException: {x} is larger than the maximum (1.5)");
    }

    -fast_math::log1p(inv_gamma1pm1(x))
}

/// `Gamma.gamma` (lines 647-709): Gamma(x); NaN at non-positive integers.
pub fn gamma(x: f64) -> f64 {
    if (x == fast_math::rint(x)) && (x <= 0.0) {
        return f64::NAN;
    }

    let abs_x = fast_math::abs(x);
    if abs_x <= 20.0 {
        if x >= 1.0 {
            // From the recurrence relation Gamma(x) = (x - 1) * ... * (x - n) * Gamma(x - n),
            // then Gamma(t) = 1 / [1 + invGamma1pm1(t - 1)], where t = x - n.
            let mut prod = 1.0;
            let mut t = x;
            while t > 2.5 {
                t -= 1.0;
                prod *= t;
            }
            prod / (1.0 + inv_gamma1pm1(t - 1.0))
        } else {
            // From the recurrence relation Gamma(x) = Gamma(x + n + 1) / [x * (x + 1) * ... *
            // (x + n)], then Gamma(x + n + 1) = 1 / [1 + invGamma1pm1(x + n)].
            let mut prod = x;
            let mut t = x;
            while t < -0.5 {
                t += 1.0;
                prod *= t;
            }
            1.0 / (prod * (1.0 + inv_gamma1pm1(t)))
        }
    } else {
        let y = abs_x + LANCZOS_G + 0.5;
        let gamma_abs =
            SQRT_TWO_PI / x * fast_math::pow(y, abs_x + 0.5) * fast_math::exp(-y) * lanczos(abs_x);
        if x > 0.0 {
            gamma_abs
        } else {
            // From the reflection formula Gamma(x) * Gamma(1 - x) * sin(pi * x) = pi, and the
            // recurrence relation Gamma(1 - x) = -x * Gamma(-x).
            -fast_math::PI / (x * fast_math::sin(fast_math::PI * x) * gamma_abs)
        }
    }
}

/// `ContinuedFraction.evaluate(double, double, int)` (`ContinuedFraction.java` lines 122-179),
/// modified Lentz's method, with `getA`/`getB` passed as closures.
fn continued_fraction_evaluate(
    get_a: impl Fn(i32, f64) -> f64,
    get_b: impl Fn(i32, f64) -> f64,
    x: f64,
    epsilon: f64,
    max_iterations: i32,
) -> f64 {
    let small = 1e-50;
    let mut h_prev = get_a(0, x);

    // Use the value of small as epsilon criteria for zero checks.
    if precision_equals_eps(h_prev, 0.0, small) {
        h_prev = small;
    }

    let mut n = 1;
    let mut d_prev = 0.0;
    let mut c_prev = h_prev;
    let mut h_n = h_prev;

    while n < max_iterations {
        let a = get_a(n, x);
        let b = get_b(n, x);

        let mut d_n = a + b * d_prev;
        if precision_equals_eps(d_n, 0.0, small) {
            d_n = small;
        }
        let mut c_n = a + b / c_prev;
        if precision_equals_eps(c_n, 0.0, small) {
            c_n = small;
        }

        d_n = 1.0 / d_n;
        let delta_n = c_n * d_n;
        h_n = h_prev * delta_n;

        if h_n.is_infinite() {
            panic!("ConvergenceException: Continued fraction convergents diverged to +/- infinity for value {x}");
        }
        if h_n.is_nan() {
            panic!("ConvergenceException: Continued fraction diverged to NaN for value {x}");
        }

        if fast_math::abs(delta_n - 1.0) < epsilon {
            break;
        }

        d_prev = d_n;
        c_prev = c_n;
        h_prev = h_n;
        n += 1;
    }

    if n >= max_iterations {
        panic!("MaxCountExceededException: Continued fraction convergents failed to converge (in less than {max_iterations} iterations) for value {x}");
    }

    h_n
}

/// `Precision.equals(double, double, double)` (`Precision.java` lines 296-298).
fn precision_equals_eps(x: f64, y: f64, eps: f64) -> bool {
    precision_equals_ulps(x, y, 1) || fast_math::abs(y - x) <= eps
}

/// `Precision.equals(double, double, int)` (`Precision.java` lines 359-390): equal within
/// `max_ulps` representable numbers, NaN never equal.
fn precision_equals_ulps(x: f64, y: f64, max_ulps: i32) -> bool {
    const SGN_MASK: i64 = i64::MIN;
    const POSITIVE_ZERO_DOUBLE_BITS: i64 = 0;
    const NEGATIVE_ZERO_DOUBLE_BITS: i64 = i64::MIN;
    let x_int = x.to_bits() as i64;
    let y_int = y.to_bits() as i64;
    let max_ulps = max_ulps as i64;

    let is_equal = if ((x_int ^ y_int) & SGN_MASK) == 0 {
        // Number have same sign, there is no risk of overflow.
        x_int.wrapping_sub(y_int).wrapping_abs() <= max_ulps
    } else {
        // Number have opposite signs, take care of overflow.
        let (delta_plus, delta_minus) = if x_int < y_int {
            (
                y_int.wrapping_sub(POSITIVE_ZERO_DOUBLE_BITS),
                x_int.wrapping_sub(NEGATIVE_ZERO_DOUBLE_BITS),
            )
        } else {
            (
                x_int.wrapping_sub(POSITIVE_ZERO_DOUBLE_BITS),
                y_int.wrapping_sub(NEGATIVE_ZERO_DOUBLE_BITS),
            )
        };

        if delta_plus > max_ulps {
            false
        } else {
            delta_minus <= max_ulps.wrapping_sub(delta_plus)
        }
    };

    is_equal && !x.is_nan() && !y.is_nan()
}
