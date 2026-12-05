// Ported from Apache Commons Math 3.5 `util/CombinatoricsUtils.java`, `util/ArithmeticUtils.java`,
// Copyright 2001-2015 The Apache Software Foundation, licensed under the Apache License 2.0
// (see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `org.apache.commons.math3.util.CombinatoricsUtils` (Commons Math 3.5): `factorialLog`,
//! `binomialCoefficient`, `binomialCoefficientDouble` and `binomialCoefficientLog`, with the
//! `ArithmeticUtils.gcd`/`mulAndCheck` they use. Line numbers refer to
//! `util/CombinatoricsUtils.java` and `util/ArithmeticUtils.java` of the 3.5 source. Java
//! exceptions are panics whose message starts with the Java exception's simple class name.

// The Java loops keep their separate `i` counters.
#![allow(clippy::explicit_counter_loop)]

use super::fast_math;

/// `CombinatoricsUtils.FACTORIALS` (lines 35-42): n! for n = 0..=20.
const FACTORIALS: [i64; 21] = [
    1,
    1,
    2,
    6,
    24,
    120,
    720,
    5040,
    40320,
    362880,
    3628800,
    39916800,
    479001600,
    6227020800,
    87178291200,
    1307674368000,
    20922789888000,
    355687428096000,
    6402373705728000,
    121645100408832000,
    2432902008176640000,
];

/// `CombinatoricsUtils.checkBinomial` (lines 450-461).
fn check_binomial(n: i32, k: i32) {
    if n < k {
        panic!(
            "NumberIsTooLargeException: must have n >= k for binomial coefficient (n, k), got k = {k}, n = {n}"
        );
    }
    if n < 0 {
        panic!(
            "NotPositiveException: must have n >= 0 for binomial coefficient (n, k), got n = {n}"
        );
    }
}

/// `CombinatoricsUtils.binomialCoefficient` (lines 77-131): exact "n choose k" as a `long`.
pub fn binomial_coefficient(n: i32, k: i32) -> i64 {
    check_binomial(n, k);
    if (n == k) || (k == 0) {
        return 1;
    }
    if (k == 1) || (k == n - 1) {
        return n as i64;
    }
    // Use symmetry for large k.
    if k > n / 2 {
        return binomial_coefficient(n, n - k);
    }

    // (n choose k) == ((n-k+1)*...*n) / (1*...*k) == (n-1 choose k-1) * n / k
    let mut result: i64 = 1;
    if n <= 61 {
        // For n <= 61, the naive implementation cannot overflow.
        let mut i = n - k + 1;
        for j in 1..=k {
            result = result * i as i64 / j as i64;
            i += 1;
        }
    } else if n <= 66 {
        // For n > 61 but n <= 66, the result cannot overflow, but we must take care not to
        // overflow intermediate values: filter out the gcd, d, so j/d and i/d are integer.
        let mut i = n - k + 1;
        for j in 1..=k {
            let d = gcd(i, j) as i64;
            result = (result / (j as i64 / d)) * (i as i64 / d);
            i += 1;
        }
    } else {
        // For n > 66, a result overflow might occur, so we check the multiplication, taking care
        // to not overflow unnecessary.
        let mut i = n - k + 1;
        for j in 1..=k {
            let d = gcd(i, j) as i64;
            result = mul_and_check(result / (j as i64 / d), i as i64 / d);
            i += 1;
        }
    }
    result
}

/// `CombinatoricsUtils.binomialCoefficientDouble` (lines 158-180).
pub fn binomial_coefficient_double(n: i32, k: i32) -> f64 {
    check_binomial(n, k);
    if (n == k) || (k == 0) {
        return 1.0;
    }
    if (k == 1) || (k == n - 1) {
        return n as f64;
    }
    if k > n / 2 {
        return binomial_coefficient_double(n, n - k);
    }
    if n < 67 {
        return binomial_coefficient(n, k) as f64;
    }

    let mut result = 1.0;
    for i in 1..=k {
        result *= (n - k + i) as f64 / i as f64;
    }

    fast_math::floor(result + 0.5)
}

/// `CombinatoricsUtils.binomialCoefficientLog` (lines 203-249): log of "n choose k".
pub fn binomial_coefficient_log(n: i32, k: i32) -> f64 {
    check_binomial(n, k);
    if (n == k) || (k == 0) {
        return 0.0;
    }
    if (k == 1) || (k == n - 1) {
        return fast_math::log(n as f64);
    }

    // For values small enough to do exact integer computation, return the log of the exact
    // value.
    if n < 67 {
        return fast_math::log(binomial_coefficient(n, k) as f64);
    }

    // Return the log of binomialCoefficientDouble for values that will not overflow
    // binomialCoefficientDouble.
    if n < 1030 {
        return fast_math::log(binomial_coefficient_double(n, k));
    }

    if k > n / 2 {
        return binomial_coefficient_log(n, n - k);
    }

    // Sum logs for values that could overflow.
    let mut log_sum = 0.0;

    // n!/(n-k)!
    for i in (n - k + 1)..=n {
        log_sum += fast_math::log(i as f64);
    }

    // Divide by k!
    for i in 2..=k {
        log_sum -= fast_math::log(i as f64);
    }

    log_sum
}

/// `CombinatoricsUtils.factorialLog` (lines 317-330): log(n!).
pub fn factorial_log(n: i32) -> f64 {
    if n < 0 {
        panic!("NotPositiveException: must have n >= 0 for n!, got n = {n}");
    }
    if n < 21 {
        return fast_math::log(FACTORIALS[n as usize] as f64);
    }
    let mut log_sum = 0.0;
    for i in 2..=n {
        log_sum += fast_math::log(i as f64);
    }
    log_sum
}

/// `ArithmeticUtils.gcd(int, int)` (`ArithmeticUtils.java` lines 254-309) for the positive
/// arguments `binomialCoefficient` passes (i >= 1, j >= 1): its zero and negative branches do
/// nothing then, and it returns `gcdPositive(p, q)`.
fn gcd(p: i32, q: i32) -> i32 {
    debug_assert!(p > 0 && q > 0);
    gcd_positive(p, q)
}

/// `ArithmeticUtils.gcdPositive` (`ArithmeticUtils.java` lines 331-362): Stein's binary gcd.
fn gcd_positive(mut a: i32, mut b: i32) -> i32 {
    if a == 0 {
        return b;
    } else if b == 0 {
        return a;
    }

    // Make "a" and "b" odd, keeping track of common power of 2.
    let a_twos = a.trailing_zeros();
    a >>= a_twos;
    let b_twos = b.trailing_zeros();
    b >>= b_twos;
    let shift = a_twos.min(b_twos);

    // "a" becomes the absolute difference of the current values, "b" the minimum.
    while a != b {
        let delta = a - b;
        b = a.min(b);
        a = delta.abs();

        // Remove any power of 2 in "a" ("b" is guaranteed to be odd).
        a >>= a.trailing_zeros();
    }

    // Recover the common power of 2.
    a << shift
}

/// `ArithmeticUtils.mulAndCheck(long, long)` (`ArithmeticUtils.java` lines 548-590).
fn mul_and_check(a: i64, b: i64) -> i64 {
    if a > b {
        // Use symmetry to reduce boundary cases.
        return mul_and_check(b, a);
    }
    let overflow = || -> ! { panic!("MathArithmeticException: arithmetic exception") };
    if a < 0 {
        if b < 0 {
            // Check for positive overflow with negative a, negative b.
            if a >= i64::MAX / b {
                a * b
            } else {
                overflow()
            }
        } else if b > 0 {
            // Check for negative overflow with negative a, positive b.
            if i64::MIN / b <= a {
                a * b
            } else {
                overflow()
            }
        } else {
            0
        }
    } else if a > 0 {
        // Check for positive overflow with positive a, positive b.
        if a <= i64::MAX / b {
            a * b
        } else {
            overflow()
        }
    } else {
        0
    }
}
