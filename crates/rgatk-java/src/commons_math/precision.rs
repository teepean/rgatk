// Ported from Apache Commons Math 3.5 `util/Precision.java`,
// Copyright 2001-2015 The Apache Software Foundation, licensed under the Apache License 2.0
// (see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `org.apache.commons.math3.util.Precision`'s `double` comparisons (Commons Math 3.5). Line
//! numbers refer to `util/Precision.java` of the 3.5 source.

use super::fast_math;

/// `Precision.equals(double, double)` (lines 268-270): [`equals_ulps`] with `max_ulps` 1, so
/// equal or adjacent doubles compare equal (and +0.0 equals -0.0); NaN is never equal.
pub fn equals(x: f64, y: f64) -> bool {
    equals_ulps(x, y, 1)
}

/// `Precision.equals(double, double, double)` (lines 296-298): within 1 ulp, or
/// `FastMath.abs(y - x) <= eps`.
pub fn equals_eps(x: f64, y: f64, eps: f64) -> bool {
    equals_ulps(x, y, 1) || fast_math::abs(y - x) <= eps
}

/// `Precision.equals(double, double, int)` (lines 359-390): equal within `max_ulps`
/// representable numbers, NaN never equal. The `long` arithmetic wraps as Java's does
/// (`FastMath.abs(Long.MIN_VALUE)` stays negative).
pub fn equals_ulps(x: f64, y: f64, max_ulps: i32) -> bool {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn one_ulp_pins() {
        let x = 0.988f64;
        let up = f64::from_bits(x.to_bits() + 1);
        let up2 = f64::from_bits(x.to_bits() + 2);
        assert!(equals(x, x) && equals(x, up) && equals(up, x));
        assert!(!equals(x, up2));
        assert!(equals(0.0, -0.0) && equals(-0.0, 0.0));
        assert!(equals(f64::from_bits(1), -0.0));
        assert!(!equals(f64::from_bits(1), f64::from_bits(1 | (1 << 63))));
        assert!(!equals(f64::NAN, f64::NAN));
        assert!(equals(f64::INFINITY, f64::INFINITY));
        assert!(equals(f64::MAX, f64::INFINITY));
        assert!(equals_ulps(x, up2, 2) && !equals_ulps(x, up, 0));
        assert!(equals_eps(1.0, 1.1, 0.2) && !equals_eps(1.0, 1.3, 0.2));
        assert!(!equals_eps(f64::NAN, 1.0, f64::INFINITY));
    }
}
