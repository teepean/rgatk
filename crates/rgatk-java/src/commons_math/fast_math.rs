// Ported from Apache Commons Math 3.5 `org/apache/commons/math3/util/FastMath.java`,
// Copyright 2001-2015 The Apache Software Foundation, licensed under the Apache License 2.0
// (see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `org.apache.commons.math3.util.FastMath` (Commons Math 3.5): the methods the ported
//! `Gamma`, `Erf`, `CombinatoricsUtils` and distribution routines call, bit-identical to the
//! Java. Line numbers refer to `util/FastMath.java` of the 3.5 source.
//!
//! Transliteration rules: Java `long` arithmetic that can wrap is done with `wrapping_*` on
//! `u64`/`i64` (`>>>` is a `u64` shift); `(int)`/`(long)` casts of doubles are Rust `as` casts
//! (both saturate and send NaN to 0); operations keep the Java order and parenthesisation, and
//! `x != x` is spelled `x.is_nan()`.

// The Java decimal constants are kept verbatim; the `a + tmp - tmp` splitting idioms are kept as
// written.
#![allow(
    clippy::excessive_precision,
    clippy::approx_constant,
    clippy::unreadable_literal,
    clippy::needless_range_loop
)]

use super::fast_math_literal_arrays as lit;
use tables::*;

/// `FastMath.PI` (line 84): `105414357.0 / 33554432.0 + 1.984187159361080883e-9`.
pub const PI: f64 = 105414357.0 / 33554432.0 + 1.984187159361080883e-9;

/// `EXP_INT_TABLE_MAX_INDEX` (line 90): index of exp(0) in the integer exponential table.
const EXP_INT_TABLE_MAX_INDEX: i32 = 750;
/// `LN_2_A`, `LN_2_B` (lines 111, 114).
const LN_2_A: f64 = 0.693147063255310059;
const LN_2_B: f64 = 1.17304635250823482e-7;
/// `HEX_40000000` (line 307) as it enters double arithmetic (`0x40000000L` promoted).
const HEX_40000000: f64 = 1073741824.0;
/// `MASK_NON_SIGN_LONG` (line 316).
const MASK_NON_SIGN_LONG: u64 = 0x7fff_ffff_ffff_ffff;
/// `TWO_POWER_52`, `TWO_POWER_53` (lines 319, 321).
const TWO_POWER_52: f64 = 4503599627370496.0;
const TWO_POWER_53: f64 = 2.0 * TWO_POWER_52;
/// `F_1_3`, `F_1_2` (lines 324, 354).
const F_1_3: f64 = 1.0 / 3.0;
const F_1_2: f64 = 1.0 / 2.0;

/// The tables `FastMath` uses: the literal arrays it loads from `FastMathLiteralArrays`
/// (`RECOMPUTE_TABLES_AT_RUNTIME` is `false`, line 108) and the ones it declares itself. Public
/// only so `tests/commons_math.rs` can compare them with the JVM's.
#[doc(hidden)]
pub mod tables {
    pub use super::lit::{
        EXP_FRAC_TABLE_A, EXP_FRAC_TABLE_B, EXP_INT_TABLE_A, EXP_INT_TABLE_B, LN_MANT,
    };

    /// `LN_QUICK_COEF` (lines 117-127): log coefficients for 0.99 < x < 1.01.
    pub const LN_QUICK_COEF: [[f64; 2]; 9] = [
        [1.0, 5.669184079525E-24],
        [-0.25, -0.25],
        [0.3333333134651184, 1.986821492305628E-8],
        [-0.25, -6.663542893624021E-14],
        [0.19999998807907104, 1.1921056801463227E-8],
        [-0.1666666567325592, -7.800414592973399E-9],
        [0.1428571343421936, 5.650007086920087E-9],
        [-0.12502530217170715, -7.44321345601866E-11],
        [0.11113807559013367, 9.219544613762692E-9],
    ];

    /// `LN_HI_PREC_COEF` (lines 130-137): log coefficients for 1.0 < x < 1.0 + 2^-10.
    pub const LN_HI_PREC_COEF: [[f64; 2]; 6] = [
        [1.0, -6.032174644509064E-23],
        [-0.25, -0.25],
        [0.3333333134651184, 1.9868161777724352E-8],
        [-0.2499999701976776, -2.957007209750105E-8],
        [0.19999954104423523, 1.5830993332061267E-10],
        [-0.16624879837036133, -2.6033824355191673E-8],
    ];

    /// `SINE_TABLE_A` (lines 143-159).
    pub const SINE_TABLE_A: [f64; 14] = [
        0.0,
        0.1246747374534607,
        0.24740394949913025,
        0.366272509098053,
        0.4794255495071411,
        0.5850973129272461,
        0.6816387176513672,
        0.7675435543060303,
        0.8414709568023682,
        0.902267575263977,
        0.9489846229553223,
        0.9808930158615112,
        0.9974949359893799,
        0.9985313415527344,
    ];

    /// `SINE_TABLE_B` (lines 162-178).
    pub const SINE_TABLE_B: [f64; 14] = [
        0.0,
        -4.068233003401932E-9,
        9.755392680573412E-9,
        1.9987994582857286E-8,
        -1.0902938113007961E-8,
        -3.9986783938944604E-8,
        4.23719669792332E-8,
        -5.207000323380292E-8,
        2.800552834259E-8,
        1.883511811213715E-8,
        -3.5997360512765566E-9,
        4.116164446561962E-8,
        5.0614674548127384E-8,
        -1.0129027912496858E-9,
    ];

    /// `COSINE_TABLE_A` (lines 181-197).
    pub const COSINE_TABLE_A: [f64; 14] = [
        1.0,
        0.9921976327896118,
        0.9689123630523682,
        0.9305076599121094,
        0.8775825500488281,
        0.8109631538391113,
        0.7316888570785522,
        0.6409968137741089,
        0.5403022766113281,
        0.4311765432357788,
        0.3153223395347595,
        0.19454771280288696,
        0.07073719799518585,
        -0.05417713522911072,
    ];

    /// `COSINE_TABLE_B` (lines 200-216).
    pub const COSINE_TABLE_B: [f64; 14] = [
        0.0,
        3.4439717236742845E-8,
        5.865827662008209E-8,
        -3.7999795083850525E-8,
        1.184154459111628E-8,
        -3.43338934259355E-8,
        1.1795268640216787E-8,
        4.438921624363781E-8,
        2.925681159240093E-8,
        -2.6437112632041807E-8,
        2.2860509143963117E-8,
        -4.813899778443457E-9,
        3.6725170580355583E-9,
        2.0217439756338078E-10,
    ];

    /// `RECIP_2PI` (lines 258-276): bits of 1/(2*pi); Java builds each entry as
    /// `(hi << 32) | lo` from two 32-bit halves, written here as the combined 64-bit value.
    pub const RECIP_2PI: [u64; 18] = [
        0x28be60db_9391054a,
        0x7f09d5f4_7d4d3770,
        0x36d8a566_4f10e410,
        0x7f9458ea_f7aef158,
        0x6dc91b8e_909374b8,
        0x01924bba_82746487,
        0x3f877ac7_2c4a69cf,
        0xba208d7d_4baed121,
        0x3a671c09_ad17df90,
        0x4e64758e_60d4ce7d,
        0x272117e2_ef7e4a0e,
        0xc7fe25ff_f7816603,
        0xfbcbc462_d6829b47,
        0xdb4d9fb3_c9f2c26d,
        0xd3d18fd9_a797fa8b,
        0x5d49eeb1_faf97c5e,
        0xcf41ce7d_e294a4ba,
        0x9afed7ec_00000000,
    ];

    /// `PI_O_4_BITS` (lines 279-281): bits of pi/4.
    pub const PI_O_4_BITS: [u64; 2] = [0xc90fdaa2_2168c234, 0xc4c6628b_80dc1cd1];

    /// `EIGHTHS` (line 287).
    pub const EIGHTHS: [f64; 14] = [
        0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0, 1.125, 1.25, 1.375, 1.5, 1.625,
    ];
}

/// `FastMath.sqrt` (lines 386-388): delegates to `Math.sqrt` (IEEE, correctly rounded).
pub fn sqrt(a: f64) -> f64 {
    a.sqrt()
}

/// `FastMath.abs(double)` (lines 3046-3048): clears the sign bit.
pub fn abs(x: f64) -> f64 {
    f64::from_bits(MASK_NON_SIGN_LONG & x.to_bits())
}

/// `FastMath.exp(double)` (lines 856-858): `exp(x, 0.0, null)`.
pub fn exp(x: f64) -> f64 {
    exp_hp(x, 0.0, None)
}

/// `FastMath.exp(double, double, double[])` (lines 867-978): table lookup of exp(floor(x)) and
/// exp(k/1024), then a Remez polynomial; `extra` carries extra input bits from `pow`, `hi_prec`
/// receives the result split in two.
fn exp_hp(x: f64, extra: f64, mut hi_prec: Option<&mut [f64; 2]>) -> f64 {
    let mut int_val = x as i32;

    if x < 0.0 {
        if x < -746.0 {
            if let Some(h) = hi_prec {
                h[0] = 0.0;
                h[1] = 0.0;
            }
            return 0.0;
        }

        if int_val < -709 {
            // This will produce a subnormal output.
            let result =
                exp_hp(x + 40.19140625, extra, hi_prec.as_deref_mut()) / 285040095144011776.0;
            if let Some(h) = hi_prec {
                h[0] /= 285040095144011776.0;
                h[1] /= 285040095144011776.0;
            }
            return result;
        }

        if int_val == -709 {
            // exp(1.494140625) is nearly a machine number...
            let result =
                exp_hp(x + 1.494140625, extra, hi_prec.as_deref_mut()) / 4.455505956692756620;
            if let Some(h) = hi_prec {
                h[0] /= 4.455505956692756620;
                h[1] /= 4.455505956692756620;
            }
            return result;
        }

        int_val -= 1;
    } else if int_val > 709 {
        if let Some(h) = hi_prec {
            h[0] = f64::INFINITY;
            h[1] = 0.0;
        }
        return f64::INFINITY;
    }

    let idx = (EXP_INT_TABLE_MAX_INDEX + int_val) as usize;
    let int_part_a = lit::EXP_INT_TABLE_A[idx];
    let int_part_b = lit::EXP_INT_TABLE_B[idx];

    let int_frac = ((x - int_val as f64) * 1024.0) as i32;
    let frac_part_a = lit::EXP_FRAC_TABLE_A[int_frac as usize];
    let frac_part_b = lit::EXP_FRAC_TABLE_B[int_frac as usize];

    let epsilon = x - (int_val as f64 + int_frac as f64 / 1024.0);

    let mut z = 0.04168701738764507;
    z = z * epsilon + 0.1666666505023083;
    z = z * epsilon + 0.5000000000042687;
    z = z * epsilon + 1.0;
    z = z * epsilon + -3.940510424527919E-20;

    let temp_a = int_part_a * frac_part_a;
    let temp_b = int_part_a * frac_part_b + int_part_b * frac_part_a + int_part_b * frac_part_b;

    let temp_c = temp_b + temp_a;
    let result = if extra != 0.0 {
        temp_c * extra * z + temp_c * extra + temp_c * z + temp_b + temp_a
    } else {
        temp_c * z + temp_b + temp_a
    };

    if let Some(h) = hi_prec {
        h[0] = temp_a;
        h[1] = temp_c * extra * z + temp_c * extra + temp_c * z + temp_b;
    }

    result
}

/// `FastMath.log(double)` (lines 1141-1143): `log(x, null)`.
pub fn log(x: f64) -> f64 {
    log_hp(x, None)
}

/// Java's `y = a; split it` step: `tmp = a * HEX_40000000; ya = a + tmp - tmp; yb = a - ya + b`.
#[inline]
fn split_sum(aa: f64, ab: f64) -> (f64, f64) {
    let tmp = aa * HEX_40000000;
    let ya = aa + tmp - tmp;
    let yb = aa - ya + ab;
    (ya, yb)
}

/// The Remez polynomial loop shared by both log branches: `y = coef[last]`, then for each lower
/// coefficient `y = y * x` (split) and `y = y + coef[i]` (split); returns the final `y`.
#[inline]
fn log_poly(coef: &[[f64; 2]], xa: f64, xb: f64) -> (f64, f64) {
    let last = coef[coef.len() - 1];
    let (mut ya, mut yb) = (last[0], last[1]);
    for i in (0..coef.len() - 1).rev() {
        // Multiply a = y * x, split, so now y = a.
        let aa = ya * xa;
        let ab = ya * xb + yb * xa + yb * xb;
        (ya, yb) = split_sum(aa, ab);
        // Add a = y + coef[i], split y = a.
        let aa = ya + coef[i][0];
        let ab = yb + coef[i][1];
        (ya, yb) = split_sum(aa, ab);
    }
    (ya, yb)
}

/// `FastMath.log(double, double[])` (lines 1151-1371): natural log via the `LN_MANT` table and a
/// Remez polynomial; a straight polynomial for x in (0.99, 1.01) when no `hi_prec` is wanted.
fn log_hp(x: f64, hi_prec: Option<&mut [f64; 2]>) -> f64 {
    if x == 0.0 {
        // Handle special case of +0/-0.
        return f64::NEG_INFINITY;
    }
    let mut bits = x.to_bits() as i64;

    // Handle special cases of negative input, and NaN.
    if (bits < 0 || x.is_nan()) && x != 0.0 {
        if let Some(h) = hi_prec {
            h[0] = f64::NAN;
        }
        return f64::NAN;
    }

    // Handle special cases of Positive infinity.
    if x == f64::INFINITY {
        if let Some(h) = hi_prec {
            h[0] = f64::INFINITY;
        }
        return f64::INFINITY;
    }

    // Extract the exponent.
    let mut exp = (bits >> 52) as i32 - 1023;

    if (bits & 0x7ff0_0000_0000_0000) == 0 {
        // Subnormal! (x == 0 was handled above; Java repeats the check here.)
        bits <<= 1;
        while (bits & 0x0010_0000_0000_0000) == 0 {
            exp -= 1;
            bits <<= 1;
        }
    }

    if (exp == -1 || exp == 0) && x < 1.01 && x > 0.99 && hi_prec.is_none() {
        // The normal method doesn't work well in the range [0.99, 1.01], so do a straight
        // polynomial expansion in higher precision. Compute x - 1.0 and split it (Java also
        // computes `xb = xa - x + 1.0` here and overwrites it unused).
        let xa = x - 1.0;
        let tmp = xa * HEX_40000000;
        let aa = xa + tmp - tmp;
        let ab = xa - aa;
        let (xa, xb) = (aa, ab);

        let (ya, yb) = log_poly(&LN_QUICK_COEF, xa, xb);

        // Multiply a = y * x, split, so now y = a.
        let aa = ya * xa;
        let ab = ya * xb + yb * xa + yb * xb;
        let (ya, yb) = split_sum(aa, ab);

        return ya + yb;
    }

    // lnm is a log of a number in the range of 1.0 - 2.0, so 0 <= lnm < ln(2).
    let lnm = lit::LN_MANT[((bits & 0x000f_fc00_0000_0000) >> 42) as usize];

    let epsilon =
        (bits & 0x3ff_ffff_ffff) as f64 / (TWO_POWER_52 + (bits & 0x000f_fc00_0000_0000) as f64);

    let lnza;
    let mut lnzb = 0.0;

    if hi_prec.is_some() {
        // Split epsilon -> x.
        let tmp = epsilon * HEX_40000000;
        let aa = epsilon + tmp - tmp;
        let ab = epsilon - aa;
        let xa = aa;
        let mut xb = ab;

        // Need a more accurate epsilon, so adjust the division.
        let numer = (bits & 0x3ff_ffff_ffff) as f64;
        let denom = TWO_POWER_52 + (bits & 0x000f_fc00_0000_0000) as f64;
        let aa = numer - xa * denom - xb * denom;
        xb += aa / denom;

        // Remez polynomial evaluation.
        let (ya, yb) = log_poly(&LN_HI_PREC_COEF, xa, xb);

        // Multiply a = y * x.
        let aa = ya * xa;
        let ab = ya * xb + yb * xa + yb * xb;

        // Split, so now lnz = a.
        lnza = aa + ab;
        lnzb = -(lnza - aa - ab);
    } else {
        // High precision not required. Eval Remez polynomial using standard double precision.
        let mut z = -0.16624882440418567;
        z = z * epsilon + 0.19999954120254515;
        z = z * epsilon + -0.2499999997677497;
        z = z * epsilon + 0.3333333333332802;
        z = z * epsilon + -0.5;
        z = z * epsilon + 1.0;
        z *= epsilon;
        lnza = z;
    }

    // Compute lnzb + lnm[1] + ln2B*exp + lnza + lnm[0] + ln2A*exp in two-sum steps.
    let exp_d = exp as f64;
    let mut a = LN_2_A * exp_d;
    let mut b = 0.0;
    let mut two_sum = |t: f64| {
        let c = a + t;
        let d = -(c - a - t);
        a = c;
        b += d;
    };
    two_sum(lnm[0]);
    two_sum(lnza);
    two_sum(LN_2_B * exp_d);
    two_sum(lnm[1]);
    two_sum(lnzb);

    if let Some(h) = hi_prec {
        h[0] = a;
        h[1] = b;
    }

    a + b
}

/// `FastMath.log1p` (lines 1379-1409).
pub fn log1p(x: f64) -> f64 {
    if x == -1.0 {
        return f64::NEG_INFINITY;
    }

    if x == f64::INFINITY {
        return f64::INFINITY;
    }

    if x > 1e-6 || x < -1e-6 {
        let xpa = 1.0 + x;
        let xpb = -(xpa - 1.0 - x);

        let mut hi_prec = [0.0; 2];
        let lores = log_hp(xpa, Some(&mut hi_prec));
        if lores.is_infinite() {
            // Don't allow this to be converted to NaN.
            return lores;
        }

        // Do a taylor series expansion around xpa: f(x+y) = f(x) + f'(x) y + f''(x)/2 y^2.
        let fx1 = xpb / xpa;
        let epsilon = 0.5 * fx1 + 1.0;
        epsilon * fx1 + hi_prec[1] + hi_prec[0]
    } else {
        // Value is small |x| < 1e-6, do a Taylor series centered on 1.
        let y = (x * F_1_3 - F_1_2) * x + 1.0;
        y * x
    }
}

/// Java `(long) y` and `y == yi` (the `long` converted back to double) for `pow`'s parity tests.
#[inline]
fn odd_integer(y: f64) -> bool {
    let yi = y as i64;
    y == yi as f64 && (yi & 1) == 1
}

/// `FastMath.pow(double, double)` (lines 1460-1618).
pub fn pow(x: f64, y: f64) -> f64 {
    let mut lns = [0.0; 2];

    if y == 0.0 {
        return 1.0;
    }

    if x.is_nan() {
        return x;
    }

    if x == 0.0 {
        if x.to_bits() & 0x8000_0000_0000_0000 != 0 {
            // -zero
            if y < 0.0 && odd_integer(y) {
                return f64::NEG_INFINITY;
            }

            if y > 0.0 && odd_integer(y) {
                return -0.0;
            }
        }

        if y < 0.0 {
            return f64::INFINITY;
        }
        if y > 0.0 {
            return 0.0;
        }

        return f64::NAN;
    }

    if x == f64::INFINITY {
        if y.is_nan() {
            return y;
        }
        if y < 0.0 {
            return 0.0;
        } else {
            return f64::INFINITY;
        }
    }

    if y == f64::INFINITY {
        if x * x == 1.0 {
            return f64::NAN;
        }

        if x * x > 1.0 {
            return f64::INFINITY;
        } else {
            return 0.0;
        }
    }

    if x == f64::NEG_INFINITY {
        if y.is_nan() {
            return y;
        }

        if y < 0.0 {
            if odd_integer(y) {
                return -0.0;
            }
            return 0.0;
        }

        if y > 0.0 {
            if odd_integer(y) {
                return f64::NEG_INFINITY;
            }
            return f64::INFINITY;
        }
    }

    if y == f64::NEG_INFINITY {
        if x * x == 1.0 {
            return f64::NAN;
        }

        if x * x < 1.0 {
            return f64::INFINITY;
        } else {
            return 0.0;
        }
    }

    // Handle special case x<0.
    if x < 0.0 {
        // y is an even integer in this case.
        if y >= TWO_POWER_53 || y <= -TWO_POWER_53 {
            return pow(-x, y);
        }

        if y == (y as i64) as f64 {
            // If y is an integer.
            return if ((y as i64) & 1) == 0 {
                pow(-x, y)
            } else {
                -pow(-x, y)
            };
        } else {
            return f64::NAN;
        }
    }

    // Split y into ya and yb such that y = ya+yb.
    let ya = if y < 8e298 && y > -8e298 {
        let tmp1 = y * HEX_40000000;
        y + tmp1 - tmp1
    } else {
        let tmp1 = y * 9.31322574615478515625E-10;
        let tmp2 = tmp1 * 9.31322574615478515625E-10;
        (tmp1 + tmp2 - tmp1) * HEX_40000000 * HEX_40000000
    };
    let yb = y - ya;

    // Compute ln(x).
    let lores = log_hp(x, Some(&mut lns));
    if lores.is_infinite() {
        // Don't allow this to be converted to NaN.
        return lores;
    }

    let mut lna = lns[0];
    let mut lnb = lns[1];

    // Resplit lns.
    let tmp1 = lna * HEX_40000000;
    let tmp2 = lna + tmp1 - tmp1;
    lnb += lna - tmp2;
    lna = tmp2;

    // y*ln(x) = (aa+ab)
    let aa = lna * ya;
    let ab = lna * yb + lnb * ya + lnb * yb;

    lna = aa + ab;
    lnb = -(lna - aa - ab);

    let mut z = 1.0 / 120.0;
    z = z * lnb + (1.0 / 24.0);
    z = z * lnb + (1.0 / 6.0);
    z = z * lnb + 0.5;
    z = z * lnb + 1.0;
    z *= lnb;

    exp_hp(lna, z, None)
}

/// `FastMath.polySine` (lines 1694-1707): sin(x) - x for |x| < 1/16.
fn poly_sine(x: f64) -> f64 {
    let x2 = x * x;

    let mut p = 2.7553817452272217E-6;
    p = p * x2 + -1.9841269659586505E-4;
    p = p * x2 + 0.008333333333329196;
    p = p * x2 + -0.16666666666666666;
    p = p * x2 * x;

    p
}

/// `FastMath.polyCosine` (lines 1715-1725): cos(x) - 1 for |x| < 1/16.
fn poly_cosine(x: f64) -> f64 {
    let x2 = x * x;

    let mut p = 2.479773539153719E-5;
    p = p * x2 + -0.0013888888689039883;
    p = p * x2 + 0.041666666666621166;
    p = p * x2 + -0.49999999999999994;
    p *= x2;

    p
}

/// `FastMath.sinQ` (lines 1734-1849): sine over the first quadrant by table lookup and the
/// angle addition formula.
fn sin_q(xa: f64, xb: f64) -> f64 {
    let idx = ((xa * 8.0) + 0.5) as i32 as usize;
    let epsilon = xa - EIGHTHS[idx];

    // Table lookups.
    let sint_a = SINE_TABLE_A[idx];
    let sint_b = SINE_TABLE_B[idx];
    let cost_a = COSINE_TABLE_A[idx];
    let cost_b = COSINE_TABLE_B[idx];

    // Polynomial eval of sin(epsilon), cos(epsilon).
    let mut sin_eps_a = epsilon;
    let mut sin_eps_b = poly_sine(epsilon);
    let cos_eps_a = 1.0;
    let cos_eps_b = poly_cosine(epsilon);

    // Split epsilon   xa + xb = x.
    let temp = sin_eps_a * HEX_40000000;
    let temp2 = (sin_eps_a + temp) - temp;
    sin_eps_b += sin_eps_a - temp2;
    sin_eps_a = temp2;

    // Compute sin(x) by angle addition formula.
    let mut a = 0.0;
    let mut b = 0.0;

    let mut t = sint_a;
    let mut c = a + t;
    let mut d = -(c - a - t);
    a = c;
    b += d;

    t = cost_a * sin_eps_a;
    c = a + t;
    d = -(c - a - t);
    a = c;
    b += d;

    b = b + sint_a * cos_eps_b + cost_a * sin_eps_b;

    b = b + sint_b + cost_b * sin_eps_a + sint_b * cos_eps_b + cost_b * sin_eps_b;

    if xb != 0.0 {
        // Approximate cosine*xb.
        t = ((cost_a + cost_b) * (cos_eps_a + cos_eps_b)
            - (sint_a + sint_b) * (sin_eps_a + sin_eps_b))
            * xb;
        c = a + t;
        d = -(c - a - t);
        a = c;
        b += d;
    }

    a + b
}

/// `FastMath.cosQ` (lines 1858-1867): cosine in the first quadrant as `sinQ(pi/2 - x)`.
fn cos_q(xa: f64, xb: f64) -> f64 {
    let pi2a = 1.5707963267948966;
    let pi2b = 6.123233995736766E-17;

    let a = pi2a - xa;
    let mut b = -(a - pi2a + xa);
    b += pi2b - xb;

    sin_q(a, b)
}

/// Java's carry test after a 64-bit add: `(bita && bitb) || ((bita || bitb) && !bitsum)`.
#[inline]
fn carry(bita: bool, bitb: bool, bitsum: bool) -> bool {
    (bita && bitb) || ((bita || bitb) && !bitsum)
}

const SIGN64: u64 = 0x8000_0000_0000_0000;

/// `FastMath.reducePayneHanek` (lines 2025-2235): remainder of x (0 < x < inf) modulo pi/2 in
/// fixed point; returns (quadrant integer part, remainder high, remainder low).
fn reduce_payne_hanek(x: f64) -> (f64, f64, f64) {
    // Convert input double to bits.
    let mut inbits = x.to_bits();
    let mut exponent = ((inbits >> 52) & 0x7ff) as i32 - 1023;

    // Convert to fixed point representation.
    inbits &= 0x000f_ffff_ffff_ffff;
    inbits |= 0x0010_0000_0000_0000;

    // Normalize input to be between 0.5 and 1.0.
    exponent += 1;
    inbits <<= 11;

    // Based on the exponent, get a shifted copy of recip2pi.
    let shpi0: u64;
    let shpi_a: u64;
    let shpi_b: u64;
    let idx = (exponent >> 6) as usize;
    let shift = (exponent - ((exponent >> 6) << 6)) as u32;

    if shift != 0 {
        let mut s0 = if idx == 0 {
            0
        } else {
            RECIP_2PI[idx - 1] << shift
        };
        s0 |= RECIP_2PI[idx] >> (64 - shift);
        shpi0 = s0;
        shpi_a = (RECIP_2PI[idx] << shift) | (RECIP_2PI[idx + 1] >> (64 - shift));
        shpi_b = (RECIP_2PI[idx + 1] << shift) | (RECIP_2PI[idx + 2] >> (64 - shift));
    } else {
        shpi0 = if idx == 0 { 0 } else { RECIP_2PI[idx - 1] };
        shpi_a = RECIP_2PI[idx];
        shpi_b = RECIP_2PI[idx + 1];
    }

    // Multiply input by shpiA.
    let mut a = inbits >> 32;
    let mut b = inbits & 0xffff_ffff;

    let mut c = shpi_a >> 32;
    let mut d = shpi_a & 0xffff_ffff;

    let mut ac = a.wrapping_mul(c);
    let mut bd = b.wrapping_mul(d);
    let mut bc = b.wrapping_mul(c);
    let mut ad = a.wrapping_mul(d);

    let mut prod_b = bd.wrapping_add(ad << 32);
    let mut prod_a = ac.wrapping_add(ad >> 32);

    let mut bita = (bd & SIGN64) != 0;
    let mut bitb = (ad & 0x8000_0000) != 0;
    let mut bitsum = (prod_b & SIGN64) != 0;

    // Carry.
    if carry(bita, bitb, bitsum) {
        prod_a = prod_a.wrapping_add(1);
    }

    bita = (prod_b & SIGN64) != 0;
    bitb = (bc & 0x8000_0000) != 0;

    prod_b = prod_b.wrapping_add(bc << 32);
    prod_a = prod_a.wrapping_add(bc >> 32);

    bitsum = (prod_b & SIGN64) != 0;

    // Carry.
    if carry(bita, bitb, bitsum) {
        prod_a = prod_a.wrapping_add(1);
    }

    // Multiply input by shpiB.
    c = shpi_b >> 32;
    d = shpi_b & 0xffff_ffff;
    ac = a.wrapping_mul(c);
    bc = b.wrapping_mul(c);
    ad = a.wrapping_mul(d);

    // Collect terms.
    ac = ac.wrapping_add(bc.wrapping_add(ad) >> 32);

    bita = (prod_b & SIGN64) != 0;
    bitb = (ac & SIGN64) != 0;
    prod_b = prod_b.wrapping_add(ac);
    bitsum = (prod_b & SIGN64) != 0;
    // Carry.
    if carry(bita, bitb, bitsum) {
        prod_a = prod_a.wrapping_add(1);
    }

    // Multiply by shpi0.
    c = shpi0 >> 32;
    d = shpi0 & 0xffff_ffff;

    bd = b.wrapping_mul(d);
    bc = b.wrapping_mul(c);
    ad = a.wrapping_mul(d);

    prod_a = prod_a.wrapping_add(bd.wrapping_add(bc.wrapping_add(ad) << 32));

    // prodA, prodB now contain the remainder as a fraction of PI. We want this as a fraction of
    // PI/2: multiply by 4, do a fixed point multiply by PI/4, convert to floating point,
    // multiply by 2.

    // This identifies the quadrant.
    let int_part = (prod_a >> 62) as i32;

    // Multiply by 4.
    prod_a <<= 2;
    prod_a |= prod_b >> 62;
    prod_b <<= 2;

    // Multiply by PI/4.
    a = prod_a >> 32;
    b = prod_a & 0xffff_ffff;

    c = PI_O_4_BITS[0] >> 32;
    d = PI_O_4_BITS[0] & 0xffff_ffff;

    ac = a.wrapping_mul(c);
    bd = b.wrapping_mul(d);
    bc = b.wrapping_mul(c);
    ad = a.wrapping_mul(d);

    let mut prod2_b = bd.wrapping_add(ad << 32);
    let mut prod2_a = ac.wrapping_add(ad >> 32);

    bita = (bd & SIGN64) != 0;
    bitb = (ad & 0x8000_0000) != 0;
    bitsum = (prod2_b & SIGN64) != 0;

    // Carry.
    if carry(bita, bitb, bitsum) {
        prod2_a = prod2_a.wrapping_add(1);
    }

    bita = (prod2_b & SIGN64) != 0;
    bitb = (bc & 0x8000_0000) != 0;

    prod2_b = prod2_b.wrapping_add(bc << 32);
    prod2_a = prod2_a.wrapping_add(bc >> 32);

    bitsum = (prod2_b & SIGN64) != 0;

    // Carry.
    if carry(bita, bitb, bitsum) {
        prod2_a = prod2_a.wrapping_add(1);
    }

    // Multiply input by pio4bits[1].
    c = PI_O_4_BITS[1] >> 32;
    d = PI_O_4_BITS[1] & 0xffff_ffff;
    ac = a.wrapping_mul(c);
    bc = b.wrapping_mul(c);
    ad = a.wrapping_mul(d);

    // Collect terms.
    ac = ac.wrapping_add(bc.wrapping_add(ad) >> 32);

    bita = (prod2_b & SIGN64) != 0;
    bitb = (ac & SIGN64) != 0;
    prod2_b = prod2_b.wrapping_add(ac);
    bitsum = (prod2_b & SIGN64) != 0;
    // Carry.
    if carry(bita, bitb, bitsum) {
        prod2_a = prod2_a.wrapping_add(1);
    }

    // Multiply inputB by pio4bits[0].
    a = prod_b >> 32;
    b = prod_b & 0xffff_ffff;
    c = PI_O_4_BITS[0] >> 32;
    d = PI_O_4_BITS[0] & 0xffff_ffff;
    ac = a.wrapping_mul(c);
    bc = b.wrapping_mul(c);
    ad = a.wrapping_mul(d);

    // Collect terms.
    ac = ac.wrapping_add(bc.wrapping_add(ad) >> 32);

    bita = (prod2_b & SIGN64) != 0;
    bitb = (ac & SIGN64) != 0;
    prod2_b = prod2_b.wrapping_add(ac);
    bitsum = (prod2_b & SIGN64) != 0;
    // Carry.
    if carry(bita, bitb, bitsum) {
        prod2_a = prod2_a.wrapping_add(1);
    }

    // Convert to double. Both operands are below 2^53, so the conversions are exact as in Java.
    let tmp_a = (prod2_a >> 12) as i64 as f64 / TWO_POWER_52; // High order 52 bits
    let tmp_b = (((prod2_a & 0xfff) << 40).wrapping_add(prod2_b >> 24)) as i64 as f64
        / TWO_POWER_52
        / TWO_POWER_52; // Low bits

    let sum_a = tmp_a + tmp_b;
    let sum_b = -(sum_a - tmp_a - tmp_b);

    // Multiply by PI/2 and return.
    (int_part as f64, sum_a * 2.0, sum_b * 2.0)
}

/// `FastMath.CodyWaite` (lines 4150-4217): Cody/Waite reduction of 0 < xa <= 3294198 modulo
/// pi/2; returns (k, remA, remB).
fn cody_waite(xa: f64) -> (i32, f64, f64) {
    // Estimate k.
    let mut k = (xa * 0.6366197723675814) as i32;

    // Compute remainder.
    loop {
        let mut a = (-k) as f64 * 1.570796251296997;
        let mut rem_a = xa + a;
        let mut rem_b = -(rem_a - xa - a);

        a = (-k) as f64 * 7.549789948768648E-8;
        let mut b = rem_a;
        rem_a = a + b;
        rem_b += -(rem_a - b - a);

        a = (-k) as f64 * 6.123233995736766E-17;
        b = rem_a;
        rem_a = a + b;
        rem_b += -(rem_a - b - a);

        if rem_a > 0.0 {
            return (k, rem_a, rem_b);
        }

        // Remainder is negative, so decrement k and try again. This should only happen if the
        // input is very close to an even multiple of pi/2.
        k -= 1;
    }
}

/// `FastMath.sin` (lines 2243-2302).
pub fn sin(x: f64) -> f64 {
    let mut negative = false;
    let mut quadrant = 0;
    let mut xa;
    let mut xb = 0.0;

    // Take absolute value of the input.
    xa = x;
    if x < 0.0 {
        negative = true;
        xa = -xa;
    }

    // Check for zero and negative zero.
    if xa == 0.0 {
        if (x.to_bits() as i64) < 0 {
            return -0.0;
        }
        return 0.0;
    }

    if xa.is_nan() || xa == f64::INFINITY {
        return f64::NAN;
    }

    // Perform any argument reduction.
    if xa > 3294198.0 {
        // PI * (2**20). Argument too big for CodyWaite reduction. Must use PayneHanek.
        let (int_part, rem_a, rem_b) = reduce_payne_hanek(xa);
        quadrant = (int_part as i32) & 3;
        xa = rem_a;
        xb = rem_b;
    } else if xa > 1.5707963267948966 {
        let (k, rem_a, rem_b) = cody_waite(xa);
        quadrant = k & 3;
        xa = rem_a;
        xb = rem_b;
    }

    if negative {
        quadrant ^= 2; // Flip bit 1
    }

    match quadrant {
        0 => sin_q(xa, xb),
        1 => cos_q(xa, xb),
        2 => -sin_q(xa, xb),
        3 => -cos_q(xa, xb),
        _ => f64::NAN,
    }
}

/// `FastMath.floor` (lines 3358-3379).
pub fn floor(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }

    if x >= TWO_POWER_52 || x <= -TWO_POWER_52 {
        return x;
    }

    let mut y = x as i64;
    if x < 0.0 && y as f64 != x {
        y -= 1;
    }

    if y == 0 {
        return x * y as f64;
    }

    y as f64
}

/// `FastMath.ceil` (lines 3385-3404).
pub fn ceil(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }

    let mut y = floor(x);
    if y == x {
        return y;
    }

    y += 1.0;

    if y == 0.0 {
        return x * y;
    }

    y
}

/// `FastMath.rint` (lines 3410-3427): nearest whole number, ties to even.
pub fn rint(x: f64) -> f64 {
    let y = floor(x);
    let d = x - y;

    if d > 0.5 {
        if y == -1.0 {
            return -0.0; // Preserve sign of operand
        }
        return y + 1.0;
    }
    if d < 0.5 {
        return y;
    }

    // Half way, round to even.
    let z = y as i64;
    if (z & 1) == 0 {
        y
    } else {
        y + 1.0
    }
}

/// `FastMath.round(double)` (lines 3433-3435): `(long) floor(x + 0.5)`.
pub fn round(x: f64) -> i64 {
    floor(x + 0.5) as i64
}
