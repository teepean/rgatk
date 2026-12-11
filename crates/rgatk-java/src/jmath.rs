//! Bit-exact `java.lang.StrictMath` / `java.lang.Math` for the methods GATK calls:
//! `log`, `log10`, `exp`, `pow`, `log1p`, `expm1` (fdlibm algorithms), and `Math.round(double)`,
//! `Math.max(double, double)`, `Math.min(double, double)`.
//!
//! Sources. `log`, `log10`, `log1p`, `exp`, `expm1`, `pow` and the `scalbn` helper are written
//! from netlib fdlibm 5.3 (<http://www.netlib.org/fdlibm/>: `e_log.c`, `e_log10.c`, `s_log1p.c`,
//! `e_exp.c`, `s_expm1.c`, `e_pow.c`, `s_scalbn.c`, `s_copysign.c`, `fdlibm.h`, `readme`): same
//! constants (bit patterns from the hex comments of those files), same operation order, word
//! access through `hi` / `lo` / `with_hi` / `with_lo` in place of the `__HI` / `__LO` macros.
//! `round`, `max` and `min` are written from the Java SE 17 API documentation of
//! `java.lang.Math` (docs.oracle.com). No OpenJDK source was consulted. Where the C relies on an
//! expression whose only purpose is to produce NaN, +-inf, 0, -1 or to raise an IEEE flag
//! (`(x-x)/zero`, `-two54/zero`, `huge+x>one`, `x+tiny<0.0`), the value is written directly: Rust
//! has no FP flags and the fixtures compare NaN as "any NaN". There are no other deviations from
//! netlib: the fixtures (`tests/data/hc/jmath_specials.tsv`, `jmath_digests.tsv`) match bit for
//! bit, and `jmath_math_digests.tsv` pins `Math.* == StrictMath.*` on the oracle JVM (JDK 17.0.21
//! arm64; `scripts/oracle/jmath-math-check.sh` re-checks it on any JVM).
//!
//! fdlibm notices (preserved as the fdlibm files require; also in NOTICE):
//!
//! `e_log.c`, `e_log10.c`, `s_log1p.c`, `s_scalbn.c`, `s_copysign.c`:
//! Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
//!
//! Developed at SunSoft, a Sun Microsystems, Inc. business.
//! Permission to use, copy, modify, and distribute this
//! software is freely granted, provided that this notice
//! is preserved.
//!
//! `e_exp.c`, `s_expm1.c`, `e_pow.c`, `fdlibm.h`:
//! Copyright (C) 2004 by Sun Microsystems, Inc. All rights reserved.
//!
//! Permission to use, copy, modify, and distribute this
//! software is freely granted, provided that this notice
//! is preserved.

/// High 32-bit word of `x` as a signed int (fdlibm `__HI(x)`).
#[inline]
fn hi(x: f64) -> i32 {
    (x.to_bits() >> 32) as u32 as i32
}

/// Low 32-bit word of `x` (fdlibm `__LO(x)`).
#[inline]
fn lo(x: f64) -> u32 {
    x.to_bits() as u32
}

/// `x` with its high word replaced (fdlibm `__HI(x) = h`).
#[inline]
fn with_hi(x: f64, h: i32) -> f64 {
    f64::from_bits((u64::from(h as u32) << 32) | (x.to_bits() & 0xffff_ffff))
}

/// `x` with its low word replaced (fdlibm `__LO(x) = l`).
#[inline]
fn with_lo(x: f64, l: u32) -> f64 {
    f64::from_bits((x.to_bits() & 0xffff_ffff_0000_0000) | u64::from(l))
}

/// The double with high word `h` and low word 0 (fdlibm `t = zero; __HI(t) = h`).
#[inline]
fn from_hi(h: i32) -> f64 {
    with_hi(0.0, h)
}

// ---------------------------------------------------------------------------------------------
// e_log.c
// ---------------------------------------------------------------------------------------------

const LN2_HI: f64 = f64::from_bits(0x3fe6_2e42_fee0_0000);
const LN2_LO: f64 = f64::from_bits(0x3dea_39ef_3579_3c76);
const TWO54: f64 = f64::from_bits(0x4350_0000_0000_0000);
const LG1: f64 = f64::from_bits(0x3FE5_5555_5555_5593);
const LG2: f64 = f64::from_bits(0x3FD9_9999_9997_FA04);
const LG3: f64 = f64::from_bits(0x3FD2_4924_9422_9359);
const LG4: f64 = f64::from_bits(0x3FCC_71C5_1D8E_78AF);
const LG5: f64 = f64::from_bits(0x3FC7_4664_96CB_03DE);
const LG6: f64 = f64::from_bits(0x3FC3_9A09_D078_C69F);
const LG7: f64 = f64::from_bits(0x3FC2_F112_DF3E_5244);
/// The decimal literal `0.33333333333333333` of `e_log.c` (and `0.3333333333333333333333` of
/// `e_pow.c`), as the nearest double.
const THIRD: f64 = f64::from_bits(0x3fd5_5555_5555_5555);
/// The decimal literal `0.66666666666666666` of `s_log1p.c`, as the nearest double.
const TWO_THIRDS: f64 = f64::from_bits(0x3fe5_5555_5555_5555);

/// `StrictMath.log(x)` / `Math.log(x)`: natural logarithm (fdlibm `__ieee754_log`).
pub fn log(x: f64) -> f64 {
    let mut x = x;
    let mut hx = hi(x);
    let lx = lo(x);

    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        // x < 2**-1022
        if ((hx & 0x7fff_ffff) as u32 | lx) == 0 {
            return f64::NEG_INFINITY; // log(+-0) = -inf  (C: -two54/zero)
        }
        if hx < 0 {
            return f64::NAN; // log(-#) = NaN  (C: (x-x)/zero)
        }
        k -= 54;
        x *= TWO54; // subnormal number, scale up x
        hx = hi(x);
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    hx &= 0x000f_ffff;
    let i = (hx + 0x95f64) & 0x10_0000;
    x = with_hi(x, hx | (i ^ 0x3ff0_0000)); // normalize x or x/2
    k += i >> 20;
    let f = x - 1.0;
    if (0x000f_ffff & (2 + hx)) < 3 {
        // |f| < 2**-20
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            let dk = f64::from(k);
            return dk * LN2_HI + dk * LN2_LO;
        }
        let r = f * f * (0.5 - THIRD * f);
        if k == 0 {
            return f - r;
        }
        let dk = f64::from(k);
        return dk * LN2_HI - ((r - dk * LN2_LO) - f);
    }
    let s = f / (2.0 + f);
    let dk = f64::from(k);
    let z = s * s;
    let mut i = hx - 0x6147a;
    let w = z * z;
    let j = 0x6b851 - hx;
    let t1 = w * (LG2 + w * (LG4 + w * LG6));
    let t2 = z * (LG1 + w * (LG3 + w * (LG5 + w * LG7)));
    i |= j;
    let r = t2 + t1;
    if i > 0 {
        let hfsq = 0.5 * f * f;
        if k == 0 {
            f - (hfsq - s * (hfsq + r))
        } else {
            dk * LN2_HI - ((hfsq - (s * (hfsq + r) + dk * LN2_LO)) - f)
        }
    } else if k == 0 {
        f - s * (f - r)
    } else {
        dk * LN2_HI - ((s * (f - r) - dk * LN2_LO) - f)
    }
}

// ---------------------------------------------------------------------------------------------
// e_log10.c
// ---------------------------------------------------------------------------------------------

const IVLN10: f64 = f64::from_bits(0x3FDB_CB7B_1526_E50E);
const LOG10_2HI: f64 = f64::from_bits(0x3FD3_4413_509F_6000);
const LOG10_2LO: f64 = f64::from_bits(0x3D59_FEF3_11F1_2B36);

/// `StrictMath.log10(x)` / `Math.log10(x)`: base-10 logarithm (fdlibm `__ieee754_log10`).
pub fn log10(x: f64) -> f64 {
    let mut x = x;
    let mut hx = hi(x);
    let lx = lo(x);

    let mut k: i32 = 0;
    if hx < 0x0010_0000 {
        // x < 2**-1022
        if ((hx & 0x7fff_ffff) as u32 | lx) == 0 {
            return f64::NEG_INFINITY; // log(+-0) = -inf  (C: -two54/zero)
        }
        if hx < 0 {
            return f64::NAN; // log(-#) = NaN  (C: (x-x)/zero)
        }
        k -= 54;
        x *= TWO54; // subnormal number, scale up x
        hx = hi(x);
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    k += (hx >> 20) - 1023;
    let i = ((k as u32) & 0x8000_0000) >> 31;
    let i = i as i32;
    hx = (hx & 0x000f_ffff) | ((0x3ff - i) << 20);
    let y = f64::from(k + i);
    x = with_hi(x, hx);
    let z = y * LOG10_2LO + IVLN10 * log(x);
    z + y * LOG10_2HI
}

// ---------------------------------------------------------------------------------------------
// s_log1p.c
// ---------------------------------------------------------------------------------------------

/// `StrictMath.log1p(x)` / `Math.log1p(x)`: `log(1 + x)` (fdlibm `log1p`). The `Lp1..Lp7`
/// constants of `s_log1p.c` are the same bit patterns as `Lg1..Lg7` of `e_log.c`.
pub fn log1p(x: f64) -> f64 {
    let hx = hi(x);
    let ax = hx & 0x7fff_ffff;

    let mut k: i32 = 1;
    let mut f = 0.0;
    let mut c = 0.0;
    let mut hu: i32 = 0;
    if hx < 0x3FDA_827A {
        // x < 0.41422
        if ax >= 0x3ff0_0000 {
            // x <= -1.0
            if x == -1.0 {
                return f64::NEG_INFINITY; // log1p(-1) = -inf  (C: -two54/zero)
            }
            return f64::NAN; // log1p(x < -1) = NaN  (C: (x-x)/(x-x))
        }
        if ax < 0x3e20_0000 {
            // |x| < 2**-29; C: `if (two54+x>zero && ax<0x3c900000)`, the first test only
            // raises inexact and is always true here
            if ax < 0x3c90_0000 {
                // |x| < 2**-54
                return x;
            }
            return x - x * x * 0.5;
        }
        if hx > 0 || hx <= 0xbfd2_bec3_u32 as i32 {
            // -0.2929 < x < 0.41422
            k = 0;
            f = x;
            hu = 1;
        }
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    if k != 0 {
        let mut u;
        if hx < 0x4340_0000 {
            u = 1.0 + x;
            hu = hi(u);
            k = (hu >> 20) - 1023;
            c = if k > 0 { 1.0 - (u - x) } else { x - (u - 1.0) }; // correction term
            c /= u;
        } else {
            u = x;
            hu = hi(u);
            k = (hu >> 20) - 1023;
            c = 0.0;
        }
        hu &= 0x000f_ffff;
        if hu < 0x6a09e {
            u = with_hi(u, hu | 0x3ff0_0000); // normalize u
        } else {
            k += 1;
            u = with_hi(u, hu | 0x3fe0_0000); // normalize u/2
            hu = (0x0010_0000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    let hfsq = 0.5 * f * f;
    let dk = f64::from(k);
    if hu == 0 {
        // |f| < 2**-20
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            c += dk * LN2_LO;
            return dk * LN2_HI + c;
        }
        let r = hfsq * (1.0 - TWO_THIRDS * f);
        if k == 0 {
            return f - r;
        }
        return dk * LN2_HI - ((r - (dk * LN2_LO + c)) - f);
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let r = z * (LG1 + z * (LG2 + z * (LG3 + z * (LG4 + z * (LG5 + z * (LG6 + z * LG7))))));
    if k == 0 {
        f - (hfsq - s * (hfsq + r))
    } else {
        dk * LN2_HI - ((hfsq - (s * (hfsq + r) + (dk * LN2_LO + c))) - f)
    }
}

// ---------------------------------------------------------------------------------------------
// e_exp.c
// ---------------------------------------------------------------------------------------------

const HALF: [f64; 2] = [0.5, -0.5];
const HUGE: f64 = 1.0e300;
const TWOM1000: f64 = f64::from_bits(0x0170_0000_0000_0000);
const O_THRESHOLD: f64 = f64::from_bits(0x4086_2E42_FEFA_39EF);
const U_THRESHOLD: f64 = f64::from_bits(0xC087_4910_D52D_3051);
const LN2HI: [f64; 2] = [
    f64::from_bits(0x3fe6_2e42_fee0_0000),
    f64::from_bits(0xbfe6_2e42_fee0_0000),
];
const LN2LO: [f64; 2] = [
    f64::from_bits(0x3dea_39ef_3579_3c76),
    f64::from_bits(0xbdea_39ef_3579_3c76),
];
const INVLN2: f64 = f64::from_bits(0x3ff7_1547_652b_82fe);
const P1: f64 = f64::from_bits(0x3FC5_5555_5555_553E);
const P2: f64 = f64::from_bits(0xBF66_C16C_16BE_BD93);
const P3: f64 = f64::from_bits(0x3F11_566A_AF25_DE2C);
const P4: f64 = f64::from_bits(0xBEBB_BD41_C5D2_6BF1);
const P5: f64 = f64::from_bits(0x3E66_3769_72BE_A4D0);

/// `StrictMath.exp(x)` / `Math.exp(x)`: `e^x` (fdlibm `__ieee754_exp`).
pub fn exp(x: f64) -> f64 {
    let mut x = x;
    let mut hx = hi(x) as u32;
    let xsb = ((hx >> 31) & 1) as usize; // sign bit of x
    hx &= 0x7fff_ffff; // high word of |x|

    // filter out non-finite argument
    if hx >= 0x4086_2E42 {
        // |x| >= 709.78...
        if hx >= 0x7ff0_0000 {
            if ((hx & 0xfffff) | lo(x)) != 0 {
                return x + x; // NaN
            }
            return if xsb == 0 { x } else { 0.0 }; // exp(+-inf) = {inf, 0}
        }
        if x > O_THRESHOLD {
            return HUGE * HUGE; // overflow
        }
        if x < U_THRESHOLD {
            return TWOM1000 * TWOM1000; // underflow
        }
    }

    // argument reduction
    let mut hi_part = 0.0;
    let mut lo_part = 0.0;
    let k: i32;
    if hx > 0x3fd6_2e42 {
        // |x| > 0.5 ln2
        if hx < 0x3FF0_A2B2 {
            // and |x| < 1.5 ln2
            hi_part = x - LN2HI[xsb];
            lo_part = LN2LO[xsb];
            k = 1 - (xsb as i32) - (xsb as i32);
        } else {
            k = (INVLN2 * x + HALF[xsb]) as i32; // C (int) cast: truncation toward zero
            let t = f64::from(k);
            hi_part = x - t * LN2HI[0]; // t*ln2HI is exact here
            lo_part = t * LN2LO[0];
        }
        x = hi_part - lo_part;
    } else if hx < 0x3e30_0000 {
        // |x| < 2**-28; C: `if(huge+x>one) return one+x;`, always true (raises inexact)
        return 1.0 + x;
    } else {
        k = 0;
    }

    // x is now in primary range
    let t = x * x;
    let c = x - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    if k == 0 {
        return 1.0 - ((x * c) / (c - 2.0) - x);
    }
    let y = 1.0 - ((lo_part - (x * c) / (2.0 - c)) - hi_part);
    if k >= -1021 {
        with_hi(y, hi(y).wrapping_add(k << 20)) // add k to y's exponent
    } else {
        with_hi(y, hi(y).wrapping_add((k + 1000) << 20)) * TWOM1000
    }
}

// ---------------------------------------------------------------------------------------------
// s_expm1.c
// ---------------------------------------------------------------------------------------------

// `one`, `huge`, `o_threshold`, `ln2_hi`, `ln2_lo` and `invln2` of `s_expm1.c` are the same bit
// patterns as `HUGE`, `O_THRESHOLD`, `LN2HI[0]`, `LN2LO[0]` and `INVLN2` of `e_exp.c` above.
const EXPM1_Q1: f64 = f64::from_bits(0xBFA1_1111_1111_10F4);
const EXPM1_Q2: f64 = f64::from_bits(0x3F5A_01A0_19FE_5585);
const EXPM1_Q3: f64 = f64::from_bits(0xBF14_CE19_9EAA_DBB7);
const EXPM1_Q4: f64 = f64::from_bits(0x3ED0_CFCA_86E6_5239);
const EXPM1_Q5: f64 = f64::from_bits(0xBE8A_FDB7_6E09_C32D);

/// `StrictMath.expm1(x)` / `Math.expm1(x)`: `e^x - 1` (fdlibm `expm1`).
pub fn expm1(x: f64) -> f64 {
    let mut x = x;
    let mut hx = hi(x) as u32; // high word of x
    let xsb = hx & 0x8000_0000; // sign bit of x
    hx &= 0x7fff_ffff; // high word of |x|

    // filter out huge and non-finite argument
    if hx >= 0x4043_687A {
        // |x| >= 56*ln2
        if hx >= 0x4086_2E42 {
            // |x| >= 709.78...
            if hx >= 0x7ff0_0000 {
                if ((hx & 0xfffff) | lo(x)) != 0 {
                    return x + x; // NaN
                }
                return if xsb == 0 { x } else { -1.0 }; // exp(+-inf) = {inf, -1}
            }
            if x > O_THRESHOLD {
                return HUGE * HUGE; // overflow
            }
        }
        if xsb != 0 {
            // x < -56*ln2: C `if(x+tiny<0.0) return tiny-one;`, the test only raises inexact
            // and is always true here, and tiny-one rounds to -1
            return -1.0;
        }
    }

    // argument reduction
    let k: i32;
    let mut c = 0.0;
    if hx > 0x3fd6_2e42 {
        // |x| > 0.5 ln2
        let hi_part;
        let lo_part;
        if hx < 0x3FF0_A2B2 {
            // and |x| < 1.5 ln2
            if xsb == 0 {
                hi_part = x - LN2HI[0];
                lo_part = LN2LO[0];
                k = 1;
            } else {
                hi_part = x + LN2HI[0];
                lo_part = -LN2LO[0];
                k = -1;
            }
        } else {
            // C (int) cast: truncation toward zero
            k = (INVLN2 * x + if xsb == 0 { 0.5 } else { -0.5 }) as i32;
            let t = f64::from(k);
            hi_part = x - t * LN2HI[0]; // t*ln2_hi is exact here
            lo_part = t * LN2LO[0];
        }
        x = hi_part - lo_part;
        c = (hi_part - x) - lo_part;
    } else if hx < 0x3c90_0000 {
        // |x| < 2**-54, return x; C: `t = huge+x; return x - (t-(huge+x));`, where the
        // subtracted term is exactly 0 (it only raises inexact)
        return x;
    } else {
        k = 0;
    }

    // x is now in primary range
    let hfx = 0.5 * x;
    let hxs = x * hfx;
    let r1 = 1.0
        + hxs
            * (EXPM1_Q1 + hxs * (EXPM1_Q2 + hxs * (EXPM1_Q3 + hxs * (EXPM1_Q4 + hxs * EXPM1_Q5))));
    let t = 3.0 - r1 * hfx;
    let mut e = hxs * ((r1 - t) / (6.0 - x * t));
    if k == 0 {
        return x - (x * e - hxs); // c is 0
    }
    e = x * (e - c) - c;
    e -= hxs;
    if k == -1 {
        return 0.5 * (x - e) - 0.5;
    }
    if k == 1 {
        if x < -0.25 {
            return -2.0 * (e - (x + 0.5));
        }
        return 1.0 + 2.0 * (x - e);
    }
    if k <= -2 || k > 56 {
        // suffice to return exp(x)-1
        let y = 1.0 - (e - x);
        let y = with_hi(y, hi(y).wrapping_add(k << 20)); // add k to y's exponent
        return y - 1.0;
    }
    if k < 20 {
        let t = from_hi(0x3ff0_0000 - (0x20_0000 >> k)); // t = 1-2^-k
        let y = t - (e - x);
        with_hi(y, hi(y).wrapping_add(k << 20)) // add k to y's exponent
    } else {
        let t = from_hi((0x3ff - k) << 20); // 2^-k
        let mut y = x - (e + t);
        y += 1.0;
        with_hi(y, hi(y).wrapping_add(k << 20)) // add k to y's exponent
    }
}

// ---------------------------------------------------------------------------------------------
// s_scalbn.c (with s_copysign.c)
// ---------------------------------------------------------------------------------------------

const TWOM54: f64 = f64::from_bits(0x3C90_0000_0000_0000);
const TINY: f64 = 1.0e-300;

/// fdlibm `copysign(x, y)`: magnitude of `x`, sign bit of `y` (a pure bit operation).
#[inline]
fn copysign(x: f64, y: f64) -> f64 {
    with_hi(x, (hi(x) & 0x7fff_ffff) | (hi(y) & 0x8000_0000_u32 as i32))
}

/// fdlibm `scalbn(x, n)`: `x * 2^n` by exponent manipulation.
fn scalbn(x: f64, n: i32) -> f64 {
    let mut x = x;
    let mut hx = hi(x);
    let lx = lo(x);
    let mut k = (hx & 0x7ff0_0000) >> 20; // extract exponent
    if k == 0 {
        // 0 or subnormal x
        if (lx | (hx & 0x7fff_ffff) as u32) == 0 {
            return x; // +-0
        }
        x *= TWO54;
        hx = hi(x);
        k = ((hx & 0x7ff0_0000) >> 20) - 54;
        if n < -50000 {
            return TINY * x; // underflow
        }
    }
    if k == 0x7ff {
        return x + x; // NaN or Inf
    }
    k = k.wrapping_add(n);
    if k > 0x7fe {
        return HUGE * copysign(HUGE, x); // overflow
    }
    if k > 0 {
        // normal result
        return with_hi(x, (hx & 0x800f_ffff_u32 as i32) | (k << 20));
    }
    if k <= -54 {
        if n > 50000 {
            // in case integer overflow in n+k
            return HUGE * copysign(HUGE, x); // overflow
        }
        return TINY * copysign(TINY, x); // underflow
    }
    k += 54; // subnormal result
    x = with_hi(x, (hx & 0x800f_ffff_u32 as i32) | (k << 20));
    x * TWOM54
}

// ---------------------------------------------------------------------------------------------
// e_pow.c
// ---------------------------------------------------------------------------------------------

const BP: [f64; 2] = [1.0, 1.5];
const DP_H: [f64; 2] = [0.0, f64::from_bits(0x3FE2_B803_4000_0000)];
const DP_L: [f64; 2] = [0.0, f64::from_bits(0x3E4C_FDEB_43CF_D006)];
const TWO53: f64 = f64::from_bits(0x4340_0000_0000_0000);
const L1: f64 = f64::from_bits(0x3FE3_3333_3333_3303);
const L2: f64 = f64::from_bits(0x3FDB_6DB6_DB6F_ABFF);
const L3: f64 = f64::from_bits(0x3FD5_5555_518F_264D);
const L4: f64 = f64::from_bits(0x3FD1_7460_A91D_4101);
const L5: f64 = f64::from_bits(0x3FCD_864A_93C9_DB65);
const L6: f64 = f64::from_bits(0x3FCA_7E28_4A45_4EEF);
const LG2_: f64 = f64::from_bits(0x3FE6_2E42_FEFA_39EF);
const LG2_H: f64 = f64::from_bits(0x3FE6_2E43_0000_0000);
const LG2_L: f64 = f64::from_bits(0xBE20_5C61_0CA8_6C39);
/// `ovt = 8.0085662595372944372e-0017` of `e_pow.c` (-(1024-log2(ovfl+.5ulp))), nearest double.
const OVT: f64 = f64::from_bits(0x3c97_1547_652b_82fe);
const CP: f64 = f64::from_bits(0x3FEE_C709_DC3A_03FD);
const CP_H: f64 = f64::from_bits(0x3FEE_C709_E000_0000);
const CP_L: f64 = f64::from_bits(0xBE3E_2FE0_145B_01F5);
const IVLN2: f64 = f64::from_bits(0x3FF7_1547_652B_82FE);
const IVLN2_H: f64 = f64::from_bits(0x3FF7_1547_6000_0000);
const IVLN2_L: f64 = f64::from_bits(0x3E54_AE0B_F85D_DF44);

/// `StrictMath.pow(x, y)` / `Math.pow(x, y)`: `x^y` (fdlibm `__ieee754_pow`).
pub fn pow(x: f64, y: f64) -> f64 {
    let hx = hi(x);
    let lx = lo(x);
    let hy = hi(y);
    let ly = lo(y);
    let mut ix = hx & 0x7fff_ffff;
    let iy = hy & 0x7fff_ffff;

    // y == zero: x**0 = 1
    if (iy as u32 | ly) == 0 {
        return 1.0;
    }

    // +-NaN return x+y
    if ix > 0x7ff0_0000
        || (ix == 0x7ff0_0000 && lx != 0)
        || iy > 0x7ff0_0000
        || (iy == 0x7ff0_0000 && ly != 0)
    {
        return x + y;
    }

    // determine if y is an odd int when x < 0
    // yisint = 0 ... y is not an integer
    // yisint = 1 ... y is an odd int
    // yisint = 2 ... y is an even int
    let mut yisint: i32 = 0;
    if hx < 0 {
        if iy >= 0x4340_0000 {
            yisint = 2; // even integer y
        } else if iy >= 0x3ff0_0000 {
            let k = (iy >> 20) - 0x3ff; // exponent
            if k > 20 {
                let j = ly >> (52 - k);
                if (j << (52 - k)) == ly {
                    yisint = 2 - (j & 1) as i32;
                }
            } else if ly == 0 {
                let j = iy >> (20 - k);
                if (j << (20 - k)) == iy {
                    yisint = 2 - (j & 1);
                }
            }
        }
    }

    // special value of y
    if ly == 0 {
        if iy == 0x7ff0_0000 {
            // y is +-inf
            if ((ix.wrapping_sub(0x3ff0_0000)) as u32 | lx) == 0 {
                return f64::NAN; // inf**+-1 is NaN  (C: y - y)
            } else if ix >= 0x3ff0_0000 {
                // (|x|>1)**+-inf = inf,0
                return if hy >= 0 { y } else { 0.0 };
            } else {
                // (|x|<1)**-,+inf = inf,0
                return if hy < 0 { -y } else { 0.0 };
            }
        }
        if iy == 0x3ff0_0000 {
            // y is +-1
            return if hy < 0 { 1.0 / x } else { x };
        }
        if hy == 0x4000_0000 {
            return x * x; // y is 2
        }
        if hy == 0x3fe0_0000 && hx >= 0 {
            // y is 0.5, x >= +0: IEEE sqrt (correctly rounded, as C sqrt)
            return x.sqrt();
        }
    }

    // ax = fabs(x)
    let mut ax = x.abs();
    // special value of x
    if lx == 0 && (ix == 0x7ff0_0000 || ix == 0 || ix == 0x3ff0_0000) {
        let mut z = ax; // x is +-0,+-inf,+-1
        if hy < 0 {
            z = 1.0 / z; // z = (1/|x|)
        }
        if hx < 0 {
            if (ix.wrapping_sub(0x3ff0_0000) | yisint) == 0 {
                z = f64::NAN; // (-1)**non-int is NaN  (C: (z-z)/(z-z))
            } else if yisint == 1 {
                z = -z; // (x<0)**odd = -(|x|**odd)
            }
        }
        return z;
    }

    let mut n: i32 = (hx >> 31) + 1;

    // (x<0)**(non-int) is NaN
    if (n | yisint) == 0 {
        return f64::NAN; // C: (x-x)/(x-x)
    }

    let mut s = 1.0; // s (sign of result -ve**odd) = -1 else = 1
    if (n | (yisint - 1)) == 0 {
        s = -1.0; // (-ve)**(odd int)
    }

    // |y| is huge
    let (t1, t2) = if iy > 0x41e0_0000 {
        // if |y| > 2**31
        if iy > 0x43f0_0000 {
            // if |y| > 2**64, must o/uflow
            if ix <= 0x3fef_ffff {
                return if hy < 0 { HUGE * HUGE } else { TINY * TINY };
            }
            if ix >= 0x3ff0_0000 {
                return if hy > 0 { HUGE * HUGE } else { TINY * TINY };
            }
        }
        // over/underflow if x is not close to one
        if ix < 0x3fef_ffff {
            return if hy < 0 {
                s * HUGE * HUGE
            } else {
                s * TINY * TINY
            };
        }
        if ix > 0x3ff0_0000 {
            return if hy > 0 {
                s * HUGE * HUGE
            } else {
                s * TINY * TINY
            };
        }
        // now |1-x| is tiny <= 2**-20, suffice to compute
        // log(x) by x-x^2/2+x^3/3-x^4/4
        let t = ax - 1.0; // t has 20 trailing zeros
        let w = (t * t) * (0.5 - t * (THIRD - t * 0.25));
        let u = IVLN2_H * t; // ivln2_h has 21 sig. bits
        let v = t * IVLN2_L - w * IVLN2;
        let t1 = with_lo(u + v, 0);
        (t1, v - (t1 - u))
    } else {
        n = 0;
        // take care subnormal number
        if ix < 0x0010_0000 {
            ax *= TWO53;
            n -= 53;
            ix = hi(ax);
        }
        n += (ix >> 20) - 0x3ff;
        let j = ix & 0x000f_ffff;
        // determine interval
        ix = j | 0x3ff0_0000; // normalize ix
        let k: usize;
        if j <= 0x3988E {
            k = 0; // |x|<sqrt(3/2)
        } else if j < 0xBB67A {
            k = 1; // |x|<sqrt(3)
        } else {
            k = 0;
            n += 1;
            ix -= 0x0010_0000;
        }
        ax = with_hi(ax, ix);

        // compute ss = s_h+s_l = (x-1)/(x+1) or (x-1.5)/(x+1.5)
        let u = ax - BP[k]; // bp[0]=1.0, bp[1]=1.5
        let v = 1.0 / (ax + BP[k]);
        let ss = u * v;
        let s_h = with_lo(ss, 0);
        // t_h=ax+bp[k] High
        let t_h = from_hi(((ix >> 1) | 0x2000_0000) + 0x0008_0000 + ((k as i32) << 18));
        let t_l = ax - (t_h - BP[k]);
        let s_l = v * ((u - s_h * t_h) - s_h * t_l);
        // compute log(ax)
        let mut s2 = ss * ss;
        let mut r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))));
        r += s_l * (s_h + ss);
        s2 = s_h * s_h;
        let t_h = with_lo(3.0 + s2 + r, 0);
        let t_l = r - ((t_h - 3.0) - s2);
        // u+v = ss*(1+...)
        let u = s_h * t_h;
        let v = s_l * t_h + t_l * ss;
        // 2/(3log2)*(ss+...)
        let p_h = with_lo(u + v, 0);
        let p_l = v - (p_h - u);
        let z_h = CP_H * p_h; // cp_h+cp_l = 2/(3*log2)
        let z_l = CP_L * p_h + p_l * CP + DP_L[k];
        // log2(ax) = (ss+..)*2/(3*log2) = n + dp_h + z_h + z_l
        let t = f64::from(n);
        let t1 = with_lo(((z_h + z_l) + DP_H[k]) + t, 0);
        (t1, z_l - (((t1 - t) - DP_H[k]) - z_h))
    };

    // split up y into y1+y2 and compute (y1+y2)*(t1+t2)
    let y1 = with_lo(y, 0);
    let p_l = (y - y1) * t1 + y * t2;
    let mut p_h = y1 * t1;
    let mut z = p_l + p_h;
    let j = hi(z);
    let i = lo(z);
    if j >= 0x4090_0000 {
        // z >= 1024
        if ((j - 0x4090_0000) as u32 | i) != 0 {
            return s * HUGE * HUGE; // overflow  (z > 1024)
        } else if p_l + OVT > z - p_h {
            return s * HUGE * HUGE; // overflow
        }
    } else if (j & 0x7fff_ffff) >= 0x4090_cc00 {
        // z <= -1075
        if ((j as u32).wrapping_sub(0xc090_cc00) | i) != 0 {
            return s * TINY * TINY; // underflow  (z < -1075)
        } else if p_l <= z - p_h {
            return s * TINY * TINY; // underflow
        }
    }

    // compute 2**(p_h+p_l)
    let i = j & 0x7fff_ffff;
    let mut k = (i >> 20) - 0x3ff;
    n = 0;
    if i > 0x3fe0_0000 {
        // if |z| > 0.5, set n = [z+0.5]
        n = j.wrapping_add(0x0010_0000 >> (k + 1));
        k = ((n & 0x7fff_ffff) >> 20) - 0x3ff; // new k for n
        let t = from_hi(n & !(0x000f_ffff >> k));
        n = ((n & 0x000f_ffff) | 0x0010_0000) >> (20 - k);
        if j < 0 {
            n = -n;
        }
        p_h -= t;
    }
    let t = with_lo(p_l + p_h, 0);
    let u = t * LG2_H;
    let v = (p_l - (t - p_h)) * LG2_ + t * LG2_L;
    z = u + v;
    let w = v - (z - u);
    let t = z * z;
    let t1 = z - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    let r = (z * t1) / (t1 - 2.0) - (w + z * w);
    z = 1.0 - (r - z);
    let j = hi(z).wrapping_add(n << 20);
    if (j >> 20) <= 0 {
        z = scalbn(z, n); // subnormal output
    } else {
        z = with_hi(z, hi(z).wrapping_add(n << 20));
    }
    s * z
}

// ---------------------------------------------------------------------------------------------
// Math.round / Math.max / Math.min, from the Java SE 17 API documentation
// ---------------------------------------------------------------------------------------------

/// 2^63 = -(Long.MIN_VALUE); the smallest double >= Long.MAX_VALUE.
const TWO63: f64 = f64::from_bits(0x43e0_0000_0000_0000);

/// `Math.round(double)`: "the closest `long` to the argument, with ties rounding to positive
/// infinity". NaN gives 0; -inf and any value <= `Long.MIN_VALUE` give `Long.MIN_VALUE`; +inf and
/// any value >= `Long.MAX_VALUE` give `Long.MAX_VALUE`.
pub fn round(x: f64) -> i64 {
    if x.is_nan() {
        return 0;
    }
    if x >= TWO63 {
        return i64::MAX;
    }
    if x <= -TWO63 {
        return i64::MIN;
    }
    // Here |x| < 2^63. `floor` is exact; `x - fl` is exact (in [0, 1), on x's ulp grid), and
    // `fl + 1.0` is only taken for non-integral x, where |x| < 2^52 so it is exact as well.
    let fl = x.floor();
    let r = if x - fl >= 0.5 { fl + 1.0 } else { fl };
    r as i64
}

/// `Math.max(double, double)`: the argument closer to +inf; NaN if either is NaN; -0.0 is
/// strictly smaller than +0.0.
pub fn max(a: f64, b: f64) -> f64 {
    if a.is_nan() {
        return a;
    }
    if b.is_nan() {
        return b;
    }
    if a == 0.0 && b == 0.0 {
        // signed zeros: +0.0 if either is +0.0
        return if a.is_sign_negative() { b } else { a };
    }
    if a >= b {
        a
    } else {
        b
    }
}

/// `Math.min(double, double)`: the argument closer to -inf; NaN if either is NaN; -0.0 is
/// strictly smaller than +0.0.
pub fn min(a: f64, b: f64) -> f64 {
    if a.is_nan() {
        return a;
    }
    if b.is_nan() {
        return b;
    }
    if a == 0.0 && b == 0.0 {
        // signed zeros: -0.0 if either is -0.0
        return if a.is_sign_negative() { a } else { b };
    }
    if a <= b {
        a
    } else {
        b
    }
}
