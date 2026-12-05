// Written for rgatk from docs/superpowers/research/2026-12-05-java-behaviour-specs/double-to-string.md
// (sections 4-7) and formatter.md (section 2) and the Java SE 17 API documentation; no OpenJDK
// source consulted.

//! The JDK 17 decimal digit generator behind `Double.toString(double)` and `String.format`'s
//! `%f` / `%e`: a digit string d1..dn and an exponent X with |v| ~ 0.d1..dn * 10^X.
//!
//! Section numbers below refer to `double-to-string.md`.

use std::cmp::Ordering;
use std::sync::OnceLock;

use super::big::Big;

/// Which caller the digits are for; they differ only in the forced second digit (section 6.4
/// step 2).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Mode {
    /// `Double.toString`: low and high are reset after the first digit only when K < -3 or K >= 8.
    ToString,
    /// `java.util.Formatter` (`formatter.md` section 2): always reset.
    Format,
}

/// Decimal digits (values 0..=9, not ASCII) and exponent X: the value is 0.d1d2..dn * 10^X.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Decimal {
    pub(super) digits: Vec<u8>,
    pub(super) exp: i32,
}

/// Digits of |v| for a finite non-zero `v` (the sign bit is ignored).
pub(super) fn digits(v: f64, mode: Mode) -> Decimal {
    let bits = v.to_bits() & !(1u64 << 63);
    debug_assert!(
        bits != 0 && bits < 0x7ff0_0000_0000_0000,
        "finite non-zero only"
    );

    // Section 4: |v| = F * 2^(E - 52) with 2^52 <= F < 2^53, and P significant bits.
    let stored_exp = (bits >> 52) as i32;
    let frac = bits & ((1u64 << 52) - 1);
    let (f, e, p) = if stored_exp == 0 {
        let p = 64 - frac.leading_zeros() as i32;
        let shift = 53 - p;
        (frac << shift, -1022 - shift, p)
    } else {
        (frac | (1u64 << 52), stored_exp - 1023, 53)
    };
    let tz = f.trailing_zeros() as i32;
    let n = 53 - tz; // bits of F from the leading one to the lowest set bit
    let f_odd = f >> tz; // F'
    let t = (n - 1 - e).max(0); // binary digits after the point

    if t == 0 && e <= 62 {
        return integer_digits(f_odd << (e - (n - 1)), e);
    }

    // Section 5.1: the exponent estimate K, bit for bit in double arithmetic.
    let m = (f - (1u64 << 52)) as f64 / (1u64 << 52) as f64 + 1.0;
    let c1 = 0.289529654;
    let c2 = 0.176091259;
    // log10(2) to fifteen decimals, deliberately not f64::consts::LOG10_2.
    #[allow(clippy::approx_constant)]
    let c3 = 0.301029995663981;
    let k = ((m - 1.5) * c1 + c2 + e as f64 * c3).floor() as i32;

    // Section 5.2: B = F' 5^fb 2^tb, S = 5^fs 2^ts, M = 5^fm 2^tm.
    let fb = (-k).max(0);
    let fs = k.max(0);
    let fm = fb;
    let db = e - (n - 1) - k; // tb - ts
    let dm = e - p - k - i32::from(n == 1); // tm - ts
    let ts = -(db.min(dm).min(0));
    let tb = ts + db;
    let tm = ts + dm;

    // Section 5.3: the arithmetic path.
    let lambda_b = n + tb + pow5_bits(fb);
    let lambda_10s = ts + 1 + pow5_bits(fs + 1);
    if lambda_b < 64 && lambda_10s < 64 {
        let b = (f_odd as u128 * 5u128.pow(fb as u32)) << tb;
        let s = 5u128.pow(fs as u32) << ts;
        let mm = 5u128.pow(fm as u32) << tm;
        let mut w = Word {
            r: b as i64,
            s: s as i64,
            ten_s: (10 * s) as i64,
            m: mm as i64,
        };
        generate(&mut w, k, mode)
    } else {
        let mut b = Big::from_u64(f_odd);
        b.mul_pow5(fb as u32);
        b.shl(tb as u32);
        let mut s = Big::from_u64(1);
        s.mul_pow5(fs as u32);
        s.shl(ts as u32);
        let mut mm = Big::from_u64(1);
        mm.mul_pow5(fm as u32);
        mm.shl(tm as u32);
        let mut ten_s = s.clone();
        ten_s.mul_small(10);
        let mut w = Wide {
            r: b,
            s,
            ten_s,
            m: mm,
            scratch: Big::default(),
        };
        generate(&mut w, k, mode)
    }
}

/// L(i) = ceil(log2(5^i)): 0 for i = 0, otherwise the bit length of 5^i.
fn pow5_bits(i: i32) -> i32 {
    static TABLE: OnceLock<Vec<i32>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        let mut t = vec![0];
        let mut p = Big::from_u64(1);
        for _ in 1..400 {
            p.mul_small(5);
            t.push(p.bit_len() as i32);
        }
        t
    });
    table[i as usize]
}

/// Section 4.1: integers below 2^63, from the exact value `int` with exponent `e` (|v| = int,
/// 2^e <= int < 2^(e+1)).
fn integer_digits(int: u64, e: i32) -> Decimal {
    let p = e - 54;
    // k = number of decimal digits of 2^p, minus one (0 when p < 2).
    let k = if p >= 2 {
        decimal_len(1u64 << p) as i32 - 1
    } else {
        0
    };
    let mut i = int;
    if k > 0 {
        let pow = 10u64.pow(k as u32);
        let (q, rem) = (i / pow, i % pow);
        i = if rem >= pow / 2 { q + 1 } else { q };
    }
    let exp = decimal_len(i) as i32 + k;
    let mut digits: Vec<u8> = i.to_string().bytes().map(|c| c - b'0').collect();
    while digits.len() > 1 && digits.last() == Some(&0) {
        digits.pop();
    }
    Decimal { digits, exp }
}

fn decimal_len(mut v: u64) -> u32 {
    let mut n = 1;
    while v >= 10 {
        v /= 10;
        n += 1;
    }
    n
}

/// One arithmetic path's state: running remainder r, scale S and bound m (section 6.1).
trait Path {
    /// One step: (q, low, high).
    fn step(&mut self) -> (u8, bool, bool);
    /// 2r compared with 10S (section 7.1).
    fn tie(&self) -> Ordering;
}

/// The 64-bit word path, with its two's-complement overflow (section 6.3).
struct Word {
    r: i64,
    s: i64,
    ten_s: i64,
    m: i64,
}

impl Path for Word {
    fn step(&mut self) -> (u8, bool, bool) {
        let q = (self.r / self.s) as u8;
        self.r = 10 * (self.r % self.s); // below 10S < 2^63
        self.m = self.m.wrapping_mul(10);
        if self.m <= 0 {
            // Bound overflow onto a non-positive stored value: both low and high.
            return (q, true, true);
        }
        let low = self.r < self.m;
        let high = self.r.wrapping_add(self.m) > self.ten_s; // strict; a wrapped sum is negative
        (q, low, high)
    }

    fn tie(&self) -> Ordering {
        (2 * self.r as i128).cmp(&(self.ten_s as i128))
    }
}

/// The big-number path: exact arithmetic, non-strict high test (section 6.2).
struct Wide {
    r: Big,
    s: Big,
    ten_s: Big,
    m: Big,
    scratch: Big,
}

impl Path for Wide {
    fn step(&mut self) -> (u8, bool, bool) {
        let q = self.r.div_rem_small_quotient(&self.s) as u8;
        self.r.mul_small(10);
        self.m.mul_small(10);
        let low = self.r.cmp(&self.m) == Ordering::Less;
        self.scratch.clone_from(&self.r);
        self.scratch.add_assign(&self.m);
        let high = self.scratch.cmp(&self.ten_s) != Ordering::Less;
        (q, low, high)
    }

    fn tie(&self) -> Ordering {
        let mut two_r = self.r.clone();
        two_r.shl(1);
        two_r.cmp(&self.ten_s)
    }
}

/// Sections 6.4 and 7: the digit loop and the final rounding.
fn generate(path: &mut impl Path, mut k: i32, mode: Mode) -> Decimal {
    let mut digits = Vec::with_capacity(20);
    let (q, mut low, mut high) = path.step();
    if q == 0 && !high {
        k -= 1; // estimate one too high: drop the 0
    } else {
        digits.push(q); // possibly a kept leading 0 (section 7.2)
    }
    let force = match mode {
        Mode::ToString => !(-3..8).contains(&k),
        Mode::Format => true,
    };
    if force {
        low = false;
        high = false;
    }
    while !low && !high {
        let (q, l, h) = path.step();
        digits.push(q);
        low = l;
        high = h;
    }
    let mut exp = k + 1;
    let up = match (low, high) {
        (false, true) => true,
        (true, true) => match path.tie() {
            Ordering::Greater => true,
            Ordering::Equal => digits.last().is_some_and(|d| d % 2 == 1),
            Ordering::Less => false,
        },
        _ => false,
    };
    if up {
        round_up(&mut digits, &mut exp);
    }
    Decimal { digits, exp }
}

/// Adds one to the last digit with carry; if every digit is 9 the string becomes `1` followed
/// by zeros (same length) and `exp` grows by one (section 7.1).
pub(super) fn round_up(digits: &mut [u8], exp: &mut i32) {
    for d in digits.iter_mut().rev() {
        if *d == 9 {
            *d = 0;
        } else {
            *d += 1;
            return;
        }
    }
    if let Some(first) = digits.first_mut() {
        *first = 1;
        *exp += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dec(bits: u64, mode: Mode) -> (String, i32) {
        let d = digits(f64::from_bits(bits), mode);
        (
            d.digits.iter().map(|x| char::from(b'0' + x)).collect(),
            d.exp,
        )
    }

    #[test]
    fn worked_examples() {
        use Mode::ToString as T;
        assert_eq!(dec(0x3fb9_9999_9999_999a, T), ("1".into(), 0)); // 0.1
        assert_eq!(dec(0x0000_0000_0000_0001, T), ("49".into(), -323));
        assert_eq!(dec(0x0000_0000_0000_0002, T), ("10".into(), -322)); // kept leading zero
        assert_eq!(
            dec(0x44b5_2d02_c7e1_4af6, T),
            ("9999999999999999".into(), 23)
        ); // 1e23
        assert_eq!(
            dec(0x4560_0000_0061_f086, T),
            ("1547425051312128".into(), 27)
        );
        assert_eq!(
            dec(0x4539_5378_0119_1dfd, T),
            ("30617315596860195".into(), 26)
        ); // sum overflow
        assert_eq!(
            dec(0x43ab_c16d_674e_c7ff, T),
            ("99999999999999987".into(), 18)
        );
        assert_eq!(dec(0x3ff0_0000_0000_0000, T), ("1".into(), 1));
        // 2^62 (integer procedure, k = 2).
        assert_eq!(
            dec(0x43d0_0000_0000_0000, T),
            ("46116860184273879".into(), 19)
        );
    }

    #[test]
    fn pow5_bit_lengths() {
        assert_eq!((0..5).map(pow5_bits).collect::<Vec<_>>(), [0, 3, 5, 7, 10]);
    }

    #[test]
    fn round_up_carries() {
        let mut d = vec![0, 9];
        let mut x = 5;
        round_up(&mut d, &mut x);
        assert_eq!((d, x), (vec![1, 0], 5));
        let mut d = vec![9, 9];
        round_up(&mut d, &mut x);
        assert_eq!((d, x), (vec![1, 0], 6));
    }
}
