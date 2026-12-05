// Written for rgatk from docs/superpowers/research/2026-12-05-java-behaviour-specs/double-to-string.md
// (section 9: "use arbitrary-precision integers for the big-number path") and the Java SE 17 API
// documentation; no OpenJDK source consulted.

//! A small unsigned arbitrary-precision integer, just enough for the big-number path of the digit
//! generator: construction from `F' * 5^a * 2^b`, multiplication by small factors, comparison,
//! subtraction and a one-decimal-digit quotient.

use std::cmp::Ordering;

/// Unsigned integer as base-2^32 limbs, least significant first, without high zero limbs.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Big {
    limbs: Vec<u32>,
}

/// 5^13, the largest power of five below 2^32.
const POW5_13: u32 = 1_220_703_125;

impl Big {
    pub(super) fn from_u64(v: u64) -> Big {
        let mut b = Big {
            limbs: vec![v as u32, (v >> 32) as u32],
        };
        b.trim();
        b
    }

    fn trim(&mut self) {
        while self.limbs.last() == Some(&0) {
            self.limbs.pop();
        }
    }

    /// Number of significant bits (0 for zero).
    pub(super) fn bit_len(&self) -> u32 {
        match self.limbs.last() {
            None => 0,
            Some(&top) => 32 * (self.limbs.len() as u32 - 1) + (32 - top.leading_zeros()),
        }
    }

    /// `self *= k`.
    pub(super) fn mul_small(&mut self, k: u32) {
        let mut carry = 0u64;
        for l in &mut self.limbs {
            let t = *l as u64 * k as u64 + carry;
            *l = t as u32;
            carry = t >> 32;
        }
        if carry != 0 {
            self.limbs.push(carry as u32);
        }
        self.trim();
    }

    /// `self *= 5^e`.
    pub(super) fn mul_pow5(&mut self, mut e: u32) {
        while e >= 13 {
            self.mul_small(POW5_13);
            e -= 13;
        }
        if e > 0 {
            self.mul_small(5u32.pow(e));
        }
    }

    /// `self <<= bits`.
    pub(super) fn shl(&mut self, bits: u32) {
        if self.limbs.is_empty() {
            return;
        }
        let words = (bits / 32) as usize;
        let rest = bits % 32;
        if rest != 0 {
            let mut carry = 0u32;
            for l in &mut self.limbs {
                let v = *l;
                *l = (v << rest) | carry;
                carry = v >> (32 - rest);
            }
            if carry != 0 {
                self.limbs.push(carry);
            }
        }
        if words > 0 {
            self.limbs.splice(0..0, std::iter::repeat_n(0, words));
        }
    }

    /// `self += other`.
    pub(super) fn add_assign(&mut self, other: &Big) {
        if self.limbs.len() < other.limbs.len() {
            self.limbs.resize(other.limbs.len(), 0);
        }
        let mut carry = 0u64;
        for (i, l) in self.limbs.iter_mut().enumerate() {
            let t = *l as u64 + other.limbs.get(i).copied().unwrap_or(0) as u64 + carry;
            *l = t as u32;
            carry = t >> 32;
            if carry == 0 && i >= other.limbs.len() {
                break;
            }
        }
        if carry != 0 {
            self.limbs.push(carry as u32);
        }
    }

    /// `self -= q * other`; the result must not be negative.
    fn sub_mul_small(&mut self, other: &Big, q: u32) {
        if q == 0 {
            return;
        }
        let mut borrow = 0u64; // amount still to subtract at the current limb, < 2^33
        for (i, l) in self.limbs.iter_mut().enumerate() {
            let sub = other.limbs.get(i).copied().unwrap_or(0) as u64 * q as u64 + borrow;
            if sub == 0 && i >= other.limbs.len() {
                break;
            }
            let low = sub as u32;
            let (v, under) = l.overflowing_sub(low);
            *l = v;
            borrow = (sub >> 32) + under as u64;
        }
        debug_assert_eq!(borrow, 0, "Big::sub_mul_small underflow");
        self.trim();
    }

    /// `self >> sh`; callers ensure the result is below 2^96 (only 160 bits from bit `sh` up are
    /// read).
    fn shr_u128(&self, sh: u32) -> u128 {
        let words = (sh / 32) as usize;
        let rest = sh % 32;
        let mut acc = 0u128;
        // Five limbs cover 128 bits after a shift of up to 31.
        for j in (0..5).rev() {
            let limb = self.limbs.get(words + j).copied().unwrap_or(0) as u128;
            acc = (acc << 32) | limb;
        }
        acc >> rest
    }

    /// Replaces `self` by `self mod d` and returns `floor(self / d)`, which must be below 2^32
    /// (the generator only asks for one decimal digit). `d` must not be zero.
    pub(super) fn div_rem_small_quotient(&mut self, d: &Big) -> u32 {
        // Estimate from the top 64 bits of d: q_est = floor(top(self) / (top(d) + 1)) never exceeds
        // the true quotient and is at most a few below it; finish by subtraction.
        let sh = d.bit_len().saturating_sub(64);
        let d_top = d.shr_u128(sh);
        let n_top = self.shr_u128(sh);
        let mut q = if sh == 0 {
            (n_top / d_top) as u32
        } else {
            (n_top / (d_top + 1)) as u32
        };
        self.sub_mul_small(d, q);
        while self.cmp(d) != Ordering::Less {
            self.sub_mul_small(d, 1);
            q += 1;
        }
        q
    }

    pub(super) fn cmp(&self, other: &Big) -> Ordering {
        self.limbs
            .len()
            .cmp(&other.limbs.len())
            .then_with(|| self.limbs.iter().rev().cmp(other.limbs.iter().rev()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn to_u128(b: &Big) -> u128 {
        b.shr_u128(0)
    }

    #[test]
    fn arithmetic_matches_u128() {
        let mut a = Big::from_u64(0xdead_beef_1234_5678);
        a.mul_pow5(7);
        assert_eq!(to_u128(&a), 0xdead_beef_1234_5678u128 * 78125);
        a.shl(5);
        assert_eq!(to_u128(&a), 0xdead_beef_1234_5678u128 * 78125 * 32);
        let mut d = Big::from_u64(1);
        d.shl(70);
        let want = to_u128(&a);
        let q = a.div_rem_small_quotient(&d);
        assert_eq!(q as u128, want >> 70);
        assert_eq!(to_u128(&a), want & ((1 << 70) - 1));
        let mut s = Big::from_u64(u64::MAX);
        s.add_assign(&Big::from_u64(1));
        assert_eq!(to_u128(&s), 1u128 << 64);
        assert_eq!(s.bit_len(), 65);
        assert_eq!(Big::default().bit_len(), 0);
    }

    #[test]
    fn quotient_digits_on_large_values() {
        // d = 5^300 * 2^17, n = 7 * d + (d - 1): quotient 7, remainder d - 1.
        let mut d = Big::from_u64(1);
        d.mul_pow5(300);
        d.shl(17);
        let mut n = d.clone();
        n.mul_small(8);
        n.sub_mul_small(&Big::from_u64(1), 1);
        let q = n.div_rem_small_quotient(&d);
        assert_eq!(q, 7);
        let mut r1 = n.clone();
        r1.add_assign(&Big::from_u64(1));
        assert_eq!(r1.cmp(&d), Ordering::Equal);
    }
}
