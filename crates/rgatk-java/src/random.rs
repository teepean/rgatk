//! `java.util.Random`: the 48-bit linear congruential generator.
//!
//! Sources: the Java SE 17 API specification of `java.util.Random`
//! (docs.oracle.com/en/java/javase/17/docs/api/java.base/java/util/Random.html). No OpenJDK
//! source was consulted. The specification defines the generator (multiplier 0x5DEECE66D,
//! addend 0xB, 48-bit state, seed scrambled by XOR with the multiplier) and the algorithm of
//! each method.

use crate::jmath;

/// Seed GATK uses for its fixed-seed `Utils.getRandomGenerator()`.
pub const GATK_RANDOM_SEED: i64 = 47382911;

const MULTIPLIER: i64 = 0x5DEECE66D;
const ADDEND: i64 = 0xB;
const MASK: i64 = (1 << 48) - 1;

#[derive(Clone, Debug, PartialEq)]
pub struct JavaRandom {
    seed: i64,
    /// Second value of the polar method, held for the next `next_gaussian` call.
    next_next_gaussian: Option<f64>,
}

impl JavaRandom {
    /// `new Random(seed)`: the state is `(seed ^ 0x5DEECE66D) & (2^48 - 1)`.
    pub fn new(seed: i64) -> Self {
        JavaRandom {
            seed: (seed ^ MULTIPLIER) & MASK,
            next_next_gaussian: None,
        }
    }

    /// The current 48-bit generator state (not the constructor argument). It does not include the
    /// cached second Gaussian; to compare full generator state use `==` (`PartialEq`).
    pub fn seed(&self) -> i64 {
        self.seed
    }

    /// `next(bits)`: advance the state and return its top `bits` bits as a signed 32-bit int.
    fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(MULTIPLIER).wrapping_add(ADDEND) & MASK;
        // The state is non-negative (48 bits), so an arithmetic shift equals the logical one.
        (self.seed >> (48 - bits)) as i32
    }

    pub fn next_int(&mut self) -> i32 {
        self.next(32)
    }

    /// `nextInt(bound)`; panics when `bound <= 0` (Java throws IllegalArgumentException).
    pub fn next_int_bounded(&mut self, bound: i32) -> i32 {
        assert!(bound > 0, "bound must be positive");
        if bound.count_ones() == 1 {
            // Power of two: take the high-order bits.
            return ((bound as i64 * self.next(31) as i64) >> 31) as i32;
        }
        loop {
            let bits = self.next(31);
            let val = bits % bound;
            // Reject draws from the incomplete final block (the sum overflows int in Java).
            if bits.wrapping_sub(val).wrapping_add(bound - 1) >= 0 {
                return val;
            }
        }
    }

    pub fn next_long(&mut self) -> i64 {
        let hi = (self.next(32) as i64) << 32;
        hi.wrapping_add(self.next(32) as i64)
    }

    pub fn next_boolean(&mut self) -> bool {
        self.next(1) != 0
    }

    pub fn next_double(&mut self) -> f64 {
        let hi = (self.next(26) as i64) << 27;
        (hi + self.next(27) as i64) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// `nextGaussian()`: the polar method, using StrictMath.log and StrictMath.sqrt.
    pub fn next_gaussian(&mut self) -> f64 {
        if let Some(v) = self.next_next_gaussian.take() {
            return v;
        }
        loop {
            let v1 = 2.0 * self.next_double() - 1.0;
            let v2 = 2.0 * self.next_double() - 1.0;
            let s = v1 * v1 + v2 * v2;
            if s < 1.0 && s != 0.0 {
                let multiplier = (-2.0 * jmath::log(s) / s).sqrt();
                self.next_next_gaussian = Some(v2 * multiplier);
                return v1 * multiplier;
            }
        }
    }
}
