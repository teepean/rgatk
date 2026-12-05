//! Shared test support for the HaplotypeCaller-plan fixtures (`tests/data/hc/`).
//!
//! `XorShift64` and `Fnv64` have Java twins in `scripts/oracle/java-fixtures-hc.jsh`; bulk
//! comparisons regenerate the same inputs on both sides and compare digests of the outputs.
#![allow(dead_code)]

/// xorshift64 (Marsaglia 13/7/17): `s ^= s << 13; s ^= s >> 7; s ^= s << 17;` (logical shifts,
/// Java `<<`, `>>>`, `<<` on `long`), returning the new state.
pub struct XorShift64(pub u64);

/// The default seed of every digest section unless that section says otherwise.
pub const SEED: u64 = 0x9E37_79B9_7F4A_7C15;

impl XorShift64 {
    pub fn new(seed: u64) -> Self {
        XorShift64(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut s = self.0;
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        self.0 = s;
        s
    }
}

/// `u / 2^64` in `[0, 1)` from the top 53 bits: Java `(u >>> 11) * 0x1.0p-53`.
pub fn u01(u: u64) -> f64 {
    (u >> 11) as f64 * f64::from_bits(0x3CA0_0000_0000_0000) // 2^-53
}

/// FNV-1a 64-bit digest.
pub struct Fnv64(pub u64);

impl Default for Fnv64 {
    fn default() -> Self {
        Self::new()
    }
}

impl Fnv64 {
    pub fn new() -> Self {
        Fnv64(0xcbf2_9ce4_8422_2325)
    }

    pub fn bytes(&mut self, b: &[u8]) {
        for &x in b {
            self.0 ^= x as u64;
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }

    /// Raw bits, 8 bytes little-endian; every NaN folds as `0x7ff8000000000000`.
    pub fn f64(&mut self, v: f64) {
        let bits = if v.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            v.to_bits()
        };
        self.bytes(&bits.to_le_bytes());
    }

    pub fn i64(&mut self, v: i64) {
        self.bytes(&v.to_le_bytes());
    }

    /// UTF-8 bytes followed by `0x0A`.
    pub fn str(&mut self, s: &str) {
        self.bytes(s.as_bytes());
        self.bytes(b"\n");
    }

    pub fn finish(&self) -> u64 {
        self.0
    }
}

/// Reads `tests/data/hc/<name>`.
pub fn fixture(name: &str) -> String {
    let path = format!("{}/tests/data/hc/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// Parses 16 hex digits as raw `f64` bits.
pub fn f64_hex(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap_or_else(|e| panic!("{s}: {e}")))
}

/// Formats raw `f64` bits as 16 lower-case hex digits (Java `%016x` of the raw long bits).
pub fn hex(v: f64) -> String {
    format!("{:016x}", v.to_bits())
}

/// Bit equality, with any NaN equal to any NaN.
pub fn same_f64(a: f64, b: f64) -> bool {
    (a.is_nan() && b.is_nan()) || a.to_bits() == b.to_bits()
}

/// Twin of the jsh `specialDoubles()`: ±0, ±min subnormal, ±max subnormal, ±MIN_NORMAL, ±1,
/// ±MAX_VALUE, ±inf, NaN, `1e<k>` for k in -330..=310 (correctly rounded decimal literal, as Java
/// `Double.parseDouble`), 1 ± ulp(1), nextUp/nextDown(1); de-duplicated by raw bits, first kept.
pub fn special_doubles() -> Vec<f64> {
    let mut l = Vec::new();
    for d in [
        0.0,
        f64::from_bits(1),
        f64::from_bits(0x000f_ffff_ffff_ffff),
        f64::MIN_POSITIVE,
        1.0,
        f64::MAX,
        f64::INFINITY,
    ] {
        l.push(d);
        l.push(-d);
    }
    l.push(f64::NAN);
    for k in -330..=310 {
        l.push(format!("1e{k}").parse::<f64>().unwrap());
    }
    l.push(1.0 + f64::EPSILON);
    l.push(1.0 - f64::EPSILON);
    l.push(1.0f64.next_up());
    l.push(1.0f64.next_down());
    let mut seen = std::collections::HashSet::new();
    l.into_iter().filter(|d| seen.insert(d.to_bits())).collect()
}
