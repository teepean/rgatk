//! Shared test support for the JVM fixtures under `tests/data/` (written by
//! `scripts/oracle/hc-fixtures.jsh`).
//!
//! `XorShift64`, `u01` and `Fnv64` are copies of the helpers in
//! `crates/rgatk-java/tests/common/mod.rs`, whose Java twins live in both jsh scripts; bulk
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

    pub fn finish(&self) -> u64 {
        self.0
    }
}

/// Reads `tests/data/<name>`.
pub fn fixture(name: &str) -> String {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"))
}

/// Parses 16 hex digits as raw `f64` bits.
pub fn f64_hex(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap_or_else(|e| panic!("{s}: {e}")))
}

/// Parses a comma-separated list of [`f64_hex`] values (empty string: empty list).
pub fn f64_hex_list(s: &str) -> Vec<f64> {
    if s.is_empty() {
        return Vec::new();
    }
    s.split(',').map(f64_hex).collect()
}

/// Java `Double.doubleToLongBits`: the raw bits, with every NaN folded to `0x7ff8000000000000`.
/// The goldens hold Java's bits; a NaN's sign and payload are not portable (x86 makes
/// `0xfff8000000000000` where arm64 makes `0x7ff8000000000000`), and nothing rgatk writes
/// depends on them (`Double.compare`, `Double.hashCode` and the VCF formatter all fold NaN).
pub fn java_bits(v: f64) -> u64 {
    if v.is_nan() {
        0x7ff8_0000_0000_0000
    } else {
        v.to_bits()
    }
}

/// Formats `f64` bits as 16 lower-case hex digits (Java `%016x` of `doubleToLongBits`).
pub fn hex(v: f64) -> String {
    format!("{:016x}", java_bits(v))
}

/// Bit equality, with any NaN equal to any NaN.
pub fn same_f64(a: f64, b: f64) -> bool {
    (a.is_nan() && b.is_nan()) || a.to_bits() == b.to_bits()
}

/// Reports which kernel levels a test exercised, on the real stderr (`eprintln!` is captured by
/// the test harness, so CI logs would not show it), and fails if a level named in
/// `RGATK_REQUIRE_LEVELS` (comma-separated: `scalar`, `sse2`, `avx2`, `avx512`, `neon`) is not
/// available, so that CI can insist on a level instead of skipping it silently.
pub fn report_levels(what: &str) {
    use rgatk_hc::pairhmm::{available_levels, Level};
    use std::io::Write;
    let all = [
        ("scalar", Level::Scalar),
        ("sse2", Level::Sse2),
        ("avx2", Level::Avx2),
        ("avx512", Level::Avx512),
        ("neon", Level::Neon),
    ];
    let have = available_levels();
    let skipped: Vec<Level> = all
        .iter()
        .map(|&(_, l)| l)
        .filter(|l| !have.contains(l))
        .collect();
    let _ = writeln!(
        std::io::stderr(),
        "{what}: levels {have:?} (skipped: {skipped:?})"
    );
    if let Ok(req) = std::env::var("RGATK_REQUIRE_LEVELS") {
        for name in req.split(',').map(str::trim).filter(|n| !n.is_empty()) {
            let level = all
                .iter()
                .find(|(n, _)| *n == name)
                .unwrap_or_else(|| panic!("RGATK_REQUIRE_LEVELS: unknown level {name:?}"))
                .1;
            assert!(
                have.contains(&level),
                "RGATK_REQUIRE_LEVELS requires {name}, which this CPU does not have"
            );
        }
    }
}

pub mod asmgen;
pub mod chunked;
pub mod clipgen;
pub mod flowcases;
pub mod ggvcfcases;
pub mod readergen;
pub mod vcfcases;
