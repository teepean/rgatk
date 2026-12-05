use std::cmp::Ordering;

// `String.hashCode`, formula as specified in the Java SE 17 API documentation (java.lang.String#hashCode):
// s[0]*31^(n-1) + s[1]*31^(n-2) + ... + s[n-1], over UTF-16 code units, int arithmetic.
/// Java `String.hashCode` over UTF-16 code units, with wrapping arithmetic.
pub fn string_hash_code(s: &str) -> i32 {
    s.encode_utf16()
        .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(c as i32))
}

// `String.compareTo`, as specified in the Java SE 17 API documentation (java.lang.String#compareTo):
// lexicographic comparison of UTF-16 code units.
/// Java `String.compareTo`: lexicographic over UTF-16 code units.
pub fn java_utf16_cmp(a: &str, b: &str) -> Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}

// `Arrays.hashCode(byte[])`, as specified in the Java SE 17 API documentation
// (java.util.Arrays#hashCode(byte[])): result = 1; result = 31 * result + e.
/// Java `Arrays.hashCode(byte[])`; bytes are signed (`i8`) as in Java.
pub fn arrays_hash_code_bytes(a: &[u8]) -> i32 {
    a.iter().fold(1i32, |h, &b| {
        h.wrapping_mul(31).wrapping_add(b as i8 as i32)
    })
}

// `Integer.hashCode(int)`, as specified in the Java SE 17 API documentation: the value itself.
/// Java `Integer.hashCode`.
pub fn int_hash_code(v: i32) -> i32 {
    v
}

// `Long.hashCode(long)`, as specified in the Java SE 17 API documentation:
// (int)(value ^ (value >>> 32)).
/// Java `Long.hashCode`.
pub fn long_hash_code(v: i64) -> i32 {
    let u = v as u64;
    (u ^ (u >> 32)) as i32
}

// `Double.hashCode(double)`, as specified in the Java SE 17 API documentation: bits =
// doubleToLongBits(value) (NaN canonicalised to 0x7ff8000000000000L), then Long.hashCode(bits).
/// Java `Double.hashCode`.
pub fn double_hash_code(v: f64) -> i32 {
    let bits = if v.is_nan() {
        0x7ff8_0000_0000_0000u64
    } else {
        v.to_bits()
    };
    long_hash_code(bits as i64)
}
