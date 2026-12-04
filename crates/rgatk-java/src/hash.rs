use std::cmp::Ordering;

/// Java `String.hashCode` over UTF-16 code units, with wrapping arithmetic.
pub fn string_hash_code(s: &str) -> i32 {
    s.encode_utf16()
        .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(c as i32))
}

/// Java `String.compareTo`: lexicographic over UTF-16 code units.
pub fn java_utf16_cmp(a: &str, b: &str) -> Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}
