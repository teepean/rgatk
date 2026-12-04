use std::cmp::Ordering;

// Port of java/lang/String.java `hashCode` (JDK 17; StringLatin1/StringUTF16.hashCode).
/// Java `String.hashCode` over UTF-16 code units, with wrapping arithmetic.
pub fn string_hash_code(s: &str) -> i32 {
    s.encode_utf16()
        .fold(0i32, |h, c| h.wrapping_mul(31).wrapping_add(c as i32))
}

// Port of java/lang/String.java `compareTo` (JDK 17; compares UTF-16 code units).
/// Java `String.compareTo`: lexicographic over UTF-16 code units.
pub fn java_utf16_cmp(a: &str, b: &str) -> Ordering {
    a.encode_utf16().cmp(b.encode_utf16())
}
