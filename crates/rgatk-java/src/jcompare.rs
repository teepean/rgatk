//! `java.lang.Double.compare`.

use std::cmp::Ordering;

/// Java `Double.compare(a, b)`: a total order with `-0.0 < 0.0` and every NaN equal to every
/// other NaN and above `+inf`.
pub fn double_compare(a: f64, b: f64) -> Ordering {
    let key = |x: f64| -> i64 {
        let bits = if x.is_nan() {
            0x7ff8_0000_0000_0000u64
        } else {
            x.to_bits()
        } as i64;
        // order the IEEE bit patterns as signed integers: flip the magnitude of negatives
        if bits < 0 {
            bits ^ 0x7fff_ffff_ffff_ffff
        } else {
            bits
        }
    };
    key(a).cmp(&key(b))
}
