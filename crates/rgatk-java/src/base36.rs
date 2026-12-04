const INT_TO_BASE36: &[u8; 36] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";

/// Port of htsjdk/samtools/SamFileHeaderMerger.java:498 (`positiveFourDigitBase36Str`).
/// Zero gives "0"; values <= 0 otherwise give "" exactly as the Java loop does.
pub fn positive_four_digit_base36(n: i32) -> String {
    if n == 0 {
        return "0".to_string();
    }
    let mut left = n;
    let mut out = Vec::new();
    while left > 0 {
        out.push(INT_TO_BASE36[(left % 36) as usize]);
        left /= 36;
    }
    out.reverse();
    String::from_utf8(out).unwrap()
}
