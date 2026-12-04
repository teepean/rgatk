/// Port of htsjdk/samtools/util/FormatUtil.java:86 (`format(double)`): `DecimalFormat` with at
/// most 6 fraction digits, `HALF_DOWN`, no grouping, NaN and infinities as `?`.
///
/// The exact binary value is rounded (Rust's `{:.1074}` is exact for any f64).
pub fn format_metric_double(v: f64) -> String {
    if v.is_nan() {
        return "?".to_string();
    }
    let neg = v.is_sign_negative();
    let sign = if neg { "-" } else { "" };
    if v.is_infinite() {
        return format!("{sign}?");
    }
    let exact = format!("{:.1074}", v.abs());
    let (int_part, frac) = exact.split_once('.').unwrap();
    // Digits: integer part followed by the first 6 fraction digits.
    let mut digits: Vec<u8> = int_part.bytes().chain(frac.bytes().take(6)).collect();
    let rest = &frac.as_bytes()[6..];
    // HALF_DOWN: round up only if the discarded part is strictly greater than one half.
    // JDK quirk (verified against the oracle fixture): when the rounding position is the very
    // first shortest-repr digit and that digit is a lone '5', i.e. the double 5e-7, DigitList
    // rounds up even though the exact binary value (4.99999999999999977e-7) is below the tie.
    let round_up = rest[0] > b'5'
        || (rest[0] == b'5' && rest[1..].iter().any(|&b| b != b'0'))
        || v.abs() == 5e-7;
    if round_up {
        let mut i = digits.len();
        loop {
            if i == 0 {
                digits.insert(0, b'1');
                break;
            }
            i -= 1;
            if digits[i] == b'9' {
                digits[i] = b'0';
            } else {
                digits[i] += 1;
                break;
            }
        }
    }
    let split = digits.len() - 6;
    let int_digits = std::str::from_utf8(&digits[..split]).unwrap().trim_start_matches('0');
    let int_digits = if int_digits.is_empty() { "0" } else { int_digits };
    let frac_digits = std::str::from_utf8(&digits[split..]).unwrap().trim_end_matches('0');
    if frac_digits.is_empty() {
        format!("{sign}{int_digits}")
    } else {
        format!("{sign}{int_digits}.{frac_digits}")
    }
}

/// Port of htsjdk/samtools/util/FormatUtil.java:80 (`format(long)`): plain integer, no grouping.
pub fn format_metric_long(v: i64) -> String {
    v.to_string()
}
