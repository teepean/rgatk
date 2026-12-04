/// Port of htsjdk/samtools/util/FormatUtil.java:86 (`format(double)`): `DecimalFormat` with at
/// most 6 fraction digits, `HALF_DOWN`, no grouping, NaN and infinities as `?`.
///
/// The exact binary value is rounded (Rust's `{:.1074}` is exact for any f64). Values with
/// magnitude >= 2^53 are outside the supported domain (metrics doubles are ratios <= 1): Java
/// pads the shortest-repr digits with zeros there (1e23 gives 99999999999999990000000) whereas
/// this prints the exact expansion. Every value below 2^53 matches Java.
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
    // Empirical observation: Java (JDK 17 DecimalFormat via htsjdk FormatUtil) rounds 5e-7 up
    // although its exact binary value (4.99999999999999977e-7) is below the tie. A probe of
    // 200,000 ties k*1e-6+5e-7 (scripts/oracle/java-fixtures.jsh) found it the only
    // disagreement with exact-value HALF_DOWN. With 6 fraction digits the only tie whose first
    // significant digit sits at the 7th decimal place is +-5e-7, so a literal check is complete.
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
    let int_digits = std::str::from_utf8(&digits[..split])
        .unwrap()
        .trim_start_matches('0');
    let int_digits = if int_digits.is_empty() {
        "0"
    } else {
        int_digits
    };
    let frac_digits = std::str::from_utf8(&digits[split..])
        .unwrap()
        .trim_end_matches('0');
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
