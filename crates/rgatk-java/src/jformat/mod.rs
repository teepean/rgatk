// Written for rgatk from docs/superpowers/research/2026-12-05-java-behaviour-specs/double-to-string.md
// (sections 2-3) and formatter.md (sections 1-5) and the Java SE 17 API documentation
// (java.lang.Double.toString, java.util.Formatter); no OpenJDK source consulted.

//! Java number printing as JDK 17 does it, bit for bit:
//!
//! - [`double_to_string`]: `Double.toString(double)` (also `String.valueOf` and `"" + d`);
//! - [`format_fixed`] / [`format_sci`]: `String.format(Locale.US, "%.Nf" / "%.Ne", d)`;
//! - [`vcf_format_double`] / [`vcf_format_qual`]: htsjdk 4.2.0 `VCFEncoder.formatVCFDouble` /
//!   `formatQualValue` (MIT, The Broad Institute).
//!
//! All five start from the JDK 17 digit generator (`digits.rs`), which is not the shortest
//! round-trip algorithm of JDK 19+ (e.g. 1e23 prints as `9.999999999999999E22`), and the formatter
//! rounds that decimal digit string half up rather than the exact binary value (1.005 -> `1.01`).

mod big;
mod digits;
mod vcf;

use digits::{round_up, Decimal, Mode};

pub use vcf::{vcf_format_double, vcf_format_qual};

/// `Double.toString(double)` on JDK 17.
pub fn double_to_string(v: f64) -> String {
    if v.is_nan() {
        return "NaN".to_owned();
    }
    let sign = if v.is_sign_negative() { "-" } else { "" };
    if v.is_infinite() {
        return format!("{sign}Infinity");
    }
    if v == 0.0 {
        return format!("{sign}0.0");
    }
    let Decimal { digits, exp } = digits::digits(v, Mode::ToString);
    let mut s = String::with_capacity(26);
    s.push_str(sign);
    let n = digits.len() as i32;
    let push = |s: &mut String, ds: &[u8]| s.extend(ds.iter().map(|d| char::from(b'0' + d)));
    if (1..=7).contains(&exp) {
        if n <= exp {
            push(&mut s, &digits);
            s.extend(std::iter::repeat_n('0', (exp - n) as usize));
            s.push_str(".0");
        } else {
            push(&mut s, &digits[..exp as usize]);
            s.push('.');
            push(&mut s, &digits[exp as usize..]);
        }
    } else if (-2..=0).contains(&exp) {
        s.push_str("0.");
        s.extend(std::iter::repeat_n('0', (-exp) as usize));
        push(&mut s, &digits);
    } else {
        push(&mut s, &digits[..1]);
        s.push('.');
        if n == 1 {
            s.push('0');
        } else {
            push(&mut s, &digits[1..]);
        }
        s.push('E');
        s.push_str(&(exp - 1).to_string());
    }
    s
}

/// Sign, NaN and infinity handling shared by `%f` and `%e` (`formatter.md` section 1): `Ok`
/// with the sign prefix for finite values, or the whole result.
fn special(v: f64) -> Result<&'static str, String> {
    if v.is_nan() {
        return Err("NaN".to_owned());
    }
    // Negative is v < 0 or -0.0 (Double.compare order); NaN was handled above.
    let sign = if v.is_sign_negative() { "-" } else { "" };
    if v.is_infinite() {
        return Err(format!("{sign}Infinity"));
    }
    Ok(sign)
}

/// The formatter's digits of |v| (`formatter.md` section 2): `0`, X = 0 for zero.
fn format_digits(v: f64) -> Decimal {
    if v == 0.0 {
        Decimal {
            digits: vec![0],
            exp: 0,
        }
    } else {
        digits::digits(v, Mode::Format)
    }
}

/// Keeps the first `p` digits, rounding half up on the digit string (`formatter.md` section 3).
/// The digit string length never changes.
fn round_at_digit(d: &mut Decimal, p: i64) {
    let n = d.digits.len() as i64;
    if p < 0 || p >= n {
        return;
    }
    let p = p as usize;
    let up = d.digits[p] >= 5;
    d.digits[p..].fill(0);
    if up {
        if p == 0 {
            d.digits[0] = 1;
            d.exp += 1;
        } else {
            round_up(&mut d.digits[..p], &mut d.exp);
        }
    }
}

/// `String.format(Locale.US, "%.<precision>f", v)` on JDK 17.
pub fn format_fixed(v: f64, precision: usize) -> String {
    let sign = match special(v) {
        Ok(sign) => sign,
        Err(whole) => return whole,
    };
    let mut d = format_digits(v);
    let p = d.exp as i64 + precision as i64;
    round_at_digit(&mut d, p);
    let digit = |i: i64| -> char {
        // Digit at 1-based position i of the string, 0 outside it.
        if i >= 1 && i <= d.digits.len() as i64 {
            char::from(b'0' + d.digits[(i - 1) as usize])
        } else {
            '0'
        }
    };
    let x = d.exp as i64;
    let mut s = String::with_capacity(sign.len() + x.max(1) as usize + 1 + precision);
    s.push_str(sign);
    // Integer part without leading zeros, `0` when below one.
    let int: String = (1..=x).map(digit).collect();
    let int = int.trim_start_matches('0');
    s.push_str(if int.is_empty() { "0" } else { int });
    if precision > 0 {
        s.push('.');
        s.extend((1..=precision as i64).map(|j| digit(x + j)));
    }
    s
}

/// `String.format(Locale.US, "%.<precision>e", v)` on JDK 17.
pub fn format_sci(v: f64, precision: usize) -> String {
    let sign = match special(v) {
        Ok(sign) => sign,
        Err(whole) => return whole,
    };
    let mut d = format_digits(v);
    round_at_digit(&mut d, precision as i64 + 1);
    let mut s = String::with_capacity(sign.len() + precision + 8);
    s.push_str(sign);
    let digit = |i: usize| d.digits.get(i).map_or('0', |&x| char::from(b'0' + x));
    s.push(digit(0));
    if precision > 0 {
        s.push('.');
        s.extend((1..=precision).map(digit));
    }
    // Zero prints exponent +00; otherwise X - 1, signed, at least two digits.
    let e = if v == 0.0 { 0 } else { d.exp - 1 };
    s.push('e');
    s.push(if e < 0 { '-' } else { '+' });
    s.push_str(&format!("{:02}", e.unsigned_abs()));
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layout_examples() {
        assert_eq!(double_to_string(1.0), "1.0");
        assert_eq!(double_to_string(500.0), "500.0");
        assert_eq!(double_to_string(1.25), "1.25");
        assert_eq!(double_to_string(1e-5), "1.0E-5");
        assert_eq!(double_to_string(0.001), "0.001");
        assert_eq!(double_to_string(f64::MAX), "1.7976931348623157E308");
        assert_eq!(double_to_string(1e7), "1.0E7");
        assert_eq!(double_to_string(f64::NEG_INFINITY), "-Infinity");
    }

    #[test]
    fn formatter_examples() {
        assert_eq!(format_fixed(0.0005, 2), "0.00");
        assert_eq!(format_fixed(0.0005, 3), "0.001");
        assert_eq!(format_sci(9.9995e-5, 3), "1.000e-04");
        assert_eq!(format_sci(f64::from_bits(1), 3), "4.900e-324");
        assert_eq!(format_sci(f64::MAX, 3), "1.798e+308");
        assert_eq!(format_sci(1.5, 0), "2e+00");
        assert_eq!(format_fixed(0.1, 20), "0.10000000000000000000");
        assert_eq!(format_fixed(1e7, 2), "10000000.00");
    }
}
