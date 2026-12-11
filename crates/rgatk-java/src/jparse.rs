//! Java's number parsing: `Double.parseDouble`, `Integer.parseInt` and `Long.parseLong`, as the
//! Java SE API documentation specifies them (clean room: no JDK source was read).
//!
//! - [`parse_double`] accepts `Double.valueOf(String)`'s grammar: surrounding whitespace removed
//!   as `String.trim` removes it (every char `<= ' '`), an optional sign, then `NaN`, `Infinity`,
//!   or a decimal (`Digits . Digits? Exponent?`, `. Digits Exponent?` or `Digits Exponent?`) with
//!   an optional `f`/`F`/`d`/`D` suffix. The value is the correctly rounded double. Hexadecimal
//!   floats (`0x1.8p1`), which Java also accepts, are refused.
//! - [`parse_int`] / [`parse_long`] accept an optional `+` or `-` then decimal digits, with no
//!   whitespace, and refuse values out of range. Java also accepts non-ASCII Unicode decimal
//!   digits (`Character.digit`); these do not, only ASCII `0`-`9`.

/// `Double.parseDouble(s)`; `None` where Java throws `NumberFormatException` (and for
/// hexadecimal floats, see the module documentation).
pub fn parse_double(s: &str) -> Option<f64> {
    let t = s.trim_matches(|c: char| c <= ' ');
    let unsigned = t.strip_prefix(['+', '-']).unwrap_or(t);
    let negative = t.starts_with('-');
    match unsigned {
        "NaN" => return Some(f64::NAN),
        "Infinity" => {
            return Some(if negative {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            })
        }
        _ => {}
    }
    let number = t.strip_suffix(['f', 'F', 'd', 'D']).unwrap_or(t);
    // Rust's decimal grammar is Java's once the suffix is gone, apart from the words (`inf`,
    // `nan`, ...) these characters exclude.
    if !number
        .chars()
        .all(|c| c.is_ascii_digit() || matches!(c, '.' | 'e' | 'E' | '+' | '-'))
    {
        return None;
    }
    number.parse::<f64>().ok()
}

/// `Integer.parseInt(s)` (radix 10); `None` where Java throws `NumberFormatException`.
pub fn parse_int(s: &str) -> Option<i32> {
    s.parse::<i32>().ok()
}

/// `Long.parseLong(s)` (radix 10); `None` where Java throws `NumberFormatException`.
pub fn parse_long(s: &str) -> Option<i64> {
    s.parse::<i64>().ok()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_double_spellings() {
        for (s, v) in [
            ("5", 5.0),
            ("+0.5", 0.5),
            (".5", 0.5),
            ("5.", 5.0),
            ("1.e2", 100.0),
            ("1e3", 1000.0),
            ("1e+3", 1000.0),
            ("2.5E-1", 0.25),
            ("10d", 10.0),
            ("1.5F", 1.5),
            (" 7 ", 7.0),
            (" 0.00", 0.0),
            ("\t-0.552\n", -0.552),
            ("-Infinity", f64::NEG_INFINITY),
            ("+Infinity", f64::INFINITY),
            ("1.0E-25", 1.0e-25),
        ] {
            assert_eq!(parse_double(s), Some(v), "{s}");
        }
        assert_eq!(
            parse_double("-0.000").map(f64::to_bits),
            Some((-0.0f64).to_bits())
        );
        assert!(parse_double("NaN").unwrap().is_nan());
        assert!(parse_double("-NaN").unwrap().is_nan());
        for s in [
            "",
            " ",
            "inf",
            "nan",
            "infinity",
            "soon",
            "1,5",
            "null",
            "0x10",
            "0x1.8p1",
            "1_000",
            ".",
            ".e5",
            "e5",
            "1e",
            "1e+",
            "--5",
            "+-5",
            "1.5.5",
            "5-",
            "NaNd",
            "Infinityf",
            "d",
            "1 5",
        ] {
            assert_eq!(parse_double(s), None, "{s:?}");
        }
    }

    #[test]
    fn java_int_and_long_spellings() {
        assert_eq!(parse_int("0"), Some(0));
        assert_eq!(parse_int("+7"), Some(7));
        assert_eq!(parse_int("-0"), Some(0));
        assert_eq!(parse_int("030"), Some(30));
        assert_eq!(parse_int("2147483647"), Some(i32::MAX));
        assert_eq!(parse_int("-2147483648"), Some(i32::MIN));
        for s in ["", " 0", "0 ", "2147483648", "1.0", "+", "-", "1e3", "0x1"] {
            assert_eq!(parse_int(s), None, "{s:?}");
        }
        assert_eq!(parse_long("0108000"), Some(108_000));
        assert_eq!(parse_long("9223372036854775807"), Some(i64::MAX));
        for s in ["", " 1", "9223372036854775808", "1.5"] {
            assert_eq!(parse_long(s), None, "{s:?}");
        }
    }
}
