use rgatk_java::*;
use std::cmp::Ordering;

fn fixture(name: &str) -> String {
    std::fs::read_to_string(format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"))).unwrap()
}

#[test]
fn decimal_format_matches_java() {
    let text = fixture("decimal_format.tsv");
    let mut n = 0;
    for line in text.lines() {
        let (hex, expected) = line.split_once('\t').unwrap();
        let v = f64::from_bits(u64::from_str_radix(hex, 16).unwrap());
        assert_eq!(format_metric_double(v), expected, "bits {hex}");
        n += 1;
    }
    assert!(n > 100_000);
}

fn decode(s: &str) -> Vec<Option<String>> {
    s.split('\u{1}')
        .map(|x| if x == "\u{0}" { None } else { Some(x.to_string()) })
        .collect()
}

#[test]
fn hash_set_order_matches_java() {
    let text = fixture("hash_set_order.tsv");
    let mut n = 0;
    for line in text.lines() {
        let (ins, itr) = line.split_once('\t').unwrap();
        assert_eq!(hash_set_iteration_order(&decode(ins)), decode(itr), "case {n}");
        n += 1;
    }
    assert_eq!(n, 300);
}

#[test]
fn string_hash_code_matches_java() {
    for line in fixture("string_hash_code.txt").lines() {
        let (s, h) = line.split_once('\t').unwrap();
        assert_eq!(string_hash_code(s), h.parse::<i32>().unwrap(), "{s}");
    }
}

#[test]
fn base36() {
    assert_eq!(positive_four_digit_base36(0), "0");
    assert_eq!(positive_four_digit_base36(36), "10");
    assert_eq!(positive_four_digit_base36(35), "Z");
    assert_eq!(positive_four_digit_base36(10), "A");
}

#[test]
fn utf16_cmp() {
    assert_eq!(java_utf16_cmp("a\u{FFFF}", "a\u{10000}"), Ordering::Greater);
    assert_eq!(java_utf16_cmp("a", "ab"), Ordering::Less);
    assert_eq!(java_utf16_cmp("b", "b"), Ordering::Equal);
}

#[test]
fn long_format() {
    assert_eq!(format_metric_long(-5), "-5");
    assert_eq!(format_metric_long(i64::MIN), i64::MIN.to_string());
}
