//! `rgatk_java::jcompare::double_compare` against the documented order of `Double.compare`.
use std::cmp::Ordering;

use rgatk_java::jcompare::double_compare;

#[test]
fn double_compare_follows_javas_total_order() {
    // -inf < finite negatives < -0.0 < 0.0 < finite positives < +inf < NaN
    let ascending = [
        f64::NEG_INFINITY,
        -1.5,
        -f64::MIN_POSITIVE,
        -0.0,
        0.0,
        f64::MIN_POSITIVE,
        2.0,
        f64::INFINITY,
        f64::NAN,
    ];
    for (i, &a) in ascending.iter().enumerate() {
        for (j, &b) in ascending.iter().enumerate() {
            assert_eq!(double_compare(a, b), i.cmp(&j), "{a:?} vs {b:?}");
        }
    }
}

#[test]
fn double_compare_nans_are_equal_whatever_their_payload() {
    let other_nan = f64::from_bits(0xfff8_0000_0000_1234);
    assert!(other_nan.is_nan());
    assert_eq!(double_compare(f64::NAN, other_nan), Ordering::Equal);
    assert_eq!(double_compare(other_nan, f64::INFINITY), Ordering::Greater);
}
