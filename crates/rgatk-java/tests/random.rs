//! `rgatk_java::random::JavaRandom` against the oracle JVM (JDK 17.0.21 arm64), fixtures from
//! `scripts/oracle/java-fixtures-hc.jsh` (section "Task 2: random").
mod common;

use common::{fixture, hex, Fnv64, XorShift64};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

const BOUNDS: [i32; 13] = [
    1,
    2,
    3,
    5,
    7,
    10,
    16,
    50,
    51,
    100,
    1 << 30,
    (1 << 30) + 1,
    i32::MAX,
];
const SEEDS: [i64; 7] = [47382911, 0, 1, -1, 42, i64::MIN, i64::MAX];

enum Out {
    Int(i32),
    Long(i64),
    Double(f64),
    Bool(bool),
}

/// One scripted call: returns (op name, bound arg or "-", result).
fn step(r: &mut JavaRandom, xs: &mut XorShift64) -> (&'static str, String, Out) {
    let u = xs.next_u64();
    let op = (u >> 40) % 6;
    let b = BOUNDS[(((u >> 20) & 0xFFFFF) % 13) as usize];
    match op {
        0 => ("int", "-".into(), Out::Int(r.next_int())),
        1 => ("intB", b.to_string(), Out::Int(r.next_int_bounded(b))),
        2 => ("long", "-".into(), Out::Long(r.next_long())),
        3 => ("double", "-".into(), Out::Double(r.next_double())),
        4 => ("bool", "-".into(), Out::Bool(r.next_boolean())),
        _ => ("gauss", "-".into(), Out::Double(r.next_gaussian())),
    }
}

fn render(o: &Out) -> String {
    match o {
        Out::Int(v) => v.to_string(),
        Out::Long(v) => v.to_string(),
        Out::Double(v) => hex(*v),
        Out::Bool(v) => (*v as i32).to_string(),
    }
}

#[test]
fn sequences_match_java() {
    let text = fixture("random_sequences.tsv");
    let mut lines = text.lines();
    for seed in SEEDS {
        let mut r = JavaRandom::new(seed);
        let mut xs = XorShift64::new(seed as u64 ^ 0xD1B5_4A32_D192_ED03);
        for i in 0..2000 {
            let (name, arg, out) = step(&mut r, &mut xs);
            let got = format!("{seed}\t{i}\t{name}\t{arg}\t{}", render(&out));
            assert_eq!(got, lines.next().expect("fixture too short"));
        }
    }
    assert!(lines.next().is_none());
}

#[test]
fn digests_match_java() {
    for line in fixture("random_digests.tsv").lines() {
        let p: Vec<&str> = line.split('\t').collect();
        let seed: i64 = p[0].parse().unwrap();
        let n: usize = p[1].parse().unwrap();
        let mut r = JavaRandom::new(seed);
        let mut xs = XorShift64::new(seed as u64 ^ 0xD1B5_4A32_D192_ED03);
        let mut f = Fnv64::new();
        for _ in 0..n {
            match step(&mut r, &mut xs).2 {
                Out::Int(v) => f.i64(v as i64),
                Out::Long(v) => f.i64(v),
                Out::Double(v) => f.f64(v),
                Out::Bool(v) => f.i64(v as i64),
            }
        }
        assert_eq!(format!("{:016x}", f.finish()), p[2], "seed {seed}");
    }
}

#[test]
fn gatk_seed_first_values() {
    assert_eq!(GATK_RANDOM_SEED, 47382911);
    let mut r = JavaRandom::new(GATK_RANDOM_SEED);
    let ints: Vec<i32> = (0..5).map(|_| r.next_int_bounded(51)).collect();
    assert_eq!(ints, [36, 29, 30, 17, 17]);
    let mut r = JavaRandom::new(GATK_RANDOM_SEED);
    let g: Vec<String> = (0..4).map(|_| hex(r.next_gaussian())).collect();
    assert_eq!(
        g,
        [
            "bff8b9c69032bfb4",
            "bfdb145c5767d233",
            "3fd4c5bd908c1015",
            "bfed75eb50d34110"
        ]
    );
}

#[test]
fn gaussian_cache_survives_other_calls() {
    let mut r = JavaRandom::new(GATK_RANDOM_SEED);
    assert_eq!(hex(r.next_gaussian()), "bff8b9c69032bfb4");
    assert_eq!(r.next_int(), -1584827466);
    assert_eq!(hex(r.next_gaussian()), "bfdb145c5767d233");
}

#[test]
#[should_panic]
fn bound_zero_panics() {
    JavaRandom::new(1).next_int_bounded(0);
}

#[test]
fn clone_and_compare_state() {
    let mut a = JavaRandom::new(GATK_RANDOM_SEED);
    let b = a.clone();
    assert_eq!(a, b);
    assert_eq!(a.seed(), b.seed());
    a.next_int();
    assert_ne!(a, b);
    assert_ne!(a.seed(), b.seed());
    let mut c = b.clone();
    c.next_int();
    assert_eq!(a, c);
    assert_eq!(a.seed() >> 48, 0);
}
