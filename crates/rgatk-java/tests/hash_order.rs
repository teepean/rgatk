//! `rgatk_java::hash_order::JavaHashOrder` and the Java hashCode helpers against the oracle JVM
//! (JDK 17.0.21 arm64), fixtures from `scripts/oracle/java-fixtures-hc.jsh` (section "Task 4").
mod common;

use common::{f64_hex, fixture, hex, Fnv64, XorShift64, SEED};
use rgatk_java::hash_order::{JavaHashOrder, TreeBin};
use rgatk_java::{arrays_hash_code_bytes, double_hash_code, int_hash_code, long_hash_code};

type Op = (bool, i32, i32); // (insert, id, hash)

fn parse_ops(s: &str) -> Vec<Op> {
    if s.is_empty() {
        return Vec::new();
    }
    s.split(',')
        .map(|o| {
            let (id, h) = o[1..].split_once(':').unwrap();
            (o.starts_with('+'), id.parse().unwrap(), h.parse().unwrap())
        })
        .collect()
}

/// Runs the operations; `Err(TreeBin)` at the first treeified bin, else ids in iteration order.
fn run(cap: Option<usize>, ops: &[Op]) -> Result<Vec<i32>, TreeBin> {
    let mut m = match cap {
        None => JavaHashOrder::new(),
        Some(n) => JavaHashOrder::with_initial_capacity(n),
    };
    for &(ins, id, h) in ops {
        if ins {
            m.insert(h, id)?;
        } else {
            m.remove(h, &id);
        }
    }
    Ok(m.iter().copied().collect())
}

#[test]
fn order_matches_java() {
    let text = fixture("hash_order.tsv");
    let (mut n, mut trees) = (0, 0);
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        let cap = if p[0] == "-" {
            None
        } else {
            Some(p[0].parse().unwrap())
        };
        let got = run(cap, &parse_ops(p[1]));
        if p[2] == "TREE" {
            trees += 1;
            assert_eq!(got, Err(TreeBin), "line {n}: {line}");
        } else {
            let want: Vec<i32> = if p[2].is_empty() {
                vec![]
            } else {
                p[2].split(',').map(|x| x.parse().unwrap()).collect()
            };
            assert_eq!(got, Ok(want), "line {n}: {line}");
        }
        n += 1;
    }
    assert_eq!(n, 222);
    assert!(trees > 0);
}

#[test]
fn treeify_is_reported() {
    // Table 128 from the start (initial capacity 128): 9 keys in one bin treeify.
    let ops: Vec<Op> = (0..9).map(|j| (true, j, j << 7)).collect();
    assert_eq!(run(Some(128), &ops), Err(TreeBin));
    assert!(run(Some(128), &ops[..8]).is_ok());
    // In a table of 16 the 9th collision only resizes (to 32), no tree.
    let ops: Vec<Op> = (0..9).map(|j| (true, j, j << 4)).collect();
    assert!(run(None, &ops).is_ok());
}

#[test]
fn reinsert_keeps_position_and_remove_works() {
    let mut m = JavaHashOrder::new();
    assert_eq!(m.insert(1, "a"), Ok(true));
    assert_eq!(m.insert(17, "b"), Ok(true)); // same bin, after "a"
    assert_eq!(m.insert(1, "a"), Ok(false));
    assert_eq!(m.iter().copied().collect::<Vec<_>>(), ["a", "b"]);
    assert!(m.remove(1, &"a"));
    assert!(!m.remove(1, &"a"));
    assert_eq!(m.len(), 1);
    assert!(!m.is_empty());
}

/// The random digest cases of the jsh `hmGenCase` (same draws, same order).
fn gen_case(g: &mut XorShift64, max_n: u64) -> (Option<usize>, Vec<Op>) {
    let caps = [
        None,
        Some(0),
        Some(1),
        Some(3),
        Some(16),
        Some(17),
        Some(100),
    ];
    let cap = caps[(g.next_u64() % 7) as usize];
    let n = 1 + g.next_u64() % max_n;
    let mode = g.next_u64() % 3;
    let mut ids: Vec<(i32, i32)> = Vec::new();
    let mut ops = Vec::new();
    let mut next_id = 0;
    for _ in 0..n {
        let op = g.next_u64() % 10;
        if op == 6 && !ids.is_empty() {
            let e = ids[(g.next_u64() % ids.len() as u64) as usize];
            ops.push((true, e.0, e.1));
        } else if (op == 7 || op == 8) && !ids.is_empty() {
            let e = ids[(g.next_u64() % ids.len() as u64) as usize];
            ops.push((false, e.0, e.1));
        } else {
            let h = match mode {
                0 => g.next_u64() as i32,
                1 => (g.next_u64() % 64) as i32,
                _ => ((g.next_u64() % 1000) as i32) << 16,
            };
            ops.push((true, next_id, h));
            ids.push((next_id, h));
            next_id += 1;
        }
    }
    (cap, ops)
}

#[test]
fn order_digest_matches_java() {
    let line = fixture("hash_order_digest.tsv");
    let p: Vec<&str> = line.trim().split('\t').collect();
    let mut g = XorShift64::new(SEED);
    let mut f = Fnv64::new();
    let mut trees = 0;
    for _ in 0..3000 {
        let (cap, ops) = gen_case(&mut g, 200);
        match run(cap, &ops) {
            Err(_) => {
                trees += 1;
                f.i64(-2);
            }
            Ok(ids) => {
                for id in ids {
                    f.i64(id as i64);
                }
                f.i64(-1);
            }
        }
    }
    assert_eq!(p[0], "hash_order");
    assert_eq!(trees.to_string(), p[2]);
    assert_eq!(format!("{:016x}", f.finish()), p[3]);
}

#[test]
fn arrays_hash_code_matches_java() {
    let text = fixture("arrays_hash_code.tsv");
    let mut n = 0;
    for line in text.lines() {
        let p: Vec<&str> = line.split('\t').collect();
        if p[0] == "arr" {
            let bytes: Vec<u8> = (0..p[1].len() / 2)
                .map(|i| u8::from_str_radix(&p[1][2 * i..2 * i + 2], 16).unwrap())
                .collect();
            assert_eq!(arrays_hash_code_bytes(&bytes), p[2].parse::<i32>().unwrap());
            n += 1;
        }
    }
    assert_eq!(n, 100);
    let mut g = XorShift64::new(SEED);
    let mut f = Fnv64::new();
    for _ in 0..2000 {
        let len = (g.next_u64() % 401) as usize;
        let b: Vec<u8> = (0..len).map(|_| g.next_u64() as u8).collect();
        f.i64(arrays_hash_code_bytes(&b) as i64);
    }
    let d = text.lines().find(|l| l.starts_with("digest\t")).unwrap();
    let p: Vec<&str> = d.split('\t').collect();
    assert_eq!(format!("{:016x}", f.finish()), p[2]);
    assert_eq!(arrays_hash_code_bytes(&[]), 1);
    assert_eq!(arrays_hash_code_bytes(&[0xff]), 31 - 1);
}

#[test]
fn double_hash_code_matches_java() {
    let mut n = 0;
    for line in fixture("arrays_hash_code.tsv").lines() {
        let p: Vec<&str> = line.split('\t').collect();
        if p[0] == "double" {
            let v = f64_hex(p[1]);
            assert_eq!(
                double_hash_code(v),
                p[2].parse::<i32>().unwrap(),
                "{}",
                hex(v)
            );
            n += 1;
        }
    }
    assert!(n > 600);
    // A non-canonical NaN hashes like the canonical one (doubleToLongBits).
    assert_eq!(
        double_hash_code(f64::from_bits(0x7ff8_0000_0000_0001)),
        double_hash_code(f64::NAN)
    );
    assert_eq!(long_hash_code(-1), 0);
    assert_eq!(long_hash_code(1 << 32), 1);
    assert_eq!(int_hash_code(-7), -7);
}

#[test]
fn contains_follows_contains_key() {
    let mut m: JavaHashOrder<&str> = JavaHashOrder::new();
    // Empty map, no table allocated yet.
    assert!(!m.contains(1, &"a"));
    m.insert(1, "a").unwrap();
    m.insert(17, "b").unwrap(); // same bin as "a"
    assert!(m.contains(1, &"a"));
    assert!(m.contains(17, &"b"));
    // Absent key, different hash.
    assert!(!m.contains(2, &"c"));
    // Same hash, different identity: not equal.
    assert!(!m.contains(1, &"z"));
    // Removed key.
    assert!(m.remove(1, &"a"));
    assert!(!m.contains(1, &"a"));
    assert!(m.contains(17, &"b"));
}
