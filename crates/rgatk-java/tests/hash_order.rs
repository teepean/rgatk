//! `rgatk_java::hash_order::JavaHashOrder` and the Java hashCode helpers against the oracle JVM
//! (JDK 17.0.21 arm64), fixtures from `scripts/oracle/java-fixtures-hc.jsh` (section "Task 4")
//! and, for tree bins, `scripts/oracle/hash-order-tree-fixtures.jsh` (`hash_order_tree.tsv`).
mod common;

use common::{f64_hex, fixture, hex, Fnv64, XorShift64, SEED};
use rgatk_java::hash_order::{JavaHashOrder, Nondeterministic};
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

/// What `java-fixtures-hc.jsh` records: `Tree` if a bin was ever treeified, else the ids in
/// iteration order.
#[derive(Debug, PartialEq, Eq)]
enum Outcome {
    Tree,
    Order(Vec<i32>),
}

/// Runs the operations: the ids in iteration order (`Err` when a tie needs identity hash
/// codes) and whether a bin was ever treeified.
fn run(cap: Option<usize>, ops: &[Op]) -> (Result<Vec<i32>, Nondeterministic>, bool) {
    let mut m = match cap {
        None => JavaHashOrder::new(),
        Some(n) => JavaHashOrder::with_initial_capacity(n),
    };
    for &(ins, id, h) in ops {
        if ins {
            if let Err(e) = m.insert(h, id) {
                return (Err(e), true);
            }
        } else {
            m.remove(h, &id);
        }
    }
    (Ok(m.iter().copied().collect()), m.treeifies() > 0)
}

/// [`run`] as `java-fixtures-hc.jsh` reports it.
fn outcome(cap: Option<usize>, ops: &[Op]) -> Outcome {
    match run(cap, ops) {
        (_, true) => Outcome::Tree,
        (Ok(ids), false) => Outcome::Order(ids),
        (Err(e), false) => panic!("{e:?} without a tree bin"),
    }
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
        // The `TREE` rows only say that a bin was treeified (their orders are not recorded;
        // `hash_order_tree.tsv` checks tree-bin orders).
        let got = outcome(cap, &parse_ops(p[1]));
        if p[2] == "TREE" {
            trees += 1;
            assert_eq!(got, Outcome::Tree, "line {n}: {line}");
        } else {
            let want: Vec<i32> = if p[2].is_empty() {
                vec![]
            } else {
                p[2].split(',').map(|x| x.parse().unwrap()).collect()
            };
            assert_eq!(got, Outcome::Order(want), "line {n}: {line}");
        }
        n += 1;
    }
    assert_eq!(n, 222);
    assert!(trees > 0);
}

#[test]
fn treeify_is_counted() {
    // Table 128 from the start (initial capacity 128): 9 keys in one bin treeify. The tree
    // is ordered by the spread hashes (ascending here): the root, 3, goes first.
    let ops: Vec<Op> = (0..9).map(|j| (true, j, j << 7)).collect();
    assert_eq!(
        run(Some(128), &ops),
        (Ok(vec![3, 0, 1, 2, 4, 5, 6, 7, 8]), true)
    );
    assert_eq!(run(Some(128), &ops[..8]), (Ok((0..8).collect()), false));
    // In a table of 16 the 9th collision only resizes (to 32, splitting the bin by bit 4), no
    // tree.
    let ops: Vec<Op> = (0..9).map(|j| (true, j, j << 4)).collect();
    assert_eq!(
        run(None, &ops),
        (Ok(vec![0, 2, 4, 6, 8, 1, 3, 5, 7]), false)
    );
    // Equal hash codes meeting in a tree bin: the order needs identity hash codes.
    let ops: Vec<Op> = (0..9).map(|j| (true, j, 3)).collect();
    assert_eq!(run(Some(64), &ops), (Err(Nondeterministic), true));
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
        match outcome(cap, &ops) {
            Outcome::Tree => {
                trees += 1;
                f.i64(-2);
            }
            Outcome::Order(ids) => {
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

/// One operation of `hash_order_tree.tsv` (see `scripts/oracle/hash-order-tree-fixtures.jsh`).
#[derive(Debug)]
enum TreeOp {
    /// `+id:hash`: `put` / `add`.
    Put(i32, i32),
    /// `-id:hash`: `remove(key)`.
    Remove(i32, i32),
    /// `!id:hash`: `Iterator.remove()` on that key.
    IteratorRemove(i32, i32),
    /// `/id:hash;…`: `removeAll(list)`, as (hash, id) in list order.
    RemoveAll(Vec<(i32, i32)>),
    /// `&` (`new HashMap<>(map)`) and `P` (`new HashMap<>()` then `putAll(map)`).
    MapCopy,
    /// `Qn`: `new HashMap<>(n)` then `putAll(map)`.
    PutAllCopy(usize),
    /// `S`: `new HashSet<>(keys)`.
    SetCopy,
    /// `@`: `new HashMap<>()` and `put` of every key in iteration order.
    Reinsert,
}

fn id_hash(s: &str) -> (i32, i32) {
    let (id, h) = s.split_once(':').unwrap();
    (id.parse().unwrap(), h.parse().unwrap())
}

fn parse_tree_ops(s: &str) -> Vec<TreeOp> {
    if s.is_empty() {
        return Vec::new();
    }
    s.split(',')
        .map(|o| {
            let rest = &o[1..];
            match o.as_bytes()[0] {
                b'+' => {
                    let (id, h) = id_hash(rest);
                    TreeOp::Put(id, h)
                }
                b'-' => {
                    let (id, h) = id_hash(rest);
                    TreeOp::Remove(id, h)
                }
                b'!' => {
                    let (id, h) = id_hash(rest);
                    TreeOp::IteratorRemove(id, h)
                }
                b'/' => TreeOp::RemoveAll(
                    rest.split(';')
                        .map(|e| {
                            let (id, h) = id_hash(e);
                            (h, id)
                        })
                        .collect(),
                ),
                b'&' | b'P' => TreeOp::MapCopy,
                b'Q' => TreeOp::PutAllCopy(rest.parse().unwrap()),
                b'S' => TreeOp::SetCopy,
                b'@' => TreeOp::Reinsert,
                _ => panic!("operation {o}"),
            }
        })
        .collect()
}

/// Runs one `hash_order_tree.tsv` row: the ids in iteration order, or `Err` when a tie needs
/// identity hash codes. Shape `C` keys are self-comparable (`compareTo` by ascending id); the
/// other shapes are not.
fn run_tree(
    cap: Option<usize>,
    shape: &str,
    ops: &[TreeOp],
) -> Result<(Vec<i32>, usize), Nondeterministic> {
    let mut m: JavaHashOrder<i32> = match cap {
        None => JavaHashOrder::new(),
        Some(n) => JavaHashOrder::with_initial_capacity(n),
    };
    if shape == "C" {
        m = m.self_comparable(i32::cmp);
    }
    let mut treeifies = 0;
    for op in ops {
        match op {
            TreeOp::Put(id, h) => {
                m.insert(*h, *id)?;
            }
            TreeOp::Remove(id, h) => {
                m.remove(*h, id);
            }
            TreeOp::IteratorRemove(id, h) => {
                m.remove_by_iterator(*h, id);
            }
            TreeOp::RemoveAll(list) => {
                m.remove_all(list);
            }
            TreeOp::MapCopy | TreeOp::PutAllCopy(_) | TreeOp::SetCopy | TreeOp::Reinsert => {
                treeifies += m.treeifies();
                m = match op {
                    TreeOp::MapCopy => m.map_copy()?,
                    TreeOp::PutAllCopy(n) => m.put_all_copy(*n)?,
                    TreeOp::SetCopy => m.hash_set_copy()?,
                    _ => m.reinsert_copy()?,
                };
            }
        }
    }
    Ok((m.iter().copied().collect(), treeifies + m.treeifies()))
}

#[test]
fn tree_bin_order_matches_java() {
    let text = fixture("hash_order_tree.tsv");
    let (mut rows, mut nondet, mut with_tree, mut c_rows) = (0, 0, 0, 0);
    for (n, line) in text.lines().enumerate() {
        let p: Vec<&str> = line.split('\t').collect();
        assert_eq!(p.len(), 4, "line {n}: {line}");
        let cap = if p[0] == "-" {
            None
        } else {
            Some(p[0].parse().unwrap())
        };
        let got = run_tree(cap, p[1], &parse_tree_ops(p[2]));
        if p[3] == "NONDET" {
            nondet += 1;
            assert_eq!(got, Err(Nondeterministic), "line {n}: {line}");
        } else {
            let want: Vec<i32> = if p[3].is_empty() {
                vec![]
            } else {
                p[3].split(',').map(|x| x.parse().unwrap()).collect()
            };
            match got {
                Ok((ids, treeifies)) => {
                    assert_eq!(ids, want, "line {n}: {line}");
                    if treeifies > 0 {
                        with_tree += 1;
                    }
                }
                Err(e) => panic!("line {n}: {e:?}: {line}"),
            }
            if p[1] == "C" {
                c_rows += 1;
            }
        }
        rows += 1;
    }
    assert_eq!(rows, 3224);
    assert_eq!(nondet, 164);
    // 2238 rows have a tree bin at some point, the 164 NONDET rows among them.
    assert_eq!(with_tree, 2238 - 164);
    assert_eq!(c_rows, 697);
}

#[test]
fn remove_all_takes_the_iterator_path_unless_larger() {
    // Twelve keys in bin 3 of a 64-bin table (hashes ascending): treeified, root 3 first.
    let ops: Vec<(i32, i32)> = (0..12).map(|j| (64 * j + 3, j)).collect();
    let build = || {
        let mut m = JavaHashOrder::with_initial_capacity(64);
        for &(h, id) in &ops {
            m.insert(h, id).unwrap();
        }
        m
    };
    let m = build();
    assert_eq!(
        m.iter().copied().collect::<Vec<_>>(),
        [3, 0, 1, 2, 4, 5, 6, 7, 8, 9, 10, 11]
    );
    // A list of all twelve, holding the root and two more: the iterator path (no root moved).
    let mut all = build();
    let list: Vec<(i32, i32)> = [3, 0, 7]
        .iter()
        .map(|&j| (64 * j + 3, j))
        .chain(
            ops.iter()
                .copied()
                .filter(|&(_, j)| ![3, 0, 7].contains(&j))
                .take(9)
                .map(|(h, j)| (h, j + 100)),
        )
        .collect();
    assert_eq!(list.len(), 12);
    assert!(all.remove_all(&list));
    let mut by_iterator = build();
    for j in [3, 0, 7] {
        assert!(by_iterator.remove_by_iterator(64 * j + 3, &j));
    }
    let order = |m: &JavaHashOrder<i32>| m.iter().copied().collect::<Vec<_>>();
    assert_eq!(order(&all), order(&by_iterator));
    // A shorter list: `remove` per element (the root moves to the front).
    let mut fewer = build();
    assert!(fewer.remove_all(&list[..3]));
    let mut by_remove = build();
    for j in [3, 0, 7] {
        assert!(by_remove.remove(64 * j + 3, &j));
    }
    assert_eq!(order(&fewer), order(&by_remove));
    assert_ne!(order(&fewer), order(&all));
    assert_eq!(all.len(), 9);
}
