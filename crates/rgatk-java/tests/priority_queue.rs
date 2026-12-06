//! `rgatk_java::priority_queue` against the oracle JVM (JDK 17.0.21), fixtures from
//! `scripts/oracle/java-fixtures-pq.jsh` and the spec
//! `docs/superpowers/research/2026-12-05-java-behaviour-specs/priority-queue.md`.
mod common;

use common::{fixture, Fnv64, XorShift64, SEED};
use rgatk_java::priority_queue::{stream_max_by, stream_min_by, JavaPriorityQueue};
use std::cmp::Ordering;

/// (key, tag); ordered by key only.
type E = (i64, i64);

fn by_key(a: &E, b: &E) -> Ordering {
    a.0.cmp(&b.0)
}

fn q() -> JavaPriorityQueue<E> {
    JavaPriorityQueue::new(by_key)
}

fn arr(q: &JavaPriorityQueue<E>) -> String {
    let v: Vec<String> = q.iter().map(|e| format!("{}/{}", e.0, e.1)).collect();
    if v.is_empty() {
        "-".into()
    } else {
        v.join(" ")
    }
}

fn show(e: Option<E>) -> String {
    e.map_or("null".into(), |e| format!("{}/{}", e.0, e.1))
}

/// Spec section 9, example 1: all equal, array order and poll order.
#[test]
fn example1_all_equal() {
    let mut p = q();
    for t in 0..7 {
        p.add((2, t));
    }
    assert_eq!(arr(&p), "2/0 2/1 2/2 2/3 2/4 2/5 2/6");
    let polled: Vec<i64> = std::iter::from_fn(|| p.poll()).map(|e| e.1).collect();
    assert_eq!(polled, [0, 6, 5, 4, 3, 2, 1]);
    assert!(p.is_empty());
}

/// Example 2: interleaved with heavy ties.
#[test]
fn example2_interleaved() {
    let mut p = q();
    let mut tag = 0;
    let mut add = |p: &mut JavaPriorityQueue<E>, k| {
        p.add((k, tag));
        tag += 1;
    };
    for k in [1, 0, 1, 0, 2, 0] {
        add(&mut p, k);
    }
    assert_eq!(arr(&p), "0/1 0/3 0/5 1/0 2/4 1/2");
    assert_eq!(p.poll(), Some((0, 1)));
    assert_eq!(arr(&p), "0/3 1/2 0/5 1/0 2/4");
    add(&mut p, 1);
    add(&mut p, 0);
    assert_eq!(p.poll(), Some((0, 3)));
    assert_eq!(arr(&p), "0/7 1/2 0/5 1/0 2/4 1/6");
    assert_eq!(p.poll(), Some((0, 7)));
    assert_eq!(arr(&p), "0/5 1/2 1/6 1/0 2/4");
    let rest: Vec<E> = std::iter::from_fn(|| p.poll()).collect();
    assert_eq!(rest, [(0, 5), (1, 2), (1, 0), (1, 6), (2, 4)]);
}

/// Example 3: left child on a child tie; equal moved element stays.
#[test]
fn example3_child_ties() {
    let mut p = q();
    for (i, k) in [0, 1, 1, 5].into_iter().enumerate() {
        p.add((k, i as i64));
    }
    assert_eq!(arr(&p), "0/0 1/1 1/2 5/3");
    assert_eq!(p.poll(), Some((0, 0)));
    assert_eq!(arr(&p), "1/1 5/3 1/2");
    for (k, t) in [(0, 4), (1, 5), (2, 6), (1, 7)] {
        p.add((k, t));
    }
    assert_eq!(arr(&p), "0/4 1/1 1/2 5/3 1/5 2/6 1/7");
    assert_eq!(p.poll(), Some((0, 4)));
    assert_eq!(arr(&p), "1/7 1/1 1/2 5/3 1/5 2/6");
}

/// Example 4: remove(Object).
#[test]
fn example4_remove() {
    let mut p = q();
    for (t, k) in [0, 5, 1, 6, 7, 2, 3].into_iter().enumerate() {
        p.add((k, t as i64));
    }
    assert_eq!(arr(&p), "0/0 5/1 1/2 6/3 7/4 2/5 3/6");
    assert!(p.remove_first(|e| e.0 == 6));
    assert_eq!(arr(&p), "0/0 3/6 1/2 5/1 7/4 2/5");
    assert!(p.remove_first(|e| e.0 == 7));
    assert_eq!(arr(&p), "0/0 2/5 1/2 5/1 3/6");
    assert!(p.remove_first(|e| e.0 == 0));
    assert_eq!(arr(&p), "1/2 2/5 3/6 5/1");
    assert!(!p.remove_first(|e| e.0 == 9));
    assert_eq!(arr(&p), "1/2 2/5 3/6 5/1");
    let mut p = q();
    for (t, k) in [0, 1, 1, 1, 1].into_iter().enumerate() {
        p.add((k, t as i64));
    }
    assert!(p.remove_first(|e| e.0 == 1));
    assert_eq!(arr(&p), "0/0 1/4 1/2 1/3");
}

/// Example 5: reversed comparator (the k-best finders).
#[test]
fn example5_reversed() {
    let mut p = JavaPriorityQueue::new(|a: &E, b: &E| by_key(a, b).reverse());
    for (t, k) in [3, 1, 3, 2, 3].into_iter().enumerate() {
        p.add((k, t as i64));
    }
    assert_eq!(arr(&p), "3/0 3/4 3/2 1/1 2/3");
    let polled: Vec<E> = std::iter::from_fn(|| p.poll()).collect();
    assert_eq!(polled, [(3, 0), (3, 4), (3, 2), (2, 3), (1, 1)]);
}

/// Example 6: MultiSampleEdge pattern, `PriorityQueue<Integer>(2)`.
#[test]
fn example6_multisample_edge() {
    let mut p = JavaPriorityQueue::new(|a: &i32, b: &i32| a.cmp(b));
    let mut peeks = Vec::new();
    let mut arrays = Vec::new();
    for x in [4, 7, 1, 7, 3] {
        p.add(x);
        if p.len() == 3 {
            p.poll();
        }
        peeks.push(*p.peek().unwrap());
        arrays.push(p.iter().copied().collect::<Vec<_>>());
    }
    assert_eq!(peeks, [4, 4, 4, 7, 7]);
    assert_eq!(
        arrays,
        [vec![4], vec![4, 7], vec![4, 7], vec![7, 7], vec![7, 7]]
    );
}

#[test]
fn empty_and_peek() {
    let mut p = q();
    assert!(p.is_empty());
    assert_eq!(p.peek(), None);
    assert_eq!(p.poll(), None);
    p.add((1, 0));
    assert_eq!(p.len(), 1);
    assert_eq!(p.peek(), Some(&(1, 0)));
    assert_eq!(p.len(), 1);
}

#[test]
fn add_all_is_sequential_add() {
    let mut a = q();
    let mut b = q();
    let xs: Vec<E> = (0..20).map(|t| ((t * 7) % 3, t)).collect();
    a.add_all(xs.clone());
    for x in xs {
        b.add(x);
    }
    assert_eq!(arr(&a), arr(&b));
}

/// Spec section 8: first of the equal extremes in encounter order.
#[test]
fn stream_max_min_first_of_ties() {
    let xs: Vec<E> = vec![(1, 0), (3, 1), (3, 2), (0, 3), (3, 4), (0, 5)];
    assert_eq!(stream_max_by(&xs, by_key), Some(&(3, 1)));
    assert_eq!(stream_min_by(&xs, by_key), Some(&(0, 3)));
    // max with the reversed comparator is the first element tied for the least.
    assert_eq!(
        stream_max_by(&xs, |a, b| by_key(a, b).reverse()),
        Some(&(0, 3))
    );
    assert_eq!(stream_max_by(&Vec::<E>::new(), by_key), None);
    assert_eq!(stream_min_by(&Vec::<E>::new(), by_key), None);
}

/// The explicit random cases written by the jsh (`priority_queue_cases.tsv`): outputs and final
/// array order, with constructors/capacities irrelevant to order.
#[test]
fn explicit_cases_match_java() {
    let text = fixture("priority_queue_cases.tsv");
    let mut n = 0;
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let mut p = q();
        let mut outs: Vec<String> = Vec::new();
        let mut tag = 0;
        for op in f[1].split(',') {
            match &op[..1] {
                "+" => {
                    p.add((op[1..].parse().unwrap(), tag));
                    tag += 1;
                }
                "A" => {
                    for k in op[1..].split(';').filter(|s| !s.is_empty()) {
                        p.add((k.parse().unwrap(), tag));
                        tag += 1;
                    }
                }
                "K" => outs.push(show(p.peek().copied())),
                "P" => outs.push(show(p.poll())),
                "-" => {
                    let k: i64 = op[1..].parse().unwrap();
                    outs.push(p.remove_first(|e| e.0 == k).to_string());
                }
                _ => panic!("op {op}"),
            }
        }
        let want_outs = if outs.is_empty() {
            "-".into()
        } else {
            outs.join(",")
        };
        assert_eq!(want_outs, f[2], "outputs, line {n}: {line}");
        assert_eq!(arr(&p), f[3], "array, line {n}: {line}");
        n += 1;
    }
    assert_eq!(n, 150);
}

fn hash_e(f: &mut Fnv64, e: Option<&E>) {
    f.i64(e.map_or(-1, |e| e.0));
    f.i64(e.map_or(-1, |e| e.1));
}

/// Twin of the jsh `pqDigest`: 100000 XorShift64 sequences, keys 0..8, ascending or descending.
#[test]
fn digest_matches_java() {
    let mut g = XorShift64::new(SEED);
    let mut f = Fnv64::new();
    for _ in 0..100_000 {
        let rev = g.next_u64() % 2 == 1;
        let n = 1 + g.next_u64() % 60;
        let mut p: JavaPriorityQueue<E> =
            JavaPriorityQueue::new(
                move |a: &E, b: &E| {
                    if rev {
                        by_key(b, a)
                    } else {
                        by_key(a, b)
                    }
                },
            );
        let mut tag = 0;
        for _ in 0..n {
            let r = g.next_u64() % 10;
            if r < 5 {
                p.add(((g.next_u64() % 8) as i64, tag));
                tag += 1;
            } else if r < 8 {
                hash_e(&mut f, p.poll().as_ref());
            } else if r == 8 {
                hash_e(&mut f, p.peek());
            } else {
                let c = g.next_u64() % 4;
                let mut xs = Vec::new();
                for _ in 0..c {
                    xs.push(((g.next_u64() % 8) as i64, tag));
                    tag += 1;
                }
                p.add_all(xs);
            }
        }
        f.i64(p.len() as i64);
        for e in p.iter() {
            hash_e(&mut f, Some(e));
        }
        while let Some(e) = p.poll() {
            hash_e(&mut f, Some(&e));
        }
    }
    let line = fixture("priority_queue_digest.tsv");
    let want = line.trim().split('\t').nth(2).unwrap();
    assert_eq!(format!("{:016x}", f.finish()), want);
}
