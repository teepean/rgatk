//! `rgatk_hc::graph::digraph::DiGraph` against jgrapht 1.1.0 `DefaultDirectedGraph` (as GATK
//! 4.6.2.0's `SeqGraph` builds it): the `digraph` section of `tests/data/jgrapht_values.tsv`
//! (explicit cases) and `tests/data/jgrapht_digests.tsv` (20,000 cases), both written by
//! `scripts/oracle/hc-jgrapht-fixtures.jsh`, whose `digraphCase` the generator below twins draw
//! for draw. Vertices carry their decimal label, edges their label (the Java edge multiplicity).

mod common;

use common::{fixture, Fnv64, XorShift64, SEED};
use rgatk_hc::graph::digraph::{DiGraph, EdgeId, VertexId};

fn rnd(g: &mut XorShift64, n: usize) -> usize {
    ((g.next_u64() >> 1) % n as u64) as usize
}

fn pm(b: bool) -> &'static str {
    if b {
        "+"
    } else {
        "-"
    }
}

fn join_e(g: &DiGraph<u32, u32>, es: &[EdgeId]) -> String {
    es.iter()
        .map(|&e| g.edge(e).to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn digraph_state(g: &DiGraph<u32, u32>) -> String {
    let vs = g
        .vertices()
        .map(|v| g.vertex(v).to_string())
        .collect::<Vec<_>>()
        .join(",");
    let es = g
        .edges()
        .map(|e| {
            format!(
                "{}:{}>{}",
                g.edge(e),
                g.vertex(g.edge_source(e)),
                g.vertex(g.edge_target(e))
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let adj = g
        .vertices()
        .map(|v| {
            format!(
                "{}={}/{}o{}i{}",
                g.vertex(v),
                g.out_degree(v),
                g.in_degree(v),
                join_e(g, g.outgoing(v)),
                join_e(g, g.incoming(v))
            )
        })
        .collect::<Vec<_>>()
        .join(";");
    format!(
        "V:{vs} E:{es} A:{adj} C:{}",
        if g.has_cycles() { 1 } else { 0 }
    )
}

fn digraph_case(r: &mut XorShift64) -> String {
    let mut g: DiGraph<u32, u32> = DiGraph::new();
    let mut removed_v: Vec<(u32, VertexId)> = Vec::new();
    let mut removed_e: Vec<u32> = Vec::new();
    let (mut next_v, mut next_e) = (0u32, 0u32);
    let n_ops = 1 + rnd(r, 60);
    let mut t = String::new();
    for _ in 0..n_ops {
        let vs: Vec<VertexId> = g.vertices().collect();
        let es: Vec<EdgeId> = g.edges().collect();
        let n = vs.len();
        let m = es.len();
        let k = rnd(r, 100);
        let tok = if k < 15 || n == 0 {
            let l = next_v;
            next_v += 1;
            g.add_vertex(l);
            format!("a{l}+")
        } else if k < 19 {
            if removed_v.is_empty() {
                "r".to_string()
            } else {
                let (l, _) = removed_v.remove(rnd(r, removed_v.len()));
                g.add_vertex(l);
                format!("r{l}+")
            }
        } else if k < 21 {
            // jgrapht refuses a vertex already present; a fresh VertexId cannot be present
            let v = vs[rnd(r, n)];
            format!("x{}-", g.vertex(v))
        } else if k < 55 {
            let si = rnd(r, n);
            let ti = if rnd(r, 100) < 85 {
                si + rnd(r, n - si)
            } else {
                rnd(r, n)
            };
            let l = next_e;
            next_e += 1;
            let ok = g.add_edge(vs[si], vs[ti], l).is_some();
            format!("e{l}:{}>{}{}", g.vertex(vs[si]), g.vertex(vs[ti]), pm(ok))
        } else if k < 60 {
            if removed_e.is_empty() {
                "f".to_string()
            } else {
                let i = rnd(r, removed_e.len());
                let l = removed_e[i];
                let s = vs[rnd(r, n)];
                let d = vs[rnd(r, n)];
                let ok = g.add_edge(s, d, l).is_some();
                if ok {
                    removed_e.remove(i);
                }
                format!("f{l}:{}>{}{}", g.vertex(s), g.vertex(d), pm(ok))
            }
        } else if k < 75 {
            if m == 0 {
                "d".to_string()
            } else {
                let e = es[rnd(r, m)];
                let l = g.remove_edge(e);
                let ok = l.is_some();
                let l = l.unwrap();
                removed_e.push(l);
                format!("d{l}{}", pm(ok))
            }
        } else if k < 80 {
            let s = vs[rnd(r, n)];
            let d = vs[rnd(r, n)];
            let (ls, ld) = (*g.vertex(s), *g.vertex(d));
            let removed = g.remove_edge_between(s, d);
            if let Some((_, l)) = removed {
                removed_e.push(l);
            }
            format!(
                "u{ls}>{ld}={}",
                removed.map_or("-".to_string(), |(_, l)| l.to_string())
            )
        } else if k < 88 {
            if !removed_v.is_empty() && rnd(r, 10) == 0 {
                let (l, old) = removed_v[rnd(r, removed_v.len())];
                format!("k{l}{}", pm(g.remove_vertex(old).is_some()))
            } else {
                let v = vs[rnd(r, n)];
                let l = g.remove_vertex(v);
                let ok = l.is_some();
                let l = l.unwrap();
                removed_v.push((l, v));
                format!("k{l}{}", pm(ok))
            }
        } else if k < 92 {
            let cnt = rnd(r, n.min(4) + 1);
            let mut pool = vs.clone();
            let mut pick = Vec::new();
            for _ in 0..cnt {
                pick.push(pool.remove(rnd(r, pool.len())));
            }
            let labels: Vec<u32> = pick.iter().map(|&v| *g.vertex(v)).collect();
            let ok = g.remove_all_vertices(pick.iter().copied());
            removed_v.extend(labels.iter().copied().zip(pick.iter().copied()));
            format!(
                "K{}{}",
                labels
                    .iter()
                    .map(|l| l.to_string())
                    .collect::<Vec<_>>()
                    .join(","),
                pm(ok)
            )
        } else if k < 96 {
            let cnt = rnd(r, m.min(4) + 1);
            let mut pool = es.clone();
            let mut pick = Vec::new();
            for _ in 0..cnt {
                pick.push(pool.remove(rnd(r, pool.len())));
            }
            let labels = join_e(&g, &pick);
            removed_e.extend(pick.iter().map(|&e| *g.edge(e)));
            let ok = g.remove_all_edges(pick.iter().copied());
            format!("D{labels}{}", pm(ok))
        } else {
            g = g.clone();
            "c".to_string()
        };
        t.push_str(&format!(
            "{tok}/{},{},{} ",
            g.vertex_count(),
            g.edge_count(),
            if g.has_cycles() { 1 } else { 0 }
        ));
    }
    format!("{t}| {}", digraph_state(&g))
}

fn explicit(section: &str) -> Vec<(usize, String)> {
    fixture("jgrapht_values.tsv")
        .lines()
        .filter_map(|l| {
            let mut f = l.splitn(3, '\t');
            (f.next() == Some(section)).then(|| {
                let i = f.next().unwrap().parse().unwrap();
                (i, f.next().unwrap().to_string())
            })
        })
        .collect()
}

fn digest(section: &str) -> (usize, String) {
    fixture("jgrapht_digests.tsv")
        .lines()
        .find_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0] == section).then(|| (f[1].parse().unwrap(), f[2].to_string()))
        })
        .unwrap()
}

#[test]
fn digraph_explicit_cases_match_jgrapht() {
    let want = explicit("digraph");
    assert_eq!(want.len(), 200);
    let mut r = XorShift64::new(SEED ^ 0x4444);
    for (i, w) in want {
        let got = digraph_case(&mut r);
        assert_eq!(got, w, "digraph case {i}");
    }
}

#[test]
fn digraph_digest_matches_jgrapht() {
    let (n, want) = digest("digraph");
    let mut r = XorShift64::new(SEED ^ 0x4444);
    let mut d = Fnv64::new();
    for _ in 0..n {
        d.bytes(digraph_case(&mut r).as_bytes());
        d.bytes(b"\n");
    }
    assert_eq!(format!("{:016x}", d.finish()), want);
}

// ---------------------------------------------------------------------------------------------
// The measured jgrapht 1.1.0 rules, one by one.
// ---------------------------------------------------------------------------------------------

#[test]
fn insertion_order_and_appending_readds() {
    let mut g: DiGraph<u32, u32> = DiGraph::new();
    let v: Vec<VertexId> = (0..4).map(|i| g.add_vertex(i)).collect();
    let e01 = g.add_edge(v[0], v[1], 1).unwrap();
    let e02 = g.add_edge(v[0], v[2], 2).unwrap();
    let _e03 = g.add_edge(v[0], v[3], 3).unwrap();
    // parallel edge refused, self-loop allowed
    assert!(g.add_edge(v[0], v[1], 9).is_none());
    let e00 = g.add_edge(v[0], v[0], 6).unwrap();
    assert_eq!(g.out_degree(v[0]), 4);
    assert_eq!(g.in_degree(v[0]), 1);
    assert!(g.has_cycles());
    // removal keeps the relative order of the rest; a re-add appends
    assert_eq!(g.remove_edge(e02), Some(2));
    assert_eq!(g.remove_edge(e02), None);
    let e02b = g.add_edge(v[0], v[2], 2).unwrap();
    let out: Vec<u32> = g
        .outgoing(v[0])
        .iter()
        .copied()
        .map(|e| *g.edge(e))
        .collect();
    assert_eq!(out, vec![1, 3, 6, 2]);
    let all: Vec<u32> = g.edges().map(|e| *g.edge(e)).collect();
    assert_eq!(all, vec![1, 3, 6, 2]);
    assert_eq!(g.get_edge(v[0], v[2]), Some(e02b));
    assert_eq!(g.remove_edge(e00), Some(6));
    assert!(!g.has_cycles());
    // removing a vertex removes its edges; a re-added vertex goes last
    assert_eq!(g.remove_vertex(v[1]), Some(1));
    assert!(!g.contains_edge(e01));
    let v1b = g.add_vertex(1);
    let vs: Vec<u32> = g.vertices().map(|x| *g.vertex(x)).collect();
    assert_eq!(vs, vec![0, 2, 3, 1]);
    assert!(g.contains_vertex(v1b) && !g.contains_vertex(v[1]));
}

#[test]
fn removal_order_does_not_change_the_result() {
    // GATK removes HashSets of identity-hashed vertices/edges; the order must not matter.
    let build = || {
        let mut g: DiGraph<u32, u32> = DiGraph::new();
        let v: Vec<VertexId> = (0..8).map(|i| g.add_vertex(i)).collect();
        let mut l = 0;
        for i in 0..8 {
            for j in [1usize, 3, 5] {
                g.add_edge(v[i], v[(i + j) % 8], l);
                l += 1;
            }
        }
        (g, v)
    };
    let (mut a, va) = build();
    let (mut b, vb) = build();
    a.remove_all_vertices([va[1], va[4], va[6]]);
    b.remove_all_vertices([vb[6], vb[1], vb[4]]);
    assert_eq!(digraph_state(&a), digraph_state(&b));
    let ea: Vec<EdgeId> = a.edges().step_by(2).collect();
    let mut eb: Vec<EdgeId> = b.edges().step_by(2).collect();
    eb.reverse();
    a.remove_all_edges(ea);
    b.remove_all_edges(eb);
    assert_eq!(digraph_state(&a), digraph_state(&b));
}

#[test]
fn clone_preserves_ids_and_order() {
    let mut g: DiGraph<u32, u32> = DiGraph::new();
    let v: Vec<VertexId> = (0..3).map(|i| g.add_vertex(i)).collect();
    g.add_edge(v[0], v[1], 0);
    let e = g.add_edge(v[0], v[2], 1).unwrap();
    g.add_edge(v[1], v[2], 2);
    g.remove_edge(e);
    g.add_edge(v[0], v[2], 3);
    let c = g.clone();
    assert_eq!(digraph_state(&c), digraph_state(&g));
    assert_eq!(c.vertex(v[2]), &2);
}
