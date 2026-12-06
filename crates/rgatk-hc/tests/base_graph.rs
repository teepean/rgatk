// Ported from GATK 4.6.2.0 BaseGraphUnitTest.java, BaseEdgeUnitTest.java, MultiSampleEdgeUnitTest.java, PathUnitTest.java, SeqVertexUnitTest.java and BaseVertexUnitTest.java (test cases; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::graph::{base_graph, edge, vertex, path, seq_graph}` against GATK 4.6.2.0: the
//! ported GATK unit tests, and the `basegraph` section of `tests/data/jgrapht_values.tsv` /
//! `jgrapht_digests.tsv` (written by `scripts/oracle/hc-jgrapht-fixtures.jsh`, whose
//! `basegraphCase` the generator below twins draw for draw) on
//! `BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>`.

mod common;

use std::collections::HashMap;

use common::{fixture, Fnv64, XorShift64, SEED};
use rgatk_hc::graph::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use rgatk_hc::graph::digraph::{EdgeId, VertexId};
use rgatk_hc::graph::edge::{edge_multiplicity_order, BaseEdge, MultiSampleEdge};
use rgatk_hc::graph::path::Path;
use rgatk_hc::graph::seq_graph::SeqGraph;
use rgatk_hc::graph::vertex::{MultiDeBruijnVertex, SeqVertex};
use rgatk_hc::sw::NEW_SW_PARAMETERS;
use rgatk_hc::HcError;

// ---------------------------------------------------------------------------------------------
// The jgrapht fixture twin (basegraphCase).
// ---------------------------------------------------------------------------------------------

type KGraph = BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>;

fn rnd(g: &mut XorShift64, n: usize) -> usize {
    ((g.next_u64() >> 1) % n as u64) as usize
}

fn rand_bases(r: &mut XorShift64, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rnd(r, 4)]).collect()
}

fn shuffled(r: &mut XorShift64, n: usize) -> Vec<usize> {
    let mut out = Vec::new();
    for i in 0..n {
        out.insert(rnd(r, i + 1), i);
    }
    out
}

#[derive(Default)]
struct Labels {
    v: HashMap<VertexId, i32>,
    e: HashMap<EdgeId, i32>,
}

impl Labels {
    fn v(&self, v: VertexId) -> String {
        self.v[&v].to_string()
    }
    fn vo(&self, v: Option<VertexId>) -> String {
        v.map_or("-".to_string(), |v| self.v(v))
    }
    fn vs(&self, vs: &[VertexId]) -> String {
        vs.iter().map(|&v| self.v(v)).collect::<Vec<_>>().join(",")
    }
    fn e(&self, e: EdgeId) -> String {
        self.e[&e].to_string()
    }
    fn es(&self, es: &[EdgeId]) -> String {
        es.iter().map(|&e| self.e(e)).collect::<Vec<_>>().join(",")
    }
}

fn bstr(b: Option<Vec<u8>>) -> String {
    b.map_or("null".to_string(), |b| String::from_utf8(b).unwrap())
}

fn k_state(g: &KGraph, l: &Labels) -> String {
    let vs: Vec<VertexId> = g.vertices().collect();
    let es = g
        .edges()
        .map(|e| {
            format!(
                "{}:{}>{}",
                l.e(e),
                l.v(g.edge_source(e)),
                l.v(g.edge_target(e))
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let adj = vs
        .iter()
        .map(|&v| format!("{}o{}i{}", l.v(v), l.es(g.outgoing(v)), l.es(g.incoming(v))))
        .collect::<Vec<_>>()
        .join(";");
    format!("V:{} E:{es} A:{adj}", l.vs(&vs))
}

fn seq_state(sg: &SeqGraph) -> String {
    let sv: Vec<VertexId> = sg.vertices().collect();
    let idx: HashMap<VertexId, usize> = sv.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let seqs = sv
        .iter()
        .map(|&v| String::from_utf8(sg.vertex(v).sequence().to_vec()).unwrap())
        .collect::<Vec<_>>()
        .join(",");
    let es = sg
        .edges()
        .map(|e| {
            let x = sg.edge(e);
            format!(
                "{}>{}x{}{}",
                idx[&sg.edge_source(e)],
                idx[&sg.edge_target(e)],
                x.multiplicity(),
                if x.is_ref() { "r" } else { "" }
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let outs = sv
        .iter()
        .map(|&v| {
            sg.outgoing(v)
                .iter()
                .map(|&e| idx[&sg.edge_target(e)].to_string())
                .collect::<Vec<_>>()
                .join(".")
        })
        .collect::<Vec<_>>()
        .join(",");
    format!("[{seqs}|{es}|o{outs}]")
}

fn k_queries(g: &KGraph, l: &Labels) -> String {
    let mut s = format!("S:{} K:{}", l.vs(&g.sources()), l.vs(&g.sinks()));
    let rs = g.reference_source_vertex();
    let rk = g.reference_sink_vertex();
    s += &format!(" RS:{} RK:{} Q:", l.vo(rs), l.vo(rk));
    let mut per = Vec::new();
    for v in g.vertices() {
        let b = |x: bool| if x { '1' } else { '0' };
        let out = g.outgoing(v);
        per.push(format!(
            "{}={}{}{}n{}N{}B{}p{}o{}i{}h{}H{}a{}",
            l.v(v),
            b(g.is_reference_node(v)),
            b(g.is_ref_source(v)),
            b(g.is_ref_sink(v)),
            l.vo(g.next_reference_vertex(v)),
            l.vo(g.next_reference_vertex_with(v, true, None)),
            if out.is_empty() {
                "-".to_string()
            } else {
                l.vo(g.next_reference_vertex_with(v, true, Some(out[0])))
            },
            l.vo(g.prev_reference_vertex(v)),
            l.vs(&g.outgoing_vertices_of(v)),
            l.vs(&g.incoming_vertices_of(v)),
            g.heaviest_incoming_edge(v)
                .map_or("-".to_string(), |e| l.e(e)),
            g.heaviest_outgoing_edge(v)
                .map_or("-".to_string(), |e| l.e(e)),
            String::from_utf8(g.additional_sequence(v).to_vec()).unwrap(),
        ));
    }
    s += &per.join(";");
    s += &format!(" C:{}", if g.has_cycles() { 1 } else { 0 });
    if let (Some(rs), Some(rk)) = (rs, rk) {
        s += &format!(
            " RB:{},{},{},{}",
            bstr(g.reference_bytes(rs, rk, false, false)),
            bstr(g.reference_bytes(rs, rk, false, true)),
            bstr(g.reference_bytes(rs, rk, true, false)),
            bstr(g.reference_bytes(rs, rk, true, true))
        );
    }
    s += &format!(" SG:{}", seq_state(&g.to_sequence_graph()));
    s
}

fn exc_kind(r: Result<(), HcError>) -> String {
    match r {
        Ok(()) => "ok".to_string(),
        Err(HcError::Graph(msg)) => {
            if msg.starts_with("Graph must have ref source and sink") {
                "EXC0".to_string()
            } else if msg.starts_with("Should have eliminated all but the reference sink") {
                "EXC1".to_string()
            } else if msg.starts_with("Should have eliminated all but the reference source") {
                "EXC2".to_string()
            } else {
                format!("EXC?{msg}")
            }
        }
        Err(e) => panic!("unexpected error {e}"),
    }
}

fn basegraph_case(r: &mut XorShift64) -> String {
    let k = 1 + rnd(r, 4);
    let n_ref = 1 + rnd(r, 8);
    let n_ref2 = if rnd(r, 100) < 15 { 1 + rnd(r, 4) } else { 0 };
    let n_extra = rnd(r, 10);
    let total = n_ref + n_ref2 + n_extra;
    let kmers: Vec<Vec<u8>> = (0..total).map(|_| rand_bases(r, k)).collect();
    let mut g = KGraph::new(k);
    let mut l = Labels::default();
    let mut ids: Vec<Option<VertexId>> = vec![None; total];
    for i in shuffled(r, total) {
        let v = g.add_vertex(MultiDeBruijnVertex::new(kmers[i].clone()));
        ids[i] = Some(v);
        l.v.insert(v, i as i32);
    }
    let ids: Vec<VertexId> = ids.into_iter().map(Option::unwrap).collect();
    let mut specs: Vec<(usize, usize, bool, i32)> = Vec::new();
    for i in 0..n_ref.saturating_sub(1) {
        specs.push((i, i + 1, true, 1 + rnd(r, 3) as i32));
    }
    for i in 0..n_ref2.saturating_sub(1) {
        specs.push((n_ref + i, n_ref + i + 1, true, 1 + rnd(r, 3) as i32));
    }
    let n_rand = rnd(r, 16);
    for _ in 0..n_rand {
        let s = rnd(r, total);
        let t = rnd(r, total);
        specs.push((s, t, false, 1 + rnd(r, 3) as i32));
    }
    let mut added = String::new();
    for i in shuffled(r, specs.len()) {
        let (s, t, is_ref, m) = specs[i];
        match g.add_edge(ids[s], ids[t], MultiSampleEdge::new(is_ref, m, 1)) {
            Some(e) => {
                l.e.insert(e, i as i32);
                added.push('+');
            }
            None => added.push('-'),
        }
    }
    let mut out = format!(
        "k{k} add:{added} | {} | {}",
        k_state(&g, &l),
        k_queries(&g, &l)
    );
    let op = rnd(r, 6);
    out += &format!(" | OP{op} ");
    match op {
        0 => {
            g.remove_singleton_orphan_vertices();
            out += "ok";
        }
        1 => {
            g.remove_vertices_not_connected_to_ref_regardless_of_edge_direction();
            out += "ok";
        }
        2 => out += &exc_kind(g.remove_paths_not_connected_to_ref()),
        3 => {
            g.clean_non_ref_paths();
            out += "ok";
        }
        4 => {
            let mut c = g.clone();
            let m = rnd(r, 4);
            let cv: Vec<VertexId> = c.vertices().collect();
            let ce: Vec<EdgeId> = c.edges().collect();
            if m == 1 && !cv.is_empty() {
                c.remove_vertex(cv[rnd(r, cv.len())]);
            }
            if m == 2 {
                let v = c.add_vertex(MultiDeBruijnVertex::new(rand_bases(r, k)));
                l.v.insert(v, 1000);
            }
            if m == 3 && !ce.is_empty() {
                c.remove_edge(ce[rnd(r, ce.len())]);
            }
            out += &format!(
                "m{m} ge{}{} clone {}",
                KGraph::graph_equals(&g, &c) as i32,
                KGraph::graph_equals(&c, &g) as i32,
                k_state(&c, &l)
            );
        }
        _ => {
            let mut sg = g.to_sequence_graph();
            out += &format!(
                "ge{} ",
                SeqGraph::graph_equals(&sg, &g.to_sequence_graph()) as i32
            );
            sg.clean_non_ref_paths();
            out += &format!("{} ", seq_state(&sg));
            sg.remove_singleton_orphan_vertices();
            out += &format!("{} ", seq_state(&sg));
            sg.remove_vertices_not_connected_to_ref_regardless_of_edge_direction();
            out += &format!("{} ", seq_state(&sg));
            let res = exc_kind(sg.remove_paths_not_connected_to_ref());
            out += &format!("{res} {}", seq_state(&sg));
        }
    }
    out += &format!(" | {} | {}", k_state(&g, &l), k_queries(&g, &l));
    out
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
fn basegraph_explicit_cases_match_gatk() {
    let want = explicit("basegraph");
    assert_eq!(want.len(), 200);
    let mut r = XorShift64::new(SEED ^ 0x5555);
    for (i, w) in want {
        let got = basegraph_case(&mut r);
        assert_eq!(got, w, "basegraph case {i}");
    }
}

#[test]
fn basegraph_digest_matches_gatk() {
    let (n, want) = digest("basegraph");
    let mut r = XorShift64::new(SEED ^ 0x5555);
    let mut d = Fnv64::new();
    for _ in 0..n {
        d.bytes(basegraph_case(&mut r).as_bytes());
        d.bytes(b"\n");
    }
    assert_eq!(format!("{:016x}", d.finish()), want);
}

// ---------------------------------------------------------------------------------------------
// BaseGraphUnitTest
// ---------------------------------------------------------------------------------------------

/// `setUp`: A -> C(v2) -> C(v4) -> C(v5), v2 <-> v3.
fn setup() -> (SeqGraph, [VertexId; 5]) {
    let mut g = SeqGraph::new(11);
    let v1 = g.add_vertex(SeqVertex::new("A"));
    let v2 = g.add_vertex(SeqVertex::new("C"));
    let v3 = g.add_vertex(SeqVertex::new("C"));
    let v4 = g.add_vertex(SeqVertex::new("C"));
    let v5 = g.add_vertex(SeqVertex::new("C"));
    g.add_edges(&[v1, v2]);
    g.add_edges(&[v2, v4]);
    g.add_edges(&[v3, v2]);
    g.add_edges(&[v2, v3]);
    g.add_edges(&[v4, v5]);
    (g, [v1, v2, v3, v4, v5])
}

fn sorted(mut v: Vec<VertexId>) -> Vec<VertexId> {
    v.sort();
    v
}

#[test]
fn sequence_graph() {
    let (g, _) = setup();
    let sg = g.to_sequence_graph();
    assert_eq!(sg.vertex_count(), 5);
    assert_eq!(sg.edge_count(), 5);
}

#[test]
fn sources_and_sinks() {
    let (g, [v1, _, v3, v4, v5]) = setup();
    assert_eq!(g.sources(), vec![v1]);
    assert_eq!(g.sinks(), vec![v5]);
    assert!(g.has_cycles());
    assert!(g.contains_all_vertices([v1, v3, v4]));
    assert_eq!(g.reference_source_vertex(), None);
}

#[test]
fn incoming_and_outgoing_vertices() {
    let (g, [v1, v2, v3, v4, v5]) = setup();
    assert_eq!(g.outgoing_vertices_of(v1), vec![v2]);
    assert!(g.incoming_vertices_of(v1).is_empty());
    assert_eq!(sorted(g.outgoing_vertices_of(v2)), sorted(vec![v3, v4]));
    assert_eq!(sorted(g.incoming_vertices_of(v2)), sorted(vec![v1, v3]));
    assert_eq!(g.outgoing_vertices_of(v3), vec![v2]);
    assert_eq!(g.incoming_vertices_of(v3), vec![v2]);
    assert_eq!(g.outgoing_vertices_of(v4), vec![v5]);
    assert_eq!(g.incoming_vertices_of(v4), vec![v2]);
    assert!(g.outgoing_vertices_of(v5).is_empty());
    assert_eq!(g.incoming_vertices_of(v5), vec![v4]);
}

#[test]
fn remove_singleton_orphan_vertices() {
    let (mut g, kept) = setup();
    let rm1 = g.add_vertex(SeqVertex::new("CAGT"));
    let rm2 = g.add_vertex(SeqVertex::new("AGTC"));
    assert_eq!(g.vertex_count(), kept.len() + 2);
    let rm12e = g.add_edge(rm1, rm2, BaseEdge::new(false, 1)).unwrap();
    let original = g.clone();
    g.remove_singleton_orphan_vertices();
    assert!(
        SeqGraph::graph_equals(&original, &g),
        "Graph with disconnected component but edges between components shouldn't be modified"
    );
    g.remove_edge(rm12e);
    g.remove_singleton_orphan_vertices();
    assert!(g.contains_all_vertices(kept));
    assert!(!g.contains_vertex(rm1));
    assert!(!g.contains_vertex(rm2));
}

#[test]
fn remove_singleton_orphan_vertices_on_single_ref_node() {
    let mut g = SeqGraph::new(11);
    let v1 = g.add_vertex(SeqVertex::new("A"));
    g.remove_singleton_orphan_vertices();
    assert!(g.contains_vertex(v1));
    assert_eq!(g.vertex_count(), 1);
}

#[test]
fn is_ref_source_and_sink() {
    let mut g = SeqGraph::new(11);
    assert_eq!(g.kmer_size(), 11);
    let v1 = g.add_vertex(SeqVertex::new("A"));
    assert!(g.is_ref_source(v1));
    assert!(g.is_ref_sink(v1));
    assert!(g.is_reference_node(v1));

    let v2 = g.add_vertex(SeqVertex::new("C"));
    let v3 = g.add_vertex(SeqVertex::new("C"));
    let v4 = g.add_vertex(SeqVertex::new("C"));
    let v5 = g.add_vertex(SeqVertex::new("C"));
    g.add_edges(&[v1, v2]);
    g.add_edges(&[v2, v3]);
    let edge_count_way_before = g.edge_count();
    g.add_or_update_edge(v3, v4, BaseEdge::new(true, 1));
    let edge_count_before = g.edge_count();
    assert_eq!(edge_count_way_before + 1, edge_count_before);
    g.add_or_update_edge(v3, v4, BaseEdge::new(true, 1));
    assert_eq!(g.edge_count(), edge_count_before);
    let e34 = g.get_edge(v3, v4).unwrap();
    assert_eq!(g.edge(e34).multiplicity(), 2);

    let v4v5 = g.add_edge(v4, v5, BaseEdge::new(false, 1)).unwrap();
    assert_eq!(g.incoming_edge_of(v5), Some(v4v5));
    assert_eq!(g.outgoing_edge_of(v4), Some(v4v5));

    for (v, src, sink, node) in [
        (v1, false, false, false),
        (v2, false, false, false),
        (v3, true, false, true),
        (v4, false, true, true),
        (v5, false, false, false),
    ] {
        assert_eq!(g.is_ref_source(v), src);
        assert_eq!(g.is_ref_sink(v), sink);
        assert_eq!(g.is_reference_node(v), node);
    }

    assert_eq!(g.prev_reference_vertex(v1), None);
    assert_eq!(g.prev_reference_vertex(v4), Some(v3));
    assert_eq!(g.next_reference_vertex(v1), None);
    assert_eq!(g.next_reference_vertex(v3), Some(v4));
    assert_eq!(g.next_reference_vertex_with(v4, false, Some(v4v5)), None);
    assert_eq!(g.next_reference_vertex_with(v4, true, Some(v4v5)), None);
}

#[test]
fn remove_paths_not_connected_to_ref() {
    let mut g = SeqGraph::new(11);
    let nv = |g: &mut SeqGraph, s: &str| g.add_vertex(SeqVertex::new(s));
    let src = nv(&mut g, "A");
    let end = nv(&mut g, "A");
    let g1 = nv(&mut g, "C");
    let g2 = nv(&mut g, "G");
    let g3 = nv(&mut g, "T");
    let g4 = nv(&mut g, "AA");
    let g5 = nv(&mut g, "AA");
    let g6 = nv(&mut g, "AA");
    let g7 = nv(&mut g, "AA");
    let g8 = nv(&mut g, "AA");
    g.add_edges_with(|| BaseEdge::new(true, 1), &[src, g1, g2, g4, end]);
    g.add_edges(&[src, g1, g5, g6, g7, end]);
    g.add_edges(&[src, g1, g5, g8, g7, end]);
    g.add_edges(&[src, g1, g3, end]);

    let good = g.clone();

    let b1 = nv(&mut g, "CC");
    let b2 = nv(&mut g, "GG");
    let b3 = nv(&mut g, "TT");
    let b4 = nv(&mut g, "AAA");
    let b5 = nv(&mut g, "CCC");
    let b6 = nv(&mut g, "GGG");
    let b7 = nv(&mut g, "AAAA");
    let b8 = nv(&mut g, "GGGG");
    let b9 = nv(&mut g, "CCCC");
    g.add_edges(&[src, b1]);
    g.add_edges(&[b6, src]);
    g.add_edges(&[g4, b2]);
    g.add_edges(&[g3, b3, b4]);
    g.add_edges(&[end, b5]);
    g.add_edges(&[g3, b7, b8, b7]);
    g.add_edges(&[g3, b9, b9]);

    g.remove_paths_not_connected_to_ref().unwrap();
    assert!(
        SeqGraph::graph_equals(&g, &good),
        "Failed to remove exactly the bad nodes"
    );
}

#[test]
fn remove_paths_not_connected_to_ref_needs_ref_source_and_sink() {
    let (mut g, _) = setup();
    let err = g.remove_paths_not_connected_to_ref().unwrap_err();
    assert_eq!(
        err.to_string(),
        "Graph must have ref source and sink vertices"
    );
}

#[test]
fn remove_vertices_not_connected_to_ref_regardless_of_edge_direction() {
    let mut g = SeqGraph::new(11);
    let nv = |g: &mut SeqGraph, s: &str| g.add_vertex(SeqVertex::new(s));
    let src = nv(&mut g, "A");
    let end = nv(&mut g, "A");
    let g1 = nv(&mut g, "C");
    let g2 = nv(&mut g, "G");
    let g3 = nv(&mut g, "T");
    let g4 = nv(&mut g, "AA");
    let g5 = nv(&mut g, "AA");
    let g6 = nv(&mut g, "AA");
    let g7 = nv(&mut g, "AA");
    let g8 = nv(&mut g, "AA");
    let g_prev = nv(&mut g, "AA");
    let g_prev1 = nv(&mut g, "AA");
    let g_prev2 = nv(&mut g, "AA");
    let g_after = nv(&mut g, "AA");
    let g_after1 = nv(&mut g, "AA");
    let g_after2 = nv(&mut g, "AA");
    g.add_edges_with(|| BaseEdge::new(true, 1), &[src, g1, g2, g4, end]);
    g.add_edges(&[src, g1, g5, g6, g7, end]);
    g.add_edges(&[src, g1, g5, g8, g7, end]);
    g.add_edges(&[src, g1, g3, end]);
    g.add_edges(&[g_prev, src]);
    g.add_edges(&[g_prev1, g_prev2, src]);
    g.add_edges(&[end, g_after]);
    g.add_edges(&[end, g_after1, g_after2]);

    let good = g.clone();

    let b1 = nv(&mut g, "CC");
    let b2 = nv(&mut g, "GG");
    let b3 = nv(&mut g, "TT");
    let b4 = nv(&mut g, "AAA");
    let b5 = nv(&mut g, "CCC");
    let b6 = nv(&mut g, "GGG");
    let _ = b1;
    g.add_edges(&[b2, b3]);
    g.add_edges(&[b4, b5, b4]);
    g.add_edges(&[b6, b6]);

    g.remove_vertices_not_connected_to_ref_regardless_of_edge_direction();
    assert!(
        SeqGraph::graph_equals(&g, &good),
        "Failed to remove exactly the bad nodes"
    );
}

#[test]
fn heaviest_edges_take_the_first_maximum() {
    let mut g = KGraph::new(3);
    let a = g.add_vertex(MultiDeBruijnVertex::new("ACG"));
    let b = g.add_vertex(MultiDeBruijnVertex::new("CGT"));
    let c = g.add_vertex(MultiDeBruijnVertex::new("CGA"));
    let d = g.add_vertex(MultiDeBruijnVertex::new("GTA"));
    assert_eq!(g.heaviest_outgoing_edge(a), None);
    let ab = g.add_edge(a, b, MultiSampleEdge::new(false, 3, 1)).unwrap();
    let _ac = g.add_edge(a, c, MultiSampleEdge::new(false, 3, 1)).unwrap();
    assert_eq!(g.heaviest_outgoing_edge(a), Some(ab));
    let ad = g.add_edge(a, d, MultiSampleEdge::new(false, 4, 1)).unwrap();
    assert_eq!(g.heaviest_outgoing_edge(a), Some(ad));
    let bd = g.add_edge(b, d, MultiSampleEdge::new(false, 4, 1)).unwrap();
    assert_eq!(g.heaviest_incoming_edge(d), Some(ad));
    g.edge_mut(bd).inc_multiplicity(1);
    assert_eq!(g.heaviest_incoming_edge(d), Some(bd));
}

#[test]
fn to_sequence_graph_uses_kmer_suffixes() {
    let mut g = KGraph::new(3);
    let a = g.add_vertex(MultiDeBruijnVertex::new("ACG"));
    let b = g.add_vertex(MultiDeBruijnVertex::new("CGT"));
    g.add_edge(a, b, MultiSampleEdge::new(true, 2, 1));
    let sg = g.to_sequence_graph();
    let vs: Vec<&[u8]> = sg.vertices().map(|v| sg.vertex(v).sequence()).collect();
    assert_eq!(vs, vec![&b"ACG"[..], &b"T"[..]]);
    let e = sg.edges().next().unwrap();
    assert!(sg.edge(e).is_ref());
    assert_eq!(sg.edge(e).multiplicity(), 2);
    assert_eq!(sg.kmer_size(), 3);
}

// ---------------------------------------------------------------------------------------------
// BaseEdgeUnitTest
// ---------------------------------------------------------------------------------------------

#[test]
fn base_edge_basic() {
    for mult in [1, 2, 3] {
        for is_ref in [true, false] {
            let mut e = BaseEdge::new(is_ref, mult);
            assert_eq!(e.is_ref(), is_ref);
            assert_eq!(e.multiplicity(), mult);
            assert_eq!(e.pruning_multiplicity(), mult);
            e.set_is_ref(!is_ref);
            assert_eq!(e.is_ref(), !is_ref);
            e.set_multiplicity(mult + 1);
            assert_eq!(e.multiplicity(), mult + 1);
            assert_eq!(e.pruning_multiplicity(), mult + 1);
            e.inc_multiplicity(2);
            assert_eq!(e.multiplicity(), mult + 3);
            assert_eq!(e.pruning_multiplicity(), mult + 3);
            let copy = e.copy();
            assert_eq!(copy.is_ref(), e.is_ref());
            assert_eq!(copy.multiplicity(), e.multiplicity());
            assert_eq!(copy.pruning_multiplicity(), e.pruning_multiplicity());
        }
    }
}

#[test]
fn base_edge_add() {
    for mult in [1, 2, 3] {
        for is_ref in [true, false] {
            let mut e1 = BaseEdge::new(is_ref, mult);
            let e2 = BaseEdge::new(is_ref, mult);
            e1.add(&e2);
            assert_eq!(e1.is_ref(), is_ref);
            assert_eq!(e1.multiplicity(), mult * 2);
            assert_eq!(e1.pruning_multiplicity(), mult * 2);
            e1.add(&BaseEdge::new(!is_ref, mult));
            assert!(e1.is_ref());
        }
    }
}

#[test]
fn base_edge_make_or_edge() {
    let e1f = BaseEdge::new(false, 1);
    let e2f = BaseEdge::new(false, 2);
    let e1e2 = BaseEdge::make_or_edge([&e1f, &e2f], 4);
    assert_eq!(e1e2.multiplicity(), 4);
    assert!(!e1e2.is_ref());
    let e3t = BaseEdge::new(true, 3);
    let e1e2e3 = BaseEdge::make_or_edge([&e1f, &e2f, &e3t], 4);
    assert_eq!(e1e2e3.multiplicity(), 4);
    assert!(e1e2e3.is_ref());
}

#[test]
fn base_edge_weight_comparator() {
    let mut edges = [
        BaseEdge::new(false, 1),
        BaseEdge::new(false, 2),
        BaseEdge::new(true, 5),
        BaseEdge::new(false, 10),
    ];
    edges.sort_by(edge_multiplicity_order);
    let m: Vec<i32> = edges.iter().map(|e| e.multiplicity()).collect();
    assert_eq!(m, vec![10, 5, 2, 1]);
}

#[test]
#[should_panic]
fn base_edge_negative_multiplicity() {
    BaseEdge::new(false, -1);
}

// ---------------------------------------------------------------------------------------------
// MultiSampleEdgeUnitTest
// ---------------------------------------------------------------------------------------------

/// GATK `Utils.makePermutations(objects, n, withReplacement = false)`.
fn make_permutations(objects: &[i32], n: usize) -> Vec<Vec<i32>> {
    if n == 0 {
        return vec![vec![]];
    }
    let mut out = Vec::new();
    for sub in make_permutations(objects, n - 1) {
        for &o in objects {
            if !sub.contains(&o) {
                let mut p = sub.clone();
                p.push(o);
                out.push(p);
            }
        }
    }
    out
}

#[test]
fn multi_sample_edge_multiplicity() {
    let counts_per_sample = [0, 1, 2, 3, 4, 5];
    for num_samples_pruning in [1usize, 2, 3] {
        for n_samples in 1..=5 {
            for perm in make_permutations(&counts_per_sample, n_samples) {
                let mut edge = MultiSampleEdge::new(false, 0, num_samples_pruning);
                assert_eq!(edge.multiplicity(), 0);
                assert_eq!(edge.pruning_multiplicity(), 0);
                let copy = edge.copy();
                assert_eq!(
                    edge.current_single_sample_multiplicity(),
                    copy.current_single_sample_multiplicity()
                );
                assert_eq!(edge.pruning_multiplicity(), copy.pruning_multiplicity());
                assert_eq!(edge.multiplicity(), copy.multiplicity());

                let mut total = 0;
                for &c in &perm {
                    let mut count_for_sample = 0;
                    for _ in 0..c {
                        edge.inc_multiplicity(1);
                        total += 1;
                        count_for_sample += 1;
                        assert_eq!(edge.multiplicity(), total);
                        assert_eq!(edge.current_single_sample_multiplicity(), count_for_sample);
                    }
                    edge.flush_single_sample_multiplicity();
                }
                let mut counts = perm.clone();
                counts.push(0);
                counts.sort();
                let prune = counts[counts.len().saturating_sub(num_samples_pruning)];
                assert_eq!(edge.multiplicity(), total);
                assert_eq!(
                    edge.pruning_multiplicity(),
                    prune,
                    "{perm:?} {num_samples_pruning}"
                );
            }
        }
    }
}

#[test]
fn multi_sample_edge_class_doc_example() {
    let mut e = MultiSampleEdge::new(false, 1, 1);
    e.inc_multiplicity(1);
    assert_eq!(e.pruning_multiplicity(), 1);
    e.flush_single_sample_multiplicity();
    assert_eq!(e.pruning_multiplicity(), 2);
    e.inc_multiplicity(3);
    assert_eq!(e.pruning_multiplicity(), 2);
    e.flush_single_sample_multiplicity();
    assert_eq!(e.pruning_multiplicity(), 3);
    assert_eq!(e.multiplicity(), 5);
}

// ---------------------------------------------------------------------------------------------
// PathUnitTest
// ---------------------------------------------------------------------------------------------

#[test]
fn path_align_really_long_deletion() {
    let reference = "ATGGTGGCTCATACCTGTAATCCCAGCACTTTGGGAGGCCGAGGCGGGAACATCACCTGAGGCCAGGAGTTCAAAACCAGCCTGGCTAACATAGCAAAACCCCATCTCTAATGAAAATACAAAAATTAGCTGGGTGTGGTGGTGTCCGCCTGTAGTCCCAGCTACTCAGGAGACTAAGGCATGAGAATCACTTGAACCCAGGATGCAGAGGCTGTAGTGAGCCGAGATTGCACCACGGCTGCACTCCAGCCTGGGCAACAGAGCGAGACTCTGTCTCAAATAAAATAGCGTAACGTAACATAACATAACATAACATAACATAACATAACATAACATAACATAACATAACATAACACAACAACAAAATAAAATAACATAAATCATGTTGTTAGGAAAAAAATCAGTTATGCAGCTACATGCTATTTACAAGAGATATACCTTAAAATATAAGACACAGAGGCCGGGCGCGGTAGCTCATGCCTGTAATCCCAGCACTTTGGGAGGCTGAGGCAAGCGGATCATGAGGTCAGGAGATCGAGACCATCC";
    let hap = "ATGGTGGCTCATACCTGTAATCCCAGCACTTTGGGAGGCTGAGGCAAGCGGATCATGAGGTCAGGAGATCGAGACCATCCT";
    let mut g = SeqGraph::new(11);
    let v = g.add_vertex(SeqVertex::new(hap));
    let path = Path::new(v, &g);
    let cigar = path
        .calculate_cigar(&g, reference.as_bytes(), &NEW_SW_PARAMETERS)
        .unwrap();
    assert!(cigar.is_none(), "Should have failed gracefully");
}

#[test]
#[should_panic]
fn path_bad_path() {
    let mut g = SeqGraph::new(3);
    let v1 = g.add_vertex(SeqVertex::new("a"));
    g.remove_vertex(v1);
    Path::new(v1, &g);
}

#[test]
#[should_panic]
fn path_bad_path2() {
    let mut g = SeqGraph::new(3);
    let v2 = g.add_vertex(SeqVertex::new("b"));
    let path = Path::new(v2, &g);
    let mut g2 = SeqGraph::new(3);
    let v3_2 = g2.add_vertex(SeqVertex::new("c2"));
    let v4_2 = g2.add_vertex(SeqVertex::new("d2"));
    let e34_2 = g2.add_edge(v3_2, v4_2, BaseEdge::new(false, 1)).unwrap();
    path.extended(e34_2, &g);
}

#[test]
#[should_panic]
fn path_bad_path3() {
    let mut g = SeqGraph::new(3);
    let v2 = g.add_vertex(SeqVertex::new("b"));
    let path = Path::new(v2, &g);
    let mut g2 = SeqGraph::new(3);
    let v3_2 = g2.add_vertex(SeqVertex::new("c2"));
    let v4_2 = g2.add_vertex(SeqVertex::new("d2"));
    let e34_2 = g2.add_edge(v3_2, v4_2, BaseEdge::new(false, 1)).unwrap();
    path.prepended(e34_2, &g);
}

#[test]
#[should_panic]
fn path_must_be_contiguous() {
    let mut g = SeqGraph::new(3);
    let a = g.add_vertex(SeqVertex::new("a"));
    let b = g.add_vertex(SeqVertex::new("b"));
    let c = g.add_vertex(SeqVertex::new("c"));
    let bc = g.add_edge(b, c, BaseEdge::new(false, 1)).unwrap();
    Path::new(a, &g).extended(bc, &g);
}

#[test]
fn path_with_no_edges_contains_1_node() {
    let mut g = SeqGraph::new(3);
    let v1 = g.add_vertex(SeqVertex::new("a"));
    let v2 = g.add_vertex(SeqVertex::new("b"));
    let path = Path::new(v2, &g);
    assert!(!path.contains_vertex(v1, &g));
    assert!(path.contains_vertex(v2, &g));
}

#[test]
fn path_make_path() {
    let mut g = SeqGraph::new(3);
    let v1 = g.add_vertex(SeqVertex::new("a"));
    let v2 = g.add_vertex(SeqVertex::new("b"));
    let v3 = g.add_vertex(SeqVertex::new("c"));
    let v4 = g.add_vertex(SeqVertex::new("d"));
    let e1 = g.add_edge(v1, v2, BaseEdge::new(false, 1)).unwrap();
    g.edge_mut(e1).inc_multiplicity(1);
    let e2 = g.add_edge(v2, v3, BaseEdge::new(false, 1)).unwrap();
    g.add_edge(v3, v4, BaseEdge::new(false, 1)).unwrap();
    let path = Path::new(v2, &g);
    let path1 = path.extended(e2, &g);
    let path2 = path1.prepended(e1, &g);

    assert_eq!(path.len(), 0);
    assert_eq!(path1.len(), 1);
    assert_eq!(path2.len(), 2);

    for (p, want) in [
        (&path2, [true, true, true, false]),
        (&path1, [false, true, true, false]),
        (&path, [false, true, false, false]),
    ] {
        for (v, w) in [v1, v2, v3, v4].into_iter().zip(want) {
            assert_eq!(p.contains_vertex(v, &g), w);
        }
    }

    assert!(!path2.paths_are_the_same(&path1));
    assert!(path1.paths_are_the_same(&path1));

    assert_eq!(path.vertices(&g).len(), 1);
    assert_eq!(path.last_vertex(), v2);
    assert_eq!(path.first_vertex(&g), v2);
    assert_eq!(path1.first_vertex(&g), v2);
    assert_eq!(path1.last_vertex(), v3);
    assert_eq!(path2.vertices(&g), vec![v1, v2, v3]);
    assert_eq!(path2.edges(), &[e1, e2]);
    assert_eq!(path2.last_edge(), Some(e2));
    assert_eq!(path.bases(&g), b"b".to_vec());
    assert_eq!(path2.bases(&g), b"abc".to_vec());
    assert_eq!(path.extended_by(&[e2], &g), path1);
}

#[test]
fn path_bases_use_kmer_suffixes() {
    let mut g = KGraph::new(3);
    let a = g.add_vertex(MultiDeBruijnVertex::new("ACG"));
    let b = g.add_vertex(MultiDeBruijnVertex::new("CGT"));
    let c = g.add_vertex(MultiDeBruijnVertex::new("GTT"));
    let ab = g.add_edge(a, b, MultiSampleEdge::new(true, 1, 1)).unwrap();
    let bc = g.add_edge(b, c, MultiSampleEdge::new(true, 1, 1)).unwrap();
    let p = Path::new(a, &g).extended(ab, &g).extended(bc, &g);
    assert_eq!(p.bases(&g), b"ACGTT".to_vec());
    // a path with no edges uses the full sequence of its vertex, even if it is not a source
    assert_eq!(Path::new(c, &g).bases(&g), b"GTT".to_vec());
}

// ---------------------------------------------------------------------------------------------
// SeqVertexUnitTest, BaseVertexUnitTest
// ---------------------------------------------------------------------------------------------

#[test]
fn seq_vertex_identity() {
    // SeqVertex equality is identity: two vertices with the same bases are distinct.
    let mut g = SeqGraph::new(3);
    let v1 = g.add_vertex(SeqVertex::new("ACT"));
    let v1_neq = g.add_vertex(SeqVertex::new("ACT"));
    assert_ne!(v1, v1_neq);
    assert_eq!(g.vertex_count(), 2);
    assert!(g.vertex(v1).seq_equals(g.vertex(v1_neq)));
}

#[test]
fn seq_vertex_without_suffix() {
    let bases = "ACGTACGTACGT";
    let l = bases.len();
    for suffix_length in 0..=l {
        let suffix_start = l - suffix_length;
        let expected = if suffix_length == l {
            None
        } else {
            Some(&bases[..suffix_start])
        };
        let suffix = &bases[suffix_start..];
        let got = SeqVertex::new(bases).without_suffix(suffix.as_bytes());
        assert_eq!(
            got.as_ref().map(|v| v.sequence_string()),
            expected.map(str::to_string),
            "suffix {suffix}"
        );
    }
}

#[test]
fn seq_vertex_without_prefix_and_suffix() {
    let v = SeqVertex::new("ACGTAC");
    assert_eq!(
        v.without_prefix_and_suffix(b"AC", b"AC")
            .unwrap()
            .sequence(),
        b"GT"
    );
    assert!(v.without_prefix_and_suffix(b"ACG", b"TAC").is_none());
}

#[test]
fn base_vertex_basic() {
    let v = SeqVertex::new("ACT");
    assert_eq!(v.sequence(), b"ACT");
    assert_eq!(v.additional_sequence(false), b"ACT");
    assert_eq!(v.additional_sequence(true), b"ACT");
    assert_eq!(v.sequence_string(), "ACT");
    assert_eq!(v.len(), 3);
    assert!(SeqVertex::new("").is_empty());
}

#[test]
fn multi_de_bruijn_vertex_suffix() {
    let v = MultiDeBruijnVertex::new("ACT");
    assert_eq!(v.kmer_size(), 3);
    assert_eq!(v.suffix(), b'T');
    assert_eq!(v.sequence(), b"ACT");
    assert_eq!(v.additional_sequence(true), b"ACT");
    assert_eq!(v.additional_sequence(false), b"T");
}
