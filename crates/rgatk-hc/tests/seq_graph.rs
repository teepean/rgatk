// Ported from GATK 4.6.2.0 SeqGraphUnitTest.java, CommonSuffixSplitterUnitTest.java, CommonSuffixMergerUnitTest.java, SharedVertexSequenceSplitterUnitTest.java, SharedSequenceMergerUnitTest.java, GraphUtilsUnitTest.java and TestGraph.java (test cases; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::graph::{seq_graph, merge, split, graph_utils}` against GATK 4.6.2.0: the ported
//! GATK unit tests, and the `random`, `kmer`, `bubble` and `steps` sections of
//! `tests/data/seqgraph_values.tsv` / `seqgraph_digests.tsv` (written by
//! `scripts/oracle/hc-seqgraph-fixtures.jsh`, whose generators the twins below follow draw for
//! draw).
//!
//! GATK's tests compare haplotype sets with `GraphBasedKBestHaplotypeFinder`; here an exhaustive
//! source-to-sink path enumeration stands in (its haplotypes are equal by bases only, since
//! `KBestHaplotype.isReference` is never true, and every path is listed).

mod common;

use std::collections::{HashMap, HashSet, VecDeque};

use common::{fixture, Fnv64, XorShift64, SEED};
use rgatk_hc::graph::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use rgatk_hc::graph::digraph::{EdgeId, VertexId};
use rgatk_hc::graph::edge::BaseEdge;
use rgatk_hc::graph::graph_utils::{
    common_maximum_prefix_length, common_maximum_suffix_length, get_kmers, min_kmer_length,
};
use rgatk_hc::graph::merge::{
    MergeCommonSuffices, MergeDiamonds, MergeTails, SharedSequenceMerger, VertexBasedTransformer,
    MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES,
};
use rgatk_hc::graph::seq_graph::SeqGraph;
use rgatk_hc::graph::split::{
    common_prefix_and_suffix_of_vertices, CommonSuffixSplitter, SharedVertexSequenceSplitter,
    SplitCommonSuffices,
};
use rgatk_hc::graph::vertex::{MultiDeBruijnVertex, SeqVertex};
use rgatk_hc::HcError;

// ---------------------------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------------------------

fn sv(g: &mut SeqGraph, s: &str) -> VertexId {
    g.add_vertex(SeqVertex::new(s.as_bytes()))
}

fn seq(g: &SeqGraph, v: VertexId) -> String {
    g.vertex(v).sequence_string()
}

/// Every source-to-sink path's bases, sorted (the stand-in for GATK's sorted k-best haplotypes).
fn all_haplotypes(g: &SeqGraph) -> Vec<String> {
    fn walk(g: &SeqGraph, v: VertexId, prefix: &mut Vec<u8>, out: &mut Vec<String>, depth: usize) {
        assert!(depth < 1000, "cycle in a DAG-only test");
        let n = prefix.len();
        prefix.extend_from_slice(g.vertex(v).sequence());
        if g.is_sink(v) {
            out.push(String::from_utf8(prefix.clone()).unwrap());
        } else {
            for &e in g.outgoing(v) {
                walk(g, g.edge_target(e), prefix, out, depth + 1);
            }
        }
        prefix.truncate(n);
    }
    let mut out = Vec::new();
    for s in g.sources() {
        walk(g, s, &mut Vec::new(), &mut out, 0);
    }
    out.sort();
    out
}

/// `TestGraph`: a kmer graph of value-equal `MultiDeBruijnVertex`es and `BaseEdge`s.
struct TestGraph {
    g: BaseGraph<MultiDeBruijnVertex, BaseEdge>,
    ids: HashMap<Vec<u8>, VertexId>,
}

impl TestGraph {
    fn new() -> Self {
        TestGraph {
            g: BaseGraph::new(11),
            ids: HashMap::new(),
        }
    }

    fn vertex(&mut self, kmer: &[u8]) -> VertexId {
        if let Some(&v) = self.ids.get(kmer) {
            return v;
        }
        let v = self.g.add_vertex(MultiDeBruijnVertex::new(kmer));
        self.ids.insert(kmer.to_vec(), v);
        v
    }

    /// `addKmersToGraph`.
    fn add_kmers_to_graph(&mut self, kmer1: &[u8], kmer2: &[u8], is_ref: bool, multiplicity: i32) {
        assert_eq!(kmer1.len(), kmer2.len());
        let v1 = self.vertex(kmer1);
        let v2 = self.vertex(kmer2);
        self.g
            .add_or_update_edge(v1, v2, BaseEdge::new(is_ref, multiplicity));
    }
}

// ---------------------------------------------------------------------------------------------
// GraphUtilsUnitTest
// ---------------------------------------------------------------------------------------------

fn rev(s: &str) -> Vec<u8> {
    s.bytes().rev().collect()
}

#[test]
fn graph_utils_comp_prefix_len() {
    assert_eq!(common_maximum_prefix_length(&[b"ABC", b"CDE"]), 0);
    assert_eq!(common_maximum_prefix_length(&[b"ABC", b"ABD"]), 2);
}

#[test]
fn graph_utils_comp_suffix_len() {
    let (a, b, c) = (rev("ABC"), rev("CDE"), rev("ABD"));
    assert_eq!(common_maximum_suffix_length(&[&a, &b], 3), 0);
    assert_eq!(common_maximum_suffix_length(&[&a, &c], 3), 2);
    assert_eq!(common_maximum_suffix_length(&[&a, &c], 1), 1);
}

#[test]
fn graph_utils_kmers() {
    let v1 = SeqVertex::new(&b"fred"[..]);
    let v2 = SeqVertex::new(&b"frodo"[..]);
    let kmers = get_kmers([&v1, &v2]);
    assert_eq!(kmers.len(), 2);
    assert_eq!(kmers[0], b"fred");
    assert_eq!(kmers[1], b"frodo");
    assert_eq!(min_kmer_length(&kmers), 4);
    assert_eq!(min_kmer_length::<&[u8]>(&[]), 0);
}

// ---------------------------------------------------------------------------------------------
// SharedVertexSequenceSplitterUnitTest
// ---------------------------------------------------------------------------------------------

fn prefix_suffix_data() -> Vec<(Vec<&'static str>, usize, usize)> {
    vec![
        (vec!["A", "C"], 0, 0),
        (vec!["C", "C"], 1, 0),
        (vec!["ACT", "AGT"], 1, 1),
        (vec!["ACCT", "AGT"], 1, 1),
        (vec!["ACT", "ACT"], 3, 0),
        (vec!["ACTA", "ACT"], 3, 0),
        (vec!["ACTA", "ACTG"], 3, 0),
        (vec!["ACTA", "ACTGA"], 3, 1),
        (vec!["GCTGA", "ACTGA"], 0, 4),
        (vec!["A", "C", "A"], 0, 0),
        (vec!["A", "A", "A"], 1, 0),
        (vec!["A", "AA", "A"], 1, 0),
        (vec!["A", "ACA", "A"], 1, 0),
        (vec!["ACT", "ACAT", "ACT"], 2, 1),
        (vec!["ACT", "ACAT", "ACGT"], 2, 1),
        (vec!["AAAT", "AAA", "CAAA"], 0, 0),
        (vec!["AACTTT", "AAGTTT", "AAGCTTT"], 2, 3),
        (vec!["AAA", "AAA", "CAAA"], 0, 3),
        (vec!["AAA", "AAA", "AAA"], 3, 0),
        (vec!["AC", "ACA", "AC"], 2, 0),
    ]
}

#[test]
fn splitter_prefix_suffix() {
    for (strings, want_prefix, want_suffix) in prefix_suffix_data() {
        let bytes: Vec<&[u8]> = strings.iter().map(|s| s.as_bytes()).collect();
        let min = strings.iter().map(|s| s.len()).min().unwrap();
        let p = common_maximum_prefix_length(&bytes);
        assert_eq!(p, want_prefix, "prefix {strings:?}");
        assert_eq!(
            common_maximum_suffix_length(&bytes, min - p),
            want_suffix,
            "suffix {strings:?}"
        );
    }
}

#[test]
fn splitter_prefix_suffix_vertices() {
    for (strings, want_prefix, want_suffix) in prefix_suffix_data() {
        let vs: Vec<SeqVertex> = strings
            .iter()
            .map(|s| SeqVertex::new(s.as_bytes()))
            .collect();
        let s0 = strings[0];
        let expected_prefix = &s0[..want_prefix];
        let expected_suffix = &s0[s0.len() - want_suffix..];
        let (prefix, suffix) = common_prefix_and_suffix_of_vertices(vs.iter());
        assert_eq!(prefix.sequence_string(), expected_prefix, "{strings:?}");
        assert_eq!(suffix.sequence_string(), expected_suffix, "{strings:?}");
        assert_eq!(prefix.is_empty(), expected_prefix.is_empty());
        assert_eq!(suffix.is_empty(), expected_suffix.is_empty());
    }
}

#[test]
fn splitter_split() {
    for (strings, want_prefix, want_suffix) in prefix_suffix_data() {
        let mut graph = SeqGraph::new(11);
        let v: Vec<VertexId> = strings.iter().map(|s| sv(&mut graph, s)).collect();
        let s0 = strings[0];
        let mut splitter = SharedVertexSequenceSplitter::new(&graph, v);
        splitter.split(&graph);
        assert_eq!(splitter.prefix_v().sequence_string(), &s0[..want_prefix]);
        assert_eq!(
            splitter.suffix_v().sequence_string(),
            &s0[s0.len() - want_suffix..]
        );
        let sg = splitter.split_graph().unwrap();
        let (p, s) = (splitter.split_prefix(), splitter.split_suffix());
        assert!(sg.out_degree(p) <= strings.len());
        assert_eq!(sg.in_degree(p), 0);
        assert!(sg.in_degree(s) <= strings.len());
        assert_eq!(sg.out_degree(s), 0);
        for &mid in splitter.new_middles() {
            assert!(sg.get_edge(p, mid).is_some());
            assert!(sg.get_edge(mid, s).is_some());
        }
    }
}

#[test]
fn splitter_complete_cycle() {
    let sets: Vec<Vec<&str>> = vec![
        vec!["A", "A"],
        vec!["A", "C"],
        vec!["A", "AC"],
        vec!["A", "CA"],
        vec!["A", "ACA"],
        vec!["AC", "ACA"],
        vec!["AT", "ACA"],
        vec!["ATA", "ACA"],
        vec!["ATAA", "ACA"],
        vec!["ATAACA", "ACA"],
        vec!["CCCAAA", "AAA"],
        vec!["CCCAAAAAA", "AAA"],
        vec!["CCCAAAAAA", "CCCAAA"],
        vec!["A", "A", "A"],
        vec!["A", "A", "C"],
        vec!["A", "C", "C"],
        vec!["AC", "C", "C"],
        vec!["CA", "C", "C"],
        vec!["AGA", "AGA", "AGA"],
        vec!["AGA", "AGA", "ACA"],
        vec!["AGA", "AGA", "AGAC"],
        vec!["AGA", "AGA", "AGACCC"],
        vec!["TAGA", "TAGA", "AAGA"],
        vec!["TAGA", "TAGA", "AGA"],
    ];
    for has_top in [true, false] {
        for has_bot in [true, false] {
            if !has_top && !has_bot {
                continue;
            }
            for strings in &sets {
                let mut graph = SeqGraph::new(11);
                let mut weight = 1;
                let v: Vec<VertexId> = strings.iter().map(|s| sv(&mut graph, s)).collect();
                let first = v[0];
                let top = has_top.then(|| sv(&mut graph, "AAAAAAAA"));
                if let Some(top) = top {
                    for &vi in &v {
                        graph.add_edge(top, vi, BaseEdge::new(vi == first, weight));
                        weight += 1;
                    }
                }
                let bot = has_bot.then(|| sv(&mut graph, "GGGGGGGG"));
                if let Some(bot) = bot {
                    for &vi in &v {
                        graph.add_edge(vi, bot, BaseEdge::new(vi == first, weight));
                        weight += 1;
                    }
                }
                let mut original = all_haplotypes(&graph);
                let mut splitter = SharedVertexSequenceSplitter::new(&graph, v);
                splitter.split(&graph);
                splitter.update_graph(&mut graph, top, bot);
                let mut split = all_haplotypes(&graph);
                for p in &split {
                    assert!(original.contains(p), "{strings:?} {has_top} {has_bot}");
                }
                original.dedup();
                split.dedup();
                assert_eq!(split, original, "{strings:?} {has_top} {has_bot}");
            }
        }
    }
}

#[test]
fn splitter_meets_min_sequence() {
    let data: Vec<(Vec<&str>, usize, bool, bool)> = vec![
        (vec!["AC", "AC"], 0, true, true),
        (vec!["AC", "AC"], 1, true, false),
        (vec!["AC", "AC"], 2, true, false),
        (vec!["AC", "AC"], 3, false, false),
        (vec!["A", "AC"], 1, true, false),
        (vec!["A", "AC"], 2, false, false),
        (vec!["AT", "AC"], 1, true, false),
        (vec!["AAT", "AAC"], 1, true, false),
        (vec!["AAT", "AAC"], 2, true, false),
        (vec!["AAT", "AAC"], 3, false, false),
        (vec!["AATCCC", "AACCCC"], 1, true, true),
        (vec!["AATCCC", "AACCCC"], 2, true, true),
        (vec!["AATCCC", "AACCCC"], 3, false, true),
        (vec!["AATCCC", "AACCCC"], 4, false, false),
    ];
    for (mids, min, prefix_meets, suffix_meets) in data {
        let mut graph = SeqGraph::new(11);
        let v: Vec<VertexId> = mids.iter().map(|s| sv(&mut graph, s)).collect();
        let top = sv(&mut graph, "AAAAAAAA");
        let bot = sv(&mut graph, "GGGGGGGG");
        for &vi in &v {
            graph.add_edges(&[top, vi]);
            graph.add_edges(&[vi, bot]);
        }
        let splitter = SharedVertexSequenceSplitter::new(&graph, v);
        assert_eq!(
            splitter.meets_min_mergable_sequence_for_prefix(min),
            prefix_meets
        );
        assert_eq!(
            splitter.meets_min_mergable_sequence_for_suffix(min),
            suffix_meets
        );
        assert_eq!(
            splitter.meets_min_mergable_sequence_for_either_prefix_or_suffix(min),
            prefix_meets || suffix_meets
        );
    }
}

// ---------------------------------------------------------------------------------------------
// CommonSuffixMergerUnitTest / CommonSuffixSplitterUnitTest
// ---------------------------------------------------------------------------------------------

struct SplitMergeData {
    graph: SeqGraph,
    v: VertexId,
    common_suffix: &'static str,
}

fn split_merge_data() -> Vec<SplitMergeData> {
    let bases = ["A", "C", "G", "T"];
    let mut tests = Vec::new();
    for common_suffix in ["", "A", "AT"] {
        for n_bots in [0usize, 1, 2] {
            for n_mids in [1usize, 2, 3] {
                for n_tops in 0..n_mids {
                    for n_top_connections in 1..=n_mids {
                        let mut multi = 1;
                        let mut graph = SeqGraph::new(11);
                        let v = sv(&mut graph, "GGGG");
                        let mut mids = Vec::new();
                        for (i, base) in bases.iter().enumerate().take(n_mids) {
                            let mid = sv(&mut graph, &format!("{base}{common_suffix}"));
                            graph.add_edge(mid, v, BaseEdge::new(i == 0, multi));
                            multi += 1;
                            mids.push(mid);
                        }
                        // GATK makes one top per mid but only adds them (all) to the graph
                        let tops: Vec<VertexId> =
                            (0..n_mids).map(|i| sv(&mut graph, bases[i])).collect();
                        let _ = n_tops; // GATK's nTops only multiplies the cases
                        for &t in &tops {
                            for (i, &mid) in mids.iter().enumerate().take(n_top_connections) {
                                graph.add_edge(t, mid, BaseEdge::new(i == 0, multi));
                                multi += 1;
                            }
                        }
                        for (i, base) in bases.iter().enumerate().take(n_bots) {
                            let bot = sv(&mut graph, base);
                            graph.add_edge(v, bot, BaseEdge::new(i == 0, multi));
                            multi += 1;
                        }
                        tests.push(SplitMergeData {
                            graph,
                            v,
                            common_suffix,
                        });
                    }
                }
            }
        }
    }
    tests
}

#[test]
fn common_suffix_merger_merging() {
    for mut data in split_merge_data() {
        let original = data.graph.clone();
        SharedSequenceMerger::merge(&mut data.graph, data.v).unwrap();
        assert_eq!(all_haplotypes(&data.graph), all_haplotypes(&original));
    }
}

#[test]
fn common_suffix_merger_doesnt_merge_source_nodes() {
    let mut g = SeqGraph::new(11);
    let top = sv(&mut g, "T");
    let v1 = sv(&mut g, "A");
    let v2 = sv(&mut g, "A");
    let v3 = sv(&mut g, "A");
    let b = sv(&mut g, "C");
    g.add_edges(&[top, v1, b]);
    g.add_edges(&[v2, b]);
    g.add_edges(&[top, v3, b]);
    assert!(!SharedSequenceMerger::merge(&mut g, b).unwrap());
}

#[test]
fn common_suffix_splitter_split() {
    for mut data in split_merge_data() {
        let expected_merge = !data.common_suffix.is_empty() && data.graph.in_degree(data.v) > 1;
        let original = data.graph.clone();
        let succeed = CommonSuffixSplitter::split(&mut data.graph, data.v);
        assert_eq!(succeed, expected_merge);
        if succeed {
            let first = data.graph.incoming_vertices_of(data.v)[0];
            assert_eq!(seq(&data.graph, first), data.common_suffix);
        }
        assert_eq!(all_haplotypes(&data.graph), all_haplotypes(&original));
    }
}

#[test]
fn common_suffix_splitter_prev_have_multiple_edges() {
    let mut g = SeqGraph::new(11);
    let v1 = sv(&mut g, "A");
    let v2 = sv(&mut g, "A");
    let v3 = sv(&mut g, "A");
    let v4 = sv(&mut g, "A");
    g.add_edges(&[v1, v3]);
    assert!(!CommonSuffixSplitter::split(&mut g, v3));
    g.add_edges(&[v2, v3]);
    g.add_edges(&[v2, v4]);
    assert!(!CommonSuffixSplitter::split(&mut g, v3));
}

#[test]
fn common_suffix_splitter_no_cycles() {
    let mut g = SeqGraph::new(11);
    let v1 = sv(&mut g, "A");
    let v2 = sv(&mut g, "AC");
    let v3 = sv(&mut g, "TC");
    let v4 = sv(&mut g, "G");
    g.add_edges(&[v1, v3, v4]);
    g.add_edges(&[v1, v2, v4]);
    assert!(CommonSuffixSplitter::split(&mut g.clone(), v4));
    g.add_edges(&[v4, v4]);
    assert!(!CommonSuffixSplitter::split(&mut g, v4));
}

#[test]
fn common_suffix_splitter_complex_cycle() {
    let mut g = SeqGraph::new(11);
    let r1 = sv(&mut g, "ACTG");
    let r2 = sv(&mut g, "ATGC");
    let cat1 = sv(&mut g, "CAT");
    let cat2 = sv(&mut g, "CAT");
    let c1 = sv(&mut g, "C");
    let c2 = sv(&mut g, "C");
    g.add_edges(&[r1, cat1, c1, cat2, c1]);
    g.add_edges(&[r2, c2, cat2]);
    assert!(!CommonSuffixSplitter::split(&mut g.clone(), cat2));
}

#[test]
fn common_suffix_splitter_infinite_cycle_failure() {
    let mut original = SeqGraph::new(11);
    let v1 = sv(&mut original, "GC");
    let v2 = sv(&mut original, "X");
    let v3 = sv(&mut original, "N");
    let v4 = sv(&mut original, "C");
    original.add_edge(v1, v2, BaseEdge::new(false, 12));
    original.add_edge(v2, v3, BaseEdge::new(false, 23));
    original.add_edge(v3, v4, BaseEdge::new(false, 34));
    original.add_edge(v4, v2, BaseEdge::new(false, 42));
    let mut graph = original.clone();
    assert!(CommonSuffixSplitter::split(&mut graph, v2));
    for v in graph.vertices() {
        assert!(!CommonSuffixSplitter::split(&mut graph.clone(), v));
    }
}

// ---------------------------------------------------------------------------------------------
// SharedSequenceMergerUnitTest (GATK only checks it runs; the result here is GATK's, from jshell)
// ---------------------------------------------------------------------------------------------

#[test]
fn shared_sequence_merger_merge_complex() {
    let mut g = SeqGraph::new(11);
    let v1 = sv(&mut g, "TOP");
    let v2 = sv(&mut g, "T");
    let v3 = sv(&mut g, "T");
    let v4 = sv(&mut g, "C");
    let v5 = sv(&mut g, "BOTTOM");
    g.add_edges(&[v1, v2, v5]);
    g.add_edges(&[v1, v3, v5]);
    g.add_edges(&[v1, v4, v3]);
    let e = g.get_edge(v1, v3).unwrap();
    g.edge_mut(e).set_is_ref(true);
    let e = g.get_edge(v3, v5).unwrap();
    g.edge_mut(e).set_is_ref(true);
    let mut merged = g.clone();
    assert!(MergeCommonSuffices::new()
        .transform_until_complete(&mut merged)
        .unwrap());
    assert_eq!(state(&merged), MERGE_COMPLEX_GATK);
}

/// GATK 4.6.2.0's graph after `testMergeComplex` (jshell on the oracle jar).
const MERGE_COMPLEX_GATK: &str = "V:TOP,C,TBOTTOM E:0>1x1,0>2x1,1>2x1 O:0,1;2; I:;0;1,2";

// ---------------------------------------------------------------------------------------------
// SeqGraphUnitTest
// ---------------------------------------------------------------------------------------------

#[test]
fn seq_graph_merge_nodes_with_no_variation() {
    let long = "AATACCATTGGAGTTTTTTTCCAGGTTAAGATGGTGCATTGAATCCACCCATCTACTTTTGCTCCTCCCAAAACTCACTAAAACTATTATAAAGGGATTTTGTTTAAAGACACAAACTCATGAGGACAGAGAGAACAGAGTAGACAATAGTGGGGGAAAAATAAGTTGGAAGATAGAAAACAGATGGGTGAGTGGTAATCGACTCAGCAGCCCCAAGAAAGCTGAAACCCAGGGAAAGTTAAGAGTAGCCCTATTTTCATGGCAAAATCCAAGGGGGGGTGGGGAAAGAAAGAAAAACAGAAAAAAAAATGGGAATTGGCAGTCCTAGATATCTCTGGTACTGGGCAAGCCAAAGAATCAGGATAACTGGGTGAAAGGTGATTGGGAAGCAGTTAAAATCTTAGTTCCCCTCTTCCACTCTCCGAGCAGCAGGTTTCTCTCTCTCATCAGGCAGAGGGCTGGAGAT";
    let cases = [
        ("GGTTAACC", 3),
        ("GGTTAACC", 4),
        ("GGTTAACC", 5),
        ("GGTTAACC", 6),
        ("GGTTAACC", 7),
        ("GGTTAACCATGCAGACGGGAGGCTGAGCGAGAGTTTT", 6),
        (long, 66),
        (long, 76),
    ];
    for (s, k) in cases {
        let sequence = s.as_bytes();
        let mut tg = TestGraph::new();
        let kmers_in_sequence = sequence.len() - k + 1;
        for i in 0..kmers_in_sequence - 1 {
            tg.add_kmers_to_graph(&sequence[i..i + k], &sequence[i + 1..i + 1 + k], false, 1);
        }
        let mut actual = tg.g.to_sequence_graph();
        actual.simplify_graph().unwrap();
        assert_eq!(actual.vertex_count(), 1, "{s} {k}");
        let v = actual.vertices().next().unwrap();
        assert_eq!(actual.vertex(v).sequence(), sequence);
    }
}

#[test]
fn seq_graph_is_diamond() {
    let mut graph = SeqGraph::new(11);
    let pre1 = sv(&mut graph, "ACT");
    let pre2 = sv(&mut graph, "AGT");
    let top = sv(&mut graph, "A");
    let middle1 = sv(&mut graph, "CT");
    let middle2 = sv(&mut graph, "CG");
    let middle3 = sv(&mut graph, "CA");
    let bottom = sv(&mut graph, "AA");
    let tail1 = sv(&mut graph, "GC");
    let tail2 = sv(&mut graph, "GC");
    graph.add_edges(&[pre1, top, middle1, bottom, tail1]);
    graph.add_edges(&[pre2, top, middle2, bottom, tail1]);
    graph.add_edges(&[top, middle3, bottom]);
    graph.add_edges(&[bottom, tail2]);

    let mut tests: Vec<(SeqGraph, VertexId, bool)> = Vec::new();
    for no in [pre1, pre2, middle1, middle2, middle3, bottom, tail1, tail2] {
        tests.push((graph.clone(), no, false));
    }
    tests.push((graph.clone(), top, true));

    let mut dangling_middle = graph.clone();
    let d = sv(&mut dangling_middle, "A");
    dangling_middle.add_edges(&[top, d]);
    tests.push((dangling_middle, top, false));

    let mut stranger_to_bottom = graph.clone();
    let x = sv(&mut stranger_to_bottom, "A");
    stranger_to_bottom.add_edges(&[x, bottom]);
    tests.push((stranger_to_bottom, top, false));

    let mut stranger_to_middle = graph.clone();
    let x = sv(&mut stranger_to_middle, "A");
    stranger_to_middle.add_edges(&[x, middle1]);
    tests.push((stranger_to_middle, top, false));

    let mut middle_extra_out = graph.clone();
    let x = sv(&mut middle_extra_out, "A");
    middle_extra_out.add_edges(&[middle1, x]);
    tests.push((middle_extra_out, top, false));

    let mut top_connects_to_bottom_too = SeqGraph::new(11);
    let top2 = sv(&mut top_connects_to_bottom_too, "A");
    let middle4 = sv(&mut top_connects_to_bottom_too, "C");
    let bottom2 = sv(&mut top_connects_to_bottom_too, "G");
    top_connects_to_bottom_too.add_edges(&[top2, middle4, bottom2]);
    top_connects_to_bottom_too.add_edges(&[top2, bottom2]);
    tests.push((top_connects_to_bottom_too, top2, false));

    for (i, (mut g, v, want)) in tests.into_iter().enumerate() {
        let before = state(&g);
        let mut merger = MergeDiamonds::new();
        merger.set_dont_modify_graph_even_if_possible();
        assert_eq!(
            merger.try_to_transform(&mut g, v).unwrap(),
            want,
            "case {i}"
        );
        assert_eq!(state(&g), before);
    }
}

/// Builds a graph from `(sequence)` vertices and index paths of default edges.
fn build(vs: &[&str], paths: &[&[usize]]) -> SeqGraph {
    let mut g = SeqGraph::new(11);
    let ids: Vec<VertexId> = vs.iter().map(|s| sv(&mut g, s)).collect();
    for p in paths {
        let path: Vec<VertexId> = p.iter().map(|&i| ids[i]).collect();
        g.add_edges(&path);
    }
    g
}

#[test]
fn seq_graph_merging() {
    let a10 = "A".repeat(MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES);
    let pre1 = format!("{a10}CT");
    let pre2 = format!("{a10}GT");
    let pre1_top = format!("{pre1}A");
    let mut tests: Vec<(SeqGraph, SeqGraph)> = Vec::new();

    // vertices: pre1 0, top 1, middle1 GC 2, middle2 TC 3, bottom AA 4, middle3 AC 5, middle4 GCAC 6
    let names = [pre1.as_str(), "A", "GC", "TC", "AA", "AC", "GCAC"];
    tests.push((build(&names[..1], &[]), build(&names[..1], &[])));
    tests.push((build(&names[..2], &[&[0, 1]]), build(&[&pre1_top], &[])));
    tests.push((
        build(&names[..3], &[&[0, 1], &[1, 2]]),
        build(&[&format!("{pre1_top}GC")], &[]),
    ));
    tests.push((
        build(&names[..4], &[&[0, 1], &[1, 2], &[1, 3]]),
        build(&[&pre1_top, "GC", "TC"], &[&[0, 1], &[0, 2]]),
    ));
    let diamond: &[&[usize]] = &[&[0, 1], &[1, 2], &[1, 3], &[2, 4], &[3, 4]];
    tests.push((
        build(&names[..5], diamond),
        build(&[&pre1_top, "G", "T", "CAA"], &[&[0, 1, 3], &[0, 2, 3]]),
    ));
    let mut p6 = diamond.to_vec();
    p6.push(&[1, 5, 4]);
    tests.push((
        build(&names[..6], &p6),
        build(
            &[&pre1_top, "G", "T", "CAA", "A"],
            &[&[0, 1, 3], &[0, 2, 3], &[0, 4, 3]],
        ),
    ));
    let mut p7 = p6.clone();
    p7.push(&[1, 6, 4]);
    tests.push((
        build(&names[..7], &p7),
        build(
            &[&pre1_top, "G", "T", "CAA", "A", "GCA"],
            &[&[0, 1, 3], &[0, 2, 3], &[0, 4, 3], &[0, 5, 3]],
        ),
    ));
    // all the nodes: pre1 pre2 top middle1 middle2 bottom tail1 tail2
    tests.push((
        build(
            &[&pre1, &pre2, "A", "GC", "TC", "AA", "GC", "GC"],
            &[&[0, 2, 3, 5, 6], &[1, 2, 4, 5, 7]],
        ),
        build(
            &[
                &format!("{a10}C"),
                &format!("{a10}G"),
                "TA",
                "G",
                "T",
                "CAA",
                "GC",
                "GC",
            ],
            &[&[0, 2, 3, 5, 6], &[1, 2, 4, 5, 7]],
        ),
    ));
    // a middle node deleted because the common sequence is all of it
    tests.push((
        build(&["A", "AC", "C", "G"], &[&[0, 1, 3], &[0, 2, 3]]),
        build(&["A", "A", "CG"], &[&[0, 1, 2], &[0, 2]]),
    ));

    for (i, (graph, expected)) in tests.into_iter().enumerate() {
        let mut merged = graph.clone();
        merged.simplify_graph_cycles(1).unwrap();
        assert!(
            SeqGraph::graph_equals(&merged, &expected),
            "case {i}: {}",
            state(&merged)
        );
    }
}

#[test]
fn seq_graph_bubble_same_bases_with_ref() {
    let mut graph = SeqGraph::new(11);
    let top = sv(&mut graph, "A");
    let mid1 = sv(&mut graph, "ACT");
    let mid2 = sv(&mut graph, "ACT");
    let bot = sv(&mut graph, "C");
    graph.add_edges(&[top, mid2, bot]);
    graph.add_edge(top, mid1, BaseEdge::new(true, 1));
    graph.add_edge(mid1, bot, BaseEdge::new(true, 1));
    let expected = build(&["AACTC"], &[]);
    let mut actual = graph.clone();
    actual.simplify_graph().unwrap();
    assert!(SeqGraph::graph_equals(&actual, &expected));
}

fn make_vertices(g: &mut SeqGraph, n: usize) -> Vec<VertexId> {
    let bases = ["A", "C", "G", "T", "TT", "GG", "CC", "AA"];
    (0..n).map(|i| sv(g, bases[i % bases.len()])).collect()
}

#[test]
fn seq_graph_linear_zip() {
    let mut tests: Vec<(SeqGraph, SeqGraph)> = vec![
        (SeqGraph::new(11), SeqGraph::new(11)),
        (build(&["A", "C"], &[]), build(&["A", "C"], &[])),
        (build(&["A", "C"], &[&[0, 1]]), build(&["AC"], &[])),
        (build(&["A", "C", "G"], &[&[0, 1, 2]]), build(&["ACG"], &[])),
        (
            build(&["A", "C", "G", "T"], &[&[0, 1, 2]]),
            build(&["ACG", "T"], &[]),
        ),
        (
            build(
                &["A", "C", "G", "T", "A", "C"],
                &[&[0, 1, 2, 3, 4], &[2, 5]],
            ),
            build(&["ACG", "TA", "C"], &[&[0, 1], &[0, 2]]),
        ),
        // chains with loops
        (
            build(&["A", "C", "G"], &[&[0, 1, 2], &[0, 0]]),
            build(&["A", "CG"], &[&[0, 1], &[0, 0]]),
        ),
    ];
    let c_loop = build(&["A", "C", "G"], &[&[0, 1, 2], &[1, 1]]);
    tests.push((c_loop.clone(), c_loop));
    tests.push((
        build(&["A", "C", "G"], &[&[0, 1, 2], &[2, 2]]),
        build(&["AC", "G"], &[&[0, 1, 1]]),
    ));
    // n element long chains
    let bases = ["A", "C", "G", "T", "TT", "GG", "CC", "AA"];
    for len in [1usize, 2, 10, 100, 1000] {
        let mut graph = SeqGraph::new(11);
        let mut last: Option<VertexId> = None;
        let mut expected_bases = String::new();
        for i in 0..len {
            let s = bases[i % bases.len()];
            expected_bases += s;
            let a = sv(&mut graph, s);
            if let Some(l) = last {
                graph.add_edges(&[l, a]);
            }
            last = Some(a);
        }
        tests.push((graph, build(&[&expected_bases], &[])));
    }
    // edge connections are maintained
    let mut weight = 1;
    for n_incoming in [0usize, 2, 5, 10] {
        for n_outgoing in [0usize, 2, 5, 10] {
            let mut graph = build(&["A", "C", "G"], &[&[0, 1, 2]]);
            let ids: Vec<VertexId> = graph.vertices().collect();
            let mut expected = build(&["ACG"], &[]);
            let acg = expected.vertices().next().unwrap();
            let gv = make_vertices(&mut graph, n_incoming);
            let ev = make_vertices(&mut expected, n_incoming);
            for (&v, &x) in gv.iter().zip(&ev) {
                graph.add_edge(v, ids[0], BaseEdge::new(false, weight));
                expected.add_edge(x, acg, BaseEdge::new(false, weight));
                weight += 1;
            }
            let gv = make_vertices(&mut graph, n_outgoing);
            let ev = make_vertices(&mut expected, n_outgoing);
            for (&v, &x) in gv.iter().zip(&ev) {
                graph.add_edge(ids[2], v, BaseEdge::new(false, weight));
                expected.add_edge(acg, x, BaseEdge::new(false, weight));
                weight += 1;
            }
            tests.push((graph, expected));
        }
    }
    for (i, (graph, expected)) in tests.into_iter().enumerate() {
        let mut merged = graph.clone();
        merged.zip_linear_chains();
        assert!(
            SeqGraph::graph_equals(&merged, &expected),
            "case {i}: {}",
            state(&merged)
        );
    }
}

#[test]
fn seq_graph_linear_zip_keeps_multiplicities() {
    // the copies of the outer edges keep their multiplicities, in GATK's order
    let mut g = build(&["T", "CC", "A", "C", "G", "TT", "GG"], &[&[2, 3, 4]]);
    let ids: Vec<VertexId> = g.vertices().collect();
    g.add_edge(ids[0], ids[2], BaseEdge::new(false, 7));
    g.add_edge(ids[1], ids[2], BaseEdge::new(false, 8));
    g.add_edge(ids[4], ids[5], BaseEdge::new(false, 9));
    g.add_edge(ids[4], ids[6], BaseEdge::new(false, 10));
    assert!(g.zip_linear_chains());
    assert_eq!(
        state(&g),
        "V:T,CC,TT,GG,ACG E:4>2x9,4>3x10,0>4x7,1>4x8 O:2;3;;;0,1 I:;;0;1;2,3"
    );
}

#[test]
fn seq_graph_infinite_cycle_from_empirical_runs() {
    let mut graph = build(
        &[
            "CCCT",
            "CATCCTCCCTTCTAGACTTCTCCTCCTCCTCCACCATCCTCCCCTCTAGACTTCTCCTCCTCCTCCACCATCCTCCCCTCTAGACTTCTCCTCCTCCTCC",
            "CTAGACTTCTCCTCCTCCTCC",
            "ACCATC",
            "CCTCCACCATCCTCCCCTCTAGGCTTCTCCTCCTCCTCCACCATCCTCCCCTCTAGACTTCTCCTCCTCCTCCACCATCCTCCCCTCTAGACTTCTCCTCCTCCTCCACCATC",
            "CTCCCCT",
        ],
        &[&[0, 2, 3, 5, 2], &[1, 3], &[4, 5]],
    );
    graph.simplify_graph().unwrap();
}

#[test]
fn split_common_suffices_tries_each_bottom_once() {
    // A-C -> G and T-C -> G split once; a second pass on the same transformer is a no-op
    let mut g = build(&["AC", "TC", "G"], &[&[0, 2], &[1, 2]]);
    let mut t = SplitCommonSuffices::new();
    assert!(t.transform_until_complete(&mut g).unwrap());
    assert!(!t.transform_until_complete(&mut g).unwrap());
    let mut tails = MergeTails::new();
    assert!(!tails.transform_until_complete(&mut g).unwrap());
}

// ---------------------------------------------------------------------------------------------
// The jshell fixture twins
// ---------------------------------------------------------------------------------------------

fn rnd(g: &mut XorShift64, n: usize) -> usize {
    ((g.next_u64() >> 1) % n as u64) as usize
}

fn rand_bases(r: &mut XorShift64, n: usize) -> String {
    (0..n).map(|_| b"ACGT"[rnd(r, 4)] as char).collect()
}

fn shuffled(r: &mut XorShift64, n: usize) -> Vec<usize> {
    let mut out = Vec::new();
    for i in 0..n {
        out.insert(rnd(r, i + 1), i);
    }
    out
}

fn state(g: &SeqGraph) -> String {
    let vs: Vec<VertexId> = g.vertices().collect();
    let es: Vec<EdgeId> = g.edges().collect();
    let vi: HashMap<VertexId, usize> = vs.iter().enumerate().map(|(i, &v)| (v, i)).collect();
    let ei: HashMap<EdgeId, usize> = es.iter().enumerate().map(|(i, &e)| (e, i)).collect();
    let join = |xs: &[EdgeId]| {
        xs.iter()
            .map(|e| ei[e].to_string())
            .collect::<Vec<_>>()
            .join(",")
    };
    let seqs = vs.iter().map(|&v| seq(g, v)).collect::<Vec<_>>().join(",");
    let edges = es
        .iter()
        .map(|&e| {
            let x = g.edge(e);
            format!(
                "{}>{}x{}{}",
                vi[&g.edge_source(e)],
                vi[&g.edge_target(e)],
                x.multiplicity(),
                if x.is_ref() { "r" } else { "" }
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    let outs = vs
        .iter()
        .map(|&v| join(g.outgoing(v)))
        .collect::<Vec<_>>()
        .join(";");
    let ins = vs
        .iter()
        .map(|&v| join(g.incoming(v)))
        .collect::<Vec<_>>()
        .join(";");
    format!("V:{seqs} E:{edges} O:{outs} I:{ins}")
}

/// `addExit`: a fresh sink with an edge from every vertex that cannot reach a sink (GATK's
/// SharedSequenceMerger never terminates on a vertex whose only outgoing edge is a self-loop).
fn add_exit(r: &mut XorShift64, g: &mut SeqGraph, vs: &[VertexId]) {
    let mut reach: HashSet<VertexId> = HashSet::new();
    let mut todo: VecDeque<VertexId> = VecDeque::new();
    for &v in vs {
        if g.out_degree(v) == 0 {
            reach.insert(v);
            todo.push_back(v);
        }
    }
    while let Some(v) = todo.pop_front() {
        for u in g.incoming_vertices_of(v) {
            if reach.insert(u) {
                todo.push_back(u);
            }
        }
    }
    if reach.len() < vs.len() {
        let l = 1 + rnd(r, 3);
        let exit = sv(g, &rand_bases(r, l));
        for &v in vs {
            if !reach.contains(&v) {
                g.add_edge(v, exit, BaseEdge::new(false, 1));
            }
        }
    }
}

fn random_graph(r: &mut XorShift64) -> SeqGraph {
    let mut g = SeqGraph::new(1 + rnd(r, 30));
    let n = 1 + rnd(r, 12);
    let len = 10 + rnd(r, 3);
    let common = rand_bases(r, len);
    let mut seqs: Vec<String> = Vec::new();
    for i in 0..n {
        let t = rnd(r, 6);
        let s = if i == 0 || t == 0 {
            let l = 1 + rnd(r, 4);
            rand_bases(r, l)
        } else if t == 5 {
            let l = rnd(r, 3);
            rand_bases(r, l) + &common
        } else {
            let base = seqs[rnd(r, i)].clone();
            match t {
                1 => {
                    let l = rnd(r, 3);
                    rand_bases(r, l) + &base
                }
                2 => {
                    let l = rnd(r, 3);
                    base + &rand_bases(r, l)
                }
                3 => {
                    let l = rnd(r, 2);
                    let a = rand_bases(r, l);
                    let l = rnd(r, 2);
                    a + &base + &rand_bases(r, l)
                }
                _ => base,
            }
        };
        seqs.push(s);
    }
    let vs: Vec<VertexId> = seqs.iter().map(|s| sv(&mut g, s)).collect();
    let perm = shuffled(r, n);
    let mut pos = vec![0; n];
    for (i, &p) in perm.iter().enumerate() {
        pos[p] = i;
    }
    let ref_len = rnd(r, n + 1);
    for i in 0..ref_len.saturating_sub(1) {
        let m = 1 + rnd(r, 10) as i32;
        g.add_edge(vs[perm[i]], vs[perm[i + 1]], BaseEdge::new(true, m));
    }
    let n_e = rnd(r, 2 * n + 1);
    for _ in 0..n_e {
        let (mut s, mut t) = (rnd(r, n), rnd(r, n));
        let c = rnd(r, 10);
        if c < 8 && pos[s] > pos[t] {
            std::mem::swap(&mut s, &mut t);
        }
        let is_ref = rnd(r, 10) == 0;
        let mult = rnd(r, 12) as i32;
        if s == t && c != 0 {
            continue;
        }
        g.add_edge(vs[s], vs[t], BaseEdge::new(is_ref, mult));
    }
    add_exit(r, &mut g, &vs);
    g
}

fn exc(e: HcError) -> String {
    match e {
        HcError::Graph(msg) if msg.starts_with("Infinite loop detected") => {
            "EXC:IllegalStateException".to_string()
        }
        e => panic!("unexpected error {e}"),
    }
}

fn simplify_case(mut g: SeqGraph) -> String {
    match g.simplify_graph() {
        Ok(()) => state(&g),
        Err(e) => exc(e),
    }
}

fn mutate(r: &mut XorShift64, reference: &str) -> String {
    let mut h: Vec<u8> = reference.as_bytes().to_vec();
    let n_mut = 1 + rnd(r, 3);
    for _ in 0..n_mut {
        let typ = rnd(r, 3);
        let p = rnd(r, h.len());
        if typ == 0 {
            h[p] = b"ACGT"[rnd(r, 4)];
        } else if typ == 1 {
            let l = 1 + rnd(r, 4);
            let ins = rand_bases(r, l);
            h.splice(p..p, ins.bytes());
        } else {
            let len = 1 + rnd(r, 4);
            let end = h.len().min(p + len);
            h.drain(p..end);
        }
    }
    String::from_utf8(h).unwrap()
}

fn kmer_graph(r: &mut XorShift64) -> SeqGraph {
    let k = 3 + rnd(r, 6);
    let len = k + 10 + rnd(r, 40);
    let reference = rand_bases(r, len);
    let mut haps = vec![reference.clone()];
    let mut mults = vec![1i32];
    let n_alt = rnd(r, 4);
    for _ in 0..n_alt {
        let mut h = mutate(r, &reference);
        if rnd(r, 4) == 0 && h.len() > k + 2 {
            let len = k + 1 + rnd(r, h.len() - k - 1);
            let start = rnd(r, h.len() - len + 1);
            h = h[start..start + len].to_string();
        }
        haps.push(h);
        mults.push(1 + rnd(r, 5) as i32);
    }
    let mut id: HashMap<&str, usize> = HashMap::new();
    let mut kmers: Vec<&str> = Vec::new();
    let mut edge_index: HashMap<(usize, usize), usize> = HashMap::new();
    let mut edges: Vec<((usize, usize), i32, bool)> = Vec::new();
    for (hi, h) in haps.iter().enumerate() {
        let mut prev: Option<usize> = None;
        let mut i = 0;
        while i + k <= h.len() {
            let km = &h[i..i + k];
            let v = *id.entry(km).or_insert_with(|| {
                kmers.push(km);
                kmers.len() - 1
            });
            if let Some(p) = prev {
                let ix = *edge_index.entry((p, v)).or_insert_with(|| {
                    edges.push(((p, v), 0, false));
                    edges.len() - 1
                });
                edges[ix].1 += mults[hi];
                if hi == 0 {
                    edges[ix].2 = true;
                }
            }
            prev = Some(v);
            i += 1;
        }
    }
    let mut indeg = vec![0; kmers.len()];
    for &((_, t), _, _) in &edges {
        indeg[t] += 1;
    }
    let mut g = SeqGraph::new(k);
    let vs: Vec<VertexId> = kmers
        .iter()
        .enumerate()
        .map(|(i, km)| sv(&mut g, if indeg[i] == 0 { km } else { &km[k - 1..] }))
        .collect();
    for &((s, t), m, is_ref) in &edges {
        g.add_edge(vs[s], vs[t], BaseEdge::new(is_ref, m));
    }
    add_exit(r, &mut g, &vs);
    g
}

fn bubble_graph(r: &mut XorShift64) -> SeqGraph {
    let mut g = SeqGraph::new(1 + rnd(r, 30));
    let mut vs: Vec<VertexId> = Vec::new();
    let l = 1 + rnd(r, 5);
    let mut top = sv(&mut g, &rand_bases(r, l));
    vs.push(top);
    let n_seg = 1 + rnd(r, 4);
    for s in 0..n_seg {
        let mut kind = rnd(r, 4); // 0, 1 diamond; 2 shared-sequence merge; 3 tails (last only)
        if kind == 3 && s != n_seg - 1 {
            kind = 0;
        }
        let l = rnd(r, 3);
        let pre = rand_bases(r, l);
        let l = if kind == 3 { 9 + rnd(r, 3) } else { rnd(r, 3) };
        let suf = rand_bases(r, l);
        let m = 2 + rnd(r, 3);
        let mut mids: Vec<VertexId> = Vec::new();
        for i in 0..m {
            let seq = if kind == 2 {
                if pre.is_empty() && suf.is_empty() {
                    "A".to_string()
                } else {
                    format!("{pre}{suf}")
                }
            } else if i > 0 && rnd(r, 4) == 0 {
                let j = rnd(r, i);
                g.vertex(mids[j]).sequence_string()
            } else {
                let l = rnd(r, 3);
                format!("{pre}{}{suf}", rand_bases(r, l))
            };
            let v = sv(&mut g, &seq);
            vs.push(v);
            mids.push(v);
        }
        let mut bottom = None;
        if kind != 3 {
            let l = 1 + rnd(r, 4);
            let b = sv(&mut g, &rand_bases(r, l));
            vs.push(b);
            bottom = Some(b);
        }
        for (i, &mid) in mids.iter().enumerate() {
            let is_ref = i == 0;
            let mut from = top;
            if kind == 2 {
                let l = 1 + rnd(r, 2);
                let x = sv(&mut g, &rand_bases(r, l));
                vs.push(x);
                let m = 1 + rnd(r, 9) as i32;
                g.add_edge(top, x, BaseEdge::new(is_ref, m));
                from = x;
            }
            let m = 1 + rnd(r, 9) as i32;
            g.add_edge(from, mid, BaseEdge::new(is_ref, m));
            if let Some(b) = bottom {
                let m = 1 + rnd(r, 9) as i32;
                g.add_edge(mid, b, BaseEdge::new(is_ref, m));
            }
        }
        let Some(b) = bottom else { break };
        if rnd(r, 5) == 0 {
            let m = 1 + rnd(r, 9) as i32;
            g.add_edge(top, b, BaseEdge::new(false, m));
        }
        top = b;
    }
    add_exit(r, &mut g, &vs);
    g
}

fn b(x: bool) -> &'static str {
    if x {
        "1"
    } else {
        "0"
    }
}

fn steps_case(r: &mut XorShift64) -> String {
    let mut g = match rnd(r, 3) {
        0 => random_graph(r),
        1 => kmer_graph(r),
        _ => bubble_graph(r),
    };
    let n_ops = 1 + rnd(r, 4);
    let mut out = String::new();
    for i in 0..n_ops {
        let op = rnd(r, 8);
        if i > 0 {
            out += " | ";
        }
        out += &format!("{op}:");
        match op {
            0 => out += b(g.zip_linear_chains()),
            1 => {
                out += b(MergeDiamonds::new()
                    .transform_until_complete(&mut g)
                    .unwrap())
            }
            2 => out += b(MergeTails::new().transform_until_complete(&mut g).unwrap()),
            3 => {
                out += b(SplitCommonSuffices::new()
                    .transform_until_complete(&mut g)
                    .unwrap())
            }
            4 => {
                out += b(MergeCommonSuffices::new()
                    .transform_until_complete(&mut g)
                    .unwrap())
            }
            5 | 6 => {
                let vs: Vec<VertexId> = g.vertices().collect();
                if vs.is_empty() {
                    out += "n";
                } else {
                    let v = vs[rnd(r, vs.len())];
                    out += b(if op == 5 {
                        CommonSuffixSplitter::split(&mut g, v)
                    } else {
                        SharedSequenceMerger::merge(&mut g, v).unwrap()
                    });
                }
            }
            _ => {
                let cycles = 1 + rnd(r, 9);
                if let Err(e) = g.simplify_graph_cycles(cycles) {
                    out += &exc(e);
                    return out;
                }
                out += "s";
            }
        }
        out += " ";
        out += &state(&g);
    }
    out
}

fn explicit(section: &str) -> Vec<(usize, String)> {
    fixture("seqgraph_values.tsv")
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
    fixture("seqgraph_digests.tsv")
        .lines()
        .find_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0] == section).then(|| (f[1].parse().unwrap(), f[2].to_string()))
        })
        .unwrap()
}

fn check_explicit(section: &str, seed: u64, gen: fn(&mut XorShift64) -> String) {
    let want = explicit(section);
    assert!(!want.is_empty());
    let mut r = XorShift64::new(seed);
    for (i, w) in want {
        let got = gen(&mut r);
        assert_eq!(got, w, "{section} case {i}");
    }
}

fn check_digest(section: &str, seed: u64, gen: fn(&mut XorShift64) -> String) {
    let (n, want) = digest(section);
    let mut r = XorShift64::new(seed);
    let mut d = Fnv64::new();
    for _ in 0..n {
        d.bytes(gen(&mut r).as_bytes());
        d.bytes(b"\n");
    }
    assert_eq!(format!("{:016x}", d.finish()), want, "{section}");
}

fn random_case(r: &mut XorShift64) -> String {
    simplify_case(random_graph(r))
}

fn kmer_case(r: &mut XorShift64) -> String {
    simplify_case(kmer_graph(r))
}

#[test]
fn random_explicit_cases_match_gatk() {
    check_explicit("random", SEED ^ 0x6666, random_case);
}

#[test]
fn random_digest_matches_gatk() {
    check_digest("random", SEED ^ 0x6666, random_case);
}

#[test]
fn kmer_explicit_cases_match_gatk() {
    check_explicit("kmer", SEED ^ 0x7777, kmer_case);
}

#[test]
fn kmer_digest_matches_gatk() {
    check_digest("kmer", SEED ^ 0x7777, kmer_case);
}

fn bubble_case(r: &mut XorShift64) -> String {
    simplify_case(bubble_graph(r))
}

#[test]
fn bubble_explicit_cases_match_gatk() {
    check_explicit("bubble", SEED ^ 0x9999, bubble_case);
}

#[test]
fn bubble_digest_matches_gatk() {
    check_digest("bubble", SEED ^ 0x9999, bubble_case);
}

#[test]
fn steps_explicit_cases_match_gatk() {
    check_explicit("steps", SEED ^ 0x8888, steps_case);
}

#[test]
fn steps_digest_matches_gatk() {
    check_digest("steps", SEED ^ 0x8888, steps_case);
}

/// `SharedSequenceMerger.merge` on a vertex whose only edge is a self-loop merges the vertex into
/// itself forever in GATK (doubling its sequence until a `NegativeArraySizeException`); rgatk
/// stops with `HcError::Graph` instead. Unreachable in normal mode (`removePathsNotConnectedToRef`
/// runs first).
#[test]
fn shared_sequence_merger_self_loop_is_an_error() {
    let mut g = SeqGraph::new(11);
    let a = sv(&mut g, "ACGT");
    g.add_edges(&[a, a]);
    let err = SharedSequenceMerger::merge(&mut g, a).unwrap_err();
    assert!(matches!(err, HcError::Graph(_)), "{err}");
    // the graph is untouched
    assert_eq!(g.vertex_count(), 1);
    assert_eq!(g.edge_count(), 1);
    assert!(g.simplify_graph().is_err());

    // a self-loop beside another predecessor of the same sequence is merged as GATK does
    let mut g = SeqGraph::new(11);
    let top = sv(&mut g, "T");
    let x = sv(&mut g, "A");
    let v = sv(&mut g, "A");
    g.add_edges(&[top, x, v]);
    g.add_edges(&[v, v]);
    assert!(SharedSequenceMerger::merge(&mut g, v).unwrap());
}
