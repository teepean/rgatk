// Ported from GATK 4.6.2.0 GraphBasedKBestHaplotypeFinderUnitTest.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::graph::kbest` (GATK's `GraphBasedKBestHaplotypeFinder`) and the path CIGARs of
//! `GraphBasedKBestHaplotypeFinderUnitTest`, plus hand cases for the priority-queue order, the
//! expansions-per-vertex cap, cycle removal and the `Haplotype` helpers. The tie order, the
//! multiplicity-0 NaN score and the visited-set cycle cut were confirmed against GATK's own
//! finder in jshell.

use std::cmp::Ordering;

use rgatk_hc::cigar::{cigar_string, parse_cigar, CigarBuilder};
use rgatk_hc::cigar_utils::left_align_indels;
use rgatk_hc::graph::kbest::{find_best_haplotypes, GraphBasedKBestHaplotypeFinder};
use rgatk_hc::graph::{
    BaseEdge, BaseGraph, GraphVertex, MultiDeBruijnVertex, MultiSampleEdge, Path, SeqGraph,
    SeqVertex, VertexId,
};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::reads::CigarOp;
use rgatk_hc::sw::NEW_SW_PARAMETERS;

fn sv(g: &mut SeqGraph, s: &str) -> VertexId {
    g.add_vertex(SeqVertex::new(s.as_bytes()))
}

fn edge(g: &mut SeqGraph, a: VertexId, b: VertexId) {
    g.add_edge(a, b, BaseEdge::new(false, 1)).unwrap();
}

fn s(b: &[u8]) -> String {
    String::from_utf8(b.to_vec()).unwrap()
}

#[test]
fn score() {
    let mut g = SeqGraph::new(3);
    let v1 = sv(&mut g, "A");
    let v2 = sv(&mut g, "C");
    let v3 = sv(&mut g, "G");
    let v4 = sv(&mut g, "T");
    let _v5 = sv(&mut g, "A");
    edge(&mut g, v1, v2);
    edge(&mut g, v2, v3);
    edge(&mut g, v2, v4);
    edge(&mut g, v2, _v5);
    let finder = GraphBasedKBestHaplotypeFinder::all(&g).unwrap();
    assert_eq!(finder.sources().len(), 1);
    assert_eq!(finder.sinks().len(), 3);
    let haps = finder.find_all();
    let acg = haps.iter().find(|h| h.bases() == b"ACG").unwrap();
    assert_eq!(acg.score(), -0.47712125471966244);
    assert!(!acg.is_reference());
}

#[test]
fn cycle_remove() {
    let mut g = SeqGraph::new(3);
    let v1 = sv(&mut g, "a");
    let v2 = sv(&mut g, "b");
    let v3 = sv(&mut g, "c");
    let v4 = sv(&mut g, "d");
    edge(&mut g, v1, v2);
    edge(&mut g, v2, v3);
    let back = g.add_edge(v3, v2, BaseEdge::new(false, 1)).unwrap();
    edge(&mut g, v3, v4);
    let finder = GraphBasedKBestHaplotypeFinder::all(&g).unwrap();
    assert_eq!(finder.sources().len(), 1);
    assert_eq!(finder.sinks().len(), 1);
    // the back edge is gone from the finder's graph, the input graph is untouched
    assert!(!finder.graph().contains_edge(back));
    assert!(g.contains_edge(back));
    let haps = finder.find_all();
    assert_eq!(haps.len(), 1);
    assert_eq!(haps[0].bases(), b"abcd");
}

#[test]
fn no_source_or_sink() {
    let mut g = SeqGraph::new(3);
    let v1 = sv(&mut g, "a");
    let v2 = sv(&mut g, "b");
    edge(&mut g, v1, v2);
    let finder = GraphBasedKBestHaplotypeFinder::all(&g).unwrap();
    assert_eq!(finder.sources().len(), 1);
    assert_eq!(finder.sinks().len(), 1);

    let finder2 = GraphBasedKBestHaplotypeFinder::new(&g, vec![], vec![v2]).unwrap();
    assert_eq!(finder2.sources().len(), 0);
    assert_eq!(finder2.sinks().len(), 1);

    let finder3 = GraphBasedKBestHaplotypeFinder::new(&g, vec![v1], vec![]).unwrap();
    assert_eq!(finder3.sources().len(), 1);
    assert_eq!(finder3.sinks().len(), 0);
    assert!(finder3.find_all().is_empty());
}

#[test]
fn dead_node() {
    let mut g = SeqGraph::new(3);
    let v1 = sv(&mut g, "a");
    let v2 = sv(&mut g, "b");
    let v3 = sv(&mut g, "c");
    let v4 = sv(&mut g, "d");
    let v5 = sv(&mut g, "e");
    edge(&mut g, v1, v2);
    edge(&mut g, v2, v3);
    edge(&mut g, v3, v2);
    edge(&mut g, v2, v5);
    edge(&mut g, v1, v4);
    let finder1 = GraphBasedKBestHaplotypeFinder::all(&g).unwrap();
    assert_eq!(finder1.sources().len(), 1);
    assert_eq!(finder1.sinks().len(), 2);

    // v5 is a dead node (can't reach the sink v4): the cycle and v2, v3 are removed
    let finder2 = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, v1, v4).unwrap();
    assert_eq!(finder2.sources().len(), 1);
    assert_eq!(finder2.sinks().len(), 1);
    assert!(!finder2.graph().contains_vertex(v2));
    assert!(!finder2.graph().contains_vertex(v3));
    let haps = finder2.find_all();
    assert_eq!(haps.len(), 1);
    assert_eq!(haps[0].bases(), b"ad");
}

/// `createVertices`: `n` vertices A, C, G, T..., each joined from `source` / to `target` with
/// increasing weights.
fn create_vertices(
    g: &mut SeqGraph,
    n: usize,
    source: Option<VertexId>,
    target: Option<VertexId>,
    weight: &mut i32,
) -> Vec<VertexId> {
    let seqs = ["A", "C", "G", "T"];
    let mut out = Vec::new();
    for seq in seqs.iter().take(n) {
        let v = sv(g, seq);
        out.push(v);
        if let Some(src) = source {
            g.add_edge(src, v, BaseEdge::new(false, *weight)).unwrap();
            *weight += 1;
        }
        if let Some(tgt) = target {
            g.add_edge(v, tgt, BaseEdge::new(false, *weight)).unwrap();
            *weight += 1;
        }
    }
    out
}

#[test]
fn basic_path_finding() {
    let mut weight = 1;
    for n_start in [1, 2, 3] {
        for n_branches in [2, 3] {
            for n_end in [1, 2, 3] {
                let mut g = SeqGraph::new(11);
                let top = sv(&mut g, "GTAC");
                let bottom = sv(&mut g, "ACTG");
                let starts = create_vertices(&mut g, n_start, None, Some(top), &mut weight);
                create_vertices(&mut g, n_branches, Some(top), Some(bottom), &mut weight);
                let ends = create_vertices(&mut g, n_end, Some(bottom), None, &mut weight);
                let haps = GraphBasedKBestHaplotypeFinder::new(&g, starts, ends)
                    .unwrap()
                    .find_all();
                assert_eq!(haps.len(), n_start * n_branches * n_end);
                for w in haps.windows(2) {
                    assert!(w[0].score() >= w[1].score());
                }
            }
        }
    }
}

fn expected_bubble(builder: &mut CigarBuilder, ref_len: u32, alt_len: u32) {
    use std::cmp::Ordering::*;
    match ref_len.cmp(&alt_len) {
        Greater => {
            builder.add((CigarOp::Deletion, ref_len - alt_len)).unwrap();
            builder.add((CigarOp::Match, alt_len)).unwrap();
        }
        Less => {
            builder.add((CigarOp::Match, ref_len)).unwrap();
            builder
                .add((CigarOp::Insertion, alt_len - ref_len))
                .unwrap();
        }
        Equal => {
            builder.add((CigarOp::Match, ref_len)).unwrap();
        }
    }
}

#[test]
fn basic_bubble_data() {
    for ref_len in [1usize, 5, 10] {
        for alt_len in [1usize, 5, 10] {
            let mut g = SeqGraph::new(3);
            let pre_ref = "ATGG";
            let post_ref = "GGGGC";
            let v = sv(&mut g, pre_ref);
            let v2_ref_seq = "A".repeat(ref_len);
            let v2_ref = sv(&mut g, &v2_ref_seq);
            let v2_alt = sv(&mut g, &("A".repeat(alt_len - 1) + "T"));
            let v3 = sv(&mut g, post_ref);
            g.add_edge(v, v2_ref, BaseEdge::new(true, 10));
            g.add_edge(v2_ref, v3, BaseEdge::new(true, 10));
            g.add_edge(v, v2_alt, BaseEdge::new(false, 5));
            g.add_edge(v2_alt, v3, BaseEdge::new(false, 5));
            let path = Path::new(v, &g)
                .extended(g.get_edge(v, v2_alt).unwrap(), &g)
                .extended(g.get_edge(v2_alt, v3).unwrap(), &g);
            let mut want = CigarBuilder::new(true);
            want.add((CigarOp::Match, pre_ref.len() as u32)).unwrap();
            expected_bubble(&mut want, ref_len as u32, alt_len as u32);
            want.add((CigarOp::Match, post_ref.len() as u32)).unwrap();
            let reference = format!("{pre_ref}{v2_ref_seq}{post_ref}");
            let got = path
                .calculate_cigar(&g, reference.as_bytes(), &NEW_SW_PARAMETERS)
                .unwrap()
                .unwrap();
            assert_eq!(
                cigar_string(&got),
                cigar_string(&want.make().unwrap()),
                "{ref_len} {alt_len}"
            );
        }
    }
}

#[test]
fn get_bases() {
    let frags = ["ACT", "GAC", "CAT"];
    // Utils.makePermutations(frags, n, false): ordered selections without repetition
    fn perms(
        frags: &[&'static str],
        n: usize,
        out: &mut Vec<Vec<&'static str>>,
        cur: &mut Vec<usize>,
    ) {
        if cur.len() == n {
            out.push(cur.iter().map(|&i| frags[i]).collect());
            return;
        }
        for i in 0..frags.len() {
            if !cur.contains(&i) {
                cur.push(i);
                perms(frags, n, out, cur);
                cur.pop();
            }
        }
    }
    let mut cases = Vec::new();
    for n in 1..=frags.len() {
        perms(&frags, n, &mut cases, &mut Vec::new());
    }
    assert_eq!(cases.len(), 15);
    for comb in cases {
        let mut g = SeqGraph::new(3);
        let mut prev = None;
        for f in &comb {
            let v = sv(&mut g, f);
            if let Some(p) = prev {
                edge(&mut g, p, v);
            }
            prev = Some(v);
        }
        let paths = GraphBasedKBestHaplotypeFinder::all(&g).unwrap().find_all();
        assert_eq!(paths.len(), 1);
        assert_eq!(s(paths[0].bases()), comb.concat());
    }
}

#[test]
fn triple_bubble_data() {
    for ref_len in [1usize, 5, 10] {
        for alt_len in [1usize, 5, 10] {
            for off_ref_ending in [true, false] {
                let off_ref_beginning = false;
                let mut g = SeqGraph::new(11);
                let pre_alt_option = "ATCGATCGATCGATCGATCG";
                let post_alt_option = "CCCC";
                let pre_ref = "ATGG";
                let post_ref = "GGCCG";
                let mid_ref1 = "TTCCT";
                let mid_ref2 = "CCCAAAAAAAAAAAA";
                let pre_v = sv(&mut g, pre_alt_option);
                let v = sv(&mut g, pre_ref);
                let v2_ref = sv(&mut g, &"A".repeat(ref_len));
                let v2_alt = sv(&mut g, &("A".repeat(alt_len - 1) + "T"));
                let v3 = sv(&mut g, mid_ref1);
                let v4_ref = sv(&mut g, &"C".repeat(ref_len));
                let v4_alt = sv(&mut g, &("C".repeat(alt_len - 1) + "T"));
                let v5 = sv(&mut g, mid_ref2);
                let v6_ref = sv(&mut g, &"G".repeat(ref_len));
                let v6_alt = sv(&mut g, &("G".repeat(alt_len - 1) + "T"));
                let v7 = sv(&mut g, post_ref);
                let post_v = sv(&mut g, post_alt_option);
                let reference = format!(
                    "{pre_ref}{}{mid_ref1}{}{mid_ref2}{}{post_ref}",
                    "A".repeat(ref_len),
                    "C".repeat(ref_len),
                    "G".repeat(ref_len)
                );
                for (a, b, r, m) in [
                    (pre_v, v, false, 1),
                    (v, v2_ref, true, 10),
                    (v2_ref, v3, true, 10),
                    (v, v2_alt, false, 5),
                    (v2_alt, v3, false, 5),
                    (v3, v4_ref, true, 10),
                    (v4_ref, v5, true, 10),
                    (v3, v4_alt, false, 5),
                    (v4_alt, v5, false, 5),
                    (v5, v6_ref, true, 11),
                    (v6_ref, v7, true, 11),
                    (v5, v6_alt, false, 55),
                    (v6_alt, v7, false, 55),
                    (v7, post_v, false, 1),
                ] {
                    g.add_edge(a, b, BaseEdge::new(r, m)).unwrap();
                }
                let mut path = Path::new(if off_ref_beginning { pre_v } else { v }, &g);
                let mut steps = vec![(v, v2_alt), (v2_alt, v3), (v3, v4_ref), (v4_ref, v5)];
                steps.extend([(v5, v6_alt), (v6_alt, v7)]);
                if off_ref_ending {
                    steps.push((v7, post_v));
                }
                for (a, b) in steps {
                    path = path.extended(g.get_edge(a, b).unwrap(), &g);
                }
                let mut want = CigarBuilder::new(true);
                want.add((CigarOp::Match, pre_ref.len() as u32)).unwrap();
                expected_bubble(&mut want, ref_len as u32, alt_len as u32);
                want.add((CigarOp::Match, mid_ref1.len() as u32)).unwrap();
                want.add((CigarOp::Match, ref_len as u32)).unwrap();
                want.add((CigarOp::Match, mid_ref2.len() as u32)).unwrap();
                expected_bubble(&mut want, ref_len as u32, alt_len as u32);
                want.add((CigarOp::Match, post_ref.len() as u32)).unwrap();
                if off_ref_ending {
                    want.add((CigarOp::Insertion, post_alt_option.len() as u32))
                        .unwrap();
                }
                let got = path
                    .calculate_cigar(&g, reference.as_bytes(), &NEW_SW_PARAMETERS)
                    .unwrap()
                    .unwrap();
                assert_eq!(
                    cigar_string(&got),
                    cigar_string(&want.make().unwrap()),
                    "{ref_len} {alt_len} {off_ref_ending}"
                );
            }
        }
    }
}

#[test]
fn intra_node_insertion_deletion() {
    let mut g = SeqGraph::new(11);
    let top = sv(&mut g, "T");
    let bot = sv(&mut g, "T");
    let alt = sv(&mut g, "AAACCCCC");
    let reference = sv(&mut g, "CCCCCGGG");
    g.add_edges_with(|| BaseEdge::new(true, 1), &[top, reference, bot]);
    g.add_edges_with(|| BaseEdge::new(false, 1), &[top, alt, bot]);
    let finder = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, top, bot).unwrap();
    let best = finder.find_all();
    assert_eq!(best.len(), 2);
    let ref_string = b"TCCCCCGGGT";
    let cigar = |i: usize| {
        cigar_string(
            &best[i]
                .path()
                .calculate_cigar(finder.graph(), ref_string, &NEW_SW_PARAMETERS)
                .unwrap()
                .unwrap(),
        )
    };
    assert_eq!(cigar(0), "10M");
    assert_eq!(cigar(1), "1M3I5M3D1M");
}

#[test]
fn degenerate_path_pruning_optimization_case() {
    let mut g = SeqGraph::new(11);
    let top = sv(&mut g, "T");
    let bot = sv(&mut g, "G");
    let mid = sv(&mut g, "C");
    let mid_and_top_ext = sv(&mut g, "GGG");
    // GATK adds `bot` a second time here; jgrapht ignores the duplicate
    let bot_ext = sv(&mut g, "AAA");
    let bot_ext_top = sv(&mut g, "A");
    let bot_ext_bot = sv(&mut g, "T");
    let ref_start = sv(&mut g, "CCCCCGGG");
    let ref_end = sv(&mut g, "TTTT");
    g.add_edges_with(|| BaseEdge::new(false, 34), &[ref_start, bot, bot_ext]);
    g.add_edges_with(
        || BaseEdge::new(true, 33),
        &[ref_start, top, mid_and_top_ext],
    );
    g.add_edges_with(
        || BaseEdge::new(false, 32),
        &[ref_start, mid, mid_and_top_ext],
    );
    g.add_edges_with(|| BaseEdge::new(false, 1), &[bot, mid_and_top_ext]);
    g.add_edges_with(
        || BaseEdge::new(false, 15),
        &[bot_ext, bot_ext_top, ref_end],
    );
    g.add_edges_with(
        || BaseEdge::new(false, 18),
        &[bot_ext, bot_ext_bot, ref_end],
    );
    g.add_edges_with(|| BaseEdge::new(true, 65), &[mid_and_top_ext, ref_end]);
    let finder = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, ref_start, ref_end).unwrap();
    let best = finder.find_best_haplotypes(2);
    assert_eq!(best.len(), 2);
    assert_eq!(
        best[0].path().vertices(finder.graph()),
        vec![ref_start, top, mid_and_top_ext, ref_end]
    );
    assert_eq!(
        best[1].path().vertices(finder.graph()),
        vec![ref_start, mid, mid_and_top_ext, ref_end]
    );
}

#[test]
fn hard_sw_path() {
    let mut g = SeqGraph::new(11);
    let top = sv(&mut g, "NNN");
    let bot = sv(&mut g, "NNN");
    let alt = sv(
        &mut g,
        "ACAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGA",
    );
    let reference = sv(&mut g, "TGTGTGTGTGTGTGACAGAGAGAGAGAGAGAGAGAGAGAGAGAGA");
    g.add_edges_with(|| BaseEdge::new(true, 1), &[top, reference, bot]);
    g.add_edges_with(|| BaseEdge::new(false, 1), &[top, alt, bot]);
    let finder = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, top, bot).unwrap();
    let paths = finder.find_all();
    assert_eq!(paths.len(), 2);
    let ref_string = [
        g.vertex(top).sequence(),
        g.vertex(reference).sequence(),
        g.vertex(bot).sequence(),
    ]
    .concat();
    let cigar = |i: usize| {
        cigar_string(
            &paths[i]
                .path()
                .calculate_cigar(finder.graph(), &ref_string, &NEW_SW_PARAMETERS)
                .unwrap()
                .unwrap(),
        )
    };
    assert_eq!(cigar(0), "51M");
    assert_eq!(cigar(1), "3M6I48M");
}

fn kmer_graph(
    kmers: &[&str],
) -> (
    BaseGraph<MultiDeBruijnVertex, MultiSampleEdge>,
    Vec<VertexId>,
) {
    let mut g = BaseGraph::<MultiDeBruijnVertex, MultiSampleEdge>::new(5);
    let vs = kmers
        .iter()
        .map(|k| g.add_vertex(MultiDeBruijnVertex::new(k.as_bytes())))
        .collect();
    (g, vs)
}

#[test]
fn kmer_graph_simple_reference_recovery() {
    let (mut g, v) = kmer_graph(&[
        "AAATT", "AATTT", "ATTTG", "TTTGG", "TTGGG", "TGGGC", "GGGCC", "GGCCC", "GCCCT", "CCCTT",
    ]);
    g.add_edges_with(|| MultiSampleEdge::new(true, 1, 1), &v);
    let paths = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, v[0], v[9])
        .unwrap()
        .find_all();
    assert_eq!(paths.len(), 1);
    assert_eq!(s(paths[0].bases()), "AAATTTGGGCCCTT");
}

#[test]
fn kmer_graph_simple_reference_recovery_with_snp() {
    let (mut g, v) = kmer_graph(&[
        "AAATT", "AATTT", "ATTTG", "TTTGG", "TTGGG", "TGGGC", "GGGCC", "GGCCC", "GCCCT", "CCCTT",
        "TTTGC", "TTGCG", "TGCGC", "GCGCC", "CGCCC",
    ]);
    g.add_edges_with(|| MultiSampleEdge::new(true, 1, 4), &v[..10]);
    g.add_edges_with(
        || MultiSampleEdge::new(false, 1, 3),
        &[v[2], v[10], v[11], v[12], v[13], v[14], v[8]],
    );
    let paths = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, v[0], v[9])
        .unwrap()
        .find_all();
    assert_eq!(paths.len(), 2);
    assert_eq!(s(paths[0].bases()), "AAATTTGGGCCCTT");
    assert_eq!(s(paths[1].bases()), "AAATTTGCGCCCTT");
}

#[test]
fn ref_alt_sw() {
    let all_diffs = [
        ("G", "C", "1M"),
        ("G", "", "1D"),
        ("", "C", "1I"),
        ("AAA", "CGT", "3M"),
        ("TAT", "CAC", "3M"),
        ("GCTG", "GTCG", "4M"),
        ("AAAAA", "", "5D"),
        ("", "AAAAA", "5I"),
        ("AAAAACC", "CCGGGGGG", "5D2M6I"),
    ];
    for prefix in ["", "X", "XXXXXXXXXXXXX"] {
        for end in ["", "X", "XXXXXXXXXXXXX"] {
            for (ref_mid, alt_mid, mid_cigar) in all_diffs {
                let mut g = SeqGraph::new(11);
                let top = sv(&mut g, "");
                let r = sv(&mut g, &format!("{prefix}{ref_mid}{end}"));
                let a = sv(&mut g, &format!("{prefix}{alt_mid}{end}"));
                let bot = sv(&mut g, "");
                g.add_edges_with(|| BaseEdge::new(true, 1), &[top, r, bot]);
                g.add_edges_with(|| BaseEdge::new(false, 1), &[top, a, bot]);
                let path = Path::new(top, &g)
                    .extended(g.get_edge(top, a).unwrap(), &g)
                    .extended(g.get_edge(a, bot).unwrap(), &g);
                let mut want = CigarBuilder::new(true);
                if !prefix.is_empty() {
                    want.add((CigarOp::Match, prefix.len() as u32)).unwrap();
                }
                want.add_all(parse_cigar(mid_cigar).unwrap()).unwrap();
                if !end.is_empty() {
                    want.add((CigarOp::Match, end.len() as u32)).unwrap();
                }
                let reference = format!("{prefix}{ref_mid}{end}");
                let got = path
                    .calculate_cigar(&g, reference.as_bytes(), &NEW_SW_PARAMETERS)
                    .unwrap()
                    .unwrap();
                let mut got_b = CigarBuilder::new(true);
                got_b.add_all(got).unwrap();
                assert_eq!(
                    got_b.make_allow_empty(true).unwrap(),
                    want.make_allow_empty(true).unwrap(),
                    "{prefix} {end} {ref_mid} {alt_mid}"
                );
            }
        }
    }
}

#[test]
fn left_align_cigar_sequentially() {
    let pre_ref = "GATCGATCGATC";
    let post_ref = "TTT";
    let ref_string = "ATCGAGGAGAGCGCCCCG";
    let (indel1, indel2) = ("X", "YZ");
    let (ref_indel1, ref_indel2) = (10i32, 12i32);
    let rl = ref_string.len() as u32;
    for indel_size1 in [1i32, 2, 3, 4] {
        for op1 in [1i32, -1] {
            for indel_size2 in [1i32, 2, 3, 4] {
                for op2 in [1i32, -1] {
                    let kind = |op: i32| {
                        if op > 0 {
                            CigarOp::Insertion
                        } else {
                            CigarOp::Deletion
                        }
                    };
                    let mut want = CigarBuilder::new(true);
                    want.add((CigarOp::Match, rl)).unwrap();
                    want.add((kind(op1), indel_size1 as u32)).unwrap();
                    let m1 = if op1 < 0 {
                        ref_indel1 - indel_size1
                    } else {
                        ref_indel1
                    };
                    want.add((CigarOp::Match, m1 as u32)).unwrap();
                    want.add((CigarOp::Match, rl)).unwrap();
                    want.add((kind(op2), (indel_size2 * 2) as u32)).unwrap();
                    let m2 = if op2 < 0 {
                        (ref_indel2 - indel_size2) * 2
                    } else {
                        ref_indel2 * 2
                    };
                    want.add((CigarOp::Match, m2 as u32)).unwrap();
                    want.add((CigarOp::Match, rl)).unwrap();

                    let g1 = rl as i32 + ref_indel1 / 2;
                    let g3 = (if op1 < 0 {
                        ref_indel1 / 2 - indel_size1
                    } else {
                        ref_indel1 / 2
                    }) + rl as i32
                        + ref_indel2 / 2 * 2;
                    let g5 = (if op2 < 0 {
                        (ref_indel2 / 2 - indel_size2) * 2
                    } else {
                        ref_indel2 / 2 * 2
                    }) + rl as i32;
                    let given = vec![
                        (CigarOp::Match, g1 as u32),
                        (kind(op1), indel_size1 as u32),
                        (CigarOp::Match, g3 as u32),
                        (kind(op2), (indel_size2 * 2) as u32),
                        (CigarOp::Match, g5 as u32),
                    ];
                    let the_ref = format!(
                        "{pre_ref}{ref_string}{}{ref_string}{}{ref_string}{post_ref}",
                        indel1.repeat(ref_indel1 as usize),
                        indel2.repeat(ref_indel2 as usize)
                    );
                    let the_read = format!(
                        "{ref_string}{}{ref_string}{}{ref_string}",
                        indel1.repeat((ref_indel1 + op1 * indel_size1) as usize),
                        indel2.repeat((ref_indel2 + op2 * indel_size2) as usize)
                    );
                    let got = left_align_indels(
                        &given,
                        the_ref.as_bytes(),
                        the_read.as_bytes(),
                        pre_ref.len() as i32,
                    )
                    .unwrap()
                    .cigar;
                    assert_eq!(cigar_string(&got), cigar_string(&want.make().unwrap()));
                }
            }
        }
    }
}

#[test]
fn left_align_cigar_sequentially_adjacent_id() {
    let reference = b"GTCTCTCTCTCTCTCTCTATATATATATATATATTT";
    let hap = b"GTCTCTCTCTCTCTCTCTCTCTATATATATATATTT";
    let original = parse_cigar("18M4I12M4D2M").unwrap();
    let result = left_align_indels(&original, reference, hap, 0)
        .unwrap()
        .cigar;
    assert_eq!(
        rgatk_hc::cigar::reference_length(&original),
        rgatk_hc::cigar::reference_length(&result)
    );
}

// ---- hand cases ---------------------------------------------------------------------------

/// Equal scores poll in reverse base order (`BASES_COMPARATOR.reversed()`): T before G before C.
#[test]
fn ties_poll_by_reversed_bases() {
    let mut g = SeqGraph::new(3);
    let src = sv(&mut g, "A");
    let mids: Vec<VertexId> = ["C", "T", "G"].iter().map(|m| sv(&mut g, m)).collect();
    let sink = sv(&mut g, "A");
    for &m in &mids {
        edge(&mut g, src, m);
        edge(&mut g, m, sink);
    }
    let haps = find_best_haplotypes(&g, src, sink, 128).unwrap();
    let got: Vec<String> = haps.iter().map(|h| s(h.bases())).collect();
    assert_eq!(got, ["ATA", "AGA", "ACA"]);
    // a sequence that is a prefix of a longer one sorts first in BASES_COMPARATOR, so last
    // among equal scores
    let mut g = SeqGraph::new(3);
    let src = sv(&mut g, "A");
    let a = sv(&mut g, "C");
    let b = sv(&mut g, "CA");
    let sink = sv(&mut g, "A");
    for m in [a, b] {
        edge(&mut g, src, m);
        edge(&mut g, m, sink);
    }
    let got: Vec<String> = find_best_haplotypes(&g, src, sink, 128)
        .unwrap()
        .iter()
        .map(|h| s(h.bases()))
        .collect();
    assert_eq!(got, ["ACAA", "ACA"]);
}

/// Scores are `log10(m) - log10(total)` summed in path order with fdlibm `log10`, and higher
/// scores come first.
#[test]
fn scores_follow_multiplicities() {
    let mut g = SeqGraph::new(3);
    let src = sv(&mut g, "A");
    let x = sv(&mut g, "C");
    let y = sv(&mut g, "G");
    let sink = sv(&mut g, "T");
    g.add_edge(src, x, BaseEdge::new(false, 1)).unwrap();
    g.add_edge(src, y, BaseEdge::new(true, 3)).unwrap();
    g.add_edge(x, sink, BaseEdge::new(false, 7)).unwrap();
    g.add_edge(y, sink, BaseEdge::new(true, 7)).unwrap();
    let haps = find_best_haplotypes(&g, src, sink, 128).unwrap();
    assert_eq!(s(haps[0].bases()), "AGT");
    let l = rgatk_java::jmath::log10;
    assert_eq!(haps[0].score(), 0.0 + (l(3.0) - l(4.0)) + (l(7.0) - l(7.0)));
    assert_eq!(haps[1].score(), 0.0 + (l(1.0) - l(4.0)) + (l(7.0) - l(7.0)));
    // the only-edge-of-multiplicity-0 case: log10(0) - log10(0) is NaN, which Double.compare
    // puts last
    let mut g = SeqGraph::new(3);
    let src = sv(&mut g, "A");
    let sink = sv(&mut g, "");
    g.add_edge(src, sink, BaseEdge::new(true, 0)).unwrap();
    let haps = find_best_haplotypes(&g, src, sink, 128).unwrap();
    assert_eq!(haps.len(), 1);
    assert!(haps[0].score().is_nan());
    assert_eq!(haps[0].bases(), b"A");
}

/// `max` caps both the result and the expansions of each vertex: with 2^3 paths and max 3,
/// three haplotypes come back, best first.
#[test]
fn max_haplotypes_caps_the_result() {
    let mut g = SeqGraph::new(3);
    let mut prev = sv(&mut g, "A");
    let src = prev;
    for (i, (a, b)) in [("C", "G"), ("C", "T"), ("G", "T")].iter().enumerate() {
        let x = sv(&mut g, a);
        let y = sv(&mut g, b);
        let join = sv(&mut g, "A");
        g.add_edge(prev, x, BaseEdge::new(false, 2 + i as i32))
            .unwrap();
        g.add_edge(prev, y, BaseEdge::new(false, 1)).unwrap();
        edge(&mut g, x, join);
        edge(&mut g, y, join);
        prev = join;
    }
    let all = find_best_haplotypes(&g, src, prev, usize::MAX).unwrap();
    assert_eq!(all.len(), 8);
    let three = find_best_haplotypes(&g, src, prev, 3).unwrap();
    assert_eq!(three.len(), 3);
    for (a, b) in all.iter().zip(&three) {
        assert_eq!(a.bases(), b.bases());
        assert_eq!(a.score().to_bits(), b.score().to_bits());
    }
    // with max 1 the source is expanded once only
    let one = find_best_haplotypes(&g, src, prev, 1).unwrap();
    assert_eq!(one.len(), 1);
    assert_eq!(s(one[0].bases()), "ACACAGA");
}

/// No source reaches a sink once the cycles are cut: GATK's `IllegalStateException`.
#[test]
fn cycle_without_path_to_sink_is_an_error() {
    let mut g = SeqGraph::new(3);
    let a = sv(&mut g, "A");
    let b = sv(&mut g, "C");
    let sink = sv(&mut g, "G");
    edge(&mut g, a, b);
    edge(&mut g, b, a);
    let err = GraphBasedKBestHaplotypeFinder::new(&g, vec![a], vec![sink])
        .err()
        .expect("error");
    assert!(err
        .to_string()
        .starts_with("could not find any path from the source vertex to the sink vertex"));
}

#[test]
fn haplotype_hash_equality_and_order() {
    let h = Haplotype::new(b"ACGT", false);
    assert_eq!(h.java_hash_code(), 2_926_608);
    assert_eq!(Haplotype::new(b"", true).java_hash_code(), 1);
    // signed bytes, 32-bit wrap-around
    let long = Haplotype::new(&[b'T'; 40], false);
    let mut want: i32 = 1;
    for _ in 0..40 {
        want = want.wrapping_mul(31).wrapping_add(84);
    }
    assert_eq!(long.java_hash_code(), want);
    // equals: bases and the reference flag
    assert_eq!(Haplotype::new(b"ACGT", false), h);
    assert_ne!(Haplotype::new(b"ACGT", true), h);
    assert!(h.score.is_nan());
    // SIZE_AND_BASE_ORDER: length, then bases
    let cmp = Haplotype::size_and_base_cmp;
    assert_eq!(
        cmp(
            &Haplotype::new(b"TT", false),
            &Haplotype::new(b"AAA", false)
        ),
        Ordering::Less
    );
    assert_eq!(
        cmp(&Haplotype::new(b"AC", false), &Haplotype::new(b"AA", true)),
        Ordering::Greater
    );
    assert_eq!(
        cmp(&Haplotype::new(b"AC", false), &Haplotype::new(b"AC", true)),
        Ordering::Equal
    );
}

#[test]
fn haplotype_set_cigar_consolidates_and_validates() {
    let mut h = Haplotype::new(b"ACGTA", false);
    h.set_cigar(&[
        (CigarOp::Match, 2),
        (CigarOp::Match, 1),
        (CigarOp::Deletion, 2),
        (CigarOp::Match, 2),
    ])
    .unwrap();
    assert_eq!(cigar_string(&h.cigar), "3M2D2M");
    // CigarBuilder(false) keeps a leading deletion
    h.set_cigar(&[(CigarOp::Deletion, 1), (CigarOp::Match, 5)])
        .unwrap();
    assert_eq!(cigar_string(&h.cigar), "1D5M");
    let err = h.set_cigar(&[(CigarOp::Match, 4)]).unwrap_err();
    assert!(err
        .to_string()
        .starts_with("Read length 5 not equal to the read length of the cigar 4"));
}

/// GATK's cycle cut never unwinds its "parent" set, so it is a visited set: an edge into any
/// vertex seen before is cut, even one that closes no cycle (`z -> y` here), and `z`, left
/// without a way to a sink, goes too.
#[test]
fn cycle_cut_uses_a_visited_set_as_gatk() {
    let mut g = SeqGraph::new(3);
    let src = sv(&mut g, "A");
    let x = sv(&mut g, "C");
    let y = sv(&mut g, "G");
    let t = sv(&mut g, "T");
    let z = sv(&mut g, "TT");
    edge(&mut g, src, x);
    edge(&mut g, x, y);
    edge(&mut g, y, t);
    let back = g.add_edge(y, x, BaseEdge::new(false, 1)).unwrap();
    edge(&mut g, src, z);
    let zy = g.add_edge(z, y, BaseEdge::new(false, 1)).unwrap();
    let finder = GraphBasedKBestHaplotypeFinder::with_source_sink(&g, src, t).unwrap();
    assert!(!finder.graph().contains_edge(back));
    assert!(!finder.graph().contains_edge(zy));
    assert!(!finder.graph().contains_vertex(z));
    let haps = finder.find_all();
    assert_eq!(haps.len(), 1);
    assert_eq!(haps[0].bases(), b"ACGT");
}
