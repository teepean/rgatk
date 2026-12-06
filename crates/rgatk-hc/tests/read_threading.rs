// Ported from GATK 4.6.2.0 ReadThreadingGraphUnitTest.java, ChainPrunerUnitTest.java (the LowWeightChainPruner cases), MultiDeBruijnVertexUnitTest.java and KmerUnitTest.java (test cases; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::graph::{kmer, read_threading, chain_pruner, dangling}` against GATK 4.6.2.0: the
//! ported GATK unit tests, hand cases, and `tests/data/rtg_values.tsv` / `rtg_digests.tsv`
//! (written by `scripts/oracle/hc-rtg-fixtures.jsh`, whose `genCase` / `runCase` the twins below
//! follow draw for draw): GATK's real `ReadThreadingGraph` built from generated references and
//! reads, then pruned, checked for cycles and low quality, dangling-end recovered, cut to the
//! reference paths and turned into a sequence graph.
//!
//! GATK tests that finish with `SeqGraph.simplifyGraph` and `GraphBasedKBestHaplotypeFinder`
//! (later tasks) enumerate the paths of the unsimplified sequence graph instead: simplification
//! keeps the set of path sequences.
mod common;

use std::collections::{BTreeSet, HashMap, HashSet};

use common::{fixture, Fnv64, XorShift64};
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::cigar_string;
use rgatk_hc::graph::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use rgatk_hc::graph::chain_pruner::{find_all_chains, prune_low_weight_chains};
use rgatk_hc::graph::dangling::{cigar_is_okay_to_merge, longest_suffix_match};
use rgatk_hc::graph::digraph::VertexId;
use rgatk_hc::graph::edge::BaseEdge;
use rgatk_hc::graph::kmer::Kmer;
use rgatk_hc::graph::read_threading::ReadThreadingGraph;
use rgatk_hc::graph::seq_graph::SeqGraph;
use rgatk_hc::graph::vertex::{MultiDeBruijnVertex, SeqVertex};
use rgatk_hc::{CigarOp, HcError, HcRead};

// ---------------------------------------------------------------------------------------------
// Helpers.
// ---------------------------------------------------------------------------------------------

/// `ArtificialReadUtils.createArtificialRead(bases, quals, "<n>M")` (only bases and qualities
/// reach the graph).
fn art_read(bases: &[u8], quals: &[u8]) -> HcRead {
    HcRead {
        name: b"default_read".to_vec(),
        flags: 0,
        contig: 0,
        start: 10000,
        end: 10000 + bases.len() as i32 - 1,
        cigar: vec![(CigarOp::Match, bases.len() as u32)],
        bases: bases.to_vec(),
        quals: quals.to_vec(),
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: Data::default(),
    }
}

fn read30(bases: &[u8]) -> HcRead {
    art_read(bases, &vec![30u8; bases.len()])
}

/// `getBytes(alignment)`: the alignment string without its gaps.
fn get_bytes(alignment: &str) -> Vec<u8> {
    alignment.replace('-', "").into_bytes()
}

fn seq_of(g: &ReadThreadingGraph, v: VertexId) -> String {
    g.vertex(v).sequence_string()
}

fn vertices_with(g: &ReadThreadingGraph, seq: &[u8]) -> Vec<VertexId> {
    g.vertices()
        .filter(|&v| g.vertex(v).sequence() == seq)
        .collect()
}

/// Every path's bases from one of `starts` to one of `ends` (the sequence graph is acyclic).
fn all_paths(g: &SeqGraph, starts: &[VertexId], ends: &[VertexId]) -> Vec<String> {
    fn walk(
        g: &SeqGraph,
        v: VertexId,
        ends: &[VertexId],
        acc: &mut Vec<u8>,
        out: &mut Vec<String>,
    ) {
        let n = acc.len();
        acc.extend_from_slice(g.vertex(v).sequence());
        if ends.contains(&v) {
            out.push(String::from_utf8(acc.clone()).unwrap());
        }
        for &e in g.outgoing(v) {
            walk(g, g.edge_target(e), ends, acc, out);
        }
        acc.truncate(n);
    }
    let mut out = Vec::new();
    for &s in starts {
        walk(g, s, ends, &mut Vec::new(), &mut out);
    }
    out
}

fn ref_paths(g: &SeqGraph) -> Vec<String> {
    let src = g.reference_source_vertex().unwrap();
    let sink = g.reference_sink_vertex().unwrap();
    all_paths(g, &[src], &[sink])
}

/// A reproducible base sequence (xorshift over ACGT).
fn bases(seed: u64, n: usize) -> Vec<u8> {
    let mut g = XorShift64::new(seed);
    (0..n)
        .map(|_| b"ACGT"[(g.next_u64() >> 1) as usize % 4])
        .collect()
}

// ---------------------------------------------------------------------------------------------
// The GATK fixture twin (hc-rtg-fixtures.jsh genCase / runCase).
// ---------------------------------------------------------------------------------------------

const ACGT: &[u8] = b"ACGT";
const KS: [usize; 6] = [5, 7, 10, 12, 15, 25];
const RTG_SEED: u64 = 0x9E37_79B9_7F4A_7C15 ^ 0x7277;

fn rnd(g: &mut XorShift64, n: usize) -> usize {
    ((g.next_u64() >> 1) % n as u64) as usize
}

fn random_bases(g: &mut XorShift64, n: usize) -> Vec<u8> {
    (0..n).map(|_| ACGT[rnd(g, 4)]).collect()
}

struct Rd {
    bases: Vec<u8>,
    quals: Vec<u8>,
    sample: &'static str,
}

struct Case {
    k: usize,
    reference: Vec<u8>,
    reads: Vec<Rd>,
    prune: u32,
    min_dangling: usize,
}

fn gen_case(g: &mut XorShift64) -> Case {
    let k = KS[rnd(g, KS.len())];
    let ref_len = k + 20 + rnd(g, 120);
    let mut reference = vec![0u8; ref_len];
    let period = if rnd(g, 3) == 0 { 1 + rnd(g, 6) } else { 0 };
    for i in 0..ref_len {
        reference[i] = if period > 0 && i >= period && rnd(g, 10) < 7 {
            reference[i - period]
        } else {
            ACGT[rnd(g, 4)]
        };
    }
    let mut haps = vec![reference.clone()];
    let n_alt = rnd(g, 4);
    for _ in 0..n_alt {
        let mut h = reference.clone();
        let n_mut = 1 + rnd(g, 3);
        for _ in 0..n_mut {
            let pos = rnd(g, h.len());
            match rnd(g, 3) {
                0 => h[pos] = ACGT[rnd(g, 4)],
                1 => {
                    let n = 1 + rnd(g, 8);
                    let ins = random_bases(g, n);
                    h.splice(pos..pos, ins);
                }
                _ => {
                    let end = (h.len() - 1).min(pos + 1 + rnd(g, 8));
                    if end > pos {
                        h.drain(pos..end);
                    }
                }
            }
        }
        if rnd(g, 3) == 0 {
            let n = 1 + rnd(g, 12);
            let mut p = random_bases(g, n);
            p.extend_from_slice(&h);
            h = p;
        }
        if rnd(g, 3) == 0 {
            let n = 1 + rnd(g, 12);
            let s = random_bases(g, n);
            h.extend_from_slice(&s);
        }
        haps.push(h);
    }
    let n_reads = 3 + rnd(g, 50);
    let mut reads = Vec::new();
    for _ in 0..n_reads {
        let h = &haps[rnd(g, haps.len())];
        let len = (10 + rnd(g, 70)).min(h.len());
        let start = rnd(g, h.len() - len + 1);
        let mut b = h[start..start + len].to_vec();
        let mut q = vec![0u8; len];
        for i in 0..len {
            let x = rnd(g, 200);
            if x == 0 {
                b[i] = b'N';
            } else if x < 4 {
                b[i] = ACGT[rnd(g, 4)];
            }
            let qq = rnd(g, 40);
            q[i] = if qq < 2 {
                rnd(g, 10) as u8
            } else if qq < 4 {
                10
            } else {
                30
            };
        }
        let sample = if rnd(g, 4) == 0 { "S2" } else { "S1" };
        let copies = if rnd(g, 4) == 0 { 2 } else { 1 };
        for _ in 0..copies {
            reads.push(Rd {
                bases: b.clone(),
                quals: q.clone(),
                sample,
            });
        }
    }
    let prune = if rnd(g, 4) == 0 {
        1 + rnd(g, 3) as u32
    } else {
        2
    };
    let min_dangling = if rnd(g, 4) == 0 { rnd(g, 6) } else { 4 };
    Case {
        k,
        reference,
        reads,
        prune,
        min_dangling,
    }
}

/// Per-case vertex ids in first-seen order; `=<sequence>` the first time a vertex is printed.
#[derive(Default)]
struct Seen(HashMap<(u8, usize), usize>);

impl Seen {
    fn vid(&mut self, kind: u8, v: VertexId, seq: &[u8]) -> String {
        let n = self.0.len();
        match self.0.get(&(kind, v.index())) {
            Some(id) => id.to_string(),
            None => {
                self.0.insert((kind, v.index()), n);
                format!("{n}={}", String::from_utf8_lossy(seq))
            }
        }
    }
    fn id(&self, kind: u8, v: VertexId) -> usize {
        self.0[&(kind, v.index())]
    }
}

fn graph_text<V: GraphVertex, E: GraphEdge>(
    seen: &mut Seen,
    kind: u8,
    g: &BaseGraph<V, E>,
    pruning: bool,
) -> String {
    let vs: Vec<String> = g
        .vertices()
        .map(|v| seen.vid(kind, v, g.vertex(v).sequence()))
        .collect();
    let es: Vec<String> = g
        .edges()
        .map(|e| {
            let x = g.edge(e);
            let mut s = format!(
                "{}>{}:{}",
                seen.id(kind, g.edge_source(e)),
                seen.id(kind, g.edge_target(e)),
                x.multiplicity()
            );
            if pruning {
                s.push_str(&format!(":{}", x.pruning_multiplicity()));
            }
            if x.is_ref() {
                s.push('r');
            }
            s
        })
        .collect();
    format!(
        "V{}:{} E{}:{}",
        vs.len(),
        vs.join(","),
        es.len(),
        es.join(",")
    )
}

fn run_case(c: &Case) -> String {
    let mut seen = Seen::default();
    let mut out = format!("k{} p{} m{}", c.k, c.prune, c.min_dangling);
    let nu = !ReadThreadingGraph::determine_non_unique_kmers(&c.reference, c.k).is_empty();
    out.push_str(&format!(" nu{}", nu as u8));

    let mut g = ReadThreadingGraph::new(c.k, 10);
    g.set_threading_start_only_at_existing_vertex(false);
    g.add_sequence_ref(&c.reference).unwrap();
    for r in &c.reads {
        g.add_read(&art_read(&r.bases, &r.quals), r.sample).unwrap();
    }
    g.build_graph_if_necessary().unwrap();
    out.push_str(&format!(
        " | B {} n{} map{}",
        graph_text(&mut seen, 0, &g, true),
        g.non_unique_kmers().len(),
        g.kmer_map_len()
    ));

    prune_low_weight_chains(&mut g, c.prune);
    let cyc = g.has_cycles();
    out.push_str(&format!(
        " | P {} map{} cyc{} lq{}",
        graph_text(&mut seen, 0, &g, true),
        g.kmer_map_len(),
        cyc as u8,
        g.is_low_quality_graph() as u8
    ));
    if cyc {
        return out;
    }

    g.recover_dangling_tails(c.prune, c.min_dangling).unwrap();
    out.push_str(&format!(" | T {}", graph_text(&mut seen, 0, &g, true)));
    g.recover_dangling_heads(c.prune, c.min_dangling).unwrap();
    out.push_str(&format!(
        " | H {} cyc{}",
        graph_text(&mut seen, 0, &g, true),
        g.has_cycles() as u8
    ));
    match g.remove_paths_not_connected_to_ref() {
        Ok(()) => out.push_str(&format!(" | R {}", graph_text(&mut seen, 0, &g, true))),
        Err(HcError::Graph(msg)) => {
            let shown = if msg.starts_with("Graph must have") {
                msg.as_str()
            } else {
                &msg[..msg.find(',').unwrap()]
            };
            out.push_str(&format!(
                " | R EXC {shown} {}",
                graph_text(&mut seen, 0, &g, true)
            ));
        }
        Err(e) => panic!("{e}"),
    }
    let sg = g.to_sequence_graph().unwrap();
    out.push_str(&format!(" | S {}", graph_text(&mut seen, 1, &sg, false)));
    out
}

#[test]
fn rtg_cases_match_gatk() {
    let text = fixture("rtg_values.tsv");
    let mut g = XorShift64::new(RTG_SEED);
    let mut n = 0;
    for (i, line) in text.lines().enumerate() {
        let mut f = line.splitn(3, '\t');
        assert_eq!(f.next(), Some("rtg"));
        assert_eq!(f.next().unwrap().parse::<usize>().unwrap(), i);
        let want = f.next().unwrap();
        let got = run_case(&gen_case(&mut g));
        assert_eq!(got, want, "case {i}");
        n += 1;
    }
    assert!(n >= 30);
}

#[test]
fn rtg_digests_match_gatk() {
    let text = fixture("rtg_digests.tsv");
    let mut g = XorShift64::new(RTG_SEED);
    let mut total = Fnv64::new();
    let mut checked = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), checked);
            assert_eq!(format!("{:016x}", total.finish()), f[2], "total digest");
            continue;
        }
        assert_eq!(f[0].parse::<usize>().unwrap(), checked);
        let s = run_case(&gen_case(&mut g));
        let mut one = Fnv64::new();
        one.bytes(s.as_bytes());
        assert_eq!(
            format!("{:016x}", one.finish()),
            f[1],
            "case {checked}: {s}"
        );
        total.bytes(s.as_bytes());
        total.bytes(b"\n");
        checked += 1;
    }
    assert_eq!(checked, 4000);
}

// ---------------------------------------------------------------------------------------------
// KmerUnitTest.
// ---------------------------------------------------------------------------------------------

#[test]
fn kmer_creation() {
    let all = b"ACGTAACCGGTTAAACCCGGGTTT";
    for start in 0..all.len() {
        let mut length = 1;
        while start + length < all.len() {
            let expected = &all[start..start + length];
            for k in [
                Kmer::from_range(all, start, length),
                Kmer::new(expected.to_vec()),
                Kmer::new(String::from_utf8(expected.to_vec()).unwrap()),
            ] {
                assert_eq!(k.len(), length);
                assert_eq!(k.bases(), expected);
            }
            length += 1;
        }
    }
}

#[test]
#[should_panic(expected = "must be <= bases.length")]
fn kmer_end_too_far() {
    Kmer::from_range(b"ACGTACGT", 2, 10);
}

#[test]
fn kmer_equals() {
    let b = b"ACGTACGT";
    let eq1 = Kmer::from_range(b, 0, 3);
    let eq2 = Kmer::from_range(b, 4, 3);
    let eq4 = Kmer::new(Kmer::from_range(b, 4, 3).bases().to_vec());
    let neq = Kmer::from_range(b, 1, 3);
    for eq in [&eq1, &eq2, &eq4] {
        assert_eq!(&eq1, eq);
        assert_eq!(eq1.java_hash_code(), eq.java_hash_code());
        assert_ne!(eq, &neq);
    }
    // Java String.hashCode over the same bytes ("ACG")
    assert_eq!(eq1.java_hash_code(), (65 * 31 + 67) * 31 + 71);
    assert_eq!(Kmer::new(Vec::new()).java_hash_code(), 0);
}

#[test]
fn kmer_sub_kmer() {
    let s = "ACGT";
    let one = Kmer::new(s);
    for start in 0..s.len() {
        let mut length = 0;
        while start + length < s.len() {
            assert_eq!(
                one.sub_kmer(start, length).bases(),
                &s.as_bytes()[start..start + length]
            );
            length += 1;
        }
    }
}

#[test]
#[should_panic(expected = "maxDistance must be positive")]
fn kmer_differing_positions_bad_distance() {
    let eq1 = Kmer::from_range(b"ACGTACGT", 0, 3);
    let mut idx = [0i32; 8];
    let mut bs = [0u8; 8];
    eq1.differing_positions(&eq1, -2, &mut idx, &mut bs);
}

#[test]
fn kmer_strings_too_far() {
    let eq1 = Kmer::from_range(b"ACGTACGT", 0, 3);
    let eq2 = Kmer::from_range(b"TGCATGCA", 0, 3);
    let mut idx = [0i32; 8];
    let mut bs = [0u8; 8];
    assert_eq!(eq1.differing_positions(&eq2, 1, &mut idx, &mut bs), -1);
}

#[test]
fn kmer_differing_positions() {
    let s = b"ACGTCAGACGTACGTTTGACGTCAGACGTACGT";
    let base = Kmer::new(s.to_vec());
    for test in 0..30usize {
        let num = test % s.len();
        // GATK: numBasesToChange > 0 ? Math.min(length / numBasesToChange, 1) : 1
        let step = s.len().checked_div(num).map_or(1, |x| x.min(1));
        let mut new_bases = s.to_vec();
        let mut changed = 0;
        let mut idx = 0;
        while idx < num {
            new_bases[idx] = if new_bases[idx] == b'A' { b'T' } else { b'A' };
            changed += 1;
            idx += step;
        }
        let mut di = vec![0i32; new_bases.len()];
        let mut db = vec![0u8; new_bases.len()];
        let n = base.differing_positions(
            &Kmer::new(new_bases.clone()),
            new_bases.len() as i32,
            &mut di,
            &mut db,
        );
        assert_eq!(n, changed);
        for &d in &di[..n as usize] {
            let i = d as usize;
            assert_ne!(new_bases[i], s[i]);
            assert_eq!(db[i], new_bases[i]);
        }
    }
}

// ---------------------------------------------------------------------------------------------
// MultiDeBruijnVertexUnitTest.
// ---------------------------------------------------------------------------------------------

#[test]
fn multi_de_bruijn_vertex() {
    let mut g: BaseGraph<MultiDeBruijnVertex, BaseEdge> = BaseGraph::new(4);
    let v1 = g.add_vertex(MultiDeBruijnVertex::new(b"fred".to_vec()));
    let v2 = g.add_vertex(MultiDeBruijnVertex::new(b"fred".to_vec()));
    assert_ne!(v1, v2, "identity-equal vertices");
    assert_eq!(g.vertex_count(), 2);
    let a = g.vertex(v1);
    assert_eq!(a.kmer_size(), 4);
    assert_eq!(a.suffix(), b'd');
    assert_eq!(a.sequence(), b"fred");
    assert_eq!(a.additional_sequence(true), b"fred");
    assert_eq!(a.additional_sequence(false), b"d");
    assert_eq!(a.kmer_size(), g.vertex(v2).kmer_size());
    assert_eq!(a.sequence(), g.vertex(v2).sequence());

    let v = MultiDeBruijnVertex::new(b"ACT".to_vec());
    assert_eq!(v.sequence(), b"ACT");
    assert_eq!(v.sequence_string(), "ACT");
    assert_eq!(v.suffix(), b'T');
    assert_eq!(v.additional_sequence(true), b"ACT");
    assert_eq!(v.additional_sequence(false), b"T");
}

// ---------------------------------------------------------------------------------------------
// ChainPrunerUnitTest (LowWeightChainPruner).
// ---------------------------------------------------------------------------------------------

fn seq_set(g: &SeqGraph) -> BTreeSet<String> {
    g.vertices()
        .map(|v| g.vertex(v).sequence_string())
        .collect()
}

fn check_prune(name: &str, mut g: SeqGraph, prune: u32, remaining: &[&str], chains: usize) {
    assert_eq!(find_all_chains(&g).len(), chains, "{name}: chain count");
    prune_low_weight_chains(&mut g, prune);
    let want: BTreeSet<String> = remaining.iter().map(|s| s.to_string()).collect();
    assert_eq!(seq_set(&g), want, "{name}");
}

#[test]
fn prune_low_weight_chains_cases() {
    let all = ["A", "C", "G", "T", "AA", "CC"];
    let mk = |n: usize, kmer: usize| {
        let mut g = SeqGraph::new(kmer);
        let ids: Vec<VertexId> = all[..n]
            .iter()
            .map(|s| g.add_vertex(SeqVertex::new(*s)))
            .collect();
        (g, ids)
    };
    for weight in [1, 2, 3] {
        for prune in [1u32, 2, 3, 4] {
            for is_ref in [true, false] {
                let removed = (weight as u32) < prune && !is_ref;
                let (mut g, v) = mk(3, 11);
                g.add_edges_with(|| BaseEdge::new(is_ref, weight), &[v[0], v[1], v[2]]);
                let rem: &[&str] = if removed { &[] } else { &["A", "C", "G"] };
                check_prune("combinatorial", g, prune, rem, 1);
            }
        }
    }
    {
        let (mut g, v) = mk(5, 11);
        g.add_edges_with(|| BaseEdge::new(true, 1), &[v[3], v[4]]);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[3], v[0], v[1], v[2], v[4]]);
        check_prune("bad internal branch", g, 2, &["T", "AA"], 2);
    }
    {
        let (mut g, v) = mk(4, 11);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[3], v[0], v[1], v[2], v[0]]);
        check_prune("has bad cycle", g, 2, &[], 2);
    }
    {
        let (mut g, v) = mk(4, 111);
        g.add_edges_with(|| BaseEdge::new(false, 3), &[v[3], v[0], v[1], v[2], v[0]]);
        check_prune("has good cycle", g, 2, &["A", "C", "G", "T"], 2);
    }
    {
        let (mut g, v) = mk(6, 11);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[0], v[1], v[2], v[3], v[5]]);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[0], v[1], v[2], v[4], v[5]]);
        check_prune("has two bad branches", g, 2, &[], 3);
    }
    {
        let (mut g, v) = mk(5, 11);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[0], v[1]]);
        g.add_edges_with(|| BaseEdge::new(false, 3), &[v[1], v[2]]);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[2], v[3], v[4]]);
        check_prune(
            "middle vertex above factor",
            g,
            2,
            &["A", "C", "G", "T", "AA"],
            1,
        );
    }
    {
        let (mut g, v) = mk(6, 11);
        g.add_edges_with(|| BaseEdge::new(false, 3), &[v[0], v[1]]);
        g.add_edges_with(|| BaseEdge::new(false, 3), &[v[1], v[2]]);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[2], v[3], v[5]]);
        g.add_edges_with(|| BaseEdge::new(false, 3), &[v[1], v[4], v[5]]);
        check_prune(
            "branch node greater than pruneFactor",
            g,
            2,
            &["A", "C", "G", "T", "AA", "CC"],
            3,
        );
    }
    {
        let (mut g, v) = mk(5, 11);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[0], v[1], v[2]]);
        g.add_edges_with(|| BaseEdge::new(false, 5), &[v[3], v[4]]);
        check_prune("isolated chain", g, 2, &["T", "AA"], 2);
    }
    {
        let (mut g, v) = mk(6, 11);
        g.add_edges_with(|| BaseEdge::new(false, 1), &[v[0], v[1], v[2], v[4]]);
        g.add_edges_with(|| BaseEdge::new(false, 5), &[v[3], v[4], v[5]]);
        check_prune(
            "bad chain branching into good one",
            g,
            2,
            &["T", "AA", "CC"],
            3,
        );
    }
}

// ---------------------------------------------------------------------------------------------
// ReadThreadingGraphUnitTest.
// ---------------------------------------------------------------------------------------------

/// GATK's public `ReadThreadingGraph(kmerSize)`: minimum base quality 6.
fn rtg(k: usize) -> ReadThreadingGraph {
    ReadThreadingGraph::new(k, 6)
}

fn assert_non_uniques(g: &mut ReadThreadingGraph, want: &[&str]) {
    g.build_graph_if_necessary().unwrap();
    let got: HashSet<String> = g
        .non_unique_kmers()
        .iter()
        .map(|k| String::from_utf8(k.bases().to_vec()).unwrap())
        .collect();
    let want: HashSet<String> = want.iter().map(|s| s.to_string()).collect();
    assert_eq!(got, want);
}

#[test]
fn simple_haplotype_rethreading() {
    let mut g = rtg(11);
    let r = "CATGCACTTTAAAACTTGCCTTTTTAACAAGACTTCCAGATG";
    let alt = "CATGCACTTTAAAACTTGCCGTTTTAACAAGACTTCCAGATG";
    g.add_sequence(&get_bytes(r), true).unwrap();
    g.add_sequence(&get_bytes(alt), false).unwrap();
    g.build_graph_if_necessary().unwrap();
    assert_ne!(r.len() - 11 + 1, g.vertex_count());
    assert_eq!(r.len() - 11 + 1 + 11, g.vertex_count());
    assert!(g.find_kmer(&alt.as_bytes()[20..31]).is_some());
}

#[test]
fn non_unique_middle() {
    let mut g = rtg(3);
    g.add_sequence(&get_bytes("GACACACAGTCA"), true).unwrap();
    g.add_sequence(&get_bytes("GACAC---GTCA"), false).unwrap();
    g.add_sequence(&get_bytes("CAC---GTCA"), false).unwrap();
    assert_non_uniques(&mut g, &["ACA", "CAC"]);
}

#[test]
fn reads_create_non_unique() {
    let mut g = rtg(3);
    g.add_sequence(&get_bytes("GCAC--GTCA"), true).unwrap();
    g.add_sequence(&get_bytes("GCACACGTCA"), false).unwrap();
    g.add_sequence(&get_bytes("CACGTCA"), false).unwrap();
    assert_non_uniques(&mut g, &["CAC"]);
}

#[test]
fn counting_of_start_edges() {
    let mut g = rtg(3);
    g.add_sequence(&get_bytes("NNNGTCAAA"), true).unwrap();
    g.add_sequence(&get_bytes("GTCAAA"), false).unwrap();
    g.build_graph_if_necessary().unwrap();
    for e in g.edges() {
        let s = g.vertex(g.edge_source(e)).suffix();
        let t = g.vertex(g.edge_target(e)).suffix();
        let want = if s == b'N' || t == b'N' { 1 } else { 2 };
        assert_eq!(g.edge(e).multiplicity(), want);
    }
}

#[test]
fn counting_of_start_edges_with_multiple_prefixes() {
    let mut g = rtg(3);
    g.set_increase_counts_through_branches(true);
    g.add_sequence(&get_bytes("NNNGTCAXX"), true).unwrap();
    g.add_sequence(&get_bytes("NNNCTCAXX"), false).unwrap();
    g.add_sequence(&get_bytes("TCAXX"), false).unwrap();
    g.build_graph_if_necessary().unwrap();
    let one = ["NNN", "NNG", "NNC", "NGT", "NCT"];
    let three = ["CAX", "AXX"];
    for e in g.edges() {
        let t = seq_of(&g, g.edge_target(e));
        let want = if one.contains(&t.as_str()) {
            1
        } else if three.contains(&t.as_str()) {
            3
        } else {
            2
        };
        assert_eq!(g.edge(e).multiplicity(), want, "edge into {t}");
    }
}

const CYCLE_REF: &str = "CAATTGTCATAGAGAGTGACAAATGTTTCAAAAGCTTATTGACCCCAAGGTGCAGCGGTGCACATTAGAGGGCACCTAAGACAGCCTACAGGGGTCAGAAAAGATGTCTCAGAGGGACTCACACCTGAGCTGAGTTGTGAAGGAAGAGCAGGATAGAATGAGCCAAAGATAAAGACTCCAGGCAAAAGCAAATGAGCCTGAGGGAAACTGGAGCCAAGGCAAGAGCAGCAGAAAAGAGCAAAGCCAGCCGGTGGTCAAGGTGGGCTACTGTGTATGCAGAATGAGGAAGCTGGCCAAGTAGACATGTTTCAGATGATGAACATCCTGTATACTAGATGCATTGGAACTTTTTTCATCCCCTCAACTCCACCAAGCCTCTGTCCACTCTTGGTACCTCTCTCCAAGTAGACATATTTCAGATCATGAACATCCTGTGTACTAGATGCATTGGAAATTTTTTCATCCCCTCAACTCCACCCAGCCTCTGTCCACACTTGGTACCTCTCTCTATTCATATCTCTGGCCTCAAGGAGGGTATTTGGCATTAGTAAATAAATTCCAGAGATACTAAAGTCAGATTTTCTAAGACTGGGTGAATGACTCCATGGAAGAAGTGAAAAAGAGGAAGTTGTAATAGGGAGACCTCTTCGG";
const CYCLE_ALT: &str = "CAATTGTCATAGAGAGTGACAAATGTTTCAAAAGCTTATTGACCCCAAGGTGCAGCGGTGCACATTAGAGGGCACCTAAGACAGCCTACAGGGGTCAGAAAAGATGTCTCAGAGGGACTCACACCTGAGCTGAGTTGTGAAGGAAGAGCAGGATAGAATGAGCCAAAGATAAAGACTCCAGGCAAAAGCAAATGAGCCTGAGGGAAACTGGAGCCAAGGCAAGAGCAGCAGAAAAGAGCAAAGCCAGCCGGTGGTCAAGGTGGGCTACTGTGTATGCAGAATGAGGAAGCTGGCCAAGTAGACATGTTTCAGATGATGAACATCCTGTGTACTAGATGCATTGGAACTTTTTTCATCCCCTCAACTCCACCAAGCCTCTGTCCACTCTTGGTACCTCTCTCCAAGTAGACATATTTCAGATCATGAACATCCTGTGTACTAGATGCATTGGAAATTTTTTCATCCCCTCAACTCCACCCAGCCTCTGTCCACACTTGGTACCTCTCTCTATTCATATCTCTGGCCTCAAGGAGGGTATTTGGCATTAGTAAATAAATTCCAGAGATACTAAAGTCAGATTTTCTAAGACTGGGTGAATGACTCCATGGAAGAAGTGAAAAAGAGGAAGTTGTAATAGGGAGACCTCTTCGG";

fn cycle_reads() -> Vec<HcRead> {
    let alt = CYCLE_ALT.as_bytes();
    let mut reads = Vec::new();
    let mut index = 0;
    while index < alt.len() - 100 {
        reads.push(read30(&alt[index..index + 100]));
        index += 20;
    }
    reads
}

#[test]
fn cycles_in_graph() {
    let reads = cycle_reads();
    let mut g25 = rtg(25);
    g25.add_sequence_ref(CYCLE_REF.as_bytes()).unwrap();
    for r in &reads {
        g25.add_read(r, "").unwrap();
    }
    g25.build_graph_if_necessary().unwrap();
    assert!(g25.has_cycles());

    let mut g75 = rtg(75);
    g75.add_sequence_ref(CYCLE_REF.as_bytes()).unwrap();
    for r in &reads {
        g75.add_read(r, "").unwrap();
    }
    g75.build_graph_if_necessary().unwrap();
    assert!(!g75.has_cycles());
}

#[test]
fn empty_read_being_added_to_graph() {
    let mut reads = cycle_reads();
    reads.push(art_read(&[], &[]));
    let mut g = rtg(25);
    g.add_sequence_ref(CYCLE_REF.as_bytes()).unwrap();
    for r in &reads {
        g.add_read(r, "").unwrap();
    }
    g.build_graph_if_necessary().unwrap();
}

#[test]
fn ns_in_reads_are_not_used_for_graph() {
    let length = 100;
    let reference = vec![b'A'; length];
    let mut g = rtg(25);
    g.add_sequence_ref(&reference).unwrap();
    for i in 0..length {
        let mut b = reference.clone();
        b[i] = b'N';
        g.add_read(&read30(&b), "").unwrap();
    }
    g.build_graph_if_necessary().unwrap();
    let sg = g.to_sequence_graph().unwrap();
    assert_eq!(ref_paths(&sg).len(), 1);
}

const COMMON_PREFIX: &str = "AAAAAAAAAACCCCCCCCCCGGGGGGGGGGTTTTTTTTTT";

#[test]
fn dangling_tails() {
    // refEnd, altEnd, cigar, cigarIsGood, mergePointDistanceFromSink, numLeadingMatchesAllowed
    let cases: &[(&str, &str, &str, bool, i32, i32)] = &[
        ("AAAAAAAAAA", "CAAA", "5M", true, 3, -1),
        ("AAAAAAAAAA", "CAAAAAAAAAA", "1M1I10M", true, 10, -1),
        ("CCAAAAAAAAAA", "AAAAAAAAAA", "1M2D10M", true, 10, -1),
        ("AAAAAAAA", "CAAAAAAA", "9M", true, 7, -1),
        ("AAAAAAAA", "CAAGATAA", "9M", true, 2, -1),
        ("AAAAAAAA", "CAAGATAA", "9M", true, 2, 0),
        ("AAAAAAAA", "CAAGATAA", "9M", true, 2, 1),
        ("AAAAAAAA", "CAAGATAA", "9M", true, 2, 2),
        ("AAAAAAAA", "CAAGATAA", "9M", true, -1, 3),
        ("AAAAAAAA", "CAAGATAA", "9M", true, -1, 4),
        ("AAAAA", "C", "1M4D1M", false, -1, -1),
        ("AAAAA", "CA", "1M3D2M", false, 1, -1),
        ("AAAAAAA", "CAAAAAC", "8M", true, -1, -1),
        ("AAAAAA", "CGAAAACGAA", "1M2I4M2I2M", false, 0, -1),
        ("AAAAA", "XXXXX", "1M5I", false, -1, -1),
    ];
    for &(ref_end, alt_end, cigar, good, distance, leading) in cases {
        let what = format!("{ref_end}/{alt_end}/{leading}");
        let k = 15;
        let r = format!("{COMMON_PREFIX}{ref_end}");
        let alt = format!("{COMMON_PREFIX}{alt_end}");
        let mut g = rtg(k);
        g.add_sequence_ref(r.as_bytes()).unwrap();
        g.add_read(&read30(alt.as_bytes()), "").unwrap();
        g.set_min_matching_bases_to_dangling_end_recovery(leading);
        g.build_graph_if_necessary().unwrap();

        let alt_sinks: Vec<VertexId> = g
            .vertices()
            .filter(|&v| g.is_sink(v) && !g.is_reference_node(v))
            .collect();
        assert_eq!(alt_sinks.len(), 1, "{what}");
        let alt_sink = alt_sinks[0];

        let Some(result) = g
            .generate_cigar_against_downwards_reference_path(alt_sink, 0, 4, false)
            .unwrap()
        else {
            assert!(!good, "{what}");
            continue;
        };
        assert_eq!(cigar_string(&result.cigar), cigar, "{what}");
        assert_eq!(
            cigar_is_okay_to_merge(&result.cigar, false, true),
            good,
            "{what}"
        );
        if good {
            let merged = g.merge_dangling_tail(&result).unwrap();
            assert!(merged == 1 || distance == -1, "{what}");
            if distance >= 0 {
                let mut v = alt_sink;
                for _ in 0..distance {
                    assert_eq!(g.in_degree(v), 1, "{what}");
                    v = g.edge_source(g.incoming_edge_of(v).unwrap());
                }
                assert!(g.out_degree(v) > 1, "{what}");
            }
        }
    }
}

#[test]
fn forked_dangling_ends_with_suffix_code() {
    let k = 15;
    let r = format!("{COMMON_PREFIX}GCTAGCTAATCGTTAAGCTTTAAC");
    let alt1 = format!("{COMMON_PREFIX}GCTAGCTAAGGCG");
    let alt2 = format!("{COMMON_PREFIX}GCTAGCTAAGCCGATGGCT");
    let mut g = rtg(k);
    g.add_sequence_ref(r.as_bytes()).unwrap();
    g.set_min_matching_bases_to_dangling_end_recovery(1);
    g.add_read(&read30(alt2.as_bytes()), "").unwrap();
    g.add_read(&read30(alt1.as_bytes()), "").unwrap();
    g.build_graph_if_necessary().unwrap();
    assert_eq!(g.sinks().len(), 3);
    let mut tested = 0;
    for alt_sink in g.sinks() {
        if g.is_reference_node(alt_sink) || seq_of(&g, alt_sink) != "GCTAAGCCGATGGCT" {
            continue;
        }
        let result = g
            .generate_cigar_against_downwards_reference_path(alt_sink, 0, 2, false)
            .unwrap()
            .unwrap();
        assert!(cigar_is_okay_to_merge(&result.cigar, false, true));
        let ref_len = rgatk_hc::cigar::reference_length(&result.cigar);
        let suffix = longest_suffix_match(
            &result.reference_path_string,
            &result.dangling_path_string,
            ref_len - 1,
        );
        assert_eq!(suffix.min(result.cigar[0].1 as i32), 0);
        assert_eq!(g.merge_dangling_tail(&result).unwrap(), 0);
        tested += 1;
    }
    assert_eq!(tested, 1);
}

#[test]
fn forked_dangling_ends() {
    let k = 15;
    let r = format!("{COMMON_PREFIX}GCTAGCTAATCG");
    let alt1 = format!("{COMMON_PREFIX}ACTAGCTAATCG");
    let alt2 = format!("{COMMON_PREFIX}ACTAGATAATCG");
    let mut g = rtg(k);
    g.add_sequence_ref(r.as_bytes()).unwrap();
    g.add_read(&read30(alt1.as_bytes()), "").unwrap();
    g.add_read(&read30(alt2.as_bytes()), "").unwrap();
    g.build_graph_if_necessary().unwrap();
    assert_eq!(g.sinks().len(), 3);
    for alt_sink in g.sinks() {
        if g.is_reference_node(alt_sink) {
            continue;
        }
        let result = g
            .generate_cigar_against_downwards_reference_path(alt_sink, 0, 4, true)
            .unwrap()
            .unwrap();
        assert!(cigar_is_okay_to_merge(&result.cigar, false, true));
        assert_eq!(g.merge_dangling_tail(&result).unwrap(), 1);
    }
    let sg = g.to_sequence_graph().unwrap();
    let mut paths: Vec<String> = all_paths(&sg, &sg.sources(), &sg.sinks());
    paths.sort();
    paths.dedup();
    let mut want = vec![r, alt1, alt2];
    want.sort();
    assert_eq!(paths, want);
}

#[test]
fn whole_tail_is_insertion() {
    let mut g = rtg(10);
    let result = rgatk_hc::graph::dangling::DanglingChainMergeHelper {
        dangling_path: Vec::new(),
        reference_path: Vec::new(),
        dangling_path_string: b"AXXXXX".to_vec(),
        reference_path_string: b"AAAAAA".to_vec(),
        cigar: vec![(CigarOp::Insertion, 5), (CigarOp::Match, 1)],
    };
    assert_eq!(g.merge_dangling_tail(&result).unwrap(), 0);
}

#[test]
fn get_bases_for_path() {
    let k = 4;
    let s = "AATGGGGCAATACTA";
    let mut g = rtg(k);
    g.add_sequence(s.as_bytes(), true).unwrap();
    g.build_graph_if_necessary().unwrap();
    let mut vs = Vec::new();
    let mut v = g.reference_source_vertex();
    while let Some(x) = v {
        vs.push(x);
        v = g.next_reference_vertex(x);
    }
    assert_eq!(g.bases_for_path(&vs, false), &s.as_bytes()[k - 1..]);
    assert_eq!(g.bases_for_path(&vs, true), b"GTAAGGGCAATACTA");
}

#[test]
fn dangling_heads() {
    // ref, alt, cigar, shouldBeMerged, numLeadingMatchesAllowed
    let cases: &[(&str, &str, &str, bool, i32)] = &[
        ("XXXXXXXAACCGGTTACGT", "AAYCGGTTACGT", "8M", true, -1),
        ("XXXXXXXAACCGGTTACGT", "AAYCGGTTACGT", "8M", true, 0),
        ("XXXXXXXAACCGGTTACGT", "AAYCGGTTACGT", "8M", true, 1),
        ("XXXXXXXAACCGGTTACGT", "AAYCGGTTACGT", "8M", true, 2),
        ("XXXXXXXAACCGGTTACGT", "AAYCGGTTACGT", "8M", false, 3),
        ("XXXAACCGGTTACGT", "XAAACCGGTTACGT", "7M", false, -1),
        ("XXXAACCGGTTACGT", "XAAACCGGTTACGT", "7M", false, 0),
        ("XXXXXXXAACCGGTTACGT", "XAACGGTTACGT", "4M1D4M", false, -1),
        ("XXXXXXXAACCGGTTACGT", "XAACGGTTACGT", "4M1D4M", true, 1),
        ("XXXXXXXAACCGGTTACGT", "XAACYCGGTTACGT", "5M1I4M", false, -1),
        ("XXXXXXXAACCGGTTACGT", "XAACYCGGTTACGT", "5M1I4M", true, 1),
        ("XXXXXXXAACCGGTTACGT", "AYYCGGTTACGT", "8M", false, -1),
        ("XXXXXXXAACCGGTTACGT", "AYYCGGTTACGT", "8M", true, 1),
        ("XXXXXXXAACCGGTTACGTAA", "AYCYGGTTACGTAA", "9M", false, -1),
        ("XXXXXXXAACCGGTTACGTAA", "AYCYGGTTACGTAA", "9M", true, 1),
        ("XXXXXXXAACCGGTTACGT", "AYCGGTTACGT", "7M", true, -1),
        ("XXXXXXXAACCGGTTACGT", "YCCGGTTACGT", "6M", true, -1),
        (
            "XXXXXXXAACBBBBBBCGGTTACGT",
            "AACCGGTTACGT",
            "5M6D3M",
            true,
            1,
        ),
        (
            "XXXXXXXAACCBBBBBBGGTTACGT",
            "ATCCGGTTACGT",
            "5M6D4M",
            true,
            1,
        ),
        (
            "XXXXXXXAACCGGTTACGT",
            "XAACYYYYYYYCGGTTACGT",
            "5M7I4M",
            true,
            1,
        ),
        (
            "XXXXXXXAACCGGTTACGT",
            "XTACYYYYYYYCGGTTACGT",
            "5M7I4M",
            true,
            1,
        ),
    ];
    for &(r, alt, cigar, should, leading) in cases {
        let what = format!("{r}/{alt}/{leading}");
        let mut g = rtg(5);
        g.add_sequence_ref(r.as_bytes()).unwrap();
        g.add_read(&read30(alt.as_bytes()), "").unwrap();
        g.set_min_matching_bases_to_dangling_end_recovery(leading);
        g.build_graph_if_necessary().unwrap();

        let alt_sources: Vec<VertexId> = g
            .vertices()
            .filter(|&v| g.is_source(v) && !g.is_reference_node(v))
            .collect();
        assert_eq!(alt_sources.len(), 1, "{what}");

        let Some(mut result) = g
            .generate_cigar_against_upwards_reference_path(alt_sources[0], 0, 1, false)
            .unwrap()
        else {
            assert!(!should, "{what}");
            continue;
        };
        assert_eq!(cigar_string(&result.cigar), cigar, "{what}");
        let merged = if leading >= 0 {
            g.merge_dangling_head(&mut result).unwrap()
        } else {
            g.merge_dangling_head_legacy(&mut result).unwrap()
        };
        assert!(merged > 0 || !should, "{what}");

        g.clean_non_ref_paths();
        let sg = g.to_sequence_graph().unwrap();
        let paths = ref_paths(&sg);
        assert_eq!(paths.len(), if should { 2 } else { 1 }, "{what}: {paths:?}");
        assert!(paths.contains(&r.to_string()), "{what}");
        if should {
            assert!(paths.iter().any(|p| p.contains(alt)), "{what}");
        }
    }
}

/// `findLongestUniqueSuffixMatch` (test helper over `longestSuffixMatch`).
fn find_longest_unique_suffix_match(seq: &[u8], kmer: &[u8]) -> Option<(i32, i32)> {
    let mut longest_pos = -1;
    let mut length = 0;
    let mut found_dup = false;
    for i in 0..seq.len() as i32 {
        let m = longest_suffix_match(seq, kmer, i);
        if m > length {
            longest_pos = i;
            length = m;
            found_dup = false;
        } else if m == length {
            found_dup = true;
        }
    }
    if found_dup {
        None
    } else {
        Some((longest_pos, length))
    }
}

#[test]
fn find_longest_unique_match() {
    let mut tests: Vec<(String, String, i32, i32)> = Vec::new();
    let r = "ACGT";
    for start in 0..r.len() {
        for end in start + 1..=r.len() {
            let kmer = &r[start..end];
            let (e, l) = (end as i32 - 1, (end - start) as i32);
            tests.push((r.into(), kmer.into(), e, l));
            tests.push((r.into(), format!("N{kmer}"), e, l));
            tests.push((r.into(), format!("NN{kmer}"), e, l));
            tests.push((r.into(), format!("{kmer}N"), -1, 0));
            tests.push((r.into(), format!("{kmer}NN"), -1, 0));
        }
    }
    let r = "AACCGGTT";
    for alt in ["A", "C", "G", "T"] {
        tests.push((r.into(), alt.into(), -1, 0));
    }
    tests.push((r.into(), "AA".into(), 1, 2));
    tests.push((r.into(), "CC".into(), 3, 2));
    tests.push((r.into(), "GG".into(), 5, 2));
    tests.push((r.into(), "TT".into(), 7, 2));
    let r = "ACGTACGTACGT";
    for (k, s, l) in [
        ("ACGT", -1, 0),
        ("TACGT", -1, 0),
        ("GTACGT", -1, 0),
        ("CGTACGT", -1, 0),
        ("ACGTACGT", -1, 0),
        ("TACGTACGT", 11, 9),
        ("NTACGTACGT", 11, 9),
        ("GTACGTACGT", 11, 10),
        ("NGTACGTACGT", 11, 10),
        ("CGTACGTACGT", 11, 11),
    ] {
        tests.push((r.into(), k.into(), s, l));
    }
    for (seq, kmer, start, length) in tests {
        let got = find_longest_unique_suffix_match(seq.as_bytes(), kmer.as_bytes());
        if start == -1 {
            assert_eq!(got, None, "{seq} {kmer}");
        } else {
            assert_eq!(got, Some((start, length)), "{seq} {kmer}");
        }
    }
}

#[test]
fn cigar_is_okay_to_merge_rules() {
    use CigarOp::*;
    assert!(!cigar_is_okay_to_merge(&[], false, false));
    assert!(cigar_is_okay_to_merge(
        &[(Match, 3), (Insertion, 1), (Match, 2)],
        true,
        true
    ));
    assert!(!cigar_is_okay_to_merge(
        &[(Match, 3), (Insertion, 1), (Match, 2), (Deletion, 1)],
        false,
        false
    ));
    assert!(!cigar_is_okay_to_merge(
        &[(Insertion, 1), (Match, 2)],
        true,
        false
    ));
    assert!(cigar_is_okay_to_merge(
        &[(Insertion, 1), (Match, 2)],
        false,
        true
    ));
    assert!(!cigar_is_okay_to_merge(
        &[(Match, 2), (Deletion, 1)],
        false,
        true
    ));
}

// ---------------------------------------------------------------------------------------------
// Hand cases.
// ---------------------------------------------------------------------------------------------

/// `addRead` splits a read at every `N` and every base below the minimum quality (10 here, as
/// HaplotypeCaller), drops runs shorter than the kmer, and a run exactly one kmer long is queued
/// but never threaded (`findStart` scans `i < stop - kmerSize`).
#[test]
fn read_runs_split_at_n_and_low_quality() {
    // runs: [0,6) ACGTAC | N | [7,13) GGCATT (a qual-10 base inside) | q9 | [14,19) CCAGT
    // (exactly k) | q9 | [20,26) AGCTTA
    let b = b"ACGTACNGGCATTGCCAGTTAGCTTA";
    let mut q = vec![30u8; b.len()];
    q[9] = 10;
    q[13] = 9;
    q[19] = 9;
    let run = |q: &[u8]| {
        let mut g = ReadThreadingGraph::new(5, 10);
        g.add_sequence_ref(b"TTTTTTTTTT").unwrap();
        g.add_read(&art_read(b, q), "S1").unwrap();
        g.build_graph_if_necessary().unwrap();
        let mut seqs: Vec<String> = g
            .vertices()
            .map(|v| seq_of(&g, v))
            .filter(|s| s != "TTTTT")
            .collect();
        seqs.sort();
        seqs
    };
    assert_eq!(
        run(&q),
        ["ACGTA", "AGCTT", "CGTAC", "GCATT", "GCTTA", "GGCAT"]
    );
    // the qual-10 base becomes qual 9: GGCATT splits into GG and ATT, both too short
    q[9] = 9;
    assert_eq!(run(&q), ["ACGTA", "AGCTT", "CGTAC", "GCTTA"]);
}

fn kmer_at(s: &[u8], i: usize, k: usize) -> &[u8] {
    &s[i..i + k]
}

/// A tail recovered through `recover_dangling_tails` (normal-mode prune factor 2 and minimum
/// branch length 4, the read twice so its edges survive the pruning multiplicity test), and one
/// whose alignment is too complex (more than three CIGAR elements).
#[test]
fn dangling_tail_merged_and_rejected() {
    let k = 15;
    let r = format!("{COMMON_PREFIX}AAAAAAAA");
    let alt = format!("{COMMON_PREFIX}CAAAAAAA");
    let mut g = ReadThreadingGraph::new(k, 10);
    g.add_sequence_ref(r.as_bytes()).unwrap();
    for _ in 0..2 {
        g.add_read(&read30(alt.as_bytes()), "S1").unwrap();
    }
    g.build_graph_if_necessary().unwrap();
    let edges = g.edge_count();
    g.recover_dangling_tails(2, 4).unwrap();
    assert_eq!(g.edge_count(), edges + 1);
    // the SNP vertex now also leads back into the reference
    let snp = vertices_with(&g, kmer_at(alt.as_bytes(), 40 - k + 1, k))[0];
    assert_eq!(g.out_degree(snp), 2);
    g.remove_paths_not_connected_to_ref().unwrap();
    let mut paths = ref_paths(&g.to_sequence_graph().unwrap());
    paths.sort();
    assert_eq!(paths, vec![r.clone(), alt.clone()]);

    // 1M2I4M2I2M: five elements, not merged
    let r = format!("{COMMON_PREFIX}AAAAAA");
    let alt = format!("{COMMON_PREFIX}CGAAAACGAA");
    let mut g = ReadThreadingGraph::new(k, 10);
    g.add_sequence_ref(r.as_bytes()).unwrap();
    for _ in 0..2 {
        g.add_read(&read30(alt.as_bytes()), "S1").unwrap();
    }
    g.build_graph_if_necessary().unwrap();
    let sink = g
        .vertices()
        .find(|&v| g.is_sink(v) && !g.is_reference_node(v))
        .unwrap();
    let helper = g
        .generate_cigar_against_downwards_reference_path(sink, 2, 4, false)
        .unwrap()
        .unwrap();
    assert_eq!(cigar_string(&helper.cigar), "1M2I4M2I2M");
    let edges = g.edge_count();
    g.recover_dangling_tails(2, 4).unwrap();
    assert_eq!(g.edge_count(), edges);
}

/// A dangling head recovered through `recover_dangling_heads` with the normal-mode legacy merge
/// (`bestPrefixMatchLegacy`: ten bases compared, up to two mismatches allowed, the merge one
/// past the last mismatch), at the normal-mode minimum branch length 4.
#[test]
fn dangling_head_legacy_merge() {
    let r = "XXXXXXXTTAACCGGTTACGT";
    let alt = "TTAAYCGGTTACGT";
    let mut g = ReadThreadingGraph::new(5, 10);
    g.add_sequence_ref(r.as_bytes()).unwrap();
    for _ in 0..2 {
        g.add_read(&read30(alt.as_bytes()), "S1").unwrap();
    }
    g.build_graph_if_necessary().unwrap();
    let edges = g.edge_count();
    g.recover_dangling_heads(2, 4).unwrap();
    assert_eq!(g.edge_count(), edges + 1);
    g.remove_paths_not_connected_to_ref().unwrap();
    let paths = ref_paths(&g.to_sequence_graph().unwrap());
    assert_eq!(paths.len(), 2);
    assert!(paths.contains(&r.to_string()));
    assert!(paths.iter().any(|p| p.contains(alt)));
}

/// `findPath` drops the part of the dangling chain beyond an edge whose pruning multiplicity is
/// below the prune factor: the read seen once extends the tail past where the read seen three
/// times stops, and only the well-supported part (plus the lowest common ancestor) is aligned
/// and merged.
#[test]
fn find_path_resets_at_low_pruning_multiplicity_edge() {
    let k = 10;
    let r = bases(0x5eed_1234, 60);
    assert!(ReadThreadingGraph::determine_non_unique_kmers(&r, k).is_empty());
    let mut alt = r.clone();
    alt[40] = if r[40] == b'A' { b'C' } else { b'A' };

    let build = || {
        let mut g = ReadThreadingGraph::new(k, 10);
        g.add_sequence_ref(&r).unwrap();
        for _ in 0..3 {
            g.add_read(&read30(&alt[..45]), "S1").unwrap();
        }
        g.add_read(&read30(&alt[..49]), "S1").unwrap();
        g.build_graph_if_necessary().unwrap();
        g
    };
    let v_alt =
        |g: &ReadThreadingGraph, end: usize| vertices_with(g, kmer_at(&alt, end + 1 - k, k))[0];
    let v_ref =
        |g: &ReadThreadingGraph, end: usize| vertices_with(g, kmer_at(&r, end + 1 - k, k))[0];

    let mut g = build();
    let sink = v_alt(&g, 48);
    assert!(g.is_sink(sink));
    assert_eq!(
        g.edge(g.incoming_edge_of(sink).unwrap())
            .pruning_multiplicity(),
        1
    );
    assert_eq!(
        g.edge(g.incoming_edge_of(v_alt(&g, 44)).unwrap())
            .pruning_multiplicity(),
        4
    );

    let h = g
        .generate_cigar_against_downwards_reference_path(sink, 2, 4, false)
        .unwrap()
        .unwrap();
    let want: Vec<VertexId> = std::iter::once(v_ref(&g, 39))
        .chain((40..=44).map(|e| v_alt(&g, e)))
        .collect();
    assert_eq!(h.dangling_path, want);
    assert_eq!(cigar_string(&h.cigar), "6M");

    let h0 = g
        .generate_cigar_against_downwards_reference_path(sink, 0, 4, false)
        .unwrap()
        .unwrap();
    assert_eq!(h0.dangling_path.len(), 10);
    assert_eq!(*h0.dangling_path.last().unwrap(), sink);

    g.recover_dangling_tails(2, 4).unwrap();
    assert!(g.contains_edge_between(v_alt(&g, 40), v_ref(&g, 41)));
}

/// GATK's `removeVertex` override drops the removed vertex's kmer from `kmerToVertexMap`, even
/// when the map points at another vertex of the same kmer: a read that reaches the reference
/// source's kmer from outside the reference creates a second vertex for it, pruning removes that
/// duplicate, and the reference source's kmer leaves the map although the source stays.
#[test]
fn remove_vertex_override_drops_the_kmer_of_a_pruned_duplicate() {
    let k = 5;
    // the first seed whose 30 bases have unique 5-mers
    let r = (1u64..)
        .map(|seed| bases(seed, 30))
        .find(|r| ReadThreadingGraph::determine_non_unique_kmers(r, k).is_empty())
        .unwrap();
    let mut read = b"GG".to_vec();
    read.extend_from_slice(&r[..20]);
    let mut g = ReadThreadingGraph::new(k, 10);
    g.add_sequence_ref(&r).unwrap();
    g.add_read(&read30(&read), "S1").unwrap();
    g.build_graph_if_necessary().unwrap();
    assert!(g.non_unique_kmers().is_empty());
    assert_eq!(vertices_with(&g, &r[..k]).len(), 2);
    assert_eq!(g.kmer_map_len(), 26 + 2);
    let source = g.reference_source_vertex().unwrap();
    assert_eq!(g.find_kmer(&r[..k]), Some(source));

    prune_low_weight_chains(&mut g, 2);
    assert_eq!(vertices_with(&g, &r[..k]), vec![source]);
    assert_eq!(g.vertex_count(), 26);
    assert_eq!(g.kmer_map_len(), 25);
    assert_eq!(g.find_kmer(&r[..k]), None);
    assert!(g.find_kmer(&r[1..1 + k]).is_some());

    // the plain removal paths reach the override too
    let last = g.reference_sink_vertex().unwrap();
    assert!(g.remove_vertex(last));
    assert!(!g.remove_vertex(last));
    assert_eq!(g.kmer_map_len(), 24);
    let next = g.reference_sink_vertex().unwrap();
    assert!(g.remove_all_vertices([next, last]));
    assert_eq!(g.kmer_map_len(), 23);
}

/// `isLowQualityGraph`: non-unique kmers times four above the kmer map's size.
#[test]
fn low_quality_graph() {
    // 9 kmers of a 3-mer over the 11 bases, AAA and CAA... repeated
    let mut g = ReadThreadingGraph::new(3, 10);
    g.add_sequence_ref(b"AAAAAAAAAAC").unwrap();
    g.build_graph_if_necessary().unwrap();
    assert_eq!(g.non_unique_kmers().len(), 1); // AAA
    assert_eq!(g.kmer_map_len(), 1); // AAC
    assert!(g.is_low_quality_graph());

    let mut g = ReadThreadingGraph::new(3, 10);
    g.add_sequence_ref(b"ACGTTGCAAT").unwrap();
    g.build_graph_if_necessary().unwrap();
    assert!(g.non_unique_kmers().is_empty());
    assert!(!g.is_low_quality_graph());
}

#[test]
fn two_reference_sequences_are_an_error() {
    let mut g = ReadThreadingGraph::new(3, 10);
    g.add_sequence_ref(b"ACGTTGCAAT").unwrap();
    g.add_sequence_ref(b"ACGTTGCAAT").unwrap();
    match g.build_graph_if_necessary() {
        Err(HcError::Graph(msg)) => assert!(msg.starts_with("Found two refSources!"), "{msg}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn adding_after_build_is_an_error() {
    let mut g = ReadThreadingGraph::new(3, 10);
    g.add_sequence_ref(b"ACGTTGCAAT").unwrap();
    g.build_graph_if_necessary().unwrap();
    assert!(matches!(
        g.add_read(&read30(b"ACGTTG"), "S1"),
        Err(HcError::Graph(_))
    ));
}

/// The sequence graph: one vertex per kmer vertex in vertex order, a source holding its whole
/// kmer and every other vertex its last base, and the edges in edge order.
#[test]
fn to_sequence_graph_layout() {
    let mut g = ReadThreadingGraph::new(4, 10);
    g.add_sequence_ref(b"ACGTTGCA").unwrap();
    let sg = g.to_sequence_graph().unwrap(); // builds the graph first
    let seqs: Vec<String> = sg
        .vertices()
        .map(|v| sg.vertex(v).sequence_string())
        .collect();
    assert_eq!(seqs, ["ACGT", "T", "G", "C", "A"]);
    assert_eq!(sg.edge_count(), 4);
    assert!(sg
        .edges()
        .all(|e| sg.edge(e).is_ref() && sg.edge(e).multiplicity() == 1));
}
