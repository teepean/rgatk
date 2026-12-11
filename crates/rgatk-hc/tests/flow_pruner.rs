//! `rgatk_hc::graph::adaptive_pruner` against GATK 4.6.2.0's `AdaptiveChainPruner`.
//!
//! `tests/data/flow_pruner.tsv` is written by the `pruner` section of
//! `scripts/oracle/hc-flow-fixtures.jsh`: GATK's real `ReadThreadingGraph`, built as
//! `ReadThreadingAssembler.createGraph` builds it, then `new AdaptiveChainPruner<>(0.001, lod,
//! 9.210340371976184, 100).pruneLowWeightChains(graph)` at lod 3.0 (the mode's) and
//! 2.302585092994046 (GATK's default), each on a freshly built graph. Hand cases (their inputs in
//! the file) cover a clean graph (error rate 0), reference-edge chains, more than 100 variant
//! forks without ties (the variant cap) and seeding from vertices with exactly 2 seedable chains
//! (not seeded) or 3 (seeded); random cases come from `gen_case`, the twin of the script's
//! `prGenCase`, draw for draw.
//!
//! Beyond 100 variants GATK's poll order among equal chains follows the vertices' identity
//! hashes (the design's documented divergence); [`tied_at_cut_off_flags_equal_chains`] checks
//! that rgatk reports that case, which is never compared with GATK.
mod common;

use std::collections::HashMap;

use common::{fixture, Fnv64, XorShift64};
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::graph::adaptive_pruner::{
    chain_queue_cmp, prune_adaptive, AdaptivePruning, ChainKey, PruneOutcome,
};
use rgatk_hc::graph::base_graph::{BaseGraph, GraphEdge, GraphVertex};
use rgatk_hc::graph::digraph::VertexId;
use rgatk_hc::graph::edge::BaseEdge;
use rgatk_hc::graph::read_threading::ReadThreadingGraph;
use rgatk_hc::graph::seq_graph::SeqGraph;
use rgatk_hc::graph::vertex::SeqVertex;
use rgatk_hc::{CigarOp, HcRead};
use rgatk_java::priority_queue::JavaPriorityQueue;

/// The mode's lod and GATK's default (printed 2.302585092994046).
const LODS: [f64; 2] = [3.0, std::f64::consts::LN_10];
const PR_SEED: u64 = 0x9E37_79B9_7F4A_7C15 ^ 0xAC9E;
const ACGT: &[u8] = b"ACGT";

/// The mode's pruner at `lod`.
fn pruning(lod: f64) -> AdaptivePruning {
    AdaptivePruning {
        initial_error_rate: 0.001,
        log_odds_threshold: lod,
        seeding_log_odds_threshold: 9.210340371976184,
        max_unpruned_variants: 100,
    }
}

/// `ArtificialReadUtils.createArtificialRead(bases, quals, "<n>M")`.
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

struct Rd {
    bases: Vec<u8>,
    quals: Vec<u8>,
    sample: &'static str,
}

struct Case {
    k: usize,
    min_bq: u8,
    reference: Vec<u8>,
    reads: Vec<Rd>,
}

// ---------------------------------------------------------------------------------------------
// The graph text of hc-rtg-fixtures.jsh (vertex ids per graph in first-seen order).
// ---------------------------------------------------------------------------------------------

#[derive(Default)]
struct Seen(HashMap<usize, usize>);

impl Seen {
    fn vid(&mut self, v: VertexId, seq: &[u8]) -> String {
        let n = self.0.len();
        match self.0.get(&v.index()) {
            Some(id) => id.to_string(),
            None => {
                self.0.insert(v.index(), n);
                format!("{n}={}", String::from_utf8_lossy(seq))
            }
        }
    }
}

/// (the graph's text, its `V<n> E<m>` summary).
fn graph_text<V: GraphVertex, E: GraphEdge>(
    seen: &mut Seen,
    g: &BaseGraph<V, E>,
) -> (String, String) {
    let vs: Vec<String> = g
        .vertices()
        .map(|v| seen.vid(v, g.vertex(v).sequence()))
        .collect();
    let es: Vec<String> = g
        .edges()
        .map(|e| {
            let x = g.edge(e);
            format!(
                "{}>{}:{}:{}{}",
                seen.0[&g.edge_source(e).index()],
                seen.0[&g.edge_target(e).index()],
                x.multiplicity(),
                x.pruning_multiplicity(),
                if x.is_ref() { "r" } else { "" }
            )
        })
        .collect();
    (
        format!(
            "V{}:{} E{}:{}",
            vs.len(),
            vs.join(","),
            es.len(),
            es.join(",")
        ),
        format!("V{} E{}", vs.len(), es.len()),
    )
}

/// The script's `prRun`: (text, summary, the outcome at each lod).
fn run_case(c: &Case) -> (String, String, Vec<PruneOutcome>) {
    let head = format!("k{} q{}", c.k, c.min_bq);
    let (mut text, mut summary) = (head.clone(), head);
    let mut outcomes = Vec::new();
    for (li, &lod) in LODS.iter().enumerate() {
        let mut seen = Seen::default();
        let mut g = ReadThreadingGraph::with_options(c.k, c.min_bq, 1, -1);
        g.set_threading_start_only_at_existing_vertex(false);
        g.add_sequence_ref(&c.reference).unwrap();
        for r in &c.reads {
            g.add_read(&art_read(&r.bases, &r.quals), r.sample).unwrap();
        }
        g.build_graph_if_necessary().unwrap();
        let (built, built_summary) = graph_text(&mut seen, &g);
        if li == 0 {
            text.push_str(&format!(" | B {built}"));
            summary.push_str(&format!(" | B {built_summary}"));
        }
        let (after, after_summary) = match prune_adaptive(&mut g, &pruning(lod)) {
            Ok(o) => {
                outcomes.push(o);
                graph_text(&mut seen, &g)
            }
            Err(e) => {
                outcomes.push(PruneOutcome::default());
                (format!("EXC {e}"), format!("EXC {e}"))
            }
        };
        text.push_str(&format!(" | P{li} {after}"));
        summary.push_str(&format!(" | P{li} {after_summary}"));
    }
    (text, summary, outcomes)
}

fn fnv(s: &str) -> u64 {
    let mut h = Fnv64::new();
    h.bytes(s.as_bytes());
    h.finish()
}

// ---------------------------------------------------------------------------------------------
// The twin of prGenCase.
// ---------------------------------------------------------------------------------------------

fn rnd(g: &mut XorShift64, n: usize) -> usize {
    ((g.next_u64() >> 1) % n as u64) as usize
}

fn random_bases(g: &mut XorShift64, n: usize) -> Vec<u8> {
    (0..n).map(|_| ACGT[rnd(g, 4)]).collect()
}

fn gen_case(g: &mut XorShift64) -> Case {
    let k = if rnd(g, 2) == 0 { 10 } else { 25 };
    let min_bq = if rnd(g, 4) == 0 { 10 } else { 0 };
    let ref_len = k + 40 + rnd(g, 160);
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
    let n_reads = 5 + rnd(g, 80);
    let mut reads = Vec::new();
    for _ in 0..n_reads {
        let h = if rnd(g, 3) == 0 {
            &reference
        } else {
            let i = rnd(g, haps.len());
            &haps[i]
        };
        let len = (20 + rnd(g, 80)).min(h.len());
        let start = rnd(g, h.len() - len + 1);
        let mut b = h[start..start + len].to_vec();
        let mut q = vec![0u8; len];
        for i in 0..len {
            let x = rnd(g, 100);
            if x == 0 {
                b[i] = b'N';
            } else if x < 4 {
                b[i] = ACGT[rnd(g, 4)];
            }
            let qq = rnd(g, 40);
            q[i] = if qq < 3 {
                rnd(g, 5) as u8
            } else if qq < 6 {
                10 + rnd(g, 10) as u8
            } else {
                30 + rnd(g, 10) as u8
            };
        }
        let sample = if rnd(g, 5) == 0 { "S2" } else { "S1" };
        let copies = if rnd(g, 4) == 0 { 2 } else { 1 };
        for _ in 0..copies {
            reads.push(Rd {
                bases: b.clone(),
                quals: q.clone(),
                sample,
            });
        }
    }
    Case {
        k,
        min_bq,
        reference,
        reads,
    }
}

// ---------------------------------------------------------------------------------------------
// The hand cases of the fixture.
// ---------------------------------------------------------------------------------------------

struct Hand {
    name: String,
    k: usize,
    min_bq: u8,
    reference: Vec<u8>,
    haps: Vec<Vec<u8>>,
    /// (hap, len, step, offset, copies, qual)
    tiles: Vec<[usize; 6]>,
}

impl Hand {
    /// The script's `prHandCase`.
    fn case(&self) -> Case {
        let mut reads = Vec::new();
        for t in &self.tiles {
            let s = if t[0] == 0 {
                &self.reference
            } else {
                &self.haps[t[0] - 1]
            };
            let mut start = t[3];
            while start + t[1] <= s.len() {
                for _ in 0..t[4] {
                    reads.push(Rd {
                        bases: s[start..start + t[1]].to_vec(),
                        quals: vec![t[5] as u8; t[1]],
                        sample: "S1",
                    });
                }
                start += t[2];
            }
        }
        Case {
            k: self.k,
            min_bq: self.min_bq,
            reference: self.reference.clone(),
            reads,
        }
    }
}

#[test]
fn adaptive_pruner_matches_gatk() {
    let text = fixture("flow_pruner.tsv");
    let mut hand: Option<Hand> = None;
    let mut hand_outcomes: HashMap<String, Vec<PruneOutcome>> = HashMap::new();
    let mut g = XorShift64::new(PR_SEED);
    let mut random: Vec<(String, Vec<PruneOutcome>)> = Vec::new();
    let mut total = Fnv64::new();
    let mut failures = Vec::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "hand" => {
                hand = Some(Hand {
                    name: f[1].to_string(),
                    k: f[2].parse().unwrap(),
                    min_bq: f[3].parse().unwrap(),
                    reference: f[4].as_bytes().to_vec(),
                    haps: Vec::new(),
                    tiles: Vec::new(),
                })
            }
            "hap" => {
                let h = hand.as_mut().unwrap();
                assert_eq!(f[2].parse::<usize>().unwrap(), h.haps.len() + 1);
                h.haps.push(f[3].as_bytes().to_vec());
            }
            "tile" => {
                let mut t = [0usize; 6];
                for (i, x) in f[2..8].iter().enumerate() {
                    t[i] = x.parse().unwrap();
                }
                hand.as_mut().unwrap().tiles.push(t);
            }
            "out" | "outd" => {
                let h = hand.take().unwrap();
                assert_eq!(h.name, f[1]);
                let (got, summary, outcomes) = run_case(&h.case());
                let ok = if f[0] == "out" {
                    got == f[2]
                } else {
                    format!("{:016x}", fnv(&got)) == f[2] && summary == f[3]
                };
                if !ok {
                    let want = if f[0] == "out" { f[2] } else { f[3] };
                    failures.push(format!("{}: GATK {want}\n  rgatk {summary}", h.name));
                }
                hand_outcomes.insert(h.name, outcomes);
            }
            "rand" | "digest" => {
                let i: usize = f[1].parse().unwrap();
                if f[0] == "digest" {
                    assert_eq!(i, random.len(), "digest order");
                    let (got, summary, outcomes) = run_case(&gen_case(&mut g));
                    total.bytes(got.as_bytes());
                    total.bytes(b"\n");
                    if format!("{:016x}", fnv(&got)) != f[2] {
                        failures.push(format!("random case {i}: digest differs ({summary})"));
                    }
                    random.push((got, outcomes));
                }
            }
            "total" => {
                assert_eq!(f[1].parse::<usize>().unwrap(), random.len());
                if format!("{:016x}", total.finish()) != f[2] {
                    failures.push("random cases: total digest differs".to_string());
                }
            }
            other => panic!("flow_pruner.tsv: unknown row {other}"),
        }
    }
    // The explicit random texts (checked after the digests, which regenerate the cases).
    for line in text.lines().filter(|l| l.starts_with("rand\t")) {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        if random[i].0 != f[2] {
            failures.push(format!("random case {i}: text differs"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert_eq!(random.len(), 1500);
    assert_eq!(hand_outcomes.len(), 11);

    // The variant cap: the over-100 graphs reach it at both lods, with no tied chains; the other
    // hand cases stay under it.
    let cut = PruneOutcome {
        cut_off: true,
        tied_at_cut_off: false,
    };
    for (name, outcomes) in &hand_outcomes {
        let want = if name.starts_with("over_100") {
            cut
        } else {
            PruneOutcome::default()
        };
        assert_eq!(outcomes, &vec![want; 2], "{name}");
    }
    let random_cut = random
        .iter()
        .filter(|(_, o)| o.iter().any(|o| o.cut_off))
        .count();
    eprintln!("random cases reaching the variant cap: {random_cut}");
}

/// The queue's order: higher score first by `Double.compare` on the negated score, then the first
/// vertex's sequence and the chain's bases by `BASES_COMPARATOR`. A source's left side and a
/// sink's right side score the literal 0.0 (key −0.0), which `Double.compare` puts before an LLR
/// of −0.0 (key +0.0); `==` would call them equal and let the sequences decide.
#[test]
fn queue_orders_negative_zero_first() {
    let key = |score: f64, first: &'static [u8], bases: &'static [u8]| ChainKey {
        score,
        first_vertex_sequence: first,
        bases,
    };
    let entries = [
        ("negative zero", key(-0.0, b"AAAA", b"AAAAC")),
        ("source", key(0.0, b"GGGG", b"GGGGT")),
        ("sink", key(0.0, b"AAAA", b"AAAAT")),
        ("tiny", key(f64::MIN_POSITIVE, b"TTTT", b"TTTTA")),
        ("seed", key(f64::INFINITY, b"TTTT", b"TTTTT")),
        ("negative", key(-1.0, b"AAAA", b"AAAAA")),
    ];
    let mut q =
        JavaPriorityQueue::new(|a: &(&str, ChainKey<'static>), b| chain_queue_cmp(&a.1, &b.1));
    for e in entries {
        q.add(e);
    }
    let order: Vec<&str> = std::iter::from_fn(|| q.poll().map(|e| e.0)).collect();
    assert_eq!(
        order,
        [
            "seed",
            "tiny",
            "sink",
            "source",
            "negative zero",
            "negative"
        ]
    );
    // Equal scores and first vertices: the chain's bases decide (signed bytes, then length).
    let a = key(2.0, b"ACGT", b"ACGTA");
    let b = key(2.0, b"ACGT", b"ACGTAA");
    assert_eq!(chain_queue_cmp(&a, &b), std::cmp::Ordering::Less);
    assert_eq!(chain_queue_cmp(&a, &a), std::cmp::Ordering::Equal);
}

/// A hand-built sequence graph of `forks` balanced bubbles whose chains all read the same: past
/// 100 variants, equal chains are queued at the cut-off, which GATK polls in identity-hash
/// order. Below the cap the same ties change nothing and are not reported.
fn bubbles(forks: usize) -> SeqGraph {
    let mut g = SeqGraph::new(1);
    let source = g.add_vertex(SeqVertex::new(b"T".to_vec()));
    let mut fork = g.add_vertex(SeqVertex::new(b"C".to_vec()));
    g.add_edge(source, fork, BaseEdge::new(true, 60));
    for _ in 0..forks {
        let a = g.add_vertex(SeqVertex::new(b"A".to_vec()));
        let b = g.add_vertex(SeqVertex::new(b"G".to_vec()));
        let join = g.add_vertex(SeqVertex::new(b"C".to_vec()));
        g.add_edge(fork, a, BaseEdge::new(true, 30));
        g.add_edge(a, join, BaseEdge::new(true, 30));
        g.add_edge(fork, b, BaseEdge::new(false, 30));
        g.add_edge(b, join, BaseEdge::new(false, 30));
        fork = join;
    }
    let sink = g.add_vertex(SeqVertex::new(b"T".to_vec()));
    g.add_edge(fork, sink, BaseEdge::new(true, 60));
    g
}

#[test]
fn tied_at_cut_off_flags_equal_chains() {
    let mut over = bubbles(120);
    let o = prune_adaptive(&mut over, &pruning(3.0)).unwrap();
    assert_eq!(
        o,
        PruneOutcome {
            cut_off: true,
            tied_at_cut_off: true
        }
    );
    let mut under = bubbles(60);
    let edges = under.edge_count();
    let o = prune_adaptive(&mut under, &pruning(3.0)).unwrap();
    assert_eq!(o, PruneOutcome::default());
    assert_eq!(
        under.edge_count(),
        edges,
        "balanced bubbles under the cap are kept"
    );
}
