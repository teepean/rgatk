//! Calling (`GenotypingEngine.calculateGenotypes`, allele subsetting, genotype calls, the
//! upstream-deletion queue and the ordered output stage) against GATK 4.6.2.0
//! (`scripts/oracle/hc-calling-fixtures.jsh`):
//!
//! - a synthetic stream of 20,000 sites (twin generator below) through the AF calculator,
//!   `calculateMostLikelyAlleles`, `subsetAlleles` (both assignment methods) and the output stage
//!   (`calculateGenotypes` on one engine for the whole stream, the reverse trim, the queue after
//!   every site): `calling_syn_values.tsv` explicit for 300 sites, `calling_syn_digests.tsv` per
//!   1,000 and in total;
//! - hand streams (`calling_hand.tsv`, inputs and GATK's outputs): spanning deletions across
//!   regions and contigs, 7 alternates, GT ties, no-calls, reverse trimming, 51 alleles;
//! - end to end: the first 2,000 generated regions of `tests/common/asmgen.rs` through the region
//!   stage (the pipeline of `tests/genotyping.rs`, then [`finish_events_with`]) and
//!   [`OutputStage::emit_region_with`], one stage per ploidy for the run (`calling_regions.tsv`,
//!   `calling_region_digests.tsv`).
//! - GVCF mode (the GVCF section of `scripts/oracle/hc-genotyping-fixtures.jsh`): GATK's merged
//!   alleles and PLs of the GVCF hand events through [`calculate_genotypes_vc`] with
//!   [`CallingMode::Gvcf`] (call and queue), and the first 200 generated regions in GVCF mode
//!   through both stages (finals with AD, queue).
//!
//! The hand streams and the end-to-end regions run both stages with an identity annotator: the
//! calls it sees are `calculateGenotypes`' (an event without `*` in the region stage with no
//! queue, a `*` event in the ordered stage with the live one).

mod common;

use std::collections::HashMap;
use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, write_fasta, N_CASES};
use common::{fixture, Fnv64, XorShift64};
use rgatk_hc::af_calculator;
use rgatk_hc::annotate::depth::annotate_genotype;
use rgatk_hc::call_region::{finish_events_with, QdValue};
use rgatk_hc::calling::{
    calculate_genotypes_vc, calculate_most_likely_alleles, gq_log10_from_likelihoods,
    make_genotype_call, passes_call_threshold, reverse_trim_alleles, subset_alleles, CallingMode,
    GenotypeAssignmentMethod,
};
use rgatk_hc::clipping::{set_deletion_base_qualities, set_insertion_base_qualities};
use rgatk_hc::gatk_math::gls_from_pls;
use rgatk_hc::genotype_counts::{allele_counts_to_index, genotype_count, GenotypeAlleleCounts};
use rgatk_hc::genotyping::{
    genotype_region_events, genotype_region_events_in_order, EventCall, MAX_GENOTYPE_COUNT,
};
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::output_stage::{DeletionLoc, OutputStage, UpstreamDeletions};
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_likelihood_engine::compute_read_likelihoods;
use rgatk_hc::realign::realign_reads_to_best_haplotype;
use rgatk_hc::region_assembly::assemble_region;
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::{AssemblyRegion, HcError};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn hex64(v: u64) -> String {
    format!("{v:016x}")
}

fn bits(d: f64) -> String {
    hex64(common::java_bits(d))
}

fn join<T: ToString>(v: &[T], sep: &str) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(sep)
}

/// An allele from its `toString` text (`ACG*` = reference `ACG`, `*` = the spanning deletion).
fn parse_allele(s: &str) -> Allele {
    if s == "*" {
        Allele::span_del()
    } else if let Some(b) = s.strip_suffix('*') {
        Allele::create(b.as_bytes(), true).unwrap()
    } else {
        Allele::create(s.as_bytes(), false).unwrap()
    }
}

fn gt_text(g: &Genotype) -> String {
    g.alleles
        .iter()
        .map(|a| a.map_or(".".to_string(), |i| i.to_string()))
        .collect::<Vec<_>>()
        .join("/")
}

fn gq_text(g: &Genotype) -> String {
    g.gq.map_or("-".to_string(), |q| q.to_string())
}

fn pl_text(g: &Genotype) -> String {
    g.pl.as_ref().map_or("-".to_string(), |p| join(p, ","))
}

/// The jsh's VC TEXT.
fn vc_text(vc: Option<&VariantContext>) -> String {
    let Some(vc) = vc else {
        return "N".into();
    };
    let g = vc.genotype.as_ref().unwrap();
    assert!(g.ad.is_none() && g.dp.is_none());
    let info = if vc.info.is_empty() {
        "-".to_string()
    } else {
        vc.info
            .iter()
            .map(|(k, v)| {
                let v = match v {
                    InfoValue::IntList(l) => format!("i{}", join(l, ",")),
                    InfoValue::DoubleList(l) => format!(
                        "d{}",
                        l.iter().map(|&d| bits(d)).collect::<Vec<_>>().join(",")
                    ),
                    other => panic!("info value {other:?}"),
                };
                format!("{k}={v}")
            })
            .collect::<Vec<_>>()
            .join(";")
    };
    let filters = match &vc.filters {
        None => ".".to_string(),
        Some(f) if f.is_empty() => "PASS".to_string(),
        Some(f) => f.join(";"),
    };
    format!(
        "{} {} {} {} {} {} {} {} {} {}",
        vc.contig,
        vc.start,
        vc.end,
        join(&vc.alleles, ","),
        vc.qual.map_or("-".to_string(), bits),
        gt_text(g),
        gq_text(g),
        pl_text(g),
        info,
        filters
    )
}

fn queue_text(d: &UpstreamDeletions) -> String {
    let mut s = d.len().to_string();
    for l in d.entries() {
        s.push_str(&format!(" {}:{}-{}", l.contig, l.start, l.end));
    }
    s
}

/// An event as the region stage would hand it over, without reads.
fn event_call(
    contig: usize,
    start: i32,
    alleles: Vec<Allele>,
    pls: Vec<i32>,
    before: usize,
) -> EventCall {
    let end = start + alleles[0].length() as i32 - 1;
    let merged = VariantContext::new(contig, start, end, alleles.clone()).unwrap();
    EventCall {
        loc: start,
        merged,
        merged_allele_count_before_trimming: before,
        allele_mapper: Vec::new(),
        relevant_overlap: (start - 2, end + 2),
        gls: gls_from_pls(&pls),
        pls,
        read_likelihoods: AlleleLikelihoods::new(
            alleles,
            Some(0),
            Vec::<Arc<rgatk_hc::HcRead>>::new(),
        ),
        overlapping_filtered_reads: Vec::new(),
        mode: CallingMode::Normal,
    }
}

/// Runs one region through both stages with an identity annotator (no QD, so no draw); returns
/// the calls the annotator saw (keyed by event position) and the final records.
fn run_region(
    stage: &mut OutputStage,
    calls: Vec<EventCall>,
    ploidy: usize,
) -> (HashMap<i32, String>, Vec<VariantContext>) {
    let mut seen: HashMap<i32, String> = HashMap::new();
    let mut identity =
        |vc: VariantContext, ev: &EventCall| -> Result<(VariantContext, QdValue), HcError> {
            assert_eq!(vc.start, ev.loc);
            seen.insert(ev.loc, vc_text(Some(&vc)));
            Ok((vc, QdValue::None))
        };
    let pending = finish_events_with(calls, ploidy, &mut identity).unwrap();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let finals = stage
        .emit_region_with(pending, ploidy, &mut identity, &mut rng)
        .unwrap();
    assert_eq!(rng, JavaRandom::new(GATK_RANDOM_SEED));
    (seen, finals)
}

// ---- the synthetic stream ----------------------------------------------------------------------

const N_SYN: usize = 20_000;
const N_SYN_EXPLICIT: usize = 300;
const SYN_CHUNK: usize = 1000;
const CSEED: u64 = 0x9E37_79B9_7F4A_7C15 ^ 0xCA11;
const BASES: &[u8] = b"ACGT";
const SCALES: [usize; 4] = [20, 60, 300, 3000];

fn rnd(g: &mut XorShift64, n: usize) -> usize {
    ((g.next_u64() >> 1) % n as u64) as usize
}

struct Syn {
    ploidy: usize,
    contig: usize,
    pos: i32,
    alleles: Vec<Allele>,
    pl: Vec<i32>,
    k: usize,
    keep: Vec<usize>,
}

/// The twin of the jsh's `synthetic()` generator.
fn gen_syn() -> Vec<Syn> {
    let mut g = XorShift64::new(CSEED);
    let (mut contig, mut pos) = (0usize, 1000i32);
    let mut out = Vec::with_capacity(N_SYN);
    for _ in 0..N_SYN {
        if rnd(&mut g, 150) == 0 {
            contig += 1;
            pos = 1000 + rnd(&mut g, 50) as i32;
        } else {
            pos += 1 + if rnd(&mut g, 3) == 0 {
                rnd(&mut g, 3) as i32
            } else {
                0
            };
        }
        let ploidy = 1 + rnd(&mut g, 2);
        let l = 1 + rnd(&mut g, 5);
        let reference: Vec<u8> = (0..l).map(|_| BASES[rnd(&mut g, 4)]).collect();
        let na = 2 + rnd(&mut g, 8);
        let star = rnd(&mut g, 4) == 0;
        let want_alts = na - 1 - usize::from(star);
        let mut alts: Vec<Vec<u8>> = Vec::new();
        let mut t = 0;
        while t < 60 && alts.len() < want_alts {
            t += 1;
            let kind = rnd(&mut g, 4);
            let a: Vec<u8> = if kind == 0 {
                let p = rnd(&mut g, l);
                let b = BASES[rnd(&mut g, 4)];
                let mut a = reference.clone();
                a[p] = b;
                a
            } else if kind <= 2 {
                if l == 1 {
                    continue;
                }
                let k = 1 + rnd(&mut g, l - 1);
                let mut a = vec![reference[0]];
                a.extend_from_slice(&reference[1 + k..]);
                a
            } else {
                let n = 1 + rnd(&mut g, 3);
                let mut a = vec![reference[0]];
                for _ in 0..n {
                    a.push(BASES[rnd(&mut g, 4)]);
                }
                a.extend_from_slice(&reference[1..]);
                a
            };
            if a == reference || alts.contains(&a) {
                continue;
            }
            alts.push(a);
        }
        if star {
            let at = rnd(&mut g, alts.len() + 1);
            alts.insert(at, b"*".to_vec());
        }
        let n_alleles = 1 + alts.len();
        let gc = genotype_count(ploidy, n_alleles).unwrap();
        let mut pl = vec![0i32; gc];
        let mode = rnd(&mut g, 10);
        if mode == 0 {
        } else if mode <= 4 {
            let best = if rnd(&mut g, 3) == 0 {
                0
            } else {
                rnd(&mut g, gc)
            };
            let scale = SCALES[rnd(&mut g, 4)];
            for p in pl.iter_mut() {
                *p = rnd(&mut g, scale + 1) as i32;
            }
            pl[best] = 0;
            if rnd(&mut g, 6) == 0 {
                let i = rnd(&mut g, gc);
                pl[i] = 0;
            }
        } else {
            let t = if rnd(&mut g, 3) == 0 {
                0
            } else {
                rnd(&mut g, gc)
            };
            let depth = 1 + rnd(&mut g, 40);
            let tg = GenotypeAlleleCounts::from_index(ploidy, t).unwrap();
            for gac in GenotypeAlleleCounts::iterate(ploidy, n_alleles).unwrap() {
                let shared: usize = (0..n_alleles)
                    .map(|a| gac.allele_count_for(a).min(tg.allele_count_for(a)))
                    .sum();
                pl[gac.index()] = ((ploidy - shared) * depth * 3 + rnd(&mut g, 1 + depth)) as i32;
            }
            let min = *pl.iter().min().unwrap();
            for p in pl.iter_mut() {
                *p -= min;
            }
        }
        let k = 1 + rnd(&mut g, n_alleles - 1);
        let mut keep = vec![0usize];
        for a in 1..n_alleles {
            if rnd(&mut g, 2) == 0 {
                keep.push(a);
            }
        }
        if keep.len() == 1 {
            keep.push(1 + rnd(&mut g, n_alleles - 1));
        }
        let mut alleles = vec![Allele::create(&reference, true).unwrap()];
        for a in &alts {
            alleles.push(Allele::create(a, false).unwrap());
        }
        out.push(Syn {
            ploidy,
            contig,
            pos,
            alleles,
            pl,
            k,
            keep,
        });
    }
    out
}

fn syn_texts() -> Vec<String> {
    let mut stage = OutputStage::new();
    let mut texts = Vec::with_capacity(N_SYN);
    for s in gen_syn() {
        let n = s.alleles.len();
        let mut t = format!(
            "{} {} {} {} P {}",
            s.ploidy,
            s.contig,
            s.pos,
            join(&s.alleles, ","),
            join(&s.pl, ",")
        );
        t.push_str(" | AF ");
        match af_calculator::calculate(&gls_from_pls(&s.pl), &s.alleles, s.ploidy) {
            Ok(r) => t.push_str(&format!(
                "{} {} {}",
                bits(r.log10_p_no_variant),
                r.log10_p_absent_per_alt
                    .iter()
                    .map(|&d| bits(d))
                    .collect::<Vec<_>>()
                    .join(","),
                join(&r.mle_counts, ",")
            )),
            Err(e) => t.push_str(&format!("X {e}")),
        }
        t.push_str(&format!(" | ML {} ", s.k));
        match calculate_most_likely_alleles(n, &s.pl, s.ploidy, s.k) {
            Ok(ml) => t.push_str(&join(&ml, ",")),
            Err(e) => t.push_str(&format!("X {e}")),
        }
        let keep: Vec<Allele> = s.keep.iter().map(|&i| s.alleles[i].clone()).collect();
        t.push_str(&format!(" | S {}", join(&s.keep, ",")));
        let g = Genotype::no_call(s.ploidy, Some(s.pl.clone()));
        for m in [
            GenotypeAssignmentMethod::UsePlsToAssign,
            GenotypeAssignmentMethod::BestMatchToOriginal,
        ] {
            match subset_alleles(&g, s.ploidy, &s.alleles, &keep, m) {
                Ok(sg) => t.push_str(&format!(
                    " {} {} {}",
                    gt_text(&sg),
                    gq_text(&sg),
                    pl_text(&sg)
                )),
                Err(e) => t.push_str(&format!(" X {e}")),
            }
        }
        let ev = event_call(s.contig, s.pos, s.alleles.clone(), s.pl.clone(), n);
        let (seen, finals) = run_region(&mut stage, vec![ev], s.ploidy);
        let call = seen.get(&s.pos).cloned().unwrap_or_else(|| "N".into());
        let fin = vc_text(finals.first());
        t.push_str(&format!(
            " | C {call} | F {fin} | Q {}",
            queue_text(&stage.deletions)
        ));
        texts.push(t);
    }
    texts
}

fn first_difference(i: &str, want: &str, got: &str, sep: char) {
    if want != got {
        let w: Vec<&str> = want.split(sep).collect();
        let g: Vec<&str> = got.split(sep).collect();
        let at = (0..w.len().max(g.len())).find(|&p| w.get(p) != g.get(p));
        panic!(
            "case {i}: first difference at token {at:?}: want {:?} got {:?}\nwant {want}\ngot  {got}",
            at.and_then(|p| w.get(p)),
            at.and_then(|p| g.get(p))
        );
    }
}

#[test]
fn synthetic_stream_matches_gatk() {
    let texts = syn_texts();
    let mut explicit = 0;
    for line in fixture("calling_syn_values.tsv").lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        first_difference(f[1], f[2], &texts[i], ' ');
        explicit += 1;
    }
    assert_eq!(explicit, N_SYN_EXPLICIT);
    let mut chunks = 0;
    for line in fixture("calling_syn_digests.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_SYN);
            let mut total = Fnv64::new();
            for t in &texts {
                total.bytes(t.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(hex64(total.finish()), f[2], "total digest");
            continue;
        }
        let from: usize = f[1].parse().unwrap();
        let mut d = Fnv64::new();
        for t in &texts[from..from + SYN_CHUNK] {
            d.bytes(t.as_bytes());
            d.bytes(b"\n");
        }
        assert_eq!(hex64(d.finish()), f[2], "chunk from {from}");
        chunks += 1;
    }
    assert_eq!(chunks, N_SYN / SYN_CHUNK);

    // GATK's counts printed by the jsh: 5,466 calls, 2,877 reverse-trimmed, 12 keeping '*';
    // 5,063 sites with '*', 5,014 with 7+ alternates
    let call_of = |t: &String| {
        t.split(" | C ")
            .nth(1)
            .unwrap()
            .split(" | F ")
            .next()
            .unwrap()
            .to_string()
    };
    let calls: Vec<&String> = texts.iter().filter(|t| call_of(t) != "N").collect();
    assert_eq!(calls.len(), 5466);
    let trimmed = calls
        .iter()
        .filter(|t| {
            call_of(t)
                != t.split(" | F ")
                    .nth(1)
                    .unwrap()
                    .split(" | Q ")
                    .next()
                    .unwrap()
        })
        .count();
    assert_eq!(trimmed, 2877);
    assert_eq!(
        calls
            .iter()
            .filter(|t| call_of(t).split(' ').nth(3).unwrap().contains(",*"))
            .count(),
        12
    );
}

// ---- hand streams --------------------------------------------------------------------------------

struct HandEvent {
    region: usize,
    call: EventCall,
    ploidy: usize,
    want_call: String,
    want_final: String,
}

struct HandStream {
    id: String,
    events: Vec<HandEvent>,
    queues: Vec<(usize, String)>,
}

fn hand_streams() -> Vec<HandStream> {
    let mut out: Vec<HandStream> = Vec::new();
    for line in fixture("calling_hand.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if out.last().map(|s| s.id != f[1]).unwrap_or(true) {
            out.push(HandStream {
                id: f[1].into(),
                events: Vec::new(),
                queues: Vec::new(),
            });
        }
        let s = out.last_mut().unwrap();
        let region: usize = f[2].parse().unwrap();
        match f[0] {
            "ev" => {
                let alleles: Vec<Allele> = f[7].split(',').map(parse_allele).collect();
                let pls: Vec<i32> = f[8].split(',').map(|p| p.parse().unwrap()).collect();
                s.events.push(HandEvent {
                    region,
                    call: event_call(
                        f[3].parse().unwrap(),
                        f[4].parse().unwrap(),
                        alleles,
                        pls,
                        f[6].parse().unwrap(),
                    ),
                    ploidy: f[5].parse().unwrap(),
                    want_call: String::new(),
                    want_final: String::new(),
                });
            }
            "call" => s.events.last_mut().unwrap().want_call = f[3].into(),
            "final" => s.events.last_mut().unwrap().want_final = f[3].into(),
            "queue" => s.queues.push((region, f[3].into())),
            other => panic!("unknown row {other}"),
        }
    }
    out
}

/// Runs a hand stream on a fresh stage; per region the calls seen, the finals and the queue.
#[allow(clippy::type_complexity)]
fn run_hand(
    s: HandStream,
) -> (
    Vec<String>,
    Vec<String>,
    Vec<String>,
    Vec<(String, String)>,
    Vec<String>,
) {
    let mut stage = OutputStage::new();
    let mut want_calls = Vec::new();
    let mut want_finals = Vec::new();
    let mut got_calls = Vec::new();
    let mut got_finals = Vec::new();
    let mut queues = Vec::new();
    let mut events = s.events.into_iter().peekable();
    let mut region = 0;
    while events.peek().is_some() {
        let mut calls = Vec::new();
        let mut ploidy = 0;
        while let Some(e) = events.next_if(|e| e.region == region) {
            want_calls.push(e.want_call.clone());
            if e.want_final != "N" {
                want_finals.push(e.want_final.clone());
            }
            ploidy = e.ploidy;
            calls.push(e.call);
        }
        let locs: Vec<i32> = calls.iter().map(|c| c.loc).collect();
        let (seen, finals) = run_region(&mut stage, calls, ploidy);
        for l in locs {
            got_calls.push(seen.get(&l).cloned().unwrap_or_else(|| "N".into()));
        }
        got_finals.extend(finals.iter().map(|v| vc_text(Some(v))));
        let want_q = s
            .queues
            .iter()
            .find(|(r, _)| *r == region)
            .map(|(_, q)| q.clone())
            .unwrap();
        queues.push((want_q, queue_text(&stage.deletions)));
        region += 1;
    }
    (want_calls, got_calls, want_finals, queues, got_finals)
}

#[test]
fn hand_streams_match_gatk() {
    let streams = hand_streams();
    let ids: Vec<String> = streams.iter().map(|s| s.id.clone()).collect();
    assert_eq!(
        ids,
        ["keep", "drop", "trim", "contig", "stardel", "alts7", "gt", "many"]
    );
    for s in streams {
        let id = s.id.clone();
        let (want_calls, got_calls, want_finals, queues, got_finals) = run_hand(s);
        assert_eq!(got_calls, want_calls, "{id}: calls");
        assert_eq!(got_finals, want_finals, "{id}: finals");
        for (w, g) in queues {
            assert_eq!(g, w, "{id}: queue");
        }
    }
}

/// The finals of one hand stream, by its id.
fn hand_finals(id: &str) -> Vec<VariantContext> {
    let s = hand_streams().into_iter().find(|s| s.id == id).unwrap();
    let mut stage = OutputStage::new();
    let mut out = Vec::new();
    let mut events = s.events.into_iter().peekable();
    let mut region = 0;
    while events.peek().is_some() {
        let mut calls = Vec::new();
        let mut ploidy = 0;
        while let Some(e) = events.next_if(|e| e.region == region) {
            ploidy = e.ploidy;
            calls.push(e.call);
        }
        out.extend(run_region(&mut stage, calls, ploidy).1);
        region += 1;
    }
    out
}

fn alleles_text(vc: &VariantContext) -> String {
    join(&vc.alleles, ",")
}

#[test]
fn hand_stream_details() {
    // a deletion emitted in one region covers the '*' of the next: '*' kept; a covered '*' that is
    // its site's only alternate gives no record
    let keep = hand_finals("keep");
    assert_eq!(keep.len(), 2);
    assert_eq!(alleles_text(&keep[1]), "T*,*,C");
    assert_eq!(gt_text(keep[1].genotype.as_ref().unwrap()), "1/2");

    // the covering deletion is not emitted: '*' dropped, the SNP kept with a no-call (the subset
    // GLs tie at hom-ref); the '*'-only site vanishes
    let drop = hand_finals("drop");
    assert_eq!(drop.len(), 1);
    assert_eq!(alleles_text(&drop[0]), "T*,C");
    assert_eq!(gt_text(drop[0].genotype.as_ref().unwrap()), "./.");

    // a dropped '*' and the genotype-count cut make the call reverse trimmed
    let trim = hand_finals("trim");
    assert_eq!(
        trim.iter()
            .map(|v| format!("{} {} {}", v.start, v.end, alleles_text(v)))
            .collect::<Vec<_>>(),
        ["200 200 C*,T", "300 301 GA*,G"]
    );

    // the contig change: the '*' on contig 2 is not covered by contig 1's deletion
    let contig = hand_finals("contig");
    assert_eq!(alleles_text(&contig[1]), "T*,C");

    // 7 alternates are cut to the 6 most likely before the AF calculation; then only plausible
    // alternates are output
    let alts7 = hand_finals("alts7");
    assert_eq!(alleles_text(&alts7[0]), "A*,AG,ATT");
    assert_eq!(alleles_text(&alts7[1]), "A*,AT");

    // GT argmax tie (0/1 and 1/1): the first genotype, GQ 0
    let gt = hand_finals("gt");
    let g0 = gt[0].genotype.as_ref().unwrap();
    assert_eq!((gt_text(g0), g0.gq), ("0/1".to_string(), Some(0)));
    assert_eq!(gt_text(gt[1].genotype.as_ref().unwrap()), "./.");
    assert_eq!(gt_text(gt[2].genotype.as_ref().unwrap()), "1");

    // 51 alleles: cannotBeGenotyped
    assert!(hand_finals("many").is_empty());
}

#[test]
fn deletion_queue_rules() {
    let mut q = UpstreamDeletions::new();
    let del = |contig, start, alleles: &[&str]| {
        VariantContext::new(
            contig,
            start,
            start + alleles[0].len() as i32 - 2,
            alleles.iter().map(|a| parse_allele(a)).collect(),
        )
        .unwrap()
    };
    // ACTG -> A at 100 covers 101..=103, not 100 itself
    let vc = del(1, 100, &["ACTG*", "A"]);
    q.record_deletions(&vc, &vc.alleles);
    assert_eq!(
        q.entries(),
        [DeletionLoc {
            contig: 1,
            start: 100,
            end: 103
        }]
    );
    assert!(!q.is_vc_covered_by_deletion(1, 100));
    assert!(q.is_vc_covered_by_deletion(1, 101));
    assert!(q.is_vc_covered_by_deletion(1, 103));
    assert!(!q.is_vc_covered_by_deletion(1, 104));
    assert!(!q.is_vc_covered_by_deletion(2, 101));
    // recording a site after the deletion's end culls it
    let snp = del(1, 104, &["A*", "C"]);
    q.record_deletions(&snp, &snp.alleles);
    assert!(q.is_empty());
    // a contig change culls everything ahead of the new site's contig
    q.record_deletions(&vc, &vc.alleles);
    let other = del(2, 50, &["G*", "T"]);
    q.record_deletions(&other, &other.alleles);
    assert!(q.is_empty());
    // '*' at a 3-base reference is a 2-base "deletion"
    let star = del(1, 10, &["ACG*", "*"]);
    q.record_deletions(&star, &star.alleles);
    assert_eq!(
        q.entries(),
        [DeletionLoc {
            contig: 1,
            start: 10,
            end: 12
        }]
    );
    q.clear();
    assert!(q.is_empty());
}

#[test]
fn qual_threshold_is_inclusive() {
    assert!(passes_call_threshold(30.0));
    assert!(!passes_call_threshold(29.999_999_999_999_996));
    assert!(passes_call_threshold(30.000_000_000_000_004));
    assert!(!passes_call_threshold(f64::NAN));
}

#[test]
fn genotype_calls() {
    let alleles: Vec<Allele> = ["A*", "C", "G"].iter().map(|a| parse_allele(a)).collect();
    let original = Genotype::no_call(2, Some(vec![0, 0, 0, 0, 0, 0]));
    // argmax tie at hom-ref: no-call, GQ 0 (gq = -0.0)
    let mut gb = Genotype::no_call(2, None);
    let gls = [0.0, 0.0, -1.0];
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::UsePlsToAssign,
        Some(&gls),
        &alleles[..2],
        &original,
        &alleles,
    )
    .unwrap();
    assert_eq!(gb.alleles, [None, None]);
    assert_eq!(gb.gq, Some(0));
    // hom-ref by more than 0.1: called 0/0
    let gls = [0.0, -0.2, -1.0];
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::UsePlsToAssign,
        Some(&gls),
        &alleles[..2],
        &original,
        &alleles,
    )
    .unwrap();
    assert_eq!(gb.alleles, [Some(0), Some(0)]);
    assert_eq!(gb.gq, Some(2));
    // a het/hom-var tie: the first (0/1)
    let gls = [-3.0, 0.0, 0.0];
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::UsePlsToAssign,
        Some(&gls),
        &alleles[..2],
        &original,
        &alleles,
    )
    .unwrap();
    assert_eq!(gb.alleles, [Some(0), Some(1)]);
    // BEST_MATCH_TO_ORIGINAL keeps the no-call
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::BestMatchToOriginal,
        Some(&gls),
        &alleles[..2],
        &original,
        &alleles,
    )
    .unwrap();
    assert_eq!(gb.alleles, [None, None]);
    // getGQLog10FromLikelihoods for a genotype that is not the most likely one
    let q = gq_log10_from_likelihoods(0, &[-1.0, 0.0, -2.0]);
    assert!(q < 0.0 && q > -0.1, "{q}");
}

#[test]
fn reverse_trim_rules() {
    let vc = |start: i32, a: &[&str]| {
        let alleles: Vec<Allele> = a.iter().map(|x| parse_allele(x)).collect();
        let mut v =
            VariantContext::new(1, start, start + alleles[0].length() as i32 - 1, alleles).unwrap();
        v.genotype = Some(Genotype {
            alleles: vec![Some(0), Some(1)],
            pl: Some(vec![9, 0, 9]),
            ad: None,
            dp: None,
            gq: Some(90),
            ..Default::default()
        });
        v
    };
    let t = reverse_trim_alleles(&vc(10, &["CA*", "TA"])).unwrap();
    assert_eq!(
        (t.start, t.end, alleles_text(&t)),
        (10, 10, "C*,T".to_string())
    );
    assert_eq!(t.genotype.as_ref().unwrap().gq, Some(90));
    // '*' does not block trimming and is kept as is
    let t = reverse_trim_alleles(&vc(10, &["CAG*", "*", "TAG"])).unwrap();
    assert_eq!((t.end, alleles_text(&t)), (10, "C*,*,T".to_string()));
    // a one-base allele other than '*' blocks it
    let t = reverse_trim_alleles(&vc(10, &["CA*", "C"])).unwrap();
    assert_eq!(alleles_text(&t), "CA*,C");
    // a deletion keeps one base: GAT/GT -> GA/G
    let t = reverse_trim_alleles(&vc(10, &["GAT*", "GT"])).unwrap();
    assert_eq!((t.end, alleles_text(&t)), (11, "GA*,G".to_string()));
}

#[test]
fn seven_alternates_keep_six() {
    // one sample: only the alleles of the most likely genotype score; the other alternates tie at
    // 0 and the lowest indexes win
    let n = 8;
    let mut pl = vec![500; genotype_count(2, n).unwrap()];
    pl[allele_counts_to_index(&[5, 1, 7, 1]).unwrap()] = 0;
    let kept = calculate_most_likely_alleles(n, &pl, 2, 6).unwrap();
    assert_eq!(kept, [0, 1, 2, 3, 4, 5, 7]);
    // the reduced site's AF calculation and call go through calculate_genotypes_vc
    let alleles: Vec<Allele> = ["A*", "C", "G", "T", "AC", "AG", "AT", "ATT"]
        .iter()
        .map(|a| parse_allele(a))
        .collect();
    let mut vc = VariantContext::new(1, 500, 500, alleles).unwrap();
    vc.genotype = Some(Genotype::no_call(2, Some(pl)));
    let call = calculate_genotypes_vc(&vc, 2, &UpstreamDeletions::new(), CallingMode::Normal)
        .unwrap()
        .unwrap();
    assert_eq!(alleles_text(&call), "A*,AG,ATT");
}

#[test]
fn output_stage_draws_from_the_lent_generator() {
    // a QD fix-up of a call finished in the region stage is drawn by the ordered stage, from the
    // generator lent to it
    let ev = event_call(
        1,
        100,
        vec![parse_allele("A*"), parse_allele("C")],
        vec![900, 0, 900],
        2,
    );
    let mut fixup =
        |vc: VariantContext, _ev: &EventCall| -> Result<(VariantContext, QdValue), HcError> {
            Ok((vc, QdValue::NeedsFixup))
        };
    let pending = finish_events_with(vec![ev], 2, &mut fixup).unwrap();
    let mut stage = OutputStage::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let out = stage
        .emit_region_with(pending, 2, &mut fixup, &mut rng)
        .unwrap();
    assert_eq!(out.len(), 1);
    let mut r = JavaRandom::new(GATK_RANDOM_SEED);
    r.next_gaussian();
    assert_eq!(rng, r);
}

// ---- end to end ----------------------------------------------------------------------------------

const N_EXPLICIT: usize = 200;
const N_GENOTYPED: usize = 2000;

/// The first `N_GENOTYPED` cases' regions with the read changes of `hc-likelihood-fixtures.jsh`
/// (copied from `tests/genotyping.rs`).
fn regions() -> Vec<AssemblyRegion> {
    let cases = gen_cases();
    let (_dir, reference) = write_fasta(&cases);
    let mut out = Vec::with_capacity(N_GENOTYPED);
    for (i, c) in cases.iter().enumerate().take(N_GENOTYPED) {
        let contig_ref: Arc<[u8]> = Arc::from(reference.contig_bases(&format!("t{i}")).unwrap());
        let span = RegionSpan {
            contig: i,
            start: c.s,
            end: c.e,
            active: true,
        };
        let mut region = AssemblyRegion::with_reference(span, span.contig, contig_ref);
        for (j, rd) in c.reads.iter().enumerate() {
            let mut r = build_read(rd, i);
            if i % 4 == 1 && j % 5 == 2 {
                r.mapq = 15;
            }
            if i % 4 == 2 && j % 3 == 0 && r.flags & 1 != 0 {
                r.mate_contig = Some((i + 1) % N_CASES);
            }
            if i % 5 == 4 && j % 6 == 0 {
                r.mapq = 30;
            }
            if i % 3 == 0 && j % 4 == 1 {
                let n = r.bases.len();
                let bi: Vec<u8> = (0..n).map(|k| ((7 * k + 3 * j + i) % 94) as u8).collect();
                let bd: Vec<u8> = (0..n).map(|k| ((13 * k + j + 5 * i) % 94) as u8).collect();
                set_insertion_base_qualities(&mut r, &bi).unwrap();
                set_deletion_base_qualities(&mut r, &bd).unwrap();
            }
            region.reads.push(Arc::new(r));
        }
        out.push(region);
    }
    out
}

/// The region stage (as `tests/genotyping.rs` runs it), then the output stage of `ploidy`.
fn region_text(region: &AssemblyRegion, ploidy: usize, stage: &mut OutputStage) -> String {
    let header = header();
    let ra = match assemble_region(region, &header) {
        Err(_) => return "EXC".into(),
        Ok(None) => return "NOREADS".into(),
        Ok(Some(ra)) => ra,
    };
    let Some(t) = ra.trimmed.as_ref() else {
        return "NOVAR".into();
    };
    if !t.reaches_genotyping {
        return "NOGT".into();
    }
    let Ok(lk) = compute_read_likelihoods(&t.haplotypes, &t.reads) else {
        return "EXC".into();
    };
    let Ok(realigned) = realign_reads_to_best_haplotype(
        &lk,
        &t.haplotypes,
        &t.haplotypes[t.ref_index],
        ra.padded_reference_loc(),
    ) else {
        return "REXC".into();
    };
    let calls = match genotype_region_events(
        t,
        &lk,
        &realigned,
        ra.full_reference_with_padding(),
        ra.padded_reference_loc(),
        ploidy,
    ) {
        Ok(c) => c,
        Err(e) => return format!("GEXC {e}"),
    };
    let locs: Vec<i32> = calls.iter().map(|c| c.loc).collect();
    let (seen, finals) = run_region(stage, calls, ploidy);
    let mut text = format!("G {ploidy} {}", locs.len());
    for l in locs {
        text.push_str(" ; ");
        text.push_str(seen.get(&l).map_or("N", |s| s.as_str()));
    }
    text.push_str(&format!(" F {}", finals.len()));
    for f in &finals {
        text.push_str(" ; ");
        text.push_str(&vc_text(Some(f)));
    }
    text.push_str(&format!(" Q {}", queue_text(&stage.deletions)));
    text
}

#[test]
fn end_to_end_regions_match_gatk() {
    let mut diploid = OutputStage::new();
    let mut haploid = OutputStage::new();
    let texts: Vec<String> = regions()
        .iter()
        .enumerate()
        .map(|(i, r)| {
            if i % 4 == 3 {
                region_text(r, 1, &mut haploid)
            } else {
                region_text(r, 2, &mut diploid)
            }
        })
        .collect();
    let mut explicit = 0;
    for line in fixture("calling_regions.tsv").lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        first_difference(f[1], f[2], &texts[i], ' ');
        explicit += 1;
    }
    assert_eq!(explicit, N_EXPLICIT);
    let mut mismatches = Vec::new();
    let mut checked = 0;
    for line in fixture("calling_region_digests.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_GENOTYPED);
            let mut total = Fnv64::new();
            for t in &texts {
                total.bytes(t.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(hex64(total.finish()), f[2], "total digest");
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        let mut one = Fnv64::new();
        one.bytes(texts[i].as_bytes());
        if hex64(one.finish()) != f[1] {
            mismatches.push(i);
        }
        checked += 1;
    }
    assert_eq!(checked, N_GENOTYPED);
    assert!(mismatches.is_empty(), "digest mismatches: {mismatches:?}");

    // GATK's counts printed by the jsh: 1,401 regions, 3,387 events, 2,046 calls
    let genotyped: Vec<&String> = texts.iter().filter(|t| t.starts_with("G ")).collect();
    assert_eq!(genotyped.len(), 1401);
    let calls: usize = genotyped
        .iter()
        .map(|t| {
            t.split(" F ")
                .next()
                .unwrap()
                .split(" ; ")
                .skip(1)
                .filter(|c| *c != "N")
                .count()
        })
        .sum();
    assert_eq!(calls, 2046);
}

// ---- GVCF mode (-ERC GVCF), against the GVCF section of hc-genotyping-fixtures.jsh ------------

/// One GVCF hand event of `genotyping_gvcf_hand.tsv`; events of one case are in order.
struct GvcfHandEvent {
    case: String,
    ploidy: usize,
    loc: i32,
    end: i32,
    alleles: Vec<Allele>,
    pls: Vec<i32>,
    /// GATK's call text and its queue text after the call.
    call: String,
    queue: String,
}

fn gvcf_hand_events() -> Vec<GvcfHandEvent> {
    let mut ploidy = HashMap::new();
    let mut out = Vec::new();
    for line in fixture("genotyping_gvcf_hand.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "case" => {
                ploidy.insert(f[1].to_string(), f[2].parse::<usize>().unwrap());
            }
            "out" => {
                let t = &f[2..];
                assert_eq!(t[0], "E");
                let pos = |k: &str| t.iter().position(|x| *x == k).unwrap();
                let (p, c, q) = (pos("P"), pos("C"), pos("Q"));
                let q_end = t.iter().position(|x| *x == "A").unwrap_or(t.len());
                out.push(GvcfHandEvent {
                    case: f[1].to_string(),
                    ploidy: ploidy[f[1]],
                    loc: t[1].parse().unwrap(),
                    end: t[2].parse().unwrap(),
                    alleles: t[3].split(',').map(parse_allele).collect(),
                    pls: t[p + 1].split(',').map(|x| x.parse().unwrap()).collect(),
                    call: t[c + 1..q].join(" "),
                    queue: t[q + 1..q_end].join(" "),
                });
            }
            _ => {}
        }
    }
    out
}

#[test]
fn gvcf_hand_calls_match_gatk() {
    // calculateGenotypes alone, from GATK's merged alleles and PLs, with one queue per case
    let mut deletions = UpstreamDeletions::new();
    let mut case = String::new();
    let mut n = 0;
    for e in gvcf_hand_events() {
        let GvcfHandEvent {
            case: id,
            ploidy,
            loc,
            end,
            alleles,
            pls,
            call: want_call,
            queue: want_queue,
        } = e;
        if id != case {
            deletions = UpstreamDeletions::new();
            case = id.clone();
        }
        assert!(alleles.last().unwrap().is_non_ref());
        let mut vc = VariantContext::new(0, loc, end, alleles).unwrap();
        vc.genotype = Some(Genotype::no_call(ploidy, Some(pls)));
        let call = calculate_genotypes_vc(&vc, ploidy, &deletions, CallingMode::Gvcf).unwrap();
        if let Some(call) = &call {
            deletions.record_deletions(call, &call.alleles);
        }
        first_difference(&id, &want_call, &vc_text(call.as_ref()), ' ');
        assert_eq!(queue_text(&deletions), want_queue, "{id} {loc} queue");
        n += 1;
    }
    assert_eq!(n, 32);
}

#[test]
fn gvcf_calling_rules() {
    let al = |v: &[&str]| -> Vec<Allele> { v.iter().map(|a| parse_allele(a)).collect() };
    let site = |alleles: &[&str], pls: Vec<i32>, ploidy: usize| {
        let mut vc = VariantContext::new(0, 100, 100, al(alleles)).unwrap();
        vc.genotype = Some(Genotype::no_call(ploidy, Some(pls)));
        vc
    };
    let none = UpstreamDeletions::new();

    // the most likely genotype holds <NON_REF>: hom-ref, all-zero PLs, the GQ of that genotype
    let alleles = al(&["A*", "C", "<NON_REF>"]);
    let gls = [-3.0, -2.0, -4.0, -1.0, -5.0, -6.0]; // A/<NON_REF> (index 3) best
    let mut gb = Genotype::no_call(2, None);
    make_genotype_call(
        2,
        &mut gb,
        GenotypeAssignmentMethod::UsePlsToAssign,
        Some(&gls),
        &alleles,
        &Genotype::no_call(2, None),
        &alleles,
    )
    .unwrap();
    assert_eq!(gb.alleles, [Some(0), Some(0)]);
    assert_eq!(gb.pl, Some(vec![0; 6]));
    assert_eq!(gb.gq, Some(10));

    // calculateMostLikelyAlleles does not count <NON_REF> and always keeps it
    let n = 8; // 6 proper alternates + <NON_REF> at 7: nothing dropped
    let pl = vec![500; genotype_count(2, n).unwrap()];
    assert_eq!(
        rgatk_hc::calling::calculate_most_likely_alleles_with_non_ref(n, Some(7), &pl, 2, 6)
            .unwrap(),
        (0..8).collect::<Vec<_>>()
    );
    let n = 9; // 7 proper alternates, <NON_REF> at 4: the 6 best and <NON_REF>
    let mut pl = vec![500; genotype_count(2, n).unwrap()];
    pl[allele_counts_to_index(&[1, 1, 8, 1]).unwrap()] = 0;
    assert_eq!(
        rgatk_hc::calling::calculate_most_likely_alleles_with_non_ref(n, Some(4), &pl, 2, 6)
            .unwrap(),
        [0, 1, 2, 3, 4, 5, 6, 8]
    );

    // a weak het: no call in VCF mode, a call without LowQual in GVCF mode
    let weak = site(&["A*", "C"], vec![9, 0, 5], 2);
    assert_eq!(
        calculate_genotypes_vc(&weak, 2, &none, CallingMode::Normal).unwrap(),
        None
    );
    let weak = site(&["A*", "C", "<NON_REF>"], vec![9, 0, 5, 19, 14, 33], 2);
    let call = calculate_genotypes_vc(&weak, 2, &none, CallingMode::Gvcf)
        .unwrap()
        .unwrap();
    assert!(call.qual.unwrap() < 30.0);
    assert_eq!(call.filters, None);
    assert_eq!(
        call.info.get("MLEAC"),
        Some(&InfoValue::IntList(vec![0, 0]))
    );

    // a spurious '*' leaves REF + <NON_REF>, which is emitted
    let star = site(&["T*", "*", "<NON_REF>"], vec![0, 30, 300, 30, 300, 300], 2);
    let call = calculate_genotypes_vc(&star, 2, &none, CallingMode::Gvcf)
        .unwrap()
        .unwrap();
    assert_eq!(alleles_text(&call), "T*,<NON_REF>");

    // <NON_REF> records a pseudo-deletion of the reference length
    let mut d = UpstreamDeletions::new();
    let vc = VariantContext::new(0, 50, 52, al(&["ACG*", "A", "<NON_REF>"])).unwrap();
    d.record_deletions(&vc, &vc.alleles);
    assert_eq!(queue_text(&d), "2 0:50-52 0:50-53");

    // CallingMode settings
    assert_eq!(CallingMode::Normal.standard_confidence_for_calling(), 30.0);
    assert!(CallingMode::Gvcf
        .standard_confidence_for_calling()
        .is_sign_negative());
    assert!(CallingMode::Normal.force_keep_allele(&Allele::non_ref()));
    assert!(!CallingMode::Normal.force_keep_allele(&parse_allele("C")));
    assert!(CallingMode::Gvcf.force_keep_allele(&parse_allele("C")));
}

/// GATK's finals ("F" tokens) and the queue after the region (the last "Q"), from a GVCF region
/// text of `genotyping_gvcf_regions.tsv`.
fn gvcf_region_finals(text: &str) -> (Vec<String>, Option<String>) {
    let mut finals = Vec::new();
    let mut queue = None;
    for e in text.split(" E ").skip(1) {
        let t: Vec<&str> = e.split(' ').collect();
        let q = t.iter().position(|x| *x == "Q").unwrap();
        let q_end = t[q + 1..]
            .iter()
            .position(|x| *x == "A")
            .map_or(t.len(), |k| q + 1 + k);
        queue = Some(t[q + 1..q_end].join(" "));
        if let Some(f) = t.iter().position(|x| *x == "F") {
            finals.push(t[f + 1..f + 7].join(" "));
        }
    }
    (finals, queue)
}

#[test]
fn gvcf_end_to_end_regions_match_gatk() {
    // the region stage (finish_events_with) and the ordered stage (emit_region_with) in GVCF mode
    // with an AD annotator, one stage per ploidy, against the jsh's sequential engine
    let mut diploid = OutputStage::new();
    let mut haploid = OutputStage::new();
    let header = header();
    let wants: Vec<String> = fixture("genotyping_gvcf_regions.tsv")
        .lines()
        .map(|l| l.splitn(3, '\t').nth(2).unwrap().to_string())
        .collect();
    assert_eq!(wants.len(), N_EXPLICIT);
    let mut checked = 0;
    for (i, region) in regions().iter().enumerate().take(N_EXPLICIT) {
        let want = &wants[i];
        if !want.starts_with("G ") {
            continue;
        }
        let ploidy = if i % 4 == 3 { 1 } else { 2 };
        let stage = if ploidy == 1 {
            &mut haploid
        } else {
            &mut diploid
        };
        let ra = assemble_region(region, &header).unwrap().unwrap();
        let t = ra.trimmed.as_ref().unwrap();
        let lk = compute_read_likelihoods(&t.haplotypes, &t.reads).unwrap();
        let realigned = realign_reads_to_best_haplotype(
            &lk,
            &t.haplotypes,
            &t.haplotypes[t.ref_index],
            ra.padded_reference_loc(),
        )
        .unwrap();
        let (calls, failed) = genotype_region_events_in_order(
            t,
            &lk,
            &realigned,
            ra.full_reference_with_padding(),
            ra.padded_reference_loc(),
            ploidy,
            MAX_GENOTYPE_COUNT,
            CallingMode::Gvcf,
        )
        .unwrap();
        assert!(failed.is_none());
        let mut annotate = |mut vc: VariantContext,
                            ev: &EventCall|
         -> Result<(VariantContext, QdValue), HcError> {
            let lk = ev.annotation_likelihoods_for(&vc.alleles);
            let mut g = vc.genotype.take().unwrap();
            annotate_genotype(&vc, &mut g, &lk)?;
            vc.genotype = Some(g);
            Ok((vc, QdValue::None))
        };
        let pending = finish_events_with(calls, ploidy, &mut annotate).unwrap();
        let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
        let finals = stage
            .emit_region_with(pending, ploidy, &mut annotate, &mut rng)
            .unwrap();
        assert_eq!(rng, JavaRandom::new(GATK_RANDOM_SEED));
        let got: Vec<String> = finals
            .iter()
            .map(|f| {
                let g = f.genotype.as_ref().unwrap();
                format!(
                    "{} {} {} {} {} {}",
                    f.contig,
                    f.start,
                    f.end,
                    join(&f.alleles, ","),
                    gt_text(g),
                    g.ad.as_ref().map_or("-".to_string(), |a| join(a, ","))
                )
            })
            .collect();
        let (want_finals, want_queue) = gvcf_region_finals(want);
        assert_eq!(got, want_finals, "case {i}");
        if let Some(q) = want_queue {
            assert_eq!(queue_text(&stage.deletions), q, "case {i} queue");
        }
        checked += 1;
    }
    assert!(checked > 100, "{checked}");
}
