//! `rgatk_hc::frd`: flow mode's genotype likelihoods (GATK's `DRAGENGenotypesModel` with FRD),
//! the DRAGEN MQ transform and the soft-unclipped retain predicate, against
//! `tests/data/flow_frd.tsv` (section `frd` of `scripts/oracle/hc-flow-fixtures.jsh`; the format
//! is described there). Each case is replayed as GATK ran it: the reads' likelihoods,
//! `filter_poorly_modeled_evidence(-100)` (the disqualified reads), then per event, in turn on
//! that one object, `marginalize` (sharing the filtered list), `retain_evidence` with the
//! soft-unclipped predicate, and the genotype likelihoods. A case whose alleles end with
//! `<NON_REF>` (plan 3c-2, `-ERC GVCF`) holds likelihoods for its other alleles only; each event
//! gets `<NON_REF>` after the retain (`add_non_reference_allele`), as GVCF genotyping does, and
//! its row is compared with GATK's before the genotype likelihoods. Doubles compare by raw bits
//! (NaN folded).

mod common;

use std::collections::BTreeSet;
use std::sync::Arc;

use common::{f64_hex, f64_hex_list, fixture, java_bits};
use rgatk_hc::calling::CallingMode;
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::flow::allele_filter::AlleleFilterSummary;
use rgatk_hc::flow::{EngineMode, FlowConfig};
use rgatk_hc::frd::{dragen_log10_genotype_likelihoods, phred_mq};
use rgatk_hc::genotype_likelihoods::compute_log10_genotype_likelihoods;
use rgatk_hc::genotyping::{
    genotype_region_events_in, soft_unclipped_overlaps, GenotypedEvents, MAX_GENOTYPE_COUNT,
};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::region_assembly::TrimmedAssembly;
use rgatk_hc::variant::{Allele, InfoValue};
use rgatk_hc::HcRead;

fn read(name: &str, reverse: bool, start: i32, cigar: &str, mapq: u8, quals: Vec<u8>) -> HcRead {
    let cigar = parse_cigar(cigar).unwrap();
    let n: u32 = cigar
        .iter()
        .filter(|(op, _)| op.consumes_read())
        .map(|&(_, l)| l)
        .sum();
    assert!(quals.is_empty() || quals.len() == n as usize);
    let quals = if quals.is_empty() {
        vec![30; n as usize]
    } else {
        quals
    };
    HcRead {
        name: name.as_bytes().to_vec(),
        flags: if reverse { 0x10 } else { 0 },
        contig: 0,
        start,
        end: start + reference_length(&cigar) - 1,
        cigar,
        bases: vec![b'A'; n as usize],
        quals,
        mapq,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: Default::default(),
    }
}

fn names(reads: &[Arc<HcRead>]) -> String {
    if reads.is_empty() {
        return "-".into();
    }
    reads
        .iter()
        .map(|r| String::from_utf8(r.name.clone()).unwrap())
        .collect::<Vec<_>>()
        .join(",")
}

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|&x| java_bits(x)).collect()
}

struct Event {
    k: usize,
    /// The `<NON_REF>` row GATK's `addNonReferenceAllele` filled (a `<NON_REF>` case only).
    non_ref: Option<Vec<f64>>,
    mapping: Vec<Vec<usize>>,
    window: (i32, i32),
    reads: String,
    filtered: String,
    baseline: Result<Vec<f64>, String>,
    gls: Result<Vec<f64>, String>,
}

struct Case {
    name: String,
    ploidy: usize,
    /// The alleles the likelihoods hold (without a case's last `<NON_REF>`).
    alleles: Vec<Allele>,
    /// The alleles end with `<NON_REF>`, which each event adds.
    non_ref: bool,
    reads: Vec<HcRead>,
    values: Vec<Vec<f64>>,
    filtered: String,
    events: Vec<Event>,
    /// The `dnonref` row read before its `devent` row.
    pending_non_ref: Option<(usize, Vec<f64>)>,
}

fn gl_field(s: &str) -> Result<Vec<f64>, String> {
    if s.starts_with("ERR") {
        Err(s.to_string())
    } else {
        Ok(f64_hex_list(s))
    }
}

fn cases() -> Vec<Case> {
    let mut out: Vec<Case> = Vec::new();
    for line in fixture("flow_frd.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "dcase" => {
                let mut alleles: Vec<Allele> = f[3]
                    .split(',')
                    .map(|a| Allele::create(a.trim_end_matches('*').as_bytes(), a.ends_with('*')))
                    .collect::<Result<_, _>>()
                    .unwrap();
                let non_ref = alleles.last().is_some_and(Allele::is_non_ref);
                if non_ref {
                    alleles.pop();
                }
                out.push(Case {
                    name: f[1].into(),
                    ploidy: f[2].parse().unwrap(),
                    alleles,
                    non_ref,
                    reads: Vec::new(),
                    values: Vec::new(),
                    filtered: String::new(),
                    events: Vec::new(),
                    pending_non_ref: None,
                })
            }
            "dread" => {
                let c = out.last_mut().unwrap();
                assert_eq!(c.name, f[1]);
                let quals = f[7].split(',').map(|q| q.parse().unwrap()).collect();
                c.reads.push(read(
                    f[2],
                    f[3] == "R",
                    f[4].parse().unwrap(),
                    f[5],
                    f[6].parse().unwrap(),
                    quals,
                ));
            }
            "dvals" => {
                let c = out.last_mut().unwrap();
                c.values = f[2].split(';').map(f64_hex_list).collect();
            }
            "dfilt" => out.last_mut().unwrap().filtered = f[2].into(),
            "dnonref" => {
                let c = out.last_mut().unwrap();
                assert_eq!(c.name, f[1]);
                assert!(
                    c.non_ref,
                    "{}: a <NON_REF> row in a case without it",
                    c.name
                );
                let row = if f[3] == "-" {
                    Vec::new()
                } else {
                    f64_hex_list(f[3])
                };
                c.pending_non_ref = Some((f[2].parse().unwrap(), row));
            }
            "devent" => {
                let c = out.last_mut().unwrap();
                assert_eq!(c.name, f[1]);
                let k: usize = f[2].parse().unwrap();
                let non_ref = c.pending_non_ref.take().map(|(at, row)| {
                    assert_eq!(
                        at, k,
                        "{}: <NON_REF> row of event {at} before event {k}",
                        c.name
                    );
                    row
                });
                assert_eq!(non_ref.is_some(), c.non_ref, "{} event {k}", c.name);
                c.events.push(Event {
                    k,
                    non_ref,
                    mapping: f[3]
                        .split(';')
                        .map(|p| p.split(',').map(|i| i.parse().unwrap()).collect())
                        .collect(),
                    window: (f[4].parse().unwrap(), f[5].parse().unwrap()),
                    reads: f[6].into(),
                    filtered: f[7].into(),
                    baseline: gl_field(f[8]),
                    gls: gl_field(f[9]),
                });
            }
            "phredmq" | "pred" => {}
            other => panic!("unknown row {other}"),
        }
    }
    out
}

/// The case's likelihoods after `filter_poorly_modeled_evidence(-100)`.
fn base_likelihoods(c: &Case) -> AlleleLikelihoods<Allele> {
    let reads: Vec<Arc<HcRead>> = c.reads.iter().cloned().map(Arc::new).collect();
    let mut lk = AlleleLikelihoods::new(c.alleles.clone(), Some(0), reads);
    for (a, row) in c.values.iter().enumerate() {
        for (r, &v) in row.iter().enumerate() {
            lk.set(a, r, v);
        }
    }
    lk.filter_poorly_modeled_evidence(|_| -100.0).unwrap();
    lk
}

/// Every event of `c` in turn: (retained names, filtered names, baseline, GLs, the `<NON_REF>`
/// row where the case adds it).
type EventOut = (
    String,
    String,
    Vec<f64>,
    Result<Vec<f64>, String>,
    Option<Vec<f64>>,
);

fn run_case(c: &Case) -> Vec<EventOut> {
    let lk = base_likelihoods(c);
    assert_eq!(names(&lk.filtered_evidence()), c.filtered, "{}", c.name);
    let mut out = Vec::new();
    for e in &c.events {
        let mapping: Vec<(Allele, Vec<usize>)> = e
            .mapping
            .iter()
            .map(|olds| (c.alleles[olds[0]].clone(), olds.clone()))
            .collect();
        let mut ev = lk.marginalize(&mapping).unwrap();
        ev.retain_evidence(|r| soft_unclipped_overlaps(e.window, r));
        let non_ref = c.non_ref.then(|| {
            ev.add_non_reference_allele(Allele::non_ref()).unwrap();
            ev.values.last().unwrap().clone()
        });
        let baseline = compute_log10_genotype_likelihoods(c.ploidy, &ev).unwrap();
        let gls = dragen_log10_genotype_likelihoods(c.ploidy, &ev, e.window.0 + 2)
            .map_err(|x| x.to_string());
        out.push((
            names(&ev.evidence),
            names(&ev.filtered_evidence()),
            baseline,
            gls,
            non_ref,
        ));
    }
    out
}

/// Runs `cases` and compares each event with GATK's (retained and filtered reads, the
/// `<NON_REF>` row, baseline, GLs): (events, events with a GL raised above the baseline).
fn check_cases<'a>(cases: impl IntoIterator<Item = &'a Case>) -> (usize, usize) {
    let mut raised = 0;
    let mut events = 0;
    for c in cases {
        let got = run_case(c);
        for (e, (reads, filtered, baseline, gls, non_ref)) in c.events.iter().zip(&got) {
            let at = format!("{} event {}", c.name, e.k);
            assert_eq!(*reads, e.reads, "{at}: retained reads");
            assert_eq!(*filtered, e.filtered, "{at}: filtered reads");
            assert_eq!(
                non_ref.as_deref().map(bits),
                e.non_ref.as_deref().map(bits),
                "{at}: <NON_REF> row"
            );
            let want_baseline = e.baseline.as_ref().expect("baseline");
            assert_eq!(bits(baseline), bits(want_baseline), "{at}: baseline");
            match (&e.gls, gls) {
                (Ok(want), Ok(got)) => {
                    assert_eq!(bits(got), bits(want), "{at}: GLs");
                    if bits(want) != bits(want_baseline) {
                        raised += 1;
                    }
                }
                (Err(want), Err(got)) => assert!(got.contains(want), "{at}: {got} vs {want}"),
                (want, got) => panic!("{at}: want {want:?}, got {got:?}"),
            }
            events += 1;
        }
    }
    (events, raised)
}

#[test]
fn frd_matches_gatk() {
    let cases: Vec<Case> = cases().into_iter().filter(|c| !c.non_ref).collect();
    assert!(cases.len() >= 90, "{} cases", cases.len());
    let (events, raised) = check_cases(&cases);
    // the fixture exercises FRD: many events have a GL raised above the baseline
    assert!(raised * 3 > events, "{raised} of {events} events raised");
}

/// FRD under `-ERC GVCF`: `<NON_REF>` last, its likelihoods filled by `addNonReferenceAllele`
/// after the retain, then a full allele of the DRAGEN model (a foreign allele for the
/// homozygous genotypes, a genotype of its own): biallelic, multi-allelic (one and two events),
/// only `REF,<NON_REF>` (its row NaN), ties and -Infinity, at ploidy 1 and 2, with disqualified
/// reads; and random cases.
#[test]
fn frd_with_non_ref_matches_gatk() {
    let cases: Vec<Case> = cases().into_iter().filter(|c| c.non_ref).collect();
    assert!(cases.len() >= 50, "{} <NON_REF> cases", cases.len());
    for name in [
        "nonref_bi",
        "nonref_refonly",
        "nonref_multi",
        "nonref_two",
        "nonref_ties",
    ] {
        for ploidy in [1, 2] {
            let c = case(&cases, &format!("{name}{ploidy}"));
            assert_eq!(c.ploidy, ploidy);
            if name != "nonref_ties" {
                assert!(
                    c.filtered.starts_with('d'),
                    "{}: disqualified reads",
                    c.name
                );
            }
        }
    }
    let (events, raised) = check_cases(&cases);
    assert!(raised * 3 > events, "{raised} of {events} events raised");
    // only REF,<NON_REF>: one concrete allele, so <NON_REF> is NaN for every read
    for ploidy in [1, 2] {
        let c = case(&cases, &format!("nonref_refonly{ploidy}"));
        let row = c.events[0].non_ref.as_ref().unwrap();
        assert!(!row.is_empty() && row.iter().all(|v| v.is_nan()));
    }
    // a tie among the concrete alleles makes <NON_REF> the best likelihood
    let ties = case(&cases, "nonref_ties2");
    assert_eq!(ties.events[0].non_ref.as_ref().unwrap()[0], -0.5);
}

fn case<'a>(cases: &'a [Case], name: &str) -> &'a Case {
    cases.iter().find(|c| c.name == name).unwrap()
}

#[test]
fn only_disqualified_reverse() {
    // every reverse read is disqualified: the reverse model's beta is 0/0, never consumed; the
    // disqualified reads still set the critical values
    let cases = cases();
    for ploidy in [1, 2] {
        let c = case(&cases, &format!("only_disqualified_reverse{ploidy}"));
        assert!(c
            .reads
            .iter()
            .filter(|r| r.flags & 0x10 != 0)
            .all(|r| r.name[0] == b'd'));
        let e = &c.events[0];
        assert_eq!(e.filtered, "d1,d2,d3,d4");
        let gls = e.gls.as_ref().unwrap();
        assert!(gls.iter().all(|g| !g.is_nan()));
        let got = run_case(c);
        assert_eq!(bits(got[0].3.as_ref().unwrap()), bits(gls));
        // ploidy 1: every genotype is homozygous, so FRD may raise any of them
        if ploidy == 1 {
            let baseline = e.baseline.as_ref().unwrap();
            assert!(gls.iter().zip(baseline).all(|(g, b)| g >= b));
            assert!(gls.iter().zip(baseline).any(|(g, b)| g > b));
        }
    }
}

#[test]
fn shared_list_shrinks() {
    // dB (disqualified, MQ 0) fails event 0's window and so is gone by event 1, which it overlaps.
    // A disqualified read's critical value changes a GL only where no scored read bounds it:
    // dB's 0.0 lets FRD's all-excluded value (the hom-alt reads summed in feather-end order,
    // -1.0) beat the baseline summed in matrix order (-1.0000000000000002), so event 1 run alone
    // on a fresh list differs from event 1 after event 0 by that last bit.
    let cases = cases();
    for ploidy in [1usize, 2] {
        let shrinks = case(&cases, &format!("shared_list_shrinks{ploidy}"));
        let fresh = case(&cases, &format!("shared_list_fresh{ploidy}"));
        assert_eq!(shrinks.events[0].filtered, "dA");
        assert_eq!(shrinks.events[1].filtered, "dA");
        assert_eq!(fresh.events[0].filtered, "dA,dB");
        let hom_alt = if ploidy == 1 { 1 } else { 2 };
        let a = shrinks.events[1].gls.as_ref().unwrap();
        let b = fresh.events[0].gls.as_ref().unwrap();
        assert_eq!(a[hom_alt], -1.0000000000000002, "ploidy {ploidy}");
        assert_eq!(b[hom_alt], -1.0, "ploidy {ploidy}");
        let got = run_case(shrinks);
        assert_eq!(got[1].1, "dA");
        assert_eq!(bits(got[1].3.as_ref().unwrap()), bits(a));
        let got = run_case(fresh);
        assert_eq!(got[0].1, "dA,dB");
        assert_eq!(bits(got[0].3.as_ref().unwrap()), bits(b));
    }
}

#[test]
fn phred_mq_matches_gatk() {
    let mut n = 0;
    for line in fixture("flow_frd.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] != "phredmq" {
            continue;
        }
        let mq: u32 = f[1].parse().unwrap();
        match u8::try_from(mq) {
            Ok(mq) => assert_eq!(java_bits(phred_mq(mq)), java_bits(f64_hex(f[2])), "MQ {mq}"),
            // 256 maps to 50 in GATK; 257 throws; neither is a u8 MAPQ
            Err(_) => assert!(mq == 256 || f[2].starts_with("ERR"), "MQ {mq}: {}", f[2]),
        }
        n += 1;
    }
    assert_eq!(n, 258);
}

#[test]
fn soft_unclipped_predicate() {
    // GATK's softUnclippedReadOverlapsInterval
    let mut n = 0;
    let mut soft_only = 0;
    for line in fixture("flow_frd.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] != "pred" {
            continue;
        }
        let r = read("p", false, f[1].parse().unwrap(), f[2], 60, Vec::new());
        let w = (f[3].parse().unwrap(), f[4].parse().unwrap());
        assert_eq!(
            soft_unclipped_overlaps(w, &r).to_string(),
            f[5],
            "{} {} {w:?}",
            f[1],
            f[2]
        );
        if f[5] == "true" && f[6] == "false" {
            soft_only += 1;
        }
        n += 1;
    }
    assert_eq!(n, 9 * 22);
    assert!(soft_only > 10);

    // through genotyping: a read whose soft clip alone reaches the window is kept under FRD and
    // dropped without it (normal mode, and flow mode with --apply-frd false)
    let reference: Vec<u8> = b"ACGTACGTAC".iter().cycle().take(40).copied().collect();
    let ref_loc = (81, 120);
    let mut r = Haplotype::new(&reference, true);
    r.set_cigar(&parse_cigar("40M").unwrap()).unwrap();
    let mut alt = reference.clone();
    alt[100 - 81] = if alt[100 - 81] == b'C' { b'G' } else { b'C' };
    let mut a = Haplotype::new(&alt, false);
    a.set_cigar(&parse_cigar("40M").unwrap()).unwrap();
    let reads: Vec<Arc<HcRead>> = vec![
        Arc::new(read("m", false, 90, "20M", 60, Vec::new())),
        Arc::new(read("s", false, 103, "4S10M", 60, Vec::new())),
    ];
    let trimmed = TrimmedAssembly {
        span: (90, 110),
        padded_span: (81, 120),
        haplotypes: vec![r, a],
        ref_index: 0,
        reads: reads.clone(),
        filtered_reads: Vec::new(),
        reaches_genotyping: true,
    };
    let mut lk = AlleleLikelihoods::new(vec![0usize, 1], Some(0), reads.clone());
    lk.set(0, 0, -0.1);
    lk.set(1, 0, -9.0);
    lk.set(0, 1, -8.0);
    lk.set(1, 1, -0.2);
    let summary = AlleleFilterSummary {
        suspicious: BTreeSet::from([100]),
        assembled_haps: 5,
        filtered_haps: 3,
    };
    let run = |engine: &EngineMode, summary: Option<&AlleleFilterSummary>| -> GenotypedEvents {
        genotype_region_events_in(
            &trimmed,
            &lk,
            &reads,
            &reference,
            ref_loc,
            2,
            MAX_GENOTYPE_COUNT,
            CallingMode::Normal,
            engine,
            summary,
        )
        .unwrap()
    };
    let flow = EngineMode::Flow(FlowConfig::ADVANCED);
    let no_frd = EngineMode::Flow(FlowConfig {
        apply_frd: false,
        ..FlowConfig::ADVANCED
    });
    let kept = run(&flow, Some(&summary));
    assert_eq!(kept.events.len(), 1);
    let e = &kept.events[0];
    assert_eq!(names(&e.read_likelihoods.evidence), "m,s");
    // the GLs are the DRAGEN model's on the retained reads
    let want = dragen_log10_genotype_likelihoods(2, &e.read_likelihoods, e.relevant_overlap.0 + 2)
        .unwrap();
    assert_eq!(bits(&e.gls), bits(&want));
    assert_eq!(
        e.merged.info.get("ASSEMBLED_HAPS"),
        Some(&InfoValue::Int(5))
    );
    assert_eq!(e.merged.info.get("FILTERED_HAPS"), Some(&InfoValue::Int(3)));
    assert_eq!(
        e.merged.info.get("SUSP_NOISY_ADJACENT_TP_VARIANT"),
        Some(&InfoValue::Flag)
    );
    for engine in [&EngineMode::Normal, &no_frd] {
        let dropped = run(engine, None);
        let e = &dropped.events[0];
        assert_eq!(names(&e.read_likelihoods.evidence), "m", "{engine:?}");
        assert_eq!(
            bits(&e.gls),
            bits(&compute_log10_genotype_likelihoods(2, &e.read_likelihoods).unwrap())
        );
        assert!(e.merged.info.is_empty(), "{engine:?}");
    }
    // not suspicious: no flag, the counts still there
    let summary = AlleleFilterSummary {
        suspicious: BTreeSet::from([99]),
        ..summary
    };
    let e = &run(&flow, Some(&summary)).events[0];
    assert!(!e.merged.info.contains_key("SUSP_NOISY_ADJACENT_TP_VARIANT"));
    assert_eq!(e.merged.info.get("FILTERED_HAPS"), Some(&InfoValue::Int(3)));
}
