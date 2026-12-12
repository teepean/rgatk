//! `rgatk_hc::flow::collapse`'s homopolymer uncollapse after the likelihoods, GATK's
//! `LongHomopolymerHaplotypeCollapsingEngine` as `HaplotypeCallerEngine`
//! `.possiblyUncollapseHaplotypesInReadLikelihoods` runs it, against GATK 4.6.2.0:
//! `tests/data/flow_uncollapse.tsv`, written by `scripts/oracle/hc-flow-fixtures.jsh` (section
//! "uncollapse").
//!
//! - `uncollapseByRef` forward and reverse for every non-reference haplotype, and
//!   `onHomoPolymer` over small references.
//! - `uncollapseHmersInHaplotypes`: bases, CIGAR, offset, collapsed flag, uniqueness value,
//!   score and location of each haplotype.
//! - `identicalBySequence`'s groups in map order, and the marginalised likelihoods by raw bits.
//! - The `XC` attribute: a SNP on a collapsed haplotype carries it when that haplotype is the
//!   first in list order to carry the event; the merged site and the finished call get `XC=1`.

mod common;

use std::collections::BTreeMap;
use std::sync::Arc;

use common::flowcases::{flow_case, flow_config_of, flow_golden, flow_input, records};
use common::vcfcases::root;
use common::{fixture, hex};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::threads::Threads;
use rgatk_hc::call_region::{finish_events, AnnotationOptions, PendingRecord};
use rgatk_hc::cigar::{cigar_string, parse_cigar, reference_length};
use rgatk_hc::flow::collapse::{
    identical_by_sequence, on_homopolymer, uncollapse_by_ref, uncollapse_haplotypes,
    uncollapse_hmers_in_haplotypes, EXT_COLLAPSED_TAG,
};
use rgatk_hc::genotyping::genotype_region_events;
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::region_assembly::TrimmedAssembly;
use rgatk_hc::run::{run_haplotype_caller, HcRunConfig, Tuning};
use rgatk_hc::variant::InfoValue;
use rgatk_hc::{HcError, HcRead};

fn bits(s: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(s, 16).unwrap())
}

fn rows_of(s: &str) -> Vec<Vec<String>> {
    s.split(';')
        .map(|r| r.split(',').map(str::to_string).collect())
        .collect()
}

fn dummy_read(name: &str) -> Arc<HcRead> {
    Arc::new(hand_read(name, 1, "10M", 60))
}

fn hand_read(name: &str, start: i32, cigar: &str, mapq: u8) -> HcRead {
    let cigar = parse_cigar(cigar).unwrap();
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    let n: u32 = cigar
        .iter()
        .filter(|(op, _)| op.consumes_read())
        .map(|&(_, l)| l)
        .sum();
    HcRead {
        name: name.as_bytes().to_vec(),
        flags: 0,
        contig: 0,
        start,
        end: start + reference_length(&cigar) - 1,
        cigar,
        bases: vec![b'A'; n as usize],
        quals: vec![30; n as usize],
        mapq,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

/// One `ucase` of the fixture and its rows.
#[derive(Default)]
struct Case {
    name: String,
    t: i32,
    ref_start: i32,
    loc: (i32, i32),
    full_ref: Vec<u8>,
    haps: Vec<Haplotype>,
    vals: Vec<Vec<String>>,
    by_ref: Vec<Vec<String>>,
    out: Vec<Vec<String>>,
    groups: Vec<(usize, Vec<usize>)>,
    marg: Option<Vec<Vec<String>>>,
    err: Option<String>,
}

fn cases() -> (Vec<Case>, Vec<Vec<String>>) {
    let mut cases: Vec<Case> = Vec::new();
    let mut onhp = Vec::new();
    for line in fixture("flow_uncollapse.tsv").lines() {
        let r: Vec<String> = line.split('\t').map(str::to_string).collect();
        if r[0] == "onhp" {
            onhp.push(r);
            continue;
        }
        if r[0] == "ucase" {
            cases.push(Case {
                name: r[1].clone(),
                t: r[2].parse().unwrap(),
                ref_start: r[3].parse().unwrap(),
                loc: (r[4].parse().unwrap(), r[5].parse().unwrap()),
                full_ref: r[6].as_bytes().to_vec(),
                ..Case::default()
            });
            continue;
        }
        let c = cases.last_mut().unwrap();
        assert_eq!(r[1], c.name, "{line}");
        match r[0].as_str() {
            "uhap" => {
                let is_ref = r[4] == "true";
                let mut h = Haplotype::new(r[3].as_bytes(), is_ref);
                h.location = Some((0, c.loc.0, c.loc.1));
                h.score = bits(&r[5]);
                if is_ref {
                    h.set_cigar(&parse_cigar(&format!("{}M", h.len())).unwrap())
                        .unwrap();
                    h.alignment_start_hap_wrt_ref = c.loc.0 - c.ref_start;
                }
                assert_eq!(r[2].parse::<usize>().unwrap(), c.haps.len());
                c.haps.push(h);
            }
            "uvals" => c.vals = rows_of(&r[2]),
            "ubyref" => c.by_ref.push(r[2..].to_vec()),
            "uout" => c.out.push(r[2..].to_vec()),
            "ugroup" => c.groups.push((
                r[2].parse().unwrap(),
                r[3].split(',').map(|x| x.parse().unwrap()).collect(),
            )),
            "umarg" => c.marg = Some(rows_of(&r[2])),
            "uerr" => c.err = Some(r[2].clone()),
            other => panic!("unknown row {other}"),
        }
    }
    (cases, onhp)
}

/// The case's input likelihoods: one read per column, haplotype `i` as allele `i`.
fn input_likelihoods(c: &Case) -> AlleleLikelihoods<usize> {
    let n_reads = c.vals[0].len();
    let reads: Vec<Arc<HcRead>> = (0..n_reads).map(|r| dummy_read(&format!("r{r}"))).collect();
    let mut lk = AlleleLikelihoods::new(
        (0..c.haps.len()).collect(),
        c.haps.iter().position(|h| h.is_ref),
        reads,
    );
    for (a, row) in c.vals.iter().enumerate() {
        for (r, v) in row.iter().enumerate() {
            lk.set(a, r, bits(v));
        }
    }
    lk
}

fn ref_end(c: &Case) -> i32 {
    c.ref_start + c.full_ref.len() as i32 - 1
}

fn hap_row(h: &Haplotype) -> Vec<String> {
    let (_, start, end) = h.location.unwrap();
    vec![
        String::from_utf8(h.bases.clone()).unwrap(),
        h.is_ref.to_string(),
        if h.cigar.is_empty() {
            "-".to_string()
        } else {
            cigar_string(&h.cigar)
        },
        h.alignment_start_hap_wrt_ref.to_string(),
        h.collapsed.to_string(),
        h.uniqueness.to_string(),
        hex(h.score),
        start.to_string(),
        end.to_string(),
    ]
}

#[test]
fn uncollapse_matches_gatk() {
    let (cases, onhp) = cases();
    assert!(cases.len() >= 170, "{} cases", cases.len());
    let mut collapsed = 0;
    for c in &cases {
        let name = &c.name;
        // uncollapseByRef of each non-reference haplotype, both ways
        let loc_ref =
            &c.full_ref[(c.loc.0 - c.ref_start) as usize..=(c.loc.1 - c.ref_start) as usize];
        let mut by_ref = c.by_ref.iter();
        for h in c.haps.iter().filter(|h| !h.is_ref) {
            for rev in [false, true] {
                let want = by_ref.next().unwrap();
                assert_eq!(want[1], if rev { "rev" } else { "fwd" });
                let got = uncollapse_by_ref(&h.bases, loc_ref, c.t, rev).unwrap();
                assert_eq!(
                    [
                        String::from_utf8(got.bases).unwrap(),
                        got.offset.to_string(),
                        got.collapsed.to_string()
                    ],
                    want[2..5],
                    "{name}: uncollapseByRef({}, rev {rev})",
                    want[0]
                );
            }
        }
        assert!(by_ref.next().is_none(), "{name}");

        // uncollapseHmersInHaplotypes
        let unc =
            uncollapse_hmers_in_haplotypes(&c.haps, &c.full_ref, (c.ref_start, ref_end(c)), c.t)
                .unwrap();
        let got: Vec<Vec<String>> = unc
            .iter()
            .enumerate()
            .map(|(i, h)| {
                let mut r = vec![i.to_string()];
                r.extend(hap_row(h));
                r
            })
            .collect();
        assert_eq!(got, c.out, "{name}: uncollapseHmersInHaplotypes");
        collapsed += unc.iter().filter(|h| h.collapsed).count();

        // identicalBySequence, then the whole step with the likelihoods
        let whole = uncollapse_haplotypes(
            input_likelihoods(c),
            &c.haps,
            &c.full_ref,
            (c.ref_start, ref_end(c)),
            c.t,
        );
        if let Some(err) = &c.err {
            let text = err.split_once(": ").unwrap().1;
            match identical_by_sequence(&unc) {
                Err(HcError::Flow(m)) => assert!(m.contains(text), "{name}: {m}"),
                other => panic!("{name}: identicalBySequence gave {other:?}"),
            }
            match whole {
                Err(HcError::Flow(m)) => assert!(m.contains(text), "{name}: {m}"),
                other => panic!("{name}: {:?}", other.map(|(h, _)| h)),
            }
            continue;
        }
        assert_eq!(
            identical_by_sequence(&unc).unwrap(),
            c.groups,
            "{name}: identicalBySequence"
        );
        let (haps, lk) = whole.unwrap();
        let keys: Vec<Vec<String>> = c.groups.iter().map(|(k, _)| c.out[*k].clone()).collect();
        let got: Vec<Vec<String>> = haps
            .iter()
            .map(|h| {
                let mut r = vec![h.uniqueness.to_string()];
                r.extend(hap_row(h));
                r
            })
            .collect();
        assert_eq!(got, keys, "{name}: the marginalised haplotypes");
        assert_eq!(lk.alleles, (0..haps.len()).collect::<Vec<_>>(), "{name}");
        assert_eq!(
            lk.reference_index,
            haps.iter().position(|h| h.is_ref),
            "{name}"
        );
        assert!(lk.reference_index.is_some(), "{name}");
        let got: Vec<Vec<String>> = lk
            .values
            .iter()
            .map(|row| row.iter().map(|&v| hex(v)).collect())
            .collect();
        assert_eq!(&got, c.marg.as_ref().unwrap(), "{name}: marginalize");
    }
    assert!(collapsed > 50, "only {collapsed} collapsed haplotypes");

    for r in &onhp {
        let t: i32 = r[1].parse().unwrap();
        let ofs: i32 = r[3].parse().unwrap();
        let got = on_homopolymer(r[2].as_bytes(), ofs, r[4].as_bytes()[0], t);
        assert_eq!(got.to_string(), r[5], "onHomoPolymer {r:?}");
    }
    assert!(onhp.len() > 1000);
}

/// GATK's `Haplotype.equals` includes the uniqueness value while `hashCode` stays the bases.
#[test]
fn uniqueness_is_part_of_equality() {
    let a = Haplotype::new(b"ACGT", false);
    let mut b = Haplotype::new(b"ACGT", false);
    assert_eq!(a, b);
    b.uniqueness = 1;
    assert_ne!(a, b);
    b.uniqueness = 0;
    b.collapsed = true;
    assert_eq!(a, b, "the collapsed flag is not part of equals");
}

/// The region of the XC test: a 30-base reference, its SNP at position 11 (1-based).
const XC_REF: &[u8] = b"ACGTACGTACGTACGTACGTACGTACGTAC";

fn xc_hap(collapsed: bool) -> Haplotype {
    let mut bases = XC_REF.to_vec();
    bases[10] = b'T';
    let mut h = Haplotype::new(&bases, false);
    h.set_cigar(&parse_cigar("30M").unwrap()).unwrap();
    h.location = Some((0, 1, 30));
    h.collapsed = collapsed;
    h
}

/// The SNP's merged site and its finished call, with the haplotypes in the order given.
fn xc_of(first_collapsed: bool) -> (Option<InfoValue>, Option<InfoValue>) {
    let mut r = Haplotype::new(XC_REF, true);
    r.set_cigar(&parse_cigar("30M").unwrap()).unwrap();
    r.location = Some((0, 1, 30));
    // the two alternate haplotypes differ only by GATK's uniqueness value, as uncollapsed
    // haplotypes may; the first is collapsed or not as asked, the second the other way
    let mut haps = vec![r, xc_hap(first_collapsed), xc_hap(!first_collapsed)];
    haps[2].uniqueness = 2;
    let reads: Vec<Arc<HcRead>> = (0..10)
        .map(|i| Arc::new(hand_read(&format!("x{i}"), 1, "30M", 60)))
        .collect();
    let trimmed = TrimmedAssembly {
        span: (1, 30),
        padded_span: (1, 30),
        haplotypes: haps,
        ref_index: 0,
        reads: reads.clone(),
        filtered_reads: Vec::new(),
        reaches_genotyping: true,
    };
    let mut lk = AlleleLikelihoods::new(vec![0, 1, 2], Some(0), reads.clone());
    for r in 0..10 {
        lk.set(0, r, -10.0);
    }
    let events = genotype_region_events(&trimmed, &lk, &reads, XC_REF, (1, 30), 2).unwrap();
    assert_eq!(events.len(), 1);
    assert_eq!(events[0].loc, 11);
    let merged = events[0].merged.info.get(EXT_COLLAPSED_TAG).cloned();
    let calls = finish_events(events, 2, AnnotationOptions::default()).unwrap();
    let [PendingRecord::Finished(call)] = calls.records.as_slice() else {
        panic!("one finished call expected");
    };
    (merged, call.vc.info.get(EXT_COLLAPSED_TAG).cloned())
}

/// `XC` comes from the first haplotype in list order that carries the event: `Event.equals`
/// ignores the attribute, so `getVariantsFromActiveHaplotypes` keeps the first copy.
#[test]
fn xc_comes_from_first_haplotype_carrying_the_event() {
    assert_eq!(xc_of(false), (None, None));
    let one = Some(InfoValue::Str("1".to_string()));
    assert_eq!(xc_of(true), (one.clone(), one));
}

/// The info entries of a record line.
fn info(record: &str) -> Vec<&str> {
    record.split('\t').nth(7).unwrap().split(';').collect()
}

/// The `(contig, position)` of the records carrying `XC=1`.
fn xc_sites(vcf: &[u8]) -> BTreeMap<(String, u64), ()> {
    records(vcf)
        .iter()
        .filter(|r| info(r).contains(&"XC=1"))
        .map(|r| {
            let f: Vec<&str> = r.split('\t').collect();
            ((f[0].to_string(), f[1].parse().unwrap()), ())
        })
        .collect()
}

/// The `flow_collapse` golden: the records GATK writes with `XC=1` are rgatk's `XC=1` records.
#[test]
#[ignore = "until Task 6 wiring (allele filtering and the flow INFO lines are later tasks)"]
fn flow_collapse_golden_xc_sites() {
    let case = flow_case("flow_collapse");
    let dir = tempfile::tempdir().unwrap();
    let config = HcRunConfig {
        reference: root().join("tests/fixtures/hc").join(&case.reference),
        input: flow_input(&case),
        read_index: None,
        intervals: common::flowcases::intervals_of(&case.args),
        ploidy: case.ploidy,
        output: dir.path().join("flow_collapse.vcf"),
        create_index: false,
        annotations: AnnotationOptions::default(),
        command_line: String::new(),
        add_output_vcf_command_line: true,
        threads: Threads::new(1).unwrap(),
        cancel: CancelFlag::new(),
        gvcf: None,
        tuning: Tuning::default(),
        flow: Some(flow_config_of(&case.args)),
    };
    run_haplotype_caller(&config).unwrap();
    let ours = std::fs::read(&config.output).unwrap();
    let gatk = flow_golden("flow_collapse", "vcf");
    let want = xc_sites(&gatk);
    assert!(!want.is_empty(), "GATK's flow_collapse has no XC=1 record");
    assert_eq!(xc_sites(&ours), want, "the XC=1 sites");
}
