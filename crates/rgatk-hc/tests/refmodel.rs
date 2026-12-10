//! `ReferenceConfidenceModel.calculateRefConfidence` against GATK 4.6.2.0.
//!
//! The cases are `tests/fixtures/hc/refmodel/<case>.sam` and `<case>.fa`
//! (`scripts/gen-hc-pileup-fixtures.py`); every expected line comes from GATK itself:
//! `scripts/oracle/hc-refmodel-fixtures.jsh` runs the real model on the same reads, once with no
//! calls and once with the case's one deletion call, and writes `tests/golden/hc/refmodel/<case>.tsv`
//! (per position: alleles, GT, AD, DP, GQ uncapped and PL, or the call itself).

use std::path::PathBuf;
use std::sync::Arc;

use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::gvcf::GvcfItem;
use rgatk_hc::refmodel::{
    calculate_ref_confidence, ref_confidence_items, RefModelItem, RefSection,
};
use rgatk_hc::variant::{Allele, VariantContext};
use rgatk_hc::HcRead;

const CASES: &[&str] = &[
    "refm_empty",
    "refm_depth_steps",
    "refm_bq6_7",
    "refm_deletion_in_pileup",
    "refm_ins_softclip_adjacent",
    "refm_overlap_mates",
    "refm_indel_inform",
    "refm_gq_over_99",
    "refm_haploid",
    "refm_random",
];

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Case {
    ref_seq: Vec<u8>,
    span: (i32, i32),
    padded: (i32, i32),
    ploidy: usize,
    call: (i32, String, String),
    reads: Vec<Arc<HcRead>>,
}

fn range(s: &str) -> (i32, i32) {
    let (a, b) = s.split_once('-').unwrap();
    (a.parse().unwrap(), b.parse().unwrap())
}

fn load(name: &str) -> Case {
    let dir = root().join("tests/fixtures/hc/refmodel");
    let fa = std::fs::read_to_string(dir.join(format!("{name}.fa"))).unwrap();
    let ref_seq: Vec<u8> = fa
        .lines()
        .filter(|l| !l.starts_with('>'))
        .flat_map(|l| l.trim().bytes())
        .collect();
    let sam = std::fs::read_to_string(dir.join(format!("{name}.sam"))).unwrap();
    let (mut span, mut padded, mut ploidy, mut call) = ((0, 0), (0, 0), 0, None);
    let mut reads = Vec::new();
    for line in sam.lines() {
        if let Some(co) = line.strip_prefix("@CO\trefmodel ") {
            for kv in co.split(' ') {
                let (k, v) = kv.split_once('=').unwrap();
                match k {
                    "span" => span = range(v),
                    "padded" => padded = range(v),
                    "ploidy" => ploidy = v.parse().unwrap(),
                    "call" => {
                        let f: Vec<&str> = v.split(':').collect();
                        call = Some((f[0].parse().unwrap(), f[1].to_string(), f[2].to_string()));
                    }
                    _ => panic!("{k}"),
                }
            }
            continue;
        }
        if line.starts_with('@') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let cigar = parse_cigar(f[5]).unwrap();
        let start: i32 = f[3].parse().unwrap();
        let mut quals: Vec<u8> = f[10].bytes().map(|b| b - 33).collect();
        for tag in &f[11..] {
            if let Some(zq) = tag.strip_prefix("ZQ:Z:") {
                for e in zq.split(',') {
                    let (o, q) = e.split_once(':').unwrap();
                    quals[o.parse::<usize>().unwrap()] = q.parse().unwrap();
                }
            }
        }
        let pnext: i32 = f[7].parse().unwrap();
        reads.push(Arc::new(HcRead {
            name: f[0].as_bytes().to_vec(),
            flags: f[1].parse().unwrap(),
            contig: 0,
            start,
            end: start + reference_length(&cigar) - 1,
            cigar,
            bases: f[9].as_bytes().to_vec(),
            quals,
            mapq: f[4].parse().unwrap(),
            mate_contig: (f[6] != "*").then_some(0),
            mate_start: (pnext != 0).then_some(pnext),
            template_len: f[8].parse().unwrap(),
            data: Data::default(),
        }));
    }
    Case {
        ref_seq,
        span,
        padded,
        ploidy,
        call: call.unwrap(),
        reads,
    }
}

fn call_vc(case: &Case) -> VariantContext {
    let (pos, r, a) = &case.call;
    VariantContext::new(
        0,
        *pos,
        pos + r.len() as i32 - 1,
        vec![
            Allele::create(r.as_bytes(), true).unwrap(),
            Allele::create(a.as_bytes(), false).unwrap(),
        ],
    )
    .unwrap()
}

fn alleles_text(vc: &VariantContext) -> String {
    vc.alleles
        .iter()
        .map(|a| String::from_utf8_lossy(&a.bases).into_owned())
        .collect::<Vec<_>>()
        .join(",")
}

fn join(v: &[i32]) -> String {
    v.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
}

fn describe(run: &str, items: &[RefModelItem], calls: &[VariantContext]) -> Vec<String> {
    items
        .iter()
        .map(|item| match item {
            RefModelItem::Call(i) => {
                let vc = &calls[*i];
                format!("{run}\t{}\t{}\tcall", vc.start, alleles_text(vc))
            }
            RefModelItem::Site { site, ad } => {
                let gt = vec!["0"; usize::from(site.ploidy)].join("/");
                format!(
                    "{run}\t{}\t{},<NON_REF>\tsite\t{gt}\t{}\t{}\t{}\t{}",
                    site.pos,
                    site.ref_base as char,
                    join(ad),
                    site.dp,
                    site.gq,
                    join(&site.pl)
                )
            }
        })
        .collect()
}

fn section<'a>(case: &'a Case, reads: &'a [Arc<HcRead>]) -> RefSection<'a> {
    RefSection {
        contig: 0,
        span: case.span,
        padded_span: case.padded,
        ref_bases: &case.ref_seq[(case.padded.0 - 1) as usize..case.padded.1 as usize],
        reads,
    }
}

fn run_case(name: &str, case: &Case, reads: &[Arc<HcRead>]) -> Vec<String> {
    let sec = section(case, reads);
    let calls = vec![call_vc(case)];
    let mut out = describe(
        "nocall",
        &ref_confidence_items(&sec, &[], case.ploidy).unwrap_or_else(|e| panic!("{name}: {e}")),
        &[],
    );
    out.extend(describe(
        "call",
        &ref_confidence_items(&sec, &calls, case.ploidy).unwrap_or_else(|e| panic!("{name}: {e}")),
        &calls,
    ));
    out
}

#[test]
fn reference_confidence_matches_gatk() {
    let mut failures = Vec::new();
    for name in CASES {
        let case = load(name);
        let golden =
            std::fs::read_to_string(root().join(format!("tests/golden/hc/refmodel/{name}.tsv")))
                .unwrap();
        let want: Vec<&str> = golden.lines().collect();
        let got = run_case(name, &case, &case.reads);
        if got.len() != want.len() {
            failures.push(format!("{name}: {} lines, want {}", got.len(), want.len()));
        }
        let bad: Vec<String> = got
            .iter()
            .zip(&want)
            .filter(|(g, w)| g != *w)
            .map(|(g, w)| format!("{name}:\n  got  {g}\n  want {w}"))
            .collect();
        if !bad.is_empty() {
            failures.push(format!(
                "{name}: {} differing lines, first:\n{}",
                bad.len(),
                bad[..bad.len().min(5)].join("\n")
            ));
        }
        // The model sorts the reads itself (ReadCoordinateComparator): input order is irrelevant.
        let mut reversed = case.reads.clone();
        reversed.reverse();
        assert_eq!(
            run_case(name, &case, &reversed),
            got,
            "{name}: reversed input"
        );
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn gvcf_items_wrap_the_model_output() {
    let case = load("refm_indel_inform");
    let sec = section(&case, &case.reads);
    let calls = vec![call_vc(&case)];
    let items = ref_confidence_items(&sec, &calls, case.ploidy).unwrap();
    let gvcf = calculate_ref_confidence(&sec, &calls, case.ploidy).unwrap();
    assert_eq!(items.len(), gvcf.len());
    for (i, g) in items.iter().zip(&gvcf) {
        match (i, g) {
            (RefModelItem::Site { site, .. }, GvcfItem::Site(s)) => assert_eq!(site, s),
            (RefModelItem::Call(k), GvcfItem::Record(vc)) => assert_eq!(&calls[*k], &**vc),
            _ => panic!("kind mismatch"),
        }
    }
}

#[test]
fn rejects_a_reference_of_the_wrong_length() {
    let case = load("refm_empty");
    let mut sec = section(&case, &case.reads);
    sec.ref_bases = &sec.ref_bases[1..];
    assert!(ref_confidence_items(&sec, &[], 2).is_err());
}
