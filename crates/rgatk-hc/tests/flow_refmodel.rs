//! `rgatk_hc::refmodel::ref_confidence_items_in` with the normal and the flow flags against GATK
//! 4.6.2.0's `ReferenceConfidenceModel.calculateRefConfidence`: `tests/data/flow_refmodel.tsv`,
//! section `refmodel` of `scripts/oracle/hc-flow-fixtures.jsh` (the format is described there).
//!
//! The reads are the SAM lines of the fixture, parsed here by noodles (which keeps the bases as
//! written, as the script sets them back after htsjdk's parser) with the `ZQ` qualities applied.
//! Every case runs at ploidy 1 and 2 under [`RefModelFlags::NORMAL`] and [`RefModelFlags::FLOW`];
//! a site is compared on its reference base, AD, DP, GQ and PL, and a GATK exception by its
//! message.

mod common;

use std::collections::BTreeMap;
use std::sync::Arc;

use common::fixture;
use noodles::sam;
use rgatk_hc::activity::calc_genotype_likelihoods_of_ref_vs_any_in;
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::finalize::{ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG};
use rgatk_hc::flow::{EngineMode, FlowConfig};
use rgatk_hc::pileup::pileups_over_span;
use rgatk_hc::refmodel::{ref_confidence_items_in, RefModelFlags, RefModelItem, RefSection};
use rgatk_hc::variant::VariantContext;
use rgatk_hc::HcRead;

use noodles::sam::alignment::record_buf::data::field::Value;

struct Case {
    name: String,
    span: (i32, i32),
    padded: (i32, i32),
    reads: Vec<String>,
}

struct Fixture {
    header: Vec<String>,
    ref_seq: Vec<u8>,
    cases: Vec<Case>,
    /// (case, normal|flow, ploidy) -> the site rows (`pos\tref\tAD\tDP\tGQ\tPL`) or `Err(msg)`.
    expected: BTreeMap<(String, String, usize), Result<Vec<String>, String>>,
}

fn load() -> Fixture {
    let text = fixture("flow_refmodel.tsv");
    let mut fx = Fixture {
        header: Vec::new(),
        ref_seq: Vec::new(),
        cases: Vec::new(),
        expected: BTreeMap::new(),
    };
    for line in text.lines() {
        let f: Vec<&str> = line.splitn(2, '\t').collect();
        let rest = f[1];
        match f[0] {
            "header" => fx.header.push(rest.to_string()),
            "ref" => fx.ref_seq = rest.as_bytes().to_vec(),
            "case" => {
                let c: Vec<&str> = rest.split('\t').collect();
                let n = |i: usize| c[i].parse::<i32>().unwrap();
                fx.cases.push(Case {
                    name: c[0].to_string(),
                    span: (n(1), n(2)),
                    padded: (n(3), n(4)),
                    reads: Vec::new(),
                });
            }
            "read" => {
                let (case, sam_line) = rest.split_once('\t').unwrap();
                let c = fx.cases.last_mut().unwrap();
                assert_eq!(c.name, case);
                c.reads.push(sam_line.to_string());
            }
            "site" | "exc" => {
                let c: Vec<&str> = rest.splitn(4, '\t').collect();
                let key = (c[0].to_string(), c[1].to_string(), c[2].parse().unwrap());
                let entry = fx.expected.entry(key).or_insert_with(|| Ok(Vec::new()));
                if f[0] == "exc" {
                    // "<class>: <message>"
                    let msg = c[3].split_once(": ").unwrap().1.to_string();
                    *entry = Err(msg);
                } else {
                    entry.as_mut().unwrap().push(c[3].to_string());
                }
            }
            other => panic!("unknown row {other}"),
        }
    }
    fx
}

/// The case's SAM lines as reads: noodles keeps the bases as written; `ZQ` sets qualities.
fn parse_reads(header: &[String], lines: &[String]) -> Vec<Arc<HcRead>> {
    let mut text = String::new();
    for l in header.iter().chain(lines) {
        text.push_str(l);
        text.push('\n');
    }
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let hdr = reader.read_header().unwrap();
    let reads: Vec<Arc<HcRead>> = reader
        .record_bufs(&hdr)
        .map(|r| {
            let r = r.unwrap();
            let cigar: Vec<_> = r
                .cigar()
                .as_ref()
                .iter()
                .map(|op| (op.kind(), op.len() as u32))
                .collect();
            let start = r.alignment_start().map_or(0, |p| usize::from(p) as i32);
            let mut quals = r.quality_scores().as_ref().to_vec();
            if let Some(Value::String(zq)) = r.data().get(b"ZQ") {
                for e in zq.to_string().split(',') {
                    let (o, q) = e.split_once(':').unwrap();
                    quals[o.parse::<usize>().unwrap()] = q.parse().unwrap();
                }
            }
            Arc::new(HcRead {
                name: r.name().unwrap().to_vec(),
                flags: u16::from(r.flags()),
                contig: r.reference_sequence_id().unwrap(),
                start,
                end: start + reference_length(&cigar) - 1,
                cigar,
                bases: r.sequence().as_ref().to_vec(),
                quals,
                mapq: r.mapping_quality().map_or(255, u8::from),
                mate_contig: r.mate_reference_sequence_id(),
                mate_start: r.mate_alignment_start().map(|p| usize::from(p) as i32),
                template_len: r.template_length(),
                data: r.data().clone(),
            })
        })
        .collect();
    assert_eq!(reads.len(), lines.len());
    reads
}

fn join(v: &[i32]) -> String {
    v.iter().map(i32::to_string).collect::<Vec<_>>().join(",")
}

fn describe(items: &[RefModelItem]) -> Vec<String> {
    items
        .iter()
        .map(|item| match item {
            RefModelItem::Site { site, ad } => format!(
                "{}\t{}\t{}\t{}\t{}\t{}",
                site.pos,
                site.ref_base as char,
                join(ad),
                site.dp,
                site.gq,
                join(&site.pl)
            ),
            RefModelItem::Call(k) => panic!("no calls were given, got call {k}"),
        })
        .collect()
}

#[test]
fn flow_ref_vs_any_matches_gatk() {
    let fx = load();
    let mut failures = Vec::new();
    let mut runs = 0;
    let mut excs = 0;
    for case in &fx.cases {
        let reads = parse_reads(&fx.header, &case.reads);
        let sec = RefSection {
            contig: 0,
            span: case.span,
            padded_span: case.padded,
            ref_bases: &fx.ref_seq[(case.padded.0 - 1) as usize..case.padded.1 as usize],
            reads: &reads,
        };
        for (mode, flags) in [
            ("normal", RefModelFlags::NORMAL),
            ("flow", RefModelFlags::FLOW),
        ] {
            for ploidy in 1..=2usize {
                let key = (case.name.clone(), mode.to_string(), ploidy);
                let want = fx
                    .expected
                    .get(&key)
                    .unwrap_or_else(|| panic!("no rows for {key:?}"));
                let got = ref_confidence_items_in(&sec, &[] as &[VariantContext], ploidy, flags);
                runs += 1;
                match (want, got) {
                    (Ok(rows), Ok(items)) => {
                        let got = describe(&items);
                        if &got != rows {
                            failures.push(format!("{key:?}\n  want {rows:?}\n  got  {got:?}"));
                        }
                    }
                    (Err(msg), Err(e)) => {
                        excs += 1;
                        if !e.to_string().contains(msg.as_str()) {
                            failures.push(format!("{key:?}: want error {msg:?}, got {e}"));
                        }
                    }
                    (Ok(_), Err(e)) => failures.push(format!("{key:?}: unexpected error {e}")),
                    (Err(msg), Ok(_)) => failures.push(format!("{key:?}: want error {msg:?}")),
                }
            }
        }
    }
    assert_eq!(runs, fx.expected.len());
    assert!(excs >= 4, "the fixture's exception runs: {excs}");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

fn hand_read(name: &str, cigar: &str, quals: Vec<u8>) -> Arc<HcRead> {
    let cigar = parse_cigar(cigar).unwrap();
    let n = quals.len();
    let mut data = noodles::sam::alignment::record_buf::Data::default();
    data.insert(ORIGINAL_SOFTCLIP_START_TAG, Value::Int32(1));
    data.insert(ORIGINAL_SOFTCLIP_END_TAG, Value::Int32(n as i32));
    Arc::new(HcRead {
        name: name.as_bytes().to_vec(),
        flags: 0,
        contig: 0,
        start: 1,
        end: reference_length(&cigar),
        cigar,
        bases: vec![b'A'; n],
        quals,
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    })
}

/// `BASE_QUAL_THRESHOLD` stays 6 under the flow flags, whatever `-mbq` is (RCM:87, 280): a q6
/// base is skipped and a q7 base counted, through the model and through the likelihood call.
#[test]
fn model_threshold_stays_six() {
    let reads = vec![
        hand_read("q6", "5M", vec![6; 5]),
        hand_read("q7", "5M", vec![7; 5]),
    ];
    let ref_bases = b"AAAAA";
    let sec = RefSection {
        contig: 0,
        span: (1, 5),
        padded_span: (1, 5),
        ref_bases,
        reads: &reads,
    };
    let items =
        ref_confidence_items_in(&sec, &[] as &[VariantContext], 2, RefModelFlags::FLOW).unwrap();
    for item in &items {
        let RefModelItem::Site { site, ad } = item else {
            panic!("a call")
        };
        assert_eq!((site.dp, *ad), (1, [1, 0]), "at {}", site.pos);
    }
    let pileups = pileups_over_span(&reads, 1, 1).unwrap();
    let r = calc_genotype_likelihoods_of_ref_vs_any_in(
        2,
        &pileups[0].elements,
        &reads,
        b'A',
        6,
        None,
        true,
        RefModelFlags::FLOW,
        1,
    )
    .unwrap();
    assert_eq!(r.dp(), 1);
}

#[test]
fn flags_of_mode() {
    assert_eq!(
        RefModelFlags::NORMAL,
        RefModelFlags {
            flow_based_model: false,
            use_soft_clipped_bases: true
        }
    );
    assert_eq!(
        RefModelFlags::FLOW,
        RefModelFlags {
            flow_based_model: true,
            use_soft_clipped_bases: false
        }
    );
    assert_eq!(
        RefModelFlags::of(&EngineMode::Normal),
        RefModelFlags::NORMAL
    );
    assert_eq!(
        RefModelFlags::of(&EngineMode::Flow(FlowConfig::ADVANCED)),
        RefModelFlags::FLOW
    );
}
