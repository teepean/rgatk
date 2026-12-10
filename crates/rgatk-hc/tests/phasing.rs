//! Physical phasing (`rgatk_hc::phasing::phase_calls`) against GATK 4.6.2.0's
//! `AssemblyBasedCallerUtils.phaseCalls`.
//!
//! `tests/data/phasing_cases.tsv` was written by `scripts/oracle/hc-phasing-fixtures.jsh`: the hand
//! cases (two hets in phase, in opposite phase, a hom-var with hets, an unphasable triple (the
//! in-phase abandon-all `clear()`), a region abandoned by the out-of-phase `clear()`, a call
//! whose extended alleles match no event, a group whose first call's ALT0 is `*`, reversed `*` and
//! `<NON_REF>` hets, no-call / mixed / hom-ref genotypes in a group, two groups in one region, a
//! call with two site-specific alternates, an uncalled haplotype, indels, one call, no calls)
//! and 1500 generated regions (1517 lines). Each line is one region (haplotype events, called
//! haplotypes, calls) with GATK's phased result; see the script for the format.

use std::collections::BTreeSet;

use rgatk_hc::events::{Event, EventMap};
use rgatk_hc::phasing::phase_calls;
use rgatk_hc::variant::{Allele, Genotype, VariantContext};

struct Case {
    name: String,
    event_maps: Vec<EventMap>,
    called: BTreeSet<usize>,
    calls: Vec<VariantContext>,
    expected: String,
}

fn parse_case(line: &str) -> Case {
    let f: Vec<&str> = line.split('\t').collect();
    assert_eq!(f.len(), 5, "{line}");
    let event_maps = f[1]
        .split(';')
        .map(|h| {
            let events = if h == "-" {
                Vec::new()
            } else {
                h.split(',')
                    .map(|e| {
                        let p: Vec<&str> = e.split(':').collect();
                        Event::new(0, p[0].parse().unwrap(), p[1].as_bytes(), p[2].as_bytes())
                            .unwrap()
                    })
                    .collect()
            };
            EventMap::new(events).unwrap()
        })
        .collect();
    let called = if f[2] == "-" {
        BTreeSet::new()
    } else {
        f[2].split(',').map(|i| i.parse().unwrap()).collect()
    };
    let calls = if f[3].is_empty() {
        Vec::new()
    } else {
        f[3].split(';')
            .map(|c| {
                let p: Vec<&str> = c.split(':').collect();
                let start: i32 = p[0].parse().unwrap();
                let names: Vec<&str> = p[1].split(',').collect();
                let alleles: Vec<Allele> = names
                    .iter()
                    .enumerate()
                    .map(|(k, a)| Allele::create(a.as_bytes(), k == 0).unwrap())
                    .collect();
                let end = start + names[0].len() as i32 - 1;
                let mut vc = VariantContext::new(0, start, end, alleles).unwrap();
                vc.genotype = Some(Genotype {
                    alleles: p[2]
                        .split('/')
                        .map(|a| (a != ".").then(|| a.parse().unwrap()))
                        .collect(),
                    ..Default::default()
                });
                vc
            })
            .collect()
    };
    Case {
        name: f[0].to_owned(),
        event_maps,
        called,
        calls,
        expected: f[4].to_owned(),
    }
}

/// A phased call as the oracle writes it: `<GT>` or `<GT>:<PGT>:<PID>:<PS>`.
fn describe(vc: &VariantContext) -> String {
    let g = vc.genotype.as_ref().unwrap();
    let gt: Vec<String> = g
        .alleles
        .iter()
        .map(|a| a.map_or(".".to_owned(), |i| i.to_string()))
        .collect();
    let gt = gt.join(if g.phased { "|" } else { "/" });
    match (&g.pgt, &g.pid, g.ps) {
        (None, None, None) => gt,
        (Some(pgt), Some(pid), Some(ps)) => format!("{gt}:{pgt}:{pid}:{ps}"),
        other => panic!("partial phasing attributes {other:?}"),
    }
}

fn cases() -> Vec<Case> {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/phasing_cases.tsv");
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(parse_case)
        .collect()
}

#[test]
fn phase_calls_matches_gatk() {
    let cases = cases();
    assert_eq!(cases.len(), 1517);
    let mut failures = Vec::new();
    let mut phased_cases = 0;
    for case in cases {
        let before = case.calls.clone();
        let got = phase_calls(case.calls, &case.called, &case.event_maps).unwrap();
        assert_eq!(got.len(), before.len(), "{}", case.name);
        // only the genotype changes
        for (g, b) in got.iter().zip(&before) {
            assert_eq!(
                (g.start, &g.alleles, &g.info, g.qual),
                (b.start, &b.alleles, &b.info, b.qual)
            );
        }
        let text: Vec<String> = got.iter().map(describe).collect();
        let text = text.join(";");
        if text.contains('|') {
            phased_cases += 1;
        }
        if text != case.expected {
            failures.push(format!("{}: got {text}, GATK {}", case.name, case.expected));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert!(phased_cases > 400, "{phased_cases}");
}

/// The hand cases cover what they are named for (checked on GATK's results).
#[test]
fn hand_cases_cover_the_designed_situations() {
    let cases = cases();
    let expected = |name: &str| {
        cases
            .iter()
            .find(|c| c.name == name)
            .unwrap_or_else(|| panic!("{name}"))
            .expected
            .clone()
    };
    assert_eq!(
        expected("opposite_phase"),
        "0|1:0|1:100_A_G:100;1|0:1|0:100_A_G:100"
    );
    assert_eq!(expected("unphasable_triple"), "0/1;0/1;1/1");
    assert!(expected("extended_alleles").starts_with("0/1;0|1:0|1:110_C_T:110"));
    assert!(expected("star_alt0").contains(":105_C_*:105"));
    assert!(expected("star_het_reversed").ends_with(";2|1:1|0:100_A_G:100"));
    assert!(expected("nocall_homref_in_group").contains(";.|.:"));
    assert!(expected("two_groups").contains(":104_C_T:104"));
    // the out-of-phase abandon-all clear(): 100 and 101 are in phase, yet nothing is phased
    assert_eq!(expected("out_of_phase_unphasable"), "0/1;0/1;0/1;0/1");
}

/// A called haplotype outside the event maps is an internal error, not a panic.
#[test]
fn unknown_called_haplotype_is_an_error() {
    let called: BTreeSet<usize> = [0, 2].into_iter().collect();
    let maps = vec![EventMap::default(), EventMap::default()];
    assert!(phase_calls(Vec::new(), &called, &maps).is_err());
}
