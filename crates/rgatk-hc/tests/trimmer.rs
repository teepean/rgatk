// Ported from GATK 4.6.2.0 GATKVariantContextUtilsUnitTest.java and AssemblyResultSetUnitTest.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Region trimming and the per-region pipeline against GATK 4.6.2.0:
//!
//! - 3,000 generated assembly regions (`tests/common/asmgen.rs`, with the read changes of
//!   `scripts/oracle/hc-region-trim-fixtures.jsh`) through [`assemble_region`]: the assembled
//!   events, the trimmer's spans, the trimmed haplotypes, the genotyping reads after stub removal
//!   and `filterNonPassingReads`, the filtered reads and whether the region reaches genotyping,
//!   compared with GATK's real `getVariationEvents`, `AssemblyRegionTrimmer.trim`,
//!   `AssemblyRegion.trim` and `AssemblyResultSet.trimTo` (`tests/data/region_trim_values.tsv`
//!   explicit for 200 cases, `region_trim_digests.tsv` for all);
//! - `GATKVariantContextUtilsUnitTest`'s repeat-unit cases (the biallelic ones);
//! - `AssemblyResultSetUnitTest.testTrimTo`, and hand cases for trimming, `trimTo` and the
//!   pipeline's early exits.

mod common;

use std::collections::BTreeMap;
use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, write_fasta, N_CASES};
use common::{fixture, Fnv64};
use rgatk_hc::assembler::AssemblyResultSet;
use rgatk_hc::cigar::{cigar_string, parse_cigar};
use rgatk_hc::events::{variation_events, Event};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::region_assembly::{
    assemble_region, trim_assembly, trim_haplotypes, trim_region_reads, unclipped_read_length,
    RegionAssembly,
};
use rgatk_hc::trimmer::{
    find_number_of_repetitions, find_repeated_substring, get_num_tandem_repeat_units, trim, Flank,
    TrimResult,
};
use rgatk_hc::{AssemblyRegion, HcError, HcRead};

// ---- the generated regions against GATK ----------------------------------------------------

fn diff_bases(h: &[u8], r: &[u8]) -> String {
    let max = h.len().min(r.len());
    let mut p = 0;
    while p < max && h[p] == r[p] {
        p += 1;
    }
    let mut sfx = 0;
    while sfx < max - p && h[h.len() - 1 - sfx] == r[r.len() - 1 - sfx] {
        sfx += 1;
    }
    format!(
        "~{p}:{}:{sfx}",
        String::from_utf8_lossy(&h[p..h.len() - sfx])
    )
}

fn hap_text(h: &Haplotype, ref_bases: &[u8]) -> String {
    format!(
        "{}|{}|{}|{:016x}|{}",
        if h.is_ref { "R" } else { "A" },
        cigar_string(&h.cigar),
        h.alignment_start_hap_wrt_ref,
        if h.score.is_nan() {
            0x7ff8_0000_0000_0000
        } else {
            h.score.to_bits()
        },
        if h.is_ref {
            String::from_utf8_lossy(&h.bases).into_owned()
        } else {
            diff_bases(&h.bases, ref_bases)
        }
    )
}

fn events_text(events: &[Event]) -> String {
    events
        .iter()
        .map(|e| {
            format!(
                "{}:{}>{}",
                e.start,
                String::from_utf8_lossy(&e.ref_allele),
                String::from_utf8_lossy(&e.alt_allele)
            )
        })
        .collect::<Vec<_>>()
        .join(",")
}

fn case_text(result: &Result<Option<RegionAssembly>, HcError>) -> String {
    let ra = match result {
        Err(_) => return "EXC".into(),
        Ok(None) => return "NOREADS".into(),
        Ok(Some(ra)) => ra,
    };
    let ev = events_text(&ra.events);
    let Some(t) = &ra.trimmed else {
        return format!("{ev} | NOVAR");
    };
    let ref_bases = &t.haplotypes[t.ref_index].bases;
    let haps: Vec<String> = t
        .haplotypes
        .iter()
        .map(|h| hap_text(h, ref_bases))
        .collect();
    let reads: Vec<String> = t
        .reads
        .iter()
        .map(|r| format!("{}@{}:{}", r.name_str(), r.start, cigar_string(&r.cigar)))
        .collect();
    let filtered: Vec<String> = t.filtered_reads.iter().map(|r| r.name_str()).collect();
    format!(
        "{ev} | {}-{} {}-{} | {} | {} | {} | {} | {}",
        t.span.0,
        t.span.1,
        t.padded_span.0,
        t.padded_span.1,
        t.haplotypes.len(),
        haps.join(" ; "),
        reads.join(","),
        filtered.join(","),
        if t.reaches_genotyping { "1" } else { "0" }
    )
}

/// Every case's region (with the jsh's read changes) and its pipeline result.
fn run_all() -> Vec<(AssemblyRegion, Result<Option<RegionAssembly>, HcError>)> {
    let cases = gen_cases();
    let (_dir, reference) = write_fasta(&cases);
    let header = header();
    let mut out = Vec::with_capacity(N_CASES);
    for (i, c) in cases.iter().enumerate() {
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
            region.reads.push(Arc::new(r));
        }
        let result = assemble_region(&region, &header);
        out.push((region, result));
    }
    out
}

#[test]
fn region_pipeline_matches_gatk() {
    let results = run_all();
    let texts: Vec<String> = results.iter().map(|(_, r)| case_text(r)).collect();

    let values = fixture("region_trim_values.tsv");
    let mut n = 0;
    for line in values.lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        assert_eq!(f[0], "case");
        let i: usize = f[1].parse().unwrap();
        assert_eq!(texts[i], f[2], "case {i}");
        n += 1;
    }
    assert_eq!(n, 200);

    let digests = fixture("region_trim_digests.tsv");
    let mut mismatches = Vec::new();
    let mut want_total = None;
    for line in digests.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_CASES);
            want_total = Some(f[2].to_string());
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        let mut one = Fnv64::new();
        one.bytes(texts[i].as_bytes());
        if format!("{:016x}", one.finish()) != f[1] {
            mismatches.push(i);
        }
    }
    assert!(
        mismatches.is_empty(),
        "cases differing from GATK: {mismatches:?}"
    );
    let mut total = Fnv64::new();
    for t in &texts {
        total.bytes(t.as_bytes());
        total.bytes(b"\n");
    }
    assert_eq!(format!("{:016x}", total.finish()), want_total.unwrap());

    // what the fixtures exercise (counted on the GATK-equal results)
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    let mut bump = |k: &'static str| *counts.entry(k).or_default() += 1;
    for (region, result) in &results {
        let Ok(Some(ra)) = result else {
            bump("error");
            continue;
        };
        let Some(t) = &ra.trimmed else {
            if ra.events.is_empty() {
                bump("no events");
            } else {
                bump("events outside the active span only");
            }
            continue;
        };
        let contig_len = region.contig_ref.len() as i32;
        let window =
            &region.contig_ref[(region.padded_start - 1) as usize..region.padded_end as usize];
        let in_span: Vec<&Event> = ra
            .events
            .iter()
            .filter(|e| e.start <= region.span.end && e.end >= region.span.start)
            .collect();
        if in_span.len() < ra.events.len() {
            bump("events outside the active span ignored");
        }
        if in_span.iter().any(|e| e.start < region.span.start) {
            bump("event starting before the active span");
        }
        if in_span.iter().any(|e| {
            e.is_indel()
                && get_num_tandem_repeat_units(
                    &e.ref_allele,
                    &e.alt_allele,
                    &window[(e.start + 1 - region.padded_start) as usize..],
                )
                .is_some()
        }) {
            bump("STR padding");
        }
        if in_span.iter().any(|e| e.is_indel()) {
            bump("indel padding");
        }
        if t.padded_span.0 == 1 {
            bump("trimmed padded span at the contig start");
        }
        if t.padded_span.1 == contig_len {
            bump("trimmed padded span at the contig end");
        }
        if t.padded_span.0 == region.padded_start || t.padded_span.1 == region.padded_end {
            bump("trimmed padded span clipped to the region's");
        }
        let trimmed: Vec<Option<Haplotype>> = ra
            .untrimmed
            .haplotypes
            .iter()
            .map(|h| h.trim(t.padded_span.0, t.padded_span.1, true).unwrap())
            .collect();
        if trimmed.iter().any(Option::is_none) {
            bump("haplotype lost by trimming");
        }
        let ref_trimmed = trimmed[ra.untrimmed.ref_index].as_ref().unwrap();
        if trimmed.iter().enumerate().any(|(k, h)| {
            k != ra.untrimmed.ref_index && h.as_ref().is_some_and(|h| h.bases == ref_trimmed.bases)
        }) {
            bump("alternate merged into the reference");
        }
        let mut alt_trimmed: Vec<&[u8]> = trimmed
            .iter()
            .enumerate()
            .filter(|&(k, _)| k != ra.untrimmed.ref_index)
            .filter_map(|(_, h)| h.as_ref().map(|h| h.bases.as_slice()))
            .filter(|b| *b != ref_trimmed.bases.as_slice())
            .collect();
        let n_alt = alt_trimmed.len();
        alt_trimmed.sort();
        alt_trimmed.dedup();
        if alt_trimmed.len() < n_alt {
            bump("alternates merged");
        }
        // the untrimmed set's region reads are dropped after trimming: finalise them again
        let region_reads = rgatk_hc::finalize::finalize_region(region).unwrap();
        let clipped = trim_region_reads(&region_reads, t.padded_span).unwrap();
        if clipped.iter().any(|r| unclipped_read_length(r) < 10) {
            bump("read stubs removed");
        }
        if t.filtered_reads.iter().any(|r| r.mapq < 20) {
            bump("filtered for mapping quality");
        }
        if t.filtered_reads
            .iter()
            .any(|r| r.flags & 1 != 0 && r.mate_contig != Some(r.contig))
        {
            bump("filtered for the mate's contig");
        }
        if t.reaches_genotyping {
            bump("reaches genotyping");
        } else {
            bump("trimmed but not genotyped");
            if t.haplotypes.len() == 1 {
                bump("trimmed to the reference alone");
            }
            if t.reads.is_empty() {
                bump("no reads left");
            }
        }
    }
    eprintln!("region trim fixture coverage: {counts:#?}");
    for key in [
        "error",
        "no events",
        "events outside the active span only",
        "events outside the active span ignored",
        "event starting before the active span",
        "STR padding",
        "indel padding",
        "trimmed padded span at the contig start",
        "trimmed padded span at the contig end",
        "trimmed padded span clipped to the region's",
        "haplotype lost by trimming",
        "alternate merged into the reference",
        "alternates merged",
        "read stubs removed",
        "filtered for mapping quality",
        "filtered for the mate's contig",
        "reaches genotyping",
        "trimmed but not genotyped",
    ] {
        assert!(
            counts.get(key).copied().unwrap_or(0) > 0,
            "no fixture case for {key}"
        );
    }
}

// ---- GATKVariantContextUtilsUnitTest ----------------------------------------------------------

#[test]
fn find_number_of_repetitions_cases() {
    let f =
        |u: &str, t: &str, lead: bool| find_number_of_repetitions(u.as_bytes(), t.as_bytes(), lead);
    assert_eq!(f("AT", "GATAT", false), 2);
    assert_eq!(f("AT", "GATAT", true), 0);
    assert_eq!(f("A", "ATATG", true), 1);
    assert_eq!(f("AT", "ATATG", true), 2);
    assert_eq!(f("CCC", "CCCCCCCC", true), 2);
    assert_eq!(f("CCC", "CCCCCCCC", false), 2);
    assert_eq!(f("ATG", "ATGATGATGATG", true), 4);
    assert_eq!(f("G", "ATGATGATGATG", true), 0);
    assert_eq!(f("T", "T", true), 1);
    assert_eq!(f("AT", "ATGATGATCATG", true), 1);
    assert_eq!(f("CCCCCCCC", "CCC", true), 0);
    assert_eq!(f("AT", "AT", true), 1);
    assert_eq!(f("AT", "", true), 0);
    assert_eq!(f("ATG", "ATGATGATGATG", false), 4);
    assert_eq!(f("G", "ATGATGATGATG", false), 1);
    assert_eq!(f("T", "T", false), 1);
    assert_eq!(f("AT", "ATGATGATCATG", false), 0);
    assert_eq!(f("CCCCCCCC", "CCC", false), 0);
    assert_eq!(f("AT", "AT", false), 1);
    assert_eq!(f("AT", "", false), 0);
}

#[test]
fn repeat_units() {
    assert_eq!(find_repeated_substring(b"ATG"), 3);
    assert_eq!(find_repeated_substring(b"AAA"), 1);
    assert_eq!(find_repeated_substring(b"CACACAC"), 7);
    assert_eq!(find_repeated_substring(b"CACACA"), 2);
    assert_eq!(find_repeated_substring(b"CATGCATG"), 4);
    assert_eq!(find_repeated_substring(b"AATAATA"), 7);
    assert_eq!(find_repeated_substring(b""), 1);

    let units = |r: &str, a: &str, ctx: &str| {
        get_num_tandem_repeat_units(r.as_bytes(), a.as_bytes(), ctx.as_bytes())
            .map(|(n, u)| (n, String::from_utf8(u).unwrap()))
    };
    // A*,ATC, context = ATC ATC ATC : (ATC)3 -> (ATC)4
    let ctx = "ATCATCATCGGA";
    assert_eq!(units("A", "AATC", ctx), Some((vec![3, 4], "ATC".into())));
    // ATC*,A,ATCATC taken one alternate at a time
    assert_eq!(units("AATC", "A", ctx), Some((vec![3, 2], "ATC".into())));
    assert_eq!(
        units("AATC", "AATCATC", ctx),
        Some((vec![3, 4], "ATC".into()))
    );
    // simple non-tandem deletion: CCCC*, -
    assert_eq!(
        units("ACCCC", "A", "CCCCCCCCATG"),
        Some((vec![8, 4], "C".into()))
    );
    // CCCC*,CC,-,CCCCCC, context = CCC: (C)7 -> (C)5,(C)3,(C)9
    let ctx = "CCCCCCCAGAGAGAG";
    assert_eq!(units("ACCCC", "ACC", ctx), Some((vec![7, 5], "C".into())));
    assert_eq!(units("ACCCC", "A", ctx), Some((vec![7, 3], "C".into())));
    assert_eq!(
        units("ACCCC", "ACCCCCC", ctx),
        Some((vec![7, 9], "C".into()))
    );
    // GAGA*,-,GAGAGAGA
    let ctx = "GAGAGAGAGATTT";
    assert_eq!(units("AGAGA", "A", ctx), Some((vec![5, 3], "GA".into())));
    assert_eq!(
        units("AGAGA", "AGAGAGAGA", ctx),
        Some((vec![5, 7], "GA".into()))
    );
    // not an indel, not a repeat of the context
    assert_eq!(units("A", "C", ctx), None);
    assert_eq!(units("A", "ATT", "GAGAGA"), None);
}

// ---- trimming hand cases ----------------------------------------------------------------------

/// A contig of `len` bases cycling a non-repetitive 7-mer, with `insert` placed at `at` (1-based).
fn contig(len: usize, insert: &[u8], at: usize) -> Arc<[u8]> {
    let pattern = b"ACGGTCA";
    let mut c: Vec<u8> = (0..len).map(|i| pattern[i % pattern.len()]).collect();
    c[at - 1..at - 1 + insert.len()].copy_from_slice(insert);
    Arc::from(c)
}

fn region(contig_ref: Arc<[u8]>, start: i32, end: i32) -> AssemblyRegion {
    let span = RegionSpan {
        contig: 0,
        start,
        end,
        active: true,
    };
    AssemblyRegion::with_reference(span, span.contig, contig_ref)
}

/// An event with its reference allele taken from the contig.
fn event_at(c: &[u8], start: i32, ref_len: usize, alt: &[u8]) -> Event {
    let r = &c[(start - 1) as usize..(start - 1) as usize + ref_len];
    Event::new(0, start, r, alt).unwrap()
}

#[test]
fn snp_and_indel_padding() {
    let c = contig(2000, b"", 1);
    let r = region(Arc::clone(&c), 1000, 1100); // padded 900-1200
    let snp = event_at(&c, 1050, 1, b"T");
    assert_eq!(
        trim(&r, std::slice::from_ref(&snp)).unwrap(),
        TrimResult {
            variant_span: Some((1050, 1050)),
            padded_span: Some((1030, 1070)),
            // the flanks padded by 100 within the region's padded span 900-1200
            left_flank: Some(Flank {
                span: (1000, 1049),
                padded_span: (900, 1149),
            }),
            right_flank: Some(Flank {
                span: (1051, 1100),
                padded_span: (951, 1200),
            }),
        }
    );
    // a 3-base deletion (no repeat: ACGGTCA cycles) pads 75 around 1060-1063
    let del = event_at(&c, 1060, 4, &c[1059..1060]);
    assert_eq!(del.end, 1063);
    assert_eq!(
        trim(&r, &[snp.clone(), del]).unwrap(),
        TrimResult {
            variant_span: Some((1050, 1063)),
            padded_span: Some((985, 1138)),
            left_flank: Some(Flank {
                span: (1000, 1049),
                padded_span: (900, 1149),
            }),
            right_flank: Some(Flank {
                span: (1064, 1100),
                padded_span: (964, 1200),
            }),
        }
    );
    // events outside the active span are ignored; none left is no variation
    let outside = event_at(&c, 950, 1, b"G");
    assert_eq!(
        trim(&r, &[outside]).unwrap(),
        TrimResult {
            variant_span: None,
            padded_span: None,
            left_flank: None,
            right_flank: None,
        }
    );
    // a deletion starting before the span: the variant span is clipped to the active span
    let before = event_at(&c, 995, 11, &c[994..995]);
    let t = trim(&r, &[before]).unwrap();
    assert_eq!(t.variant_span, Some((1000, 1005)));
    assert_eq!(t.padded_span, Some((920, 1080)));
    // the variant span starts at the region start: no left flank
    assert_eq!(t.left_flank, None);
    assert_eq!(
        t.right_flank,
        Some(Flank {
            span: (1006, 1100),
            padded_span: (906, 1200),
        })
    );
    // an event reaching past the region end: no right flank
    let past_end = event_at(&c, 1095, 11, &c[1094..1095]);
    let t = trim(&r, &[past_end]).unwrap();
    assert_eq!(t.variant_span, Some((1095, 1100)));
    assert_eq!(t.right_flank, None);
    assert_eq!(
        t.left_flank,
        Some(Flank {
            span: (1000, 1094),
            padded_span: (900, 1194),
        })
    );
    // near the contig start the flank padding stops at 1 (and at the region's padded span)
    let r = region(Arc::clone(&c), 30, 120); // padded 1-220
    let snp = event_at(&c, 60, 1, b"T");
    let t = trim(&r, &[snp]).unwrap();
    assert_eq!(
        t.left_flank,
        Some(Flank {
            span: (30, 59),
            padded_span: (1, 159),
        })
    );
    assert_eq!(
        t.right_flank,
        Some(Flank {
            span: (61, 120),
            padded_span: (1, 220),
        })
    );
}

#[test]
fn str_indel_padding_goes_beyond_75() {
    // (CA)x20 at 1001-1040, preceded by T at 1000
    let repeat: Vec<u8> = b"T"
        .iter()
        .chain(b"CA".repeat(20).iter())
        .copied()
        .collect();
    let c = contig(3000, &repeat, 1000);
    let r = region(Arc::clone(&c), 980, 1080); // padded 880-1180
                                               // deletion of one CA unit after the T: TCA -> T
    let del = event_at(&c, 1000, 3, b"T");
    // CA repeats: 20 in the reference context, 19 in the alternate
    let ctx = &c[1000..1180];
    assert_eq!(
        get_num_tandem_repeat_units(&del.ref_allele, &del.alt_allele, ctx),
        Some((vec![20, 19], b"CA".to_vec()))
    );
    let t = trim(&r, std::slice::from_ref(&del)).unwrap();
    // padding 75 + 20 * 2 = 115
    assert_eq!(t.variant_span, Some((1000, 1002)));
    assert_eq!(t.padded_span, Some((1000 - 115, 1002 + 115)));
    // an insertion of one unit: (CA)20 -> (CA)21, padding 75 + 21 * 2
    let ins = event_at(&c, 1000, 1, b"TCA");
    let t = trim(&r, std::slice::from_ref(&ins)).unwrap();
    assert_eq!(t.padded_span, Some((1000 - 117, 1000 + 117)));
}

#[test]
fn str_counting_stops_at_the_padded_span_end() {
    // (CA)x60 at 1001-1120: the reference context is the padded span (800-1100), so only 50
    // units count (GATK 4.6.2.0 in jshell: 825-1100 and 823-1100; with the region at 980-1080,
    // all 60 count and the padding is clipped: 880-1180)
    let repeat: Vec<u8> = b"T"
        .iter()
        .chain(b"CA".repeat(60).iter())
        .copied()
        .collect();
    let c = contig(3000, &repeat, 1000);
    let r = region(Arc::clone(&c), 900, 1000);
    let del = event_at(&c, 1000, 3, b"T");
    let t = trim(&r, std::slice::from_ref(&del)).unwrap();
    assert_eq!(t.variant_span, Some((1000, 1000)));
    assert_eq!(t.padded_span, Some((825, 1100)));
    let ins = event_at(&c, 1000, 1, b"TCA");
    assert_eq!(trim(&r, &[ins]).unwrap().padded_span, Some((823, 1100)));
    let r = region(Arc::clone(&c), 980, 1080);
    let t = trim(&r, &[del]).unwrap();
    assert_eq!(
        (t.variant_span, t.padded_span),
        (Some((1000, 1002)), Some((880, 1180)))
    );
}

#[test]
fn trimming_is_clipped_to_the_padded_span_at_contig_ends() {
    let c = contig(500, b"", 1);
    // near the end: padded span 350-500
    let r = region(Arc::clone(&c), 450, 500);
    assert_eq!((r.padded_start, r.padded_end), (350, 500));
    let del = event_at(&c, 490, 3, &c[489..490]);
    let t = trim(&r, std::slice::from_ref(&del)).unwrap();
    assert_eq!(t.variant_span, Some((490, 492)));
    assert_eq!(t.padded_span, Some((415, 500)));
    // near the start: the padded start never goes below 1
    let r = region(Arc::clone(&c), 1, 60);
    let snp = event_at(&c, 5, 1, b"G");
    let t = trim(&r, std::slice::from_ref(&snp)).unwrap();
    assert_eq!(t.padded_span, Some((1, 25)));
    let del = event_at(&c, 10, 3, &c[9..10]);
    assert_eq!(trim(&r, &[del]).unwrap().padded_span, Some((1, 87)));
}

// ---- AssemblyResultSet.trimTo ---------------------------------------------------------------

fn located(bases: &[u8], is_ref: bool, loc: (i32, i32), cigar: &str, score: f64) -> Haplotype {
    let mut h = Haplotype::new(bases, is_ref);
    h.location = Some((0, loc.0, loc.1));
    h.alignment_start_hap_wrt_ref = 100;
    h.score = score;
    h.set_cigar(&parse_cigar(cigar).unwrap()).unwrap();
    h
}

#[test]
fn trim_to_assembly_result_set_unit_test() {
    // AssemblyRegion 1:1000-1100 padded by 25 (975-1125), a random reference haplotype and a SNP
    // haplotype ("Civar:*1T*"); trimmed to the middle of the padded span, every haplotype has
    // that location and its length.
    let c = contig(2000, b"", 1);
    let reference = &c[974..1125];
    let mut snp = reference.to_vec();
    snp[75] = if snp[75] == b'T' { b'G' } else { b'T' };
    let haps = vec![
        located(reference, true, (975, 1125), "151M", f64::NAN),
        located(&snp, false, (975, 1125), "151M", -1.0),
    ];
    let length = 151;
    let new_loc = (975 + length / 2, 1125 - length / 2);
    let (trimmed, ref_index) = trim_haplotypes(&haps, new_loc).unwrap();
    assert_eq!(trimmed.len(), 2);
    assert!(trimmed[ref_index].is_ref);
    for h in &trimmed {
        assert_eq!(h.location, Some((0, new_loc.0, new_loc.1)));
        assert_eq!(h.len() as i32, new_loc.1 - new_loc.0 + 1);
    }
}

#[test]
fn trim_to_merges_duplicates_with_the_reference_winning() {
    let loc = (1, 20);
    let r = b"ACGTACGTACGTACGTACGT";
    let mut far_snp = r.to_vec();
    far_snp[1] = b'T'; // outside the trim window 5-16
    let mut near_snp = r.to_vec();
    near_snp[9] = b'A'; // inside
    let mut far_snp2 = r.to_vec();
    far_snp2[18] = b'A';
    let haps = vec![
        located(&near_snp, false, loc, "20M", -2.0),
        located(&far_snp, false, loc, "20M", -1.0),
        located(r, true, loc, "20M", f64::NAN),
        located(&far_snp2, false, loc, "20M", -3.0),
    ];
    let (trimmed, ref_index) = trim_haplotypes(&haps, (5, 16)).unwrap();
    // the two far SNPs collapse into the reference (which wins even though one came first)
    assert_eq!(trimmed.len(), 2);
    let reference = &trimmed[ref_index];
    assert!(reference.is_ref && reference.score.is_nan());
    assert_eq!(reference.bases, &r[4..16]);
    // SIZE_AND_BASE_ORDER: ACGTAAGTACGT before ACGTACGTACGT
    assert_eq!(ref_index, 1);
    assert_eq!(trimmed[0].bases, &near_snp[4..16]);
    assert_eq!(trimmed[0].score, -2.0);
    assert_eq!(trimmed[0].alignment_start_hap_wrt_ref, 104);

    // two alternates equal after trimming: the first one's state is kept
    let mut near_a = near_snp.clone();
    near_a[0] = b'T';
    let haps = vec![
        located(&near_a, false, loc, "20M", -5.0),
        located(&near_snp, false, loc, "20M", -2.0),
        located(r, true, loc, "20M", f64::NAN),
    ];
    let (trimmed, _) = trim_haplotypes(&haps, (5, 16)).unwrap();
    assert_eq!(trimmed.len(), 2);
    assert_eq!(trimmed[0].score, -5.0);
}

#[test]
fn trim_to_drops_untrimmable_alternates_but_never_the_reference() {
    let loc = (1, 20);
    let r = b"ACGTACGTACGTACGTACGT";
    let mut del = r.to_vec();
    del.drain(4..7); // a deletion of reference 5-7
    let haps = vec![
        located(&del, false, loc, "4M3D13M", -1.0),
        located(r, true, loc, "20M", f64::NAN),
    ];
    // the window starts inside the deletion: the alternate is dropped
    let (trimmed, ref_index) = trim_haplotypes(&haps, (6, 16)).unwrap();
    assert_eq!((trimmed.len(), ref_index), (1, 0));
    // a reference that cannot be trimmed is GATK's IllegalStateException
    let haps = vec![located(&del, true, loc, "4M3D13M", f64::NAN)];
    match trim_haplotypes(&haps, (6, 16)) {
        Err(HcError::Assembly(m)) => assert_eq!(m, "trimming eliminates the reference haplotype"),
        other => panic!("{other:?}"),
    }
}

// ---- the pipeline's exits ---------------------------------------------------------------------

/// `n` reads of the contig's bases, `len` long, starting every `step` bases from `first`.
fn tiled_reads(
    c: &[u8],
    first: i32,
    n: usize,
    len: usize,
    step: usize,
    alt: Option<(i32, u8)>,
) -> Vec<Arc<HcRead>> {
    (0..n)
        .map(|k| {
            let start = first + (k * step) as i32;
            let mut bases = c[(start - 1) as usize..(start - 1) as usize + len].to_vec();
            if let Some((pos, b)) = alt {
                if k % 2 == 0 && pos >= start && pos < start + len as i32 {
                    bases[(pos - start) as usize] = b;
                }
            }
            let mut data = noodles::sam::alignment::record_buf::Data::default();
            data.insert(
                noodles::sam::alignment::record::data::field::Tag::READ_GROUP,
                noodles::sam::alignment::record_buf::data::field::Value::from("rg1"),
            );
            Arc::new(HcRead {
                name: format!("q{k}").into_bytes(),
                flags: 0,
                contig: 0,
                start,
                end: start + len as i32 - 1,
                cigar: parse_cigar(&format!("{len}M")).unwrap(),
                bases,
                quals: vec![30; len],
                mapq: 60,
                mate_contig: None,
                mate_start: None,
                template_len: 0,
                data,
            })
        })
        .collect()
}

/// A base other than the contig's at `pos`.
fn alt_base(c: &[u8], pos: i32) -> u8 {
    if c[(pos - 1) as usize] == b'A' {
        b'C'
    } else {
        b'A'
    }
}

fn random_contig(len: usize, seed: u64) -> Arc<[u8]> {
    let mut g = common::XorShift64::new(seed);
    Arc::from(
        (0..len)
            .map(|_| b"ACGT"[(g.next_u64() >> 62) as usize])
            .collect::<Vec<u8>>(),
    )
}

#[test]
fn inactive_and_read_less_regions_are_not_assembled() {
    let c = random_contig(1000, 7);
    let mut r = region(Arc::clone(&c), 400, 500);
    assert!(assemble_region(&r, &header()).unwrap().is_none());
    r.reads = tiled_reads(&c, 300, 20, 100, 15, Some((450, alt_base(&c, 450))));
    r.span.active = false;
    assert!(assemble_region(&r, &header()).unwrap().is_none());
    r.span.active = true;
    let ra = assemble_region(&r, &header()).unwrap().unwrap();
    let t = ra.trimmed.expect("a SNP in the span");
    assert!(t.reaches_genotyping);
    assert_eq!(ra.events.len(), 1);
    assert_eq!(ra.events[0].start, 450);
    assert_eq!((t.span, t.padded_span), ((450, 450), (430, 470)));
    assert_eq!(t.haplotypes.len(), 2);
    assert!(t.reads.iter().all(|r| r.start >= 430 && r.end <= 470));
}

#[test]
fn all_reads_filtered_does_not_reach_genotyping() {
    let c = random_contig(1000, 11);
    let mut r = region(Arc::clone(&c), 400, 500);
    r.reads = tiled_reads(&c, 300, 20, 100, 15, Some((450, alt_base(&c, 450))))
        .into_iter()
        .map(|read| {
            let mut read = (*read).clone();
            read.mapq = 15;
            Arc::new(read)
        })
        .collect();
    let ra = assemble_region(&r, &header()).unwrap().unwrap();
    let t = ra.trimmed.unwrap();
    assert!(t.reads.is_empty());
    assert!(!t.filtered_reads.is_empty());
    assert_eq!(t.haplotypes.len(), 2);
    assert!(!t.reaches_genotyping);
}

#[test]
fn all_reads_becoming_stubs_does_not_reach_genotyping() {
    // a hand-made assembly result: a SNP at 450, and reads that overlap the trimmed padded span
    // (430-470) by fewer than 10 bases
    let c = random_contig(1000, 13);
    let r = region(Arc::clone(&c), 400, 500);
    let (ps, pe) = (r.padded_start, r.padded_end);
    let reference = &c[(ps - 1) as usize..pe as usize];
    let mut alt = reference.to_vec();
    let off = (450 - ps) as usize;
    alt[off] = if alt[off] == b'A' { b'C' } else { b'A' };
    let ref_cigar = format!("{}M", reference.len());
    let mut ref_h = located(reference, true, (ps, pe), &ref_cigar, f64::NAN);
    let mut alt_h = located(&alt, false, (ps, pe), &ref_cigar, -0.5);
    ref_h.alignment_start_hap_wrt_ref = 0;
    alt_h.alignment_start_hap_wrt_ref = 0;
    let mut reads: Vec<HcRead> = tiled_reads(&c, 380, 1, 55, 1, None)
        .into_iter()
        .chain(tiled_reads(&c, 462, 1, 50, 1, None))
        .map(|r| (*r).clone())
        .collect();
    reads[1].name = b"q1".to_vec();
    let untrimmed = AssemblyResultSet {
        haplotypes: vec![alt_h, ref_h],
        ref_index: 1,
        full_reference_with_padding: reference.to_vec(),
        padded_reference_loc: (ps, pe),
        region_reads: reads,
        variation_present: true,
        kmer_outcomes: Vec::new(),
        failed_cigars: 0,
        skipped_paths: 0,
    };
    let events = variation_events(&untrimmed).unwrap();
    assert_eq!(events.len(), 1);
    let tr = trim(&r, &events).unwrap();
    assert_eq!(tr.padded_span, Some((430, 470)));
    let t = trim_assembly(&r, &untrimmed, &tr).unwrap().unwrap();
    // 380-434 keeps 430-434 (5 bases), 462-511 keeps 462-470 (9 bases): both stubs
    assert!(t.reads.is_empty());
    assert!(t.filtered_reads.is_empty());
    assert_eq!(t.haplotypes.len(), 2);
    assert!(!t.reaches_genotyping);
}

// ---- the GVCF flanks against GATK ------------------------------------------------------------

/// The repository root.
fn repo_root() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The bases of `contig` in `tests/fixtures/hc/ref_asm.fa`.
fn ref_asm_contig(contig: &str) -> Vec<u8> {
    let fasta = std::fs::read_to_string(repo_root().join("tests/fixtures/hc/ref_asm.fa")).unwrap();
    let mut out = Vec::new();
    let mut on = false;
    for line in fasta.lines() {
        if let Some(name) = line.strip_prefix('>') {
            on = name.split_whitespace().next() == Some(contig);
        } else if on {
            out.extend(line.trim().bytes());
        }
    }
    out
}

/// The flanks GVCF mode runs the reference model over, against GATK
/// (`tests/golden/hc/gvcf/flank_trim.tsv`, `scripts/oracle/hc-gvcf-flank-fixtures.jsh`): the
/// region chrA:1000-1100 of `tests/fixtures/hc/gvcf_flank_trim.sam` with SNPs at 1040 and 1060
/// gives the left flank 1000-1039 (padded 900-1139) and the right flank 1061-1100 (padded
/// 961-1200); each flank's reads are the region's reads hard-clipped to the flank's padded span,
/// empty reads dropped, in `ReadCoordinateComparator` order (reads clipped to one start are
/// ordered by strand, then name, not by their original start), with GATK's starts, ends, CIGARs
/// (hard clips included) and bases.
#[test]
fn flank_reads_match_gatk() {
    let chr_a: Arc<[u8]> = Arc::from(ref_asm_contig("chrA"));
    let sam =
        std::fs::read_to_string(repo_root().join("tests/fixtures/hc/gvcf_flank_trim.sam")).unwrap();
    let mut reads = Vec::new();
    for line in sam.lines().filter(|l| !l.starts_with('@')) {
        let f: Vec<&str> = line.split('\t').collect();
        let cigar = parse_cigar(f[5]).unwrap();
        let start: i32 = f[3].parse().unwrap();
        reads.push(HcRead {
            name: f[0].as_bytes().to_vec(),
            flags: f[1].parse().unwrap(),
            contig: 0,
            start,
            end: start + rgatk_hc::cigar::reference_length(&cigar) - 1,
            cigar,
            bases: f[9].as_bytes().to_vec(),
            quals: f[10].bytes().map(|b| b - 33).collect(),
            mapq: f[4].parse().unwrap(),
            mate_contig: None,
            mate_start: None,
            template_len: 0,
            data: Default::default(),
        });
    }
    let mut region = region(Arc::clone(&chr_a), 1000, 1100);
    assert_eq!((region.padded_start, region.padded_end), (900, 1200));
    region.reads = reads.iter().cloned().map(Arc::new).collect();
    let snp = |pos: i32| {
        let b = chr_a[(pos - 1) as usize];
        let next = b"ACGT"[(b"ACGT".iter().position(|&x| x == b).unwrap() + 1) % 4];
        Event::new(0, pos, &[b], &[next]).unwrap()
    };
    let t = trim(&region, &[snp(1040), snp(1060)]).unwrap();
    let mut lines = Vec::new();
    for (name, flank) in [
        ("left", t.left_flank.unwrap()),
        ("right", t.right_flank.unwrap()),
    ] {
        lines.push(format!(
            "{name}\tspan\t{}-{}\tpadded\t{}-{}",
            flank.span.0, flank.span.1, flank.padded_span.0, flank.padded_span.1
        ));
        for r in trim_region_reads(&reads, flank.padded_span).unwrap() {
            lines.push(format!(
                "{name}\tread\t{}\t{}\t{}\t{}\t{}",
                r.name_str(),
                r.start,
                r.end,
                cigar_string(&r.cigar),
                String::from_utf8_lossy(&r.bases)
            ));
        }
    }
    let golden =
        std::fs::read_to_string(repo_root().join("tests/golden/hc/gvcf/flank_trim.tsv")).unwrap();
    let golden: Vec<&str> = golden.lines().collect();
    assert_eq!(lines, golden);
    // what the case is there for: reads dropped when left empty, and clipped reads re-sorted
    assert!(!golden
        .iter()
        .any(|l| l.starts_with("left\tread\tlate_only")));
    assert!(!golden
        .iter()
        .any(|l| l.starts_with("right\tread\tearly_only")));
    let right: Vec<&str> = golden
        .iter()
        .filter(|l| l.starts_with("right\tread"))
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect();
    assert_eq!(
        right[..5],
        [
            "a_fwd_950",
            "ins_958",
            "z_fwd_905",
            "b_rev_955",
            "m_rev_930"
        ]
    );
}
