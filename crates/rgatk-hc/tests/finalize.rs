// Ported from GATK 4.6.2.0 AssemblyBasedCallerUtilsUnitTest.java (hand cases follow its finalizeRegion expectations; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::finalize::finalize_region` against GATK 4.6.2.0: 200 generated regions with their
//! output order and contents (`tests/data/finalize_values.tsv`, 1-40 reads each incl. overlapping
//! mate pairs), a digest over 5,000 more, and hand cases. The fixtures come from
//! `scripts/oracle/hc-clipping-fixtures.jsh` (`finalizeRegion` with normal-mode arguments); the
//! generators are twinned in `tests/common/clipgen.rs`.

mod common;

use std::sync::Arc;

use common::clipgen::{build_region, describe, fold_read, gen_region, EXC_BITS};
use common::{fixture, Fnv64, XorShift64, SEED};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::{cigar_string, parse_cigar, reference_length};
use rgatk_hc::finalize::finalize_region;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::{AssemblyRegion, HcRead};

#[test]
fn finalize_regions_match_gatk() {
    let text = fixture("finalize_values.tsv");
    let mut g = XorShift64::new(SEED ^ 0xF1A1);
    let mut n = 0;
    let mut digest_line = None;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "digest" {
            digest_line = Some((f[1].parse::<usize>().unwrap(), f[2].to_string()));
            continue;
        }
        assert_eq!(f[0], "finalize");
        let region = build_region(&gen_region(&mut g));
        let got: Vec<String> = match finalize_region(&region) {
            Ok(reads) => reads.iter().map(|r| describe(r, true)).collect(),
            Err(_) => vec!["EXC".to_string()],
        };
        assert_eq!(got, f[2..], "region {n}");
        n += 1;
    }
    assert_eq!(n, 200);

    let (count, want) = digest_line.unwrap();
    let mut g = XorShift64::new(SEED ^ 0xF1A2);
    let mut d = Fnv64::new();
    for _ in 0..count {
        let region = build_region(&gen_region(&mut g));
        match finalize_region(&region) {
            Ok(reads) => {
                d.i64(reads.len() as i64);
                for r in &reads {
                    fold_read(&mut d, r, true);
                }
            }
            Err(_) => d.i64(EXC_BITS),
        }
    }
    assert_eq!(format!("{:016x}", d.finish()), want);
}

fn read(name: &str, start: i32, cigar: &str, bases: &[u8], quals: &[u8]) -> HcRead {
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    let cigar = parse_cigar(cigar).unwrap();
    HcRead {
        name: name.as_bytes().to_vec(),
        flags: 0,
        contig: 0,
        start,
        end: start + reference_length(&cigar) - 1,
        cigar,
        bases: bases.to_vec(),
        quals: quals.to_vec(),
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

/// A region with active span `start..=end` and the given reads (padding 100, contig 1 Mb).
fn region(start: i32, end: i32, reads: Vec<HcRead>) -> AssemblyRegion {
    let mut r = AssemblyRegion::new(
        RegionSpan {
            contig: 0,
            start,
            end,
            active: true,
        },
        0,
        1_000_000,
    );
    r.reads = reads.into_iter().map(Arc::new).collect();
    r
}

fn pair(a: &mut HcRead, b: &mut HcRead) {
    a.flags = 0x1 | 0x20 | 0x40;
    b.flags = 0x1 | 0x10 | 0x80;
    a.mate_contig = Some(0);
    b.mate_contig = Some(0);
    a.mate_start = Some(b.start);
    b.mate_start = Some(a.start);
    let ins = (b.end.max(a.end) - a.start.min(b.start) + 1).max(1);
    a.template_len = if a.start <= b.start { ins } else { -ins };
    b.template_len = -a.template_len;
}

#[test]
fn entirely_low_quality_read_is_dropped() {
    let r = read("r", 500, "5M", b"ACGTA", &[2, 3, 9, 9, 0]);
    let ok = read("ok", 500, "5M", b"ACGTA", &[30; 5]);
    let out = finalize_region(&region(450, 550, vec![r, ok])).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].name, b"ok");
}

#[test]
fn read_whose_only_overlap_was_soft_clipped_is_dropped() {
    // padded span 350..650 (active 450..550); the aligned part is 660..669 and the soft clip
    // covers 645..659, but an unpaired read has its soft clips hard clipped first
    let r = read("far", 660, "15S10M", &[b'A'; 25], &[30; 25]);
    let inside = read("in", 640, "20M", &[b'A'; 20], &[30; 20]);
    let out = finalize_region(&region(450, 550, vec![r, inside])).unwrap();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].name, b"in");
    // clipped to the padded span end 650
    assert_eq!(cigar_string(&out[0].cigar), "11M9H");
}

#[test]
fn soft_clips_of_well_defined_pairs_are_reverted_and_hard_clipped_at_the_contig_start() {
    // forward read at 3 with 5 soft-clipped bases: reverted start is -2, so 3 bases (positions
    // -2..0) are hard clipped and the read starts at 1
    let mut a = read("p", 3, "5S20M", &[b'A'; 25], &[30; 25]);
    let mut b = read("p", 40, "20M", &[b'C'; 20], &[30; 20]);
    pair(&mut a, &mut b);
    assert!(rgatk_hc::read_order::has_well_defined_fragment_size(&a));
    let out = finalize_region(&region(1, 100, vec![a, b])).unwrap();
    assert_eq!(out[0].name, b"p");
    assert_eq!(out[0].start, 1);
    assert_eq!(cigar_string(&out[0].cigar), "3H22M");
    assert_eq!(out[0].bases.len(), 22);
}

#[test]
fn unpaired_soft_clips_are_hard_clipped() {
    let r = read("u", 100, "5S20M5S", &[b'A'; 30], &[30; 30]);
    let out = finalize_region(&region(100, 200, vec![r])).unwrap();
    assert_eq!(out[0].start, 100);
    assert_eq!(cigar_string(&out[0].cigar), "5H20M5H");
    assert_eq!(out[0].bases.len(), 20);
}

#[test]
fn overlapping_mates_get_corrected_qualities() {
    // mates over 100..119 and 110..129; the 10 shared bases agree except one
    let mut a = read("p", 100, "20M", &[b'A'; 20], &[40; 20]);
    let mut b = read("p", 110, "20M", &[b'A'; 20], &[35; 20]);
    b.bases[3] = b'C'; // conflicts with a.bases[13]
    pair(&mut a, &mut b);
    let out = finalize_region(&region(100, 200, vec![a, b])).unwrap();
    let (first, second) = (&out[0], &out[1]);
    assert_eq!(first.start, 100);
    // a's bases 10..19 overlap b's 0..9: capped at 20, the conflict (a[13], b[3]) zeroed
    let mut want_a = vec![40u8; 20];
    let mut want_b = vec![35u8; 20];
    for i in 0..10 {
        want_a[10 + i] = 20;
        want_b[i] = 20;
    }
    want_a[13] = 0;
    want_b[3] = 0;
    assert_eq!(first.quals, want_a);
    assert_eq!(second.quals, want_b);
}

#[test]
fn sort_ties_are_broken_by_name_flags_mapq_and_mate() {
    let mk = |name: &str, flags: u16, mapq: u8| {
        let mut r = read(name, 100, "10M", &[b'A'; 10], &[30; 10]);
        r.flags = flags;
        r.mapq = mapq;
        r
    };
    let reads = vec![
        mk("b", 0, 60),
        mk("a", 0x400, 60),
        mk("a", 0, 60),
        mk("a", 0, 20),
        mk("c", 0x10, 60),
        mk("a", 0x10, 60),
    ];
    let out = finalize_region(&region(100, 200, reads)).unwrap();
    let got: Vec<(String, u16, u8)> = out
        .iter()
        .map(|r| (r.name_str(), r.flags, r.mapq))
        .collect();
    assert_eq!(
        got,
        vec![
            ("a".to_string(), 0, 20),
            ("a".to_string(), 0, 60),
            ("a".to_string(), 0x400, 60),
            ("b".to_string(), 0, 60),
            ("a".to_string(), 0x10, 60),
            ("c".to_string(), 0x10, 60),
        ]
    );
}

#[test]
fn equal_reads_keep_their_arrival_order() {
    let mut a = read("x", 100, "10M", &[b'A'; 10], &[30; 10]);
    let mut b = a.clone();
    a.bases = b"AAAAAAAAAA".to_vec();
    b.bases = b"CCCCCCCCCC".to_vec();
    let out = finalize_region(&region(100, 200, vec![b.clone(), a.clone()])).unwrap();
    assert_eq!(out[0].bases, b.bases);
    assert_eq!(out[1].bases, a.bases);
}

/// A region's reads carry reads-header contig indices; the region's own contig is a
/// reference-dictionary index. When the reads header orders its contigs differently (here the
/// region's contig is reference contig 1 and reads-header contig 0), finalize keeps the reads
/// that lie on the region's contig by name (`region.reads_contig`), as GATK's
/// `adaptorClippedRead.overlaps(region.getPaddedSpan())` compares contig names.
#[test]
fn reads_are_matched_to_the_region_contig_by_name_not_index() {
    let mut on_contig = read("on", 500, "5M", b"ACGTA", &[30; 5]);
    on_contig.contig = 0;
    let mut other = read("other", 500, "5M", b"ACGTA", &[30; 5]);
    other.contig = 1;
    let mut r = region(450, 550, vec![on_contig, other]);
    r.span.contig = 1;
    r.reads_contig = 0;
    let out = finalize_region(&r).unwrap();
    let names: Vec<&[u8]> = out.iter().map(|r| r.name.as_slice()).collect();
    assert_eq!(names, [b"on".as_slice()]);
}
