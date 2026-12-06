// Ported from GATK 4.6.2.0 ReadClipperUnitTest.java, ReadClipperTestUtils.java, ReadCoordinateComparatorUnitTest.java and FragmentUtilsUnitTest.java (test data providers; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::{clipping, read_order}` and `finalize::adjust_quals_of_overlapping_paired_fragments`
//! against GATK 4.6.2.0: 300 explicit single-read cases (`tests/data/clipping_values.tsv`),
//! digests over 50,000 generated reads per operation (`tests/data/clipping_digests.tsv`; both
//! written by `scripts/oracle/hc-clipping-fixtures.jsh`, whose generators
//! `tests/common/clipgen.rs` twins draw for draw), and ported GATK unit-test cases.

mod common;

use std::cmp::Ordering;

use common::clipgen::{build, describe, fold_read, gen_single, rnd, unhex, Spec, BD, BI, EXC_BITS};
use common::{fixture, Fnv64, XorShift64, SEED};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::{cigar_string, parse_cigar, reference_length};
use rgatk_hc::clipping::*;
use rgatk_hc::finalize::adjust_quals_of_overlapping_paired_fragments;
use rgatk_hc::read_order::*;
use rgatk_hc::{CigarOp, HcError, HcRead};

type Op = fn(&HcRead, i32, i32, i32) -> Result<HcRead, HcError>;

const OPS: [Op; 5] = [
    |r, lq, _, _| hard_clip_low_qual_ends(r, lq as u8),
    |r, _, _, _| hard_clip_soft_clipped_bases(r),
    |r, _, _, _| revert_soft_clipped_bases(r),
    |r, _, rs, re| hard_clip_to_region(r, rs, re),
    |r, _, _, _| hard_clip_adaptor_sequence(r),
];

const OP_NAMES: [&str; 5] = [
    "hardClipLowQualEnds",
    "hardClipSoftClippedBases",
    "revertSoftClippedBases",
    "hardClipToRegion",
    "hardClipAdaptorSequence",
];

fn spec_ops(cigar: &str) -> Vec<(char, i32)> {
    parse_cigar(cigar)
        .unwrap()
        .iter()
        .map(|&(op, n)| (rgatk_hc::cigar::op_char(op), n as i32))
        .collect()
}

#[test]
fn clipping_cases_match_gatk() {
    let text = fixture("clipping_values.tsv");
    let mut n = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f[0], "case");
        let mut s = Spec::new("r");
        s.flags = f[1].parse().unwrap();
        s.start = f[2].parse().unwrap();
        s.ops = spec_ops(f[3]);
        s.bases = f[4].as_bytes().to_vec();
        s.quals = unhex(f[5]);
        s.mapq = f[6].parse().unwrap();
        s.mate_start = f[7].parse().unwrap();
        s.tlen = f[8].parse().unwrap();
        s.bi = (f[9] != "-").then(|| unhex(f[9]));
        s.bd = (f[10] != "-").then(|| unhex(f[10]));
        let (lq, rs, re): (i32, i32, i32) = (
            f[11].parse().unwrap(),
            f[12].parse().unwrap(),
            f[13].parse().unwrap(),
        );
        let read = build(&s);
        for (k, op) in OPS.iter().enumerate() {
            let got = match op(&read, lq, rs, re) {
                Ok(r) => describe(&r, false),
                Err(_) => "EXC".to_string(),
            };
            assert_eq!(got, f[14 + k], "{} line {n}: {line}", OP_NAMES[k]);
        }
        n += 1;
    }
    assert_eq!(n, 300);
}

#[test]
fn clipping_digests_match_gatk() {
    let text = fixture("clipping_digests.tsv");
    let mut want = std::collections::BTreeMap::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        want.insert(
            f[0].to_string(),
            (f[1].parse::<usize>().unwrap(), f[2].to_string()),
        );
    }
    let mut g = XorShift64::new(SEED);
    let mut d: Vec<Fnv64> = (0..5).map(|_| Fnv64::new()).collect();
    let n = want[OP_NAMES[0]].0;
    for _ in 0..n {
        let s = gen_single(&mut g);
        let lq = rnd(&mut g, 12);
        let rs = 1.max(s.start + rnd(&mut g, 50) - 25);
        let re = rs + rnd(&mut g, 60);
        let read = build(&s);
        for (k, op) in OPS.iter().enumerate() {
            match op(&read, lq, rs, re) {
                Ok(r) => fold_read(&mut d[k], &r, false),
                Err(_) => d[k].i64(EXC_BITS),
            }
        }
    }
    for (k, name) in OP_NAMES.iter().enumerate() {
        assert_eq!(want[*name].0, n);
        assert_eq!(format!("{:016x}", d[k].finish()), want[*name].1, "{name}");
    }
}

// ---------------------------------------------------------------------------------------------
// ReadClipperUnitTest (ReadClipperTestUtils: cigars from clip prefixes/suffixes and I/D/M cores)
// ---------------------------------------------------------------------------------------------

fn art_read(name: &str, start: i32, cigar: &str, bases: &[u8], quals: &[u8]) -> HcRead {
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
        mapq: 50,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

/// `ReadClipperTestUtils.makeReadFromCigar`: bases `ACTG` and quals `2,15,25,30` cycled, at 10000.
fn read_from_cigar(cigar: &str) -> HcRead {
    let c = parse_cigar(cigar).unwrap();
    let n: usize = c
        .iter()
        .filter(|(op, _)| rgatk_hc::cigar::consumes_read(*op))
        .map(|&(_, n)| n as usize)
        .sum();
    let bases: Vec<u8> = (0..n).map(|j| b"ACTG"[j % 4]).collect();
    let quals: Vec<u8> = (0..n).map(|j| [2u8, 15, 25, 30][j % 4]).collect();
    art_read("default_read", 10000, cigar, &bases, &quals)
}

/// `ReadClipperTestUtils.generateCigarList(6, false)` plus `2M3I5M`.
fn cigar_list() -> Vec<String> {
    let leading: [&[(char, u32)]; 4] = [&[], &[('H', 1)], &[('S', 1)], &[('H', 1), ('S', 1)]];
    let core = ['I', 'D', 'M'];
    let mut out = Vec::new();
    for l in leading {
        for t in leading {
            let trailing: Vec<(char, u32)> = t.iter().rev().cloned().collect();
            let max_core = 6 - l.len() as i32 - trailing.len() as i32;
            if max_core < 1 {
                continue;
            }
            // every combination of 1..=max_core core elements is covered by the fixed-length
            // enumeration of GATK (lengths up to max_core)
            let mut combo = vec![0usize; max_core as usize];
            loop {
                let elems: Vec<char> = combo.iter().map(|&i| core[i]).collect();
                let good = !elems.windows(2).any(|w| w[0] != 'M' && w[1] != 'M')
                    && elems.first() != Some(&'D')
                    && elems.last() != Some(&'D');
                if good {
                    let mut b = rgatk_hc::cigar::CigarBuilder::new(true);
                    let mut ok = true;
                    let mut all: Vec<(char, u32)> = l.to_vec();
                    all.extend(elems.iter().map(|&c| (c, 1)));
                    all.extend(trailing.iter().cloned());
                    for (c, n) in all {
                        ok &= b
                            .add((rgatk_hc::cigar::op_from_char(c).unwrap(), n))
                            .is_ok();
                    }
                    if let (true, Ok(c)) = (ok, b.make()) {
                        out.push(cigar_string(&c));
                    }
                }
                // odometer
                let mut i = 0;
                while i < combo.len() && combo[i] == 2 {
                    i += 1;
                }
                if i == combo.len() {
                    break;
                }
                combo[i] += 1;
                for c in combo.iter_mut().take(i) {
                    *c = 0;
                }
            }
        }
    }
    out.push("2M3I5M".to_string());
    out
}

fn assert_unclipped_limits(original: &HcRead, clipped: &HcRead) {
    if original
        .cigar
        .iter()
        .any(|&(op, _)| !rgatk_hc::cigar::is_clipping(op))
    {
        assert_eq!(unclipped_start(original), unclipped_start(clipped));
        assert_eq!(unclipped_end(original), unclipped_end(clipped));
    }
}

fn assert_ref_alignment_consistent(r: &HcRead) {
    let cigar_ref = reference_length(&r.cigar);
    let read_ref = if r.is_unmapped() {
        0
    } else {
        r.end - r.start + 1
    };
    assert_eq!(cigar_ref, read_ref);
}

fn assert_read_length_consistent(r: &HcRead) {
    assert_eq!(
        rgatk_hc::cigar::read_length(&r.cigar) as usize,
        r.bases.len()
    );
}

#[test]
fn cigar_list_has_the_expected_shape() {
    let l = cigar_list();
    assert!(l.len() > 100, "{}", l.len());
    assert!(l.contains(&"1H1S1M1I1S1H".to_string()));
}

#[test]
fn hard_clip_both_ends_by_reference_coordinates_unit() {
    for c in cigar_list() {
        let read = read_from_cigar(&c);
        let (aln_start, aln_end) = (read.start, read.end);
        let read_length = aln_start - aln_end; // as in GATK (<= 0: the loop never runs)
        for i in 0..read_length / 2 {
            let clipped =
                hard_clip_both_ends_by_reference_coordinates(&read, aln_start + i, aln_end - i)
                    .unwrap();
            assert!(read_start(&clipped) >= aln_start + i, "{c}");
            assert!(read_end(&clipped) <= aln_end + i, "{c}");
            assert_unclipped_limits(&read, &clipped);
        }
    }
}

#[test]
fn hard_clip_by_reference_coordinates_unit() {
    for c in cigar_list() {
        let read = read_from_cigar(&c);
        for i in soft_start(&read)..=soft_end(&read) {
            let clip_left = hard_clip_by_reference_coordinates_left_tail(&read, i).unwrap();
            if !is_empty(&clip_left) {
                assert!(
                    read_start(&clip_left) >= read_end(&read).min(i + 1),
                    "{c} left {i}"
                );
                assert_ref_alignment_consistent(&clip_left);
                assert_read_length_consistent(&clip_left);
            }
            let clip_right = hard_clip_by_reference_coordinates_right_tail(&read, i).unwrap();
            if !is_empty(&clip_right) && read_start(&clip_right) <= read_end(&clip_right) {
                assert!(
                    read_end(&clip_right) <= read_start(&read).max(i - 1),
                    "{c} right {i}"
                );
                assert_ref_alignment_consistent(&clip_right);
                assert_read_length_consistent(&clip_right);
            }
        }
    }
}

#[test]
fn hard_clip_by_reference_coordinates_left_and_right_tail_unit() {
    for c in cigar_list() {
        let read = read_from_cigar(&c);
        let (aln_start, aln_end) = (read.start, read.end);
        if soft_start(&read) == aln_start {
            for i in aln_start..=aln_end {
                let clip_left = hard_clip_by_reference_coordinates_left_tail(&read, i).unwrap();
                if !is_empty(&clip_left) {
                    assert!(read_start(&clip_left) > i, "{c}");
                    assert_ref_alignment_consistent(&clip_left);
                    assert_read_length_consistent(&clip_left);
                }
            }
        }
        if soft_end(&read) == aln_end {
            for i in aln_start..=aln_end {
                let clip_right = hard_clip_by_reference_coordinates_right_tail(&read, i).unwrap();
                if !is_empty(&clip_right) && read_start(&clip_right) <= read_end(&clip_right) {
                    assert!(read_end(&clip_right) < i, "{c}");
                    assert_ref_alignment_consistent(&clip_right);
                    assert_read_length_consistent(&clip_right);
                }
            }
        }
    }
}

#[test]
fn hard_clip_low_qual_ends_unit() {
    const LOW: u8 = 2;
    const HIGH: u8 = 30;
    let no_low = |r: &HcRead| {
        if !is_empty(r) {
            assert!(
                r.quals.iter().all(|&q| q > LOW),
                "{}",
                cigar_string(&r.cigar)
            );
        }
    };
    for c in cigar_list() {
        let mut read = read_from_cigar(&c);
        let n = read.bases.len();
        for n_low in 0..n {
            let mut quals = vec![HIGH; n];
            quals[..n_low].fill(LOW);
            read.quals = quals;
            no_low(&hard_clip_low_qual_ends(&read, LOW).unwrap());

            let mut quals = vec![HIGH; n];
            quals[n - n_low..].fill(LOW);
            read.quals = quals;
            no_low(&hard_clip_low_qual_ends(&read, LOW).unwrap());

            if n_low <= n / 2 {
                let mut quals = vec![HIGH; n];
                quals[..n_low].fill(LOW);
                quals[n - n_low..].fill(LOW);
                read.quals = quals;
                no_low(&hard_clip_low_qual_ends(&read, LOW).unwrap());
            }
        }
    }
}

fn op_counts(r: &HcRead) -> std::collections::BTreeMap<char, u32> {
    let mut m = std::collections::BTreeMap::new();
    for &(op, n) in &r.cigar {
        *m.entry(rgatk_hc::cigar::op_char(op)).or_insert(0) += n;
    }
    m
}

#[test]
fn hard_clip_soft_clipped_bases_unit() {
    for c in cigar_list() {
        let read = read_from_cigar(&c);
        let clipped = hard_clip_soft_clipped_bases(&read).unwrap();
        assert_unclipped_limits(&read, &clipped);
        let (o, k) = (op_counts(&read), op_counts(&clipped));
        let get = |m: &std::collections::BTreeMap<char, u32>, c| m.get(&c).copied().unwrap_or(0);
        assert_eq!(get(&o, 'H') + get(&o, 'S'), get(&k, 'H'));
        assert_eq!(get(&k, 'S'), 0);
        for op in ['M', 'I', 'D', 'N'] {
            assert_eq!(get(&o, op), get(&k, op));
        }
    }
}

fn leading_len(c: &[(CigarOp, u32)], op: CigarOp) -> i32 {
    for &(o, n) in c {
        if o == op {
            return n as i32;
        }
        if o != CigarOp::HardClip {
            break;
        }
    }
    0
}

#[test]
fn revert_soft_clipped_bases_unit() {
    for c in cigar_list() {
        let cig = parse_cigar(&c).unwrap();
        let leading = leading_len(&cig, CigarOp::SoftClip);
        let inverted: Vec<_> = cig.iter().rev().cloned().collect();
        let tail = leading_len(&inverted, CigarOp::SoftClip);
        let read = read_from_cigar(&c);
        let unclipped = revert_soft_clipped_bases(&read).unwrap();
        assert_unclipped_limits(&read, &unclipped);
        if leading > 0 || tail > 0 {
            assert_eq!(read_start(&unclipped), read_start(&read) - leading, "{c}");
            assert_eq!(read_end(&unclipped), read_end(&read) + tail, "{c}");
        } else {
            assert_eq!(cigar_string(&read.cigar), cigar_string(&unclipped.cigar));
        }
    }
}

#[test]
fn revert_soft_clipped_bases_before_start_of_contig() {
    for soft_start_v in [-10, -1, 0] {
        for alignment_start in [1, 10] {
            let n_matches = 10;
            let n_soft = -(soft_start_v - alignment_start);
            let cigar = format!("{n_soft}S{n_matches}M");
            let mut read = read_from_cigar(&cigar);
            read.start = alignment_start;
            read.end = alignment_start + n_matches - 1;
            assert_eq!(soft_start(&read), soft_start_v);
            assert_eq!(read.start, alignment_start);
            assert_eq!(cigar_string(&read.cigar), cigar);
            let reverted = revert_soft_clipped_bases(&read).unwrap();
            let expected_cigar = format!("{}H{}M", 1 - soft_start_v, read_end(&read));
            assert_eq!(soft_start(&reverted), 1);
            assert_eq!(reverted.start, 1);
            assert_eq!(cigar_string(&reverted.cigar), expected_cigar);
        }
    }
}

#[test]
fn revert_entirely_soft_clipped_reads() {
    let read = read_from_cigar("2H1S3H");
    let clipped = revert_soft_clipped_bases(&read).unwrap();
    assert_eq!(read_start(&clipped), soft_start(&read));
}

// https://github.com/broadinstitute/gatk/issues/3466
#[test]
fn hard_clip_soft_clipped_bases_results_in_empty_read_without_negative_start() {
    let mut read = read_from_cigar("170H70S");
    read.start = 100;
    let clipped = hard_clip_soft_clipped_bases(&read).unwrap();
    assert!(is_empty(&clipped));
    assert!(clipped.bases.is_empty() && clipped.quals.is_empty() && clipped.cigar.is_empty());
    assert!(clipped.is_unmapped());
}

// https://github.com/broadinstitute/gatk/issues/3845
#[test]
fn revert_soft_clipped_bases_on_completely_clipped_read() {
    let mut read = read_from_cigar("41S59H");
    read.start = 1;
    let clipped = revert_soft_clipped_bases(&read).unwrap();
    assert!(is_empty(&clipped));
    assert!(clipped.bases.is_empty() && clipped.quals.is_empty() && clipped.cigar.is_empty());
    assert!(clipped.is_unmapped());
}

// ---------------------------------------------------------------------------------------------
// Hand cases
// ---------------------------------------------------------------------------------------------

#[test]
fn entirely_low_quality_read_is_empty() {
    let read = art_read("r", 100, "5M", b"ACGTA", &[2, 3, 9, 9, 0]);
    let e = hard_clip_low_qual_ends(&read, 9).unwrap();
    assert!(is_empty(&e) && e.is_unmapped() && e.mapq == 0 && e.cigar.is_empty());
    // the RG attribute survives emptyRead, everything else is dropped
    assert!(e.data.get(&Tag::READ_GROUP).is_some());
    assert_eq!(e.data.iter().count(), 1);
}

#[test]
fn low_quality_tails_are_hard_clipped_with_indel_quals() {
    let mut read = art_read("r", 100, "2M1D5M", b"ACGTACG", &[5, 30, 30, 30, 30, 30, 8]);
    read.data.insert(BI, Value::from("abcdefg"));
    let c = hard_clip_low_qual_ends(&read, 9).unwrap();
    assert_eq!(c.start, 101);
    assert_eq!(cigar_string(&c.cigar), "1H1M1D4M1H");
    assert_eq!(c.bases, b"CGTAC");
    // BI was present, so BD is created with the flat Q45 default
    assert_eq!(unphred(&c, BI), vec![65, 66, 67, 68, 69]);
    assert_eq!(unphred(&c, BD), vec![45; 5]);
}

fn unphred(r: &HcRead, t: Tag) -> Vec<u8> {
    match r.data.get(&t) {
        Some(Value::String(s)) => s.iter().map(|c| c - 33).collect(),
        other => panic!("{other:?}"),
    }
}

#[test]
fn signed_quality_bytes_count_as_low_and_clipped_bases_survive_only_below_128() {
    // 200 is a negative Java byte: low at the tail (clipped), but an error in the middle
    let read = art_read("r", 100, "4M", b"ACGT", &[30, 30, 30, 200]);
    let c = hard_clip_low_qual_ends(&read, 9).unwrap();
    assert_eq!(c.bases, b"ACG");
    let mid = art_read("r", 100, "4M", b"ACGT", &[30, 200, 30, 2]);
    assert!(hard_clip_low_qual_ends(&mid, 9).is_err());
}

#[test]
fn adaptor_clipping_rules() {
    // forward read, mate to its left, insert 10: boundary = start + 10 = 110
    let mut r = art_read("r", 100, "20M", &[b'A'; 20], &[30; 20]);
    r.flags = 0x1 | 0x20; // paired, mate reversed
    r.mate_contig = Some(0);
    r.mate_start = Some(95);
    r.template_len = 10;
    assert!(has_well_defined_fragment_size(&r));
    assert_eq!(adaptor_boundary(&r), Some(110));
    let c = hard_clip_adaptor_sequence(&r).unwrap();
    assert_eq!(
        (c.start, cigar_string(&c.cigar)),
        (100, "10M10H".to_string())
    );
    // reverse read: boundary = mateStart - 1 clips everything up to and including it
    let mut r = art_read("r", 100, "20M", &[b'A'; 20], &[30; 20]);
    r.flags = 0x1 | 0x10;
    r.mate_contig = Some(0);
    r.mate_start = Some(105);
    r.template_len = -30;
    assert_eq!(adaptor_boundary(&r), Some(104));
    let c = hard_clip_adaptor_sequence(&r).unwrap();
    assert_eq!(
        (c.start, cigar_string(&c.cigar)),
        (105, "5H15M".to_string())
    );
    // mate on another contig has template length 0: nothing to compute
    r.template_len = 0;
    assert_eq!(adaptor_boundary(&r), None);
    assert_eq!(hard_clip_adaptor_sequence(&r).unwrap(), r);
}

#[test]
fn hard_clip_to_region_cases() {
    let r = art_read("r", 100, "10M", b"ACGTACGTAC", &[30; 10]);
    let c = hard_clip_to_region(&r, 103, 106).unwrap();
    assert_eq!(
        (c.start, cigar_string(&c.cigar), c.bases.clone()),
        (103, "3H4M3H".to_string(), b"TACG".to_vec())
    );
    assert!(is_empty(&hard_clip_to_region(&r, 200, 300).unwrap()));
    assert_eq!(hard_clip_to_region(&r, 90, 120).unwrap(), r);
}

// ---------------------------------------------------------------------------------------------
// ReadCoordinateComparatorUnitTest
// ---------------------------------------------------------------------------------------------

fn art10() -> HcRead {
    art_read("default_read", 10000, "10M", &[b'A'; 10], &[30; 10])
}

#[test]
fn comparator_equal() {
    let (r1, r2) = (art10(), art10());
    assert_eq!(read_coordinate_cmp(&r1, &r2), Ordering::Equal);
    assert_eq!(read_coordinate_cmp(&r2, &r1), Ordering::Equal);
}

#[test]
fn comparator_reverse() {
    let mut r1 = art10();
    r1.flags |= 0x10;
    let r2 = art10();
    assert_eq!(read_coordinate_cmp(&r1, &r2), Ordering::Greater);
    assert_eq!(read_coordinate_cmp(&r2, &r1), Ordering::Less);
}

fn paired(mate_offset: i32) -> HcRead {
    let mut r = art10();
    r.flags |= 0x1;
    r.mate_contig = Some(0);
    r.mate_start = Some(r.start + mate_offset);
    r
}

#[test]
fn comparator_paired() {
    let (r1, r2) = (paired(10), paired(12));
    assert_eq!(read_coordinate_cmp(&r1, &r2), Ordering::Less);
    assert_eq!(read_coordinate_cmp(&r2, &r1), Ordering::Greater);
}

#[test]
fn comparator_paired_vs_unpaired() {
    let (r1, r2) = (paired(10), art10());
    assert_eq!(read_coordinate_cmp(&r1, &r2), Ordering::Greater);
    assert_eq!(read_coordinate_cmp(&r2, &r1), Ordering::Less);
}

#[test]
fn comparator_unmapped_with_assigned_position_vs_mapped() {
    let r1 = art10();
    let mut r2 = art10();
    r2.start = r1.start - 1;
    r2.flags |= 0x4;
    let mut r3 = art10();
    r3.start = r1.start + 1;
    r3.flags |= 0x4;
    assert_eq!(read_coordinate_cmp(&r1, &r2), Ordering::Greater);
    assert_eq!(read_coordinate_cmp(&r2, &r1), Ordering::Less);
    assert_eq!(read_coordinate_cmp(&r1, &r3), Ordering::Less);
    assert_eq!(read_coordinate_cmp(&r3, &r1), Ordering::Greater);
    assert_eq!(read_coordinate_cmp(&r2, &r3), Ordering::Less);
    assert_eq!(read_coordinate_cmp(&r3, &r2), Ordering::Greater);
}

#[test]
fn comparator_position_and_contigs() {
    let mut r1 = art10();
    r1.start += 10;
    let r2 = art10();
    assert_eq!(read_coordinate_cmp(&r1, &r2), Ordering::Greater);
    assert_eq!(read_coordinate_cmp(&r2, &r1), Ordering::Less);
    let mut r2 = art10();
    r2.contig = 1;
    assert_eq!(read_coordinate_cmp(&art10(), &r2), Ordering::Less);
    assert_eq!(read_coordinate_cmp(&r2, &art10()), Ordering::Greater);
}

#[test]
fn comparator_ties_by_name_flags_mapq_mate_fragment_length() {
    let base = art10();
    let mut a = base.clone();
    let mut b = base.clone();
    a.name = b"a".to_vec();
    b.name = b"b".to_vec();
    assert_eq!(read_coordinate_cmp(&a, &b), Ordering::Less);
    // flags
    let (mut a, mut b) = (base.clone(), base.clone());
    b.flags |= 0x400;
    assert_eq!(read_coordinate_cmp(&a, &b), Ordering::Less);
    // mapq
    b.flags = a.flags;
    a.mapq = 10;
    b.mapq = 20;
    assert_eq!(read_coordinate_cmp(&a, &b), Ordering::Less);
    // mate contig, mate start (paired only)
    let (mut a, mut b) = (paired(10), paired(10));
    b.mate_contig = Some(1);
    assert_eq!(read_coordinate_cmp(&a, &b), Ordering::Less);
    b.mate_contig = Some(0);
    b.mate_start = Some(a.mate_start.unwrap() + 1);
    assert_eq!(read_coordinate_cmp(&a, &b), Ordering::Less);
    // fragment length last; unpaired reads ignore the mate fields
    a.mate_start = b.mate_start;
    a.template_len = 5;
    b.template_len = 7;
    assert_eq!(read_coordinate_cmp(&a, &b), Ordering::Less);
    let (mut u, mut v) = (art10(), art10());
    u.mate_start = Some(5);
    v.mate_start = Some(9);
    assert_eq!(read_coordinate_cmp(&u, &v), Ordering::Equal);
}

// ---------------------------------------------------------------------------------------------
// FragmentUtilsUnitTest
// ---------------------------------------------------------------------------------------------

const HIGH_QUALITY: u8 = 30;
const OVERLAPPING_QUALITY: u8 = 20;

#[allow(clippy::too_many_arguments)]
fn make_overlapping_read(
    left_flank: &str,
    left_qual: u8,
    overlap_bases: &str,
    overlap_quals: &[u8],
    right_flank: &str,
    right_qual: u8,
    alignment_start: i32,
    left_softclip: i32,
    right_softclip: i32,
) -> HcRead {
    let bases = format!("{left_flank}{overlap_bases}{right_flank}");
    let read_length = bases.len() as i32;
    let mut quals = vec![left_qual; left_flank.len()];
    quals.extend_from_slice(overlap_quals);
    quals.extend(vec![right_qual; right_flank.len()]);
    let cigar = format!(
        "{}{}M{}",
        if left_softclip != 0 {
            format!("{left_softclip}S")
        } else {
            String::new()
        },
        read_length - right_softclip - left_softclip,
        if right_softclip != 0 {
            format!("{right_softclip}S")
        } else {
            String::new()
        },
    );
    let mut r = art_read(
        "myRead",
        alignment_start + left_softclip,
        &cigar,
        bases.as_bytes(),
        &quals,
    );
    r.mapq = 60;
    r
}

const ALL_OVERLAPPING: &str = "ACGTACGTGGAACCTTAG";

fn adjust(a: &mut HcRead, b: &mut HcRead) {
    adjust_quals_of_overlapping_paired_fragments(a, b, true).unwrap();
}

#[test]
fn adjusting_two_reads() {
    for overlap_size in 1..ALL_OVERLAPPING.len() {
        let ob = &ALL_OVERLAPPING[..overlap_size];
        let oq = vec![HIGH_QUALITY; overlap_size];
        let mut r1 = make_overlapping_read("CCC", HIGH_QUALITY, ob, &oq, "", HIGH_QUALITY, 1, 0, 0);
        let mut r2 = make_overlapping_read("", HIGH_QUALITY, ob, &oq, "AAA", HIGH_QUALITY, 4, 0, 0);
        adjust(&mut r1, &mut r2);
        let l1 = r1.quals.len();
        assert!(r1.quals[..l1 - overlap_size]
            .iter()
            .all(|&q| q == HIGH_QUALITY));
        assert!(r1.quals[l1 - overlap_size..]
            .iter()
            .all(|&q| q == OVERLAPPING_QUALITY));
        assert!(r2.quals[..overlap_size]
            .iter()
            .all(|&q| q == OVERLAPPING_QUALITY));
        assert!(r2.quals[overlap_size..].iter().all(|&q| q == HIGH_QUALITY));
    }
}

#[test]
fn adjusting_two_reads_with_soft_clips_not_overlapping() {
    for overlap_size in 1..ALL_OVERLAPPING.len() {
        for ls in 0..=3 {
            for rsc in 0..=3 {
                let ob = &ALL_OVERLAPPING[..overlap_size];
                let oq = vec![HIGH_QUALITY; overlap_size];
                let mut r1 =
                    make_overlapping_read("CCC", HIGH_QUALITY, ob, &oq, "", HIGH_QUALITY, 1, ls, 0);
                let mut r2 = make_overlapping_read(
                    "",
                    HIGH_QUALITY,
                    ob,
                    &oq,
                    "AAA",
                    HIGH_QUALITY,
                    4,
                    0,
                    rsc,
                );
                adjust(&mut r1, &mut r2);
                let l1 = r1.quals.len();
                assert!(r1.quals[..l1 - overlap_size]
                    .iter()
                    .all(|&q| q == HIGH_QUALITY));
                assert!(r1.quals[l1 - overlap_size..]
                    .iter()
                    .all(|&q| q == OVERLAPPING_QUALITY));
                assert!(r2.quals[..overlap_size]
                    .iter()
                    .all(|&q| q == OVERLAPPING_QUALITY));
                assert!(r2.quals[overlap_size..].iter().all(|&q| q == HIGH_QUALITY));
            }
        }
    }
}

/// A Java `for (i = a; i < b; i++)` range: empty when `a >= b`.
fn range(v: &[u8], a: usize, b: usize) -> &[u8] {
    if a < b {
        &v[a..b]
    } else {
        &[]
    }
}

#[test]
fn adjusting_two_reads_with_soft_clips_overlapping_each_other() {
    for overlap_size in 1..ALL_OVERLAPPING.len() {
        for ls in 0..=overlap_size {
            for rsc in 0..=overlap_size {
                let (read2_soft, read1_soft) = (ls, rsc);
                let ob = &ALL_OVERLAPPING[..overlap_size];
                let oq = vec![HIGH_QUALITY; overlap_size];
                let mut r1 = make_overlapping_read(
                    "CCC",
                    HIGH_QUALITY,
                    ob,
                    &oq,
                    "",
                    HIGH_QUALITY,
                    1,
                    0,
                    rsc as i32,
                );
                let mut r2 = make_overlapping_read(
                    "",
                    HIGH_QUALITY,
                    ob,
                    &oq,
                    "AAA",
                    HIGH_QUALITY,
                    4,
                    ls as i32,
                    0,
                );
                adjust(&mut r1, &mut r2);
                let l1 = r1.quals.len();
                assert!(r1.quals[..l1 - overlap_size]
                    .iter()
                    .all(|&q| q == HIGH_QUALITY));
                assert!(
                    range(&r1.quals, l1 - overlap_size + read2_soft, l1 - read1_soft)
                        .iter()
                        .all(|&q| q == OVERLAPPING_QUALITY)
                );
                assert!(r1.quals[l1 - read1_soft..]
                    .iter()
                    .all(|&q| q == HIGH_QUALITY));
                assert!(r2.quals[..read2_soft].iter().all(|&q| q == HIGH_QUALITY));
                assert!(range(&r2.quals, read2_soft, overlap_size - read1_soft)
                    .iter()
                    .all(|&q| q == OVERLAPPING_QUALITY));
                assert!(r2.quals[overlap_size..].iter().all(|&q| q == HIGH_QUALITY));
            }
        }
    }
}

#[test]
fn leading_indel_behaviour_for_overlapping_reads() {
    let oq = [HIGH_QUALITY; 4];
    let mut r1 = make_overlapping_read("CCC", HIGH_QUALITY, "ACGT", &oq, "", HIGH_QUALITY, 1, 0, 0);
    let mut r2 =
        make_overlapping_read("T", HIGH_QUALITY, "ACGT", &oq, "AAA", HIGH_QUALITY, 4, 0, 0);
    r2.cigar = parse_cigar("1I7M").unwrap();
    r2.end = r2.start + reference_length(&r2.cigar) - 1;
    adjust(&mut r1, &mut r2);
    let (h, o) = (HIGH_QUALITY, OVERLAPPING_QUALITY);
    assert_eq!(r1.quals, vec![h, h, h, o, o, o, o]);
    assert_eq!(r2.quals, vec![h, o, o, o, o, h, h, h]);
}

#[test]
fn indel_behaviour_for_overlapping_reads() {
    let mut r1 = make_overlapping_read(
        "CCC",
        HIGH_QUALITY,
        "ACGTTG",
        &[HIGH_QUALITY; 6],
        "",
        HIGH_QUALITY,
        1,
        0,
        0,
    );
    let mut r2 = make_overlapping_read(
        "",
        HIGH_QUALITY,
        "ACGAATTG",
        &[HIGH_QUALITY; 8],
        "AAA",
        HIGH_QUALITY,
        4,
        0,
        0,
    );
    // the unit test's 8 overlap bases get 9 qualities in GATK; here quals match the bases (11)
    r2.cigar = parse_cigar("3M2I6M").unwrap();
    r2.end = r2.start + reference_length(&r2.cigar) - 1;
    adjust(&mut r1, &mut r2);
    let (h, o) = (HIGH_QUALITY, OVERLAPPING_QUALITY);
    assert_eq!(r1.quals, vec![h, h, h, o, o, o, 0, 0, 0]);
    assert_eq!(r2.quals, vec![o, o, o, 0, 0, 0, h, h, h, h, h]);
}

#[test]
fn reads_with_quality_above_127_make_the_pair_adjustment_fail() {
    let mut r1 = make_overlapping_read(
        "CCC",
        HIGH_QUALITY,
        "ACGT",
        &[HIGH_QUALITY; 4],
        "",
        HIGH_QUALITY,
        1,
        0,
        0,
    );
    let mut r2 = make_overlapping_read(
        "",
        HIGH_QUALITY,
        "ACGT",
        &[HIGH_QUALITY; 4],
        "AAA",
        HIGH_QUALITY,
        4,
        0,
        0,
    );
    r2.quals[6] = 200;
    assert!(adjust_quals_of_overlapping_paired_fragments(&mut r1, &mut r2, true).is_err());
}
