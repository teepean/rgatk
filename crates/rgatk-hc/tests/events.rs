// Ported from GATK 4.6.2.0 EventMapUnitTest.java and HaplotypeUnitTest.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::events` and `Haplotype::trim`: GATK's `EventMapUnitTest` (MNPs, overlapping events,
//! compound events) and `HaplotypeUnitTest`'s trimming cases, plus hand cases whose GATK results
//! were checked in jshell against the 4.6.2.0 jar (compound events, unsupported combinations,
//! insertions at the haplotype ends, `N` bases, an unsupported CIGAR operator). The generated
//! regions' events are compared with GATK in `tests/trimmer.rs`.

use rgatk_hc::cigar::{cigar_string, parse_cigar};
use rgatk_hc::events::{
    event_map_from_haplotype, event_map_from_haplotype_with_mnp_distance, haplotype_event_cmp,
    make_compound_events, Event, EventMap,
};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::HcError;

/// `new Haplotype(bases, false, hapStart, cigar)` (the CIGAR goes through `setCigar`).
fn hap(bases: &str, hap_start: i32, cigar: &str) -> Haplotype {
    let mut h = Haplotype::new(bases.as_bytes(), false);
    h.alignment_start_hap_wrt_ref = hap_start;
    h.set_cigar(&parse_cigar(cigar).unwrap()).unwrap();
    h
}

fn ev(start: i32, r: &str, a: &str) -> Event {
    Event::new(0, start, r.as_bytes(), a.as_bytes()).unwrap()
}

fn text(e: &Event) -> String {
    format!(
        "{}:{}>{}-{}",
        e.start,
        String::from_utf8_lossy(&e.ref_allele),
        String::from_utf8_lossy(&e.alt_allele),
        e.end
    )
}

/// The events of `hap_bases`/`cigar` at `hap_start` against `ref_bases` (located at 1), as
/// jshell printed GATK's, or "EXC <message>".
fn events_text(ref_bases: &str, hap_bases: &str, cigar: &str, hap_start: i32) -> String {
    let h = hap(hap_bases, hap_start, cigar);
    match event_map_from_haplotype(&h, ref_bases.as_bytes(), 1) {
        Ok(m) => m.events().map(|e| text(e) + " ").collect(),
        Err(e) => format!("EXC {e}"),
    }
}

// ---- EventMapUnitTest ----------------------------------------------------------------------

#[test]
fn mnps() {
    let just_zero = vec![0];
    type Case<'a> = (&'a str, &'a str, &'a str, Vec<i32>, Vec<(&'a str, &'a str)>);
    let cases: Vec<Case> = vec![
        (
            "TTTGGGAAA",
            "TTTCCCAAA",
            "3M3X3M",
            vec![1, 2, 3, 5, 10],
            vec![("GGG", "CCC")],
        ),
        (
            "TTTGGGAAA",
            "TTTCCCAAA",
            "3M3X3M",
            just_zero.clone(),
            vec![("G", "C"), ("G", "C"), ("G", "C")],
        ),
        (
            "TTTGGGAAA",
            "TTTCCCAAA",
            "9M",
            vec![1, 2, 3, 5, 10],
            vec![("GGG", "CCC")],
        ),
        (
            "TTTGGGAAA",
            "TTTCCCAAA",
            "9M",
            just_zero.clone(),
            vec![("G", "C"), ("G", "C"), ("G", "C")],
        ),
        (
            "TTTTTTTTT",
            "ATATATATA",
            "9M",
            vec![2],
            vec![("TTTTTTTTT", "ATATATATA")],
        ),
        (
            "ACGT",
            "CGTA",
            "4M",
            vec![1, 2, 3, 5, 10],
            vec![("ACGT", "CGTA")],
        ),
        (
            "ACGT",
            "CGTA",
            "4M",
            just_zero.clone(),
            vec![("A", "C"), ("C", "G"), ("G", "T"), ("T", "A")],
        ),
        (
            "ACTTGC",
            "CATTCG",
            "6M",
            vec![1, 2],
            vec![("AC", "CA"), ("GC", "CG")],
        ),
        (
            "ACTTGC",
            "CATTCG",
            "6M",
            vec![3, 5, 10],
            vec![("ACTTGC", "CATTCG")],
        ),
        (
            "ACTTGC",
            "CATTCG",
            "6M",
            just_zero,
            vec![("A", "C"), ("C", "A"), ("G", "C"), ("C", "G")],
        ),
    ];
    for (ref_bases, hap_bases, cigar, dists, expected) in cases {
        let h = hap(hap_bases, 0, cigar);
        for d in dists {
            let m =
                event_map_from_haplotype_with_mnp_distance(&h, ref_bases.as_bytes(), 1, d).unwrap();
            let got: Vec<(String, String)> = m
                .events()
                .map(|e| {
                    (
                        String::from_utf8(e.ref_allele.clone()).unwrap(),
                        String::from_utf8(e.alt_allele.clone()).unwrap(),
                    )
                })
                .collect();
            let want: Vec<(String, String)> = expected
                .iter()
                .map(|(r, a)| (r.to_string(), a.to_string()))
                .collect();
            assert_eq!(got, want, "{ref_bases} {hap_bases} {cigar} {d}");
        }
    }
}

#[test]
fn overlapping_events() {
    // loc   1234567890123
    // ref:  AAAAAAAAAACGG--TCA
    // hap1:        AAA---TTTCA (CGG deletion followed by a TT insertion)
    // hap2:        AAA-----TCA (CGG deletion only)
    // hap3:        AAACGA--TCA (G->A SNP at pos 13)
    // hap4:        AAACGGTTTCA (TT insertion only)
    let del = Some(("ACGG", "A"));
    let ins = Some(("G", "GTT"));
    let snp = Some(("G", "A"));
    type Case<'a> = (&'a str, &'a str, i32, Option<(&'a str, &'a str)>);
    let cases: Vec<Case> = vec![
        ("AAATTTCA", "3M3D2I3M", 10, del),
        ("AAATTTCA", "3M3D2I3M", 11, del),
        ("AAATTTCA", "3M3D2I3M", 12, del),
        ("AAATTTCA", "3M3D2I3M", 13, ins),
        ("AAATCA", "3M3D3M", 10, del),
        ("AAATCA", "3M3D3M", 11, del),
        ("AAATCA", "3M3D3M", 12, del),
        ("AAATCA", "3M3D3M", 13, del),
        ("AAACGATCA", "9M", 10, None),
        ("AAACGATCA", "9M", 11, None),
        ("AAACGATCA", "9M", 12, None),
        ("AAACGATCA", "9M", 13, snp),
        ("AAACGGTTTCA", "6M2I3M", 10, None),
        ("AAACGGTTTCA", "6M2I3M", 11, None),
        ("AAACGGTTTCA", "6M2I3M", 12, None),
        ("AAACGGTTTCA", "6M2I3M", 13, ins),
    ];
    let ref_bases = "AAAAAAAAAACGGTCA";
    for (bases, cigar, loc, expected) in cases {
        let h = hap(bases, 7, cigar);
        let m = event_map_from_haplotype_with_mnp_distance(&h, ref_bases.as_bytes(), 1, 1).unwrap();
        let got = m.overlapping_events(loc);
        match expected {
            None => assert!(got.is_empty(), "{bases} {cigar} {loc}"),
            Some((r, a)) => {
                assert_eq!(got.len(), 1, "{bases} {cigar} {loc}");
                assert_eq!(got[0].ref_allele, r.as_bytes());
                assert_eq!(got[0].alt_allele, a.as_bytes());
            }
        }
    }
}

#[test]
fn make_block() {
    let cases = [
        (("A", "G"), ("AGT", "A"), ("AGT", "G")),
        (("A", "G"), ("A", "AGT"), ("A", "GGT")),
        (("AC", "A"), ("A", "AGT"), ("AC", "AGT")),
        (("ACGTA", "A"), ("A", "AG"), ("ACGTA", "AG")),
        (("AC", "A"), ("A", "AGCGT"), ("AC", "AGCGT")),
        (("A", "ACGTA"), ("AG", "A"), ("AG", "ACGTA")),
        (("A", "AC"), ("AGCGT", "A"), ("AGCGT", "AC")),
    ];
    for (first, second, expected) in cases {
        let e1 = ev(10, first.0, first.1);
        let e2 = ev(10, second.0, second.1);
        let want = ev(10, expected.0, expected.1);
        assert_eq!(
            make_compound_events(&e1, &e2).unwrap(),
            want,
            "{first:?} {second:?}"
        );
    }
}

// ---- hand cases (GATK results from jshell) ---------------------------------------------------

#[test]
fn snp_and_insertion_at_one_start_make_a_compound_event() {
    assert_eq!(
        events_text("ACGTACGTAC", "ACGAGGACGTAC", "4M2I6M", 0),
        "4:T>AGG-4 "
    );
    // a SNP before a deletion: the deletion's reference with the SNP's base
    assert_eq!(
        events_text("ACGTACGTAC", "ACGAGTAC", "4M2D4M", 0),
        "4:TAC>A-6 "
    );
    assert_eq!(
        text(&make_compound_events(&ev(2, "G", "T"), &ev(2, "G", "GAA")).unwrap()),
        "2:G>TAA-2"
    );
    assert_eq!(
        text(&make_compound_events(&ev(2, "G", "GAA"), &ev(2, "G", "T")).unwrap()),
        "2:G>TAA-2"
    );
    // an insertion with a deletion (setCigar puts a deletion before an adjacent insertion, so a
    // haplotype never has both at one start): minimal representation of GAC>GTTC
    assert_eq!(
        text(&make_compound_events(&ev(2, "GAC", "G"), &ev(2, "G", "GTTC")).unwrap()),
        "2:GA>GTT-3"
    );
    // setCigar's reordering: 2M1I2D3M becomes a deletion, then an insertion after it
    assert_eq!(
        events_text("TGGACGT", "TGACGT", "2M1I2D3M", 0),
        "2:GGA>G-4 4:A>AA-4 "
    );
}

#[test]
fn unsupported_combinations_are_errors() {
    let msg = |r: Result<Event, HcError>| match r {
        Err(HcError::Event(m)) => m,
        other => panic!("expected an event error, got {other:?}"),
    };
    assert_eq!(
        msg(make_compound_events(&ev(2, "G", "A"), &ev(2, "G", "C"))),
        "Trying to put two overlapping SNPs in one EventMap.  This could be a CIGAR bug."
    );
    assert_eq!(
        msg(make_compound_events(&ev(2, "GA", "G"), &ev(2, "GAA", "G"))),
        "Can only merge single insertion with deletion (or vice versa)"
    );
    assert_eq!(
        msg(make_compound_events(&ev(2, "G", "GA"), &ev(2, "G", "GAA"))),
        "Can only merge single insertion with deletion (or vice versa)"
    );
    // GGA>G with G>GA is GGA>GA, whose minimal representation empties the alternate allele
    assert_eq!(
        msg(make_compound_events(&ev(2, "GGA", "G"), &ev(2, "G", "GA"))),
        "Null alleles are not supported"
    );
    // a third event at a start combines with the compound one: SNP + insertion is an insertion
    let m = EventMap::new(vec![ev(2, "G", "T"), ev(2, "G", "GA"), ev(2, "GCC", "G")]).unwrap();
    assert_eq!(m.events().map(text).collect::<Vec<_>>(), ["2:GCC>TA-4"]);
    // SNP + deletion is a deletion-like GC>T, which cannot merge with another deletion
    assert!(EventMap::new(vec![ev(2, "G", "T"), ev(2, "GC", "G"), ev(2, "GCC", "G")]).is_err());
    assert_eq!(
        msg(Event::new(0, 2, b"GA", b"GA")),
        "ref and alt alleles are identical"
    );
    assert_eq!(
        msg(Event::new(0, 2, b"GXC", b"T")),
        "Unexpected base in allele bases 'GXC'"
    );
    assert_eq!(
        events_text("ACGTACGTAC", "ACGTGTAC", "4M2N4M", 0),
        "EXC Unsupported cigar operator created during SW alignment: N"
    );
    let mut no_cigar = Haplotype::new(b"ACGT", false);
    no_cigar.alignment_start_hap_wrt_ref = 0;
    assert!(event_map_from_haplotype(&no_cigar, b"ACGT", 1).is_err());
}

#[test]
fn insertions_at_the_haplotype_ends_and_deletions_at_the_contig_start_are_dropped() {
    // an insertion as the first or last CIGAR element (position 0 of the haplotype)
    assert_eq!(events_text("ACGTACGTAC", "TTACGTACGTAC", "2I10M", 0), "");
    assert_eq!(events_text("ACGTACGTAC", "ACGTACGTACTT", "10M2I", 0), "");
    assert_eq!(
        events_text("TTTTACGTACGTAC", "TTACGTACGTAC", "2I10M", 4),
        ""
    );
    // a deletion at reference offset 0 is dropped, the rest is aligned from offset 2
    assert_eq!(
        events_text("ACGTACGTAC", "ACGTACGT", "2D8M", 0),
        "3:G>A-3 4:T>C-4 5:A>G-5 6:C>T-6 7:G>A-7 8:T>C-8 9:A>G-9 10:C>T-10 "
    );
    // a mid-haplotype insertion is kept, its start the base before it
    assert_eq!(
        events_text("ACGTACGTAC", "ACGTTTACGTAC", "4M2I6M", 0),
        "4:T>TTT-4 "
    );
    assert_eq!(
        events_text("ACGTACGTAC", "ACGTGTAC", "4M2D4M", 0),
        "4:TAC>T-6 "
    );
    // the offset into the padded reference
    assert_eq!(
        events_text("TTTTACGTACGTAC", "ACGAACGTAC", "10M", 4),
        "8:T>A-8 "
    );
    // a negative offset (an SW failure) has no events
    let mut h = hap("ACGT", 0, "4M");
    h.alignment_start_hap_wrt_ref = -1;
    assert!(event_map_from_haplotype(&h, b"TTTT", 1).unwrap().is_empty());
}

#[test]
fn events_with_n_are_skipped() {
    assert_eq!(events_text("ACGTACGTAC", "ACGNACGTAC", "10M", 0), "");
    assert_eq!(events_text("ACGNACGTAC", "ACGTACGTAC", "10M", 0), "");
    assert_eq!(events_text("ACGTACGTAC", "ACGTNACGTAC", "4M1I6M", 0), "");
    assert_eq!(events_text("ACGTNCGTAC", "ACGTGTAC", "4M2D4M", 0), "");
    // the event next to an N is kept
    assert_eq!(
        events_text("ACGTACGTAC", "ACNTAAGTAC", "10M", 0),
        "6:C>A-6 "
    );
}

#[test]
fn event_comparator_and_equality() {
    use std::cmp::Ordering::*;
    assert_eq!(
        haplotype_event_cmp(&ev(5, "A", "C"), &ev(6, "A", "C")),
        Less
    );
    // a longer reference allele sorts after, whatever the alternate
    assert_eq!(
        haplotype_event_cmp(&ev(5, "AC", "A"), &ev(5, "A", "T")),
        Greater
    );
    // alternate bases, then length
    assert_eq!(
        haplotype_event_cmp(&ev(5, "A", "AC"), &ev(5, "A", "AG")),
        Less
    );
    assert_eq!(
        haplotype_event_cmp(&ev(5, "A", "ACC"), &ev(5, "A", "AC")),
        Greater
    );
    assert_eq!(
        haplotype_event_cmp(&ev(5, "A", "C"), &ev(5, "A", "C")),
        Equal
    );
    // equality ignores the contig
    assert_eq!(Event::new(3, 5, b"A", b"C").unwrap(), ev(5, "A", "C"));
    // alleles are upper-cased, minimal representation trims a common suffix
    let e = Event::new(0, 2, b"gac", b"t").unwrap();
    assert_eq!(
        (e.ref_allele.as_slice(), e.alt_allele.as_slice()),
        (&b"GAC"[..], &b"T"[..])
    );
    assert_eq!(text(&ev(2, "GAC", "TAC")), "2:G>T-2");
}

// ---- HaplotypeUnitTest: trimming ---------------------------------------------------------------

fn located(bases: &str, start: i32, end: i32) -> Haplotype {
    let mut h = Haplotype::new(bases.as_bytes(), false);
    h.location = Some((0, start, end));
    h
}

#[test]
fn trim() {
    let full_bases = "ACGTAACCGGT";
    let (loc_start, loc_stop) = (10, 20);
    for trim_start in loc_start..loc_stop {
        for trim_stop in trim_start..=loc_stop {
            let start = trim_start - loc_start;
            let stop = start + (trim_stop - trim_start) + 1;
            let expected_bases = &full_bases[start as usize..stop as usize];
            let mut full = located(full_bases, loc_start, loc_stop);
            full.alignment_start_hap_wrt_ref = 10;
            full.set_cigar(&parse_cigar(&format!("{}M", full.len())).unwrap())
                .unwrap();
            let (t0, t1) = (start + loc_start, stop + loc_start - 1);
            let actual = full.trim(t0, t1, false).unwrap().unwrap();
            assert_eq!(actual.bases, expected_bases.as_bytes());
            assert_eq!(actual.location, Some((0, t0, t1)));
            assert_eq!(
                cigar_string(&actual.cigar),
                format!("{}M", expected_bases.len())
            );
            assert_eq!(actual.alignment_start_hap_wrt_ref, 10 + start);
        }
    }
    let mut full = located("ACT", 10, 14);
    full.alignment_start_hap_wrt_ref = 10;
    full.set_cigar(&parse_cigar("1M2D2M").unwrap()).unwrap();
    assert!(full.trim(11, 12, false).unwrap().is_none());
    assert!(full.trim(10, 12, false).unwrap().is_none());
    assert!(full.trim(11, 13, false).unwrap().is_none());
}

#[test]
fn trim_leading_and_trailing_insertions() {
    // bases, cigar, start, stop (0-based reference offsets from the haplotype start), cigar, bases
    let cases = [
        ("ACGTACGT", "2M2I4M", 1, 5, "1M2I4M", "CGTACGT"),
        ("ACGTACGT", "2M2I4M", 2, 5, "4M", "ACGT"),
        ("ACGTACGT", "2M2I4M", 3, 5, "3M", "CGT"),
        ("ACGTACGT", "2M2I4M", 0, 2, "2M2I1M", "ACGTA"),
        ("ACGTACGT", "2M2I4M", 0, 1, "2M", "AC"),
    ];
    let offset = 10;
    for (bases, cigar, start, stop, want_cigar, want_bases) in cases {
        let c = parse_cigar(cigar).unwrap();
        let mut h = located(
            bases,
            offset,
            offset + rgatk_hc::cigar::reference_length(&c) - 1,
        );
        h.alignment_start_hap_wrt_ref = offset;
        h.set_cigar(&c).unwrap();
        let t = h
            .trim(offset + start, offset + stop, false)
            .unwrap()
            .unwrap();
        assert_eq!(cigar_string(&t.cigar), want_cigar, "{cigar} {start} {stop}");
        assert_eq!(t.bases, want_bases.as_bytes());
    }
}

#[test]
fn bad_trims_are_errors() {
    let h = located("ACGTAACCGGT", 10, 20);
    assert!(h.trim(1, 20, false).is_err());
    let no_loc = Haplotype::new(b"ACGTAACCGGT", false);
    assert!(no_loc.trim(1, 20, false).is_err());
}

#[test]
fn trim_keeps_the_score_and_the_reference_flag_unless_ignored() {
    let mut h = located("ACGTAACCGGT", 10, 20);
    h.is_ref = true;
    h.score = -1.5;
    h.set_cigar(&parse_cigar("11M").unwrap()).unwrap();
    let t = h.trim(12, 15, false).unwrap().unwrap();
    assert!(t.is_ref);
    assert_eq!(t.score, -1.5);
    assert!(!h.trim(12, 15, true).unwrap().unwrap().is_ref);
}
