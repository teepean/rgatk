// Ported from GATK 4.6.2.0 SmithWatermanAlignerAbstractUnitTest.java, SmithWatermanJavaAlignerUnitTest.java, CigarUtilsUnitTest.java, CigarBuilderUnitTest.java and AlignmentUtilsUnitTest.java (test data providers; Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `rgatk_hc::{sw, cigar, cigar_utils}` against GATK 4.6.2.0: ported GATK unit-test cases,
//! explicit cases in `tests/data/sw_values.tsv` and digests over generated inputs in
//! `tests/data/sw_digests.tsv` (both written by `scripts/oracle/hc-sw-fixtures.jsh`, whose
//! generators the functions below twin draw for draw).

mod common;

use common::{fixture, Fnv64, XorShift64, SEED};
use rgatk_hc::cigar::{cigar_string, parse_cigar, Cigar, CigarBuilder};
use rgatk_hc::cigar_utils::{
    calculate_cigar, get_bases_covering_ref_interval, left_align_indels, trim_cigar_by_bases,
    trim_cigar_by_reference,
};
use rgatk_hc::pairhmm::available_levels;
use rgatk_hc::sw::{
    align, align_at, SwOverhang, SwParameters, ALIGNMENT_TO_BEST_HAPLOTYPE, NEW_SW_PARAMETERS,
    ORIGINAL_DEFAULT, STANDARD_NGS,
};

const PARAMS: [SwParameters; 3] = [NEW_SW_PARAMETERS, STANDARD_NGS, ALIGNMENT_TO_BEST_HAPLOTYPE];
const OVERHANGS: [SwOverhang; 4] = [
    SwOverhang::SoftClip,
    SwOverhang::Indel,
    SwOverhang::LeadingIndel,
    SwOverhang::Ignore,
];

fn cig(s: &str) -> Cigar {
    parse_cigar(s).unwrap()
}

// ---------------------------------------------------------------------------------------------
// SmithWatermanAlignerAbstractUnitTest
// ---------------------------------------------------------------------------------------------

fn assert_alignment(
    reference: &str,
    read: &str,
    expected_start: i32,
    expected_cigar: &str,
    weights: &SwParameters,
    strategy: SwOverhang,
) {
    let a = align(reference.as_bytes(), read.as_bytes(), weights, strategy).unwrap();
    assert_eq!(a.offset, expected_start, "{reference} {read}");
    assert_eq!(cigar_string(&a.cigar), expected_cigar, "{reference} {read}");
}

#[test]
fn sw_read_aligned_to_ref_complex_alignment() {
    assert_alignment(
        "AAAGGACTGACTG",
        "ACTGACTGACTG",
        1,
        "12M",
        &ORIGINAL_DEFAULT,
        SwOverhang::SoftClip,
    );
}

#[test]
fn sw_odd_no_alignment() {
    let ref1 = "AAAGACTACTG";
    let read1 = "AACGGACACTG";
    let w1 = SwParameters {
        match_value: 50,
        mismatch_penalty: -100,
        gap_open_penalty: -220,
        gap_extend_penalty: -12,
    };
    let w2 = SwParameters {
        match_value: 200,
        mismatch_penalty: -50,
        gap_open_penalty: -300,
        gap_extend_penalty: -22,
    };
    assert_alignment(ref1, read1, 1, "2M2I3M1D4M", &w1, SwOverhang::SoftClip);
    assert_alignment(ref1, read1, 0, "11M", &w2, SwOverhang::SoftClip);
}

#[test]
fn sw_indels_at_start_and_end() {
    assert_alignment(
        "AAACCCCC",
        "CCCCCGGG",
        3,
        "5M3S",
        &ORIGINAL_DEFAULT,
        SwOverhang::SoftClip,
    );
}

#[test]
fn sw_degenerate_alignment_with_indels_at_both_ends() {
    assert_alignment(
        "TGTGTGTGTGTGTGACAGAGAGAGAGAGAGAGAGAGAGAGAGAGA",
        "ACAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGA",
        14,
        "31M20S",
        &STANDARD_NGS,
        SwOverhang::SoftClip,
    );
}

#[test]
fn sw_identical_alignments_with_differing_flank_lengths() {
    let strip = |s: &str| s.replace('-', "");
    let padded_ref = "GCGTCGCAGTCTTAAGGCCCCGCCTTTTCAGACAGCTTCCGCTGGGCCTGGGCCGCTGCGGGGCGGTCACGGCCCCTTTAAGCCTGAGCCCCGCCCCCTGGCTCCCCGCCCCCTCTTCTCCCCTCCCCCAAGCCAGCACCTGGTGCCCCGGCGGGTCGTGCGGCGCGGCGCTCCGCGGTGAGCGCCTGACCCCGAGGGGGCCCGGGGCCGCGTCCCTGGGCCCTCCCCACCCTTGCGGTGGCCTCGCGGGTCCCAGGGGCGGGGCTGGAGCGGCAGCAGGGCCGGGGAGATGGGCGGTGGGGAGCGCGGGAGGGACCGGGCCGAGCCGGGGGAAGGGCTCCGGTGACT";
    let padded_hap = strip("GCGTCGCAGTCTTAAGGCCCCGCCTTTTCAGACAGCTTCCGCTGGGCCTGGGCCGCTGCGGGGCGGTCACGGCCCCTTTAAGCCTGAGCCCCGCCCCCTGGCTCCCCGCCCCCTCTTCTCCCCTCCCCCAAGCCAGCACCTGGTGCCCCGGCGGGTCGTGCGGCGCGGCGCTCCGCGGTGAGCGCCTGACCCCGA--GGGCC---------------GGGCCCTCCCCACCCTTGCGGTGGCCTCGCGGGTCCCAGGGGCGGGGCTGGAGCGGCAGCAGGGCCGGGGAGATGGGCGGTGGGGAGCGCGGGAGGGACCGGGCCGAGCCGGGGGAAGGGCTCCGGTGACT");
    let not_padded_ref = "CTTTAAGCCTGAGCCCCGCCCCCTGGCTCCCCGCCCCCTCTTCTCCCCTCCCCCAAGCCAGCACCTGGTGCCCCGGCGGGTCGTGCGGCGCGGCGCTCCGCGGTGAGCGCCTGACCCCGAGGGGGCCCGGGGCCGCGTCCCTGGGCCCTCCCCACCCTTGCGGTGGCCTCGCGGGTCCCAGGGGCGGGGCTGGAGCGGCAGCAGGGCCGGGGAGATGGGCGGTGGGGAGCGCGGGAGGGA";
    let not_padded_hap = strip("CTTTAAGCCTGAGCCCCGCCCCCTGGCTCCCCGCCCCCTCTTCTCCCCTCCCCCAAGCCAGCACCTGGTGCCCCGGCGGGTCGTGCGGCGCGGCGCTCCGCGGTGAGCGCCTGACCCCGA---------GGGCC--------GGGCCCTCCCCACCCTTGCGGTGGCCTCGCGGGTCCCAGGGGCGGGGCTGGAGCGGCAGCAGGGCCGGGGAGATGGGCGGTGGGGAGCGCGGGAGGGA");
    let pad = |s: &str| format!("NNNNNNNNNN{s}NNNNNNNNNN");
    let a = align(
        pad(padded_ref).as_bytes(),
        pad(&padded_hap).as_bytes(),
        &NEW_SW_PARAMETERS,
        SwOverhang::SoftClip,
    )
    .unwrap();
    let b = align(
        pad(not_padded_ref).as_bytes(),
        pad(&not_padded_hap).as_bytes(),
        &NEW_SW_PARAMETERS,
        SwOverhang::SoftClip,
    )
    .unwrap();
    assert_eq!(a.cigar.len(), b.cigar.len());
    for (pc, npc) in a.cigar.iter().zip(&b.cigar) {
        if pc.0 == rgatk_hc::CigarOp::Match && npc.0 == rgatk_hc::CigarOp::Match {
            continue;
        }
        assert_eq!(pc, npc);
    }
}

#[test]
fn sw_substring_match() {
    for (start, cigar, strategy) in [
        (3, "5M", SwOverhang::SoftClip),
        (0, "3D5M", SwOverhang::Indel),
        (0, "3D5M", SwOverhang::LeadingIndel),
        (3, "5M", SwOverhang::Ignore),
    ] {
        assert_alignment(
            "AAACCCCC",
            "CCCCC",
            start,
            cigar,
            &ORIGINAL_DEFAULT,
            strategy,
        );
    }
}

#[test]
fn sw_substring_match_long() {
    let reference = "ATAGAAAATAGTTTTTGGAAATATGGGTGAAGAGACATCTCCTCTTATGGAAAAAGGGATTCTAGAATTTAACAATAAATATTCCCAACTTTCCCCAAGGCTTTAAAATCTACCTTGAAGGAGCAGCTGATGTATTTCTAGAACAGACTTAGGTGTCTTGGTGTGGCCTGTAAAGAGATACTGTCTTTCTCTTTTGAGTGTAAGAGAGAAAGGACAGTCTACTCAATAAAGAGTGCTGGGAAAACTGAATATCCACACACAGAATAATAAAACTAGATCCTATCTCTCACCATATACAAAGATCAACTCAAAACAAATTAAAGACCTAAATGTAAGACAAGAAATTATAAAACTACTAGAAAAAAACACAAGGGAAATGCTTCAGGACATTGGC";
    for (start, cigar, strategy) in [
        (359, "7M", SwOverhang::SoftClip),
        (0, "1M358D6M29D", SwOverhang::Indel),
        (0, "1M1D6M", SwOverhang::LeadingIndel),
        (359, "7M", SwOverhang::Ignore),
    ] {
        assert_alignment(
            reference,
            "AAAAAAA",
            start,
            cigar,
            &ORIGINAL_DEFAULT,
            strategy,
        );
    }
}

#[test]
fn last_index_of_semantics() {
    use rgatk_hc::sw::last_index_of;
    assert_eq!(last_index_of(b"ACACAC", b"AC"), 4);
    assert_eq!(last_index_of(b"ACACAC", b"GG"), -1);
    assert_eq!(last_index_of(b"AC", b"ACG"), -1);
    assert_eq!(last_index_of(b"AC", b""), 2);
}

// ---------------------------------------------------------------------------------------------
// CigarBuilderUnitTest
// ---------------------------------------------------------------------------------------------

fn build(parts: &[&str], remove_ends: bool) -> (CigarBuilder, Result<Cigar, String>) {
    let mut b = CigarBuilder::new(remove_ends);
    for p in parts {
        let e = cig(p)[0];
        if let Err(e) = b.add(e) {
            return (b, Err(e.to_string()));
        }
    }
    let r = b.make().map_err(|e| e.to_string());
    (b, r)
}

fn built(parts: &[&str]) -> String {
    cigar_string(&build(parts, true).1.unwrap())
}

#[test]
fn builder_simple_concatenation() {
    let leading_all: Vec<&[&str]> = vec![&[], &["10H"], &["10S"], &["10H", "10S"]];
    let middle: [&[&str]; 3] = [&["10M"], &["10M", "10I", "10M"], &["10M", "10D", "10M"]];
    let trailing: [&[&str]; 4] = [&[], &["10H"], &["10S"], &["10S", "10H"]];
    for l in &leading_all {
        for m in &middle {
            for t in &trailing {
                let all: Vec<&str> = l.iter().chain(*m).chain(*t).copied().collect();
                assert_eq!(built(&all), all.concat(), "{all:?}");
            }
        }
    }
}

#[test]
fn builder_initial_and_final_deletions() {
    for (parts, want) in [
        (vec!["10M", "10D"], "10M"),
        (vec!["10D", "10M"], "10M"),
        (vec!["10H", "10D", "10M"], "10H10M"),
        (vec!["10S", "10D", "10M"], "10S10M"),
        (vec!["10S", "10D", "10M", "10S"], "10S10M10S"),
        (vec!["10M", "10D", "10S"], "10M10S"),
        (vec!["10M", "10D", "10H"], "10M10H"),
        (vec!["10S", "10M", "10D", "10H"], "10S10M10H"),
    ] {
        assert_eq!(built(&parts), want, "{parts:?}");
    }
}

#[test]
fn builder_retain_deletions() {
    for (parts, want) in [
        (vec!["10M", "10D"], "10M10D"),
        (vec!["10D", "10M"], "10D10M"),
        (vec!["10H", "10D", "10M"], "10H10D10M"),
        (vec!["10S", "10D", "10M"], "10S10D10M"),
        (vec!["10S", "10D", "10M", "10S"], "10S10D10M10S"),
        (vec!["10M", "10D", "10S"], "10M10D10S"),
        (vec!["10M", "10D", "10H"], "10M10D10H"),
        (vec!["10S", "10M", "10D", "10H"], "10S10M10D10H"),
        (vec!["10M", "10D", "10D"], "10M20D"),
        (vec!["10M", "10M", "10D", "10D"], "20M20D"),
    ] {
        assert_eq!(
            cigar_string(&build(&parts, false).1.unwrap()),
            want,
            "{parts:?}"
        );
    }
}

#[test]
fn builder_merge_consecutive_tricky_and_sandwich() {
    for (parts, want) in [
        (vec!["10H", "10H", "10M"], "20H10M"),
        (vec!["10S", "10M", "10M"], "10S20M"),
        (vec!["10S", "10M", "10S", "10S"], "10S10M20S"),
        (
            vec!["10S", "10M", "10I", "10I", "10I", "10S", "10H"],
            "10S10M30I10S10H",
        ),
        (
            vec!["10S", "10S", "10M", "10M", "10I", "10I", "10S", "10H"],
            "20S20M20I10S10H",
        ),
        (vec!["10H", "10H", "10D", "10D", "10M"], "20H10M"),
        (vec!["10M", "10I", "10D", "10M"], "10M10D10I10M"),
        (vec!["10M", "10D", "10I", "10M"], "10M10D10I10M"),
        (vec!["10M", "10I", "10D", "10I", "10M"], "10M10D20I10M"),
        (
            vec!["10M", "10I", "10D", "10I", "10D", "10I", "10M"],
            "10M20D30I10M",
        ),
        (
            vec!["10M", "10I", "10D", "10I", "10M", "10D", "10I", "10M"],
            "10M10D20I10M10D10I10M",
        ),
        (vec!["10D", "10I", "10M"], "10I10M"),
        (vec!["10M", "10I", "10D"], "10M10I"),
        (vec!["10M", "10D", "10I"], "10M10I"),
        (vec!["10M", "10D", "10I", "10S"], "10M10I10S"),
        (vec!["10S", "10D", "10I", "10M"], "10S10I10M"),
        (vec!["10S", "10I", "10D", "10I", "10M"], "10S20I10M"),
    ] {
        assert_eq!(built(&parts), want, "{parts:?}");
    }
}

#[test]
fn builder_invalid() {
    for parts in [
        vec!["10S"],
        vec!["10S", "10S"],
        vec!["10S", "10D"],
        vec!["10S", "10D", "10S"],
        vec!["10S", "10D", "10D", "10S"],
        vec!["10S", "10H", "10M"],
        vec!["10M", "10H", "10S"],
        vec!["10M", "10H", "10M"],
        vec!["10M", "10S", "10M"],
    ] {
        assert!(build(&parts, true).1.is_err(), "{parts:?}");
    }
}

#[test]
fn builder_removed_deletions() {
    let cases: Vec<(Vec<&str>, i32, i32)> = vec![
        (vec!["10M"], 0, 0),
        (vec!["10S", "10M"], 0, 0),
        (vec!["10M", "10S"], 0, 0),
        (vec!["10M", "10I", "10D", "10M"], 0, 0),
        (vec!["10M", "10D", "10I", "10M"], 0, 0),
        (vec!["10D", "10I", "10M"], 10, 0),
        (vec!["10D", "10D", "10I", "10M"], 20, 0),
        (vec!["10D", "10D", "10I", "10D", "10M"], 30, 0),
        (vec!["10S", "10D", "10D", "10I", "10D", "10M"], 30, 0),
        (vec!["10M", "10I", "10D"], 0, 10),
        (vec!["10M", "10D", "10I"], 0, 10),
        (vec!["10M", "10D", "10I", "10D"], 0, 20),
        (vec!["10M", "10D", "10I", "10D", "10S", "10H"], 0, 20),
        (
            vec![
                "10H", "10S", "10D", "10M", "10D", "10I", "10D", "10S", "10H",
            ],
            10,
            20,
        ),
    ];
    for (parts, lead, trail) in cases {
        let (b, r) = build(&parts, true);
        r.unwrap();
        assert_eq!(b.leading_deletion_bases_removed(), lead, "{parts:?}");
        assert_eq!(b.trailing_deletion_bases_removed(), trail, "{parts:?}");
    }
}

#[test]
fn builder_removed_deletions_two_makes() {
    let cases: Vec<(Vec<&str>, Vec<&str>, i32, i32)> = vec![
        (vec!["10M"], vec!["10M"], 0, 0),
        (vec!["10M", "10I"], vec!["10D", "10M"], 0, 0),
        (vec!["10M", "10D"], vec!["10I", "10M"], 0, 0),
        (vec!["10D", "10I"], vec!["10M"], 10, 0),
        (vec!["10D", "10D", "10I"], vec!["10D", "10M"], 30, 0),
        (
            vec!["10H", "10S", "10D", "10M"],
            vec!["10D", "10I", "10D", "10S", "10H"],
            10,
            20,
        ),
    ];
    for (p1, p2, lead, trail) in cases {
        let mut b = CigarBuilder::default();
        for p in &p1 {
            b.add(cig(p)[0]).unwrap();
        }
        b.make().unwrap();
        for p in &p2 {
            b.add(cig(p)[0]).unwrap();
        }
        b.make().unwrap();
        assert_eq!(b.leading_deletion_bases_removed(), lead, "{p1:?} {p2:?}");
        assert_eq!(b.trailing_deletion_bases_removed(), trail, "{p1:?} {p2:?}");
    }
}

// ---------------------------------------------------------------------------------------------
// CigarUtilsUnitTest.testComputeCigar
// ---------------------------------------------------------------------------------------------

#[test]
fn calculate_cigar_gatk_cases() {
    let cases: &[(&str, &str, &str)] = &[
        ("ATGGAGGGGC", "ATGGTGGGGC", "10M"),
        ("ATGGAGGGGC", "ATGGAAAATGGGGC", "5M4I5M"),
        ("ATGGAGGGGC", "ATGGAAAAAAAAATGGGGC", "5M9I5M"),
        ("ATGGAAAAAGGGGC", "ATGGTGGGGC", "4M4D6M"),
        ("ATGGAAAAAGGGGC", "ATGGAAAATGGGGC", "14M"),
        ("ATGGAAAAAGGGGC", "ATGGAAAAAAAAATGGGGC", "9M5I5M"),
        ("ATGGAAAAAAAAAAGGGGC", "ATGGTGGGGC", "4M9D6M"),
        ("ATGGAAAAAAAAAAGGGGC", "ATGGAAAATGGGGC", "4M5D10M"),
        ("ATGGAAAAAAAAAAGGGGC", "ATGGAAAAAAAAATGGGGC", "19M"),
        (
            "NNNTGTGTGTGTGTGTGACAGAGAGAGAGAGAGAGAGAGAGAGAGAGANNN",
            "NNNTGTGTGTGTGTGTGACAGAGAGAGAGAGAGAGAGAGAGAGAGAGANNN",
            "51M",
        ),
        (
            "NNNTGTGTGTGTGTGTGACAGAGAGAGAGAGAGAGAGAGAGAGAGAGANNN",
            "NNNACAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGAGANNN",
            "3M6I48M",
        ),
        ("TCCCCCGGGT", "TCCCCCGGGT", "10M"),
        ("TCCCCCGGGT", "TAAACCCCCT", "1M3I5M3D1M"),
        ("G", "C", "1M"),
        ("G", "", "1D"),
        ("", "C", "1I"),
        ("AAA", "CGT", "3M"),
        ("TAT", "CAC", "3M"),
        ("GCTG", "GTCG", "4M"),
        ("AAAAA", "", "5D"),
        ("", "AAAAA", "5I"),
        ("AAAAACC", "CCGGGGGG", "5D2M6I"),
        ("GX", "CX", "2M"),
        ("GX", "X", "1D1M"),
        ("X", "CX", "1I1M"),
        ("AAAX", "CGTX", "4M"),
        ("TATX", "CACX", "4M"),
        ("GCTGX", "GTCGX", "5M"),
        ("AAAAAX", "X", "5D1M"),
        ("X", "AAAAAX", "5I1M"),
        ("AAAAACCX", "CCGGGGGGX", "5D2M6I1M"),
        ("GXXXXXXXXXXXXX", "CXXXXXXXXXXXXX", "14M"),
        ("GXXXXXXXXXXXXX", "XXXXXXXXXXXXX", "1D13M"),
        ("XXXXXXXXXXXXX", "CXXXXXXXXXXXXX", "1I13M"),
        ("AAAXXXXXXXXXXXXX", "CGTXXXXXXXXXXXXX", "16M"),
        ("TATXXXXXXXXXXXXX", "CACXXXXXXXXXXXXX", "16M"),
        ("GCTGXXXXXXXXXXXXX", "GTCGXXXXXXXXXXXXX", "17M"),
        ("AAAAAXXXXXXXXXXXXX", "XXXXXXXXXXXXX", "5D13M"),
        ("XXXXXXXXXXXXX", "AAAAAXXXXXXXXXXXXX", "5I13M"),
        ("AAAAACCXXXXXXXXXXXXX", "CCGGGGGGXXXXXXXXXXXXX", "5D2M6I13M"),
        ("XG", "XC", "2M"),
        ("XG", "X", "1M1D"),
        ("X", "XC", "1M1I"),
        ("XAAA", "XCGT", "4M"),
        ("XTAT", "XCAC", "4M"),
        ("XGCTG", "XGTCG", "5M"),
        ("XAAAAA", "X", "1M5D"),
        ("X", "XAAAAA", "1M5I"),
        ("XAAAAACC", "XCCGGGGGG", "1M5D2M6I"),
        ("XGX", "XCX", "3M"),
        ("XGX", "XX", "1M1D1M"),
        ("XX", "XCX", "1M1I1M"),
        ("XAAAX", "XCGTX", "5M"),
        ("XTATX", "XCACX", "5M"),
        ("XGCTGX", "XGTCGX", "6M"),
        ("XAAAAAX", "XX", "1M5D1M"),
        ("XX", "XAAAAAX", "1M5I1M"),
        ("XAAAAACCX", "XCCGGGGGGX", "1M5D2M6I1M"),
        ("XGXXXXXXXXXXXXX", "XCXXXXXXXXXXXXX", "15M"),
        ("XGXXXXXXXXXXXXX", "XXXXXXXXXXXXXX", "1M1D13M"),
        ("XXXXXXXXXXXXXX", "XCXXXXXXXXXXXXX", "1M1I13M"),
        ("XAAAXXXXXXXXXXXXX", "XCGTXXXXXXXXXXXXX", "17M"),
        ("XTATXXXXXXXXXXXXX", "XCACXXXXXXXXXXXXX", "17M"),
        ("XGCTGXXXXXXXXXXXXX", "XGTCGXXXXXXXXXXXXX", "18M"),
        ("XAAAAAXXXXXXXXXXXXX", "XXXXXXXXXXXXXX", "1M5D13M"),
        ("XXXXXXXXXXXXXX", "XAAAAAXXXXXXXXXXXXX", "1M5I13M"),
        (
            "XAAAAACCXXXXXXXXXXXXX",
            "XCCGGGGGGXXXXXXXXXXXXX",
            "1M5D2M6I13M",
        ),
        ("XXXXXXXXXXXXXG", "XXXXXXXXXXXXXC", "14M"),
        ("XXXXXXXXXXXXXG", "XXXXXXXXXXXXX", "13M1D"),
        ("XXXXXXXXXXXXX", "XXXXXXXXXXXXXC", "13M1I"),
        ("XXXXXXXXXXXXXAAA", "XXXXXXXXXXXXXCGT", "16M"),
        ("XXXXXXXXXXXXXTAT", "XXXXXXXXXXXXXCAC", "16M"),
        ("XXXXXXXXXXXXXGCTG", "XXXXXXXXXXXXXGTCG", "17M"),
        ("XXXXXXXXXXXXXAAAAA", "XXXXXXXXXXXXX", "13M5D"),
        ("XXXXXXXXXXXXX", "XXXXXXXXXXXXXAAAAA", "13M5I"),
        ("XXXXXXXXXXXXXAAAAACC", "XXXXXXXXXXXXXCCGGGGGG", "13M5D2M6I"),
        ("XXXXXXXXXXXXXGX", "XXXXXXXXXXXXXCX", "15M"),
        ("XXXXXXXXXXXXXGX", "XXXXXXXXXXXXXX", "13M1D1M"),
        ("XXXXXXXXXXXXXX", "XXXXXXXXXXXXXCX", "13M1I1M"),
        ("XXXXXXXXXXXXXAAAX", "XXXXXXXXXXXXXCGTX", "17M"),
        ("XXXXXXXXXXXXXTATX", "XXXXXXXXXXXXXCACX", "17M"),
        ("XXXXXXXXXXXXXGCTGX", "XXXXXXXXXXXXXGTCGX", "18M"),
        ("XXXXXXXXXXXXXAAAAAX", "XXXXXXXXXXXXXX", "13M5D1M"),
        ("XXXXXXXXXXXXXX", "XXXXXXXXXXXXXAAAAAX", "13M5I1M"),
        (
            "XXXXXXXXXXXXXAAAAACCX",
            "XXXXXXXXXXXXXCCGGGGGGX",
            "13M5D2M6I1M",
        ),
        (
            "XXXXXXXXXXXXXGXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXCXXXXXXXXXXXXX",
            "27M",
        ),
        (
            "XXXXXXXXXXXXXGXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXXXXXXXXXXXXXX",
            "13M1D13M",
        ),
        (
            "XXXXXXXXXXXXXXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXCXXXXXXXXXXXXX",
            "13M1I13M",
        ),
        (
            "XXXXXXXXXXXXXAAAXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXCGTXXXXXXXXXXXXX",
            "29M",
        ),
        (
            "XXXXXXXXXXXXXTATXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXCACXXXXXXXXXXXXX",
            "29M",
        ),
        (
            "XXXXXXXXXXXXXGCTGXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXGTCGXXXXXXXXXXXXX",
            "30M",
        ),
        (
            "XXXXXXXXXXXXXAAAAAXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXXXXXXXXXXXXXX",
            "13M5D13M",
        ),
        (
            "XXXXXXXXXXXXXXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXAAAAAXXXXXXXXXXXXX",
            "13M5I13M",
        ),
        (
            "XXXXXXXXXXXXXAAAAACCXXXXXXXXXXXXX",
            "XXXXXXXXXXXXXCCGGGGGGXXXXXXXXXXXXX",
            "13M5D2M6I13M",
        ),
        (
            "ATGGATTCCTCCCCAAAAAAAAAAAAGGGCCG",
            "ATGGTTTCCTCCCCAAAAAAAAAAAATGGCCGCCCC",
            "32M4I",
        ),
        (
            "ATGGATTCCTCCCCAAAAAAAAAAAAGGGCCG",
            "ATGGTTTCCTCCCCAAAAAAAAAAAATGGCCG",
            "32M",
        ),
        (
            "ATGGATTCCTCCCCAAAAAAAAAAAAGGGCCG",
            "ATGGAAAATTTCCTCCCCAAAAAAAAAAAAGGGGTGGCCGCCCC",
            "5M4I22M4I5M4I",
        ),
        (
            "ATGGATTCCTCCCCAAAAAAAAAAAAGGGCCG",
            "ATGGAAAATTTCCTCCCCAAAAAAAAAAAAGGGGTGGCCG",
            "5M4I22M4I5M",
        ),
        (
            "ATGGATTCCTCCCCAAAAAAAAAAAAGGGCCG",
            "ATGGAAAAAAAAATTTCCTCCCCAAAAAAAAAAAAGGGGGGGGGTGGCCGCCCC",
            "5M9I22M9I5M4I",
        ),
        (
            "ATGGATTCCTCCCCAAAAAAAAAAAAGGGCCG",
            "ATGGAAAAAAAAATTTCCTCCCCAAAAAAAAAAAAGGGGGGGGGTGGCCG",
            "5M9I22M9I5M",
        ),
        (
            "ATGGAAAAATTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGCCG",
            "ATGGTTTCCTCCCCCCCCAAAAAAAAAAAATGGCCGCCCC",
            "4M4D26M4D6M4I",
        ),
        (
            "ATGGAAAAATTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGCCG",
            "ATGGTTTCCTCCCCCCCCAAAAAAAAAAAATGGCCG",
            "4M4D26M4D6M",
        ),
        (
            "ATGGAAAAATTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGCCG",
            "ATGGAAAATTTCCTCCCCCCCCAAAAAAAAAAAAGGGGTGGCCGCCCC",
            "44M4I",
        ),
        (
            "ATGGAAAAATTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGCCG",
            "ATGGAAAATTTCCTCCCCCCCCAAAAAAAAAAAAGGGGTGGCCG",
            "44M",
        ),
        (
            "ATGGAAAAATTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGCCG",
            "ATGGAAAAAAAAATTTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGGGTGGCCGCCCC",
            "9M5I30M5I5M4I",
        ),
        (
            "ATGGAAAAATTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGCCG",
            "ATGGAAAAAAAAATTTCCTCCCCCCCCAAAAAAAAAAAAGGGGGGGGGTGGCCG",
            "9M5I30M5I5M",
        ),
        (
            "ATGGAAAAAAAAAATTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGGGGCCG",
            "ATGGTTTCCTCCCCCCCCCCCCCAAAAAAAAAAAATGGCCGCCCC",
            "4M9D31M9D6M4I",
        ),
        (
            "ATGGAAAAAAAAAATTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGGGGCCG",
            "ATGGTTTCCTCCCCCCCCCCCCCAAAAAAAAAAAATGGCCG",
            "4M9D31M9D6M",
        ),
        (
            "ATGGAAAAAAAAAATTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGGGGCCG",
            "ATGGAAAATTTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGTGGCCGCCCC",
            "4M5D35M5D10M4I",
        ),
        (
            "ATGGAAAAAAAAAATTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGGGGCCG",
            "ATGGAAAATTTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGTGGCCG",
            "4M5D35M5D10M",
        ),
        (
            "ATGGAAAAAAAAAATTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGGGGCCG",
            "ATGGAAAAAAAAATTTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGTGGCCGCCCC",
            "59M4I",
        ),
        (
            "ATGGAAAAAAAAAATTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGGGGCCG",
            "ATGGAAAAAAAAATTTCCTCCCCCCCCCCCCCAAAAAAAAAAAAGGGGGGGGGTGGCCG",
            "59M",
        ),
    ];
    for (s1, s2, want) in cases {
        let got = calculate_cigar(
            s1.as_bytes(),
            s2.as_bytes(),
            &NEW_SW_PARAMETERS,
            SwOverhang::Indel,
        )
        .unwrap();
        assert_eq!(
            got.as_ref().map(|c| cigar_string(c)).as_deref(),
            Some(*want),
            "{s1} {s2}"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// AlignmentUtilsUnitTest
// ---------------------------------------------------------------------------------------------

/// A fixed pseudo-random base fill in place of GATK's `BaseUtils.fillWithRandomBases`.
fn fill(g: &mut XorShift64, n: usize) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rnd(g, 4) as usize]).collect()
}

#[test]
fn left_align_indel_cases() {
    let cases: &[(&str, &str, &str, &str)] = &[
        ("ACGT", "ACGT", "4M", "4M"),
        ("ACCT", "ACGT", "4M", "4M"),
        ("ACGT", "ACAT", "2M1X1M", "2M1X1M"),
        ("AAATTT", "AAACCCTTT", "3M3I3M", "3M3I3M"),
        ("CCCTTT", "AAACCCTTT", "3I6M", "3I6M"),
        ("AAACCC", "AAACCCTTT", "6M3I", "6M3I"),
        ("AAACCC", "AAACCGTTT", "6M3I", "6M3I"),
        ("AAACCCTTT", "AAATTT", "3M3D3M", "3M3D3M"),
        ("AAACCCTTT", "AAACCCCCCTTT", "5M3I4M", "3M3I6M"),
        ("AAACCCTTT", "AAACCCCCCTTT", "6M3I3M", "3M3I6M"),
        ("AAACCCTTT", "AAGCCCCCCTGT", "6M3I3M", "3M3I6M"),
        ("AAACGCGCGCGTTT", "AAACGCGCGCGCGCGTTT", "7M4I7M", "3M4I11M"),
        ("CCGCCG", "CCGCCGCCG", "6M3I", "3I6M"),
        ("ACCGCCG", "TCCGCCGCCG", "7M3I", "1M3I6M"),
        ("AAACCCCCCTTT", "AAACCCTTT", "5M3D4M", "3M3D6M"),
        ("AAACCCCCCTTT", "AAACCCTTT", "6M3D3M", "3M3D6M"),
        ("AAACGCGCGCGCGCGTTT", "AAACGCGCGCGTTT", "7M4D7M", "3M4D11M"),
        (
            "AAACCCTTTGGGAAA",
            "AAACCCCCCTTTGGGGGGAAA",
            "6M3I6M3I3M",
            "3M3I6M3I6M",
        ),
        (
            "AAACCCTTTGGGGGGAAA",
            "AAACCCCCCTTTGGGAAA",
            "6M3I6M3D3M",
            "3M3I6M3D6M",
        ),
        ("AAACCCCCTTT", "AAACCCCCTTT", "4M3I3D4M", "11M"),
        ("AAACCCCCTTT", "AAACCCCCTTT", "4M3D3I4M", "11M"),
        ("AAACCCCCTTT", "AAACCCCCTTT", "3M3I2M3D3M", "11M"),
        ("AACGCGCGCGTT", "AACGCGCGCGCGCGTT", "2M2I8M2I2M", "2M4I10M"),
        ("AACGCGCGCGCGCGTT", "AACGCGCGCGTT", "2M2D8M2D2M", "2M4D10M"),
    ];
    let mut g = XorShift64::new(SEED ^ 0xABCD);
    for &(ref_s, read_s, orig, expected) in cases {
        for lead_h in [0usize, 5] {
            for trail_h in [0usize, 5] {
                for lead_s in [0usize, 5] {
                    for trail_s in [0usize, 5] {
                        for front in [0usize, 10] {
                            for back in [0usize, 10] {
                                let mut read = fill(&mut g, lead_s);
                                read.extend_from_slice(read_s.as_bytes());
                                read.extend(fill(&mut g, trail_s));
                                let mut refb = fill(&mut g, front);
                                refb.extend_from_slice(ref_s.as_bytes());
                                refb.extend(fill(&mut g, back));
                                let with_clips = |mid: &str| {
                                    let mut s = String::new();
                                    if lead_h > 0 {
                                        s += &format!("{lead_h}H");
                                    }
                                    if lead_s > 0 {
                                        s += &format!("{lead_s}S");
                                    }
                                    s += mid;
                                    if trail_s > 0 {
                                        s += &format!("{trail_s}S");
                                    }
                                    if trail_h > 0 {
                                        s += &format!("{trail_h}H");
                                    }
                                    s
                                };
                                let r = left_align_indels(
                                    &cig(&with_clips(orig)),
                                    &refb,
                                    &read,
                                    front as i32,
                                )
                                .unwrap();
                                assert_eq!(
                                    cigar_string(&r.cigar),
                                    with_clips(expected),
                                    "{ref_s} {read_s} {orig}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn trim_cigar_by_reference_cases() {
    let mut cases: Vec<(String, i32, i32, String)> = Vec::new();
    for op in ['D', '=', 'X', 'M'] {
        for my_length in 1..6i32 {
            for start in 0..(my_length - 1) {
                for end in start..my_length {
                    let length = end - start + 1;
                    for pad_op in ['D', 'M'] {
                        for left_pad in 0..2i32 {
                            for right_pad in 0..2i32 {
                                let lp = if left_pad > 0 {
                                    format!("{left_pad}{pad_op}")
                                } else {
                                    String::new()
                                };
                                let rp = if right_pad > 0 {
                                    format!("{right_pad}{pad_op}")
                                } else {
                                    String::new()
                                };
                                cases.push((
                                    format!("{lp}{my_length}{op}{rp}"),
                                    start + left_pad,
                                    end + left_pad,
                                    format!("{length}{op}"),
                                ));
                            }
                        }
                    }
                }
            }
        }
    }
    for left_pad in [0, 1, 2, 5] {
        for right_pad in [0, 1, 2, 5] {
            let length = left_pad + right_pad;
            if length > 0 {
                for ins in [1, 10] {
                    for start in 0..=left_pad {
                        for stop in left_pad..length {
                            let lr = left_pad - start;
                            let rr = stop - left_pad + 1;
                            let ins_c = format!("{ins}I");
                            cases.push((
                                format!("{left_pad}M{ins_c}{right_pad}M"),
                                start,
                                stop,
                                format!(
                                    "{}{ins_c}{}",
                                    if lr > 0 {
                                        format!("{lr}M")
                                    } else {
                                        String::new()
                                    },
                                    if rr > 0 {
                                        format!("{rr}M")
                                    } else {
                                        String::new()
                                    }
                                ),
                            ));
                        }
                    }
                }
            }
        }
    }
    for (c, s, e, w) in [
        ("3M2D4M", 0, 8, "3M2D4M"),
        ("3M2D4M", 2, 8, "1M2D4M"),
        ("3M2D4M", 2, 6, "1M2D2M"),
        ("3M2D4M", 3, 6, "2D2M"),
        ("3M2D4M", 4, 6, "1D2M"),
        ("3M2D4M", 5, 6, "2M"),
        ("3M2D4M", 6, 6, "1M"),
        ("2M3I4M", 0, 5, "2M3I4M"),
        ("2M3I4M", 1, 5, "1M3I4M"),
        ("2M3I4M", 1, 4, "1M3I3M"),
        ("2M3I4M", 2, 4, "3I3M"),
        ("2M3I4M", 2, 3, "3I2M"),
        ("2M3I4M", 2, 2, "3I1M"),
        ("2M3I4M", 3, 4, "2M"),
        ("2M3I4M", 3, 3, "1M"),
        ("2M3I4M", 4, 4, "1M"),
    ] {
        cases.push((c.into(), s, e, w.into()));
    }
    for (cigar, start, end, expected) in cases {
        let exp_raw = cig(&expected);
        // trimming throws error if all but deletion elements are trimmed
        if exp_raw.len() == 1 && exp_raw[0].0 == rgatk_hc::CigarOp::Deletion {
            continue;
        }
        let mut b = CigarBuilder::default();
        b.add_all(exp_raw).unwrap();
        let want = b.make().unwrap();
        let got = trim_cigar_by_reference(&cig(&cigar), start, end)
            .unwrap()
            .cigar;
        assert_eq!(got, want, "{cigar} {start} {end}");
    }
}

#[test]
fn trim_cigar_by_bases_cases() {
    for (c, s, e, w) in [
        ("2M3I4M", 0, 8, "2M3I4M"),
        ("2M3I4M", 1, 8, "1M3I4M"),
        ("2M3I4M", 2, 8, "3I4M"),
        ("2M3I4M", 3, 8, "2I4M"),
        ("2M3I4M", 4, 8, "1I4M"),
        ("2M3I4M", 4, 7, "1I3M"),
        ("2M3I4M", 4, 6, "1I2M"),
        ("2M3I4M", 4, 5, "1I1M"),
        ("2M3I4M", 4, 4, "1I"),
        ("2M3I4M", 5, 5, "1M"),
        ("2M2D2I", 0, 3, "2M2I"),
        ("2M2D2I", 1, 3, "1M2I"),
        ("2M2D2I", 2, 3, "2I"),
        ("2M2D2I", 3, 3, "1I"),
        ("2M2D2I", 2, 2, "1I"),
        ("2M2D2I", 1, 2, "1M1I"),
        ("2M2D2I", 0, 1, "2M"),
        ("2M2D2I", 1, 1, "1M"),
    ] {
        let got = trim_cigar_by_bases(&cig(c), s, e).unwrap().cigar;
        assert_eq!(cigar_string(&got), w, "{c} {s} {e}");
    }
}

#[test]
fn get_bases_covering_ref_interval_cases() {
    let cases: &[(&str, i32, i32, &str, Option<&str>)] = &[
        ("ACGT", 0, 3, "4M", Some("ACGT")),
        ("ACGT", 1, 3, "4M", Some("CGT")),
        ("ACGT", 1, 2, "4M", Some("CG")),
        ("ACGT", 1, 1, "4M", Some("C")),
        ("ACGT", 0, 5, "2M2D2M", Some("ACGT")),
        ("ACGT", 1, 5, "2M2D2M", Some("CGT")),
        ("ACGT", 2, 5, "2M2D2M", None),
        ("ACGT", 3, 5, "2M2D2M", None),
        ("ACGT", 4, 5, "2M2D2M", Some("GT")),
        ("ACGT", 5, 5, "2M2D2M", Some("T")),
        ("ACGT", 0, 4, "2M2D2M", Some("ACG")),
        ("ACGT", 0, 3, "2M2D2M", None),
        ("ACGT", 0, 2, "2M2D2M", None),
        ("ACGT", 0, 1, "2M2D2M", Some("AC")),
        ("ACGT", 0, 0, "2M2D2M", Some("A")),
        ("ACTTGT", 0, 3, "2M2I2M", Some("ACTTGT")),
        ("ACTTGT", 1, 3, "2M2I2M", Some("CTTGT")),
        ("ACTTGT", 2, 3, "2M2I2M", Some("GT")),
        ("ACTTGT", 3, 3, "2M2I2M", Some("T")),
        ("ACTTGT", 0, 2, "2M2I2M", Some("ACTTG")),
        ("ACTTGT", 0, 1, "2M2I2M", Some("AC")),
        ("ACTTGT", 1, 2, "2M2I2M", Some("CTTG")),
        ("ACTTGT", 2, 2, "2M2I2M", Some("G")),
        ("ACTTGT", 1, 1, "2M2I2M", Some("C")),
        ("ACTTGT", 0, 3, "2I4M", Some("TTGT")),
        ("ACTTGT", 0, 3, "4M2I", Some("ACTT")),
        ("ACGT", 0, 1, "2M2I", Some("AC")),
        ("ACGT", 1, 1, "2M2I", Some("C")),
        ("ACGT", 0, 0, "2M2I", Some("A")),
    ];
    for &(bases, s, e, c, want) in cases {
        let got = get_bases_covering_ref_interval(s, e, bases.as_bytes(), 0, &cig(c)).unwrap();
        assert_eq!(
            got.map(|v| String::from_utf8(v).unwrap()).as_deref(),
            want,
            "{bases} {s} {e} {c}"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// Generators: twins of the jsh generators, same draw order.
// ---------------------------------------------------------------------------------------------

fn rnd(g: &mut XorShift64, n: i32) -> i32 {
    ((g.next_u64() >> 1) % n as u64) as i32
}

fn rand_bases(g: &mut XorShift64, n: i32) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rnd(g, 4) as usize]).collect()
}

fn indel_edit(g: &mut XorShift64, a: &[u8], repeat_aware: bool) -> Vec<u8> {
    let pos = rnd(g, a.len() as i32 + 1);
    let ty = rnd(g, 2);
    let size = 1 + rnd(g, 10);
    let (head, tail) = a.split_at(pos as usize);
    if ty == 0 {
        let ins = if repeat_aware {
            let unit = 1 + rnd(g, 6);
            let copies = 1 + rnd(g, 3);
            let mut ins = vec![0u8; (unit * copies) as usize];
            for i in 0..ins.len() as i32 {
                let src = pos - unit + (i % unit);
                ins[i as usize] = if src >= 0 && (src as usize) < a.len() {
                    a[src as usize]
                } else {
                    b"ACGT"[rnd(g, 4) as usize]
                };
            }
            ins
        } else {
            rand_bases(g, size)
        };
        [head, &ins, tail].concat()
    } else {
        let del = size.min(a.len() as i32 - pos) as usize;
        [head, &tail[del..]].concat()
    }
}

/// `(ref, alt)`.
fn gen_pair(g: &mut XorShift64, max_len: i32) -> (Vec<u8>, Vec<u8>) {
    let u = rnd(g, max_len + 1);
    let rl = rnd(g, u + 1);
    let mut reference = rand_bases(g, rl);
    if rl >= 8 && rnd(g, 2) == 0 {
        let unit_len = 1 + rnd(g, 6);
        let copies = 2 + rnd(g, 8);
        let pos = rnd(g, rl + 1) as usize;
        let unit = rand_bases(g, unit_len);
        let rep: Vec<u8> = (0..(unit_len * copies) as usize)
            .map(|i| unit[i % unit_len as usize])
            .collect();
        reference = [&reference[..pos], &rep, &reference[pos..]].concat();
    }
    let kind = rnd(g, 8);
    let alt = match kind {
        0 => reference.clone(),
        1 => {
            let mut alt = reference.clone();
            for b in alt.iter_mut() {
                if rnd(g, 32) == 0 {
                    *b = b"ACGT"[rnd(g, 4) as usize];
                }
            }
            alt
        }
        2 | 3 => {
            let mut alt = reference.clone();
            let k = 1 + rnd(g, 4);
            for _ in 0..k {
                alt = indel_edit(g, &alt, false);
            }
            alt
        }
        4 => {
            let mut alt = reference.clone();
            let k = 1 + rnd(g, 3);
            for _ in 0..k {
                alt = indel_edit(g, &alt, true);
            }
            alt
        }
        5 => {
            let n = rnd(g, u + 1);
            rand_bases(g, n)
        }
        6 => {
            let s = rnd(g, reference.len() as i32 + 1);
            let e = s + rnd(g, reference.len() as i32 - s + 1);
            reference[s as usize..e as usize].to_vec()
        }
        _ => {
            let s = rnd(g, reference.len() as i32 + 1);
            let e = s + rnd(g, reference.len() as i32 - s + 1);
            let pre_n = rnd(g, 20);
            let pre = rand_bases(g, pre_n);
            let suf_n = rnd(g, 20);
            let suf = rand_bases(g, suf_n);
            [&pre[..], &reference[s as usize..e as usize], &suf].concat()
        }
    };
    (reference, alt)
}

/// The calculateCigar overhang mix: 4/8 INDEL, 2/8 LEADING_INDEL, 1/8 SOFTCLIP, 1/8 IGNORE
/// (index into [`OVERHANGS`]).
fn calc_overhang(g: &mut XorShift64) -> usize {
    match rnd(g, 8) {
        0..=3 => 1,
        4 | 5 => 2,
        6 => 0,
        _ => 3,
    }
}

fn fold_cigar(d: &mut Fnv64, c: &Cigar) {
    d.i64(c.len() as i64);
    for &(op, n) in c {
        d.i64(rgatk_hc::cigar::op_char(op) as i64);
        d.i64(n as i64);
    }
}

const EXC_BITS: i64 = 0x4558_4300_0000_0000;

/// `{ref, alt, cigar, readStart}` of a left-align input, `None` for an empty sequence.
fn left_align_input(g: &mut XorShift64, max_len: i32) -> Option<(Vec<u8>, Vec<u8>, Cigar, i32)> {
    let (r, a) = gen_pair(g, max_len);
    let oh = rnd(g, 3) as usize; // SOFTCLIP, INDEL, LEADING_INDEL
    let al = align(&r, &a, &NEW_SW_PARAMETERS, OVERHANGS[oh]).ok()?;
    Some((r, a, al.cigar, al.offset))
}

fn left_line(r: &[u8], a: &[u8], c: &Cigar, read_start: i32) -> String {
    match left_align_indels(c, r, a, read_start) {
        Ok(x) => format!(
            "{}\t{}\t{}",
            cigar_string(&x.cigar),
            x.leading_deletion_bases_removed,
            x.trailing_deletion_bases_removed
        ),
        Err(_) => "EXC".to_string(),
    }
}

// ---------------------------------------------------------------------------------------------
// Fixture tests
// ---------------------------------------------------------------------------------------------

#[test]
fn explicit_values_match_gatk() {
    let text = fixture("sw_values.tsv");
    let mut bad = Vec::new();
    let mut seen = std::collections::BTreeMap::<String, usize>::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        *seen.entry(f[0].to_string()).or_default() += 1;
        let (want, got) = match f[0] {
            "sw" => {
                let ps: usize = f[1].parse().unwrap();
                let oh: usize = f[2].parse().unwrap();
                let (r, a) = (f[3].as_bytes(), f[4].as_bytes());
                let want = f[5..].join("\t");
                // every matrix kernel this CPU has; the first that differs is reported
                let mut got = String::new();
                for &level in available_levels() {
                    got = match align_at(level, r, a, &PARAMS[ps], OVERHANGS[oh]) {
                        Ok(x) => format!("{}\t{}", x.offset, cigar_string(&x.cigar)),
                        Err(_) => "EXC".to_string(),
                    };
                    if got != want {
                        got = format!("{level:?}: {got}");
                        break;
                    }
                }
                (want, got)
            }
            // `calculate_cigar` (cigar_utils.rs) aligns through `align`, so only at the default
            // level; its alignments are covered at every level by the `sw` rows above, the
            // digests and tests/sw_lanes.rs
            "calcCigar" => {
                let oh: usize = f[1].parse().unwrap();
                let got = match calculate_cigar(
                    f[2].as_bytes(),
                    f[3].as_bytes(),
                    &NEW_SW_PARAMETERS,
                    OVERHANGS[oh],
                ) {
                    Ok(Some(c)) => cigar_string(&c),
                    Ok(None) => "NULL".to_string(),
                    Err(_) => "EXC".to_string(),
                };
                (f[4].to_string(), got)
            }
            "leftAlign" => {
                let c = cig(f[3]);
                let start: i32 = f[4].parse().unwrap();
                (
                    f[5..].join("\t"),
                    left_line(f[1].as_bytes(), f[2].as_bytes(), &c, start),
                )
            }
            other => panic!("unknown section {other}"),
        };
        if want != got {
            bad.push(format!("{line}\n  got {got}"));
        }
    }
    for sct in ["sw", "calcCigar", "leftAlign"] {
        assert!(seen.get(sct).copied().unwrap_or(0) >= 500, "{seen:?}");
    }
    assert!(
        bad.is_empty(),
        "{} mismatches:\n{}",
        bad.len(),
        bad[..bad.len().min(10)].join("\n")
    );
}

fn digests() -> std::collections::BTreeMap<String, (usize, String)> {
    fixture("sw_digests.tsv")
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), (f[1].parse().unwrap(), f[2].to_string()))
        })
        .collect()
}

#[test]
fn sw_digest_matches_gatk() {
    let (n, want) = digests()["sw"].clone();
    let mut g = XorShift64::new(SEED);
    let mut d = Fnv64::new();
    for _ in 0..n {
        let (r, a) = gen_pair(&mut g, 400);
        let ps = rnd(&mut g, 3) as usize;
        let oh = rnd(&mut g, 4) as usize;
        match align(&r, &a, &PARAMS[ps], OVERHANGS[oh]) {
            Ok(x) => {
                d.i64(x.offset as i64);
                fold_cigar(&mut d, &x.cigar);
            }
            Err(_) => d.i64(EXC_BITS),
        }
    }
    assert_eq!(format!("{:016x}", d.finish()), want);
}

/// The `sw` digest through every matrix kernel this CPU has (`align` uses the best one). The
/// `calculate_cigar` digest below goes through `align`, so only the default level.
#[test]
fn sw_digest_at_every_level() {
    let (n, want) = digests()["sw"].clone();
    for &level in available_levels() {
        let mut g = XorShift64::new(SEED);
        let mut d = Fnv64::new();
        for _ in 0..n {
            let (r, a) = gen_pair(&mut g, 400);
            let ps = rnd(&mut g, 3) as usize;
            let oh = rnd(&mut g, 4) as usize;
            match align_at(level, &r, &a, &PARAMS[ps], OVERHANGS[oh]) {
                Ok(x) => {
                    d.i64(x.offset as i64);
                    fold_cigar(&mut d, &x.cigar);
                }
                Err(_) => d.i64(EXC_BITS),
            }
        }
        assert_eq!(format!("{:016x}", d.finish()), want, "{level:?}");
    }
    common::report_levels("Smith-Waterman GATK digest");
}

#[test]
fn calculate_cigar_digest_matches_gatk() {
    let (n, want) = digests()["calcCigar"].clone();
    let mut g = XorShift64::new(SEED ^ 0xCA1C);
    let mut d = Fnv64::new();
    for _ in 0..n {
        let (r, a) = gen_pair(&mut g, 300);
        let oh = calc_overhang(&mut g);
        match calculate_cigar(&r, &a, &NEW_SW_PARAMETERS, OVERHANGS[oh]) {
            Ok(Some(c)) => fold_cigar(&mut d, &c),
            Ok(None) => d.i64(-1),
            Err(_) => d.i64(EXC_BITS),
        }
    }
    assert_eq!(format!("{:016x}", d.finish()), want);
}

#[test]
fn left_align_digest_matches_gatk() {
    let (n, want) = digests()["leftAlign"].clone();
    let mut g = XorShift64::new(SEED ^ 0x1EF7);
    let mut d = Fnv64::new();
    let mut made = 0;
    while made < n {
        let Some((r, a, c, start)) = left_align_input(&mut g, 300) else {
            continue;
        };
        made += 1;
        match left_align_indels(&c, &r, &a, start) {
            Ok(x) => {
                fold_cigar(&mut d, &x.cigar);
                d.i64(x.leading_deletion_bases_removed as i64);
                d.i64(x.trailing_deletion_bases_removed as i64);
            }
            Err(_) => d.i64(EXC_BITS),
        }
    }
    assert_eq!(format!("{:016x}", d.finish()), want);
}
