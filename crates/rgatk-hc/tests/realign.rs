// Ported from GATK 4.6.2.0 AlignmentUtilsUnitTest.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Read realignment against GATK 4.6.2.0 (`scripts/oracle/hc-realign-fixtures.jsh`):
//!
//! - the 3,000 generated regions of `tests/common/asmgen.rs` (with the read changes of
//!   `hc-likelihood-fixtures.jsh`) through [`assemble_region`], [`compute_read_likelihoods`] and
//!   [`realign_reads_to_best_haplotype`]: every kept read's best haplotype (with
//!   `HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY`), start, CIGAR, flags, MAPQ and `HC` tag, compared
//!   with GATK's real `realignReadsToTheirBestHaplotype` (`realign_regions.tsv` explicit for 200
//!   cases, `realign_digests.tsv` for all);
//! - hand-built likelihoods (`realign_hand.tsv`, inputs and GATK's outputs): ties between the
//!   reference and alternates, a haplotype with a leading insertion, soft and hard clips, a junk
//!   tail, left-alignment in a homopolymer;
//! - 20,000 generated haplotype/read pairs through [`create_read_aligned_to_ref`]
//!   (`realign_fuzz.tsv`);
//! - the `AlignmentUtilsUnitTest` cases for `createReadAlignedToRef`, `applyCigarToCigar`,
//!   `appendClippedElementsFromCigarToCigar` and `readStartOnReferenceHaplotype`.

mod common;

use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, rnd, write_fasta, ACGT, N_CASES};
use common::{f64_hex_list, fixture, Fnv64, XorShift64};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::{cigar_string, parse_cigar};
use rgatk_hc::clipping::{set_deletion_base_qualities, set_insertion_base_qualities};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_likelihood_engine::compute_read_likelihoods;
use rgatk_hc::realign::{
    append_clipped_elements_from_cigar_to_cigar, apply_cigar_to_cigar, create_read_aligned_to_ref,
    haplotype_alignment_tiebreaking_priority, read_start_on_reference_haplotype,
    realign_reads_to_best_haplotype, HAPLOTYPE_TAG,
};
use rgatk_hc::region_assembly::assemble_region;
use rgatk_hc::sw::ALIGNMENT_TO_BEST_HAPLOTYPE;
use rgatk_hc::{AssemblyRegion, CigarOp, HcRead};

const N_EXPLICIT: usize = 200;
const N_FUZZ: usize = 20000;

fn fnv_hex(s: &str) -> String {
    let mut f = Fnv64::new();
    f.bytes(s.as_bytes());
    format!("{:016x}", f.finish())
}

fn hc_tag(read: &HcRead) -> String {
    match read.data.get(&Tag::new(HAPLOTYPE_TAG[0], HAPLOTYPE_TAG[1])) {
        None => "-".into(),
        Some(Value::Int32(v)) => v.to_string(),
        Some(v) => panic!("HC tag {v:?} is not an Int32"),
    }
}

/// The jsh's realigned read text, `sep`-separated.
fn read_text(r: &HcRead, best: usize, sep: &str) -> String {
    [
        r.name_str(),
        best.to_string(),
        r.start.to_string(),
        cigar_string(&r.cigar),
        r.flags.to_string(),
        r.mapq.to_string(),
        hc_tag(r),
    ]
    .join(sep)
}

/// The best haplotype per read and the realigned reads, both in evidence order.
fn realign(
    lk: &AlleleLikelihoods<usize>,
    haplotypes: &[Haplotype],
    ref_index: usize,
    padded: (i32, i32),
) -> Result<Vec<(usize, Arc<HcRead>)>, rgatk_hc::HcError> {
    let best: Vec<usize> = lk
        .best_alleles_breaking_ties(|_, &h| {
            haplotype_alignment_tiebreaking_priority(&haplotypes[h])
        })
        .iter()
        .map(|b| lk.alleles[b.allele.unwrap()])
        .collect();
    let realigned =
        realign_reads_to_best_haplotype(lk, haplotypes, &haplotypes[ref_index], padded)?;
    assert_eq!(realigned.len(), lk.evidence.len());
    Ok(best.into_iter().zip(realigned).collect())
}

// ---- the generated regions against GATK ----------------------------------------------------

fn case_text(region: &AssemblyRegion) -> String {
    let header = header();
    let ra = match assemble_region(region, &header) {
        Err(_) => return "EXC".into(),
        Ok(None) => return "NOREADS".into(),
        Ok(Some(ra)) => ra,
    };
    let Some(t) = ra.trimmed.as_ref() else {
        return "NOVAR".into();
    };
    if !t.reaches_genotyping {
        return "NOGT".into();
    }
    let lk = match compute_read_likelihoods(&t.haplotypes, &t.reads) {
        Ok(lk) => lk,
        Err(_) => return "EXC".into(),
    };
    let out = match realign(&lk, &t.haplotypes, t.ref_index, ra.padded_reference_loc()) {
        Ok(out) => out,
        Err(_) => return "REXC".into(),
    };
    let mut text = format!("R {}", out.len());
    for (best, r) in &out {
        text.push(' ');
        text.push_str(&read_text(r, *best, " "));
    }
    text
}

/// Every case's region with the read changes of `hc-likelihood-fixtures.jsh`.
fn regions() -> Vec<AssemblyRegion> {
    let cases = gen_cases();
    let (_dir, reference) = write_fasta(&cases);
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
            if i % 5 == 4 && j % 6 == 0 {
                r.mapq = 30;
            }
            if i % 3 == 0 && j % 4 == 1 {
                let n = r.bases.len();
                let bi: Vec<u8> = (0..n).map(|k| ((7 * k + 3 * j + i) % 94) as u8).collect();
                let bd: Vec<u8> = (0..n).map(|k| ((13 * k + j + 5 * i) % 94) as u8).collect();
                set_insertion_base_qualities(&mut r, &bi).unwrap();
                set_deletion_base_qualities(&mut r, &bd).unwrap();
            }
            region.reads.push(Arc::new(r));
        }
        out.push(region);
    }
    out
}

#[test]
fn region_realignments_match_gatk() {
    let texts: Vec<String> = regions().iter().map(case_text).collect();

    let mut explicit = 0;
    for line in fixture("realign_regions.tsv").lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        let (want, got) = (f[2], texts[i].as_str());
        if want != got {
            let w: Vec<&str> = want.split(' ').collect();
            let g: Vec<&str> = got.split(' ').collect();
            let at = w.iter().zip(&g).position(|(a, b)| a != b);
            panic!(
                "case {i}: first difference at token {at:?}: want {:?} got {:?}\nwant {want}\ngot  {got}",
                at.map(|p| w[p]),
                at.and_then(|p| g.get(p))
            );
        }
        explicit += 1;
    }
    assert_eq!(explicit, N_EXPLICIT);

    let mut mismatches = Vec::new();
    let mut checked = 0;
    for line in fixture("realign_digests.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_CASES);
            let mut total = Fnv64::new();
            for t in &texts {
                total.bytes(t.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(format!("{:016x}", total.finish()), f[2], "total digest");
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        if fnv_hex(&texts[i]) != f[1] {
            mismatches.push(i);
        }
        checked += 1;
    }
    assert_eq!(checked, N_CASES);
    assert!(mismatches.is_empty(), "digest mismatches: {mismatches:?}");

    // GATK's counts printed by the jsh: 2,097 regions realigned, 43,255 reads, 12,918 with HC
    let realigned: Vec<&String> = texts.iter().filter(|t| t.starts_with("R ")).collect();
    assert_eq!(realigned.len(), 2097);
    let reads: usize = realigned
        .iter()
        .map(|t| t.split(' ').nth(1).unwrap().parse::<usize>().unwrap())
        .sum();
    assert_eq!(reads, 43255);
    assert_eq!(texts.iter().filter(|t| *t == "REXC").count(), 0);
}

// ---- hand-built likelihoods -----------------------------------------------------------------

fn hand_read(name: &str, start: i32, cigar: &str, bases: &[u8]) -> HcRead {
    let cigar = parse_cigar(cigar).unwrap();
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    let ref_len: i32 = rgatk_hc::cigar::reference_length(&cigar);
    HcRead {
        name: name.as_bytes().to_vec(),
        flags: 0,
        contig: 0,
        start,
        end: start + ref_len - 1,
        cigar,
        bases: bases.to_vec(),
        quals: vec![30; bases.len()],
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

#[test]
fn hand_cases_match_gatk() {
    struct Hand {
        padded_start: i32,
        haps: Vec<Haplotype>,
        reads: Vec<HcRead>,
        values: Vec<Vec<f64>>,
        want: Vec<String>,
    }
    let mut cases: Vec<(String, Hand)> = Vec::new();
    for line in fixture("realign_hand.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "case" => cases.push((
                f[1].into(),
                Hand {
                    padded_start: f[2].parse().unwrap(),
                    haps: Vec::new(),
                    reads: Vec::new(),
                    values: Vec::new(),
                    want: Vec::new(),
                },
            )),
            _ => {
                let (id, h) = cases.last_mut().unwrap();
                assert_eq!(f[1], id.as_str());
                match f[0] {
                    "hap" => {
                        let mut hap = Haplotype::new(f[5].as_bytes(), f[2] == "1");
                        hap.set_cigar(&parse_cigar(f[4]).unwrap()).unwrap();
                        hap.alignment_start_hap_wrt_ref = f[3].parse().unwrap();
                        h.haps.push(hap);
                    }
                    "read" => {
                        h.reads.push(hand_read(
                            f[2],
                            f[3].parse().unwrap(),
                            f[4],
                            f[5].as_bytes(),
                        ));
                        h.values.push(f64_hex_list(f[6]));
                    }
                    "out" => h.want.push(f[2..].join("\t")),
                    other => panic!("unexpected row {other}"),
                }
            }
        }
    }
    assert_eq!(cases.len(), 5);
    for (id, h) in &cases {
        let ref_index = h.haps.iter().position(|x| x.is_ref).unwrap();
        let mut lk = AlleleLikelihoods::new(
            (0..h.haps.len()).collect(),
            Some(ref_index),
            h.reads.clone(),
        );
        for (r, row) in h.values.iter().enumerate() {
            for (a, &v) in row.iter().enumerate() {
                lk.set(a, r, v);
            }
        }
        let out = realign(
            &lk,
            &h.haps,
            ref_index,
            (h.padded_start, h.padded_start + 2000),
        )
        .unwrap();
        let got: Vec<String> = out.iter().map(|(b, r)| read_text(r, *b, "\t")).collect();
        assert_eq!(got, h.want, "hand case {id}");
        // the read's bases, qualities and other fields are kept
        for ((_, r), o) in out.iter().zip(&h.reads) {
            assert_eq!(r.bases, o.bases);
            assert_eq!(r.quals, o.quals);
            assert_eq!(
                r.end,
                r.start + rgatk_hc::cigar::reference_length(&r.cigar) - 1
            );
        }
    }
}

// ---- generated createReadAlignedToRef cases --------------------------------------------------

fn fuzz_text(g: &mut XorShift64, k: usize) -> String {
    let a = 1 + rnd(g, 4);
    let rl = 20 + rnd(g, 80);
    let reference: Vec<u8> = (0..rl).map(|_| ACGT[rnd(g, a) as usize]).collect();
    let mut hb = Vec::new();
    let mut hc: Vec<(CigarOp, u32)> = Vec::new();
    for &rb in &reference {
        let x = rnd(g, 30);
        if x == 0 {
            hc.push((CigarOp::Deletion, 1));
            continue;
        }
        if x == 1 {
            let m = 1 + rnd(g, 3);
            for _ in 0..m {
                hb.push(ACGT[rnd(g, a) as usize]);
            }
            hc.push((CigarOp::Insertion, m as u32));
            hb.push(rb);
        } else if x == 2 {
            hb.push(ACGT[rnd(g, 4) as usize]);
        } else {
            hb.push(rb);
        }
        hc.push((CigarOp::Match, 1));
    }
    if hb.is_empty() {
        return "EMPTY".into();
    }
    let align_start = rnd(g, 50);
    let padded_start = 1 + rnd(g, 100000);
    let use_ref = rnd(g, 4) == 0;
    let mut ref_hap = Haplotype::new(&reference, true);
    ref_hap.set_cigar(&[(CigarOp::Match, rl as u32)]).unwrap();
    ref_hap.alignment_start_hap_wrt_ref = align_start;
    let mut alt = Haplotype::new(&hb, false);
    alt.set_cigar(&hc).unwrap();
    alt.alignment_start_hap_wrt_ref = align_start;
    let h = if use_ref { &ref_hap } else { &alt };
    let hbases = &h.bases;
    let hl = hbases.len() as i32;
    let mut mid = Vec::new();
    let junk = rnd(g, 20) == 0;
    if junk {
        let n = 5 + rnd(g, 30);
        for _ in 0..n {
            mid.push(ACGT[rnd(g, 4) as usize]);
        }
    } else {
        let hs = rnd(g, hl);
        let n = (hl - hs).min(5 + rnd(g, 60));
        for q in hs..hs + n {
            let y = rnd(g, 40);
            if y == 0 {
                mid.push(ACGT[rnd(g, 4) as usize]);
            } else if y == 1 {
            } else if y == 2 {
                mid.push(ACGT[rnd(g, a) as usize]);
                mid.push(hbases[q as usize]);
            } else {
                mid.push(hbases[q as usize]);
            }
        }
        if mid.is_empty() {
            mid.push(hbases[hs as usize]);
        }
    }
    let ls = if rnd(g, 4) == 0 { 1 + rnd(g, 8) } else { 0 };
    let lsb: Vec<u8> = (0..ls).map(|_| ACGT[rnd(g, 4) as usize]).collect();
    let rs = if rnd(g, 4) == 0 { 1 + rnd(g, 8) } else { 0 };
    let rsb: Vec<u8> = (0..rs).map(|_| ACGT[rnd(g, 4) as usize]).collect();
    let lh = if rnd(g, 5) == 0 { 1 + rnd(g, 5) } else { 0 };
    let rh = if rnd(g, 5) == 0 { 1 + rnd(g, 5) } else { 0 };
    let start = 1 + rnd(g, 1000);
    let informative = rnd(g, 2) == 0;
    let bases = [lsb, mid.clone(), rsb].concat();
    let mut cig = String::new();
    if lh > 0 {
        cig.push_str(&format!("{lh}H"));
    }
    if ls > 0 {
        cig.push_str(&format!("{ls}S"));
    }
    cig.push_str(&format!("{}M", mid.len()));
    if rs > 0 {
        cig.push_str(&format!("{rs}S"));
    }
    if rh > 0 {
        cig.push_str(&format!("{rh}H"));
    }
    let read = hand_read(&format!("f{k}"), start, &cig, &bases);
    match create_read_aligned_to_ref(
        &read,
        h,
        &ref_hap,
        padded_start,
        informative,
        &ALIGNMENT_TO_BEST_HAPLOTYPE,
    ) {
        Ok(Some(out)) => format!(
            "{} {} {} {}",
            out.start,
            cigar_string(&out.cigar),
            out.flags,
            hc_tag(&out)
        ),
        Ok(None) => format!("{} {} {} {} =", read.start, cig, read.flags, hc_tag(&read)),
        Err(e) => format!("EXC {e}"),
    }
}

#[test]
fn generated_read_alignments_match_gatk() {
    let mut g = XorShift64::new(common::asmgen::SEED ^ 0x5EA1);
    let texts: Vec<String> = (0..N_FUZZ).map(|k| fuzz_text(&mut g, k)).collect();
    let mut explicit = 0;
    for line in fixture("realign_fuzz.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "fdigest" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_FUZZ);
            let mut d = Fnv64::new();
            for t in &texts {
                d.bytes(t.as_bytes());
                d.bytes(b"\n");
            }
            assert_eq!(format!("{:016x}", d.finish()), f[2], "fuzz digest");
            continue;
        }
        let k: usize = f[1].parse().unwrap();
        assert_eq!(texts[k], f[2], "fuzz case {k}");
        explicit += 1;
    }
    assert_eq!(explicit, 300);
    // the cases exercise indels and clips in the result
    let with = |c: char| {
        texts
            .iter()
            .filter(|t| t.split(' ').nth(1).is_some_and(|s| s.contains(c)))
            .count()
    };
    assert!(with('I') > 2000 && with('D') > 1000 && with('S') > 1000 && with('H') > 1000);
}

// ---- AlignmentUtilsUnitTest -------------------------------------------------------------------

fn test_read(bases: &str) -> HcRead {
    // ArtificialReadUtils.createArtificialRead(header, "myRead", 0, 1, 10), bases replaced
    let mut r = hand_read("myRead", 1, &format!("{}M", bases.len()), bases.as_bytes());
    r.data = Data::default();
    r
}

fn test_hap(bases: &str, cigar: &str, align_start: i32) -> Haplotype {
    let mut h = Haplotype::new(bases.as_bytes(), false);
    h.set_cigar(&parse_cigar(cigar).unwrap()).unwrap();
    h.alignment_start_hap_wrt_ref = align_start;
    h
}

fn check_aligned(
    read: &HcRead,
    hap: &Haplotype,
    ref_hap: &Haplotype,
    ref_start: i32,
    want_start: i32,
    want_cigar: &str,
) {
    let original = read.clone();
    let out = create_read_aligned_to_ref(
        read,
        hap,
        ref_hap,
        ref_start,
        true,
        &ALIGNMENT_TO_BEST_HAPLOTYPE,
    )
    .unwrap()
    .unwrap();
    assert_eq!(out.name, original.name);
    assert_eq!(out.bases, original.bases);
    assert_eq!(out.quals, original.quals);
    assert_eq!(
        (out.start, cigar_string(&out.cigar).as_str()),
        (want_start, want_cigar)
    );
    assert_eq!(hc_tag(&out), hap.java_hash_code().to_string());
    assert_eq!(
        *read, original,
        "createReadAlignedToRef seems be modifying the original read!"
    );
}

#[test]
fn read_aligned_to_ref() {
    let hap_bases = "ACTGAAGGTTCC";
    let all_m = test_hap(hap_bases, "12M", 0);
    // a cigar of the right length
    for i in -1..hap_bases.len() as i32 {
        let mut b = hap_bases.as_bytes().to_vec();
        if i != -1 {
            b[i as usize] = b'A';
        }
        let read = test_read(std::str::from_utf8(&b).unwrap());
        check_aligned(&read, &all_m, &all_m, 10, 10, "12M");
    }
    // insertions at the front and at the back
    for pad in 1..10 {
        let read = test_read(&("N".repeat(pad) + hap_bases));
        check_aligned(&read, &all_m, &all_m, 10, 10, &format!("{pad}I12M"));
        let read = test_read(&(hap_bases.to_string() + &"N".repeat(pad)));
        check_aligned(&read, &all_m, &all_m, 10, 10, &format!("12M{pad}I"));
    }
    // refStart and hapStart are respected
    for ref_start in 1..10 {
        for hap_start in ref_start..10 + ref_start {
            let hap = test_hap(hap_bases, "12M", hap_start);
            let read = test_read(hap_bases);
            check_aligned(&read, &hap, &all_m, ref_start, ref_start + hap_start, "12M");
        }
    }
    // a bad alignment because SW doesn't necessarily left-align indels
    {
        let hap = "ACTGTGGGTTCCTCTTATTTTATTTCTACATCAATGTTCATATTTAACTTATTATTTTATCTTATTTTTAAATTTCTTTTATGTTGAGCCTTGATGAAAGCCATAGGTTCTCTCATATAATTGTATGTGTATGTATGTATATGTACATAATATATACATATATGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTGTATTACATAATATATACATATATGTATATATTATGTATATGTACATAATATATACATATATG";
        let read_bases = "ATGTACATAATATATACATATATGTATATGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTACATAATATATACGTATATGTATGTGTATGTGTATTACATAATATATACATATATGTATATATTATGTATATGTACATAATAT";
        let bad_hap = test_hap(hap, &format!("{}M", hap.len()), 500);
        check_aligned(
            &test_read(read_bases),
            &bad_hap,
            &bad_hap,
            10130100,
            10130740,
            "28M6D214M",
        );
    }
    // left-alignment generates a leading deletion
    {
        let reference = "CTGAACGTAACCAAAATCAATATGGATACTGAGAAATACTATTTAATAAAGACATAAATTAGACTGCTAAAAAAAATTAAAGAAATTTCAAAAGAGAATCCACCTCTTTTCCTTGCCAGTGCTCAAAAGTGAGTGTGAATCTGGTGGCTGTGGGGCTGTTTTTGGTGTGGCTCTTTGGACCAGCCTGCCTGGTAATTCAAGCCTGCCTCTCATTTCTG";
        let hap = "CTGAACGTAACCAAAATCAATATGGATACTGAGAAATACTATTTAATAAAGACATAAATTAGACTGCTAAAAAAAATTAAAGAAATTTCAAAAGAGAATCCACCTCTTTTCCTTGCCAGTGCTCAAAAGTGAGTGTGAATCTGGTGGCTGCGGGGCTGTTTTTGGTGTGGCTCTTTGGACCAGCCTGCCTGGTAATTCAAGCCTGCCTCTCATTTCTG";
        let bad_hap = test_hap(hap, &format!("{}M", hap.len()), 575);
        let ref_hap = test_hap(reference, &format!("{}M", reference.len()), 0);
        check_aligned(
            &test_read("GCTGCTTTTGGTGTGGCTCTTT"),
            &bad_hap,
            &ref_hap,
            215239171,
            215239171 + 575 + 154,
            "22M",
        );
    }
    // the haplotype has an indel relative to the reference
    {
        let reference = "GGGATCCTGCTACAAAGGTGAAACCCAGGAGAGTGTGGAGTCCAGAGTGTTGCCAGGACCCAGGCACAGGCATTAGTGCCCGTTGGAGAAAACAGGGGAATCCCGAAGAAATGGTGGGTCCTGGCCATCCGTGAGATCTTCCCAGGGCAGCTCCCCTCTGTGGAATCCAATCTGTCTTCCATCCTGC";
        let hap = "GGGATCCTGCTACAAAGGTGAAACCCAGGAGAGTGTGGAGTCCAGAGTGTTGCCAGGACCCAGGCACAGGCATTAGTGCCCGTTGGAGAAAACGGGAATCCCGAAGAAATGGTGGGTCCTGGCCATCCGTGAGATCTTCCCAGGGCAGCTCCCCTCTGTGGAATCCAATCTGTCTTCCATCCTGC";
        let bad_hap = test_hap(hap, "93M2D92M", 553);
        let ref_hap = test_hap(reference, &format!("{}M", reference.len()), 0);
        let read = test_read("CCCATCCGTGAGATCTTCCCAGGGCAGCTCCCCTCTGTGGAATCCAATCTGTCTTCCATCCTGC");
        check_aligned(&read, &bad_hap, &ref_hap, 13011, 13011 + 553 + 123, "64M");
    }
}

#[test]
fn read_aligned_to_ref_errors_and_tag() {
    let hap = test_hap("ACTGAAGGTTCC", "12M", 0);
    let read = test_read("ACTGAAGGTTCC");
    // referenceStart < 1
    assert!(
        create_read_aligned_to_ref(&read, &hap, &hap, 0, true, &ALIGNMENT_TO_BEST_HAPLOTYPE)
            .is_err()
    );
    // a haplotype without a CIGAR (GATK's Utils.nonNull)
    let no_cigar = Haplotype::new(b"ACTGAAGGTTCC", false);
    assert!(create_read_aligned_to_ref(
        &read,
        &no_cigar,
        &hap,
        1,
        true,
        &ALIGNMENT_TO_BEST_HAPLOTYPE
    )
    .is_err());
    // only informative reads get the HC tag
    let out = create_read_aligned_to_ref(&read, &hap, &hap, 1, false, &ALIGNMENT_TO_BEST_HAPLOTYPE)
        .unwrap()
        .unwrap();
    assert_eq!(hc_tag(&out), "-");
    // an unmapped read has no contig for setPosition (GATK's IllegalArgumentException)
    let mut unmapped = read.clone();
    unmapped.flags |= 0x4;
    assert!(create_read_aligned_to_ref(
        &unmapped,
        &hap,
        &hap,
        1,
        true,
        &ALIGNMENT_TO_BEST_HAPLOTYPE
    )
    .is_err());
    // an empty original cigar (GATK's NullPointerException)
    assert!(append_clipped_elements_from_cigar_to_cigar(&parse_cigar("5M").unwrap(), &[]).is_err());
    // an operator without a transformer
    assert!(
        apply_cigar_to_cigar(&parse_cigar("5M").unwrap(), &parse_cigar("2H5M").unwrap()).is_err()
    );
}

#[test]
fn tiebreaking_priority() {
    let r = test_hap("ACGT", "4M", 0);
    let mut r_ref = r.clone();
    r_ref.is_ref = true;
    assert_eq!(haplotype_alignment_tiebreaking_priority(&r_ref), 1.0);
    assert_eq!(haplotype_alignment_tiebreaking_priority(&r), 0.0);
    assert_eq!(
        haplotype_alignment_tiebreaking_priority(&test_hap("ACGT", "2M1I1M", 0)),
        -2.0
    );
    assert_eq!(
        haplotype_alignment_tiebreaking_priority(&Haplotype::new(b"ACGT", false)),
        0.0
    );
}

#[test]
fn apply_cigar_to_cigar_cases() {
    let cases = [
        ("1M", "1M", "1M"),
        ("2M", "2M", "2M"),
        ("3M", "3M", "3M"),
        ("4M", "4M", "4M"),
        ("3M", "2M3D1M", "2M3D1M"),
        ("3M1I2M", "2M1D3M", "2M1D1M1I2M"),
        ("1M1D2M", "1M1D3M", "1M2D2M"),
        ("1M2D2M", "1M1D1M1I2M", "1M2D2M"),
        ("1M1I4M", "5M", "1M1I4M"),
        ("1M2D2M", "5M", "1M2D2M"),
        ("108M14D24M2M18I29M92M1000M", "2M1I3M", "2M1I3M"),
    ];
    for (a, b, want) in cases {
        let got = apply_cigar_to_cigar(&parse_cigar(a).unwrap(), &parse_cigar(b).unwrap()).unwrap();
        assert_eq!(cigar_string(&got), want, "{a} through {b}");
    }
}

#[test]
fn append_clipped_elements_cases() {
    let cases = [
        ("30M", "30M", "30M"),
        ("30M", "15M6I15M", "15M6I15M"),
        ("5S30M", "30M", "5S30M"),
        ("5H30M", "30M", "5H30M"),
        ("5H5S30M", "30M", "5H5S30M"),
        ("30M5H", "30M", "30M5H"),
        ("30M5S", "30M", "30M5S"),
        ("10H30M5S5H", "30M", "10H30M5S5H"),
        ("10H10M6D6M6D50M5S5H", "10M6I50M", "10H10M6I50M5S5H"),
    ];
    for (original, shifted, want) in cases {
        let got = append_clipped_elements_from_cigar_to_cigar(
            &parse_cigar(shifted).unwrap(),
            &parse_cigar(original).unwrap(),
        )
        .unwrap();
        assert_eq!(cigar_string(&got), want, "{original} / {shifted}");
    }
}

#[test]
fn read_start_on_reference_haplotype_cases() {
    let cases = [
        ("30M5D20M", 50, 55),
        ("30M5I20M", 50, 45),
        ("55M", 50, 50),
        ("30M5D30M5D30M", 80, 90),
        ("30M5D30M5I30M", 80, 80),
    ];
    for (cigar, start, want) in cases {
        assert_eq!(
            read_start_on_reference_haplotype(&parse_cigar(cigar).unwrap(), start).unwrap(),
            want,
            "{cigar}"
        );
    }
    assert_eq!(
        read_start_on_reference_haplotype(&parse_cigar("5M").unwrap(), 0).unwrap(),
        0
    );
    assert!(read_start_on_reference_haplotype(&parse_cigar("5M").unwrap(), 6).is_err());
}
