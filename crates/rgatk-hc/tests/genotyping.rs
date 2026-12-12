//! Per-event genotyping (the region stage of `HaplotypeCallerGenotypingEngine.
//! assignGenotypeLikelihoods`, up to `calculateGenotypes`) against GATK 4.6.2.0
//! (`scripts/oracle/hc-genotyping-fixtures.jsh`, GATK's real engine with a capturing subclass):
//!
//! - the first 2,000 generated regions of `tests/common/asmgen.rs` (with the read changes of
//!   `hc-likelihood-fixtures.jsh`) through [`assemble_region`], [`compute_read_likelihoods`],
//!   [`realign_reads_to_best_haplotype`] and [`genotype_region_events`] (ploidy 1 for cases
//!   `i % 4 == 3`, else 2): per event the merged alleles, the variant-calling overlap, the allele
//!   mapper, the retained reads, the marginalised likelihoods, the GLs, the PLs and the reads the
//!   annotation likelihoods add (`genotyping_regions.tsv` explicit for 200 cases,
//!   `genotyping_digests.tsv` for all);
//! - hand cases (`genotyping_hand.tsv`, inputs and GATK's outputs): an insertion and deletions
//!   starting at one site (reference extension), spanning deletions becoming `*` (and a deletion
//!   followed by an insertion), eight alternate alleles at ploidy 2 (45 genotypes), ploidy 1, the
//!   genotype-count cut with `--max-genotype-count` 10 and 3, overlap-margin probes and
//!   MQ-filtered reads;
//! - GVCF mode (`-ERC GVCF`, the GVCF section of the same jsh): the generated regions and the hand
//!   inputs with `<NON_REF>` (`genotyping_gvcf_regions.tsv`, `genotyping_gvcf_digests.tsv`,
//!   `genotyping_gvcf_hand.tsv`), each event followed by GATK's real `calculateGenotypes`, the
//!   upstream-deletion queue, the annotation likelihoods and the final call with its AD;
//!   `AlleleLikelihoods.addNonReferenceAllele` / `updateNonRefAlleleLikelihoods` directly
//!   (`genotyping_gvcf_nonref.tsv`);
//! - htsjdk `Allele` / `VariantContext` rules.

mod common;

use std::cmp::Ordering;
use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, write_fasta, N_CASES};
use common::{fixture, Fnv64};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::annotate::depth::annotate_genotype;
use rgatk_hc::calling::{calculate_genotypes, reverse_trim_alleles, CallingMode};
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::clipping::{set_deletion_base_qualities, set_insertion_base_qualities};
use rgatk_hc::genotyping::{genotype_region_events, genotype_region_events_in_order, EventCall};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::{AlleleLikelihoods, ReferenceFlag};
use rgatk_hc::output_stage::UpstreamDeletions;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_likelihood_engine::compute_read_likelihoods;
use rgatk_hc::realign::realign_reads_to_best_haplotype;
use rgatk_hc::region_assembly::{assemble_region, TrimmedAssembly};
use rgatk_hc::variant::InfoValue;
use rgatk_hc::variant::{Allele, Genotype, VariantContext};
use rgatk_hc::{AssemblyRegion, HcRead};

const N_EXPLICIT: usize = 200;
const N_GENOTYPED: usize = 2000;

fn hex(v: u64) -> String {
    format!("{v:016x}")
}

fn values_fnv(lk: &AlleleLikelihoods<Allele>) -> String {
    let mut f = Fnv64::new();
    for row in &lk.values {
        for &v in row {
            f.bytes(hex(common::java_bits(v)).as_bytes());
        }
    }
    hex(f.finish())
}

/// The jsh's event text, `sep`-separated.
fn event_text(c: &EventCall, sep: &str) -> String {
    let mut t = gl_tokens(c);
    t.extend(annotation_tokens(
        &c.annotation_likelihoods(),
        c.read_likelihoods.evidence_count(),
    ));
    t.join(sep)
}

/// The event text up to the PLs (`captureGLs`).
fn gl_tokens(c: &EventCall) -> Vec<String> {
    let mut t: Vec<String> = vec![
        "E".into(),
        c.loc.to_string(),
        c.merged.end.to_string(),
        c.merged
            .alleles
            .iter()
            .map(|a| a.to_string())
            .collect::<Vec<_>>()
            .join(","),
        "O".into(),
        c.relevant_overlap.0.to_string(),
        c.relevant_overlap.1.to_string(),
        "M".into(),
        c.allele_mapper
            .iter()
            .map(|(a, hs)| {
                let hs: Vec<String> = hs.iter().map(|h| h.to_string()).collect();
                format!("{a}={}", hs.join("."))
            })
            .collect::<Vec<_>>()
            .join("|"),
        "R".into(),
        c.read_likelihoods.evidence_count().to_string(),
    ];
    t.extend(c.read_likelihoods.evidence.iter().map(|r| r.name_str()));
    t.push("V".into());
    t.push(values_fnv(&c.read_likelihoods));
    t.push("G".into());
    t.push(
        c.gls
            .iter()
            .map(|g| hex(common::java_bits(*g)))
            .collect::<Vec<_>>()
            .join(","),
    );
    t.push("P".into());
    t.push(
        c.pls
            .iter()
            .map(|p| p.to_string())
            .collect::<Vec<_>>()
            .join(","),
    );
    t
}

/// `CaptureAnnotation`'s tokens: the annotation likelihoods' read count, the reads after the
/// first `n` (the genotyping reads), and their values' Fnv64.
fn annotation_tokens(annotation_likelihoods: &AlleleLikelihoods<Allele>, n: usize) -> Vec<String> {
    let mut t: Vec<String> = vec![
        "A".into(),
        annotation_likelihoods.evidence_count().to_string(),
    ];
    t.extend(
        annotation_likelihoods.evidence[n..]
            .iter()
            .map(|r| r.name_str()),
    );
    t.push("W".into());
    t.push(values_fnv(annotation_likelihoods));
    t
}

// ---- the generated regions against GATK ----------------------------------------------------

fn case_text(region: &AssemblyRegion, ploidy: usize) -> String {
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
    let realigned = match realign_reads_to_best_haplotype(
        &lk,
        &t.haplotypes,
        &t.haplotypes[t.ref_index],
        ra.padded_reference_loc(),
    ) {
        Ok(r) => r,
        Err(_) => return "REXC".into(),
    };
    let calls = match genotype_region_events(
        t,
        &lk,
        &realigned,
        ra.full_reference_with_padding(),
        ra.padded_reference_loc(),
        ploidy,
    ) {
        Ok(c) => c,
        Err(e) => return format!("GEXC {e}"),
    };
    let mut text = format!("G {ploidy} {}", calls.len());
    for c in &calls {
        text.push(' ');
        text.push_str(&event_text(c, " "));
    }
    text
}

/// The first `N_GENOTYPED` cases' regions with the read changes of `hc-likelihood-fixtures.jsh`.
fn regions() -> Vec<AssemblyRegion> {
    let cases = gen_cases();
    let (_dir, reference) = write_fasta(&cases);
    let mut out = Vec::with_capacity(N_GENOTYPED);
    for (i, c) in cases.iter().enumerate().take(N_GENOTYPED) {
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

fn first_difference(i: &str, want: &str, got: &str, sep: char) {
    if want != got {
        let w: Vec<&str> = want.split(sep).collect();
        let g: Vec<&str> = got.split(sep).collect();
        let at = (0..w.len().max(g.len())).find(|&p| w.get(p) != g.get(p));
        panic!(
            "case {i}: first difference at token {at:?}: want {:?} got {:?}\nwant {want}\ngot  {got}",
            at.and_then(|p| w.get(p)),
            at.and_then(|p| g.get(p))
        );
    }
}

#[test]
fn region_genotyping_matches_gatk() {
    let texts: Vec<String> = regions()
        .iter()
        .enumerate()
        .map(|(i, r)| case_text(r, if i % 4 == 3 { 1 } else { 2 }))
        .collect();

    let mut explicit = 0;
    for line in fixture("genotyping_regions.tsv").lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        first_difference(f[1], f[2], &texts[i], ' ');
        explicit += 1;
    }
    assert_eq!(explicit, N_EXPLICIT);

    let mut mismatches = Vec::new();
    let mut checked = 0;
    for line in fixture("genotyping_digests.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_GENOTYPED);
            let mut total = Fnv64::new();
            for t in &texts {
                total.bytes(t.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(hex(total.finish()), f[2], "total digest");
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        let mut one = Fnv64::new();
        one.bytes(texts[i].as_bytes());
        if hex(one.finish()) != f[1] {
            mismatches.push(i);
        }
        checked += 1;
    }
    assert_eq!(checked, N_GENOTYPED);
    assert!(mismatches.is_empty(), "digest mismatches: {mismatches:?}");

    // GATK's counts printed by the jsh: 1,401 regions genotyped, 3,387 events (258
    // multi-allelic, 230 with *, 557 with a reference of 2+ bases), 6,413 MQ-filtered reads added
    let genotyped: Vec<&String> = texts.iter().filter(|t| t.starts_with("G ")).collect();
    assert_eq!(genotyped.len(), 1401);
    let events: Vec<&str> = genotyped
        .iter()
        .flat_map(|t| t.split(" E ").skip(1))
        .collect();
    assert_eq!(events.len(), 3387);
    let alleles = |e: &str| e.split(' ').nth(2).unwrap().split(',').count();
    assert_eq!(events.iter().filter(|e| alleles(e) > 2).count(), 258);
    assert_eq!(
        events
            .iter()
            .filter(|e| e.split(' ').nth(2).unwrap().split(',').any(|a| a == "*"))
            .count(),
        230
    );
}

// ---- hand cases against GATK ----------------------------------------------------------------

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

struct Hand {
    id: String,
    ploidy: usize,
    max_gt: i32,
    ref_start: i32,
    window: (i32, i32),
    reference: Vec<u8>,
    haplotypes: Vec<Haplotype>,
    reads: Vec<HcRead>,
    values: Vec<Vec<f64>>, // [read][haplotype]
    filtered: Vec<HcRead>,
    out: Vec<String>,
}

fn hand_cases() -> Vec<Hand> {
    hand_cases_in("genotyping_hand.tsv")
}

fn hand_cases_in(file: &str) -> Vec<Hand> {
    let mut cases: Vec<Hand> = Vec::new();
    for line in fixture(file).lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "case" {
            cases.push(Hand {
                id: f[1].into(),
                ploidy: f[2].parse().unwrap(),
                max_gt: f[3].parse().unwrap(),
                ref_start: f[4].parse().unwrap(),
                window: (f[5].parse().unwrap(), f[6].parse().unwrap()),
                reference: f[7].as_bytes().to_vec(),
                haplotypes: Vec::new(),
                reads: Vec::new(),
                values: Vec::new(),
                filtered: Vec::new(),
                out: Vec::new(),
            });
            continue;
        }
        let c = cases.last_mut().unwrap();
        assert_eq!(f[1], c.id);
        match f[0] {
            "hap" => {
                let mut h = Haplotype::new(f[6].as_bytes(), f[2] == "1");
                h.alignment_start_hap_wrt_ref = f[3].parse().unwrap();
                h.set_cigar(&parse_cigar(f[4]).unwrap()).unwrap();
                h.score = f64::from_bits(u64::from_str_radix(f[5], 16).unwrap());
                c.haplotypes.push(h);
            }
            "read" => {
                c.reads.push(hand_read(
                    f[2],
                    f[3].parse().unwrap(),
                    f[4],
                    f[5].parse().unwrap(),
                ));
                c.values.push(
                    f[6].split(',')
                        .map(|v| f64::from_bits(u64::from_str_radix(v, 16).unwrap()))
                        .collect(),
                );
            }
            "filt" => c.filtered.push(hand_read(
                f[2],
                f[3].parse().unwrap(),
                f[4],
                f[5].parse().unwrap(),
            )),
            "out" => c.out.push(f[2..].join("\t")),
            "exc" => c.out.push(format!("exc {}", f[2])),
            other => panic!("unknown row {other}"),
        }
    }
    cases
}

fn run_hand(c: &Hand) -> Result<Vec<EventCall>, rgatk_hc::HcError> {
    let (calls, failed) = run_hand_in(c, CallingMode::Normal)?;
    match failed {
        Some(e) => Err(e),
        None => Ok(calls),
    }
}

type InOrder = (Vec<EventCall>, Option<rgatk_hc::HcError>);

fn run_hand_in(c: &Hand, mode: CallingMode) -> Result<InOrder, rgatk_hc::HcError> {
    let ref_index = c.haplotypes.iter().position(|h| h.is_ref).unwrap();
    let reads: Vec<Arc<HcRead>> = c.reads.iter().cloned().map(Arc::new).collect();
    let trimmed = TrimmedAssembly {
        span: c.window,
        padded_span: c.window,
        haplotypes: c.haplotypes.clone(),
        ref_index,
        reads: reads.clone(),
        filtered_reads: c.filtered.iter().cloned().map(Arc::new).collect(),
        reaches_genotyping: true,
    };
    let mut lk = AlleleLikelihoods::new(
        (0..c.haplotypes.len()).collect(),
        Some(ref_index),
        reads.clone(),
    );
    for (r, row) in c.values.iter().enumerate() {
        for (a, &v) in row.iter().enumerate() {
            lk.set(a, r, v);
        }
    }
    let ref_loc = (c.ref_start, c.ref_start + c.reference.len() as i32 - 1);
    genotype_region_events_in_order(
        &trimmed,
        &lk,
        &reads,
        &c.reference,
        ref_loc,
        c.ploidy,
        c.max_gt,
        mode,
    )
}

#[test]
fn hand_cases_match_gatk() {
    let cases = hand_cases();
    let ids: Vec<&str> = cases.iter().map(|c| c.id.as_str()).collect();
    assert_eq!(
        ids,
        ["insdel", "haploid", "spandel", "spandel1", "alts8", "cut", "cut1", "cut4"]
    );
    for c in &cases {
        let calls = run_hand(c).unwrap_or_else(|e| panic!("{}: {e}", c.id));
        let got: Vec<String> = calls.iter().map(|e| event_text(e, "\t")).collect();
        assert_eq!(got.len(), c.out.len(), "{}: event count", c.id);
        for (w, g) in c.out.iter().zip(&got) {
            first_difference(&c.id, w, g, '\t');
        }
    }
}

#[test]
fn hand_case_details() {
    let cases = hand_cases();
    let by_id = |id: &str| run_hand(cases.iter().find(|c| c.id == id).unwrap()).unwrap();

    // an insertion, two deletions and a SNP at one site: the reference extended to 3 bases and
    // every shorter-reference alternate padded with its extra bases; the SNP outside the window
    // is not genotyped
    let insdel = by_id("insdel");
    assert_eq!(insdel.len(), 1);
    let e = &insdel[0];
    let shown: Vec<String> = e.merged.alleles.iter().map(|a| a.to_string()).collect();
    assert_eq!(shown, ["GTA*", "G", "GTTTTA", "ATA", "GA"]);
    assert_eq!((e.merged.start, e.merged.end), (1031, 1033));
    assert_eq!(e.merged_allele_count_before_trimming, 5);
    assert_eq!(e.pls.len(), 15);
    // overlap margin 2: reads ending at start - 2 / starting at end + 2 kept, one base further not
    let names: Vec<String> = e
        .read_likelihoods
        .evidence
        .iter()
        .map(|r| r.name_str())
        .collect();
    assert!(names.contains(&"inL".to_string()) && names.contains(&"inR".to_string()));
    assert!(!names
        .iter()
        .any(|n| n == "outL" || n == "outR" || n == "soft"));
    // the MQ-filtered read overlapping the window is added for annotation at likelihood 0
    let n = e.read_likelihoods.evidence_count();
    assert_eq!(e.annotation_likelihoods().evidence_count(), n + 1);
    assert_eq!(e.annotation_likelihoods().evidence[n].name_str(), "f1");
    assert!(e
        .annotation_likelihoods()
        .values
        .iter()
        .all(|row| row[n] == 0.0));
    // the genotyping VC: no-call genotype with the PLs
    let vc = e.vc_with_genotype(2);
    assert_eq!(
        vc.genotype,
        Some(Genotype {
            alleles: vec![None, None],
            pl: Some(e.pls.clone()),
            ad: None,
            dp: None,
            gq: None,
            ..Default::default()
        })
    );

    // ploidy 1: one PL per allele
    let haploid = by_id("haploid");
    assert_eq!(haploid[0].pls.len(), 5);
    assert_eq!(haploid[0].gls.len(), 5);

    // a 5-base deletion covering a SNP site becomes '*' there (mapped to every haplotype whose
    // first overlapping event spans the site)
    let spandel = by_id("spandel");
    let at_snp = spandel.iter().find(|e| e.loc == 1024).unwrap();
    let shown: Vec<String> = at_snp
        .merged
        .alleles
        .iter()
        .map(|a| a.to_string())
        .collect();
    assert_eq!(shown, ["T*", "*", "G"]);
    assert!(at_snp.merged.alleles[1].is_span_del());
    assert_eq!(at_snp.allele_mapper[1].1, vec![1, 3, 4]);

    // eight alternate alleles at ploidy 2: 45 genotypes, nothing cut
    let alts8 = by_id("alts8");
    assert_eq!(alts8[0].merged.alleles.len(), 9);
    assert_eq!(alts8[0].pls.len(), 45);

    // --max-genotype-count 10 at ploidy 2 keeps 4 alleles; the count before trimming is kept
    let cut = by_id("cut");
    assert_eq!(cut[0].merged.alleles.len(), 4);
    assert_eq!(cut[0].merged_allele_count_before_trimming, 6);
    assert_eq!(cut[0].pls.len(), 10);
}

#[test]
fn overlap_is_clipped_to_the_contig() {
    // SNPs at the first and last reference base: the overlap is clipped at 1 and at the
    // reference end (the padded reference ends where the contig does)
    let reference = b"ACGTACGTAC".to_vec();
    let mut r = Haplotype::new(&reference, true);
    r.set_cigar(&parse_cigar("10M").unwrap()).unwrap();
    let mut alt = reference.clone();
    alt[0] = b'T';
    alt[9] = b'G';
    let mut a = Haplotype::new(&alt, false);
    a.set_cigar(&parse_cigar("10M").unwrap()).unwrap();
    let reads = vec![Arc::new(hand_read("x", 1, "10M", 60))];
    let trimmed = TrimmedAssembly {
        span: (1, 10),
        padded_span: (1, 10),
        haplotypes: vec![r, a],
        ref_index: 0,
        reads: reads.clone(),
        filtered_reads: Vec::new(),
        reaches_genotyping: true,
    };
    let lk = AlleleLikelihoods::new(vec![0, 1], Some(0), reads.clone());
    let calls = genotype_region_events(&trimmed, &lk, &reads, &reference, (1, 10), 2).unwrap();
    let o: Vec<(i32, i32)> = calls.iter().map(|c| c.relevant_overlap).collect();
    assert_eq!(o, [(1, 3), (8, 10)]);
    // all-zero likelihoods: every genotype equally likely
    assert_eq!(calls[0].pls, [0, 0, 0]);
}

#[test]
fn input_errors() {
    let reference = b"ACGTACGTAC".to_vec();
    let mut r = Haplotype::new(&reference, true);
    r.set_cigar(&parse_cigar("10M").unwrap()).unwrap();
    let reads = vec![Arc::new(hand_read("x", 1, "10M", 60))];
    let trimmed = TrimmedAssembly {
        span: (1, 10),
        padded_span: (1, 10),
        haplotypes: vec![r],
        ref_index: 0,
        reads: reads.clone(),
        filtered_reads: Vec::new(),
        reaches_genotyping: true,
    };
    let lk = AlleleLikelihoods::new(vec![0], Some(0), reads.clone());
    // reference length differs from the location
    assert!(genotype_region_events(&trimmed, &lk, &reads, &reference, (1, 11), 2).is_err());
    // window outside the reference location
    assert!(genotype_region_events(&trimmed, &lk, &reads, &reference, (2, 11), 2).is_err());
    // realigned reads not one per evidence
    assert!(genotype_region_events(&trimmed, &lk, &[], &reference, (1, 10), 2).is_err());
    // no variation: no events
    assert!(
        genotype_region_events(&trimmed, &lk, &reads, &reference, (1, 10), 2)
            .unwrap()
            .is_empty()
    );
}

// ---- htsjdk Allele and VariantContext ---------------------------------------------------------

#[test]
fn allele_rules() {
    let a_ref = Allele::create(b"a", true).unwrap();
    assert_eq!(a_ref.bases, b"A");
    assert!(a_ref.is_reference());
    assert_eq!(a_ref.to_string(), "A*");
    let span = Allele::span_del();
    assert_eq!(span.to_string(), "*");
    assert!(span.is_span_del() && !span.is_symbolic() && !span.is_reference());
    assert_eq!(Allele::create(b"*", false).unwrap(), span);
    assert!(Allele::create(b"*", true).is_err());
    assert!(Allele::create(b"", false).is_err());
    assert!(Allele::create(b"R", false).is_err());
    assert!(Allele::create(b"ACGX", false).is_err());
    let sym = Allele::create(b"<NON_REF>", false).unwrap();
    assert!(sym.is_symbolic());
    assert_eq!(sym.length(), 0);
    assert!(Allele::create(b"<DEL>", true).is_err());

    // hashCode: Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)
    assert_eq!(a_ref.java_hash_code(), (31 + 65) * 31 + 1231);
    assert_eq!(
        Allele::create(b"A", false).unwrap().java_hash_code(),
        (31 + 65) * 31 + 1237
    );
    assert_eq!(span.java_hash_code(), (31 + 42) * 31 + 1237);

    // compareTo: the reference first, then the bases as signed bytes, then the length
    let c = |x: &[u8], rx: bool, y: &[u8], ry: bool| {
        Allele::create(x, rx)
            .unwrap()
            .compare_to(&Allele::create(y, ry).unwrap())
    };
    assert_eq!(c(b"T", true, b"A", false), Ordering::Less);
    assert_eq!(c(b"A", false, b"T", true), Ordering::Greater);
    assert_eq!(c(b"AC", false, b"AG", false), Ordering::Less);
    assert_eq!(c(b"ACG", false, b"AC", false), Ordering::Greater);
    assert_eq!(c(b"*", false, b"A", false), Ordering::Less);
    assert_eq!(c(b"AC", false, b"AC", false), Ordering::Equal);

    assert_eq!(
        Allele::create(b"A", false).unwrap().extend(b"GT").unwrap(),
        Allele::create(b"AGT", false).unwrap()
    );
    assert!(
        Allele::create(b"A", true)
            .unwrap()
            .extend(b"GT")
            .unwrap()
            .is_ref
    );
    assert!(a_ref.is_reference() && ReferenceFlag::is_reference(&a_ref));
}

#[test]
fn variant_context_rules() {
    let al = |s: &[u8], r: bool| Allele::create(s, r).unwrap();
    // the reference moves to the front; alternates keep their order
    let vc = VariantContext::new(
        0,
        10,
        12,
        vec![al(b"T", false), al(b"ACG", true), al(b"*", false)],
    )
    .unwrap();
    let shown: Vec<String> = vc.alleles.iter().map(|a| a.to_string()).collect();
    assert_eq!(shown, ["ACG*", "T", "*"]);
    assert_eq!(vc.reference().bases, b"ACG");
    assert_eq!(vc.alternate_alleles().len(), 2);
    assert_eq!(vc.filters, None);
    assert!(vc.info.is_empty() && vc.qual.is_none() && vc.genotype.is_none());
    // no reference, two references, duplicates (ignoring the reference flag), wrong length
    assert!(VariantContext::new(0, 10, 10, vec![al(b"T", false)]).is_err());
    assert!(VariantContext::new(0, 10, 10, vec![al(b"T", true), al(b"A", true)]).is_err());
    assert!(VariantContext::new(0, 10, 10, vec![al(b"T", true), al(b"T", false)]).is_err());
    assert!(VariantContext::new(0, 10, 11, vec![al(b"T", true), al(b"A", false)]).is_err());
    assert!(VariantContext::new(0, 10, 10, vec![]).is_err());
}

// ---- GVCF mode (-ERC GVCF) against GATK ------------------------------------------------------

fn join<T: ToString>(v: &[T], sep: &str) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(sep)
}

fn gt_text(g: &Genotype) -> String {
    g.alleles
        .iter()
        .map(|a| a.map_or(".".to_string(), |i| i.to_string()))
        .collect::<Vec<_>>()
        .join("/")
}

/// The jsh's CALL TEXT (`callText`).
fn call_text(vc: Option<&VariantContext>, sep: &str) -> String {
    let Some(vc) = vc else {
        return "N".into();
    };
    let g = vc.genotype.as_ref().unwrap();
    assert!(g.ad.is_none() && g.dp.is_none());
    let info = if vc.info.is_empty() {
        "-".to_string()
    } else {
        vc.info
            .iter()
            .map(|(k, v)| {
                let v = match v {
                    InfoValue::IntList(l) => format!("i{}", join(l, ",")),
                    InfoValue::DoubleList(l) => format!(
                        "d{}",
                        l.iter()
                            .map(|&d| hex(common::java_bits(d)))
                            .collect::<Vec<_>>()
                            .join(",")
                    ),
                    other => panic!("info value {other:?}"),
                };
                format!("{k}={v}")
            })
            .collect::<Vec<_>>()
            .join(";")
    };
    let filters = match &vc.filters {
        None => ".".to_string(),
        Some(f) if f.is_empty() => "PASS".to_string(),
        Some(f) => f.join(";"),
    };
    [
        vc.contig.to_string(),
        vc.start.to_string(),
        vc.end.to_string(),
        join(&vc.alleles, ","),
        vc.qual
            .map_or("-".to_string(), |q| hex(common::java_bits(q))),
        gt_text(g),
        g.gq.map_or("-".to_string(), |q| q.to_string()),
        g.pl.as_ref().map_or("-".to_string(), |p| join(p, ",")),
        info,
        filters,
    ]
    .join(sep)
}

/// The jsh's `finalText`: the annotated, possibly trimmed call with its AD.
fn final_text(vc: &VariantContext, sep: &str) -> String {
    let g = vc.genotype.as_ref().unwrap();
    [
        vc.contig.to_string(),
        vc.start.to_string(),
        vc.end.to_string(),
        join(&vc.alleles, ","),
        gt_text(g),
        g.ad.as_ref().map_or("-".to_string(), |a| join(a, ",")),
    ]
    .join(sep)
}

fn queue_text(d: &UpstreamDeletions, sep: &str) -> String {
    let mut t = vec![d.len().to_string()];
    for l in d.entries() {
        t.push(format!("{}:{}-{}", l.contig, l.start, l.end));
    }
    t.join(sep)
}

/// The rest of `assignGenotypeLikelihoods` for GVCF events, in order, with the engine's queue:
/// `calculateGenotypes` ("C" call, "Q" queue after it), then for a call the annotation
/// likelihoods ("A"/"W"), the AD (`DepthPerAlleleBySample`) and `makeAnnotatedCall`'s reverse
/// trim ("F"). The first error is returned (GATK throws out of the region).
fn gvcf_event_texts(
    calls: &[EventCall],
    ploidy: usize,
    deletions: &mut UpstreamDeletions,
    sep: &str,
) -> Result<Vec<String>, rgatk_hc::HcError> {
    let mut out = Vec::with_capacity(calls.len());
    for c in calls {
        assert_eq!(c.mode, CallingMode::Gvcf);
        let mut t = gl_tokens(c);
        let call = calculate_genotypes(c, ploidy, deletions)?;
        if let Some(call) = &call {
            deletions.record_deletions(call, &call.alleles);
        }
        t.push("C".into());
        t.push(call_text(call.as_ref(), sep));
        t.push("Q".into());
        t.push(queue_text(deletions, sep));
        if let Some(mut call) = call {
            let lk = c.annotation_likelihoods_for(&call.alleles);
            t.extend(annotation_tokens(&lk, c.read_likelihoods.evidence_count()));
            let mut g = call.genotype.take().unwrap();
            annotate_genotype(&call, &mut g, &lk)?;
            call.genotype = Some(g);
            let fin = if call.alleles.len() == c.merged_allele_count_before_trimming {
                call
            } else {
                reverse_trim_alleles(&call)?
            };
            t.push("F".into());
            t.push(final_text(&fin, sep));
        }
        out.push(t.join(sep));
    }
    Ok(out)
}

#[test]
fn gvcf_hand_cases_match_gatk() {
    let cases = hand_cases_in("genotyping_gvcf_hand.tsv");
    let ids: Vec<&str> = cases.iter().map(|c| c.id.as_str()).collect();
    assert_eq!(
        ids,
        [
            "insdel",
            "haploid",
            "spandel",
            "spandel1",
            "alts8",
            "cut",
            "cut1",
            "cut4",
            "even_median",
            "nan_median",
            "nonref_best",
            "lowqual_het",
            "lowqual_zero",
            "implausible_kept",
            "six_alts",
            "spandel_star",
            "cut_to_ref",
            "spandel_spurious",
            "spandel_pseudo"
        ]
    );
    for c in &cases {
        let (calls, failed) =
            run_hand_in(c, CallingMode::Gvcf).unwrap_or_else(|e| panic!("{}: {e}", c.id));
        assert!(failed.is_none(), "{}: {failed:?}", c.id);
        let mut deletions = UpstreamDeletions::new();
        let got = gvcf_event_texts(&calls, c.ploidy, &mut deletions, "\t")
            .unwrap_or_else(|e| panic!("{}: {e}", c.id));
        assert_eq!(got.len(), c.out.len(), "{}: event count", c.id);
        for (w, g) in c.out.iter().zip(&got) {
            first_difference(&c.id, w, g, '\t');
        }
    }
}

/// The calls of one GVCF hand case, untrimmed, in event order (None = no call).
fn gvcf_hand_calls(id: &str) -> Vec<(EventCall, Option<VariantContext>)> {
    let cases = hand_cases_in("genotyping_gvcf_hand.tsv");
    let c = cases.iter().find(|c| c.id == id).unwrap();
    let (calls, failed) = run_hand_in(c, CallingMode::Gvcf).unwrap();
    assert!(failed.is_none());
    let mut deletions = UpstreamDeletions::new();
    calls
        .into_iter()
        .map(|e| {
            let call = calculate_genotypes(&e, c.ploidy, &deletions).unwrap();
            if let Some(call) = &call {
                deletions.record_deletions(call, &call.alleles);
            }
            (e, call)
        })
        .collect()
}

fn shown(alleles: &[Allele]) -> String {
    join(alleles, ",")
}

#[test]
fn gvcf_hand_case_details() {
    // <NON_REF> is appended to the site, the likelihoods and the count before trimming
    let insdel = gvcf_hand_calls("insdel");
    let (e, call) = &insdel[0];
    assert_eq!(shown(&e.merged.alleles), "GTA*,G,GTTTTA,ATA,GA,<NON_REF>");
    assert_eq!(e.merged_allele_count_before_trimming, 6);
    assert_eq!(e.read_likelihoods.alleles.last(), Some(&Allele::non_ref()));
    assert_eq!(e.pls.len(), 21);
    // MLEAC/MLEAF cover <NON_REF>
    let call = call.as_ref().unwrap();
    assert_eq!(
        call.info.get("MLEAC"),
        Some(&InfoValue::IntList(vec![1, 0, 0, 0, 0]))
    );

    // haploid, the most likely genotype <NON_REF>: hom-ref, all-zero PLs, and the GQ of that
    // genotype (makeGenotypeCall's log10PError(gq) follows its log10PError(0))
    let nonref_best = gvcf_hand_calls("nonref_best");
    let g = nonref_best[0].1.as_ref().unwrap().genotype.clone().unwrap();
    assert_eq!(g.alleles, [Some(0)]);
    assert_eq!(g.pl, Some(vec![0; 5]));
    assert_eq!(g.gq, Some(1820));

    // a low-quality het: emitted in GVCF mode, no LowQual; VCF mode drops it
    let lowqual = gvcf_hand_calls("lowqual_het");
    let call = lowqual[0].1.as_ref().unwrap();
    assert!(call.qual.unwrap() < 30.0 && call.filters.is_none());
    // the normal-mode run of the same inputs
    let gvcf_cases = hand_cases_in("genotyping_gvcf_hand.tsv");
    let c = gvcf_cases.iter().find(|c| c.id == "lowqual_het").unwrap();
    let normal = run_hand(c).unwrap();
    assert_eq!(
        calculate_genotypes(&normal[0], 2, &UpstreamDeletions::new()).unwrap(),
        None
    );

    // an implausible allele is kept (MLEAC 0) and nothing is trimmed
    let kept = gvcf_hand_calls("implausible_kept");
    let call = kept[0].1.as_ref().unwrap();
    assert_eq!(shown(&call.alleles), "ATC*,A,AC,<NON_REF>");
    assert_eq!(
        call.info.get("MLEAC"),
        Some(&InfoValue::IntList(vec![0, 1, 0]))
    );

    // six real alternates + <NON_REF>: the max-alt reduction runs and keeps every allele
    let six = gvcf_hand_calls("six_alts");
    assert_eq!(six[0].1.as_ref().unwrap().alleles.len(), 8);
    // eight real alternates: the six best and <NON_REF>
    let alts8 = gvcf_hand_calls("alts8");
    let call = alts8[0].1.as_ref().unwrap();
    assert_eq!(call.alleles.len(), 8);
    assert!(call.alleles[7].is_non_ref());

    // [REF, *, <NON_REF>] after a called deletion; [REF, <NON_REF>] after a spurious '*'; a '*'
    // made non-spurious by a SNP call's <NON_REF> pseudo-deletion
    let star = gvcf_hand_calls("spandel_star");
    assert_eq!(
        shown(&star[1].1.as_ref().unwrap().alleles),
        "T*,*,<NON_REF>"
    );
    let spurious = gvcf_hand_calls("spandel_spurious");
    assert!(spurious[0].1.is_none());
    assert_eq!(
        shown(&spurious[1].1.as_ref().unwrap().alleles),
        "T*,<NON_REF>"
    );
    let pseudo = gvcf_hand_calls("spandel_pseudo");
    assert_eq!(pseudo[0].1.as_ref().unwrap().start, 1023);
    assert_eq!(
        shown(&pseudo[1].1.as_ref().unwrap().alleles),
        "T*,*,<NON_REF>"
    );
}

#[test]
fn gvcf_region_genotyping_matches_gatk() {
    let header = header();
    let mut diploid = UpstreamDeletions::new();
    let mut haploid = UpstreamDeletions::new();
    let texts: Vec<String> = regions()
        .iter()
        .enumerate()
        .map(|(i, region)| {
            let ploidy = if i % 4 == 3 { 1 } else { 2 };
            let deletions = if ploidy == 1 {
                &mut haploid
            } else {
                &mut diploid
            };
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
            let Ok(lk) = compute_read_likelihoods(&t.haplotypes, &t.reads) else {
                return "EXC".into();
            };
            let Ok(realigned) = realign_reads_to_best_haplotype(
                &lk,
                &t.haplotypes,
                &t.haplotypes[t.ref_index],
                ra.padded_reference_loc(),
            ) else {
                return "REXC".into();
            };
            let (calls, failed) = match genotype_region_events_in_order(
                t,
                &lk,
                &realigned,
                ra.full_reference_with_padding(),
                ra.padded_reference_loc(),
                ploidy,
                rgatk_hc::genotyping::MAX_GENOTYPE_COUNT,
                CallingMode::Gvcf,
            ) {
                Ok(r) => r,
                Err(_) => return "GEXC".into(),
            };
            let events = match gvcf_event_texts(&calls, ploidy, deletions, " ") {
                Ok(ev) => ev,
                Err(_) => return "GEXC".into(),
            };
            if failed.is_some() {
                return "GEXC".into();
            }
            let mut text = format!("G {ploidy} {}", events.len());
            for e in &events {
                text.push(' ');
                text.push_str(e);
            }
            text
        })
        .collect();

    let mut explicit = 0;
    for line in fixture("genotyping_gvcf_regions.tsv").lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        first_difference(f[1], f[2], &texts[i], ' ');
        explicit += 1;
    }
    assert_eq!(explicit, N_EXPLICIT);
    let mut mismatches = Vec::new();
    for line in fixture("genotyping_gvcf_digests.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            let mut total = Fnv64::new();
            for t in &texts {
                total.bytes(t.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(hex(total.finish()), f[2], "total digest");
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        let mut one = Fnv64::new();
        one.bytes(texts[i].as_bytes());
        if hex(one.finish()) != f[1] {
            mismatches.push(i);
        }
    }
    assert!(mismatches.is_empty(), "digest mismatches: {mismatches:?}");
    // GATK's counts printed by the jsh: 3,387 events, 2,842 calls (2,046 in VCF mode)
    let events: Vec<&str> = texts
        .iter()
        .filter(|t| t.starts_with("G "))
        .flat_map(|t| t.split(" E ").skip(1))
        .collect();
    assert_eq!(events.len(), 3387);
    assert_eq!(events.iter().filter(|e| e.contains(" F ")).count(), 2842);
}

// ---- AlleleLikelihoods <NON_REF> against GATK ---------------------------------------------------

fn parse_allele_text(s: &str) -> Allele {
    match s.strip_suffix('*') {
        Some(b) if !b.is_empty() => Allele::create(b.as_bytes(), true).unwrap(),
        _ => Allele::create(s.as_bytes(), false).unwrap(),
    }
}

fn bits_row(text: &str) -> Vec<u64> {
    text.split(',')
        .map(|v| u64::from_str_radix(v, 16).unwrap())
        .collect()
}

#[test]
fn non_ref_likelihoods_match_gatk() {
    let mut lk: Option<AlleleLikelihoods<Allele>> = None;
    let (mut adds, mut updates) = (0, 0);
    for line in fixture("genotyping_gvcf_nonref.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "lk" => {
                let alleles: Vec<Allele> = f[2].split(',').map(parse_allele_text).collect();
                let n: usize = f[3].parse().unwrap();
                let reads: Vec<Arc<HcRead>> = (0..n)
                    .map(|r| Arc::new(hand_read(&format!("n{r}"), 1001 + r as i32, "10M", 60)))
                    .collect();
                let mut l = AlleleLikelihoods::with_alleles(alleles.clone(), reads);
                let values = bits_row(f[4]);
                for a in 0..alleles.len() {
                    for r in 0..n {
                        l.set(a, r, f64::from_bits(values[a * n + r]));
                    }
                }
                lk = Some(l);
            }
            "add" => {
                let l = lk.as_mut().unwrap();
                l.add_non_reference_allele(Allele::non_ref()).unwrap();
                let nr = l.alleles.len() - 1;
                let got: Vec<u64> = l.values[nr].iter().map(|v| v.to_bits()).collect();
                assert_eq!(got, bits_row(f[2]), "{} add", f[1]);
                // a second add changes nothing
                l.add_non_reference_allele(Allele::non_ref()).unwrap();
                assert_eq!(l.alleles.len(), nr + 1);
                adds += 1;
            }
            "upd" => {
                let l = lk.as_mut().unwrap();
                let consider: Vec<Allele> = f[2].split(',').map(parse_allele_text).collect();
                l.update_non_ref_allele_likelihoods(Some(&consider));
                let nr = l.alleles.len() - 1;
                let got: Vec<u64> = l.values[nr].iter().map(|v| v.to_bits()).collect();
                assert_eq!(got, bits_row(f[3]), "{} update {}", f[1], f[2]);
                updates += 1;
            }
            other => panic!("unknown row {other}"),
        }
    }
    assert_eq!((adds, updates), (6, 10));
    // anything but <NON_REF> is refused
    let mut l = AlleleLikelihoods::with_alleles(
        vec![Allele::create(b"A", true).unwrap()],
        Vec::<Arc<HcRead>>::new(),
    );
    assert!(l
        .add_non_reference_allele(Allele::create(b"<DEL>", false).unwrap())
        .is_err());
}
