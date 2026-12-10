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
//! - htsjdk `Allele` / `VariantContext` rules.

mod common;

use std::cmp::Ordering;
use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, write_fasta, N_CASES};
use common::{fixture, Fnv64};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::clipping::{set_deletion_base_qualities, set_insertion_base_qualities};
use rgatk_hc::genotyping::{
    genotype_region_events, genotype_region_events_with_max_genotype_count, EventCall,
};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::{AlleleLikelihoods, ReferenceFlag};
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_likelihood_engine::compute_read_likelihoods;
use rgatk_hc::realign::realign_reads_to_best_haplotype;
use rgatk_hc::region_assembly::{assemble_region, TrimmedAssembly};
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
            f.bytes(hex(v.to_bits()).as_bytes());
        }
    }
    hex(f.finish())
}

/// The jsh's event text, `sep`-separated.
fn event_text(c: &EventCall, sep: &str) -> String {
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
            .map(|g| hex(g.to_bits()))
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
    let n = c.read_likelihoods.evidence_count();
    t.push("A".into());
    let annotation_likelihoods = c.annotation_likelihoods();
    t.push(annotation_likelihoods.evidence_count().to_string());
    t.extend(
        annotation_likelihoods.evidence[n..]
            .iter()
            .map(|r| r.name_str()),
    );
    t.push("W".into());
    t.push(values_fnv(&annotation_likelihoods));
    t.join(sep)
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
        let mut region = AssemblyRegion::with_reference(span, contig_ref);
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
    let mut cases: Vec<Hand> = Vec::new();
    for line in fixture("genotyping_hand.tsv").lines() {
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
    genotype_region_events_with_max_genotype_count(
        &trimmed,
        &lk,
        &reads,
        &c.reference,
        ref_loc,
        c.ploidy,
        c.max_gt,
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
            gq: None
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
