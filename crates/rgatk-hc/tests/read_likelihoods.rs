// Ported from GATK 4.6.2.0 PairHMMLikelihoodCalculationEngineUnitTest.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Read likelihoods against GATK 4.6.2.0 (`scripts/oracle/hc-likelihood-fixtures.jsh`):
//!
//! - 3,000 generated assembly regions (`tests/common/asmgen.rs`, with the jsh's read changes,
//!   among them reads with `BI`/`BD` tags and MAPQ 30) through [`assemble_region`] and
//!   [`compute_read_likelihoods`]: the haplotypes, every read's HMM-ready qualities and GOPs, the
//!   normalised matrix (bits) and the reads removed as poorly modelled, compared with GATK's real
//!   `PairHMMLikelihoodCalculationEngine.computeReadLikelihoods` (`likelihood_values.tsv`
//!   explicit for 200 cases, `likelihood_quals.tsv` the qualities of some reads in full,
//!   `likelihood_digests.tsv` for all);
//! - `findTandemRepeatUnits` (hand cases for its quirks, 50,000 generated) and the
//!   CONSERVATIVE GOP table (`likelihood_tandem.tsv`);
//! - `PairHMMLikelihoodCalculationEngineUnitTest.createPcrErrorModelTest`;
//! - hand cases for `AlleleLikelihoods` (normalisation, the poorly-modelled filter, best
//!   alleles, marginalisation, evidence changes and the shared filtered evidence) and the read
//!   preparation (signed-byte qualities, BI/BD).

mod common;

use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, rnd, write_fasta, ACGT, N_CASES};
use common::{fixture, hex, Fnv64, XorShift64};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_hc::clipping::{set_deletion_base_qualities, set_insertion_base_qualities};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::likelihoods::{AlleleLikelihoods, ReferenceFlag};
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_likelihood_engine::{
    apply_pcr_error_model, compute_read_likelihoods, error_model_adjusted_qual,
    find_tandem_repeat_units, log10_global_read_mismapping_rate, log10_min_true_likelihood,
    modify_read_qualities, PCR_CONSERVATIVE_INDEL_GOP,
};
use rgatk_hc::region_assembly::assemble_region;
use rgatk_hc::{AssemblyRegion, HcError, HcRead};

// ---- the generated regions against GATK ----------------------------------------------------

const N_EXPLICIT: usize = 200;
const N_QUAL_CASES: usize = 12;
const MAX_EXPLICIT_HAPS: usize = 16;

fn fnv_hex(s: &str) -> String {
    let mut f = Fnv64::new();
    f.bytes(s.as_bytes());
    format!("{:016x}", f.finish())
}

fn fastq(q: &[u8]) -> String {
    q.iter().map(|&v| (v + 33) as char).collect()
}

struct Out {
    full: String,
    compact: String,
    /// (read name, "<q> <ins> <del>") per read.
    quals: Vec<(String, String, bool)>,
}

fn simple(s: &str) -> Out {
    Out {
        full: s.into(),
        compact: s.into(),
        quals: Vec::new(),
    }
}

/// The case text of the jsh for one region.
fn case_text(region: &AssemblyRegion) -> Out {
    let header = header();
    let ra = match assemble_region(region, &header) {
        Err(_) => return simple("EXC"),
        Ok(None) => return simple("NOREADS"),
        Ok(Some(ra)) => ra,
    };
    let Some(t) = ra.trimmed else {
        return simple("NOVAR");
    };
    if !t.reaches_genotyping {
        return simple("NOGT");
    }
    let lk = match compute_read_likelihoods(&t.haplotypes, &t.reads) {
        Ok(lk) => lk,
        Err(_) => return simple("EXC"),
    };
    let nh = t.haplotypes.len();
    let mut hf = Fnv64::new();
    for h in &t.haplotypes {
        hf.bytes(if h.is_ref { b"R" } else { b"A" });
        hf.bytes(&h.bases);
        hf.bytes(b"\n");
    }
    let head = format!("G {nh} {:016x} {}", hf.finish(), t.reads.len());
    let mut full = head.clone();
    let mut compact = head;
    let mut quals = Vec::new();
    let mut k = 0;
    for read in &t.reads {
        let p = modify_read_qualities(read).unwrap();
        assert!(p.gcp.iter().all(|&g| g == 10));
        let q3 = format!(
            "{} {} {}",
            fastq(&p.quals),
            fastq(&p.ins_gop),
            fastq(&p.del_gop)
        );
        let vals = if k < lk.evidence.len() && lk.evidence[k] == *read {
            let v: Vec<String> = (0..nh).map(|a| hex(lk.get(a, k))).collect();
            k += 1;
            v.join(",")
        } else {
            "F".to_string()
        };
        let name = read.name_str();
        full.push_str(&format!(" {name} {q3} {vals}"));
        let cvals = if vals == "F" || nh <= MAX_EXPLICIT_HAPS {
            vals.clone()
        } else {
            format!("h{}", fnv_hex(&vals))
        };
        compact.push_str(&format!(" {name} {} {cvals}", fnv_hex(&q3)));
        let has_bi = read.data.get(&Tag::new(b'B', b'I')).is_some();
        quals.push((name, q3, has_bi));
    }
    assert_eq!(k, lk.evidence.len(), "evidence order");
    let filtered = lk.filtered_evidence();
    let mut tail = format!(" {}", filtered.len());
    for r in &filtered {
        tail.push(' ');
        tail.push_str(&r.name_str());
    }
    full.push_str(&tail);
    compact.push_str(&tail);
    Out {
        full,
        compact,
        quals,
    }
}

/// Every case's region with the jsh's read changes.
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
fn region_likelihoods_match_gatk() {
    let outs: Vec<Out> = regions().iter().map(case_text).collect();

    // explicit cases (compact text) and the per-read qualities in full
    let values = fixture("likelihood_values.tsv");
    let mut explicit = 0;
    for line in values.lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        let (want, got) = (f[2], outs[i].compact.as_str());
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
    let quals = fixture("likelihood_quals.tsv");
    let mut want_rows = Vec::new();
    for line in quals.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        want_rows.push((f[0].parse::<usize>().unwrap(), f[1], f[2..].join(" ")));
    }
    let mut got_rows = Vec::new();
    for (i, o) in outs.iter().enumerate().take(N_EXPLICIT) {
        for (name, q3, bi) in &o.quals {
            if i < N_QUAL_CASES || *bi {
                got_rows.push((i, name.as_str(), q3.clone()));
            }
        }
    }
    assert_eq!(got_rows.len(), want_rows.len());
    for (w, g) in want_rows.iter().zip(&got_rows) {
        assert_eq!(w, g);
    }
    assert!(want_rows.len() > 400);

    // every case's digest
    let digests = fixture("likelihood_digests.tsv");
    let mut total = Fnv64::new();
    let mut checked = 0;
    let mut mismatches = Vec::new();
    for line in digests.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), N_CASES);
            for o in &outs {
                total.bytes(o.full.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(format!("{:016x}", total.finish()), f[2], "total digest");
            continue;
        }
        let i: usize = f[0].parse().unwrap();
        if fnv_hex(&outs[i].full) != f[1] {
            mismatches.push(i);
        }
        checked += 1;
    }
    assert_eq!(checked, N_CASES);
    assert!(mismatches.is_empty(), "digest mismatches: {mismatches:?}");

    // the cases exercise what they should: GATK's counts printed by the jsh
    let count = |p: &dyn Fn(&str) -> bool| outs.iter().filter(|o| p(&o.full)).count();
    assert_eq!(count(&|t| t.starts_with("G ")), 2097);
    assert_eq!(count(&|t| t == "EXC"), 8);
    assert_eq!(count(&|t| t.contains(" F ")), 2057);
    let bi_reads: usize = outs
        .iter()
        .map(|o| o.quals.iter().filter(|q| q.2).count())
        .sum();
    assert!(bi_reads > 1000, "{bi_reads} reads with BI/BD tags scored");
}

// ---- findTandemRepeatUnits and the PCR error model ---------------------------------------

fn tandem_row(bases: &[u8], offset: usize) -> String {
    let (unit, rl) = find_tandem_repeat_units(bases, offset);
    format!(
        "{} {offset} {} {rl}",
        String::from_utf8_lossy(bases),
        String::from_utf8_lossy(&unit)
    )
}

#[test]
fn tandem_repeat_units_match_gatk() {
    let text = fixture("likelihood_tandem.tsv");
    let (mut adj, mut tr) = (0, 0);
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "adj" => {
                let rl: usize = f[1].parse().unwrap();
                let q: u8 = f[2].parse().unwrap();
                assert_eq!(PCR_CONSERVATIVE_INDEL_GOP[rl], q, "table at {rl}");
                assert_eq!(
                    error_model_adjusted_qual(rl as i32, 3.0),
                    q,
                    "formula at {rl}"
                );
                adj += 1;
            }
            "tr" => {
                let offset: usize = f[2].parse().unwrap();
                assert_eq!(
                    tandem_row(f[1].as_bytes(), offset),
                    f[1..].join(" "),
                    "findTandemRepeatUnits({}, {offset})",
                    f[1]
                );
                tr += 1;
            }
            "trdigest" => {
                let n: usize = f[1].parse().unwrap();
                let mut g = XorShift64::new(common::asmgen::SEED ^ 0x7A4D);
                let mut d = Fnv64::new();
                for _ in 0..n {
                    let a = 1 + rnd(&mut g, 4);
                    let len = 1 + rnd(&mut g, 40) as usize;
                    let mut b: Vec<u8> = (0..len).map(|_| ACGT[rnd(&mut g, a) as usize]).collect();
                    if rnd(&mut g, 3) == 0 {
                        let ul = 1 + rnd(&mut g, 4) as usize;
                        let u: Vec<u8> = (0..ul).map(|_| ACGT[rnd(&mut g, a) as usize]).collect();
                        let copies = 2 + rnd(&mut g, 8) as usize;
                        let p = rnd(&mut g, len as i32) as usize;
                        for k in 0..ul * copies {
                            if p + k >= len {
                                break;
                            }
                            b[p + k] = u[k % ul];
                        }
                    }
                    let offset = rnd(&mut g, len as i32) as usize;
                    d.bytes(tandem_row(&b, offset).as_bytes());
                    d.bytes(b"\n");
                }
                assert_eq!(format!("{:016x}", d.finish()), f[2], "tandem digest");
            }
            other => panic!("unknown row {other}"),
        }
    }
    assert_eq!(adj, 21);
    assert!(tr > 400);
}

/// `createPcrErrorModelTest`: with GOPs of 40 every base but the last takes the adjusted
/// quality of its repeat length.
#[test]
fn create_pcr_error_model() {
    for repeat in ["A", "AC", "ACG", "ACGT"] {
        for repeat_length in [1, 2, 3, 5, 10, 15] {
            let read = repeat.repeat(repeat_length).into_bytes();
            let mut ins = vec![40u8; read.len()];
            let mut del = vec![40u8; read.len()];
            apply_pcr_error_model(&read, &mut ins, &mut del).unwrap();
            for i in 1..ins.len() {
                let rl = find_tandem_repeat_units(&read, i - 1).1;
                let adjusted = error_model_adjusted_qual(rl as i32, 3.0);
                assert_eq!(ins[i - 1], adjusted);
                assert_eq!(del[i - 1], adjusted);
            }
            assert_eq!(*ins.last().unwrap(), 40);
        }
    }
}

// ---- read preparation ----------------------------------------------------------------------

fn read(bases: &[u8], quals: &[u8], mapq: u8) -> HcRead {
    let mut data = noodles::sam::alignment::record_buf::Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    HcRead {
        name: b"r".to_vec(),
        flags: 0,
        contig: 0,
        start: 1,
        end: bases.len() as i32,
        cigar: vec![(rgatk_hc::CigarOp::Match, bases.len() as u32)],
        bases: bases.to_vec(),
        quals: quals.to_vec(),
        mapq,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

#[test]
fn read_preparation() {
    // no BI/BD: GOP 45, the PCR model caps all but the last base (40 outside repeats)
    let r = read(b"ACGTTGCAAC", &[30, 17, 18, 6, 5, 40, 41, 60, 2, 25], 60);
    let p = modify_read_qualities(&r).unwrap();
    assert_eq!(p.quals, vec![30, 6, 18, 6, 6, 40, 41, 60, 6, 25]);
    assert_eq!(p.ins_gop, vec![40, 40, 40, 40, 40, 40, 40, 40, 40, 45]);
    assert_eq!(p.del_gop, p.ins_gop);
    assert_eq!(p.gcp, vec![10; 10]);
    // base qualities capped to the mapping quality
    let p = modify_read_qualities(&read(b"ACGTTGCAAC", &[30; 10], 25)).unwrap();
    assert_eq!(p.quals, vec![25; 10]);
    let p = modify_read_qualities(&read(b"ACGTTGCAAC", &[30; 10], 17)).unwrap();
    assert_eq!(p.quals, vec![6; 10]);
    // a quality above 127 is a negative Java byte: below 18, so 6 (when MQ does not cap it)
    let p = modify_read_qualities(&read(b"ACGT", &[200, 128, 127, 40], 254)).unwrap();
    assert_eq!(p.quals, vec![6, 6, 127, 40]);
    let p = modify_read_qualities(&read(b"ACGT", &[200, 128, 127, 40], 60)).unwrap();
    assert_eq!(p.quals, vec![60, 60, 60, 40]);
    // a homopolymer: repeat lengths raise the cap's strictness; the last base keeps 45
    let p = modify_read_qualities(&read(b"AAAAAAAAAAAA", &[30; 12], 60)).unwrap();
    let want: Vec<u8> = (0..11)
        .map(|i| PCR_CONSERVATIVE_INDEL_GOP[find_tandem_repeat_units(b"AAAAAAAAAAAA", i).1])
        .chain([45])
        .collect();
    assert_eq!(p.ins_gop, want);
    assert_eq!(want[..3], [37, 37, 37]);
    // BI/BD tags: min with the PCR cap (unsigned), values below 6 become 6, the last base kept
    let mut r = read(b"ACGTTG", &[30; 6], 60);
    set_insertion_base_qualities(&mut r, &[0, 5, 6, 39, 93, 93]).unwrap();
    set_deletion_base_qualities(&mut r, &[50, 41, 3, 20, 7, 2]).unwrap();
    let p = modify_read_qualities(&r).unwrap();
    assert_eq!(p.ins_gop, vec![6, 6, 6, 39, 40, 93]);
    assert_eq!(p.del_gop, vec![40, 40, 6, 20, 7, 6]);
    // a BI tag shorter than the read is GATK's ArrayIndexOutOfBoundsException
    let mut r = read(b"ACGTTG", &[30; 6], 60);
    set_insertion_base_qualities(&mut r, &[30, 30]).unwrap();
    assert!(matches!(
        modify_read_qualities(&r),
        Err(HcError::Likelihoods(_))
    ));
}

#[test]
fn poorly_modelled_threshold() {
    assert_eq!(log10_global_read_mismapping_rate(), -4.5);
    // ceil(50 * 0.02) = 1 error, ceil(51 * 0.02) = 2: −4 versus −8
    assert_eq!(log10_min_true_likelihood(50, 0.02, true), -4.0);
    assert_eq!(log10_min_true_likelihood(51, 0.02, true), -8.0);
    assert_eq!(log10_min_true_likelihood(1, 0.02, true), -4.0);
    assert_eq!(log10_min_true_likelihood(500, 0.02, true), -8.0);
    assert_eq!(log10_min_true_likelihood(500, 0.02, false), -40.0);
    assert_eq!(log10_min_true_likelihood(0, 0.02, true), -0.0);

    // a 50-bp and a 51-bp read whose best likelihood is −5: the 50-bp read goes
    let reads = vec![
        named(read(&[b'A'; 50], &[30; 50], 60), "r50"),
        named(read(&[b'A'; 51], &[30; 51], 60), "r51"),
    ];
    let mut lk = AlleleLikelihoods::new(vec![0usize, 1], Some(0), reads);
    for (a, r, v) in [(0, 0, -5.0), (1, 0, -6.0), (0, 1, -5.0), (1, 1, -9.0)] {
        lk.set(a, r, v);
    }
    lk.filter_poorly_modeled_evidence(|r| log10_min_true_likelihood(r.quals.len(), 0.02, true))
        .unwrap();
    assert_eq!(names(&lk.evidence), ["r51"]);
    assert_eq!(names(&lk.filtered_evidence()), ["r50"]);
    assert_eq!(lk.values, vec![vec![-5.0], vec![-9.0]]);
}

// ---- AlleleLikelihoods ---------------------------------------------------------------------

fn named(mut r: HcRead, name: &str) -> HcRead {
    r.name = name.as_bytes().to_vec();
    r
}

fn reads(n: usize) -> Vec<HcRead> {
    (0..n)
        .map(|i| named(read(b"ACGTACGTAC", &[30; 10], 60), &format!("r{i}")))
        .collect()
}

fn names<R: std::borrow::Borrow<HcRead>>(reads: &[R]) -> Vec<String> {
    reads.iter().map(|r| r.borrow().name_str()).collect()
}

/// A collection with `values[a][r]`.
fn matrix(values: &[&[f64]]) -> AlleleLikelihoods<usize> {
    let n = values.first().map_or(0, |v| v.len());
    let mut lk = AlleleLikelihoods::new((0..values.len()).collect(), Some(0), reads(n));
    for (a, row) in values.iter().enumerate() {
        for (r, &v) in row.iter().enumerate() {
            lk.set(a, r, v);
        }
    }
    lk
}

#[derive(Clone, Debug, PartialEq)]
struct TestAllele(&'static str, bool);

impl ReferenceFlag for TestAllele {
    fn is_reference(&self) -> bool {
        self.1
    }
}

#[test]
fn normalisation_floors_without_shifting() {
    let ninf = f64::NEG_INFINITY;
    let mut lk = matrix(&[
        &[-1.0, ninf, -3.0, -10.0],
        &[-7.0, ninf, -3.0, -2.0],
        &[-5.5, ninf, -3.0, -6.5],
    ]);
    lk.normalize_likelihoods(-4.5, true).unwrap();
    // the best stays as it is (not shifted to 0); everything below best - 4.5 is raised to it;
    // a read at -Infinity on every haplotype stays there (cap = -Infinity)
    assert_eq!(
        lk.values,
        vec![
            vec![-1.0, ninf, -3.0, -6.5],
            vec![-5.5, ninf, -3.0, -2.0],
            vec![-5.5, ninf, -3.0, -6.5],
        ]
    );
    // all-equal likelihoods: unchanged, best is the first allele, confidence 0, uninformative
    let b = lk.best_allele(2);
    assert_eq!(
        (b.allele, b.second_best_allele, b.likelihood, b.confidence),
        (Some(0), Some(1), -3.0, 0.0)
    );
    assert!(!b.is_informative());
    // the -Infinity read: best index 0, confidence 0 (−∞ == −∞), then it is filtered out
    let b = lk.best_allele(1);
    assert_eq!((b.allele, b.likelihood, b.confidence), (Some(0), ninf, 0.0));
    lk.filter_poorly_modeled_evidence(|_| -8.0).unwrap();
    assert_eq!(names(&lk.evidence), ["r0", "r2", "r3"]);
    assert_eq!(names(&lk.filtered_evidence()), ["r1"]);

    // a cap of -Infinity, or one allele: no-op; a non-negative cap is an error
    let mut lk = matrix(&[&[-1.0], &[-100.0]]);
    lk.normalize_likelihoods(f64::NEG_INFINITY, true).unwrap();
    assert_eq!(lk.values, vec![vec![-1.0], vec![-100.0]]);
    let mut one = matrix(&[&[-100.0]]);
    one.normalize_likelihoods(-4.5, true).unwrap();
    assert_eq!(one.values, vec![vec![-100.0]]);
    for bad in [0.0, 1.0, f64::NAN] {
        assert!(matches!(
            lk.normalize_likelihoods(bad, true),
            Err(HcError::Likelihoods(_))
        ));
    }
    // without symmetric normalisation the reference cannot be the best
    let mut lk = matrix(&[&[-1.0], &[-20.0], &[-8.0]]);
    lk.normalize_likelihoods(-4.5, false).unwrap();
    assert_eq!(lk.values, vec![vec![-1.0], vec![-12.5], vec![-8.0]]);
    // no alleles: filtering is an error
    let mut none = AlleleLikelihoods::<usize>::new(Vec::new(), None, reads(1));
    assert!(none.filter_poorly_modeled_evidence(|_| -4.0).is_err());
}

#[test]
fn best_allele_search() {
    // ties keep the lowest index; confidence is the gap to the second best
    let lk = matrix(&[
        &[-2.0, -1.0, -3.0],
        &[-1.0, -1.0, -3.05],
        &[-1.5, -4.0, -3.1],
    ]);
    let b = lk.best_allele(0);
    assert_eq!(
        (b.allele, b.second_best_allele, b.confidence),
        (Some(1), Some(2), 0.5)
    );
    assert!(b.is_informative());
    let b = lk.best_allele(1);
    assert_eq!(
        (b.allele, b.second_best_allele, b.confidence),
        (Some(0), Some(1), 0.0)
    );
    let b = lk.best_allele(2);
    assert_eq!(b.allele, Some(0));
    assert!(b.confidence > 0.04 && b.confidence < 0.06);
    // without the reference (index 0)
    let b = lk.search_best_allele(1, false, None);
    assert_eq!((b.allele, b.second_best_allele), (Some(1), Some(2)));
    assert_eq!((b.likelihood, b.second_best_likelihood), (-1.0, -4.0));
    // GATK's quirk: the second best starts as index 0, the excluded reference, and keeps its value
    let two = matrix(&[&[-1.0], &[-3.0]]);
    let b = two.search_best_allele(0, false, None);
    assert_eq!((b.allele, b.second_best_allele), (Some(1), Some(0)));
    assert_eq!(
        (b.likelihood, b.second_best_likelihood, b.confidence),
        (-3.0, -1.0, -2.0)
    );
    // a lone reference allele cannot be the best when the reference is excluded
    let one = matrix(&[&[-1.0]]);
    assert_eq!(one.search_best_allele(0, false, None).allele, None);
    let b = one.best_allele(0);
    assert_eq!(
        (b.allele, b.second_best_allele, b.second_best_likelihood),
        (Some(0), Some(0), f64::NEG_INFINITY)
    );

    // breaking ties: within 0.2 of the best, the higher priority wins
    let lk = matrix(&[
        &[-1.1, -1.0, -1.0],
        &[-1.0, -1.25, -1.0],
        &[-1.15, -9.0, -3.0],
    ]);
    let ties = lk.best_alleles_breaking_ties_ref();
    assert_eq!(
        ties.iter().map(|b| b.allele).collect::<Vec<_>>(),
        [Some(0), Some(0), Some(0)]
    );
    // read 0: the reference (priority 1) is within 0.2 of allele 1 and takes over
    assert_eq!(
        (ties[0].likelihood, ties[0].second_best_allele),
        (-1.1, Some(1))
    );
    assert!(!ties[0].is_informative());
    // read 1: allele 1 is 0.25 below the reference: informative, priorities not consulted
    assert_eq!(
        (ties[1].second_best_allele, ties[1].confidence),
        (Some(1), 0.25)
    );
    assert!(ties[1].is_informative());
    // a custom priority: allele 2 first where it is within 0.2 of the best
    let ties = lk.best_alleles_breaking_ties(|i, _| if i == 2 { 5.0 } else { 0.0 });
    assert_eq!(
        ties.iter().map(|b| b.allele).collect::<Vec<_>>(),
        [Some(2), Some(0), Some(0)]
    );
}

#[test]
fn marginalisation_takes_the_maximum() {
    let ninf = f64::NEG_INFINITY;
    let lk = matrix(&[
        &[-1.0, -5.0, f64::NAN, -0.0],
        &[-2.0, -3.0, -1.0, 0.0],
        &[-4.0, -4.0, -2.0, -1.0],
    ]);
    let ref_a = TestAllele("A", true);
    let alt_c = TestAllele("C", false);
    let alt_t = TestAllele("T", false);
    let m = lk
        .marginalize(&[
            (alt_c.clone(), vec![2, 1, 2]),
            (ref_a.clone(), vec![0]),
            (alt_t.clone(), vec![]),
        ])
        .unwrap();
    assert_eq!(m.alleles, vec![alt_c, ref_a, alt_t]);
    assert_eq!(m.reference_index, Some(1));
    assert_eq!(names(&m.evidence), ["r0", "r1", "r2", "r3"]);
    assert_eq!(m.values[0], vec![-2.0, -3.0, -1.0, 0.0]);
    // NaN propagates (Math.max); −0.0 is the reference's own value
    assert!(m.values[1][2].is_nan());
    assert_eq!(m.values[1][3].to_bits(), (-0.0f64).to_bits());
    // no haplotype mapped: −Infinity
    assert_eq!(m.values[2], vec![ninf; 4]);
    // max(−0.0, 0.0) is 0.0 in either order
    let m = lk
        .marginalize(&[(TestAllele("X", false), vec![1, 0])])
        .unwrap();
    assert_eq!(m.values[0][3].to_bits(), 0.0f64.to_bits());
    // an unknown old allele
    assert!(matches!(
        lk.marginalize(&[(TestAllele("X", false), vec![3])]),
        Err(HcError::Likelihoods(_))
    ));
    // the evidence is a copy
    let mut m = lk
        .marginalize(&[(TestAllele("X", true), vec![0, 1, 2])])
        .unwrap();
    m.retain_evidence(|r| r.name != b"r0");
    assert_eq!(lk.evidence.len(), 4);
    assert_eq!(names(&m.evidence), ["r1", "r2", "r3"]);
    let bits: Vec<String> = m.values[0].iter().map(|&v| hex(v)).collect();
    assert_eq!(bits, [hex(-3.0), hex(f64::NAN), hex(0.0)]);
}

#[test]
fn filtered_evidence_is_shared_as_gatk_shares_it() {
    // haplotype likelihoods with three poorly modelled reads
    let mut hap = matrix(&[
        &[-1.0, -20.0, -1.0, -30.0, -40.0, -2.0],
        &[-2.0, -21.0, -1.5, -31.0, -41.0, -2.0],
    ]);
    hap.filter_poorly_modeled_evidence(|_| -8.0).unwrap();
    assert_eq!(names(&hap.filtered_evidence()), ["r1", "r3", "r4"]);
    assert_eq!(names(&hap.evidence), ["r0", "r2", "r5"]);

    // event 1: marginalize, then retainEvidence drops r1 and r2 — the filtered evidence of the
    // haplotype likelihoods loses r1 too
    let mut e1 = hap
        .marginalize(&[
            (TestAllele("A", true), vec![0]),
            (TestAllele("C", false), vec![1]),
        ])
        .unwrap();
    assert!(e1.shares_filtered_evidence_with(&hap));
    e1.retain_evidence(|r| r.name != b"r1" && r.name != b"r2");
    assert_eq!(names(&e1.evidence), ["r0", "r5"]);
    assert_eq!(names(&e1.filtered_evidence()), ["r3", "r4"]);
    assert_eq!(names(&hap.evidence), ["r0", "r2", "r5"]);
    assert_eq!(names(&hap.filtered_evidence()), ["r3", "r4"]);

    // event 2 starts from what event 1 left
    let mut e2 = hap
        .marginalize(&[(TestAllele("A", true), vec![0, 1])])
        .unwrap();
    assert_eq!(names(&e2.filtered_evidence()), ["r3", "r4"]);
    e2.retain_evidence(|r| r.name != b"r4");
    assert_eq!(names(&hap.filtered_evidence()), ["r3"]);
    assert_eq!(names(&e1.filtered_evidence()), ["r3"]);

    // filtering on a marginalised collection appends to the shared list
    e2.filter_poorly_modeled_evidence(|r| if r.name == b"r5" { 0.0 } else { -8.0 })
        .unwrap();
    assert_eq!(names(&hap.filtered_evidence()), ["r3", "r5"]);
    assert_eq!(names(&hap.evidence), ["r0", "r2", "r5"]);

    // a new collection has its own list
    let fresh = matrix(&[&[-1.0]]);
    assert!(!fresh.shares_filtered_evidence_with(&hap));
    assert_eq!(fresh.filtered_evidence_count(), 0);
}

#[test]
fn adding_and_changing_evidence() {
    let mut lk = matrix(&[&[-1.0, -2.0], &[-3.0, -4.0]]);
    let mut extra: Vec<Arc<HcRead>> = reads(4).into_iter().map(Arc::new).collect();
    extra.remove(0); // r1 (already present), r2, r3
    extra.push(extra[1].clone()); // r2 again
    lk.add_evidence(&extra, 0.0);
    assert_eq!(names(&lk.evidence), ["r0", "r1", "r2", "r3"]);
    assert_eq!(
        lk.values,
        vec![vec![-1.0, -2.0, 0.0, 0.0], vec![-3.0, -4.0, 0.0, 0.0]]
    );
    lk.add_evidence(&[], -7.0);
    assert_eq!(lk.evidence_count(), 4);
    let r9 = Arc::new(named(read(b"ACGTACGTAC", &[30; 10], 60), "r9"));
    lk.add_evidence(std::slice::from_ref(&r9), -7.0);
    assert_eq!(lk.values[1], vec![-3.0, -4.0, 0.0, 0.0, -7.0]);

    // changeEvidence: same likelihoods, new reads
    let replaced: Vec<Arc<HcRead>> = lk
        .evidence
        .iter()
        .map(|r| {
            let mut r = (**r).clone();
            r.start += 100;
            Arc::new(r)
        })
        .collect();
    lk.change_evidence(replaced).unwrap();
    assert!(lk.evidence.iter().all(|r| r.start == 101));
    assert_eq!(lk.values[0], vec![-1.0, -2.0, 0.0, 0.0, -7.0]);
    assert!(lk
        .change_evidence(reads(2).into_iter().map(Arc::new).collect())
        .is_err());
}

#[test]
fn adding_many_reads_keeps_first_occurrence_order() {
    // 10,000 reads present; 20,000 added: every present read again (as the same shared read or
    // an equal copy) interleaved with 10,000 new ones, the new ones each twice
    let present: Vec<Arc<HcRead>> = (0..10_000)
        .map(|i| Arc::new(named(read(b"ACGTACGTAC", &[30; 10], 60), &format!("p{i}"))))
        .collect();
    let mut lk = AlleleLikelihoods::new(vec![0usize, 1], Some(0), present.clone());
    for r in 0..present.len() {
        lk.set(0, r, -1.0);
    }
    let fresh: Vec<Arc<HcRead>> = (0..5_000)
        .map(|i| Arc::new(named(read(b"ACGTACGTAC", &[30; 10], 60), &format!("n{i}"))))
        .collect();
    let mut added: Vec<Arc<HcRead>> = Vec::with_capacity(20_000);
    for i in 0..5_000 {
        added.push(Arc::clone(&fresh[i]));
        added.push(if i % 2 == 0 {
            Arc::clone(&present[2 * i])
        } else {
            Arc::new((*present[2 * i]).clone())
        });
        added.push(Arc::new((*fresh[i]).clone()));
        added.push(Arc::clone(&present[2 * i + 1]));
    }
    assert_eq!(added.len(), 20_000);
    lk.add_evidence(&added, -3.0);
    assert_eq!(lk.evidence_count(), 15_000);
    for (r, e) in lk.evidence.iter().enumerate() {
        if r < 10_000 {
            assert!(Arc::ptr_eq(e, &present[r]), "existing read {r} kept");
            assert_eq!(lk.get(0, r), -1.0);
        } else {
            // the first occurrence of each new read
            assert!(Arc::ptr_eq(e, &fresh[r - 10_000]), "new read {r}");
            assert_eq!((lk.get(0, r), lk.get(1, r)), (-3.0, -3.0));
        }
    }
    assert_eq!(lk.values[1].len(), 15_000);
}

#[test]
fn copies_of_a_collection_share_its_reads() {
    let mut lk = matrix(&[&[-1.0, -2.0, -30.0], &[-3.0, -4.0, -31.0]]);
    lk.filter_poorly_modeled_evidence(|_| -8.0).unwrap();
    let copy = lk.clone();
    assert_eq!(copy.evidence_count(), 2);
    for (a, b) in lk.evidence.iter().zip(&copy.evidence) {
        assert!(Arc::ptr_eq(a, b));
    }
    assert_eq!(copy.values, lk.values);
    // a clone has its own filtered list, holding the same reads
    assert!(!copy.shares_filtered_evidence_with(&lk));
    assert!(Arc::ptr_eq(
        &copy.filtered_evidence()[0],
        &lk.filtered_evidence()[0]
    ));
    // a marginalisation shares the reads too, and can carry other evidence
    let m = lk
        .marginalize(&[(TestAllele("A", true), vec![0, 1])])
        .unwrap();
    assert!(Arc::ptr_eq(&m.evidence[1], &lk.evidence[1]));
    let other: Vec<Arc<HcRead>> = reads(2).into_iter().map(Arc::new).collect();
    let m = lk
        .marginalize_with_evidence(&[(TestAllele("A", true), vec![1])], &other)
        .unwrap();
    assert!(Arc::ptr_eq(&m.evidence[0], &other[0]));
    assert_eq!(m.values, vec![vec![-3.0, -4.0]]);
    assert!(m.shares_filtered_evidence_with(&lk));
    assert!(lk
        .marginalize_with_evidence(&[(TestAllele("A", true), vec![1])], &other[..1])
        .is_err());
}

// ---- the engine on hand cases --------------------------------------------------------------

#[test]
fn engine_hand_cases() {
    let ref_hap = Haplotype::new(b"ACGTACGTTGCATGCAACGTCCATGGTACA", true);
    let alt_hap = Haplotype::new(b"ACGTACGTTGCATGAAACGTGCATGGTACA", false);
    let haps = vec![alt_hap, ref_hap];
    let mut r_ref = read(b"GTACGTTGCATGCAACGTCC", &[30; 20], 60);
    r_ref.name = b"ref".to_vec();
    let mut r_alt = read(b"GTACGTTGCATGAAACGTGC", &[30; 20], 60);
    r_alt.name = b"alt".to_vec();
    // a read matching neither: below −4 everywhere (20 bases: one error allowed)
    let mut r_bad = read(b"TTTTTTTTTTTTTTTTTTTT", &[30; 20], 60);
    r_bad.name = b"bad".to_vec();
    let lk = compute_read_likelihoods(&haps, &[r_ref, r_alt, r_bad].map(Arc::new)).unwrap();
    assert_eq!(lk.alleles, vec![0, 1]);
    assert_eq!(lk.reference_index, Some(1));
    assert_eq!(names(&lk.evidence), ["ref", "alt"]);
    assert_eq!(names(&lk.filtered_evidence()), ["bad"]);
    assert_eq!(lk.best_allele(0).allele, Some(1));
    assert_eq!(lk.best_allele(1).allele, Some(0));
    // the mismatch costs more than 4.5: the worse value is floored at best − 4.5
    for r in 0..2 {
        let best = lk.best_allele(r).likelihood;
        let worst = rgatk_java::jmath::min(lk.get(0, r), lk.get(1, r));
        assert_eq!(worst, best + -4.5);
    }
    // the same values as the PairHMM on the processed read
    let mut hmm = rgatk_hc::pairhmm::PairHmm::new();
    let p = modify_read_qualities(&lk.evidence[1]).unwrap();
    let direct = hmm
        .compute_read_likelihood_given_haplotype_log10(
            &haps[0].bases,
            &p.bases,
            &p.quals,
            &p.ins_gop,
            &p.del_gop,
            &p.gcp,
        )
        .unwrap();
    assert_eq!(lk.get(0, 1).to_bits(), direct.to_bits());

    // no reads: an empty collection
    let lk = compute_read_likelihoods(&haps, &[]).unwrap();
    assert_eq!(lk.evidence_count(), 0);
    assert_eq!(lk.values, vec![Vec::<f64>::new(), Vec::new()]);
}
