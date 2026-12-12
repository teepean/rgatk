//! The default HaplotypeCaller annotations against GATK 4.6.2.0
//! (`scripts/oracle/hc-annotation-fixtures.jsh`, GATK's real `VariantAnnotatorEngine` with every
//! `StandardAnnotation` + `StandardHCAnnotation`):
//!
//! - 20,000 generated called sites with their annotation likelihoods (twin generator below, on
//!   `java.util.Random` = [`JavaRandom`]), annotated in order with one run generator
//!   (`annotation_syn_values.tsv` explicit for 500, `annotation_syn_digests.tsv` per 1,000, in
//!   total, and the generator state after the run);
//! - `MannWhitneyU` (exact and normal branches), `FisherStrand`/`StrandOddsRatio` tables,
//!   `ExcessHet.calculateEH` and `QualByDepth.fixTooHighQD` on their own;
//! - hand cases (`annotation_hand.tsv`: specs and GATK's outputs) for the printing edge cases;
//! - the `-ERC GVCF` annotation set (`annotation_gvcf_*.tsv`: the engine of
//!   `HaplotypeCallerEngine.filterReferenceConfidenceAnnotations` with `useRaw`): the first 6,000
//!   generated sites with `<NON_REF>` appended, and 1,000 generated regions genotyped in GVCF mode;
//! - end to end: the first 2,000 generated regions of `tests/common/asmgen.rs` through the region
//!   stage (the pipeline of `tests/calling.rs`, then [`finish_events`]) and
//!   [`OutputStage::emit_region`] with the default annotations, one run generator shared by both
//!   ploidies.

mod common;

use std::sync::Arc;

use common::asmgen::{build_read, gen_cases, header, write_fasta, N_CASES};
use common::{fixture, Fnv64};
use rgatk_hc::annotate::{self, excess_het, qual_by_depth, rank_sum, strand_bias};
use rgatk_hc::call_region::{finish_events, AnnotationOptions};
use rgatk_hc::calling::CallingMode;
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::clipping::{set_deletion_base_qualities, set_insertion_base_qualities};
use rgatk_hc::genotype_counts::genotype_count;
use rgatk_hc::genotyping::genotype_region_events_in_order;
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::output_stage::OutputStage;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_likelihood_engine::compute_read_likelihoods;
use rgatk_hc::realign::realign_reads_to_best_haplotype;
use rgatk_hc::region_assembly::assemble_region;
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::{AssemblyRegion, HcRead};
use rgatk_java::jformat::format_fixed;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn hex64(v: u64) -> String {
    format!("{v:016x}")
}

fn bits(d: f64) -> String {
    hex64(common::java_bits(d))
}

fn join<T: ToString>(v: &[T], sep: &str) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(sep)
}

fn typed(v: &InfoValue) -> String {
    match v {
        InfoValue::Str(s) => format!("s{s}"),
        InfoValue::Int(i) => format!("i{i}"),
        InfoValue::Double(d) => format!("d{}", bits(*d)),
        InfoValue::IntList(l) => format!("I{}", join(l, ",")),
        InfoValue::DoubleList(l) => format!(
            "D{}",
            l.iter().map(|&d| bits(d)).collect::<Vec<_>>().join(",")
        ),
        other => panic!("info value {other:?}"),
    }
}

/// The jsh's `annText`.
fn ann_text(vc: &VariantContext) -> String {
    let info = if vc.info.is_empty() {
        "-".to_string()
    } else {
        vc.info
            .iter()
            .map(|(k, v)| format!("{k}={}", typed(v)))
            .collect::<Vec<_>>()
            .join(";")
    };
    let g = vc.genotype.as_ref().unwrap();
    let gt = g
        .alleles
        .iter()
        .map(|a| a.map_or(".".to_string(), |i| i.to_string()))
        .collect::<Vec<_>>()
        .join("/");
    let opt = |v: Option<String>| v.unwrap_or_else(|| "-".to_string());
    format!(
        "{info} | {gt} {} {} {} {}",
        opt(g.ad.as_ref().map(|a| join(a, ","))),
        opt(g.dp.map(|d| d.to_string())),
        opt(g.gq.map(|q| q.to_string())),
        opt(g.pl.as_ref().map(|p| join(p, ",")))
    )
}

/// The jsh's `gvcfAnnText`: [`ann_text`] and the genotype's SB.
fn gvcf_ann_text(vc: &VariantContext) -> String {
    let sb = vc
        .genotype
        .as_ref()
        .unwrap()
        .sb
        .as_ref()
        .map_or("-".to_string(), |v| format!("I{}", join(v, ",")));
    format!("{} SB {sb}", ann_text(vc))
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

/// Compares `texts` with an explicit-rows fixture and a digests fixture (`chunk <from> <fnv>`
/// lines, `total <n> <fnv>`); returns the digests fixture's other lines.
fn check_texts(
    texts: &[String],
    explicit: &str,
    n_explicit: usize,
    digests: &str,
    chunk: usize,
) -> Vec<Vec<String>> {
    let mut seen = 0;
    for line in fixture(explicit).lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        let i: usize = f[1].parse().unwrap();
        first_difference(f[1], f[2], &texts[i], ' ');
        seen += 1;
    }
    assert_eq!(seen, n_explicit);
    let mut chunks = 0;
    let mut rest = Vec::new();
    for line in fixture(digests).lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "chunk" => {
                let from: usize = f[1].parse().unwrap();
                let mut d = Fnv64::new();
                for t in &texts[from..from + chunk] {
                    d.bytes(t.as_bytes());
                    d.bytes(b"\n");
                }
                if hex64(d.finish()) != f[2] {
                    let bad = (from..from + chunk)
                        .find(|&i| i >= n_explicit)
                        .unwrap_or(from);
                    panic!("chunk from {from} differs (first non-explicit case {bad})");
                }
                chunks += 1;
            }
            "total" => {
                assert_eq!(f[1].parse::<usize>().unwrap(), texts.len());
                let mut total = Fnv64::new();
                for t in texts {
                    total.bytes(t.as_bytes());
                    total.bytes(b"\n");
                }
                assert_eq!(hex64(total.finish()), f[2], "total digest");
            }
            _ => rest.push(f.iter().map(|s| s.to_string()).collect()),
        }
    }
    assert_eq!(chunks, texts.len() / chunk);
    rest
}

// ---- the twin generator (java.util.Random) -------------------------------------------------------

const BASES: &[u8] = b"ACGT";

fn nib(r: &mut JavaRandom, bound: i32) -> i32 {
    r.next_int_bounded(bound)
}

fn rand_bases(r: &mut JavaRandom, n: i32) -> Vec<u8> {
    (0..n).map(|_| BASES[nib(r, 4) as usize]).collect()
}

/// A read as `ArtificialReadUtils.createArtificialRead(header, name, 0, start, bases, quals,
/// cigar)` with `setMappingQuality` and `setIsReverseStrand`.
fn artificial_read(
    name: &str,
    start: i32,
    cigar: &str,
    bases: Vec<u8>,
    quals: Vec<u8>,
    mapq: u8,
    reverse: bool,
) -> HcRead {
    let cigar = parse_cigar(cigar).unwrap();
    let end = start + reference_length(&cigar) - 1;
    HcRead {
        name: name.as_bytes().to_vec(),
        flags: if reverse { 0x10 } else { 0 },
        contig: 0,
        start,
        end,
        cigar,
        bases,
        quals,
        mapq,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: Default::default(),
    }
}

struct Case {
    vc: VariantContext,
    lk: AlleleLikelihoods<Allele>,
    ploidy: usize,
}

#[allow(clippy::too_many_arguments)] // the jsh's constructor arguments, in its order
fn make_case(
    ploidy: usize,
    start: i32,
    alleles: Vec<Allele>,
    call: Vec<Allele>,
    gt: Vec<Option<usize>>,
    pl: Vec<i32>,
    gq: i32,
    log10: f64,
    reads: Vec<HcRead>,
    rows: Vec<Vec<f64>>,
) -> Case {
    let end = start + alleles[0].length() as i32 - 1;
    let mut lk = AlleleLikelihoods::with_alleles(alleles, reads);
    for (r, row) in rows.iter().enumerate() {
        for (a, &v) in row.iter().enumerate() {
            lk.set(a, r, v);
        }
    }
    let mut vc = VariantContext::new(0, start, end, call).unwrap();
    vc.genotype = Some(Genotype {
        alleles: gt,
        pl: Some(pl),
        ad: None,
        dp: None,
        gq: Some(gq),
        ..Default::default()
    });
    // htsjdk getPhredScaledQual of log10PError
    vc.qual = Some(log10 * -10.0 + 0.0);
    Case { vc, lk, ploidy }
}

/// The twin of the jsh's `genSyn(i)`.
fn gen_syn(i: usize) -> Case {
    let r = &mut JavaRandom::new(1_000_003i64 * i as i64 + 77);
    let ploidy = if nib(r, 4) == 0 { 1 } else { 2 };
    let start = 1000 + nib(r, 50);
    let ref_len = 1 + nib(r, 3);
    let mut al = vec![Allele::create(&rand_bases(r, ref_len), true).unwrap()];
    let n_alts = 1 + nib(r, 4);
    let mut star = false;
    while al.len() < n_alts as usize + 1 {
        let a = if !star && nib(r, 8) == 0 {
            star = true;
            Allele::span_del()
        } else {
            let n = 1 + nib(r, 4);
            Allele::create(&rand_bases(r, n), false).unwrap()
        };
        if !al.iter().any(|b| b.equals_ignore_ref_state(&a)) {
            al.push(a);
        }
    }
    let mut call = vec![al[0].clone()];
    for a in al.iter().skip(1) {
        if nib(r, 4) != 0 {
            call.push(a.clone());
        }
    }
    if call.len() == 1 {
        call.push(al[1 + nib(r, n_alts) as usize].clone());
    }
    let nc = call.len();
    let no_call = nib(r, 20) == 0;
    let mut gt: Vec<i32> = (0..ploidy)
        .map(|_| if no_call { -1 } else { nib(r, nc as i32) })
        .collect();
    gt.sort_unstable();
    let gt: Vec<Option<usize>> = gt.iter().map(|&g| (g >= 0).then_some(g as usize)).collect();
    let g = genotype_count(ploidy, nc).unwrap();
    let mut pl: Vec<i32> = (0..g)
        .map(|_| {
            if nib(r, 3) == 0 {
                nib(r, 10)
            } else {
                nib(r, 500)
            }
        })
        .collect();
    pl[nib(r, g as i32) as usize] = 0;
    let gq = nib(r, 100);
    let phred = if nib(r, 3) == 0 {
        30.0 + r.next_double() * 100.0
    } else {
        30.0 + r.next_double() * 3000.0
    };
    let log10 = phred / -10.0;

    let mode = nib(r, 4);
    let n = match mode {
        0 => nib(r, 10),
        1 => nib(r, 26),
        2 => nib(r, 61),
        _ => nib(r, 3),
    };
    let nf = if nib(r, 4) == 0 { 1 + nib(r, 3) } else { 0 };
    let vc_end = start + ref_len - 1;
    let n_a = al.len();
    let mut reads = Vec::new();
    let mut rows = Vec::new();
    for j in 0..n + nf {
        let filtered = j >= n;
        let len = 10 + nib(r, 60);
        let lead_h = if nib(r, 8) == 0 { 1 + nib(r, 5) } else { 0 };
        let mut lead_s = if nib(r, 5) == 0 { 1 + nib(r, 8) } else { 0 };
        let mut trail_s = if nib(r, 5) == 0 { 1 + nib(r, 8) } else { 0 };
        let trail_h = if nib(r, 8) == 0 { 1 + nib(r, 5) } else { 0 };
        let mut core = len - lead_s - trail_s;
        if core < 1 {
            lead_s = 0;
            trail_s = 0;
            core = len;
        }
        let shape = nib(r, 12);
        let mut cig = String::new();
        if lead_h > 0 {
            cig.push_str(&format!("{lead_h}H"));
        }
        if lead_s > 0 {
            cig.push_str(&format!("{lead_s}S"));
        }
        if shape < 4 && core >= 5 {
            let k = 1 + nib(r, 3);
            let m1 = 1 + nib(r, core - k - 1);
            cig.push_str(&format!("{m1}M{k}I{}M", core - k - m1));
        } else if shape < 8 && core >= 2 {
            let d = 1 + nib(r, 3);
            let m1 = 1 + nib(r, core - 1);
            cig.push_str(&format!("{m1}M{d}D{}M", core - m1));
        } else if shape == 8 && core >= 3 {
            let k = 1 + nib(r, 2);
            cig.push_str(&format!("{k}I{}M", core - k));
        } else {
            cig.push_str(&format!("{core}M"));
        }
        if trail_s > 0 {
            cig.push_str(&format!("{trail_s}S"));
        }
        if trail_h > 0 {
            cig.push_str(&format!("{trail_h}H"));
        }
        let sp = nib(r, 6);
        let mut rs = if shape == 8 && sp < 3 {
            vc_end + 1
        } else if sp == 0 {
            start + nib(r, 80) - 60
        } else {
            let back = nib(r, len);
            start - back + nib(r, 3)
        };
        if rs < 1 {
            rs = 1;
        }
        let bases = rand_bases(r, len);
        let quals: Vec<u8> = (0..len)
            .map(|_| {
                if nib(r, 4) == 0 {
                    30
                } else {
                    (2 + nib(r, 40)) as u8
                }
            })
            .collect();
        let mq = if filtered {
            nib(r, 20)
        } else {
            match nib(r, 10) {
                0 => 0,
                1 => 255,
                2 => 60,
                _ => 20 + nib(r, 41),
            }
        };
        let rev = r.next_boolean();
        reads.push(artificial_read(
            &format!("r{j}"),
            rs,
            &cig,
            bases,
            quals,
            mq as u8,
            rev,
        ));
        let mut v = vec![0.0; n_a];
        if !filtered {
            match nib(r, 6) {
                0 => {
                    let x = -r.next_double() * 5.0;
                    v.fill(x);
                }
                1 => {
                    let best = nib(r, n_a as i32) as usize;
                    let base = -r.next_double() * 3.0;
                    for (a, x) in v.iter_mut().enumerate() {
                        *x = if a == best {
                            base
                        } else {
                            base - (0.5 + r.next_double() * 5.0)
                        };
                    }
                }
                2 => {
                    let base = -r.next_double() * 3.0;
                    for x in v.iter_mut() {
                        *x = base - r.next_double() * 0.3;
                    }
                }
                3 => {
                    for x in v.iter_mut() {
                        *x = if nib(r, 3) == 0 {
                            f64::NEG_INFINITY
                        } else {
                            -r.next_double() * 10.0
                        };
                    }
                }
                _ => {
                    for x in v.iter_mut() {
                        *x = -r.next_double() * 10.0;
                    }
                }
            }
        }
        rows.push(v);
    }
    make_case(ploidy, start, al, call, gt, pl, gq, log10, reads, rows)
}

fn annotate_text(c: Case, rng: &mut JavaRandom) -> String {
    match annotate::annotate(c.vc, &c.lk, rng, c.ploidy) {
        Ok(vc) => ann_text(&vc),
        Err(e) => format!("EXC {e}"),
    }
}

const N_SYN: usize = 20_000;

#[test]
fn synthetic_cases_match_gatk() {
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let texts: Vec<String> = (0..N_SYN)
        .map(|i| annotate_text(gen_syn(i), &mut rng))
        .collect();
    let rest = check_texts(
        &texts,
        "annotation_syn_values.tsv",
        500,
        "annotation_syn_digests.tsv",
        1000,
    );
    // the run generator after the last case (QD drew exactly as often as GATK's)
    assert_eq!(rest.len(), 1);
    assert_eq!(rest[0][0], "rng");
    assert_eq!(hex64(rng.next_long() as u64), rest[0][2]);

    // GATK's counts printed by the jsh: 13,713 with QD, 15,796 FS=0.000, 2 rank sums -0.000,
    // 10,971 without ReadPosRankSum, 1,027 no-calls, no exceptions
    let count = |p: &dyn Fn(&String) -> bool| texts.iter().filter(|t| p(t)).count();
    assert_eq!(count(&|t| t.contains("QD=")), 13_713);
    assert_eq!(count(&|t| t.contains("FS=s0.000;")), 15_796);
    assert_eq!(count(&|t| t.contains("RankSum=s-0.000")), 2);
    assert_eq!(count(&|t| !t.contains("ReadPosRankSum=")), 10_971);
    assert_eq!(count(&|t| t.contains("| .")), 1_027);
    assert_eq!(count(&|t| t.starts_with("EXC")), 0);
}

/// The jsh's `gvcfSynText(i)`: the case with `<NON_REF>` appended to the call and the likelihoods
/// (the PLs gain the genotypes with it), through [`annotate::annotate_gvcf`].
fn gvcf_syn_text(i: usize) -> String {
    let mut c = gen_syn(i);
    c.lk.add_non_reference_allele(Allele::non_ref()).unwrap();
    c.vc.alleles.push(Allele::non_ref());
    let g = c.vc.genotype.as_mut().unwrap();
    let mut pl = g.pl.take().unwrap();
    let n = genotype_count(g.alleles.len(), c.vc.alleles.len()).unwrap();
    for k in pl.len()..n {
        pl.push(100 + 7 * k as i32);
    }
    g.pl = Some(pl);
    match annotate::annotate_gvcf(c.vc, &c.lk, c.ploidy) {
        Ok(vc) => gvcf_ann_text(&vc),
        Err(e) => format!("EXC {e}"),
    }
}

const N_GVCF_SYN: usize = 6000;

#[test]
fn gvcf_synthetic_cases_match_gatk() {
    let texts: Vec<String> = (0..N_GVCF_SYN).map(gvcf_syn_text).collect();
    let rest = check_texts(
        &texts,
        "annotation_gvcf_values.tsv",
        300,
        "annotation_gvcf_digests.tsv",
        1000,
    );
    assert!(rest.is_empty());

    // GATK's counts printed by the jsh: 5,438 with RAW_MQandDP, 5,710 with SB, no exceptions
    let count = |p: &dyn Fn(&String) -> bool| texts.iter().filter(|t| p(t)).count();
    assert_eq!(count(&|t| t.contains("RAW_MQandDP=")), 5_438);
    assert_eq!(count(&|t| !t.ends_with(" SB -")), 5_710);
    assert_eq!(count(&|t| t.starts_with("EXC")), 0);
    // none of the VCF-mode annotations the GVCF set drops, and no MQ
    for key in ["AC=", "AF=", "AN=", "FS=", "SOR=", "QD=", ";MQ=", "|MQ="] {
        assert_eq!(count(&|t| t.contains(key)), 0, "{key}");
    }
}

// ---- statistics on their own -------------------------------------------------------------------

fn mwu_length(r: &mut JavaRandom) -> i32 {
    let mode = nib(r, 20);
    if mode < 8 {
        nib(r, 10)
    } else if mode < 14 {
        nib(r, 25)
    } else if mode < 19 {
        10 + nib(r, 200)
    } else {
        2000 + nib(r, 3000)
    }
}

#[test]
fn mann_whitney_u_matches_gatk() {
    let mut texts = Vec::new();
    for i in 0..5000i64 {
        let r = &mut JavaRandom::new(31 * i + 5);
        let n1 = mwu_length(r);
        let n2 = mwu_length(r);
        let range = 1 + nib(r, 60);
        let s1: Vec<f64> = (0..n1).map(|_| nib(r, range) as f64).collect();
        let s2: Vec<f64> = (0..n2).map(|_| nib(r, range) as f64).collect();
        let res = rank_sum::mann_whitney_u(&s1, &s2).unwrap();
        texts.push(format!(
            "{n1} {n2} {} {} {} {}",
            bits(res.u),
            bits(res.z),
            bits(res.p),
            if res.z.is_nan() {
                "-".to_string()
            } else {
                format_fixed(res.z, 3)
            }
        ));
    }
    check_explicit_and_total(&texts, "annotation_mwu.tsv", 300);
}

/// A fixture of explicit rows `<kind> <i> <text>` and one `total <n> <fnv>` line.
fn check_explicit_and_total(texts: &[String], name: &str, n_explicit: usize) {
    let mut seen = 0;
    let mut total_seen = false;
    for line in fixture(name).lines() {
        let f: Vec<&str> = line.splitn(3, '\t').collect();
        if f[0] == "total" {
            assert_eq!(f[1].parse::<usize>().unwrap(), texts.len());
            let mut total = Fnv64::new();
            for t in texts {
                total.bytes(t.as_bytes());
                total.bytes(b"\n");
            }
            assert_eq!(hex64(total.finish()), f[2], "{name} total digest");
            total_seen = true;
        } else {
            let i: usize = f[1].parse().unwrap();
            first_difference(f[1], f[2], &texts[i], ' ');
            seen += 1;
        }
    }
    assert_eq!(seen, n_explicit);
    assert!(total_seen);
}

#[test]
fn strand_tables_match_gatk() {
    let mut texts = Vec::new();
    for i in 0..5000i64 {
        let r = &mut JavaRandom::new(77 * i + 3);
        let mode = nib(r, 4);
        let mut c = [0i32; 4];
        match mode {
            0 => c.iter_mut().for_each(|x| *x = nib(r, 6)),
            1 => c.iter_mut().for_each(|x| *x = nib(r, 120)),
            2 => {
                let target = 395 + nib(r, 11);
                c[0] = nib(r, target + 1);
                c[1] = nib(r, target - c[0] + 1);
                c[2] = nib(r, target - c[0] - c[1] + 1);
                c[3] = target - c[0] - c[1] - c[2];
            }
            _ => c.iter_mut().for_each(|x| *x = nib(r, 2000)),
        }
        let t = [[c[0], c[1]], [c[2], c[3]]];
        let p = strand_bias::p_value_for_contingency_table(&t).unwrap();
        let fs = strand_bias::fisher_strand_value(p).unwrap();
        let sor = strand_bias::calculate_sor(&t);
        texts.push(format!(
            "{},{},{},{} {} {fs} {} {}",
            c[0],
            c[1],
            c[2],
            c[3],
            bits(p),
            bits(sor),
            strand_bias::sor_value(sor)
        ));
    }
    check_explicit_and_total(&texts, "annotation_tables.tsv", 300);
}

#[test]
fn excess_het_matches_gatk() {
    let mut n = 0;
    for line in fixture("annotation_excesshet.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let c: Vec<f64> = f[..3].iter().map(|s| s.parse().unwrap()).collect();
        let (samples, v) = excess_het::calculate_eh(c[0], c[1], c[2], 1).unwrap();
        assert_eq!(samples, 1);
        assert_eq!(bits(v), f[3], "{line}");
        assert_eq!(format_fixed(v, 4), f[4], "{line}");
        n += 1;
    }
    assert_eq!(n, 9 * 9 * 9 + 5);
}

#[test]
fn qd_fix_up_matches_gatk() {
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut draws = 0;
    for line in fixture("annotation_qd.tsv").lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let q = common::f64_hex(f[0]);
        let before = rng.clone();
        let v = qual_by_depth::fix_too_high_qd(q, &mut rng);
        if rng != before {
            draws += 1;
        }
        assert_eq!(bits(v), f[1], "{line}");
        assert_eq!(format_fixed(v, 2), f[2], "{line}");
    }
    // 35, nextUp(35), 35, 1e300, 100, 36, +inf, NaN, 35, 35 draw; nextDown(35), 34.995, 0, 34,
    // 12.345 do not
    assert_eq!(draws, 10);
}

// ---- hand cases -----------------------------------------------------------------------------------

/// An allele from its `toString` text (`ACG*` = reference `ACG`, `*` = the spanning deletion).
fn parse_allele(s: &str) -> Allele {
    if s == "*" {
        Allele::span_del()
    } else if let Some(b) = s.strip_suffix('*') {
        Allele::create(b.as_bytes(), true).unwrap()
    } else {
        Allele::create(s.as_bytes(), false).unwrap()
    }
}

fn parse_value(s: &str) -> f64 {
    match s {
        "-Infinity" => f64::NEG_INFINITY,
        _ => s.parse().unwrap(),
    }
}

/// The jsh's `handSyn(spec)`.
fn hand_case(spec: &str) -> Case {
    let f: Vec<&str> = spec.split('|').collect();
    let ploidy: usize = f[0].parse().unwrap();
    let start: i32 = f[1].parse().unwrap();
    let al: Vec<Allele> = f[2].split(',').map(parse_allele).collect();
    let call: Vec<Allele> = f[3].split(',').map(parse_allele).collect();
    let gt: Vec<Option<usize>> = f[4]
        .split('/')
        .map(|s| (s != ".").then(|| s.parse().unwrap()))
        .collect();
    assert_eq!(gt.len(), ploidy);
    let pl: Vec<i32> = f[5].split(',').map(|s| s.parse().unwrap()).collect();
    let gq: i32 = f[6].parse().unwrap();
    let log10 = f[7].parse::<f64>().unwrap() / -10.0;
    let mut reads = Vec::new();
    let mut rows = Vec::new();
    if !f[8].is_empty() {
        for (j, rd) in f[8].split(';').enumerate() {
            let p: Vec<&str> = rd.split(':').collect();
            let len = parse_cigar(p[1])
                .unwrap()
                .iter()
                .filter(|(op, _)| rgatk_hc::cigar::consumes_read(*op))
                .map(|&(_, n)| n as usize)
                .sum::<usize>();
            let q: u8 = p[4].parse().unwrap();
            reads.push(artificial_read(
                &format!("h{j}"),
                p[0].parse().unwrap(),
                p[1],
                vec![b'A'; len],
                vec![q; len],
                p[2].parse().unwrap(),
                p[3] == "R",
            ));
            rows.push(p[5].split(',').map(parse_value).collect());
        }
    }
    make_case(ploidy, start, al, call, gt, pl, gq, log10, reads, rows)
}

fn hand_texts() -> Vec<(String, String, String)> {
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    fixture("annotation_hand.tsv")
        .lines()
        .map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            (
                f[0].to_string(),
                f[2].to_string(),
                annotate_text(hand_case(f[1]), &mut rng),
            )
        })
        .collect()
}

#[test]
fn hand_cases_match_gatk() {
    let texts = hand_texts();
    assert_eq!(texts.len(), 18);
    for (name, want, got) in &texts {
        first_difference(name, want, got, ';');
    }
}

/// Review focus 5: what GATK prints at the edges (each also inside `hand_cases_match_gatk`).
#[test]
fn hand_case_printing_edges() {
    let texts = hand_texts();
    let get = |name: &str| texts.iter().find(|t| t.0 == name).unwrap().2.clone();
    // FS exactly 0 (p = 1) prints 0.000; SOR of a balanced table is ln 2
    assert!(get("fs_zero").contains("FS=s0.000;"));
    assert!(get("fs_zero").contains("SOR=s0.693"));
    // NaN rank sums are absent
    assert!(!get("ranksum_nan").contains("RankSum"));
    // %.2f rounds Double.toString's digits half up: 30.125 -> 30.13
    assert!(get("qd_half_up").contains("QD=s30.13;"));
    // every MQ 255: 0/0 prints NaN; no usable read for the rank sums
    assert!(get("mq255").contains("MQ=sNaN;"));
    assert!(!get("mq255").contains("RankSum"));
    // a no-call genotype: no AD, DP, AC, AF, AN, QD or ExcessHet
    let nc = get("no_call");
    assert!(nc.ends_with("| ./. - - 0 0,0,0"));
    for k in ["AC=", "AF=", "AN=", "QD=", "ExcessHet="] {
        assert!(!nc.contains(k), "{k}");
    }
    // AF of an alternate nobody carries is the Double 0.0 (formatVCFDouble prints 0.00)
    assert!(get("multi_zero_af").contains("AF=D3fe0000000000000,0000000000000000;"));
    // single-sample ExcessHet in 4.6.2.0 is 0.0000 for a het and a hom-var (not 3.0103), and
    // absent at ploidy 1
    assert!(get("excesshet_het").contains("ExcessHet=s0.0000;"));
    assert!(get("excesshet_homvar").contains("ExcessHet=s0.0000;"));
    assert!(!get("haploid").contains("ExcessHet"));
    // MQ-filtered reads count in INFO DP and MQ only
    assert!(get("filtered").contains("DP=s5;"));
    assert!(get("filtered").ends_with("| 0/1 1,2 3 99 300,0,300"));
    // AD marginalises in HashMap order (C, A*, G here), visible through a NaN likelihood
    assert!(get("nan_order").ends_with("| 0/1 0,1,1 2 99 300,0,300,400,500,600"));
}

// ---- end to end -----------------------------------------------------------------------------------

const N_GENOTYPED: usize = 2000;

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

/// The region stage (as `tests/calling.rs` runs it), then the output stage with the default
/// annotations; `rng` is the run's one generator, lent to the ordered stage for the region.
fn region_text(
    region: &AssemblyRegion,
    ploidy: usize,
    stage: &mut OutputStage,
    rng: &mut JavaRandom,
    gvcf: bool,
) -> String {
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
    let mode = if gvcf {
        CallingMode::Gvcf
    } else {
        CallingMode::Normal
    };
    let calls = match genotype_region_events_in_order(
        t,
        &lk,
        &realigned,
        ra.full_reference_with_padding(),
        ra.padded_reference_loc(),
        ploidy,
        1024,
        mode,
    ) {
        Ok((c, None)) => c,
        Ok((_, Some(e))) | Err(e) => return format!("GEXC {e}"),
    };
    let options = AnnotationOptions {
        gvcf,
        ..Default::default()
    };
    let finals = finish_events(calls, ploidy, options)
        .and_then(|pending| stage.emit_region(pending, ploidy, options, rng));
    let finals = match finals {
        Ok(f) => f,
        Err(e) => return format!("GEXC {e}"),
    };
    let mut text = format!("G {ploidy} F {}", finals.len());
    for f in &finals {
        text.push_str(&format!(
            " ; {} {} {} {} {}",
            f.start,
            f.end,
            join(&f.alleles, ","),
            bits(f.qual.unwrap()),
            if gvcf { gvcf_ann_text(f) } else { ann_text(f) }
        ));
    }
    text
}

#[test]
fn end_to_end_regions_match_gatk() {
    let mut diploid = OutputStage::new();
    let mut haploid = OutputStage::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let texts: Vec<String> = regions()
        .iter()
        .enumerate()
        .map(|(i, r)| {
            if i % 4 == 3 {
                region_text(r, 1, &mut haploid, &mut rng, false)
            } else {
                region_text(r, 2, &mut diploid, &mut rng, false)
            }
        })
        .collect();
    let rest = check_texts(
        &texts,
        "annotation_regions.tsv",
        200,
        "annotation_region_digests.tsv",
        100,
    );
    assert_eq!(rest.len(), 1);
    assert_eq!(rest[0][0], "rng");
    assert_eq!(hex64(rng.next_long() as u64), rest[0][2]);

    // GATK's counts printed by the jsh: 1,401 regions genotyped, 2,046 records
    let genotyped: Vec<&String> = texts.iter().filter(|t| t.starts_with("G ")).collect();
    assert_eq!(genotyped.len(), 1401);
    let records: usize = genotyped
        .iter()
        .map(|t| t.split(' ').nth(3).unwrap().parse::<usize>().unwrap())
        .sum();
    assert_eq!(records, 2046);
}

#[test]
fn gvcf_end_to_end_regions_match_gatk() {
    let mut diploid = OutputStage::new();
    let mut haploid = OutputStage::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let state = rng.clone();
    let texts: Vec<String> = regions()
        .iter()
        .take(1000)
        .enumerate()
        .map(|(i, r)| {
            if i % 4 == 3 {
                region_text(r, 1, &mut haploid, &mut rng, true)
            } else {
                region_text(r, 2, &mut diploid, &mut rng, true)
            }
        })
        .collect();
    let rest = check_texts(
        &texts,
        "annotation_gvcf_regions.tsv",
        150,
        "annotation_gvcf_region_digests.tsv",
        100,
    );
    assert!(rest.is_empty());
    // the GVCF annotation set draws nothing from the run's generator
    assert_eq!(rng, state);

    // GATK's counts printed by the jsh: 702 regions genotyped, 1,392 records
    let genotyped: Vec<&String> = texts.iter().filter(|t| t.starts_with("G ")).collect();
    assert_eq!(genotyped.len(), 702);
    let records: usize = genotyped
        .iter()
        .map(|t| t.split(' ').nth(3).unwrap().parse::<usize>().unwrap())
        .sum();
    assert_eq!(records, 1392);
}
