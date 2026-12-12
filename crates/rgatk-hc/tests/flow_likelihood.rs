//! `rgatk_hc::flow::likelihood`, GATK's `FlowBasedAlignmentLikelihoodEngine`, against GATK
//! 4.6.2.0: `tests/data/flow_likelihood.tsv`, written by `scripts/oracle/hc-flow-fixtures.jsh`
//! (section "engine"), and the error rows of `tests/fixtures/hc/flow_cases.tsv`.
//!
//! - Scores: `haplotypeReadMatching` of section "reads"' reads (`tests/data/flow_reads.tsv`),
//!   aligned and trimmed to a haplotype, against haplotypes built around them (a SNP, a deletion
//!   near the read start, an insertion, a longer homopolymer, a 260-base insertion, an inner
//!   window), at `mc` 12 and 20, by raw bits.
//! - Thresholds: the static (capped and not), dynamic and applied disqualification thresholds.
//! - Matrices: `computeReadLikelihoods` over hand-built regions, with dynamic disqualification
//!   on and off: the normalised matrix by raw bits, the kept and the filtered reads, or GATK's
//!   error.
//! - Errors: each `err_` row through the region stage (`call_region_in`), and two errors in one
//!   input through a run at 1, 2, 3 and 8 threads: the first region's error wins.

mod common;

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::Duration;

use common::flowcases::{flow_case, flow_cases, flow_config_of, flow_golden, flow_input, FlowCase};
use common::readergen::bam_from_sam_text;
use common::vcfcases::root;
use common::{fixture, java_bits};
use noodles::sam;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_hc::call_region::{call_region_in, AnnotationOptions, RegionCalls, RegionContext};
use rgatk_hc::cigar::{parse_cigar, reference_length};
use rgatk_hc::flow::haplotype::FlowBasedHaplotype;
use rgatk_hc::flow::likelihood::{
    compute_flow_read_likelihoods, disqualification_threshold, dynamic_log10_min_likelihood,
    flow_log10_min_true_likelihood, haplotype_read_matching,
};
use rgatk_hc::flow::read::FlowBasedRead;
use rgatk_hc::flow::{EngineMode, FlowConfig};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::help::{with_idle_helpers, Helpers};
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::read_likelihood_engine::LikelihoodSplit;
use rgatk_hc::regions::{find_regions_in, whole_contigs_in_reads_order_in};
use rgatk_hc::run::{run_haplotype_caller, run_with_region_stage, HcRunConfig, Tuning};
use rgatk_hc::{AssemblyRegion, HcError, HcRead, ReadSource};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

const ORDER: &[u8; 4] = b"TGCA";

fn hex(v: f64) -> String {
    format!("{:016x}", java_bits(v))
}

/// The rows of a fixture file, split at tabs.
fn rows(name: &str) -> Vec<Vec<String>> {
    fixture(name)
        .lines()
        .filter(|l| !l.is_empty())
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect()
}

/// The header and the SAM lines parsed by noodles into reads (as `flow_read.rs` does).
fn parse_sam(header_lines: &[String], read_lines: &[String]) -> (sam::Header, Vec<HcRead>) {
    let mut text = String::new();
    for l in header_lines.iter().chain(read_lines) {
        text.push_str(l);
        text.push('\n');
    }
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let reads: Vec<HcRead> = reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.unwrap();
            let cigar: Vec<_> = r
                .cigar()
                .as_ref()
                .iter()
                .map(|op| (op.kind(), op.len() as u32))
                .collect();
            let start = r.alignment_start().map_or(0, |p| usize::from(p) as i32);
            HcRead {
                name: r.name().map_or_else(|| b"*".to_vec(), |n| n.to_vec()),
                flags: u16::from(r.flags()),
                contig: r.reference_sequence_id().unwrap_or(0),
                start,
                end: start + reference_length(&cigar) - 1,
                cigar,
                bases: r.sequence().as_ref().to_vec(),
                quals: r.quality_scores().as_ref().to_vec(),
                mapq: r.mapping_quality().map_or(255, u8::from),
                mate_contig: r.mate_reference_sequence_id(),
                mate_start: r.mate_alignment_start().map(|p| usize::from(p) as i32),
                template_len: r.template_length(),
                data: r.data().clone(),
            }
        })
        .collect();
    assert_eq!(reads.len(), read_lines.len());
    (header, reads)
}

/// A haplotype on contig 0 over `start..=end` with `cigar` (`setCigar`, `setGenomeLocation`).
fn haplotype(bases: &str, is_ref: bool, start: &str, end: &str, cigar: &str) -> Haplotype {
    let mut h = Haplotype::new(bases.as_bytes(), is_ref);
    h.set_cigar(&parse_cigar(cigar).unwrap()).unwrap();
    h.location = Some((0, start.parse().unwrap(), end.parse().unwrap()));
    h
}

/// Whether rgatk's error is GATK's `ERR <class>: <message>`: its text is contained in GATK's.
fn same_error(gatk: &str, ours: &HcError) -> bool {
    match ours {
        HcError::Flow(m) => gatk.starts_with("ERR ") && gatk.contains(m.as_str()),
        _ => false,
    }
}

#[test]
fn flow_scores_match_gatk() {
    // Section "reads": its header and reads.
    let reads_rows = rows("flow_reads.tsv");
    let header_lines: Vec<String> = reads_rows
        .iter()
        .filter(|r| r[0] == "header")
        .map(|r| r[1..].join("\t"))
        .collect();
    let read_rows: Vec<&Vec<String>> = reads_rows.iter().filter(|r| r[0] == "read").collect();
    let lines: Vec<String> = read_rows.iter().map(|r| r[2..].join("\t")).collect();
    let (_, reads) = parse_sam(&header_lines, &lines);
    let reads: HashMap<&str, &HcRead> = read_rows
        .iter()
        .map(|r| r[1].as_str())
        .zip(reads.iter())
        .collect();

    let rows = rows("flow_likelihood.tsv");
    let mut haps: HashMap<(String, String), FlowBasedHaplotype> = HashMap::new();
    let mut spans: HashMap<(String, String), (i32, i32)> = HashMap::new();
    for r in rows.iter().filter(|r| r[0] == "shap") {
        let h = haplotype(&r[3], r[2] == "exact", &r[4], &r[5], &r[6]);
        let key = (r[1].clone(), r[2].clone());
        spans.insert(key.clone(), (r[4].parse().unwrap(), r[5].parse().unwrap()));
        haps.insert(key, FlowBasedHaplotype::new(&h, ORDER).unwrap());
    }
    let (mut checked, mut finite, mut trim_errors) = (0, 0, 0);
    let mut failures = Vec::new();
    for r in rows.iter().filter(|r| r[0] == "score") {
        let (name, mc, trim, hap, want) = (&r[1], &r[2], &r[3], &r[4], &r[5]);
        let read = reads[name.as_str()];
        let mut fr = FlowBasedRead::new(read, "1", ORDER, mc.parse().unwrap()).unwrap();
        fr.apply_alignment().unwrap();
        let (hs, he) = spans[&(name.clone(), trim.clone())];
        let clipped =
            fr.apply_base_clipping((hs - fr.start()).max(0), (fr.end() - he).max(0), true);
        let what = format!("{name} mc {mc} trim {trim} hap {hap}");
        if hap == "-" {
            match clipped {
                Err(e) if same_error(want, &e) => trim_errors += 1,
                other => failures.push(format!("{what}: {other:?}, GATK {want}")),
            }
            continue;
        }
        if let Err(e) = clipped {
            failures.push(format!("{what}: trim failed: {e}"));
            continue;
        }
        let got = haplotype_read_matching(&haps[&(name.clone(), hap.clone())], &fr);
        if hex(got) != *want {
            failures.push(format!("{what}: {} vs GATK {want}", hex(got)));
        }
        checked += 1;
        finite += got.is_finite() as usize;
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert!(
        checked > 800 && finite > 600,
        "{checked} scores, {finite} finite"
    );
    // GATK trims every one of these reads (the trim errors are the matrices').
    assert_eq!(trim_errors, 0);
}

#[test]
fn disqualification_matches_gatk() {
    let rows = rows("flow_likelihood.tsv");
    let mut n = 0;
    for r in rows.iter().filter(|r| r[0] == "thr") {
        let len: usize = r[1].parse().unwrap();
        let quals: Vec<u8> = if r[2] == "-" {
            Vec::new()
        } else {
            (0..r[2].len())
                .step_by(2)
                .map(|i| u8::from_str_radix(&r[2][i..i + 2], 16).unwrap())
                .collect()
        };
        let read = HcRead {
            name: b"thr".to_vec(),
            flags: 0,
            contig: 0,
            start: 10000,
            end: 10000 + len as i32 - 1,
            cigar: vec![(rgatk_hc::CigarOp::Match, len as u32)],
            bases: vec![b'A'; len],
            quals: quals.clone(),
            mapq: 60,
            mate_contig: None,
            mate_start: None,
            template_len: 0,
            data: Default::default(),
        };
        let got = [
            flow_log10_min_true_likelihood(len, false),
            flow_log10_min_true_likelihood(len, true),
            dynamic_log10_min_likelihood(&quals, 10.0),
            disqualification_threshold(&read, true),
            disqualification_threshold(&read, false),
        ];
        let got: Vec<String> = got.iter().map(|&v| hex(v)).collect();
        assert_eq!(got, r[3..8].to_vec(), "len {len} quals {}", r[2]);
        n += 1;
    }
    assert_eq!(n, 45);
}

/// A matrix as the fixture writes it: the kept read names, the filtered ones and the rows; or an
/// error.
type Answer = Result<(String, String, String), String>;

/// One region of the fixture: its haplotypes, reads and GATK's two answers.
struct Region {
    name: String,
    haps: Vec<Haplotype>,
    reads: Vec<Arc<HcRead>>,
    /// Per dynamic disqualification (true, false): the kept names, the filtered names and the
    /// rows, or GATK's error.
    answers: Vec<(bool, Answer)>,
}

fn regions() -> (sam::Header, Vec<Region>) {
    let rows = rows("flow_likelihood.tsv");
    let header_lines: Vec<String> = rows
        .iter()
        .filter(|r| r[0] == "eheader")
        .map(|r| r[1..].join("\t"))
        .collect();
    let (header, _) = parse_sam(&header_lines, &[]);
    let mut out = Vec::new();
    for r in rows.iter().filter(|r| r[0] == "eregion") {
        let name = &r[1];
        let mine = |kind: &'static str| rows.iter().filter(move |x| x[0] == kind && x[1] == *name);
        let haps = mine("ehap")
            .map(|x| haplotype(&x[2], x[3] == "true", &x[4], &x[5], &x[6]))
            .collect();
        let lines: Vec<String> = mine("eread").map(|x| x[2..].join("\t")).collect();
        let (_, reads) = parse_sam(&header_lines, &lines);
        let answers = mine("ematrix")
            .map(|x| {
                let answer = if x[3].starts_with("ERR ") {
                    Err(x[3].clone())
                } else {
                    Ok((x[3].clone(), x[4].clone(), x[5].clone()))
                };
                (x[2] == "true", answer)
            })
            .collect();
        out.push(Region {
            name: name.clone(),
            haps,
            reads: reads.into_iter().map(Arc::new).collect(),
            answers,
        });
    }
    (header, out)
}

fn names(reads: &[Arc<HcRead>]) -> String {
    reads
        .iter()
        .map(|r| r.name_str())
        .collect::<Vec<_>>()
        .join(",")
}

/// The kept names, the filtered names and the rows as the fixture writes them.
fn answer(l: &AlleleLikelihoods<usize>) -> (String, String, String) {
    let rows: Vec<String> = (0..l.number_of_alleles())
        .map(|a| {
            (0..l.evidence_count())
                .map(|r| hex(l.get(a, r)))
                .collect::<Vec<_>>()
                .join(",")
        })
        .collect();
    (
        names(&l.evidence),
        names(&l.filtered_evidence()),
        rows.join(";"),
    )
}

fn config(dynamic: bool) -> FlowConfig {
    FlowConfig {
        dynamic_disqualification: dynamic,
        ..FlowConfig::ADVANCED
    }
}

#[test]
fn flow_matrix_matches_gatk() {
    let (header, regions) = regions();
    assert_eq!(regions.len(), 11);
    let (mut matrices, mut errors, mut filtered) = (0, 0, 0);
    for region in &regions {
        for (dynamic, want) in &region.answers {
            let got = compute_flow_read_likelihoods(
                &region.haps,
                &region.reads,
                &header,
                &config(*dynamic),
                &Helpers::none(),
                LikelihoodSplit::default(),
            );
            let what = format!("{} dynamic {dynamic}", region.name);
            match (want, got) {
                (Ok(want), Ok(got)) => {
                    let got = answer(&got);
                    assert_eq!(got.0, want.0, "{what}: kept reads");
                    assert_eq!(got.1, want.1, "{what}: filtered reads");
                    assert_eq!(got.2, want.2, "{what}: matrix");
                    matrices += 1;
                    filtered += want.1.split(',').filter(|s| !s.is_empty()).count();
                }
                (Err(want), Err(e)) => {
                    assert!(same_error(want, &e), "{what}: {e:?}, GATK {want}");
                    errors += 1;
                }
                (want, got) => panic!("{what}: {:?} vs GATK {want:?}", got.map(|l| answer(&l))),
            }
        }
    }
    assert_eq!((matrices, errors), (10, 12));
    assert!(filtered > 20, "{filtered} reads filtered");
}

/// The matrix in units of one read each, computed with idle helper threads (and with a queue's
/// helpers but no threads): GATK's bits whoever computes which unit, and the same errors.
#[test]
fn flow_fill_is_split_invariant() {
    let (header, regions) = regions();
    let every_read = LikelihoodSplit {
        min_work: 0,
        unit_work: 1,
    };
    let serial: Vec<Vec<Answer>> = regions
        .iter()
        .map(|region| {
            [true, false]
                .iter()
                .map(|&dynamic| {
                    compute_flow_read_likelihoods(
                        &region.haps,
                        &region.reads,
                        &header,
                        &config(dynamic),
                        &Helpers::none(),
                        LikelihoodSplit::default(),
                    )
                    .map(|l| answer(&l))
                    .map_err(|e| e.to_string())
                })
                .collect()
        })
        .collect();
    for workers in [0, 1, 3] {
        with_idle_helpers(workers, |helpers| {
            for (region, want) in regions.iter().zip(&serial) {
                for (&dynamic, want) in [true, false].iter().zip(want) {
                    let got = compute_flow_read_likelihoods(
                        &region.haps,
                        &region.reads,
                        &header,
                        &config(dynamic),
                        helpers,
                        every_read,
                    )
                    .map(|l| answer(&l))
                    .map_err(|e| e.to_string());
                    assert_eq!(
                        &got, want,
                        "{} dynamic {dynamic}, {workers} workers",
                        region.name
                    );
                }
            }
        });
    }
}

/// The traversal of `input` with every region through `call_region_in`, sequentially: the first
/// error (the traversal's or a region's).
fn first_region_error(case: &FlowCase, input: &Path) -> Result<usize, HcError> {
    let reference = root().join("tests/fixtures/hc").join(&case.reference);
    first_region_error_after(case, &reference, input, &mut 0)
}

/// [`first_region_error`] on the reference `reference`, counting in `records` the records of
/// the regions before the error.
fn first_region_error_after(
    case: &FlowCase,
    reference: &Path,
    input: &Path,
    records: &mut usize,
) -> Result<usize, HcError> {
    let mode = EngineMode::Flow(flow_config_of(&case.args));
    let reference = reference::open(reference)?;
    let mut source = ReadSource::open(input, None, &reference)?;
    let intervals = whole_contigs_in_reads_order_in(&mut source, &reference, &mode)?;
    let header = source.header().clone();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    *records = 0;
    find_regions_in(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        &mode,
        &mut rng,
        &mut |region, _| {
            let calls = call_region_in(
                &region,
                &header,
                case.ploidy,
                AnnotationOptions::default(),
                &mode,
                &RegionContext::serial(),
            )?;
            *records += calls.records.len();
            Ok(())
        },
    )?;
    Ok(*records)
}

/// Each `err_` row of `flow_cases.tsv`: the region stage (or the traversal and assembly before
/// it) fails with GATK's text, which GATK's `.error` contains.
///
/// `err_rg_missing` (a read whose `RG` is not in the header): GATK fails in the front end, when
/// `LocusIteratorByState`'s `SamplePartitioner` is offered the read (sample name null), before
/// any region; rgatk's front end raises GATK's text at that point in both modes (ruling R1;
/// `vcf_cases.tsv`'s `rg_missing.fail` is the normal-mode case). The flow engine itself is also
/// checked to raise GATK's text for that read, should one reach it.
#[test]
fn flow_errors_match_gatk() {
    let cases: Vec<FlowCase> = flow_cases()
        .into_iter()
        .filter(|c| c.name.starts_with("err_"))
        .collect();
    assert_eq!(cases.len(), 9);
    for case in &cases {
        let text = case.failure_text().unwrap();
        let gatk = String::from_utf8(flow_golden(&case.name, "error")).unwrap();
        if case.name == "err_rg_missing" {
            match first_region_error(case, &flow_input(case)) {
                Err(e @ HcError::UnknownReadSample { .. }) => {
                    let m = e.to_string();
                    assert!(
                        m.contains(text) && gatk.contains(m.as_str()),
                        "err_rg_missing (front end): {m:?}, GATK {gatk:?}"
                    );
                }
                other => panic!("err_rg_missing (front end): {other:?}"),
            }
            match engine_error_of(&case.fixture) {
                HcError::Flow(m) => assert!(
                    m.contains(text) && gatk.contains(m.as_str()),
                    "err_rg_missing (engine): {m:?}"
                ),
                other => panic!("err_rg_missing (engine): {other:?}"),
            }
            continue;
        }
        match first_region_error(case, &flow_input(case)) {
            Err(HcError::Flow(m)) => assert!(
                m.contains(text) && gatk.contains(m.as_str()),
                "{}: {m:?}, GATK {gatk:?}",
                case.name
            ),
            other => panic!("{}: {other:?}", case.name),
        }
    }
}

/// The engine's error on the reads of `tests/fixtures/hc/flow/<fixture>.sam` against a reference
/// haplotype over their span.
fn engine_error_of(fixture: &str) -> HcError {
    let path = root().join(format!("tests/fixtures/hc/flow/{fixture}.sam"));
    let text = std::fs::read_to_string(&path).unwrap();
    let (header_lines, read_lines): (Vec<String>, Vec<String>) = text
        .lines()
        .map(str::to_string)
        .partition(|l| l.starts_with('@'));
    let (header, reads) = parse_sam(&header_lines, &read_lines);
    let (start, end) = (reads[0].start, reads[0].end);
    let bases = "A".repeat((end - start + 1) as usize);
    let hap = haplotype(
        &bases,
        true,
        &start.to_string(),
        &end.to_string(),
        &format!("{}M", bases.len()),
    );
    let reads: Vec<Arc<HcRead>> = reads.into_iter().map(Arc::new).collect();
    compute_flow_read_likelihoods(
        &[hap],
        &reads,
        &header,
        &FlowConfig::ADVANCED,
        &Helpers::none(),
        LikelihoodSplit::default(),
    )
    .unwrap_err()
}

/// The reads of `tests/fixtures/hc/flow/<fixture>.sam`, without the header.
fn sam_reads(fixture: &str) -> String {
    let path = root().join(format!("tests/fixtures/hc/flow/{fixture}.sam"));
    let text = std::fs::read_to_string(&path).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// The passing contig of [`merged_input`]: a copy of `flowB`, first in the dictionary.
const PASSING_CONTIG: &str = "flowP";

/// `ref_flow.fa` with [`PASSING_CONTIG`] (a copy of `flowB`) before its contigs, written to
/// `dir` with its `.fai` and `.dict`: the reference of [`merged_input`].
fn passing_first_reference(dir: &Path) -> PathBuf {
    let fixtures = root().join("tests/fixtures/hc/flow");
    let fasta = std::fs::read_to_string(fixtures.join("ref_flow.fa")).unwrap();
    let mut contigs: Vec<(String, String)> = Vec::new();
    for line in fasta.lines() {
        match line.strip_prefix('>') {
            Some(name) => contigs.push((name.to_owned(), String::new())),
            None => contigs.last_mut().unwrap().1.push_str(line),
        }
    }
    let flow_b = contigs
        .iter()
        .find(|(n, _)| n == "flowB")
        .unwrap()
        .1
        .clone();
    contigs.insert(0, (PASSING_CONTIG.to_owned(), flow_b));
    let dict = std::fs::read_to_string(fixtures.join("ref_flow.dict")).unwrap();
    let flow_b_sq = dict
        .lines()
        .find(|l| l.starts_with("@SQ\tSN:flowB\t"))
        .unwrap();
    let mut dict_text = String::new();
    for (i, line) in dict.lines().enumerate() {
        dict_text.push_str(line);
        dict_text.push('\n');
        if i == 0 {
            // after @HD
            dict_text.push_str(&flow_b_sq.replace("SN:flowB", &format!("SN:{PASSING_CONTIG}")));
            dict_text.push('\n');
        }
    }
    let (mut fa, mut fai) = (String::new(), String::new());
    for (name, seq) in &contigs {
        fa.push_str(&format!(">{name}\n"));
        fai.push_str(&format!("{name}\t{}\t{}\t60\t61\n", seq.len(), fa.len()));
        for chunk in seq.as_bytes().chunks(60) {
            fa.push_str(std::str::from_utf8(chunk).unwrap());
            fa.push('\n');
        }
    }
    let path = dir.join("ref_pass.fa");
    std::fs::write(&path, fa).unwrap();
    std::fs::write(dir.join("ref_pass.fa.fai"), fai).unwrap();
    std::fs::write(dir.join("ref_pass.dict"), dict_text).unwrap();
    path
}

/// `first`'s fixture with `later`'s reads (all further on the contig) added, after a passing
/// region, as BAM in `dir` on [`passing_first_reference`]: `flow_basic`'s `flowB` reads moved
/// to [`PASSING_CONTIG`] (a region with a record, before every `flowA` region).
fn merged_input(dir: &Path, first: &str, later: &str) -> PathBuf {
    let header_of = |fixture: &str| -> Vec<String> {
        std::fs::read_to_string(root().join(format!("tests/fixtures/hc/flow/{fixture}.sam")))
            .unwrap()
            .lines()
            .filter(|l| l.starts_with('@'))
            .map(str::to_owned)
            .collect()
    };
    let header = header_of(first);
    for other in [later, "flow_basic"] {
        assert_eq!(
            header,
            header_of(other),
            "{first} and {other} share a header"
        );
    }
    // the passing contig's @SQ first, as in the reference
    let mut text = String::new();
    for l in &header {
        if l.starts_with("@SQ\tSN:flowA\t") {
            let flow_b = header
                .iter()
                .find(|l| l.starts_with("@SQ\tSN:flowB\t"))
                .unwrap();
            text.push_str(&flow_b.replace("SN:flowB", &format!("SN:{PASSING_CONTIG}")));
            text.push('\n');
        }
        text.push_str(l);
        text.push('\n');
    }
    let passing: Vec<String> = sam_reads("flow_basic")
        .lines()
        .filter_map(|l| {
            let mut f: Vec<&str> = l.split('\t').collect();
            (f[2] == "flowB").then(|| {
                f[2] = PASSING_CONTIG;
                // a mate on flowB is on the passing contig too
                if f[6] == "flowB" {
                    f[6] = PASSING_CONTIG;
                }
                format!("{}\n", f.join("\t"))
            })
        })
        .collect();
    assert!(!passing.is_empty(), "flow_basic has flowB reads");
    text.push_str(&passing.concat());
    text.push_str(&sam_reads(first));
    text.push_str(&sam_reads(later));
    bam_from_sam_text(dir, &format!("flow_basic.flowB+{first}+{later}"), &text)
}

fn run_config(
    input: &Path,
    output: PathBuf,
    threads: usize,
    split: LikelihoodSplit,
) -> HcRunConfig {
    HcRunConfig {
        reference: root().join("tests/fixtures/hc/flow/ref_flow.fa"),
        input: input.to_path_buf(),
        read_index: None,
        intervals: Vec::new(),
        ploidy: 2,
        output,
        create_index: false,
        annotations: AnnotationOptions::default(),
        command_line: String::new(),
        add_output_vcf_command_line: true,
        threads: Threads::new(threads).unwrap(),
        cancel: CancelFlag::new(),
        gvcf: None,
        tuning: Tuning {
            split,
            ..Tuning::default()
        },
        flow: Some(FlowConfig::ADVANCED),
    }
}

/// Two failing regions in one input, after a passing one ([`merged_input`]: `flow_basic`'s
/// `flowB` region, which has a record): `err_no_tp_first`'s (the first read of its region has
/// no flow tags: the engine's read-group step) with `err_tp_unsigned`'s further on (a read the
/// engine builds in its fill units), and `err_no_tp_later`'s (a later read of its region has no
/// flow tags: a fill unit, which helpers compute when every read is a unit) with
/// `err_tp_unsigned`'s. The first failing region's error wins, after the passing region's
/// success, sequentially and at 1, 2, 3 and 8 threads, with the passing and the first failing
/// region delayed on the workers, and with every region's matrix split into one-read units the
/// run's idle workers help with; no output file is left.
#[test]
fn flow_errors_first_in_genomic_order() {
    let dir = tempfile::tempdir().unwrap();
    let every_read = LikelihoodSplit {
        min_work: 0,
        unit_work: 1,
    };
    for first in ["err_no_tp_first", "err_no_tp_later"] {
        let case = flow_case(first);
        let input = merged_input(dir.path(), first, "err_tp_unsigned");
        let reference_path = passing_first_reference(dir.path());
        let gatk = String::from_utf8(flow_golden(first, "error")).unwrap();
        let text = case.failure_text().unwrap();
        let expected = |r: Result<rgatk_hc::run::HcRunSummary, HcError>, what: &str| match r {
            Err(HcError::Flow(m)) => {
                assert!(
                    m.contains(text) && gatk.contains(m.as_str()),
                    "{what}: {m:?}"
                )
            }
            other => panic!("{what}: {other:?}"),
        };
        // Sequentially: the same error, after the passing region's record.
        let mut before = 0;
        expected(
            first_region_error_after(&case, &reference_path, &input, &mut before)
                .map(|_| Default::default()),
            &format!("{first} sequential"),
        );
        assert_eq!(before, 1, "{first} sequential: records before the error");
        let mode = EngineMode::Flow(FlowConfig::ADVANCED);
        let header = {
            let reference = reference::open(&reference_path).unwrap();
            ReadSource::open(&input, None, &reference)
                .unwrap()
                .header()
                .clone()
        };
        for threads in [1, 2, 3, 8] {
            let output = dir.path().join(format!("{first}.{threads}.vcf"));
            // The passing region's records (on the passing contig, reference contig 0).
            let passed = std::sync::Mutex::new(0usize);
            // The early regions (the passing one, and the first failing one, on flowA,
            // reference contig 1) wait on the workers.
            let stage = |region: &AssemblyRegion| -> Result<RegionCalls, HcError> {
                let early = region.span.contig == 0
                    || (region.span.contig == 1 && region.span.start < 1000);
                if early {
                    std::thread::sleep(Duration::from_millis(40));
                }
                let calls = call_region_in(
                    region,
                    &header,
                    2,
                    AnnotationOptions::default(),
                    &mode,
                    &RegionContext::serial(),
                )?;
                if region.span.contig == 0 {
                    *passed.lock().unwrap() += calls.records.len();
                }
                Ok(calls)
            };
            let config = HcRunConfig {
                reference: reference_path.clone(),
                ..run_config(&input, output.clone(), threads, LikelihoodSplit::default())
            };
            expected(
                run_with_region_stage(&config, stage),
                &format!("{first} delayed, {threads} threads"),
            );
            assert_eq!(
                *passed.lock().unwrap(),
                1,
                "{first} delayed, {threads} threads: the passing region's records"
            );
            assert!(
                !output.exists(),
                "{first} delayed, {threads} threads: output left"
            );
            let config = HcRunConfig {
                reference: reference_path.clone(),
                ..run_config(&input, output.clone(), threads, every_read)
            };
            expected(
                run_haplotype_caller(&config),
                &format!("{first} split, {threads} threads"),
            );
            assert!(
                !output.exists(),
                "{first} split, {threads} threads: output left"
            );
        }
    }
}
