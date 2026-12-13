//! The two stages of HaplotypeCaller's per-region work (plan 5, Task 2): the region stage
//! ([`call_region`]) finishes every event whose merged alleles carry no `*`, and the ordered stage
//! ([`OutputStage::emit_region`]) records their deletions and draws their QD fix-ups, and runs
//! the `*` events with the live upstream-deletion queue.
//!
//! - every `vcf_golden` case through `call_region` + `emit_region` (the flow of
//!   `rgatk-hc-regions -O`, records encoded as the VCF writer encodes them) gives GATK's records,
//!   and leaves the run's generator in the state the plan-4 flow left it (recorded from the
//!   plan-4 code before the split: the seed and the next `nextGaussian`, so a different number
//!   of downsampler or QD draws, or a different parity of `nextGaussian` calls, shows);
//! - `spandel` has a `Deferred` event; hand streams across a region boundary keep the queue
//!   exact (a `Finished` deletion keeps the next region's `*`; dropped by QUAL, the `*` allele
//!   vanishes from the record);
//! - the QD fix-up boundary of a `Finished` call: 35.0 and NaN draw, 34.99 does not;
//! - the same flow on worker threads with the chunked reader (`call_region` on the workers,
//!   `emit_region` in the ordered stage's turn) gives the same records and generator.

mod common;

use std::cell::RefCell;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rgatk_common::reference;
use rgatk_hc::annotate::qual_by_depth::{self, QUAL_BY_DEPTH_KEY};
use rgatk_hc::call_region::{
    call_region, finish_events, finish_events_with, AnnotationOptions, FinishedCall, PendingRecord,
    QdValue, RegionCalls,
};
use rgatk_hc::calling::CallingMode;
use rgatk_hc::gatk_math::gls_from_pls;
use rgatk_hc::genotyping::EventCall;
use rgatk_hc::likelihoods::AlleleLikelihoods;
use rgatk_hc::output_stage::{default_annotator, OutputStage};
use rgatk_hc::par::RngMode;
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::vcf_out::encode_record;
use rgatk_hc::{
    find_regions, parse_intervals, whole_contigs_in_reads_order, CellRandom, HcError, HcRead,
    ReadSource, ReaderHooks,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Per `vcf_cases.tsv` row, from the plan-4 flow (`emit_calls` on one `OutputStage`, the run's
/// generator swapped in per region) at commit c4aaed4: the records written, then the run
/// generator's seed and the bits of its next `nextGaussian` after the last region. The
/// `lookahead.p2` row comes from Task 3's code (that case was added then, not at c4aaed4).
const PLAN4_STATES: [(&str, usize, i64, u64); 57] = [
    ("deep_qd.p1", 6, 0xf58dd8172c55, 0xbfd54fbce0eabde1),
    ("deep_qd.p2", 7, 0xf58dd8172c55, 0xbfd54fbce0eabde1),
    ("spandel.p1", 1, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("spandel.p2", 3, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("multiallelic.p1", 3, 0x8b42dfdad336, 0x3fd4c5bd908c1015),
    ("multiallelic.p2", 3, 0x8b42dfdad336, 0x3fd4c5bd908c1015),
    ("haploid.p1", 4, 0xde17ecf5dd9a, 0xbfed75eb50d34110),
    ("haploid.p2", 4, 0xde17ecf5dd9a, 0xbfed75eb50d34110),
    ("mq.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("mq.p2", 3, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("ties.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("ties.p2", 2, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("snv_indel.p1", 6, 0xde17ecf5dd9a, 0xbfe3367d05f6e7cd),
    ("snv_indel.p2", 18, 0xde17ecf5dd9a, 0xbfe3367d05f6e7cd),
    ("str.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("str.p2", 5, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("softclip.p1", 1, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("softclip.p2", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("pairs.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("pairs.p2", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("edge.p1", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("edge.p2", 6, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("ns.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("ns.p2", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("dense_haps.p1", 9, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("dense_haps.p2", 17, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("synthetic.p1", 3, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("synthetic.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("pileup.p1", 2, 0x8b42dfdad336, 0xbfdb145c5767d233),
    ("pileup.p2", 4, 0x8b42dfdad336, 0xbfdb145c5767d233),
    ("adaptor.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("adaptor.p2", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("iupac.p1", 0, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("iupac.p2", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("snv_indel.cram", 18, 0xde17ecf5dd9a, 0xbfe3367d05f6e7cd),
    ("snv_indel.bed", 10, 0x8b42dfdad336, 0xbfdb145c5767d233),
    ("deep_qd.noqd", 7, 0x3d122c4c53d9, 0xbfc8445bb2aa01aa),
    ("synthetic.noqd", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("handoff.p2", 2, 0x36b947e27c41, 0x3f9e1a1079944a64),
    // Added with Task 3 (plan-4 flow plus GATK's one-locus read look-ahead): the plan-4 code
    // pulled the 1452 start one locus late here and wrote other QD values.
    ("lookahead.p2", 3, 0x50936f195379, 0xbfd54fbce0eabde1),
    // Reads headers ordered or subset unlike the reference (fix-contig-order): the generator
    // ends as for the original fixture (synthetic.p2, pairs.p2) where the run draws the same.
    ("synthetic_rev.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("synthetic_rev.L", 17, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("synthetic_rev.cram", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("pairs_rev.p2", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("synthetic_extra.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("synthetic_chr2.p2", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("synthetic_chr2.cram", 4, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
    ("as_tag.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    // synthetic.sam plus an unmapped read with CIGAR op 9, and with raw mate starts below -1
    // (hts-corpus B7, B8): synthetic.p2's records and generator.
    ("cigar_b.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("mate_neg.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    // synthetic.sam plus reads past chr2's end (hts-corpus B4): synthetic.p2's records and
    // generator. zero_span (B6), synthetic.sam's chr1 reads plus zero-length chr2 reads:
    // synthetic.p2's chr1 records and its generator (from this task's code).
    ("past_end.p2", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("past_end.cram", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("zero_span.p2", 19, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("zero_span.cram30", 19, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    // synthetic.sam with lower-case H tags (hts-corpus B5): synthetic.p2's records and generator.
    ("hex_lower.cram", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    // synthetic.sam as CRAM 2.1 (hts-corpus B3): synthetic.p2's records and generator; with -L,
    // synthetic_rev.L's (the same intervals on the same reads).
    ("synthetic.cram21", 23, 0x7a05d2af5a46, 0xbfe3367d05f6e7cd),
    ("synthetic.cram21.L", 17, 0x0005dc3fe712, 0xbff8b9c69032bfb4),
];

struct Case {
    name: String,
    fixture: String,
    reference: String,
    input: String,
    ploidy: usize,
    intervals: Vec<String>,
    options: AnnotationOptions,
}

/// The `ok` rows of `vcf_cases.tsv` (the `fail:` rows have no records), as `tests/vcf_golden.rs` reads them.
fn cases() -> Vec<Case> {
    let path = root().join("tests/fixtures/hc/vcf_cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .filter(|l| !l.split('\t').nth(5).is_some_and(|e| e.starts_with("fail:")))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "vcf_cases.tsv row: {l}");
            assert_eq!(f[5], "ok", "{l}");
            let mut intervals = Vec::new();
            let mut options = AnnotationOptions::default();
            if f[6] != "-" {
                let args: Vec<&str> = f[6].split(' ').collect();
                for pair in args.chunks(2) {
                    match (pair[0], pair[1]) {
                        ("-L", v) if v.starts_with("tests/") => {
                            intervals.push(root().join(v).to_string_lossy().into_owned())
                        }
                        ("-L", v) => intervals.push(v.to_string()),
                        ("-AX", "QualByDepth") => options.exclude_qual_by_depth = true,
                        _ => panic!("args: {l}"),
                    }
                }
            }
            Case {
                name: f[0].to_string(),
                fixture: f[1].to_string(),
                reference: f[2].to_string(),
                input: f[3].to_string(),
                ploidy: f[4].parse().unwrap(),
                intervals,
                options,
            }
        })
        .collect()
}

/// The reads file of `case` in `inputs` (kind `bam-raw`: `<fixture>.raw.bam`, kind `cram30`:
/// `<fixture>.cram30.cram`).
fn input_path(inputs: &Path, case: &Case) -> PathBuf {
    match case.input.as_str() {
        "bam-raw" => inputs.join(format!("{}.raw.bam", case.fixture)),
        "cram30" => inputs.join(format!("{}.cram30.cram", case.fixture)),
        "cram21" => inputs.join(format!("{}.cram21.cram", case.fixture)),
        kind => inputs.join(format!("{}.{kind}", case.fixture)),
    }
}

/// A run of `case`: every region through `call_region` (kept for inspection) and
/// `emit_region`, in traversal order. Returns the region-stage outputs, the record lines and
/// the run generator after the last region.
fn run_case(case: &Case) -> (Vec<Vec<Seen>>, Vec<String>, JavaRandom) {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = input_path(&inputs, case);
    let reference =
        reference::open(&root().join("tests/fixtures/hc").join(&case.reference)).unwrap();
    let mut source = ReadSource::open(&input, None, &reference).unwrap();
    let intervals = if case.intervals.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference).unwrap()
    } else {
        parse_intervals(&case.intervals, &reference.dictionary()).unwrap()
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut stage = OutputStage::new();
    let rng = RefCell::new(JavaRandom::new(GATK_RANDOM_SEED));
    let mut stage_outputs = Vec::new();
    let mut lines = Vec::new();
    find_regions(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        &mut CellRandom(&rng),
        &mut |region, _| {
            let calls = call_region(&region, &header, case.ploidy, case.options)?;
            stage_outputs.push(seen(&calls));
            let records =
                stage.emit_region(calls, case.ploidy, case.options, &mut rng.borrow_mut())?;
            for vc in records {
                lines.push(encode_record(&vc, &names[vc.contig])?);
            }
            Ok(())
        },
    )
    .unwrap_or_else(|e| panic!("{}: {e}", case.name));
    (stage_outputs, lines, rng.into_inner())
}

/// What the region stage handed over for one event: a `Finished` call, or a `Deferred`
/// event's merged alleles.
#[derive(Debug)]
enum Seen {
    Finished(Box<FinishedCall>),
    Deferred(Vec<Allele>),
}

fn seen(calls: &RegionCalls) -> Vec<Seen> {
    calls
        .records
        .iter()
        .map(|p| match p {
            PendingRecord::Finished(f) => Seen::Finished(Box::new(f.clone())),
            PendingRecord::Deferred(e) => Seen::Deferred(e.merged.alleles.clone()),
            PendingRecord::Failed(e) => panic!("a region stage failed: {e}"),
        })
        .collect()
}

fn golden_records(name: &str) -> Vec<String> {
    let path = root().join(format!("tests/golden/hc/vcf/{name}.vcf"));
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// `case` through the chunked reader on `workers` workers in VCF mode: `call_region` on the
/// workers, `emit_region` drawing in the ordered stage's turn. Returns the record lines and the
/// run generator after the last region.
fn run_case_on_threads(
    case: &Case,
    workers: usize,
    chunking: rgatk_hc::chunked::Chunking,
) -> (Vec<String>, JavaRandom) {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = input_path(&inputs, case);
    let reference =
        reference::open(&root().join("tests/fixtures/hc").join(&case.reference)).unwrap();
    let mut source = ReadSource::open(&input, None, &reference).unwrap();
    let intervals = if case.intervals.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference).unwrap()
    } else {
        parse_intervals(&case.intervals, &reference.dictionary()).unwrap()
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut stage = OutputStage::new();
    let mut lines = Vec::new();
    let (_, _, rng) = common::chunked::regions_on_threads(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        workers,
        chunking,
        RngMode::Barrier,
        &mut ReaderHooks::default(),
        |region| call_region(region, &header, case.ploidy, case.options).map(common::chunked::Held),
        |calls, turn| {
            let records =
                turn.draw(|rng| stage.emit_region(calls.0, case.ploidy, case.options, rng))?;
            for vc in records {
                lines.push(encode_record(&vc, &names[vc.contig])?);
            }
            Ok(())
        },
    )
    .unwrap_or_else(|e| panic!("{}: {e}", case.name));
    (lines, rng)
}

/// Every case through [`run_case_on_threads`] at 1, 2, 3 and 8 workers and every chunking: the
/// records and the generator after the run equal [`run_case`]'s (one thread).
#[test]
fn stages_on_threads_match_one_thread() {
    let mut failures = Vec::new();
    for case in cases() {
        let (_, want_lines, want_rng) = run_case(&case);
        for workers in [1, 2, 3, 8] {
            for (name, chunking) in common::chunked::CHUNKINGS {
                let (lines, rng) = run_case_on_threads(&case, workers, chunking);
                let what = format!("{} ({workers} workers, {name})", case.name);
                if lines != want_lines {
                    failures.push(format!("{what}: records differ"));
                }
                if rng != want_rng {
                    failures.push(format!(
                        "{what}: generator {rng:?}, one thread {want_rng:?}"
                    ));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

#[test]
fn stages_give_the_plan4_records_and_generator_state() {
    let cases = cases();
    assert_eq!(cases.len(), PLAN4_STATES.len());
    let mut failures = Vec::new();
    for (case, &(name, n_records, seed, gaussian)) in cases.iter().zip(PLAN4_STATES.iter()) {
        assert_eq!(case.name, name);
        let (_, lines, mut rng) = run_case(case);
        let want = golden_records(name);
        assert_eq!(want.len(), n_records, "{name}: golden records");
        let got: Vec<&str> = lines.iter().map(|l| l.trim_end_matches('\n')).collect();
        let want: Vec<&str> = want.iter().map(|l| l.trim_end_matches('\n')).collect();
        if got != want {
            failures.push(format!("{name}: records\n  got  {got:?}\n  want {want:?}"));
        }
        let got_state = (rng.seed(), rng.next_gaussian().to_bits());
        if got_state != (seed, gaussian) {
            failures.push(format!(
                "{name}: generator {got_state:x?}, plan 4 {:x?}",
                (seed, gaussian)
            ));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// `spandel.p2`: the kept `*` record comes from a `Deferred` event, and every `Deferred` event
/// carries `*`; the other records are `Finished`.
#[test]
fn spandel_star_event_is_deferred() {
    let case = cases()
        .into_iter()
        .find(|c| c.name == "spandel.p2")
        .unwrap();
    let (stage_outputs, lines, _) = run_case(&case);
    let records: Vec<&Seen> = stage_outputs.iter().flatten().collect();
    let mut deferred = 0;
    for p in &records {
        match p {
            Seen::Deferred(alleles) => {
                assert!(alleles.iter().any(Allele::is_span_del));
                deferred += 1;
            }
            Seen::Finished(f) => {
                assert!(!f.vc.alleles.iter().any(Allele::is_span_del));
                assert!(!f.vc.info.contains_key(QUAL_BY_DEPTH_KEY));
            }
        }
    }
    assert!(deferred > 0, "spandel.p2 has no Deferred event");
    let stars = lines
        .iter()
        .filter(|l| l.split('\t').nth(4).unwrap().contains('*'))
        .count();
    assert_eq!(stars, 1);
}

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

/// An event as the region stage hands it to calling, without reads.
fn event_call(contig: usize, start: i32, alleles: &[&str], pls: Vec<i32>) -> EventCall {
    let alleles: Vec<Allele> = alleles.iter().map(|a| parse_allele(a)).collect();
    let end = start + alleles[0].length() as i32 - 1;
    let merged = VariantContext::new(contig, start, end, alleles.clone()).unwrap();
    EventCall {
        loc: start,
        merged,
        merged_allele_count_before_trimming: alleles.len(),
        allele_mapper: Vec::new(),
        relevant_overlap: (start - 2, end + 2),
        gls: gls_from_pls(&pls),
        pls,
        read_likelihoods: AlleleLikelihoods::new(alleles, Some(0), Vec::<Arc<HcRead>>::new()),
        overlapping_filtered_reads: Vec::new(),
        mode: CallingMode::Normal,
    }
}

fn alleles_text(vc: &VariantContext) -> String {
    vc.alleles
        .iter()
        .map(|a| a.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

/// Region 0: a 4-base deletion at 99 with `deletion_pls`; region 1: `C*,*,T` at 101 (inside
/// it), `*/T` by far the most likely genotype. Both regions on contig 1, through both stages with
/// the default annotations.
fn deletion_then_star(deletion_pls: Vec<i32>) -> (Vec<Vec<Seen>>, Vec<VariantContext>) {
    let options = AnnotationOptions::default();
    let regions = vec![
        vec![event_call(1, 99, &["GACGT*", "G"], deletion_pls)],
        vec![event_call(
            1,
            101,
            &["C*", "*", "T"],
            vec![900, 900, 900, 900, 0, 900],
        )],
    ];
    let mut stage = OutputStage::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut stage_outputs = Vec::new();
    let mut out = Vec::new();
    for events in regions {
        let calls = finish_events(events, 2, options).unwrap();
        stage_outputs.push(seen(&calls));
        out.extend(stage.emit_region(calls, 2, options, &mut rng).unwrap());
    }
    assert_eq!(
        rng,
        JavaRandom::new(GATK_RANDOM_SEED),
        "no read depth, no QD draw"
    );
    (stage_outputs, out)
}

#[test]
fn finished_deletion_keeps_the_next_regions_star() {
    let (stage_outputs, out) = deletion_then_star(vec![900, 0, 900]);
    match &stage_outputs[0][..] {
        [Seen::Finished(f)] => {
            assert_eq!((f.call_contig, f.call_start), (1, 99));
            assert_eq!(f.deletion_sizes, [4]);
            assert_eq!(f.qd, QdValue::None);
        }
        other => panic!("region 0: {} records, want one Finished", other.len()),
    }
    assert!(matches!(&stage_outputs[1][..], [Seen::Deferred(_)]));
    let got: Vec<(i32, String)> = out.iter().map(|v| (v.start, alleles_text(v))).collect();
    assert_eq!(
        got,
        [(99, "GACGT*,G".to_string()), (101, "C*,*,T".to_string())]
    );
}

/// The default annotations, failing for a call starting at `fail_at`.
fn annotator_failing_at(
    fail_at: i32,
) -> impl FnMut(VariantContext, &EventCall) -> Result<(VariantContext, QdValue), HcError> {
    let mut default = default_annotator(2, AnnotationOptions::default());
    move |vc, event| {
        if vc.start == fail_at {
            Err(HcError::Variant(format!("annotation at {fail_at}")))
        } else {
            default(vc, event)
        }
    }
}

/// GATK handles a region's events one after another, so of two failing events the earlier one's
/// error is raised, whichever stage runs it: the region stage stops at its first failing event
/// and leaves the error in place (`Failed`), after a `*` event the ordered stage runs; that
/// event's own error comes first.
#[test]
fn the_earlier_event_error_wins_across_the_stages() {
    // A region with the `*` event at 101 (covered by a 4-base deletion recorded at 99 in an
    // earlier region), then SNVs at 103 and 104 (no `*`: the region stage's).
    let region = || {
        vec![
            event_call(1, 101, &["C*", "*", "T"], vec![900, 900, 900, 900, 0, 900]),
            event_call(1, 103, &["A*", "T"], vec![900, 0, 900]),
            event_call(1, 104, &["G*", "C"], vec![900, 0, 900]),
        ]
    };
    let after_deletion = || {
        let mut stage = OutputStage::new();
        stage.deletions.record(1, 99, &[4]);
        stage
    };
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    // The region stage: the SNV at 103 fails; the one at 104 is not reached.
    let calls = finish_events_with(region(), 2, &mut annotator_failing_at(103)).unwrap();
    let kinds: Vec<&str> = calls
        .records
        .iter()
        .map(|r| match r {
            PendingRecord::Finished(_) => "finished",
            PendingRecord::Deferred(_) => "deferred",
            PendingRecord::Failed(_) => "failed",
        })
        .collect();
    assert_eq!(kinds, ["deferred", "failed"]);
    // The ordered stage: the `*` event's own error comes first ...
    let err = after_deletion()
        .emit_region_with(calls, 2, &mut annotator_failing_at(101), &mut rng)
        .unwrap_err();
    assert_eq!(err.to_string(), "annotation at 101");
    // ... and without it, the region stage's error is raised in its place.
    let calls = finish_events_with(region(), 2, &mut annotator_failing_at(103)).unwrap();
    let err = after_deletion()
        .emit_region_with(calls, 2, &mut annotator_failing_at(-1), &mut rng)
        .unwrap_err();
    assert_eq!(err.to_string(), "annotation at 103");
}

#[test]
fn deletion_dropped_by_qual_drops_the_star_record() {
    // PLs 0,0,0: QUAL below 30, no call, no deletion recorded
    let (stage_outputs, out) = deletion_then_star(vec![0, 0, 0]);
    assert!(stage_outputs[0].is_empty());
    assert!(matches!(&stage_outputs[1][..], [Seen::Deferred(_)]));
    // the `*` is spurious: the site is called without it
    let got: Vec<(i32, String)> = out.iter().map(|v| (v.start, alleles_text(v))).collect();
    assert_eq!(got, [(101, "C*,T".to_string())]);
}

/// A het call `A,C` with QUAL `qual` and AD 1,1: QD = qual / 2.
fn qd_call(qual: f64) -> VariantContext {
    let alleles = vec![parse_allele("A*"), parse_allele("C")];
    let mut vc = VariantContext::new(0, 10, 10, alleles).unwrap();
    vc.qual = Some(qual);
    vc.genotype = Some(Genotype {
        alleles: vec![Some(0), Some(1)],
        pl: Some(vec![900, 0, 900]),
        ad: Some(vec![1, 1]),
        dp: Some(2),
        gq: Some(99),
        ..Default::default()
    });
    vc
}

/// The QD written for a `Finished` call of QUAL `qual` (depth 2), and whether it drew.
fn finished_qd(qual: f64) -> (QdValue, String, bool) {
    let vc = qd_call(qual);
    let lk = AlleleLikelihoods::new(vc.alleles.clone(), Some(0), Vec::<Arc<HcRead>>::new());
    let qd = qual_by_depth::qd_value(&vc, &lk);
    let calls = RegionCalls {
        records: vec![PendingRecord::Finished(FinishedCall {
            vc,
            deletion_sizes: Vec::new(),
            call_contig: 0,
            call_start: 10,
            qd,
            called_haplotypes: Vec::new(),
        })],
        ..Default::default()
    };
    let mut stage = OutputStage::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let out = stage
        .emit_region(calls, 2, AnnotationOptions::default(), &mut rng)
        .unwrap();
    let written = match out[0].info.get(QUAL_BY_DEPTH_KEY) {
        Some(InfoValue::Str(s)) => s.clone(),
        other => panic!("QD {other:?}"),
    };
    (qd, written, rng != JavaRandom::new(GATK_RANDOM_SEED))
}

#[test]
fn finished_qd_fixup_boundary() {
    let mut r = JavaRandom::new(GATK_RANDOM_SEED);
    let drawn = rgatk_java::jformat::format_fixed(30.0 + r.next_gaussian() * 3.0, 2);
    assert_eq!(
        finished_qd(70.0),
        (QdValue::NeedsFixup, drawn.clone(), true)
    );
    assert_eq!(
        finished_qd(69.98),
        (QdValue::Fixed(69.98 / 2.0), "34.99".to_string(), false)
    );
    let (qd, written, drew) = finished_qd(f64::NAN);
    assert_eq!((qd, written, drew), (QdValue::NeedsFixup, drawn, true));
}

/// `-AX QualByDepth`: no QD key in a `Finished` call and no draw.
#[test]
fn excluded_qd_neither_writes_nor_draws() {
    let options = AnnotationOptions {
        exclude_qual_by_depth: true,
        ..Default::default()
    };
    let calls = RegionCalls {
        records: vec![PendingRecord::Finished(FinishedCall {
            vc: qd_call(70.0),
            deletion_sizes: Vec::new(),
            call_contig: 0,
            call_start: 10,
            qd: QdValue::None,
            called_haplotypes: Vec::new(),
        })],
        ..Default::default()
    };
    let mut stage = OutputStage::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let out = stage.emit_region(calls, 2, options, &mut rng).unwrap();
    assert!(!out[0].info.contains_key(QUAL_BY_DEPTH_KEY));
    assert_eq!(rng, JavaRandom::new(GATK_RANDOM_SEED));
}

#[test]
fn output_stage_is_send() {
    fn send<T: Send>() {}
    send::<OutputStage>();
}
