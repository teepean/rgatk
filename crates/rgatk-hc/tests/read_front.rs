//! The read front (`rgatk_hc::read_front`) against the sequential reader.
//!
//! The front predicts, from the reads alone, the point of `run_shard`'s loop at which today's
//! sequential reader submits each read to the downsampler, and where it collects a malformed
//! read. These tests drive a front over the same filtered stream as `find_regions_traced` and
//! compare its points with the sequential reader's trace on every fixture.

mod common;

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};

use common::clipgen::{build, gen_region, gen_single};
use common::readergen::{bam_for, bam_from_sam_text, hc_fixture, reader_case, reader_cases};
use common::vcfcases::{self, root};
use common::{XorShift64, SEED};
use rgatk_common::reference::{self, Reference};
use rgatk_hc::pileup::{context_span, first_step_error, is_base_inside_adaptor, ReadSamples};
use rgatk_hc::read_front::{Phase, Point, ReadFront};
use rgatk_hc::regions::RunRandom;
use rgatk_hc::{
    find_regions_traced, iupac_transform, padded, parse_intervals, passes_hc_filters,
    whole_contigs_in_reads_order, HcError, HcRead, Interval, PositionalDownsampler, ReadSource,
    ReaderHooks, TraceEvent,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

/// Every read of `sam` (a fixture file name) as the reader decodes it, unfiltered.
fn fixture_reads(sam: &str, reference: &str) -> Vec<HcRead> {
    let dir = tempfile::tempdir().unwrap();
    let text = fs::read_to_string(hc_fixture(sam)).unwrap();
    let bam = bam_from_sam_text(dir.path(), sam.trim_end_matches(".sam"), &text);
    reads_of(&bam, &hc_fixture(reference), false)
}

/// Every read of `bam`, whole contigs in reads-header order; `engine`: only those the
/// HaplotypeCaller filters keep, after the IUPAC transform.
fn reads_of(bam: &Path, reference: &Path, engine: bool) -> Vec<HcRead> {
    let reference = reference::open(reference).unwrap();
    let mut source = ReadSource::open(bam, None, &reference).unwrap();
    let header = source.header().clone();
    let intervals = whole_contigs_in_reads_order(&mut source, &reference).unwrap();
    let mut out = Vec::new();
    for iv in intervals {
        for r in source.query(iv.contig, &[iv]).unwrap() {
            let mut r = r.unwrap();
            if engine {
                iupac_transform(&mut r).unwrap();
                if !passes_hc_filters(&r, &header) {
                    continue;
                }
            }
            out.push(r);
        }
    }
    out
}

fn check_context_span(read: &HcRead) {
    let want: Vec<i32> = (read.start..=read.end)
        .filter(|&p| !is_base_inside_adaptor(read, p))
        .collect();
    let got: Vec<i32> = match context_span(read) {
        Some((lo, hi)) => (lo..=hi).collect(),
        None => Vec::new(),
    };
    assert_eq!(
        got,
        want,
        "{} {}-{} flags {} mate {:?} tlen {}",
        read.name_str(),
        read.start,
        read.end,
        read.flags,
        read.mate_start,
        read.template_len
    );
}

#[test]
fn context_span_matches_the_adaptor_rule() {
    let mut n = 0;
    let mut cut = 0;
    let mut check = |read: &HcRead| {
        check_context_span(read);
        n += 1;
        if context_span(read) != Some((read.start, read.end)) {
            cut += 1;
        }
    };
    let mut g = XorShift64::new(SEED ^ 0xC0E7);
    for _ in 0..20_000 {
        check(&build(&gen_single(&mut g)));
    }
    for _ in 0..500 {
        for s in &gen_region(&mut g).reads {
            check(&build(s));
        }
    }
    for read in fixture_reads("adaptor.sam", "ref.fa") {
        check(&read);
    }
    for read in fixture_reads("pairs.sam", "ref_asm.fa") {
        check(&read);
    }
    let dir = tempfile::tempdir().unwrap();
    for name in ["adaptor_only", "reverse_adaptor"] {
        let bam = bam_for(&reader_case(name), dir.path());
        let reads = reads_of(&bam, &common::readergen::reference_path(), false);
        let one_base = reads
            .iter()
            .filter(|r| matches!(context_span(r), Some((lo, hi)) if hi - lo <= 1))
            .count();
        assert!(one_base > 0, "{name}: no read cut to one or two bases");
        for read in &reads {
            check(read);
        }
    }
    assert!(n > 25_000 && cut > 1_000, "{n} reads, {cut} cut");
}

/// The run's generator, counting its draws.
struct Counting(JavaRandom, usize);

impl RunRandom for Counting {
    fn next_int_bounded(&mut self, bound: i32) -> i32 {
        self.1 += 1;
        self.0.next_int_bounded(bound)
    }
}

#[test]
fn would_draw_is_true_exactly_when_submit_draws() {
    let dir = tempfile::tempdir().unwrap();
    let mut drawing = 0;
    for (sam, reference) in [("downsample.sam", "ref.fa"), ("deep_qd.sam", "ref_asm.fa")] {
        let text = fs::read_to_string(hc_fixture(sam)).unwrap();
        let bam = bam_from_sam_text(dir.path(), sam.trim_end_matches(".sam"), &text);
        let mut rng = Counting(JavaRandom::new(GATK_RANDOM_SEED), 0);
        let mut ds = PositionalDownsampler::new(50);
        for read in reads_of(&bam, &hc_fixture(reference), true) {
            let predicted = ds.would_draw(&read);
            let before = rng.1;
            ds.submit(read, &mut rng).unwrap();
            assert_eq!(predicted, rng.1 > before, "{sam}: draw {before}");
            drawing += usize::from(predicted);
            ds.drain_ready().for_each(drop);
        }
    }
    assert!(drawing >= 20, "{drawing} drawing submits");
}

// ---------------------------------------------------------------------------------------------
// The front against the sequential reader's trace
// ---------------------------------------------------------------------------------------------

/// One reads file with its reference and `-L` values (none: whole contigs).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Input {
    bam: PathBuf,
    reference: PathBuf,
    intervals: Vec<String>,
}

/// The `-L` values of a case's arguments, a file value made absolute.
fn l_args(args: &[String]) -> Vec<String> {
    args.chunks(2)
        .filter(|pair| pair[0] == "-L")
        .map(|pair| {
            if pair[1].starts_with("tests/") {
                root().join(&pair[1]).to_string_lossy().into_owned()
            } else {
                pair[1].clone()
            }
        })
        .collect()
}

/// The region-golden cases of `tests/fixtures/hc/cases.tsv`.
fn region_golden_inputs() -> Vec<Input> {
    let text = fs::read_to_string(root().join("tests/fixtures/hc/cases.tsv")).unwrap();
    let inputs = root().join("tests/golden/hc/inputs");
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let bam = match f[3] {
                "bam" => inputs.join(format!("{}.bam", f[1])),
                "cram" => inputs.join(format!("{}.cram", f[1])),
                "bam-noindex" => inputs.join(format!("{}.noindex.bam", f[1])),
                other => panic!("unknown input kind {other}"),
            };
            let args: Vec<String> = if f[6] == "-" {
                Vec::new()
            } else {
                f[6].split(' ').map(str::to_string).collect()
            };
            Input {
                bam,
                reference: hc_fixture(f[2]),
                intervals: l_args(&args),
            }
        })
        .collect()
}

/// What one side saw: every submit as (start, at, phase), every group's first drawing submit as
/// (start, at), the downsample events, and the error's point.
#[derive(Debug, Default, PartialEq, Eq)]
struct Seen {
    submits: Vec<(i32, i32, Phase)>,
    draws: Vec<(i32, i32)>,
    events: Vec<(usize, i32, usize, usize)>,
    error: Option<(i32, Phase)>,
}

fn open(input: &Input) -> Option<(Reference, ReadSource, Vec<Interval>)> {
    let reference = reference::open(&input.reference).ok()?;
    let mut source = ReadSource::open(&input.bam, None, &reference).ok()?;
    let intervals = if input.intervals.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference).ok()?
    } else {
        parse_intervals(&input.intervals, &reference.dictionary()).ok()?
    };
    Some((reference, source, intervals))
}

/// The sequential reader's trace, and its result.
fn traced(input: &Input) -> Option<(Seen, Result<(), HcError>)> {
    let (reference, mut source, intervals) = open(input)?;
    let mut seen = Seen::default();
    let mut errors = 0;
    let mut record = |e: TraceEvent| match e {
        TraceEvent::Submit { start, at, phase } => seen.submits.push((start, at, phase)),
        TraceEvent::Draw { start, at, .. } => seen.draws.push((start, at)),
        TraceEvent::Error { at, phase } => {
            errors += 1;
            seen.error = Some((at, phase));
        }
    };
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let result = find_regions_traced(
        &mut source,
        &reference,
        &intervals,
        2,
        &mut rng,
        &mut |_, _| Ok(()),
        &mut ReaderHooks {
            trace: Some(&mut record),
            contig_len_cap: None,
        },
    );
    assert_eq!(
        errors,
        usize::from(result.is_err()),
        "{input:?}: one Error event"
    );
    let result = result.map(|stats| {
        seen.events = stats
            .downsample_events
            .iter()
            .map(|e| (e.contig, e.start, e.reads_seen, e.draws))
            .collect();
    });
    Some((seen, result))
}

/// What a [`ReadFront`] per shard predicts over the same filtered stream; also every
/// malformed read's predicted collection, in arrival order.
fn predicted(input: &Input) -> Option<(Seen, Vec<(Point, String)>)> {
    let (reference, mut source, intervals) = open(input)?;
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut seen = Seen::default();
    let mut malformed = Vec::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut rest = &intervals[..];
    'shards: while let Some(first) = rest.first() {
        let n = rest.iter().take_while(|i| i.contig == first.contig).count();
        let (shard, tail) = rest.split_at(n);
        rest = tail;
        let contig = first.contig;
        let Some(reads_id) = source.reads_contig(contig) else {
            seen.error = Some((shard[0].start, Phase::Setup));
            break;
        };
        let contig_len = usize::from(header.reference_sequences()[reads_id].length()) as i32;
        let merged = padded(shard, 0, contig_len);
        let padded_intervals = padded(&merged, 100, contig_len);
        if reference.contig_bases_shared(&names[contig]).is_err() {
            seen.error = Some((merged[0].start, Phase::Setup));
            break;
        }
        let query = match source.query(contig, &padded_intervals) {
            Ok(q) => q,
            Err(_) => {
                seen.error = Some((merged[0].start, Phase::Setup));
                break;
            }
        };
        let mut front = ReadFront::new(&merged).with_samples(ReadSamples::from_header(&header));
        let mut drawn = None;
        for item in query {
            let at = front.next_submit();
            let read = match item.and_then(|mut r| iupac_transform(&mut r).map(|()| r)) {
                Ok(read) => read,
                Err(_) => {
                    seen.error = Some((at.at, at.phase));
                    break 'shards;
                }
            };
            if !passes_hc_filters(&read, &header) {
                continue;
            }
            seen.submits.push((read.start, at.at, at.phase));
            if front.would_draw(&read) && drawn != Some(read.start) {
                drawn = Some(read.start);
                seen.draws.push((read.start, at.at));
            }
            if front.submit(read, &mut rng).is_err() {
                seen.error = Some((at.at, at.phase));
                break 'shards;
            }
            take_malformed(&mut front, &mut malformed);
        }
        front.finish().unwrap();
        take_malformed(&mut front, &mut malformed);
        assert_eq!(front.final_before(), i32::MAX);
        seen.events.extend(
            front
                .events()
                .iter()
                .map(|e| (contig, e.start, e.reads_seen, e.draws)),
        );
    }
    Some((seen, malformed))
}

fn take_malformed(front: &mut ReadFront, out: &mut Vec<(Point, String)>) {
    for arrived in front.take_arrived() {
        if let Some((point, err)) = arrived.malformed {
            out.push((point, err.to_string()));
        }
    }
}

/// Every input of the core check, each once.
fn inputs(dir: &Path) -> Vec<Input> {
    let mut set = BTreeSet::new();
    for case in vcfcases::cases().iter().chain(&vcfcases::gvcf_cases()) {
        // its unknown-sample read fails where LIBS collects it (`unknown_sample_collect_point`)
        if case.fixture == "rg_missing" {
            continue;
        }
        set.insert(Input {
            bam: vcfcases::input(case),
            reference: hc_fixture(&case.reference),
            intervals: l_args(&case.args),
        });
    }
    set.extend(region_golden_inputs());
    for sam in ["handoff.sam", "lookahead.sam"] {
        let text = fs::read_to_string(hc_fixture(sam)).unwrap();
        set.insert(Input {
            bam: bam_from_sam_text(dir, sam.trim_end_matches(".sam"), &text),
            reference: hc_fixture("ref_asm.fa"),
            intervals: Vec::new(),
        });
    }
    for case in reader_cases() {
        if case.name == "unsorted" || case.name.starts_with("malformed") {
            continue;
        }
        set.insert(Input {
            bam: bam_for(&case, dir),
            reference: common::readergen::reference_path(),
            intervals: case.intervals.clone(),
        });
    }
    set.into_iter().collect()
}

#[test]
fn read_front_predicts_sequential_submits() {
    let dir = tempfile::tempdir().unwrap();
    let inputs = inputs(dir.path());
    assert!(inputs.len() >= 60, "{} inputs", inputs.len());
    let (mut compared, mut submits, mut failed) = (0, 0, 0);
    let mut draw_phases = BTreeSet::new();
    for input in &inputs {
        let Some((trace, result)) = traced(input) else {
            assert!(predicted(input).is_none(), "{input:?}");
            continue;
        };
        let (front, malformed) = predicted(input).unwrap();
        assert!(malformed.is_empty(), "{input:?}: {malformed:?}");
        assert_eq!(front.submits, trace.submits, "{input:?}: submits");
        assert_eq!(front.draws, trace.draws, "{input:?}: draws");
        assert_eq!(front.error, trace.error, "{input:?}: error");
        if result.is_ok() {
            assert_eq!(front.events, trace.events, "{input:?}: downsample events");
        } else {
            failed += 1;
        }
        for &(start, at) in &front.draws {
            let phase = front
                .submits
                .iter()
                .find(|s| (s.0, s.1) == (start, at))
                .unwrap()
                .2;
            draw_phases.insert(phase);
        }
        compared += 1;
        submits += front.submits.len();
    }
    assert!(
        compared >= 55 && submits > 10_000,
        "{compared} inputs, {submits} submits"
    );
    assert!(failed >= 2, "{failed} failing inputs");
    assert_eq!(
        draw_phases,
        BTreeSet::from([Phase::Setup, Phase::Pre, Phase::Post]),
        "groups draw in every phase"
    );
}

#[test]
fn malformed_collect_point() {
    let dir = tempfile::tempdir().unwrap();
    for (name, collected) in [("malformed", true), ("malformed_unreached", false)] {
        let case = reader_case(name);
        let input = Input {
            bam: bam_for(&case, dir.path()),
            reference: common::readergen::reference_path(),
            intervals: case.intervals.clone(),
        };
        let (trace, result) = traced(&input).unwrap();
        let (front, malformed) = predicted(&input).unwrap();
        // The sequential reader stops at its error; the front submits on to the end.
        let n = trace.submits.len();
        assert_eq!(trace.submits, front.submits[..n], "{name}");
        if let Some(error) = trace.error {
            assert!(trace.submits.iter().all(|s| (s.1, s.2) <= error), "{name}");
            assert!(
                front.submits[n..].iter().all(|s| (s.1, s.2) >= error),
                "{name}"
            );
        }
        let first = malformed.first();
        assert_eq!(first.is_some(), collected, "{name}: {malformed:?}");
        assert_eq!(first.is_none(), result.is_ok(), "{name}: {result:?}");
        if let Some((point, message)) = first {
            assert_eq!(Some((point.at, point.phase)), trace.error, "{name}");
            assert_eq!(*message, result.unwrap_err().to_string(), "{name}");
            assert!(message.contains("read starts with deletion"), "{message}");
        }
    }
}

/// A read whose read group is not in the header (`rg_missing`, the normal-mode golden of
/// GATK's `SamplePartitioner` error) fails where LIBS collects it, as a malformed read does: the
/// front names the sequential reader's error point and text. With a malformed read put before it
/// in its start group, the sample error still comes first (`collectPendingReads` submits the
/// whole group before stepping any read), in both readers.
#[test]
fn unknown_sample_collect_point() {
    let dir = tempfile::tempdir().unwrap();
    let sam = fs::read_to_string(hc_fixture("rg_missing.sam")).unwrap();
    let bad = sam
        .lines()
        .find(|l| l.starts_with("hp0250\t"))
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect::<Vec<_>>();
    // a malformed read (it passes the filters; LIBS fails on it) at the same start, first
    let mut malformed = bad.clone();
    malformed[0] = "bad".to_owned();
    malformed[5] = "1P2D100M".to_owned();
    malformed[11] = "RG:Z:rg1".to_owned();
    let both: String = sam
        .lines()
        .flat_map(|l| {
            if l.starts_with("hp0250\t") {
                vec![malformed.join("\t"), l.to_owned()]
            } else {
                vec![l.to_owned()]
            }
        })
        .map(|l| l + "\n")
        .collect();
    for (name, text) in [("rg_missing", sam), ("rg_missing_malformed", both)] {
        let input = Input {
            bam: bam_from_sam_text(dir.path(), name, &text),
            reference: hc_fixture("ref_asm.fa"),
            intervals: Vec::new(),
        };
        let (trace, result) = traced(&input).unwrap();
        let (front, malformed) = predicted(&input).unwrap();
        let n = trace.submits.len();
        assert_eq!(trace.submits, front.submits[..n], "{name}");
        let error = result.unwrap_err();
        assert!(
            matches!(error, HcError::UnknownReadSample { sample: None }),
            "{name}: {error:?}"
        );
        let (point, message) = malformed.first().expect("a collect point");
        assert_eq!(Some((point.at, point.phase)), trace.error, "{name}");
        assert_eq!(*message, error.to_string(), "{name}");
        assert_eq!(malformed.len(), 1, "{name}: {malformed:?}");
    }
}

/// The reader cases do what they are for: the malformed read fails only where LIBS reaches it,
/// and the unsorted read fails at its submit.
#[test]
fn reader_cases_reach_their_errors() {
    let dir = tempfile::tempdir().unwrap();
    for case in reader_cases() {
        let input = Input {
            bam: bam_for(&case, dir.path()),
            reference: common::readergen::reference_path(),
            intervals: case.intervals.clone(),
        };
        let (trace, result) = traced(&input).unwrap();
        match case.name {
            "malformed" => assert!(
                matches!(result, Err(HcError::MalformedRead { .. })),
                "{result:?}"
            ),
            "unsorted" => {
                assert!(
                    matches!(result, Err(HcError::UnsortedReads { .. })),
                    "{result:?}"
                );
                let (front, _) = predicted(&input).unwrap();
                assert_eq!(front.error, trace.error);
                assert_eq!(front.submits, trace.submits);
            }
            _ => assert!(result.is_ok(), "{}: {result:?}", case.name),
        }
    }
}

/// The test-only contig-length cap reaches the past-the-reference-end error, traced at the
/// locus's reference check (after its pull, before its look-ahead).
#[test]
fn contig_len_cap_reaches_the_reference_end_error() {
    let dir = tempfile::tempdir().unwrap();
    let case = reader_case("single_locus");
    let bam = bam_for(&case, dir.path());
    let reference = reference::open(&common::readergen::reference_path()).unwrap();
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let intervals = parse_intervals(&case.intervals, &reference.dictionary()).unwrap();
    let mut events = Vec::new();
    let mut record = |e: TraceEvent| events.push(e);
    let err = find_regions_traced(
        &mut source,
        &reference,
        &intervals,
        2,
        &mut JavaRandom::new(GATK_RANDOM_SEED),
        &mut |_, _| Ok(()),
        &mut ReaderHooks {
            trace: Some(&mut record),
            contig_len_cap: Some(1499),
        },
    )
    .unwrap_err();
    assert_eq!(
        err.to_string(),
        HcError::Interval("chrA:1500 is past the end of the reference contig".into()).to_string()
    );
    assert_eq!(
        events.last(),
        Some(&TraceEvent::Error {
            at: 1500,
            phase: Phase::Pre
        })
    );
    assert!(events.iter().any(|e| matches!(e, TraceEvent::Draw { .. })));
}

#[test]
fn first_step_error_is_the_collection_error() {
    let dir = tempfile::tempdir().unwrap();
    let bam = bam_for(&reader_case("malformed"), dir.path());
    let reads = reads_of(&bam, &common::readergen::reference_path(), true);
    let bad: Vec<String> = reads
        .iter()
        .filter_map(|r| first_step_error(r).map(|e| format!("{} {e}", r.name_str())))
        .collect();
    assert_eq!(bad.len(), 1, "{bad:?}");
    assert!(
        bad[0].starts_with("bad Read bad is malformed: read starts with deletion"),
        "{bad:?}"
    );
}
