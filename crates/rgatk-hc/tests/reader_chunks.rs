//! The chunked reader (`rgatk_hc::chunked`) against the sequential one (`find_regions_traced`
//! on one thread, the oracle): the same regions with the same reads, indices and downsample
//! events, and the same error at the same point in region order, at every worker count, chunking
//! and generator mode; bounded and without deadlock on deep input under the smallest bounds; and
//! the GVCF goldens with tiny chunks.

mod common;

use std::cell::RefCell;
use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::mpsc;
use std::time::Duration;

use common::chunked::{regions_on_threads, Held, CHUNKINGS};
use common::readergen::{
    bam_for, bam_from_sam_text, error_cases, hc_fixture, reader_case, reader_cases, ReaderCase,
};
use common::vcfcases::{self, check_cases, gvcf_cases, root};
use rgatk_common::reference::{self, Reference};
use rgatk_hc::chunked::{ChunkStats, Chunking};
use rgatk_hc::par::RngMode;
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_front::{Phase, Point, ReadFront};
use rgatk_hc::regions::AssemblyRegion;
use rgatk_hc::{
    find_regions_traced, iupac_transform, padded, parse_intervals, passes_hc_filters,
    run_haplotype_caller, whole_contigs_in_reads_order, CellRandom, HcError, Interval, ReadSource,
    ReaderHooks, TraceEvent,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

const WORKERS: [usize; 4] = [1, 2, 3, 8];
const MODES: [RngMode; 2] = [RngMode::Barrier, RngMode::ReaderOnly];

/// One reads file with its reference and `-L` values (none: whole contigs).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Input {
    bam: PathBuf,
    reference: PathBuf,
    intervals: Vec<String>,
}

impl Input {
    fn of_case(case: &ReaderCase, dir: &Path) -> Input {
        Input {
            bam: bam_for(case, dir),
            reference: common::readergen::reference_path(),
            intervals: case.intervals.clone(),
        }
    }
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

/// The region-golden inputs of `tests/fixtures/hc/cases.tsv`.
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

/// The inputs of `tests/read_front.rs`' `read_front_predicts_sequential_submits`, each once.
fn inputs(dir: &Path) -> Vec<Input> {
    let mut set = BTreeSet::new();
    for case in vcfcases::cases().iter().chain(&gvcf_cases()) {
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
        set.insert(Input::of_case(&case, dir));
    }
    set.into_iter().collect()
}

/// The input opened: its reference, reads and intervals; an error opening any of them.
fn open(input: &Input) -> Result<(Reference, ReadSource, Vec<Interval>), HcError> {
    let reference = reference::open(&input.reference)?;
    let mut source = ReadSource::open(&input.bam, None, &reference)?;
    let intervals = if input.intervals.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference)?
    } else {
        parse_intervals(&input.intervals, &reference.dictionary())?
    };
    Ok((reference, source, intervals))
}

/// A region as handed out: its index, span, padded span and read names in order.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Row {
    index: u64,
    span: RegionSpan,
    padded: (i32, i32),
    reads: Vec<String>,
}

fn row(region: &AssemblyRegion, index: u64) -> Row {
    Row {
        index,
        span: region.span,
        padded: (region.padded_start, region.padded_end),
        reads: region.reads.iter().map(|r| r.name_str()).collect(),
    }
}

/// What a run gave: the regions handed out (all of them, for the oracle; those through the
/// ordered stage, for a threaded run), the downsample events, and the outcome (error text).
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    rows: Vec<Row>,
    events: Vec<(usize, i32, usize, usize)>,
    result: Result<(), String>,
}

/// The sequential reader on one thread, with `cap` as the reference cap.
fn one_thread(input: &Input, cap: Option<usize>) -> Option<Outcome> {
    let (reference, mut source, intervals) = open(input).ok()?;
    let mut rows = Vec::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let result = find_regions_traced(
        &mut source,
        &reference,
        &intervals,
        2,
        &mut rng,
        &mut |region, index| {
            rows.push(row(&region, index));
            Ok(())
        },
        &mut ReaderHooks {
            trace: None,
            contig_len_cap: cap,
        },
    );
    Some(outcome(rows, result))
}

fn outcome(rows: Vec<Row>, result: Result<rgatk_hc::RegionRunStats, HcError>) -> Outcome {
    match result {
        Ok(stats) => Outcome {
            rows,
            events: stats
                .downsample_events
                .iter()
                .map(|e| (e.contig, e.start, e.reads_seen, e.draws))
                .collect(),
            result: Ok(()),
        },
        Err(e) => Outcome {
            rows,
            events: Vec::new(),
            result: Err(e.to_string()),
        },
    }
}

/// Which region's work fails, with `HcError::Internal("injected at j")`.
#[derive(Clone, Copy)]
enum Inject<'a> {
    None,
    /// Region `j` of the oracle's regions (`spans`): the one with its span.
    At(u64, &'a [RegionSpan]),
    /// Any region after the oracle's `spans` (index `spans.len()` or later).
    After(&'a [RegionSpan]),
}

impl Inject<'_> {
    fn fails(self, span: &RegionSpan) -> Option<u64> {
        match self {
            Inject::None => None,
            Inject::At(j, spans) => (spans[j as usize] == *span).then_some(j),
            Inject::After(spans) => (!spans.contains(span)).then_some(spans.len() as u64),
        }
    }
}

/// The chunked reader on `workers` workers, with a work stage that fails as `inject` says.
/// Also the reader's statistics, on success.
fn threaded(
    input: &Input,
    cap: Option<usize>,
    workers: usize,
    chunking: Chunking,
    mode: RngMode,
    inject: Inject<'_>,
) -> (Outcome, Option<ChunkStats>) {
    let (reference, mut source, intervals) = open(input).expect("opens as on one thread");
    let mut rows = Vec::new();
    let result = regions_on_threads(
        &mut source,
        &reference,
        &intervals,
        2,
        workers,
        chunking,
        mode,
        &mut ReaderHooks {
            trace: None,
            contig_len_cap: cap,
        },
        |region| {
            if let Some(j) = inject.fails(&region.span) {
                return Err(HcError::Internal(format!("injected at {j}")));
            }
            // The index is the region's place in the ordered stage's order, set there.
            Ok(Held(row(region, u64::MAX)))
        },
        |held, turn| {
            // A sink that draws nothing (the draw rule comes with the VCF catch-up).
            drop(turn);
            let mut r = held.0;
            r.index = rows.len() as u64;
            rows.push(r);
            Ok(())
        },
    );
    let chunks = result.as_ref().ok().map(|(_, c, _)| *c);
    (outcome(rows, result.map(|(stats, _, _)| stats)), chunks)
}

/// Compares `outcome` with `oracle`, for the regions through the ordered stage.
fn same(oracle: &Outcome, outcome: &Outcome, what: &str) {
    assert_eq!(outcome.result, oracle.result, "{what}: outcome");
    // Every region handed out before an error comes through the ordered stage first.
    assert_eq!(outcome.rows, oracle.rows, "{what}: regions");
    assert_eq!(outcome.events, oracle.events, "{what}: downsample events");
}

#[test]
fn regions_match_one_thread() {
    let dir = tempfile::tempdir().unwrap();
    let inputs = inputs(dir.path());
    assert!(inputs.len() >= 60, "{} inputs", inputs.len());
    let (mut compared, mut regions, mut failing) = (0, 0, 0);
    for input in &inputs {
        let Some(oracle) = one_thread(input, None) else {
            continue;
        };
        for workers in WORKERS {
            for (name, chunking) in CHUNKINGS {
                for mode in MODES {
                    let (got, _) = threaded(input, None, workers, chunking, mode, Inject::None);
                    let what = format!("{input:?} {workers} workers, {name}, {mode:?}");
                    same(&oracle, &got, &what);
                }
            }
        }
        compared += 1;
        regions += oracle.rows.len();
        failing += usize::from(oracle.result.is_err());
    }
    assert!(
        compared >= 55 && regions > 1_000,
        "{compared} inputs, {regions} regions"
    );
    assert!(failing >= 2, "{failing} failing inputs");
}

/// The inputs of the error test: the reader cases that fail, or reach a malformed read, the
/// error cases, and `gvcf_allref.bam` with the reference capped inside its interval (the
/// past-the-reference-end error).
fn error_inputs(dir: &Path) -> Vec<(String, Input, Option<usize>)> {
    let mut out = Vec::new();
    for name in ["malformed", "unsorted", "malformed_unreached"] {
        out.push((
            name.to_string(),
            Input::of_case(&reader_case(name), dir),
            None,
        ));
    }
    for case in error_cases() {
        out.push((case.name.to_string(), Input::of_case(&case, dir), None));
    }
    // The first locus past the (capped) reference, with a malformed read collected at its pull:
    // the pull comes before the reference check.
    out.push((
        "malformed_first capped".to_string(),
        Input::of_case(
            error_cases()
                .iter()
                .find(|c| c.name == "malformed_first")
                .unwrap(),
            dir,
        ),
        Some(499),
    ));
    out.push((
        "gvcf_allref capped".to_string(),
        Input {
            bam: root().join("tests/golden/hc/inputs/gvcf_allref.bam"),
            reference: hc_fixture("ref_asm.fa"),
            intervals: vec!["chrA:1-3000".to_string()],
        },
        Some(2000),
    ));
    out
}

/// Review Focus 3: the same error (or none) at the same point in region order. With region `N`
/// the first the oracle does not hand out, a work error injected at region `N − 1` is the run's
/// error (so region `N − 1` is handed out before the reader's error), and one injected at
/// region `N` or later is not (so no region after `N − 1` is).
#[test]
fn reader_errors_match_one_thread() {
    let dir = tempfile::tempdir().unwrap();
    let mut errors = BTreeSet::new();
    for (name, input, cap) in error_inputs(dir.path()) {
        let oracle = one_thread(&input, cap).expect("opens");
        if name == "malformed_first capped" {
            // The pull at the first locus, not its reference check, fails.
            let error = oracle.result.as_ref().unwrap_err();
            assert!(error.contains("read starts with deletion"), "{error}");
        }
        if let Err(e) = &oracle.result {
            errors.insert(e.split(':').next().unwrap().to_string());
        }
        let spans: Vec<RegionSpan> = oracle.rows.iter().map(|r| r.span).collect();
        let n = spans.len() as u64;
        for workers in WORKERS {
            for (chunking_name, chunking) in CHUNKINGS {
                for mode in MODES {
                    let what = format!("{name}: {workers} workers, {chunking_name}, {mode:?}");
                    let (got, _) = threaded(&input, cap, workers, chunking, mode, Inject::None);
                    same(&oracle, &got, &what);
                    let (got, _) =
                        threaded(&input, cap, workers, chunking, mode, Inject::After(&spans));
                    assert_eq!(got.result, oracle.result, "{what}: injected at {n}");
                    if n > 0 {
                        let (got, _) = threaded(
                            &input,
                            cap,
                            workers,
                            chunking,
                            mode,
                            Inject::At(n - 1, &spans),
                        );
                        assert_eq!(
                            got.result,
                            Err(HcError::Internal(format!("injected at {}", n - 1)).to_string()),
                            "{what}: injected at {}",
                            n - 1
                        );
                    }
                }
            }
        }
    }
    // Malformed reads, unsorted input and the reference end all fail somewhere.
    assert!(errors.len() >= 3, "{errors:?}");
}

/// The error cases do what they are for: the read front puts their malformed reads at the
/// collection points named, and `error_tie`'s two errors at one point, the unsorted read's fill
/// before the malformed read's collection (which the oracle confirms).
#[test]
fn error_cases_reach_their_points() {
    let dir = tempfile::tempdir().unwrap();
    for case in error_cases() {
        let input = Input::of_case(&case, dir.path());
        let (collects, submit_error) = front_points(&input);
        let oracle = one_thread(&input, None).unwrap();
        let first = collects.first().copied();
        match case.name {
            "malformed_first" | "malformed_at_first" => {
                let p = first.expect("collected");
                assert_eq!((p.at, p.phase), (500, Phase::Pre), "{p:?}");
            }
            "malformed_last_group" => {
                let p = first.expect("collected");
                assert_eq!(p.pull, u64::MAX, "{p:?}");
            }
            "malformed_shared_start" => {
                assert!(first.is_some());
            }
            "error_tie" => {
                let (p, e) = (first.expect("collected"), submit_error.expect("unsorted"));
                assert_eq!(
                    (p.at, p.phase, p.pull),
                    (e.at, e.phase, e.pull),
                    "{p:?} {e:?}"
                );
                assert!(e < p, "the fill comes first");
                let error = oracle.result.as_ref().unwrap_err();
                assert!(error.contains("must be coordinate sorted"), "{error}");
                continue;
            }
            "unsorted_at_end" => {
                let e = submit_error.expect("unsorted");
                assert_eq!((e.at, e.phase), (1000, Phase::Post), "{e:?}");
                let error = oracle.result.as_ref().unwrap_err();
                assert!(error.contains("must be coordinate sorted"), "{error}");
                continue;
            }
            other => panic!("{other}"),
        }
        assert!(
            oracle
                .result
                .as_ref()
                .unwrap_err()
                .contains("read starts with deletion"),
            "{}: {:?}",
            case.name,
            oracle.result
        );
    }
}

/// A [`ReadFront`] per shard over `input`'s filtered stream: the collection points of its
/// malformed reads, and the point of a submit the downsampler rejected.
fn front_points(input: &Input) -> (Vec<Point>, Option<Point>) {
    let (_reference, mut source, intervals) = open(input).unwrap();
    let header = source.header().clone();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut collects = Vec::new();
    let mut take = |front: &mut ReadFront| {
        for a in front.take_arrived() {
            if let Some((p, _)) = a.malformed {
                collects.push(p);
            }
        }
    };
    let mut rest = &intervals[..];
    while let Some(first) = rest.first() {
        let n = rest.iter().take_while(|i| i.contig == first.contig).count();
        let (shard, tail) = rest.split_at(n);
        rest = tail;
        let reads_id = source.reads_contig(first.contig).unwrap();
        let contig_len = usize::from(header.reference_sequences()[reads_id].length()) as i32;
        let merged = padded(shard, 0, contig_len);
        let query = source
            .query(first.contig, &padded(&merged, 100, contig_len))
            .unwrap();
        let mut front = ReadFront::new(&merged);
        for item in query {
            let mut read = item.unwrap();
            iupac_transform(&mut read).unwrap();
            if !passes_hc_filters(&read, &header) {
                continue;
            }
            let at = front.next_submit();
            if front.submit(read, &mut rng).is_err() {
                take(&mut front);
                return (collects, Some(at));
            }
            take(&mut front);
        }
        front.finish().unwrap();
        take(&mut front);
    }
    (collects, None)
}

/// `f()` on a thread of its own; no result within 60 s is a deadlock.
fn watched<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T {
    const WATCHDOG: Duration = Duration::from_secs(60);
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)));
    });
    match rx.recv_timeout(WATCHDOG) {
        Ok(Ok(value)) => value,
        Ok(Err(panic)) => std::panic::resume_unwind(panic),
        Err(_) => panic!("no result within {WATCHDOG:?}: a deadlock"),
    }
}

/// Review Focus 4: deep starts (thousands of reads at one start in `deep_qd`, a deep start after
/// a coverage gap in `gap_then_deep`) and the all-reference GVCF input under the smallest
/// bounds: one position per chunk, one chunk in flight, one position and one read ahead. The
/// regions are the oracle's, no run deadlocks, and at most one chunk is ever in flight.
#[test]
fn bounds_hold_without_deadlock() {
    let dir = tempfile::tempdir().unwrap();
    let inputs = vec![
        Input {
            bam: root().join("tests/golden/hc/inputs/deep_qd.bam"),
            reference: hc_fixture("ref_asm.fa"),
            intervals: Vec::new(),
        },
        Input {
            bam: root().join("tests/golden/hc/inputs/gvcf_allref.bam"),
            reference: hc_fixture("ref_asm.fa"),
            intervals: Vec::new(),
        },
        Input::of_case(&reader_case("gap_then_deep"), dir.path()),
    ];
    let tiny = CHUNKINGS[0].1;
    assert_eq!(CHUNKINGS[0].0, "tiny");
    for input in inputs {
        let oracle = one_thread(&input, None).unwrap();
        assert!(
            oracle.result.is_ok() && !oracle.rows.is_empty(),
            "{input:?}"
        );
        for workers in WORKERS {
            for mode in MODES {
                let what = format!("{input:?}: {workers} workers, {mode:?}");
                let run = input.clone();
                let (got, stats) =
                    watched(move || threaded(&run, None, workers, tiny, mode, Inject::None));
                same(&oracle, &got, &what);
                let stats = stats.unwrap();
                assert!(stats.max_in_flight <= 1, "{what}: {stats:?}");
                assert!(stats.chunks > 0, "{what}: {stats:?}");
            }
        }
    }
}

/// Every GVCF golden through `run_haplotype_caller` on threads with one- and two-position
/// chunks (and, for `tiny`, every other bound at 1).
#[test]
fn gvcf_goldens_with_tiny_chunks() {
    let cases = gvcf_cases();
    let dir = tempfile::tempdir().unwrap();
    for (name, chunking) in CHUNKINGS.into_iter().filter(|(n, _)| *n != "default") {
        for threads in [2, 3, 8] {
            let (failures, records) = check_cases(&cases, dir.path(), threads, |config| {
                let mut config = config.clone();
                config.tuning.chunking = chunking;
                run_haplotype_caller(&config)?;
                Ok(fs::read(&config.output).unwrap())
            });
            assert!(failures.is_empty(), "{name}: {}", failures.join("\n"));
            assert!(records > 9_000, "{name}: {records} records");
        }
    }
}

/// Every VCF golden through `run_haplotype_caller` on threads with one- and two-position chunks
/// (and, for `tiny`, every other bound at 1) and the default chunking: the QD fix-ups draw from
/// the generator after the downsampler's draws as GATK makes them.
#[test]
fn vcf_goldens_with_tiny_chunks() {
    let cases = vcfcases::cases();
    let dir = tempfile::tempdir().unwrap();
    for (name, chunking) in CHUNKINGS {
        for threads in [2, 3, 8] {
            let (failures, records) = check_cases(&cases, dir.path(), threads, |config| {
                let mut config = config.clone();
                config.tuning.chunking = chunking;
                run_haplotype_caller(&config)?;
                Ok(fs::read(&config.output).unwrap())
            });
            assert!(failures.is_empty(), "{name}: {}", failures.join("\n"));
            assert!(records > 200, "{name}: {records} records");
        }
    }
}

/// What a run drew: the `Draw` trace events `(G, pos_G, N_G)` (a start group's first drawing
/// submit, its iteration, and the regions emitted before it over the run), the generator as each
/// region's ordered-stage draw found it, and the generator after the run.
#[derive(Debug, PartialEq)]
struct Draws {
    draws: Vec<(i32, i32, usize)>,
    states: Vec<JavaRandom>,
    last: JavaRandom,
}

/// The draws of a sink that, per region, records the generator and draws one `nextGaussian`
/// for an active region (as a QD fix-up would).
fn ordered_draw(rng: &mut JavaRandom, active: bool) -> JavaRandom {
    let state = rng.clone();
    if active {
        rng.next_gaussian();
    }
    state
}

/// The sequential reader on one thread, the downsampler and the sink sharing the generator.
fn one_thread_draws(input: &Input) -> Draws {
    let (reference, mut source, intervals) = open(input).unwrap();
    let rng = RefCell::new(JavaRandom::new(GATK_RANDOM_SEED));
    let mut draws = Vec::new();
    let mut states = Vec::new();
    let mut trace = |event: TraceEvent| {
        if let TraceEvent::Draw { start, at, regions } = event {
            draws.push((start, at, regions));
        }
    };
    find_regions_traced(
        &mut source,
        &reference,
        &intervals,
        2,
        &mut CellRandom(&rng),
        &mut |region, _| {
            states.push(ordered_draw(&mut rng.borrow_mut(), region.span.active));
            Ok(())
        },
        &mut ReaderHooks {
            trace: Some(&mut trace),
            contig_len_cap: None,
        },
    )
    .unwrap_or_else(|e| panic!("{input:?}: {e}"));
    Draws {
        draws,
        states,
        last: rng.into_inner(),
    }
}

/// The chunked reader in VCF mode ([`RngMode::Barrier`]) on `workers` workers, the ordered
/// stage drawing as [`one_thread_draws`]' sink does.
fn threaded_draws(input: &Input, workers: usize, chunking: Chunking) -> Draws {
    let (reference, mut source, intervals) = open(input).unwrap();
    let mut draws = Vec::new();
    let mut states = Vec::new();
    let mut trace = |event: TraceEvent| {
        if let TraceEvent::Draw { start, at, regions } = event {
            draws.push((start, at, regions));
        }
    };
    let (_, _, last) = regions_on_threads(
        &mut source,
        &reference,
        &intervals,
        2,
        workers,
        chunking,
        RngMode::Barrier,
        &mut ReaderHooks {
            trace: Some(&mut trace),
            contig_len_cap: None,
        },
        |region| Ok(Held(region.span.active)),
        |active, turn| {
            states.push(turn.draw(|rng| ordered_draw(rng, active.0)));
            Ok(())
        },
    )
    .unwrap_or_else(|e| panic!("{input:?}: {e}"));
    Draws {
        draws,
        states,
        last,
    }
}

/// Review Focus 1 and 5: in VCF mode every start group's draws come after the regions the
/// sequential reader has emitted before its pull point, and before the next one, at every worker
/// count and chunking: the same `(G, pos_G, N_G)` and the same generator for every region's
/// draws. The inputs have draws at the first locus, in the look-ahead, after a coverage gap and
/// in a second shard's setup.
#[test]
fn draw_points_match_one_thread() {
    let dir = tempfile::tempdir().unwrap();
    let mut inputs = Vec::new();
    for (sam, reference) in [
        ("handoff.sam", "ref_asm.fa"),
        ("lookahead.sam", "ref_asm.fa"),
        ("downsample.sam", "ref.fa"),
        ("deep_qd.sam", "ref_asm.fa"),
        ("gvcf_allref.sam", "ref_asm.fa"),
    ] {
        let text = fs::read_to_string(hc_fixture(sam)).unwrap();
        inputs.push(Input {
            bam: bam_from_sam_text(dir.path(), sam.trim_end_matches(".sam"), &text),
            reference: hc_fixture(reference),
            intervals: Vec::new(),
        });
    }
    for name in ["gap_then_deep", "two_contigs", "single_locus"] {
        inputs.push(Input::of_case(&reader_case(name), dir.path()));
    }
    let (mut groups, mut after_regions, mut gaussians) = (0, 0, 0);
    for input in &inputs {
        let oracle = one_thread_draws(input);
        groups += oracle.draws.len();
        after_regions += oracle.draws.iter().filter(|d| d.2 > 0).count();
        gaussians += usize::from(oracle.states.windows(2).any(|w| w[0] != w[1]));
        for workers in WORKERS {
            for (name, chunking) in CHUNKINGS {
                let got = threaded_draws(input, workers, chunking);
                let what = format!("{input:?}: {workers} workers, {name}");
                assert_eq!(got.draws, oracle.draws, "{what}: draw points");
                assert_eq!(got.states.len(), oracle.states.len(), "{what}: regions");
                for (k, (g, o)) in got.states.iter().zip(&oracle.states).enumerate() {
                    assert_eq!(g, o, "{what}: the generator at region {k}");
                }
                assert_eq!(got.last, oracle.last, "{what}: the generator after the run");
            }
        }
    }
    // Draws with regions before them, and ordered-stage draws between them.
    assert!(groups >= 10, "{groups} drawing groups");
    assert!(after_regions >= 3, "{after_regions} groups after a region");
    assert!(
        gaussians >= 3,
        "{gaussians} inputs with ordered-stage draws"
    );
}

/// `rgatk-hc-regions --threads N` without `-O` runs the front end alone on N threads: the same
/// downsample events and summary line as one thread.
#[test]
fn threaded_front_end_matches_one_thread() {
    let dir = tempfile::tempdir().unwrap();
    let run = |threads: &str| {
        let events = dir.path().join(format!("events.t{threads}.tsv"));
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"))
            .arg("-R")
            .arg(root().join("tests/fixtures/hc/ref.fa"))
            .arg("-I")
            .arg(root().join("tests/golden/hc/inputs/downsample.bam"))
            .args(["--threads", threads, "--downsample-events-out"])
            .arg(&events)
            .env("RGATK_HC_STATS", "1")
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(out.status.success(), "threads {threads}: {stderr}");
        let summary: Vec<String> = stderr
            .lines()
            .filter(|l| l.starts_with("rgatk-hc-regions:"))
            .map(str::to_string)
            .collect();
        // The chunked reader runs (and reports) only above one thread.
        let chunked = stderr.contains("RGATK_HC_STATS reader:");
        assert_eq!(chunked, threads != "1", "threads {threads}: {stderr}");
        (fs::read_to_string(&events).unwrap(), summary)
    };
    let (one_events, one_summary) = run("1");
    let (three_events, three_summary) = run("3");
    assert!(!one_events.is_empty(), "the fixture has downsampled starts");
    assert_eq!(three_events, one_events, "downsample events");
    assert_eq!(three_summary, one_summary, "summary lines");
}
