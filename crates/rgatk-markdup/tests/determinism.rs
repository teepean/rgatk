//! `--RGATK_THREADS`: the output is the same for any thread count (spec "Multithreading"): BAM
//! byte for byte (and its index), CRAM record for record (noodles' CRAM bytes differ from run to
//! run, so CRAM is compared by records), the metrics, and the error of a run that fails. Also the
//! pieces: CRAM batches encoded apart and joined equal one noodles writer, and the record
//! counter rewrite.
use std::path::{Path, PathBuf};

use noodles::cram;
use noodles::sam;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::RecordBuf;
use rgatk_compare::alignment::AlignmentReader;
use rgatk_markdup::args::{FlowArgs, TaggingPolicy};
use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::cram_container::set_record_counters;
use rgatk_markdup::cram_encode::{prepare, CramRecord};
use rgatk_markdup::output::{create_sink, OutputFormat, RECORDS_PER_CONTAINER};
use rgatk_markdup::threads::Threads;
use rgatk_markdup::{reference, run, MarkDupArgs};

mod common;
use common::{large_record, large_record_named, write_large_bam, write_large_bam_with, REF_HEADER};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn golden_dir() -> PathBuf {
    root().join("tests/golden/markdup")
}

fn test_reference() -> PathBuf {
    root().join("tests/fixtures/markdup/ref.fa")
}

fn threads(n: usize) -> Threads {
    Threads::new(n).unwrap()
}

/// Files in `dir` whose names end in `suffix`, sorted.
fn files_ending(dir: &Path, suffix: &str) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.to_string_lossy().ends_with(suffix))
        .collect();
    v.sort();
    v
}

/// Every record of a file with its tags as typed strings in stored order.
type Entries = Vec<(RecordBuf, Option<Vec<String>>)>;

/// What a run gave, for comparison across thread counts.
#[derive(Debug, PartialEq)]
enum Outcome {
    Bam {
        bytes: Vec<u8>,
        index: Option<Vec<u8>>,
        metrics: String,
    },
    Cram {
        header: Box<sam::Header>,
        records: Entries,
        metrics: String,
    },
    Failed(String),
}

/// The metrics file without its `Started on` line.
fn metrics_text(path: &Path) -> String {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.contains("Started on"))
        .collect::<Vec<_>>()
        .join("\n")
}

/// Every record with its tags (types, stored order), and the header.
fn decoded(path: &Path) -> (sam::Header, Entries) {
    let mut r = AlignmentReader::open(path, Some(&test_reference())).unwrap();
    let mut out = Vec::new();
    while let Some(e) = r.next_entry(true).unwrap() {
        out.push(e);
    }
    (r.header().clone(), out)
}

/// MarkDuplicates with the wgsextract arguments (`@wgse` in tests/fixtures/markdup/cases.tsv) and
/// the test reference, on `n` threads, writing `out_name` (BAM, or CRAM for `.cram`; with
/// `index`, a BAM's index too).
fn run_at(input: &Path, out_name: &str, n: usize, index: bool) -> Outcome {
    run_with(input, out_name, n, index, None)
}

/// `run_at`, holding at most `in_ram` read ends (and duplicate indexes) in memory if given.
fn run_with(input: &Path, out_name: &str, n: usize, index: bool, in_ram: Option<usize>) -> Outcome {
    run_configured(input, out_name, n, index, in_ram, &|_| {})
}

/// `run_with`, with the arguments changed by `configure` last.
fn run_configured(
    input: &Path,
    out_name: &str,
    n: usize,
    index: bool,
    in_ram: Option<usize>,
    configure: &dyn Fn(&mut MarkDupArgs),
) -> Outcome {
    let dir = tempfile::tempdir().unwrap();
    std::fs::create_dir(dir.path().join("tmp")).unwrap();
    let mut args = MarkDupArgs {
        tmp_dirs: vec![dir.path().join("tmp")],
        flow: FlowArgs {
            use_end_in_unpaired_reads: true,
            use_unpaired_clipped_end: true,
            unpaired_end_uncertainty: 0,
            ..Default::default()
        },
        command_line: "rgatk MarkDuplicates determinism".to_string(),
        reference: Some(test_reference()),
        create_index: index,
        threads: threads(n),
        max_read_ends_in_ram: in_ram.unwrap_or(rgatk_markdup::DEFAULT_MAX_READ_ENDS_IN_RAM),
        ..MarkDupArgs::new(
            input.to_path_buf(),
            dir.path().join(out_name),
            dir.path().join("out.metrics.txt"),
        )
    };
    configure(&mut args);
    match run(&args) {
        Err(e) => {
            let left: Vec<_> = std::fs::read_dir(dir.path())
                .unwrap()
                .map(|e| e.unwrap().file_name())
                .collect();
            assert_eq!(
                left,
                ["tmp"],
                "{}: a failed run left files",
                input.display()
            );
            Outcome::Failed(e.to_string())
        }
        Ok(_) if out_name.ends_with(".cram") => {
            let (header, records) = decoded(&args.output);
            Outcome::Cram {
                header: Box::new(header),
                records,
                metrics: metrics_text(&args.metrics),
            }
        }
        Ok(_) => Outcome::Bam {
            bytes: std::fs::read(&args.output).unwrap(),
            index: index.then(|| std::fs::read(dir.path().join("out.bai")).unwrap()),
            metrics: metrics_text(&args.metrics),
        },
    }
}

/// Runs every input at 1, 2 and 7 threads; each must give what 1 thread gives. Returns the
/// 1-thread outcomes.
fn assert_same_across_threads(inputs: &[PathBuf], out_name: &str, index: bool) -> Vec<Outcome> {
    let mut single = Vec::new();
    for input in inputs {
        let one = run_at(input, out_name, 1, index);
        for n in [2, 7] {
            let many = run_at(input, out_name, n, index);
            assert!(
                many == one,
                "{} -> {out_name}: {n} threads differ from 1",
                input.display()
            );
        }
        single.push(one);
    }
    single
}

fn ok_count(outcomes: &[Outcome]) -> usize {
    outcomes
        .iter()
        .filter(|o| !matches!(o, Outcome::Failed(_)))
        .count()
}

/// Every golden fixture and a 200,000-record BAM: the output bytes, its index and the metrics
/// (or the error) are the same at 1, 2 and 7 threads.
#[test]
fn bam_output_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let large = dir.path().join("large.bam");
    write_large_bam(&large, 200_000);
    let mut inputs = files_ending(&golden_dir(), ".sorted.bam");
    assert!(inputs.len() >= 16, "{inputs:?}");
    inputs.push(large);
    let outcomes = assert_same_across_threads(&inputs, "out.bam", true);
    assert!(ok_count(&outcomes) >= 14);
    let Some(Outcome::Bam { metrics, .. }) = outcomes.last() else {
        panic!("the large BAM failed: {:?}", outcomes.last());
    };
    assert!(metrics.contains("200000"), "{metrics}");
}

/// CRAM output: the header, every record and its tags, and the metrics (or the error) are the
/// same at 1, 2 and 7 threads, for every golden fixture and a 30,000-record input (three
/// containers).
#[test]
fn cram_output_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let large = dir.path().join("large.bam");
    write_large_bam_with(&large, 30_000, REF_HEADER);
    let mut inputs = files_ending(&golden_dir(), ".sorted.bam");
    inputs.push(large);
    let outcomes = assert_same_across_threads(&inputs, "out.cram", false);
    assert!(ok_count(&outcomes) >= 10);
    let Some(Outcome::Cram { records, .. }) = outcomes.last() else {
        panic!("the large input failed: {:?}", outcomes.last());
    };
    assert_eq!(records.len(), 30_000);
    // `cram_edges` holds a mapped read without SEQ, which rgatk does not write to CRAM: the same
    // error naming it at every thread count.
    let edges = inputs
        .iter()
        .position(|p| p.ends_with("cram_edges.sorted.bam"))
        .unwrap();
    assert!(
        matches!(&outcomes[edges], Outcome::Failed(e) if e.contains("sec_noseq")),
        "{:?}",
        outcomes[edges]
    );
}

/// CRAM input: the BAM output bytes, index and metrics (or the error) are the same at 1, 2 and
/// 7 threads, for every CRAM input of the goldens and a three-container CRAM.
#[test]
fn cram_input_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let large = dir.path().join("large.bam");
    write_large_bam_with(&large, 30_000, REF_HEADER);
    let large_cram = dir.path().join("large.cram");
    let args = MarkDupArgs {
        reference: Some(test_reference()),
        threads: Threads::ONE,
        ..MarkDupArgs::new(
            large.clone(),
            large_cram.clone(),
            dir.path().join("large.metrics.txt"),
        )
    };
    run(&args).unwrap();
    let mut inputs = files_ending(&golden_dir().join("inputs"), ".cram");
    assert!(inputs.len() >= 18, "{inputs:?}");
    inputs.push(large_cram);
    let outcomes = assert_same_across_threads(&inputs, "out.bam", true);
    assert!(ok_count(&outcomes) >= 14);
    assert!(matches!(outcomes.last(), Some(Outcome::Bam { .. })));
}

/// A run that fails reports the same error at 1 and 4 threads: a CRAM GATK cannot read
/// (`cram_noqual`) and paired reads (`paired_error`).
#[test]
fn errors_identical_across_threads() {
    for input in [
        golden_dir().join("inputs/cram_noqual.cram"),
        golden_dir().join("paired_error.sorted.bam"),
        golden_dir().join("inputs/paired_error.cram"),
    ] {
        let one = run_at(&input, "out.bam", 1, false);
        assert!(matches!(one, Outcome::Failed(_)), "{}", input.display());
        assert_eq!(
            run_at(&input, "out.bam", 4, false),
            one,
            "{}",
            input.display()
        );
        assert_eq!(
            run_at(&input, "out.cram", 4, false),
            run_at(&input, "out.cram", 1, false),
            "{}",
            input.display()
        );
    }
}

/// Read ends and duplicate indexes spilled to disk (sorted on a background thread with more
/// than one thread) give the bytes, index and metrics of an all-in-memory run, at 1, 2 and 7
/// threads.
#[test]
fn spilled_output_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let large = dir.path().join("large.bam");
    write_large_bam(&large, 200_000);
    let in_memory = run_at(&large, "out.bam", 1, true);
    assert!(matches!(in_memory, Outcome::Bam { .. }), "{in_memory:?}");
    for n in [1, 2, 7] {
        for in_ram in [7_000, 50_000] {
            assert!(
                run_with(&large, "out.bam", n, true, Some(in_ram)) == in_memory,
                "{n} threads, {in_ram} read ends in RAM"
            );
        }
    }
}

/// A mapped read without qualities after the unplaced unmapped reads, more than one pass-1
/// chunk into the file: the same `NotCoordinateSorted` error at every thread count (the
/// parallel per-record work would see `MissingQualities` first, but pass 1 never builds that
/// read's ends).
#[test]
fn error_after_unmapped_tail_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n");
    for i in 0..9_000 {
        text.push_str(&format!(
            "r{i}\t0\tchr1\t{}\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
            100 + i / 4
        ));
    }
    for i in 0..5_000 {
        text.push_str(&format!(
            "u{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n"
        ));
    }
    text.push_str("late\t0\tchr1\t500\t60\t10M\t*\t0\t0\tACGTACGTAC\t*\n");
    let input = dir.path().join("late.bam");
    let mut r = sam::io::Reader::new(text.as_bytes());
    let header = r.read_header().unwrap();
    let mut w = noodles::bam::io::Writer::new(std::fs::File::create(&input).unwrap());
    w.write_header(&header).unwrap();
    for rec in r.record_bufs(&header) {
        w.write_alignment_record(&header, &rec.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
    drop(w);

    let one = run_at(&input, "out.bam", 1, false);
    assert!(
        matches!(&one, Outcome::Failed(e) if e.contains("record late follows the unplaced")),
        "{one:?}"
    );
    for n in [2, 4, 8] {
        assert_eq!(run_at(&input, "out.bam", n, false), one, "{n} threads");
    }
}

/// The containers of a CRAM: (record counter, number of records) each, then whether the file
/// ends with noodles' EOF container.
fn containers(path: &Path) -> Vec<(u64, usize)> {
    let mut reader = cram::io::Reader::new(std::fs::File::open(path).unwrap());
    reader.read_header().unwrap();
    let mut container = cram::io::reader::Container::default();
    let mut out = Vec::new();
    while reader.read_container(&mut container).unwrap() != 0 {
        out.push((
            container.header().record_counter(),
            container.header().record_count(),
        ));
    }
    out
}

/// The EOF container noodles writes.
fn eof_container() -> Vec<u8> {
    let mut w = cram::io::Writer::new(Vec::new());
    w.try_finish(&sam::Header::default()).unwrap();
    w.into_inner()
}

/// 50,000 records fed to the CRAM sink in uneven buffers at 4 threads give the records one
/// noodles writer gives (every field and tag), in the same containers: record counters 0,
/// 10240, ..., a valid stream (noodles checks every CRC32 and finds the slices by the
/// landmarks while decoding) ending with the EOF container. Bytes are not compared: noodles
/// orders tag blocks by hash-map iteration, so even one writer's bytes differ between runs.
#[test]
fn chunked_cram_equals_sequential_writer() {
    const N: u32 = 50_000;
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&test_reference()).unwrap();
    let header: sam::Header = REF_HEADER.parse().unwrap();
    let mut prefixed = Vec::new();
    let mut ends = Vec::new();
    let mut b = Vec::new();
    for i in 0..N {
        large_record(i, &mut b);
        prefixed.extend_from_slice(&(b.len() as u32).to_le_bytes());
        prefixed.extend_from_slice(&b);
        ends.push(prefixed.len());
    }

    let chunked = dir.path().join("chunked.cram");
    let mut sink = create_sink(
        std::fs::File::create(&chunked).unwrap(),
        OutputFormat::Cram,
        Some(&reference),
        None,
        threads(4),
        &CancelFlag::new(),
    )
    .unwrap();
    sink.write_header(&header).unwrap();
    // Uneven buffers: 1, 7, 333, 4096, 9999 records, repeated.
    let (mut at, mut record) = (0, 0usize);
    for &n in [1, 7, 333, 4096, 9999].iter().cycle() {
        if record == N as usize {
            break;
        }
        let last = (record + n).min(N as usize);
        sink.write_blocks(&prefixed[at..ends[last - 1]]).unwrap();
        at = ends[last - 1];
        record = last;
    }
    sink.finish().unwrap();

    let sequential = dir.path().join("sequential.cram");
    let mut w = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(reference.new_repository().unwrap())
        .preserve_read_names(true)
        .build_from_writer(std::fs::File::create(&sequential).unwrap());
    w.write_alignment_header(&header).unwrap();
    for i in 0..N {
        large_record(i, &mut b);
        prepare(&mut b, &header, None).unwrap();
        w.write_alignment_record(&header, &CramRecord::new(&b).unwrap())
            .unwrap();
    }
    w.try_finish(&header).unwrap();
    drop(w);

    let (h1, r1) = decoded(&chunked);
    let (h2, r2) = decoded(&sequential);
    assert_eq!(h1, h2);
    assert_eq!(r1.len(), N as usize);
    assert!(r1 == r2, "records differ");
    let expected: Vec<(u64, usize)> = (0..N as usize)
        .step_by(RECORDS_PER_CONTAINER)
        .map(|s| (s as u64, RECORDS_PER_CONTAINER.min(N as usize - s)))
        .collect();
    assert_eq!(containers(&chunked), expected);
    assert_eq!(containers(&sequential), expected);
    assert!(std::fs::read(&chunked).unwrap().ends_with(&eof_container()));
}

/// Containers encoded apart (counters from 0) and renumbered by `set_record_counters`, one
/// container or two in one buffer, decode as one file: container counters 0, 10240, 20480 and
/// slice counters too (records without a name are named by their slice's counter plus their
/// index in it when read). A damaged checksum is refused.
#[test]
fn record_counter_patch_roundtrip() {
    const N: u32 = 25_000;
    let reference = reference::open(&test_reference()).unwrap();
    let header: sam::Header = REF_HEADER.parse().unwrap();
    let eof = eof_container();
    let unnamed_writer = |inner: Vec<u8>| {
        cram::io::writer::Builder::default()
            .set_reference_sequence_repository(reference.new_repository().unwrap())
            .build_from_writer(inner)
    };
    // One container per batch, numbered from 0, without the EOF container.
    let mut batches = Vec::new();
    let mut b = Vec::new();
    for start in (0..N).step_by(RECORDS_PER_CONTAINER) {
        let mut w = unnamed_writer(Vec::new());
        for i in start..(start + RECORDS_PER_CONTAINER as u32).min(N) {
            large_record_named(i, &mut b, false);
            w.write_alignment_record(&header, &CramRecord::new(&b).unwrap())
                .unwrap();
        }
        w.try_finish(&header).unwrap();
        let mut buf = w.into_inner();
        assert!(buf.ends_with(&eof));
        buf.truncate(buf.len() - eof.len());
        batches.push(buf);
    }
    assert_eq!(batches.len(), 3);

    let mut first = batches[0].clone();
    assert_eq!(set_record_counters(&mut first, 0).unwrap(), 10_240);
    assert_eq!(first, batches[0], "counter 0 is what the writer wrote");
    let mut rest = [batches[1].clone(), batches[2].clone()].concat();
    assert_eq!(set_record_counters(&mut rest, 10_240).unwrap(), N as u64);

    let mut file = unnamed_writer(Vec::new());
    file.write_alignment_header(&header).unwrap();
    let mut file = file.into_inner();
    file.extend_from_slice(&first);
    file.extend_from_slice(&rest);
    file.extend_from_slice(&eof);
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("patched.cram");
    std::fs::write(&path, &file).unwrap();

    assert_eq!(
        containers(&path),
        [(0, 10_240), (10_240, 10_240), (20_480, 4_520)]
    );
    let (_, records) = decoded(&path);
    assert_eq!(records.len(), N as usize);
    for (i, (r, _)) in records.iter().enumerate() {
        assert_eq!(
            r.name().map(|n| n.to_vec()),
            Some(i.to_string().into_bytes())
        );
    }

    // A changed byte in the last block's data fails its checksum.
    let mut damaged = batches[0].clone();
    let at = damaged.len() - 10;
    damaged[at] ^= 0x40;
    assert!(set_record_counters(&mut damaged, 5).is_err());
}

/// Writes SAM text as a BAM.
fn sam_to_bam(path: &Path, text: &str) {
    let mut r = sam::io::Reader::new(text.as_bytes());
    let header = r.read_header().unwrap();
    let mut w = noodles::bam::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&header).unwrap();
    for rec in r.record_bufs(&header) {
        w.write_alignment_record(&header, &rec.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
}

/// A coordinate-sorted input on the test reference's `chr1` of 20,000 placed records (three per
/// position: duplicates, unmapped placed ones, secondaries, both strands) in read groups of two
/// libraries and one without `LB`, some without `RG`, three `PG` values and some `DT`, then 700
/// unplaced unmapped reads: several pass-2 chunks and CRAM containers.
fn write_library_bam(path: &Path) {
    let mut text = String::from(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
@RG\tID:rg1\tSM:s\tLB:libA\n@RG\tID:rg2\tSM:s\tLB:libB\n@RG\tID:rg3\tSM:s\tLB:libA\n\
@RG\tID:rg4\tSM:s\n@PG\tID:pgA\tPN:a\n@PG\tID:pgB\tPN:b\n",
    );
    for i in 0..20_000 {
        let flag = match i % 13 {
            0 => 4,
            3 => 256,
            5 | 8 => 16,
            _ => 0,
        };
        let cigar = if flag == 4 { "*" } else { "10M" };
        let mut tags = String::new();
        if i % 9 != 4 {
            tags.push_str(&format!("\tRG:Z:rg{}", 1 + i % 4));
        }
        match i % 3 {
            0 => tags.push_str("\tPG:Z:pgA"),
            1 => tags.push_str("\tPG:Z:pgB"),
            _ => {}
        }
        if i % 5 == 0 {
            tags.push_str("\tDT:Z:SQ");
        }
        text.push_str(&format!(
            "r{i}\t{flag}\tchr1\t{}\t60\t{cigar}\t*\t0\t0\tACGTACGTAC\tIIIII#IIII{tags}\n",
            100 + i / 3
        ));
    }
    for i in 0..700 {
        text.push_str(&format!(
            "u{i}\t4\t*\t0\t0\t*\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg2\n"
        ));
    }
    sam_to_bam(path, &text);
}

/// The option sets that change pass 2 (the record edits and header options of the case table,
/// tests/fixtures/markdup/cases.tsv).
type Configure = Box<dyn Fn(&mut MarkDupArgs)>;

fn pass2_option_sets() -> Vec<(&'static str, Configure)> {
    vec![
        ("defaults", Box::new(|_| {})),
        (
            "REMOVE_DUPLICATES",
            Box::new(|a| a.records.remove_duplicates = true),
        ),
        (
            "TAGGING_POLICY All, CLEAR_DT false",
            Box::new(|a| {
                a.records.tagging_policy = TaggingPolicy::All;
                a.records.clear_dt = false;
            }),
        ),
        (
            "ADD_PG_TAG_TO_READS false, TAGGING_POLICY OpticalOnly",
            Box::new(|a| {
                a.records.add_pg_tag_to_reads = false;
                a.records.tagging_policy = TaggingPolicy::OpticalOnly;
            }),
        ),
        (
            "PROGRAM_RECORD_ID null, REMOVE_DUPLICATES, TAGGING_POLICY All",
            Box::new(|a| {
                a.program.record_id = None;
                a.records.remove_duplicates = true;
                a.records.tagging_policy = TaggingPolicy::All;
            }),
        ),
        (
            "PROGRAM_GROUP_*, COMMENT, ASSUME_SORTED",
            Box::new(|a| {
                a.program.record_id = Some("MD2".to_string());
                a.program.group_name = "MyMD".to_string();
                a.program.group_version = Some("9.9".to_string());
                a.program.group_command_line = Some("custom".to_string());
                a.comments = vec!["first".to_string(), "@CO\tsecond".to_string()];
                a.assume_coordinate_sorted = true;
            }),
        ),
    ]
}

/// Pass 2 (record rewriting in parallel chunks): for every golden fixture and a several-chunk
/// input with three libraries, under every option set that changes records or the header, the
/// BAM output bytes and the CRAM output records, with the metrics (or the error), are the same
/// at 1 and 4 threads.
#[test]
fn pass2_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let large = dir.path().join("libraries.bam");
    write_library_bam(&large);
    let mut inputs = files_ending(&golden_dir(), ".sorted.bam");
    assert!(inputs.len() >= 16, "{inputs:?}");
    inputs.push(large);
    for (name, configure) in pass2_option_sets() {
        for out_name in ["out.bam", "out.cram"] {
            let mut last = None;
            for input in &inputs {
                let one = run_configured(input, out_name, 1, false, None, configure.as_ref());
                let four = run_configured(input, out_name, 4, false, None, configure.as_ref());
                assert!(
                    four == one,
                    "{} -> {out_name} with {name}: 4 threads differ from 1",
                    input.display()
                );
                last = Some(one);
            }
            // The several-chunk input ran: three libraries in its metrics.
            match last {
                Some(Outcome::Bam { metrics, .. } | Outcome::Cram { metrics, .. }) => {
                    for library in ["libA", "libB", "Unknown Library"] {
                        assert!(metrics.contains(library), "{name}: {metrics}");
                    }
                }
                other => panic!("{name} {out_name}: {other:?}"),
            }
        }
    }
}
