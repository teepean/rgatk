//! Command-line behaviour of `rgatk MarkDuplicates`.
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};

mod common;

const STRICT: rgatk_compare::BamDiffOptions = rgatk_compare::BamDiffOptions::STRICT;

fn golden(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/golden/markdup")
        .join(name)
}

struct Paths {
    _dir: tempfile::TempDir,
    root: PathBuf,
    out: PathBuf,
    metrics: PathBuf,
    tmp: PathBuf,
    /// File names in `root` created by the test itself.
    keep: Vec<String>,
}

fn paths() -> Paths {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().to_path_buf();
    let tmp = root.join("tmp");
    std::fs::create_dir(&tmp).unwrap();
    Paths {
        out: root.join("out.bam"),
        metrics: root.join("metrics.txt"),
        tmp,
        root,
        keep: Vec::new(),
        _dir: dir,
    }
}

fn rgatk(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_rgatk"))
        .args(args)
        .output()
        .unwrap()
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// The exact argument list wgsextract-cli passes (Global Constraints), with extra args appended.
fn wgsextract_args<'a>(input: &'a str, p: &'a Paths, extra: &[&'a str]) -> Vec<&'a str> {
    let mut v = vec![
        "MarkDuplicates",
        "-I",
        input,
        "-O",
        s(&p.out),
        "-M",
        s(&p.metrics),
        "--TMP_DIR",
        s(&p.tmp),
        "--VALIDATION_STRINGENCY",
        "SILENT",
        "--FLOW_MODE",
        "true",
        "--FLOW_USE_END_IN_UNPAIRED_READS",
        "true",
        "--FLOW_USE_UNPAIRED_CLIPPED_END",
        "true",
        "--FLOW_UNPAIRED_END_UNCERTAINTY",
        "0",
    ];
    v.extend_from_slice(extra);
    v
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn tmp_of(p: &Path) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(".tmp");
    PathBuf::from(s)
}

/// Asserts no output, metrics or temporary file was left: the work directory holds only what
/// the test put there (inputs, `tmp/`, pre-existing files).
fn assert_no_outputs(p: &Paths) {
    for f in [&p.out, &p.metrics] {
        assert!(!f.exists(), "{} exists", f.display());
    }
    let stray: Vec<String> = std::fs::read_dir(&p.root)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.starts_with('.') || n.ends_with(".tmp") && !p.keep.contains(n))
        .collect();
    assert!(stray.is_empty(), "stray files: {stray:?}");
}

/// Asserts a usage error: exit 2, the "supports only" message, no outputs.
fn assert_usage_error(o: &Output, p: &Paths, needle: &str) {
    assert_eq!(o.status.code(), Some(2), "stderr: {}", stderr(o));
    let e = stderr(o);
    assert!(
        e.contains("rgatk MarkDuplicates supports only"),
        "stderr: {e}"
    );
    assert!(e.contains(needle), "stderr lacks {needle:?}: {e}");
    assert_no_outputs(p);
}

#[test]
fn accepts_wgsextract_argument_list() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    let d = rgatk_compare::diff_bams_with(&golden("basic.wgse.bam"), &p.out, &STRICT).unwrap();
    assert!(d.is_empty(), "{d:?}");
    let m = rgatk_compare::diff_metrics(&golden("basic.wgse.metrics.txt"), &p.metrics).unwrap();
    assert!(m.is_empty(), "{m:?}");
    assert!(!tmp_of(&p.out).exists() && !tmp_of(&p.metrics).exists());
    let names: Vec<String> = std::fs::read_dir(&p.root)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    let mut names = names;
    names.sort();
    assert_eq!(names, vec!["metrics.txt", "out.bam", "tmp"]);
}

/// A user's files named `<output>.tmp` / `<metrics>.tmp` are never truncated or removed.
#[test]
fn preexisting_tmp_named_files_are_left_alone() {
    let input = golden("basic.sorted.bam");
    for (fixture, ok) in [
        ("basic.sorted.bam", true),
        ("paired_error.sorted.bam", false),
    ] {
        let mut p = paths();
        for f in [tmp_of(&p.out), tmp_of(&p.metrics)] {
            std::fs::write(&f, b"user data").unwrap();
            p.keep
                .push(f.file_name().unwrap().to_string_lossy().into_owned());
        }
        let inp = if ok { input.clone() } else { golden(fixture) };
        let o = rgatk(&wgsextract_args(s(&inp), &p, &[]));
        assert_eq!(o.status.success(), ok, "{fixture}: {}", stderr(&o));
        for f in [tmp_of(&p.out), tmp_of(&p.metrics)] {
            assert_eq!(std::fs::read(&f).unwrap(), b"user data", "{}", f.display());
        }
        if !ok {
            assert_no_outputs(&p);
        }
    }
}

#[test]
fn equals_sign_option_form_is_accepted() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let o = rgatk(&[
        "MarkDuplicates",
        &format!("--INPUT={}", s(&input)),
        &format!("--OUTPUT={}", s(&p.out)),
        &format!("--METRICS_FILE={}", s(&p.metrics)),
        "--VALIDATION_STRINGENCY=SILENT",
        "--FLOW_MODE=true",
    ]);
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    let d =
        rgatk_compare::diff_bams_with(&golden("basic.flowdefault.bam"), &p.out, &STRICT).unwrap();
    assert!(d.is_empty(), "{d:?}");
}

#[test]
fn rejects_flow_mode_false() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let mut a = wgsextract_args(s(&input), &p, &[]);
    let i = a.iter().position(|x| *x == "--FLOW_MODE").unwrap();
    a[i + 1] = "false";
    assert_usage_error(&rgatk(&a), &p, "FLOW_MODE");
}

#[test]
fn rejects_missing_flow_mode() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let mut a = wgsextract_args(s(&input), &p, &[]);
    let i = a.iter().position(|x| *x == "--FLOW_MODE").unwrap();
    a.drain(i..i + 2);
    assert_usage_error(&rgatk(&a), &p, "FLOW_MODE");
}

/// SILENT and LENIENT are accepted (tests/fixtures/markdup/cases.tsv `lenient`); STRICT, Picard's
/// default, is not.
#[test]
fn rejects_stringency_other_than_silent_or_lenient() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let mut a = wgsextract_args(s(&input), &p, &[]);
    let i = a
        .iter()
        .position(|x| *x == "--VALIDATION_STRINGENCY")
        .unwrap();
    for v in ["STRICT", "null", "lenient"] {
        a[i + 1] = v;
        assert_usage_error(&rgatk(&a), &p, "VALIDATION_STRINGENCY");
    }
}

#[test]
fn rejects_two_inputs() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let input2 = golden("mixed.sorted.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &["-I", s(&input2)]));
    assert_usage_error(&o, &p, "INPUT");
}

/// Every option accepted only at Picard's default: a different value is a usage error naming
/// it, the default (in any spelling Java reads as equal) runs. Likewise the values rgatk refuses
/// of options it implements (`PROGRAM_GROUP_NAME` null, `ASSUME_SORT_ORDER` other than
/// coordinate).
#[test]
fn rejects_out_of_scope_values_and_accepts_defaults() {
    let input = golden("basic.sorted.bam");
    for (opt, bad, good) in [
        ("--TAG_DUPLICATE_SET_MEMBERS", "true", "false"),
        ("--DUPLEX_UMI", "true", "false"),
        (
            "--READ_NAME_REGEX",
            "(.*)",
            "<optimized capture of last three ':' separated fields as numeric values>",
        ),
        (
            "--READ_NAME_REGEX",
            "null",
            "<optimized capture of last three ':' separated fields as numeric values>",
        ),
        ("--BARCODE_TAG", "BX", "null"),
        ("--READ_ONE_BARCODE_TAG", "BX", "null"),
        ("--READ_TWO_BARCODE_TAG", "BX", "null"),
        ("--MOLECULAR_IDENTIFIER_TAG", "MI", "null"),
        ("--PROGRAM_GROUP_NAME", "null", "MarkDuplicates"),
        ("--ASSUME_SORT_ORDER", "queryname", "coordinate"),
        ("--ASSUME_SORT_ORDER", "unsorted", "null"),
    ] {
        let p = paths();
        assert_usage_error(
            &rgatk(&wgsextract_args(s(&input), &p, &[opt, bad])),
            &p,
            opt.trim_start_matches('-'),
        );
        let o = rgatk(&wgsextract_args(s(&input), &p, &[opt, good]));
        assert!(o.status.success(), "{opt} {good}: {}", stderr(&o));
    }
}

/// Record-level and no-effect options refuse values Java would not parse (and a null
/// DUPLICATE_SCORING_STRATEGY, which GATK accepts and then fails on), naming the option; null
/// TAGGING_POLICY is accepted as GATK accepts it.
#[test]
fn record_and_no_effect_options_check_their_values() {
    let input = golden("basic.sorted.bam");
    // A flag followed by a non-boolean is Barclay's value-less flag plus a positional argument,
    // so bad flag values are given with `=`.
    for (opt, args) in [
        ("--CLEAR_DT", &["--CLEAR_DT=maybe"][..]),
        ("--ADD_PG_TAG_TO_READS", &["--ADD_PG_TAG_TO_READS=null"]),
        ("--REMOVE_DUPLICATES", &["--REMOVE_DUPLICATES=1"]),
        (
            "--REMOVE_SEQUENCING_DUPLICATES",
            &["--REMOVE_SEQUENCING_DUPLICATES=null"],
        ),
        ("--TAGGING_POLICY", &["--TAGGING_POLICY", "all"]),
        (
            "--DUPLICATE_SCORING_STRATEGY",
            &["--DUPLICATE_SCORING_STRATEGY", "null"],
        ),
        ("--DUPLICATE_SCORING_STRATEGY", &["-DS", "random"]),
        (
            "--OPTICAL_DUPLICATE_PIXEL_DISTANCE",
            &["--OPTICAL_DUPLICATE_PIXEL_DISTANCE", "null"],
        ),
        (
            "--OPTICAL_DUPLICATE_PIXEL_DISTANCE",
            &["--OPTICAL_DUPLICATE_PIXEL_DISTANCE", "2147483648"],
        ),
        (
            "--MAX_OPTICAL_DUPLICATE_SET_SIZE",
            &["--MAX_OPTICAL_DUPLICATE_SET_SIZE", "1.5"],
        ),
    ] {
        let p = paths();
        let o = rgatk(&wgsextract_args(s(&input), &p, args));
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
        assert!(stderr(&o).contains(opt), "{args:?}: {}", stderr(&o));
        assert_no_outputs(&p);
    }
    let p = paths();
    let o = rgatk(&wgsextract_args(
        s(&input),
        &p,
        &["--TAGGING_POLICY", "null"],
    ));
    assert!(o.status.success(), "{}", stderr(&o));
}

/// `COMPRESSION_LEVEL` takes what htsjdk accepts, 0 to 9 (any spelling Java's `int` parser
/// reads; `BlockCompressedOutputStream.setDefaultCompressionLevel` throws on the rest, golden
/// `basic.level_bad`); `CREATE_INDEX` and `CREATE_MD5_FILE` take true or false (GATK fails on a
/// null `CREATE_INDEX` unboxing it, and refuses a null `CREATE_MD5_FILE`). Bad values are usage
/// errors naming the option.
#[test]
fn companion_and_level_options_check_their_values() {
    let input = golden("basic.sorted.bam");
    for (opt, args) in [
        ("--COMPRESSION_LEVEL", &["--COMPRESSION_LEVEL", "10"][..]),
        ("--COMPRESSION_LEVEL", &["--COMPRESSION_LEVEL", "-1"]),
        ("--COMPRESSION_LEVEL", &["--COMPRESSION_LEVEL", "null"]),
        ("--COMPRESSION_LEVEL", &["--COMPRESSION_LEVEL", "1.5"]),
        ("--CREATE_INDEX", &["--CREATE_INDEX=null"]),
        ("--CREATE_MD5_FILE", &["--CREATE_MD5_FILE=yes"]),
    ] {
        let p = paths();
        let o = rgatk(&wgsextract_args(s(&input), &p, args));
        assert_eq!(o.status.code(), Some(2), "{args:?}: {}", stderr(&o));
        assert!(stderr(&o).contains(opt), "{args:?}: {}", stderr(&o));
        assert_no_outputs(&p);
    }
    for args in [
        &["--COMPRESSION_LEVEL", "+2"][..],
        &["--COMPRESSION_LEVEL", "0"],
        &["--CREATE_INDEX", "false", "--CREATE_MD5_FILE", "false"],
        &["--CREATE_INDEX", "--CREATE_MD5_FILE"],
    ] {
        let p = paths();
        let o = rgatk(&wgsextract_args(s(&input), &p, args));
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        let d = rgatk_compare::diff_bams_with(&golden("basic.wgse.bam"), &p.out, &STRICT).unwrap();
        assert!(d.is_empty(), "{args:?}: {d:?}");
    }
}

/// `--RGATK_THREADS` takes a positive number of threads: 0 or anything else is a usage error
/// naming it; any valid count gives GATK's output (Picard spelling too).
#[test]
fn rgatk_threads_zero_is_usage_error() {
    let input = golden("basic.sorted.bam");
    for value in ["0", "-1", "two", "1.5", "null", ""] {
        let p = paths();
        let o = rgatk(&wgsextract_args(s(&input), &p, &["--RGATK_THREADS", value]));
        assert_eq!(o.status.code(), Some(2), "{value:?}: {}", stderr(&o));
        assert!(
            stderr(&o).contains("RGATK_THREADS"),
            "{value:?}: {}",
            stderr(&o)
        );
        assert_no_outputs(&p);
    }
    for args in [
        &["--RGATK_THREADS", "1"][..],
        &["--RGATK_THREADS", "3"],
        &["--RGATK_THREADS=64"],
    ] {
        let p = paths();
        let o = rgatk(&wgsextract_args(s(&input), &p, args));
        assert!(o.status.success(), "{args:?}: {}", stderr(&o));
        assert_eq!(
            common::first_block_difference(&golden("basic.wgse.bam"), &p.out),
            None,
            "{args:?}"
        );
    }
}

/// Performance options are checked and otherwise ignored.
#[test]
fn performance_options_are_checked_and_ignored() {
    let input = golden("basic.sorted.bam");
    let p = paths();
    let o = rgatk(&wgsextract_args(
        s(&input),
        &p,
        &[
            "--MAX_RECORDS_IN_RAM",
            "null",
            "--SORTING_COLLECTION_SIZE_RATIO",
            "0.1",
            "-MAX_FILE_HANDLES",
            "2",
            "-MAX_SEQS",
            "1",
            "-use_jdk_deflater",
            "-use_jdk_inflater",
            "false",
            "--VERBOSITY",
            "DEBUG",
            "--QUIET",
        ],
    ));
    assert!(o.status.success(), "{}", stderr(&o));
    let d = rgatk_compare::diff_bams_with(&golden("basic.wgse.bam"), &p.out, &STRICT).unwrap();
    assert!(d.is_empty(), "{d:?}");
    for (opt, bad) in [
        ("--MAX_RECORDS_IN_RAM", "many"),
        ("--SORTING_COLLECTION_SIZE_RATIO", "half"),
        ("--MAX_FILE_HANDLES_FOR_READ_ENDS_MAP", "null"),
        ("--MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP", "1.5"),
        ("--VERBOSITY", "null"),
        ("--VERBOSITY", "info"),
    ] {
        let p = paths();
        let o = rgatk(&wgsextract_args(s(&input), &p, &[opt, bad]));
        assert_eq!(o.status.code(), Some(2), "{opt} {bad}: {}", stderr(&o));
        assert!(stderr(&o).contains(opt), "{opt} {bad}: {}", stderr(&o));
        assert_no_outputs(&p);
    }
}

/// htsjdk picks the writer by extension: `.cram` CRAM, `.sam` SAM, anything else BAM
/// (htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:491-497, :436-446).
#[test]
fn odd_output_extension_writes_bam() {
    let mut p = paths();
    p.out = p.root.join("out.txt");
    let input = golden("basic.sorted.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert!(o.status.success(), "stderr: {}", stderr(&o));
    let d = rgatk_compare::diff_bams_with(&golden("basic.wgse.bam"), &p.out, &STRICT).unwrap();
    assert!(d.is_empty(), "{d:?}");
    assert!(common::first_block_difference(&golden("basic.wgse.bam"), &p.out).is_none());
}

#[test]
fn sam_output_rejected() {
    let mut p = paths();
    p.out = p.root.join("out.sam");
    let input = golden("basic.sorted.bam");
    assert_usage_error(
        &rgatk(&wgsextract_args(s(&input), &p, &[])),
        &p,
        "SAM output",
    );
}

#[test]
fn rejects_unknown_option() {
    for extra in [
        &["--NOT_AN_OPTION", "x"][..],
        &["--input", "x"],
        &["-PG_name", "x"],
    ] {
        let p = paths();
        let input = golden("basic.sorted.bam");
        let o = rgatk(&wgsextract_args(s(&input), &p, extra));
        assert_eq!(o.status.code(), Some(2), "stderr: {}", stderr(&o));
        assert!(
            stderr(&o).contains(&format!("{} is not a recognized option", extra[0])),
            "{}",
            stderr(&o)
        );
        assert_no_outputs(&p);
    }
}

#[test]
fn rejects_non_boolean_value() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let mut a = wgsextract_args(s(&input), &p, &[]);
    let i = a
        .iter()
        .position(|x| *x == "--FLOW_USE_END_IN_UNPAIRED_READS")
        .unwrap();
    a[i + 1] = "yes";
    let o = rgatk(&a);
    assert_eq!(o.status.code(), Some(2), "stderr: {}", stderr(&o));
    assert_no_outputs(&p);
}

#[test]
fn invalid_flow_argument_combination_is_a_usage_error() {
    // UNPAIRED_END_UNCERTAINTY without USE_END_IN_UNPAIRED_READS (Picard rejects it).
    let p = paths();
    let input = golden("basic.sorted.bam");
    let o = rgatk(&[
        "MarkDuplicates",
        "-I",
        s(&input),
        "-O",
        s(&p.out),
        "-M",
        s(&p.metrics),
        "--VALIDATION_STRINGENCY",
        "SILENT",
        "--FLOW_MODE",
        "true",
        "--FLOW_UNPAIRED_END_UNCERTAINTY",
        "2",
    ]);
    assert_eq!(o.status.code(), Some(2), "stderr: {}", stderr(&o));
    assert!(
        stderr(&o).contains("UNPAIRED_END_UNCERTAINTY"),
        "{}",
        stderr(&o)
    );
    assert_no_outputs(&p);
}

fn write_bam(path: &Path, sam_text: &str) {
    let mut r = sam::io::Reader::new(sam_text.as_bytes());
    let h = r.read_header().unwrap();
    let mut w = bam::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&h).unwrap();
    for rec in r.record_bufs(&h) {
        w.write_alignment_record(&h, &rec.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
}

#[test]
fn rejects_non_coordinate_header() {
    let p = paths();
    let input = p.root.join("qn.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:queryname\n@SQ\tSN:chr1\tLN:100000\n\
         r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    );
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert_eq!(o.status.code(), Some(1), "stderr: {}", stderr(&o));
    assert!(stderr(&o).contains("coordinate"), "{}", stderr(&o));
    assert_no_outputs(&p);
}

#[test]
fn rejects_out_of_order_records() {
    let p = paths();
    let input = p.root.join("unsorted.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         r1\t0\tchr1\t200\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         r2\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         u1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
    );
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert_eq!(o.status.code(), Some(1), "stderr: {}", stderr(&o));
    assert!(
        stderr(&o).contains("not coordinate sorted"),
        "{}",
        stderr(&o)
    );
    assert_no_outputs(&p);
}

#[test]
fn missing_input_fails() {
    let p = paths();
    let input = p.root.join("nope.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert_eq!(o.status.code(), Some(1), "stderr: {}", stderr(&o));
    assert!(stderr(&o).contains("nope.bam"), "{}", stderr(&o));
    assert_no_outputs(&p);
}

#[test]
fn unwritable_tmp_dir_fails() {
    let mut p = paths();
    // A path below a regular file can be neither created nor written.
    let file = p.root.join("plain_file");
    std::fs::write(&file, b"x").unwrap();
    p.tmp = file.join("sub");
    let input = golden("basic.sorted.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert_eq!(o.status.code(), Some(1), "stderr: {}", stderr(&o));
    assert!(stderr(&o).contains("sub"), "{}", stderr(&o));
    assert_no_outputs(&p);
}

#[test]
fn paired_input_fails_without_outputs() {
    let p = paths();
    let input = golden("paired_error.sorted.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert_eq!(o.status.code(), Some(1), "stderr: {}", stderr(&o));
    assert!(
        stderr(&o).contains("FLOW_MODE does not support paired reads"),
        "{}",
        stderr(&o)
    );
    assert_no_outputs(&p);
}

/// GATK opens `-R` whatever the input format (htsjdk `ReferenceSource`, see
/// rgatk_common::reference::check_path): with BAM input a missing file or a name without a FASTA
/// extension is a runtime error before any output (GATK exits 3 for both, checked with
/// scripts/oracle/gatk), and a valid `-R` leaves the BAM output byte-identical to GATK's.
#[test]
fn reference_is_checked_for_bam_input() {
    let input = golden("basic.sorted.bam");
    let p = paths();
    let o = rgatk(&wgsextract_args(
        s(&input),
        &p,
        &["-R", "/nonexistent/ref.fa"],
    ));
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(stderr(&o).contains("/nonexistent/ref.fa"), "{}", stderr(&o));
    assert_no_outputs(&p);

    let p = paths();
    let bad = p.root.join("ref.fasta2");
    std::fs::copy(reference_fasta(), &bad).unwrap();
    let o = rgatk(&wgsextract_args(s(&input), &p, &["-R", s(&bad)]));
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("not a supported reference file type"),
        "{}",
        stderr(&o)
    );
    assert_no_outputs(&p);

    let p = paths();
    let reference = reference_fasta();
    let o = rgatk(&wgsextract_args(s(&input), &p, &["-R", s(&reference)]));
    assert!(o.status.success(), "{}", stderr(&o));
    assert_eq!(
        common::first_block_difference(&golden("basic.wgse.bam"), &p.out),
        None
    );
}

fn reference_fasta() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/markdup/ref.fa")
}

#[test]
fn rejects_sam_input_clearly() {
    let p = paths();
    let input = p.root.join("in.sam");
    std::fs::write(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();
    let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
    assert_eq!(o.status.code(), Some(1), "stderr: {}", stderr(&o));
    assert!(
        stderr(&o).contains("SAM is not supported; the input must be BAM or CRAM 3"),
        "{}",
        stderr(&o)
    );
    assert_no_outputs(&p);
}

/// Writes a coordinate-sorted, single-end BAM of `n` mapped 100 bp reads (BGZF level 1, so the
/// test writes it quickly).
#[cfg(unix)]
fn write_large_bam(path: &Path, n: u32) {
    use noodles::bgzf;
    use std::io::Write as _;
    let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000000\n"
        .parse()
        .unwrap();
    let inner = bgzf::io::writer::Builder::default()
        .set_compression_level(bgzf::io::writer::CompressionLevel::FAST)
        .build_from_writer(std::fs::File::create(path).unwrap());
    let mut w = bam::io::Writer::from(inner);
    w.write_header(&header).unwrap();
    const LEN: u32 = 100;
    let seq: Vec<u8> = (0..LEN / 2)
        .map(|i| [0x12, 0x48, 0x84, 0x21][i as usize % 4])
        .collect();
    let mut b = Vec::new();
    for i in 0..n {
        let name = format!("r{i}");
        let flag: u16 = if i % 2 == 0 { 0 } else { 16 };
        b.clear();
        b.extend_from_slice(&0i32.to_le_bytes()); // ref id
        b.extend_from_slice(&(100 + (i / 4) as i32).to_le_bytes()); // pos
        b.push(name.len() as u8 + 1);
        b.push(60); // mapq
        b.extend_from_slice(&4680u16.to_le_bytes()); // bin
        b.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        b.extend_from_slice(&flag.to_le_bytes());
        b.extend_from_slice(&LEN.to_le_bytes()); // l_seq
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(name.as_bytes());
        b.push(0);
        b.extend_from_slice(&(LEN << 4).to_le_bytes()); // 100M
        b.extend_from_slice(&seq);
        b.extend(std::iter::repeat_n(30u8, LEN as usize));
        let inner = w.get_mut();
        inner.write_all(&(b.len() as u32).to_le_bytes()).unwrap();
        inner.write_all(&b).unwrap();
    }
    w.into_inner().finish().unwrap();
}

/// SIGTERM during a spilling run: rgatk stops, removes its spill directory and the hidden
/// temporary output/metrics files, writes no output, and exits 130.
#[cfg(unix)]
#[test]
fn sigterm_removes_spill_and_temporary_files() {
    use std::process::Stdio;
    use std::time::{Duration, Instant};
    let mut p = paths();
    let input = p.root.join("large.bam");
    write_large_bam(&input, 300_000);
    p.keep.push("large.bam".to_string());

    let args = wgsextract_args(s(&input), &p, &["--RGATK_READ_ENDS_IN_RAM", "1000"]);
    let mut child = Command::new(env!("CARGO_BIN_EXE_rgatk"))
        .args(&args)
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();

    // Wait until pass 1 has spilled, so the run is mid-way with files to clean up.
    let spill_entries = |p: &Paths| -> Vec<String> {
        std::fs::read_dir(&p.tmp)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .filter(|n| n.starts_with("rgatk-sort-"))
            .collect()
    };
    let deadline = Instant::now() + Duration::from_secs(120);
    while spill_entries(&p).is_empty() {
        assert!(
            child.try_wait().unwrap().is_none(),
            "rgatk finished before it spilled"
        );
        assert!(Instant::now() < deadline, "no spill directory appeared");
        std::thread::sleep(Duration::from_millis(2));
    }
    let killed = Command::new("kill")
        .args(["-TERM", &child.id().to_string()])
        .status()
        .unwrap();
    assert!(killed.success());
    let o = child.wait_with_output().unwrap();

    assert_eq!(o.status.code(), Some(130), "stderr: {}", stderr(&o));
    assert!(stderr(&o).contains("interrupted"), "{}", stderr(&o));
    let left: Vec<_> = std::fs::read_dir(&p.tmp)
        .unwrap()
        .map(|e| e.unwrap().file_name())
        .collect();
    assert!(left.is_empty(), "TMP_DIR not empty: {left:?}");
    assert_no_outputs(&p);
}

/// A wrong reference for a CRAM input (every `ctg*` contig cut to 300 bases, shorter than its
/// `@SQ LN`) is refused by the header check before any container is decoded, so the message is
/// the same at 1 and 4 threads and nothing panics on the way: with decoding started early, noodles
/// panicked in a worker on the short contig and the default panic hook printed it to stderr.
#[test]
fn wrong_cram_reference_fails_cleanly_at_any_thread_count() {
    let p = paths();
    let reference = p.root.join("short.fa");
    let mut text = String::new();
    let mut kept = 0usize;
    let mut cut = false;
    for line in std::fs::read_to_string(reference_fasta()).unwrap().lines() {
        if let Some(name) = line.strip_prefix('>') {
            cut = name.starts_with("ctg");
            kept = 0;
            text.push_str(line);
            text.push('\n');
        } else if !cut || kept < 300 {
            let take = if cut {
                line.len().min(300 - kept)
            } else {
                line.len()
            };
            kept += take;
            text.push_str(&line[..take]);
            text.push('\n');
        }
    }
    std::fs::write(&reference, text).unwrap();
    let input = golden("inputs/cram_multiref.cram");
    let mut seen = Vec::new();
    for threads in ["1", "4"] {
        let o = rgatk(&wgsextract_args(
            s(&input),
            &p,
            &["-R", s(&reference), "--RGATK_THREADS", threads],
        ));
        let e = stderr(&o);
        assert_eq!(o.status.code(), Some(1), "{threads}: {e}");
        assert!(
            e.contains("reference does not match") && e.contains("ctg"),
            "{threads}: {e}"
        );
        assert!(!e.contains("panicked"), "{threads}: {e}");
        assert_no_outputs(&p);
        seen.push(e);
    }
    assert_eq!(seen[0], seen[1]);
}

/// The BAM output is byte-identical whatever `--RGATK_THREADS` says, in any spelling or not
/// given: the option is left out of the command line recorded in `@PG CL` (and nothing else
/// depends on the thread count). Every run uses the same paths, which the command line records.
#[test]
fn bam_bytes_do_not_depend_on_thread_option() {
    let input = golden("basic.sorted.bam");
    let p = paths();
    let run = |extra: &[&str]| {
        let o = rgatk(&wgsextract_args(s(&input), &p, extra));
        assert!(o.status.success(), "{extra:?}: {}", stderr(&o));
        std::fs::read(&p.out).unwrap()
    };
    let unset = run(&[]);
    for extra in [
        &["--RGATK_THREADS", "1"][..],
        &["--RGATK_THREADS", "4"],
        &["--RGATK_THREADS=4"],
        &["-RGATK_THREADS", "3"],
    ] {
        assert!(run(extra) == unset, "{extra:?}");
    }

    // Picard's legacy syntax: `RGATK_THREADS=n` in any case.
    let legacy = |extra: &[&str]| {
        let i = format!("I={}", s(&input));
        let o_ = format!("O={}", s(&p.out));
        let m = format!("M={}", s(&p.metrics));
        let t = format!("TMP_DIR={}", s(&p.tmp));
        let mut args = vec![
            "MarkDuplicates",
            &i,
            &o_,
            &m,
            &t,
            "VALIDATION_STRINGENCY=SILENT",
            "FLOW_MODE=true",
            "FLOW_USE_END_IN_UNPAIRED_READS=true",
            "FLOW_USE_UNPAIRED_CLIPPED_END=true",
            "FLOW_UNPAIRED_END_UNCERTAINTY=0",
        ];
        args.extend_from_slice(extra);
        let o = rgatk(&args);
        assert!(o.status.success(), "{extra:?}: {}", stderr(&o));
        std::fs::read(&p.out).unwrap()
    };
    let unset = legacy(&[]);
    for extra in [
        &["RGATK_THREADS=1"][..],
        &["RGATK_THREADS=4"],
        &["rgatk_threads=2"],
    ] {
        assert!(legacy(extra) == unset, "{extra:?}");
    }
}

/// A CIGAR operator code above 8 fails as htsjdk's encoder does (GATK exits 3 on the
/// IllegalArgumentException), whether the read is unmapped (pass 2 only) or mapped (pass 1).
#[test]
fn markdup_cigar_op_9_exits_1() {
    for name in ["cigar_b.bam", "cigar_b_mapped.bam"] {
        let p = paths();
        let input = golden("inputs").join(name);
        let o = rgatk(&wgsextract_args(s(&input), &p, &[]));
        assert_eq!(o.status.code(), Some(1), "{name}: {}", stderr(&o));
        assert!(
            stderr(&o).contains("Unrecognized CigarOperator: 9"),
            "{name}: {}",
            stderr(&o)
        );
        assert_no_outputs(&p);
    }
}
