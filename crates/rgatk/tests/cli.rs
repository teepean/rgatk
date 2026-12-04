//! Command-line behaviour of `rgatk MarkDuplicates`.
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use noodles::sam::alignment::io::Write as _;
use noodles::{bam, sam};

const STRICT: rgatk_compare::BamDiffOptions = rgatk_compare::BamDiffOptions { strict_tags: true };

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

#[test]
fn rejects_non_silent_stringency() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let mut a = wgsextract_args(s(&input), &p, &[]);
    let i = a
        .iter()
        .position(|x| *x == "--VALIDATION_STRINGENCY")
        .unwrap();
    a[i + 1] = "STRICT";
    assert_usage_error(&rgatk(&a), &p, "VALIDATION_STRINGENCY");
}

#[test]
fn rejects_two_inputs() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let input2 = golden("mixed.sorted.bam");
    let o = rgatk(&wgsextract_args(s(&input), &p, &["-I", s(&input2)]));
    assert_usage_error(&o, &p, "INPUT");
}

#[test]
fn rejects_out_of_scope_values_and_accepts_defaults() {
    let input = golden("basic.sorted.bam");
    for (opt, bad, good) in [
        ("--REMOVE_DUPLICATES", "true", "false"),
        ("--REMOVE_SEQUENCING_DUPLICATES", "true", "false"),
        ("--TAG_DUPLICATE_SET_MEMBERS", "true", "false"),
        ("--TAGGING_POLICY", "All", "DontTag"),
        ("--DUPLEX_UMI", "true", "false"),
        (
            "--READ_NAME_REGEX",
            "(.*)",
            "<optimized capture of last three ':' separated fields as numeric values>",
        ),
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
    for opt in [
        "--BARCODE_TAG",
        "--READ_ONE_BARCODE_TAG",
        "--READ_TWO_BARCODE_TAG",
        "--MOLECULAR_IDENTIFIER_TAG",
    ] {
        let p = paths();
        assert_usage_error(
            &rgatk(&wgsextract_args(s(&input), &p, &[opt, "BX"])),
            &p,
            opt.trim_start_matches('-'),
        );
    }
}

#[test]
fn rejects_non_bam_output() {
    let input = golden("basic.sorted.bam");
    for name in ["out.cram", "out.sam"] {
        let mut p = paths();
        p.out = p.root.join(name);
        assert_usage_error(&rgatk(&wgsextract_args(s(&input), &p, &[])), &p, ".bam");
    }
}

#[test]
fn rejects_unknown_option() {
    let p = paths();
    let input = golden("basic.sorted.bam");
    let o = rgatk(&wgsextract_args(
        s(&input),
        &p,
        &["--ASSUME_SORT_ORDER", "coordinate"],
    ));
    assert_usage_error(&o, &p, "ASSUME_SORT_ORDER");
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
        stderr(&o).contains("input must be a BAM file; SAM/CRAM are not supported"),
        "{}",
        stderr(&o)
    );
    assert_no_outputs(&p);
}
