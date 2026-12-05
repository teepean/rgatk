//! `CREATE_INDEX`, `CREATE_MD5_FILE` and `COMPRESSION_LEVEL`: the files written beside the output
//! and the BAM compression level. GATK's goldens for them are rows of
//! tests/fixtures/markdup/cases.tsv (crates/rgatk/tests/cases.rs).
use std::io::Write as _;
use std::path::{Path, PathBuf};

use md5::{Digest, Md5};
use rgatk_compare::{check_index, diff_bams_with, BamDiffOptions};
use rgatk_markdup::args::FlowArgs;
use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::companions::{index_path, md5_path, write_index, Md5Writer};
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::output::OutputFormat;
use rgatk_markdup::{run, MarkDupArgs};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn bam_input(fixture: &str) -> PathBuf {
    root()
        .join("tests/golden/markdup")
        .join(format!("{fixture}.sorted.bam"))
}

fn test_reference() -> PathBuf {
    root().join("tests/fixtures/markdup/ref.fa")
}

/// Every fixture of tests/fixtures/markdup (each has a sorted BAM golden input).
fn fixtures() -> Vec<String> {
    let mut out: Vec<String> = std::fs::read_dir(root().join("tests/fixtures/markdup"))
        .unwrap()
        .filter_map(|e| {
            let name = e.unwrap().file_name().into_string().unwrap();
            name.strip_suffix(".sam").map(str::to_owned)
        })
        .collect();
    out.sort();
    out
}

/// The wgsextract arguments (`@wgse`), output `out.<ext>` in `work`, the test reference.
fn args(work: &Path, input: &Path, ext: &str) -> MarkDupArgs {
    std::fs::create_dir_all(work.join("tmp")).unwrap();
    MarkDupArgs {
        tmp_dirs: vec![work.join("tmp")],
        flow: FlowArgs {
            use_end_in_unpaired_reads: true,
            use_unpaired_clipped_end: true,
            unpaired_end_uncertainty: 0,
            ..Default::default()
        },
        command_line: "rgatk MarkDuplicates test".to_string(),
        reference: Some(test_reference()),
        ..MarkDupArgs::new(
            input.to_path_buf(),
            work.join(format!("out.{ext}")),
            work.join("out.metrics.txt"),
        )
    }
}

fn names_in(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

fn md5_hex(bytes: &[u8]) -> String {
    Md5::digest(bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

#[test]
fn bam_index_path_strips_bam() {
    // Port of htsjdk BAMFileWriter.createBamIndex: a trailing `.bam` (case-sensitive) is
    // replaced, anything else gets `.bai` appended.
    for (out, idx) in [
        ("dir/out.bam", "dir/out.bai"),
        ("out.bam", "out.bai"),
        ("dir/out.BAM", "dir/out.BAM.bai"),
        ("dir/out", "dir/out.bai"),
        ("dir/out.x.bam", "dir/out.x.bai"),
        ("dir/out.bam.tmp", "dir/out.bam.tmp.bai"),
        ("dir/.bam", "dir/.bai"),
    ] {
        assert_eq!(
            index_path(Path::new(out), OutputFormat::Bam),
            PathBuf::from(idx),
            "{out}"
        );
    }
}

#[test]
fn cram_index_path_appends_crai() {
    // Planning decision: `<out>.crai`, where htsjdk writes a BAI named `<out>.bai`.
    for (out, idx) in [
        ("dir/out.cram", "dir/out.cram.crai"),
        ("out.cram", "out.cram.crai"),
    ] {
        assert_eq!(
            index_path(Path::new(out), OutputFormat::Cram),
            PathBuf::from(idx)
        );
    }
}

#[test]
fn md5_path_appends_md5() {
    assert_eq!(
        md5_path(Path::new("dir/out.bam")),
        PathBuf::from("dir/out.bam.md5")
    );
    assert_eq!(
        md5_path(Path::new("dir/out.cram")),
        PathBuf::from("dir/out.cram.md5")
    );
}

#[test]
fn md5_writer_hashes_what_is_written() {
    // RFC 1321 test vectors. The digest of "a" starts with a zero digit, which Java's
    // BigInteger.toString(16) drops and Md5CalculatingOutputStream pads back.
    let mut w = Md5Writer::new(Vec::new());
    w.write_all(b"a").unwrap();
    w.write_all(b"bc").unwrap();
    let (bytes, hex) = w.finish();
    assert_eq!(bytes, b"abc");
    assert_eq!(hex, "900150983cd24fb0d6963f7d28e17f72");
    let (_, empty) = Md5Writer::new(Vec::new()).finish();
    assert_eq!(empty, "d41d8cd98f00b204e9800998ecf8427e");
    let (_, hex) = {
        let mut w = Md5Writer::new(std::io::sink());
        w.write_all(b"message digest").unwrap();
        w.finish()
    };
    assert_eq!(hex, "f96b697d7cb7938d525a2f31aaf161d0");
    let (_, hex) = {
        let mut w = Md5Writer::new(std::io::sink());
        w.write_all(b"a").unwrap();
        w.finish()
    };
    assert_eq!(hex, "0cc175b9c0f1b6a831c399e269772661");
}

/// For every fixture the run succeeds on, BAM and CRAM output: the index sits at `index_path`
/// and answers queries as a full scan of the output does; the MD5 file holds the MD5 of the
/// output's bytes; nothing else is left beside the output.
#[test]
fn index_answers_queries() {
    let mut checked = 0;
    for fixture in fixtures() {
        for (ext, format) in [("bam", OutputFormat::Bam), ("cram", OutputFormat::Cram)] {
            let dir = tempfile::tempdir().unwrap();
            let mut a = args(dir.path(), &bam_input(&fixture), ext);
            a.create_index = true;
            a.create_md5_file = true;
            if run(&a).is_err() {
                // Fixtures GATK or rgatk refuse (cram_noqual, paired_error; cram_edges to CRAM):
                // nothing at all is left.
                assert_eq!(names_in(dir.path()), ["tmp"], "{fixture}.{ext}");
                continue;
            }
            let index = index_path(&a.output, format);
            let md5 = md5_path(&a.output);
            let mut expected = vec![
                "out.metrics.txt".to_string(),
                format!("out.{ext}"),
                index.file_name().unwrap().to_string_lossy().into_owned(),
                md5.file_name().unwrap().to_string_lossy().into_owned(),
                "tmp".to_string(),
            ];
            expected.sort();
            assert_eq!(names_in(dir.path()), expected, "{fixture}.{ext}");
            let problems = check_index(&a.output, &index, Some(&test_reference()))
                .unwrap_or_else(|e| panic!("{fixture}.{ext}: {e:#}"));
            assert!(problems.is_empty(), "{fixture}.{ext}: {problems:?}");
            let written = std::fs::read_to_string(&md5).unwrap();
            assert_eq!(written.len(), 32, "{fixture}.{ext}: {written:?}");
            assert!(
                written
                    .bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b)),
                "{written:?}"
            );
            assert_eq!(written, md5_hex(&std::fs::read(&a.output).unwrap()));
            checked += 1;
        }
    }
    assert!(checked >= 25, "only {checked} runs succeeded");
}

/// The checker itself fails an index that does not belong to the file.
#[test]
fn index_check_detects_a_wrong_index() {
    let dir = tempfile::tempdir().unwrap();
    let mut outputs = Vec::new();
    for fixture in ["mixed", "strands"] {
        let work = dir.path().join(fixture);
        let mut a = args(&work, &bam_input(fixture), "bam");
        a.create_index = true;
        run(&a).unwrap();
        outputs.push(a.output);
    }
    let wrong = index_path(&outputs[1], OutputFormat::Bam);
    let problems = check_index(&outputs[0], &wrong, None);
    assert!(
        problems.as_ref().map_or(true, |p| !p.is_empty()),
        "{problems:?}"
    );
}

/// Without CREATE_INDEX / CREATE_MD5_FILE nothing is written beside the output.
#[test]
fn no_companions_by_default() {
    for ext in ["bam", "cram"] {
        let dir = tempfile::tempdir().unwrap();
        run(&args(dir.path(), &bam_input("mixed"), ext)).unwrap();
        assert_eq!(
            names_in(dir.path()),
            [&format!("out.{ext}"), "out.metrics.txt", "tmp"],
            "{ext}"
        );
    }
}

/// A run that fails leaves neither the output nor its index, MD5 or metrics, whether it fails
/// while writing records (a read CRAM cannot hold), when the last file is moved into place (the
/// metrics target is a non-empty directory), or when the index is (its target is one).
#[test]
fn failed_run_leaves_no_companions() {
    // Records: cram_edges has a mapped read with SEQ `*`, refused for CRAM output.
    let dir = tempfile::tempdir().unwrap();
    let mut a = args(dir.path(), &bam_input("cram_edges"), "cram");
    a.create_index = true;
    a.create_md5_file = true;
    run(&a).expect_err("sec_noseq cannot be written to CRAM");
    assert_eq!(names_in(dir.path()), ["tmp"]);

    for ext in ["bam", "cram"] {
        let format = if ext == "bam" {
            OutputFormat::Bam
        } else {
            OutputFormat::Cram
        };
        // Metrics last: everything already moved into place is removed again.
        let dir = tempfile::tempdir().unwrap();
        let mut a = args(dir.path(), &bam_input("mixed"), ext);
        a.create_index = true;
        a.create_md5_file = true;
        a.metrics = dir.path().join("metrics_dir");
        std::fs::create_dir(&a.metrics).unwrap();
        std::fs::write(a.metrics.join("x"), b"x").unwrap();
        let err = run(&a).expect_err("the metrics cannot be moved into place");
        assert!(err.to_string().contains("metrics_dir"), "{err}");
        assert_eq!(names_in(dir.path()), ["metrics_dir", "tmp"], "{ext}");

        // The index target is a non-empty directory.
        let dir = tempfile::tempdir().unwrap();
        let mut a = args(dir.path(), &bam_input("mixed"), ext);
        a.create_index = true;
        a.create_md5_file = true;
        let index = index_path(&a.output, format);
        std::fs::create_dir(&index).unwrap();
        std::fs::write(index.join("x"), b"x").unwrap();
        let index_name = index.file_name().unwrap().to_string_lossy().into_owned();
        let err = run(&a).expect_err("the index cannot be moved into place");
        assert!(err.to_string().contains(&index_name), "{err}");
        let mut expected = vec![index_name, "tmp".to_string()];
        expected.sort();
        assert_eq!(names_in(dir.path()), expected, "{ext}");
    }
}

/// Cancelling while the index is built (`write_index` polls the flag per BAM record batch and
/// per CRAM container) stops with `Interrupted`. A run cancelled then leaves no output, index,
/// MD5 file, metrics or temporary file, as one cancelled during pass 2 does.
#[test]
fn cancel_during_indexing_leaves_nothing() {
    let reference = rgatk_markdup::reference::open(&test_reference()).unwrap();
    for (ext, format) in [("bam", OutputFormat::Bam), ("cram", OutputFormat::Cram)] {
        // The indexer itself: a cancelled flag stops it before it writes anything.
        let dir = tempfile::tempdir().unwrap();
        let a = args(dir.path(), &bam_input("mixed"), ext);
        run(&a).unwrap();
        let cancel = CancelFlag::new();
        cancel.cancel();
        let dst = dir.path().join("index");
        let err = write_index(
            &a.output,
            format,
            Some(&reference),
            &dst,
            rgatk_markdup::threads::Threads::available(),
            &cancel,
        )
        .expect_err("cancelled");
        assert!(matches!(err, MarkDupError::Interrupted), "{ext}: {err}");
        assert!(!dst.exists(), "{ext}");
        // Not cancelled: the same call writes a good index.
        write_index(
            &a.output,
            format,
            Some(&reference),
            &dst,
            rgatk_markdup::threads::Threads::available(),
            &CancelFlag::new(),
        )
        .unwrap();
        let problems = check_index(&a.output, &dst, Some(&test_reference())).unwrap();
        assert!(problems.is_empty(), "{ext}: {problems:?}");

        // A whole run whose flag is set when indexing starts: everything is removed.
        let dir = tempfile::tempdir().unwrap();
        let mut a = args(dir.path(), &bam_input("mixed"), ext);
        a.create_index = true;
        a.create_md5_file = true;
        let flag = a.cancel.clone();
        rgatk_markdup::companions::set_index_start_hook(Some(Box::new(move || flag.cancel())));
        let res = run(&a);
        rgatk_markdup::companions::set_index_start_hook(None);
        let err = res.expect_err("cancelled while indexing");
        assert!(matches!(err, MarkDupError::Interrupted), "{ext}: {err}");
        assert_eq!(names_in(dir.path()), ["tmp"], "{ext}");
        assert!(names_in(&dir.path().join("tmp")).is_empty(), "{ext}");
    }
}

/// COMPRESSION_LEVEL sets the BGZF level of BAM output: level 0 stores the blocks, 9 compresses
/// best; the records are the same. Without it the level is noodles' default, 6.
#[test]
fn level0_output_larger_than_level9_same_records() {
    let dir = tempfile::tempdir().unwrap();
    let mut outputs = Vec::new();
    for level in [Some(0), Some(9), Some(6), None] {
        let work = dir.path().join(format!("{level:?}"));
        let mut a = args(&work, &bam_input("mixed"), "bam");
        a.compression_level = level;
        run(&a).unwrap();
        outputs.push(a.output);
    }
    let size = |p: &Path| std::fs::metadata(p).unwrap().len();
    assert!(
        size(&outputs[0]) > size(&outputs[1]),
        "level 0: {} bytes, level 9: {} bytes",
        size(&outputs[0]),
        size(&outputs[1])
    );
    for other in &outputs[1..] {
        let d = diff_bams_with(&outputs[0], other, &BamDiffOptions::STRICT).unwrap();
        assert!(d.is_empty(), "{d:?}");
    }
    assert_eq!(
        std::fs::read(&outputs[2]).unwrap(),
        std::fs::read(&outputs[3]).unwrap(),
        "the default level is 6"
    );
}
