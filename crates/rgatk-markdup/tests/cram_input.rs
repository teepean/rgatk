//! CRAM input (`run` with a CRAM `INPUT` and `reference`): the `@SQ M5` check against the FASTA,
//! the reference requirement, input format detection, and one CRAM fixture compared record for
//! record with GATK's golden (the other CRAM rows are in crates/rgatk/tests/cases.rs).
//! References are copies of tests/fixtures/markdup/ref.fa in a temporary directory, edited.
use std::io::Read;
use std::path::{Path, PathBuf};

use noodles::sam;
use rgatk_markdup::args::FlowArgs;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::input::{open_input, InputFormat};
use rgatk_markdup::{run, MarkDupArgs};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn cram_input(fixture: &str) -> PathBuf {
    root()
        .join("tests/golden/markdup/inputs")
        .join(format!("{fixture}.cram"))
}

fn case_golden(name: &str) -> PathBuf {
    root().join("tests/golden/markdup/cases").join(name)
}

fn test_reference() -> PathBuf {
    root().join("tests/fixtures/markdup/ref.fa")
}

/// The wgsextract arguments (`@wgse` in tests/fixtures/markdup/cases.tsv).
fn args(work: &Path, input: &Path, reference: Option<&Path>) -> MarkDupArgs {
    MarkDupArgs {
        tmp_dirs: vec![work.join("tmp")],
        flow: FlowArgs {
            use_end_in_unpaired_reads: true,
            use_unpaired_clipped_end: true,
            unpaired_end_uncertainty: 0,
            ..Default::default()
        },
        command_line: "rgatk MarkDuplicates test".to_string(),
        reference: reference.map(Path::to_path_buf),
        ..MarkDupArgs::new(
            input.to_path_buf(),
            work.join("out.bam"),
            work.join("out.metrics.txt"),
        )
    }
}

/// The test reference copied into `dir` as `ref.fa` after `edit`, with its `.fai` when
/// `with_fai` (only valid if `edit` keeps every line where it was).
fn edited_reference(dir: &Path, with_fai: bool, edit: impl FnOnce(String) -> String) -> PathBuf {
    let text = std::fs::read_to_string(test_reference()).unwrap();
    let path = dir.join("ref.fa");
    std::fs::write(&path, edit(text)).unwrap();
    if with_fai {
        std::fs::copy(
            root().join("tests/fixtures/markdup/ref.fa.fai"),
            dir.join("ref.fa.fai"),
        )
        .unwrap();
    }
    path
}

/// The FASTA text with `f` applied to the sequence lines of `contig`.
fn map_contig(text: &str, contig: &str, mut f: impl FnMut(&str) -> Option<String>) -> String {
    let mut out = String::new();
    let mut inside = false;
    for line in text.lines() {
        if let Some(name) = line.strip_prefix('>') {
            inside = name.split_whitespace().next() == Some(contig);
            out.push_str(line);
            out.push('\n');
        } else if inside {
            if let Some(l) = f(line) {
                out.push_str(&l);
                out.push('\n');
            }
        } else {
            out.push_str(line);
            out.push('\n');
        }
    }
    out
}

fn entries(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// A fresh work directory (with its TMP_DIR) inside `dir`.
fn work(dir: &Path) -> PathBuf {
    let w = dir.join("work");
    std::fs::create_dir_all(w.join("tmp")).unwrap();
    w
}

/// Runs `basic.cram` against `reference` and expects a failure that leaves no outputs.
fn expect_failure(dir: &Path, reference: Option<&Path>) -> MarkDupError {
    let w = work(dir);
    let err = run(&args(&w, &cram_input("basic"), reference)).expect_err("must fail");
    assert_eq!(entries(&w), ["tmp"], "{err}");
    err
}

/// Every record of a BAM as its raw decompressed block (without `block_size`).
fn raw_blocks(path: &Path) -> Vec<Vec<u8>> {
    let mut all = Vec::new();
    noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap())
        .read_to_end(&mut all)
        .unwrap();
    let u32_at = |p: usize| u32::from_le_bytes(all[p..p + 4].try_into().unwrap()) as usize;
    assert_eq!(&all[..4], b"BAM\x01");
    let mut p = 8 + u32_at(4);
    let n_ref = u32_at(p);
    p += 4;
    for _ in 0..n_ref {
        p += 4 + u32_at(p) + 4;
    }
    let mut blocks = Vec::new();
    while p < all.len() {
        let n = u32_at(p);
        blocks.push(all[p + 4..p + 4 + n].to_vec());
        p += 4 + n;
    }
    blocks
}

/// `out` equals GATK's golden `<stem>.bam` record for record (raw bytes and strict fields) and
/// its metrics equal `<stem>.metrics.txt`.
fn assert_matches_golden(stem: &str, out: &Path, metrics: &Path) {
    let golden = case_golden(&format!("{stem}.bam"));
    let d = rgatk_compare::diff_bams_with(&golden, out, &rgatk_compare::BamDiffOptions::STRICT)
        .unwrap();
    assert!(d.is_empty(), "{stem}: {d:?}");
    let (want, got) = (raw_blocks(&golden), raw_blocks(out));
    assert_eq!(want.len(), got.len(), "{stem}: record count");
    for (i, (w, g)) in want.iter().zip(&got).enumerate() {
        assert_eq!(w, g, "{stem}: record {i} differs");
    }
    let m =
        rgatk_compare::diff_metrics(&case_golden(&format!("{stem}.metrics.txt")), metrics).unwrap();
    assert!(m.is_empty(), "{stem}: {m:?}");
}

#[test]
fn m5_mismatch_names_contig() {
    let dir = tempfile::tempdir().unwrap();
    let mut first = true;
    let reference = edited_reference(dir.path(), true, |t| {
        map_contig(&t, "chr2", |l| {
            if std::mem::take(&mut first) {
                let b = if l.starts_with('A') { "C" } else { "A" };
                Some(format!("{b}{}", &l[1..]))
            } else {
                Some(l.to_string())
            }
        })
    });
    let err = expect_failure(dir.path(), Some(&reference));
    assert!(
        matches!(&err, MarkDupError::ReferenceMismatch { contig, .. } if contig == "chr2"),
        "{err:?}"
    );
    let msg = err.to_string();
    assert!(msg.contains("chr2") && msg.contains("MD5"), "{msg}");
}

#[test]
fn m5_length_mismatch() {
    let dir = tempfile::tempdir().unwrap();
    // One base fewer at the end of chr2 (100000 bases: 1666 lines of 60, then 40); no .fai (the
    // copied one would no longer fit).
    let mut line = 0;
    let reference = edited_reference(dir.path(), false, |t| {
        map_contig(&t, "chr2", |l| {
            line += 1;
            Some(if line == 1667 {
                l[1..].to_string()
            } else {
                l.to_string()
            })
        })
    });
    let err = expect_failure(dir.path(), Some(&reference));
    assert!(
        matches!(&err, MarkDupError::ReferenceMismatch { contig, .. } if contig == "chr2"),
        "{err:?}"
    );
    let msg = err.to_string();
    assert!(msg.contains("length") && msg.contains("99999"), "{msg}");
}

#[test]
fn missing_contig_for_m5_sq() {
    let dir = tempfile::tempdir().unwrap();
    let reference = edited_reference(dir.path(), false, |t| {
        let without = map_contig(&t, "chr2", |_| None);
        without.replace(">chr2\n", "")
    });
    let err = expect_failure(dir.path(), Some(&reference));
    assert!(
        matches!(&err, MarkDupError::ReferenceMismatch { contig, .. } if contig == "chr2"),
        "{err:?}"
    );
    assert!(err.to_string().contains("not in"), "{err}");
}

#[test]
fn extra_fasta_contig_allowed() {
    let dir = tempfile::tempdir().unwrap();
    // Appended after the indexed contigs, so the copied .fai still fits the others; it is
    // dropped anyway to also index in memory.
    let reference = edited_reference(dir.path(), false, |t| t + ">decoy\nACGTNACGT\n");
    let w = work(dir.path());
    let a = args(&w, &cram_input("basic"), Some(&reference));
    run(&a).unwrap();
    assert_matches_golden("basic.cram_in", &a.output, &a.metrics);
}

#[test]
fn lowercase_reference_md5_matches() {
    let dir = tempfile::tempdir().unwrap();
    let reference = edited_reference(dir.path(), true, |t| {
        t.lines()
            .map(|l| {
                if l.starts_with('>') {
                    l.to_string()
                } else {
                    l.to_ascii_lowercase()
                }
            })
            .collect::<Vec<_>>()
            .join("\n")
            + "\n"
    });
    let w = work(dir.path());
    // cram_edges has reads over lowercase-sensitive features (substitutions, `lc_read`).
    let a = args(&w, &cram_input("cram_edges"), Some(&reference));
    run(&a).unwrap();
    assert_matches_golden("cram_edges.cram_in", &a.output, &a.metrics);
}

#[test]
fn missing_fai_is_indexed_in_memory() {
    let dir = tempfile::tempdir().unwrap();
    let reference = edited_reference(dir.path(), false, |t| t);
    let w = work(dir.path());
    let a = args(&w, &cram_input("basic"), Some(&reference));
    run(&a).unwrap();
    assert!(
        !dir.path().join("ref.fa.fai").exists(),
        "no .fai is written"
    );
    assert_matches_golden("basic.cram_in", &a.output, &a.metrics);
}

#[test]
fn cram_input_without_reference_fails() {
    let dir = tempfile::tempdir().unwrap();
    let err = expect_failure(dir.path(), None);
    assert!(
        matches!(&err, MarkDupError::ReferenceRequired { .. }),
        "{err:?}"
    );
    assert!(err.to_string().contains("REFERENCE_SEQUENCE"), "{err}");
}

#[test]
fn sam_input_rejected_names_sam() {
    let dir = tempfile::tempdir().unwrap();
    let sam = dir.path().join("in.bam");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         r1\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    )
    .unwrap();
    let w = work(dir.path());
    let err = run(&args(&w, &sam, Some(&test_reference()))).expect_err("must fail");
    assert!(
        matches!(
            &err,
            MarkDupError::UnsupportedInput {
                detected: "SAM",
                ..
            }
        ),
        "{err:?}"
    );
    assert!(err.to_string().contains("SAM"), "{err}");
    assert_eq!(entries(&w), ["tmp"]);
}

/// `mixed` has an unplaced unmapped tail and pairs with an unmapped mate (attached in the CRAM);
/// also run with spills.
#[test]
fn unplaced_tail_and_mates_match_golden() {
    for max_in_ram in [1_000_000, 2] {
        let dir = tempfile::tempdir().unwrap();
        let w = work(dir.path());
        let a = MarkDupArgs {
            max_read_ends_in_ram: max_in_ram,
            ..args(&w, &cram_input("mixed"), Some(&test_reference()))
        };
        run(&a).unwrap();
        assert_matches_golden("mixed.cram_in", &a.output, &a.metrics);
        assert!(entries(&w.join("tmp")).is_empty());
    }
}

/// `REFERENCE_SEQUENCE` must have one of htsjdk's FASTA extensions, for CRAM input too.
#[test]
fn reference_needs_a_fasta_extension() {
    let dir = tempfile::tempdir().unwrap();
    let reference = dir.path().join("ref.fasta2");
    std::fs::copy(test_reference(), &reference).unwrap();
    let err = expect_failure(dir.path(), Some(&reference));
    assert!(
        matches!(&err, MarkDupError::UnsupportedReference { .. }),
        "{err:?}"
    );
    assert!(err.to_string().contains("ref.fasta2"), "{err}");
}

/// An `@SQ` without `M5` whose contig is in the FASTA must have its length (a shorter contig
/// would make noodles panic); one missing from the FASTA is allowed.
#[test]
fn sq_length_checked_without_m5() {
    let header = |sq: &str| {
        let text = format!("@HD\tVN:1.6\tSO:coordinate\n{sq}");
        sam::io::Reader::new(text.as_bytes()).read_header().unwrap()
    };
    let reference = rgatk_markdup::reference::open(&test_reference()).unwrap();
    let ok = header("@SQ\tSN:chr2\tLN:100000\n@SQ\tSN:not_in_fasta\tLN:5\n");
    reference.verify_header_md5s(&ok).unwrap();
    let short = header("@SQ\tSN:ctg01\tLN:2000\n@SQ\tSN:chr2\tLN:100001\n");
    let err = reference.verify_header_md5s(&short).unwrap_err();
    assert!(
        matches!(&err, rgatk_common::error::RefError::ReferenceMismatch { contig, .. } if contig == "chr2"),
        "{err:?}"
    );
    assert!(err.to_string().contains("LN 100001"), "{err}");
}

/// The CRAM source keeps returning false after its last record, like the BAM source.
#[test]
fn cram_blocks_are_fused() {
    let reference = rgatk_markdup::reference::open(&test_reference()).unwrap();
    let mut input = open_input(
        &cram_input("mixed"),
        InputFormat::Cram,
        Some(&reference),
        rgatk_markdup::threads::Threads::available(),
        &rgatk_markdup::cancel::CancelFlag::new(),
    )
    .unwrap();
    let mut buf = Vec::new();
    let mut n = 0;
    while input.blocks.next_block(&mut buf).unwrap() {
        n += 1;
    }
    assert_eq!(n, 19);
    for _ in 0..3 {
        assert!(!input.blocks.next_block(&mut buf).unwrap());
    }
}
