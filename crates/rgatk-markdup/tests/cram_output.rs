//! CRAM output (`run` with an `OUTPUT` ending in `.cram`): records and header against GATK's
//! CRAM goldens, the encode-side actions of the CRAM facts table
//! (docs/superpowers/results/2026-12-markdup-cram.md), the reference requirement and the output
//! format by extension. The other CRAM-output rows are in crates/rgatk/tests/cases.rs.
use std::path::{Path, PathBuf};

use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::RecordBuf;
use rgatk_compare::alignment::AlignmentReader;
use rgatk_compare::{diff_bams_with, diff_metrics, BamDiffOptions};
use rgatk_markdup::args::FlowArgs;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::output::{create_sink, output_format, OutputFormat};
use rgatk_markdup::{reference, run, MarkDupArgs};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn bam_input(fixture: &str) -> PathBuf {
    root()
        .join("tests/golden/markdup")
        .join(format!("{fixture}.sorted.bam"))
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

/// The wgsextract arguments (`@wgse` in tests/fixtures/markdup/cases.tsv), CRAM output.
fn args(work: &Path, input: &Path, reference: Option<&Path>) -> MarkDupArgs {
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
        reference: reference.map(Path::to_path_buf),
        ..MarkDupArgs::new(
            input.to_path_buf(),
            work.join("out.cram"),
            work.join("out.metrics.txt"),
        )
    }
}

fn read_all(path: &Path) -> Vec<RecordBuf> {
    let mut r = AlignmentReader::open(path, Some(&test_reference())).unwrap();
    let mut out = Vec::new();
    while let Some(rec) = r.next_record().unwrap() {
        out.push(rec);
    }
    out
}

/// Every record of `path` with its tags as typed strings in stored order.
fn entries(path: &Path) -> Vec<(RecordBuf, Option<Vec<String>>)> {
    let mut r = AlignmentReader::open(path, Some(&test_reference())).unwrap();
    let mut out = Vec::new();
    while let Some(e) = r.next_entry(true).unwrap() {
        out.push(e);
    }
    out
}

fn named<'a>(records: &'a [RecordBuf], name: &str) -> &'a RecordBuf {
    records
        .iter()
        .find(|r| r.name().map(|n| n.to_vec()) == Some(name.as_bytes().to_vec()))
        .unwrap_or_else(|| panic!("no record {name}"))
}

const COMPARE: fn() -> BamDiffOptions = || BamDiffOptions {
    reference: Some(test_reference()),
    ..BamDiffOptions::STRICT
};

/// `out` equals GATK's golden `<stem>.cram` record for record and header, and the metrics match.
fn assert_matches_golden(stem: &str, a: &MarkDupArgs) {
    let d = diff_bams_with(&case_golden(&format!("{stem}.cram")), &a.output, &COMPARE()).unwrap();
    assert!(d.is_empty(), "{stem}: {d:?}");
    let m = diff_metrics(&case_golden(&format!("{stem}.metrics.txt")), &a.metrics).unwrap();
    assert!(m.is_empty(), "{stem}: {m:?}");
}

/// Files left in `dir` besides `tmp/` (a failed run leaves none).
fn leftovers(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n != "tmp")
        .collect();
    v.sort();
    v
}

/// Encoding row "RG not in header": htsjdk loses an `RG` naming no header read group
/// (CRAMCompressionRecord.java:198-210); noodles would refuse the record.
#[test]
fn rg_not_in_header_dropped() {
    let dir = tempfile::tempdir().unwrap();
    let a = args(dir.path(), &bam_input("libraries"), Some(&test_reference()));
    run(&a).unwrap();
    let golden = read_all(&case_golden("libraries.cram_out.cram"));
    let ours = read_all(&a.output);
    let rg = Tag::READ_GROUP;
    assert!(named(&golden, "l_n2").data().get(&rg).is_none());
    assert!(named(&ours, "l_n2").data().get(&rg).is_none());
    assert!(named(&ours, "l_a1").data().get(&rg).is_some());
    assert_matches_golden("libraries.cram_out", &a);
}

/// The header row: rgatk's header equals GATK's (`@SQ M5`, which noodles adds and GATK does not
/// for BAM input, is compared only where both have it).
#[test]
fn cram_output_header_matches_golden() {
    let dir = tempfile::tempdir().unwrap();
    let a = args(dir.path(), &bam_input("mixed"), Some(&test_reference()));
    run(&a).unwrap();
    let d = diff_bams_with(&case_golden("mixed.cram_out.cram"), &a.output, &COMPARE()).unwrap();
    assert!(d.header_diffs.is_empty(), "{:?}", d.header_diffs);
    assert_matches_golden("mixed.cram_out", &a);
}

/// CRAM in, CRAM out: the input's `@SQ M5` kept, records as GATK's.
#[test]
fn cram_to_cram_matches_golden() {
    let dir = tempfile::tempdir().unwrap();
    let a = args(dir.path(), &cram_input("mixed"), Some(&test_reference()));
    run(&a).unwrap();
    assert_matches_golden("mixed.cram_both", &a);
}

/// Encoding row "Missing SEQ": a mapped record with SEQ `*` stops the run with an error naming
/// it and suggesting BAM output; nothing is left behind.
#[test]
fn mapped_seq_star_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let a = args(
        dir.path(),
        &bam_input("cram_edges"),
        Some(&test_reference()),
    );
    let e = run(&a).unwrap_err();
    assert!(matches!(e, MarkDupError::Unsupported(_)), "{e:?}");
    let msg = e.to_string();
    assert!(
        msg.contains("sec_noseq") && msg.contains("BAM output"),
        "{msg}"
    );
    assert!(
        leftovers(dir.path()).is_empty(),
        "{:?}",
        leftovers(dir.path())
    );
}

/// `cram_edges` holds the other encoding rows (unpaired mate fields and pair flags, missing
/// QUAL, tag types and order, `RG` not in the header, lowercase reference, IUPAC bases, an
/// unmapped-mate pair). Without `sec_noseq`, which rgatk refuses, every record and its tags
/// (types, order) equal GATK's `cram_edges.cram_out` (`sec_noseq` is secondary: no read end, so
/// no other record's flags depend on it).
#[test]
fn cram_edges_records_match_golden_without_sec_noseq() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    let source = rgatk_markdup::input::open_input(
        &bam_input("cram_edges"),
        rgatk_markdup::input::InputFormat::Bam,
        None,
        rgatk_markdup::threads::Threads::available(),
        &rgatk_markdup::cancel::CancelFlag::new(),
    )
    .unwrap();
    let mut sink = create_sink(
        std::fs::File::create(&input).unwrap(),
        OutputFormat::Bam,
        None,
        None,
        rgatk_markdup::threads::Threads::available(),
        &rgatk_markdup::cancel::CancelFlag::new(),
    )
    .unwrap();
    sink.write_header(&source.header).unwrap();
    let mut blocks = source.blocks;
    let mut buf = Vec::new();
    while blocks.next_block(&mut buf).unwrap() {
        if !buf[32..].starts_with(b"sec_noseq\0") {
            sink.write_block(&buf).unwrap();
        }
    }
    sink.finish().unwrap();

    let work = dir.path().join("w");
    let a = args(&work, &input, Some(&test_reference()));
    run(&a).unwrap();
    let want: Vec<_> = entries(&case_golden("cram_edges.cram_out.cram"))
        .into_iter()
        .filter(|(r, _)| r.name().map(|n| n.to_vec()) != Some(b"sec_noseq".to_vec()))
        .collect();
    let got = entries(&a.output);
    assert_eq!(got.len(), want.len());
    for (g, w) in got.iter().zip(&want) {
        assert_eq!(g, w);
    }
}

#[test]
fn cram_output_without_reference_fails() {
    let dir = tempfile::tempdir().unwrap();
    let a = args(dir.path(), &bam_input("basic"), None);
    let e = run(&a).unwrap_err();
    assert!(
        matches!(&e, MarkDupError::ReferenceRequired { what } if what.contains("CRAM output")),
        "{e:?}"
    );
    assert!(leftovers(dir.path()).is_empty());
}

/// BAM input, CRAM output: the header's `@SQ M5` is checked against the FASTA as for CRAM input.
#[test]
fn bam_input_cram_output_checks_m5() {
    let dir = tempfile::tempdir().unwrap();
    // `cram_both`'s input header carries M5; take a BAM with it: rgatk's own BAM output of it.
    let with_m5 = dir.path().join("with_m5.bam");
    let mut b = args(dir.path(), &cram_input("basic"), Some(&test_reference()));
    b.output = with_m5.clone();
    b.metrics = dir.path().join("with_m5.metrics.txt");
    run(&b).unwrap();
    // A reference whose chr1 differs in one base.
    let text = std::fs::read_to_string(test_reference()).unwrap();
    let edited = text.replacen("\nA", "\nC", 1);
    assert_ne!(text, edited);
    let reference = dir.path().join("ref.fa");
    std::fs::write(&reference, edited).unwrap();
    std::fs::copy(
        root().join("tests/fixtures/markdup/ref.fa.fai"),
        dir.path().join("ref.fa.fai"),
    )
    .unwrap();
    let work = dir.path().join("w");
    let a = args(&work, &with_m5, Some(&reference));
    let e = run(&a).unwrap_err();
    assert!(matches!(e, MarkDupError::ReferenceMismatch { .. }), "{e:?}");
    assert!(leftovers(&work).is_empty());
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:491-497 and :436-446
/// (`SamReader.Type.hasValidFileExtension`, a case-sensitive suffix of the file name).
#[test]
fn output_format_by_extension() {
    let f = |p: &str| output_format(Path::new(p));
    assert_eq!(f("a/out.cram").unwrap(), OutputFormat::Cram);
    assert_eq!(f("out.bam").unwrap(), OutputFormat::Bam);
    assert_eq!(f("out.txt").unwrap(), OutputFormat::Bam);
    assert_eq!(f("out.CRAM").unwrap(), OutputFormat::Bam);
    assert_eq!(f("out").unwrap(), OutputFormat::Bam);
    assert!(matches!(f("out.sam"), Err(MarkDupError::Unsupported(_))));
}

/// `write_blocks` (a buffer of `block_size`-prefixed records) writes the same CRAM records as
/// `write_block` per record (fields and tags with their types and order).
#[test]
fn write_blocks_equals_write_block() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&test_reference()).unwrap();
    let input = rgatk_markdup::input::open_input(
        &bam_input("mixed"),
        rgatk_markdup::input::InputFormat::Bam,
        None,
        rgatk_markdup::threads::Threads::available(),
        &rgatk_markdup::cancel::CancelFlag::new(),
    )
    .unwrap();
    let header = input.header.clone();
    let mut blocks = input.blocks;
    let mut prefixed = Vec::new();
    let mut each = Vec::new();
    let mut buf = Vec::new();
    while blocks.next_block(&mut buf).unwrap() {
        prefixed.extend_from_slice(&(buf.len() as u32).to_le_bytes());
        prefixed.extend_from_slice(&buf);
        each.push(buf.clone());
    }
    let one = dir.path().join("one.cram");
    let many = dir.path().join("many.cram");
    let mut s = create_sink(
        std::fs::File::create(&one).unwrap(),
        OutputFormat::Cram,
        Some(&reference),
        None,
        rgatk_markdup::threads::Threads::available(),
        &rgatk_markdup::cancel::CancelFlag::new(),
    )
    .unwrap();
    s.write_header(&header).unwrap();
    for b in &each {
        s.write_block(b).unwrap();
    }
    s.finish().unwrap();
    let mut s = create_sink(
        std::fs::File::create(&many).unwrap(),
        OutputFormat::Cram,
        Some(&reference),
        None,
        rgatk_markdup::threads::Threads::available(),
        &rgatk_markdup::cancel::CancelFlag::new(),
    )
    .unwrap();
    s.write_header(&header).unwrap();
    s.write_blocks(&prefixed).unwrap();
    s.finish().unwrap();
    // Records, not bytes: noodles orders the tag blocks of a container by hash-map iteration,
    // so two runs over the same records may differ in bytes.
    assert_eq!(entries(&one), entries(&many));
    assert_eq!(entries(&one).len(), each.len());
}
