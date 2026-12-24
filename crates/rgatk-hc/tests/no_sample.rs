//! Reads whose header names no sample: GATK refuses them, rgatk treats them as one sample called
//! `sample`. Expected output: GATK's goldens for the same reads with a read group, with the
//! golden's sample name replaced.

mod common;

use std::fs;
use std::path::{Path, PathBuf};

use common::flowcases::{flow_case, flow_golden, flow_input, flow_run_config};
use common::readergen::bam_from_sam_text;
use common::vcfcases::{case, config, golden, gvcf_case, gvcf_golden, input, records, root, Case};
use noodles::sam::alignment::io::Write as _;
use noodles::{bam, cram, sam};
use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_hc::{
    run_genotype_gvcfs, run_haplotype_caller, GgvcfRunConfig, GgvcfTuning, HcError, HcRunConfig,
    ReadSource,
};

/// How a file fails to name a sample.
#[derive(Clone, Copy, Debug)]
enum Form {
    /// No `@RG` line and no `RG` tags.
    NoReadGroup,
    /// No `@RG` line, but the reads carry `RG`.
    DanglingTags,
    /// An `@RG` line without `SM`, which the reads name.
    NoSm,
}

const FORMS: [Form; 3] = [Form::NoReadGroup, Form::DanglingTags, Form::NoSm];

/// The SAM text of `bam`, changed to `form`.
fn sam_text(bam: &Path, form: Form) -> String {
    let mut reader = bam::io::Reader::new(fs::File::open(bam).unwrap());
    let header = reader.read_header().unwrap();
    let mut writer = sam::io::Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for r in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &r.unwrap()).unwrap();
    }
    let text = String::from_utf8(writer.into_inner()).unwrap();
    assert!(text.contains("\tRG:Z:"));
    let mut out = String::new();
    for line in text.lines() {
        let is_rg = line.starts_with("@RG");
        let fields: Vec<&str> = line
            .split('\t')
            .filter(|f| match form {
                Form::NoReadGroup => !f.starts_with("RG:Z:"),
                Form::DanglingTags => true,
                Form::NoSm => !(is_rg && f.starts_with("SM:")),
            })
            .collect();
        if !is_rg || matches!(form, Form::NoSm) {
            out.push_str(&fields.join("\t"));
            out.push('\n');
        }
    }
    out
}

fn unnamed_bam(case: &Case, form: Form, dir: &Path) -> PathBuf {
    bam_from_sam_text(dir, "unnamed", &sam_text(&input(case), form))
}

/// `golden` with its `#CHROM` line naming `sample`.
fn renamed(golden: &[u8]) -> String {
    let text = std::str::from_utf8(golden).unwrap();
    assert!(!records(golden).is_empty());
    assert!(text.contains("\tFORMAT\tsample1\n"));
    text.replace("\tFORMAT\tsample1\n", "\tFORMAT\tsample\n")
}

fn run(config: &HcRunConfig) -> String {
    let summary = run_haplotype_caller(config).unwrap();
    assert!(summary.records > 0);
    fs::read_to_string(&config.output).unwrap()
}

#[test]
fn every_form_gives_gatks_records_for_one_sample() {
    for (case, golden) in [
        (case("snv_indel.p2"), golden("snv_indel.p2", "vcf")),
        (
            gvcf_case("snv_indel.p2"),
            gvcf_golden("snv_indel.p2", "g.vcf"),
        ),
        (case("snv_indel.bed"), golden("snv_indel.bed", "vcf")),
    ] {
        for form in FORMS {
            for threads in [1, 8] {
                let dir = tempfile::tempdir().unwrap();
                let mut c = config(&case, dir.path(), threads);
                c.input = unnamed_bam(&case, form, dir.path());
                assert!(
                    run(&c) == renamed(&golden),
                    "{} {form:?} on {threads} threads differs",
                    case.name
                );
            }
        }
    }
}

/// On chrA only: noodles' CRAM indexer cannot index a slice of several contigs.
#[test]
fn cram_without_read_groups() {
    let case = case("snv_indel.p2");
    let dir = tempfile::tempdir().unwrap();
    let mut c = config(&case, dir.path(), 8);
    c.intervals = vec!["chrA".into()];
    let want = renamed(run(&c).as_bytes());
    let text = sam_text(&input(&case), Form::NoReadGroup);
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let path = dir.path().join("unnamed.cram");
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(
            reference::open(&c.reference)
                .unwrap()
                .new_repository()
                .unwrap(),
        )
        .build_from_path(&path)
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in reader.record_bufs(&header) {
        let r = r.unwrap();
        if r.reference_sequence_id() == Some(0) {
            writer.write_alignment_record(&header, &r).unwrap();
        }
    }
    writer.try_finish(&header).unwrap();
    drop(writer);
    let index = cram::fs::index(&path).unwrap();
    cram::crai::fs::write(dir.path().join("unnamed.cram.crai"), &index).unwrap();
    c.input = path;
    assert!(run(&c) == want);
}

/// The flow order comes from the `@RG` line: kept when only `SM` is missing, an error naming the
/// cause when there is none.
#[test]
fn flow_mode_needs_a_flow_order() {
    let case = flow_case("flow_basic");
    for form in FORMS {
        let dir = tempfile::tempdir().unwrap();
        let mut c = flow_run_config(&case, dir.path(), "vcf", 8);
        c.input = bam_from_sam_text(dir.path(), "unnamed", &sam_text(&flow_input(&case), form));
        if matches!(form, Form::NoSm) {
            let golden = String::from_utf8(flow_golden("flow_basic", "vcf")).unwrap();
            assert!(golden.contains("\tFORMAT\ts1\n"));
            assert!(run(&c) == golden.replace("\tFORMAT\ts1\n", "\tFORMAT\tsample\n"));
        } else {
            let e = run_haplotype_caller(&c).unwrap_err();
            assert!(matches!(e, HcError::NoFlowOrder), "{form:?}: {e}");
            assert!(!c.output.exists());
        }
    }
}

/// The header's only read group has no `SM`, and some reads lack `RG`: they belong to it, so flow
/// mode has their flow order.
#[test]
fn reads_without_rg_join_the_only_read_group() {
    let case = flow_case("flow_basic");
    let dir = tempfile::tempdir().unwrap();
    let mut c = flow_run_config(&case, dir.path(), "vcf", 8);
    let text = sam_text(&flow_input(&case), Form::NoSm);
    let mut mixed = String::new();
    for (i, line) in text.lines().enumerate() {
        let drop_rg = !line.starts_with('@') && i % 3 == 0;
        let fields = line
            .split('\t')
            .filter(|f| !(drop_rg && f.starts_with("RG:Z:")));
        mixed.push_str(&fields.collect::<Vec<_>>().join("\t"));
        mixed.push('\n');
    }
    assert!(mixed.len() < text.len());
    c.input = bam_from_sam_text(dir.path(), "mixed", &mixed);
    let golden = String::from_utf8(flow_golden("flow_basic", "vcf")).unwrap();
    assert!(run(&c) == golden.replace("\tFORMAT\ts1\n", "\tFORMAT\tsample\n"));
}

/// A header that names a sample is left alone: a read without `RG` is still filtered out and a
/// dangling `RG` is still GATK's error (the golden suites' cases), so nothing is renamed.
#[test]
fn a_named_sample_is_left_alone() {
    let case = case("snv_indel.p2");
    let reference =
        reference::open(&root().join("tests/fixtures/hc").join(&case.reference)).unwrap();
    let mut source = ReadSource::open(&input(&case), None, &reference).unwrap();
    let before = source.header().clone();
    assert!(!source.name_missing_sample());
    assert_eq!(source.header(), &before);
}

#[test]
fn genotype_gvcfs_reads_the_gvcf() {
    let case = gvcf_case("snv_indel.p2");
    let genotype = |dir: &Path, reads: Option<Form>| {
        let mut c = config(&case, dir, 8);
        c.output = dir.join("o.g.vcf.gz");
        if let Some(form) = reads {
            c.input = unnamed_bam(&case, form, dir);
        }
        run_haplotype_caller(&c).unwrap();
        let output = dir.join("o.vcf");
        run_genotype_gvcfs(&GgvcfRunConfig {
            reference: c.reference.clone(),
            variant: c.output.clone(),
            output: output.clone(),
            create_index: true,
            command_line: String::new(),
            add_output_vcf_command_line: true,
            threads: Threads::new(2).unwrap(),
            cancel: CancelFlag::new(),
            tuning: GgvcfTuning::default(),
        })
        .unwrap();
        fs::read(output).unwrap()
    };
    let named = tempfile::tempdir().unwrap();
    let want = renamed(&genotype(named.path(), None));
    for form in FORMS {
        let dir = tempfile::tempdir().unwrap();
        assert!(
            genotype(dir.path(), Some(form)) == want.as_bytes(),
            "{form:?}"
        );
    }
}
