//! GenotypeGVCFs on worker threads: the output is the same at every thread count, chunk size,
//! window and worker timing, rgatk's own BGZF and `.tbi` bytes included; a failed, panicking or
//! cancelled run reports the first failure in file order and leaves no file behind (Review Focus
//! 1–3).
//!
//! The worker timing is driven through [`run_genotype_gvcfs_with_hook`], whose hook runs on the
//! worker before chunk k.

mod common;

use std::fs;
use std::path::Path;
use std::time::Duration;

use common::ggvcfcases::{
    check_ggvcf_cases, check_ggvcf_cases_with, dir_names, ggvcf_case, ggvcf_config, ggvcf_golden,
};
use rgatk_common::cancel::CancelFlag;
use rgatk_hc::ggvcf::reader::GvcfReader;
use rgatk_hc::ggvcf::{run_genotype_gvcfs, run_genotype_gvcfs_with_hook, GgvcfTuning};
use rgatk_hc::par::Window;
use rgatk_hc::HcError;

/// Chunks of one record: every record its own job.
fn one_record_chunks() -> GgvcfTuning {
    GgvcfTuning {
        chunk_records: 1,
        ..GgvcfTuning::default()
    }
}

fn bgzf_text(path: &Path) -> Vec<u8> {
    let mut text = Vec::new();
    std::io::Read::read_to_end(
        &mut noodles::bgzf::io::Reader::new(fs::File::open(path).unwrap()),
        &mut text,
    )
    .unwrap();
    text
}

/// The `.vcf.gz` and `.tbi` bytes of `spandel` are the same at 1, 2, 3 and 8 threads (each
/// with chunks of one record and the default), and so is the run's summary.
#[test]
fn bgzf_bytes_identical_across_threads() {
    let dir = tempfile::tempdir().unwrap();
    let case = ggvcf_case("spandel");
    let golden = ggvcf_golden("spandel", "vcf");
    let mut first: Option<(Vec<u8>, Vec<u8>, rgatk_hc::ggvcf::GgvcfRunSummary)> = None;
    for tuning in [one_record_chunks(), GgvcfTuning::default()] {
        for threads in [1, 2, 3, 8] {
            let what = format!("{threads} threads, chunks of {}", tuning.chunk_records);
            let out = dir
                .path()
                .join(format!("t{threads}.c{}", tuning.chunk_records));
            fs::create_dir(&out).unwrap();
            let output = out.join("o.vcf.gz");
            let config = ggvcf_config(
                &case,
                &dir.path().join("ref"),
                output.clone(),
                threads,
                tuning,
            );
            let summary = run_genotype_gvcfs(&config).unwrap_or_else(|e| panic!("{what}: {e}"));
            assert!(
                bgzf_text(&output) == golden,
                "{what}: the text is the golden"
            );
            assert!(summary.deferred > 0, "{what}: {summary:?}");
            let gz = fs::read(&output).unwrap();
            let tbi = fs::read(out.join("o.vcf.gz.tbi")).unwrap();
            match &first {
                None => first = Some((gz, tbi, summary)),
                Some((g, t, s)) => {
                    assert!(&gz == g, "{what}: .vcf.gz bytes differ");
                    assert!(&tbi == t, "{what}: .tbi bytes differ");
                    assert_eq!(&summary, s, "{what}");
                }
            }
        }
    }
}

/// Workers delayed by 5 ms on chunks 0, 3, 6, … (so later chunks finish first), at 8 threads with
/// one-record chunks: every case still equals its golden.
#[test]
fn delays_change_nothing() {
    let hook = |k: u64| {
        if k.is_multiple_of(3) {
            std::thread::sleep(Duration::from_millis(5));
        }
        Ok(())
    };
    let written = check_ggvcf_cases_with(&[8], one_record_chunks(), Some(&hook));
    assert_eq!(written, 259);
}

/// A window of one byte and one chunk changes nothing.
#[test]
fn small_window_same_output() {
    for chunk_records in [1, GgvcfTuning::default().chunk_records] {
        let tuning = GgvcfTuning {
            chunk_records,
            window: Window {
                result_bytes: 1,
                max_regions: 1,
            },
        };
        assert_eq!(check_ggvcf_cases(&[3, 8], tuning), 259);
    }
}

/// The text of GATK's error for `err_missing_contig` (the reader's error at its `chrZ` record).
const MISSING_CONTIG: &str = "does not have data at the requested contig(chrZ)";

/// `contig_missing` (the reader's error comes at its last line) at `threads`, writing `file`
/// under a fresh directory, with `hook`: the error, and the files left.
fn contig_missing_with_hook(
    threads: usize,
    file: &str,
    tuning: GgvcfTuning,
    hook: &(dyn Fn(u64) -> Result<(), HcError> + Sync),
) -> (HcError, Vec<String>) {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out");
    fs::create_dir(&out).unwrap();
    let case = ggvcf_case("err_missing_contig");
    let config = ggvcf_config(
        &case,
        &dir.path().join("ref"),
        out.join(file),
        threads,
        tuning,
    );
    let e = run_genotype_gvcfs_with_hook(&config, hook).unwrap_err();
    (e, dir_names(&out))
}

/// A worker error at chunk 3 of `contig_missing`, held back so later chunks and the reader's own
/// error (at the file's last line) arrive first, is the error returned; no file is left. Without
/// it the reader's error is returned, also leaving nothing, `.vcf.gz` output included.
#[test]
fn first_error_in_file_order() {
    for threads in [1, 2, 3, 8] {
        for file in ["o.vcf", "o.vcf.gz"] {
            let what = format!("{threads} threads, {file}");
            let (e, left) = contig_missing_with_hook(threads, file, one_record_chunks(), &|k| {
                if k == 3 {
                    std::thread::sleep(Duration::from_millis(30));
                    return Err(HcError::Variant("injected at chunk 3".into()));
                }
                Ok(())
            });
            assert_eq!(e.to_string(), "injected at chunk 3", "{what}");
            assert_eq!(left, Vec::<String>::new(), "{what}");

            for tuning in [one_record_chunks(), GgvcfTuning::default()] {
                let what = format!("{what}, chunks of {}", tuning.chunk_records);
                let (e, left) = contig_missing_with_hook(threads, file, tuning, &|_| Ok(()));
                assert!(e.to_string().contains(MISSING_CONTIG), "{what}: {e}");
                assert_eq!(left, Vec::<String>::new(), "{what}");
            }
        }
    }
}

/// A worker's panic at chunk 2 reaches the caller with its message, ahead of the later chunks'
/// errors and the reader's error, and no file is left.
#[test]
fn panic_is_raised() {
    for threads in [1, 2, 8] {
        for file in ["o.vcf", "o.vcf.gz"] {
            let what = format!("{threads} threads, {file}");
            let dir = tempfile::tempdir().unwrap();
            let out = dir.path().join("out");
            fs::create_dir(&out).unwrap();
            let case = ggvcf_case("err_missing_contig");
            let config = ggvcf_config(
                &case,
                &dir.path().join("ref"),
                out.join(file),
                threads,
                one_record_chunks(),
            );
            let ran = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                run_genotype_gvcfs_with_hook(&config, &|k| {
                    if k == 2 {
                        std::thread::sleep(Duration::from_millis(20));
                        panic!("boom in chunk {k}");
                    }
                    if k > 2 {
                        return Err(HcError::Variant(format!("injected at chunk {k}")));
                    }
                    Ok(())
                })
            }));
            let payload = ran.expect_err("the panic reaches the caller");
            let message = payload
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()));
            assert_eq!(message.as_deref(), Some("boom in chunk 2"), "{what}");
            assert_eq!(dir_names(&out), Vec::<String>::new(), "{what}");
        }
    }
}

/// Cancelling during the run (from the worker of chunk 2) gives `Interrupted` and leaves no file.
#[test]
fn cancel_interrupts() {
    for threads in [1, 2, 8] {
        for file in ["o.vcf", "o.vcf.gz"] {
            let what = format!("{threads} threads, {file}");
            let dir = tempfile::tempdir().unwrap();
            let out = dir.path().join("out");
            fs::create_dir(&out).unwrap();
            let case = ggvcf_case("spandel");
            let config = ggvcf_config(
                &case,
                &dir.path().join("ref"),
                out.join(file),
                threads,
                one_record_chunks(),
            );
            let cancel = config.cancel.clone();
            let e = run_genotype_gvcfs_with_hook(&config, &|k| {
                if k == 2 {
                    cancel.cancel();
                }
                Ok(())
            })
            .unwrap_err();
            assert!(matches!(e, HcError::Interrupted), "{what}: {e:?}");
            assert_eq!(dir_names(&out), Vec::<String>::new(), "{what}");
        }
    }
}

/// The reader polls the cancel flag on every line it scans, blocks included: a cancelled run
/// stops inside a long stretch of blocks instead of reading on to the next variant line.
#[test]
fn cancel_polls_while_skipping_blocks() {
    let dir = tempfile::tempdir().unwrap();
    let fixture = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/ggvcf/qd_draws.g.vcf"),
    )
    .unwrap();
    let mut text: String = fixture
        .lines()
        .take_while(|l| l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    for pos in 1..=10_000 {
        text.push_str(&format!(
            "chrA\t{pos}\t.\tA\t<NON_REF>\t.\t.\tEND={pos}\tGT:DP:GQ:MIN_DP:PL\t0/0:30:60:28:0,60,900\n"
        ));
    }
    let variant = fixture
        .lines()
        .find(|l| !l.starts_with('#') && l.contains("A,<NON_REF>"))
        .unwrap();
    text.push_str(variant);
    text.push('\n');
    let path = dir.path().join("blocks.g.vcf");
    fs::write(&path, text).unwrap();
    let reference = rgatk_common::reference::open_gatk(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/hc/ref_asm.fa"),
    )
    .unwrap();

    let mut reader = GvcfReader::open(&path, &reference.dictionary(), 0).unwrap();
    let cancel = CancelFlag::new();
    reader.set_cancel(cancel.clone());
    let line = reader.next_line().unwrap().expect("the variant line");
    assert_eq!(reader.blocks_skipped(), 10_000);
    assert_eq!(line.start, 100);

    let mut reader = GvcfReader::open(&path, &reference.dictionary(), 0).unwrap();
    reader.set_cancel(cancel.clone());
    cancel.cancel();
    let e = reader.next_line().unwrap_err();
    assert!(matches!(e, HcError::Interrupted), "{e:?}");
    assert!(
        reader.blocks_skipped() < 10_000,
        "{}",
        reader.blocks_skipped()
    );
}
