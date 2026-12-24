//! The commands of GATK 4.6.2.0's own HaplotypeCaller and GenotypeGVCFs integration tests, with
//! GATK's outputs (tests/golden/gatk-suite, from scripts/gatk-suite; see docs/development.md).
//!
//! - `refused`: rgatk refuses the options (exit 2) before it looks at any file.
//! - `same:FILE`: rgatk's VCF equals GATK's but for `##GATKCommandLine`, at 1 and 4 threads.
//! - `refused-input`: rgatk refuses the input, a gVCF of several samples (exit 1).
//!
//! The last two need GATK's test files. tests/fixtures/gatk-suite has the small ones, cropped
//! where they are large; the other cases run only when the prepared GATK checkout is at
//! `RGATK_GATK_SUITE` (default data/gatk-suite/gatk).

use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Case {
    name: String,
    expect: String,
    args: Vec<String>,
}

fn cases() -> Vec<Case> {
    let text = std::fs::read_to_string(root().join("tests/golden/gatk-suite/cases.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let mut f = l.split('\t').map(str::to_owned);
            Case {
                name: f.next().unwrap(),
                expect: f.next().unwrap(),
                args: f.collect(),
            }
        })
        .collect()
}

/// The case's arguments with `{SUITE}/x` as `dir/x`, or `dir/x.gz` when only that exists; `None`
/// when a file is missing.
fn args_in(case: &Case, dir: &Path) -> Option<Vec<String>> {
    case.args
        .iter()
        .map(|a| {
            let Some(rest) = a.strip_prefix("{SUITE}/") else {
                return (!a.contains("{SUITE}") && !a.contains("{TMP}")).then(|| a.clone());
            };
            [dir.join(rest), dir.join(format!("{rest}.gz"))]
                .iter()
                .find(|p| p.is_file())
                .map(|p| p.to_str().unwrap().to_owned())
        })
        .collect()
}

fn run(args: &[String], out: &Path, threads: &str) -> (Option<i32>, String) {
    // Windows takes command lines of at most 32,767 characters, and two of GATK's have 1,000
    // `--intervals` options: those get the short name.
    let long = args.iter().map(|a| a.len() + 1).sum::<usize>() > 20_000;
    let args = args.iter().map(|a| match a.as_str() {
        "--intervals" if long => "-L",
        a => a,
    });
    let args: Vec<&str> = args.collect();
    assert!(args.iter().map(|a| a.len() + 1).sum::<usize>() < 30_000);
    let o = Command::new(env!("CARGO_BIN_EXE_rgatk"))
        .args(args)
        .arg("-O")
        .arg(out)
        .args(["--RGATK_THREADS", threads])
        .output()
        .unwrap();
    (
        o.status.code(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

fn without_command_line(text: &str) -> Vec<&str> {
    text.lines()
        .filter(|l| !l.starts_with("##GATKCommandLine"))
        .collect()
}

#[test]
fn refused_options_are_refused_without_the_files() {
    let dir = tempfile::tempdir().unwrap();
    let mut n = 0;
    for case in cases().iter().filter(|c| c.expect == "refused") {
        let none = dir.path().join("none");
        let args: Vec<String> = case
            .args
            .iter()
            .map(|a| a.replace("{SUITE}", none.to_str().unwrap()))
            .collect();
        let out = dir.path().join("out.vcf");
        let (code, err) = run(&args, &out, "1");
        assert_eq!(code, Some(2), "{}: {err}", case.name);
        assert!(!out.exists(), "{}", case.name);
        n += 1;
    }
    assert!(n > 100, "{n} refused cases");
}

/// Checks one case at 1 and 4 threads; true when it had GATK's output to match.
fn check_case(case: &Case, args: &[String], tmp: &Path) -> bool {
    for threads in ["1", "4"] {
        let out = tmp.join(format!("{}.{threads}.vcf", case.name));
        let (code, err) = run(args, &out, threads);
        let Some(golden) = case.expect.strip_prefix("same:") else {
            assert_eq!(code, Some(1), "{}: {err}", case.name);
            assert!(
                err.contains("supports single-sample gVCFs"),
                "{}: {err}",
                case.name
            );
            assert!(!out.exists(), "{}", case.name);
            continue;
        };
        assert_eq!(code, Some(0), "{}: {err}", case.name);
        let golden = root().join("tests/golden/gatk-suite").join(golden);
        let want = std::fs::read_to_string(golden).unwrap();
        let got = std::fs::read_to_string(&out).unwrap();
        let (want, got) = (without_command_line(&want), without_command_line(&got));
        for (w, g) in want.iter().zip(&got) {
            assert_eq!(w, g, "{} at {threads} threads", case.name);
        }
        assert_eq!(want.len(), got.len(), "{}", case.name);
    }
    case.expect.starts_with("same:")
}

/// Runs the cases whose files are in `dir`, four at a time; returns how many had GATK's output
/// to match, and how many were refused.
fn check_cases(dir: &Path) -> (usize, usize) {
    let tmp = tempfile::tempdir().unwrap();
    let work: Vec<(Case, Vec<String>)> = cases()
        .into_iter()
        .filter(|c| c.expect != "refused")
        .filter_map(|c| args_in(&c, dir).map(|a| (c, a)))
        .collect();
    let ran = work.len();
    let (next, same) = (AtomicUsize::new(0), AtomicUsize::new(0));
    std::thread::scope(|scope| {
        for _ in 0..4 {
            scope.spawn(|| {
                while let Some((case, args)) = work.get(next.fetch_add(1, Ordering::Relaxed)) {
                    if check_case(case, args, tmp.path()) {
                        same.fetch_add(1, Ordering::Relaxed);
                    }
                }
            });
        }
    });
    let same = same.into_inner();
    (same, ran - same)
}

#[test]
fn cases_with_committed_inputs_match_gatk() {
    // Exact, so that a missing input cannot drop a case unnoticed.
    assert_eq!(
        check_cases(&root().join("tests/fixtures/gatk-suite")),
        (17, 1)
    );
}

#[test]
fn cases_with_the_full_test_data_match_gatk() {
    let checkout = std::env::var_os("RGATK_GATK_SUITE")
        .map_or_else(|| root().join("data/gatk-suite/gatk"), PathBuf::from);
    let dir = checkout.join("src/test/resources");
    // Without its FASTA (a Git LFS pointer until fetched) the checkout is not prepared.
    let fasta = dir.join("large/human_g1k_v37.20.21.fasta");
    if std::fs::metadata(fasta).map_or(true, |m| m.len() < 1_000_000) {
        eprintln!(
            "skipped: no prepared GATK checkout at {}",
            checkout.display()
        );
        return;
    }
    let count = |e: &str| cases().iter().filter(|c| c.expect.starts_with(e)).count();
    assert_eq!(check_cases(&dir), (count("same:"), count("refused-input")));
}

/// Picard 3.4.0's MarkDuplicatesForFlowHelperTest: the reads each of its cases expects to be
/// marked. The two BARCODE_TAG cases are refused.
#[test]
fn picard_flow_cases_mark_the_same_reads() {
    let dir = root().join("tests/golden/gatk-suite/markdup");
    let tmp = tempfile::tempdir().unwrap();
    let text = std::fs::read_to_string(dir.join("cases.tsv")).unwrap();
    let (mut marked, mut refused) = (0, 0);
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let out = tmp.path().join(format!("{}.bam", f[0]));
        let o = Command::new(env!("CARGO_BIN_EXE_rgatk"))
            .arg("MarkDuplicates")
            .args(&f[3..])
            .arg(format!(
                "INPUT={}",
                dir.join(format!("{}.bam", f[0])).display()
            ))
            .arg(format!("OUTPUT={}", out.display()))
            .arg(format!(
                "METRICS_FILE={}",
                tmp.path().join("m.txt").display()
            ))
            .output()
            .unwrap();
        if f.iter().any(|a| a.starts_with("BARCODE_TAG=")) {
            assert_eq!(o.status.code(), Some(2), "case {}", f[0]);
            refused += 1;
            continue;
        }
        assert!(
            o.status.success(),
            "case {}: {}",
            f[0],
            String::from_utf8_lossy(&o.stderr)
        );
        let mut reader = noodles::bam::io::reader::Builder
            .build_from_path(&out)
            .unwrap();
        reader.read_header().unwrap();
        let flags: Vec<_> = reader.records().map(|r| r.unwrap().flags()).collect();
        assert_eq!(flags.len().to_string(), f[1], "case {}", f[0]);
        let dups: Vec<String> = (1..)
            .zip(&flags)
            .filter(|(_, f)| f.is_duplicate())
            .map(|(i, _)| i.to_string())
            .collect();
        let want = if f[2] == "-" { "" } else { f[2] };
        assert_eq!(dups.join(","), want, "case {}", f[0]);
        marked += 1;
    }
    assert_eq!((marked, refused), (15, 2));
}
