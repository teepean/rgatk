//! Runs the `rgatk` binary on every golden fixture × argset and compares the output BAM and
//! metrics with GATK 4.6.2.0's (tests/golden/markdup).
use std::path::{Path, PathBuf};
use std::process::Command;

use rgatk_compare::metrics::diff_metrics;
use rgatk_compare::{diff_bams_with, BamDiffOptions};

mod common;
use common::first_block_difference;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// The time zone scripts/oracle/make-markdup-golden.sh runs GATK in (htsjdk writes `@RG DT` in
/// the JVM's default zone, which Java takes from `TZ`).
const GOLDEN_TZ: &str = "America/St_Johns";

fn golden_dir() -> PathBuf {
    root().join("tests/golden/markdup")
}

/// (name, extra args) from tests/fixtures/markdup/argsets.tsv.
fn argsets() -> Vec<(String, Vec<String>)> {
    let text = std::fs::read_to_string(root().join("tests/fixtures/markdup/argsets.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let (name, args) = l.split_once('\t').unwrap_or((l, ""));
            (
                name.to_string(),
                args.split_whitespace().map(str::to_owned).collect(),
            )
        })
        .collect()
}

/// (fixture, argset, expected exit code) for every `<fixture>.<argset>.exit`.
fn cases() -> Vec<(String, String, i32)> {
    let mut out = Vec::new();
    for e in std::fs::read_dir(golden_dir()).unwrap() {
        let name = e.unwrap().file_name().into_string().unwrap();
        if let Some(stem) = name.strip_suffix(".exit") {
            let (fixture, argset) = stem.rsplit_once('.').unwrap();
            let code: i32 = std::fs::read_to_string(golden_dir().join(&name))
                .unwrap()
                .trim()
                .parse()
                .unwrap();
            out.push((fixture.to_string(), argset.to_string(), code));
        }
    }
    out.sort();
    out
}

/// Runs one case; returns a failure description, or None when it matches GATK.
fn check(fixture: &str, argset: &str, expected_exit: i32, extra: &[&str]) -> Option<String> {
    let args = argsets()
        .into_iter()
        .find(|(n, _)| n == argset)
        .unwrap_or_else(|| panic!("argset {argset} not in argsets.tsv"))
        .1;
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("out.bam");
    let metrics = dir.path().join("out.metrics.txt");
    let tmp = dir.path().join("tmp");
    std::fs::create_dir(&tmp).unwrap();
    let input = golden_dir().join(format!("{fixture}.sorted.bam"));
    let res = Command::new(env!("CARGO_BIN_EXE_rgatk"))
        .arg("MarkDuplicates")
        .arg("-I")
        .arg(&input)
        .arg("-O")
        .arg(&out)
        .arg("-M")
        .arg(&metrics)
        .arg("--TMP_DIR")
        .arg(&tmp)
        .args(["--VALIDATION_STRINGENCY", "SILENT", "--FLOW_MODE", "true"])
        .args(&args)
        .args(extra)
        .env("TZ", GOLDEN_TZ)
        .output()
        .unwrap();
    let id = format!("{fixture}.{argset}");
    let stderr = String::from_utf8_lossy(&res.stderr);
    if expected_exit != 0 {
        if res.status.success() {
            return Some(format!(
                "{id}: GATK exited {expected_exit}, rgatk succeeded"
            ));
        }
        if out.exists() || metrics.exists() {
            return Some(format!("{id}: failed run left output files"));
        }
        return None;
    }
    if !res.status.success() {
        return Some(format!("{id}: rgatk failed ({}): {stderr}", res.status));
    }
    let leftovers: Vec<_> = std::fs::read_dir(&tmp).unwrap().collect();
    if !leftovers.is_empty() {
        return Some(format!("{id}: TMP_DIR not cleaned: {leftovers:?}"));
    }
    let mut problems = Vec::new();
    let bd = diff_bams_with(
        &golden_dir().join(format!("{id}.bam")),
        &out,
        &BamDiffOptions::STRICT,
    )
    .unwrap();
    if !bd.is_empty() {
        problems.push(format!(
            "BAM: {} header diffs {:?}; {} record diffs, first: {:?}",
            bd.header_diffs.len(),
            bd.header_diffs,
            bd.record_diff_count,
            bd.record_diffs.iter().take(5).collect::<Vec<_>>()
        ));
    }
    let md = diff_metrics(&golden_dir().join(format!("{id}.metrics.txt")), &metrics).unwrap();
    if !md.is_empty() {
        problems.push(format!(
            "metrics: {:?}",
            md.iter().take(5).collect::<Vec<_>>()
        ));
    }
    if let Some(d) = first_block_difference(&golden_dir().join(format!("{id}.bam")), &out) {
        problems.push(format!("raw record blocks: {d}"));
    }
    if problems.is_empty() {
        None
    } else {
        Some(format!("{id}: {}", problems.join("; ")))
    }
}

fn run_all(extra: &[&str]) {
    let cases = cases();
    assert!(
        cases.len() >= 56,
        "expected the full golden set, found {}",
        cases.len()
    );
    let failures: Vec<String> = cases
        .iter()
        .filter_map(|(f, a, code)| check(f, a, *code, extra))
        .collect();
    assert!(
        failures.is_empty(),
        "{} of {} golden cases differ:\n{}",
        failures.len(),
        cases.len(),
        failures.join("\n")
    );
}

#[test]
fn golden_matches_gatk() {
    run_all(&[]);
}

/// Same cases with at most 3 read ends / duplicate indexes in RAM, forcing disk spills.
#[test]
fn golden_with_spills() {
    run_all(&["--RGATK_READ_ENDS_IN_RAM", "3"]);
}

/// Same cases on one thread (`--RGATK_THREADS 1`: no worker threads at all).
#[test]
fn golden_single_thread() {
    run_all(&["--RGATK_THREADS", "1"]);
}
