//! Runs the `rgatk` binary on every row of tests/fixtures/markdup/cases.tsv and compares it with
//! the oracle's result in tests/golden/markdup/cases (scripts/oracle/make-markdup-cases.sh, which
//! documents the table). rgatk is run under the row's invocation name (`gatk` or `picard`) with
//! the same command line the oracle got.
use std::path::{Path, PathBuf};
use std::process::Command;

use md5::{Digest, Md5};
use rgatk::markdup_options::MARKDUP_OPTIONS;
use rgatk_compare::metrics::diff_metrics;
use rgatk_compare::{check_index, diff_bams_with, BamDiffOptions};
use rgatk_markdup::companions::{index_path, md5_path};
use rgatk_markdup::output::OutputFormat;

mod common;
use common::first_block_difference;

/// Runs where rgatk stops with an error although GATK succeeds, as documented under "Known
/// differences (CRAM)" in docs/superpowers/results/2026-12-markdup-cram.md: (fixture.case, text
/// the error must contain). `cram_edges` has a mapped read with SEQ `*` (`sec_noseq`), which
/// rgatk does not write to CRAM; the error names it and suggests BAM output. `past_end` has reads
/// that run past their contig's end (`pe1` first), which rgatk does not write to CRAM either.
const KNOWN_FAILURES: &[(&str, &str)] = &[
    ("cram_edges.cram_out", "sec_noseq"),
    ("cram_edges.cram_both", "sec_noseq"),
    ("past_end.cram_out", "pe1"),
    ("past_end.cram_both", "pe1"),
];

/// Record differences from GATK that rgatk keeps on purpose, as (fixture.case, every record
/// difference of the run). htsjdk 5 decodes a mapped read that htsjdk wrote without bases (read
/// length 0) with the CIGAR `0M`, losing the stored one
/// (`CRAMRecordReadFeatures.restoreBasesAndTags`, its first lines); htsjdk 4.2.0 and rgatk give
/// the stored CIGAR ("CRAM edge cases" in docs/known-differences.md).
const KNOWN_RECORD_DIFFS: &[(&str, &[&str])] = &[(
    "cram_edges.cram_in_gatk",
    &[
        "record 6 (sec_noseq): CIGAR expected [Op { kind: Match, len: 0 }], \
       actual [Op { kind: Match, len: 40 }]",
    ],
)];

/// The time zone the goldens were made in (scripts/oracle/make-markdup-cases.sh).
const GOLDEN_TZ: &str = "America/St_Johns";

/// `@wgse`: what the harness puts before a row's args unless they start with `@raw`.
const WGSE: &[(&str, &str)] = &[
    ("VALIDATION_STRINGENCY", "SILENT"),
    ("FLOW_MODE", "true"),
    ("FLOW_USE_END_IN_UNPAIRED_READS", "true"),
    ("FLOW_USE_UNPAIRED_CLIPPED_END", "true"),
    ("FLOW_UNPAIRED_END_UNCERTAINTY", "0"),
];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn fixtures_dir() -> PathBuf {
    root().join("tests/fixtures/markdup")
}

fn golden_dir() -> PathBuf {
    root().join("tests/golden/markdup")
}

#[derive(Debug, Clone, PartialEq, Eq)]
enum Expect {
    Oracle,
    Reject,
    Same(String),
}

#[derive(Debug, Clone)]
struct Case {
    name: String,
    fixture: String,
    input: String,
    output: String,
    /// `gatk` or `picard`.
    invocation: String,
    expect: Expect,
    /// The row's args without the `@raw` / `@noref` markers.
    args: Vec<String>,
    wgse: bool,
    reference: bool,
}

fn table() -> Vec<Case> {
    let text = std::fs::read_to_string(fixtures_dir().join("cases.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "cases.tsv row needs 7 fields: {l:?}");
            let expect = match f[5] {
                "oracle" => Expect::Oracle,
                "reject" => Expect::Reject,
                s => Expect::Same(
                    s.strip_prefix("same:")
                        .unwrap_or_else(|| panic!("unknown expect {s:?}"))
                        .to_string(),
                ),
            };
            let tokens: Vec<&str> = f[6].split_whitespace().collect();
            assert!(
                ["gatk", "picard"].contains(&f[4]),
                "unknown invocation {:?}",
                f[4]
            );
            Case {
                name: f[0].to_string(),
                fixture: f[1].to_string(),
                input: f[2].to_string(),
                output: f[3].to_string(),
                invocation: f[4].to_string(),
                expect,
                args: tokens
                    .iter()
                    .filter(|t| !["@raw", "@noref"].contains(t))
                    .map(|t| t.to_string())
                    .collect(),
                wgse: tokens.first() != Some(&"@raw"),
                reference: !tokens.contains(&"@noref") && (f[2] != "bam" || f[3] != "bam"),
            }
        })
        .collect()
}

/// A row's fixtures: `*` is every tests/fixtures/markdup/*.sam.
fn fixtures(case: &Case) -> Vec<String> {
    if case.fixture != "*" {
        return vec![case.fixture.clone()];
    }
    let mut out: Vec<String> = std::fs::read_dir(fixtures_dir())
        .unwrap()
        .filter_map(|e| {
            let name = e.unwrap().file_name().into_string().unwrap();
            name.strip_suffix(".sam").map(str::to_owned)
        })
        .collect();
    out.sort();
    out
}

/// The input the oracle got: inputs/<fixture>.<ext> when present, else <fixture>.sorted.bam
/// (scripts/oracle/make-markdup-cases.sh makes the CRAM inputs).
fn input_path(fixture: &str, kind: &str) -> PathBuf {
    let inputs = golden_dir().join("inputs");
    match kind {
        "bam" => {
            let built = inputs.join(format!("{fixture}.bam"));
            if built.exists() {
                built
            } else {
                golden_dir().join(format!("{fixture}.sorted.bam"))
            }
        }
        "cram" => inputs.join(format!("{fixture}.cram")),
        "cram-lossy" => inputs.join(format!("{fixture}.lossy.cram")),
        "cram31" => inputs.join(format!("{fixture}.v31.cram")),
        "cram-gatk" => inputs.join(format!("{fixture}.gatk.cram")),
        other => panic!("unknown input kind {other:?}"),
    }
}

/// `--NAME value` (gatk rows) or `NAME=value` (picard rows).
fn spell(case: &Case, name: &str, value: &str) -> Vec<String> {
    if case.invocation == "picard" {
        vec![format!("{name}={value}")]
    } else {
        vec![format!("--{name}"), value.to_string()]
    }
}

/// The long name of the first option in a row's own args; a row whose args are only `@noref` is
/// rejected for the missing REFERENCE_SEQUENCE.
fn first_option(case: &Case) -> &'static str {
    let Some(tok) = case.args.first() else {
        assert!(
            !case.reference && (case.input != "bam" || case.output != "bam"),
            "{}: a reject row needs args, or @noref on a CRAM row",
            case.name
        );
        return "REFERENCE_SEQUENCE";
    };
    let name = if case.invocation == "picard" {
        tok.split_once('=').expect("NAME=value").0
    } else {
        tok.trim_start_matches('-')
    };
    let matches = |s: &str| {
        if case.invocation == "picard" {
            s.eq_ignore_ascii_case(name)
        } else {
            s == name
        }
    };
    MARKDUP_OPTIONS
        .iter()
        .find(|o| matches(o.long) || o.short.iter().any(|s| matches(s)))
        .unwrap_or_else(|| panic!("{tok:?} is not a MarkDuplicates option"))
        .long
}

/// The rgatk binary under `name` in `dir`.
fn bin_as(dir: &Path, name: &str) -> PathBuf {
    let exe = PathBuf::from(env!("CARGO_BIN_EXE_rgatk"));
    let link = dir.join(format!("{name}{}", std::env::consts::EXE_SUFFIX));
    #[cfg(unix)]
    std::os::unix::fs::symlink(&exe, &link).unwrap();
    #[cfg(not(unix))]
    std::fs::copy(&exe, &link).unwrap();
    link
}

/// Runs one row on one fixture; returns a failure description, or None when it matches.
fn check(case: &Case, fixture: &str, extra: &[(&str, &str)]) -> Option<String> {
    let id = format!("{fixture}.{}", case.name);
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join(format!("out.{}", case.output));
    let metrics = dir.path().join("out.metrics.txt");
    let tmp = dir.path().join("tmp");
    std::fs::create_dir(&tmp).unwrap();
    let input = input_path(fixture, &case.input);
    let path = |p: &Path| p.to_str().unwrap().to_string();

    let mut args = vec!["MarkDuplicates".to_string()];
    for (n, v) in [
        ("INPUT", path(&input)),
        ("OUTPUT", path(&out)),
        ("METRICS_FILE", path(&metrics)),
        ("TMP_DIR", path(&tmp)),
    ] {
        args.extend(spell(case, n, &v));
    }
    if case.reference {
        args.extend(spell(
            case,
            "REFERENCE_SEQUENCE",
            &path(&fixtures_dir().join("ref.fa")),
        ));
    }
    if case.wgse {
        for (n, v) in WGSE {
            args.extend(spell(case, n, v));
        }
    }
    args.extend(case.args.iter().map(|a| a.replace("{IN}", &path(&input))));
    for (n, v) in extra {
        args.extend(spell(case, n, v));
    }

    let res = Command::new(bin_as(dir.path(), &case.invocation))
        .args(&args)
        .env("TZ", GOLDEN_TZ)
        .output()
        .unwrap();
    let stderr = String::from_utf8_lossy(&res.stderr);
    let no_outputs = || !out.exists() && !metrics.exists();

    if let Some((_, needle)) = KNOWN_FAILURES.iter().find(|(k, _)| *k == id) {
        let ok = res.status.code() == Some(1)
            && stderr.contains(needle)
            && stderr.contains("BAM output")
            && no_outputs();
        return (!ok).then(|| {
            format!(
                "{id}: expected the documented error naming {needle} (exit 1, no outputs), got {:?}: {stderr}",
                res.status.code()
            )
        });
    }

    let golden_stem = match &case.expect {
        Expect::Reject => {
            let option = first_option(case);
            let mut problems = Vec::new();
            if res.status.code() != Some(2) {
                problems.push(format!("exit {:?}, expected 2", res.status.code()));
            }
            if !stderr.contains(option) {
                problems.push(format!("stderr does not name {option}: {stderr}"));
            }
            if !no_outputs() {
                problems.push("left output files".to_string());
            }
            return (!problems.is_empty()).then(|| format!("{id}: {}", problems.join("; ")));
        }
        Expect::Oracle => golden_dir().join("cases").join(&id),
        Expect::Same(other) => golden_dir()
            .join("cases")
            .join(format!("{fixture}.{other}")),
    };
    let golden = |ext: &str| {
        let mut s = golden_stem.clone().into_os_string();
        s.push(format!(".{ext}"));
        PathBuf::from(s)
    };
    let Ok(exit) = std::fs::read_to_string(golden("exit")) else {
        return Some(format!(
            "{id}: no golden {} (run scripts/oracle/make-markdup-cases.sh {})",
            golden("exit").display(),
            case.name
        ));
    };
    let expected_exit: i32 = exit.trim().parse().unwrap();
    if expected_exit != 0 {
        if res.status.success() {
            return Some(format!(
                "{id}: the oracle exited {expected_exit}, rgatk succeeded"
            ));
        }
        if !no_outputs() {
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
    let expected_out = golden(&case.output);
    // CRAM goldens/outputs are read with the test reference (BAM files ignore it).
    let compare = BamDiffOptions {
        reference: Some(fixtures_dir().join("ref.fa")),
        ..BamDiffOptions::STRICT
    };
    let bd = diff_bams_with(&expected_out, &out, &compare).unwrap();
    let known = KNOWN_RECORD_DIFFS
        .iter()
        .find(|(k, _)| *k == id)
        .map(|(_, diffs)| *diffs);
    let as_known = known.is_some_and(|diffs| {
        bd.header_diffs.is_empty()
            && bd
                .record_diffs
                .iter()
                .map(String::as_str)
                .eq(diffs.iter().copied())
    });
    if let (Some(diffs), false) = (known, as_known) {
        problems.push(format!("output: not the documented differences {diffs:?}"));
    }
    if !bd.is_empty() && !as_known {
        problems.push(format!(
            "output: {} header diffs {:?}; {} record diffs, first: {:?}",
            bd.header_diffs.len(),
            bd.header_diffs,
            bd.record_diff_count,
            bd.record_diffs.iter().take(5).collect::<Vec<_>>()
        ));
    }
    let md = diff_metrics(&golden("metrics.txt"), &metrics).unwrap();
    if !md.is_empty() {
        problems.push(format!(
            "metrics: {:?}",
            md.iter().take(5).collect::<Vec<_>>()
        ));
    }
    if case.output == "bam" && !as_known {
        if let Some(d) = first_block_difference(&expected_out, &out) {
            problems.push(format!("raw record blocks: {d}"));
        }
    }
    problems.extend(check_companions(case, &golden_stem, dir.path(), &out));
    (!problems.is_empty()).then(|| format!("{id}: {}", problems.join("; ")))
}

/// `CREATE_INDEX` / `CREATE_MD5_FILE`: rgatk writes an index (at `index_path`) and an MD5 file
/// (at `md5_path`) exactly when GATK wrote one beside the golden, and nothing else beside the
/// output. GATK's index of a BAM is `<stem>.bai`, of a CRAM `<stem>.cram.bai` (htsjdk's BAI over
/// CRAM), where rgatk writes `<out>.cram.crai` (a documented difference); its MD5 file is
/// `<output>.md5`. rgatk's index must answer queries as a full scan of its output does, and its
/// MD5 file must hold the MD5 of its output's bytes: CRAM bytes differ from run to run, so the
/// golden's digest is never compared.
fn check_companions(case: &Case, golden_stem: &Path, dir: &Path, out: &Path) -> Vec<String> {
    let with = |p: &Path, ext: &str| {
        let mut s = p.as_os_str().to_owned();
        s.push(ext);
        PathBuf::from(s)
    };
    let golden_out = with(golden_stem, &format!(".{}", case.output));
    let (format, golden_index) = match case.output.as_str() {
        "cram" => (OutputFormat::Cram, with(&golden_out, ".bai")),
        _ => (OutputFormat::Bam, with(golden_stem, ".bai")),
    };
    let index = golden_index.exists().then(|| index_path(out, format));
    let md5 = with(&golden_out, ".md5").exists().then(|| md5_path(out));

    let mut problems = Vec::new();
    let mut expected: Vec<PathBuf> = [
        Some(out.to_path_buf()),
        Some(dir.join("out.metrics.txt")),
        Some(dir.join("tmp")),
        Some(dir.join(format!(
            "{}{}",
            case.invocation,
            std::env::consts::EXE_SUFFIX
        ))),
        index.clone(),
        md5.clone(),
    ]
    .into_iter()
    .flatten()
    .collect();
    let mut found: Vec<PathBuf> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    expected.sort();
    found.sort();
    if found != expected {
        problems.push(format!("files {found:?}, expected {expected:?}"));
        return problems;
    }
    if let Some(index) = &index {
        let reference = fixtures_dir().join("ref.fa");
        match check_index(out, index, Some(&reference)) {
            Ok(p) if p.is_empty() => {}
            Ok(p) => problems.push(format!("index: {p:?}")),
            Err(e) => problems.push(format!("index: {e:#}")),
        }
    }
    if let Some(md5) = &md5 {
        let written = std::fs::read_to_string(md5).unwrap();
        let actual: String = Md5::digest(std::fs::read(out).unwrap())
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        let well_formed = written.len() == 32
            && written
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b));
        if !well_formed || written != actual {
            problems.push(format!("md5 file {written:?}, output MD5 {actual}"));
        }
    }
    problems
}

fn run_all(extra: &[(&str, &str)]) {
    let cases = table();
    let mut failures = Vec::new();
    let mut runs = 0;
    for case in &cases {
        for fixture in fixtures(case) {
            runs += 1;
            failures.extend(check(case, &fixture, extra));
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {runs} cases differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn cases_match_oracle() {
    run_all(&[]);
}

/// Same cases with at most 3 read ends / duplicate indexes in RAM, forcing disk spills.
#[test]
fn cases_with_spills() {
    run_all(&[("RGATK_READ_ENDS_IN_RAM", "3")]);
}

/// Same cases on one thread (`RGATK_THREADS=1` in picard rows): no worker threads at all.
#[test]
fn cases_single_thread() {
    run_all(&[("RGATK_THREADS", "1")]);
}

/// Every golden in cases/ belongs to a row of cases.tsv (a renamed or removed row leaves none
/// behind), and every `oracle` row has its goldens.
#[test]
fn case_goldens_match_the_table() {
    let cases = table();
    let mut expected: Vec<String> = cases
        .iter()
        .filter(|c| c.expect == Expect::Oracle)
        .flat_map(|c| {
            fixtures(c)
                .into_iter()
                .map(move |f| format!("{f}.{}.exit", c.name))
        })
        .collect();
    let mut found: Vec<String> = std::fs::read_dir(golden_dir().join("cases"))
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .filter(|n| n.ends_with(".exit"))
        .collect();
    expected.sort();
    found.sort();
    assert_eq!(found, expected);
}
