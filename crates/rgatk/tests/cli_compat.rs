//! GATK / Picard command-line compatibility: rgatk run under the names `gatk` and `picard`
//! (a symlink, a copy on Windows) against the oracle's verdicts in
//! tests/golden/cli/spellings.exit.tsv (scripts/oracle/make-cli-spellings.sh) and the Phase 1
//! goldens.
use std::collections::{BTreeMap, HashMap};
use std::ffi::{OsStr, OsString};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use rgatk::cli_compat::{normalize, resolve, same_value, Invocation, OptionClass};
use rgatk::markdup_options::MARKDUP_OPTIONS;
use rgatk_compare::metrics::diff_metrics;
use rgatk_compare::{diff_bams_with, BamDiffOptions};

/// The time zone the goldens were made in (crates/rgatk/tests/golden.rs).
const GOLDEN_TZ: &str = "America/St_Johns";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn golden(name: &str) -> PathBuf {
    root().join("tests/golden/markdup").join(name)
}

/// The rgatk binary under `name` (`rgatk`, `gatk` or `picard`) in `dir`.
fn bin_as(dir: &Path, name: &str) -> PathBuf {
    let exe = PathBuf::from(env!("CARGO_BIN_EXE_rgatk"));
    if name == "rgatk" {
        return exe;
    }
    let link = dir.join(format!("{name}{}", std::env::consts::EXE_SUFFIX));
    if !link.exists() {
        #[cfg(unix)]
        std::os::unix::fs::symlink(&exe, &link).unwrap();
        #[cfg(not(unix))]
        std::fs::copy(&exe, &link).unwrap();
    }
    link
}

fn run_in(dir: &Path, bin: &Path, args: &[String]) -> Output {
    Command::new(bin)
        .args(args)
        .current_dir(dir)
        .env("TZ", GOLDEN_TZ)
        .output()
        .unwrap()
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// Differences between `out`/`metrics` and a golden `<stem>.bam` / `<stem>.metrics.txt`.
fn diff_golden(stem: &str, out: &Path, metrics: &Path) -> Vec<String> {
    let mut problems = Vec::new();
    let bd = diff_bams_with(
        &golden(&format!("{stem}.bam")),
        out,
        &BamDiffOptions::STRICT,
    )
    .unwrap();
    if !bd.is_empty() {
        problems.push(format!(
            "BAM: {:?} {} record diffs {:?}",
            bd.header_diffs,
            bd.record_diff_count,
            bd.record_diffs.iter().take(3).collect::<Vec<_>>()
        ));
    }
    let md = diff_metrics(&golden(&format!("{stem}.metrics.txt")), metrics).unwrap();
    if !md.is_empty() {
        problems.push(format!(
            "metrics: {:?}",
            md.iter().take(3).collect::<Vec<_>>()
        ));
    }
    problems
}

struct Spelling {
    name: String,
    invocation: String,
    tokens: Vec<String>,
}

fn spellings() -> Vec<Spelling> {
    let text = std::fs::read_to_string(root().join("tests/fixtures/cli/spellings.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut f = l.split('\t').map(str::to_owned);
            Spelling {
                name: f.next().unwrap(),
                invocation: f.next().unwrap(),
                tokens: f.collect(),
            }
        })
        .collect()
}

/// case → (oracle exit status, output equals the basic.wgse golden).
fn oracle_verdicts() -> HashMap<String, (i32, bool)> {
    let text = std::fs::read_to_string(root().join("tests/golden/cli/spellings.exit.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[0].to_string(), (f[1].parse().unwrap(), f[2] == "true"))
        })
        .collect()
}

/// Cases GATK/Picard reject but rgatk accepts on purpose, with the reason. rgatk must run them
/// and match the golden.
const RGATK_EXTENSIONS: &[(&str, &str)] = &[
    (
        "long_equals_gatk",
        "--X=v: Barclay rejects any '=' after a dash; the spec accepts it",
    ),
    ("long_equals_picard", "--X=v, as above"),
    ("short_equals", "-X=v, as above"),
    ("bool_spellings_equals", "--FLAG=t, as above"),
    (
        "input_null",
        "-I null -I x: GATK refuses null for the required INPUT; rgatk clears and takes x",
    ),
];

/// Expands the placeholders of make-cli-spellings.sh for a case run in `dir`.
fn expand(t: &str, dir: &Path) -> String {
    let d = dir.to_str().unwrap();
    t.replace("{IN_LIST}", &format!("{d}/in.list"))
        .replace("{IN}", golden("basic.sorted.bam").to_str().unwrap())
        .replace("{OUT}", &format!("{d}/out.bam"))
        .replace("{M}", &format!("{d}/out.metrics.txt"))
        .replace("{TMP}", &format!("{d}/tmp"))
        .replace("{ARGS_FILE2}", &format!("{d}/args2.txt"))
        .replace("{ARGS_FILE}", &format!("{d}/args1.txt"))
}

/// Writes the case's arguments files and list file into `dir`, as make-cli-spellings.sh does.
fn prepare_case_dir(case: &str, dir: &Path) {
    std::fs::create_dir(dir.join("tmp")).unwrap();
    std::fs::write(
        dir.join("in.list"),
        format!("{}\n", golden("basic.sorted.bam").display()),
    )
    .unwrap();
    let base = case.trim_end_matches("_gatk").trim_end_matches("_picard");
    for (suffix, out) in [("", "args1.txt"), (".2", "args2.txt")] {
        for n in [case, base] {
            let t = root().join(format!("tests/fixtures/cli/argfiles/{n}{suffix}.txt"));
            if t.exists() {
                let text = std::fs::read_to_string(t).unwrap();
                let text = format!("{}\n", expand(text.trim_end_matches('\n'), dir));
                std::fs::write(dir.join(out), text).unwrap();
                break;
            }
        }
    }
}

#[test]
fn spellings_match_gatk() {
    let verdicts = oracle_verdicts();
    let cases = spellings();
    assert!(cases.len() >= 90, "{} cases", cases.len());
    let bins = tempfile::tempdir().unwrap();
    let mut failures = Vec::new();
    for c in &cases {
        let (oracle_exit, oracle_match) = *verdicts.get(&c.name).unwrap_or_else(|| {
            panic!("{}: no oracle verdict; rerun make-cli-spellings.sh", c.name)
        });
        let dir = tempfile::tempdir().unwrap();
        prepare_case_dir(&c.name, dir.path());
        let mut args = vec!["MarkDuplicates".to_string()];
        args.extend(c.tokens.iter().map(|t| expand(t, dir.path())));
        let o = run_in(dir.path(), &bin_as(bins.path(), &c.invocation), &args);
        let (out, metrics) = (
            dir.path().join("out.bam"),
            dir.path().join("out.metrics.txt"),
        );
        let code = o.status.code();
        let extension = RGATK_EXTENSIONS.iter().find(|(n, _)| *n == c.name);
        let problem = if extension.is_some() || (oracle_exit == 0 && oracle_match) {
            if extension.is_some() && oracle_exit == 0 {
                Some("listed as an rgatk extension but the oracle accepts it".to_string())
            } else if code != Some(0) {
                Some(format!(
                    "oracle ran it, rgatk exited {code:?}: {}",
                    stderr(&o)
                ))
            } else {
                let d = diff_golden("basic.wgse", &out, &metrics);
                (!d.is_empty()).then(|| d.join("; "))
            }
        } else if oracle_exit == 0 {
            // The oracle ran it with a different result (an option rgatk does not reproduce):
            // rgatk must refuse it as a usage error.
            (code != Some(2))
                .then(|| format!("oracle ran it differently; rgatk must exit 2, exited {code:?}"))
        } else if code == Some(0) {
            Some(format!("oracle exited {oracle_exit}, rgatk succeeded"))
        } else if out.exists() || metrics.exists() {
            Some("failed run left output files".to_string())
        } else {
            None
        };
        if let Some(p) = problem {
            failures.push(format!("{} ({}): {p}", c.name, c.invocation));
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {} spellings differ from the oracle:\n{}",
        failures.len(),
        cases.len(),
        failures.join("\n")
    );
}

/// case → the oracle's resolved command line (spellings.resolved.tsv).
fn oracle_resolved() -> HashMap<String, String> {
    let text =
        std::fs::read_to_string(root().join("tests/golden/cli/spellings.resolved.tsv")).unwrap();
    text.lines()
        .filter_map(|l| l.split_once('\t'))
        .map(|(c, r)| (c.to_string(), r.to_string()))
        .collect()
}

/// Option → values from a resolved command line Picard printed: Barclay's `--NAME value ...`
/// (a list repeated, a null value empty) or the legacy parser's `NAME=value ... LIST=[a, b]`
/// (a null value `null`). Barclay's special arguments, `OPTIONS_FILE` and nulls are left out.
fn parse_resolved(line: &str) -> BTreeMap<String, Vec<String>> {
    let barclay = line.trim_start().starts_with("--");
    let mut names: Vec<&str> = MARKDUP_OPTIONS.iter().map(|o| o.long).collect();
    names.push("OPTIONS_FILE");
    // (start of the name token, name, start of its value)
    let mut marks: Vec<(usize, &str, usize)> = Vec::new();
    for (i, _) in line.match_indices(if barclay { "--" } else { "" }) {
        if i > 0 && line.as_bytes()[i - 1] != b' ' {
            continue;
        }
        let rest = &line[i + if barclay { 2 } else { 0 }..];
        for n in &names {
            let Some(after) = rest.strip_prefix(n) else {
                continue;
            };
            let sep = if barclay { " " } else { "=" };
            if after.starts_with(sep) || (barclay && after.is_empty()) {
                let value_start = line.len() - after.len() + sep.len().min(after.len());
                marks.push((i, n, value_start));
            }
        }
    }
    marks.sort();
    marks.dedup_by_key(|m| m.0);
    let mut out: BTreeMap<String, Vec<String>> = BTreeMap::new();
    for (k, &(_, name, vs)) in marks.iter().enumerate() {
        let end = marks.get(k + 1).map_or(line.len(), |m| m.0);
        let value = line[vs.min(end)..end].trim_end_matches(' ');
        let Some(o) = MARKDUP_OPTIONS.iter().find(|o| o.long == name) else {
            continue; // OPTIONS_FILE
        };
        if o.is_barclay_special() || o.class == OptionClass::Rgatk {
            continue;
        }
        let values: Vec<String> = if barclay {
            vec![value.to_string()]
        } else if let Some(inner) = value.strip_prefix('[').and_then(|v| v.strip_suffix(']')) {
            inner
                .split(", ")
                .filter(|v| !v.is_empty())
                .map(String::from)
                .collect()
        } else {
            vec![value.to_string()]
        };
        let values = values.into_iter().filter(|v| !v.is_empty() && v != "null");
        out.entry(name.to_string()).or_default().extend(values);
    }
    out.retain(|_, v| !v.is_empty());
    out
}

/// Every spelling the oracle parsed resolves, in rgatk's normaliser plus the table's defaults, to
/// the same value for every option as GATK / Picard printed: booleans, numbers, lists in order,
/// nulls. (The golden outputs alone cannot tell most values apart on this fixture.)
#[test]
fn spellings_resolve_like_gatk() {
    let resolved = oracle_resolved();
    assert!(resolved.len() >= 55, "{} resolved lines", resolved.len());
    let gold_dir = golden("");
    let gold_dir = gold_dir.to_str().unwrap().trim_end_matches(['/', '\\']);
    let mut failures = Vec::new();
    let mut compared = 0;
    for c in spellings() {
        let Some(line) = resolved.get(&c.name) else {
            continue;
        };
        let dir = tempfile::tempdir().unwrap();
        prepare_case_dir(&c.name, dir.path());
        let d = dir.path().to_str().unwrap();
        // On Windows `golden()` and the temp dir join file names with `\`; the oracle wrote `/`.
        let placeholders = |v: &str| {
            v.replace(d, "{DIR}")
                .replace(gold_dir, "{GOLD}")
                .replace("{DIR}\\", "{DIR}/")
                .replace("{GOLD}\\", "{GOLD}/")
        };
        let args: Vec<OsString> = c
            .tokens
            .iter()
            .map(|t| OsString::from(expand(t, dir.path())))
            .collect();
        let invocation = match c.invocation.as_str() {
            "gatk" => Invocation::Gatk,
            "picard" => Invocation::Picard,
            other => panic!("{other}"),
        };
        let pairs = match normalize(&args, MARKDUP_OPTIONS) {
            Ok(p) => p,
            Err(e) => {
                failures.push(format!("{}: GATK parsed it, rgatk: {e:?}", c.name));
                continue;
            }
        };
        let mut ours: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for (name, values) in resolve(&pairs, MARKDUP_OPTIONS, invocation) {
            let o = MARKDUP_OPTIONS.iter().find(|o| o.long == name).unwrap();
            if o.class == OptionClass::Rgatk || values.is_empty() {
                continue;
            }
            ours.insert(
                name.to_string(),
                values
                    .iter()
                    .map(|v| placeholders(&v.to_string_lossy()))
                    .collect(),
            );
        }
        let mut theirs = parse_resolved(line);
        // Picard prints every non-null option: a short map means the line was misread.
        assert!(
            theirs.len() >= 35,
            "{}: {} options in {line}",
            c.name,
            theirs.len()
        );
        // Barclay prints a `.list` collection value as given, not expanded.
        for values in theirs.values_mut() {
            if values
                .iter()
                .any(|v| v.ends_with(".list") || v.ends_with(".args"))
            {
                *values = values
                    .iter()
                    .flat_map(|v| {
                        let path = v.replace("{DIR}", d);
                        std::fs::read_to_string(path)
                            .unwrap()
                            .lines()
                            .map(str::trim)
                            .filter(|l| !l.is_empty() && !l.starts_with('#'))
                            .map(&placeholders)
                            .collect::<Vec<_>>()
                    })
                    .collect();
            }
        }
        let names: std::collections::BTreeSet<&String> = ours.keys().chain(theirs.keys()).collect();
        for n in names {
            let (a, b) = (ours.get(n), theirs.get(n));
            let same = match (a, b) {
                (Some(a), Some(b)) => {
                    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same_value(OsStr::new(x), y))
                }
                _ => false,
            };
            if !same {
                failures.push(format!("{}: {n}: rgatk {a:?}, oracle {b:?}", c.name));
            }
        }
        compared += 1;
    }
    assert!(compared >= 55, "compared {compared}");
    assert!(
        failures.is_empty(),
        "{} differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

/// (name, `--NAME value` args) from tests/fixtures/markdup/argsets.tsv.
fn argsets() -> HashMap<String, Vec<String>> {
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

/// `--NAME value` pairs as legacy `NAME=value` tokens.
fn legacy(args: &[String]) -> Vec<String> {
    assert!(args.len().is_multiple_of(2), "{args:?}");
    args.chunks(2)
        .map(|p| format!("{}={}", p[0].trim_start_matches('-'), p[1]))
        .collect()
}

/// Every Phase 1 golden case (fixture × argset) through `picard` with pure legacy syntax, also
/// with `RGATK_READ_ENDS_IN_RAM=3` (spills).
#[test]
fn golden_via_picard_legacy_syntax() {
    let argsets = argsets();
    let bins = tempfile::tempdir().unwrap();
    let picard = bin_as(bins.path(), "picard");
    let mut cases = Vec::new();
    for e in std::fs::read_dir(root().join("tests/golden/markdup")).unwrap() {
        let name = e.unwrap().file_name().into_string().unwrap();
        if let Some(stem) = name.strip_suffix(".exit") {
            let code: i32 = std::fs::read_to_string(golden(&name))
                .unwrap()
                .trim()
                .parse()
                .unwrap();
            cases.push((stem.to_string(), code));
        }
    }
    cases.sort();
    assert!(cases.len() >= 56, "{} golden cases", cases.len());
    let mut failures = Vec::new();
    for (stem, expected_exit) in &cases {
        let (fixture, argset) = stem.rsplit_once('.').unwrap();
        for extra in [&[][..], &["RGATK_READ_ENDS_IN_RAM=3".to_string()][..]] {
            let dir = tempfile::tempdir().unwrap();
            let d = dir.path();
            let (out, metrics) = (d.join("out.bam"), d.join("out.metrics.txt"));
            let mut args = vec![
                "MarkDuplicates".to_string(),
                format!("I={}", golden(&format!("{fixture}.sorted.bam")).display()),
                format!("O={}", out.display()),
                format!("M={}", metrics.display()),
                format!("TMP_DIR={}", d.join("tmp").display()),
                "VALIDATION_STRINGENCY=SILENT".to_string(),
                "FLOW_MODE=true".to_string(),
            ];
            args.extend(legacy(&argsets[argset]));
            args.extend(extra.iter().cloned());
            assert!(args[1..]
                .iter()
                .all(|a| !a.starts_with('-') && a.contains('=')));
            let o = run_in(d, &picard, &args);
            let id = format!("{stem} {extra:?}");
            if *expected_exit != 0 {
                if o.status.success() {
                    failures.push(format!(
                        "{id}: GATK exited {expected_exit}, rgatk succeeded"
                    ));
                }
            } else if !o.status.success() {
                failures.push(format!("{id}: rgatk failed: {}", stderr(&o)));
            } else {
                let d = diff_golden(stem, &out, &metrics);
                if !d.is_empty() {
                    failures.push(format!("{id}: {}", d.join("; ")));
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The wgsextract argument list for basic.sorted.bam with outputs in `dir`.
fn wgse(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = vec![
        "-I".into(),
        golden("basic.sorted.bam").display().to_string(),
    ];
    for (k, val) in [
        ("-O", dir.join("out.bam").display().to_string()),
        ("-M", dir.join("out.metrics.txt").display().to_string()),
        ("--TMP_DIR", dir.join("tmp").display().to_string()),
    ] {
        v.push(k.into());
        v.push(val);
    }
    v.extend(
        [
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
        ]
        .map(String::from),
    );
    v
}

/// RGATK_ options work on a pure legacy line: accepted, and a bad value is refused naming the
/// option (so the value reached the rgatk option).
#[test]
fn rgatk_options_in_legacy_syntax() {
    let bins = tempfile::tempdir().unwrap();
    for (value, ok) in [("3", true), ("three", false)] {
        let dir = tempfile::tempdir().unwrap();
        let d = dir.path();
        let mut args = vec!["MarkDuplicates".to_string()];
        args.extend(legacy(&wgse(d)));
        args.push(format!("RGATK_READ_ENDS_IN_RAM={value}"));
        let o = run_in(d, &bin_as(bins.path(), "picard"), &args);
        if ok {
            assert!(o.status.success(), "{}", stderr(&o));
            let diffs = diff_golden("basic.wgse", &d.join("out.bam"), &d.join("out.metrics.txt"));
            assert!(diffs.is_empty(), "{diffs:?}");
        } else {
            assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
            assert!(
                stderr(&o).contains("RGATK_READ_ENDS_IN_RAM"),
                "{}",
                stderr(&o)
            );
        }
    }
}

/// Runs `gatk <before> MarkDuplicates <wgsextract arguments> <after>`.
fn run_gatk_with(bins: &Path, before: &[&str], after: &[&str]) -> (Output, tempfile::TempDir) {
    let dir = tempfile::tempdir().unwrap();
    let mut args: Vec<String> = before.iter().map(|s| s.to_string()).collect();
    args.push("MarkDuplicates".into());
    args.extend(wgse(dir.path()));
    args.extend(after.iter().map(|s| s.to_string()));
    let o = run_in(dir.path(), &bin_as(bins, "gatk"), &args);
    (o, dir)
}

/// The first `--java-options <v>` anywhere is dropped, as the gatk wrapper script does
/// (oracle/gatk-4.6.2.0/gatk:150-154); what the wrapper would pass on is refused by name.
#[test]
fn gatk_java_options_ignored() {
    let bins = tempfile::tempdir().unwrap();
    for (before, after) in [
        (&["--java-options", "-Xmx4g -XX:+UseSerialGC"][..], &[][..]),
        (&[], &["--java-options", "-Xmx4g"]),
    ] {
        let (o, dir) = run_gatk_with(bins.path(), before, after);
        assert!(o.status.success(), "{before:?} {after:?}: {}", stderr(&o));
        let d = diff_golden(
            "basic.wgse",
            &dir.path().join("out.bam"),
            &dir.path().join("out.metrics.txt"),
        );
        assert!(d.is_empty(), "{before:?} {after:?}: {d:?}");
    }
    for (before, after, named) in [
        (
            &["--java-options=-Xmx4g"][..],
            &[][..],
            "--java-options=-Xmx4g",
        ),
        (
            &["--java-options", "-Xmx4g"],
            &["--java-options", "-Xmx2g"],
            "--java-options",
        ),
        (&["--spark-runner", "LOCAL"], &[], "--spark-runner"),
    ] {
        let (o, dir) = run_gatk_with(bins.path(), before, after);
        assert_eq!(
            o.status.code(),
            Some(2),
            "{before:?} {after:?}: {}",
            stderr(&o)
        );
        assert!(stderr(&o).contains(named), "{}", stderr(&o));
        assert!(!dir.path().join("out.bam").exists());
    }
}

#[test]
fn unported_tool_is_clear_error() {
    let bins = tempfile::tempdir().unwrap();
    // HaplotypeCaller and GenotypeGVCFs are implemented now (tests/hc_cli.rs, tests/ggvcf_cli.rs); GATK's other tools are not.
    for (name, tool) in [
        ("gatk", "CombineGVCFs"),
        ("picard", "SortSam"),
        ("rgatk", "SelectVariants"),
        ("gatk", "markduplicates"),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let args: Vec<String> = [tool, "-R", "ref.fa", "-I", "in.bam", "-O", "out.vcf"]
            .map(String::from)
            .to_vec();
        let o = run_in(dir.path(), &bin_as(bins.path(), name), &args);
        assert_eq!(o.status.code(), Some(2), "{name} {tool}: {}", stderr(&o));
        let e = stderr(&o);
        assert!(
            e.contains(tool) && e.contains("MarkDuplicates"),
            "{name} {tool}: {e}"
        );
    }
}

#[test]
fn help_and_version_exit_zero() {
    let bins = tempfile::tempdir().unwrap();
    for name in ["rgatk", "gatk", "picard"] {
        let bin = bin_as(bins.path(), name);
        for args in [
            &["MarkDuplicates", "-h"][..],
            &["MarkDuplicates", "--help"],
            &["MarkDuplicates", "-I", "x.bam", "--help", "true"],
            &["MarkDuplicates", "--version"],
            &["-h"],
            &["--help"],
            &["--version"],
        ] {
            let args: Vec<String> = args.iter().map(|s| s.to_string()).collect();
            let o = run_in(bins.path(), &bin, &args);
            assert_eq!(o.status.code(), Some(0), "{name} {args:?}: {}", stderr(&o));
            let out = String::from_utf8_lossy(&o.stdout);
            if args.iter().any(|a| a == "--version") {
                assert!(
                    out.contains("rgatk") && out.contains(env!("CARGO_PKG_VERSION")),
                    "{name} {args:?}: {out}"
                );
            } else {
                assert!(out.contains("MarkDuplicates"), "{name} {args:?}: {out}");
                if args[0] == "MarkDuplicates" {
                    assert!(out.contains("--INPUT"), "{name} {args:?}: {out}");
                }
            }
        }
    }
}
