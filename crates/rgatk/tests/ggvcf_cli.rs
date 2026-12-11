//! `rgatk GenotypeGVCFs`, and `gatk GenotypeGVCFs` through a symlink (a copy on Windows),
//! against GATK 4.6.2.0: the `ggvcf_golden` golden `qd_draws` (tests/golden/ggvcf/) and the
//! oracle's verdict on every command line of tests/fixtures/cli/ggvcf-spellings.tsv
//! (tests/golden/cli/ggvcf-spellings.exit.tsv, from scripts/oracle/make-cli-spellings.sh ggvcf).
//! VCFs are compared without their GenotypeGVCFs `##GATKCommandLine` line, which carries the
//! run's date and arguments; the input's HaplotypeCaller lines are GATK's, kept verbatim.
use std::collections::HashMap;
use std::io::Read as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use md5::{Digest, Md5};

const OWN_LINE: &str = "##GATKCommandLine=<ID=GenotypeGVCFs,";

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn s(p: &Path) -> String {
    p.to_str().unwrap().to_string()
}

fn reference() -> PathBuf {
    root().join("tests/fixtures/hc/ref_asm.fa")
}

fn gvcf() -> PathBuf {
    root().join("tests/golden/ggvcf/inputs/qd_draws.g.vcf.gz")
}

fn golden() -> Vec<u8> {
    std::fs::read(root().join("tests/golden/ggvcf/qd_draws.vcf")).unwrap()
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
        .output()
        .unwrap()
}

/// `rgatk GenotypeGVCFs <args>` in `dir`.
fn rgatk_gg(dir: &Path, args: &[String]) -> Output {
    let mut all = vec!["GenotypeGVCFs".to_string()];
    all.extend_from_slice(args);
    run_in(dir, &bin_as(dir, "rgatk"), &all)
}

fn stderr(o: &Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn strs(v: &[&str]) -> Vec<String> {
    v.iter().map(|a| a.to_string()).collect()
}

/// A VCF's text: gunzipped for a `.gz` name.
fn vcf_text(path: &Path) -> Vec<u8> {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    if path.extension().is_some_and(|e| e == "gz") {
        let mut out = Vec::new();
        noodles::bgzf::io::Reader::new(&bytes[..])
            .read_to_end(&mut out)
            .unwrap();
        out
    } else {
        bytes
    }
}

/// `vcf` without its GenotypeGVCFs `##GATKCommandLine` line.
fn without_command_line(vcf: &[u8]) -> Vec<u8> {
    std::str::from_utf8(vcf)
        .unwrap()
        .split_inclusive('\n')
        .filter(|l| !l.starts_with(OWN_LINE))
        .flat_map(str::bytes)
        .collect()
}

/// The GenotypeGVCFs `##GATKCommandLine` lines of `vcf`.
fn command_lines(vcf: &[u8]) -> Vec<String> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with(OWN_LINE))
        .map(str::to_owned)
        .collect()
}

fn names_in(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

fn base_args(out: &Path) -> Vec<String> {
    strs(&["-R", &s(&reference()), "-V", &s(&gvcf()), "-O", &s(out)])
}

/// `qd_draws` through `rgatk GenotypeGVCFs` and `gatk GenotypeGVCFs`: GATK's VCF, plus a
/// `##GATKCommandLine` line recording the command line.
#[test]
fn qd_draws_equals_golden_as_rgatk_and_gatk() {
    let bins = tempfile::tempdir().unwrap();
    for name in ["rgatk", "gatk"] {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("x.vcf");
        let mut args = vec!["GenotypeGVCFs".to_string()];
        args.extend(base_args(&out));
        let o = run_in(dir.path(), &bin_as(bins.path(), name), &args);
        assert_eq!(o.status.code(), Some(0), "{name}: {}", stderr(&o));
        let vcf = std::fs::read(&out).unwrap();
        assert_eq!(without_command_line(&vcf), golden(), "{name}");
        let cl = command_lines(&vcf);
        assert_eq!(cl.len(), 1, "{name}");
        assert!(
            cl[0].contains(&format!("CommandLine=\"{}", args.join(" ")))
                || cl[0].contains(&format!(" {}\"", args[1..].join(" "))),
            "{name}: {}",
            cl[0]
        );
        assert!(
            stderr(&o).contains("rgatk GenotypeGVCFs: wrote"),
            "{}",
            stderr(&o)
        );
        // A plain VCF gets no index.
        assert_eq!(names_in(dir.path()), ["x.vcf"], "{name}");
    }
}

/// What wgsextract-cli passes: `--java-options`, `.vcf.gz` output and `--tmp-dir`. GATK's VCF,
/// a `.tbi` beside it, nothing left in the temporary directory.
#[test]
fn wgsextract_argument_set() {
    let bins = tempfile::tempdir().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let tmp = dir.path().join("tmp");
    std::fs::create_dir(&tmp).unwrap();
    let out = dir.path().join("y.vcf.gz");
    let args = strs(&[
        "--java-options",
        "-Xmx4g",
        "GenotypeGVCFs",
        "-R",
        &s(&reference()),
        "-V",
        &s(&gvcf()),
        "-O",
        &s(&out),
        "--tmp-dir",
        &s(&tmp),
    ]);
    let o = run_in(dir.path(), &bin_as(bins.path(), "gatk"), &args);
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    assert_eq!(without_command_line(&vcf_text(&out)), golden());
    assert_eq!(names_in(dir.path()), ["tmp", "y.vcf.gz", "y.vcf.gz.tbi"]);
    assert!(names_in(&tmp).is_empty());
}

/// `--arguments_file`: Barclay's rules (`#` lines and blank lines skipped, whitespace-separated
/// tokens).
#[test]
fn arguments_file() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let args = dir.path().join("args.txt");
    std::fs::write(
        &args,
        format!(
            "# GenotypeGVCFs\n-R {}\n\n-V {}   -O {}\n",
            s(&reference()),
            s(&gvcf()),
            s(&out)
        ),
    )
    .unwrap();
    let o = rgatk_gg(dir.path(), &strs(&["--arguments_file", &s(&args)]));
    assert_eq!(o.status.code(), Some(0), "{}", stderr(&o));
    assert_eq!(
        without_command_line(&std::fs::read(&out).unwrap()),
        golden()
    );
}

/// `--RGATK_THREADS` changes nothing in the VCF, and is not in `##GATKCommandLine`.
#[test]
fn thread_count_changes_nothing_in_the_output() {
    let mut outputs = Vec::new();
    for threads in ["1", "3"] {
        let dir = tempfile::tempdir().unwrap();
        let out = dir.path().join("x.vcf");
        let mut args = base_args(&out);
        args.extend(strs(&["--RGATK_THREADS", threads]));
        let o = rgatk_gg(dir.path(), &args);
        assert_eq!(o.status.code(), Some(0), "{threads}: {}", stderr(&o));
        let vcf = std::fs::read(&out).unwrap();
        let cl = command_lines(&vcf);
        assert_eq!(cl.len(), 1);
        assert!(!cl[0].contains("RGATK_THREADS"), "{}", cl[0]);
        outputs.push(without_command_line(&vcf));
    }
    assert_eq!(outputs[0], outputs[1]);
    assert_eq!(outputs[0], golden());
    // A bad count is a usage error.
    let dir = tempfile::tempdir().unwrap();
    let mut args = base_args(&dir.path().join("x.vcf"));
    args.extend(strs(&["--RGATK_THREADS", "0"]));
    assert_eq!(rgatk_gg(dir.path(), &args).status.code(), Some(2));
}

/// The options rgatk does not reproduce, a repeated `-V` and `null` for a required path are
/// usage errors (exit 2) that leave nothing behind.
#[test]
fn usage_errors() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    for (extra, needle) in [
        (&["-all-sites"][..], "include-non-variant-sites"),
        (&["-L", "chrA"], "intervals"),
        (&["--dbsnp", "x.vcf"], "dbsnp"),
        (&["-V", "other.g.vcf.gz"], "variant"),
        (&["--not-an-option", "1"], "not-an-option"),
        (&["--verbosity", "LOUD"], "LOUD"),
    ] {
        let mut args = base_args(&out);
        args.extend(strs(extra));
        let o = rgatk_gg(dir.path(), &args);
        assert_eq!(o.status.code(), Some(2), "{extra:?}: {}", stderr(&o));
        assert!(stderr(&o).contains(needle), "{extra:?}: {}", stderr(&o));
        assert!(
            stderr(&o).starts_with("rgatk GenotypeGVCFs: error: "),
            "{}",
            stderr(&o)
        );
    }
    for (flag, name) in [("-V", "variant"), ("-R", "reference"), ("-O", "output")] {
        let mut args = base_args(&out);
        let i = args.iter().position(|a| a == flag).unwrap();
        args[i + 1] = "null".to_string();
        let o = rgatk_gg(dir.path(), &args);
        assert_eq!(o.status.code(), Some(2), "{flag}: {}", stderr(&o));
        assert!(
            stderr(&o).contains(&format!("--{name} must not be null")),
            "{}",
            stderr(&o)
        );
    }
    assert!(names_in(dir.path()).is_empty());
}

/// A GenomicsDB workspace is refused.
#[test]
fn gendb_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let mut args = base_args(&dir.path().join("x.vcf"));
    args[3] = "gendb://my_database".to_string();
    let o = rgatk_gg(dir.path(), &args);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("supports only a gVCF file"),
        "{}",
        stderr(&o)
    );
    assert!(names_in(dir.path()).is_empty());
}

/// A missing `--tmp-dir` fails as in GATK (it must exist with read/write access).
#[test]
fn tmp_dir_must_exist() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf");
    let mut args = base_args(&out);
    args.extend(strs(&["--tmp-dir", &s(&dir.path().join("missing"))]));
    let o = rgatk_gg(dir.path(), &args);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(stderr(&o).contains("--tmp-dir"), "{}", stderr(&o));
    assert!(names_in(dir.path()).is_empty());
}

/// Runtime errors exit 1 with `rgatk GenotypeGVCFs: error:` and leave no output.
#[test]
fn runtime_errors_exit_one_without_output() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("x.vcf.gz");
    // A block-compressed gVCF without its index (case err_unindexed_gz).
    let noindex = root().join("tests/golden/ggvcf/inputs/qd_draws.noindex.g.vcf.gz");
    let o = rgatk_gg(
        dir.path(),
        &strs(&["-R", &s(&reference()), "-V", &s(&noindex), "-O", &s(&out)]),
    );
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(
        stderr(&o).starts_with("rgatk GenotypeGVCFs: error: "),
        "{}",
        stderr(&o)
    );
    assert!(
        stderr(&o).contains("Support for unindexed block-compressed files"),
        "{}",
        stderr(&o)
    );
    assert!(names_in(dir.path()).is_empty());
    // A missing input.
    let o = rgatk_gg(
        dir.path(),
        &strs(&[
            "-R",
            &s(&reference()),
            "-V",
            &s(&dir.path().join("missing.g.vcf.gz")),
            "-O",
            &s(&out),
        ]),
    );
    assert_eq!(o.status.code(), Some(1), "{}", stderr(&o));
    assert!(names_in(dir.path()).is_empty());
}

#[test]
fn help_and_version() {
    let bins = tempfile::tempdir().unwrap();
    for name in ["rgatk", "gatk"] {
        let bin = bin_as(bins.path(), name);
        for args in [
            &["GenotypeGVCFs", "--help"][..],
            &["GenotypeGVCFs", "-h"],
            &["GenotypeGVCFs", "-R", "x.fa", "--help", "true"],
            &["GenotypeGVCFs", "--version"],
        ] {
            let o = run_in(bins.path(), &bin, &strs(args));
            assert_eq!(o.status.code(), Some(0), "{name} {args:?}: {}", stderr(&o));
            let out = String::from_utf8_lossy(&o.stdout);
            if args.contains(&"--version") {
                assert!(out.contains(env!("CARGO_PKG_VERSION")), "{out}");
            } else {
                for opt in ["--variant", "--reference", "--output", "RGATK_THREADS"] {
                    assert!(out.contains(opt), "{name} {args:?}: {opt} in {out}");
                }
            }
        }
        // The top-level help names all three tools.
        let o = run_in(bins.path(), &bin, &strs(&["--help"]));
        let out = String::from_utf8_lossy(&o.stdout);
        assert!(
            out.contains("GenotypeGVCFs")
                && out.contains("HaplotypeCaller")
                && out.contains("MarkDuplicates"),
            "{out}"
        );
    }
}

/// Picard has no GenotypeGVCFs.
#[test]
fn picard_has_no_genotype_gvcfs() {
    let bins = tempfile::tempdir().unwrap();
    let dir = tempfile::tempdir().unwrap();
    let args = strs(&[
        "GenotypeGVCFs",
        "-R",
        "ref.fa",
        "-V",
        "in.g.vcf.gz",
        "-O",
        "out.vcf",
    ]);
    let o = run_in(dir.path(), &bin_as(bins.path(), "picard"), &args);
    assert_eq!(o.status.code(), Some(2), "{}", stderr(&o));
    assert!(
        stderr(&o).contains("picard GenotypeGVCFs"),
        "{}",
        stderr(&o)
    );
}

struct Spelling {
    name: String,
    expect: String,
    tokens: Vec<String>,
}

fn spellings() -> Vec<Spelling> {
    let text =
        std::fs::read_to_string(root().join("tests/fixtures/cli/ggvcf-spellings.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            let mut f = l.split('\t').map(str::to_owned);
            Spelling {
                name: f.next().unwrap(),
                expect: f.next().unwrap(),
                tokens: f.collect(),
            }
        })
        .collect()
}

/// case → (oracle exit status, md5 of its VCF without the GenotypeGVCFs `##GATKCommandLine`, if
/// any).
fn oracle_verdicts() -> HashMap<String, (i32, Option<String>)> {
    let text =
        std::fs::read_to_string(root().join("tests/golden/cli/ggvcf-spellings.exit.tsv")).unwrap();
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let md5 = (f[2] != "-").then(|| f[2].to_string());
            (f[0].to_string(), (f[1].parse().unwrap(), md5))
        })
        .collect()
}

/// Expands make-cli-spellings.sh's GenotypeGVCFs placeholders for a case run in `dir`.
fn expand(t: &str, dir: &Path) -> String {
    let d = s(dir);
    t.replace("{REF}", &s(&reference()))
        .replace(
            "{GVCF_PLAIN}",
            &s(&root().join("tests/fixtures/ggvcf/qd_draws.g.vcf")),
        )
        .replace("{GVCF}", &s(&gvcf()))
        .replace("{OUTGZ}", &format!("{d}/out.vcf.gz"))
        .replace("{OUT}", &format!("{d}/out.vcf"))
        .replace("{TMP}", &format!("{d}/tmp"))
        .replace("{ARGS_FILE}", &format!("{d}/args1.txt"))
        .replace("{DIR}", &d)
}

/// md5 of the VCF a case wrote (out.vcf or out.vcf.gz), without the GenotypeGVCFs
/// `##GATKCommandLine`.
fn case_md5(dir: &Path) -> Option<String> {
    let path = ["out.vcf.gz", "out.vcf"]
        .iter()
        .map(|n| dir.join(n))
        .find(|p| p.exists())?;
    let digest = Md5::digest(without_command_line(&vcf_text(&path)));
    Some(digest.iter().map(|b| format!("{b:02x}")).collect())
}

/// Every command line of ggvcf-spellings.tsv run as `gatk GenotypeGVCFs …`, against the oracle's
/// verdict: `ok` cases give GATK's VCF, `usage` cases exit 2, `fail` cases fail as GATK's do,
/// leaving no output, and `ext:<case>` cases (rgatk extensions GATK refuses) give GATK's VCF of
/// `<case>`.
#[test]
fn spellings_match_gatk() {
    let verdicts = oracle_verdicts();
    let cases = spellings();
    assert!(cases.len() >= 27, "{} cases", cases.len());
    let bins = tempfile::tempdir().unwrap();
    let gatk = bin_as(bins.path(), "gatk");
    let mut failures = Vec::new();
    for c in &cases {
        let (oracle_exit, oracle_md5) = verdicts.get(&c.name).cloned().unwrap_or_else(|| {
            panic!("{}: no oracle verdict; rerun make-cli-spellings.sh", c.name)
        });
        let dir = tempfile::tempdir().unwrap();
        std::fs::create_dir(dir.path().join("tmp")).unwrap();
        let t = root().join(format!("tests/fixtures/cli/argfiles/ggvcf/{}.txt", c.name));
        if t.exists() {
            let text = std::fs::read_to_string(t).unwrap();
            let text = format!("{}\n", expand(text.trim_end_matches('\n'), dir.path()));
            std::fs::write(dir.path().join("args1.txt"), text).unwrap();
        }
        let mut args = vec!["GenotypeGVCFs".to_string()];
        args.extend(c.tokens.iter().map(|t| expand(t, dir.path())));
        let o = run_in(dir.path(), &gatk, &args);
        let code = o.status.code();
        let problem = match c.expect.as_str() {
            "ok" if oracle_exit != 0 => Some(format!("oracle exited {oracle_exit}")),
            "ok" if code != Some(0) => Some(format!("rgatk exited {code:?}: {}", stderr(&o))),
            "ok" => {
                let ovi_false = c.tokens.windows(2).any(|w| {
                    matches!(w[0].as_str(), "-OVI" | "--create-output-variant-index")
                        && w[1] == "false"
                });
                if ovi_false && dir.path().join("out.vcf.gz.tbi").exists() {
                    Some("a .tbi was written with -OVI false".to_string())
                } else {
                    (case_md5(dir.path()) != oracle_md5)
                        .then(|| "VCF differs from the oracle's".to_string())
                }
            }
            "usage" => (code != Some(2))
                .then(|| format!("rgatk must exit 2, exited {code:?}: {}", stderr(&o))),
            "fail" if oracle_exit == 0 => Some("the oracle ran it".to_string()),
            "fail" if code == Some(0) => Some("rgatk succeeded".to_string()),
            "fail" => {
                (case_md5(dir.path()).is_some()).then(|| "a failed run left an output".to_string())
            }
            ext => {
                let base = ext.strip_prefix("ext:").expect("expect column");
                if oracle_exit == 0 {
                    Some("an rgatk extension the oracle accepts".to_string())
                } else if code != Some(0) {
                    Some(format!("rgatk exited {code:?}: {}", stderr(&o)))
                } else {
                    (case_md5(dir.path()) != verdicts[base].1)
                        .then(|| format!("VCF differs from the oracle's for {base}"))
                }
            }
        };
        if let Some(p) = problem {
            failures.push(format!("{} ({}): {p}", c.name, c.expect));
        }
    }
    assert!(
        failures.is_empty(),
        "{} of {} GenotypeGVCFs spellings differ from the oracle:\n{}",
        failures.len(),
        cases.len(),
        failures.join("\n")
    );
}
