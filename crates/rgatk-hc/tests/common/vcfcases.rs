//! The HaplotypeCaller VCF cases of `tests/fixtures/hc/vcf_cases.tsv` (GATK goldens in
//! `tests/golden/hc/vcf/`) and GVCF cases of `tests/fixtures/hc/gvcf_cases.tsv` (goldens in
//! `tests/golden/hc/gvcf/`), as run configurations; used by `tests/vcf_golden.rs`,
//! `tests/gvcf_golden.rs`, `tests/output_files.rs` and `tests/threads.rs`.
#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};

use rgatk_common::cancel::CancelFlag;
use rgatk_common::threads::Threads;
use rgatk_hc::call_region::AnnotationOptions;
use rgatk_hc::gvcf::{GvcfOptions, DEFAULT_GQ_BANDS};
use rgatk_hc::run::Tuning;
use rgatk_hc::HcRunConfig;

pub fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

/// Which case table a case comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Suite {
    /// `vcf_cases.tsv`, goldens `vcf/<case>.vcf`.
    Vcf,
    /// `gvcf_cases.tsv`, goldens `gvcf/<case>.g.vcf`.
    Gvcf,
}

impl Suite {
    fn table(self) -> &'static str {
        match self {
            Suite::Vcf => "vcf_cases.tsv",
            Suite::Gvcf => "gvcf_cases.tsv",
        }
    }

    fn golden_dir(self) -> &'static str {
        match self {
            Suite::Vcf => "vcf",
            Suite::Gvcf => "gvcf",
        }
    }

    /// The extension of the output and its golden.
    pub fn ext(self) -> &'static str {
        match self {
            Suite::Vcf => "vcf",
            Suite::Gvcf => "g.vcf",
        }
    }
}

pub struct Case {
    pub suite: Suite,
    pub name: String,
    pub fixture: String,
    pub reference: String,
    pub input: String,
    pub ploidy: usize,
    pub expect: String,
    pub args: Vec<String>,
}

pub fn cases() -> Vec<Case> {
    cases_of(Suite::Vcf)
}

pub fn gvcf_cases() -> Vec<Case> {
    cases_of(Suite::Gvcf)
}

fn cases_of(suite: Suite) -> Vec<Case> {
    let path = root().join("tests/fixtures/hc").join(suite.table());
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "{} row: {l}", suite.table());
            Case {
                suite,
                name: f[0].to_string(),
                fixture: f[1].to_string(),
                reference: f[2].to_string(),
                input: f[3].to_string(),
                ploidy: f[4].parse().unwrap(),
                expect: f[5].to_string(),
                args: if f[6] == "-" {
                    Vec::new()
                } else {
                    f[6].split(' ').map(str::to_string).collect()
                },
            }
        })
        .collect()
}

pub fn case(name: &str) -> Case {
    cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no case {name}"))
}

pub fn gvcf_case(name: &str) -> Case {
    gvcf_cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no GVCF case {name}"))
}

/// The `-L` values of `args` (a file value, relative to the repository root, made absolute), the
/// annotation options (`-AX QualByDepth`) and the GVCF options (`-ERC GVCF`, `-GQB` values
/// replacing the default list, `--floor-blocks true`).
fn parse_args(args: &[String]) -> (Vec<String>, AnnotationOptions, Option<GvcfOptions>) {
    assert!(args.len().is_multiple_of(2), "args: {args:?}");
    let mut intervals = Vec::new();
    let mut options = AnnotationOptions::default();
    let (mut gvcf, mut bands, mut floor_blocks) = (false, Vec::new(), false);
    for pair in args.chunks(2) {
        match (pair[0].as_str(), pair[1].as_str()) {
            ("-L", v) if v.starts_with("tests/") => {
                intervals.push(root().join(v).to_string_lossy().into_owned())
            }
            ("-L", v) => intervals.push(v.to_string()),
            ("-AX", "QualByDepth") => options.exclude_qual_by_depth = true,
            ("-ERC", "GVCF") => gvcf = true,
            ("-GQB", v) => bands.push(v.parse().unwrap()),
            ("--floor-blocks", "true") => floor_blocks = true,
            _ => panic!("args: {args:?}"),
        }
    }
    let gvcf = gvcf.then(|| GvcfOptions {
        bands: if bands.is_empty() {
            DEFAULT_GQ_BANDS.to_vec()
        } else {
            bands
        },
        floor_blocks,
    });
    (intervals, options, gvcf)
}

/// The reads file of `case`.
pub fn input(case: &Case) -> PathBuf {
    let inputs = root().join("tests/golden/hc/inputs");
    match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        "cram30" => inputs.join(format!("{}.cram30.cram", case.fixture)),
        "cram21" => inputs.join(format!("{}.cram21.cram", case.fixture)),
        "bam-raw" => inputs.join(format!("{}.raw.bam", case.fixture)),
        other => panic!("{}: unknown input kind {other}", case.name),
    }
}

/// `case` as `rgatk-hc-regions -O <dir>/<case>.vcf` runs it (a GVCF case: `-O
/// <dir>/<case>.g.vcf`), on `threads` threads.
pub fn config(case: &Case, dir: &Path, threads: usize) -> HcRunConfig {
    let (intervals, annotations, gvcf) = parse_args(&case.args);
    HcRunConfig {
        reference: root().join("tests/fixtures/hc").join(&case.reference),
        input: input(case),
        read_index: None,
        intervals,
        ploidy: case.ploidy,
        output: dir.join(format!("{}.{}", case.name, case.suite.ext())),
        create_index: true,
        annotations,
        command_line: String::new(),
        add_output_vcf_command_line: true,
        threads: Threads::new(threads).unwrap(),
        cancel: CancelFlag::new(),
        gvcf,
        tuning: Tuning::default(),
        flow: None,
    }
}

pub fn golden(name: &str, ext: &str) -> Vec<u8> {
    suite_golden(Suite::Vcf, name, ext)
}

pub fn gvcf_golden(name: &str, ext: &str) -> Vec<u8> {
    suite_golden(Suite::Gvcf, name, ext)
}

fn suite_golden(suite: Suite, name: &str, ext: &str) -> Vec<u8> {
    let path = root().join(format!(
        "tests/golden/hc/{}/{name}.{ext}",
        suite.golden_dir()
    ));
    fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// GATK's exit status for `case`.
pub fn golden_exit(case: &Case) -> i32 {
    String::from_utf8(suite_golden(case.suite, &case.name, "exit"))
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

/// The first differing line of two outputs, for the failure message.
pub fn first_difference(gatk: &[u8], rgatk: &[u8]) -> String {
    let (g, r) = (
        String::from_utf8_lossy(gatk),
        String::from_utf8_lossy(rgatk),
    );
    let (gl, rl): (Vec<&str>, Vec<&str>) = (g.lines().collect(), r.lines().collect());
    for i in 0..gl.len().max(rl.len()) {
        if gl.get(i) != rl.get(i) {
            return format!(
                "line {}: GATK {:?}, rgatk {:?}",
                i + 1,
                gl.get(i),
                rl.get(i)
            );
        }
    }
    "line endings differ".to_string()
}

/// Every case's outcome against GATK's on `threads` threads: a list of failures, and the number
/// of golden records compared. `run` runs a configuration and returns the VCF's bytes.
pub fn check_cases(
    cases: &[Case],
    dir: &Path,
    threads: usize,
    run: impl Fn(&rgatk_hc::HcRunConfig) -> Result<Vec<u8>, rgatk_hc::HcError>,
) -> (Vec<String>, usize) {
    let mut failures = Vec::new();
    let mut total_records = 0;
    for case in cases {
        let exit = golden_exit(case);
        let outcome = run(&config(case, dir, threads));
        let name = format!("{} ({threads} threads)", case.name);
        match (exit, case.expect.strip_prefix("fail:"), outcome) {
            (0, None, Ok(vcf)) => {
                let g = suite_golden(case.suite, &case.name, case.suite.ext());
                total_records += records(&g).len();
                if vcf != g {
                    failures.push(format!(
                        "{name}: VCF differs at {}",
                        first_difference(&g, &vcf)
                    ));
                }
            }
            (e, Some(text), Err(err)) if e != 0 => {
                let msg = err.to_string();
                if !msg.contains(text) {
                    failures.push(format!(
                        "{name}: rgatk error {msg:?} does not contain {text:?}"
                    ));
                }
            }
            (e, expect, Ok(_)) => failures.push(format!(
                "{name}: GATK exit {e} (expect {expect:?}), rgatk succeeded"
            )),
            (e, expect, Err(err)) => failures.push(format!(
                "{name}: GATK exit {e} (expect {expect:?}), rgatk failed: {err}"
            )),
        }
    }
    (failures, total_records)
}

/// The record lines of a VCF.
pub fn records(vcf: &[u8]) -> Vec<&str> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect()
}
