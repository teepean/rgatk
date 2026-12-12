//! The HaplotypeCaller `--flow-mode ADVANCED` cases of `tests/fixtures/hc/flow_cases.tsv`
//! (synthetic Ultima fixtures from `scripts/oracle/make-hc-flow-fixtures.py`; GATK goldens in
//! `tests/golden/hc/flow/`, written by `scripts/oracle/make-hc-flow-cases.sh`).
#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};

use rgatk_common::cancel::CancelFlag;
use rgatk_common::threads::Threads;
use rgatk_hc::call_region::AnnotationOptions;
use rgatk_hc::flow::FlowConfig;
use rgatk_hc::run::Tuning;
use rgatk_hc::HcRunConfig;

use super::vcfcases::root;
// re-exported for the flow tests (unused in the other test binaries, which include `common`)
#[allow(unused_imports)]
pub use super::vcfcases::{first_difference, records};

/// One row of `flow_cases.tsv`.
pub struct FlowCase {
    pub name: String,
    /// `tests/fixtures/hc/flow/<fixture>.sam`, built into `tests/golden/hc/inputs/<fixture>.*`.
    pub fixture: String,
    /// Relative to `tests/fixtures/hc/`.
    pub reference: String,
    /// `bam` or `cram`.
    pub input: String,
    pub ploidy: usize,
    /// `ok`, `fail:<GATK text>` or `gatk-crash:<GATK text>` (GATK fails; rgatk is expected to
    /// run: the ploidy-1 rule).
    pub expect: String,
    /// Everything after `--sample-ploidy`, `--flow-mode ADVANCED` included.
    pub args: Vec<String>,
}

impl FlowCase {
    /// The GATK text of a `fail:` or `gatk-crash:` row.
    pub fn failure_text(&self) -> Option<&str> {
        self.expect
            .strip_prefix("fail:")
            .or_else(|| self.expect.strip_prefix("gatk-crash:"))
    }

    /// The value given to `--<long>` in `args`, if any.
    pub fn arg(&self, long: &str) -> Option<&str> {
        self.args
            .windows(2)
            .find(|w| w[0] == long)
            .map(|w| w[1].as_str())
    }
}

pub fn flow_cases() -> Vec<FlowCase> {
    let path = root().join("tests/fixtures/hc/flow_cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "flow_cases.tsv row: {l}");
            FlowCase {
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

pub fn flow_case(name: &str) -> FlowCase {
    flow_cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no flow case {name}"))
}

/// `tests/golden/hc/flow/<name>.<ext>` (`exit`, `vcf`, `igv`, `state` or `error`).
pub fn flow_golden(name: &str, ext: &str) -> Vec<u8> {
    let path = root().join(format!("tests/golden/hc/flow/{name}.{ext}"));
    fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// GATK's exit status for the case `name`.
pub fn flow_exit(name: &str) -> i32 {
    String::from_utf8(flow_golden(name, "exit"))
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

/// The reads file of `case`.
pub fn flow_input(case: &FlowCase) -> PathBuf {
    let inputs = root().join("tests/golden/hc/inputs");
    match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        other => panic!("{}: unknown input kind {other}", case.name),
    }
}

/// `case` as `rgatk HaplotypeCaller` runs it (its row's flow configuration, `-L` and ploidy),
/// writing `<dir>/<case>.<ext>` (`ext` `vcf`, or `vcf.gz` for BGZF with a `.tbi`) on `threads`
/// threads, with no `##GATKCommandLine` line (GATK's goldens have none).
pub fn flow_run_config(case: &FlowCase, dir: &Path, ext: &str, threads: usize) -> HcRunConfig {
    HcRunConfig {
        reference: root().join("tests/fixtures/hc").join(&case.reference),
        input: flow_input(case),
        read_index: None,
        intervals: intervals_of(&case.args),
        ploidy: case.ploidy,
        output: dir.join(format!("{}.{ext}", case.name)),
        create_index: true,
        annotations: AnnotationOptions::default(),
        command_line: String::new(),
        add_output_vcf_command_line: true,
        threads: Threads::new(threads).unwrap(),
        cancel: CancelFlag::new(),
        gvcf: None,
        tuning: Tuning::default(),
        flow: Some(flow_config_of(&case.args)),
    }
}

/// The `-L` / `--intervals` values of `args`; a file under `tests/` is made absolute.
pub fn intervals_of(args: &[String]) -> Vec<String> {
    args.windows(2)
        .filter(|w| w[0] == "-L" || w[0] == "--intervals")
        .map(|w| {
            if w[1].starts_with("tests/") {
                root().join(&w[1]).to_string_lossy().into_owned()
            } else {
                w[1].clone()
            }
        })
        .collect()
}

/// The flow configuration of a row's `args`: [`FlowConfig::ADVANCED`] with each mode option the
/// row gives set to its value, as `rgatk HaplotypeCaller`'s `config()` resolves it (a value given
/// wins over the mode's). Hidden mode options are given only at the mode's values, so they
/// change nothing; any other argument is ignored.
pub fn flow_config_of(args: &[String]) -> FlowConfig {
    fn flag(args: &[String], i: usize) -> (bool, usize) {
        match args.get(i + 1).map(String::as_str) {
            Some("true") => (true, 2),
            Some("false") => (false, 2),
            _ => (true, 1),
        }
    }
    let value = |i: usize| -> &str {
        args.get(i + 1)
            .unwrap_or_else(|| panic!("{}: no value", args[i]))
    };
    let quality = |i: usize| -> u8 {
        value(i)
            .parse()
            .unwrap_or_else(|e| panic!("{}: {e}", args[i]))
    };
    let mut c = FlowConfig::ADVANCED;
    let mut i = 0;
    while i < args.len() {
        let name = args[i].trim_start_matches('-');
        let step = match name {
            "minimum-mapping-quality" => {
                c.min_mapping_quality = quality(i);
                2
            }
            "mapping-quality-threshold-for-genotyping" => {
                c.genotyping_mapping_quality = quality(i);
                2
            }
            "min-base-quality-score" | "mbq" => {
                c.min_base_quality = quality(i);
                2
            }
            "pruning-lod-threshold" => {
                c.pruning_lod_threshold = value(i)
                    .parse()
                    .unwrap_or_else(|e| panic!("{}: {e}", args[i]));
                2
            }
            "adaptive-pruning" => {
                let (v, n) = flag(args, i);
                c.adaptive_pruning = v;
                n
            }
            "enable-dynamic-read-disqualification-for-genotyping" => {
                let (v, n) = flag(args, i);
                c.dynamic_disqualification = v;
                n
            }
            "apply-frd" => {
                let (v, n) = flag(args, i);
                c.apply_frd = v;
                n
            }
            "flow-filter-alleles" => {
                let (v, n) = flag(args, i);
                c.filter_alleles = v;
                n
            }
            _ => 1,
        };
        i += step;
    }
    c
}

/// The head of the block flow mode's allele filtering writes to `--debug-assembly-region-state`
/// after the likelihoods (`AlleleFiltering.filterAlleles`): `"\nThere were " + n + "
/// haplotypes found after subsetting by alleles. Here they are:\n"`, then the `n` haplotypes,
/// one per line.
const FILTER_BLOCK_HEAD: &str = "\nThere were ";
const FILTER_BLOCK_TAIL: &str = " haplotypes found after subsetting by alleles. Here they are:\n";

/// GATK's `--debug-assembly-region-state` without its allele-filtering blocks: what GATK writes
/// up to and including assembly (each region's reads, then its assembled haplotypes), which is
/// what `rgatk-hc-regions` writes before plan 3c-1b. Returns it and the number of blocks
/// removed. Panics on a block cut short.
pub fn assembly_state(state: &[u8]) -> (Vec<u8>, usize) {
    let text = std::str::from_utf8(state).expect("state text is ASCII");
    let mut out = String::with_capacity(text.len());
    let mut blocks = 0;
    let mut rest = text;
    while let Some(at) = rest.find(FILTER_BLOCK_HEAD) {
        let after = &rest[at + FILTER_BLOCK_HEAD.len()..];
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        if digits == 0 || !after[digits..].starts_with(FILTER_BLOCK_TAIL) {
            // another "There were" line (assembly's own): keep it
            out.push_str(&rest[..at + FILTER_BLOCK_HEAD.len()]);
            rest = after;
            continue;
        }
        let n: usize = after[..digits].parse().unwrap();
        out.push_str(&rest[..at]);
        let mut body = &after[digits + FILTER_BLOCK_TAIL.len()..];
        for _ in 0..n {
            let end = body.find('\n').expect("a filtered haplotype line");
            body = &body[end + 1..];
        }
        blocks += 1;
        rest = body;
    }
    out.push_str(rest);
    (out.into_bytes(), blocks)
}
