//! The GenotypeGVCFs cases (GATK goldens in `tests/golden/ggvcf/`, written by
//! `scripts/oracle/make-ggvcf-cases.sh`): the rows of `tests/fixtures/ggvcf/cases.tsv`, then the
//! plan-6 cases, derived from every `ok` row of `tests/fixtures/hc/gvcf_cases.tsv` as `hc.<case>`
//! with GATK's GVCF golden `tests/golden/hc/gvcf/<case>.g.vcf` as the (plain, unindexed) input.
#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

pub struct GgvcfCase {
    pub name: String,
    /// The `-V` file.
    pub input: PathBuf,
    /// As in `cases.tsv`: relative to `tests/fixtures/`, or `nodict:<ref>` / `nofai:<ref>`.
    pub reference: String,
    /// `ok`, or `fail:<text of GATK's message>`.
    pub expect: String,
    pub args: Vec<String>,
}

/// The `-V` path of an input spec of `cases.tsv`.
fn input_path(spec: &str) -> PathBuf {
    let inputs = root().join("tests/golden/ggvcf/inputs");
    if let Some(fx) = spec.strip_prefix("bgzf:") {
        inputs.join(format!("{fx}.g.vcf.gz"))
    } else if let Some(fx) = spec.strip_prefix("bgzf-noindex:") {
        inputs.join(format!("{fx}.noindex.g.vcf.gz"))
    } else if let Some(p) = spec.strip_prefix("plain:") {
        root().join(p)
    } else {
        panic!("cases.tsv: unknown input kind {spec}")
    }
}

/// Every case: the rows of `cases.tsv`, then the derived `hc.*` cases.
pub fn ggvcf_cases() -> Vec<GgvcfCase> {
    let path = root().join("tests/fixtures/ggvcf/cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut cases: Vec<GgvcfCase> = text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 5, "cases.tsv row: {l}");
            GgvcfCase {
                name: f[0].to_string(),
                input: input_path(f[1]),
                reference: f[2].to_string(),
                expect: f[3].to_string(),
                args: if f[4] == "-" {
                    Vec::new()
                } else {
                    f[4].split(' ').map(str::to_string).collect()
                },
            }
        })
        .collect();
    let path = root().join("tests/fixtures/hc/gvcf_cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    for l in text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
    {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f.len(), 7, "gvcf_cases.tsv row: {l}");
        if f[5] != "ok" {
            continue;
        }
        cases.push(GgvcfCase {
            name: format!("hc.{}", f[0]),
            input: root().join(format!("tests/golden/hc/gvcf/{}.g.vcf", f[0])),
            reference: format!("hc/{}", f[2]),
            expect: "ok".to_string(),
            args: Vec::new(),
        });
    }
    cases
}

pub fn ggvcf_case(name: &str) -> GgvcfCase {
    ggvcf_cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no GenotypeGVCFs case {name}"))
}

/// `tests/golden/ggvcf/<name>.<ext>`.
pub fn ggvcf_golden(name: &str, ext: &str) -> Vec<u8> {
    let path = root().join(format!("tests/golden/ggvcf/{name}.{ext}"));
    fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// Whether GATK left a `<name>.vcf` golden.
pub fn has_ggvcf_golden(name: &str, ext: &str) -> bool {
    root()
        .join(format!("tests/golden/ggvcf/{name}.{ext}"))
        .is_file()
}

/// GATK's exit status for `case`.
pub fn ggvcf_golden_exit(case: &GgvcfCase) -> i32 {
    String::from_utf8(ggvcf_golden(&case.name, "exit"))
        .unwrap()
        .trim()
        .parse()
        .unwrap()
}

/// The `-R` path of `case`. A `nodict:<ref>` / `nofai:<ref>` reference is copied into `dir`
/// without its `.dict` / `.fai` (as the oracle script does); `dir/<file name>` is returned.
pub fn reference_for(case: &GgvcfCase, dir: &Path) -> PathBuf {
    let fixtures = root().join("tests/fixtures");
    let (src, keep) = if let Some(r) = case.reference.strip_prefix("nodict:") {
        let src = fixtures.join(r);
        let fai = PathBuf::from(format!("{}.fai", src.display()));
        (src, fai)
    } else if let Some(r) = case.reference.strip_prefix("nofai:") {
        let src = fixtures.join(r);
        let dict = src.with_extension("dict");
        (src, dict)
    } else {
        return fixtures.join(&case.reference);
    };
    fs::create_dir_all(dir).unwrap();
    let copy = dir.join(src.file_name().unwrap());
    fs::copy(&src, &copy).unwrap_or_else(|e| panic!("{}: {e}", src.display()));
    fs::copy(&keep, dir.join(keep.file_name().unwrap()))
        .unwrap_or_else(|e| panic!("{}: {e}", keep.display()));
    copy
}

/// The record lines of a VCF.
pub fn records(vcf: &[u8]) -> Vec<&str> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect()
}
