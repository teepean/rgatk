//! The GenotypeGVCFs cases (GATK goldens in `tests/golden/ggvcf/`, written by
//! `scripts/oracle/make-ggvcf-cases.sh`): the rows of `tests/fixtures/ggvcf/cases.tsv`, then the
//! plan-6 cases, derived from every `ok` row of `tests/fixtures/hc/gvcf_cases.tsv` as `hc.<case>`
//! with GATK's GVCF golden `tests/golden/hc/gvcf/<case>.g.vcf` as the (plain, unindexed) input,
//! then the flow cases (plan 3c-2), derived from every `ok`/`ok+note` row of
//! `tests/fixtures/hc/flow_cases.tsv` whose args hold `-ERC GVCF` as `flow.<case>` with GATK's
//! flow gVCF `tests/golden/hc/flow/<case>.g.vcf` as the input (the non-flow `.normal` twins
//! included, as `flow.<case>.normal`).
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

/// Every case: the rows of `cases.tsv`, then the derived `hc.*` and `flow.*` cases.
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
    let path = root().join("tests/fixtures/hc/flow_cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    for l in text
        .lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
    {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f.len(), 7, "flow_cases.tsv row: {l}");
        let gvcf = format!(" {} ", f[6]).contains(" -ERC GVCF ");
        if !gvcf || !matches!(f[5], "ok" | "ok+note") {
            continue;
        }
        cases.push(GgvcfCase {
            name: format!("flow.{}", f[0]),
            input: root().join(format!("tests/golden/hc/flow/{}.g.vcf", f[0])),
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

/// The run configuration of `case` on `threads` threads with `tuning`, writing `output`, with an
/// empty command line (so no `##GATKCommandLine=<ID=GenotypeGVCFs,…>` line, as the goldens have
/// none). A copied reference goes into `ref_dir`. The case's only GATK argument,
/// `--add-output-vcf-command-line false`, is honoured; any other fails the test.
pub fn ggvcf_config(
    case: &GgvcfCase,
    ref_dir: &Path,
    output: PathBuf,
    threads: usize,
    tuning: rgatk_hc::ggvcf::GgvcfTuning,
) -> rgatk_hc::ggvcf::GgvcfRunConfig {
    let add_output_vcf_command_line = match case.args.as_slice() {
        [] => true,
        [a, v] if a == "--add-output-vcf-command-line" && v == "false" => false,
        other => panic!("{}: unsupported arguments {other:?}", case.name),
    };
    rgatk_hc::ggvcf::GgvcfRunConfig {
        reference: reference_for(case, ref_dir),
        variant: case.input.clone(),
        output,
        create_index: true,
        command_line: String::new(),
        add_output_vcf_command_line,
        threads: rgatk_common::threads::Threads::new(threads).unwrap(),
        cancel: rgatk_common::cancel::CancelFlag::new(),
        tuning,
    }
}

/// The file names in `dir`, sorted.
pub fn dir_names(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// Runs every case at each of `threads` with `tuning`, writing plain VCF:
/// - an `ok` case's output equals GATK's `<case>.vcf` byte for byte (header and records; the
///   golden has no GenotypeGVCFs command line, and the run writes none);
/// - a `fail:` case's error contains GATK's text, and the output directory is left empty: no
///   `-O` file, no `.tbi`, no temporary file.
///
/// Returns the golden records checked, summed over the cases, for one thread count.
pub fn check_ggvcf_cases(threads: &[usize], tuning: rgatk_hc::ggvcf::GgvcfTuning) -> usize {
    check_ggvcf_cases_with(threads, tuning, None)
}

/// A hook run on the worker before each chunk of records ([`rgatk_hc::ggvcf::run_genotype_gvcfs_with_hook`]).
pub type ChunkHook<'a> = dyn Fn(u64) -> Result<(), rgatk_hc::HcError> + Sync + 'a;

/// [`check_ggvcf_cases`], every run with `hook` when one is given.
pub fn check_ggvcf_cases_with(
    threads: &[usize],
    tuning: rgatk_hc::ggvcf::GgvcfTuning,
    hook: Option<&ChunkHook<'_>>,
) -> usize {
    let mut total = 0;
    for case in ggvcf_cases() {
        let dir = tempfile::tempdir().unwrap();
        let out_dir = dir.path().join("out");
        fs::create_dir(&out_dir).unwrap();
        for &n in threads {
            let output = out_dir.join(format!("{}.t{n}.vcf", case.name));
            let config = ggvcf_config(&case, &dir.path().join("ref"), output.clone(), n, tuning);
            let ran = match hook {
                None => rgatk_hc::ggvcf::run_genotype_gvcfs(&config),
                Some(hook) => rgatk_hc::ggvcf::run_genotype_gvcfs_with_hook(&config, hook),
            };
            match case.expect.strip_prefix("fail:") {
                None => {
                    let summary =
                        ran.unwrap_or_else(|e| panic!("{} at {n} threads: {e}", case.name));
                    let got = fs::read(&output).unwrap();
                    let want = ggvcf_golden(&case.name, "vcf");
                    if got != want {
                        let (g, w) = (
                            String::from_utf8_lossy(&got),
                            String::from_utf8_lossy(&want),
                        );
                        let at = g.lines().zip(w.lines()).position(|(a, b)| a != b);
                        panic!(
                            "{} at {n} threads differs from GATK's at line {at:?}:\n got {:?}\nwant {:?}",
                            case.name,
                            at.and_then(|i| g.lines().nth(i)),
                            at.and_then(|i| w.lines().nth(i)),
                        );
                    }
                    let n_records = records(&want).len();
                    assert_eq!(summary.records_written, n_records, "{}", case.name);
                    if n == threads[0] {
                        total += n_records;
                    }
                }
                Some(text) => {
                    let e = match ran {
                        Ok(_) => panic!("{} at {n} threads: no error", case.name),
                        Err(e) => e.to_string(),
                    };
                    assert!(
                        e.contains(text),
                        "{} at {n} threads: {e:?} lacks {text:?}",
                        case.name
                    );
                    assert_eq!(
                        dir_names(&out_dir),
                        Vec::<String>::new(),
                        "{} at {n} threads: files left behind",
                        case.name
                    );
                }
            }
        }
    }
    total
}
