//! HaplotypeCaller VCF output against GATK 4.6.2.0 goldens.
//!
//! Every row of `tests/fixtures/hc/vcf_cases.tsv` was run through GATK by
//! `scripts/oracle/make-hc-vcf-cases.sh` (`-O <case>.vcf`, default annotations) on the committed
//! inputs of `tests/golden/hc/inputs/`; `tests/golden/hc/vcf/<case>.vcf` is GATK's VCF without
//! its `##GATKCommandLine` line. Each case here runs the flow of `rgatk-hc-regions -O` (one
//! `JavaRandom` shared by the downsampler and the QD fix-up, regions in traversal order) on
//! exactly those files and requires the VCF to be byte-identical to the golden.

use std::fs;
use std::path::{Path, PathBuf};

use rgatk_common::reference;
use rgatk_hc::call_region::{AnnotationOptions, VcfCaller};
use rgatk_hc::{find_regions, parse_intervals, whole_contigs_in_reads_order, HcError, ReadSource};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

struct Case {
    name: String,
    fixture: String,
    reference: String,
    input: String,
    ploidy: usize,
    expect: String,
    args: Vec<String>,
}

fn cases() -> Vec<Case> {
    let path = root().join("tests/fixtures/hc/vcf_cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "vcf_cases.tsv row: {l}");
            Case {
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

/// The `-L` values of `args` (a file value, relative to the repository root, made absolute) and
/// the annotation options (`-AX QualByDepth`).
fn parse_args(args: &[String]) -> (Vec<String>, AnnotationOptions) {
    assert!(args.len().is_multiple_of(2), "args: {args:?}");
    let mut intervals = Vec::new();
    let mut options = AnnotationOptions::default();
    for pair in args.chunks(2) {
        match (pair[0].as_str(), pair[1].as_str()) {
            ("-L", v) if v.starts_with("tests/") => {
                intervals.push(root().join(v).to_string_lossy().into_owned())
            }
            ("-L", v) => intervals.push(v.to_string()),
            ("-AX", "QualByDepth") => options.exclude_qual_by_depth = true,
            _ => panic!("args: {args:?}"),
        }
    }
    (intervals, options)
}

/// `rgatk-hc-regions -O <dir>/out.vcf`: the VCF's bytes.
fn run_case(case: &Case, dir: &Path) -> Result<Vec<u8>, HcError> {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        other => panic!("{}: unknown input kind {other}", case.name),
    };
    let reference = reference::open(&root().join("tests/fixtures/hc").join(&case.reference))?;
    let mut source = ReadSource::open(&input, None, &reference)?;
    let (interval_args, options) = parse_args(&case.args);
    let intervals = if interval_args.is_empty() {
        whole_contigs_in_reads_order(&source, &reference)?
    } else {
        parse_intervals(&interval_args, &reference.dictionary())?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let out = dir.join(format!("{}.vcf", case.name));
    let mut vcf = VcfCaller::create(&out, source.header(), &names, case.ploidy, options, "")?;
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    find_regions(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        &mut rng,
        &mut |region, rng| vcf.region(&region, rng),
    )?;
    vcf.finish()?;
    Ok(fs::read(&out).unwrap())
}

fn golden(name: &str, ext: &str) -> Vec<u8> {
    let path = root().join(format!("tests/golden/hc/vcf/{name}.{ext}"));
    fs::read(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

/// The first differing line of two outputs, for the failure message.
fn first_difference(gatk: &[u8], rgatk: &[u8]) -> String {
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

fn records(vcf: &[u8]) -> Vec<&str> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect()
}

/// A record line without its `QD=...;` INFO entry.
fn without_qd(record: &str) -> String {
    match record.find("QD=") {
        Some(i) => {
            let end = i + record[i..].find(';').map_or(record.len() - i, |j| j + 1);
            format!("{}{}", &record[..i], &record[end..])
        }
        None => record.to_string(),
    }
}

#[test]
fn vcf_matches_gatk_goldens() {
    let cases = cases();
    assert_eq!(cases.len(), 39, "vcf_cases.tsv");
    let dir = tempfile::tempdir().unwrap();
    let mut failures = Vec::new();
    let mut total_records = 0;
    for case in &cases {
        let exit: i32 = String::from_utf8(golden(&case.name, "exit"))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        match (
            exit,
            case.expect.strip_prefix("fail:"),
            run_case(case, dir.path()),
        ) {
            (0, None, Ok(vcf)) => {
                let g = golden(&case.name, "vcf");
                total_records += records(&g).len();
                if vcf != g {
                    failures.push(format!(
                        "{}: VCF differs at {}",
                        case.name,
                        first_difference(&g, &vcf)
                    ));
                }
            }
            (e, Some(text), Err(err)) if e != 0 => {
                let msg = err.to_string();
                if !msg.contains(text) {
                    failures.push(format!(
                        "{}: rgatk error {msg:?} does not contain {text:?}",
                        case.name
                    ));
                }
            }
            (e, expect, Ok(_)) => failures.push(format!(
                "{}: GATK exit {e} (expect {expect:?}), rgatk succeeded",
                case.name
            )),
            (e, expect, Err(err)) => failures.push(format!(
                "{}: GATK exit {e} (expect {expect:?}), rgatk failed: {err}",
                case.name
            )),
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert_eq!(total_records, 210, "golden records");
}

/// The QD fix-up records of a golden: hom-alt calls whose raw QD (QUAL / FORMAT DP, the
/// AD-restricted depth GATK divides by for a hom-alt call) is at least 35, and whose printed QD
/// is not that value but a draw `30 + 3 * nextGaussian()` (here within 4 sigma of 30).
fn fixed_up_qds(vcf: &[u8]) -> usize {
    let mut n = 0;
    for r in records(vcf) {
        let f: Vec<&str> = r.split('\t').collect();
        let sample: Vec<&str> = f[9].split(':').collect();
        if sample[0] != "1/1" && sample[0] != "1" {
            continue;
        }
        let qual: f64 = f[5].parse().unwrap();
        let dp: f64 = sample[2].parse().unwrap();
        let qd: f64 = f[7]
            .split(';')
            .find_map(|kv| kv.strip_prefix("QD="))
            .unwrap()
            .parse()
            .unwrap();
        let raw = qual / dp;
        assert!(raw >= 35.0, "hom-alt record without a fix-up: {r}");
        assert!((qd - raw).abs() > 0.01 && (qd - 30.0).abs() <= 12.0, "{r}");
        n += 1;
    }
    n
}

/// What the goldens cover (checked on GATK's files, so a fixture change that loses a feature
/// fails here): QD fix-up draws in several regions of one run, a kept `*` allele, multi-allelic
/// sites (one from 8 alternate alleles), haploid genotypes, MQ below 60, and the `-AX
/// QualByDepth` run.
#[test]
fn goldens_cover_the_designed_features() {
    let deep = golden("deep_qd.p2", "vcf");
    assert_eq!(fixed_up_qds(&deep), 5);
    assert_eq!(fixed_up_qds(&golden("handoff.p2", "vcf")), 1);
    let span = golden("spandel.p2", "vcf");
    let stars = records(&span)
        .iter()
        .filter(|r| r.split('\t').nth(4).unwrap().contains('*'))
        .count();
    assert_eq!(stars, 1);
    let multi = golden("multiallelic.p2", "vcf");
    let multi_sites = records(&multi)
        .iter()
        .filter(|r| r.split('\t').nth(4).unwrap().contains(','))
        .count();
    assert_eq!(multi_sites, 3);
    // every ploidy-1 case: haploid GTs only
    let mut haploid_records = 0;
    for case in cases().iter().filter(|c| c.ploidy == 1) {
        for r in records(&golden(&case.name, "vcf")) {
            let gt = r.split('\t').nth(9).unwrap().split(':').next().unwrap();
            assert!(!gt.contains('/') && !gt.contains('|'), "{}: {r}", case.name);
            haploid_records += 1;
        }
    }
    assert_eq!(haploid_records, 39);
    // -AX QualByDepth: no QD line or key, and without the fix-up draws the downsampler keeps
    // other reads at the deep_qd start of 70 reads (a record there differs)
    let noqd = golden("deep_qd.noqd", "vcf");
    let text = String::from_utf8_lossy(&noqd);
    assert!(!text.contains("ID=QD,") && !text.contains("QD="));
    let same = records(&noqd)
        .iter()
        .zip(records(&deep))
        .filter(|(n, d)| without_qd(d) == **n)
        .count();
    assert_eq!(records(&noqd).len(), records(&deep).len());
    assert_eq!(same, records(&deep).len() - 1);
    let mq = golden("mq.p2", "vcf");
    assert!(records(&mq).iter().any(|r| !r.contains("MQ=60.00")));
}
