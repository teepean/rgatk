//! Runs the `rgatk` binary on every golden fixture × argset and compares the output BAM and
//! metrics with GATK 4.6.2.0's (tests/golden/markdup).
use std::path::{Path, PathBuf};
use std::process::Command;

use rgatk_compare::metrics::diff_metrics;
use rgatk_compare::{diff_bams_with, BamDiffOptions};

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
        &BamDiffOptions { strict_tags: true },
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

/// Every record of a BAM as its raw decompressed block: `block_size` followed by the record bytes.
fn raw_blocks(path: &Path) -> Vec<Vec<u8>> {
    use std::io::Read;
    let mut r = noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap());
    let mut all = Vec::new();
    r.read_to_end(&mut all).unwrap();
    let u32_at = |p: usize| u32::from_le_bytes(all[p..p + 4].try_into().unwrap()) as usize;
    assert_eq!(&all[..4], b"BAM\x01", "{}", path.display());
    let mut p = 8 + u32_at(4); // magic, l_text, text
    let n_ref = u32_at(p);
    p += 4;
    for _ in 0..n_ref {
        p += 4 + u32_at(p) + 4; // l_name, name, l_ref
    }
    let mut blocks = Vec::new();
    while p < all.len() {
        let n = 4 + u32_at(p);
        blocks.push(all[p..p + n].to_vec());
        p += n;
    }
    blocks
}

/// The first record whose raw block differs (index, name and first differing byte offset).
fn first_block_difference(expected: &Path, actual: &Path) -> Option<String> {
    let (e, a) = (raw_blocks(expected), raw_blocks(actual));
    if e.len() != a.len() {
        return Some(format!("record count {} vs {}", e.len(), a.len()));
    }
    for (i, (x, y)) in e.iter().zip(&a).enumerate() {
        if x != y {
            let off = x
                .iter()
                .zip(y)
                .position(|(p, q)| p != q)
                .unwrap_or(x.len().min(y.len()));
            let name_len = x[12] as usize;
            let name = String::from_utf8_lossy(&x[36..36 + name_len.saturating_sub(1)]);
            return Some(format!(
                "record {i} ({name}) differs at byte {off} of {}/{} (expected {:02x?}, actual {:02x?})",
                x.len(),
                y.len(),
                x.get(off..(off + 8).min(x.len())),
                y.get(off..(off + 8).min(y.len()))
            ));
        }
    }
    None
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
