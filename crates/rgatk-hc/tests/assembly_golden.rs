//! Local assembly against GATK 4.6.2.0 HaplotypeCaller goldens.
//!
//! Every row of `tests/fixtures/hc/assembly_cases.tsv` was run through GATK by
//! `scripts/oracle/make-hc-assembly-cases.sh` with `--debug-assembly-region-state <case>.state
//! -bamout <bam> --bam-writer-type ALL_POSSIBLE_HAPLOTYPES` on the committed inputs of
//! `tests/golden/hc/inputs/`. Each case here runs the flow of `rgatk-hc-regions
//! --debug-assembly-region-state --haplotypes-out` on exactly those files and requires the state
//! file to be byte-identical to GATK's `<case>.state` and the haplotype rows to equal the
//! bamout's `ArtificialHaplotypeRG` records (`<case>.haplotypes.tsv`).

mod common;

use std::fs;
use std::path::{Path, PathBuf};

use common::chunked::{regions_on_threads, Held, CHUNKINGS};

use rgatk_common::reference;
use rgatk_hc::assembly_out::{AssemblyStats, AssemblyWriter};
use rgatk_hc::par::RngMode;
use rgatk_hc::{
    find_regions, parse_intervals, whole_contigs_in_reads_order, HcError, ReadSource, ReaderHooks,
};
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
    let path = root().join("tests/fixtures/hc/assembly_cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "assembly_cases.tsv row: {l}");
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

/// The `-L` values of `args`; a file value (relative to the repository root) made absolute.
fn interval_args(args: &[String]) -> Vec<String> {
    assert!(args.len().is_multiple_of(2), "args: {args:?}");
    args.chunks(2)
        .map(|pair| {
            assert_eq!(pair[0], "-L", "args: {args:?}");
            if pair[1].starts_with("tests/") {
                root().join(&pair[1]).to_string_lossy().into_owned()
            } else {
                pair[1].clone()
            }
        })
        .collect()
}

/// `rgatk-hc-regions`' assembly flow: (state file, haplotype rows, statistics).
fn run_case(case: &Case) -> Result<(Vec<u8>, Vec<u8>, AssemblyStats), HcError> {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        other => panic!("{}: unknown input kind {other}", case.name),
    };
    let reference = reference::open(&root().join("tests/fixtures/hc").join(&case.reference))?;
    let mut source = ReadSource::open(&input, None, &reference)?;
    let intervals = if case.args.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference)?
    } else {
        parse_intervals(&interval_args(&case.args), &reference.dictionary())?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut state = Vec::new();
    let mut rows = Vec::new();
    let mut writer = AssemblyWriter::new(Some(&mut state), Some(&mut rows));
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    find_regions(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        &mut rng,
        &mut |region, _| writer.region(&region, &header, &names[region.span.contig]),
    )?;
    let stats = writer.stats().clone();
    drop(writer);
    Ok((state, rows, stats))
}

fn golden(name: &str, ext: &str) -> Vec<u8> {
    let path = root().join(format!("tests/golden/hc/assembly/{name}.{ext}"));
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

#[test]
fn assembly_matches_gatk_goldens() {
    let cases = cases();
    assert!(
        cases.len() >= 24,
        "assembly_cases.tsv has {} cases",
        cases.len()
    );
    let mut failures = Vec::new();
    let mut total = AssemblyStats::default();
    for case in &cases {
        let exit: i32 = String::from_utf8(golden(&case.name, "exit"))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        match (exit, case.expect.strip_prefix("fail:"), run_case(case)) {
            (0, None, Ok((state, rows, stats))) => {
                total.add(&stats);
                let (g_state, g_rows) = (
                    golden(&case.name, "state"),
                    golden(&case.name, "haplotypes.tsv"),
                );
                if state != g_state {
                    failures.push(format!(
                        "{}: .state differs at {}",
                        case.name,
                        first_difference(&g_state, &state)
                    ));
                }
                if rows != g_rows {
                    failures.push(format!(
                        "{}: haplotype rows differ at {}",
                        case.name,
                        first_difference(&g_rows, &rows)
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
    // The goldens exercise k-mer escalation past 25, regions assembling to the reference alone,
    // regions whose events all lie outside the active span (no variation after trimming) and
    // regions reaching genotyping.
    assert!(total.escalated > 0, "{total:?}");
    assert!(total.reference_only > 0, "{total:?}");
    assert!(total.no_variation > total.reference_only, "{total:?}");
    assert!(total.genotyped > 0, "{total:?}");
}

/// [`run_case`] with the chunked reader on `workers` worker threads at `chunking` (GVCF mode's
/// generator: the reader's draws never wait), the assembly run by the ordered stage.
fn run_case_on_threads(
    case: &Case,
    workers: usize,
    chunking: rgatk_hc::chunked::Chunking,
) -> Result<(Vec<u8>, Vec<u8>), HcError> {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        other => panic!("{}: unknown input kind {other}", case.name),
    };
    let reference = reference::open(&root().join("tests/fixtures/hc").join(&case.reference))?;
    let mut source = ReadSource::open(&input, None, &reference)?;
    let intervals = if case.args.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference)?
    } else {
        parse_intervals(&interval_args(&case.args), &reference.dictionary())?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut state = Vec::new();
    let mut rows = Vec::new();
    let mut writer = AssemblyWriter::new(Some(&mut state), Some(&mut rows));
    regions_on_threads(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        workers,
        chunking,
        RngMode::ReaderOnly,
        &mut ReaderHooks::default(),
        |region| Ok(Held(region.clone())),
        |region, turn| {
            drop(turn);
            writer.region(&region.0, &header, &names[region.0.span.contig])
        },
    )?;
    drop(writer);
    Ok((state, rows))
}

/// The goldens through the chunked reader on threads, at every chunking.
#[test]
fn assembly_matches_gatk_goldens_on_threads() {
    let cases = cases();
    let mut failures = Vec::new();
    for case in &cases {
        let exit: i32 = String::from_utf8(golden(&case.name, "exit"))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        for workers in [1, 2, 3, 8] {
            for (chunking_name, chunking) in CHUNKINGS {
                let what = format!("{} ({workers} workers, {chunking_name})", case.name);
                match (
                    exit,
                    case.expect.strip_prefix("fail:"),
                    run_case_on_threads(case, workers, chunking),
                ) {
                    (0, None, Ok((state, rows))) => {
                        let (g_state, g_rows) = (
                            golden(&case.name, "state"),
                            golden(&case.name, "haplotypes.tsv"),
                        );
                        if state != g_state {
                            failures.push(format!(
                                "{what}: .state differs at {}",
                                first_difference(&g_state, &state)
                            ));
                        }
                        if rows != g_rows {
                            failures.push(format!(
                                "{what}: haplotype rows differ at {}",
                                first_difference(&g_rows, &rows)
                            ));
                        }
                    }
                    (e, Some(text), Err(err)) if e != 0 => {
                        let msg = err.to_string();
                        if !msg.contains(text) {
                            failures.push(format!(
                                "{what}: rgatk error {msg:?} does not contain {text:?}"
                            ));
                        }
                    }
                    (e, expect, Ok(_)) => failures.push(format!(
                        "{what}: GATK exit {e} (expect {expect:?}), rgatk succeeded"
                    )),
                    (e, expect, Err(err)) => failures.push(format!(
                        "{what}: GATK exit {e} (expect {expect:?}), rgatk failed: {err}"
                    )),
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
