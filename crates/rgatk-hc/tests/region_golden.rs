//! Assembly regions against GATK 4.6.2.0 HaplotypeCaller goldens.
//!
//! Every row of `tests/fixtures/hc/cases.tsv` was run through GATK by
//! `scripts/oracle/make-hc-region-cases.sh` on the committed inputs of `tests/golden/hc/inputs/`
//! (BAM + BAI, CRAM + CRAI, a BAM without index). Each case here runs the same flow as
//! `rgatk-hc-regions` on exactly those files and requires the `--assembly-region-out` file to be
//! byte-identical to GATK's `<case>.igv` and the region reads rows to equal GATK's DEBUG lines
//! (`<case>.regions.tsv`). A case GATK failed (`<case>.exit` non-zero) must fail in rgatk too,
//! with an error containing the text of the case's `fail:<text>` column.

mod common;

use std::fs;
use std::path::{Path, PathBuf};

use common::chunked::{regions_on_threads, Held, CHUNKINGS};

use rgatk_common::reference;
use rgatk_hc::par::RngMode;
use rgatk_hc::region_out::{write_igv_header, write_igv_rows, write_reads_row};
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
    let path = root().join("tests/fixtures/hc/cases.tsv");
    let text = fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    text.lines()
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            assert_eq!(f.len(), 7, "cases.tsv row: {l}");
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

/// `rgatk-hc-regions`' flow: (IGV file, region reads rows, downsampled alignment starts).
fn run_case(case: &Case) -> Result<(Vec<u8>, Vec<u8>, usize), HcError> {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        "bam-noindex" => inputs.join(format!("{}.noindex.bam", case.fixture)),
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
    let mut igv = Vec::new();
    let mut rows = Vec::new();
    write_igv_header(&mut igv).unwrap();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let stats = find_regions(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        &mut rng,
        &mut |region, _| {
            let name = &names[region.span.contig];
            write_igv_rows(&mut igv, &region, name).unwrap();
            write_reads_row(&mut rows, &region, name).unwrap();
            Ok(())
        },
    )?;
    Ok((igv, rows, stats.downsample_events.len()))
}

fn golden(name: &str, ext: &str) -> Vec<u8> {
    let path = root().join(format!("tests/golden/hc/regions/{name}.{ext}"));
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
fn regions_match_gatk_goldens() {
    let cases = cases();
    assert!(cases.len() >= 38, "cases.tsv has {} cases", cases.len());
    let mut failures = Vec::new();
    let mut downsampled = Vec::new();
    for case in &cases {
        let exit: i32 = String::from_utf8(golden(&case.name, "exit"))
            .unwrap()
            .trim()
            .parse()
            .unwrap();
        let result = run_case(case);
        match (exit, case.expect.strip_prefix("fail:"), result) {
            (0, None, Ok((igv, rows, events))) => {
                if events > 0 {
                    downsampled.push(format!("{}:{events}", case.name));
                }
                let (g_igv, g_rows) =
                    (golden(&case.name, "igv"), golden(&case.name, "regions.tsv"));
                if igv != g_igv {
                    failures.push(format!(
                        "{}: .igv differs at {}",
                        case.name,
                        first_difference(&g_igv, &igv)
                    ));
                }
                if rows != g_rows {
                    failures.push(format!(
                        "{}: region reads differ at {}",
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
    // The goldens exercise the positional downsampler (> 50 reads at one start, before any
    // variant, so GATK's draws are not moved by calling): downsample.sam at chr1:1001, dense.sam
    // at chr1:500 and chr1:800, synthetic.sam at chr1:200.
    for want in [
        "downsample.p2:1",
        "dense.p2:2",
        "synthetic.p2:1",
        "synthetic.cram:1",
    ] {
        assert!(
            downsampled.iter().any(|d| d == want),
            "{want} not in {downsampled:?}"
        );
    }
}

/// The CRAM golden of `reads` must exercise the query path's CRAM decoding: `SEQ *`, `QUAL *`,
/// placed unmapped reads and multi-reference slices.
#[test]
fn reads_cram_golden_input_covers_the_cram_cases() {
    let sam = fs::read_to_string(root().join("tests/fixtures/hc/reads.sam")).unwrap();
    let records: Vec<Vec<&str>> = sam
        .lines()
        .filter(|l| !l.starts_with('@'))
        .map(|l| l.split('\t').collect())
        .collect();
    assert!(records.iter().any(|f| f[9] == "*"), "SEQ *");
    assert!(
        records.iter().any(|f| f[10] == "*" && f[9] != "*"),
        "QUAL *"
    );
    assert!(
        records
            .iter()
            .any(|f| f[1].parse::<u16>().unwrap() & 4 != 0 && f[2] != "*"),
        "placed unmapped read"
    );
    let cram = fs::read(root().join("tests/golden/hc/inputs/reads.cram")).unwrap();
    assert_eq!(&cram[..6], b"CRAM\x03\x00", "CRAM 3.0");
    // samtools writes one .crai line per reference of a multi-reference slice: two references
    // at the same container offset and slice landmark prove one.
    let crai = noodles::cram::crai::fs::read(root().join("tests/golden/hc/inputs/reads.cram.crai"))
        .unwrap();
    let shared = crai.iter().any(|a| {
        crai.iter().any(|b| {
            a.reference_sequence_id() != b.reference_sequence_id()
                && a.offset() == b.offset()
                && a.landmark() == b.landmark()
        })
    });
    assert!(shared, "no multi-reference slice in reads.cram: {crai:?}");
}

/// [`run_case`] with the chunked reader on `workers` worker threads at `chunking` (GVCF mode's
/// generator: the reader's draws never wait), the rows written by the ordered stage.
fn run_case_on_threads(
    case: &Case,
    workers: usize,
    chunking: rgatk_hc::chunked::Chunking,
) -> Result<(Vec<u8>, Vec<u8>, usize), HcError> {
    let inputs = root().join("tests/golden/hc/inputs");
    let input = match case.input.as_str() {
        "bam" => inputs.join(format!("{}.bam", case.fixture)),
        "cram" => inputs.join(format!("{}.cram", case.fixture)),
        "bam-noindex" => inputs.join(format!("{}.noindex.bam", case.fixture)),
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
    let mut igv = Vec::new();
    let mut rows = Vec::new();
    write_igv_header(&mut igv).unwrap();
    let (stats, _, _) = regions_on_threads(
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
            let region = region.0;
            let name = &names[region.span.contig];
            write_igv_rows(&mut igv, &region, name).unwrap();
            write_reads_row(&mut rows, &region, name).unwrap();
            Ok(())
        },
    )?;
    Ok((igv, rows, stats.downsample_events.len()))
}

/// The goldens through the chunked reader on threads, at every chunking.
#[test]
fn regions_match_gatk_goldens_on_threads() {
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
                    (0, None, Ok((igv, rows, _))) => {
                        let (g_igv, g_rows) =
                            (golden(&case.name, "igv"), golden(&case.name, "regions.tsv"));
                        if igv != g_igv {
                            failures.push(format!(
                                "{what}: .igv differs at {}",
                                first_difference(&g_igv, &igv)
                            ));
                        }
                        if rows != g_rows {
                            failures.push(format!(
                                "{what}: region reads differ at {}",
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
