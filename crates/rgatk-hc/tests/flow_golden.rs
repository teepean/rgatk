//! HaplotypeCaller `--flow-mode ADVANCED` goldens: GATK 4.6.2.0's answers on the synthetic Ultima
//! fixtures of `tests/fixtures/hc/flow/`.
//!
//! Every row of `tests/fixtures/hc/flow_cases.tsv` was run through GATK on the Mac by
//! `scripts/oracle/make-hc-flow-cases.sh`. `tests/golden/hc/flow/<case>.vcf` is GATK's VCF without
//! its `##GATKCommandLine` line; `.igv` and `.state` are its `--assembly-region-out` and
//! `--debug-assembly-region-state` files; `.error` is its error message.
//!
//! `flow_goldens_answer_recon` reads GATK's files only. It checks what the flow-mode recon
//! (`docs/superpowers/research/2026-12-11-flow-mode/`, R1-R3) predicted, and records where GATK
//! answered differently.
//!
//! `flow_gvcf_goldens_answer_recon` reads the `-ERC GVCF` rows' goldens (`<case>.g.vcf`, `.igv`;
//! plan 3c-2) only. It checks what R4 (`4-gvcf-flow.md` §4.8, T1-T16) predicted at the loci of
//! `tests/fixtures/hc/flow/gvcf_loci.tsv`, and records where GATK answered differently.
//!
//! `flow_matches_gatk_goldens` runs every VCF row through `run_haplotype_caller` at 1, 2, 3 and 8
//! threads, with the default likelihood split and with every region's likelihoods split into one
//! read per unit: an `ok` row's VCF is GATK's byte for byte, a `fail:` row fails with GATK's text
//! and leaves no output, and the `gatk-crash:` row (ploidy 1 with allele filtering, where GATK
//! stops) runs, the same at every thread count, with the ploidy-1 note in its header.

mod common;

use std::fs;

use common::flowcases::{
    active_regions, first_difference, flow_case, flow_cases, flow_config_of, flow_exit,
    flow_golden, flow_gvcf_cases, flow_gvcf_ok_cases, flow_run_config, gvcf_locus, records,
};
use rgatk_hc::flow::FlowConfig;
use rgatk_hc::gvcf::{gvcf_block_header_line, parse_partitions, DEFAULT_GQ_BANDS};
use rgatk_hc::read_likelihood_engine::LikelihoodSplit;
use rgatk_hc::run_haplotype_caller;

const XC_LINE: &str = "##INFO=<ID=XC,Number=1,Type=Integer,Description=\"Indicates longer hmer collapsing took place (this is a flow-based specific tag)\">";
/// The header lines GATK adds when `flow-filter-alleles` is effective (R3 §6.3; the flag is
/// written with `Number=0`).
const FILTER_LINES: [&str; 3] = [
    "##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description=\"Haplotypes detected by the assembly region before haplotype filtering is applied\">",
    "##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description=\"Haplotypes filtered out by the haplotype filtering code\">",
    "##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=0,Type=Flag,Description=\"Indicates a locus where false positive allele might be affecting a true positive allele\">",
];

fn header_lines(vcf: &[u8]) -> Vec<&str> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .take_while(|l| l.starts_with('#'))
        .collect()
}

/// The INFO entries of a record line.
fn info(record: &str) -> Vec<&str> {
    record.split('\t').nth(7).unwrap().split(';').collect()
}

fn same_records(a: &str, b: &str) {
    let (ga, gb) = (flow_golden(a, "vcf"), flow_golden(b, "vcf"));
    assert!(
        records(&ga) == records(&gb),
        "GATK's {a} and {b} records differ at {}",
        first_difference(&ga, &gb)
    );
}

#[test]
fn flow_goldens_answer_recon() {
    let cases = flow_cases();
    assert_eq!(cases.len(), 45, "VCF rows of flow_cases.tsv");
    for case in &cases {
        let exit = flow_exit(&case.name);
        match case.failure_text() {
            None => {
                assert_eq!(case.expect, "ok", "{}", case.name);
                assert_eq!(exit, 0, "{}: GATK exit", case.name);
                let vcf = flow_golden(&case.name, "vcf");
                let header = header_lines(&vcf);
                assert!(
                    header.contains(&XC_LINE),
                    "{}: no XC header line (R2 §2.3.1: always with collapse size -1)",
                    case.name
                );
                // flow-filter-alleles is effective unless given as false
                let filtering = case.arg("--flow-filter-alleles") != Some("false");
                for line in FILTER_LINES {
                    assert_eq!(
                        header.contains(&line),
                        filtering,
                        "{}: {line} present iff flow-filter-alleles is effective (R3 §6.3)",
                        case.name
                    );
                }
                assert!(!flow_golden(&case.name, "igv").is_empty(), "{}", case.name);
                assert!(
                    !flow_golden(&case.name, "state").is_empty(),
                    "{}",
                    case.name
                );
            }
            Some(text) => {
                // every failure is a Java exception other than a UserException: exit 3
                assert_eq!(exit, 3, "{}: GATK exit", case.name);
                let error = String::from_utf8(flow_golden(&case.name, "error")).unwrap();
                assert!(
                    error.contains(text),
                    "{}: GATK's error {error:?} does not contain {text:?}",
                    case.name
                );
            }
        }
    }

    // A mode option given at its default, in either spelling, wins over the mode (R1 §1.1).
    same_records("flow_mbq10", "flow_mbq10_long");
    // The hidden options at their ADVANCED values, and the SOR threshold at its value in both,
    // change nothing.
    same_records("flow_hidden", "flow_basic");
    same_records("flow_sor_default", "flow_basic");
    same_records("flow_noisy.mbq10", "flow_noisy.mbq10_long");

    // On flow_noisy each override changes GATK's output (on flow_basic none does): -mbq 10 its
    // regions (the Q9 alt bases at flowA:1800 make an active region only at mbq 0), the pruning
    // options the assembled haplotypes, and dynamic read disqualification the records.
    for (case, exts) in [
        ("flow_noisy.mbq10", &["igv", "state", "vcf"][..]),
        ("flow_noisy.mbq10_long", &["igv", "state", "vcf"][..]),
        ("flow_noisy.noadaptive", &["state", "vcf"][..]),
        ("flow_noisy.lod_default", &["state", "vcf"][..]),
        ("flow_noisy.nodyn", &["vcf"][..]),
    ] {
        for ext in exts {
            assert_ne!(
                flow_golden(case, ext),
                flow_golden("flow_noisy", ext),
                "{case}.{ext}: GATK's output equals flow_noisy's"
            );
        }
    }

    // Ploidy 1 with allele filtering: GATK stops in AlleleFilteringHC (flow-mode.md §0.4).
    assert_eq!(flow_exit("flow_basic.p1"), 3, "flow_basic.p1: GATK exit");
    let error = String::from_utf8(flow_golden("flow_basic.p1", "error")).unwrap();
    assert!(
        error.contains("Index 2 out of bounds for length 2"),
        "flow_basic.p1: {error:?}"
    );

    // R1 §1.4 predicted an NPE in `new ReadGroupInfo(null)` at the first likelihood read for a read
    // whose RG is not in the header. GATK fails earlier, when the downsampler's SamplePartitioner
    // is offered the read (sample name null), whatever the read's position.
    let error = String::from_utf8(flow_golden("err_rg_missing", "error")).unwrap();
    assert!(
        error.contains("SamplePartitioner") && !error.contains("NullPointerException"),
        "err_rg_missing: the oracle contradicts R1 §1.4 (NPE in ReadGroupInfo): GATK fails in the \
         SamplePartitioner instead; got {error:?}"
    );

    // An adjacent weak allele gives SUSP and FILTERED_HAPS (R2 §2.4); a deletion in a poly-A of
    // 24 bases at mc:20 is uncollapsed, and the SNP on that haplotype gets XC=1 (R2 §2.3).
    let weak = flow_golden("flow_weak", "vcf");
    let weak = records(&weak);
    assert!(
        weak.iter()
            .any(|r| info(r).contains(&"SUSP_NOISY_ADJACENT_TP_VARIANT")),
        "flow_weak: no SUSP record"
    );
    assert!(
        weak.iter().any(|r| info(r).iter().any(|kv| kv
            .strip_prefix("FILTERED_HAPS=")
            .is_some_and(|v| v.parse::<i32>().unwrap() > 0))),
        "flow_weak: no FILTERED_HAPS>0 record"
    );
    let collapse = flow_golden("flow_collapse", "vcf");
    assert!(
        records(&collapse).iter().any(|r| info(r).contains(&"XC=1")),
        "flow_collapse: no XC=1 record"
    );
}

/// rgatk's ploidy-1 note (the flow-mode design, "Ploidy 1").
const PLOIDY1_NOTE: &str = "##rgatkNote=<ID=FlowModePloidy1,Description=\"--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.\">";

/// The records of GATK's 35 `ok` VCF goldens, in all (137, 2 for each of the three legacy
/// `kr`/`ti` rows, and fg_calls's 5).
const GOLDEN_RECORDS: usize = 148;

#[test]
fn flow_matches_gatk_goldens() {
    let cases = flow_cases();
    let dir = tempfile::tempdir().unwrap();
    let every_read = LikelihoodSplit {
        min_work: 0,
        unit_work: 1,
    };
    let mut failures = Vec::new();
    // the gatk-crash row's output of the first run, which every other run must equal
    let mut crash_first: Option<Vec<u8>> = None;
    for threads in [1, 2, 3, 8] {
        for split in [LikelihoodSplit::default(), every_read] {
            let mut total_records = 0;
            let mut crash_outputs = Vec::new();
            for case in &cases {
                let mut config = flow_run_config(case, dir.path(), "vcf", threads);
                config.tuning.split = split;
                let name = format!("{} ({threads} threads, split {split:?})", case.name);
                if case.expect == "ok" {
                    total_records += records(&flow_golden(&case.name, "vcf")).len();
                }
                let ran = run_haplotype_caller(&config);
                match (case.expect.as_str(), ran) {
                    ("ok", Ok(_)) => {
                        let ours = fs::read(&config.output).unwrap();
                        let gatk = flow_golden(&case.name, "vcf");
                        if ours != gatk {
                            failures.push(format!(
                                "{name}: VCF differs at {}",
                                first_difference(&gatk, &ours)
                            ));
                        }
                    }
                    (expect, Err(e)) if expect.starts_with("fail:") => {
                        let text = case.failure_text().unwrap();
                        if !e.to_string().contains(text) {
                            failures.push(format!("{name}: error {e} does not contain {text:?}"));
                        }
                        if config.output.exists() {
                            failures.push(format!("{name}: a failed run left its output"));
                        }
                    }
                    (expect, Ok(_)) if expect.starts_with("gatk-crash:") => {
                        let ours = fs::read(&config.output).unwrap();
                        let text = String::from_utf8(ours.clone()).unwrap();
                        if !text.lines().any(|l| l == PLOIDY1_NOTE) {
                            failures.push(format!("{name}: no ploidy-1 note"));
                        }
                        crash_outputs.push(ours);
                    }
                    (expect, ran) => failures.push(format!("{name} ({expect}): {ran:?}")),
                }
                let _ = fs::remove_file(&config.output);
            }
            assert_eq!(total_records, GOLDEN_RECORDS, "golden records");
            for out in crash_outputs {
                let first = crash_first.get_or_insert_with(|| out.clone());
                if out != *first {
                    failures.push(format!(
                        "flow_basic.p1 ({threads} threads, split {split:?}): output differs at {}",
                        first_difference(first, &out)
                    ));
                }
            }
        }
    }
    assert!(crash_first.is_some(), "no gatk-crash row ran");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// `flow_config_of` reads the rows' mode options as `rgatk HaplotypeCaller` resolves them.
#[test]
fn flow_config_of_reads_the_rows() {
    let adv = FlowConfig::ADVANCED;
    let of = |name: &str| flow_config_of(&flow_case(name).args);
    for name in [
        "flow_basic",
        "flow_basic.L",
        "flow_hidden",
        "flow_sor_default",
    ] {
        assert_eq!(of(name), adv, "{name}");
    }
    let mbq10 = FlowConfig {
        min_base_quality: 10,
        ..adv
    };
    assert_eq!(of("flow_mbq10"), mbq10);
    assert_eq!(of("flow_noisy.mbq10_long"), mbq10);
    assert_eq!(
        of("flow_lod_default"),
        FlowConfig {
            // GATK's default, printed 2.302585092994046.
            pruning_lod_threshold: std::f64::consts::LN_10,
            ..adv
        }
    );
    assert_eq!(
        of("flow_nofilter"),
        FlowConfig {
            filter_alleles: false,
            ..adv
        }
    );
    assert_eq!(
        of("flow_nodyn"),
        FlowConfig {
            dynamic_disqualification: false,
            ..adv
        }
    );
    assert_eq!(
        of("flow_mqgeno20"),
        FlowConfig {
            genotyping_mapping_quality: 20,
            ..adv
        }
    );
    assert_eq!(
        of("flow_mq20"),
        FlowConfig {
            min_mapping_quality: 20,
            ..adv
        }
    );
    assert_eq!(
        of("flow_nofrd"),
        FlowConfig {
            apply_frd: false,
            ..adv
        }
    );
    assert_eq!(
        of("flow_noadaptive"),
        FlowConfig {
            adaptive_pruning: false,
            ..adv
        }
    );
}

const NON_REF_ALT_LINE: &str = "##ALT=<ID=NON_REF,Description=\"Represents any possible alternative allele not already represented at this location by REF and ALT\">";

/// A record's `[POS, END]` (END from INFO, else POS + REF length - 1) and contig.
fn record_span(record: &str) -> (&str, i32, i32) {
    let f: Vec<&str> = record.split('\t').collect();
    let pos: i32 = f[1].parse().unwrap();
    let end = info(record)
        .iter()
        .find_map(|kv| kv.strip_prefix("END="))
        .map_or(pos + f[3].len() as i32 - 1, |v| v.parse().unwrap());
    (f[0], pos, end)
}

/// The records of a gVCF covering `contig:pos`, in file order.
fn covering<'a>(gvcf: &'a [u8], contig: &str, pos: i32) -> Vec<&'a str> {
    records(gvcf)
        .into_iter()
        .filter(|r| {
            let (c, lo, hi) = record_span(r);
            c == contig && lo <= pos && pos <= hi
        })
        .collect()
}

/// The one reference record (block or site: ALT `<NON_REF>` only) of `case`'s gVCF covering the
/// locus `t` of `fixture`.
fn ref_record(case: &str, fixture: &str, t: &str) -> String {
    let (contig, pos) = gvcf_locus(fixture, t);
    let gvcf = flow_golden(case, "g.vcf");
    let hits: Vec<&str> = covering(&gvcf, &contig, pos)
        .into_iter()
        .filter(|r| r.split('\t').nth(4) == Some("<NON_REF>"))
        .collect();
    assert_eq!(hits.len(), 1, "{case} at {t} ({contig}:{pos}): {hits:?}");
    hits[0].to_string()
}

/// A variant record (ALT other than `<NON_REF>` alone) of `case`'s gVCF starting at the locus `t`
/// of `fixture`.
fn variant_record(case: &str, fixture: &str, t: &str) -> Option<String> {
    let (contig, pos) = gvcf_locus(fixture, t);
    let gvcf = flow_golden(case, "g.vcf");
    records(&gvcf)
        .into_iter()
        .find(|r| {
            let f: Vec<&str> = r.split('\t').collect();
            f[0] == contig && f[1] == pos.to_string() && f[4] != "<NON_REF>"
        })
        .map(str::to_string)
}

/// A FORMAT value of a single-sample record.
fn sample_value<'a>(record: &'a str, key: &str) -> &'a str {
    let f: Vec<&str> = record.split('\t').collect();
    let i = f[8]
        .split(':')
        .position(|k| k == key)
        .unwrap_or_else(|| panic!("no {key} in {record}"));
    f[9].split(':').nth(i).unwrap()
}

fn dp(record: &str) -> i32 {
    sample_value(record, "DP").parse().unwrap()
}

/// The first three PLs (the REF/ALT genotypes of a biallelic site).
fn ref_alt_pls(record: &str) -> Vec<i32> {
    sample_value(record, "PL")
        .split(',')
        .take(3)
        .map(|v| v.parse().unwrap())
        .collect()
}

#[test]
fn flow_gvcf_goldens_answer_recon() {
    let cases = flow_gvcf_cases();
    assert_eq!(cases.len(), 36, "GVCF rows of flow_cases.tsv");
    let mut ran = 0;
    for case in &cases {
        let exit = flow_exit(&case.name);
        if let Some(text) = case.failure_text() {
            // T12: ploidy 1 with allele filtering stops in AlleleFilteringHC (AFHC:61-67), in
            // GVCF mode as in VCF mode.
            assert!(case.expect.starts_with("gatk-crash:"), "{}", case.name);
            assert_eq!(exit, 3, "{}: GATK exit", case.name);
            let error = String::from_utf8(flow_golden(&case.name, "error")).unwrap();
            assert!(error.contains(text), "{}: {error:?}", case.name);
            continue;
        }
        assert!(
            case.expect == "ok" || case.expect == "ok+note",
            "{}",
            case.name
        );
        assert_eq!(exit, 0, "{}: GATK exit", case.name);
        ran += 1;
        let gvcf = flow_golden(&case.name, "g.vcf");
        let header = header_lines(&gvcf);
        assert!(header.contains(&NON_REF_ALT_LINE), "{}", case.name);
        let bands = case.gq_bands();
        let bands = if bands.is_empty() {
            DEFAULT_GQ_BANDS.to_vec()
        } else {
            bands
        };
        // the header's lines are sorted as text
        let mut blocks: Vec<String> = parse_partitions(&bands)
            .unwrap()
            .into_iter()
            .map(|(lo, hi)| gvcf_block_header_line(lo, hi))
            .collect();
        blocks.sort_unstable();
        let got: Vec<&str> = header
            .iter()
            .copied()
            .filter(|l| l.starts_with("##GVCFBlock"))
            .collect();
        assert_eq!(got, blocks, "{}: ##GVCFBlock lines", case.name);
        // XC whenever flow mode is on (R4 §4.4: collapse size -1); the filtering lines exactly
        // when allele filtering is effective.
        assert_eq!(
            header.contains(&XC_LINE),
            case.is_flow(),
            "{}: XC",
            case.name
        );
        let filtering = case.is_flow() && case.arg("--flow-filter-alleles") != Some("false");
        for line in FILTER_LINES {
            assert_eq!(header.contains(&line), filtering, "{}: {line}", case.name);
        }
        // The INFO lines in String.compareTo order: ASSEMBLED_HAPS first (before BaseQRankSum),
        // FILTERED_HAPS after ExcessHet, SUSP after ReadPosRankSum, XC last.
        let info_lines: Vec<&str> = header
            .iter()
            .copied()
            .filter(|l| l.starts_with("##INFO="))
            .collect();
        let mut sorted = info_lines.clone();
        sorted.sort_unstable();
        assert_eq!(info_lines, sorted, "{}: INFO lines unsorted", case.name);
        let id_at = |i: usize| {
            info_lines[i]
                .trim_start_matches("##INFO=<ID=")
                .split(',')
                .next()
                .unwrap()
        };
        let index = |id: &str| (0..info_lines.len()).find(|&i| id_at(i) == id);
        if case.is_flow() {
            assert_eq!(index("XC"), Some(info_lines.len() - 1), "{}", case.name);
        }
        if filtering {
            for (key, neighbour, after) in [
                ("ASSEMBLED_HAPS", "BaseQRankSum", false),
                ("FILTERED_HAPS", "ExcessHet", true),
                ("SUSP_NOISY_ADJACENT_TP_VARIANT", "ReadPosRankSum", true),
            ] {
                let (k, n) = (index(key).unwrap(), index(neighbour).unwrap());
                assert_eq!(
                    k,
                    if after { n + 1 } else { n - 1 },
                    "{}: {key} next to {neighbour}",
                    case.name
                );
            }
        }
    }
    assert_eq!(ran, 34, "exit-0 GVCF rows");
    assert_eq!(flow_gvcf_ok_cases().len(), ran, "flow_gvcf_ok_cases");

    // No active region in the inactive fixtures, in either mode or at ploidy 1 (the ploidy-1
    // rows run in GATK: no region reaches allele filtering).
    for fixture in ["fg_delqual", "fg_softclip", "fg_lowmq_tails"] {
        for suffix in ["g", "g.normal", "g.p1"] {
            let name = format!("{fixture}.{suffix}");
            assert_eq!(active_regions(&flow_golden(&name, "igv")), 0, "{name}");
        }
        assert!(flow_case(&format!("{fixture}.g.p1")).expects_note());
    }

    // T15: an interval no read touches gives blocks only, DP 0, under fg_delqual.g's header.
    let empty = flow_golden("fg_empty.g", "g.vcf");
    let delqual = flow_golden("fg_delqual.g", "g.vcf");
    assert_eq!(
        header_lines(&empty),
        header_lines(&delqual),
        "fg_empty.g header"
    );
    assert!(!records(&empty).is_empty());
    for r in records(&empty) {
        assert!(info(r)[0].starts_with("END="), "fg_empty.g: {r}");
        assert_eq!(dp(r), 0, "fg_empty.g: {r}");
    }

    // T1-T4 (fg_delqual): the flow deletion quality is the next read base's when it equals the
    // reference base (RCM:463-471), and a deletion of quality <= 6 is skipped (RCM:417).
    let flow = |t: &str| ref_record("fg_delqual.g", "fg_delqual", t);
    let normal = |t: &str| ref_record("fg_delqual.g.normal", "fg_delqual", t);
    assert_ne!(flow("T1"), normal("T1"), "T1: Q25 instead of 30");
    for t in ["T3.nonhmer", "T3.right", "T4.N"] {
        assert_eq!(
            flow(t),
            normal(t),
            "{t}: the next base differs, so 30 in both modes"
        );
    }
    assert_eq!(
        dp(&flow("T2.q6")),
        dp(&normal("T2.q6")) - 1,
        "T2: Q6 skipped"
    );
    assert_eq!(dp(&flow("T2.q7")), dp(&normal("T2.q7")), "T2: Q7 counted");
    assert_eq!(
        dp(&flow("T4.q200")),
        dp(&normal("T4.q200")) - 1,
        "T4: Q200 is a negative Java byte, skipped"
    );
    // R4 §4.6 hazard 2 in INPUT CIGARs is unreachable: GoodCigarReadFilter (CigarUtils.isGood:
    // no consecutive indels) drops 1D2I and 2I1D input reads, so both loci equal normal mode's.
    // The hazard stays reachable through realigned reads in variant spans (fg_delins below).
    for t in ["T4.di", "T4.id"] {
        assert_eq!(
            flow(t),
            normal(t),
            "{t}: the input-CIGAR form of hazard 2 is filtered (GoodCigarReadFilter)"
        );
    }
    // Hazard 2 through realignment (fg_delins): reads realigned to a haplotype whose 6-base
    // replacement aligns as 6D6I (AlignmentUtils.createReadAlignedToRef builds the CIGAR with
    // CigarBuilder, which puts the deletion before the insertion; GATK's -bamout shows 13 such
    // reads) carry a deletion directly followed by an insertion. The first inserted base equals D3
    // at Q40, so flow mode's deletion quality at D3 is 40 (offset + 1 is the first inserted base)
    // where normal mode's is 30: the D3-D5 block's hom-var PL (the minimum over its sites) drops
    // from 120 to 0. Any other offset (the base after the insertion, the last inserted base: both
    // unlike D3) gives 30 and 120. Every other block of the two gVCFs is the same.
    let flow_d3 = ref_record("fg_delins.g", "fg_delins", "T4.realigned");
    let normal_d3 = ref_record("fg_delins.g.normal", "fg_delins", "T4.realigned");
    assert_eq!(
        sample_value(&normal_d3, "PL"),
        "0,0,120",
        "T4.realigned (normal)"
    );
    assert_eq!(
        sample_value(&flow_d3, "PL"),
        "0,0,0",
        "T4.realigned: flow mode reads D3's deletion quality from the first inserted base"
    );
    let blocks = |case: &str| -> Vec<String> {
        records(&flow_golden(case, "g.vcf"))
            .into_iter()
            .filter(|r| r.split('\t').nth(4) == Some("<NON_REF>"))
            .map(str::to_string)
            .collect()
    };
    let (fb, nb) = (blocks("fg_delins.g"), blocks("fg_delins.g.normal"));
    assert_eq!(fb.len(), nb.len(), "fg_delins blocks");
    let differing: Vec<_> = fb.iter().zip(&nb).filter(|(a, b)| a != b).collect();
    assert_eq!(
        differing,
        [(&flow_d3, &normal_d3)],
        "fg_delins: only the D3 block differs"
    );

    // T5/T6 (fg_softclip): flow mode skips the reverted soft clips (os/oe, RCM:420-426). Normal
    // mode hard-clips single-end reads' clips (T5: the same DP, as R4 predicted; the plan's "below"
    // does not hold) and reverts the well-defined fragments' (T6: counted).
    let flow = |t: &str| ref_record("fg_softclip.g", "fg_softclip", t);
    let normal = |t: &str| ref_record("fg_softclip.g.normal", "fg_softclip", t);
    assert_eq!(
        dp(&flow("T5")),
        dp(&normal("T5")),
        "T5: clips absent from both DPs"
    );
    // Flow mode reverts the clips (os/oe) where normal mode hard-clips them: the reverted
    // bases still count in the indel-informativeness test (R4 §4.1.2 (d)), so the block's GQ
    // differs (75 against 69). A flow mode that hard-clipped would give normal mode's record.
    assert_ne!(
        flow("T5"),
        normal("T5"),
        "T5: reverted clips change the indel-informative count"
    );
    assert!(
        dp(&flow("T6")) < dp(&normal("T6")),
        "T6: flow skips reverted clips"
    );

    // T7/T8 (fg_lowmq_tails): MQ 1 and 19 kept; tails unclipped, Q7-9 counted and Q2-6 skipped.
    let flow = |t: &str| ref_record("fg_lowmq_tails.g", "fg_lowmq_tails", t);
    let normal = |t: &str| ref_record("fg_lowmq_tails.g.normal", "fg_lowmq_tails", t);
    assert!(dp(&flow("T7")) >= dp(&normal("T7")) + 2, "T7: MQ 1 and 19");
    assert_eq!(dp(&flow("T8.high")), dp(&normal("T8.high")) + 4, "T8: Q7-9");
    assert_eq!(dp(&flow("T8.low")), dp(&normal("T8.low")), "T8: Q2-6");

    // T9 (fg_disq): dynamic read disqualification changes only the records between the region's
    // first and last variant records (the variant span); the flanks hold the read either way.
    let (g, nodyn) = (
        flow_golden("fg_disq.g", "g.vcf"),
        flow_golden("fg_disq.g.nodyn", "g.vcf"),
    );
    let (g, nodyn) = (records(&g), records(&nodyn));
    assert_eq!(g.len(), nodyn.len(), "fg_disq");
    let variants: Vec<(&str, i32, i32)> = g
        .iter()
        .filter(|r| r.split('\t').nth(4) != Some("<NON_REF>"))
        .map(|r| record_span(r))
        .collect();
    let (lo, hi) = (variants[0].1, variants.iter().map(|v| v.2).max().unwrap());
    let differing: Vec<&str> = g
        .iter()
        .zip(&nodyn)
        .filter(|(a, b)| a != b)
        .map(|(a, _)| *a)
        .collect();
    assert!(
        !differing.is_empty(),
        "T9: the disqualified read changes nothing"
    );
    for r in differing {
        let (_, s, e) = record_span(r);
        assert!(lo <= s && e <= hi, "T9: {r} differs outside {lo}-{hi}");
    }

    // T10: an adjacent weak allele gives SUSP and FILTERED_HAPS>0 (flow_weak.g); a lone very weak
    // allele is filtered, so its active region has no variant record (fg_calls.g).
    let weak = flow_golden("flow_weak.g", "g.vcf");
    assert!(
        records(&weak)
            .iter()
            .any(|r| info(r).contains(&"SUSP_NOISY_ADJACENT_TP_VARIANT")
                && info(r).iter().any(|kv| kv
                    .strip_prefix("FILTERED_HAPS=")
                    .is_some_and(|v| v.parse::<i32>().unwrap() > 0))),
        "T10: flow_weak.g"
    );
    let (contig, pos) = gvcf_locus("fg_calls", "T10");
    let igv = String::from_utf8(flow_golden("fg_calls.g", "igv")).unwrap();
    // the active region over the weak allele, 1-based
    let (lo, hi) = igv
        .lines()
        .find_map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let active = f.len() == 5
                && f[0] == contig
                && f[3].starts_with("size=")
                && f[4].parse::<f64>().is_ok_and(|v| v > 0.0);
            let (s, e): (i32, i32) = (f.get(1)?.parse().ok()?, f.get(2)?.parse().ok()?);
            (active && s < pos && pos <= e).then_some((s + 1, e))
        })
        .expect("T10: no active region over fg_calls's weak allele");
    // GATK's VCF-mode state (the same assembly and filtering) for that region: 2 haplotypes
    // assembled, 1 left after allele filtering.
    let state = String::from_utf8(flow_golden("fg_calls", "state")).unwrap();
    let header = format!("{contig}:{lo}-{hi}\n");
    let at = state
        .find(&header)
        .expect("T10: region not in fg_calls.state");
    let block = &state[at + header.len()..];
    let block = &block[..block.find(&format!("\n{contig}:")).unwrap_or(block.len())];
    let assembled = block
        .find("There were 2 haplotypes found. Here they are:")
        .expect("T10: not 2 assembled haplotypes");
    assert!(
        block[assembled..]
            .contains("There were 1 haplotypes found after subsetting by alleles. Here they are:"),
        "T10: allele filtering did not remove the weak allele's haplotype"
    );
    let gvcf = flow_golden("fg_calls.g", "g.vcf");
    let in_region: Vec<&str> = records(&gvcf)
        .into_iter()
        .filter(|r| {
            let (c, s, _) = record_span(r);
            c == contig && lo <= s && s <= hi && r.split('\t').nth(4) != Some("<NON_REF>")
        })
        .collect();
    assert!(
        in_region.is_empty(),
        "T10: variant records in the filtered region: {in_region:?}"
    );

    // T11: a 0/0 variant record with a real alt keeps ASSEMBLED_HAPS (it has an ALT besides
    // <NON_REF>, so the combiner does not absorb it).
    let zero = variant_record("fg_calls.g", "fg_calls", "T11").expect("T11: no variant record");
    assert_eq!(sample_value(&zero, "GT"), "0/0", "T11: {zero}");
    assert!(
        info(&zero)
            .iter()
            .any(|kv| kv.starts_with("ASSEMBLED_HAPS=")),
        "T11: {zero}"
    );

    // T13: an uncollapsed haplotype's event carries XC=1.
    let collapse = flow_golden("flow_collapse.g", "g.vcf");
    assert!(
        records(&collapse).iter().any(|r| info(r).contains(&"XC=1")),
        "T13: flow_collapse.g"
    );

    // T14: FRD changes the REF/ALT PLs (against --apply-frd false). R4 §4.3 predicted that
    // <NON_REF> as an FRD foreign allele makes them differ from VCF mode's as well; at this
    // biallelic site GATK's are VCF mode's (<NON_REF>'s per-read likelihood is the worse
    // concrete allele's, so it raises no homozygous genotype): the oracle contradicts R4.
    let frd = ref_alt_pls(&variant_record("fg_calls.g", "fg_calls", "T14").unwrap());
    let nofrd = ref_alt_pls(&variant_record("fg_calls.g.nofrd", "fg_calls", "T14").unwrap());
    let (contig, pos) = gvcf_locus("fg_calls", "T14");
    let vcf = flow_golden("fg_calls", "vcf");
    let vcf_pls = ref_alt_pls(
        records(&vcf)
            .into_iter()
            .find(|r| {
                let f: Vec<&str> = r.split('\t').collect();
                f[0] == contig && f[1] == pos.to_string()
            })
            .expect("T14: no VCF-mode record"),
    );
    assert_ne!(frd, nofrd, "T14: FRD changes nothing");
    assert_eq!(
        frd, vcf_pls,
        "T14: the oracle contradicts R4 §4.3: GVCF REF/ALT PLs equal VCF mode's"
    );

    // fg_calls (d): the SNP under the deletion carries `*` (a deferred region in rgatk);
    // (e): two hets on one haplotype are phased (GVCF mode only).
    let star = variant_record("fg_calls.g", "fg_calls", "d").expect("(d): no deletion record");
    let f: Vec<&str> = star.split('\t').collect();
    assert_eq!(
        (f[3].len(), f[4].split(',').next().unwrap().len()),
        (4, 1),
        "(d): {star}"
    );
    let gvcf = flow_golden("fg_calls.g", "g.vcf");
    assert!(
        records(&gvcf)
            .iter()
            .any(|r| r.split('\t').nth(4).unwrap().split(',').any(|a| a == "*")),
        "(d): no `*` allele"
    );
    let phased = variant_record("fg_calls.g", "fg_calls", "e").expect("(e): no record");
    assert_eq!(sample_value(&phased, "GT"), "0|1", "(e): {phased}");
}
