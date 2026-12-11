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

mod common;

use common::flowcases::{
    first_difference, flow_case, flow_cases, flow_config_of, flow_exit, flow_golden, records,
};
use rgatk_hc::flow::FlowConfig;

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
    assert_eq!(cases.len(), 38, "flow_cases.tsv");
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
                assert_ne!(exit, 0, "{}: GATK exit", case.name);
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
