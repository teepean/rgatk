//! HaplotypeCaller `--flow-mode ADVANCED -ERC GVCF` (plan 3c-2) against GATK 4.6.2.0's goldens
//! (`tests/golden/hc/flow/<case>.g.vcf`, written by `scripts/oracle/make-hc-flow-cases.sh`).
//!
//! `flow_gvcf_inactive_records_match_gatk` runs the `-ERC GVCF` rows of
//! `tests/fixtures/hc/flow_cases.tsv` that GATK ran to the end (exit 0) and in which it found no
//! active region (`.igv`), flow rows and their `.normal` twins alike, through
//! [`call_region_gvcf_in`] as the region stage, on one thread. Every region of these rows goes
//! through `referenceModelForNoVariation`: inactive regions, and regions without reads. Their
//! records are GATK's; the header is compared once the run writes the flow GVCF header.

mod common;

use std::fs;
use std::path::Path;

use rgatk_common::reference;
use rgatk_hc::call_region::{AnnotationOptions, RegionContext};
use rgatk_hc::flow::EngineMode;
use rgatk_hc::gvcf::region::call_region_gvcf_in;
use rgatk_hc::run::run_gvcf_with_region_stage;
use rgatk_hc::ReadSource;

use common::flowcases::{
    active_regions, flow_golden, flow_gvcf_ok_cases, flow_gvcf_run_config, records, FlowCase,
};

/// `case`'s gVCF from `run_gvcf_with_region_stage` with [`call_region_gvcf_in`] in the row's mode
/// (serial context: the flow-order read groups built from the header where needed), on one
/// thread, written under `dir`.
fn region_stage_gvcf(case: &FlowCase, dir: &Path) -> Vec<u8> {
    let config = flow_gvcf_run_config(case, dir, "g.vcf", 1);
    let reference = reference::open(&config.reference).unwrap();
    let header = ReadSource::open(&config.input, None, &reference)
        .unwrap_or_else(|e| panic!("{}: {e}", case.name))
        .header()
        .clone();
    let mode = EngineMode::of(config.flow);
    let options = AnnotationOptions {
        gvcf: true,
        ..config.annotations
    };
    run_gvcf_with_region_stage(&config, |r| {
        call_region_gvcf_in(
            r,
            &header,
            config.ploidy,
            options,
            &mode,
            &RegionContext::serial(),
        )
    })
    .unwrap_or_else(|e| panic!("{}: {e}", case.name));
    fs::read(&config.output).unwrap()
}

/// The first record where `rgatk`'s differ from `gatk`'s, if any.
fn record_difference(gatk: &[u8], rgatk: &[u8]) -> Option<String> {
    let (g, r) = (records(gatk), records(rgatk));
    (0..g.len().max(r.len()))
        .find(|&i| g.get(i) != r.get(i))
        .map(|i| {
            format!(
                "record {} of {} (rgatk {}): GATK {:?}, rgatk {:?}",
                i + 1,
                g.len(),
                r.len(),
                g.get(i),
                r.get(i)
            )
        })
}

#[test]
fn flow_gvcf_inactive_records_match_gatk() {
    let dir = tempfile::tempdir().unwrap();
    let mut ran = Vec::new();
    let mut failures = Vec::new();
    for case in flow_gvcf_ok_cases() {
        if active_regions(&flow_golden(&case.name, "igv")) != 0 {
            continue;
        }
        let golden = flow_golden(&case.name, "g.vcf");
        assert!(
            !records(&golden).is_empty(),
            "{}: no golden records",
            case.name
        );
        let gvcf = region_stage_gvcf(&case, dir.path());
        if let Some(d) = record_difference(&golden, &gvcf) {
            failures.push(format!("{}: {d}", case.name));
        }
        ran.push(case.name);
    }
    for fixture in ["fg_delqual", "fg_softclip", "fg_lowmq_tails"] {
        for suffix in ["g", "g.normal", "g.p1"] {
            let name = format!("{fixture}.{suffix}");
            assert!(ran.contains(&name), "{name} did not run (ran {ran:?})");
        }
    }
    assert!(
        ran.iter().any(|n| n == "fg_empty.g"),
        "fg_empty.g did not run"
    );
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
