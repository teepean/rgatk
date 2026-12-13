//! Flow-mode local assembly against GATK 4.6.2.0's `--flow-mode ADVANCED` goldens.
//!
//! Every exit-0 row of `tests/fixtures/hc/flow_cases.tsv` runs the traversal and
//! `assemble_region_in` with the row's flow configuration (`flowcases::flow_config_of`: the
//! assembly base gate `-mbq`, adaptive pruning or the low-weight pruner, the pruning lod), and its
//! `--debug-assembly-region-state` must equal GATK's `<case>.state` up to assembly: GATK's state
//! also carries, after each region's likelihoods, the block flow mode's allele filtering writes
//! (`AlleleFiltering.filterAlleles`, plan 3c-1b), which `flowcases::assembly_state` removes. It
//! runs as `rgatk-hc-regions` runs (sequentially, through `AssemblyWriter`) and with the regions
//! assembled on 1, 2, 3 and 8 worker threads.
//!
//! The read-group errors GATK raises while assembling (`determineFlowAssemblyColapseHmer` at every
//! assembled region) come at the first active region, after the inactive ones before it.

mod common;

use std::path::Path;

use common::flowcases::{
    assembly_state, first_difference, flow_case, flow_cases, flow_config_of, flow_exit,
    flow_golden, flow_input, intervals_of, FlowCase,
};
use common::vcfcases::root;

use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_hc::assembly_out::{write_region_state, AssemblyWriter};
use rgatk_hc::call_region::{call_region_in, AnnotationOptions, RegionCalls, RegionContext};
use rgatk_hc::chunked::{find_regions_chunked_in, Chunking, FrontEnd};
use rgatk_hc::flow::EngineMode;
use rgatk_hc::par::{run_ordered_with_side, RngMode, Window};
use rgatk_hc::region_assembly::assemble_region_in;
use rgatk_hc::regions::{find_regions_in, whole_contigs_in_reads_order_in, AssemblyRegion};
use rgatk_hc::run::{run_haplotype_caller, HcRunConfig, Tuning};
use rgatk_hc::{parse_intervals, HcError, ReadSource, ReaderHooks};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

use common::chunked::Held;

/// The case's reference, reads and traversal intervals under `mode`.
fn open_case(
    case: &FlowCase,
    mode: &EngineMode,
) -> Result<(reference::Reference, ReadSource, Vec<rgatk_hc::Interval>), HcError> {
    let reference = reference::open(&root().join("tests/fixtures/hc").join(&case.reference))?;
    let mut source = ReadSource::open(&flow_input(case), None, &reference)?;
    let l = intervals_of(&case.args);
    let intervals = if l.is_empty() {
        whole_contigs_in_reads_order_in(&mut source, &reference, mode)?
    } else {
        parse_intervals(&l, &reference.dictionary())?
    };
    Ok((reference, source, intervals))
}

/// `rgatk-hc-regions --debug-assembly-region-state` under `mode`: the state file, and every
/// region the traversal gave before it stopped (span, active, number of reads).
fn state_sequential(
    case: &FlowCase,
    mode: &EngineMode,
    seen: &mut Vec<(i32, bool, usize)>,
) -> Result<Vec<u8>, HcError> {
    let (reference, mut source, intervals) = open_case(case, mode)?;
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut state = Vec::new();
    let mut writer = AssemblyWriter::new(Some(&mut state), None).with_mode(*mode);
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    find_regions_in(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        mode,
        &mut rng,
        &mut |region, _| {
            seen.push((region.span.start, region.span.active, region.reads.len()));
            writer.region(&region, &header, &names[region.span.contig])
        },
    )?;
    drop(writer);
    Ok(state)
}

/// The regions assembled by `assemble_region_in` on `workers` worker threads, each region's
/// state block written by the ordered stage in region order.
fn state_on_threads(
    case: &FlowCase,
    mode: &EngineMode,
    workers: usize,
) -> Result<Vec<u8>, HcError> {
    let (reference, mut source, intervals) = open_case(case, mode)?;
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut state = Vec::new();
    run_ordered_with_side(
        Threads::new(workers).expect("at least one worker"),
        &CancelFlag::new(),
        JavaRandom::new(GATK_RANDOM_SEED),
        RngMode::ReaderOnly,
        Window::default(),
        |rng, sink, side| {
            find_regions_chunked_in(
                &mut source,
                &reference,
                &intervals,
                case.ploidy,
                mode,
                rng,
                sink,
                &FrontEnd {
                    side,
                    chunking: Chunking::default(),
                    mode: RngMode::ReaderOnly,
                },
                &mut ReaderHooks::default(),
            )
        },
        |_: &AssemblyRegion| None,
        |region: &AssemblyRegion, _| {
            let mut block = Vec::new();
            if let Some(ra) = assemble_region_in(region, &header, mode)? {
                write_region_state(
                    &mut block,
                    region,
                    &names[region.span.contig],
                    &ra.untrimmed,
                )
                .unwrap();
            }
            Ok(Held(block))
        },
        |block, turn| {
            drop(turn);
            state.extend_from_slice(&block.0);
            Ok(())
        },
    )?;
    Ok(state)
}

#[test]
fn flow_assembly_matches_gatk_goldens() {
    let cases: Vec<FlowCase> = flow_cases()
        .into_iter()
        .filter(|c| flow_exit(&c.name) == 0)
        .collect();
    assert_eq!(cases.len(), 36, "exit-0 VCF rows of flow_cases.tsv");
    let mut failures = Vec::new();
    let mut filter_blocks = 0;
    for case in &cases {
        let mode = EngineMode::Flow(flow_config_of(&case.args));
        let (gatk, blocks) = assembly_state(&flow_golden(&case.name, "state"));
        filter_blocks += blocks;
        let mut check = |what: String, result: Result<Vec<u8>, HcError>| match result {
            Ok(state) if state == gatk => {}
            Ok(state) => failures.push(format!(
                "{what}: .state differs at {}",
                first_difference(&gatk, &state)
            )),
            Err(e) => failures.push(format!("{what}: rgatk failed: {e}")),
        };
        check(
            case.name.clone(),
            state_sequential(case, &mode, &mut Vec::new()),
        );
        for workers in [1, 2, 3, 8] {
            check(
                format!("{} ({workers} workers)", case.name),
                state_on_threads(case, &mode, workers),
            );
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    // GATK's flow-mode states carry the allele-filtering blocks the comparison leaves out.
    assert!(filter_blocks > 0);
}

/// The flow assembly differs from normal mode's on these goldens: the mode's base gate and
/// pruner change what is assembled.
#[test]
fn flow_assembly_needs_the_mode() {
    for name in ["flow_noisy", "flow_lowmq"] {
        let case = flow_case(name);
        let (gatk, _) = assembly_state(&flow_golden(name, "state"));
        let normal = state_sequential(&case, &EngineMode::Normal, &mut Vec::new()).unwrap();
        assert_ne!(normal, gatk, "{name} assembled in normal mode");
    }
}

/// `err_no_fo` (an Ultima read group without `FO`) and `err_mc_text` (`mc:x`): GATK fails with
/// its text when it assembles the first active region (the collapse size reads every read
/// group), after the inactive regions before it. A threaded run gives the same error.
#[test]
fn flow_assembly_errors_match_gatk() {
    let dir = tempfile::tempdir().unwrap();
    for name in ["err_no_fo", "err_mc_text"] {
        let case = flow_case(name);
        let text = case.failure_text().unwrap().to_string();
        let gatk_error = String::from_utf8(flow_golden(name, "error")).unwrap();
        let mode = EngineMode::Flow(flow_config_of(&case.args));
        let mut seen = Vec::new();
        let err = state_sequential(&case, &mode, &mut seen).unwrap_err();
        let msg = match &err {
            HcError::Flow(m) => m.clone(),
            other => panic!("{name}: {other:?}"),
        };
        assert!(
            msg.contains(&text) && gatk_error.contains(&msg),
            "{name}: {msg}"
        );
        let (failing, before) = seen.split_last().unwrap();
        assert!(failing.1 && failing.2 > 0, "{name}: failed at {failing:?}");
        assert!(
            !before.is_empty(),
            "{name}: no region before the failing one"
        );
        assert!(
            before.iter().all(|r| !r.1 || r.2 == 0),
            "{name}: an earlier region was assembled: {before:?}"
        );
        for threads in [1, 2, 3, 8] {
            let config = run_config(&case, dir.path(), threads);
            match run_haplotype_caller(&config) {
                Err(HcError::Flow(m)) if m == msg => {}
                other => panic!("{name} ({threads} threads): {other:?}"),
            }
        }
    }
}

fn run_config(case: &FlowCase, dir: &Path, threads: usize) -> HcRunConfig {
    HcRunConfig {
        reference: root().join("tests/fixtures/hc").join(&case.reference),
        input: flow_input(case),
        read_index: None,
        intervals: intervals_of(&case.args),
        ploidy: case.ploidy,
        output: dir.join(format!("{}.{threads}.vcf", case.name)),
        create_index: false,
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

/// Under flow mode the region stage goes on from assembly with the flow likelihoods (plan 3c-1b
/// Task 2; the flow steps after them are later tasks): no region fails, some give records, and a
/// run gives the same bytes on one thread and on several. It never falls back to normal-mode
/// likelihoods (`flow_likelihood.rs` checks the engine against GATK).
#[test]
fn flow_region_stage_runs_the_flow_likelihoods() {
    let case = flow_case("flow_basic");
    let mode = EngineMode::Flow(flow_config_of(&case.args));
    let (reference, mut source, intervals) = open_case(&case, &mode).unwrap();
    let header = source.header().clone();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut results: Vec<Result<RegionCalls, HcError>> = Vec::new();
    find_regions_in(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        &mode,
        &mut rng,
        &mut |region, _| {
            results.push(call_region_in(
                &region,
                &header,
                case.ploidy,
                AnnotationOptions::default(),
                &mode,
                &RegionContext::serial(),
            ));
            Ok(())
        },
    )
    .unwrap();
    assert!(
        results.iter().all(Result::is_ok),
        "a flow region failed: {:?}",
        results.iter().find(|r| r.is_err())
    );
    assert!(results
        .iter()
        .any(|r| matches!(r, Ok(c) if !c.records.is_empty())));
    let dir = tempfile::tempdir().unwrap();
    let outputs: Vec<Vec<u8>> = [1, 3]
        .into_iter()
        .map(|threads| {
            let config = run_config(&case, dir.path(), threads);
            run_haplotype_caller(&config).unwrap();
            std::fs::read(&config.output).unwrap()
        })
        .collect();
    assert!(outputs[0] == outputs[1], "1 and 3 threads differ");
}

/// `rgatk-hc-regions --flow-mode ADVANCED --debug-assembly-region-state` writes GATK's state up
/// to assembly, and with `RGATK_HC_STATS=1` reports the pruner's tied cut-offs (none here).
#[test]
fn regions_binary_assembles_in_flow_mode() {
    use std::process::Command;
    let dir = tempfile::tempdir().unwrap();
    for name in ["flow_noisy", "flow_lowmq"] {
        let case = flow_case(name);
        let state = dir.path().join(format!("{name}.state"));
        let o = Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"))
            .env("RGATK_HC_STATS", "1")
            .arg("-R")
            .arg(root().join("tests/fixtures/hc").join(&case.reference))
            .arg("-I")
            .arg(flow_input(&case))
            .args(["--flow-mode", "ADVANCED", "--debug-assembly-region-state"])
            .arg(&state)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&o.stderr);
        assert_eq!(o.status.code(), Some(0), "{name}: {stderr}");
        let (gatk, _) = assembly_state(&flow_golden(name, "state"));
        let ours = std::fs::read(&state).unwrap();
        assert!(
            ours == gatk,
            "{name}: .state differs at {}",
            first_difference(&gatk, &ours)
        );
        assert!(
            stderr
                .lines()
                .any(|l| l == "RGATK_HC_STATS flow pruner tie cut-off regions 0"),
            "{name}: {stderr}"
        );
        assert!(!stderr.contains("RGATK_HC_STATS flow pruner tie cut-off at"));
    }
}

/// `createReadThreadingAssembler()` under the mode: the base gate is `-mbq` (0 by default), and
/// `--adaptive-pruning` gives the adaptive pruner at the pruning lod with prune factor 0 (which
/// dangling-end recovery also gets); without it, the low-weight pruner and prune factor 2, as in
/// normal mode.
#[test]
fn flow_mode_assembler_values() {
    use rgatk_hc::assembler::{ChainPrunerKind, ReadThreadingAssembler};
    use rgatk_hc::flow::FlowConfig;
    use rgatk_hc::graph::AdaptivePruning;

    let normal = ReadThreadingAssembler::normal_mode();
    assert_eq!(
        (
            normal.chain_pruner(),
            normal.prune_factor(),
            normal.min_base_quality()
        ),
        (ChainPrunerKind::LowWeight(2), 2, 10)
    );
    let flow = ReadThreadingAssembler::flow_mode(&FlowConfig::ADVANCED);
    let adaptive = AdaptivePruning {
        initial_error_rate: 0.001,
        log_odds_threshold: 3.0,
        seeding_log_odds_threshold: 9.210340371976184,
        max_unpruned_variants: 100,
    };
    assert_eq!(
        (
            flow.chain_pruner(),
            flow.prune_factor(),
            flow.min_base_quality()
        ),
        (ChainPrunerKind::Adaptive(adaptive), 0, 0)
    );
    let lod_default = ReadThreadingAssembler::flow_mode(&FlowConfig {
        pruning_lod_threshold: std::f64::consts::LN_10,
        min_base_quality: 10,
        ..FlowConfig::ADVANCED
    });
    assert_eq!(
        (lod_default.chain_pruner(), lod_default.min_base_quality()),
        (
            ChainPrunerKind::Adaptive(AdaptivePruning {
                log_odds_threshold: std::f64::consts::LN_10,
                ..adaptive
            }),
            10
        )
    );
    let low_weight = ReadThreadingAssembler::flow_mode(&FlowConfig {
        adaptive_pruning: false,
        ..FlowConfig::ADVANCED
    });
    assert_eq!(
        (
            low_weight.chain_pruner(),
            low_weight.prune_factor(),
            low_weight.min_base_quality()
        ),
        (ChainPrunerKind::LowWeight(2), 2, 0)
    );
    assert_eq!(
        ReadThreadingAssembler::for_mode(&EngineMode::Normal).chain_pruner(),
        ChainPrunerKind::LowWeight(2)
    );
}
