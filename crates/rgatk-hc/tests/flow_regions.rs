//! The flow-mode front end: the read-group fields GATK reads under `--flow-mode ADVANCED`
//! (`flow::read_group`), and the assembly regions against GATK 4.6.2.0's goldens.
//!
//! Every exit-0 row of `tests/fixtures/hc/flow_cases.tsv` runs the traversal with the row's flow
//! configuration (its MQ read-filter threshold and its `-mbq` in `isActive`), sequentially
//! (`find_regions_in`) and through the chunked reader on 1, 2, 3 and 8 worker threads at every
//! chunking (`find_regions_chunked_in`), and its `--assembly-region-out` must be byte-identical
//! to GATK's `<case>.igv` each time.

mod common;

use common::chunked::{Held, CHUNKINGS};
use common::flowcases::{
    first_difference, flow_cases, flow_config_of, flow_exit, flow_golden, flow_input, intervals_of,
    FlowCase,
};
use common::vcfcases::root;

use noodles::sam;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_hc::chunked::{find_regions_chunked_in, Chunking, FrontEnd};
use rgatk_hc::flow::read_group::{
    collapse_hmer_size, from_read_group_pl, read_group_info, FlowOrderReadGroups, NgsPlatform,
    ReadGroupInfo,
};
use rgatk_hc::flow::EngineMode;
use rgatk_hc::par::{run_ordered_with_side, RngMode, Window};
use rgatk_hc::region_out::{write_igv_header, write_igv_rows};
use rgatk_hc::regions::{find_regions_in, whole_contigs_in_reads_order_in, AssemblyRegion};
use rgatk_hc::{parse_intervals, HcError, HcRead, ReadSource, ReaderHooks};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn header(text: &str) -> sam::Header {
    text.parse()
        .unwrap_or_else(|e| panic!("header {text:?}: {e}"))
}

fn info(text: &str) -> Result<ReadGroupInfo, HcError> {
    read_group_info(&header(text), Some(b"rg1"))
}

fn read_in(rg: Option<Value>) -> HcRead {
    HcRead {
        name: b"r".to_vec(),
        flags: 0,
        contig: 0,
        start: 1,
        end: 1,
        cigar: Vec::new(),
        bases: Vec::new(),
        quals: Vec::new(),
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: rg.into_iter().map(|v| (Tag::READ_GROUP, v)).collect(),
    }
}

#[test]
fn read_group_parsing() {
    use NgsPlatform::*;
    // NGSPlatform.fromReadGroupPL: upper-cased, the first platform in enum order with a name the
    // value contains.
    assert_eq!(from_read_group_pl(Some("ultima-v2")), Ultima);
    assert_eq!(from_read_group_pl(Some("ULTIMA")), Ultima);
    assert_eq!(from_read_group_pl(Some("x454y")), Ls454);
    assert_eq!(from_read_group_pl(Some("ls454")), Ls454);
    // ILLUMINA comes before ULTIMA in the enum.
    assert_eq!(from_read_group_pl(Some("illumina-ultima")), Illumina);
    assert_eq!(from_read_group_pl(Some("solexa")), Illumina);
    assert_eq!(from_read_group_pl(Some("IonTorrent")), IonTorrent);
    assert_eq!(from_read_group_pl(Some("nanopore")), Unknown);
    assert_eq!(from_read_group_pl(None), Unknown);

    let hd = "@HD\tVN:1.6\n";
    // ULTIMA with FO: flow; mc absent gives MAX_CLASS 12.
    let ultima = info(&format!("{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:TGCA\n")).unwrap();
    assert_eq!(
        ultima,
        ReadGroupInfo {
            is_flow_platform: true,
            flow_order: Some("TGCA".to_string()),
            max_class: 12,
        }
    );
    let mc20 = info(&format!(
        "{hd}@RG\tID:rg1\tSM:s1\tPL:ultima-v2\tFO:TGCATGCA\tmc:20\n"
    ))
    .unwrap();
    assert_eq!(
        (
            mc20.is_flow_platform,
            mc20.flow_order.as_deref(),
            mc20.max_class
        ),
        (true, Some("TGCATGCA"), 20)
    );
    // LS454 needs no FO; its flow order is then absent.
    let ls454 = info(&format!("{hd}@RG\tID:rg1\tSM:s1\tPL:LS454\n")).unwrap();
    assert_eq!(
        (ls454.is_flow_platform, ls454.flow_order, ls454.max_class),
        (true, None, 12)
    );
    // No PL, or a non-flow one: not flow, no flow order, max class 0 (mc is not read).
    for rg in [
        "@RG\tID:rg1\tSM:s1\tFO:TGCA\tmc:x\n",
        "@RG\tID:rg1\tSM:s1\tPL:ILLUMINA\tFO:TGCA\tmc:x\n",
    ] {
        assert_eq!(
            info(&format!("{hd}{rg}")).unwrap(),
            ReadGroupInfo {
                is_flow_platform: false,
                flow_order: None,
                max_class: 0,
            },
            "{rg:?}"
        );
    }

    // The three errors, with GATK's texts.
    let no_fo = info(&format!("{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\n")).unwrap_err();
    assert!(
        matches!(&no_fo, HcError::Flow(m) if m
            == "Malformed Ultima read group identified, aborting: SAMReadGroupRecord{SM=s1, PL=ULTIMA}"),
        "{no_fo:?}"
    );
    let mc_text = info(&format!(
        "{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:TGCA\tmc:x\n"
    ))
    .unwrap_err();
    assert!(
        matches!(&mc_text, HcError::Flow(m) if m == "For input string: \"x\""),
        "{mc_text:?}"
    );
    let missing_text = String::from_utf8(flow_golden("err_rg_missing", "error")).unwrap();
    let ultima_header = header(&format!("{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:TGCA\n"));
    for rg in [Some(&b"rg9"[..]), None] {
        let missing = read_group_info(&ultima_header, rg).unwrap_err();
        assert!(
            matches!(&missing, HcError::Flow(m) if missing_text.contains(m.as_str())
                && m.contains("Offered read with sample name null to SamplePartitioner")),
            "{missing:?}"
        );
    }

    // The collapse size: the largest max class over the header's read groups, from 0.
    assert_eq!(collapse_hmer_size(&header(hd)).unwrap(), 0);
    let two = header(&format!(
        "{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:TGCA\tmc:20\n@RG\tID:rg2\tSM:s1\tPL:ULTIMA\tFO:TGCA\n"
    ));
    assert_eq!(collapse_hmer_size(&two).unwrap(), 20);
    let illumina = header(&format!("{hd}@RG\tID:rg1\tSM:s1\tPL:ILLUMINA\n"));
    assert_eq!(collapse_hmer_size(&illumina).unwrap(), 0);
    let bad = header(&format!(
        "{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:TGCA\n@RG\tID:rg2\tSM:s1\tPL:ULTIMA\n"
    ));
    assert!(matches!(collapse_hmer_size(&bad), Err(HcError::Flow(_))));

    // The read groups with a flow order (hardClipAttributes' guard).
    let groups = FlowOrderReadGroups::from_header(&header(&format!(
        "{hd}@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:TGCA\n@RG\tID:rg2\tSM:s1\tPL:ULTIMA\n"
    )));
    assert!(groups.has_flow_order(&read_in(Some(Value::from("rg1")))));
    assert!(!groups.has_flow_order(&read_in(Some(Value::from("rg2")))));
    assert!(!groups.has_flow_order(&read_in(Some(Value::from("rg9")))));
    assert!(!groups.has_flow_order(&read_in(None)));
}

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

/// `rgatk-hc-regions`' sequential flow under `mode`: the IGV file.
fn igv_sequential(case: &FlowCase, mode: &EngineMode) -> Result<Vec<u8>, HcError> {
    let (reference, mut source, intervals) = open_case(case, mode)?;
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let mut igv = Vec::new();
    write_igv_header(&mut igv).unwrap();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    find_regions_in(
        &mut source,
        &reference,
        &intervals,
        case.ploidy,
        mode,
        &mut rng,
        &mut |region, _| {
            write_igv_rows(&mut igv, &region, &names[region.span.contig]).unwrap();
            Ok(())
        },
    )?;
    Ok(igv)
}

/// The chunked reader under `mode` on `workers` worker threads at `chunking`, the rows written by
/// the ordered stage in region order.
fn igv_on_threads(
    case: &FlowCase,
    mode: &EngineMode,
    workers: usize,
    chunking: Chunking,
) -> Result<Vec<u8>, HcError> {
    let (reference, mut source, intervals) = open_case(case, mode)?;
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let mut igv = Vec::new();
    write_igv_header(&mut igv).unwrap();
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
                    chunking,
                    mode: RngMode::ReaderOnly,
                },
                &mut ReaderHooks::default(),
            )
        },
        |_: &AssemblyRegion| None,
        |region: &AssemblyRegion, _| Ok(Held(region.clone())),
        |region, turn| {
            drop(turn);
            let region = region.0;
            write_igv_rows(&mut igv, &region, &names[region.span.contig]).unwrap();
            Ok(())
        },
    )?;
    Ok(igv)
}

#[test]
fn flow_regions_match_gatk_goldens() {
    let cases: Vec<FlowCase> = flow_cases()
        .into_iter()
        .filter(|c| flow_exit(&c.name) == 0)
        .collect();
    assert_eq!(cases.len(), 35, "exit-0 VCF rows of flow_cases.tsv");
    let mut failures = Vec::new();
    let mut check = |what: String, gatk: &[u8], result: Result<Vec<u8>, HcError>| match result {
        Ok(igv) if igv == gatk => {}
        Ok(igv) => failures.push(format!(
            "{what}: .igv differs at {}",
            first_difference(gatk, &igv)
        )),
        Err(e) => failures.push(format!("{what}: rgatk failed: {e}")),
    };
    for case in &cases {
        let mode = EngineMode::Flow(flow_config_of(&case.args));
        let gatk = flow_golden(&case.name, "igv");
        check(case.name.clone(), &gatk, igv_sequential(case, &mode));
        for workers in [1, 2, 3, 8] {
            for (chunking_name, chunking) in CHUNKINGS {
                check(
                    format!("{} ({workers} workers, {chunking_name})", case.name),
                    &gatk,
                    igv_on_threads(case, &mode, workers, chunking),
                );
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// The goldens that tell the mode's values apart: the MQ threshold (`flow_lowmq` at MQ 1 against
/// `flow_mq20`) and `-mbq` in `isActive` (`flow_noisy` at 0 against `flow_noisy.mbq10`) each
/// change GATK's regions, and normal mode's front end gives neither flow golden.
#[test]
fn flow_region_goldens_need_the_mode() {
    for (flow, other) in [
        ("flow_lowmq", "flow_mq20"),
        ("flow_noisy", "flow_noisy.mbq10"),
    ] {
        assert_ne!(
            flow_golden(flow, "igv"),
            flow_golden(other, "igv"),
            "{flow} and {other}"
        );
        let case = flow_cases().into_iter().find(|c| c.name == flow).unwrap();
        let normal = igv_sequential(&case, &EngineMode::Normal).unwrap();
        assert_ne!(normal, flow_golden(flow, "igv"), "{flow} in normal mode");
    }
}

/// `rgatk-hc-regions --flow-mode ADVANCED` writes GATK's `--assembly-region-out` (the cases whose
/// regions need the mode's MQ minimum and `-mbq`), its front end alone on threads gives the same
/// summary, it refuses any other `--flow-mode` value, and with `-O` it writes GATK's flow-mode
/// VCF, on one thread and on three.
#[test]
fn regions_binary_runs_flow_mode() {
    use std::process::Command;
    let dir = tempfile::tempdir().unwrap();
    let run = |case: &FlowCase, extra: &[&str]| {
        let o = Command::new(env!("CARGO_BIN_EXE_rgatk-hc-regions"))
            .arg("-R")
            .arg(root().join("tests/fixtures/hc").join(&case.reference))
            .arg("-I")
            .arg(flow_input(case))
            .args(extra)
            .output()
            .unwrap();
        (
            o.status.code(),
            String::from_utf8_lossy(&o.stderr).into_owned(),
        )
    };
    for name in ["flow_lowmq", "flow_noisy"] {
        let case = flow_cases().into_iter().find(|c| c.name == name).unwrap();
        let igv = dir.path().join(format!("{name}.igv"));
        let igv_arg = igv.to_str().unwrap();
        let (code, one) = run(
            &case,
            &["--flow-mode", "ADVANCED", "--assembly-region-out", igv_arg],
        );
        assert_eq!(code, Some(0), "{name}: {one}");
        assert!(
            std::fs::read(&igv).unwrap() == flow_golden(name, "igv"),
            "{name}: .igv differs from GATK's"
        );
        let (code, three) = run(&case, &["--flow-mode", "ADVANCED", "--threads", "3"]);
        assert_eq!(code, Some(0), "{name}: {three}");
        assert_eq!(one, three, "{name}: the threaded front end's summary");
    }
    let case = flow_cases().into_iter().next().unwrap();
    for bad in ["NONE", "STANDARD", "advanced"] {
        let (code, err) = run(&case, &["--flow-mode", bad]);
        assert_eq!(code, Some(2), "--flow-mode {bad}: {err}");
    }
    assert_eq!(case.name, "flow_basic");
    for threads in ["1", "3"] {
        let vcf = dir.path().join(format!("out.{threads}.vcf"));
        let (code, err) = run(
            &case,
            &[
                "--flow-mode",
                "ADVANCED",
                "-O",
                vcf.to_str().unwrap(),
                "--threads",
                threads,
            ],
        );
        assert_eq!(code, Some(0), "-O: {err}");
        assert!(
            std::fs::read(&vcf).unwrap() == flow_golden("flow_basic", "vcf"),
            "-O ({threads} threads): the VCF differs from GATK's"
        );
    }
}

/// A HaplotypeCaller run's front end follows `HcRunConfig::flow` on one thread and on several:
/// every region `run_with_region_stage` hands its stage, in span order, gives GATK's `.igv` on
/// the cases whose regions need the mode.
#[test]
fn run_front_end_follows_the_flow_config() {
    use std::sync::Mutex;

    use rgatk_hc::call_region::{AnnotationOptions, RegionCalls};
    use rgatk_hc::run::{run_with_region_stage, HcRunConfig, Tuning};

    let dir = tempfile::tempdir().unwrap();
    for name in ["flow_lowmq", "flow_noisy", "flow_noisy.mbq10", "flow_mq20"] {
        let case = flow_cases().into_iter().find(|c| c.name == name).unwrap();
        let reference =
            reference::open(&root().join("tests/fixtures/hc").join(&case.reference)).unwrap();
        let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
        for threads in [1, 2, 3, 8] {
            let config = HcRunConfig {
                reference: root().join("tests/fixtures/hc").join(&case.reference),
                input: flow_input(&case),
                read_index: None,
                intervals: intervals_of(&case.args),
                ploidy: case.ploidy,
                output: dir.path().join(format!("{name}.{threads}.vcf")),
                create_index: false,
                annotations: AnnotationOptions::default(),
                command_line: String::new(),
                add_output_vcf_command_line: true,
                threads: Threads::new(threads).unwrap(),
                cancel: CancelFlag::new(),
                gvcf: None,
                tuning: Tuning::default(),
                flow: Some(flow_config_of(&case.args)),
            };
            let regions = Mutex::new(Vec::new());
            run_with_region_stage(&config, |region| {
                regions.lock().unwrap().push(region.clone());
                Ok(RegionCalls::default())
            })
            .unwrap();
            let mut regions = regions.into_inner().unwrap();
            regions.sort_by_key(|r| (r.span.contig, r.span.start));
            let mut igv = Vec::new();
            write_igv_header(&mut igv).unwrap();
            for region in &regions {
                write_igv_rows(&mut igv, region, &names[region.span.contig]).unwrap();
            }
            let gatk = flow_golden(name, "igv");
            assert!(
                igv == gatk,
                "{name} ({threads} threads): .igv differs at {}",
                first_difference(&gatk, &igv)
            );
        }
    }
}
