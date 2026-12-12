//! HaplotypeCaller on worker threads: the VCF is GATK's for every thread count and every worker
//! timing, the first error in region order wins, a worker's panic reaches the caller, and no
//! thread outlives the run.
//!
//! The draws from the run's one generator are the delicate part: in `handoff`, `deep_qd` and
//! `lookahead` a downsampled alignment start (> 50 reads) is pulled right around a region whose
//! call draws a QD fix-up (QD >= 35), so a downsampler draw taken before the ordered stage has
//! finished the regions already handed out, or after it has gone past a later one, changes a
//! record. `spandel` has a `*` allele whose call reads the deletion queue in the ordered stage.
//!
//! In GVCF mode the ordered stage also finishes every region whose events carry a `*` allele (its
//! calls, `containsCalls`, phasing and variant-span reference model depend on the queue), and
//! runs the block combiner, whose open block and deletion marker cross regions.

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex};
use std::time::Duration;

use common::vcfcases::{
    case, cases, check_cases, config, golden, golden_exit, gvcf_case, gvcf_cases, gvcf_golden, Case,
};
use common::XorShift64;
use rgatk_common::reference;
use rgatk_hc::call_region::{call_region, AnnotationOptions, RegionCalls};
use rgatk_hc::gvcf::region::{call_region_gvcf, GvcfPending, GvcfRegionOutput};
use rgatk_hc::read_likelihood_engine::LikelihoodSplit;
use rgatk_hc::run::{
    run_gvcf_with_region_stage, run_gvcf_with_region_stage_for_reads, run_with_active_region_stage,
    run_with_region_stage,
};
use rgatk_hc::{run_haplotype_caller, AssemblyRegion, HcError, HcRunConfig, ReadSource};

#[test]
fn every_case_matches_its_golden_at_2_3_and_8_threads() {
    let cases = cases();
    let dir = tempfile::tempdir().unwrap();
    for threads in [2, 3, 8] {
        let (failures, total_records) = check_cases(&cases, dir.path(), threads, |config| {
            run_haplotype_caller(config)?;
            Ok(fs::read(&config.output).unwrap())
        });
        assert!(failures.is_empty(), "{}", failures.join("\n"));
        assert_eq!(total_records, 311, "golden records");
    }
}

/// Every VCF and GVCF case with every region's read likelihoods split into one read per unit
/// (so idle workers compute most regions' likelihoods with their owner): GATK's bytes at 2, 3 and
/// 8 threads.
#[test]
fn every_case_matches_its_golden_when_every_region_is_split() {
    let dir = tempfile::tempdir().unwrap();
    for (suite, cases, golden_records) in [("VCF", cases(), 311), ("GVCF", gvcf_cases(), 12170)] {
        for threads in [2, 3, 8] {
            let (failures, total_records) = check_cases(&cases, dir.path(), threads, |config| {
                let mut config = config.clone();
                config.tuning.split = LikelihoodSplit {
                    min_work: 0,
                    unit_work: 1,
                };
                run_haplotype_caller(&config)?;
                Ok(fs::read(&config.output).unwrap())
            });
            assert!(failures.is_empty(), "{suite}: {}", failures.join("\n"));
            assert_eq!(total_records, golden_records, "{suite} golden records");
        }
    }
}

/// Every VCF and GVCF case with a window budget of one byte (the reader hands out a region only
/// when no result waits for the ordered stage, or every region handed out is finished): GATK's
/// bytes at 3 threads.
#[test]
fn every_case_matches_its_golden_with_a_one_byte_window() {
    let dir = tempfile::tempdir().unwrap();
    for (suite, cases, golden_records) in [("VCF", cases(), 311), ("GVCF", gvcf_cases(), 12170)] {
        let (failures, total_records) = check_cases(&cases, dir.path(), 3, |config| {
            let mut config = config.clone();
            config.tuning.window.result_bytes = 1;
            run_haplotype_caller(&config)?;
            Ok(fs::read(&config.output).unwrap())
        });
        assert!(failures.is_empty(), "{suite}: {}", failures.join("\n"));
        assert_eq!(total_records, golden_records, "{suite} golden records");
    }
}

/// The number of BGZF blocks in `bytes`, the EOF block included (each block's BSIZE field gives
/// its length).
fn bgzf_blocks(bytes: &[u8]) -> usize {
    let (mut at, mut blocks) = (0, 0);
    while at < bytes.len() {
        at += u16::from_le_bytes([bytes[at + 16], bytes[at + 17]]) as usize + 1;
        blocks += 1;
    }
    blocks
}

/// Every VCF and GVCF case written as BGZF (`.vcf.gz`, `.g.vcf.gz`) without the dated command
/// line, at 1 thread (the synchronous writer) and at 3 and 8 (the writer pipeline, with 1 and 2
/// compressors): the same `.gz` and `.tbi` bytes, or the same error.
#[test]
fn bgzf_bytes_are_the_same_at_every_thread_count() {
    let all: Vec<Case> = cases().into_iter().chain(gvcf_cases()).collect();
    let (mut compared, mut several_blocks) = (0, 0);
    for case in &all {
        let file = format!("{}.{}.gz", case.name, case.suite.ext());
        let mut outcomes = Vec::new();
        for threads in [1, 3, 8] {
            let dir = tempfile::tempdir().unwrap();
            let mut config = config(case, dir.path(), threads);
            config.output = dir.path().join(&file);
            config.add_output_vcf_command_line = false;
            let outcome = run_haplotype_caller(&config)
                .map(|_| {
                    let tbi = dir.path().join(format!("{file}.tbi"));
                    (fs::read(&config.output).unwrap(), fs::read(tbi).unwrap())
                })
                .map_err(|e| e.to_string());
            outcomes.push(outcome);
        }
        let name = &case.name;
        assert!(
            outcomes[1] == outcomes[0],
            "{name}: 3 threads differ from 1"
        );
        assert!(
            outcomes[2] == outcomes[0],
            "{name}: 8 threads differ from 1"
        );
        assert_eq!(outcomes[0].is_ok(), golden_exit(case) == 0, "{name}");
        if let Ok((gz, _)) = &outcomes[0] {
            compared += 1;
            if bgzf_blocks(gz) > 2 {
                several_blocks += 1;
            }
        }
    }
    let expected = all.iter().filter(|c| golden_exit(c) == 0).count();
    assert_eq!(compared, expected, "cases compared");
    assert!(several_blocks > 0, "no case spans a block boundary");
}

/// The reads header of `case` (the region stage needs it).
fn reads_header(case: &Case) -> noodles::sam::Header {
    let config = config(case, Path::new("."), 1);
    let reference = reference::open(&config.reference).unwrap();
    ReadSource::open(&config.input, None, &reference)
        .unwrap()
        .header()
        .clone()
}

/// The regions of a run in traversal order, by (contig, start), from a one-thread run whose
/// region stage records them.
fn region_order(config: &HcRunConfig) -> HashMap<(usize, i32), usize> {
    let mut one = config.clone();
    one.threads = rgatk_common::threads::Threads::ONE;
    let seen = Mutex::new(Vec::new());
    run_with_region_stage(&one, |r| {
        seen.lock().unwrap().push((r.span.contig, r.span.start));
        Ok(RegionCalls::default())
    })
    .unwrap();
    let seen = seen.into_inner().unwrap();
    let order: HashMap<_, _> = seen.iter().enumerate().map(|(i, &k)| (k, i)).collect();
    assert_eq!(order.len(), seen.len(), "region starts are unique");
    order
}

/// Workers finishing in any order: every region stage sleeps a pseudo-random 0-3 ms first.
/// Once with every region on the workers, once with the empty ones (inactive, no reads)
/// bypassing them as in a normal run, so those overtake the slow ones.
#[test]
fn delayed_workers_keep_gatk_order() {
    let dir = tempfile::tempdir().unwrap();
    for name in ["handoff.p2", "deep_qd.p2", "spandel.p2", "lookahead.p2"] {
        let case = case(name);
        let header = reads_header(&case);
        let golden = golden(name, "vcf");
        for bypass in [false, true] {
            for seed in 1..=20u64 {
                let config = config(&case, dir.path(), 8);
                let rng = Mutex::new(XorShift64::new(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                let stage = |region: &AssemblyRegion| {
                    let ms = rng.lock().unwrap().next_u64() % 4;
                    std::thread::sleep(Duration::from_millis(ms));
                    call_region(region, &header, config.ploidy, config.annotations)
                };
                if bypass {
                    run_with_active_region_stage(&config, stage)
                } else {
                    run_with_region_stage(&config, stage)
                }
                .unwrap_or_else(|e| panic!("{name} bypass {bypass} seed {seed}: {e}"));
                let vcf = fs::read(&config.output).unwrap();
                assert!(
                    vcf == golden,
                    "{name} bypass {bypass} seed {seed}: {}",
                    common::vcfcases::first_difference(&golden, &vcf)
                );
            }
        }
    }
}

/// GVCF mode with workers finishing in any order (every region stage sleeps a pseudo-random 0-3
/// ms first; once with every region on the workers, once with the regions without reads
/// bypassing them): GATK's GVCF every time. `spandel.p2` and `spandel_queue.*` hold regions
/// finished in the ordered stage (`*` kept by a deletion of the same region, of an earlier region,
/// or by a call's `<NON_REF>` pseudo-deletion), `deletion_cross_region.split.p2` a deletion whose
/// marker drops the next region's sites, `allref.p2` and `deep_qd.p2` downsampled starts (the
/// reader's draws) and blocks across many regions.
#[test]
fn delayed_gvcf_workers_keep_gatk_order() {
    let dir = tempfile::tempdir().unwrap();
    for name in [
        "spandel.p2",
        "spandel_queue.split.p2",
        "spandel_queue.split.p1",
        "spandel_queue.p2",
        "deletion_cross_region.split.p2",
        "allref.p2",
        "deep_qd.p2",
    ] {
        let case = gvcf_case(name);
        let header = reads_header(&case);
        let golden = gvcf_golden(name, "g.vcf");
        for bypass in [false, true] {
            for seed in 1..=10u64 {
                let config = config(&case, dir.path(), 8);
                let options = AnnotationOptions {
                    gvcf: true,
                    ..config.annotations
                };
                let rng = Mutex::new(XorShift64::new(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15)));
                let stage = |region: &AssemblyRegion| {
                    let ms = rng.lock().unwrap().next_u64() % 4;
                    std::thread::sleep(Duration::from_millis(ms));
                    call_region_gvcf(region, &header, config.ploidy, options)
                };
                if bypass {
                    run_gvcf_with_region_stage_for_reads(&config, stage)
                } else {
                    run_gvcf_with_region_stage(&config, stage)
                }
                .unwrap_or_else(|e| panic!("{name} bypass {bypass} seed {seed}: {e}"));
                let gvcf = fs::read(&config.output).unwrap();
                assert!(
                    gvcf == golden,
                    "{name} bypass {bypass} seed {seed}: {}",
                    common::vcfcases::first_difference(&golden, &gvcf)
                );
            }
        }
    }
}

/// A slow region at the head of the order does not stop the workers: while region 0 waits,
/// the other workers finish later regions, beyond a window of a few per thread. Every region
/// goes to the workers here; `snv_indel` has no downsampled start, whose draw would (rightly)
/// wait for region 0. At 2 threads a window of 2 x threads regions counted until the ordered
/// stage passes them (plan 5's first version) lets only 3 regions past the head; the test needs
/// 40.
#[test]
fn a_slow_head_region_does_not_stall_the_workers() {
    let dir = tempfile::tempdir().unwrap();
    let case = case("snv_indel.p2");
    let config = config(&case, dir.path(), 2);
    let order = region_order(&config);
    assert!(order.len() > 40, "{} regions", order.len());
    let done = (Mutex::new(0usize), Condvar::new());
    run_with_region_stage(&config, |r| {
        if order[&(r.span.contig, r.span.start)] == 0 {
            let (count, cv) = &done;
            let (count, timeout) = cv
                .wait_timeout_while(count.lock().unwrap(), Duration::from_secs(20), |n| *n < 40)
                .unwrap();
            assert!(
                !timeout.timed_out(),
                "only {} later regions finished while region 0 waited",
                *count
            );
        } else {
            *done.0.lock().unwrap() += 1;
            done.1.notify_all();
        }
        Ok(RegionCalls::default())
    })
    .unwrap();
}

/// A case with at least 20 regions, its configuration at 8 threads and its region order.
fn many_regions(dir: &Path) -> (HcRunConfig, HashMap<(usize, i32), usize>) {
    let case = case("dense_haps.p2");
    let config = config(&case, dir, 8);
    let order = region_order(&config);
    assert!(order.len() >= 20, "{} regions", order.len());
    (config, order)
}

/// Region stage calls running, and started in all.
#[derive(Default)]
struct Calls {
    running: AtomicUsize,
    started: AtomicUsize,
}

impl Calls {
    fn enter(&self) {
        self.running.fetch_add(1, Ordering::SeqCst);
        self.started.fetch_add(1, Ordering::SeqCst);
    }

    fn leave(&self) {
        self.running.fetch_sub(1, Ordering::SeqCst);
    }

    /// No call is running, and none starts later.
    fn assert_all_stopped(&self) {
        assert_eq!(
            self.running.load(Ordering::SeqCst),
            0,
            "a region stage still runs"
        );
        let started = self.started.load(Ordering::SeqCst);
        std::thread::sleep(Duration::from_millis(50));
        assert_eq!(
            self.started.load(Ordering::SeqCst),
            started,
            "a region stage started after the run returned"
        );
    }
}

/// Region 5 fails slowly, every later region fails at once: region 5's error is returned, and
/// every thread has stopped.
#[test]
fn the_first_error_in_region_order_wins() {
    let dir = tempfile::tempdir().unwrap();
    let (config, order) = many_regions(dir.path());
    let calls = Calls::default();
    let err = run_with_region_stage(&config, |r| {
        calls.enter();
        let i = order[&(r.span.contig, r.span.start)];
        let out = match i {
            5 => {
                std::thread::sleep(Duration::from_millis(40));
                Err(HcError::Variant(format!("injected in region {i}")))
            }
            i if i > 5 => Err(HcError::Variant(format!("injected in region {i}"))),
            _ => Ok(RegionCalls::default()),
        };
        calls.leave();
        out
    })
    .unwrap_err();
    assert_eq!(err.to_string(), "injected in region 5");
    calls.assert_all_stopped();
}

/// A worker's panic is raised on the calling thread with its message when its region's turn
/// comes, ahead of later regions' errors; every thread has stopped.
#[test]
fn a_worker_panic_is_raised_with_its_message() {
    let dir = tempfile::tempdir().unwrap();
    let (config, order) = many_regions(dir.path());
    let calls = Calls::default();
    let ran = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        run_with_region_stage(&config, |r| {
            calls.enter();
            let i = order[&(r.span.contig, r.span.start)];
            if i == 7 {
                std::thread::sleep(Duration::from_millis(20));
                calls.leave();
                panic!("boom in region {i}");
            }
            calls.leave();
            if i > 7 {
                return Err(HcError::Variant(format!("injected in region {i}")));
            }
            Ok(RegionCalls::default())
        })
    }));
    let payload = ran.expect_err("the panic reaches the caller");
    let message = payload
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()));
    assert_eq!(message.as_deref(), Some("boom in region 7"));
    calls.assert_all_stopped();
}

/// Cancelling stops a run whose workers are busy: `Interrupted`, every thread stopped.
#[test]
fn cancel_stops_the_run() {
    let dir = tempfile::tempdir().unwrap();
    let (config, _) = many_regions(dir.path());
    let calls = Calls::default();
    let err = run_with_region_stage(&config, |_| {
        calls.enter();
        if calls.started.load(Ordering::SeqCst) == 3 {
            config.cancel.cancel();
        }
        std::thread::sleep(Duration::from_millis(5));
        calls.leave();
        Ok(RegionCalls::default())
    })
    .unwrap_err();
    assert!(matches!(err, HcError::Interrupted), "{err}");
    calls.assert_all_stopped();
}

// ------------------------------------------------------------------ GVCF failure paths

/// The regions of a GVCF run in traversal order, by (contig, start): a one-thread run whose
/// region stage records them.
fn gvcf_region_order(config: &HcRunConfig) -> HashMap<(usize, i32), usize> {
    let mut one = config.clone();
    one.threads = rgatk_common::threads::Threads::ONE;
    let seen = Mutex::new(Vec::new());
    run_gvcf_with_region_stage(&one, |r| {
        seen.lock().unwrap().push((r.span.contig, r.span.start));
        Ok(GvcfRegionOutput::default())
    })
    .unwrap();
    let seen = seen.into_inner().unwrap();
    let order: HashMap<_, _> = seen.iter().enumerate().map(|(i, &k)| (k, i)).collect();
    assert_eq!(order.len(), seen.len(), "region starts are unique");
    order
}

/// The file names in `dir`, sorted.
fn names_in(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// A region order (see [`gvcf_region_order`]).
type RegionOrder = HashMap<(usize, i32), usize>;

/// The real GVCF region stage of a case.
type RealGvcfStage = Box<dyn Fn(&AssemblyRegion) -> Result<GvcfRegionOutput, HcError> + Sync>;

/// The region whose stage fails (GVCF failure tests): late enough that earlier regions' items
/// went through the ordered stage and the block combiner.
const GVCF_FAILING_REGION: usize = 5;

/// `allref.p2` in GVCF mode at `threads`, writing `file` into the empty directory `out`, with its
/// region order and the real region stage.
fn gvcf_failure_case(
    out: &Path,
    file: &str,
    threads: usize,
) -> (HcRunConfig, RegionOrder, RealGvcfStage) {
    let case = gvcf_case("allref.p2");
    let header = reads_header(&case);
    let mut config = config(&case, out, threads);
    config.output = out.join(file);
    let order = gvcf_region_order(&config);
    assert!(
        order.len() > GVCF_FAILING_REGION + 3,
        "{} regions",
        order.len()
    );
    for f in names_in(out) {
        fs::remove_file(out.join(f)).unwrap();
    }
    let (ploidy, options) = (
        config.ploidy,
        AnnotationOptions {
            gvcf: true,
            ..config.annotations
        },
    );
    let real: RealGvcfStage =
        Box::new(move |r: &AssemblyRegion| call_region_gvcf(r, &header, ploidy, options));
    (config, order, real)
}

/// GVCF mode, at 1 and 4 threads, plain and BGZF: region 5 fails slowly (as an error of the
/// region stage, or as a `Failed` item of its output) while every later region fails at once;
/// region 5's error is returned, every thread has stopped, and neither the output, its index nor
/// a temporary file is left.
#[test]
fn gvcf_the_first_error_in_region_order_wins_and_leaves_nothing() {
    for threads in [1, 4] {
        for file in ["o.g.vcf", "o.g.vcf.gz"] {
            for as_item in [false, true] {
                let out = tempfile::tempdir().unwrap();
                let (config, order, real) = gvcf_failure_case(out.path(), file, threads);
                let calls = Calls::default();
                let err = run_gvcf_with_region_stage(&config, |r| {
                    calls.enter();
                    let i = order[&(r.span.contig, r.span.start)];
                    let injected = || HcError::Variant(format!("injected in region {i}"));
                    let result = match i {
                        GVCF_FAILING_REGION => {
                            std::thread::sleep(Duration::from_millis(40));
                            if as_item {
                                let mut o = real(r);
                                if let Ok(o) = &mut o {
                                    o.items.push(GvcfPending::Failed(Box::new(injected())));
                                }
                                o
                            } else {
                                Err(injected())
                            }
                        }
                        i if i > GVCF_FAILING_REGION => Err(injected()),
                        _ => real(r),
                    };
                    calls.leave();
                    result
                })
                .unwrap_err();
                let what = format!("threads {threads} {file} as item {as_item}");
                assert_eq!(
                    err.to_string(),
                    format!("injected in region {GVCF_FAILING_REGION}"),
                    "{what}"
                );
                calls.assert_all_stopped();
                assert!(names_in(out.path()).is_empty(), "{what}");
            }
        }
    }
}

/// GVCF mode, at 1 and 4 threads: a region stage's panic reaches the caller with its message
/// ahead of later regions' errors, every thread has stopped, and no file is left.
#[test]
fn gvcf_a_worker_panic_is_raised_and_leaves_nothing() {
    for threads in [1, 4] {
        for file in ["o.g.vcf", "o.g.vcf.gz"] {
            let out = tempfile::tempdir().unwrap();
            let (config, order, real) = gvcf_failure_case(out.path(), file, threads);
            let calls = Calls::default();
            let ran = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                run_gvcf_with_region_stage(&config, |r| {
                    calls.enter();
                    let i = order[&(r.span.contig, r.span.start)];
                    if i == GVCF_FAILING_REGION {
                        std::thread::sleep(Duration::from_millis(20));
                        calls.leave();
                        panic!("boom in region {i}");
                    }
                    let result = if i > GVCF_FAILING_REGION {
                        Err(HcError::Variant(format!("injected in region {i}")))
                    } else {
                        real(r)
                    };
                    calls.leave();
                    result
                })
            }));
            let payload = ran.expect_err("the panic reaches the caller");
            let message = payload
                .downcast_ref::<String>()
                .cloned()
                .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()));
            assert_eq!(
                message,
                Some(format!("boom in region {GVCF_FAILING_REGION}")),
                "threads {threads} {file}"
            );
            calls.assert_all_stopped();
            assert!(names_in(out.path()).is_empty(), "threads {threads} {file}");
        }
    }
}

/// GVCF mode, at 1 and 4 threads: cancelling during the run gives `Interrupted`, every thread
/// stopped, and no file left.
#[test]
fn gvcf_cancel_stops_the_run_and_leaves_nothing() {
    for threads in [1, 4] {
        for file in ["o.g.vcf", "o.g.vcf.gz"] {
            let out = tempfile::tempdir().unwrap();
            let (config, order, real) = gvcf_failure_case(out.path(), file, threads);
            let calls = Calls::default();
            let err = run_gvcf_with_region_stage(&config, |r| {
                calls.enter();
                if order[&(r.span.contig, r.span.start)] == GVCF_FAILING_REGION {
                    config.cancel.cancel();
                }
                let result = real(r);
                calls.leave();
                result
            })
            .unwrap_err();
            assert!(
                matches!(err, HcError::Interrupted),
                "threads {threads} {file}: {err}"
            );
            calls.assert_all_stopped();
            assert!(names_in(out.path()).is_empty(), "threads {threads} {file}");
        }
    }
}
