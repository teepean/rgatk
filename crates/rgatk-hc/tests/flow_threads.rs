//! HaplotypeCaller `--flow-mode ADVANCED` on worker threads, VCF and `-ERC GVCF`: rgatk's own
//! BGZF output and its `.tbi` are the same bytes at every thread count, and the smallest reader
//! window changes nothing (the records are GATK's, `flow_golden.rs` and `flow_gvcf.rs`).

mod common;

use std::fs;

use common::flowcases::{
    first_difference, flow_case, flow_cases, flow_golden, flow_gvcf_cases, flow_gvcf_expected,
    flow_gvcf_run_config, flow_run_config, records, FlowCase,
};
use rgatk_hc::par::Window;
use rgatk_hc::run_haplotype_caller;
use rgatk_hc::HcRunConfig;

/// `flow_weak` (SUSP, FILTERED_HAPS and several regions) as `.vcf.gz` with its `.tbi` at 1, 2, 3
/// and 8 threads: the same bytes, and the records GATK's.
#[test]
fn flow_bgzf_bytes_identical_across_threads() {
    let case = flow_case("flow_weak");
    bgzf_bytes_identical_across_threads(
        &case,
        "vcf.gz",
        &flow_golden("flow_weak", "vcf"),
        |d, t| flow_run_config(&case, d, "vcf.gz", t),
    );
}

/// `flow_weak.g` (a genotyped region with SUSP and FILTERED_HAPS, flanks and blocks) as
/// `.g.vcf.gz` with its `.tbi` at 1, 2, 3 and 8 threads: the same bytes, and GATK's gVCF.
#[test]
fn flow_gvcf_bgzf_bytes_identical_across_threads() {
    let case = flow_case("flow_weak.g");
    bgzf_bytes_identical_across_threads(&case, "g.vcf.gz", &flow_gvcf_expected(&case), |d, t| {
        flow_gvcf_run_config(&case, d, "g.vcf.gz", t)
    });
}

/// `case` run by `config(dir, threads)` (writing `<dir>/<case>.<ext>`, BGZF with a `.tbi`) at 1,
/// 2, 3 and 8 threads: its text is `gatk`, and its `.gz` and `.tbi` are 1 thread's bytes.
fn bgzf_bytes_identical_across_threads(
    case: &FlowCase,
    ext: &str,
    gatk: &[u8],
    config: impl Fn(&std::path::Path, usize) -> HcRunConfig,
) {
    let mut first: Option<(Vec<u8>, Vec<u8>)> = None;
    for threads in [1, 2, 3, 8] {
        let dir = tempfile::tempdir().unwrap();
        let config = config(dir.path(), threads);
        run_haplotype_caller(&config).unwrap();
        let gz = fs::read(&config.output).unwrap();
        let tbi = fs::read(dir.path().join(format!("{}.{ext}.tbi", case.name))).unwrap();
        let mut text = Vec::new();
        std::io::Read::read_to_end(&mut noodles::bgzf::io::Reader::new(&gz[..]), &mut text)
            .unwrap();
        assert!(
            text == gatk,
            "{} ({threads} threads): differs at {}",
            case.name,
            first_difference(gatk, &text)
        );
        match &first {
            None => first = Some((gz, tbi)),
            Some((g, t)) => {
                assert!(
                    *g == gz,
                    "{} ({threads} threads): the .{ext} differs from 1 thread's",
                    case.name
                );
                assert!(
                    *t == tbi,
                    "{} ({threads} threads): the .tbi differs from 1 thread's",
                    case.name
                );
            }
        }
    }
}

/// Every `ok` row with a reader window of one byte and one region: GATK's records at 3 and 8
/// threads.
#[test]
fn flow_small_window_same_output() {
    let dir = tempfile::tempdir().unwrap();
    let mut compared = 0;
    for threads in [3, 8] {
        for case in flow_cases().iter().filter(|c| c.expect == "ok") {
            let mut config = flow_run_config(case, dir.path(), "vcf", threads);
            config.tuning.window = Window {
                result_bytes: 1,
                max_regions: 1,
            };
            run_haplotype_caller(&config).unwrap_or_else(|e| panic!("{}: {e}", case.name));
            let ours = fs::read(&config.output).unwrap();
            let gatk = flow_golden(&case.name, "vcf");
            assert!(
                ours == gatk,
                "{} ({threads} threads): differs at {}",
                case.name,
                first_difference(&gatk, &ours)
            );
            compared += records(&gatk).len();
        }
    }
    assert_eq!(compared, 2 * 198, "golden records");
}

/// Every exit-0 GVCF row (`ok`, `ok+note`) with a reader window of one byte and one region: the
/// gVCF `flow_gvcf.rs` expects, at 3 and 8 threads.
#[test]
fn flow_gvcf_small_window_same_output() {
    let dir = tempfile::tempdir().unwrap();
    let mut compared = 0;
    for threads in [3, 8] {
        for case in flow_gvcf_cases()
            .iter()
            .filter(|c| c.expect == "ok" || c.expects_note())
        {
            let mut config = flow_gvcf_run_config(case, dir.path(), "g.vcf", threads);
            config.tuning.window = Window {
                result_bytes: 1,
                max_regions: 1,
            };
            run_haplotype_caller(&config).unwrap_or_else(|e| panic!("{}: {e}", case.name));
            let ours = fs::read(&config.output).unwrap();
            let want = flow_gvcf_expected(case);
            assert!(
                ours == want,
                "{} ({threads} threads): differs at {}",
                case.name,
                first_difference(&want, &ours)
            );
            compared += 1;
        }
    }
    assert_eq!(compared, 2 * 36, "exit-0 GVCF rows");
}
