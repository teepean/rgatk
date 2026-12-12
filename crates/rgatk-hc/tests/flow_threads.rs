//! HaplotypeCaller `--flow-mode ADVANCED` on worker threads: rgatk's own BGZF output and its
//! `.tbi` are the same bytes at every thread count, and the smallest reader window changes
//! nothing (the records are GATK's, `flow_golden.rs`).

mod common;

use std::fs;

use common::flowcases::{
    first_difference, flow_case, flow_cases, flow_golden, flow_run_config, records,
};
use rgatk_hc::par::Window;
use rgatk_hc::run_haplotype_caller;

/// `flow_weak` (SUSP, FILTERED_HAPS and several regions) as `.vcf.gz` with its `.tbi` at 1, 2, 3
/// and 8 threads: the same bytes, and the records GATK's.
#[test]
fn flow_bgzf_bytes_identical_across_threads() {
    let case = flow_case("flow_weak");
    let mut first: Option<(Vec<u8>, Vec<u8>)> = None;
    for threads in [1, 2, 3, 8] {
        let dir = tempfile::tempdir().unwrap();
        let config = flow_run_config(&case, dir.path(), "vcf.gz", threads);
        run_haplotype_caller(&config).unwrap();
        let gz = fs::read(&config.output).unwrap();
        let tbi = fs::read(dir.path().join("flow_weak.vcf.gz.tbi")).unwrap();
        let mut text = Vec::new();
        std::io::Read::read_to_end(&mut noodles::bgzf::io::Reader::new(&gz[..]), &mut text)
            .unwrap();
        let gatk = flow_golden("flow_weak", "vcf");
        assert!(
            text == gatk,
            "{threads} threads: differs at {}",
            first_difference(&gatk, &text)
        );
        match &first {
            None => first = Some((gz, tbi)),
            Some((g, t)) => {
                assert!(
                    *g == gz,
                    "{threads} threads: the .vcf.gz differs from 1 thread's"
                );
                assert!(
                    *t == tbi,
                    "{threads} threads: the .tbi differs from 1 thread's"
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
    assert_eq!(compared, 2 * 130, "golden records");
}
