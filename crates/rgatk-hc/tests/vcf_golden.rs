//! HaplotypeCaller VCF output against GATK 4.6.2.0 goldens.
//!
//! Every row of `tests/fixtures/hc/vcf_cases.tsv` was run through GATK by
//! `scripts/oracle/make-hc-vcf-cases.sh` (`-O <case>.vcf`, default annotations) on the committed
//! inputs of `tests/golden/hc/inputs/`; `tests/golden/hc/vcf/<case>.vcf` is GATK's VCF without
//! its `##GATKCommandLine` line. Each case here runs `rgatk-hc-regions -O`
//! (`run_haplotype_caller`: one `JavaRandom` shared by the downsampler and the QD fix-up, drawn
//! in GATK's order) on exactly those files, on one thread and on four, and requires the VCF to be
//! byte-identical to the golden.

mod common;

use std::fs;

use common::vcfcases::{cases, check_cases, golden, gvcf_golden, records, root};
use rgatk_hc::run_haplotype_caller;

/// A record line without its `QD=...;` INFO entry.
fn without_qd(record: &str) -> String {
    match record.find("QD=") {
        Some(i) => {
            let end = i + record[i..].find(';').map_or(record.len() - i, |j| j + 1);
            format!("{}{}", &record[..i], &record[end..])
        }
        None => record.to_string(),
    }
}

#[test]
fn vcf_matches_gatk_goldens() {
    let cases = cases();
    // 47 `ok` cases, 3 `fail:` cases (no output file is left behind)
    assert_eq!(cases.len(), 50, "vcf_cases.tsv");
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 4] {
        let (failures, total_records) = check_cases(&cases, dir.path(), threads, |config| {
            run_haplotype_caller(config)?;
            Ok(fs::read(&config.output).unwrap())
        });
        assert!(failures.is_empty(), "{}", failures.join("\n"));
        assert_eq!(total_records, 311, "golden records");
        for case in cases.iter().filter(|c| c.expect.starts_with("fail:")) {
            assert!(!dir.path().join(format!("{}.vcf", case.name)).exists());
        }
    }
}

/// The QD fix-up records of a golden: hom-alt calls whose raw QD (QUAL / FORMAT DP, the
/// AD-restricted depth GATK divides by for a hom-alt call) is at least 35, and whose printed QD
/// is not that value but a draw `30 + 3 * nextGaussian()` (here within 4 sigma of 30).
fn fixed_up_qds(vcf: &[u8]) -> usize {
    let mut n = 0;
    for r in records(vcf) {
        let f: Vec<&str> = r.split('\t').collect();
        let sample: Vec<&str> = f[9].split(':').collect();
        if sample[0] != "1/1" && sample[0] != "1" {
            continue;
        }
        let qual: f64 = f[5].parse().unwrap();
        let dp: f64 = sample[2].parse().unwrap();
        let qd: f64 = f[7]
            .split(';')
            .find_map(|kv| kv.strip_prefix("QD="))
            .unwrap()
            .parse()
            .unwrap();
        let raw = qual / dp;
        assert!(raw >= 35.0, "hom-alt record without a fix-up: {r}");
        assert!((qd - raw).abs() > 0.01 && (qd - 30.0).abs() <= 12.0, "{r}");
        n += 1;
    }
    n
}

/// What the goldens cover (checked on GATK's files, so a fixture change that loses a feature
/// fails here): QD fix-up draws in several regions of one run, a kept `*` allele, multi-allelic
/// sites (one from 8 alternate alleles), haploid genotypes, MQ below 60, and the `-AX
/// QualByDepth` run.
#[test]
fn goldens_cover_the_designed_features() {
    let deep = golden("deep_qd.p2", "vcf");
    assert_eq!(fixed_up_qds(&deep), 5);
    assert_eq!(fixed_up_qds(&golden("handoff.p2", "vcf")), 1);
    let span = golden("spandel.p2", "vcf");
    let stars = records(&span)
        .iter()
        .filter(|r| r.split('\t').nth(4).unwrap().contains('*'))
        .count();
    assert_eq!(stars, 1);
    let multi = golden("multiallelic.p2", "vcf");
    let multi_sites = records(&multi)
        .iter()
        .filter(|r| r.split('\t').nth(4).unwrap().contains(','))
        .count();
    assert_eq!(multi_sites, 3);
    // every ploidy-1 case: haploid GTs only
    let mut haploid_records = 0;
    for case in cases().iter().filter(|c| c.ploidy == 1) {
        for r in records(&golden(&case.name, "vcf")) {
            let gt = r.split('\t').nth(9).unwrap().split(':').next().unwrap();
            assert!(!gt.contains('/') && !gt.contains('|'), "{}: {r}", case.name);
            haploid_records += 1;
        }
    }
    assert_eq!(haploid_records, 39);
    // -AX QualByDepth: no QD line or key, and without the fix-up draws the downsampler keeps
    // other reads at the deep_qd start of 70 reads (a record there differs)
    let noqd = golden("deep_qd.noqd", "vcf");
    let text = String::from_utf8_lossy(&noqd);
    assert!(!text.contains("ID=QD,") && !text.contains("QD="));
    let same = records(&noqd)
        .iter()
        .zip(records(&deep))
        .filter(|(n, d)| without_qd(d) == **n)
        .count();
    assert_eq!(records(&noqd).len(), records(&deep).len());
    assert_eq!(same, records(&deep).len() - 1);
    let mq = golden("mq.p2", "vcf");
    assert!(records(&mq).iter().any(|r| !r.contains("MQ=60.00")));
}

/// The `##contig` IDs of a VCF header, in order.
fn header_contigs(vcf: &[u8]) -> Vec<&str> {
    std::str::from_utf8(vcf)
        .unwrap()
        .lines()
        .filter_map(|l| l.strip_prefix("##contig=<ID="))
        .map(|l| l.split(',').next().unwrap())
        .collect()
}

/// The record lines of a VCF, sorted.
fn sorted_records(vcf: &[u8]) -> Vec<&str> {
    let mut r = records(vcf);
    r.sort_unstable();
    r
}

/// The record contigs of a VCF, each run once, in file order.
fn record_contigs(vcf: &[u8]) -> Vec<&str> {
    let mut out: Vec<&str> = Vec::new();
    for r in records(vcf) {
        let c = r.split('\t').next().unwrap();
        if out.last() != Some(&c) {
            out.push(c);
        }
    }
    out
}

/// GATK matches the reads header to the reference by contig name (SequenceDictionaryUtils.java:
/// 110-112): a reads header that orders its contigs unlike the reference, adds one the reference
/// lacks or lacks one gives the original's records (the oracle's goldens, made from the fixtures
/// of scripts/oracle/make-hc-reorder-fixtures.sh). The output header lists the reads header's
/// contigs in its order; without -L the records follow that order (GATK traverses the reads
/// dictionary), with -L the reference's. GenotypeGVCFs keeps its input's order. The exceptions:
/// GVCF mode fails on a reads contig the reference lacks (gvcf/synthetic_extra.p2.error).
#[test]
fn gatk_matches_reads_contigs_by_name() {
    for (rev, orig, suite) in [
        ("synthetic_rev.p2", "synthetic.p2", "vcf"),
        ("synthetic_rev.cram", "synthetic.p2", "vcf"),
        ("pairs_rev.p2", "pairs.p2", "vcf"),
        ("synthetic_rev.p2", "synthetic.p2", "gvcf"),
        ("pairs_rev.p2", "pairs.p2", "gvcf"),
    ] {
        let (a, b) = if suite == "vcf" {
            (golden(rev, "vcf"), golden(orig, "vcf"))
        } else {
            (gvcf_golden(rev, "g.vcf"), gvcf_golden(orig, "g.vcf"))
        };
        assert_eq!(sorted_records(&a), sorted_records(&b), "{suite} {rev}");
        assert_ne!(header_contigs(&a), header_contigs(&b), "{suite} {rev}");
    }
    let rev = golden("synthetic_rev.p2", "vcf");
    assert_eq!(header_contigs(&rev), ["chr2", "chr1"]);
    assert_eq!(record_contigs(&rev), ["chr2", "chr1"]);
    let rev_l = golden("synthetic_rev.L", "vcf");
    assert_eq!(header_contigs(&rev_l), ["chr2", "chr1"]);
    assert_eq!(record_contigs(&rev_l), ["chr1", "chr2"]);
    let pairs = golden("pairs_rev.p2", "vcf");
    assert_eq!(
        header_contigs(&pairs),
        ["nref", "edge2", "edge1", "str1", "chrB", "chrA"]
    );
    assert_eq!(record_contigs(&pairs), ["chrB", "chrA"]);

    let extra = golden("synthetic_extra.p2", "vcf");
    let orig = golden("synthetic.p2", "vcf");
    assert_eq!(records(&extra), records(&orig));
    assert_eq!(header_contigs(&extra), ["chr0", "chr1", "chr2"]);
    let gvcf_error = String::from_utf8(gvcf_golden("synthetic_extra.p2", "error")).unwrap();
    assert!(gvcf_error.contains("Contig: chr0 not found in reference dictionary."));

    // chr2 only: chr2's records, and in GVCF mode no block on chr1
    for case in ["synthetic_chr2.p2", "synthetic_chr2.cram"] {
        let only = golden(case, "vcf");
        let want: Vec<&str> = records(&orig)
            .into_iter()
            .filter(|r| r.starts_with("chr2\t"))
            .collect();
        assert_eq!(records(&only), want, "{case}");
        assert_eq!(header_contigs(&only), ["chr2"], "{case}");
    }
    let only = gvcf_golden("synthetic_chr2.p2", "g.vcf");
    assert_eq!(record_contigs(&only), ["chr2"]);

    // flow mode and GenotypeGVCFs
    let flow = |c: &str| fs::read(root().join(format!("tests/golden/hc/flow/{c}.vcf"))).unwrap();
    let (a, b) = (flow("flow_basic_rev"), flow("flow_basic"));
    assert_eq!(sorted_records(&a), sorted_records(&b));
    assert_eq!(header_contigs(&a), ["flowB", "flowA"]);
    assert_eq!(record_contigs(&a), ["flowB", "flowA"]);
    let ggvcf = |c: &str| fs::read(root().join(format!("tests/golden/ggvcf/{c}.vcf"))).unwrap();
    let (a, b) = (ggvcf("hc.synthetic_rev.p2"), ggvcf("hc.synthetic.p2"));
    assert_eq!(sorted_records(&a), sorted_records(&b));
    assert_eq!(header_contigs(&a), ["chr2", "chr1"]);
    assert_eq!(record_contigs(&a), ["chr2", "chr1"]);
}
