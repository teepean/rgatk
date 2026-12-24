//! HaplotypeCaller `-ERC GVCF` output against GATK 4.6.2.0 goldens: regions without calls,
//! active regions with calls (left flank, variant span and right flank, and the whole-region
//! fallback when no call has a called genotype), and regions whose events carry a `*` allele
//! (finished by the ordered stage against the run-wide upstream-deletion queue).
//!
//! Every row of `tests/fixtures/hc/gvcf_cases.tsv` was run through GATK by
//! `scripts/oracle/make-hc-gvcf-cases.sh` (`-O <case>.g.vcf`) on the committed inputs of
//! `tests/golden/hc/inputs/`; `tests/golden/hc/gvcf/<case>.g.vcf` is GATK's GVCF without its
//! `##GATKCommandLine` line. Each case here runs `run_haplotype_caller` with the case's GVCF
//! options on exactly those files, on 1, 2, 3 and 8 threads, and requires the GVCF to be
//! byte-identical to the golden; a case GATK fails must fail with GATK's message and leave no
//! output file.

mod common;

use std::fs;

use common::vcfcases::{check_cases, config, gvcf_case, gvcf_cases, gvcf_golden, records};
use rgatk_hc::run_haplotype_caller;

#[test]
fn gvcf_matches_gatk_goldens() {
    let cases = gvcf_cases();
    // 90 `ok` cases (32 without calls, 6 with `*` alleles), 6 `fail:` cases (malformed bands, a
    // reads contig the reference lacks; no output file is left behind)
    assert_eq!(cases.len(), 96, "gvcf_cases.tsv");
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 2, 3, 8] {
        let (failures, total_records) = check_cases(&cases, dir.path(), threads, |config| {
            run_haplotype_caller(config)?;
            Ok(fs::read(&config.output).unwrap())
        });
        assert!(failures.is_empty(), "{}", failures.join("\n"));
        assert_eq!(total_records, GOLDEN_RECORDS, "golden records");
        for case in cases.iter().filter(|c| c.expect.starts_with("fail:")) {
            assert!(!dir.path().join(format!("{}.g.vcf", case.name)).exists());
        }
    }
}

/// The records of all `ok` goldens.
const GOLDEN_RECORDS: usize = 13461;

/// The fixtures of the cases with `*` alleles (`spandel`, `gvcf_spandel_queue`).
fn with_span_deletions(case: &common::vcfcases::Case) -> bool {
    case.fixture.contains("spandel")
}

/// The fixtures of the cases without calls (the first section of `gvcf_cases.tsv`).
fn without_calls(case: &common::vcfcases::Case) -> bool {
    case.fixture.starts_with("refm_") || case.fixture == "gvcf_allref" || case.fixture == "adaptor"
}

/// The record of `vcf` at `contig:pos`.
fn record_at<'a>(vcf: &'a [u8], contig: &str, pos: i32) -> Option<&'a str> {
    let prefix = format!("{contig}\t{pos}\t");
    records(vcf).into_iter().find(|r| r.starts_with(&prefix))
}

/// The call (non-block) records of `vcf`.
fn calls(vcf: &[u8]) -> Vec<&str> {
    records(vcf)
        .into_iter()
        .filter(|r| !r.split('\t').nth(7).unwrap().starts_with("END="))
        .collect()
}

/// `(contig, start, END)` of a GVCF block record.
fn block(r: &str) -> (String, i32, i32) {
    let f: Vec<&str> = r.split('\t').collect();
    let end = f[7]
        .split(';')
        .find_map(|kv| kv.strip_prefix("END="))
        .unwrap_or_else(|| panic!("not a block: {r}"))
        .parse()
        .unwrap();
    (f[0].to_string(), f[1].parse().unwrap(), end)
}

/// What the goldens cover (checked on GATK's files, so a fixture change that loses a feature
/// fails here): blocks only (no calls); a block running over several assembly regions (longer
/// than the 300-base region limit); whole uncovered contigs as one block each; a block starting
/// on an `N`; `-L` gaps breaking blocks; `--floor-blocks` blocks without PL or MIN_DP; and the
/// band lines of the custom bands.
#[test]
fn goldens_cover_the_designed_features() {
    for case in gvcf_cases()
        .iter()
        .filter(|c| c.expect == "ok" && without_calls(c))
    {
        let g = gvcf_golden(&case.name, "g.vcf");
        for r in records(&g) {
            assert!(
                r.contains("\t<NON_REF>\t") && r.contains("END="),
                "{}: {r}",
                case.name
            );
        }
    }
    let p2 = gvcf_golden("allref.p2", "g.vcf");
    let blocks: Vec<_> = records(&p2).iter().map(|r| block(r)).collect();
    assert!(blocks
        .iter()
        .any(|(c, s, e)| c == "chrA" && e - s + 1 > 600 && *s > 1));
    for (contig, len) in [("chrB", 1500), ("str1", 4000), ("edge2", 260)] {
        assert!(blocks.contains(&(contig.to_string(), 1, len)), "{contig}");
    }
    let n = gvcf_golden("allref.nstretch", "g.vcf");
    let first = records(&n)[0];
    assert!(first.starts_with("nref\t700\t.\tN\t<NON_REF>"), "{first}");
    let gap = gvcf_golden("allref.gap", "g.vcf");
    let gap_blocks: Vec<_> = records(&gap).iter().map(|r| block(r)).collect();
    assert!(gap_blocks.iter().any(|b| b.2 == 500));
    assert!(gap_blocks.iter().any(|b| b.1 == 800));
    let floor = gvcf_golden("allref.floor", "g.vcf");
    for r in records(&floor) {
        let format = r.split('\t').nth(8).unwrap();
        assert_eq!(format, "GT:DP:GQ", "{r}");
    }
    let wgse = String::from_utf8(gvcf_golden("allref.wgse.p2", "g.vcf")).unwrap();
    assert_eq!(wgse.matches("##GVCFBlock").count(), 5);
}

/// In GVCF mode only the downsampler draws from the run's generator, on the reader (reader-only
/// mode with threads): `allref.p2` has two alignment starts of more than 50 reads on edge1, both
/// downsampled, with GATK's records at any thread count (the goldens above) and the same draws.
#[test]
fn the_downsampler_draws_in_gvcf_mode() {
    let dir = tempfile::tempdir().unwrap();
    let mut events = Vec::new();
    for threads in [1, 2, 4] {
        let c = config(&gvcf_case("allref.p2"), dir.path(), threads);
        let summary = run_haplotype_caller(&c).unwrap();
        assert_eq!(summary.downsampled_starts, 2, "{threads} threads");
        assert_eq!(summary.active, 0);
        assert_eq!(
            fs::read(&c.output).unwrap(),
            gvcf_golden("allref.p2", "g.vcf")
        );
        events.push(summary.downsample_events);
    }
    assert!(events.windows(2).all(|w| w[0] == w[1]));
}

/// What the goldens with calls but without span deletions cover (checked on GATK's files): calls
/// with `<NON_REF>` and reference blocks around them, no `*` allele anywhere, and physical phasing (`PGT`/`PID`/`PS`,
/// phased GTs) only at ploidy 2;
/// in `flanks.p2` two calls (800, and the multi-allelic, unphasable 830) with reference blocks
/// between them, i.e. inside the variant span, and the flanks' blocks ending at 799 and starting
/// at 831; in `nocall_region` no call at all (the event's `./.` call vanishes) and a DP-0 block
/// over the site whose reads the filters removed; in `deletion_cross_region.split.p2` the
/// deletion at 1999 (ending at 2011) ending its region at the `-L` end 2005, and the next record
/// at 2012: the sites 2009-2011 of the next region are dropped; in `adaptor_realign` the calls at
/// 2650, 2699 (the deletion) and 2740, whose variant span holds the realigned short-fragment reads
/// whose adaptor bases are dropped from its pileups.
#[test]
fn call_goldens_cover_the_designed_features() {
    let mut total_calls = 0;
    let mut phased_calls = 0;
    for case in gvcf_cases()
        .iter()
        .filter(|c| c.expect == "ok" && !without_calls(c) && !with_span_deletions(c))
    {
        let g = gvcf_golden(&case.name, "g.vcf");
        for r in records(&g) {
            let f: Vec<&str> = r.split('\t').collect();
            assert!(f[4].ends_with("<NON_REF>"), "{}: {r}", case.name);
            assert!(!f[4].split(',').any(|a| a == "*"), "{}: {r}", case.name);
            let phased = f[8].split(':').any(|k| matches!(k, "PGT" | "PID" | "PS"));
            assert_eq!(phased, f[9].contains('|'), "{}: {r}", case.name);
            if phased {
                assert_eq!(case.ploidy, 2, "{}: {r}", case.name);
                phased_calls += 1;
            }
        }
        total_calls += calls(&g).len();
    }
    assert!(total_calls > 100, "{total_calls}");
    // 20, and 2 in each of synthetic_rev.p2, synthetic_rev.L, synthetic_chr2.p2 and as_tag.gvcf (the reordered
    // and subset reads headers)
    assert_eq!(phased_calls, 28);
    phasing_goldens_cover_the_designed_features();

    let flanks = gvcf_golden("flanks.p2", "g.vcf");
    let starts: Vec<i32> = calls(&flanks)
        .iter()
        .map(|r| r.split('\t').nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(starts, [800, 830]);
    assert!(record_at(&flanks, "chrA", 830)
        .unwrap()
        .contains("\tC,G,<NON_REF>\t"));
    let blocks: Vec<_> = records(&flanks)
        .iter()
        .filter(|r| r.contains("END="))
        .map(|r| block(r))
        .collect();
    assert!(blocks.iter().any(|b| b.2 == 799));
    assert!(blocks.iter().any(|b| b.1 == 801 && b.2 < 830));
    assert!(blocks.iter().any(|b| b.1 > 801 && b.2 == 829));
    assert!(blocks.iter().any(|b| b.1 == 831));

    for case in ["nocall_region.p1", "nocall_region.p2"] {
        let g = gvcf_golden(case, "g.vcf");
        assert!(calls(&g).is_empty(), "{case}");
        let over_site = records(&g)
            .into_iter()
            .find(|r| {
                let (c, s, e) = block(r);
                c == "chrA" && s <= 1500 && 1500 <= e
            })
            .unwrap();
        assert!(
            over_site.split('\t').nth(9).unwrap().contains(":0:0:0:"),
            "{over_site}"
        );
    }

    for case in ["adaptor_realign.p1", "adaptor_realign.p2"] {
        let g = gvcf_golden(case, "g.vcf");
        let starts: Vec<i32> = calls(&g)
            .iter()
            .map(|r| r.split('\t').nth(1).unwrap().parse().unwrap())
            .collect();
        assert_eq!(starts, [2650, 2699, 2740], "{case}");
    }

    let split = gvcf_golden("deletion_cross_region.split.p2", "g.vcf");
    let del = record_at(&split, "chrA", 1999).unwrap();
    assert_eq!(del.split('\t').nth(3).unwrap().len(), 13, "{del}");
    let after: Vec<i32> = records(&split)
        .iter()
        .map(|r| r.split('\t').nth(1).unwrap().parse().unwrap())
        .filter(|&p| p > 1999)
        .collect();
    assert_eq!(after[0], 2012);
}

/// The phasing goldens (`gvcf_phasing`, ploidy 2; `<GT>:<PGT>:<PID>:<PS>` of each call, `-` when
/// unphased): a hom-var first on every alternate haplotype, then two hets, one group (500); an
/// unphasable triple (1500); two groups in one region and a call in neither (2500). From the
/// held-back Task 6 fixtures: a group with a reversed GT (snv_indel at 799/801/805), hom-var
/// pairs (lookahead), and ploidy 1 never phased.
fn phasing_goldens_cover_the_designed_features() {
    fn phasing(r: &str) -> String {
        let f: Vec<&str> = r.split('\t').collect();
        let keys: Vec<&str> = f[8].split(':').collect();
        let values: Vec<&str> = f[9].split(':').collect();
        let get = |k: &str| keys.iter().position(|x| *x == k).map(|i| values[i]);
        match (get("PGT"), get("PID"), get("PS")) {
            (Some(pgt), Some(pid), Some(ps)) => format!("{}:{pgt}:{pid}:{ps}", values[0]),
            _ => format!("{}:-", values[0]),
        }
    }
    let g = gvcf_golden("phasing.p2", "g.vcf");
    let got: Vec<String> = calls(&g).iter().map(|r| phasing(r)).collect();
    assert_eq!(
        got,
        [
            "1|1:0|1:500_G_T:500",
            "0|1:0|1:500_G_T:500",
            "1|0:1|0:500_G_T:500",
            "0/1:-",
            "0/1:-",
            "1/1:-",
            "0|1:0|1:2500_C_G:2500",
            "0|1:0|1:2503_C_G:2503",
            "0|1:0|1:2500_C_G:2500",
            "0|1:0|1:2503_C_G:2503",
            "0/1:-",
        ]
    );
    let snv = gvcf_golden("snv_indel.p2", "g.vcf");
    assert_eq!(
        phasing(record_at(&snv, "chrA", 805).unwrap()),
        "1|0:1|0:799_C_CCA:799"
    );
    let lookahead = gvcf_golden("lookahead.p2", "g.vcf");
    assert_eq!(
        phasing(record_at(&lookahead, "chrA", 1010).unwrap()),
        "1|1:0|1:1000_G_A:1000"
    );
    for case in ["phasing.p1", "snv_indel.p1", "lookahead.p1"] {
        let g = gvcf_golden(case, "g.vcf");
        assert!(!calls(&g).iter().any(|r| r.contains("PGT")), "{case}");
    }
}

/// The ALT column of the record of `vcf` at `chrA:pos`.
fn alt_at(vcf: &[u8], pos: i32) -> String {
    let r = record_at(vcf, "chrA", pos).unwrap_or_else(|| panic!("no record at {pos}"));
    r.split('\t').nth(4).unwrap().to_string()
}

/// The FORMAT value `key` of record `r`, if present.
fn format_value<'a>(r: &'a str, key: &str) -> Option<&'a str> {
    let f: Vec<&str> = r.split('\t').collect();
    let i = f[8].split(':').position(|k| k == key)?;
    f[9].split(':').nth(i)
}

/// What the span-deletion goldens cover (checked on GATK's files), each a `*` decision the
/// ordered stage makes from the run-wide upstream-deletion queue:
/// - `spandel.p2`: `*` kept by a deletion called earlier in the same region (999), and GVCF
///   mode emitting the `[REF, *, A, <NON_REF>]` site;
/// - `spandel_queue.split.p2`: the deletion at 1000 called at the end of one region reaches into
///   the next (its reference sites 1052-1099 are dropped, the next record is at 1100), whose `*`
///   alleles at 1100 and 1101 it keeps; those two calls are phased with ALT0 `*`, so the PID is
///   `1100_G_*`;
/// - `spandel_queue.split.p2` at 2100/2101 and `spandel_queue.p1` at 1100/1101: the deletion is
///   never called (outside the interval; ploidy 1), the first `*` is spurious and dropped, and
///   only the previous call's `<NON_REF>` pseudo-deletion `[start, start + 1]` keeps the second.
#[test]
fn span_deletion_goldens_cover_the_designed_features() {
    let spandel = gvcf_golden("spandel.p2", "g.vcf");
    assert_eq!(alt_at(&spandel, 1100), "*,A,<NON_REF>");
    assert!(record_at(&spandel, "chrA", 999).is_some());

    let split = gvcf_golden("spandel_queue.split.p2", "g.vcf");
    assert_eq!(alt_at(&split, 1000), "G,<NON_REF>");
    let after: Vec<i32> = records(&split)
        .iter()
        .map(|r| r.split('\t').nth(1).unwrap().parse().unwrap())
        .filter(|&p| p > 1000)
        .collect();
    assert_eq!(after[0], 1100);
    for pos in [1100, 1101] {
        let r = record_at(&split, "chrA", pos).unwrap();
        assert!(r.split('\t').nth(4).unwrap().starts_with("*,"), "{r}");
        assert_eq!(format_value(r, "PID"), Some("1100_G_*"), "{r}");
    }
    assert_eq!(alt_at(&split, 2100), "C,<NON_REF>");
    assert_eq!(alt_at(&split, 2101), "*,G,<NON_REF>");
    assert!(record_at(&split, "chrA", 2000).is_none());

    let p1 = gvcf_golden("spandel_queue.p1", "g.vcf");
    assert!(record_at(&p1, "chrA", 1000).is_none());
    assert_eq!(alt_at(&p1, 1100), "T,<NON_REF>");
    assert_eq!(alt_at(&p1, 1101), "*,C,<NON_REF>");
}

/// The downsampler draws the same in GVCF mode as in VCF mode (GVCF mode changes neither the
/// activity, the regions nor the read stream): `deep_qd` pulls 70 reads at one start, and the
/// downsampled starts of a GVCF run equal those of the VCF run on the same input, at any thread
/// count, with GATK's GVCF.
#[test]
fn gvcf_mode_downsamples_as_vcf_mode() {
    let dir = tempfile::tempdir().unwrap();
    let vcf = config(&common::vcfcases::case("deep_qd.p2"), dir.path(), 1);
    let vcf_events = run_haplotype_caller(&vcf).unwrap().downsample_events;
    assert!(!vcf_events.is_empty());
    for threads in [1, 2, 4] {
        let c = config(&gvcf_case("deep_qd.p2"), dir.path(), threads);
        let summary = run_haplotype_caller(&c).unwrap();
        assert_eq!(summary.downsample_events, vcf_events, "{threads} threads");
        assert_eq!(
            fs::read(&c.output).unwrap(),
            gvcf_golden("deep_qd.p2", "g.vcf")
        );
    }
}
