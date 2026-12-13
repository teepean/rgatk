//! HaplotypeCaller `--flow-mode ADVANCED -ERC GVCF` (plan 3c-2) against GATK 4.6.2.0's goldens
//! (`tests/golden/hc/flow/<case>.g.vcf`, written by `scripts/oracle/make-hc-flow-cases.sh`).
//!
//! - `flow_gvcf_matches_gatk_goldens` runs every `-ERC GVCF` row of
//!   `tests/fixtures/hc/flow_cases.tsv`, flow rows and their `.normal` twins alike, through
//!   `run_haplotype_caller` at 1, 2, 3 and 8 threads, with the default likelihood split and with
//!   every region's likelihoods split into one read per unit. The rows cover inactive regions,
//!   regions without reads, active regions without variation, genotyped regions (flanks, variant
//!   spans, `<NON_REF>` with FRD, alleles removed by filtering, regions whose calls all vanish),
//!   deferred `*` regions, CRAM input, `-L`, GATK's default bands and a reads header ordered
//!   unlike the reference. An `ok` row's gVCF is GATK's byte for byte, header included (`##ALT
//!   NON_REF`, the `##GVCFBlock` lines, `XC`, the filtering lines exactly when filtering is
//!   effective); an `ok+note` row's is GATK's with rgatk's ploidy-1 note before `##source`; a
//!   `gatk-crash` row (ploidy 1 with allele filtering, where GATK stops) runs, with the note,
//!   the same bytes in every run.
//! - `deferred_region_keeps_the_flow_model`: `fg_calls.g`'s deferred `*` region (sub-fixture d)
//!   at 1 and 8 threads, and the same region finished with the normal model, which differs.
//! - `os_oe_survive_realignment_and_flank_trim`: `os`/`oe` through realignment, the unrealigned
//!   path and flank trims, and the model's skips by them.

mod common;

use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

use noodles::sam;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_common::reference;
use rgatk_hc::call_region::{AnnotationOptions, RegionContext};
use rgatk_hc::cigar::parse_cigar;
use rgatk_hc::error::HcError;
use rgatk_hc::finalize::{
    finalize_region_in, ORIGINAL_SOFTCLIP_END_TAG, ORIGINAL_SOFTCLIP_START_TAG,
};
use rgatk_hc::flow::{EngineMode, FlowConfig};
use rgatk_hc::gvcf::region::{call_region_gvcf_in, GvcfPending, GvcfRegionOutput};
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::read_likelihood_engine::LikelihoodSplit;
use rgatk_hc::realign::create_read_aligned_to_ref;
use rgatk_hc::refmodel::{ref_confidence_items_in, RefModelFlags, RefModelItem, RefSection};
use rgatk_hc::region_assembly::trim_region_reads_in;
use rgatk_hc::run::{run_gvcf_with_region_stage, run_haplotype_caller};
use rgatk_hc::sw::ALIGNMENT_TO_BEST_HAPLOTYPE;
use rgatk_hc::{AssemblyRegion, HcRead, ReadSource, RegionSpan};

use common::flowcases::{
    first_difference, flow_case, flow_golden, flow_gvcf_cases, flow_gvcf_expected,
    flow_gvcf_run_config, gvcf_locus, records, FlowCase, PLOIDY1_NOTE,
};

/// `case`'s gVCF from `run_gvcf_with_region_stage` with [`call_region_gvcf_in`] in the row's mode
/// (serial context: the flow-order read groups built from the header where needed), each
/// region's output then passed through `post`, on `threads` threads, written under `dir`; the
/// run's error as text.
fn region_stage_gvcf_with(
    case: &FlowCase,
    dir: &Path,
    threads: usize,
    post: impl Fn(&AssemblyRegion, GvcfRegionOutput) -> GvcfRegionOutput + Sync,
) -> Result<Vec<u8>, String> {
    let config = flow_gvcf_run_config(case, dir, "g.vcf", threads);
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
        .map(|out| post(r, out))
    })
    .map_err(|e| e.to_string())?;
    Ok(fs::read(&config.output).unwrap())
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

/// The records of GATK's 36 exit-0 GVCF goldens, in all (jukebox.g 1,271, jukebox.g.normal 1,612).
const GVCF_GOLDEN_RECORDS: usize = 5844;

#[test]
fn flow_gvcf_matches_gatk_goldens() {
    let cases = flow_gvcf_cases();
    let dir = tempfile::tempdir().unwrap();
    let every_read = LikelihoodSplit {
        min_work: 0,
        unit_work: 1,
    };
    let mut failures = Vec::new();
    // each gatk-crash row's output of its first run, which every other run must equal
    let mut crash_first: HashMap<String, Vec<u8>> = HashMap::new();
    let mut ran = Vec::new();
    for threads in [1, 2, 3, 8] {
        for split in [LikelihoodSplit::default(), every_read] {
            let mut total_records = 0;
            for case in &cases {
                let mut config = flow_gvcf_run_config(case, dir.path(), "g.vcf", threads);
                config.tuning.split = split;
                let name = format!("{} ({threads} threads, split {split:?})", case.name);
                if case.expect == "ok" || case.expects_note() {
                    total_records += records(&flow_gvcf_expected(case)).len();
                }
                match (case.expect.as_str(), run_haplotype_caller(&config)) {
                    ("ok" | "ok+note", Ok(_)) => {
                        let want = flow_gvcf_expected(case);
                        let ours = fs::read(&config.output).unwrap();
                        if ours != want {
                            failures.push(format!(
                                "{name}: gVCF differs at {}",
                                first_difference(&want, &ours)
                            ));
                        }
                    }
                    (expect, Ok(_)) if expect.starts_with("gatk-crash:") => {
                        let ours = fs::read(&config.output).unwrap();
                        let text = String::from_utf8(ours.clone()).unwrap();
                        let notes = text.lines().filter(|l| *l == PLOIDY1_NOTE).count();
                        if notes != 1 {
                            failures.push(format!("{name}: {notes} ploidy-1 notes"));
                        }
                        let first = crash_first
                            .entry(case.name.clone())
                            .or_insert_with(|| ours.clone());
                        if ours != *first {
                            failures.push(format!(
                                "{name}: differs from its first run at {}",
                                first_difference(first, &ours)
                            ));
                        }
                    }
                    (expect, ran) => failures.push(format!("{name} ({expect}): {ran:?}")),
                }
                let _ = fs::remove_file(&config.output);
                if threads == 1 && split == LikelihoodSplit::default() {
                    ran.push(case.name.clone());
                }
            }
            assert_eq!(total_records, GVCF_GOLDEN_RECORDS, "golden records");
        }
    }
    for fixture in ["fg_delqual", "fg_softclip", "fg_lowmq_tails"] {
        for suffix in ["g", "g.normal", "g.p1"] {
            let name = format!("{fixture}.{suffix}");
            assert!(ran.contains(&name), "{name} did not run (ran {ran:?})");
        }
    }
    for name in [
        "fg_empty.g",
        "fg_disq.g",
        "fg_calls.g",
        "fg_calls.g.nofrd",
        "fg_delins.g",
        "flow_weak.g",
        "flow_basic.g.p1nf",
        "flow_basic_rev.g",
        "flow_basic.g.cram",
        "flow_basic.g.L",
        "flow_basic.g.default",
    ] {
        assert!(ran.iter().any(|n| n == name), "{name} did not run");
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert_eq!(
        crash_first.len(),
        2,
        "gatk-crash rows run: {:?}",
        crash_first.keys()
    );
}

/// The active region of GATK's `--assembly-region-out` file `igv` holding `contig:pos`, 1-based
/// inclusive.
fn active_region_at(igv: &[u8], contig: &str, pos: i32) -> (i32, i32) {
    std::str::from_utf8(igv)
        .unwrap()
        .lines()
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f.len() == 5 && f[3].starts_with("size=") && f[4].parse::<f64>().unwrap() > 0.0)
        .map(|f| {
            (
                f[0],
                f[1].parse::<i32>().unwrap() + 1,
                f[2].parse::<i32>().unwrap(),
            )
        })
        .find(|&(c, start, end)| c == contig && start <= pos && pos <= end)
        .map(|(_, start, end)| (start, end))
        .unwrap_or_else(|| panic!("no active region at {contig}:{pos}"))
}

/// `fg_calls.g`'s sub-fixture d: a het 3-base deletion and a het SNP under it in one active
/// region, whose `*` event makes the region a deferred one. Its variant span holds a
/// flow-sensitive site (the last deleted base, whose deletion quality is the next read base's).
/// The region stage defers it with the flow model, and its records are GATK's at 1 and 8
/// threads; finished with the normal model instead, its records differ from GATK's, and only
/// inside the region.
#[test]
fn deferred_region_keeps_the_flow_model() {
    let case = flow_case("fg_calls.g");
    let golden = flow_golden(&case.name, "g.vcf");
    let (contig, pos) = gvcf_locus("fg_calls", "d");
    let (start, end) = active_region_at(&flow_golden(&case.name, "igv"), &contig, pos);
    let dir = tempfile::tempdir().unwrap();
    for threads in [1, 8] {
        let deferred = AtomicUsize::new(0);
        let gvcf = region_stage_gvcf_with(&case, dir.path(), threads, |r, out| {
            for item in &out.items {
                if let GvcfPending::Deferred(d) = item {
                    assert_eq!(d.model(), RefModelFlags::FLOW);
                    assert_eq!((r.span.start, r.span.end), (start, end));
                    deferred.fetch_add(1, Ordering::Relaxed);
                }
            }
            out
        })
        .unwrap();
        assert_eq!(deferred.load(Ordering::Relaxed), 1, "{threads} threads");
        assert_eq!(record_difference(&golden, &gvcf), None, "{threads} threads");
    }

    // the same region finished with the normal model
    let normal = region_stage_gvcf_with(&case, dir.path(), 1, |_, mut out| {
        out.items = out
            .items
            .into_iter()
            .map(|item| match item {
                GvcfPending::Deferred(d) => {
                    GvcfPending::Deferred(Box::new(d.with_model(RefModelFlags::NORMAL)))
                }
                other => other,
            })
            .collect();
        out
    })
    .unwrap();
    let (g, n) = (records(&golden), records(&normal));
    assert_eq!(g.len(), n.len());
    let differing: Vec<(&str, i32)> = g
        .iter()
        .zip(&n)
        .filter(|(a, b)| a != b)
        .map(|(a, _)| {
            let f: Vec<&str> = a.split('\t').collect();
            (f[0], f[1].parse().unwrap())
        })
        .collect();
    assert!(!differing.is_empty(), "the normal model changes nothing");
    for (c, p) in differing {
        assert!(
            c == contig && (start..=end).contains(&p),
            "{c}:{p} outside the deferred region {contig}:{start}-{end}"
        );
    }
}

/// A read of contig 0 at `start` with `cigar`, its bases `bases`, qualities 30, MQ 60.
fn read(name: &str, start: i32, cigar: &str, bases: &[u8]) -> HcRead {
    let cigar = parse_cigar(cigar).unwrap();
    let ref_len: i32 = cigar
        .iter()
        .filter(|(op, _)| op.consumes_reference())
        .map(|&(_, l)| l as i32)
        .sum();
    HcRead {
        name: name.as_bytes().to_vec(),
        flags: 0,
        contig: 0,
        start,
        end: start + ref_len - 1,
        cigar,
        bases: bases.to_vec(),
        quals: vec![30; bases.len()],
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data: Default::default(),
    }
}

/// The read's `os` and `oe`.
fn os_oe(read: &HcRead) -> (i32, i32) {
    let tag = |t| match read.data.get(&t) {
        Some(Value::Int32(v)) => *v,
        other => panic!("{}: {other:?}", read.name_str()),
    };
    (
        tag(ORIGINAL_SOFTCLIP_START_TAG),
        tag(ORIGINAL_SOFTCLIP_END_TAG),
    )
}

/// The DP of each site of `section` under `flags`.
fn site_depths(section: &RefSection<'_>, flags: RefModelFlags) -> Result<Vec<(i32, i32)>, HcError> {
    Ok(ref_confidence_items_in(section, &[], 2, flags)?
        .into_iter()
        .map(|item| match item {
            RefModelItem::Site { site, .. } => (site.pos, site.dp),
            RefModelItem::Call(k) => panic!("call {k} without calls"),
        })
        .collect())
}

/// `os`/`oe` are taken from the read as it enters `finalizeRegion` (before the soft clips are
/// reverted) and kept through everything after it (R4 §4.6 hazard 1). Three finalised reads of
/// one flow region:
///
/// - `shift`, aligned at 150 but whose bases are the reference's from 147: realignment to the
///   reference haplotype moves its first base to 147, left of its `os` (150);
/// - `kept`, `5S25M` at 200 (reverted to 195): left as finalised, as a read whose Smith-Waterman
///   alignment fails is (GATK maps it to itself; rgatk's aligner never reports the failure, so
///   the path is the unrealigned read);
/// - `flank`, `10S40M` at 260 (reverted to 250): hard-clipped to a flank's padded span from 255.
///
/// Each keeps its original `os`/`oe`, and the model's sites over them skip exactly the bases
/// outside `[os, oe]` under the flow flags, and none under the normal ones.
#[test]
fn os_oe_survive_realignment_and_flank_trim() {
    // a reference without repeats long enough to misplace a read
    let mut x: u32 = 12345;
    let contig: Vec<u8> = (0..400)
        .map(|_| {
            x = x.wrapping_mul(1_103_515_245).wrapping_add(12345);
            b"ACGT"[(x >> 16) as usize % 4]
        })
        .collect();
    let at = |start: i32, len: usize| contig[(start - 1) as usize..][..len].to_vec();
    let span = RegionSpan {
        contig: 0,
        start: 101,
        end: 300,
        active: true,
    };
    let mut region = AssemblyRegion::with_reference(span, span.contig, Arc::from(contig.clone()));
    region.reads = [
        read("shift", 150, "30M", &at(147, 30)),
        read("kept", 200, "5S25M", &at(195, 30)),
        read("flank", 260, "10S40M", &at(250, 50)),
    ]
    .into_iter()
    .map(Arc::new)
    .collect();
    let header = sam::Header::default();
    let flow = EngineMode::Flow(FlowConfig::ADVANCED);
    let finalised = finalize_region_in(&region, &header, &flow).unwrap();
    let by_name = |reads: &[HcRead], name: &str| -> HcRead {
        reads
            .iter()
            .find(|r| r.name == name.as_bytes())
            .unwrap()
            .clone()
    };
    let shift = by_name(&finalised, "shift");
    let kept = by_name(&finalised, "kept");
    assert_eq!((shift.start, os_oe(&shift)), (150, (150, 179)));
    assert_eq!((kept.start, os_oe(&kept)), (195, (200, 224)));

    // realignment to the reference haplotype (padded reference from position 1)
    let mut ref_hap = Haplotype::new(&contig, true);
    ref_hap
        .set_cigar(&parse_cigar(&format!("{}M", contig.len())).unwrap())
        .unwrap();
    let realigned = create_read_aligned_to_ref(
        &shift,
        &ref_hap,
        &ref_hap,
        1,
        true,
        &ALIGNMENT_TO_BEST_HAPLOTYPE,
    )
    .unwrap()
    .expect("the read aligns");
    assert_eq!(realigned.start, 147);
    assert_eq!(os_oe(&realigned), (150, 179));

    // a flank's reads: the finalised reads hard-clipped to its padded span
    let trimmed = trim_region_reads_in(&finalised, (255, 400), &header, &flow).unwrap();
    let flank = by_name(&trimmed, "flank");
    assert_eq!((flank.start, os_oe(&flank)), (255, (260, 299)));

    let reads: Vec<Arc<HcRead>> = [realigned, kept, flank].into_iter().map(Arc::new).collect();
    let section = RefSection {
        contig: 0,
        span: (101, 300),
        padded_span: (1, 400),
        ref_bases: &contig,
        reads: &reads,
    };
    let normal = site_depths(&section, RefModelFlags::NORMAL).unwrap();
    let flowed = site_depths(&section, RefModelFlags::FLOW).unwrap();
    let mut skipped = Vec::new();
    for ((pos, n), (p, f)) in normal.iter().zip(&flowed) {
        assert_eq!(pos, p);
        let covering = reads.iter().filter(|r| r.start <= *pos && *pos <= r.end);
        let in_original = covering
            .clone()
            .filter(|r| {
                let (os, oe) = os_oe(r);
                os <= *pos && *pos <= oe
            })
            .count() as i32;
        assert_eq!(*n, covering.count() as i32, "normal DP at {pos}");
        assert_eq!(*f, in_original, "flow DP at {pos}");
        if f < n {
            skipped.push(*pos);
        }
    }
    let want: Vec<i32> = (147..150).chain(195..200).chain(255..260).collect();
    assert_eq!(skipped, want);
}
