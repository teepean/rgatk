//! Band-pass activity profile, assembly-region cutting, region reads and region outputs.
//!
//! The profile cases are checked against the real GATK 4.6.2.0 `BandPassActivityProfile`:
//! `scripts/oracle/hc-profile-fixtures.jsh` drives it over the synthetic states of each case the
//! way `AssemblyRegionIterator` does and writes `tests/data/activity_profile.tsv` (kernel, the
//! regions popped, and a digest of the state probabilities after every add).

mod common;

use std::cell::RefCell;
use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use common::{f64_hex, fixture as data_fixture, Fnv64};
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::Record as _;
use noodles::{bam, csi, sam};
use rgatk_common::reference::{self, Reference};
use rgatk_hc::profile::{BandPassActivityProfile, RegionSpan};
use rgatk_hc::region_out::{write_igv_header, write_igv_rows, write_reads_row};
use rgatk_hc::regions::{find_regions, whole_contigs_in_reads_order, AssemblyRegion, CellRandom};
use rgatk_hc::{
    iupac_transform, parse_intervals, passes_hc_filters, ActivityKind, ActivityState, HcError,
    HcRead, Interval, PositionalDownsampler, ReadSource,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

// ---------------------------------------------------------------------------------------------
// Profile against GATK
// ---------------------------------------------------------------------------------------------

/// start, end, active, padded start, padded end
type RegionRow = (i32, i32, bool, i32, i32);

struct Case {
    contig_len: i32,
    loci: Vec<(i32, i32)>,
    states: HashMap<i32, ActivityState>,
    regions: Vec<RegionRow>,
    digest: u64,
}

struct ProfileOracle {
    filter_size: i32,
    kernel: Vec<f64>,
    cases: HashMap<String, Case>,
}

fn profile_oracle() -> ProfileOracle {
    let text = data_fixture("activity_profile.tsv");
    let mut oracle = ProfileOracle {
        filter_size: 0,
        kernel: Vec::new(),
        cases: HashMap::new(),
    };
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "kernel" => {
                oracle.filter_size = f[1].parse().unwrap();
                oracle.kernel = f[2].split(',').map(f64_hex).collect();
            }
            "loci" => {
                let loci = f[3]
                    .split(',')
                    .map(|iv| {
                        let (a, b) = iv.split_once('-').unwrap();
                        (a.parse().unwrap(), b.parse().unwrap())
                    })
                    .collect();
                oracle.cases.insert(
                    f[1].to_string(),
                    Case {
                        contig_len: f[2].parse().unwrap(),
                        loci,
                        states: HashMap::new(),
                        regions: Vec::new(),
                        digest: 0,
                    },
                );
            }
            "state" => {
                let pos: i32 = f[2].parse().unwrap();
                let kind = match f[4] {
                    "HQ" => ActivityKind::HighQualitySoftClips(f64_hex(f[5])),
                    _ => ActivityKind::Normal,
                };
                let state = ActivityState {
                    pos,
                    prob: f64_hex(f[3]),
                    kind,
                };
                oracle
                    .cases
                    .get_mut(f[1])
                    .unwrap()
                    .states
                    .insert(pos, state);
            }
            "region" => {
                let p = |i: usize| f[i].parse::<i32>().unwrap();
                let region = (p(2), p(3), f[4] == "true", p(5), p(6));
                oracle.cases.get_mut(f[1]).unwrap().regions.push(region);
            }
            "digest" => {
                oracle.cases.get_mut(f[1]).unwrap().digest = u64::from_str_radix(f[2], 16).unwrap();
            }
            other => panic!("unknown line kind {other}"),
        }
    }
    oracle
}

fn zero_state(pos: i32) -> ActivityState {
    ActivityState {
        pos,
        prob: 0.0,
        kind: ActivityKind::Normal,
    }
}

/// Drives a profile as `AssemblyRegionIterator` does (and as the oracle script did).
fn run_profile(case: &Case) -> (Vec<RegionRow>, u64) {
    let mut profile = BandPassActivityProfile::new(0, case.contig_len);
    let mut spans: Vec<RegionSpan> = Vec::new();
    let mut digest = Fnv64::new();
    for &(start, end) in &case.loci {
        for pos in start..=end {
            if !profile.is_empty() {
                let force = pos != profile.end() + 1;
                spans.extend(profile.pop_ready(force, 300, 50));
            }
            let state = case
                .states
                .get(&pos)
                .copied()
                .unwrap_or_else(|| zero_state(pos));
            profile.add(state);
            digest.i64(profile.probabilities().len() as i64);
            for p in profile.probabilities() {
                digest.f64(p);
            }
        }
    }
    if !profile.is_empty() {
        spans.extend(profile.pop_ready(true, 300, 50));
    }
    let regions = spans
        .into_iter()
        .map(|s| {
            let r = AssemblyRegion::new(s, s.contig, case.contig_len);
            (s.start, s.end, s.active, r.padded_start, r.padded_end)
        })
        .collect();
    (regions, digest.finish())
}

fn check_case(name: &str) -> Vec<RegionRow> {
    let oracle = profile_oracle();
    let case = &oracle.cases[name];
    let (regions, digest) = run_profile(case);
    assert_eq!(regions, case.regions, "{name}: regions");
    assert_eq!(
        format!("{digest:016x}"),
        format!("{:016x}", case.digest),
        "{name}: state probabilities"
    );
    regions
}

#[test]
fn kernel_matches_gatk() {
    let oracle = profile_oracle();
    let profile = BandPassActivityProfile::new(0, 1000);
    assert_eq!(profile.filter_size(), 50);
    assert_eq!(profile.filter_size(), oracle.filter_size);
    assert_eq!(profile.max_prob_propagation_distance(), 100);
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(profile.kernel()), bits(&oracle.kernel));
}

#[test]
fn single_spike_spreads_the_kernel() {
    let regions = check_case("spike_mid");
    // 1-300 and 301-462 inactive, the spike's region active, then inactive to the contig end.
    assert_eq!(regions[2].0..=regions[2].1, 463..=537);
    assert!(regions[2].2);

    let mut profile = BandPassActivityProfile::new(0, 1000);
    for pos in 1..500 {
        profile.add(zero_state(pos));
    }
    profile.add(ActivityState {
        pos: 500,
        prob: 1.0,
        kind: ActivityKind::Normal,
    });
    let probs: Vec<f64> = profile.probabilities().collect();
    assert_eq!(probs.len(), 550, "the kernel reaches 50 past the spike");
    assert!(probs[..449].iter().all(|&p| p == 0.0));
    for (i, k) in profile.kernel().iter().enumerate() {
        assert_eq!(probs[449 + i].to_bits(), (1.0f64 * k).to_bits(), "tap {i}");
    }
}

#[test]
fn weak_spike_is_active_only_near_its_centre() {
    let regions = check_case("spike_weak");
    assert_eq!((regions[2].0, regions[2].1, regions[2].2), (491, 509, true));
}

#[test]
fn kernel_taps_off_the_contig_are_dropped() {
    check_case("spike_edges");
    let mut profile = BandPassActivityProfile::new(0, 400);
    for pos in 1..=2 {
        profile.add(zero_state(pos));
    }
    profile.add(ActivityState {
        pos: 3,
        prob: 0.9,
        kind: ActivityKind::Normal,
    });
    let probs: Vec<f64> = profile.probabilities().collect();
    assert_eq!(probs.len(), 53);
    assert_eq!(probs[0].to_bits(), (0.9 * profile.kernel()[48]).to_bits());
    for pos in 4..=400 {
        let prob = if pos == 398 { 0.5 } else { 0.0 };
        profile.add(ActivityState {
            pos,
            prob,
            kind: ActivityKind::Normal,
        });
    }
    assert_eq!(
        profile.probabilities().len(),
        400,
        "nothing past the contig end"
    );
}

#[test]
fn long_active_run_is_cut_at_the_lowest_local_minimum() {
    let regions = check_case("long_active");
    let active: Vec<_> = regions.iter().filter(|r| r.2).collect();
    assert!(active.len() >= 3);
    assert!(active.iter().all(|r| r.1 - r.0 < 300));
    assert!(
        active.iter().any(|r| r.1 - r.0 + 1 < 300),
        "a minimum inside the 300 window shortens the region"
    );
}

#[test]
fn active_run_without_minimum_is_cut_at_300() {
    let regions = check_case("ramp");
    let lengths: Vec<i32> = regions
        .iter()
        .filter(|r| r.2)
        .map(|r| r.1 - r.0 + 1)
        .collect();
    assert_eq!(&lengths[..4], &[300, 300, 300, 300]);
}

#[test]
fn interval_gap_forces_conversion() {
    let regions = check_case("gap");
    assert!(regions.iter().any(|r| r.1 == 200));
    assert!(regions.iter().any(|r| r.0 == 300));
    assert!(regions.iter().any(|r| r.1 == 700));
    assert!(regions.iter().any(|r| r.0 == 702));
    assert!(regions
        .iter()
        .all(|r| !(r.0 <= 200 && r.1 >= 300) && !(r.0 <= 700 && r.1 >= 702)));
}

#[test]
fn active_and_inactive_regions_alternate() {
    let regions = check_case("alternate");
    let flags: Vec<bool> = regions.iter().map(|r| r.2).collect();
    assert_eq!(flags, [false, true, false, true, false, true, false]);
}

#[test]
fn hq_soft_clip_copies_are_recentred_on_the_locus() {
    check_case("hq_soft_clips");
    // 2 * 7 + 1 = 15 copies of a 0.5 state at 500, each spread around 500 itself.
    let mut profile = BandPassActivityProfile::new(0, 1000);
    for pos in 1..500 {
        profile.add(zero_state(pos));
    }
    profile.add(ActivityState {
        pos: 500,
        prob: 0.5,
        kind: ActivityKind::HighQualitySoftClips(7.9),
    });
    let probs: Vec<f64> = profile.probabilities().collect();
    assert_eq!(probs.len(), 550, "copies are not spread to ±7");
    for (i, k) in profile.kernel().iter().enumerate() {
        let mut want = 0.5 * k;
        for _ in 1..15 {
            want += 0.5 * k;
        }
        assert_eq!(probs[449 + i].to_bits(), want.to_bits(), "tap {i}");
    }
    // n capped at 100 and copies off the contig dropped: at 20, offsets -19..=100 remain.
    let mut profile = BandPassActivityProfile::new(0, 1000);
    for pos in 1..20 {
        profile.add(zero_state(pos));
    }
    profile.add(ActivityState {
        pos: 20,
        prob: 0.3,
        kind: ActivityKind::HighQualitySoftClips(150.0),
    });
    let k = profile.kernel()[50];
    let mut want = 0.3 * k;
    for _ in 1..120 {
        want += 0.3 * k;
    }
    assert_eq!(
        profile.probabilities().nth(19).unwrap().to_bits(),
        want.to_bits()
    );
}

#[test]
fn random_states_match_gatk() {
    check_case("random");
}

// ---------------------------------------------------------------------------------------------
// Driver over reads
// ---------------------------------------------------------------------------------------------

fn hc_fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/hc")
        .join(name)
}

fn reference() -> Reference {
    reference::open(&hc_fixture("ref.fa")).unwrap()
}

fn build_bai(bam_path: &Path) -> bam::bai::Index {
    let mut reader = bam::io::Reader::new(File::open(bam_path).unwrap());
    let header = reader.read_header().unwrap();
    let mut indexer = csi::binning_index::Indexer::default();
    let mut record = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    while reader.read_record(&mut record).unwrap() != 0 {
        let end = reader.get_ref().virtual_position();
        let context = match (
            record.reference_sequence_id().transpose().unwrap(),
            record.alignment_start().transpose().unwrap(),
            record.alignment_end().transpose().unwrap(),
        ) {
            (Some(id), Some(s), Some(e)) => Some((id, s, e, !record.flags().is_unmapped())),
            _ => None,
        };
        indexer.add_record(context, (start..end).into()).unwrap();
        start = end;
    }
    indexer.build(header.reference_sequences().len())
}

/// SAM text as BAM + BAI in `dir`.
fn bam_from_sam_text(dir: &Path, name: &str, text: &str) -> PathBuf {
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let bam_path = dir.join(format!("{name}.bam"));
    let mut writer = bam::io::Writer::new(File::create(&bam_path).unwrap());
    writer.write_header(&header).unwrap();
    for r in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &r.unwrap()).unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);
    let index = build_bai(&bam_path);
    bam::bai::fs::write(dir.join(format!("{name}.bam.bai")), &index).unwrap();
    bam_path
}

fn bam_from_fixture(dir: &Path, sam_name: &str) -> PathBuf {
    let text = std::fs::read_to_string(hc_fixture(sam_name)).unwrap();
    bam_from_sam_text(dir, sam_name.trim_end_matches(".sam"), &text)
}

fn iv(contig: usize, start: i32, end: i32) -> Interval {
    Interval { contig, start, end }
}

fn run(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
) -> (Vec<AssemblyRegion>, rgatk_hc::regions::RegionRunStats) {
    let mut regions = Vec::new();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let stats = find_regions(source, reference, intervals, 2, &mut rng, &mut |r, _| {
        regions.push(r);
        Ok(())
    })
    .unwrap();
    (regions, stats)
}

/// Every read of `contig` the engine keeps, in arrival order, from a whole-contig query (the
/// fixture's reads all lie inside the padded query of any interval set used here).
fn engine_reads(source: &mut ReadSource, contig: usize, len: i32) -> Vec<HcRead> {
    let header = source.header().clone();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut ds = PositionalDownsampler::new(50);
    let mut out = Vec::new();
    for r in source.query(contig, &[iv(contig, 1, len)]).unwrap() {
        let mut r = r.unwrap();
        iupac_transform(&mut r).unwrap();
        if passes_hc_filters(&r, &header) {
            ds.submit(r, &mut rng).unwrap();
            out.extend(ds.drain_ready());
        }
    }
    ds.finish().unwrap();
    out.extend(ds.drain_ready());
    out
}

fn names(reads: &[Arc<HcRead>]) -> Vec<String> {
    reads.iter().map(|r| r.name_str()).collect()
}

/// Regions tile each shard's intervals in order, and each holds exactly the engine reads that
/// overlap its padded span, in arrival order.
fn check_regions(
    regions: &[AssemblyRegion],
    intervals: &[Interval],
    reads_by_contig: &HashMap<usize, Vec<HcRead>>,
) {
    let mut expected_loci = Vec::new();
    for i in intervals {
        expected_loci.extend((i.start..=i.end).map(|p| (i.contig, p)));
    }
    let mut covered = Vec::new();
    for r in regions {
        assert!(r.span.start <= r.span.end);
        assert!(r.span.end - r.span.start < 300);
        covered.extend((r.span.start..=r.span.end).map(|p| (r.span.contig, p)));
        let want: Vec<String> = reads_by_contig[&r.span.contig]
            .iter()
            .filter(|x| x.start <= r.padded_end && x.end >= r.padded_start)
            .map(|x| x.name_str())
            .collect();
        assert_eq!(names(&r.reads), want, "{:?}", r.span);
    }
    assert_eq!(covered, expected_loci, "regions tile the interval loci");
}

#[test]
fn whole_contig_regions_hold_their_reads() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let bam = bam_from_fixture(dir.path(), "pileup.sam");
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let intervals = whole_contigs_in_reads_order(&mut source, &reference).unwrap();
    assert_eq!(intervals, [iv(0, 1, 3000), iv(1, 1, 1500)]);
    let mut by_contig = HashMap::new();
    by_contig.insert(0, engine_reads(&mut source, 0, 3000));
    by_contig.insert(1, engine_reads(&mut source, 1, 1500));
    let (regions, stats) = run(&mut source, &reference, &intervals);
    check_regions(&regions, &intervals, &by_contig);
    assert_eq!(stats.regions, regions.len());
    assert_eq!(
        stats.active,
        regions.iter().filter(|r| r.span.active).count()
    );
    assert!(stats.active > 0);
    assert!(stats.downsample_events.is_empty());
}

#[test]
fn interval_gaps_split_regions_and_limit_loci() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let bam = bam_from_fixture(dir.path(), "pileup.sam");
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let dict = reference.dictionary();
    let args: Vec<String> = [
        "chr1:195-300",
        "chr1:305-470",
        "chr1:490-560",
        "chr1:588-760",
        "chr2:100-900",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let intervals = parse_intervals(&args, &dict).unwrap();
    let mut by_contig = HashMap::new();
    by_contig.insert(0, engine_reads(&mut source, 0, 3000));
    by_contig.insert(1, engine_reads(&mut source, 1, 1500));
    let (regions, _) = run(&mut source, &reference, &intervals);
    check_regions(&regions, &intervals, &by_contig);
    for r in &regions {
        assert!(
            intervals.iter().any(|i| i.contig == r.span.contig
                && i.start <= r.span.start
                && r.span.end <= i.end),
            "{:?} crosses an interval gap",
            r.span
        );
    }
}

#[test]
fn empty_interval_list_processes_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let bam = bam_from_fixture(dir.path(), "pileup.sam");
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let (regions, stats) = run(&mut source, &reference, &[]);
    assert!(regions.is_empty());
    assert_eq!(stats, Default::default());
}

#[test]
fn downsampled_reads_fill_the_regions() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let bam = bam_from_fixture(dir.path(), "downsample.sam");
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let intervals = [iv(0, 900, 1100)];
    let mut by_contig = HashMap::new();
    by_contig.insert(0, engine_reads(&mut source, 0, 3000));
    let (regions, stats) = run(&mut source, &reference, &intervals);
    check_regions(&regions, &intervals, &by_contig);
    assert_eq!(stats.downsample_events.len(), 1);
    let e = stats.downsample_events[0];
    assert_eq!(
        (e.contig, e.start, e.reads_seen, e.draws),
        (0, 1001, 60, 10)
    );
    let at_1001 = regions
        .iter()
        .flat_map(|r| r.reads.iter())
        .filter(|r| r.start == 1001)
        .map(|r| r.name_str())
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(at_1001.len(), 50);
}

/// The reads header lists chr2 before chr1: without -L, chr2 is traversed first.
#[test]
fn whole_contigs_follow_the_reads_header_order() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let text = "@HD\tVN:1.6\tSO:coordinate\n\
        @SQ\tSN:chr2\tLN:1500\tM5:00b79bab52b11f9115dcd3c3f464ca55\n\
        @SQ\tSN:chr1\tLN:3000\tM5:fe99a62981ea7dcf87522ff6de76a9af\n\
        @RG\tID:rg1\tSM:sample1\n\
        a\t0\tchr2\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n\
        b\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n";
    let bam = bam_from_sam_text(dir.path(), "swapped", text);
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let intervals = whole_contigs_in_reads_order(&mut source, &reference).unwrap();
    assert_eq!(intervals, [iv(1, 1, 1500), iv(0, 1, 3000)]);
    let (regions, _) = run(&mut source, &reference, &intervals);
    assert_eq!(regions[0].span.contig, 1);
    assert_eq!(regions.last().unwrap().span.contig, 0);
    let a: Vec<_> = regions
        .iter()
        .filter(|r| names(&r.reads) == ["a"])
        .collect();
    let b: Vec<_> = regions
        .iter()
        .filter(|r| names(&r.reads) == ["b"])
        .collect();
    assert!(a.iter().all(|r| r.span.contig == 1) && !a.is_empty());
    assert!(b.iter().all(|r| r.span.contig == 0) && !b.is_empty());
}

/// Events carry reference-dictionary indices even when the reads header orders contigs
/// differently (here chr1 is reference index 0 but reads index 1).
#[test]
fn downsample_events_use_reference_indices_when_header_order_differs() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let mut text = String::from(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chr2\tLN:1500\tM5:00b79bab52b11f9115dcd3c3f464ca55\n\
         @SQ\tSN:chr1\tLN:3000\tM5:fe99a62981ea7dcf87522ff6de76a9af\n\
         @RG\tID:rg1\tSM:sample1\n",
    );
    for i in 0..60 {
        text.push_str(&format!(
            "r{i:02}\t0\tchr1\t1001\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n"
        ));
    }
    let bam = bam_from_sam_text(dir.path(), "swapped_ds", &text);
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let (_, stats) = run(&mut source, &reference, &[iv(0, 900, 1100)]);
    assert_eq!(stats.downsample_events.len(), 1);
    let e = stats.downsample_events[0];
    assert_eq!(
        (e.contig, e.start, e.reads_seen, e.draws),
        (0, 1001, 60, 10)
    );
}

#[test]
fn more_than_one_sample_is_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let reference = reference();
    let text = "@HD\tVN:1.6\tSO:coordinate\n\
        @SQ\tSN:chr1\tLN:3000\tM5:fe99a62981ea7dcf87522ff6de76a9af\n\
        @SQ\tSN:chr2\tLN:1500\tM5:00b79bab52b11f9115dcd3c3f464ca55\n\
        @RG\tID:rg1\tSM:s1\n\
        @RG\tID:rg2\tSM:s2\n\
        @RG\tID:rg3\tSM:s1\n\
        a\t0\tchr1\t100\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\n";
    let bam = bam_from_sam_text(dir.path(), "two_samples", text);
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let err = find_regions(
        &mut source,
        &reference,
        &[iv(0, 1, 3000)],
        2,
        &mut rng,
        &mut |_, _| Ok(()),
    )
    .unwrap_err();
    match err {
        HcError::MultipleSamples { samples } => assert_eq!(samples, ["s1", "s2"]),
        e => panic!("unexpected error {e}"),
    }
}

// ---------------------------------------------------------------------------------------------
// Outputs
// ---------------------------------------------------------------------------------------------

#[test]
fn igv_and_reads_rows_are_byte_exact() {
    let span = |start, end, active| RegionSpan {
        contig: 0,
        start,
        end,
        active,
    };
    let mut a = AssemblyRegion::new(span(1, 300, false), 0, 3000);
    let mut b = AssemblyRegion::new(span(301, 362, true), 0, 3000);
    let c = AssemblyRegion::new(span(2950, 3000, false), 0, 3000);
    assert_eq!((a.padded_start, a.padded_end), (1, 400));
    assert_eq!((b.padded_start, b.padded_end), (201, 462));
    assert_eq!((c.padded_start, c.padded_end), (2850, 3000));
    let read = |name: &str| {
        Arc::new(HcRead {
            name: name.as_bytes().to_vec(),
            flags: 0,
            contig: 0,
            start: 250,
            end: 259,
            cigar: Vec::new(),
            bases: Vec::new(),
            quals: Vec::new(),
            mapq: 60,
            mate_contig: None,
            mate_start: None,
            template_len: 0,
            data: Default::default(),
        })
    };
    a.reads = vec![read("x")];
    b.reads = vec![read("x"), read("y")];

    let mut igv = Vec::new();
    write_igv_header(&mut igv).unwrap();
    let mut rows = Vec::new();
    for r in [&a, &b, &c] {
        write_igv_rows(&mut igv, r, "chr1").unwrap();
        write_reads_row(&mut rows, r, "chr1").unwrap();
    }
    assert_eq!(
        String::from_utf8(igv).unwrap(),
        "#track graphType=line\n\
         Chromosome\tStart\tEnd\tFeature\tAssemblyRegions\n\
         chr1\t0\t1\tend-marker\t0.00000\n\
         chr1\t0\t300\tsize=300\t-1.00000\n\
         chr1\t300\t301\tend-marker\t0.00000\n\
         chr1\t300\t362\tsize=62\t1.00000\n\
         chr1\t2949\t2950\tend-marker\t0.00000\n\
         chr1\t2949\t3000\tsize=51\t-1.00000\n"
    );
    assert_eq!(
        String::from_utf8(rows).unwrap(),
        "chr1:1-300\tfalse\t1\nchr1:301-362\ttrue\t2\nchr1:2950-3000\tfalse\t0\n"
    );
}

/// GATK's walker applies region i after region i+1 has been loaded
/// (`AssemblyRegionIterator.next`), so the generator the sink receives for region i has seen the
/// downsampler's draws for every read pulled while loading region i+1. In `handoff.sam` the
/// reads at chrA:1400 (70 at one start, downsampled) are pulled between the point where the
/// active region chrA:963-1037 is ready and the point where the next region is loaded: the
/// region must be handed out after those draws (applying a region as soon as it is ready would
/// hand it the untouched generator). `tests/golden/hc/vcf/handoff.p2.vcf` pins the same order
/// against GATK through the QD fix-up.
#[test]
fn regions_are_handed_out_after_the_next_region_is_loaded() {
    let dir = tempfile::tempdir().unwrap();
    let bam = bam_from_fixture(dir.path(), "handoff.sam");
    let reference = reference::open(&hc_fixture("ref_asm.fa")).unwrap();
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let intervals = whole_contigs_in_reads_order(&mut source, &reference).unwrap();
    let rng = RefCell::new(JavaRandom::new(GATK_RANDOM_SEED));
    let initial = rng.borrow().seed();
    let mut handed = Vec::new();
    let stats = find_regions(
        &mut source,
        &reference,
        &intervals,
        2,
        &mut CellRandom(&rng),
        &mut |r, index| {
            assert_eq!(index as usize, handed.len());
            handed.push((
                (r.span.contig, r.span.start, r.span.end),
                rng.borrow().seed(),
            ));
            Ok(())
        },
    )
    .unwrap();
    let events: Vec<(usize, i32)> = stats
        .downsample_events
        .iter()
        .map(|e| (e.contig, e.start))
        .collect();
    assert_eq!(events, [(0, 1400)]);
    let seed_of = |start: i32| {
        handed
            .iter()
            .find(|((c, s, _), _)| *c == 0 && *s == start)
            .unwrap_or_else(|| panic!("no region at chrA:{start}: {handed:?}"))
            .1
    };
    assert_eq!(seed_of(901), initial, "{handed:?}");
    assert_ne!(seed_of(963), initial, "{handed:?}");
}

/// A draw from the run's generator.
#[derive(Debug, PartialEq)]
enum Draw {
    /// The positional downsampler's `nextInt`s for the alignment start at this chrA position.
    Downsample(i32),
    /// HaplotypeCaller's QD fix-up `nextGaussian` in the region applied.
    QdFixUp,
}

/// The generator's draws in order, each with the index of the region it belongs to: a QD
/// fix-up to the region being applied, a downsampler draw to the first region applied after it
/// (the number of regions handed out before it). `handed` is the generator as each region
/// reached the sink (before its own draws) and the number of fix-ups the sink drew for it.
fn draw_order(
    handed: &[(JavaRandom, usize)],
    events: &[rgatk_hc::DownsampleEvent],
) -> Vec<(Draw, usize)> {
    let mut replay = JavaRandom::new(GATK_RANDOM_SEED);
    let mut events = events.iter();
    let mut out = Vec::new();
    let mut downsample = |replay: &mut JavaRandom, k: usize, out: &mut Vec<(Draw, usize)>| {
        let e = events.next()?;
        // ReservoirDownsampler.submit: nextInt(readsSeen) for every read past the 50th.
        for seen in 51..=e.reads_seen {
            replay.next_int_bounded(seen as i32);
        }
        out.push((Draw::Downsample(e.start), k));
        Some(())
    };
    for (k, (seen, fix_ups)) in handed.iter().enumerate() {
        while replay != *seen {
            downsample(&mut replay, k, &mut out)
                .unwrap_or_else(|| panic!("region {k}: draws no downsampler event explains"));
        }
        for _ in 0..*fix_ups {
            replay.next_gaussian();
            out.push((Draw::QdFixUp, k));
        }
    }
    while downsample(&mut replay, handed.len(), &mut out).is_some() {}
    out
}

/// GATK's `IntervalAlignmentContextIterator` hands out a locus only after moving its
/// `LocusIteratorByState` on to the first pileup at or after the next locus
/// (IntervalAlignmentContextIterator.java:66-69, 93-101), and no further: when the walker
/// applies region i, the reads starting one locus past the one that loaded region i+1 have been
/// taken in, plus a peek at the next read. In `lookahead.sam`:
/// - region 4 (chrA:961-1049, hom SNPs at 1000 and 1010) is applied once chrA:1050-1349 (padded
///   to 1449) is loaded at locus 1450; taking in the second of the two reads at 1451 pulls the
///   71-read start at 1452 through the downsampler, so those draws come before region 4's
///   fix-ups (pulling only through locus 1450 would put them after);
/// - region 8 (chrA:1663-1737, hom SNP at 1700) is applied once chrA:1738-2037 (padded to 2137)
///   is loaded at locus 2138; the 70-read start at 2141 is pulled only by the last of the three
///   reads at 2140, so its draws come after region 8's fix-up (pulling through locus 2140 would
///   put them before).
///
/// `tests/golden/hc/vcf/lookahead.p2.vcf` pins the same order against GATK through the three QD
/// values (the third is a fresh `nextGaussian` pair, so the second start's draws show in it).
#[test]
fn reads_are_taken_in_one_locus_ahead_of_the_region_handoff() {
    let dir = tempfile::tempdir().unwrap();
    let bam = bam_from_fixture(dir.path(), "lookahead.sam");
    let reference = reference::open(&hc_fixture("ref_asm.fa")).unwrap();
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let intervals = whole_contigs_in_reads_order(&mut source, &reference).unwrap();
    let rng = RefCell::new(JavaRandom::new(GATK_RANDOM_SEED));
    let mut spans = Vec::new();
    let mut handed = Vec::new();
    let stats = find_regions(
        &mut source,
        &reference,
        &intervals,
        2,
        &mut CellRandom(&rng),
        &mut |r, _| {
            let mut rng = rng.borrow_mut();
            let span = (r.span.contig, r.span.start, r.span.end);
            // The hom SNPs have QD >= 35: HaplotypeCaller draws a fix-up for each.
            let fix_ups = [1000, 1010, 1700]
                .iter()
                .filter(|&&p| span.0 == 0 && span.1 <= p && p <= span.2)
                .count();
            handed.push((rng.clone(), fix_ups));
            spans.push(span);
            for _ in 0..fix_ups {
                rng.next_gaussian();
            }
            Ok(())
        },
    )
    .unwrap();
    assert_eq!(spans[4], (0, 961, 1049), "{spans:?}");
    assert_eq!(spans[5], (0, 1050, 1349), "{spans:?}");
    assert_eq!(spans[8], (0, 1663, 1737), "{spans:?}");
    assert_eq!(spans[9], (0, 1738, 2037), "{spans:?}");
    assert_eq!(
        draw_order(&handed, &stats.downsample_events),
        [
            (Draw::Downsample(1452), 4),
            (Draw::QdFixUp, 4),
            (Draw::QdFixUp, 4),
            (Draw::QdFixUp, 8),
            (Draw::Downsample(2141), 9),
        ]
    );
}
