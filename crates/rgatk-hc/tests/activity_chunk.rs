//! Activity chunks (`rgatk_hc::activity_chunk`) against the sequential reader's `LocusIterator`.
//!
//! A chunk is a run of interval positions with the reads that overlap it, in arrival order. Its
//! worker builds the pileups with `pileup_elements_over_span` and runs `is_active` per position;
//! the reader's profile needs only `(prob, soft_clips)` of each. These tests check, bit for bit,
//! that a chunk gives what `LocusIterator` + `is_active` give at every locus, whatever the chunk
//! size, and that the two numbers keep the band-pass profile exactly.

mod common;

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use common::readergen::{bam_for, hc_fixture, reader_cases};
use common::vcfcases::{self, root};
use common::{java_bits, u01, XorShift64, SEED};
use rgatk_common::reference;
use rgatk_hc::activity_chunk::{chunk_activity, ActivityChunk, PositionActivity};
use rgatk_hc::pileup::pileup_elements_over_span;
use rgatk_hc::regions::{
    MAX_ASSEMBLY_REGION_SIZE, MIN_ASSEMBLY_REGION_SIZE, MIN_BASE_QUALITY_SCORE,
};
use rgatk_hc::{
    is_active, iupac_transform, padded, parse_intervals, passes_hc_filters,
    whole_contigs_in_reads_order, ActivityKind, ActivityState, BandPassActivityProfile, HcRead,
    Interval, LocusIterator, LocusPoll, PileupElement, PositionalDownsampler, ReadSource,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

/// One reads file with its reference, `-L` values (none: whole contigs) and ploidy.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Input {
    bam: PathBuf,
    reference: PathBuf,
    intervals: Vec<String>,
    ploidy: usize,
}

/// The `-L` values of a case's arguments, a file value made absolute.
fn l_args(args: &[String]) -> Vec<String> {
    args.chunks(2)
        .filter(|pair| pair[0] == "-L")
        .map(|pair| {
            if pair[1].starts_with("tests/") {
                root().join(&pair[1]).to_string_lossy().into_owned()
            } else {
                pair[1].clone()
            }
        })
        .collect()
}

/// Every input of `vcf_cases.tsv` and `gvcf_cases.tsv`, and the reader cases that run to their
/// end, each once.
fn inputs(dir: &Path) -> Vec<Input> {
    let mut set = BTreeSet::new();
    for case in vcfcases::cases().iter().chain(&vcfcases::gvcf_cases()) {
        set.insert(Input {
            bam: vcfcases::input(case),
            reference: hc_fixture(&case.reference),
            intervals: l_args(&case.args),
            ploidy: case.ploidy,
        });
    }
    for case in reader_cases() {
        if case.name == "unsorted" || case.name.starts_with("malformed") {
            continue;
        }
        set.insert(Input {
            bam: bam_for(&case, dir),
            reference: common::readergen::reference_path(),
            intervals: case.intervals.clone(),
            ploidy: 2,
        });
    }
    set.into_iter().collect()
}

/// One shard as the engine sees it: its merged intervals, the reads after the filters and the
/// downsampler in arrival order, and the contig's reference.
struct Shard {
    intervals: Vec<Interval>,
    reads: Vec<Arc<HcRead>>,
    contig_ref: Arc<[u8]>,
}

/// The shards of `input`, or None when it cannot be opened or its read stream fails (those
/// inputs test errors, not activity). One generator across the run, as the reader has.
fn shards(input: &Input) -> Option<Vec<Shard>> {
    let reference = reference::open(&input.reference).ok()?;
    let mut source = ReadSource::open(&input.bam, None, &reference).ok()?;
    let intervals = if input.intervals.is_empty() {
        whole_contigs_in_reads_order(&mut source, &reference).ok()?
    } else {
        parse_intervals(&input.intervals, &reference.dictionary()).ok()?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut out = Vec::new();
    let mut rest = &intervals[..];
    while let Some(first) = rest.first() {
        let n = rest.iter().take_while(|i| i.contig == first.contig).count();
        let (shard, tail) = rest.split_at(n);
        rest = tail;
        let contig = first.contig;
        let reads_id = source.reads_contig(contig)?;
        let contig_len = usize::from(header.reference_sequences()[reads_id].length()) as i32;
        let merged = padded(shard, 0, contig_len);
        let padded_intervals = padded(&merged, 100, contig_len);
        let contig_ref = reference.contig_bases_shared(&names[contig]).ok()?;
        let mut downsampler = PositionalDownsampler::new(50);
        let mut reads = Vec::new();
        for item in source.query(contig, &padded_intervals).ok()? {
            let mut read = item.ok()?;
            iupac_transform(&mut read).ok()?;
            if !passes_hc_filters(&read, &header) {
                continue;
            }
            downsampler.submit(read, &mut rng).ok()?;
            reads.extend(downsampler.drain_ready().map(Arc::new));
        }
        downsampler.finish().ok()?;
        reads.extend(downsampler.drain_ready().map(Arc::new));
        out.push(Shard {
            intervals: merged,
            reads,
            contig_ref,
        });
    }
    Some(out)
}

/// A pileup with each element's read named by its `Arc` (the index differs between the
/// iterator's read list and a chunk's), so two pileups compare element by element, in order.
type Keyed = Vec<(*const HcRead, PileupElement)>;

fn keyed(pileup: &[PileupElement], reads: &[Arc<HcRead>]) -> Keyed {
    pileup
        .iter()
        .map(|e| (Arc::as_ptr(&reads[e.read]), PileupElement { read: 0, ..*e }))
        .collect()
}

/// The sequential reader's pileup and activity at every interval locus of `shard`: a
/// `LocusIterator` fed every read, then `finish`, and `is_active` at each locus. None when the
/// iterator fails (a malformed read) or a locus is past the reference.
fn reference_states(shard: &Shard, ploidy: usize) -> Option<(Vec<ActivityState>, Vec<Keyed>)> {
    let mut libs: LocusIterator<Arc<HcRead>> = LocusIterator::new(&shard.intervals);
    for read in &shard.reads {
        libs.push(Arc::clone(read));
    }
    libs.finish();
    let mut states = Vec::new();
    let mut pileups = Vec::new();
    loop {
        match libs.next_locus().ok()? {
            LocusPoll::Ready(pos, pileup) => {
                let ref_base = *shard.contig_ref.get((pos - 1) as usize)?;
                pileups.push(keyed(&pileup, libs.reads()));
                states.push(is_active(
                    pos,
                    &pileup,
                    libs.reads(),
                    ref_base,
                    ploidy,
                    MIN_BASE_QUALITY_SCORE,
                ));
                assert!(libs.look_ahead().ok()?, "look-ahead after finish");
            }
            LocusPoll::NeedReads => panic!("NeedReads after finish"),
            LocusPoll::Done => return Some((states, pileups)),
        }
    }
}

/// `chunk_activity` over `shard`'s interval positions in chunks of `size` positions (cut at
/// interval ends too), each chunk with the reads overlapping it in arrival order; also each
/// chunk's `pileup_elements_over_span`, through one buffer reused across chunks.
fn chunked(shard: &Shard, ploidy: usize, size: i32) -> (Vec<(i32, PositionActivity)>, Vec<Keyed>) {
    let mut out = Vec::new();
    let mut pileups = Vec::new();
    let mut scratch = Vec::new();
    for iv in &shard.intervals {
        let mut a = iv.start;
        while a <= iv.end {
            let b = (i64::from(a) + i64::from(size) - 1).min(i64::from(iv.end)) as i32;
            let chunk = ActivityChunk {
                start: a,
                end: b,
                reads: shard
                    .reads
                    .iter()
                    .filter(|r| r.start <= b && r.end >= a)
                    .cloned()
                    .collect(),
                contig_ref: Arc::clone(&shard.contig_ref),
                ploidy,
            };
            let values = chunk_activity(&chunk).unwrap();
            assert_eq!(values.len(), (b - a + 1) as usize, "chunk {a}-{b}");
            out.extend((a..=b).zip(values));
            pileup_elements_over_span(&chunk.reads, a, b, &mut scratch).unwrap();
            assert_eq!(scratch.len(), (b - a + 1) as usize, "chunk {a}-{b}");
            pileups.extend(scratch.iter().map(|p| keyed(p, &chunk.reads)));
            if b == iv.end {
                break;
            }
            a = b + 1;
        }
    }
    (out, pileups)
}

#[test]
fn chunks_give_the_locus_iterators_activity() {
    let dir = tempfile::tempdir().unwrap();
    let inputs = inputs(dir.path());
    let (mut compared, mut positions, mut active, mut clipped, mut skipped) = (0, 0, 0, 0, 0);
    let mut elements = 0;
    for input in &inputs {
        let Some(shards) = shards(input) else {
            skipped += 1;
            continue;
        };
        for shard in &shards {
            let Some((want, want_pileups)) = reference_states(shard, input.ploidy) else {
                skipped += 1;
                continue;
            };
            for size in [1, 2, 7, 1000] {
                let (got, got_pileups) = chunked(shard, input.ploidy, size);
                assert_eq!(got.len(), want.len(), "{input:?} size {size}");
                // The same elements in the same order: is_active sums them in that order.
                for (i, (g, w)) in got_pileups.iter().zip(&want_pileups).enumerate() {
                    assert_eq!(g, w, "{input:?} size {size} at {}", want[i].pos);
                }
                assert_eq!(got_pileups.len(), want_pileups.len());
                for ((pos, value), state) in got.iter().zip(&want) {
                    let expected = PositionActivity::of(state);
                    assert_eq!(*pos, state.pos, "{input:?} size {size}");
                    assert_eq!(
                        (java_bits(value.prob), value.soft_clips),
                        (java_bits(expected.prob), expected.soft_clips),
                        "{input:?} size {size} at {pos}"
                    );
                }
            }
            positions += want.len();
            elements += want_pileups.iter().map(Vec::len).sum::<usize>();
            active += want.iter().filter(|s| s.prob > 0.0).count();
            clipped += want
                .iter()
                .filter(|s| matches!(s.kind, ActivityKind::HighQualitySoftClips(_)))
                .count();
            compared += 1;
        }
    }
    // 331 shards, 609,909 positions, 3,559 active, 327 with soft clips and 2 inputs skipped
    // (a read-stream error) when written.
    assert!(
        compared >= 300
            && positions > 500_000
            && elements > 1_000_000
            && active > 3_000
            && clipped > 100
            && skipped <= 5,
        "{compared} shards, {positions} positions, {elements} elements, {active} active, \
         {clipped} with soft clips, {skipped} skipped"
    );
}

/// A seeded activity state at `pos`: every kind the profile tells apart (soft clips below and
/// above the propagation cap, fractional means), with zero and positive probabilities.
fn seeded_state(g: &mut XorShift64, pos: i32) -> ActivityState {
    let kind = match g.next_u64() % 6 {
        0 => ActivityKind::HighQualitySoftClips(6.01),
        1 => ActivityKind::HighQualitySoftClips(7.9),
        2 => ActivityKind::HighQualitySoftClips(100.0),
        3 => ActivityKind::HighQualitySoftClips(250.0),
        _ => ActivityKind::Normal,
    };
    let prob = match g.next_u64() % 3 {
        0 => 0.0,
        1 => u01(g.next_u64()),
        _ => u01(g.next_u64()) * 1e-3,
    };
    ActivityState { pos, prob, kind }
}

#[test]
fn position_activity_keeps_the_profile() {
    const CONTIG_LEN: i32 = 2_100;
    let mut g = XorShift64::new(SEED ^ 0xAC71);
    // 1,000 loci from the contig start, an -L gap, then 1,000 loci to the contig end.
    let positions: Vec<i32> = (1..=1_000).chain(1_101..=CONTIG_LEN).collect();
    assert_eq!(positions.len(), 2_000);
    let mut direct = BandPassActivityProfile::new(0, CONTIG_LEN);
    let mut through = BandPassActivityProfile::new(0, CONTIG_LEN);
    let mut regions = 0;
    let probs = |p: &BandPassActivityProfile| p.probabilities().map(java_bits).collect::<Vec<_>>();
    for pos in positions {
        let state = seeded_state(&mut g, pos);
        let summary = PositionActivity::of(&state);
        let rebuilt = summary.state(pos);
        assert_eq!(rebuilt.pos, pos);
        assert_eq!(java_bits(rebuilt.prob), java_bits(state.prob));
        // As the cutter does: pop before adding, forced at a gap.
        if !direct.is_empty() {
            let force = pos != direct.end() + 1;
            let a = direct.pop_ready(force, MAX_ASSEMBLY_REGION_SIZE, MIN_ASSEMBLY_REGION_SIZE);
            let b = through.pop_ready(force, MAX_ASSEMBLY_REGION_SIZE, MIN_ASSEMBLY_REGION_SIZE);
            assert_eq!(a, b, "regions before {pos}");
            regions += a.len();
        }
        direct.add(state);
        through.add(rebuilt);
        assert_eq!(probs(&direct), probs(&through), "profile after {pos}");
    }
    let a = direct.pop_ready(true, MAX_ASSEMBLY_REGION_SIZE, MIN_ASSEMBLY_REGION_SIZE);
    let b = through.pop_ready(true, MAX_ASSEMBLY_REGION_SIZE, MIN_ASSEMBLY_REGION_SIZE);
    assert_eq!(a, b, "the last regions");
    regions += a.len();
    assert!(regions >= 10, "{regions} regions");
}
