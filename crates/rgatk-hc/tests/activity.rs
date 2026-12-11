//! Locus pileups (`LocusIteratorByState` inside `IntervalAlignmentContextIterator`) and
//! `HaplotypeCallerEngine.isActive` against GATK 4.6.2.0.
//!
//! Every expected value comes from GATK itself: `scripts/oracle/hc-fixtures.jsh` (section
//! "pileup activity") runs the real `LocusIteratorByState`, `IntervalAlignmentContextIterator`
//! and `HaplotypeCallerEngine.isActive` (engines with `--sample-ploidy` 1..4) over
//! `tests/fixtures/hc/pileup.sam` and over hand-built reads, and writes
//! `tests/data/pileup_activity.tsv`. Nothing here is taken from the Task 7 region gate.

mod common;

use std::fs::File;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use common::{f64_hex, fixture as data_fixture, hex};
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::Data;
use noodles::sam::alignment::Record as _;
use noodles::{bam, csi, sam};
use rgatk_common::reference::{self, Reference};
use rgatk_hc::activity::{
    calc_genotype_likelihoods_of_ref_vs_any, count_high_quality_soft_clips, is_active,
    ActivityKind, ActivityState,
};
use rgatk_hc::gatk_math::RunningAverage;
use rgatk_hc::pileup::{LocusIterator, LocusPoll, PileupElement};
use rgatk_hc::{iupac_transform, passes_hc_filters, CigarOp, HcRead, Interval, ReadSource};

const MBQ: u8 = 10;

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

/// `pileup.sam` as BAM + BAI in `dir`.
fn pileup_bam(dir: &Path) -> PathBuf {
    let text = std::fs::read_to_string(hc_fixture("pileup.sam")).unwrap();
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let bam_path = dir.join("pileup.bam");
    let mut writer = bam::io::Writer::new(File::create(&bam_path).unwrap());
    writer.write_header(&header).unwrap();
    for r in reader.record_bufs(&header) {
        writer.write_alignment_record(&header, &r.unwrap()).unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);
    let index = build_bai(&bam_path);
    bam::bai::fs::write(dir.join("pileup.bam.bai"), &index).unwrap();
    bam_path
}

/// The reads of one contig as the engine sees them (all fixture reads pass the HC filters and no
/// start holds more than 50 reads, so the downsampler passes them through unchanged).
fn contig_reads(source: &mut ReadSource, contig: usize, len: i32) -> Vec<HcRead> {
    let whole = [Interval {
        contig,
        start: 1,
        end: len,
    }];
    let mut reads: Vec<HcRead> = source
        .query(contig, &whole)
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    for r in &mut reads {
        iupac_transform(r).unwrap();
        assert!(passes_hc_filters(r, source.header()), "{}", r.name_str());
    }
    reads
}

fn iv(contig: usize, start: i32, end: i32) -> Interval {
    Interval { contig, start, end }
}

/// The unpadded intervals of the oracle run (hc-fixtures.jsh `writePileupActivity`).
fn oracle_intervals(contig: usize) -> Vec<Interval> {
    match contig {
        0 => vec![
            iv(0, 1, 5),
            iv(0, 195, 300),
            iv(0, 305, 470),
            iv(0, 490, 560),
            iv(0, 588, 760),
            iv(0, 815, 880),
            iv(0, 2995, 3000),
        ],
        _ => vec![iv(1, 1, 1500)],
    }
}

fn flags(e: &PileupElement) -> String {
    [
        e.is_deletion,
        e.before_deletion,
        e.after_deletion,
        e.before_insertion,
        e.after_insertion,
        e.next_to_soft_clip,
    ]
    .iter()
    .map(|&b| if b { '1' } else { '0' })
    .collect()
}

fn elements_str(elements: &[PileupElement], reads: &[HcRead]) -> String {
    if elements.is_empty() {
        return "-".to_string();
    }
    elements
        .iter()
        .map(|e| {
            format!(
                "{}:{}:{}:{}:{}",
                reads[e.read].name_str(),
                e.offset,
                e.base,
                e.qual,
                flags(e)
            )
        })
        .collect::<Vec<_>>()
        .join(",")
}

/// One locus: position, pileup string, and the state string for ploidies 1..4 (formatted as the
/// oracle's `stateStr`: prob hex / GATK state name / result value hex or "-").
type Locus = (i32, String, [String; 4]);

fn state_str(
    state: &ActivityState,
    elements: &[PileupElement],
    reads: &[HcRead],
    ref_base: u8,
    ploidy: usize,
    mbq: u8,
) -> String {
    if elements.is_empty() {
        assert_eq!(state.kind, ActivityKind::Normal);
        return format!("{}/NONE/-", hex(state.prob));
    }
    // GATK's result value is the HQ soft-clip mean even for state NONE.
    let mut hq = RunningAverage::new();
    calc_genotype_likelihoods_of_ref_vs_any(
        ploidy.max(2),
        elements,
        reads,
        ref_base,
        mbq,
        Some(&mut hq),
        false,
    );
    match state.kind {
        ActivityKind::Normal => format!("{}/NONE/{}", hex(state.prob), hex(hq.mean())),
        ActivityKind::HighQualitySoftClips(m) => {
            assert_eq!(m.to_bits(), hq.mean().to_bits());
            format!("{}/HIGH_QUALITY_SOFT_CLIPS/{}", hex(state.prob), hex(m))
        }
    }
}

fn locus(pos: i32, elements: &[PileupElement], reads: &[HcRead], ref_base: u8, mbq: u8) -> Locus {
    let states = [1, 2, 3, 4].map(|p| {
        let s = is_active(pos, elements, reads, ref_base, p, mbq);
        assert_eq!(s.pos, pos);
        state_str(&s, elements, reads, ref_base, p, mbq)
    });
    (pos, elements_str(elements, reads), states)
}

/// Runs a `LocusIterator` over `reads`. `batch` 0 pushes every read and finishes before polling;
/// otherwise reads are pushed `batch` at a time and the iterator is drained until it asks for
/// more (the streaming use of Task 6's driver).
fn run(
    intervals: &[Interval],
    reads: &[HcRead],
    ref_bases: &[u8],
    mbq: u8,
    batch: usize,
) -> Vec<Locus> {
    let mut it = LocusIterator::new(intervals);
    let mut out = Vec::new();
    let mut next = 0;
    if batch == 0 {
        for r in reads {
            it.push(r.clone());
        }
        it.finish();
        next = reads.len();
    }
    loop {
        match it.next_locus().unwrap() {
            LocusPoll::Ready(pos, elements) => {
                let ref_base = ref_bases[pos as usize - 1];
                out.push(locus(pos, &elements, it.reads(), ref_base, mbq));
            }
            LocusPoll::NeedReads => {
                assert!(
                    next < reads.len() || batch == 0,
                    "asked for reads after finish"
                );
                let end = (next + batch).min(reads.len());
                for r in &reads[next..end] {
                    it.push(r.clone());
                }
                next = end;
                if next == reads.len() {
                    it.finish();
                }
            }
            LocusPoll::Done => break,
        }
    }
    out
}

struct Oracle {
    loci: Vec<(String, Locus, u8)>,
    hand_reads: Vec<HcRead>,
    hand_loci: Vec<(u8, Locus, u8)>,
}

fn parse_locus(f: &[&str]) -> (Locus, u8) {
    // <pos> <refBase> <elements> <state 1..4>
    let pos: i32 = f[0].parse().unwrap();
    let ref_base = f[1].as_bytes()[0];
    let states = [f[3], f[4], f[5], f[6]].map(str::to_string);
    ((pos, f[2].to_string(), states), ref_base)
}

fn parse_cigar(s: &str) -> Vec<(CigarOp, u32)> {
    let mut out = Vec::new();
    let mut n = 0u32;
    for c in s.bytes() {
        if c.is_ascii_digit() {
            n = n * 10 + u32::from(c - b'0');
            continue;
        }
        let op = match c {
            b'M' => CigarOp::Match,
            b'I' => CigarOp::Insertion,
            b'D' => CigarOp::Deletion,
            b'N' => CigarOp::Skip,
            b'S' => CigarOp::SoftClip,
            b'H' => CigarOp::HardClip,
            b'P' => CigarOp::Pad,
            b'=' => CigarOp::SequenceMatch,
            b'X' => CigarOp::SequenceMismatch,
            _ => panic!("cigar {s}"),
        };
        out.push((op, n));
        n = 0;
    }
    out
}

fn hand_read(f: &[&str]) -> HcRead {
    // <name> <flags> <start> <cigar> <bases> <quals> <mateStart> <tlen>
    let cigar = parse_cigar(f[3]);
    let start: i32 = f[2].parse().unwrap();
    let ref_len: u32 = cigar
        .iter()
        .filter(|(op, _)| op.consumes_reference())
        .map(|&(_, n)| n)
        .sum();
    let mate_start: i32 = f[6].parse().unwrap();
    HcRead {
        name: f[0].as_bytes().to_vec(),
        flags: f[1].parse().unwrap(),
        contig: 0,
        start,
        end: start + ref_len as i32 - 1,
        cigar,
        bases: f[4].as_bytes().to_vec(),
        quals: f[5].split(',').map(|q| q.parse().unwrap()).collect(),
        mapq: 60,
        mate_contig: None,
        mate_start: (mate_start != 0).then_some(mate_start),
        template_len: f[7].parse().unwrap(),
        data: Data::default(),
    }
}

fn oracle() -> Oracle {
    let text = data_fixture("pileup_activity.tsv");
    let mut o = Oracle {
        loci: Vec::new(),
        hand_reads: Vec::new(),
        hand_loci: Vec::new(),
    };
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        match f[0] {
            "locus" => {
                let (l, r) = parse_locus(&f[2..]);
                o.loci.push((f[1].to_string(), l, r));
            }
            "hread" => o.hand_reads.push(hand_read(&f[2..])),
            "hlocus" => {
                let mbq: u8 = f[2].parse().unwrap();
                assert_eq!(f[3], "chr1");
                let (l, r) = parse_locus(&f[4..]);
                o.hand_loci.push((mbq, l, r));
            }
            other => panic!("unknown line kind {other}"),
        }
    }
    o
}

fn assert_loci_eq(what: &str, got: &[Locus], want: &[&Locus]) {
    assert_eq!(got.len(), want.len(), "{what}: locus count");
    let mut bad = Vec::new();
    for (g, w) in got.iter().zip(want) {
        if g != *w {
            bad.push(format!("{what}\n  got  {g:?}\n  want {w:?}"));
        }
    }
    assert!(
        bad.is_empty(),
        "{} of {} loci differ:\n{}",
        bad.len(),
        got.len(),
        bad[..bad.len().min(8)].join("\n")
    );
}

fn contig_bases(reference: &Reference, name: &str) -> Vec<u8> {
    let mut b = reference.contig_bases(name).unwrap();
    b.make_ascii_uppercase();
    b
}

#[test]
fn fixture_pileups_and_activity_match_gatk() {
    let o = oracle();
    let dir = tempfile::tempdir().unwrap();
    let bam = pileup_bam(dir.path());
    let reference = reference();
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    for (contig, name, len) in [(0usize, "chr1", 3000), (1, "chr2", 1500)] {
        let reads = contig_reads(&mut source, contig, len);
        let bases = contig_bases(&reference, name);
        let want: Vec<&Locus> = o
            .loci
            .iter()
            .filter(|(c, _, _)| c == name)
            .map(|(_, l, r)| {
                assert_eq!(bases[l.0 as usize - 1], *r, "{name}:{} ref base", l.0);
                l
            })
            .collect();
        for batch in [0, 1, 7, 1000] {
            let got = run(&oracle_intervals(contig), &reads, &bases, MBQ, batch);
            assert_loci_eq(&format!("{name} batch {batch}"), &got, &want);
        }
    }
}

/// The reader stores each read once as an `Arc`: a `LocusIterator` over shared reads gives the
/// same pileups, and `is_active` over them the same states (prob bits and kind), at every locus
/// of the fixture run, as over owned reads.
#[test]
fn is_active_takes_shared_reads() {
    let dir = tempfile::tempdir().unwrap();
    let bam = pileup_bam(dir.path());
    let reference = reference();
    let mut source = ReadSource::open(&bam, None, &reference).unwrap();
    let mut loci = 0;
    for (contig, name, len) in [(0usize, "chr1", 3000), (1, "chr2", 1500)] {
        let reads = contig_reads(&mut source, contig, len);
        let bases = contig_bases(&reference, name);
        let intervals = oracle_intervals(contig);
        let mut owned: LocusIterator = LocusIterator::new(&intervals);
        let mut shared: LocusIterator<Arc<HcRead>> = LocusIterator::new(&intervals);
        for r in &reads {
            owned.push(r.clone());
            shared.push(Arc::new(r.clone()));
        }
        owned.finish();
        shared.finish();
        loop {
            let (a, b) = (owned.next_locus().unwrap(), shared.next_locus().unwrap());
            let (pos, elements) = match (a, b) {
                (LocusPoll::Ready(pa, ea), LocusPoll::Ready(pb, eb)) => {
                    assert_eq!((pa, &ea), (pb, &eb), "{name}: pileup");
                    (pa, ea)
                }
                (LocusPoll::Done, LocusPoll::Done) => break,
                (a, b) => panic!("{name}: polls differ: {a:?} vs {b:?}"),
            };
            assert_eq!(owned.reads().len(), shared.reads().len());
            let ref_base = bases[pos as usize - 1];
            for ploidy in 1..=4 {
                let o = is_active(pos, &elements, owned.reads(), ref_base, ploidy, MBQ);
                let s = is_active(pos, &elements, shared.reads(), ref_base, ploidy, MBQ);
                assert_eq!(s.pos, o.pos);
                assert_eq!(
                    s.prob.to_bits(),
                    o.prob.to_bits(),
                    "{name}:{pos} ploidy {ploidy}"
                );
                match (o.kind, s.kind) {
                    (ActivityKind::Normal, ActivityKind::Normal) => {}
                    (
                        ActivityKind::HighQualitySoftClips(x),
                        ActivityKind::HighQualitySoftClips(y),
                    ) => {
                        assert_eq!(x.to_bits(), y.to_bits(), "{name}:{pos} ploidy {ploidy}")
                    }
                    (x, y) => panic!("{name}:{pos} ploidy {ploidy}: {x:?} vs {y:?}"),
                }
            }
            assert!(owned.look_ahead().unwrap() && shared.look_ahead().unwrap());
            loci += 1;
        }
    }
    assert!(loci > 500, "{loci} loci");
}

#[test]
fn hand_built_reads_match_gatk() {
    let o = oracle();
    let bases = contig_bases(&reference(), "chr1");
    let intervals = [iv(0, 998, 1010)];
    for mbq in [10u8, 0, 20] {
        let want: Vec<&Locus> = o
            .hand_loci
            .iter()
            .filter(|(m, _, _)| *m == mbq)
            .map(|(_, l, _)| l)
            .collect();
        assert!(!want.is_empty());
        let got = run(&intervals, &o.hand_reads, &bases, mbq, 0);
        assert_loci_eq(&format!("hand mbq {mbq}"), &got, &want);
    }
}

/// The named cases of the fixture design, checked against GATK's values (above) and for the
/// property each locus was built to show.
#[test]
fn named_fixture_cases() {
    let o = oracle();
    let get = |contig: &str, pos: i32| -> &Locus {
        &o.loci
            .iter()
            .find(|(c, l, _)| c == contig && l.0 == pos)
            .unwrap_or_else(|| panic!("{contig}:{pos}"))
            .1
    };
    let prob = |s: &str| f64_hex(&s[..16]);
    // Empty pileups (no coverage at chr1:1-5, the 715-819 gap) are 0.
    for pos in [1, 3, 5, 720, 815] {
        let l = get("chr1", pos);
        assert_eq!(l.1, "-");
        assert!(l.2.iter().all(|s| s == "0000000000000000/NONE/-"), "{l:?}");
    }
    // All-ref depth: 0.
    assert!(get("chr1", 205).2.iter().all(|s| prob(s) == 0.0));
    // One high-quality alt among refs (chr1:220): active, ploidy 1 behaves as 2, ploidy 3 differs.
    let alt = get("chr1", 220);
    assert!(prob(&alt.2[1]) > 0.0);
    assert_eq!(alt.2[0], alt.2[1]);
    assert_ne!(alt.2[2], alt.2[1]);
    // Deletion (chr1:320, three reads deleting).
    assert!(get("chr1", 320).1.contains("del1:19:68:16:100000"));
    assert!(prob(&get("chr1", 320).2[1]) > 0.5);
    // Insertion neighbours: before (chr1:419) and after (chr1:420) the 2I of ins1.
    assert!(get("chr1", 419).1.contains("ins1:19:"));
    assert!(get("chr1", 419).1.contains(":000100"));
    assert!(get("chr1", 420).1.contains("ins1:22:"));
    // Soft-clip neighbour with 10 HQ clipped bases: HIGH_QUALITY_SOFT_CLIPS, mean 10.
    assert!(get("chr1", 510).2[1].contains("/HIGH_QUALITY_SOFT_CLIPS/4024000000000000"));
    // Adaptor: ad_fwd (start 600, TLEN 30) is dropped from chr1:630 on.
    assert!(get("chr1", 629).1.contains("ad_fwd:"));
    assert!(!get("chr1", 630).1.contains("ad_fwd:"));
}

fn element(read: usize, offset: usize, base: u8, qual: u8) -> PileupElement {
    PileupElement {
        read,
        offset,
        base,
        qual,
        is_deletion: false,
        before_deletion: false,
        after_deletion: false,
        before_insertion: false,
        after_insertion: false,
        next_to_soft_clip: false,
    }
}

#[test]
fn hand_built_pileups() {
    let reads: Vec<HcRead> = Vec::new();
    // Empty pileup: probability 0, normal state.
    let s = is_active(7, &[], &reads, b'A', 2, MBQ);
    assert_eq!((s.pos, s.prob, s.kind), (7, 0.0, ActivityKind::Normal));
    // All ref: 0.
    let refs: Vec<_> = (0..5).map(|i| element(i, 0, b'A', 40)).collect();
    assert_eq!(is_active(7, &refs, &reads, b'A', 2, MBQ).prob, 0.0);
    // Only skipped elements (qual <= mbq, not deletions): read count 0, all-zero likelihoods.
    let low: Vec<_> = (0..5).map(|i| element(i, 0, b'C', MBQ)).collect();
    assert_eq!(is_active(7, &low, &reads, b'A', 2, MBQ).prob, 0.0);
    // Ploidy 1 is evaluated as 2.
    let mut mixed = refs.clone();
    mixed.extend((0..3).map(|i| element(5 + i, 0, b'C', 35)));
    let p1 = is_active(7, &mixed, &reads, b'A', 1, MBQ);
    let p2 = is_active(7, &mixed, &reads, b'A', 2, MBQ);
    let p3 = is_active(7, &mixed, &reads, b'A', 3, MBQ);
    assert_eq!(p1.prob.to_bits(), p2.prob.to_bits());
    assert!(p2.prob > 0.0);
    assert_ne!(p2.prob.to_bits(), p3.prob.to_bits());
    // A deletion counts at quality 30 even at --mbq 40.
    let mut del = element(0, 0, b'D', 16);
    del.is_deletion = true;
    let d = is_active(7, &[del], &reads, b'A', 2, 40);
    assert!(d.prob > 0.0);
}

#[test]
fn high_quality_soft_clip_count() {
    let read = hand_read(&[
        "r",
        "0",
        "100",
        "2H3S4M2I1M2S",
        "AAAAAAAAAAAA",
        "29,28,200,40,40,40,40,40,40,40,29,30",
        "0",
        "0",
    ]);
    // Clipped bases with qual > 28 as signed bytes: 29 (yes), 28 (no), 200 (-56, no); 29, 30.
    assert_eq!(count_high_quality_soft_clips(&read, 28), 3);
}

/// `AlignmentStateMachine.stepForwardOnGenome` throws `UserException.MalformedRead` for a read
/// whose first reference element is a deletion (one behind a pad passes the HC cigar filter).
/// GATK throws before handing out the first locus: `IntervalAlignmentContextIterator`'s
/// constructor already takes the read in (IntervalAlignmentContextIterator.java:41-48).
#[test]
fn read_starting_with_deletion_is_malformed() {
    let read = hand_read(&[
        "bad",
        "0",
        "1000",
        "1P2D5M",
        "ACGTA",
        "40,40,40,40,40",
        "0",
        "0",
    ]);
    let mut it = LocusIterator::new(&[iv(0, 999, 1010)]);
    it.push(read);
    it.finish();
    let err = it.next_locus().unwrap_err().to_string();
    assert!(
        err.starts_with("Read bad is malformed: read starts with deletion. Cigar: 1P2D5M."),
        "{err}"
    );
}
