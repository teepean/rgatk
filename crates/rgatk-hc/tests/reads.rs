//! Read pipeline: indexed query (BAM+BAI, BAM+CSI, CRAM+CRAI built here from the SAM fixtures in
//! tests/fixtures/hc/), IUPAC transformer, HaplotypeCaller read filters, positional downsampler.
use std::collections::BTreeMap;
use std::fs::File;
use std::path::{Path, PathBuf};

use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::Data;
use noodles::sam::alignment::Record as _;
use noodles::{bam, cram, csi, sam};
use rgatk_common::reference::{self, Reference};
use rgatk_hc::{
    failing_hc_filter, iupac_transform, passes_hc_filters, CigarOp, DownsampleEvent, HcError,
    HcRead, HcReadFilter, Interval, PositionalDownsampler, ReadSource,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/hc")
        .join(name)
}

fn reference() -> Reference {
    reference::open(&fixture("ref.fa")).unwrap()
}

fn read_sam(sam_text: &str) -> (sam::Header, Vec<sam::alignment::RecordBuf>) {
    let mut reader = sam::io::Reader::new(sam_text.as_bytes());
    let header = reader.read_header().unwrap();
    let records = reader
        .record_bufs(&header)
        .collect::<Result<Vec<_>, _>>()
        .unwrap();
    (header, records)
}

/// BAM from SAM text, and its index (`.bai`, or `.csi` when `csi`) at `index` if given.
fn write_bam(sam_text: &str, bam_path: &Path, index: Option<(&Path, bool)>) {
    let (header, records) = read_sam(sam_text);
    let mut writer = bam::io::Writer::new(File::create(bam_path).unwrap());
    writer.write_header(&header).unwrap();
    for r in &records {
        writer.write_alignment_record(&header, r).unwrap();
    }
    writer.try_finish().unwrap();
    drop(writer);
    let Some((index_path, csi)) = index else {
        return;
    };
    if csi {
        // A CSI with BAI's geometry (min_shift 14, depth 5).
        let index: csi::Index = build_index(bam_path);
        csi::fs::write(index_path, &index).unwrap();
    } else {
        let index: bam::bai::Index = build_index(bam_path);
        bam::bai::fs::write(index_path, &index).unwrap();
    }
}

fn build_index<I>(bam_path: &Path) -> csi::binning_index::Index<I>
where
    I: csi::binning_index::index::reference_sequence::Index + Default,
{
    let mut reader = bam::io::Reader::new(File::open(bam_path).unwrap());
    let header = reader.read_header().unwrap();
    let mut indexer = csi::binning_index::Indexer::<I>::default();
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

fn bam_with_bai(dir: &Path, sam_name: &str) -> PathBuf {
    let text = std::fs::read_to_string(fixture(sam_name)).unwrap();
    let bam_path = dir.join(sam_name.replace(".sam", ".bam"));
    let bai = dir.join(sam_name.replace(".sam", ".bam.bai"));
    write_bam(&text, &bam_path, Some((&bai, false)));
    bam_path
}

/// CRAM (and `.crai`) of the records of SAM text for which `keep` holds.
fn write_cram(sam_text: &str, cram_path: &Path, keep: impl Fn(&sam::alignment::RecordBuf) -> bool) {
    let (header, records) = read_sam(sam_text);
    let repository = reference().new_repository().unwrap();
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository)
        .build_from_path(cram_path)
        .unwrap();
    writer.write_header(&header).unwrap();
    for r in records.iter().filter(|r| keep(r)) {
        writer.write_alignment_record(&header, r).unwrap();
    }
    writer.try_finish(&header).unwrap();
    drop(writer);
    let index = cram::fs::index(cram_path).unwrap();
    let mut crai = cram_path.as_os_str().to_owned();
    crai.push(".crai");
    cram::crai::fs::write(PathBuf::from(crai), &index).unwrap();
}

fn iv(contig: usize, start: i32, end: i32) -> Interval {
    Interval { contig, start, end }
}

fn names(reads: &[HcRead]) -> Vec<String> {
    reads
        .iter()
        .map(|r| String::from_utf8_lossy(&r.name).into_owned())
        .collect()
}

fn query_all(source: &mut ReadSource, contig: usize, padded: &[Interval]) -> Vec<HcRead> {
    source
        .query(contig, padded)
        .unwrap()
        .collect::<Result<Vec<_>, _>>()
        .unwrap()
}

const TWO_INTERVAL_HITS: [&str; 22] = [
    "edge_left",
    "ok",
    "mq20",
    "mq19",
    "mq255",
    "unmapped_placed",
    "secondary",
    "supplementary",
    "dup",
    "qcfail",
    "zero_ref",
    "bad_cigar",
    "lead_del",
    "no_rg",
    "seq_star",
    "qual_star",
    "n_op",
    "lower",
    "iupac",
    "span_both",
    "in_second",
    "edge_right",
];

fn two_interval_hits() -> Vec<String> {
    TWO_INTERVAL_HITS.iter().map(|n| n.to_string()).collect()
}

#[test]
fn bam_query_returns_overlapping_reads_once_in_order() {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = bam_with_bai(dir.path(), "reads.sam");
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    // Unsorted, overlapping and abutting: htsjdk QueryInterval.optimizeIntervals merges them.
    let padded = [iv(0, 300, 400), iv(0, 100, 150), iv(0, 151, 200)];
    let reads = query_all(&mut source, 0, &padded);
    // span_both (195-304) overlaps both intervals and comes once; zero_ref (10I at 129: htsjdk end
    // 128) and the placed unmapped read (end = its start) are returned as htsjdk returns them.
    assert_eq!(names(&reads), two_interval_hits());
    let span_both = reads.iter().find(|r| r.name == b"span_both").unwrap();
    assert_eq!((span_both.start, span_both.end), (195, 304));
    assert_eq!(span_both.contig, 0);
    let zero_ref = reads.iter().find(|r| r.name == b"zero_ref").unwrap();
    assert_eq!((zero_ref.start, zero_ref.end), (129, 128));
    // A second query on the same source works and sees chr2 only.
    let chr2 = query_all(&mut source, 1, &[iv(1, 1, 1500)]);
    assert_eq!(names(&chr2), ["chr2_read"]);
    assert_eq!(chr2[0].contig, 1);
}

#[test]
fn bam_query_interval_edges() {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = bam_with_bai(dir.path(), "reads.sam");
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    // edge_left is 91-100, edge_right 400-409, after 401-410.
    assert_eq!(
        names(&query_all(&mut source, 0, &[iv(0, 100, 100)])),
        ["edge_left"]
    );
    assert_eq!(
        names(&query_all(&mut source, 0, &[iv(0, 410, 420)])),
        ["after"]
    );
    assert!(query_all(&mut source, 0, &[iv(0, 411, 3000)]).is_empty());
    // span_both (195-304) covers the gap between `between` (250-259) and in_second.
    assert_eq!(
        names(&query_all(&mut source, 0, &[iv(0, 261, 299)])),
        ["span_both"]
    );
    assert!(query_all(&mut source, 0, &[]).is_empty());
}

#[test]
fn hc_read_fields_from_bam() {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = bam_with_bai(dir.path(), "reads.sam");
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    let reads = query_all(&mut source, 0, &[iv(0, 1, 3000)]);
    let get = |n: &str| reads.iter().find(|r| r.name == n.as_bytes()).unwrap();
    let ok = get("ok");
    assert_eq!(ok.flags, 0);
    assert_eq!((ok.start, ok.end, ok.mapq), (120, 129, 60));
    assert_eq!(ok.cigar, vec![(CigarOp::Match, 10)]);
    assert_eq!(ok.quals, vec![40; 10]);
    assert_eq!(ok.mate_contig, None);
    assert_eq!(ok.mate_start, None);
    assert_eq!(ok.template_len, 0);
    assert!(ok.data.get(b"RG").is_some());
    let placed = get("unmapped_placed");
    assert_eq!(placed.flags, 0x5);
    assert_eq!(placed.mapq, 60);
    assert_eq!(
        (placed.mate_contig, placed.mate_start),
        (Some(0), Some(124))
    );
    assert!(get("mq255").mapq == 255);
    // htsjdk BAM: QUAL `*` (0xFF..) decodes as no qualities; SEQ `*` as no bases.
    assert!(get("qual_star").quals.is_empty());
    assert!(get("seq_star").bases.is_empty());
    // Lower-case SEQ cannot survive BAM's 4-bit encoding: it reads back upper-case.
    let lower = get("lower");
    assert_eq!(lower.bases, lower.bases.to_ascii_uppercase());
    assert_eq!(lower.bases.len(), 10);
    assert_eq!(
        get("n_op").cigar,
        vec![
            (CigarOp::Match, 5),
            (CigarOp::Skip, 10),
            (CigarOp::Match, 5)
        ]
    );
    // The unplaced read is not on chr1 and is never returned.
    assert!(reads.iter().all(|r| r.name != b"unplaced"));
}

#[test]
fn csi_index_and_explicit_read_index() {
    let dir = tempfile::tempdir().unwrap();
    let text = std::fs::read_to_string(fixture("reads.sam")).unwrap();
    // `x.bam` with `x.csi` beside it (htsjdk SamFiles.lookForIndex tries x.bai, then x.csi).
    let bam_path = dir.path().join("x.bam");
    write_bam(&text, &bam_path, Some((&dir.path().join("x.csi"), true)));
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    let padded = [iv(0, 100, 200), iv(0, 300, 400)];
    assert_eq!(
        names(&query_all(&mut source, 0, &padded)),
        two_interval_hits()
    );
    // An index elsewhere, given explicitly.
    let bam2 = dir.path().join("y.bam");
    let elsewhere = dir.path().join("idx.bai");
    write_bam(&text, &bam2, Some((&elsewhere, false)));
    assert!(matches!(
        ReadSource::open(&bam2, None, &reference()),
        Err(HcError::MissingIndex { .. })
    ));
    let mut source = ReadSource::open(&bam2, Some(&elsewhere), &reference()).unwrap();
    assert_eq!(
        names(&query_all(&mut source, 0, &padded)),
        two_interval_hits()
    );
}

#[test]
fn missing_index_is_an_error() {
    let dir = tempfile::tempdir().unwrap();
    let text = std::fs::read_to_string(fixture("reads.sam")).unwrap();
    let bam_path = dir.path().join("noindex.bam");
    write_bam(&text, &bam_path, None);
    let err = ReadSource::open(&bam_path, None, &reference()).unwrap_err();
    assert!(matches!(err, HcError::MissingIndex { .. }), "{err}");
    assert!(err.to_string().contains("no index found"), "{err}");
}

#[test]
fn not_bam_or_cram_is_an_error() {
    let err = ReadSource::open(&fixture("reads.sam"), None, &reference()).unwrap_err();
    assert!(matches!(err, HcError::NotBamOrCram { .. }), "{err}");
}

/// GATK compares names and lengths only (tests/golden/hc/dict/bam_m5): a header `M5` that
/// disagrees with the reference is accepted, and nothing is hashed.
#[test]
fn header_m5_is_not_checked_as_gatk_does() {
    let dir = tempfile::tempdir().unwrap();
    let text = std::fs::read_to_string(fixture("reads.sam"))
        .unwrap()
        .replace(
            "M5:fe99a62981ea7dcf87522ff6de76a9af",
            "M5:00000000000000000000000000000000",
        );
    let bam_path = dir.path().join("badm5.bam");
    write_bam(
        &text,
        &bam_path,
        Some((&dir.path().join("badm5.bam.bai"), false)),
    );
    if let Err(e) = ReadSource::open(&bam_path, None, &reference()) {
        panic!("a wrong M5 was refused: {e}");
    }
}

#[test]
fn query_maps_reference_contigs_to_the_reads_dictionary_by_name() {
    let dir = tempfile::tempdir().unwrap();
    // A reads header with chr2 only: reference contig 1 (chr2) is reads contig 0.
    let text: String = std::fs::read_to_string(fixture("reads.sam"))
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with("@SQ\tSN:chr1") && !l.contains("\tchr1\t"))
        .map(|l| format!("{l}\n"))
        .collect();
    let bam_path = dir.path().join("chr2only.bam");
    write_bam(
        &text,
        &bam_path,
        Some((&dir.path().join("chr2only.bam.bai"), false)),
    );
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    assert_eq!(source.reads_contig(1), Some(0));
    assert_eq!(source.reads_contig(0), None);
    let reads = query_all(&mut source, 1, &[iv(1, 1, 1500)]);
    assert_eq!(names(&reads), ["chr2_read"]);
    assert_eq!(reads[0].contig, 0, "HcRead.contig indexes the reads header");
    let err = source.query(0, &[iv(0, 1, 100)]).err().unwrap();
    assert!(matches!(err, HcError::ContigNotInReads { .. }), "{err}");
    assert_eq!(
        err.to_string(),
        "Contig chr1 not present in reads sequence dictionary"
    );
}

#[test]
fn cram_query_matches_bam_with_htsjdk_cram_decoding() {
    let dir = tempfile::tempdir().unwrap();
    let text = std::fs::read_to_string(fixture("reads.sam")).unwrap();
    let bam_path = bam_with_bai(dir.path(), "reads.sam");
    let cram_path = dir.path().join("reads.cram");
    // chr1 records only: noodles' CRAI writer cannot index multi-reference slices. Without
    // seq_star and qual_star: noodles' CRAM writer panics on a SEQ `*` record with a CIGAR, and
    // writes a QUAL `*` record its reader cannot decode ("missing external block").
    let not_in_cram = |name: &[u8]| name == b"seq_star" || name == b"qual_star";
    write_cram(&text, &cram_path, |r| {
        r.reference_sequence_id() == Some(0) && !not_in_cram(r.name().unwrap())
    });
    let reference = reference();
    let mut bam_source = ReadSource::open(&bam_path, None, &reference).unwrap();
    let mut cram_source = ReadSource::open(&cram_path, None, &reference).unwrap();
    for padded in [
        vec![iv(0, 100, 200), iv(0, 300, 400)],
        vec![iv(0, 1, 3000)],
        vec![iv(0, 100, 100)],
    ] {
        let mut from_bam = query_all(&mut bam_source, 0, &padded);
        from_bam.retain(|r| !not_in_cram(&r.name));
        let from_cram = query_all(&mut cram_source, 0, &padded);
        assert_eq!(names(&from_bam), names(&from_cram));
        for (b, c) in from_bam.iter().zip(&from_cram) {
            let name = String::from_utf8_lossy(&b.name);
            assert_eq!(
                (b.flags, b.contig, b.start, b.end, &b.cigar, &b.bases, &b.quals),
                (c.flags, c.contig, c.start, c.end, &c.cigar, &c.bases, &c.quals),
                "{name}"
            );
            assert_eq!(
                (b.mate_contig, b.mate_start, b.template_len),
                (c.mate_contig, c.mate_start, c.template_len),
                "{name}"
            );
            assert_eq!(
                b.data.get(b"RG").is_some(),
                c.data.get(b"RG").is_some(),
                "{name}"
            );
            // CRAM stores no MAPQ for an unmapped read: htsjdk gives 0 (CramRecordReader.java:225).
            if b.flags & 0x4 != 0 {
                assert_eq!(c.mapq, 0, "{name}");
            } else {
                assert_eq!(b.mapq, c.mapq, "{name}");
            }
        }
    }
}

/// GATK's PrintReads writes `x.cram` with a BAI over it, `x.cram.bai` (htsjdk `CRAMBAIIndexer`),
/// and HaplotypeCaller reads it. `gatk_bai.cram` is PrintReads' output; its `.crai` is samtools'.
#[test]
fn cram_with_htsjdk_bai_matches_crai() {
    let inputs = fixture("../../golden/hc/inputs");
    let dir = tempfile::tempdir().unwrap();
    let only_bai = dir.path().join("x.cram");
    std::fs::copy(inputs.join("gatk_bai.cram"), &only_bai).unwrap();
    std::fs::copy(
        inputs.join("gatk_bai.cram.bai"),
        dir.path().join("x.cram.bai"),
    )
    .unwrap();
    let reference = reference();
    let mut bai = ReadSource::open(&only_bai, None, &reference).unwrap();
    let mut crai = ReadSource::open(&inputs.join("gatk_bai.cram"), None, &reference).unwrap();
    let mut total = 0;
    for contig in 0..2 {
        for padded in [
            vec![iv(contig, 1, 100_000)],
            vec![iv(contig, 900, 1000)],
            vec![iv(contig, 1, 1), iv(contig, 2500, 2600)],
        ] {
            let a = names(&query_all(&mut bai, contig, &padded));
            assert_eq!(
                a,
                names(&query_all(&mut crai, contig, &padded)),
                "{padded:?}"
            );
            total += a.len();
        }
    }
    assert!(total > 0);
}

/// Over a CRAM of many containers, htsjdk's BAI and samtools' CRAI find the reads the BAM holds.
#[test]
fn cram_indexes_select_every_overlapping_container() {
    let inputs = fixture("../../golden/hc/inputs");
    let reference = reference::open(&fixture("flow/ref_jukebox.fa")).unwrap();
    let cram = inputs.join("slices.cram");
    let open = |input: &Path, index: &str| {
        ReadSource::open(input, Some(&inputs.join(index)), &reference).unwrap()
    };
    let mut bam = open(&inputs.join("jukebox.bam"), "jukebox.bam.bai");
    let mut bai = open(&cram, "slices.cram.bai");
    let mut crai = open(&cram, "slices.cram.crai");
    let mut windows: Vec<Vec<Interval>> = (1..50_000)
        .step_by(977)
        .map(|s| vec![iv(0, s, s + 40)])
        .collect();
    windows.push(vec![iv(0, 1, 50_000)]);
    windows.push(vec![
        iv(0, 5000, 5001),
        iv(0, 16_384, 16_385),
        iv(0, 40_000, 41_000),
    ]);
    let mut total = 0;
    for padded in windows {
        let want = names(&query_all(&mut bam, 0, &padded));
        assert_eq!(names(&query_all(&mut bai, 0, &padded)), want, "{padded:?}");
        assert_eq!(names(&query_all(&mut crai, 0, &padded)), want, "{padded:?}");
        total += want.len();
    }
    assert!(total > 4543, "{total}");
}

/// htsjdk tells a CRAM's index by its content, not its name (`SamIndexes.asBaiSeekableStreamOrNull`):
/// `samtools index x.cram x.cram.bai` writes a CRAI under a BAI's name.
#[test]
fn cram_index_type_is_told_by_content() {
    let inputs = fixture("../../golden/hc/inputs");
    let dir = tempfile::tempdir().unwrap();
    let cram = dir.path().join("x.cram");
    std::fs::copy(inputs.join("gatk_bai.cram"), &cram).unwrap();
    let reference = reference();
    let all = [iv(0, 1, 100_000)];
    let mut want = ReadSource::open(&inputs.join("gatk_bai.cram"), None, &reference).unwrap();
    let want = names(&query_all(&mut want, 0, &all));
    let crai_as_bai = dir.path().join("x.cram.bai");
    std::fs::copy(inputs.join("gatk_bai.cram.crai"), &crai_as_bai).unwrap();
    let bai_as_other = dir.path().join("my.index");
    std::fs::copy(inputs.join("gatk_bai.cram.bai"), &bai_as_other).unwrap();
    for index in [
        None,
        Some(crai_as_bai.as_path()),
        Some(bai_as_other.as_path()),
    ] {
        let mut source = ReadSource::open(&cram, index, &reference).unwrap();
        assert_eq!(names(&query_all(&mut source, 0, &all)), want, "{index:?}");
    }
}

/// Confirmed with the GATK 4.6.2.0 oracle (`HaplotypeCaller -R ref.fa -I reads.bam -L chr1`,
/// BAM made by samtools): "1 read(s) filtered by" each of MappingQuality, MappingQualityAvailable,
/// Mapped, NotSecondaryAlignment, NotDuplicate, PassesVendorQualityCheck and
/// NonZeroReferenceLengthAlignment, 2 by GoodCigar, 4 by Wellformed; "13 total reads filtered out
/// of 25 reads processed".
fn expected_filter_failures() -> BTreeMap<&'static str, Option<HcReadFilter>> {
    use HcReadFilter::*;
    BTreeMap::from([
        ("before", None),
        ("edge_left", None),
        ("ok", None),
        ("mq20", None),
        ("mq19", Some(MappingQuality)),
        ("mq255", Some(MappingQualityAvailable)),
        ("unmapped_placed", Some(Mapped)),
        ("secondary", Some(NotSecondaryAlignment)),
        ("supplementary", None),
        ("dup", Some(NotDuplicate)),
        ("qcfail", Some(PassesVendorQualityCheck)),
        ("zero_ref", Some(NonZeroReferenceLengthAlignment)),
        ("bad_cigar", Some(GoodCigar)),
        ("lead_del", Some(GoodCigar)),
        ("no_rg", Some(Wellformed)),
        ("seq_star", Some(Wellformed)),
        ("qual_star", Some(Wellformed)),
        ("n_op", Some(Wellformed)),
        ("lower", None),
        ("iupac", None),
        ("span_both", None),
        ("between", None),
        ("in_second", None),
        ("edge_right", None),
        ("after", None),
    ])
}

#[test]
fn hc_filters_on_the_fixture() {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = bam_with_bai(dir.path(), "reads.sam");
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    let mut reads = query_all(&mut source, 0, &[iv(0, 1, 3000)]);
    let header = source.header().clone();
    let mut got = BTreeMap::new();
    for read in &mut reads {
        iupac_transform(read).unwrap();
        let name: &'static str = Box::leak(
            String::from_utf8_lossy(&read.name)
                .into_owned()
                .into_boxed_str(),
        );
        let failing = failing_hc_filter(read, &header);
        assert_eq!(passes_hc_filters(read, &header), failing.is_none());
        got.insert(name, failing);
    }
    assert_eq!(got, expected_filter_failures());
}

fn read(cigar: &[(CigarOp, u32)], bases: &[u8]) -> HcRead {
    let mut data = Data::default();
    data.insert(
        sam::alignment::record::data::field::Tag::READ_GROUP,
        sam::alignment::record_buf::data::field::Value::from("rg1"),
    );
    let ref_len: u32 = cigar
        .iter()
        .filter(|(op, _)| op.consumes_reference())
        .map(|(_, n)| n)
        .sum();
    HcRead {
        name: b"r".to_vec(),
        flags: 0,
        contig: 0,
        start: 100,
        end: 100 + ref_len as i32 - 1,
        cigar: cigar.to_vec(),
        bases: bases.to_vec(),
        quals: vec![30; bases.len()],
        mapq: 60,
        mate_contig: None,
        mate_start: None,
        template_len: 0,
        data,
    }
}

fn header() -> sam::Header {
    read_sam(&std::fs::read_to_string(fixture("reads.sam")).unwrap()).0
}

#[test]
fn hc_filters_on_constructed_reads() {
    use CigarOp::*;
    use HcReadFilter::*;
    let h = header();
    let f = |r: &HcRead| failing_hc_filter(r, &h);
    let good = read(&[(Match, 10)], b"ACGTACGTAC");
    assert_eq!(f(&good), None);
    // Bases and qualities of different lengths.
    let mut r = good.clone();
    r.quals.pop();
    assert_eq!(f(&r), Some(Wellformed));
    // Read length differs from the CIGAR's.
    let r = read(&[(Match, 12)], b"ACGTACGTAC");
    assert_eq!(f(&r), Some(Wellformed));
    // Start past the contig end (chr1 is 3000 long): AlignmentAgreesWithHeader.
    let mut r = good.clone();
    r.start = 3001;
    r.end = 3010;
    assert_eq!(f(&r), Some(Wellformed));
    let mut r = good.clone();
    r.start = 3000;
    r.end = 3009;
    assert_eq!(f(&r), None);
    // POS 0 with a reference: GATK's isUnmapped.
    let mut r = good.clone();
    r.start = 0;
    assert_eq!(f(&r), Some(Mapped));
    // MQ boundaries.
    let mut r = good.clone();
    r.mapq = 19;
    assert_eq!(f(&r), Some(MappingQuality));
    r.mapq = 20;
    assert_eq!(f(&r), None);
    r.mapq = 254;
    assert_eq!(f(&r), None);
    r.mapq = 255;
    assert_eq!(f(&r), Some(MappingQualityAvailable));
    // CIGAR validity (htsjdk Cigar.isValid) and GATK's extra rules.
    type Case = (&'static [(CigarOp, u32)], usize, Option<HcReadFilter>);
    let cases: [Case; 14] = [
        (&[(SoftClip, 2), (Match, 8)], 10, None),
        (&[(HardClip, 2), (SoftClip, 2), (Match, 8)], 10, None),
        (
            &[(Match, 4), (SoftClip, 2), (Match, 4)],
            10,
            Some(GoodCigar),
        ),
        (
            &[(Match, 4), (HardClip, 2), (Match, 6)],
            10,
            Some(GoodCigar),
        ),
        (&[(Match, 0), (Match, 10)], 10, Some(GoodCigar)),
        (
            &[(Match, 4), (Insertion, 1), (Deletion, 1), (Match, 5)],
            10,
            Some(GoodCigar),
        ),
        (
            &[(Match, 4), (Deletion, 1), (Insertion, 1), (Match, 5)],
            10,
            Some(GoodCigar),
        ),
        (
            &[
                (Match, 4),
                (Insertion, 1),
                (Match, 1),
                (Deletion, 1),
                (Match, 4),
            ],
            10,
            None,
        ),
        (
            &[(SoftClip, 2), (Deletion, 1), (Match, 8)],
            10,
            Some(GoodCigar),
        ),
        (
            &[(Match, 8), (Deletion, 1), (HardClip, 3)],
            8,
            Some(GoodCigar),
        ),
        (&[(Match, 4), (Pad, 1), (Match, 6)], 10, None),
        (&[(Pad, 1), (Match, 10)], 10, None),
        (&[(Match, 4), (Pad, 1), (SoftClip, 6)], 10, Some(GoodCigar)),
        (&[(SequenceMatch, 5), (SequenceMismatch, 5)], 10, None),
    ];
    for (cigar, n, want) in cases {
        let r = read(cigar, &b"ACGTACGTACGT"[..n]);
        assert_eq!(f(&r), want, "{cigar:?}");
    }
    // Only clips: no reference length.
    let r = read(&[(SoftClip, 10)], b"ACGTACGTAC");
    assert_eq!(f(&r), Some(NonZeroReferenceLengthAlignment));
    // Any RG value counts (HasReadGroupReadFilter tests only for presence).
    let mut r = good.clone();
    r.data = Data::default();
    assert_eq!(f(&r), Some(Wellformed));
}

#[test]
fn iupac_transform_as_gatk_strict() {
    let mut r = read(&[(CigarOp::Match, 18)], b"ACGTRYKMSWBDHVNacg");
    iupac_transform(&mut r).unwrap();
    assert_eq!(r.bases, b"ACGTNNNNNNNNNNNacg");
    // Lower-case IUPAC codes become N; lower-case acgt are kept (BaseUtils.baseIndexWithIupacMap).
    let mut r = read(&[(CigarOp::Match, 16)], b"acgtrykmswbdhvnN");
    iupac_transform(&mut r).unwrap();
    assert_eq!(r.bases, b"acgtNNNNNNNNNNNN");
    for bad in [b'=', b'*', b'.', b'X', b'U', b'-', 0xC3] {
        let mut r = read(&[(CigarOp::Match, 3)], &[b'A', bad, b'C']);
        let err = iupac_transform(&mut r).unwrap_err();
        assert!(matches!(err, HcError::BadReadBase { base, .. } if base == bad));
    }
    let mut r = read(&[(CigarOp::Match, 3)], b"A=C");
    let msg = iupac_transform(&mut r).unwrap_err().to_string();
    // Java concatenates the byte as a number.
    assert!(
        msg.starts_with(
            "We encountered a non-standard non-IUPAC base in the provided input sequence: '61'"
        ),
        "{msg}"
    );
    let mut r = read(&[(CigarOp::Match, 1)], &[0xC3]);
    assert!(iupac_transform(&mut r)
        .unwrap_err()
        .to_string()
        .contains("'-61'"));
    let mut r = read(&[(CigarOp::Match, 10)], b"");
    iupac_transform(&mut r).unwrap();
}

#[test]
fn iupac_transform_on_fixture_reads() {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = bam_with_bai(dir.path(), "reads.sam");
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    let mut reads = query_all(&mut source, 0, &[iv(0, 137, 137)]);
    let iupac = reads.iter_mut().find(|r| r.name == b"iupac").unwrap();
    assert_eq!(iupac.bases, b"ACGTRYKMSWBDHVN");
    iupac_transform(iupac).unwrap();
    assert_eq!(iupac.bases, b"ACGTNNNNNNNNNNN");

    let bad = bam_with_bai(dir.path(), "bad_base.sam");
    let mut source = ReadSource::open(&bad, None, &reference()).unwrap();
    let mut reads = query_all(&mut source, 0, &[iv(0, 1, 3000)]);
    assert_eq!(reads[0].bases, b"ACGT=ACGTA");
    assert!(matches!(
        iupac_transform(&mut reads[0]),
        Err(HcError::BadReadBase { base: b'=', .. })
    ));
}

/// GATK's algorithm written out independently: ReservoirDownsampler per start, slot order out.
fn expected_downsample(names: &[String], starts: &[i32], rng: &mut JavaRandom) -> Vec<String> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < names.len() {
        let mut j = i;
        while j < names.len() && starts[j] == starts[i] {
            j += 1;
        }
        let mut reservoir: Vec<String> = Vec::new();
        for (t, name) in names[i..j].iter().enumerate() {
            let seen = t + 1;
            if seen <= 50 {
                reservoir.push(name.clone());
            } else {
                let slot = rng.next_int_bounded(seen as i32);
                if slot < 50 {
                    reservoir[slot as usize] = name.clone();
                }
            }
        }
        out.extend(reservoir);
        i = j;
    }
    out
}

#[test]
fn positional_downsampler_keeps_50_in_reservoir_order() {
    let dir = tempfile::tempdir().unwrap();
    let bam_path = bam_with_bai(dir.path(), "downsample.sam");
    let mut source = ReadSource::open(&bam_path, None, &reference()).unwrap();
    let reads = query_all(&mut source, 0, &[iv(0, 1, 3000)]);
    assert_eq!(reads.len(), 65);
    let in_names = names(&reads);
    let starts: Vec<i32> = reads.iter().map(|r| r.start).collect();

    let mut expected_rng = JavaRandom::new(GATK_RANDOM_SEED);
    let expected = expected_downsample(&in_names, &starts, &mut expected_rng);

    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut ds = PositionalDownsampler::new(50);
    let mut out = Vec::new();
    for read in reads {
        ds.submit(read, &mut rng).unwrap();
        out.extend(ds.drain_ready());
    }
    ds.finish().unwrap();
    out.extend(ds.drain_ready());
    let got = names(&out);
    assert_eq!(got.len(), 3 + 50 + 2);
    assert_eq!(got, expected);
    // Not arrival order: some of ds50..ds59 replaced earlier slots.
    assert_ne!(&got[3..53], &in_names[3..53]);
    assert_eq!(rng, expected_rng, "one nextInt per read beyond 50");
    assert_eq!(
        ds.events(),
        &[DownsampleEvent {
            contig: 0,
            start: 1001,
            reads_seen: 60,
            draws: 10
        }]
    );
}

#[test]
fn positional_downsampler_releases_a_start_when_the_next_begins() {
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let mut ds = PositionalDownsampler::new(2);
    let at = |name: &str, start: i32| {
        let mut r = read(&[(CigarOp::Match, 1)], b"A");
        r.name = name.as_bytes().to_vec();
        r.start = start;
        r.end = start;
        r
    };
    ds.submit(at("a", 5), &mut rng).unwrap();
    ds.submit(at("b", 5), &mut rng).unwrap();
    assert!(!ds.has_ready());
    assert_eq!(ds.drain_ready().count(), 0);
    ds.submit(at("c", 6), &mut rng).unwrap();
    assert!(ds.has_ready());
    assert_eq!(names(&ds.drain_ready().collect::<Vec<_>>()), ["a", "b"]);
    assert_eq!(
        rng,
        JavaRandom::new(GATK_RANDOM_SEED),
        "no draws within the limit"
    );
    // Out of order: GATK throws.
    let err = ds.submit(at("d", 5), &mut rng).unwrap_err();
    assert!(matches!(err, HcError::UnsortedReads { .. }), "{err}");
    ds.finish().unwrap();
    assert_eq!(names(&ds.drain_ready().collect::<Vec<_>>()), ["c"]);
    assert!(ds.events().is_empty());
}

#[test]
fn fixture_reference_dictionary() {
    let r = reference();
    assert_eq!(
        r.dictionary(),
        vec![("chr1".to_string(), 3000), ("chr2".to_string(), 1500)]
    );
}
