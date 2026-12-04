use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record::Flags;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::header::record::value::{
    map::{self, program::tag, Program},
    Map,
};
use noodles::{bam, sam};
use rgatk_compare::{diff_bams, diff_bams_with, diff_metrics, BamDiffOptions};
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

fn header(pg_cl: &str, second_pp: Option<&str>) -> sam::Header {
    let mut b = sam::Header::builder().add_reference_sequence(
        "chr1",
        Map::<map::ReferenceSequence>::new(NonZeroUsize::new(1000).unwrap()),
    );
    b = b.add_read_group("rg1", Map::<map::ReadGroup>::default());
    let mut p1 = Map::<Program>::default();
    p1.other_fields_mut()
        .insert(tag::COMMAND_LINE, pg_cl.into());
    p1.other_fields_mut().insert(tag::NAME, "tool1".into());
    b = b.add_program("p1", p1);
    let mut p2 = Map::<Program>::default();
    p2.other_fields_mut().insert(tag::NAME, "tool2".into());
    if let Some(pp) = second_pp {
        p2.other_fields_mut()
            .insert(tag::PREVIOUS_PROGRAM_ID, pp.into());
    }
    b.add_program("p2", p2).build()
}

fn rec(name: &str, flags: u16, pos: usize, tags: Vec<(&[u8; 2], Value)>) -> RecordBuf {
    let mut data = sam::alignment::record_buf::Data::default();
    for (t, v) in tags {
        data.insert(Tag::from(*t), v);
    }
    RecordBuf::builder()
        .set_name(name)
        .set_flags(Flags::from_bits_truncate(flags))
        .set_reference_sequence_id(0)
        .set_alignment_start(noodles::core::Position::try_from(pos).unwrap())
        .set_sequence(b"ACGT".to_vec().into())
        .set_quality_scores(vec![30, 30, 30, 30].into())
        .set_data(data)
        .build()
}

fn write(dir: &Path, file: &str, h: &sam::Header, recs: &[RecordBuf]) -> PathBuf {
    let p = dir.join(file);
    let mut w = bam::io::Writer::new(std::fs::File::create(&p).unwrap());
    w.write_header(h).unwrap();
    for r in recs {
        w.write_alignment_record(h, r).unwrap();
    }
    w.try_finish().unwrap();
    p
}

fn base() -> Vec<RecordBuf> {
    vec![
        rec(
            "r1",
            0,
            10,
            vec![(b"XA", Value::Int32(5)), (b"XB", Value::from("s"))],
        ),
        rec("r2", 16, 20, vec![]),
    ]
}

#[test]
fn identical_bams_have_no_diff() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let a = write(d.path(), "a.bam", &h, &base());
    let b = write(d.path(), "b.bam", &h, &base());
    let r = diff_bams(&a, &b).unwrap();
    assert!(r.is_empty(), "{r:?}");
    assert_eq!(r.records_compared, 2);
}

#[test]
fn flipped_duplicate_flag_is_reported() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let mut recs = base();
    recs[1] = rec("r2", 16 | 0x400, 20, vec![]);
    let a = write(d.path(), "a.bam", &h, &base());
    let b = write(d.path(), "b.bam", &h, &recs);
    let r = diff_bams(&a, &b).unwrap();
    assert!(!r.is_empty());
    assert_eq!(r.record_diff_count, 1);
    assert!(
        r.record_diffs[0].contains("r2") && r.record_diffs[0].contains("FLAG"),
        "{:?}",
        r.record_diffs
    );
}

#[test]
fn tag_order_and_int_width_ignored() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let e = vec![rec(
        "r1",
        0,
        10,
        vec![(b"XA", Value::Int8(5)), (b"XB", Value::from("s"))],
    )];
    let a = vec![rec(
        "r1",
        0,
        10,
        vec![(b"XB", Value::from("s")), (b"XA", Value::Int32(5))],
    )];
    let pe = write(d.path(), "a.bam", &h, &e);
    let pa = write(d.path(), "b.bam", &h, &a);
    let r = diff_bams(&pe, &pa).unwrap();
    assert!(r.is_empty(), "{r:?}");
    // but a changed value is reported
    let c = vec![rec(
        "r1",
        0,
        10,
        vec![(b"XB", Value::from("s")), (b"XA", Value::Int32(6))],
    )];
    let pc = write(d.path(), "c.bam", &h, &c);
    let r = diff_bams(&pe, &pc).unwrap();
    assert_eq!(r.record_diff_count, 1);
    assert!(r.record_diffs[0].contains("XA"));
}

#[test]
fn strict_tags_compare_order_and_type() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let strict = BamDiffOptions::STRICT;
    let e = vec![rec(
        "r1",
        0,
        10,
        vec![(b"XA", Value::Int8(5)), (b"XB", Value::from("s"))],
    )];
    let pe = write(d.path(), "e.bam", &h, &e);
    // identical: no diff
    let same = write(d.path(), "same.bam", &h, &e);
    assert!(diff_bams_with(&pe, &same, &strict).unwrap().is_empty());
    // order differs
    let order = write(
        d.path(),
        "order.bam",
        &h,
        &[rec(
            "r1",
            0,
            10,
            vec![(b"XB", Value::from("s")), (b"XA", Value::Int8(5))],
        )],
    );
    let r = diff_bams_with(&pe, &order, &strict).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
    assert!(r.record_diffs[0].contains("aux"), "{r:?}");
    assert!(diff_bams_with(&pe, &order, &BamDiffOptions::default())
        .unwrap()
        .is_empty());
    // integer type differs (c vs i), same value
    let width = write(
        d.path(),
        "width.bam",
        &h,
        &[rec(
            "r1",
            0,
            10,
            vec![(b"XA", Value::Int32(5)), (b"XB", Value::from("s"))],
        )],
    );
    let r = diff_bams_with(&pe, &width, &strict).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
    assert!(
        r.record_diffs[0].contains("XA:c:5") && r.record_diffs[0].contains("XA:i:5"),
        "{r:?}"
    );
    assert!(diff_bams(&pe, &width).unwrap().is_empty());
    // array subtype differs
    use noodles::sam::alignment::record_buf::data::field::value::Array;
    let arr = |a: Array| {
        vec![rec(
            "r1",
            0,
            10,
            vec![
                (b"XA", Value::Int8(5)),
                (b"XB", Value::from("s")),
                (b"XC", Value::Array(a)),
            ],
        )]
    };
    let p1 = write(d.path(), "a1.bam", &h, &arr(Array::Int8(vec![1, 2])));
    let p2 = write(d.path(), "a2.bam", &h, &arr(Array::UInt8(vec![1, 2])));
    let r = diff_bams_with(&p1, &p2, &strict).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
    assert!(r.record_diffs[0].contains("XC:B:c,1,2"), "{r:?}");
}

#[test]
fn pg_cl_ignored_but_pp_compared() {
    let d = tempfile::tempdir().unwrap();
    let a = write(d.path(), "a.bam", &header("cmd one", Some("p1")), &base());
    let b = write(d.path(), "b.bam", &header("cmd two", Some("p1")), &base());
    let r = diff_bams(&a, &b).unwrap();
    assert!(r.is_empty(), "{r:?}");
    let c = write(d.path(), "c.bam", &header("cmd one", None), &base());
    let r = diff_bams(&a, &c).unwrap();
    assert!(!r.header_diffs.is_empty());
    assert!(r.header_diffs[0].contains("@PG"));
}

#[test]
fn record_count_mismatch_is_reported() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let a = write(d.path(), "a.bam", &h, &base());
    let b = write(d.path(), "b.bam", &h, &base()[..1]);
    let r = diff_bams(&a, &b).unwrap();
    assert!(!r.is_empty());
    assert!(r.record_diffs[0].contains("count mismatch"));
}

fn txt(d: &Path, n: &str, s: &str) -> PathBuf {
    let p = d.join(n);
    std::fs::write(&p, s).unwrap();
    p
}

const M: &str = "## htsjdk.samtools.metrics.StringHeader\n# MarkDuplicates -I x\n## METRICS CLASS\tpicard.sam.FlowBasedDuplicationMetrics\nLIBRARY\tREAD_PAIRS_EXAMINED\nlib\t0\n\n";

#[test]
fn metrics_header_comments_ignored() {
    let d = tempfile::tempdir().unwrap();
    let a = txt(d.path(), "a", M);
    let b = txt(
        d.path(),
        "b",
        &M.replace("# MarkDuplicates -I x", "# Started on: now")
            .replace("StringHeader\n", "StringHeader\n# extra\n"),
    );
    assert!(diff_metrics(&a, &b).unwrap().is_empty());
}

#[test]
fn metrics_value_change_reported() {
    let d = tempfile::tempdir().unwrap();
    let a = txt(d.path(), "a", M);
    let b = txt(d.path(), "b", &M.replace("lib\t0", "lib\t1"));
    assert_eq!(diff_metrics(&a, &b).unwrap().len(), 1);
    let c = txt(d.path(), "c", M.trim_end());
    assert!(!diff_metrics(&a, &c).unwrap().is_empty());
}

// ---------------------------------------------------------------------------------------------
// CRAM

fn ref_fa(dir: &Path) -> PathBuf {
    let p = dir.join("ref.fa");
    std::fs::write(&p, format!(">chr1\n{}\n", "ACGT".repeat(250))).unwrap();
    p
}

fn write_cram(dir: &Path, file: &str, h: &sam::Header, recs: &[RecordBuf]) -> PathBuf {
    write_cram_over(dir, file, h, recs, &ref_fa(dir))
}

fn write_cram_over(
    dir: &Path,
    file: &str,
    h: &sam::Header,
    recs: &[RecordBuf],
    fa: &Path,
) -> PathBuf {
    use noodles::fasta;
    let reader = fasta::io::indexed_reader::Builder::default()
        .set_index(fasta::fs::index(fa).unwrap())
        .build_from_path(fa)
        .unwrap();
    let repo = fasta::Repository::new(fasta::repository::adapters::IndexedReader::new(reader));
    let p = dir.join(file);
    let mut w = noodles::cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repo)
        .build_from_writer(std::fs::File::create(&p).unwrap());
    w.write_alignment_header(h).unwrap();
    for r in recs {
        w.write_alignment_record(h, r).unwrap();
    }
    w.try_finish(h).unwrap();
    p
}

fn cram_opts(reference: &Path, strict: bool) -> BamDiffOptions {
    BamDiffOptions {
        strict_tags: strict,
        reference: Some(reference.to_path_buf()),
        records_only: false,
    }
}

/// Mapped 4M reads over `ref_fa` (ACGT repeated): positions 1 and 5 match the reference.
fn mapped(mut r: RecordBuf) -> RecordBuf {
    use noodles::sam::alignment::record::cigar::{op::Kind, Op};
    *r.cigar_mut() = [Op::new(Kind::Match, 4)].into_iter().collect();
    *r.mapping_quality_mut() = noodles::sam::alignment::record::MappingQuality::new(60);
    r
}

fn tagged() -> Vec<RecordBuf> {
    vec![
        rec(
            "r1",
            0,
            1,
            vec![
                (b"RG", Value::String("rg1".into())),
                (b"XA", Value::Int32(5)),
                (b"XB", Value::String("hello".into())),
            ],
        ),
        rec("r2", 0x400, 5, vec![(b"XA", Value::Int32(7))]),
    ]
    .into_iter()
    .map(mapped)
    .collect()
}

#[test]
fn cram_and_bam_with_same_records_have_no_diff() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let b = write(d.path(), "a.bam", &h, &tagged());
    let c = write_cram(d.path(), "a.cram", &h, &tagged());
    for strict in [false, true] {
        let r = diff_bams_with(&b, &c, &cram_opts(&fa, strict)).unwrap();
        assert_eq!(r.records_compared, 2);
        assert!(r.is_empty(), "strict={strict}: {r:?}");
        let r = diff_bams_with(&c, &b, &cram_opts(&fa, strict)).unwrap();
        assert!(r.is_empty(), "strict={strict}: {r:?}");
    }
}

#[test]
fn cram_flag_change_reported() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let mut changed = tagged();
    *changed[1].flags_mut() = Flags::from_bits_truncate(0);
    let e = write_cram(d.path(), "e.cram", &h, &tagged());
    let a = write_cram(d.path(), "a.cram", &h, &changed);
    let r = diff_bams_with(&e, &a, &cram_opts(&fa, false)).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
    assert!(r.record_diffs[0].contains("FLAG"), "{r:?}");
}

#[test]
fn cram_without_reference_is_error() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let c = write_cram(d.path(), "a.cram", &h, &tagged());
    let b = write(d.path(), "a.bam", &h, &tagged());
    let err = diff_bams(&b, &c).unwrap_err();
    assert!(format!("{err:#}").contains("-R"), "{err:#}");
}

#[test]
fn strict_same_format_compares_tag_order() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let swapped = vec![
        mapped(rec(
            "r1",
            0,
            1,
            vec![
                (b"XB", Value::String("hello".into())),
                (b"XA", Value::Int32(5)),
                (b"RG", Value::String("rg1".into())),
            ],
        )),
        tagged().remove(1),
    ];
    // BAM-BAM: order matters under --strict.
    let b1 = write(d.path(), "1.bam", &h, &tagged());
    let b2 = write(d.path(), "2.bam", &h, &swapped);
    let r = diff_bams_with(&b1, &b2, &BamDiffOptions::STRICT).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
    // BAM-CRAM: the CRAM's own tag order is not meaningful, so the set is compared.
    let c2 = write_cram(d.path(), "2.cram", &h, &swapped);
    let r = diff_bams_with(&b1, &c2, &cram_opts(&fa, true)).unwrap();
    assert!(r.is_empty(), "{r:?}");
    // CRAM-CRAM: same format, so the order is compared.
    let c1 = write_cram(d.path(), "1.cram", &h, &tagged());
    let r = diff_bams_with(&c1, &c2, &cram_opts(&fa, true)).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
}

#[test]
fn bytes_mode_rejects_cram() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let b = write(d.path(), "a.bam", &h, &tagged());
    let c = write_cram(d.path(), "a.cram", &h, &tagged());
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_bamdiff"))
        .args(["--bytes", "-R"])
        .arg(&fa)
        .arg(&b)
        .arg(&c)
        .output()
        .unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert!(String::from_utf8_lossy(&out.stderr).contains("BAM"));
}

#[test]
fn records_only_ignores_header() {
    let d = tempfile::tempdir().unwrap();
    let fa = ref_fa(d.path());
    let b = write(d.path(), "a.bam", &header("a", None), &tagged());
    let c = write_cram(
        d.path(),
        "a.cram",
        &header("different", Some("p1")),
        &tagged(),
    );
    let mut o = cram_opts(&fa, false);
    assert!(!diff_bams_with(&b, &c, &o).unwrap().header_diffs.is_empty());
    o.records_only = true;
    assert!(diff_bams_with(&b, &c, &o).unwrap().is_empty());
}

#[test]
fn sq_m5_compared_only_when_both_sides_have_it() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let b = write(d.path(), "a.bam", &h, &tagged());
    // noodles adds M5 when writing CRAM; the BAM has none, so no header diff.
    let c = write_cram(d.path(), "a.cram", &h, &tagged());
    assert!(diff_bams_with(&b, &c, &cram_opts(&fa, false))
        .unwrap()
        .is_empty());
    // Both have M5 (CRAM-CRAM) and agree: no diff.
    let c2 = write_cram(d.path(), "b.cram", &h, &tagged());
    assert!(diff_bams_with(&c, &c2, &cram_opts(&fa, false))
        .unwrap()
        .is_empty());
}

#[test]
fn committed_golden_cram_equals_its_bam_source() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let fa = root.join("tests/fixtures/markdup/ref.fa");
    let cram = root.join("tests/golden/markdup/inputs/mixed.cram");
    let bam = root.join("tests/golden/markdup/mixed.sorted.bam");
    let mut o = cram_opts(&fa, true);
    o.records_only = true;
    let r = diff_bams_with(&bam, &cram, &o).unwrap();
    assert!(r.records_compared > 0);
    assert!(r.is_empty(), "{r:?}");
}

/// A single-record BAM whose record carries `extra` raw aux bytes after its normal fields.
fn bam_with_raw_aux(
    dir: &Path,
    file: &str,
    h: &sam::Header,
    r: &RecordBuf,
    extra: &[u8],
) -> PathBuf {
    use std::io::{Read, Write};
    let header_only = write(dir, "h.bam", h, &[]);
    let full = write(dir, "f.bam", h, std::slice::from_ref(r));
    let read_all = |p: &Path| {
        let mut v = Vec::new();
        noodles::bgzf::io::Reader::new(std::fs::File::open(p).unwrap())
            .read_to_end(&mut v)
            .unwrap();
        v
    };
    let (hl, mut bytes) = (read_all(&header_only).len(), read_all(&full));
    let size = u32::from_le_bytes(bytes[hl..hl + 4].try_into().unwrap()) + extra.len() as u32;
    bytes[hl..hl + 4].copy_from_slice(&size.to_le_bytes());
    bytes.extend_from_slice(extra);
    let p = dir.join(file);
    let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(&p).unwrap());
    w.write_all(&bytes).unwrap();
    w.finish().unwrap();
    p
}

#[test]
fn strict_reports_a_repeated_tag_in_bam() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let r = tagged().remove(1); // XA:i:7 only
    let plain = write(d.path(), "plain.bam", &h, std::slice::from_ref(&r));
    // The same record with XA:c:7 appended a second time.
    let repeated = bam_with_raw_aux(d.path(), "rep.bam", &h, &r, b"XAc\x07");
    let c = write_cram(d.path(), "c.cram", &h, std::slice::from_ref(&r));
    assert!(
        diff_bams_with(&plain, &repeated, &BamDiffOptions::default())
            .unwrap()
            .is_empty()
    );
    let r1 = diff_bams_with(&plain, &repeated, &BamDiffOptions::STRICT).unwrap();
    assert_eq!(r1.record_diff_count, 1, "{r1:?}");
    let r2 = diff_bams_with(&repeated, &c, &cram_opts(&fa, true)).unwrap();
    assert_eq!(r2.record_diff_count, 1, "{r2:?}");
}

#[test]
fn cram_vs_cram_differences_are_detected() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let base = write_cram(d.path(), "base.cram", &h, &tagged());
    let variant = |name: &str, f: &dyn Fn(&mut RecordBuf)| {
        let mut recs = tagged();
        f(&mut recs[0]);
        write_cram(d.path(), name, &h, &recs)
    };
    let cases: Vec<(&str, PathBuf, &str)> = vec![
        (
            "tag value",
            variant("v.cram", &|r| {
                r.data_mut()
                    .insert(Tag::from(*b"XB"), Value::String("bye".into()));
            }),
            "tag XB",
        ),
        (
            "tag type",
            variant("t.cram", &|r| {
                r.data_mut()
                    .insert(Tag::from(*b"XB"), Value::Character(b'h'));
            }),
            "tag XB",
        ),
        (
            "qual",
            variant("q.cram", &|r| {
                *r.quality_scores_mut() = vec![30, 30, 30, 31].into();
            }),
            "QUAL",
        ),
        (
            "mapq",
            variant("m.cram", &|r| {
                *r.mapping_quality_mut() = noodles::sam::alignment::record::MappingQuality::new(50);
            }),
            "MAPQ",
        ),
    ];
    for (what, path, expect) in cases {
        let r = diff_bams_with(&base, &path, &cram_opts(&fa, true)).unwrap();
        assert!(r.record_diff_count >= 1, "{what}: {r:?}");
        assert!(
            r.record_diffs.iter().any(|l| l.contains(expect)),
            "{what}: {r:?}"
        );
    }
}

#[test]
fn unmapped_read_with_mapq_differs_between_bam_and_cram() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let mut u = rec("u1", 0x4, 1, vec![]);
    *u.mapping_quality_mut() = noodles::sam::alignment::record::MappingQuality::new(30);
    let b = write(d.path(), "u.bam", &h, std::slice::from_ref(&u));
    let c = write_cram(d.path(), "u.cram", &h, std::slice::from_ref(&u));
    let r = diff_bams_with(&b, &c, &cram_opts(&fa, false)).unwrap();
    assert_eq!(r.record_diff_count, 1, "{r:?}");
    assert!(r.record_diffs[0].contains("MAPQ"), "{r:?}");
    // MAPQ 0 (what htsjdk reads) matches.
    *u.mapping_quality_mut() = noodles::sam::alignment::record::MappingQuality::new(0);
    let b0 = write(d.path(), "u0.bam", &h, std::slice::from_ref(&u));
    assert!(diff_bams_with(&b0, &c, &cram_opts(&fa, false))
        .unwrap()
        .is_empty());
}

#[test]
fn different_m5_on_both_sides_is_reported() {
    let d = tempfile::tempdir().unwrap();
    let h = header("a", None);
    let fa = ref_fa(d.path());
    let other = d.path().join("other.fa");
    std::fs::write(&other, format!(">chr1\n{}\n", "TGCA".repeat(250))).unwrap();
    // Header-only CRAMs: reading records against the wrong reference would fail the M5 check.
    let c1 = write_cram_over(d.path(), "1.cram", &h, &[], &fa);
    let c2 = write_cram_over(d.path(), "2.cram", &h, &[], &other);
    let r = diff_bams_with(&c1, &c2, &cram_opts(&fa, false)).unwrap();
    assert!(
        r.header_diffs.iter().any(|l| l.contains("M5")),
        "{:?}",
        r.header_diffs
    );
}
