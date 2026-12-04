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
    let strict = BamDiffOptions { strict_tags: true };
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
