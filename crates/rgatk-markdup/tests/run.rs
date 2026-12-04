//! `run` end to end (pass 1, duplicate sets, pass 2, metrics).
use std::path::{Path, PathBuf};

use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::op::{Kind, Op};
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::{Cigar, QualityScores, Sequence};
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, sam};
use rgatk_markdup::args::FlowArgs;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::{run, MarkDupArgs};

fn golden(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/golden/markdup")
        .join(name)
}

fn wgse() -> FlowArgs {
    FlowArgs {
        use_end_in_unpaired_reads: true,
        use_unpaired_clipped_end: true,
        unpaired_end_uncertainty: 0,
        ..Default::default()
    }
}

fn args(dir: &Path, input: &Path, max_in_ram: usize) -> MarkDupArgs {
    MarkDupArgs {
        input: input.to_path_buf(),
        output: dir.join("out.bam"),
        metrics: dir.join("metrics.txt"),
        tmp_dirs: vec![dir.to_path_buf()],
        flow: wgse(),
        max_read_ends_in_ram: max_in_ram,
        command_line: "rgatk MarkDuplicates test".to_string(),
    }
}

fn with_tmp(p: &Path) -> PathBuf {
    let mut s = p.as_os_str().to_owned();
    s.push(".tmp");
    PathBuf::from(s)
}

fn write_bam(path: &Path, sam_text: &str) {
    let mut r = sam::io::Reader::new(sam_text.as_bytes());
    let h = r.read_header().unwrap();
    let mut w = bam::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&h).unwrap();
    for rec in r.record_bufs(&h) {
        w.write_alignment_record(&h, &rec.unwrap()).unwrap();
    }
    w.try_finish().unwrap();
}

#[test]
fn mixed_fixture_matches_gatk_and_reports_counts() {
    let dir = tempfile::tempdir().unwrap();
    for max_in_ram in [1_000_000, 2] {
        let a = args(dir.path(), &golden("mixed.sorted.bam"), max_in_ram);
        let summary = run(&a).unwrap();
        assert_eq!(summary.records_written, 19);
        assert_eq!(summary.duplicates, 5);
        let d = rgatk_compare::diff_bams(&golden("mixed.wgse.bam"), &a.output).unwrap();
        assert!(d.is_empty(), "{d:?}");
        let m = rgatk_compare::diff_metrics(&golden("mixed.wgse.metrics.txt"), &a.metrics).unwrap();
        assert!(m.is_empty(), "{m:?}");
        assert!(!with_tmp(&a.output).exists());
        assert!(!with_tmp(&a.metrics).exists());
    }
}

/// Controller ruling: an out-of-order mapped pair before the unmapped tail is rejected in
/// pass 2 (Java does not check), leaving no output, no temp output and no metrics.
#[test]
fn out_of_order_mapped_records_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:100000\n\
         a\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         b\t0\tchr2\t50\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         c\t0\tchr2\t40\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
    );
    let a = args(dir.path(), &input, 1000);
    let err = run(&a).expect_err("must fail");
    assert!(
        matches!(err, MarkDupError::NotCoordinateSorted { .. }),
        "{err}"
    );
    assert!(err.to_string().contains("record c at"), "{err}");
    for p in [&a.output, &a.metrics] {
        assert!(!p.exists());
        assert!(!with_tmp(p).exists());
    }
}

#[test]
fn reference_index_going_backwards_is_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@SQ\tSN:chr2\tLN:100000\n\
         a\t0\tchr2\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         b\t0\tchr1\t500\t60\t4M\t*\t0\t0\tACGT\tIIII\n",
    );
    let a = args(dir.path(), &input, 1000);
    let err = run(&a).expect_err("must fail");
    assert!(
        matches!(err, MarkDupError::NotCoordinateSorted { .. }),
        "{err}"
    );
    assert!(!a.output.exists() && !with_tmp(&a.output).exists() && !a.metrics.exists());
}

#[test]
fn equal_positions_and_unmapped_placed_reads_are_sorted() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         a\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         b\t4\tchr1\t100\t0\t*\t*\t0\t0\tACGT\tIIII\n\
         c\t16\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n\
         u\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n",
    );
    let a = args(dir.path(), &input, 1000);
    assert_eq!(run(&a).unwrap().records_written, 4);
}

/// Pass 2 copies records as raw blocks: missing QUAL, sequence, CIGAR and other tags (with
/// their BAM types) come through unchanged; only FLAG, DT and PG change.
#[test]
fn records_pass_through_except_flag_dt_pg() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         a\t1280\tchr1\t100\t60\t2S2M\t*\t0\t0\tACGT\t*\tXs:B:s,-1,2\tDT:Z:SQ\tXf:f:1.5\tXh:H:CAFE\n\
         u1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\n\
         u2\t4\t*\t0\t0\t*\t*\t0\t0\tAC\t*\tPG:Z:nowhere\n",
    );
    let a = args(dir.path(), &input, 1000);
    run(&a).unwrap();
    let read = |p: &Path| -> Vec<RecordBuf> {
        let mut r = bam::io::Reader::new(std::fs::File::open(p).unwrap());
        let h = r.read_header().unwrap();
        r.record_bufs(&h).map(Result::unwrap).collect()
    };
    let (inp, out) = (read(&input), read(&a.output));
    assert_eq!(out.len(), 3);
    // a (secondary, so its missing QUAL is never scored): 0x400 cleared, DT gone, PG appended
    // (a record without PG was seen in pass 1).
    assert_eq!(out[0].flags().bits(), 256);
    assert!(out[0].quality_scores().as_ref().is_empty());
    assert_eq!(out[0].sequence(), inp[0].sequence());
    assert_eq!(out[0].cigar(), inp[0].cigar());
    let tags: Vec<_> = out[0].data().iter().map(|(t, v)| (t, v.clone())).collect();
    let want: Vec<_> = inp[0]
        .data()
        .iter()
        .filter(|(t, _)| *t != Tag::new(b'D', b'T'))
        .map(|(t, v)| (t, v.clone()))
        .chain([(
            Tag::PROGRAM,
            noodles::sam::alignment::record_buf::data::field::Value::from("MarkDuplicates"),
        )])
        .collect();
    assert_eq!(tags, want);
    // u2: pass 1 stops at u1 (the first unplaced record), so u2's PG was never seen and is
    // removed.
    assert!(out[2].data().get(&Tag::PROGRAM).is_none());
    assert!(out[2].quality_scores().as_ref().is_empty());
}

/// A record whose CIGAR has more than 65535 operations is stored with a `CG` tag; it must come
/// through pass 2 with the same CIGAR and a single `CG` tag.
#[test]
fn long_cigar_round_trips() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    let header: sam::Header = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000000\n"
        .parse()
        .unwrap();
    let n_ops = 70_000usize;
    let mut ops = Vec::with_capacity(n_ops);
    for i in 0..n_ops {
        ops.push(Op::new(
            if i % 2 == 0 {
                Kind::Match
            } else {
                Kind::Insertion
            },
            1,
        ));
    }
    let len = n_ops; // each op consumes one read base
    let rec = RecordBuf::builder()
        .set_name("long")
        .set_reference_sequence_id(0)
        .set_alignment_start(noodles::core::Position::try_from(10).unwrap())
        .set_cigar(Cigar::from(ops.clone()))
        .set_sequence(Sequence::from(vec![b'A'; len]))
        .set_quality_scores(QualityScores::from(vec![30u8; len]))
        .build();
    let mut w = bam::io::Writer::new(std::fs::File::create(&input).unwrap());
    w.write_header(&header).unwrap();
    w.write_alignment_record(&header, &rec).unwrap();
    w.try_finish().unwrap();
    drop(w);

    let a = args(dir.path(), &input, 1000);
    run(&a).unwrap();
    let mut r = bam::io::Reader::new(std::fs::File::open(&a.output).unwrap());
    let h = r.read_header().unwrap();
    let out: Vec<RecordBuf> = r.record_bufs(&h).map(Result::unwrap).collect();
    assert_eq!(out.len(), 1);
    assert_eq!(out[0].cigar().as_ref(), ops.as_slice());
    assert!(out[0].data().get(&Tag::new(b'C', b'G')).is_none());
    let mut raw = bam::io::Reader::new(std::fs::File::open(&a.output).unwrap());
    raw.read_header().unwrap();
    let mut rr = bam::Record::default();
    raw.read_record(&mut rr).unwrap();
    let cg = rr
        .data()
        .iter()
        .filter(|f| f.as_ref().unwrap().0 == Tag::new(b'C', b'G'))
        .count();
    assert_eq!(cg, 1, "exactly one CG tag in the stored record");
}
