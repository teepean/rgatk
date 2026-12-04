//! `run` end to end (pass 1, duplicate sets, pass 2, metrics).
use std::path::{Path, PathBuf};

use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::op::{Kind, Op};
use noodles::sam::alignment::record_buf::{Cigar, QualityScores, Sequence};
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, sam};
use rgatk_markdup::args::FlowArgs;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::{run, MarkDupArgs};

const STRICT: rgatk_compare::BamDiffOptions = rgatk_compare::BamDiffOptions::STRICT;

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
        tmp_dirs: vec![dir.to_path_buf()],
        flow: wgse(),
        max_read_ends_in_ram: max_in_ram,
        command_line: "rgatk MarkDuplicates test".to_string(),
        ..MarkDupArgs::new(
            input.to_path_buf(),
            dir.join("out.bam"),
            dir.join("metrics.txt"),
        )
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
        let d =
            rgatk_compare::diff_bams_with(&golden("mixed.wgse.bam"), &a.output, &STRICT).unwrap();
        assert!(d.is_empty(), "{d:?}");
        let m = rgatk_compare::diff_metrics(&golden("mixed.wgse.metrics.txt"), &a.metrics).unwrap();
        assert!(m.is_empty(), "{m:?}");
        assert!(!with_tmp(&a.output).exists());
        assert!(!with_tmp(&a.metrics).exists());
    }
}

/// If the metrics file cannot be put in place after the BAM was, the BAM is removed again: no
/// output that looks complete is left on failure.
#[test]
fn metrics_rename_failure_removes_output() {
    let dir = tempfile::tempdir().unwrap();
    let mut a = args(dir.path(), &golden("basic.sorted.bam"), 1000);
    // A non-empty directory where the metrics file should go: the final rename fails.
    a.metrics = dir.path().join("metrics_dir");
    std::fs::create_dir(&a.metrics).unwrap();
    std::fs::write(a.metrics.join("x"), b"x").unwrap();
    let err = run(&a).expect_err("must fail");
    assert!(err.to_string().contains("metrics_dir"), "{err}");
    assert!(!a.output.exists());
    let left: Vec<_> = std::fs::read_dir(dir.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n != "metrics_dir")
        .collect();
    assert!(left.is_empty(), "{left:?}");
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

/// Pass 2 writes each record as htsjdk does: fixed fields, name, CIGAR, sequence and QUAL
/// (including missing QUAL) unchanged; FLAG 0x400 per the duplicate set; tags re-encoded by
/// `BinaryTagCodec` in binary tag-code order, with DT removed and PG chained.
#[test]
fn records_are_written_as_htsjdk_writes_them() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         a\t1280\tchr1\t100\t60\t2S2M\t*\t0\t0\tACGT\t*\tXs:B:s,-1,2\tDT:Z:SQ\tXf:f:1.5\tXh:H:CAFE\tXi:i:300\n\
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
    // a (secondary, so its missing QUAL is never scored): 0x400 cleared.
    assert_eq!(out[0].flags().bits(), 256);
    assert!(out[0].quality_scores().as_ref().is_empty());
    assert_eq!(out[0].sequence(), inp[0].sequence());
    assert_eq!(out[0].cigar(), inp[0].cigar());
    // Tag-code order PG(0x4750) Xf(0x6658) Xh(0x6858) Xi(0x6958) Xs(0x7358); DT gone; PG added
    // (a record without PG was seen in pass 1); H -> B:c; i:300 -> s:300.
    assert_eq!(
        raw_tags(&a.output)[0],
        vec![
            "PG:Z:MarkDuplicates",
            "Xf:f:1.5",
            "Xh:B:c[-54, -2]",
            "Xi:s:300",
            "Xs:B:s[-1, 2]"
        ]
    );
    // u2: pass 1 stops at u1 (the first unplaced record), so u2's PG was never seen and is
    // removed.
    assert!(raw_tags(&a.output)[2].is_empty());
    assert!(out[2].quality_scores().as_ref().is_empty());
}

/// Each record's tags as `TAG:type:value`, in stored order, from the raw BAM records.
fn raw_tags(p: &Path) -> Vec<Vec<String>> {
    use noodles::sam::alignment::record::data::field::value::Array as A;
    use noodles::sam::alignment::record::data::field::Value as V;
    let mut r = bam::io::Reader::new(std::fs::File::open(p).unwrap());
    r.read_header().unwrap();
    let mut rec = bam::Record::default();
    let mut out = Vec::new();
    while r.read_record(&mut rec).unwrap() != 0 {
        let mut tags = Vec::new();
        for f in rec.data().iter() {
            let (t, v) = f.unwrap();
            let tv = match v {
                V::Character(c) => format!("A:{}", c as char),
                V::Int8(n) => format!("c:{n}"),
                V::UInt8(n) => format!("C:{n}"),
                V::Int16(n) => format!("s:{n}"),
                V::UInt16(n) => format!("S:{n}"),
                V::Int32(n) => format!("i:{n}"),
                V::UInt32(n) => format!("I:{n}"),
                V::Float(x) => format!("f:{x}"),
                V::String(s) => format!("Z:{s}"),
                V::Hex(_) => "H".to_string(),
                V::Array(A::Int8(x)) => {
                    format!("B:c{:?}", x.iter().map(Result::unwrap).collect::<Vec<_>>())
                }
                V::Array(A::Int16(x)) => {
                    format!("B:s{:?}", x.iter().map(Result::unwrap).collect::<Vec<_>>())
                }
                V::Array(A::Int32(x)) => format!("B:i(len {})", x.len()),
                V::Array(A::UInt32(x)) => format!("B:I(len {})", x.len()),
                V::Array(_) => "B:other".to_string(),
            };
            tags.push(format!("{}:{tv}", String::from_utf8_lossy(t.as_ref())));
        }
        out.push(tags);
    }
    out
}

/// Writes a BAM with `header_text` and records given as (name, flag, pos, aux bytes): mapped to
/// reference 0 with CIGAR 4M, sequence ACGT and qualities 30. Lets tests store repeated tags,
/// which noodles' record buffers cannot.
fn write_raw_bam(path: &Path, header_text: &str, records: &[(&str, u16, i32, &[u8])]) {
    let header: sam::Header = header_text.parse().unwrap();
    let mut w = bam::io::Writer::new(std::fs::File::create(path).unwrap());
    w.write_header(&header).unwrap();
    for (name, flag, pos, aux) in records {
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes()); // ref id
        b.extend_from_slice(&(pos - 1).to_le_bytes());
        b.push(name.len() as u8 + 1);
        b.push(60); // mapq
        b.extend_from_slice(&4680u16.to_le_bytes()); // bin (not checked)
        b.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
        b.extend_from_slice(&flag.to_le_bytes());
        b.extend_from_slice(&4u32.to_le_bytes()); // l_seq
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(name.as_bytes());
        b.push(0);
        b.extend_from_slice(&(4u32 << 4).to_le_bytes()); // 4M
        b.extend_from_slice(&[0x12, 0x48]); // ACGT
        b.extend_from_slice(&[30; 4]);
        b.extend_from_slice(aux);
        let inner = w.get_mut();
        std::io::Write::write_all(inner, &(b.len() as u32).to_le_bytes()).unwrap();
        std::io::Write::write_all(inner, &b).unwrap();
    }
    w.try_finish().unwrap();
}

/// htsjdk keeps the LAST of repeated tags: pass 1 chains that PG value and pass 2 writes one PG.
#[test]
fn repeated_pg_tags_use_the_last_value() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_raw_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n@PG\tID:pgA\tPN:a\n@PG\tID:pgB\tPN:b\tPP:pgA\n",
        &[("r1", 0, 100, b"PGZpgA\0XAc\x01PGZpgB\0")],
    );
    let a = args(dir.path(), &input, 1000);
    run(&a).unwrap();
    assert_eq!(
        raw_tags(&a.output)[0],
        vec!["XA:c:1", "PG:Z:MarkDuplicates"]
    );
    let mut r = bam::io::Reader::new(std::fs::File::open(&a.output).unwrap());
    let h = r.read_header().unwrap();
    let pp: Vec<_> = h
        .programs()
        .as_ref()
        .iter()
        .filter(|(id, _)| id.as_slice() == b"MarkDuplicates")
        .filter_map(|(_, m)| {
            m.other_fields()
                .get(&noodles::sam::header::record::value::map::program::tag::PREVIOUS_PROGRAM_ID)
                .map(|v| v.to_string())
        })
        .collect();
    assert_eq!(pp, vec!["pgB".to_string()]);
}

/// A record whose CIGAR has more than 65535 operations is stored with a `CG` tag; it comes
/// through pass 2 with the same CIGAR and a single `CG` tag, as htsjdk writes it.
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
    // htsjdk (BAMRecordCodec.encode) keeps the sentinel CIGAR and stores the real one in CG as
    // a signed int array (B:i); noodles' record buffers reject a signed CG, so check raw.
    let mut raw = bam::io::Reader::new(std::fs::File::open(&a.output).unwrap());
    raw.read_header().unwrap();
    let mut rr = bam::Record::default();
    raw.read_record(&mut rr).unwrap();
    let cigar: Vec<Op> = rr.cigar().iter().map(Result::unwrap).collect();
    assert_eq!(cigar, ops);
    assert_eq!(
        raw_tags(&a.output)[0],
        vec!["CG:B:i(len 70000)", "PG:Z:MarkDuplicates"]
    );
}

/// Names in `dir` (sorted), for asserting nothing was left behind.
fn entries(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// SAM, CRAM 2.x and BGZF-compressed SAM inputs are rejected up front with a clear message, not a
/// BGZF/BAM decode error, and leave nothing behind.
#[test]
fn non_bam_input_is_rejected_clearly() {
    let dir = tempfile::tempdir().unwrap();
    let inputs = dir.path().join("inputs");
    std::fs::create_dir(&inputs).unwrap();
    let sam_text = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
                    a\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\n";
    let sam = inputs.join("in.sam");
    std::fs::write(&sam, sam_text).unwrap();
    let cram = inputs.join("in.cram");
    // CRAM 2.1: only CRAM 3.x is read.
    let mut cram_bytes = b"CRAM\x02\x01".to_vec();
    cram_bytes.extend_from_slice(&[0u8; 40]);
    std::fs::write(&cram, cram_bytes).unwrap();
    let sam_gz = inputs.join("in.sam.gz");
    {
        use std::io::Write as _;
        let mut w = noodles::bgzf::io::Writer::new(std::fs::File::create(&sam_gz).unwrap());
        w.write_all(sam_text.as_bytes()).unwrap();
        w.finish().unwrap();
    }
    let empty = inputs.join("empty.bam");
    std::fs::write(&empty, b"").unwrap();

    for (input, what) in [
        (&sam, "SAM"),
        (&cram, "CRAM 2.x"),
        (&sam_gz, "gzip"),
        (&empty, "unknown"),
    ] {
        let work = dir.path().join("work");
        std::fs::create_dir(&work).unwrap();
        let a = args(&work, input, 2);
        let err = run(&a).expect_err("must fail");
        assert!(
            matches!(err, MarkDupError::UnsupportedInput { detected, .. } if detected == what),
            "{input:?}: {err}"
        );
        let msg = err.to_string();
        assert!(
            msg.contains(&format!(
                "{what} is not supported; the input must be BAM or CRAM 3"
            )),
            "{msg}"
        );
        assert!(msg.contains(input.to_str().unwrap()), "{msg}");
        assert!(entries(&work).is_empty(), "{:?}", entries(&work));
        std::fs::remove_dir(&work).unwrap();
    }
}

/// An `@RG DT` value rgatk cannot rewrite fails before pass 1, as GATK fails while parsing the
/// header: the paired read (a pass 1 error) is never reached, and no spill, temporary or output
/// file is created.
#[test]
fn unsupported_run_date_fails_before_pass1() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("in.bam");
    write_bam(
        &input,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n\
         @RG\tID:rg1\tSM:s\tLB:l\tDT:11/01/2024\n\
         a\t0\tchr1\t100\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\n\
         b\t0\tchr1\t101\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:rg1\n\
         p\t65\tchr1\t102\t60\t4M\tchr1\t200\t0\tACGT\tIIII\tRG:Z:rg1\n",
    );
    let work = dir.path().join("work");
    std::fs::create_dir(&work).unwrap();
    // One read end in RAM: pass 1 would spill on its second record.
    let a = args(&work, &input, 1);
    let err = run(&a).expect_err("must fail");
    assert!(
        matches!(err, MarkDupError::UnsupportedRunDate { .. }),
        "{err}"
    );
    assert!(entries(&work).is_empty(), "{:?}", entries(&work));
}

/// A cancelled run stops with `Interrupted` and removes its spill and temporary files.
#[test]
fn cancelled_run_is_interrupted_and_leaves_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let work = dir.path().join("work");
    std::fs::create_dir(&work).unwrap();
    let a = args(&work, &golden("mixed.sorted.bam"), 2);
    a.cancel.cancel();
    let err = run(&a).expect_err("must fail");
    assert!(matches!(err, MarkDupError::Interrupted), "{err}");
    assert!(entries(&work).is_empty(), "{:?}", entries(&work));
}
