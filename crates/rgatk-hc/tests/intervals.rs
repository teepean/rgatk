use rgatk_hc::{padded, parse_intervals, whole_contigs, HcError, Interval};
use std::path::Path;

fn dict() -> Vec<(String, u64)> {
    vec![
        ("chr1".into(), 100_000),
        ("chr2".into(), 100_000),
        ("ctg01".into(), 2000),
    ]
}
fn iv(contig: usize, start: i32, end: i32) -> Interval {
    Interval { contig, start, end }
}
fn write(dir: &Path, name: &str, text: &str) -> String {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p.to_string_lossy().into_owned()
}
fn s(x: &str) -> String {
    x.to_string()
}
fn msg(r: Result<Vec<Interval>, HcError>) -> String {
    r.unwrap_err().to_string()
}

#[test]
fn bed_and_intervals_agree() {
    let d = tempfile::tempdir().unwrap();
    let bed = write(d.path(), "r.bed", "chr1\t99\t200\n");
    let ivs = write(d.path(), "r.intervals", "chr1:100-200\n");
    let lit = s("chr1:100-200");
    let a = parse_intervals(&[bed], &dict()).unwrap();
    assert_eq!(a, vec![iv(0, 100, 200)]);
    assert_eq!(a, parse_intervals(&[ivs], &dict()).unwrap());
    assert_eq!(a, parse_intervals(&[lit], &dict()).unwrap());
}

#[test]
fn abutting_and_overlapping_merge() {
    let r = parse_intervals(
        &[
            s("chr1:1-100"),
            s("chr1:101-200"),
            s("chr1:150-300"),
            s("chr1:400-500"),
        ],
        &dict(),
    )
    .unwrap();
    assert_eq!(r, vec![iv(0, 1, 300), iv(0, 400, 500)]);
}

#[test]
fn dictionary_order_not_input_order() {
    let r = parse_intervals(&[s("chr2:5-6"), s("chr1:9-10"), s("chr1:1-2")], &dict()).unwrap();
    assert_eq!(r, vec![iv(0, 1, 2), iv(0, 9, 10), iv(1, 5, 6)]);
}

#[test]
fn contig_alone_is_whole_contig_and_plus_suffix_and_commas() {
    assert_eq!(
        parse_intervals(&[s("ctg01")], &dict()).unwrap(),
        vec![iv(2, 1, 2000)]
    );
    assert_eq!(
        parse_intervals(&[s("ctg01:1,990+")], &dict()).unwrap(),
        vec![iv(2, 1990, 2000)]
    );
    assert_eq!(
        parse_intervals(&[s("ctg01:7")], &dict()).unwrap(),
        vec![iv(2, 7, 7)]
    );
    assert_eq!(whole_contigs(&dict()).len(), 3);
    assert_eq!(whole_contigs(&dict())[2], iv(2, 1, 2000));
}

// Black box (GATK 4.6.2.0 PreprocessIntervals, ref with ctg01 LN 2000): `-L ctg01:1900-2100` and
// `-L ctg01:1-2001` -> "The genome loc coordinates 1900-2100 exceed the contig size (2000)";
// a BED row `ctg01 1990 2001` -> same error for 1991-2001; `ctg01 10 10` -> "stop position 10 is
// less than start 11"; unknown contig -> "isn't present in the Fasta sequence dictionary";
// `ctg01:0-5` -> "Invalid interval".
#[test]
fn out_of_range_is_error_naming_interval() {
    let d = tempfile::tempdir().unwrap();
    let m = msg(parse_intervals(&[s("ctg01:1900-2100")], &dict()));
    assert!(
        m.contains("1900-2100") && m.contains("exceed the contig size (2000)"),
        "{m}"
    );
    let bed = write(d.path(), "p.bed", "ctg01\t1990\t2001\n");
    assert!(msg(parse_intervals(&[bed], &dict())).contains("1991-2001"));
    let zero = write(d.path(), "z.bed", "ctg01\t10\t10\n");
    assert!(msg(parse_intervals(&[zero], &dict())).contains("less than start 11"));
    let nc = write(d.path(), "n.bed", "nochr\t10\t20\n");
    assert!(msg(parse_intervals(&[nc], &dict())).contains("nochr"));
    assert!(msg(parse_intervals(&[s("ctg01:0-5")], &dict())).contains("Invalid interval"));
    assert!(msg(parse_intervals(&[s("nochr:1-5")], &dict())).contains("nochr"));
    assert!(msg(parse_intervals(&[s("chr1:1-5;chr2:1-5")], &dict())).contains("legacy"));
}

// Black box: an empty `.intervals` file -> USER ERROR "File ... is malformed: It contains no
// intervals." An empty BED file gives no error and no intervals (PreprocessIntervals with
// OVERLAPPING_ONLY ran silently); `.interval_list` with `@` headers works (1-based rows, not
// merged under OVERLAPPING_ONLY); a `.list` file with `@` header lines errors ("Query interval
// @HD ... is not valid"). BED: `#`/`track` lines skipped, space-separated columns accepted.
#[test]
fn file_formats_and_empty_files() {
    let d = tempfile::tempdir().unwrap();
    let e = write(d.path(), "e.intervals", "\n  \n");
    assert!(msg(parse_intervals(&[e], &dict())).contains("It contains no intervals"));
    let eb = write(d.path(), "e.bed", "");
    assert_eq!(parse_intervals(&[eb], &dict()).unwrap(), vec![]);
    let bed = write(
        d.path(),
        "sp.bed",
        "# c\ntrack name=x\nctg01 5 10 foo\nctg01\t20\t30\n",
    );
    assert_eq!(
        parse_intervals(&[bed], &dict()).unwrap(),
        vec![iv(2, 6, 10), iv(2, 21, 30)]
    );
    let pl = write(
        d.path(),
        "b.interval_list",
        "@HD\tVN:1.6\n@SQ\tSN:ctg01\tLN:2000\nctg01\t5\t10\t+\tx\nctg01\t11\t20\t+\ty\n",
    );
    assert_eq!(parse_intervals(&[pl], &dict()).unwrap(), vec![iv(2, 5, 20)]);
    let hl = write(d.path(), "h.list", "@HD\tVN:1.6\nctg01:5-10\n");
    assert!(parse_intervals(&[hl], &dict()).is_err());
    let missing = d.path().join("nope.bed").to_string_lossy().into_owned();
    assert!(parse_intervals(&[missing], &dict()).is_err());
    let other = write(d.path(), "x.txt", "ctg01:1-5\n");
    assert!(parse_intervals(&[other], &dict()).is_err());
}

#[test]
fn padded_clips_and_merges() {
    let v = [iv(0, 5, 10), iv(0, 150, 160), iv(0, 99_950, 99_990)];
    let p = padded(&v, 100, 100_000);
    assert_eq!(p, vec![iv(0, 1, 260), iv(0, 99_850, 100_000)]);
    assert_eq!(padded(&[iv(0, 1, 5)], 0, 100_000), vec![iv(0, 1, 5)]);
}
