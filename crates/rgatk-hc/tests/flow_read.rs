//! `rgatk_hc::flow::{key, read, haplotype}` against GATK 4.6.2.0: `tests/data/flow_reads.tsv`,
//! written by `scripts/oracle/hc-flow-fixtures.jsh` (section "reads").
//!
//! Each read is a SAM text line, parsed here by noodles and there by htsjdk's `SAMLineParser`,
//! then built as a `FlowBasedRead` (the `tp` path) at each `mc`. Its state (key, `flow2base`,
//! flow order, validity, trims, length and every matrix cell by raw bits) is compared after the
//! constructor, after `applyAlignment` (with `getProb` over every flow and hmer), and after
//! `applyBaseClipping(l, r, true)` on a fresh read for several `(l, r)`. The keys of byte arrays
//! and `FlowBasedHaplotype`'s key and flow clipping are compared too. A GATK exception is
//! `ERR <class>: <message>`; rgatk returns `HcError::Flow` with the message (prefixed by the
//! class for the JDK's array exceptions, whose messages alone say nothing).
//!
//! The legacy formats (`kr`/`kh`/`kf`/`kd`, `ti`; reads without `tp`) are compared the same way
//! against `tests/data/flow_legacy_reads.tsv` (section "legacy"), where `applyAlignment` may
//! throw too.

mod common;

use common::{fixture, java_bits};
use noodles::sam;
use noodles::sam::alignment::record::data::field::Tag;
use rgatk_hc::cigar::{cigar_string, parse_cigar, reference_length};
use rgatk_hc::flow::haplotype::FlowBasedHaplotype;
use rgatk_hc::flow::key::{base_array_to_key, find_left_clipping, flow_to_base, key_to_base};
use rgatk_hc::flow::read::FlowBasedRead;
use rgatk_hc::haplotype::Haplotype;
use rgatk_hc::{HcError, HcRead};

const ORDER: &[u8; 4] = b"TGCA";

/// The header and the SAM lines parsed by noodles into reads (as `flow_clipping.rs` does).
fn parse_sam(header_lines: &[String], read_lines: &[String]) -> (sam::Header, Vec<HcRead>) {
    let mut text = String::new();
    for l in header_lines.iter().chain(read_lines) {
        text.push_str(l);
        text.push('\n');
    }
    let mut reader = sam::io::Reader::new(text.as_bytes());
    let header = reader.read_header().unwrap();
    let reads: Vec<HcRead> = reader
        .record_bufs(&header)
        .map(|r| {
            let r = r.unwrap();
            let cigar: Vec<_> = r
                .cigar()
                .as_ref()
                .iter()
                .map(|op| (op.kind(), op.len() as u32))
                .collect();
            let start = r.alignment_start().map_or(0, |p| usize::from(p) as i32);
            HcRead {
                name: r.name().map_or_else(|| b"*".to_vec(), |n| n.to_vec()),
                flags: u16::from(r.flags()),
                contig: r.reference_sequence_id().unwrap_or(0),
                start,
                end: start + reference_length(&cigar) - 1,
                cigar,
                bases: r.sequence().as_ref().to_vec(),
                quals: r.quality_scores().as_ref().to_vec(),
                mapq: r.mapping_quality().map_or(255, u8::from),
                mate_contig: r.mate_reference_sequence_id(),
                mate_start: r.mate_alignment_start().map(|p| usize::from(p) as i32),
                template_len: r.template_length(),
                data: r.data().clone(),
            }
        })
        .collect();
    assert_eq!(reads.len(), read_lines.len());
    (header, reads)
}

fn ints(v: &[i32]) -> String {
    v.iter()
        .map(|x| x.to_string())
        .collect::<Vec<_>>()
        .join(",")
}

fn hex(v: f64) -> String {
    format!("{:016x}", java_bits(v))
}

/// Doubles as the script's `rdRun` writes them: raw-bits hex, `,`-joined, a run of `n > 1`
/// equal values written once as `<hex>*<n>`.
fn run(v: &[f64]) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while i < v.len() {
        let mut j = i;
        while j < v.len() && v[j].to_bits() == v[i].to_bits() {
            j += 1;
        }
        out.push(if j - i > 1 {
            format!("{}*{}", hex(v[i]), j - i)
        } else {
            hex(v[i])
        });
        i = j;
    }
    out.join(",")
}

/// The read's state as the script's `rdState` prints it (each matrix row as [`run`]).
fn state(r: &FlowBasedRead) -> String {
    // rows 0..=mc (none at mc -1, where a legacy read builds a matrix of no rows)
    let rows: Vec<String> = (0..(r.max_hmer() + 1).max(0) as usize)
        .map(|row| run(&(0..r.n_flows()).map(|f| r.cell(row, f)).collect::<Vec<_>>()))
        .collect();
    format!(
        "{}|{}|{}|{}|{}|{}|{}|{}|{}",
        ints(r.key()),
        ints(r.flow2base()),
        String::from_utf8_lossy(r.flow_order()),
        r.is_valid(),
        r.is_base_clipped(),
        r.trimmed_start(),
        r.trimmed_end(),
        r.length(),
        rows.join(";")
    )
}

/// `getProb(flow, h)` for every flow and `h = 0..=mc + 1`, as the script's `rdProbs` prints it.
fn probs(r: &FlowBasedRead) -> String {
    (0..r.n_flows())
        .map(|f| {
            run(&(0..=r.max_hmer() + 1)
                .map(|h| r.prob(f, h))
                .collect::<Vec<_>>())
        })
        .collect::<Vec<_>>()
        .join(";")
}

/// The text rgatk's error must have for the script's `ERR <class>: <message>`.
fn expected_error(err: &str) -> String {
    let rest = err.strip_prefix("ERR ").unwrap();
    let (class, message) = rest.split_once(": ").unwrap();
    match class {
        "java.lang.ArrayIndexOutOfBoundsException" | "java.lang.NegativeArraySizeException" => {
            rest.to_owned()
        }
        _ => message.to_owned(),
    }
}

fn error_text<T>(r: Result<T, HcError>) -> String {
    match r {
        Err(HcError::Flow(m)) => m,
        Err(e) => panic!("not a flow error: {e:?}"),
        Ok(_) => "ok".to_owned(),
    }
}

struct Fixture {
    header: Vec<String>,
    /// `(case, SAM line)`, in file order.
    reads: Vec<(String, String)>,
    /// Every other row, split on tabs.
    rows: Vec<Vec<String>>,
}

fn load() -> Fixture {
    load_file("flow_reads.tsv")
}

fn load_file(name: &str) -> Fixture {
    let text = fixture(name);
    let mut f = Fixture {
        header: Vec::new(),
        reads: Vec::new(),
        rows: Vec::new(),
    };
    for line in text.lines() {
        let cols: Vec<String> = line.split('\t').map(str::to_owned).collect();
        match cols[0].as_str() {
            "header" => f.header.push(cols[1..].join("\t")),
            "read" => f.reads.push((cols[1].clone(), cols[2..].join("\t"))),
            _ => f.rows.push(cols),
        }
    }
    f
}

/// Every read of the fixture with its header's contig name.
fn reads(f: &Fixture) -> Vec<(String, HcRead, String)> {
    let lines: Vec<String> = f.reads.iter().map(|(_, l)| l.clone()).collect();
    let (header, parsed) = parse_sam(&f.header, &lines);
    f.reads
        .iter()
        .zip(parsed)
        .map(|((case, _), read)| {
            let contig = header
                .reference_sequences()
                .get_index(read.contig)
                .map_or_else(|| "*".to_owned(), |(n, _)| n.to_string());
            (case.clone(), read, contig)
        })
        .collect()
}

#[test]
fn flow_keys_match_gatk() {
    let f = load();
    let mut keys = 0;
    let mut haps = 0;
    let mut clips = 0;
    let mut hap: Option<FlowBasedHaplotype> = None;
    for row in &f.rows {
        match row[0].as_str() {
            "key" => {
                keys += 1;
                let bases = row[1].as_bytes();
                match base_array_to_key(bases, ORDER) {
                    Ok(key) => {
                        assert_eq!(ints(&key), row[2], "key {}", row[1]);
                        let f2b = match key_to_base(&key) {
                            Ok(v) => ints(&v),
                            Err(e) => error_text::<()>(Err(e)),
                        };
                        let want = if row[3].starts_with("ERR ") {
                            expected_error(&row[3])
                        } else {
                            row[3].clone()
                        };
                        assert_eq!(f2b, want, "flow2base {}", row[1]);
                    }
                    Err(e) => {
                        assert_eq!(
                            error_text::<()>(Err(e)),
                            expected_error(&row[2]),
                            "{}",
                            row[1]
                        );
                        assert_eq!(row[3], "-");
                    }
                }
            }
            "hap" => {
                haps += 1;
                let bases = row[2].as_bytes();
                let start: i32 = row[3].parse().unwrap();
                let mut h = Haplotype::new(bases, row[1] == "plain");
                h.location = Some((0, start, start + bases.len() as i32 - 1));
                h.set_cigar(&parse_cigar(&row[4]).unwrap()).unwrap();
                let fh = FlowBasedHaplotype::new(&h, ORDER).unwrap();
                let got = format!(
                    "{}|{}|{}|{}",
                    ints(fh.key()),
                    String::from_utf8_lossy(fh.flow_order()),
                    fh.start(),
                    fh.end()
                );
                assert_eq!(got, row[5], "hap {}", row[1]);
                assert_eq!(cigar_string(fh.cigar()), row[4]);
                assert_eq!(
                    fh.flow_order(),
                    flow_to_base(ORDER, fh.key().len()).as_slice()
                );
                hap = Some(fh);
            }
            "hclip" => {
                clips += 1;
                let fh = hap.as_ref().unwrap();
                let c: i32 = row[2].parse().unwrap();
                assert_eq!(
                    ints(&fh.find_left_clipping(c)),
                    row[3],
                    "{} left {c}",
                    row[1]
                );
                assert_eq!(
                    ints(&fh.find_right_clipping(c)),
                    row[4],
                    "{} right {c}",
                    row[1]
                );
            }
            _ => {}
        }
    }
    assert!(
        keys >= 20 && haps >= 10 && clips > 400,
        "{keys} {haps} {clips}"
    );
    // The free function on a read's own key.
    let key = base_array_to_key(b"GGAAT", ORDER).unwrap();
    assert_eq!(key, vec![0, 2, 0, 2, 1]);
    let f2b = key_to_base(&key).unwrap();
    assert_eq!(f2b, vec![-1, -1, 1, 1, 3]);
    // Clipping GGA drops flows T, G, C and one base of the A flow.
    assert_eq!(find_left_clipping(3, &f2b, &key), [3, 1]);
}

#[test]
fn flow_read_matrix_matches_gatk() {
    let f = load();
    let reads = reads(&f);
    let mut compared = 0;
    for row in &f.rows {
        let (kind, case) = (row[0].as_str(), row[1].as_str());
        if !matches!(kind, "new" | "align" | "clip") {
            continue;
        }
        let mc: i32 = row[2].parse().unwrap();
        let (_, read, contig) = reads.iter().find(|(c, _, _)| c == case).unwrap();
        let built = FlowBasedRead::new(read, contig, ORDER, mc);
        match kind {
            "new" => {
                let got = match built {
                    Ok(r) => state(&r),
                    Err(e) => error_text::<()>(Err(e)),
                };
                let want = if row[3].starts_with("ERR ") {
                    expected_error(&row[3])
                } else {
                    row[3].clone()
                };
                assert_eq!(got, want, "new {case} mc {mc}");
            }
            "align" => {
                let mut r = built.unwrap();
                r.apply_alignment().unwrap();
                assert_eq!(
                    format!("{}|{}", state(&r), probs(&r)),
                    row[3],
                    "align {case} mc {mc}"
                );
            }
            _ => {
                let (l, rr): (i32, i32) = (row[3].parse().unwrap(), row[4].parse().unwrap());
                let mut r = built.unwrap();
                r.apply_alignment().unwrap();
                let got = match r.apply_base_clipping(l, rr, true) {
                    Ok(()) => state(&r),
                    Err(e) => error_text::<()>(Err(e)),
                };
                let want = if row[5].starts_with("ERR ") {
                    expected_error(&row[5])
                } else {
                    row[5].clone()
                };
                assert_eq!(got, want, "clip {case} mc {mc} ({l}, {rr})");
            }
        }
        compared += 1;
    }
    assert!(compared > 300, "{compared}");
}

#[test]
fn flow_read_errors_match_gatk() {
    let f = load();
    let reads = reads(&f);
    let mut errors = 0;
    for row in f.rows.iter().filter(|r| r[0] == "new") {
        let (case, mc) = (&row[1], row[2].parse::<i32>().unwrap());
        let (_, read, contig) = reads.iter().find(|(c, _, _)| c == case).unwrap();
        if !row[3].starts_with("ERR ") {
            assert!(!case.starts_with("err_"), "{case} is not an error in GATK");
            continue;
        }
        errors += 1;
        assert_eq!(
            error_text(FlowBasedRead::new(read, contig, ORDER, mc)),
            expected_error(&row[3]),
            "{case} mc {mc}"
        );
    }
    // Every err_ case at both mc, and tp_big at mc -1 and -2.
    assert!(errors >= 44, "{errors}");
}

/// The script's `<state|ERR>`: the state as is, an error as rgatk's text must have it.
fn want(cell: &str) -> String {
    if cell.starts_with("ERR ") {
        expected_error(cell)
    } else {
        cell.to_owned()
    }
}

#[test]
fn flow_legacy_matrix_matches_gatk() {
    let f = load_file("flow_legacy_reads.tsv");
    let reads = reads(&f);
    let (mut compared, mut errors, mut flipped) = (0, 0, 0);
    let tag = |read: &HcRead, t: [u8; 2]| read.data.get(&Tag::new(t[0], t[1])).is_some();
    for row in &f.rows {
        let (kind, case) = (row[0].as_str(), row[1].as_str());
        let mc: i32 = row[2].parse().unwrap();
        let (_, read, contig) = reads.iter().find(|(c, _, _)| c == case).unwrap();
        let built = FlowBasedRead::new(read, contig, ORDER, mc);
        let (got, expected) = match kind {
            "new" => (
                match built {
                    Ok(r) => state(&r),
                    Err(e) => error_text::<()>(Err(e)),
                },
                want(&row[3]),
            ),
            "align" => {
                let mut r = built.unwrap();
                let before = r.key().to_vec();
                let got = match r.apply_alignment() {
                    Ok(()) => {
                        // a reverse-strand kr read (SYNTHESIS direction): its key is flipped
                        if read.flags & 0x10 != 0 && tag(read, *b"kr") && !tag(read, *b"tp") {
                            assert_ne!(r.key(), before.as_slice(), "{case}: not flipped");
                            flipped += 1;
                        }
                        format!("{}|{}", state(&r), probs(&r))
                    }
                    Err(e) => error_text::<()>(Err(e)),
                };
                (got, want(&row[3]))
            }
            "clip" => {
                let (l, rr): (i32, i32) = (row[3].parse().unwrap(), row[4].parse().unwrap());
                let mut r = built.unwrap();
                let got = match r
                    .apply_alignment()
                    .and_then(|()| r.apply_base_clipping(l, rr, true))
                {
                    Ok(()) => state(&r),
                    Err(e) => error_text::<()>(Err(e)),
                };
                (got, want(&row[5]))
            }
            other => panic!("unknown row {other}"),
        };
        let cell = if kind == "clip" { &row[5] } else { &row[3] };
        if cell.starts_with("ERR ") {
            errors += 1;
        } else {
            assert!(
                !(kind == "new" && case.starts_with("err_")),
                "{case} is not an error in GATK"
            );
        }
        assert_eq!(
            got,
            expected,
            "{kind} {case} mc {mc} {:?}",
            &row[3..row.len() - 1]
        );
        compared += 1;
    }
    // 469 rows (50 of them GATK errors); the aligned reverse-strand kr reads, flipped
    assert!(
        compared >= 469 && errors >= 50 && flipped >= 28,
        "{compared} {errors} {flipped}"
    );
}
