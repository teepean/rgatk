//! Inputs for the reader tests (`tests/read_front.rs` and the chunked reader's tests): SAM texts
//! over `tests/fixtures/hc/ref_asm.fa`, built by code, each aimed at one way the read front's
//! pull points could go wrong (the plan's Review Focus).
//!
//! Every read is `RG:Z:rg1`, MAPQ 60, with qualities 40 and bases from the reference except at
//! the case's het SNPs (odd-numbered reads carry the alternate base), so the HaplotypeCaller
//! filters keep every read and the SNPs make active regions.
//!
//! A read with no pileup element anywhere (wholly inside its adaptor) cannot be built:
//! `ReadUtils.hasWellDefinedFragmentSize` requires `start <= mateStart + tlen` for a forward read,
//! whose adaptor then starts at `start + |tlen| > start`, and `end > mateStart` for a reverse read,
//! whose adaptor ends at `mateStart - 1 < end - 1`. `adaptor_only` therefore goes as far as
//! one-base contexts (forward) and two-base contexts (reverse).
#![allow(dead_code)]

use std::collections::HashMap;
use std::fs::File;
use std::path::{Path, PathBuf};

use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::Record as _;
use noodles::{bam, csi, sam};
use rgatk_common::reference;

/// One reader test input.
pub struct ReaderCase {
    pub name: &'static str,
    /// SAM text (header and records) over `ref_asm.fa`.
    pub sam: String,
    /// `-L` values.
    pub intervals: Vec<String>,
}

/// `tests/fixtures/hc/<name>`.
pub fn hc_fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/hc")
        .join(name)
}

/// The reference every case is over.
pub fn reference_path() -> PathBuf {
    hc_fixture("ref_asm.fa")
}

const HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n\
@SQ\tSN:chrA\tLN:4000\tM5:57f6732a66626ce14598451c1d90b6b1\n\
@SQ\tSN:chrB\tLN:1500\tM5:9588946abbbd0016eaead00a643c81bf\n\
@SQ\tSN:str1\tLN:4000\tM5:17afa2c164378a02a7eb8fc5af496f06\n\
@SQ\tSN:edge1\tLN:700\tM5:9e24d36614874656442efdeac57da16b\n\
@SQ\tSN:edge2\tLN:260\tM5:7b4fe10b46205f93e1999b71c5529331\n\
@SQ\tSN:nref\tLN:1500\tM5:43f16e9d28912dd95345c2b397a9f08e\n\
@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA\n";

const PAIRED: u16 = 0x1;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;
const FIRST: u16 = 0x40;
const SECOND: u16 = 0x80;

/// One record to write.
struct Rec {
    name: String,
    flags: u16,
    contig: &'static str,
    pos: i32,
    cigar: Vec<(u32, char)>,
    /// (PNEXT, TLEN) on the same contig.
    mate: Option<(i32, i32)>,
}

/// Builds one case's records, in the order they are added.
struct Builder {
    refs: HashMap<&'static str, Vec<u8>>,
    snps: Vec<(&'static str, i32)>,
    recs: Vec<Rec>,
}

impl Builder {
    fn new(snps: &[(&'static str, i32)]) -> Builder {
        let reference = reference::open(&reference_path()).unwrap();
        let refs = ["chrA", "chrB"]
            .into_iter()
            .map(|c| (c, reference.contig_bases(c).unwrap()))
            .collect();
        Builder {
            refs,
            snps: snps.to_vec(),
            recs: Vec::new(),
        }
    }

    fn add(&mut self, name: String, flags: u16, contig: &'static str, pos: i32, cigar: &str) {
        self.recs.push(Rec {
            name,
            flags,
            contig,
            pos,
            cigar: parse(cigar),
            mate: None,
        });
    }

    fn add_mated(
        &mut self,
        name: String,
        flags: u16,
        contig: &'static str,
        pos: i32,
        cigar: &str,
        mate: (i32, i32),
    ) {
        self.add(name, flags | PAIRED, contig, pos, cigar);
        self.recs.last_mut().unwrap().mate = Some(mate);
    }

    /// A `len`M read at every `step` from `from` through `to` (starts).
    fn tile(
        &mut self,
        prefix: &str,
        contig: &'static str,
        from: i32,
        to: i32,
        step: i32,
        len: u32,
    ) {
        let mut pos = from;
        let mut i = 0;
        while pos <= to {
            let flags = if i % 2 == 0 { 0 } else { REVERSE };
            self.add(
                format!("{prefix}{i:04}"),
                flags,
                contig,
                pos,
                &format!("{len}M"),
            );
            pos += step;
            i += 1;
        }
    }

    /// `n` reads of `len`M at one start.
    fn stack(&mut self, prefix: &str, contig: &'static str, pos: i32, n: usize, len: u32) {
        for i in 0..n {
            let flags = if i % 2 == 0 { 0 } else { REVERSE };
            self.add(
                format!("{prefix}{i:04}"),
                flags,
                contig,
                pos,
                &format!("{len}M"),
            );
        }
    }

    fn line(&self, index: usize, rec: &Rec) -> String {
        let bases_ref = &self.refs[rec.contig];
        let mut seq = Vec::new();
        let mut pos = rec.pos;
        for &(n, op) in &rec.cigar {
            match op {
                'M' => {
                    for _ in 0..n {
                        let mut b = bases_ref[(pos - 1) as usize];
                        if index % 2 == 1 && self.snps.contains(&(rec.contig, pos)) {
                            b = alt(b);
                        }
                        seq.push(b);
                        pos += 1;
                    }
                }
                'I' | 'S' => seq.extend(std::iter::repeat_n(b'A', n as usize)),
                'D' | 'N' => pos += n as i32,
                _ => {}
            }
        }
        let cigar: String = rec.cigar.iter().map(|(n, op)| format!("{n}{op}")).collect();
        let (rnext, pnext, tlen) = match rec.mate {
            Some((p, t)) => ("=", p, t),
            None => ("*", 0, 0),
        };
        format!(
            "{}\t{}\t{}\t{}\t60\t{cigar}\t{rnext}\t{pnext}\t{tlen}\t{}\t{}\tRG:Z:rg1\n",
            rec.name,
            rec.flags,
            rec.contig,
            rec.pos,
            String::from_utf8(seq.clone()).unwrap(),
            "I".repeat(seq.len()),
        )
    }

    /// The SAM text, records sorted by (contig, start) unless `keep_order`.
    fn sam(mut self, keep_order: bool) -> String {
        if !keep_order {
            let rank = |c: &str| ["chrA", "chrB"].iter().position(|x| *x == c).unwrap();
            self.recs.sort_by_key(|r| (rank(r.contig), r.pos)); // stable
        }
        let mut text = HEADER.to_string();
        for (i, rec) in self.recs.iter().enumerate() {
            text.push_str(&self.line(i, rec));
        }
        text
    }
}

fn parse(cigar: &str) -> Vec<(u32, char)> {
    let mut out = Vec::new();
    let mut n = 0u32;
    for c in cigar.chars() {
        if let Some(d) = c.to_digit(10) {
            n = n * 10 + d;
        } else {
            out.push((n, c));
            n = 0;
        }
    }
    out
}

fn alt(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

fn strings(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

/// Reads to chrA:600, then none to chrA:3000, where 70 reads share one start: the draws for 3000
/// happen at an iteration far before it.
fn gap_then_deep() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 300), ("chrA", 3050)]);
    b.tile("gd", "chrA", 1, 501, 10, 100);
    b.stack("deep", "chrA", 3000, 70, 100);
    b.tile("tail", "chrA", 3010, 3100, 10, 100);
    ReaderCase {
        name: "gap_then_deep",
        sam: b.sam(false),
        intervals: strings(&["chrA"]),
    }
}

/// Pairs whose fragment is at most 100 bases: forward reads cut to `[start, start + |tlen| - 1]`
/// (down to one base, with positive and negative TLEN) and reverse reads cut to
/// `[mateStart, end]` (down to two bases).
fn adaptor_only() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 700), ("chrA", 1100)]);
    let mut s = 250;
    let mut i = 0;
    while s <= 1400 {
        let (f, r) = (format!("ad{i:03}"), format!("ad{i:03}"));
        match i % 4 {
            // Read-through: the forward read keeps [s, s+59], the reverse one (s-40..s+59)
            // keeps [s, s+59].
            0 => {
                b.add_mated(r, REVERSE | SECOND, "chrA", s - 40, "100M", (s, -60));
                b.add_mated(f, MATE_REVERSE | FIRST, "chrA", s, "100M", (s - 40, 60));
            }
            // One-base forward context (TLEN 1); the reverse read (s-98..s+1) keeps the
            // shortest context a reverse read can: [s, s+1].
            1 => {
                b.add_mated(r, REVERSE | SECOND, "chrA", s - 98, "100M", (s, -1));
                b.add_mated(f, MATE_REVERSE | FIRST, "chrA", s, "100M", (s, 1));
            }
            // Negative TLEN on the forward read: it keeps [s, s+29].
            2 => {
                b.add_mated(f, MATE_REVERSE | FIRST, "chrA", s, "100M", (s + 40, -30));
                b.add_mated(r, REVERSE | SECOND, "chrA", s + 40, "100M", (s, 30));
            }
            // A one-base forward context alone, after a gap in the other reads' contexts.
            _ => {
                b.add_mated(f, MATE_REVERSE | FIRST, "chrA", s, "60M", (s + 70, -1));
            }
        }
        s += 37;
        i += 1;
    }
    ReaderCase {
        name: "adaptor_only",
        sam: b.sam(false),
        intervals: strings(&["chrA:200-1500"]),
    }
}

/// Reverse reads whose adaptor half-line cuts their start: each keeps only `[mateStart, end]`,
/// so the positions from its start to its mate's start are no context of it.
fn reverse_adaptor() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 780), ("chrA", 1190)]);
    let mut base = 250;
    let mut j = 0;
    while base <= 1350 {
        let k = 50 + (j * 7) % 49; // the mate starts 50..98 bases in
        let name = format!("ra{j:03}");
        b.add_mated(
            name.clone(),
            REVERSE | SECOND,
            "chrA",
            base,
            "100M",
            (base + k, -60),
        );
        // The mate: forward, not well defined (start > mateStart + tlen), so all context.
        b.add_mated(
            name,
            MATE_REVERSE | FIRST,
            "chrA",
            base + k,
            "100M",
            (base, 30),
        );
        if j % 3 == 0 {
            // A lone reverse read cut to its last two bases.
            b.add_mated(
                format!("rl{j:03}"),
                REVERSE | FIRST,
                "chrA",
                base + 20,
                "100M",
                (base + 118, -5),
            );
        }
        base += 150;
        j += 1;
    }
    ReaderCase {
        name: "reverse_adaptor",
        sam: b.sam(false),
        intervals: strings(&["chrA:200-1500"]),
    }
}

/// A read whose CIGAR is `1P2D50M` (it passes the filters; LIBS fails on it) at `pos`, between
/// tiled reads.
fn with_malformed(
    name: &'static str,
    tile_to: i32,
    pos: i32,
    extra: &[i32],
    end: i32,
) -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 300), ("chrA", 700), ("chrA", 1100)]);
    b.tile("t", "chrA", 1, tile_to, 10, 100);
    b.add("bad".to_string(), 0, "chrA", pos, "1P2D50M");
    for (i, &p) in extra.iter().enumerate() {
        b.add(format!("x{i}"), 0, "chrA", p, "100M");
    }
    ReaderCase {
        name,
        sam: b.sam(false),
        intervals: vec![format!("chrA:1-{end}")],
    }
}

/// The malformed read mid-contig, after several active regions: today's reader fails there.
fn malformed() -> ReaderCase {
    with_malformed("malformed", 2300, 1495, &[], 2400)
}

/// The malformed read after the last locus's context: today's reader pulls it at the last
/// locus's drain, never into LIBS, and succeeds.
fn malformed_unreached() -> ReaderCase {
    with_malformed("malformed_unreached", 1591, 1650, &[1655, 1690], 1600)
}

/// One read out of coordinate order, mid-contig (the downsampler's error).
fn unsorted() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 300), ("chrA", 700)]);
    b.tile("t", "chrA", 1, 2300, 10, 100);
    let at = b.recs.iter().position(|r| r.pos == 1201).unwrap();
    b.recs.insert(
        at + 1,
        Rec {
            name: "late".to_string(),
            flags: 0,
            contig: "chrA",
            pos: 905,
            cigar: parse("100M"),
            mate: None,
        },
    );
    let mut sam = b.sam(true);
    sam = sam.replace("SO:coordinate", "SO:unsorted");
    ReaderCase {
        name: "unsorted",
        sam,
        intervals: strings(&["chrA:1-2400"]),
    }
}

/// A one-locus shard (first locus = last locus), with a downsampled start before it.
fn single_locus() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 1500)]);
    b.tile("t", "chrA", 1300, 1700, 10, 100);
    b.stack("deep", "chrA", 1480, 55, 100);
    ReaderCase {
        name: "single_locus",
        sam: b.sam(false),
        intervals: strings(&["chrA:1500"]),
    }
}

/// A shard with reads, then a shard with none.
fn empty_shard() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 150)]);
    b.tile("t", "chrA", 50, 250, 10, 100);
    ReaderCase {
        name: "empty_shard",
        sam: b.sam(false),
        intervals: strings(&["chrA:100-200", "chrB:1-1000"]),
    }
}

/// Two shards; the second's first start holds 60 reads, so it draws in the shard's setup.
fn two_contigs() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 400), ("chrB", 300)]);
    b.tile("a", "chrA", 1, 700, 10, 100);
    b.stack("deep", "chrB", 100, 60, 100);
    b.tile("b", "chrB", 110, 700, 10, 100);
    ReaderCase {
        name: "two_contigs",
        sam: b.sam(false),
        intervals: strings(&["chrA:1-800", "chrB:1-800"]),
    }
}

/// `-L` intervals 1, 2 and 10 bases apart, with gaps in coverage next to them and a
/// downsampled start.
fn gappy() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 250), ("chrA", 620)]);
    b.tile("t", "chrA", 50, 480, 7, 100);
    b.stack("deep", "chrA", 400, 55, 100);
    b.tile("s", "chrA", 495, 720, 40, 30);
    b.tile("u", "chrA", 760, 900, 9, 100);
    ReaderCase {
        name: "gappy",
        sam: b.sam(false),
        intervals: strings(&[
            "chrA:100-300",
            "chrA:302-500",
            "chrA:503-700",
            "chrA:711-900",
        ]),
    }
}

/// Every reader case.
pub fn reader_cases() -> Vec<ReaderCase> {
    vec![
        gap_then_deep(),
        adaptor_only(),
        reverse_adaptor(),
        malformed(),
        malformed_unreached(),
        unsorted(),
        single_locus(),
        empty_shard(),
        two_contigs(),
        gappy(),
    ]
}

/// The malformed read before the first locus, with no context before it: LIBS collects it at
/// the first locus's pull (`collect`'s `e < f` branch).
fn malformed_first() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 700)]);
    b.add("bad".to_string(), 0, "chrA", 480, "1P2D50M");
    b.tile("t", "chrA", 490, 1500, 10, 100);
    ReaderCase {
        name: "malformed_first",
        sam: b.sam(false),
        intervals: strings(&["chrA:500-1500"]),
    }
}

/// The malformed read at the first locus, with no context before it.
fn malformed_at_first() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 700)]);
    b.add("bad".to_string(), 0, "chrA", 500, "1P2D50M");
    b.tile("t", "chrA", 510, 1500, 10, 100);
    ReaderCase {
        name: "malformed_at_first",
        sam: b.sam(false),
        intervals: strings(&["chrA:500-1500"]),
    }
}

/// The malformed read is the shard's last read (its last group, collected after the end of the
/// input), inside the intervals and before the last locus.
fn malformed_last_group() -> ReaderCase {
    with_malformed("malformed_last_group", 1401, 1450, &[], 1600)
}

/// The malformed read shares its start with good reads, before and after it in the input.
fn malformed_shared_start() -> ReaderCase {
    with_malformed("malformed_shared_start", 2300, 1201, &[1201, 1201], 2400)
}

/// A malformed read and an unsorted read whose errors fall at one point of the sequential
/// reader's loop: the unsorted read is submitted in the fill of the pull at which LIBS collects
/// the malformed read (single-read groups after it), so the fill's error comes first.
fn error_tie() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 300), ("chrA", 700)]);
    b.tile("t", "chrA", 1, 1191, 10, 100);
    b.add("bad".to_string(), 0, "chrA", 1195, "1P2D50M");
    for (name, pos) in [("a", 1201), ("b", 1211), ("late", 1205)] {
        b.add(name.to_string(), 0, "chrA", pos, "100M");
    }
    b.tile("u", "chrA", 1221, 2300, 10, 100);
    let mut sam = b.sam(true);
    sam = sam.replace("SO:coordinate", "SO:unsorted");
    ReaderCase {
        name: "error_tie",
        sam,
        intervals: strings(&["chrA:1-2400"]),
    }
}

/// An unsorted read pulled in the last locus's drain: the sequential reader fails before the
/// shard's last loads.
fn unsorted_at_end() -> ReaderCase {
    let mut b = Builder::new(&[("chrA", 300), ("chrA", 700)]);
    b.tile("t", "chrA", 1, 1091, 10, 100);
    b.add("late".to_string(), 0, "chrA", 1050, "100M");
    let mut sam = b.sam(true);
    sam = sam.replace("SO:coordinate", "SO:unsorted");
    ReaderCase {
        name: "unsorted_at_end",
        sam,
        intervals: strings(&["chrA:1-1000"]),
    }
}

/// The cases of the chunked reader's error tests beyond [`reader_cases`]: malformed reads at
/// the read front's other collection points, two errors tied at one point, and an error at the
/// last locus.
pub fn error_cases() -> Vec<ReaderCase> {
    vec![
        malformed_first(),
        malformed_at_first(),
        malformed_last_group(),
        malformed_shared_start(),
        error_tie(),
        unsorted_at_end(),
    ]
}

/// The reader case `name`.
pub fn reader_case(name: &str) -> ReaderCase {
    reader_cases()
        .into_iter()
        .find(|c| c.name == name)
        .unwrap_or_else(|| panic!("no reader case {name}"))
}

/// A BAI for `bam_path`. A record that starts before the previous one (the `unsorted` case) is
/// indexed at the previous start: the index only has to find the records' chunks, and the
/// reader, not the index, is what rejects the order.
fn build_bai(bam_path: &Path) -> bam::bai::Index {
    let mut reader = bam::io::Reader::new(File::open(bam_path).unwrap());
    let header = reader.read_header().unwrap();
    let mut indexer = csi::binning_index::Indexer::default();
    let mut record = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    let mut previous: Option<(usize, noodles::core::Position)> = None;
    while reader.read_record(&mut record).unwrap() != 0 {
        let end = reader.get_ref().virtual_position();
        let context = match (
            record.reference_sequence_id().transpose().unwrap(),
            record.alignment_start().transpose().unwrap(),
            record.alignment_end().transpose().unwrap(),
        ) {
            (Some(id), Some(s), Some(e)) => {
                let s = match previous {
                    Some((pid, ps)) if pid == id && ps > s => ps,
                    _ => s,
                };
                previous = Some((id, s));
                Some((id, s, e.max(s), !record.flags().is_unmapped()))
            }
            _ => None,
        };
        indexer.add_record(context, (start..end).into()).unwrap();
        start = end;
    }
    indexer.build(header.reference_sequences().len())
}

/// SAM text as `<name>.bam` + `.bam.bai` in `dir`.
pub fn bam_from_sam_text(dir: &Path, name: &str, text: &str) -> PathBuf {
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

/// `case` as BAM + BAI in `dir`.
pub fn bam_for(case: &ReaderCase, dir: &Path) -> PathBuf {
    bam_from_sam_text(dir, case.name, &case.sam)
}
