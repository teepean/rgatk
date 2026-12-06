//! Rust twins of the read and region generators in `scripts/oracle/hc-clipping-fixtures.jsh`
//! (same draw order), and the read builder/describer shared by `tests/clipping.rs` and
//! `tests/finalize.rs`.
#![allow(dead_code)]

use std::sync::Arc;

use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use rgatk_hc::cigar::{cigar_string, parse_cigar};
use rgatk_hc::profile::RegionSpan;
use rgatk_hc::read_order::read_end;
use rgatk_hc::{AssemblyRegion, HcRead};

use super::{Fnv64, XorShift64};

pub const EXC_BITS: i64 = 0x4558_4300_0000_0000;

pub fn rnd(g: &mut XorShift64, n: u64) -> i32 {
    ((g.next_u64() >> 1) % n) as i32
}

#[derive(Clone, Default, Debug)]
pub struct Spec {
    pub name: String,
    pub flags: u16,
    pub start: i32,
    pub mapq: u8,
    pub mate_start: i32,
    pub tlen: i32,
    pub ops: Vec<(char, i32)>,
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub bi: Option<Vec<u8>>,
    pub bd: Option<Vec<u8>>,
}

impl Spec {
    pub fn new(name: &str) -> Spec {
        Spec {
            name: name.to_string(),
            ..Default::default()
        }
    }
    pub fn cigar(&self) -> String {
        self.ops.iter().map(|(c, n)| format!("{n}{c}")).collect()
    }
    pub fn read_len(&self) -> i32 {
        self.ops
            .iter()
            .filter(|(c, _)| matches!(c, 'M' | 'I' | 'S'))
            .map(|(_, n)| n)
            .sum()
    }
    pub fn ref_len(&self) -> i32 {
        self.ops
            .iter()
            .filter(|(c, _)| matches!(c, 'M' | 'D'))
            .map(|(_, n)| n)
            .sum()
    }
}

fn gen_cigar(g: &mut XorShift64, s: &mut Spec, max_m: u64) {
    if rnd(g, 5) == 0 {
        s.ops.push(('H', 1 + rnd(g, 5)));
    }
    if rnd(g, 3) == 0 {
        s.ops.push(('S', 1 + rnd(g, 8)));
    }
    let nb = 1 + rnd(g, 5);
    for _ in 0..nb {
        let t = rnd(g, 10);
        let op = if t < 6 {
            'M'
        } else if t < 8 {
            'I'
        } else {
            'D'
        };
        let len = if op == 'M' {
            1 + rnd(g, max_m)
        } else {
            1 + rnd(g, 4)
        };
        s.ops.push((op, len));
    }
    if rnd(g, 3) == 0 {
        s.ops.push(('S', 1 + rnd(g, 8)));
    }
    if rnd(g, 5) == 0 {
        s.ops.push(('H', 1 + rnd(g, 5)));
    }
}

fn gen_quals(g: &mut XorShift64, n: usize, allow_high: bool) -> Vec<u8> {
    let mode = rnd(g, if allow_high { 6 } else { 5 });
    let mut q = vec![0u8; n];
    match mode {
        0 => {
            for x in q.iter_mut() {
                *x = rnd(g, 42) as u8;
            }
        }
        1 => q.fill(30),
        2 | 5 => {
            let l = rnd(g, 7) as usize;
            let r = rnd(g, 7) as usize;
            for (i, x) in q.iter_mut().enumerate() {
                let low = i < l || i + r >= n;
                *x = if low {
                    rnd(g, 10) as u8
                } else {
                    (10 + rnd(g, 32)) as u8
                };
            }
            if mode == 5 {
                for x in q.iter_mut() {
                    if rnd(g, 30) == 0 {
                        *x = (128 + rnd(g, 128)) as u8;
                    }
                }
            }
        }
        3 => {
            for x in q.iter_mut() {
                *x = rnd(g, 10) as u8;
            }
        }
        _ => {
            for x in q.iter_mut() {
                *x = rnd(g, 61) as u8;
            }
        }
    }
    q
}

fn gen_indel_quals(g: &mut XorShift64, s: &mut Spec, n: usize) {
    let a = rnd(g, 4);
    let b = rnd(g, 8);
    if a == 0 {
        s.bi = Some((0..n).map(|_| rnd(g, 60) as u8).collect());
    }
    if b == 0 {
        s.bd = Some((0..n).map(|_| rnd(g, 60) as u8).collect());
    }
}

fn gen_pairing(g: &mut XorShift64, s: &mut Spec) {
    let rev = rnd(g, 2);
    if rnd(g, 2) == 0 {
        s.flags = if rev == 1 { 0x10 } else { 0 };
        s.mate_start = 0;
        s.tlen = 0;
        return;
    }
    let mut fl = 1u16;
    if rev == 1 {
        fl |= 0x10;
    }
    if rnd(g, 12) == 0 {
        fl |= 8;
    } else {
        if rnd(g, 2) == 0 {
            fl |= 0x20;
        }
        s.mate_start = 1.max(s.start + rnd(g, 120) - 60);
    }
    fl |= if rnd(g, 2) == 0 { 0x40 } else { 0x80 };
    s.flags = fl;
    s.tlen = if rnd(g, 8) == 0 {
        0
    } else if rnd(g, 2) == 0 {
        rnd(g, 121) - 60
    } else {
        rnd(g, 801) - 400
    };
}

const ACGT: &[u8; 4] = b"ACGT";

pub fn gen_single(g: &mut XorShift64) -> Spec {
    let mut s = Spec::new("r");
    gen_cigar(g, &mut s, 30);
    s.start = if rnd(g, 8) == 0 {
        1 + rnd(g, 12)
    } else {
        1 + rnd(g, 200)
    };
    let n = s.read_len() as usize;
    s.bases = (0..n)
        .map(|_| {
            let t = rnd(g, 24);
            if t == 0 {
                b'N'
            } else {
                ACGT[(t % 4) as usize]
            }
        })
        .collect();
    s.quals = gen_quals(g, n, true);
    s.mapq = if rnd(g, 20) == 0 {
        255
    } else {
        rnd(g, 61) as u8
    };
    gen_pairing(g, &mut s);
    gen_indel_quals(g, &mut s, n);
    s
}

fn ref_base(pos: i32) -> usize {
    ((((pos as i64) * 0x9E37_79B1) as u64 >> 11) & 3) as usize
}

fn fill_region_read(g: &mut XorShift64, s: &mut Spec, hi: bool) {
    gen_cigar(g, s, 20);
    let n = s.read_len() as usize;
    let mut lead_s = 0;
    for &(c, len) in &s.ops {
        if c == 'H' {
            continue;
        }
        if c == 'S' {
            lead_s += len;
        } else {
            break;
        }
    }
    let mut pos = s.start - lead_s;
    let mut bases = Vec::with_capacity(n);
    for k in 0..s.ops.len() {
        let (c, len) = s.ops[k];
        match c {
            'M' | 'S' => {
                for _ in 0..len {
                    let mut b = ref_base(pos);
                    if rnd(g, 25) == 0 {
                        b = rnd(g, 4) as usize;
                    }
                    bases.push(ACGT[b]);
                    pos += 1;
                }
            }
            'I' => {
                for _ in 0..len {
                    bases.push(ACGT[rnd(g, 4) as usize]);
                }
            }
            'D' => pos += len,
            _ => {}
        }
    }
    s.bases = bases;
    s.quals = gen_quals(g, n, hi);
    s.mapq = if rnd(g, 4) == 0 { rnd(g, 61) as u8 } else { 60 };
    gen_indel_quals(g, s, n);
}

pub struct RegionSpec {
    pub span_start: i32,
    pub span_end: i32,
    pub reads: Vec<Spec>,
}

pub fn gen_region(g: &mut XorShift64) -> RegionSpec {
    let span_start = 1 + rnd(g, 600);
    let span_len = 50 + rnd(g, 250);
    let span_end = span_start + span_len - 1;
    let ps = 1.max(span_start - 100);
    let pe = span_end + 100;
    let n_units = 1 + rnd(g, 25);
    let mut specs: Vec<Spec> = Vec::new();
    for u in 0..n_units {
        if specs.len() >= 39 {
            break;
        }
        if rnd(g, 2) == 0 {
            let mut s = Spec::new(&format!("u{u}"));
            s.start = 1.max(ps - 60 + rnd(g, (pe - ps + 81) as u64));
            let hi = rnd(g, 60) == 0;
            fill_region_read(g, &mut s, hi);
            let rev = rnd(g, 2);
            s.flags = if rev == 1 { 0x10 } else { 0 };
            specs.push(s);
        } else {
            let mut a = Spec::new(&format!("p{u}"));
            let mut b = Spec::new(&format!("p{u}"));
            a.start = 1.max(ps - 60 + rnd(g, (pe - ps + 81) as u64));
            b.start = 1.max(a.start + rnd(g, 100) - 30);
            let hi = rnd(g, 60) == 0;
            fill_region_read(g, &mut a, hi);
            let hi = rnd(g, 60) == 0;
            fill_region_read(g, &mut b, hi);
            let a_rev = rnd(g, 2);
            let b_rev = if rnd(g, 10) == 0 { a_rev } else { 1 - a_rev };
            a.flags = 1 | if a_rev == 1 { 0x10 } else { 0 } | 0x40;
            b.flags = 1 | if b_rev == 1 { 0x10 } else { 0 } | 0x80;
            if b_rev == 1 {
                a.flags |= 0x20;
            }
            if a_rev == 1 {
                b.flags |= 0x20;
            }
            a.mate_start = b.start;
            b.mate_start = a.start;
            let end_a = a.start + a.ref_len() - 1;
            let end_b = b.start + b.ref_len() - 1;
            let lo = a.start.min(b.start);
            let hi_end = end_a.max(end_b);
            let ins = 1.max(hi_end - lo + 1);
            let mut t = if a.start <= b.start { ins } else { -ins };
            let r = rnd(g, 12);
            if r == 0 {
                t = 0;
            } else if r == 1 {
                t = rnd(g, 601) - 300;
            }
            a.tlen = t;
            b.tlen = -t;
            if rnd(g, 15) == 0 {
                a.flags &= !0x20;
                a.flags |= 8;
                a.mate_start = 0;
            }
            if rnd(g, 2) == 0 {
                specs.push(a);
                specs.push(b);
            } else {
                specs.push(b);
                specs.push(a);
            }
        }
    }
    let mut kept: Vec<Spec> = specs
        .into_iter()
        .filter(|s| {
            let end = s.start + s.ref_len() - 1;
            s.start <= end && end >= ps && s.start <= pe
        })
        .collect();
    kept.sort_by_key(|s| s.start); // stable
    RegionSpec {
        span_start,
        span_end,
        reads: kept,
    }
}

pub const BI: Tag = Tag::new(b'B', b'I');
pub const BD: Tag = Tag::new(b'B', b'D');

fn fastq(q: &[u8]) -> String {
    q.iter().map(|&x| (x + 33) as char).collect()
}

pub fn build(s: &Spec) -> HcRead {
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    if let Some(bi) = &s.bi {
        data.insert(BI, Value::from(fastq(bi)));
    }
    if let Some(bd) = &s.bd {
        data.insert(BD, Value::from(fastq(bd)));
    }
    let cigar = parse_cigar(&s.cigar()).unwrap();
    let paired = s.flags & 1 != 0;
    let mate_mapped = paired && s.flags & 8 == 0;
    HcRead {
        name: s.name.clone().into_bytes(),
        flags: s.flags,
        contig: 0,
        start: s.start,
        end: s.start + s.ref_len() - 1,
        cigar,
        bases: s.bases.clone(),
        quals: s.quals.clone(),
        mapq: s.mapq,
        mate_contig: mate_mapped.then_some(0),
        mate_start: mate_mapped.then_some(s.mate_start),
        template_len: s.tlen,
        data,
    }
}

pub fn hex(b: &[u8]) -> String {
    b.iter().map(|x| format!("{x:02x}")).collect()
}

pub fn unhex(s: &str) -> Vec<u8> {
    (0..s.len() / 2)
        .map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap())
        .collect()
}

fn tag_phred(r: &HcRead, tag: Tag) -> Option<Vec<u8>> {
    match r.data.get(&tag) {
        Some(Value::String(s)) => Some(s.iter().map(|c| c - 33).collect()),
        _ => None,
    }
}

fn opt_hex(v: Option<Vec<u8>>) -> String {
    v.map_or("-".to_string(), |b| hex(&b))
}

/// The fixture text of a result read (`describe` in the jsh script).
pub fn describe(r: &HcRead, with_name: bool) -> String {
    if r.bases.is_empty() {
        return "EMPTY".to_string();
    }
    format!(
        "{}{}|{}|{}|{}|{}|{}",
        if with_name {
            format!("{}|", r.name_str())
        } else {
            String::new()
        },
        r.start,
        cigar_string(&r.cigar),
        String::from_utf8_lossy(&r.bases),
        hex(&r.quals),
        opt_hex(tag_phred(r, BI)),
        opt_hex(tag_phred(r, BD)),
    )
}

/// `foldRead` of the jsh script.
pub fn fold_read(d: &mut Fnv64, r: &HcRead, with_name: bool) {
    if r.bases.is_empty() {
        d.i64(-1);
        return;
    }
    if with_name {
        d.bytes(&r.name);
    }
    d.i64(r.start as i64);
    d.i64(r.cigar.len() as i64);
    for &(op, n) in &r.cigar {
        d.i64(rgatk_hc::cigar::op_char(op) as i64);
        d.i64(n as i64);
    }
    d.i64(r.bases.len() as i64);
    d.bytes(&r.bases);
    d.bytes(&r.quals);
    for t in [BI, BD] {
        match tag_phred(r, t) {
            None => d.i64(-2),
            Some(b) => {
                d.i64(b.len() as i64);
                d.bytes(&b);
            }
        }
    }
}

pub fn build_region(rs: &RegionSpec) -> AssemblyRegion {
    let span = RegionSpan {
        contig: 0,
        start: rs.span_start,
        end: rs.span_end,
        active: true,
    };
    let mut region = AssemblyRegion::new(span, 1_000_000);
    region.reads = rs.reads.iter().map(|s| Arc::new(build(s))).collect();
    region
}

pub fn read_end_of(r: &HcRead) -> i32 {
    read_end(r)
}
