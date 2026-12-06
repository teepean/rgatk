//! The generated assembly regions of `scripts/oracle/hc-assembly-gen.jsh` (spec in its header),
//! twinned draw for draw; used by `tests/assembler.rs` and `tests/trimmer.rs`.
#![allow(dead_code)]

use std::io::Write;

use noodles::sam;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::Data;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
use noodles::sam::header::record::value::{map::ReadGroup, Map};
use rgatk_hc::cigar::parse_cigar;
use rgatk_hc::HcRead;

use super::XorShift64;

pub const SEED: u64 = 0x9E37_79B9_7F4A_7C15 ^ 0xA55E;
pub const N_CASES: usize = 3000;
pub const ACGT: &[u8] = b"ACGT";
pub const IUPAC: &[u8] = b"RYKMSWBDHV";

pub fn rnd(g: &mut XorShift64, n: i32) -> i32 {
    ((g.next_u64() >> 1) % n as u64) as i32
}

pub fn idx(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    }
}

#[derive(Clone)]
pub struct Ev {
    pub pos: i32,
    pub ref_len: i32,
    pub alt: Vec<u8>,
}

pub struct Rd {
    pub name: String,
    pub flags: u16,
    pub start: i32,
    pub end: i32,
    pub mate_start: i32,
    pub tlen: i32,
    pub cigar: String,
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
}

pub struct Case {
    pub l: i32,
    pub raw: Vec<u8>,
    pub s: i32,
    pub e: i32,
    pub reads: Vec<Rd>,
}

pub fn normalize(evs: Vec<Ev>) -> Vec<Ev> {
    let mut sorted = evs;
    sorted.sort_by_key(|x| x.pos);
    let mut kept = Vec::new();
    let mut last_end = 0;
    for ev in sorted {
        if ev.pos > last_end {
            last_end = ev.pos + ev.ref_len.max(1) - 1;
            kept.push(ev);
        }
    }
    kept
}

pub fn apply(t: &[u8], evs: &[Ev]) -> Vec<u8> {
    let mut out = Vec::new();
    let (mut i, mut k) = (1i32, 0usize);
    while i <= t.len() as i32 {
        if k < evs.len() && evs[k].pos == i {
            let ev = &evs[k];
            k += 1;
            out.extend_from_slice(&ev.alt);
            i += ev.ref_len;
            continue;
        }
        out.push(t[i as usize - 1]);
        i += 1;
    }
    out
}

pub fn hap_index(evs: &[Ev], ref_pos: i32) -> i32 {
    let mut h = ref_pos - 1;
    for ev in evs {
        if ev.pos + ev.ref_len <= ref_pos {
            h += ev.alt.len() as i32 - ev.ref_len;
        }
    }
    h
}

pub fn gen_event(g: &mut XorShift64, t: &[u8], s: i32, e: i32) -> Ev {
    let l = t.len() as i32;
    let p = (s - 20 + rnd(g, e - s + 41)).min(l).max(1);
    let ty = rnd(g, 10);
    if ty < 5 {
        let alt = ACGT[(idx(t[p as usize - 1]) + 1 + rnd(g, 3) as usize) % 4];
        return Ev {
            pos: p,
            ref_len: 1,
            alt: vec![alt],
        };
    }
    if ty < 7 {
        return Ev {
            pos: p,
            ref_len: (1 + rnd(g, 20)).min(l - p + 1),
            alt: vec![],
        };
    }
    if ty == 7 {
        let n = 1 + rnd(g, 20);
        let alt = (0..n).map(|_| ACGT[rnd(g, 4) as usize]).collect();
        return Ev {
            pos: p,
            ref_len: 0,
            alt,
        };
    }
    if ty == 8 {
        let len = 11 + rnd(g, 30);
        let src = (p - len - rnd(g, 100)).max(1);
        let alt = t[(src - 1) as usize..(src - 1 + len).min(l) as usize].to_vec();
        return Ev {
            pos: p,
            ref_len: 0,
            alt,
        };
    }
    let unit = 1 + rnd(g, 4);
    let alt = t[(p - 1 - unit).max(0) as usize..(p - 1) as usize].to_vec();
    Ev {
        pos: p,
        ref_len: 0,
        alt,
    }
}

/// The twin of `genCase` in `scripts/oracle/hc-assembly-fixtures.jsh` (spec in its header).
pub fn gen_case(g: &mut XorShift64) -> Case {
    let fl = rnd(g, 20);
    let l = if fl == 0 {
        6 + rnd(g, 36)
    } else if fl < 5 {
        150 + rnd(g, 451)
    } else {
        1200 + rnd(g, 801)
    };
    let lu = l as usize;
    let mut raw: Vec<u8> = (0..lu).map(|_| ACGT[rnd(g, 4) as usize]).collect();
    if rnd(g, 3) == 0 {
        let n = 1 + rnd(g, 3);
        for _ in 0..n {
            let unit = 1 + rnd(g, 6);
            let total = 10 + rnd(g, 51);
            let u: Vec<u8> = (0..unit).map(|_| ACGT[rnd(g, 4) as usize]).collect();
            let p = rnd(g, l);
            let mut j = 0;
            while j < total && p + j < l {
                raw[(p + j) as usize] = u[(j % unit) as usize];
                j += 1;
            }
        }
    }
    if rnd(g, 6) == 0 {
        let len = 12 + rnd(g, 80);
        let src = rnd(g, l);
        let dst = src + len + rnd(g, 120);
        let mut j = 0;
        while j < len && src + j < l && dst + j < l {
            raw[(dst + j) as usize] = raw[(src + j) as usize];
            j += 1;
        }
    }
    if rnd(g, 8) == 0 {
        let len = 1 + rnd(g, 15);
        let p = rnd(g, l);
        let mut j = 0;
        while j < len && p + j < l {
            raw[(p + j) as usize] = b'N';
            j += 1;
        }
    }
    if rnd(g, 15) == 0 {
        let p = rnd(g, l);
        raw[p as usize] = IUPAC[rnd(g, 10) as usize];
    }
    if rnd(g, 10) == 0 {
        let p = rnd(g, l);
        let len = 1 + rnd(g, 50);
        let mut j = 0;
        while j < len && p + j < l {
            let b = &mut raw[(p + j) as usize];
            if b.is_ascii_uppercase() {
                *b += 32;
            }
            j += 1;
        }
    }
    let mut t = Vec::with_capacity(lu);
    for &r in &raw {
        let u = r.to_ascii_uppercase();
        t.push(if ACGT.contains(&u) {
            u
        } else {
            ACGT[rnd(g, 4) as usize]
        });
    }

    let span_len = 30 + rnd(g, 171);
    let w = rnd(g, 4);
    let s = if w == 0 {
        1 + rnd(g, 60)
    } else if w == 1 {
        l - span_len + 1 - rnd(g, 60)
    } else {
        1 + rnd(g, l)
    };
    let s = s.min(l).max(1);
    let e = l.min(s + span_len - 1);
    let ps = (s - 100).max(1);
    let pe = l.min(e + 100);

    let dense = rnd(g, 12) == 0;
    let mut sites = Vec::new();
    let mut alts: Vec<Vec<Ev>> = vec![vec![]];
    let mut haps: Vec<Vec<u8>> = vec![t.clone()];
    let mut n_alt = 0;
    if dense {
        let n_snp = 5 + rnd(g, 5);
        let spacing = 12 + rnd(g, 20);
        for j in 0..n_snp {
            let pos = s + j * spacing;
            if pos > l {
                break;
            }
            let alt = ACGT[(idx(t[pos as usize - 1]) + 1 + rnd(g, 3) as usize) % 4];
            sites.push(Ev {
                pos,
                ref_len: 1,
                alt: vec![alt],
            });
        }
    } else {
        n_alt = 1 + rnd(g, 3);
        for _ in 0..n_alt {
            let n_ev = 1 + rnd(g, 3);
            let mut evs: Vec<Ev> = (0..n_ev).map(|_| gen_event(g, &t, s, e)).collect();
            if rnd(g, 12) == 0 {
                let keep = 10 + rnd(g, 25);
                let other = 20 + rnd(g, 60);
                let at_end = rnd(g, 2) == 0;
                let from = if at_end { ps + other } else { ps + keep };
                let to = if at_end { pe - keep } else { pe - other };
                if to - from + 1 >= 30 {
                    evs.push(Ev {
                        pos: from,
                        ref_len: to - from + 1,
                        alt: vec![],
                    });
                }
            }
            let kept = normalize(evs);
            haps.push(apply(&t, &kept));
            alts.push(kept);
        }
    }

    let n_reads = 5 + rnd(g, 76);
    let mut reads = Vec::new();
    for r in 0..n_reads {
        let (evs, hap): (Vec<Ev>, Vec<u8>) = if dense {
            let evs: Vec<Ev> = sites.iter().filter(|_| rnd(g, 2) == 1).cloned().collect();
            let hap = apply(&t, &evs);
            (evs, hap)
        } else {
            let h = rnd(g, n_alt + 1) as usize;
            (alts[h].clone(), haps[h].clone())
        };
        let len = 50 + rnd(g, 101);
        let ref_start = (ps - len + 15 + rnd(g, pe - ps + len - 29)).min(l).max(1);
        let hs = hap_index(&evs, ref_start).min(hap.len() as i32 - 1).max(0);
        let n = len.min(hap.len() as i32 - hs);
        if n <= 0 {
            continue;
        }
        let nu = n as usize;
        let mut bases = hap[hs as usize..(hs + n) as usize].to_vec();
        let mut quals = vec![0u8; nu];
        for i in 0..nu {
            quals[i] = (20 + rnd(g, 21)) as u8;
            let x = rnd(g, 100);
            if x == 0 {
                bases[i] = ACGT[rnd(g, 4) as usize];
            } else if x == 1 {
                bases[i] = b'N';
            }
        }
        let lq = rnd(g, 6);
        if lq == 0 {
            let k = 1 + rnd(g, 20);
            for q in quals.iter_mut().skip((n - k).max(0) as usize) {
                *q = (2 + rnd(g, 8)) as u8;
            }
        } else if lq == 1 {
            let k = 1 + rnd(g, 20);
            for q in quals.iter_mut().take(k.min(n) as usize) {
                *q = (2 + rnd(g, 8)) as u8;
            }
        } else if lq == 2 {
            let p = rnd(g, n);
            let k = 1 + rnd(g, 10);
            for q in &mut quals[p as usize..n.min(p + k) as usize] {
                *q = (2 + rnd(g, 8)) as u8;
            }
        }
        if rnd(g, 40) == 0 {
            for q in quals.iter_mut() {
                *q = (2 + rnd(g, 8)) as u8;
            }
        }
        if rnd(g, 10) == 0 {
            let i = rnd(g, n) as usize;
            quals[i] = (9 + rnd(g, 2)) as u8;
        }
        let sc = rnd(g, 6);
        let (mut lclip, mut rclip) = (0, 0);
        if sc == 0 && n > 1 {
            lclip = 1 + rnd(g, 15.min(n - 1));
            if rnd(g, 2) == 0 {
                for b in bases.iter_mut().take(lclip as usize) {
                    *b = ACGT[rnd(g, 4) as usize];
                }
            }
        } else if sc == 1 && n > 1 {
            rclip = 1 + rnd(g, 15.min(n - 1));
            if rnd(g, 2) == 0 {
                for b in bases.iter_mut().skip((n - rclip) as usize) {
                    *b = ACGT[rnd(g, 4) as usize];
                }
            }
        }
        let m = n - lclip - rclip;
        let mut cigar = String::new();
        if lclip > 0 {
            cigar += &format!("{lclip}S");
        }
        cigar += &format!("{m}M");
        if rclip > 0 {
            cigar += &format!("{rclip}S");
        }
        let start = ref_start + lclip;
        let end = start + m - 1;
        let pr = rnd(g, 3);
        let rev = rnd(g, 2) == 1;
        let (flags, mate_start, tlen) = if pr == 0 {
            (if rev { 16 } else { 0 }, 0, 0)
        } else {
            let flags = 1 | 2 | if rev { 16 } else { 32 } | if rnd(g, 2) == 0 { 64 } else { 128 };
            if !rev {
                let ms = start + rnd(g, 200);
                (flags, ms, ms + 100 - start)
            } else {
                let ms = (start - rnd(g, 200)).max(1);
                (flags, ms, -(end - ms + 1))
            }
        };
        if start <= pe && end >= ps {
            reads.push(Rd {
                name: format!("r{r}"),
                flags,
                start,
                end,
                mate_start,
                tlen,
                cigar,
                bases,
                quals,
            });
        }
    }
    if rnd(g, 25) == 0 {
        let nj = 2 + rnd(g, 4);
        for j in 0..nj {
            let half = (25 + rnd(g, 40)) as usize;
            let x: Vec<u8> = (0..half).map(|_| ACGT[rnd(g, 4) as usize]).collect();
            let bases = [x.clone(), x].concat();
            let start = ps + rnd(g, pe - ps + 1);
            reads.push(Rd {
                name: format!("j{j}"),
                flags: 0,
                start,
                end: start + 2 * half as i32 - 1,
                mate_start: 0,
                tlen: 0,
                cigar: format!("{}M", 2 * half),
                bases,
                quals: vec![30; 2 * half],
            });
        }
    }
    reads.sort_by_key(|r| r.start);
    Case {
        l,
        raw,
        s,
        e,
        reads,
    }
}

pub fn header() -> sam::Header {
    let rg = Map::<ReadGroup>::builder()
        .insert(rg_tag::SAMPLE, "S")
        .build()
        .unwrap();
    sam::Header::builder().add_read_group("rg1", rg).build()
}

pub fn build_read(r: &Rd, contig: usize) -> HcRead {
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    let paired = r.flags & 1 != 0;
    HcRead {
        name: r.name.as_bytes().to_vec(),
        flags: r.flags,
        contig,
        start: r.start,
        end: r.end,
        cigar: parse_cigar(&r.cigar).unwrap(),
        bases: r.bases.clone(),
        quals: r.quals.clone(),
        mapq: 60,
        mate_contig: paired.then_some(contig),
        mate_start: paired.then_some(r.mate_start),
        template_len: r.tlen,
        data,
    }
}

/// Every case of the generator, in order.
pub fn gen_cases() -> Vec<Case> {
    let mut g = XorShift64::new(SEED);
    (0..N_CASES).map(|_| gen_case(&mut g)).collect()
}

/// The cases' contigs `t<i>` written as one FASTA (with its `.fai`) in a temporary directory,
/// opened through `rgatk_common::reference`.
pub fn write_fasta(cases: &[Case]) -> (tempfile::TempDir, rgatk_common::reference::Reference) {
    let dir = tempfile::tempdir().unwrap();
    let fasta = dir.path().join("asm.fa");
    {
        let mut fa = std::io::BufWriter::new(std::fs::File::create(&fasta).unwrap());
        let mut fai = std::fs::File::create(dir.path().join("asm.fa.fai")).unwrap();
        let mut offset = 0usize;
        for (i, c) in cases.iter().enumerate() {
            let head = format!(">t{i}\n");
            fa.write_all(head.as_bytes()).unwrap();
            offset += head.len();
            writeln!(fai, "t{i}\t{}\t{offset}\t60\t61", c.l).unwrap();
            for line in c.raw.chunks(60) {
                fa.write_all(line).unwrap();
                fa.write_all(b"\n").unwrap();
                offset += line.len() + 1;
            }
        }
    }
    let reference = rgatk_common::reference::open(&fasta).unwrap();
    (dir, reference)
}
