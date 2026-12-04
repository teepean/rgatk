//! Byte-level record comparison: every record's decompressed BAM block (`block_size` followed by
//! the record bytes) must be identical. Streams both files, so it works on multi-GB BAMs.

use anyhow::{bail, Context, Result};
use std::fs::File;
use std::io::{self, BufReader, Read};
use std::path::Path;

/// Maximum number of differing records described in `diffs`.
const MAX_DIFFS: usize = 50;

#[derive(Debug, Default)]
pub struct RawDiff {
    pub records_compared: u64,
    /// The first 50 differences, one line each.
    pub diffs: Vec<String>,
    /// Total number of differing records (including a count mismatch as one).
    pub diff_count: u64,
}

impl RawDiff {
    pub fn is_empty(&self) -> bool {
        self.diff_count == 0
    }
}

type BgzfReader = noodles::bgzf::io::Reader<BufReader<File>>;

fn read_u32(r: &mut impl Read) -> io::Result<u32> {
    let mut b = [0u8; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

/// Opens a BAM and skips its header (magic, text, reference dictionary).
fn open(p: &Path) -> Result<BgzfReader> {
    let f = File::open(p).with_context(|| format!("opening {}", p.display()))?;
    let mut r = noodles::bgzf::io::Reader::new(BufReader::with_capacity(1 << 20, f));
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic)?;
    if &magic != b"BAM\x01" {
        bail!("{}: not a BAM file", p.display());
    }
    let l_text = read_u32(&mut r)? as u64;
    io::copy(&mut (&mut r).take(l_text), &mut io::sink())?;
    let n_ref = read_u32(&mut r)?;
    for _ in 0..n_ref {
        let l_name = read_u32(&mut r)? as u64;
        io::copy(&mut (&mut r).take(l_name + 4), &mut io::sink())?;
    }
    Ok(r)
}

/// Reads the next record block into `buf` (block_size included); false at EOF.
fn next_block(r: &mut BgzfReader, buf: &mut Vec<u8>) -> Result<bool> {
    let mut b = [0u8; 4];
    let mut got = 0;
    while got < 4 {
        let n = r.read(&mut b[got..])?;
        if n == 0 {
            if got == 0 {
                return Ok(false);
            }
            bail!("truncated record length");
        }
        got += n;
    }
    let n = u32::from_le_bytes(b) as usize;
    buf.clear();
    buf.extend_from_slice(&b);
    buf.resize(4 + n, 0);
    r.read_exact(&mut buf[4..])?;
    Ok(true)
}

fn read_name(block: &[u8]) -> String {
    let l = block.get(12).copied().unwrap_or(0) as usize;
    block
        .get(36..36 + l.saturating_sub(1))
        .map(|n| String::from_utf8_lossy(n).into_owned())
        .unwrap_or_else(|| "?".into())
}

/// Compares every record's raw bytes, in file order.
pub fn diff_raw_records(expected: &Path, actual: &Path) -> Result<RawDiff> {
    let (mut re, mut ra) = (open(expected)?, open(actual)?);
    let (mut x, mut y) = (Vec::new(), Vec::new());
    let mut out = RawDiff::default();
    let mut idx = 0u64;
    loop {
        let (ge, ga) = (next_block(&mut re, &mut x)?, next_block(&mut ra, &mut y)?);
        match (ge, ga) {
            (false, false) => break,
            (true, true) => {
                if x != y {
                    out.diff_count += 1;
                    if out.diffs.len() < MAX_DIFFS {
                        let off = x
                            .iter()
                            .zip(&y)
                            .position(|(p, q)| p != q)
                            .unwrap_or(x.len().min(y.len()));
                        out.diffs.push(format!(
                            "record {idx} ({}) bytes differ at offset {off} of {}/{} (expected {:02x?}, actual {:02x?})",
                            read_name(&x),
                            x.len(),
                            y.len(),
                            x.get(off..(off + 8).min(x.len())),
                            y.get(off..(off + 8).min(y.len()))
                        ));
                    }
                }
                out.records_compared += 1;
            }
            (e, _) => {
                out.diff_count += 1;
                out.diffs.push(format!(
                    "record count mismatch at record {idx}: {} has more records",
                    if e { "expected" } else { "actual" }
                ));
                break;
            }
        }
        idx += 1;
    }
    Ok(out)
}
