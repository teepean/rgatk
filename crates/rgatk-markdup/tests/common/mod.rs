//! Helpers shared by rgatk-markdup's integration tests.
#![allow(dead_code)]
use std::io::Write as _;
use std::path::Path;

use noodles::{bam, bgzf, sam};

/// Length of the reads `large_record` makes.
const LEN: u32 = 100;

/// Record `i` of a large synthetic input, as a BAM record block without `block_size`: a
/// single-end, mapped 100 bp read named `r<i>` on reference 0 at 0-based position 100 + i / 4,
/// forward for even `i` and reverse for odd (so each position has two duplicates per strand),
/// MAPQ 60, `100M`, a repeating ACGT-like sequence and qualities 30.
pub fn large_record(i: u32, b: &mut Vec<u8>) {
    large_record_named(i, b, true);
}

/// `large_record`, without a read name (`*`) unless `named`.
pub fn large_record_named(i: u32, b: &mut Vec<u8>, named: bool) {
    let seq: Vec<u8> = (0..LEN / 2)
        .map(|i| [0x12, 0x48, 0x84, 0x21][i as usize % 4])
        .collect();
    let name = if named {
        format!("r{i}")
    } else {
        "*".to_string()
    };
    let flag: u16 = if i.is_multiple_of(2) { 0 } else { 16 };
    b.clear();
    b.extend_from_slice(&0i32.to_le_bytes()); // ref id
    b.extend_from_slice(&(100 + (i / 4) as i32).to_le_bytes()); // pos
    b.push(name.len() as u8 + 1);
    b.push(60); // mapq
    b.extend_from_slice(&4680u16.to_le_bytes()); // bin
    b.extend_from_slice(&1u16.to_le_bytes()); // n_cigar_op
    b.extend_from_slice(&flag.to_le_bytes());
    b.extend_from_slice(&LEN.to_le_bytes()); // l_seq
    b.extend_from_slice(&(-1i32).to_le_bytes());
    b.extend_from_slice(&(-1i32).to_le_bytes());
    b.extend_from_slice(&0i32.to_le_bytes());
    b.extend_from_slice(name.as_bytes());
    b.push(0);
    b.extend_from_slice(&(LEN << 4).to_le_bytes()); // 100M
    b.extend_from_slice(&seq);
    b.extend(std::iter::repeat_n(30u8, LEN as usize));
}

/// The header `write_large_bam` uses: one 100 Mb `chr1`.
pub const LARGE_HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000000\n";

/// A header whose `chr1` is the test reference's (tests/fixtures/markdup/ref.fa), for CRAM.
pub const REF_HEADER: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000\n";

/// Writes a coordinate-sorted, single-end BAM of `n` mapped 100 bp reads (BGZF level 1, so the
/// test writes it quickly). Copied from crates/rgatk/tests/cli.rs.
pub fn write_large_bam(path: &Path, n: u32) {
    write_large_bam_with(path, n, LARGE_HEADER);
}

/// `write_large_bam` with the header `header_text` (its first `@SQ` holds the reads).
pub fn write_large_bam_with(path: &Path, n: u32, header_text: &str) {
    let header: sam::Header = header_text.parse().unwrap();
    let inner = bgzf::io::writer::Builder::default()
        .set_compression_level(bgzf::io::writer::CompressionLevel::FAST)
        .build_from_writer(std::fs::File::create(path).unwrap());
    let mut w = bam::io::Writer::from(inner);
    w.write_header(&header).unwrap();
    let mut b = Vec::new();
    for i in 0..n {
        large_record(i, &mut b);
        let inner = w.get_mut();
        inner.write_all(&(b.len() as u32).to_le_bytes()).unwrap();
        inner.write_all(&b).unwrap();
    }
    w.into_inner().finish().unwrap();
}
