//! The MarkDuplicates input: format detection by file magic and a stream of BAM record blocks,
//! from a BAM (its own bytes) or a CRAM (each record decoded and BAM-encoded as htsjdk reads it,
//! `cram_decode`).
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use noodles::{bgzf, cram, fasta, sam};

use crate::cram_decode::encode_as_htsjdk_bam;
use crate::error::MarkDupError;
use crate::reference::Reference;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum InputFormat {
    Bam,
    Cram,
}

/// gzip magic, deflate method and FEXTRA flag: how every BGZF block starts (SAM spec 4.1).
const BGZF_BLOCK_START: [u8; 4] = [0x1f, 0x8b, 0x08, 0x04];
/// gzip magic.
const GZIP_MAGIC: [u8; 2] = [0x1f, 0x8b];
/// BAM magic, the first decompressed bytes of a BAM file.
const BAM_MAGIC: [u8; 4] = *b"BAM\x01";
/// CRAM magic; the next byte is the major version (CRAM spec 6, file definition).
const CRAM_MAGIC: [u8; 4] = *b"CRAM";

fn open_error(path: &Path) -> impl FnOnce(io::Error) -> MarkDupError {
    let path = path.to_path_buf();
    move |source| MarkDupError::PathIo {
        action: "cannot open input",
        path,
        source,
    }
}

/// Reads up to `n` bytes (fewer at end of file); a stream that cannot be decoded (a broken BGZF
/// block) reads as what was read so far.
fn read_prefix(r: &mut dyn Read, n: usize, path: &Path) -> Result<Vec<u8>, MarkDupError> {
    let mut buf = vec![0u8; n];
    let mut got = 0;
    while got < n {
        match r.read(&mut buf[got..]) {
            Ok(0) => break,
            Ok(k) => got += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e)
                if matches!(
                    e.kind(),
                    io::ErrorKind::InvalidData | io::ErrorKind::UnexpectedEof
                ) =>
            {
                break
            }
            Err(source) => {
                return Err(MarkDupError::PathIo {
                    action: "cannot read input",
                    path: path.to_path_buf(),
                    source,
                })
            }
        }
    }
    buf.truncate(got);
    Ok(buf)
}

/// The input's format by magic, not extension: a BGZF stream whose payload starts with `BAM\1`
/// is BAM, `CRAM` with major version 3 is CRAM. Anything else is `UnsupportedInput`, naming what
/// it looks like: `"CRAM 2.x"` (or another CRAM version), `"gzip"` (gzip or BGZF that is not
/// BAM, e.g. compressed SAM), `"SAM"` (text starting with a header line), else `"unknown"`
/// (including an empty file).
pub fn detect_input_format(path: &Path) -> Result<InputFormat, MarkDupError> {
    let unsupported = |detected| MarkDupError::UnsupportedInput {
        path: path.to_path_buf(),
        detected,
    };
    let start = read_prefix(&mut File::open(path).map_err(open_error(path))?, 5, path)?;
    if start.starts_with(&CRAM_MAGIC) {
        return match start.get(4) {
            Some(3) => Ok(InputFormat::Cram),
            Some(1) => Err(unsupported("CRAM 1.x")),
            Some(2) => Err(unsupported("CRAM 2.x")),
            Some(4) => Err(unsupported("CRAM 4.x")),
            _ => Err(unsupported("CRAM of an unknown version")),
        };
    }
    if start.starts_with(&BGZF_BLOCK_START) {
        let mut payload = bgzf::io::Reader::new(File::open(path).map_err(open_error(path))?);
        if read_prefix(&mut payload, 4, path)? == BAM_MAGIC {
            return Ok(InputFormat::Bam);
        }
    }
    if start.starts_with(&GZIP_MAGIC) {
        return Err(unsupported("gzip"));
    }
    // SAM header lines start with `@` and a two-letter record type (SAM spec 1.3).
    if start.len() >= 3
        && start[0] == b'@'
        && start[1].is_ascii_alphabetic()
        && start[2].is_ascii_alphabetic()
    {
        return Err(unsupported("SAM"));
    }
    Err(unsupported("unknown"))
}

/// A source of BAM record blocks (one record each, without `block_size`), in file order.
pub trait RecordBlocks: Send {
    /// Replaces `buf` with the next record; false at the end of the input, and on every call
    /// after that.
    fn next_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, MarkDupError>;
}

/// An opened input: its header and its records.
pub struct OpenedInput {
    pub header: sam::Header,
    pub blocks: Box<dyn RecordBlocks>,
}

/// Opens `path` as `format` (from `detect_input_format`). CRAM needs `reference`
/// (`ReferenceRequired` otherwise); the `@SQ M5` check is the caller's
/// (`Reference::verify_header_md5s`).
pub fn open_input(
    path: &Path,
    format: InputFormat,
    reference: Option<&Reference>,
) -> Result<OpenedInput, MarkDupError> {
    let file = File::open(path).map_err(open_error(path))?;
    match format {
        InputFormat::Bam => {
            let mut reader = crate::bam_io::reader(file);
            let header = reader.read_header()?;
            Ok(OpenedInput {
                header,
                blocks: Box::new(BamBlocks { reader }),
            })
        }
        InputFormat::Cram => {
            let reference = reference.ok_or_else(|| reference_required(path))?;
            let mut reader = cram::io::Reader::new(BufReader::with_capacity(1 << 20, file));
            let header = reader.read_header().map_err(cram_error(path))?;
            Ok(OpenedInput {
                header: header.clone(),
                blocks: Box::new(CramBlocks {
                    path: path.to_path_buf(),
                    reader,
                    header,
                    container: cram::io::reader::Container::default(),
                    repository: reference.repository(),
                    cached_reference: None,
                    records: VecDeque::new(),
                    spare: Vec::new(),
                    done: false,
                }),
            })
        }
    }
}

/// `ReferenceRequired` for CRAM input at `path`.
pub fn reference_required(path: &Path) -> MarkDupError {
    MarkDupError::ReferenceRequired {
        what: format!("CRAM input {}", path.display()),
    }
}

fn cram_error(path: &Path) -> impl Fn(io::Error) -> MarkDupError + '_ {
    move |e| MarkDupError::Cram(format!("{}: {e}", path.display()))
}

/// A BAM's record blocks: its decompressed bytes.
struct BamBlocks {
    reader: crate::bam_io::BamReader,
}

impl RecordBlocks for BamBlocks {
    fn next_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
        read_block(self.reader.get_mut(), buf)
    }
}

/// A CRAM's records, decoded one container at a time and BAM-encoded as htsjdk reads them.
struct CramBlocks {
    path: PathBuf,
    reader: cram::io::Reader<BufReader<File>>,
    header: sam::Header,
    container: cram::io::reader::Container,
    repository: fasta::Repository,
    /// The reference of the containers whose contig the repository may hold (single-reference
    /// containers only).
    cached_reference: Option<i32>,
    /// Encoded records of the current container not yet handed out.
    records: VecDeque<Vec<u8>>,
    /// Buffers handed back by `next_block`, reused for the next container.
    spare: Vec<Vec<u8>>,
    /// The end of the file was reached: `next_block` keeps returning false.
    done: bool,
}

impl CramBlocks {
    /// Decodes the next container into `records`; false at the end of the file.
    fn decode_container(&mut self) -> Result<bool, MarkDupError> {
        let err = cram_error(&self.path);
        // fasta::Repository keeps every contig it loads until cleared. A coordinate-sorted CRAM
        // has runs of containers on one contig: keep it while they last, and drop it (and
        // whatever a multi-reference container loaded) before decoding a container on another
        // reference, so about one contig is held at a time. noodles keeps the container's
        // reference private, so it is peeked from the stream (only memory and speed depend on
        // it).
        let reference = peek_container_reference(self.reader.get_mut()).filter(|&id| id >= 0);
        if reference.is_none() || reference != self.cached_reference {
            self.repository.clear();
        }
        self.cached_reference = reference;
        if self
            .reader
            .read_container(&mut self.container)
            .map_err(&err)?
            == 0
        {
            return Ok(false);
        }

        let compression_header = self.container.compression_header().map_err(&err)?;
        for slice in self.container.slices() {
            let slice = slice.map_err(&err)?;
            let (core, external) = slice.decode_blocks().map_err(&err)?;
            let records = slice
                .records(
                    self.repository.clone(),
                    &self.header,
                    &compression_header,
                    &core,
                    &external,
                )
                .map_err(&err)?;
            for record in records.iter() {
                let mut block = self.spare.pop().unwrap_or_default();
                encode_as_htsjdk_bam(&self.header, &record, &mut block)?;
                self.records.push_back(block);
            }
        }
        Ok(true)
    }
}

impl RecordBlocks for CramBlocks {
    fn next_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
        loop {
            if let Some(block) = self.records.pop_front() {
                let used = std::mem::replace(buf, block);
                self.spare.push(used);
                return Ok(true);
            }
            if self.done {
                return Ok(false);
            }
            if !self.decode_container()? {
                self.done = true;
                return Ok(false);
            }
        }
    }
}

/// The reference sequence id of the CRAM 3.x container starting at the reader's position (-1:
/// unmapped reads, -2: several references; CRAM spec 3.1, section 7 "Container header
/// structure": `int32` length, then the `itf8` reference sequence id), when the buffered bytes
/// hold it; None otherwise.
fn peek_container_reference(reader: &mut impl BufRead) -> Option<i32> {
    let buf = reader.fill_buf().ok()?;
    itf8(buf.get(4..)?).map(|(v, _)| v)
}

/// An `itf8` integer (CRAM spec 3.1, section 2.3) from the start of `src`, and its length in
/// bytes.
pub(crate) fn itf8(src: &[u8]) -> Option<(i32, usize)> {
    let first = *src.first()?;
    let b0 = u32::from(first);
    let byte = |i: usize| src.get(i).map(|&b| u32::from(b));
    let len = (first.leading_ones() as usize + 1).min(5);
    let v = match first.leading_ones() {
        0 => b0,
        1 => (b0 & 0x3f) << 8 | byte(1)?,
        2 => (b0 & 0x1f) << 16 | byte(1)? << 8 | byte(2)?,
        3 => (b0 & 0x0f) << 24 | byte(1)? << 16 | byte(2)? << 8 | byte(3)?,
        _ => {
            (b0 & 0x0f) << 28 | byte(1)? << 20 | byte(2)? << 12 | byte(3)? << 4 | (byte(4)? & 0x0f)
        }
    };
    Some((v as i32, len))
}

/// Largest record block accepted (256 MiB): bounds the allocation for a corrupt `block_size`.
const MAX_BLOCK_SIZE: usize = 256 << 20;

/// Reads one record block (without `block_size`) into `buf`; false at end of file.
fn read_block(r: &mut impl Read, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
    let mut len = [0u8; 4];
    let mut got = 0;
    while got < len.len() {
        match r.read(&mut len[got..]) {
            Ok(0) if got == 0 => return Ok(false),
            Ok(0) => return Err(MarkDupError::Bam("truncated BAM record".to_string())),
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e.into()),
        }
    }
    let block_size = u32::from_le_bytes(len) as usize;
    if block_size > MAX_BLOCK_SIZE {
        return Err(MarkDupError::Bam(format!(
            "BAM record block of {block_size} bytes exceeds the {MAX_BLOCK_SIZE}-byte limit (corrupt input?)"
        )));
    }
    buf.resize(block_size, 0);
    r.read_exact(buf).map_err(|e| match e.kind() {
        io::ErrorKind::UnexpectedEof => MarkDupError::Bam("truncated BAM record".to_string()),
        _ => e.into(),
    })?;
    Ok(true)
}

/// Start of the auxiliary data in a record block, if the fixed fields fit in it (which makes
/// every `bam::RecordRef` accessor in bounds).
pub fn data_offset(block: &[u8]) -> Option<usize> {
    if block.len() < 32 {
        return None;
    }
    let l_read_name = usize::from(block[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([block[12], block[13]]));
    let l_seq = u32::from_le_bytes(block[16..20].try_into().ok()?) as usize;
    let off = 32usize
        .checked_add(l_read_name)?
        .checked_add(n_cigar_op.checked_mul(4)?)?
        .checked_add(l_seq.div_ceil(2))?
        .checked_add(l_seq)?;
    (off <= block.len()).then_some(off)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oversized_block_is_rejected_before_allocating() {
        let mut buf = Vec::new();
        let src = (MAX_BLOCK_SIZE as u32 + 1).to_le_bytes();
        let err = read_block(&mut &src[..], &mut buf).unwrap_err();
        assert!(err.to_string().contains("exceeds"), "{err}");
        assert!(buf.capacity() < 1024);
        assert!(!read_block(&mut &b""[..], &mut buf).unwrap());
        assert!(read_block(&mut &b"\x01\0"[..], &mut buf).is_err());
    }

    #[test]
    fn data_offset_bounds() {
        let mut b = vec![0u8; 34];
        b[8] = 2; // name "*\0"
        assert_eq!(data_offset(&b), Some(34));
        b[16] = 3; // l_seq 3 needs 2 + 3 more bytes
        assert_eq!(data_offset(&b), None);
        b.extend_from_slice(&[0; 5]);
        assert_eq!(data_offset(&b), Some(39));
        assert_eq!(data_offset(&[0; 31]), None);
    }

    #[test]
    fn itf8_values() {
        assert_eq!(itf8(&[0x05]), Some((5, 1)));
        assert_eq!(itf8(&[0x81, 0x00]), Some((256, 2)));
        assert_eq!(itf8(&[0xc1, 0x00, 0x00]), Some((1 << 16, 3)));
        assert_eq!(itf8(&[0xe1, 0x00, 0x00, 0x00]), Some((1 << 24, 4)));
        assert_eq!(itf8(&[0xff, 0xff, 0xff, 0xff, 0x0f]), Some((-1, 5)));
        assert_eq!(itf8(&[0xff, 0xff, 0xff, 0xff, 0x0e]), Some((-2, 5)));
        assert_eq!(itf8(&[0x81]), None);
        let mut header: &[u8] = &[9, 0, 0, 0, 0x02, 0x00];
        assert_eq!(peek_container_reference(&mut header), Some(2));
    }

    #[test]
    fn formats_by_magic() {
        let dir = tempfile::tempdir().unwrap();
        let write = |name: &str, bytes: &[u8]| {
            let p = dir.path().join(name);
            std::fs::write(&p, bytes).unwrap();
            p
        };
        let detect = |p: &Path| match detect_input_format(p) {
            Ok(f) => format!("{f:?}"),
            Err(MarkDupError::UnsupportedInput { detected, .. }) => detected.to_string(),
            Err(e) => panic!("{e}"),
        };
        assert_eq!(detect(&write("a", b"CRAM\x03\x00rest")), "Cram");
        assert_eq!(detect(&write("b", b"CRAM\x02\x01")), "CRAM 2.x");
        assert_eq!(detect(&write("c", b"@HD\tVN:1.6\n")), "SAM");
        assert_eq!(detect(&write("d", b"")), "unknown");
        assert_eq!(detect(&write("e", b"\x1f\x8b\x08\x00junk")), "gzip");
        assert_eq!(detect(&write("f", b"r1\t0\tchr1")), "unknown");
    }
}
