//! The MarkDuplicates input: format detection by file magic and a stream of BAM record blocks,
//! from a BAM (its own bytes) or a CRAM (each record decoded and BAM-encoded as htsjdk reads it,
//! `cram_decode`).
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Condvar, Mutex, OnceLock, PoisonError};

use noodles::{bgzf, cram, fasta, sam};

use crate::cancel::CancelFlag;
use crate::cram_decode::encode_as_htsjdk_bam;
use crate::error::MarkDupError;
use crate::par::{ordered_iter, OrderedIter};
use crate::reference::Reference;
use crate::threads::Threads;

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

/// Opens `path` as `format` (from `detect_input_format`), reading with `threads` threads: BGZF
/// decompression for BAM, container decoding for CRAM (`ordered_iter`, polling `cancel`). CRAM
/// needs `reference` (`ReferenceRequired` otherwise); the `@SQ M5` check is the caller's
/// (`Reference::verify_header_md5s`). No CRAM container is decoded before the first record is
/// asked for, at any thread count, so a header the reference does not match is refused before
/// any decoding against it.
pub fn open_input(
    path: &Path,
    format: InputFormat,
    reference: Option<&Reference>,
    threads: Threads,
    cancel: &CancelFlag,
) -> Result<OpenedInput, MarkDupError> {
    let file = File::open(path).map_err(open_error(path))?;
    match format {
        InputFormat::Bam => {
            let mut reader = crate::bam_io::reader(file, threads);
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
            let shared = Arc::new(header.clone());
            let containers = Containers {
                path: path.to_path_buf(),
                reader,
                header: Arc::clone(&shared),
                reference: reference.clone(),
                current: None,
                last_large: None,
                done: false,
            };
            let decode_path = path.to_path_buf();
            let decoded = ordered_iter(threads, cancel.clone(), containers, move |pending| {
                let run = pending.run();
                run.load(&shared);
                decode_container(&decode_path, &shared, &pending.container, &run.repository)
            });
            Ok(OpenedInput {
                header,
                blocks: Box::new(CramBlocks {
                    decoded,
                    current: Vec::new(),
                    at: 0,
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

/// A CRAM's records: its containers decoded in order, each to `block_size`-prefixed BAM
/// records encoded as htsjdk reads them (`decode_container`), handed out one at a time.
struct CramBlocks {
    decoded: OrderedIter<Vec<u8>>,
    /// The records of the current container, and where the next one starts.
    current: Vec<u8>,
    at: usize,
}

impl RecordBlocks for CramBlocks {
    fn next_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, MarkDupError> {
        while self.at >= self.current.len() {
            match self.decoded.next() {
                None => return Ok(false),
                Some(decoded) => {
                    self.current = decoded?;
                    self.at = 0;
                }
            }
        }
        let rest = &self.current[self.at..];
        let len = u32::from_le_bytes(rest[..4].try_into().unwrap()) as usize;
        buf.clear();
        buf.extend_from_slice(&rest[4..4 + len]);
        self.at += 4 + len;
        Ok(true)
    }
}

/// A CRAM's containers in file order, each with the run it belongs to (`Pending`).
///
/// fasta::Repository keeps every contig it loads until cleared, and a coordinate-sorted CRAM has
/// runs of containers on one contig: the containers of a run share one repository, and a
/// container on another reference (or on several) starts a new run with a new one, so a run's
/// contig is dropped once its containers are decoded. noodles keeps the container's reference
/// private, so it is peeked from the stream (only memory and speed depend on it).
///
/// A run's contig is loaded by the first worker to decode one of its containers (`Run::load`).
/// Loading holds two copies of the contig (`fasta::Repository::get` clones what the adapter
/// read), so with the previous contig still held by containers being decoded side by side it
/// would be three (750 MB for hs37d5's chr1 and chr2 instead of 480 MB, measured). So a run on a
/// large contig (`WAIT_FROM`) first waits for every container of the last run on a large contig
/// to be decoded, and so does a container on several references. Workers take containers in
/// file order and a container never waits for a later one, so the wait ends; it stalls the
/// decoding for about one container's time, only where a large contig follows a large one
/// (24 times in hs37d5), not at the many small contigs.
struct Containers {
    path: PathBuf,
    reader: cram::io::Reader<BufReader<File>>,
    header: Arc<sam::Header>,
    reference: Reference,
    /// The run of the last container read, when it is on one reference (-1: unplaced reads).
    current: Option<Arc<Run>>,
    /// The containers of the last run on a large contig.
    last_large: Option<Arc<InFlight>>,
    done: bool,
}

/// Contigs of at least this many bases count as large for `Containers` (hs37d5's smallest
/// chromosome, chr21, has 48 million; its many unplaced contigs under a million).
const WAIT_FROM: u64 = 8 << 20;

/// Containers decoded with one repository: a run of containers on one reference, or a single
/// container on several references or on one that could not be peeked.
struct Run {
    /// The reference (-1: unplaced reads), when the run is on one.
    reference: Option<i32>,
    repository: fasta::Repository,
    /// Set once the contig is loaded (after the wait for `previous`).
    loaded: OnceLock<()>,
    /// The run's containers not yet decoded.
    in_flight: Arc<InFlight>,
    /// The containers to wait for before loading (`Containers`).
    previous: Option<Arc<InFlight>>,
}

impl Run {
    /// Waits for the `previous` containers to be decoded, then loads the contig, once; the run's
    /// other containers wait for that.
    fn load(&self, header: &sam::Header) {
        self.loaded.get_or_init(|| {
            if let Some(previous) = &self.previous {
                previous.wait_none();
            }
            preload(&self.repository, header, self.reference);
        });
    }
}

/// How many containers of a run are not yet decoded.
#[derive(Default)]
struct InFlight {
    count: Mutex<usize>,
    none: Condvar,
}

impl InFlight {
    fn lock(&self) -> std::sync::MutexGuard<'_, usize> {
        self.count.lock().unwrap_or_else(PoisonError::into_inner)
    }

    fn add(&self) {
        *self.lock() += 1;
    }

    fn done(&self) {
        let mut count = self.lock();
        *count -= 1;
        if *count == 0 {
            self.none.notify_all();
        }
    }

    fn wait_none(&self) {
        let mut count = self.lock();
        while *count > 0 {
            count = self
                .none
                .wait(count)
                .unwrap_or_else(PoisonError::into_inner);
        }
    }
}

/// A container to decode and its run. Dropped (decoded, or never decoded because the decoding
/// stopped), it lets go of the run's repository, then counts as decoded.
struct Pending {
    container: cram::io::reader::Container,
    /// Always set until dropped.
    run: Option<Arc<Run>>,
}

impl Pending {
    fn run(&self) -> &Run {
        self.run.as_ref().expect("set until dropped")
    }
}

impl Drop for Pending {
    fn drop(&mut self) {
        if let Some(run) = self.run.take() {
            let in_flight = Arc::clone(&run.in_flight);
            drop(run);
            in_flight.done();
        }
    }
}

impl Containers {
    /// The `@SQ LN` of reference `id` (0 for -1 or an id not in the header).
    fn contig_length(&self, id: i32) -> u64 {
        usize::try_from(id)
            .ok()
            .and_then(|id| self.header.reference_sequences().get_index(id))
            .map_or(0, |(_, sq)| sq.length().get() as u64)
    }

    fn read(&mut self) -> Result<Option<Pending>, MarkDupError> {
        let reference = peek_container_reference(self.reader.get_mut()).filter(|&id| id >= -1);
        let run = match (&self.current, reference) {
            (Some(run), Some(id)) if run.reference == Some(id) => Arc::clone(run),
            _ => {
                self.current = None;
                // Unknown or several references: may load large contigs.
                let large = reference.is_none_or(|id| self.contig_length(id) >= WAIT_FROM);
                let run = Arc::new(Run {
                    reference,
                    repository: self.reference.new_repository()?,
                    loaded: OnceLock::new(),
                    in_flight: Arc::default(),
                    previous: if large { self.last_large.clone() } else { None },
                });
                if reference.is_some() {
                    if large {
                        self.last_large = Some(Arc::clone(&run.in_flight));
                    }
                    self.current = Some(Arc::clone(&run));
                }
                run
            }
        };
        let mut container = cram::io::reader::Container::default();
        if self
            .reader
            .read_container(&mut container)
            .map_err(cram_error(&self.path))?
            == 0
        {
            return Ok(None);
        }
        run.in_flight.add();
        Ok(Some(Pending {
            container,
            run: Some(run),
        }))
    }
}

impl Iterator for Containers {
    type Item = Result<Pending, MarkDupError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let read = self.read();
        if !matches!(read, Ok(Some(_))) {
            self.done = true;
            self.current = None;
            self.last_large = None;
        }
        read.transpose()
    }
}

/// Loads the contig of reference sequence `id` (of `header`) into `repository`, when there is
/// one. A failure is left for the decoding to meet and report.
pub(crate) fn preload(repository: &fasta::Repository, header: &sam::Header, id: Option<i32>) {
    let name = id
        .and_then(|id| usize::try_from(id).ok())
        .and_then(|id| header.reference_sequences().get_index(id))
        .map(|(name, _)| name);
    if let Some(name) = name {
        let _ = repository.get(name);
    }
}

/// The records of `container` as htsjdk reads them (`encode_as_htsjdk_bam`), each a BAM record
/// preceded by its `block_size`. Runs as `allocator::per_container` work: the buffers noodles
/// grows for a slice's records (and `out`) are rebuilt for every container.
fn decode_container(
    path: &Path,
    header: &sam::Header,
    container: &cram::io::reader::Container,
    repository: &fasta::Repository,
) -> Result<Vec<u8>, MarkDupError> {
    crate::allocator::per_container(|| {
        decode_container_records(path, header, container, repository)
    })
}

fn decode_container_records(
    path: &Path,
    header: &sam::Header,
    container: &cram::io::reader::Container,
    repository: &fasta::Repository,
) -> Result<Vec<u8>, MarkDupError> {
    let err = cram_error(path);
    let compression_header = container.compression_header().map_err(&err)?;
    let mut out = Vec::new();
    let mut block = Vec::new();
    for slice in container.slices() {
        let slice = slice.map_err(&err)?;
        let (core, external) = slice.decode_blocks().map_err(&err)?;
        let records = slice
            .records(
                repository.clone(),
                header,
                &compression_header,
                &core,
                &external,
            )
            .map_err(&err)?;
        for record in records.iter() {
            encode_as_htsjdk_bam(header, &record, &mut block)?;
            let len = u32::try_from(block.len())
                .map_err(|_| MarkDupError::Cram("record too large for BAM".to_string()))?;
            out.extend_from_slice(&len.to_le_bytes());
            out.extend_from_slice(&block);
        }
    }
    Ok(out)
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
