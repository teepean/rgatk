//! The files `CREATE_INDEX` and `CREATE_MD5_FILE` write beside the output: where they go
//! (htsjdk's names, except the CRAM index), building the index from the finished output, and the
//! MD5 of the output's bytes as they are written.
//!
//! `run` writes both to temporary files beside their targets and moves them into place with the
//! output and the metrics, so a failed run leaves none of them.
use std::collections::BTreeMap;
use std::ffi::OsString;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Write};
use std::path::{Path, PathBuf};

use md5::{Digest, Md5};
use noodles::core::Position;
use noodles::sam::alignment::Record as _;
use noodles::{bam, cram};

use crate::bam_io::BgzfReader;
use crate::cancel::{CancelCheck, CancelFlag};
use crate::error::MarkDupError;
use crate::output::OutputFormat;
use crate::reference::Reference;
use crate::threads::Threads;

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = OsString::from(path.as_os_str());
    s.push(suffix);
    PathBuf::from(s)
}

/// Where `CREATE_INDEX` puts the index of `output`.
///
/// BAM: port of htsjdk/src/main/java/htsjdk/samtools/BAMFileWriter.java:111-115
/// (`createBamIndex`: a name ending in `.bam`, case-sensitive, loses it; then `.bai` is
/// appended). CRAM: `<output>.crai`, a CRAM index. htsjdk writes a BAI over the CRAM named
/// `<output>.bai` instead (htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:650-660),
/// which only htsjdk reads; samtools and noodles need the `.crai` (a documented difference).
pub fn index_path(output: &Path, format: OutputFormat) -> PathBuf {
    match format {
        OutputFormat::Bam => {
            let name = output.file_name().map(|n| n.to_string_lossy());
            match name.as_deref() {
                // `Path::extension` does not see one in a name that is only `.bam`.
                Some(".bam") => output.with_file_name(".bai"),
                Some(n) if n.ends_with(".bam") => output.with_extension("bai"),
                _ => with_suffix(output, ".bai"),
            }
        }
        OutputFormat::Cram => with_suffix(output, ".crai"),
    }
}

/// Where `CREATE_MD5_FILE` puts the MD5 of `output`, BAM or CRAM: `<output>.md5`. Port of
/// htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:295 (BAM) and :671 (CRAM)
/// (`IOUtil.addExtension(outputPath, ".md5")`).
pub fn md5_path(output: &Path) -> PathBuf {
    with_suffix(output, ".md5")
}

/// Hashes every byte written through it with MD5. Port of
/// htsjdk/src/main/java/htsjdk/samtools/util/Md5CalculatingOutputStream.java (the digest as 32
/// lowercase hex digits, zero-padded, `makeHash` :99-111; the `.md5` file holds just those
/// digits, no newline, `close` :113-122).
pub struct Md5Writer<W: Write> {
    inner: W,
    hasher: Md5,
}

impl<W: Write> Md5Writer<W> {
    pub fn new(inner: W) -> Md5Writer<W> {
        Md5Writer {
            inner,
            hasher: Md5::new(),
        }
    }

    /// The inner writer and the MD5 of everything written, as 32 lowercase hex digits.
    pub fn finish(self) -> (W, String) {
        let hex = self
            .hasher
            .finalize()
            .iter()
            .map(|b| format!("{b:02x}"))
            .collect();
        (self.inner, hex)
    }
}

impl<W: Write> Write for Md5Writer<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.hasher.update(&buf[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

thread_local! {
    /// Called when `write_index` starts on this thread (`set_index_start_hook`).
    static INDEX_START_HOOK: std::cell::RefCell<Option<Box<dyn Fn()>>> =
        const { std::cell::RefCell::new(None) };
}

/// Test support: `hook` runs at the start of every `write_index` on the calling thread (`run`
/// indexes on the thread that called it), e.g. to cancel a run exactly when indexing starts.
/// None removes it.
#[doc(hidden)]
pub fn set_index_start_hook(hook: Option<Box<dyn Fn()>>) {
    INDEX_START_HOOK.with(|h| *h.borrow_mut() = hook);
}

/// Builds the index of the finished `output` and writes it to `dst`: a BAI for BAM
/// (`bam_index`, decompressing with `threads` threads), a CRAI for CRAM (`cram_index`; it
/// decodes the records of multi-reference slices with `reference`). Both read the whole output
/// again and poll `cancel` (`Interrupted`, nothing written to `dst`).
pub fn write_index(
    output: &Path,
    format: OutputFormat,
    reference: Option<&Reference>,
    dst: &Path,
    threads: Threads,
    cancel: &CancelFlag,
) -> Result<(), MarkDupError> {
    INDEX_START_HOOK.with(|h| {
        if let Some(hook) = h.borrow().as_ref() {
            hook();
        }
    });
    let write_error = |e: io::Error| MarkDupError::PathIo {
        action: "cannot write the index",
        path: dst.to_path_buf(),
        source: e,
    };
    match format {
        OutputFormat::Bam => match bam_index(output, threads, cancel)? {
            bam::index::Index::Bai(index) => bam::bai::fs::write(dst, &index).map_err(write_error),
            // The indexer switches to CSI for a reference sequence longer than 2^29 - 1, which
            // a BAI cannot index.
            bam::index::Index::Csi(_) => Err(MarkDupError::Bam(format!(
                "cannot index {}: a reference sequence is longer than a BAI can index (2^29 - 1)",
                output.display()
            ))),
        },
        OutputFormat::Cram => {
            let reference = reference.ok_or_else(|| MarkDupError::ReferenceRequired {
                what: "indexing CRAM output".to_string(),
            })?;
            let index = cram_index(output, reference, cancel)?;
            cram::crai::fs::write(dst, &index).map_err(write_error)
        }
    }
}

/// The BAI (or, for a reference sequence longer than 2^29 - 1, CSI) of a coordinate-sorted BAM
/// file. Port of noodles-bam 0.100 `fs::index` (src/fs/index.rs:32-114, `index_inner`), polling
/// `cancel` every `cancel::CHECK_INTERVAL` records. The file is decompressed with `threads`
/// threads (`bam_io::BgzfReader`); the virtual positions, and so the index, are the same for any
/// count.
fn bam_index(
    path: &Path,
    threads: Threads,
    cancel: &CancelFlag,
) -> Result<bam::index::Index, MarkDupError> {
    let err = |e: io::Error| MarkDupError::PathIo {
        action: "cannot index",
        path: path.to_path_buf(),
        source: e,
    };
    let file = File::open(path).map_err(err)?;
    let mut reader = bam::io::Reader::from(BgzfReader::new(
        BufReader::with_capacity(1 << 20, file),
        threads,
    ));
    let header = reader.read_header().map_err(err)?;
    let max_length = header
        .reference_sequences()
        .values()
        .map(|rs| rs.length().get())
        .max()
        .unwrap_or(1);
    let max_position = Position::new(max_length).unwrap_or(Position::MIN);
    let mut indexer = bam::index::Indexer::builder()
        .set_max_position_hint(max_position)
        .build()
        .map_err(|e| MarkDupError::Bam(format!("indexing {}: {e}", path.display())))?;
    let mut record = bam::Record::default();
    let mut start = reader.get_ref().virtual_position();
    let mut count = 0u64;
    loop {
        cancel.check_every(count)?;
        count += 1;
        if reader.read_record(&mut record).map_err(err)? == 0 {
            break;
        }
        let end = reader.get_ref().virtual_position();
        let context = match (
            record.reference_sequence_id().transpose().map_err(err)?,
            record.alignment_start().transpose().map_err(err)?,
            record.alignment_end().transpose().map_err(err)?,
        ) {
            (Some(id), Some(s), Some(e)) => Some((id, s, e, !record.flags().is_unmapped())),
            _ => None,
        };
        indexer
            .add_record(context, (start..end).into())
            .map_err(|e| MarkDupError::Bam(format!("indexing {}: {e}", path.display())))?;
        start = end;
    }
    Ok(indexer.build(header.reference_sequences().len()))
}

/// The CRAI of a CRAM file: one entry per slice, and per reference sequence of a
/// multi-reference slice (CRAM spec 3.1, section 12 "Indexing"). Port of noodles-cram 0.104
/// `fs::index` (src/fs/index.rs), which decodes multi-reference slices with an empty reference
/// repository and so panics on any mapped record in one (noodles' CRAM writer makes such slices
/// whenever a container holds records of several references); here they are decoded with
/// `reference`. noodles keeps the slice header and the container's reference context type
/// private, so the context is read from the container header bytes (`peek_container_context`),
/// and a container on one reference gives each of its slices the container's interval (noodles'
/// writer puts one slice in a container). A container whose context cannot be read that way is
/// decoded like a multi-reference one. Polls `cancel` once per container.
fn cram_index(
    path: &Path,
    reference: &Reference,
    cancel: &CancelFlag,
) -> Result<cram::crai::Index, MarkDupError> {
    let err = |e: io::Error| MarkDupError::Cram(format!("indexing {}: {e}", path.display()));
    let file = File::open(path).map_err(|e| MarkDupError::PathIo {
        action: "cannot open",
        path: path.to_path_buf(),
        source: e,
    })?;
    let mut reader = cram::io::Reader::new(BufReader::new(file));
    let header = reader.read_header().map_err(err)?;
    let repository = reference.new_repository()?;
    let mut index = Vec::new();
    let mut container = cram::io::reader::Container::default();
    loop {
        cancel.check()?;
        let offset = reader.position().map_err(err)?;
        let peeked = peek_container_context(reader.get_mut());
        let length = reader.read_container(&mut container).map_err(err)?;
        if length == 0 {
            break;
        }
        let landmarks = container.header().landmarks().to_vec();
        let slice_span = |i: usize| -> (u64, u64) {
            let end = landmarks.get(i + 1).copied().unwrap_or(length);
            (landmarks[i] as u64, (end - landmarks[i]) as u64)
        };
        let one_context = match peeked {
            _ if container.header().reference_sequence_context().is_many() => None,
            Some((-1, _, _)) => Some((None, None, 0)),
            Some((id, start, span)) => match (
                usize::try_from(id),
                usize::try_from(start).ok().and_then(Position::new),
                usize::try_from(span),
            ) {
                (Ok(id), Some(start), Ok(span)) => Some((Some(id), Some(start), span)),
                _ => None,
            },
            None => None,
        };
        if let Some((id, start, span)) = one_context {
            for i in 0..landmarks.len() {
                let (landmark, slice_length) = slice_span(i);
                index.push(cram::crai::Record::new(
                    id,
                    start,
                    span,
                    offset,
                    landmark,
                    slice_length,
                ));
            }
            continue;
        }
        let compression_header = container.compression_header().map_err(err)?;
        for (i, slice) in container.slices().enumerate() {
            let slice = slice.map_err(err)?;
            let (core, external) = slice.decode_blocks().map_err(err)?;
            let records = slice
                .records(
                    repository.clone(),
                    &header,
                    &compression_header,
                    &core,
                    &external,
                )
                .map_err(err)?;
            // Reference sequence (None: unplaced) -> the slice's (first start, last end) on it.
            let mut ranges: BTreeMap<Option<usize>, Option<(Position, Position)>> = BTreeMap::new();
            for record in records.iter() {
                let id = record
                    .reference_sequence_id(&header)
                    .transpose()
                    .map_err(err)?;
                let range = ranges.entry(id).or_default();
                let start = record.alignment_start().transpose().map_err(err)?;
                let (Some(_), Some(start)) = (id, start) else {
                    continue;
                };
                let end = record
                    .alignment_end()
                    .transpose()
                    .map_err(err)?
                    .unwrap_or(start)
                    .max(start);
                *range = Some(match *range {
                    Some((s, e)) => (s.min(start), e.max(end)),
                    None => (start, end),
                });
            }
            let (landmark, slice_length) = slice_span(i);
            for (id, range) in ranges {
                let (start, span) = match (id, range) {
                    (Some(_), Some((s, e))) => (Some(s), usize::from(e) - usize::from(s) + 1),
                    _ => (None, 0),
                };
                index.push(cram::crai::Record::new(
                    id,
                    start,
                    span,
                    offset,
                    landmark,
                    slice_length,
                ));
            }
        }
        // The repository caches whole contigs: hold none between containers.
        repository.clear();
    }
    Ok(index)
}

/// The reference context of the CRAM 3.x container header starting at the reader's position, when
/// the buffered bytes hold it: (reference sequence id, alignment start, alignment span), the id
/// -1 for unplaced reads and -2 for several references (CRAM spec 3.1, section 7 "Container
/// header structure": `int32` length, then three `itf8`).
fn peek_container_context(reader: &mut impl BufRead) -> Option<(i32, i32, i32)> {
    let buf = reader.fill_buf().ok()?;
    let mut at = 4;
    let mut next = || {
        let (v, n) = crate::input::itf8(buf.get(at..)?)?;
        at += n;
        Some(v)
    };
    Some((next()?, next()?, next()?))
}
