//! The MarkDuplicates output: its format by file extension, as htsjdk chooses the writer, and
//! the sinks pass 2 writes record blocks to (BAM: the blocks as they are; CRAM: through
//! noodles' CRAM writer after `cram_encode::prepare`).
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::{Arc, OnceLock};

use noodles::bgzf::io::writer::CompressionLevel;
use noodles::sam::alignment::io::Write as _;
use noodles::{cram, fasta, sam};

use crate::cancel::CancelFlag;
use crate::companions::Md5Writer;
use crate::cram_encode::CramRecord;
use crate::error::MarkDupError;
use crate::par::{ordered_push, OrderedPush};
use crate::reference::Reference;
use crate::threads::Threads;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputFormat {
    Bam,
    Cram,
}

/// The output format by the file name's extension. Port of
/// htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:491-497 (`makeWriter`: CRAM if
/// the name ends in `.cram`) and :436-446 (`makeSAMOrBAMWriter`: SAM for `.sam`, BAM for anything
/// else), with htsjdk/src/main/java/htsjdk/samtools/SamReader.java:91-93
/// (`hasValidFileExtension`, a case-sensitive suffix). rgatk does not write SAM (`Unsupported`).
pub fn output_format(path: &Path) -> Result<OutputFormat, MarkDupError> {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if name.ends_with(".cram") {
        Ok(OutputFormat::Cram)
    } else if name.ends_with(".sam") {
        Err(MarkDupError::Unsupported(format!(
            "{}: SAM output is not supported; the output must be BAM or CRAM (.cram)",
            path.display()
        )))
    } else {
        Ok(OutputFormat::Bam)
    }
}

/// The file a sink writes: plain, or with every byte hashed for `CREATE_MD5_FILE`
/// (`OutputFile::with_md5`).
pub struct OutputFile(FileInner);

enum FileInner {
    Plain(File),
    Hashed(Md5Writer<File>),
}

impl OutputFile {
    /// Bytes written to `file` are hashed; the sink's `finish` returns their MD5.
    pub fn with_md5(file: File) -> OutputFile {
        OutputFile(FileInner::Hashed(Md5Writer::new(file)))
    }

    /// The MD5 of the bytes written (32 lowercase hex digits), if they were hashed.
    fn finish(self) -> Option<String> {
        match self.0 {
            FileInner::Plain(_) => None,
            FileInner::Hashed(w) => Some(w.finish().1),
        }
    }
}

impl From<File> for OutputFile {
    fn from(file: File) -> OutputFile {
        OutputFile(FileInner::Plain(file))
    }
}

impl Write for OutputFile {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match &mut self.0 {
            FileInner::Plain(f) => f.write(buf),
            FileInner::Hashed(w) => w.write(buf),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        match &mut self.0 {
            FileInner::Plain(f) => f.flush(),
            FileInner::Hashed(w) => w.flush(),
        }
    }
}

/// Where pass 2 writes the output: the header, then record blocks in output order.
pub trait RecordSink: Send {
    /// Writes the output header; called once, before any record.
    fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError>;
    /// Writes one record: a BAM record block without its `block_size`.
    fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError>;
    /// Writes a buffer of records, each a BAM record block preceded by its `block_size`.
    fn write_blocks(&mut self, prefixed: &[u8]) -> Result<(), MarkDupError>;
    /// Writes what is pending and the end-of-file marker. Returns the MD5 of every byte written
    /// (32 lowercase hex digits) when the file was `OutputFile::with_md5`.
    fn finish(self: Box<Self>) -> Result<Option<String>, MarkDupError>;
    /// The writer of the records stops with `error` (the output is discarded): returns the error
    /// to report, which is that of an earlier record if the sink found one it has not reported
    /// yet (CRAM output encodes batches of records on other threads), else `error`. So the error
    /// reported does not depend on the thread count.
    fn abandon(self: Box<Self>, error: MarkDupError) -> MarkDupError {
        error
    }
}

/// A sink writing `format` to `file` with `threads` threads (BGZF compression, CRAM container
/// encoding; `cancel` is polled while CRAM batches are encoded). CRAM needs `reference` (the run
/// checks the header's `@SQ` lines against it first); its contigs are read through repositories
/// of the sink's own.
///
/// `compression_level` (`COMPRESSION_LEVEL`, 0 to 9) is the BGZF level of BAM output; None is
/// noodles' default, 6 (rgatk's default, not GATK's 2). CRAM output ignores it, as htsjdk does:
/// MarkDuplicates' writer factory takes the level set by `COMPRESSION_LEVEL` and hands it only to
/// BAM writers (htsjdk/src/main/java/htsjdk/samtools/SAMFileWriterFactory.java:59, :296; the CRAM
/// writer, :672-678, gets none), and CRAM blocks use
/// htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMEncodingStrategy.java:48
/// (`Defaults.COMPRESSION_LEVEL`).
pub fn create_sink(
    file: impl Into<OutputFile>,
    format: OutputFormat,
    reference: Option<&Reference>,
    compression_level: Option<u8>,
    threads: Threads,
    cancel: &CancelFlag,
) -> Result<Box<dyn RecordSink>, MarkDupError> {
    let file = file.into();
    match format {
        OutputFormat::Bam => {
            let level = compression_level
                .map(|n| {
                    CompressionLevel::new(n).ok_or_else(|| {
                        MarkDupError::Unsupported(format!(
                            "compression level {n}: the level must be 0 to 9"
                        ))
                    })
                })
                .transpose()?;
            Ok(Box::new(BamSink {
                writer: crate::bam_io::writer(file, threads, level),
            }))
        }
        OutputFormat::Cram => {
            let reference = reference.ok_or_else(|| MarkDupError::ReferenceRequired {
                what: "CRAM output".to_string(),
            })?;
            Ok(Box::new(CramSink {
                reference: reference.clone(),
                threads,
                cancel: cancel.clone(),
                state: CramState::Open(CramOut {
                    file: BufWriter::with_capacity(1 << 20, file),
                    counter: 0,
                }),
                batch: Vec::new(),
                batch_records: 0,
                batch_capacity: 0,
                current: None,
            }))
        }
    }
}

/// BAM output: record blocks written as they are (Phase 1's raw copy) through BGZF compression.
struct BamSink {
    writer: crate::bam_io::BamWriter<OutputFile>,
}

impl RecordSink for BamSink {
    fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError> {
        self.writer.write_header(header)?;
        Ok(())
    }

    fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError> {
        let block_size = u32::try_from(block.len())
            .map_err(|_| MarkDupError::Bam("record too large for BAM".to_string()))?;
        let w = self.writer.get_mut();
        w.write_all(&block_size.to_le_bytes())?;
        w.write_all(block)?;
        Ok(())
    }

    fn write_blocks(&mut self, prefixed: &[u8]) -> Result<(), MarkDupError> {
        self.writer.get_mut().write_all(prefixed)?;
        Ok(())
    }

    fn finish(self: Box<Self>) -> Result<Option<String>, MarkDupError> {
        Ok(crate::bam_io::finish(self.writer)?.finish())
    }
}

/// Records per CRAM container: noodles' writer puts one slice of 10,240 records (its default
/// preset, `Preset::records_per_slice`) in each container (`DEFAULT_SLICES_PER_CONTAINER`, 1)
/// and starts a new container only when one is full.
pub const RECORDS_PER_CONTAINER: usize = 10_240;

/// CRAM output through noodles' writer (CRAM 3.0; it adds `M5` to `@SQ` lines without one, the
/// documented header difference).
///
/// noodles encodes a container on the calling thread when it is full. Here records are batched
/// into containers' worth (`RECORDS_PER_CONTAINER`) and each batch is encoded by a writer of its
/// own (same settings) on `ordered_push`'s workers, into a buffer that holds exactly the
/// container noodles' one writer would have made of those records, numbered from 0; the
/// containers are written in order with their record counters moved to their place in the file
/// (`cram_container::set_record_counters`). So the records are those of one writer for any thread
/// count, one thread included (where the same batches are encoded on the calling thread).
struct CramSink {
    reference: Reference,
    threads: Threads,
    cancel: CancelFlag,
    state: CramState,
    /// The records of the batch being filled, each preceded by its `block_size`.
    batch: Vec<u8>,
    batch_records: usize,
    /// The largest batch so far, in bytes: a new batch's buffer is allocated with this capacity
    /// rather than grown from empty for every batch (see `allocator`: on macOS the blocks freed
    /// by such growth stayed resident; 173 MB peak RSS instead of 66 MB at one thread for
    /// 600,000 150-base reads, BAM to CRAM).
    batch_capacity: usize,
    /// The reference of the current run of batches (-1: unplaced reads), its repository and
    /// whether its contig was loaded (see `input::Containers`: a run of batches on one contig
    /// shares a repository; a batch starting on another reference starts a new one).
    current: Option<(i32, ContigRun)>,
}

/// A repository and whether its run's contig has been loaded into it (by the first worker that
/// needs it, while the others wait).
#[derive(Clone)]
struct ContigRun {
    repository: fasta::Repository,
    loaded: Arc<OnceLock<()>>,
}

enum CramState {
    /// Before the header.
    Open(CramOut),
    /// After the header: batches are encoded and written in order.
    Writing {
        batches: OrderedPush<Batch, Result<Vec<u8>, MarkDupError>, CramOut>,
    },
    /// After an error (or `finish`).
    Failed,
}

/// The output file and the record counter of the next container.
struct CramOut {
    file: BufWriter<OutputFile>,
    counter: u64,
}

/// Up to `RECORDS_PER_CONTAINER` records, each preceded by its `block_size`, and the repository
/// to encode them with.
struct Batch {
    records: Vec<u8>,
    /// The reference of the first record.
    reference_id: i32,
    run: ContigRun,
}

fn cram_write_error(e: std::io::Error) -> MarkDupError {
    MarkDupError::Cram(format!("writing the output: {e}"))
}

/// noodles' writer with rgatk's settings (read names kept), over `inner`.
fn cram_writer<W: Write>(repository: fasta::Repository, inner: W) -> cram::io::Writer<W> {
    cram::io::writer::Builder::default()
        .set_reference_sequence_repository(repository)
        .preserve_read_names(true)
        .build_from_writer(inner)
}

/// The EOF container noodles ends a CRAM file with: what finishing a writer that wrote nothing
/// gives.
fn eof_container() -> Result<Vec<u8>, MarkDupError> {
    let mut writer = cram::io::Writer::new(Vec::new());
    writer
        .try_finish(&sam::Header::default())
        .map_err(cram_write_error)?;
    Ok(writer.into_inner())
}

/// Splits a buffer of `block_size`-prefixed records into the records.
fn prefixed_records(mut prefixed: &[u8]) -> impl Iterator<Item = Result<&[u8], MarkDupError>> {
    std::iter::from_fn(move || {
        if prefixed.is_empty() {
            return None;
        }
        let Some((len, rest)) = prefixed.split_first_chunk::<4>() else {
            prefixed = &[];
            return Some(Err(MarkDupError::Bam(
                "truncated record block size".to_string(),
            )));
        };
        let len = u32::from_le_bytes(*len) as usize;
        let Some((block, rest)) = rest.split_at_checked(len) else {
            prefixed = &[];
            return Some(Err(MarkDupError::Bam("truncated record block".to_string())));
        };
        prefixed = rest;
        Some(Ok(block))
    })
}

/// The contig of the last record asked for: a batch's records are mostly on one.
struct Contig {
    repository: fasta::Repository,
    last: Option<(i32, Arc<fasta::record::Sequence>)>,
}

impl Contig {
    fn new(repository: fasta::Repository) -> Self {
        Contig {
            repository,
            last: None,
        }
    }

    /// The bases of the contig a BAM record block is on: None when it is on none, or on one the
    /// header or the FASTA lacks (which the encoding then reports).
    fn of(&mut self, block: &[u8], header: &sam::Header) -> Result<Option<&[u8]>, MarkDupError> {
        let Some(id) = block
            .first_chunk::<4>()
            .map(|b| i32::from_le_bytes(*b))
            .filter(|&id| id >= 0)
        else {
            return Ok(None);
        };
        if self.last.as_ref().is_none_or(|(last, _)| *last != id) {
            self.last = match header.reference_sequences().get_index(id as usize) {
                Some((name, _)) => self
                    .repository
                    .get(name)
                    .transpose()
                    .map_err(cram_write_error)?
                    .map(|sequence| (id, sequence)),
                None => None,
            };
        }
        Ok(self
            .last
            .as_ref()
            .map(|(_, sequence)| (**sequence).as_ref()))
    }
}

/// Encodes a batch as noodles' writer encodes those records as one container (after
/// `cram_encode::prepare`), with the record counter starting at 0, without the EOF container.
fn encode_batch(header: &sam::Header, eof: &[u8], batch: Batch) -> Result<Vec<u8>, MarkDupError> {
    batch.run.loaded.get_or_init(|| {
        crate::input::preload(&batch.run.repository, header, Some(batch.reference_id));
    });
    let mut contig = Contig::new(batch.run.repository.clone());
    let mut writer = cram_writer(batch.run.repository, Vec::new());
    let mut scratch = Vec::new();
    for block in prefixed_records(&batch.records) {
        scratch.clear();
        scratch.extend_from_slice(block?);
        let bases = contig.of(&scratch, header)?;
        crate::cram_encode::prepare(&mut scratch, header, bases)?;
        let record = CramRecord::new(&scratch)
            .ok_or_else(|| MarkDupError::Cram("malformed BAM record for CRAM output".into()))?;
        writer
            .write_alignment_record(header, &record)
            .map_err(|e| {
                let name = String::from_utf8_lossy(crate::record::read_name(record.as_bam()));
                MarkDupError::Cram(format!("writing read {name}: {e}"))
            })?;
    }
    writer.try_finish(header).map_err(cram_write_error)?;
    let mut buf = writer.into_inner();
    if !buf.ends_with(eof) {
        return Err(MarkDupError::Cram(
            "writing the output: no EOF container after a batch".to_string(),
        ));
    }
    buf.truncate(buf.len() - eof.len());
    Ok(buf)
}

/// Writes an encoded container at the end of the output, numbering its records from there.
fn write_container(
    out: &mut CramOut,
    encoded: Result<Vec<u8>, MarkDupError>,
) -> Result<(), MarkDupError> {
    let mut container = encoded?;
    out.counter = crate::cram_container::set_record_counters(&mut container, out.counter)
        .map_err(cram_write_error)?;
    out.file.write_all(&container).map_err(cram_write_error)
}

impl CramSink {
    /// Hands the batch being filled to the encoders.
    fn dispatch(&mut self) -> Result<(), MarkDupError> {
        if self.batch_records == 0 {
            return Ok(());
        }
        self.batch_capacity = self.batch_capacity.max(self.batch.len());
        let records = std::mem::take(&mut self.batch);
        self.batch_records = 0;
        // The first record's reference: bytes 4..8 (after its block_size). A record too short to
        // hold one is refused by `cram_encode::prepare` when the batch is encoded.
        let reference_id = records
            .get(4..8)
            .map_or(-1, |b| i32::from_le_bytes(b.try_into().unwrap()));
        let run = match &self.current {
            Some((id, run)) if *id == reference_id && reference_id >= -1 => run.clone(),
            _ => {
                let run = ContigRun {
                    repository: self.reference.new_repository()?,
                    loaded: Arc::new(OnceLock::new()),
                };
                self.current = (reference_id >= -1).then(|| (reference_id, run.clone()));
                run
            }
        };
        let CramState::Writing { batches, .. } = &mut self.state else {
            return Err(MarkDupError::Cram(
                "record written before the header".to_string(),
            ));
        };
        let pushed = batches.push(Batch {
            records,
            reference_id,
            run,
        });
        if pushed.is_err() {
            self.state = CramState::Failed;
        }
        pushed
    }

    fn add(&mut self, block: &[u8]) -> Result<(), MarkDupError> {
        if !matches!(self.state, CramState::Writing { .. }) {
            return Err(MarkDupError::Cram(
                "record written before the header".to_string(),
            ));
        }
        let block_size = u32::try_from(block.len())
            .map_err(|_| MarkDupError::Bam("record too large for BAM".to_string()))?;
        if self.batch.capacity() == 0 {
            self.batch.reserve_exact(self.batch_capacity);
        }
        self.batch.extend_from_slice(&block_size.to_le_bytes());
        self.batch.extend_from_slice(block);
        self.batch_records += 1;
        if self.batch_records == RECORDS_PER_CONTAINER {
            self.dispatch()?;
        }
        Ok(())
    }
}

impl RecordSink for CramSink {
    fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError> {
        let CramState::Open(mut out) = std::mem::replace(&mut self.state, CramState::Failed) else {
            return Err(MarkDupError::Cram("header written twice".to_string()));
        };
        // The missing `M5`s are added first, streamed (`Reference::add_missing_md5s`), so the
        // writer loads no contig for them; it only meets (and fails on) an `@SQ` without `M5`
        // whose contig is not in the FASTA, with a repository of its own.
        let mut with_md5s = header.clone();
        self.reference.add_missing_md5s(&mut with_md5s)?;
        let repository = self.reference.new_repository()?;
        cram_writer(repository, &mut out.file)
            .write_alignment_header(&with_md5s)
            .map_err(cram_write_error)?;
        let header = header.clone();
        let eof = eof_container()?;
        let batches = ordered_push(
            self.threads,
            self.cancel.clone(),
            out,
            move |batch| encode_batch(&header, &eof, batch),
            write_container,
        );
        self.state = CramState::Writing { batches };
        Ok(())
    }

    fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError> {
        self.add(block)
    }

    fn write_blocks(&mut self, prefixed: &[u8]) -> Result<(), MarkDupError> {
        for block in prefixed_records(prefixed) {
            self.add(block?)?;
        }
        Ok(())
    }

    fn finish(mut self: Box<Self>) -> Result<Option<String>, MarkDupError> {
        self.dispatch()?;
        let mut file = match std::mem::replace(&mut self.state, CramState::Failed) {
            CramState::Open(out) => out.file,
            CramState::Writing { batches } => batches.finish()?.file,
            CramState::Failed => {
                return Err(MarkDupError::Cram(
                    "writing the output: the writer already failed".to_string(),
                ))
            }
        };
        file.write_all(&eof_container()?)
            .map_err(cram_write_error)?;
        let file = file
            .into_inner()
            .map_err(|e| cram_write_error(e.into_error()))?;
        Ok(file.finish())
    }

    fn abandon(mut self: Box<Self>, error: MarkDupError) -> MarkDupError {
        match std::mem::replace(&mut self.state, CramState::Failed) {
            CramState::Writing { batches, .. } => batches.abandon(error),
            CramState::Open(_) | CramState::Failed => error,
        }
    }
}
