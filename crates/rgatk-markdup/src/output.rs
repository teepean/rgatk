//! The MarkDuplicates output: its format by file extension, as htsjdk chooses the writer, and
//! the sinks pass 2 writes record blocks to (BAM: the blocks as they are; CRAM: through
//! noodles' CRAM writer after `cram_encode::prepare`).
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use noodles::sam::alignment::io::Write as _;
use noodles::{cram, fasta, sam};

use noodles::bgzf::io::writer::CompressionLevel;

use crate::companions::Md5Writer;
use crate::cram_encode::CramRecord;
use crate::error::MarkDupError;
use crate::reference::Reference;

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
}

/// A sink writing `format` to `file`. CRAM needs `reference` (the run checks the header's
/// `@SQ` lines against it first); its contigs are read through a repository of the sink's own.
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
                writer: crate::bam_io::writer(file, level),
            }))
        }
        OutputFormat::Cram => {
            let reference = reference.ok_or_else(|| MarkDupError::ReferenceRequired {
                what: "CRAM output".to_string(),
            })?;
            let repository = reference.new_repository()?;
            let writer = cram::io::writer::Builder::default()
                .set_reference_sequence_repository(repository.clone())
                .preserve_read_names(true)
                .build_from_writer(BufWriter::with_capacity(1 << 20, file));
            Ok(Box::new(CramSink {
                writer,
                repository,
                header: None,
                cached_reference: None,
                scratch: Vec::new(),
            }))
        }
    }
}

/// BAM output: record blocks written as they are (Phase 1's raw copy) through multithreaded
/// BGZF compression.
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

/// CRAM output through noodles' writer (CRAM 3.0; it adds `M5` to `@SQ` lines without one, the
/// documented header difference).
struct CramSink {
    writer: cram::io::Writer<BufWriter<OutputFile>>,
    /// The writer's repository (shared cache).
    repository: fasta::Repository,
    /// The output header, set by `write_header`.
    header: Option<sam::Header>,
    /// The reference of the last record written, whose contig the repository may hold.
    cached_reference: Option<i32>,
    scratch: Vec<u8>,
}

fn cram_write_error(e: std::io::Error) -> MarkDupError {
    MarkDupError::Cram(format!("writing the output: {e}"))
}

impl RecordSink for CramSink {
    fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError> {
        self.writer
            .write_alignment_header(header)
            .map_err(cram_write_error)?;
        // Adding the missing `M5`s loaded every contig without one: free them.
        self.repository.clear();
        self.header = Some(header.clone());
        Ok(())
    }

    fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError> {
        let mut scratch = std::mem::take(&mut self.scratch);
        scratch.clear();
        scratch.extend_from_slice(block);
        let header = self
            .header
            .as_ref()
            .ok_or_else(|| MarkDupError::Cram("record written before the header".to_string()))?;
        crate::cram_encode::prepare(&mut scratch, header)?;
        // fasta::Repository keeps every contig it loads until cleared. Records are coordinate
        // sorted: drop the cached contigs when the reference changes, so about one is held at a
        // time. noodles reads the contig while converting a record and, for the slice MD5, when
        // a container on one reference is flushed, which happens right after adding one of its
        // records (io/writer.rs:272-293), so the contig is still cached then.
        let reference = i32::from_le_bytes(scratch[0..4].try_into().unwrap());
        if self.cached_reference != Some(reference) {
            self.repository.clear();
            self.cached_reference = Some(reference);
        }
        let record = CramRecord::new(&scratch)
            .ok_or_else(|| MarkDupError::Cram("malformed BAM record for CRAM output".into()))?;
        self.writer
            .write_alignment_record(header, &record)
            .map_err(|e| {
                let name = String::from_utf8_lossy(crate::record::read_name(record.as_bam()));
                MarkDupError::Cram(format!("writing read {name}: {e}"))
            })?;
        self.scratch = scratch;
        Ok(())
    }

    fn write_blocks(&mut self, mut prefixed: &[u8]) -> Result<(), MarkDupError> {
        while !prefixed.is_empty() {
            let (len, rest) = prefixed
                .split_first_chunk::<4>()
                .ok_or_else(|| MarkDupError::Bam("truncated record block size".to_string()))?;
            let len = u32::from_le_bytes(*len) as usize;
            let (block, rest) = rest
                .split_at_checked(len)
                .ok_or_else(|| MarkDupError::Bam("truncated record block".to_string()))?;
            self.write_block(block)?;
            prefixed = rest;
        }
        Ok(())
    }

    fn finish(mut self: Box<Self>) -> Result<Option<String>, MarkDupError> {
        let header = self.header.take().unwrap_or_default();
        self.writer.try_finish(&header).map_err(cram_write_error)?;
        let file = self
            .writer
            .into_inner()
            .into_inner()
            .map_err(|e| cram_write_error(e.into_error()))?;
        Ok(file.finish())
    }
}
