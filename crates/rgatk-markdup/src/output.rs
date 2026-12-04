//! The MarkDuplicates output: its format by file extension, as htsjdk chooses the writer, and
//! the sinks pass 2 writes record blocks to (BAM: the blocks as they are; CRAM: through
//! noodles' CRAM writer after `cram_encode::prepare`).
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

use noodles::sam::alignment::io::Write as _;
use noodles::{cram, fasta, sam};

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

/// Where pass 2 writes the output: the header, then record blocks in output order.
pub trait RecordSink: Send {
    /// Writes the output header; called once, before any record.
    fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError>;
    /// Writes one record: a BAM record block without its `block_size`.
    fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError>;
    /// Writes a buffer of records, each a BAM record block preceded by its `block_size`.
    fn write_blocks(&mut self, prefixed: &[u8]) -> Result<(), MarkDupError>;
    /// Writes what is pending and the end-of-file marker.
    fn finish(self: Box<Self>) -> Result<(), MarkDupError>;
}

/// A sink writing `format` to `file`. CRAM needs `reference` (the run checks the header's
/// `@SQ` lines against it first); its contigs are read through a repository of the sink's own.
pub fn create_sink(
    file: File,
    format: OutputFormat,
    reference: Option<&Reference>,
) -> Result<Box<dyn RecordSink>, MarkDupError> {
    match format {
        OutputFormat::Bam => Ok(Box::new(BamSink {
            writer: crate::bam_io::writer(file),
        })),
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
    writer: crate::bam_io::BamWriter,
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

    fn finish(self: Box<Self>) -> Result<(), MarkDupError> {
        crate::bam_io::finish(self.writer)?;
        Ok(())
    }
}

/// CRAM output through noodles' writer (CRAM 3.0; it adds `M5` to `@SQ` lines without one, the
/// documented header difference).
struct CramSink {
    writer: cram::io::Writer<BufWriter<File>>,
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

    fn finish(mut self: Box<Self>) -> Result<(), MarkDupError> {
        let header = self.header.take().unwrap_or_default();
        self.writer.try_finish(&header).map_err(cram_write_error)?;
        self.writer.get_mut().flush()?;
        Ok(())
    }
}
