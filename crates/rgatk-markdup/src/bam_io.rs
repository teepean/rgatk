//! BGZF-backed BAM readers and writers with a thread pool for (de)compression.
//!
//! htsjdk reads and writes BGZF on the calling thread (with an asynchronous read-ahead); here
//! inflation and deflation run on worker threads. Only the container bytes depend on this: the
//! decompressed stream, and so every record, is the same.
use std::fs::File;
use std::io::{self, BufReader, Write};
use std::num::NonZero;

use noodles::bam;
use noodles::bgzf;
use noodles::bgzf::io::writer::CompressionLevel;

/// Worker threads for BGZF compression or decompression: the available parallelism, capped.
fn worker_count(cap: usize) -> NonZero<usize> {
    let n = std::thread::available_parallelism().map_or(1, NonZero::get);
    NonZero::new(n.clamp(1, cap)).expect("clamped to at least 1")
}

pub type BamReader = bam::io::Reader<bgzf::io::MultithreadedReader<BufReader<File>>>;
pub type BamWriter<W = File> = bam::io::Writer<bgzf::io::MultithreadedWriter<W>>;

/// A BAM reader over `file` with multithreaded BGZF decompression.
pub fn reader(file: File) -> BamReader {
    let inner = BufReader::with_capacity(1 << 20, file);
    bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
        worker_count(4),
        inner,
    ))
}

/// A BAM writer to `file` with multithreaded BGZF compression at `level` (noodles' default, 6,
/// when None).
pub fn writer<W>(file: W, level: Option<CompressionLevel>) -> BamWriter<W>
where
    W: Write + Send + 'static,
{
    let inner = bgzf::io::multithreaded_writer::Builder::default()
        .set_compression_level(level.unwrap_or_default())
        .set_worker_count(worker_count(8))
        .build_from_writer(file);
    bam::io::Writer::from(inner)
}

/// Writes the remaining blocks and the BGZF EOF marker, reporting any write error; returns the
/// file.
pub fn finish<W>(writer: BamWriter<W>) -> io::Result<W>
where
    W: Write + Send + 'static,
{
    writer.into_inner().finish()
}
