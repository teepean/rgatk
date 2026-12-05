//! BGZF-backed BAM readers and writers, with `--RGATK_THREADS` threads for (de)compression.
//!
//! htsjdk reads and writes BGZF on the calling thread (with an asynchronous read-ahead). Here
//! one thread does the same; more threads inflate or deflate blocks on that many workers. Only
//! the work's placement depends on it: noodles' single-threaded and multithreaded writers cut
//! the stream into the same blocks and compress each the same way, so the bytes written are the
//! same, and the decompressed stream read is the same.
use std::fs::File;
use std::io::{self, BufReader, Read, Write};

use noodles::bam;
use noodles::bgzf;
use noodles::bgzf::io::writer::CompressionLevel;

use crate::threads::Threads;

/// A BGZF reader: noodles' plain reader for one thread, the multithreaded one otherwise.
pub enum BgzfReader<R> {
    Single(bgzf::io::Reader<R>),
    Multi(bgzf::io::MultithreadedReader<R>),
}

impl<R: Read + Send + 'static> BgzfReader<R> {
    pub fn new(inner: R, threads: Threads) -> BgzfReader<R> {
        if threads.is_single() {
            BgzfReader::Single(bgzf::io::Reader::new(inner))
        } else {
            BgzfReader::Multi(bgzf::io::MultithreadedReader::with_worker_count(
                threads.non_zero(),
                inner,
            ))
        }
    }

    /// The virtual position of the next byte read (SAM spec 4.1.1).
    pub fn virtual_position(&self) -> bgzf::VirtualPosition {
        match self {
            BgzfReader::Single(r) => r.virtual_position(),
            BgzfReader::Multi(r) => r.virtual_position(),
        }
    }
}

impl<R: Read + Send + 'static> Read for BgzfReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            BgzfReader::Single(r) => r.read(buf),
            BgzfReader::Multi(r) => r.read(buf),
        }
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        match self {
            BgzfReader::Single(r) => r.read_exact(buf),
            BgzfReader::Multi(r) => r.read_exact(buf),
        }
    }
}

/// A BGZF writer: noodles' plain writer for one thread, the multithreaded one otherwise.
pub enum BgzfWriter<W: Write + Send + 'static> {
    Single(bgzf::io::Writer<W>),
    Multi(bgzf::io::MultithreadedWriter<W>),
}

impl<W: Write + Send + 'static> Write for BgzfWriter<W> {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            BgzfWriter::Single(w) => w.write(buf),
            BgzfWriter::Multi(w) => w.write(buf),
        }
    }

    fn write_all(&mut self, buf: &[u8]) -> io::Result<()> {
        match self {
            BgzfWriter::Single(w) => w.write_all(buf),
            BgzfWriter::Multi(w) => w.write_all(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            BgzfWriter::Single(w) => w.flush(),
            BgzfWriter::Multi(w) => w.flush(),
        }
    }
}

pub type BamReader<R = BufReader<File>> = bam::io::Reader<BgzfReader<R>>;
pub type BamWriter<W = File> = bam::io::Writer<BgzfWriter<W>>;

/// A BAM reader over `file`, decompressing with `threads` threads.
pub fn reader(file: File, threads: Threads) -> BamReader {
    let inner = BufReader::with_capacity(1 << 20, file);
    bam::io::Reader::from(BgzfReader::new(inner, threads))
}

/// A BAM writer to `file` compressing at `level` (noodles' default, 6, when None) with
/// `threads` threads.
pub fn writer<W>(file: W, threads: Threads, level: Option<CompressionLevel>) -> BamWriter<W>
where
    W: Write + Send + 'static,
{
    let level = level.unwrap_or_default();
    let inner = if threads.is_single() {
        BgzfWriter::Single(
            bgzf::io::writer::Builder::default()
                .set_compression_level(level)
                .build_from_writer(file),
        )
    } else {
        BgzfWriter::Multi(
            bgzf::io::multithreaded_writer::Builder::default()
                .set_compression_level(level)
                .set_worker_count(threads.non_zero())
                .build_from_writer(file),
        )
    };
    bam::io::Writer::from(inner)
}

/// Writes the remaining blocks and the BGZF EOF marker, reporting any write error; returns the
/// file.
pub fn finish<W>(writer: BamWriter<W>) -> io::Result<W>
where
    W: Write + Send + 'static,
{
    match writer.into_inner() {
        BgzfWriter::Single(w) => w.finish(),
        BgzfWriter::Multi(w) => w.finish(),
    }
}
