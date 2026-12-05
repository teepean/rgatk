//! CRAM memory: reference contigs, container decoding and CRAM output batches.
//!
//! - Loading a contig holds at most two copies of it: `fasta::Repository::get` clones the sequence
//!   its adapter returns, so a load briefly holds two; nothing else may add to that (a buffer
//!   grown by doubling, an upper-cased copy, the previous run's contig). On hs37d5, one more
//!   chr1-sized copy is 250 MB.
//! - Every large reallocation of container decoding is `allocator::per_container` work, which
//!   the rgatk binary's allocator does as allocate, copy, free (see `allocator`).
//! - CRAM output batches are not each grown from an empty buffer (`output::CramSink`).
//! - The header's `@SQ M5`s are checked, and missing ones added for CRAM output, by streaming
//!   each contig through the digest: a few buffers, not the contig.
//!
//! A counting global allocator measures every thread's allocations, so the tests take turns
//! (`SERIAL`).
use std::alloc::{GlobalAlloc, Layout, System};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;

use md5::{Digest, Md5};
use noodles::core::Position;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record::cigar::{op::Kind, Op};
use noodles::sam::alignment::record_buf::{QualityScores, Sequence};
use noodles::sam::alignment::RecordBuf;
use noodles::{cram, fasta, sam};
use rgatk_markdup::allocator::{in_per_container, COPY_REALLOC_FROM};
use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::input::{open_input, InputFormat};
use rgatk_markdup::output::{create_sink, OutputFormat};
use rgatk_markdup::reference::{self, Reference};
use rgatk_markdup::threads::Threads;

struct Counting;

static LIVE: AtomicUsize = AtomicUsize::new(0);
/// Reallocations from or to blocks of `COPY_REALLOC_FROM` bytes or more, inside and outside
/// `per_container`.
static LARGE_SCOPED: AtomicUsize = AtomicUsize::new(0);
static LARGE_UNSCOPED: AtomicUsize = AtomicUsize::new(0);
/// Reallocations from or to blocks of `COPY_REALLOC_FROM` bytes or more on threads that set
/// `TRACKED`.
static LARGE_TRACKED: AtomicUsize = AtomicUsize::new(0);

thread_local! {
    static TRACKED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}
static PEAK: AtomicUsize = AtomicUsize::new(0);

fn grow(by: usize) {
    let now = LIVE.fetch_add(by, Relaxed) + by;
    PEAK.fetch_max(now, Relaxed);
}

unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        grow(layout.size());
        System.alloc(layout)
    }
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        grow(layout.size());
        System.alloc_zeroed(layout)
    }
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        System.dealloc(ptr, layout);
        LIVE.fetch_sub(layout.size(), Relaxed);
    }
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        // Counted as the system allocator may do it: the new block before the old one is freed.
        grow(new_size);
        if layout.size().max(new_size) >= COPY_REALLOC_FROM {
            let count = if in_per_container() {
                &LARGE_SCOPED
            } else {
                &LARGE_UNSCOPED
            };
            count.fetch_add(1, Relaxed);
            if TRACKED.try_with(std::cell::Cell::get).unwrap_or(false) {
                LARGE_TRACKED.fetch_add(1, Relaxed);
            }
        }
        let p = System.realloc(ptr, layout, new_size);
        LIVE.fetch_sub(layout.size(), Relaxed);
        p
    }
}

#[global_allocator]
static COUNTING: Counting = Counting;

static SERIAL: Mutex<()> = Mutex::new(());

/// Peak live bytes above the live bytes at the start, while `f` runs.
fn peak_during<T>(f: impl FnOnce() -> T) -> (T, usize) {
    let base = LIVE.load(Relaxed);
    PEAK.store(base, Relaxed);
    let out = f();
    (out, PEAK.load(Relaxed) - base)
}

/// Contigs of 12,000,001 bases (not a power of two), most of them in lower case.
const CONTIG_LEN: usize = 12_000_001;
const CONTIGS: [&str; 2] = ["big1", "big2"];

/// A FASTA of `CONTIGS` in 60-base lines, with its `.fai`.
fn write_reference(dir: &Path) -> PathBuf {
    let path = dir.join("big.fa");
    let mut out = std::io::BufWriter::new(std::fs::File::create(&path).unwrap());
    let mut state = 0x2545_f491_u32;
    for (c, name) in CONTIGS.iter().enumerate() {
        writeln!(out, ">{name}").unwrap();
        let mut line = Vec::with_capacity(61);
        for i in 0..CONTIG_LEN {
            state ^= state << 13;
            state ^= state >> 17;
            state ^= state << 5;
            let base = b"acgt"[(state >> 7) as usize % 4];
            // Upper case in every fifth block of 6,000 bases (and the first bases of `big1`,
            // where the test reads are).
            let upper = (i / 6000) % 5 == c || (c == 0 && i < 1000);
            line.push(if upper {
                base.to_ascii_uppercase()
            } else {
                base
            });
            if line.len() == 60 || i + 1 == CONTIG_LEN {
                line.push(b'\n');
                out.write_all(&line).unwrap();
                line.clear();
            }
        }
    }
    out.flush().unwrap();
    drop(out);
    let index = fasta::fs::index(&path).unwrap();
    fasta::fai::fs::write(dir.join("big.fa.fai"), &index).unwrap();
    path
}

fn header() -> sam::Header {
    let sq = CONTIGS
        .iter()
        .map(|n| format!("@SQ\tSN:{n}\tLN:{CONTIG_LEN}\n"))
        .collect::<String>();
    format!("@HD\tVN:1.6\tSO:coordinate\n{sq}").parse().unwrap()
}

/// A CRAM of `n_first` reads on `big1` then 10 on `big2`, all `ACGT` repeated to `read_len` bases
/// (about three in four of them substitutions against the random reference). The noodles writer
/// fills containers of 10,240 records, so with `n_first` = 10,240 the contigs are in separate
/// containers.
fn write_cram(dir: &Path, reference: &Reference, n_first: usize, read_len: usize) -> PathBuf {
    let header = header();
    let path = dir.join("big.cram");
    let mut writer = cram::io::writer::Builder::default()
        .set_reference_sequence_repository(reference.new_repository().unwrap())
        .preserve_read_names(true)
        .build_from_writer(std::fs::File::create(&path).unwrap());
    writer.write_alignment_header(&header).unwrap();
    let reads = (0..n_first)
        .map(|i| (0, 1 + i % 900))
        .chain((0..10).map(|i| (1, 1 + i)));
    for (i, (contig, start)) in reads.enumerate() {
        let record = RecordBuf::builder()
            .set_name(format!("r{i}"))
            .set_reference_sequence_id(contig)
            .set_alignment_start(Position::new(start).unwrap())
            .set_mapping_quality(sam::alignment::record::MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, read_len)].into_iter().collect())
            .set_sequence(
                b"ACGT"
                    .iter()
                    .cycle()
                    .take(read_len)
                    .copied()
                    .collect::<Sequence>(),
            )
            .set_quality_scores(QualityScores::from(vec![30; read_len]))
            .build();
        writer.write_alignment_record(&header, &record).unwrap();
    }
    writer.try_finish(&header).unwrap();
    path
}

/// Loading a contig holds at most its two copies (the adapter's and the repository's), with
/// lower-case bases and a length just past a power of two's half.
#[test]
fn loading_a_contig_holds_two_copies_at_most() {
    let _serial = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&write_reference(dir.path())).unwrap();
    let repository = reference.new_repository().unwrap();
    let (sequence, peak) = peak_during(|| repository.get(b"big1").unwrap().unwrap());
    assert_eq!(sequence.len(), CONTIG_LEN);
    let bases: &[u8] = sequence.as_ref().as_ref();
    assert!(bases.iter().all(u8::is_ascii_uppercase));
    let bound = 2 * CONTIG_LEN + (1 << 20);
    assert!(
        peak <= bound,
        "loading a {CONTIG_LEN}-base contig peaked at {peak} live bytes (bound {bound})"
    );
}

/// Decodes the CRAM at `path` with `threads` threads; its record count.
fn decode_all(path: &Path, reference: &Reference, threads: usize) -> usize {
    let mut input = open_input(
        path,
        InputFormat::Cram,
        Some(reference),
        Threads::new(threads).unwrap(),
        &CancelFlag::new(),
    )
    .unwrap();
    let (mut buf, mut n) = (Vec::new(), 0);
    while input.blocks.next_block(&mut buf).unwrap() {
        n += 1;
    }
    n
}

/// Decoding a CRAM, the contig of the previous run of containers is freed before the next one
/// is loaded: two copies of a contig at most, plus decoding. At three threads the previous run's
/// last containers are still being decoded (or queued) when the next run's first container is
/// read, so its contig is loaded only once they are done.
#[test]
fn switching_contigs_holds_two_copies_at_most() {
    let _serial = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&write_reference(dir.path())).unwrap();
    // Three containers on big1, then one on big2.
    let path = write_cram(dir.path(), &reference, 3 * 10_240, 10);
    for threads in [1, 3] {
        let (records, peak) = peak_during(|| decode_all(&path, &reference, threads));
        assert_eq!(records, 3 * 10_240 + 10);
        // Two contigs, plus 2 MiB a thread for decoding (the 1 MiB input buffer, containers being
        // decoded and decoded ones waiting).
        let bound = 2 * CONTIG_LEN + threads * (2 << 20);
        assert!(
            peak <= bound,
            "threads {threads}: decoding across two {CONTIG_LEN}-base contigs peaked at {peak} \
             live bytes (bound {bound})"
        );
    }
}

/// Every reallocation of a block of `COPY_REALLOC_FROM` bytes or more while a CRAM is decoded,
/// at one thread and at three, is `per_container` work. The first container's read features
/// (about 75 substitutions in each of 10,240 100-base reads) grow past that size.
#[test]
fn large_decoding_reallocations_are_per_container() {
    let _serial = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&write_reference(dir.path())).unwrap();
    let path = write_cram(dir.path(), &reference, 10_240, 100);
    for threads in [1, 3] {
        LARGE_SCOPED.store(0, Relaxed);
        LARGE_UNSCOPED.store(0, Relaxed);
        assert_eq!(decode_all(&path, &reference, threads), 10_250);
        let (scoped, unscoped) = (LARGE_SCOPED.load(Relaxed), LARGE_UNSCOPED.load(Relaxed));
        assert!(
            scoped > 0,
            "threads {threads}: no large reallocation to check"
        );
        assert_eq!(
            unscoped, 0,
            "threads {threads}: {unscoped} large reallocations outside per_container ({scoped} inside)"
        );
    }
}

/// Writing CRAM (at three threads, so batches are encoded on workers), the thread that adds the
/// records reallocates no large block after the first batch: each later batch's buffer is
/// allocated at the size of the largest so far. 30,750 100-base reads, about 2.5 MB per batch of
/// 10,240.
#[test]
fn cram_output_batches_are_not_grown_from_empty() {
    let _serial = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&write_reference(dir.path())).unwrap();
    let path = write_cram(dir.path(), &reference, 10_240, 100);
    let mut input = open_input(
        &path,
        InputFormat::Cram,
        Some(&reference),
        Threads::new(1).unwrap(),
        &CancelFlag::new(),
    )
    .unwrap();
    let mut blocks = Vec::new();
    let mut buf = Vec::new();
    while input.blocks.next_block(&mut buf).unwrap() {
        blocks.push(buf.clone());
    }
    let mut sink = create_sink(
        std::fs::File::create(dir.path().join("out.cram")).unwrap(),
        OutputFormat::Cram,
        Some(&reference),
        None,
        Threads::new(3).unwrap(),
        &CancelFlag::new(),
    )
    .unwrap();
    sink.write_header(&input.header).unwrap();
    TRACKED.with(|t| t.set(true));
    let mut written = 0;
    for _ in 0..3 {
        for block in &blocks {
            sink.write_block(block).unwrap();
            written += 1;
            if written == 10_240 {
                // The first batch is dispatched; from here on, batches are allocated whole.
                LARGE_TRACKED.store(0, Relaxed);
            }
        }
    }
    let after_first = LARGE_TRACKED.load(Relaxed);
    TRACKED.with(|t| t.set(false));
    sink.finish().unwrap();
    assert_eq!(written, 30_750);
    assert_eq!(
        after_first, 0,
        "{after_first} large reallocations on the writing thread after the first batch"
    );
}

/// The `M5` (lower-case hex MD5 of the upper-cased bases) of each of `CONTIGS`, from the whole
/// contigs as CRAM decoding loads them.
fn contig_md5s(reference: &Reference) -> Vec<String> {
    let repository = reference.new_repository().unwrap();
    CONTIGS
        .iter()
        .map(|name| {
            let sequence = repository.get(name.as_bytes()).unwrap().unwrap();
            let bases: &[u8] = sequence.as_ref().as_ref();
            Md5::digest(bases)
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect()
        })
        .collect()
}

/// `header()` with `M5` on every `@SQ`.
fn header_with_md5s(md5s: &[String]) -> sam::Header {
    let sq = CONTIGS
        .iter()
        .zip(md5s)
        .map(|(n, m5)| format!("@SQ\tSN:{n}\tLN:{CONTIG_LEN}\tM5:{m5}\n"))
        .collect::<String>();
    format!("@HD\tVN:1.6\tSO:coordinate\n{sq}").parse().unwrap()
}

/// Checking the header's `M5`s streams each contig: well under one contig live (a 12 MB contig
/// read whole would be 12-24 MB). A wrong `M5` is still found and named.
#[test]
fn verifying_header_md5s_streams_contigs() {
    let _serial = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&write_reference(dir.path())).unwrap();
    let md5s = contig_md5s(&reference);
    let header = header_with_md5s(&md5s);
    let (verified, peak) = peak_during(|| reference.verify_header_md5s(&header));
    verified.unwrap();
    assert!(
        peak <= 1 << 20,
        "verifying two {CONTIG_LEN}-base contigs peaked at {peak} live bytes"
    );
    let mut wrong = md5s.clone();
    wrong[1] = "0".repeat(32);
    let err = reference
        .verify_header_md5s(&header_with_md5s(&wrong))
        .unwrap_err();
    assert!(
        err.to_string().contains("big2") && err.to_string().contains(&md5s[1]),
        "{err}"
    );
}

/// Writing a CRAM header whose `@SQ`s have no `M5` adds them by streaming each contig (not by
/// loading every contig, as noodles' writer does for a missing `M5`), with the values noodles
/// computes.
#[test]
fn missing_header_md5s_are_streamed() {
    let _serial = SERIAL.lock().unwrap_or_else(|e| e.into_inner());
    let dir = tempfile::tempdir().unwrap();
    let reference = reference::open(&write_reference(dir.path())).unwrap();
    let md5s = contig_md5s(&reference);
    let path = dir.path().join("header.cram");
    let mut sink = create_sink(
        std::fs::File::create(&path).unwrap(),
        OutputFormat::Cram,
        Some(&reference),
        None,
        Threads::new(1).unwrap(),
        &CancelFlag::new(),
    )
    .unwrap();
    let header = header();
    let (written, peak) = peak_during(|| sink.write_header(&header));
    written.unwrap();
    sink.finish().unwrap();
    // The noodles writer made for the header allocates its 10,240 record slots (about 2.8 MB)
    // whatever the contigs; a contig loaded whole would add 12-24 MB.
    assert!(
        peak <= 4 << 20,
        "writing a header over two {CONTIG_LEN}-base contigs without M5 peaked at {peak} live bytes"
    );
    let mut reader = cram::io::Reader::new(std::fs::File::open(&path).unwrap());
    let read = reader.read_header().unwrap();
    let got: Vec<String> = read
        .reference_sequences()
        .values()
        .map(|sq| {
            let m5 = sq
                .other_fields()
                .get(&sam::header::record::value::map::reference_sequence::tag::MD5_CHECKSUM)
                .expect("M5 added");
            String::from_utf8_lossy(m5.as_ref()).into_owned()
        })
        .collect();
    assert_eq!(got, md5s);
}
