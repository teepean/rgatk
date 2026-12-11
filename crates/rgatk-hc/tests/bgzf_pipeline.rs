//! The BGZF writer pipeline ([`rgatk_hc::bgzf_pipeline`]) against noodles' streaming
//! `bgzf::io::Writer`, which wrote every `.vcf.gz` before it: the same file bytes and the same
//! virtual positions for every item, with any number of compressors, including items that end
//! exactly on a block boundary and an item longer than a block; a writer that fails surfaces its
//! error, and a panic on the pipeline's threads its payload, and leaves no thread behind; and the
//! VCF writer gives the same files with and without the pipeline.

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::io::{self, Write};
use std::num::NonZeroUsize;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::sync::{Arc, Mutex};
use std::time::Duration;

use common::XorShift64;
use noodles::bgzf::{self, VirtualPosition};
use rgatk_hc::bgzf_pipeline::{compress_block, Pipeline, BGZF_BLOCK_DATA};
use rgatk_hc::variant::{Allele, Genotype, InfoValue, VariantContext};
use rgatk_hc::vcf_out::{VcfHeader, VcfWriter};
use rgatk_hc::HcError;

/// VCF-like text: tabs, digits, bases and punctuation, so that blocks compress as records do.
const TEXT: &[u8] = b"ACGTACGTACGT\t\t\t0123456789.,;:=|/ACGTNRS";

/// `len` bytes of text ending in a newline.
fn line(rng: &mut XorShift64, len: usize) -> Vec<u8> {
    let mut v: Vec<u8> = (1..len)
        .map(|_| TEXT[(rng.next_u64() % TEXT.len() as u64) as usize])
        .collect();
    v.push(b'\n');
    v
}

/// A line of 1 to `max` bytes.
fn random_line(rng: &mut XorShift64, max: u64) -> Vec<u8> {
    let len = 1 + (rng.next_u64() % max) as usize;
    line(rng, len)
}

/// The BGZF frames of `bytes`, in order (each frame's BSIZE field gives its length).
fn frames(bytes: &[u8]) -> Vec<&[u8]> {
    let mut out = Vec::new();
    let mut at = 0;
    while at < bytes.len() {
        assert_eq!(
            &bytes[at..at + 4],
            &[0x1f, 0x8b, 8, 4],
            "BGZF magic at {at}"
        );
        let bsize = u16::from_le_bytes([bytes[at + 16], bytes[at + 17]]) as usize;
        out.push(&bytes[at..at + bsize + 1]);
        at += bsize + 1;
    }
    out
}

/// A frame's ISIZE: its uncompressed length.
fn isize_of(frame: &[u8]) -> u32 {
    let n = frame.len();
    u32::from_le_bytes(frame[n - 4..].try_into().unwrap())
}

/// noodles' writer cuts a block every 65,495 uncompressed bytes (its `MAX_BUF_SIZE`), and
/// `compress_block` gives the frame it writes for the same bytes.
#[test]
fn the_block_size_is_noodles() {
    assert_eq!(BGZF_BLOCK_DATA, 65_495);
    let mut rng = XorShift64::new(common::SEED);
    let data = line(&mut rng, 3 * 65_495 + 10);
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer.write_all(&data).unwrap();
    let bytes = writer.finish().unwrap();
    let frames = frames(&bytes);
    let sizes: Vec<u32> = frames.iter().map(|f| isize_of(f)).collect();
    assert_eq!(
        sizes,
        [65_495, 65_495, 65_495, 10, 0],
        "the last is the EOF block"
    );
    assert_eq!(frames[4].len(), 28, "the EOF block");
    for (i, block) in data.chunks(BGZF_BLOCK_DATA).enumerate() {
        assert_eq!(compress_block(block).unwrap(), frames[i], "block {i}");
    }
}

/// One piece of a stream: bytes pushed without a key (a header), or an item and its key (None:
/// not indexed).
#[derive(Clone)]
enum Piece {
    Bytes(Vec<u8>),
    Item(Vec<u8>, Option<u64>),
}

/// The keyed items' keys and their start and end virtual positions, in order.
type Chunks = Vec<(u64, VirtualPosition, VirtualPosition)>;

/// The file noodles' streaming writer gives for `stream`, and every keyed item's
/// `virtual_position()` before and after its `write_all`.
fn through_noodles(stream: &[Piece]) -> (Vec<u8>, Chunks) {
    let mut writer = bgzf::io::Writer::new(Vec::new());
    let mut chunks = Vec::new();
    for piece in stream {
        match piece {
            Piece::Bytes(b) => writer.write_all(b).unwrap(),
            Piece::Item(b, key) => {
                let start = writer.virtual_position();
                writer.write_all(b).unwrap();
                let end = writer.virtual_position();
                if let Some(key) = key {
                    chunks.push((*key, start, end));
                }
            }
        }
    }
    (writer.finish().unwrap(), chunks)
}

/// The file and the chunks the pipeline gives for `stream` with `compressors` compressors.
fn through_pipeline(stream: &[Piece], compressors: usize) -> (Vec<u8>, Chunks) {
    let seen: Arc<Mutex<Chunks>> = Arc::default();
    let record = Arc::clone(&seen);
    let mut pipeline = Pipeline::start(
        Vec::new(),
        NonZeroUsize::new(compressors).unwrap(),
        |(bytes, key): (Vec<u8>, Option<u64>)| -> Result<(Vec<u8>, Option<u64>), HcError> {
            Ok((bytes, key))
        },
        move |key: u64, start: VirtualPosition, end: VirtualPosition| {
            record.lock().unwrap().push((key, start, end));
            Ok(())
        },
    );
    for piece in stream {
        match piece.clone() {
            Piece::Bytes(b) => pipeline.push_bytes(b).unwrap(),
            Piece::Item(b, key) => pipeline.push((b, key)).unwrap(),
        }
    }
    let (bytes, _chunks) = pipeline.finish().unwrap();
    let chunks = std::mem::take(&mut *seen.lock().unwrap());
    (bytes, chunks)
}

/// Lines of 1 to 300 bytes from `rng`, then one that ends the stream exactly at `boundary`
/// uncompressed bytes (the stream is `*total` bytes long so far).
fn lines_to(rng: &mut XorShift64, total: &mut usize, boundary: usize, key: &mut u64) -> Vec<Piece> {
    let mut out = Vec::new();
    while boundary - *total > 300 {
        let l = random_line(rng, 300);
        *total += l.len();
        out.push(Piece::Item(l, Some(*key)));
        *key += 1;
    }
    let l = line(rng, boundary - *total);
    *total += l.len();
    out.push(Piece::Item(l, Some(*key)));
    *key += 1;
    out
}

/// The test streams, by name.
fn streams() -> Vec<(&'static str, Vec<Piece>)> {
    let mut rng = XorShift64::new(common::SEED);
    let mut out = Vec::new();

    // A header, then 100,000 lines of 1 to 300 bytes; every tenth is not indexed.
    let mut s = vec![Piece::Bytes(line(&mut rng, 2_345))];
    for i in 0..100_000u64 {
        let key = (i % 10 != 9).then_some(i);
        s.push(Piece::Item(random_line(&mut rng, 300), key));
    }
    out.push(("100,000 lines", s));

    // Lines summing exactly to one block, then to two, then more lines.
    let (mut total, mut key) = (0, 0);
    let mut s = lines_to(&mut rng, &mut total, BGZF_BLOCK_DATA, &mut key);
    s.extend(lines_to(
        &mut rng,
        &mut total,
        2 * BGZF_BLOCK_DATA,
        &mut key,
    ));
    for _ in 0..500 {
        s.push(Piece::Item(random_line(&mut rng, 700), Some(key)));
        key += 1;
    }
    out.push(("lines summing to block boundaries", s));

    // One line of 200,000 bytes between short ones.
    let mut s = vec![Piece::Bytes(line(&mut rng, 1_000))];
    for i in 0..41u64 {
        let l = if i == 20 {
            line(&mut rng, 200_000)
        } else {
            random_line(&mut rng, 80)
        };
        s.push(Piece::Item(l, Some(i)));
    }
    out.push(("a line longer than a block", s));

    // A header only (longer than a block).
    out.push(("a header only", vec![Piece::Bytes(line(&mut rng, 70_000))]));

    // A header of exactly one block, then one line.
    out.push((
        "a header of one block, then a line",
        vec![
            Piece::Bytes(line(&mut rng, BGZF_BLOCK_DATA)),
            Piece::Item(line(&mut rng, 50), Some(0)),
        ],
    ));

    // A header, then lines ending the stream exactly on a block boundary: no empty last block.
    let mut s = vec![Piece::Bytes(line(&mut rng, 1_234))];
    let (mut total, mut key) = (1_234, 0);
    s.extend(lines_to(
        &mut rng,
        &mut total,
        2 * BGZF_BLOCK_DATA,
        &mut key,
    ));
    out.push(("a stream ending on a block boundary", s));

    // Nothing at all.
    out.push(("nothing at all", Vec::new()));
    out
}

/// Every stream gives noodles' file bytes, and every keyed item the virtual positions noodles'
/// writer has before and after it, with 1, 2 and 4 compressors.
#[test]
fn pipeline_bytes_and_positions_equal_noodles() {
    for (name, stream) in streams() {
        let (bytes, chunks) = through_noodles(&stream);
        let keyed = stream
            .iter()
            .filter(|p| matches!(p, Piece::Item(_, Some(_))))
            .count();
        assert_eq!(chunks.len(), keyed, "{name}");
        if name == "lines summing to block boundaries" {
            // The streams hit what they are meant to: items ending exactly on a block boundary
            // (the next block's start, offset 0) and starting there.
            let on_boundary = chunks
                .windows(2)
                .filter(|w| w[0].2.uncompressed() == 0 && w[0].2.compressed() > 0)
                .filter(|w| w[1].1 == w[0].2)
                .count();
            assert_eq!(on_boundary, 2, "{name}");
        }
        if name == "a stream ending on a block boundary" {
            let sizes: Vec<u32> = frames(&bytes).iter().map(|f| isize_of(f)).collect();
            assert_eq!(
                sizes,
                [65_495, 65_495, 0],
                "{name}: two full blocks and the EOF"
            );
        }
        for compressors in [1, 2, 4] {
            let (b, c) = through_pipeline(&stream, compressors);
            assert!(
                b == bytes,
                "{name}, {compressors} compressors: file bytes differ ({} against noodles' {})",
                b.len(),
                bytes.len()
            );
            let first = chunks.iter().zip(&c).position(|(a, b)| a != b);
            assert!(
                c == chunks,
                "{name}, {compressors} compressors: {} chunks against noodles' {}, first \
                 difference at {first:?}",
                c.len(),
                chunks.len()
            );
        }
    }
}

/// Counts its drops. The failing writer and the encoder's and the index's closures each own one,
/// so a count of 3 says that the threads owning them have ended.
struct Owned(Arc<AtomicUsize>);

impl Drop for Owned {
    fn drop(&mut self) {
        self.0.fetch_add(1, Ordering::SeqCst);
    }
}

/// A writer that fails once `limit` bytes would be passed.
struct FailingWriter {
    written: usize,
    limit: usize,
    _owned: Owned,
}

impl Write for FailingWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.written + buf.len() > self.limit {
            return Err(io::Error::other("disk full"));
        }
        self.written += buf.len();
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

/// The index function of [`failing_pipeline`].
type Chunked = Box<dyn FnMut(u64, VirtualPosition, VirtualPosition) -> io::Result<()> + Send>;

type FailingPipeline = Pipeline<(Vec<u8>, u64), u64, FailingWriter, Chunked>;

/// A pipeline of 2 compressors writing to a [`FailingWriter`] that fails after `limit` bytes.
fn failing_pipeline(limit: usize, dropped: &Arc<AtomicUsize>) -> FailingPipeline {
    let writer = FailingWriter {
        written: 0,
        limit,
        _owned: Owned(Arc::clone(dropped)),
    };
    let encoder_owns = Owned(Arc::clone(dropped));
    let index_owns = Owned(Arc::clone(dropped));
    Pipeline::start(
        writer,
        NonZeroUsize::new(2).unwrap(),
        move |(bytes, key): (Vec<u8>, u64)| -> Result<(Vec<u8>, Option<u64>), HcError> {
            let _ = &encoder_owns;
            Ok((bytes, Some(key)))
        },
        Box::new(move |_: u64, _: VirtualPosition, _: VirtualPosition| {
            let _ = &index_owns;
            Ok(())
        }),
    )
}

/// `body` on a thread of its own, which must end within two minutes (a panic in it is raised
/// here).
fn watchdog<T: Send + 'static>(body: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = mpsc::channel();
    let handle = std::thread::spawn(move || {
        let _ = tx.send(body());
    });
    match rx.recv_timeout(Duration::from_secs(120)) {
        Ok(v) => {
            // It has sent its result: it ends now.
            handle.join().unwrap();
            v
        }
        Err(RecvTimeoutError::Timeout) => panic!("the pipeline hung"),
        Err(RecvTimeoutError::Disconnected) => match handle.join() {
            Err(panic) => std::panic::resume_unwind(panic),
            Ok(()) => unreachable!("the body sent nothing"),
        },
    }
}

fn assert_disk_full(e: &HcError, what: &str) {
    match e {
        HcError::Io { source, .. } => assert_eq!(source.to_string(), "disk full", "{what}"),
        other => panic!("{what}: {other}"),
    }
}

/// A writer that fails after 100 KB: `push` or `finish` returns its `HcError::Io`, dropping the
/// pipeline after the error does not hang, and every thread has ended (what they owned is
/// dropped). With a writer that fails at once, the error comes from `finish` when nothing was
/// written before it, and from `push` or `abort` when blocks were.
#[test]
fn a_failing_writer_reports_its_error() {
    // Far more than 100 KB compressed: push or finish fails, then the pipeline is dropped.
    let (error, dropped) = watchdog(|| {
        let dropped = Arc::new(AtomicUsize::new(0));
        let mut pipeline = failing_pipeline(100_000, &dropped);
        let mut rng = XorShift64::new(common::SEED);
        pipeline.push_bytes(line(&mut rng, 3_000)).unwrap();
        let mut error = None;
        for key in 0..200_000u64 {
            if let Err(e) = pipeline.push((random_line(&mut rng, 300), key)) {
                error = Some(e);
                break;
            }
        }
        let error = match error {
            Some(e) => {
                drop(pipeline);
                e
            }
            None => pipeline.finish().map(|_| ()).unwrap_err(),
        };
        (error, dropped.load(Ordering::SeqCst))
    });
    assert_disk_full(&error, "100 KB");
    assert_eq!(
        dropped, 3,
        "the writer, the encoder and the index closure are dropped"
    );

    // Less than a block before finish: nothing is written until finish, which fails.
    let (error, dropped) = watchdog(|| {
        let dropped = Arc::new(AtomicUsize::new(0));
        let mut pipeline = failing_pipeline(0, &dropped);
        let mut rng = XorShift64::new(common::SEED);
        pipeline.push_bytes(line(&mut rng, 1_000)).unwrap();
        for key in 0..10 {
            pipeline.push((random_line(&mut rng, 300), key)).unwrap();
        }
        let error = pipeline.finish().map(|_| ()).unwrap_err();
        (error, dropped.load(Ordering::SeqCst))
    });
    assert_disk_full(&error, "at finish");
    assert_eq!(dropped, 3, "at finish");

    // Three blocks, then abort: the first block's write fails, and `push` or `abort` says so.
    let (errors, dropped) = watchdog(|| {
        let dropped = Arc::new(AtomicUsize::new(0));
        let mut pipeline = failing_pipeline(0, &dropped);
        let mut rng = XorShift64::new(common::SEED);
        let mut errors = Vec::new();
        for key in 0..2_000u64 {
            if let Err(e) = pipeline.push((line(&mut rng, 100), key)) {
                errors.push(e);
                break;
            }
        }
        errors.extend(pipeline.abort());
        (errors, dropped.load(Ordering::SeqCst))
    });
    assert_eq!(errors.len(), 1, "one error, from push or abort");
    assert_disk_full(&errors[0], "abort");
    assert_eq!(dropped, 3, "abort");
}

/// The payload of a panic thrown in the pipeline by [`panicking_pipeline`]: which closure threw
/// it, and at which item's key.
#[derive(Debug, PartialEq)]
struct Boom(&'static str, u64);

/// Where [`panicking_pipeline`]'s closures panic.
#[derive(Clone, Copy, Debug)]
enum PanicIn {
    /// `encode`, on the encoder thread, at the item of this key.
    Encode(u64),
    /// `chunks` (the index), on the writer thread, at the item of this key.
    Chunks(u64),
}

/// A pipeline of 2 compressors writing to a [`FailingWriter`] that never fails, whose `encode` or
/// `chunks` panics with a [`Boom`] payload as `at` says; the writer and both closures each own an
/// [`Owned`].
fn panicking_pipeline(at: PanicIn, dropped: &Arc<AtomicUsize>) -> FailingPipeline {
    let writer = FailingWriter {
        written: 0,
        limit: usize::MAX,
        _owned: Owned(Arc::clone(dropped)),
    };
    let encoder_owns = Owned(Arc::clone(dropped));
    let index_owns = Owned(Arc::clone(dropped));
    Pipeline::start(
        writer,
        NonZeroUsize::new(2).unwrap(),
        move |(bytes, key): (Vec<u8>, u64)| -> Result<(Vec<u8>, Option<u64>), HcError> {
            let _ = &encoder_owns;
            if matches!(at, PanicIn::Encode(k) if k == key) {
                std::panic::panic_any(Boom("encode", key));
            }
            Ok((bytes, Some(key)))
        },
        Box::new(move |key: u64, _: VirtualPosition, _: VirtualPosition| {
            let _ = &index_owns;
            if matches!(at, PanicIn::Chunks(k) if k == key) {
                std::panic::panic_any(Boom("chunks", key));
            }
            Ok(())
        }),
    )
}

/// How a test run of [`panicking_pipeline`] ends.
#[derive(Clone, Copy, Debug)]
enum End {
    Finish,
    Abort,
}

/// `items` lines through [`panicking_pipeline`] panicking at `at`, then `end`: the payload of the
/// panic raised on the calling thread (by a push, or by the end), if any, and the drops of the
/// three [`Owned`] once the pipeline is gone.
fn run_panicking(at: PanicIn, items: u64, end: End) -> (Option<Boom>, usize) {
    watchdog(move || {
        let dropped = Arc::new(AtomicUsize::new(0));
        let pipeline = panicking_pipeline(at, &dropped);
        let raised = std::panic::catch_unwind(std::panic::AssertUnwindSafe(move || {
            let mut pipeline = pipeline;
            let mut rng = XorShift64::new(common::SEED);
            for key in 0..items {
                pipeline.push((random_line(&mut rng, 300), key))?;
            }
            match end {
                End::Finish => pipeline.finish().map(drop),
                End::Abort => pipeline.abort().map_or(Ok(()), Err),
            }
        }));
        let payload = match raised {
            Ok(outcome) => panic!("no panic raised, but {outcome:?}"),
            Err(payload) => payload.downcast::<Boom>().ok().map(|b| *b),
        };
        (payload, dropped.load(Ordering::SeqCst))
    })
}

/// A panic in `encode` (on the encoder thread) or in `chunks` (on the writer thread) is raised
/// again on the calling thread with its payload: by a `push` or `finish` when it comes among
/// thousands of items, by `finish` or `abort` when every item is still in the calling thread's
/// batch at the end. Every thread has ended then: what the writer and the two closures owned is
/// dropped.
#[test]
fn a_panic_in_the_pipeline_is_raised_with_its_payload() {
    let cases = [
        (
            PanicIn::Encode(1_000),
            5_000,
            End::Finish,
            Boom("encode", 1_000),
        ),
        (
            PanicIn::Chunks(1_000),
            5_000,
            End::Finish,
            Boom("chunks", 1_000),
        ),
        (PanicIn::Encode(10), 100, End::Finish, Boom("encode", 10)),
        (PanicIn::Encode(10), 100, End::Abort, Boom("encode", 10)),
        (PanicIn::Chunks(10), 100, End::Finish, Boom("chunks", 10)),
        (PanicIn::Chunks(10), 100, End::Abort, Boom("chunks", 10)),
    ];
    for (at, items, end, want) in cases {
        let (payload, dropped) = run_panicking(at, items, end);
        assert_eq!(payload, Some(want), "{at:?}, {items} items, {end:?}");
        assert_eq!(
            dropped, 3,
            "{at:?}, {items} items, {end:?}: every thread ended"
        );
    }
}

/// Records over two contigs, each with a genotype and INFO, about 300 KB of text.
fn records() -> (Vec<(String, u64)>, Vec<VariantContext>) {
    let dict = vec![("c1".to_owned(), 1_000_000), ("c2".to_owned(), 1_000_000)];
    let mut rng = XorShift64::new(common::SEED);
    let mut out = Vec::new();
    for contig in 0..2 {
        let mut pos = 1;
        for _ in 0..2_500 {
            pos += 1 + (rng.next_u64() % 300) as i32;
            let mut vc = VariantContext::new(
                contig,
                pos,
                pos,
                vec![
                    Allele::create(b"A", true).unwrap(),
                    Allele::create(b"G", false).unwrap(),
                ],
            )
            .unwrap();
            let dp = (rng.next_u64() % 60) as i32;
            vc.info.insert("DP".into(), InfoValue::Int(dp));
            vc.info
                .insert("AF".into(), InfoValue::DoubleList(vec![0.5]));
            vc.qual = Some((rng.next_u64() % 10_000) as f64 / 7.0);
            vc.genotype = Some(Genotype {
                alleles: vec![Some(0), Some(1)],
                ad: Some(vec![dp / 2, dp - dp / 2]),
                dp: Some(dp),
                gq: Some((rng.next_u64() % 120) as i32),
                pl: Some(vec![(rng.next_u64() % 900) as i32, 0, 400]),
                ..Genotype::default()
            });
            out.push(vc);
        }
    }
    (dict, out)
}

fn names(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    v.sort();
    v
}

/// The VCF writer gives the same `.vcf.gz` and `.tbi` with the pipeline (records given by
/// reference and owned) as without it; a header check still fails at the record, on the calling
/// thread; and an aborted writer leaves no file.
#[test]
fn the_vcf_writer_gives_the_same_files_with_threads() {
    let (dict, vcs) = records();
    let header = VcfHeader::haplotype_caller(&dict, "s1", "", "");
    let mut files = BTreeMap::new();
    for threads in [0, 1, 3] {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("o.vcf.gz");
        let mut w = VcfWriter::create_with_threads(&path, header.clone(), true, threads).unwrap();
        for (i, vc) in vcs.iter().enumerate() {
            if i % 2 == 0 {
                w.write(vc).unwrap();
            } else {
                w.write_owned(vc.clone()).unwrap();
            }
        }
        w.finish().unwrap();
        let bytes = fs::read(&path).unwrap();
        assert!(
            frames(&bytes).len() >= 5,
            "several blocks and the EOF block"
        );
        let tbi = fs::read(dir.path().join("o.vcf.gz.tbi")).unwrap();
        files.insert(threads, (bytes, tbi));
    }
    assert!(files[&1] == files[&0], "1 writer thread");
    assert!(files[&3] == files[&0], "3 writer threads");

    // The index turned off: the same file, and no `.tbi`.
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("o.vcf.gz");
    let mut w = VcfWriter::create_with_threads(&path, header.clone(), false, 2).unwrap();
    for vc in &vcs {
        w.write(vc).unwrap();
    }
    w.finish().unwrap();
    assert_eq!(names(dir.path()), ["o.vcf.gz"]);
    assert!(fs::read(&path).unwrap() == files[&0].0, "without the index");

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("o.vcf.gz");
    let mut w = VcfWriter::create_with_threads(&path, header, true, 2).unwrap();
    for vc in &vcs[..1_000] {
        w.write(vc).unwrap();
    }
    let mut bad = vcs[1_000].clone();
    bad.info.insert("XX".into(), InfoValue::Int(1));
    let e = w.write_owned(bad).unwrap_err();
    assert!(
        e.to_string()
            .starts_with("Key XX found in VariantContext field INFO"),
        "{e}"
    );
    assert!(w.abort().is_none());
    assert!(names(dir.path()).is_empty(), "{:?}", names(dir.path()));
}
