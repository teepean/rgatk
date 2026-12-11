//! BGZF output written off the calling thread, byte for byte what noodles' streaming
//! `bgzf::io::Writer` (compression level 6, zlib-rs) writes: the writer every `.vcf.gz` and its
//! `.tbi` came from before, and still do with one thread.
//!
//! A [`Pipeline`] runs on threads of its own:
//!
//! 1. one **encoder** thread turns each pushed item into its bytes (the caller's `encode`: a VCF
//!    record's text) and cuts the stream into blocks where noodles' writer cuts them: every
//!    [`BGZF_BLOCK_DATA`] uncompressed bytes of the whole stream (pushed bytes, the header, count
//!    as items do), and once at [`Pipeline::finish`];
//! 2. `compressors` threads turn blocks into BGZF frames ([`compress_block`]: noodles' own
//!    writer, so the same library, level and frame);
//! 3. one **writer** thread writes the frames in order, then the EOF block, and hands every keyed
//!    item's key and its start and end virtual positions to the caller's `chunks` (the tabix
//!    indexer), in item order.
//!
//! **Positions.** An item covering the uncompressed bytes `[u0, u1)` of the stream gets
//! `VP(u) = (C[u / B] << 16) | (u % B)` for both ends, `B` being [`BGZF_BLOCK_DATA`] and `C[k]`
//! the compressed offset of block `k`. That is noodles' `virtual_position()` before and after the
//! item's `write_all`: its writer cuts a block as soon as `B` bytes are staged, so an item ending
//! exactly on a block boundary ends at the next block's start, offset 0, and an item longer than
//! a block spans several. The writer thread knows `C[u1 / B]` when it reaches an item: the blocks
//! before it are written by then (the encoder sends a block before the items that end after it).
//!
//! **Errors, in stream order.** The writer thread is the one place where the stream's failures
//! are decided, in the order of the stream: the encoder sends an item's error (or panic) in the
//! item's place among the blocks; a compressor's error comes with its block's frame; the writer's
//! own write or `chunks` error comes at its block or item. The first of them is the stream's
//! failure, as noodles' writer, called item by item, would have raised it first. The caller gets
//! it from its next [`Pipeline::push`], from [`Pipeline::finish`] or from [`Pipeline::abort`],
//! once; a panic is raised again on the caller's thread ([`Caught::resume`]).
//!
//! **No path hangs.** Every wait has a counterpart that either makes progress or goes away, and a
//! thread that goes away first records its failure, then drops its channel ends:
//!
//! - the caller waits for room in the encoder's input (`INPUT_MESSAGES` batches of items): the
//!   encoder takes them, or it has stopped and the send fails;
//! - the encoder waits for a credit before cutting a block (at most `2 x compressors + 2` blocks
//!   are cut and not yet written), and for room in the writer's events: the writer returns a
//!   credit with every block it writes and takes the events, or it has stopped and the waits fail;
//! - a compressor waits for a block: the encoder sends one, or it has stopped (the jobs channel
//!   ends once its queued blocks are taken);
//! - the writer waits for the next events and for each block's frame: a block's job is sent before
//!   its event, so a compressor takes it, or every compressor is gone and the dropped job ends the
//!   wait; the encoder sends the events, or it has stopped and the events end.
//!
//! The writer never waits for an event behind a credit wait: when its events are all taken, every
//! block it was sent is written and every credit is back. [`Pipeline::finish`],
//! [`Pipeline::abort`] and `Drop` close the input and join every thread; the items pushed so far
//! still go through first (bounded work), so an abort finds the failure among them as
//! [`Pipeline::finish`] would.

use std::collections::VecDeque;
use std::io::{self, Write};
use std::marker::PhantomData;
use std::mem;
use std::num::NonZeroUsize;
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, Receiver, Sender, SyncSender};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};
use std::thread::JoinHandle;

use noodles::bgzf::{self, VirtualPosition};
use rgatk_common::panic::{catch_quietly, Caught};

use crate::error::HcError;

/// The uncompressed bytes of a full BGZF block as noodles' writer cuts them, its `MAX_BUF_SIZE`:
/// the largest ISIZE, 65,536, less the BGZF header (18 bytes), the gzip trailer (8) and the worst
/// DEFLATE overhead of an uncompressible block (15).
pub const BGZF_BLOCK_DATA: usize = 65_495;

/// Items the caller sends to the encoder as one message: each message may wake the encoder, and
/// the end of each wakes the writer, so fewer, larger messages mean fewer wake-ups.
const BATCH_ITEMS: usize = 1024;

/// Messages (batches) that may wait for the encoder: 4 batches of [`BATCH_ITEMS`] (4,096 items),
/// so that the caller seldom waits when the encoder thread is not running for a while (on a busy
/// machine). Measured with the same capacity in smaller batches: a GVCF run at 32 threads on 10
/// cores waited for the encoder 5,663 times, 6.1 s in all, with 1,024 items (4 batches of 256),
/// and 78 times, 0.2 s, with 4,096 (16 batches of 256); the shipped setting is 4 x 1,024.
const INPUT_MESSAGES: usize = 4;

/// One BGZF frame holding `data` (at most [`BGZF_BLOCK_DATA`] bytes; none for empty data):
/// noodles' `bgzf::io::Writer` writing `data` and flushing it, so the frame its streaming writer
/// emits for the same bytes.
pub fn compress_block(data: &[u8]) -> io::Result<Vec<u8>> {
    if data.len() > BGZF_BLOCK_DATA {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "a BGZF block holds at most {BGZF_BLOCK_DATA} bytes, not {}",
                data.len()
            ),
        ));
    }
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer.write_all(data)?;
    writer.flush()?;
    Ok(writer.into_inner())
}

/// The BGZF end-of-file block, as noodles' writer finishes a stream.
fn eof_block() -> io::Result<Vec<u8>> {
    bgzf::io::Writer::new(Vec::new()).finish()
}

/// An I/O error of the pipeline. It has no path: the caller knows what it writes.
fn io_error(source: io::Error) -> HcError {
    HcError::Io {
        path: PathBuf::new(),
        source,
    }
}

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Why the stream stopped: an error, or a panic caught quietly (raised again where it is
/// reported).
enum Failure {
    Error(HcError),
    Panic(Caught),
}

impl Failure {
    fn io(source: io::Error) -> Failure {
        Failure::Error(io_error(source))
    }

    fn internal(what: &str) -> Failure {
        Failure::Error(HcError::Internal(format!("BGZF writer pipeline: {what}")))
    }
}

/// What the caller and the threads share: the stream's first failure.
#[derive(Default)]
struct Shared {
    /// Set with the first failure, and kept once it is reported.
    failed: AtomicBool,
    /// The first failure, until it is reported.
    failure: Mutex<Option<Failure>>,
}

impl Shared {
    /// Records `failure` unless one came first.
    fn fail(&self, failure: Failure) {
        let mut slot = lock(&self.failure);
        if !self.failed.load(Ordering::SeqCst) {
            *slot = Some(failure);
            self.failed.store(true, Ordering::SeqCst);
        }
    }

    fn is_failed(&self) -> bool {
        self.failed.load(Ordering::SeqCst)
    }

    /// The first failure, if it is recorded and not reported yet.
    fn take(&self) -> Option<Failure> {
        lock(&self.failure).take()
    }
}

/// What the caller sends the encoder.
enum Input<I> {
    Item(I),
    Bytes(Vec<u8>),
    /// The end of the stream: the last block, then the EOF block.
    Finish,
}

/// A block's frame, or why there is none.
type Frame = Result<Vec<u8>, Failure>;

/// What the encoder sends the writer, in stream order.
enum Event<K> {
    /// A keyed item: its key and its uncompressed span `[start, end)` in the stream.
    Item { key: K, start: u64, end: u64 },
    /// The next block: a compressor sends its frame here.
    Block(Receiver<Frame>),
    /// The stream fails here: the encoder's error or panic at an item.
    Failed(Failure),
    /// The end of the stream: the EOF block.
    Finish,
}

/// A block for a compressor, and where its frame goes.
struct Job {
    data: Vec<u8>,
    frame: SyncSender<Frame>,
}

/// BGZF output whose encoding, compression and writing run on threads of their own (see the
/// module documentation): items go in with [`Pipeline::push`] on the calling thread, `encode`
/// turns each into its bytes and an optional key on the encoder thread, and `chunks` gets each
/// key with the item's start and end virtual positions on the writer thread, in item order. The
/// file `out` gets noodles' streaming writer's bytes for the same stream.
///
/// [`Pipeline::finish`] completes the file and returns `out` and `chunks`;
/// [`Pipeline::abort`] stops without completing it. Dropping a pipeline aborts it. Either way
/// every thread is joined.
pub struct Pipeline<I, K, W, C> {
    /// Items not sent to the encoder yet: they go [`BATCH_ITEMS`] at a time.
    batch: Vec<Input<I>>,
    /// To the encoder; `None` once closed.
    input: Option<SyncSender<Vec<Input<I>>>>,
    shared: Arc<Shared>,
    /// `None` once joined.
    workers: Option<Workers<W, C>>,
    key: PhantomData<fn() -> K>,
}

/// A pipeline's threads.
struct Workers<W, C> {
    encoder: JoinHandle<()>,
    compressors: Vec<JoinHandle<()>>,
    /// Returns `out` and `chunks` when it wrote the EOF block.
    writer: JoinHandle<Option<(W, C)>>,
}

fn spawn<T: Send + 'static>(name: &str, f: impl FnOnce() -> T + Send + 'static) -> JoinHandle<T> {
    std::thread::Builder::new()
        .name(format!("rgatk-bgzf-{name}"))
        .spawn(f)
        .expect("cannot start a BGZF writer thread")
}

impl<I, K, W, C> Pipeline<I, K, W, C>
where
    I: Send + 'static,
    K: Send + 'static,
    W: Write + Send + 'static,
    C: FnMut(K, VirtualPosition, VirtualPosition) -> io::Result<()> + Send + 'static,
{
    /// Starts the threads: an encoder running `encode`, `compressors` compressors, and a writer
    /// writing to `out` and calling `chunks`.
    pub fn start<E>(out: W, compressors: NonZeroUsize, encode: E, chunks: C) -> Self
    where
        E: FnMut(I) -> Result<(Vec<u8>, Option<K>), HcError> + Send + 'static,
    {
        let shared = Arc::new(Shared::default());
        // Blocks cut and not yet written: one per compressor at work, as many waiting.
        let blocks = 2 * compressors.get() + 2;
        let (input_tx, input_rx) = mpsc::sync_channel(INPUT_MESSAGES);
        let (jobs_tx, jobs_rx) = mpsc::channel::<Job>();
        let (events_tx, events_rx) = mpsc::sync_channel(2 * blocks + INPUT_MESSAGES);
        let (credits_tx, credits_rx) = mpsc::sync_channel(blocks);
        for _ in 0..blocks {
            credits_tx
                .try_send(())
                .expect("the credit channel holds every credit");
        }
        let jobs_rx = Arc::new(Mutex::new(jobs_rx));
        let compressor_threads = (0..compressors.get())
            .map(|_| {
                let (jobs, shared) = (Arc::clone(&jobs_rx), Arc::clone(&shared));
                spawn("compress", move || {
                    if let Err(panic) = catch_quietly(|| run_compressor(&jobs, &shared)) {
                        shared.fail(Failure::Panic(panic));
                    }
                })
            })
            .collect();
        drop(jobs_rx);
        let encoder = {
            let shared = Arc::clone(&shared);
            spawn("encode", move || {
                let mut cutter = Cutter {
                    staging: Vec::with_capacity(BGZF_BLOCK_DATA),
                    total: 0,
                    events: Vec::new(),
                    jobs: jobs_tx,
                    events_tx,
                    credits: credits_rx,
                };
                let ran = catch_quietly(|| run_encoder(&input_rx, encode, &mut cutter, &shared));
                if let Err(panic) = ran {
                    shared.fail(Failure::Panic(panic));
                }
                // The channel ends in `cutter` and `input_rx` drop here, after a panic is recorded.
            })
        };
        let writer = {
            let shared = Arc::clone(&shared);
            spawn("write", move || {
                let ran =
                    catch_quietly(|| run_writer(out, chunks, &events_rx, &credits_tx, &shared));
                // The events receiver and the credit sender drop after a panic is recorded.
                ran.unwrap_or_else(|panic| {
                    shared.fail(Failure::Panic(panic));
                    None
                })
            })
        };
        Pipeline {
            batch: Vec::with_capacity(BATCH_ITEMS),
            input: Some(input_tx),
            shared,
            workers: Some(Workers {
                encoder,
                compressors: compressor_threads,
                writer,
            }),
            key: PhantomData,
        }
    }
}

impl<I, K, W, C> Pipeline<I, K, W, C> {
    /// Adds `item` to the stream; it waits while the encoder's input is full. Returns the
    /// stream's first failure if one has happened (once; [`HcError::Interrupted`] after that).
    pub fn push(&mut self, item: I) -> Result<(), HcError> {
        self.add(Input::Item(item))
    }

    /// Adds `bytes` to the stream without a key (the header: no flush, so the first records
    /// share its last block, as with noodles' writer). Errors as [`Pipeline::push`].
    pub fn push_bytes(&mut self, bytes: Vec<u8>) -> Result<(), HcError> {
        self.add(Input::Bytes(bytes))
    }

    /// Writes the last block and the BGZF EOF block, joins the threads, and returns the file and
    /// `chunks`; or the stream's first failure (the threads are joined then too).
    pub fn finish(mut self) -> Result<(W, C), HcError> {
        if self.shared.is_failed() {
            return Err(self.report());
        }
        self.batch.push(Input::Finish);
        self.send_batch()?;
        let end = self.join();
        match self.shared.take() {
            Some(failure) => Err(raise(failure)),
            None if self.shared.is_failed() => Err(HcError::Interrupted),
            None => end.ok_or_else(|| {
                HcError::Internal("BGZF writer pipeline: ended without the EOF block".into())
            }),
        }
    }

    /// Stops without the last block and the EOF block, and joins the threads. The items pushed
    /// so far are still encoded, compressed, written and indexed first, so the stream's first
    /// failure among them, if any, is returned (a panic is raised again here, unless this thread
    /// is already panicking); None if there was none or it was reported already.
    pub fn abort(mut self) -> Option<HcError> {
        self.join();
        match self.shared.take()? {
            Failure::Error(e) => Some(e),
            Failure::Panic(panic) if !std::thread::panicking() => panic.resume(),
            Failure::Panic(_) => None,
        }
    }

    fn add(&mut self, input: Input<I>) -> Result<(), HcError> {
        if self.shared.is_failed() {
            return Err(self.report());
        }
        self.batch.push(input);
        if self.batch.len() >= BATCH_ITEMS {
            self.send_batch()?;
        }
        Ok(())
    }

    /// Sends the batch to the encoder (waiting for room). It fails only when the encoder has
    /// stopped, which it does after a failure is recorded.
    fn send_batch(&mut self) -> Result<(), HcError> {
        let batch = mem::replace(&mut self.batch, Vec::with_capacity(BATCH_ITEMS));
        let sent = self
            .input
            .as_ref()
            .is_some_and(|input| input.send(batch).is_ok());
        if sent {
            Ok(())
        } else {
            Err(self.report())
        }
    }

    /// The stream's failure, now that it has one: its error, or its panic raised here.
    fn report(&mut self) -> HcError {
        match self.shared.take() {
            Some(failure) => raise(failure),
            // reported before, and the caller went on
            None if self.shared.is_failed() => HcError::Interrupted,
            None => HcError::Internal("BGZF writer pipeline: stopped without an error".into()),
        }
    }

    /// Closes the input (after the items not sent yet) and joins the threads. Returns the file and
    /// `chunks` when the writer wrote the EOF block. A thread that panicked outside its own catch
    /// (not expected) is a failure. Does nothing the second time.
    fn join(&mut self) -> Option<(W, C)> {
        if let Some(input) = self.input.take() {
            if !self.batch.is_empty() {
                // fails only if the encoder has stopped
                let _ = input.send(mem::take(&mut self.batch));
            }
        }
        let workers = self.workers.take()?;
        let mut panicked = workers.encoder.join().is_err();
        for compressor in workers.compressors {
            panicked |= compressor.join().is_err();
        }
        let end = workers.writer.join().unwrap_or_else(|_| {
            panicked = true;
            None
        });
        if panicked {
            self.shared.fail(Failure::internal("a thread panicked"));
        }
        end
    }
}

/// `failure` as the caller gets it: its error, or its panic raised again.
fn raise(failure: Failure) -> HcError {
    match failure {
        Failure::Error(e) => e,
        Failure::Panic(panic) => panic.resume(),
    }
}

impl<I, K, W, C> Drop for Pipeline<I, K, W, C> {
    /// Aborts: the threads are joined, and a failure not reported yet is dropped.
    fn drop(&mut self) {
        self.join();
    }
}

/// Why the encoder stops cutting.
enum Stop {
    /// The writer or every compressor is gone: they failed, and the failure is recorded.
    Gone,
    /// The encoder failed at an item: the failure goes to the writer in the item's place.
    Failed(Failure),
}

/// The encoder's block cutter: the stream's bytes staged into blocks of [`BGZF_BLOCK_DATA`],
/// each sent to the compressors, and the events for the writer.
struct Cutter<K> {
    staging: Vec<u8>,
    /// The stream's uncompressed bytes so far.
    total: u64,
    /// Events not sent yet: they go with the next block, or at the end of the batch.
    events: Vec<Event<K>>,
    jobs: Sender<Job>,
    events_tx: SyncSender<Vec<Event<K>>>,
    credits: Receiver<()>,
}

impl<K> Cutter<K> {
    /// Stages `bytes`, cutting a block whenever [`BGZF_BLOCK_DATA`] bytes are staged (noodles'
    /// `write` takes what fits and flushes a full block at once).
    fn append(&mut self, mut bytes: &[u8]) -> Result<(), Stop> {
        while !bytes.is_empty() {
            let n = (BGZF_BLOCK_DATA - self.staging.len()).min(bytes.len());
            self.staging.extend_from_slice(&bytes[..n]);
            self.total += n as u64;
            bytes = &bytes[n..];
            if self.staging.len() == BGZF_BLOCK_DATA {
                self.cut()?;
            }
        }
        Ok(())
    }

    /// An item's bytes, then its key with its span (after the blocks it fills).
    fn item(&mut self, bytes: &[u8], key: Option<K>) -> Result<(), Stop> {
        let start = self.total;
        self.append(bytes)?;
        if let Some(key) = key {
            self.events.push(Event::Item {
                key,
                start,
                end: self.total,
            });
        }
        Ok(())
    }

    /// The staged bytes as the next block, once a credit is free: to the compressors, and its
    /// event to the writer with the events before it.
    fn cut(&mut self) -> Result<(), Stop> {
        self.credits.recv().map_err(|_| Stop::Gone)?;
        let data = mem::replace(&mut self.staging, Vec::with_capacity(BGZF_BLOCK_DATA));
        let (frame, frame_rx) = mpsc::sync_channel(1);
        self.jobs
            .send(Job { data, frame })
            .map_err(|_| Stop::Gone)?;
        self.events.push(Event::Block(frame_rx));
        self.send()
    }

    /// The events not sent yet, to the writer.
    fn send(&mut self) -> Result<(), Stop> {
        if self.events.is_empty() {
            return Ok(());
        }
        let events = mem::take(&mut self.events);
        self.events_tx.send(events).map_err(|_| Stop::Gone)
    }

    /// The end of the stream: the last block, if any bytes are staged, and the writer told.
    fn finish(&mut self) -> Result<(), Stop> {
        if !self.staging.is_empty() {
            self.cut()?;
        }
        self.events.push(Event::Finish);
        self.send()
    }
}

/// The encoder thread: every batch of input through `encode` and the cutter, until the input
/// ends. After its own failure it takes and drops the rest of the input (the caller learns of the
/// failure once the writer has reached it); it stops at once when the writer or the compressors
/// are gone.
fn run_encoder<I, K, E>(
    input: &Receiver<Vec<Input<I>>>,
    mut encode: E,
    cutter: &mut Cutter<K>,
    shared: &Shared,
) where
    E: FnMut(I) -> Result<(Vec<u8>, Option<K>), HcError>,
{
    let mut failed = false;
    while let Ok(batch) = input.recv() {
        if failed {
            continue;
        }
        if shared.is_failed() {
            return;
        }
        for piece in batch {
            let step = match piece {
                Input::Bytes(bytes) => cutter.append(&bytes),
                Input::Item(item) => match catch_quietly(|| encode(item)) {
                    Ok(Ok((bytes, key))) => cutter.item(&bytes, key),
                    Ok(Err(e)) => Err(Stop::Failed(Failure::Error(e))),
                    Err(panic) => Err(Stop::Failed(Failure::Panic(panic))),
                },
                Input::Finish => {
                    let _ = cutter.finish();
                    return;
                }
            };
            match step {
                Ok(()) => {}
                Err(Stop::Gone) => return,
                Err(Stop::Failed(failure)) => {
                    cutter.events.push(Event::Failed(failure));
                    if cutter.send().is_err() {
                        return;
                    }
                    failed = true;
                    break;
                }
            }
        }
        if !failed && cutter.send().is_err() {
            return;
        }
    }
}

/// A compressor thread: blocks to frames until the jobs end. Once the stream has failed nobody
/// waits for a frame, and blocks are dropped.
fn run_compressor(jobs: &Mutex<Receiver<Job>>, shared: &Shared) {
    loop {
        let job = lock(jobs).recv();
        let Ok(Job { data, frame }) = job else {
            return;
        };
        if shared.is_failed() {
            continue;
        }
        let compressed = match catch_quietly(|| compress_block(&data)) {
            Ok(Ok(bytes)) => Ok(bytes),
            Ok(Err(e)) => Err(Failure::io(e)),
            Err(panic) => Err(Failure::Panic(panic)),
        };
        // The writer is gone if it failed.
        let _ = frame.send(compressed);
    }
}

/// The compressed offsets of the blocks the items still to come may start or end in.
struct BlockOffsets {
    /// The index of the first block kept.
    first: u64,
    /// `starts[i]` is the compressed offset of block `first + i`; the last is that of the block
    /// being filled.
    starts: VecDeque<u64>,
}

impl BlockOffsets {
    fn new() -> Self {
        BlockOffsets {
            first: 0,
            starts: VecDeque::from([0]),
        }
    }

    /// The block being filled was written: `len` compressed bytes.
    fn written(&mut self, len: usize) {
        let next = self.starts.back().copied().unwrap_or(0) + len as u64;
        self.starts.push_back(next);
    }

    /// `VP(u) = (C[u / B] << 16) | (u % B)`.
    fn virtual_position(&self, u: u64) -> Result<VirtualPosition, Failure> {
        let b = BGZF_BLOCK_DATA as u64;
        let block = u / b;
        let compressed = block
            .checked_sub(self.first)
            .and_then(|i| self.starts.get(usize::try_from(i).ok()?))
            .ok_or_else(|| Failure::internal(&format!("no offset for block {block}")))?;
        // `u % b` is below 65,495
        VirtualPosition::try_from((*compressed, (u % b) as u16))
            .map_err(|e| Failure::io(io::Error::new(io::ErrorKind::InvalidInput, e)))
    }

    /// Forgets the blocks before the one holding `u`: no item to come starts before it.
    fn forget_before(&mut self, u: u64) {
        let block = u / BGZF_BLOCK_DATA as u64;
        while self.first < block && self.starts.len() > 1 {
            self.starts.pop_front();
            self.first += 1;
        }
    }
}

/// The writer thread: the events in order, until the EOF block is written (`out` and `chunks`
/// returned), the stream fails (recorded; None) or the events end without it (aborted; None).
fn run_writer<K, W, C>(
    mut out: W,
    mut chunks: C,
    events: &Receiver<Vec<Event<K>>>,
    credits: &SyncSender<()>,
    shared: &Shared,
) -> Option<(W, C)>
where
    W: Write,
    C: FnMut(K, VirtualPosition, VirtualPosition) -> io::Result<()>,
{
    let mut offsets = BlockOffsets::new();
    while let Ok(batch) = events.recv() {
        for event in batch {
            let done = match event {
                Event::Block(frame) => match frame.recv() {
                    Ok(Ok(frame)) => match out.write_all(&frame) {
                        Ok(()) => {
                            offsets.written(frame.len());
                            // never full; the encoder may be gone
                            let _ = credits.try_send(());
                            Ok(())
                        }
                        Err(e) => Err(Failure::io(e)),
                    },
                    Ok(Err(failure)) => Err(failure),
                    Err(_) => Err(Failure::internal("a block was lost")),
                },
                Event::Item { key, start, end } => {
                    index(&mut chunks, &mut offsets, key, start, end)
                }
                Event::Failed(failure) => Err(failure),
                Event::Finish => {
                    let eof = eof_block().and_then(|eof| {
                        out.write_all(&eof)?;
                        out.flush()
                    });
                    return match eof {
                        Ok(()) => Some((out, chunks)),
                        Err(e) => {
                            shared.fail(Failure::io(e));
                            None
                        }
                    };
                }
            };
            if let Err(failure) = done {
                shared.fail(failure);
                return None;
            }
        }
    }
    None
}

/// One keyed item to `chunks`, with its start and end virtual positions.
fn index<K, C>(
    chunks: &mut C,
    offsets: &mut BlockOffsets,
    key: K,
    start: u64,
    end: u64,
) -> Result<(), Failure>
where
    C: FnMut(K, VirtualPosition, VirtualPosition) -> io::Result<()>,
{
    let (from, to) = (
        offsets.virtual_position(start)?,
        offsets.virtual_position(end)?,
    );
    offsets.forget_before(end);
    chunks(key, from, to).map_err(Failure::io)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An empty block has no frame; a block too large for one is refused.
    #[test]
    fn compress_block_takes_one_block() {
        assert!(compress_block(&[]).unwrap().is_empty());
        assert!(compress_block(&vec![b'A'; BGZF_BLOCK_DATA + 1]).is_err());
        assert_eq!(
            compress_block(&[b'A'; 10]).unwrap()[..4],
            [0x1f, 0x8b, 8, 4]
        );
    }

    /// The EOF block is the 28 bytes of the SAM specification (§4.1.2).
    #[test]
    fn the_eof_block_is_the_specification_s() {
        let eof = eof_block().unwrap();
        assert_eq!(eof.len(), 28);
        assert_eq!(eof[..4], [0x1f, 0x8b, 8, 4]);
        assert_eq!(eof[16..18], [0x1b, 0], "BSIZE 27");
        assert_eq!(eof[24..], [0, 0, 0, 0], "ISIZE 0");
    }
}
