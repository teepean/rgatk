//! External merge sorter: bounded memory, spills sorted runs to TMP_DIR.
//!
//! Stands in for htsjdk's SortingCollection. The read-end comparator is total, so any correct
//! sort yields the order Picard has while its SortingCollection stays in memory. (Once htsjdk
//! spills, ReadEndsForMarkDuplicatesCodec drops `read2Coordinate` for fragments and Picard's
//! order and duplicate sets change; rgatk keeps the in-memory behaviour, see
//! docs/superpowers/results/2026-12-phase1-markdup.md.) Spilling here encodes every field.
use std::cmp::Ordering;
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::PathBuf;
use std::thread::JoinHandle;

use crate::cancel::{CancelCheck, CancelFlag};
use crate::error::MarkDupError;
use crate::read_ends::ReadEnds;
use crate::threads::Threads;

/// Fixed-width (or self-delimiting) binary encoding for spilled items.
pub trait SpillCodec: Sized {
    fn encode(&self, w: &mut impl Write) -> std::io::Result<()>;
    /// Returns `Ok(None)` on clean end of stream.
    fn decode(r: &mut impl Read) -> std::io::Result<Option<Self>>;
}

/// Fill `buf` fully; `Ok(false)` if the stream ended before the first byte.
fn read_exact_or_eof(r: &mut impl Read, buf: &mut [u8]) -> std::io::Result<bool> {
    let mut n = 0;
    while n < buf.len() {
        let k = r.read(&mut buf[n..])?;
        if k == 0 {
            return if n == 0 {
                Ok(false)
            } else {
                Err(std::io::ErrorKind::UnexpectedEof.into())
            };
        }
        n += k;
    }
    Ok(true)
}

impl SpillCodec for i64 {
    fn encode(&self, w: &mut impl Write) -> std::io::Result<()> {
        w.write_all(&self.to_le_bytes())
    }
    fn decode(r: &mut impl Read) -> std::io::Result<Option<Self>> {
        let mut b = [0u8; 8];
        Ok(read_exact_or_eof(r, &mut b)?.then(|| i64::from_le_bytes(b)))
    }
}

const READ_ENDS_BYTES: usize = 2 + 1 + 4 * 4 + 2 + 2 + 4 + 4 + 2 + 8 + 8;

impl SpillCodec for ReadEnds {
    fn encode(&self, w: &mut impl Write) -> std::io::Result<()> {
        let mut b = [0u8; READ_ENDS_BYTES];
        let mut pos = 0;
        let mut put = |bytes: &[u8]| {
            b[pos..pos + bytes.len()].copy_from_slice(bytes);
            pos += bytes.len();
        };
        put(&self.library_id.to_le_bytes());
        put(&[self.orientation as u8]);
        put(&self.read1_reference_index.to_le_bytes());
        put(&self.read1_coordinate.to_le_bytes());
        put(&self.read2_reference_index.to_le_bytes());
        put(&self.read2_coordinate.to_le_bytes());
        put(&self.read_group.to_le_bytes());
        put(&self.tile.to_le_bytes());
        put(&self.x.to_le_bytes());
        put(&self.y.to_le_bytes());
        put(&self.score.to_le_bytes());
        put(&self.read1_index_in_file.to_le_bytes());
        put(&self.read2_index_in_file.to_le_bytes());
        debug_assert_eq!(pos, READ_ENDS_BYTES);
        w.write_all(&b)
    }

    fn decode(r: &mut impl Read) -> std::io::Result<Option<Self>> {
        let mut b = [0u8; READ_ENDS_BYTES];
        if !read_exact_or_eof(r, &mut b)? {
            return Ok(None);
        }
        let mut pos = 0;
        let mut take = |n: usize| {
            let s = &b[pos..pos + n];
            pos += n;
            s
        };
        let i16le = |s: &[u8]| i16::from_le_bytes(s.try_into().unwrap());
        let i32le = |s: &[u8]| i32::from_le_bytes(s.try_into().unwrap());
        let i64le = |s: &[u8]| i64::from_le_bytes(s.try_into().unwrap());
        Ok(Some(ReadEnds {
            library_id: i16le(take(2)),
            orientation: take(1)[0] as i8,
            read1_reference_index: i32le(take(4)),
            read1_coordinate: i32le(take(4)),
            read2_reference_index: i32le(take(4)),
            read2_coordinate: i32le(take(4)),
            read_group: i16le(take(2)),
            tile: i16le(take(2)),
            x: i32le(take(4)),
            y: i32le(take(4)),
            score: i16le(take(2)),
            read1_index_in_file: i64le(take(8)),
            read2_index_in_file: i64le(take(8)),
        }))
    }
}

type FnCmp<T> = fn(&T, &T) -> Ordering;

/// Fewest items per chunk of the parallel final sort: smaller buffers are sorted on the calling
/// thread.
const MIN_SORT_CHUNK: usize = 8192;

/// Sorts items with at most `max_in_ram` held in memory; excess spills to disk.
///
/// The comparator must be a total order on distinct items (no two different items compare
/// equal): runs are sorted with an unstable sort, so ties would come out in arbitrary order.
/// `compare_md` ends on `read1IndexInFile`, unique per record, and `i64::cmp` is total. So the
/// order never depends on how the items were split into runs and chunks: with or without spills,
/// on any number of threads, it is the order of one in-memory sort.
///
/// With [`ExternalSorter::with_cancel`], adding, spilling and the sorted iteration poll the flag
/// every `cancel::CHECK_INTERVAL` items and fail with `Interrupted`; dropping the sorter or the
/// iterator then removes the spill directory.
///
/// With [`ExternalSorter::with_threads`] (more than one thread) a full buffer is sorted and
/// written on a background thread while adding goes on into a second buffer, and `finish` sorts
/// the last buffer in chunks on several threads and merges them (with the spilled runs) as it
/// is iterated. One spill at most is in flight: the next full buffer waits for it, so at most
/// `2 × max_in_ram` items are in memory.
pub struct ExternalSorter<T: SpillCodec, C: Fn(&T, &T) -> Ordering = FnCmp<T>> {
    max_in_ram: usize,
    tmp_dirs: Vec<PathBuf>,
    cmp: C,
    buf: Vec<T>,
    /// The background spill being written; joined when dropped, before `dir` is removed.
    in_flight: InFlight<T>,
    /// The buffer the last background spill wrote, emptied, for the next buffer to reuse.
    spare: Option<Vec<T>>,
    /// Created lazily on first spill; removed when dropped.
    dir: Option<tempfile::TempDir>,
    runs: Vec<PathBuf>,
    cancel: CancelFlag,
    added: u64,
    /// Set by `with_threads` for more than one thread; None: everything on the calling thread.
    parallel: Option<Parallel<T>>,
}

/// A background spill's thread: gives back its buffer, emptied, or the spill's error.
type SpillHandle<T> = JoinHandle<Result<Vec<T>, MarkDupError>>;

/// The background spill in flight, if any; dropping it waits for the thread.
struct InFlight<T>(Option<SpillHandle<T>>);

impl<T> InFlight<T> {
    /// Waits for the spill in flight: its emptied buffer, None if there was none, or its error.
    /// A panic on the spill thread is raised again here.
    fn wait(&mut self) -> Result<Option<Vec<T>>, MarkDupError> {
        match self.0.take() {
            None => Ok(None),
            Some(handle) => match handle.join() {
                Ok(done) => done.map(Some),
                Err(panic) => std::panic::resume_unwind(panic),
            },
        }
    }

    fn is_finished(&self) -> bool {
        self.0.as_ref().is_some_and(JoinHandle::is_finished)
    }
}

impl<T> Drop for InFlight<T> {
    fn drop(&mut self) {
        if let Some(handle) = self.0.take() {
            // Its error is dropped with the sorter; it stops early once the run is cancelled.
            if let Err(panic) = handle.join() {
                if !std::thread::panicking() {
                    std::panic::resume_unwind(panic);
                }
            }
        }
    }
}

type SpawnSpill<T> = Box<dyn Fn(Vec<T>, File, CancelFlag) -> SpillHandle<T> + Send + Sync>;
type SortChunks<T> = Box<dyn Fn(Vec<&mut [T]>) + Send + Sync>;

/// What `with_threads` sets up: the operations that need `T: Clone + Send` and a comparator to
/// share with other threads.
struct Parallel<T> {
    threads: Threads,
    /// Starts a thread that sorts the items and writes them to the file as a run.
    spawn_spill: SpawnSpill<T>,
    /// Sorts each chunk, on its own thread (the last on the calling thread).
    sort_chunks: SortChunks<T>,
    /// `T::clone`, to hand out items of the in-memory chunks while merging.
    clone: fn(&T) -> T,
}

impl<T: SpillCodec + Clone + Send + 'static> Parallel<T> {
    fn new<C>(threads: Threads, cmp: C) -> Parallel<T>
    where
        C: Fn(&T, &T) -> Ordering + Clone + Send + Sync + 'static,
    {
        let spill_cmp = cmp.clone();
        let spawn_spill = move |mut items: Vec<T>, file: File, cancel: CancelFlag| {
            let cmp = spill_cmp.clone();
            std::thread::spawn(move || {
                cancel.check()?;
                items.sort_unstable_by(|a, b| cmp(a, b));
                write_run(&items, file, &cancel)?;
                items.clear();
                Ok(items)
            })
        };
        let sort_chunks = move |mut chunks: Vec<&mut [T]>| {
            let cmp = &cmp;
            let last = chunks.pop();
            std::thread::scope(|scope| {
                for chunk in chunks {
                    scope.spawn(move || chunk.sort_unstable_by(|a, b| cmp(a, b)));
                }
                if let Some(chunk) = last {
                    chunk.sort_unstable_by(|a, b| cmp(a, b));
                }
            });
        };
        Parallel {
            threads,
            spawn_spill: Box::new(spawn_spill),
            sort_chunks: Box::new(sort_chunks),
            clone: T::clone,
        }
    }
}

/// Writes sorted `items` to `file` as a run (polling `cancel`).
fn write_run<T: SpillCodec>(
    items: &[T],
    file: File,
    cancel: &CancelFlag,
) -> Result<(), MarkDupError> {
    let mut w = BufWriter::with_capacity(1 << 20, file);
    for (i, item) in items.iter().enumerate() {
        cancel.check_every(i as u64)?;
        item.encode(&mut w)?;
    }
    w.flush()?;
    Ok(())
}

/// Never called: in-memory runs only exist with `with_threads`, which sets the real clone.
fn no_clone<T>(_: &T) -> T {
    unreachable!("in-memory runs are only merged with more than one thread")
}

impl<T: SpillCodec, C: Fn(&T, &T) -> Ordering> ExternalSorter<T, C> {
    pub fn new(max_in_ram: usize, tmp_dirs: &[PathBuf], cmp: C) -> Self {
        let max_in_ram = max_in_ram.max(1);
        ExternalSorter {
            max_in_ram,
            tmp_dirs: tmp_dirs.to_vec(),
            cmp,
            buf: Vec::with_capacity(max_in_ram.min(1 << 16)),
            in_flight: InFlight(None),
            spare: None,
            dir: None,
            runs: Vec::new(),
            cancel: CancelFlag::default(),
            added: 0,
            parallel: None,
        }
    }

    /// Polls `cancel` while adding, spilling and iterating.
    pub fn with_cancel(mut self, cancel: CancelFlag) -> Self {
        self.cancel = cancel;
        self
    }

    /// Sorts on `threads` threads (`--RGATK_THREADS`): spills are sorted and written on a
    /// background thread and the last buffer is sorted in chunks in parallel. The order is the
    /// same for any count. One thread starts no thread at all. Call before adding items.
    pub fn with_threads(mut self, threads: Threads) -> Self
    where
        T: Clone + Send + 'static,
        C: Clone + Send + Sync + 'static,
    {
        self.parallel = (!threads.is_single()).then(|| Parallel::new(threads, self.cmp.clone()));
        self
    }

    pub fn add(&mut self, item: T) -> Result<(), MarkDupError> {
        self.cancel.check_every(self.added)?;
        if self.added.is_multiple_of(crate::cancel::CHECK_INTERVAL) && self.in_flight.is_finished()
        {
            // Report a failed background spill without waiting for the next one.
            if let Some(spare) = self.in_flight.wait()? {
                self.spare = Some(spare);
            }
        }
        self.added += 1;
        self.buf.push(item);
        if self.buf.len() >= self.max_in_ram {
            self.spill()?;
        }
        Ok(())
    }

    fn ensure_dir(&mut self) -> Result<&std::path::Path, MarkDupError> {
        if self.dir.is_none() {
            let candidates = if self.tmp_dirs.is_empty() {
                vec![std::env::temp_dir()]
            } else {
                self.tmp_dirs.clone()
            };
            let mut last_err = None;
            for c in &candidates {
                match tempfile::Builder::new().prefix("rgatk-sort-").tempdir_in(c) {
                    Ok(d) => {
                        self.dir = Some(d);
                        break;
                    }
                    Err(e) => last_err = Some(e),
                }
            }
            if self.dir.is_none() {
                return Err(last_err.expect("at least one candidate").into());
            }
        }
        Ok(self.dir.as_ref().unwrap().path())
    }

    fn spill(&mut self) -> Result<(), MarkDupError> {
        if self.buf.is_empty() {
            return Ok(());
        }
        if self.parallel.is_some() {
            // One spill in flight at most: wait for the previous one (and reuse its buffer).
            if let Some(spare) = self.in_flight.wait()? {
                self.spare = Some(spare);
            }
        }
        let n = self.runs.len();
        let path = self.ensure_dir()?.join(format!("run-{n}.bin"));
        let file = File::create(&path)?;
        self.runs.push(path);
        match &self.parallel {
            None => {
                let cmp = &self.cmp;
                self.buf.sort_unstable_by(|a, b| cmp(a, b));
                write_run(&self.buf, file, &self.cancel)?;
                self.buf.clear();
            }
            Some(parallel) => {
                let next = self
                    .spare
                    .take()
                    .unwrap_or_else(|| Vec::with_capacity(self.max_in_ram.min(1 << 16)));
                let items = std::mem::replace(&mut self.buf, next);
                self.in_flight.0 = Some((parallel.spawn_spill)(items, file, self.cancel.clone()));
            }
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<SortedIter<T, C>, MarkDupError> {
        if let Some(parallel) = self.parallel.take() {
            return self.finish_parallel(parallel);
        }
        if self.runs.is_empty() {
            let cmp = &self.cmp;
            self.buf.sort_unstable_by(|a, b| cmp(a, b));
            let items = std::mem::take(&mut self.buf).into_iter();
            return Ok(SortedIter {
                cmp: self.cmp,
                source: Source::Memory(items),
                _dir: None,
                cancel: self.cancel,
                returned: 0,
            });
        }
        self.spill()?;
        let mut runs = Vec::with_capacity(self.runs.len());
        for p in &self.runs {
            runs.push(Run::File(BufReader::with_capacity(1 << 16, File::open(p)?)));
        }
        self.merge(runs, Vec::new(), no_clone::<T>)
    }

    /// `finish` with threads: waits for the spill in flight, sorts the last buffer as up to
    /// `threads` chunks in parallel, and merges the chunks in memory with the spilled runs.
    fn finish_parallel(mut self, parallel: Parallel<T>) -> Result<SortedIter<T, C>, MarkDupError> {
        self.in_flight.wait()?;
        self.spare = None;
        self.cancel.check()?;
        let len = self.buf.len();
        let chunks = parallel.threads.get().min(len / MIN_SORT_CHUNK).max(1);
        let size = len.div_ceil(chunks).max(1);
        if chunks > 1 {
            (parallel.sort_chunks)(self.buf.chunks_mut(size).collect());
        } else {
            let cmp = &self.cmp;
            self.buf.sort_unstable_by(|a, b| cmp(a, b));
        }
        self.cancel.check()?;
        if self.runs.is_empty() && chunks == 1 {
            let items = std::mem::take(&mut self.buf).into_iter();
            return Ok(SortedIter {
                cmp: self.cmp,
                source: Source::Memory(items),
                _dir: None,
                cancel: self.cancel,
                returned: 0,
            });
        }
        let mut runs = Vec::with_capacity(self.runs.len() + chunks);
        for p in &self.runs {
            runs.push(Run::File(BufReader::with_capacity(1 << 16, File::open(p)?)));
        }
        for start in (0..len).step_by(size) {
            runs.push(Run::Memory {
                next: start,
                end: (start + size).min(len),
            });
        }
        let memory = std::mem::take(&mut self.buf);
        self.merge(runs, memory, parallel.clone)
    }

    /// The sorted iteration merging `runs` (in-memory runs index `memory`).
    fn merge(
        mut self,
        runs: Vec<Run>,
        memory: Vec<T>,
        clone: fn(&T) -> T,
    ) -> Result<SortedIter<T, C>, MarkDupError> {
        let count = runs.len();
        let mut it = SortedIter {
            cmp: self.cmp,
            source: Source::Merge {
                runs,
                memory,
                clone,
                heap: Vec::new(),
            },
            _dir: self.dir.take(),
            cancel: self.cancel,
            returned: 0,
        };
        let mut heap = Vec::with_capacity(count);
        for i in 0..count {
            if let Some(item) = it.read_run(i)? {
                heap.push((item, i));
            }
        }
        it.init_heap(heap);
        Ok(it)
    }
}

/// A sorted run being merged: a spilled file, or a sorted chunk of the in-memory items.
enum Run {
    File(BufReader<File>),
    Memory { next: usize, end: usize },
}

/// The next item of `run`, if any.
fn read_from<T: SpillCodec>(
    run: &mut Run,
    memory: &[T],
    clone: fn(&T) -> T,
) -> Result<Option<T>, MarkDupError> {
    match run {
        Run::File(r) => Ok(T::decode(r)?),
        Run::Memory { next, end } => Ok((*next < *end).then(|| {
            *next += 1;
            clone(&memory[*next - 1])
        })),
    }
}

enum Source<T> {
    Memory(std::vec::IntoIter<T>),
    Merge {
        runs: Vec<Run>,
        /// The items the in-memory runs index (sorted chunk by chunk).
        memory: Vec<T>,
        clone: fn(&T) -> T,
        /// Binary min-heap of (head item, run index).
        heap: Vec<(T, usize)>,
    },
}

/// Sorted output; owns the spill directory and removes it on drop.
pub struct SortedIter<T: SpillCodec, C: Fn(&T, &T) -> Ordering = FnCmp<T>> {
    cmp: C,
    source: Source<T>,
    _dir: Option<tempfile::TempDir>,
    cancel: CancelFlag,
    /// Items returned so far (for polling `cancel`).
    returned: u64,
}

impl<T: SpillCodec, C: Fn(&T, &T) -> Ordering> SortedIter<T, C> {
    fn read_run(&mut self, i: usize) -> Result<Option<T>, MarkDupError> {
        match &mut self.source {
            Source::Merge {
                runs,
                memory,
                clone,
                ..
            } => read_from(&mut runs[i], memory, *clone),
            Source::Memory(_) => Ok(None),
        }
    }

    /// Strict "a before b": by comparator, ties by run index (stable).
    fn less(cmp: &C, a: &(T, usize), b: &(T, usize)) -> bool {
        match cmp(&a.0, &b.0) {
            Ordering::Equal => a.1 < b.1,
            o => o == Ordering::Less,
        }
    }

    fn sift_down(cmp: &C, h: &mut [(T, usize)], mut i: usize) {
        loop {
            let (l, r) = (2 * i + 1, 2 * i + 2);
            let mut m = i;
            if l < h.len() && Self::less(cmp, &h[l], &h[m]) {
                m = l;
            }
            if r < h.len() && Self::less(cmp, &h[r], &h[m]) {
                m = r;
            }
            if m == i {
                return;
            }
            h.swap(i, m);
            i = m;
        }
    }

    fn init_heap(&mut self, mut items: Vec<(T, usize)>) {
        for i in (0..items.len() / 2).rev() {
            Self::sift_down(&self.cmp, &mut items, i);
        }
        if let Source::Merge { heap, .. } = &mut self.source {
            *heap = items;
        }
    }

    fn next_merged(&mut self) -> Result<Option<T>, MarkDupError> {
        let Source::Merge {
            runs,
            memory,
            clone,
            heap,
        } = &mut self.source
        else {
            return Ok(None);
        };
        if heap.is_empty() {
            return Ok(None);
        }
        let run = heap[0].1;
        let next = read_from(&mut runs[run], memory, *clone)?;
        let out = match next {
            Some(n) => std::mem::replace(&mut heap[0], (n, run)).0,
            None => {
                let last = heap.len() - 1;
                heap.swap(0, last);
                heap.pop().unwrap().0
            }
        };
        Self::sift_down(&self.cmp, heap, 0);
        Ok(Some(out))
    }
}

impl<T: SpillCodec, C: Fn(&T, &T) -> Ordering> Iterator for SortedIter<T, C> {
    type Item = Result<T, MarkDupError>;

    fn next(&mut self) -> Option<Self::Item> {
        let next = match self.cancel.check_every(self.returned) {
            Err(e) => Err(e),
            Ok(()) => match &mut self.source {
                Source::Memory(it) => Ok(it.next()),
                Source::Merge { .. } => self.next_merged(),
            },
        };
        self.returned += 1;
        match next {
            Ok(Some(t)) => Some(Ok(t)),
            Ok(None) => None,
            Err(e) => {
                // Stop after an error: drop remaining state.
                match &mut self.source {
                    Source::Merge { heap, .. } => heap.clear(),
                    Source::Memory(it) => *it = Vec::new().into_iter(),
                }
                Some(Err(e))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read_ends::compare_md;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
    }

    fn random_ends(n: usize) -> Vec<ReadEnds> {
        let mut r = Rng(0x9E3779B97F4A7C15);
        (0..n)
            .map(|i| ReadEnds {
                library_id: (r.next() % 3) as i16,
                orientation: (r.next() % 2) as i8,
                read1_reference_index: (r.next() % 5) as i32,
                read1_coordinate: (r.next() % 200) as i32,
                read2_reference_index: (r.next() % 5) as i32 - 1,
                read2_coordinate: (r.next() % 200) as i32,
                read_group: (r.next() % 4) as i16,
                tile: (r.next() % 3) as i16 - 1,
                x: (r.next() % 10) as i32 - 1,
                y: (r.next() % 10) as i32 - 1,
                score: (r.next() % 1000) as i16,
                read1_index_in_file: i as i64,
                read2_index_in_file: -(r.next() as i64 % 100),
            })
            .collect()
    }

    fn dir_entries(p: &std::path::Path) -> usize {
        std::fs::read_dir(p).unwrap().count()
    }

    #[test]
    fn sorts_in_memory() {
        let tmp = tempfile::tempdir().unwrap();
        let items = random_ends(500);
        let mut s: ExternalSorter<ReadEnds> =
            ExternalSorter::new(10_000, &[tmp.path().to_path_buf()], compare_md);
        for e in &items {
            s.add(*e).unwrap();
        }
        let out: Vec<_> = s.finish().unwrap().map(|r| r.unwrap()).collect();
        let mut expect = items;
        expect.sort_by(compare_md);
        assert_eq!(out, expect);
        assert_eq!(dir_entries(tmp.path()), 0, "never touches disk");
    }

    #[test]
    fn sorts_with_spills_equals_in_memory() {
        let tmp = tempfile::tempdir().unwrap();
        let items = random_ends(100_000);
        let mut s: ExternalSorter<ReadEnds> = ExternalSorter::new(
            1_000,
            &[tmp.path().to_path_buf()],
            compare_md as FnCmp<ReadEnds>,
        );
        for e in &items {
            s.add(*e).unwrap();
        }
        let it = s.finish().unwrap();
        assert_eq!(dir_entries(tmp.path()), 1);
        let out: Vec<_> = it.map(|r| r.unwrap()).collect();
        let mut expect = items;
        expect.sort_by(compare_md);
        assert_eq!(out, expect);
        assert_eq!(dir_entries(tmp.path()), 0);
    }

    #[test]
    fn i64_indexes_sorted() {
        let tmp = tempfile::tempdir().unwrap();
        let mut r = Rng(12345);
        let items: Vec<i64> = (0..5_000).map(|_| r.next() as i64).collect();
        let mut s = ExternalSorter::new(300, &[tmp.path().to_path_buf()], |a: &i64, b: &i64| {
            a.cmp(b)
        });
        for v in &items {
            s.add(*v).unwrap();
        }
        let out: Vec<i64> = s.finish().unwrap().map(|r| r.unwrap()).collect();
        let mut expect = items;
        expect.sort();
        assert_eq!(out, expect);
    }

    struct FailAfter(u32);
    thread_local!(static BUDGET: std::cell::Cell<u32> = const { std::cell::Cell::new(0) });
    impl SpillCodec for FailAfter {
        fn encode(&self, w: &mut impl Write) -> std::io::Result<()> {
            let left = BUDGET.with(|b| {
                let v = b.get();
                b.set(v.saturating_sub(1));
                v
            });
            if left == 0 {
                return Err(std::io::Error::other("injected"));
            }
            w.write_all(&self.0.to_le_bytes())
        }
        fn decode(r: &mut impl Read) -> std::io::Result<Option<Self>> {
            let mut b = [0u8; 4];
            Ok(read_exact_or_eof(r, &mut b)?.then(|| FailAfter(u32::from_le_bytes(b))))
        }
    }

    #[test]
    fn spill_files_removed_on_drop() {
        // Dropped mid-iteration.
        let tmp = tempfile::tempdir().unwrap();
        let mut s =
            ExternalSorter::new(10, &[tmp.path().to_path_buf()], |a: &i64, b: &i64| a.cmp(b));
        for v in (0..100i64).rev() {
            s.add(v).unwrap();
        }
        let mut it = s.finish().unwrap();
        assert_eq!(it.next().unwrap().unwrap(), 0);
        assert_eq!(dir_entries(tmp.path()), 1);
        drop(it);
        assert_eq!(dir_entries(tmp.path()), 0);

        // Sorter dropped without finishing.
        let mut s =
            ExternalSorter::new(10, &[tmp.path().to_path_buf()], |a: &i64, b: &i64| a.cmp(b));
        for v in 0..25i64 {
            s.add(v).unwrap();
        }
        assert_eq!(dir_entries(tmp.path()), 1);
        drop(s);
        assert_eq!(dir_entries(tmp.path()), 0);

        // Injected encode error during a spill.
        BUDGET.with(|b| b.set(15));
        let mut s = ExternalSorter::new(10, &[tmp.path().to_path_buf()], |a: &FailAfter, b| {
            a.0.cmp(&b.0)
        });
        let mut failed = false;
        for v in 0..30u32 {
            if s.add(FailAfter(v)).is_err() {
                failed = true;
                break;
            }
        }
        assert!(failed);
        drop(s);
        assert_eq!(dir_entries(tmp.path()), 0);
    }

    #[test]
    fn cancel_stops_adding_and_merging_and_removes_spill_files() {
        use crate::cancel::{CancelFlag, CHECK_INTERVAL};
        let tmp = tempfile::tempdir().unwrap();
        let limit = CHECK_INTERVAL as i64 + 1;

        // While adding (and spilling).
        let cancel = CancelFlag::new();
        let mut s =
            ExternalSorter::new(10, &[tmp.path().to_path_buf()], |a: &i64, b: &i64| a.cmp(b))
                .with_cancel(cancel.clone());
        for v in 0..100i64 {
            s.add(v).unwrap();
        }
        assert_eq!(dir_entries(tmp.path()), 1);
        cancel.cancel();
        let r = (0..limit).try_for_each(|v| s.add(v));
        assert!(matches!(r, Err(MarkDupError::Interrupted)), "{r:?}");
        drop(s);
        assert_eq!(dir_entries(tmp.path()), 0);

        // While merging spilled runs, and while iterating an in-memory sort.
        for max_in_ram in [10, 1_000_000] {
            let cancel = CancelFlag::new();
            let mut s = ExternalSorter::new(
                max_in_ram,
                &[tmp.path().to_path_buf()],
                |a: &i64, b: &i64| a.cmp(b),
            )
            .with_cancel(cancel.clone());
            for v in 0..3 * limit {
                s.add(v).unwrap();
            }
            let mut it = s.finish().unwrap();
            assert_eq!(it.next().unwrap().unwrap(), 0);
            cancel.cancel();
            let mut interrupted = false;
            for item in it.by_ref().take(limit as usize) {
                if matches!(item, Err(MarkDupError::Interrupted)) {
                    interrupted = true;
                    break;
                }
            }
            assert!(interrupted, "max_in_ram {max_in_ram}");
            assert!(it.next().is_none(), "iteration ends after the error");
            drop(it);
            assert_eq!(dir_entries(tmp.path()), 0);
        }
    }

    #[test]
    fn unwritable_tmp_dir_errors() {
        let tmp = tempfile::tempdir().unwrap();
        let not_a_dir = tmp.path().join("file");
        std::fs::write(&not_a_dir, b"x").unwrap();
        let mut s = ExternalSorter::new(
            2,
            &[not_a_dir, tmp.path().join("missing")],
            |a: &i64, b: &i64| a.cmp(b),
        );
        let r: Result<(), MarkDupError> = (0..5i64).try_for_each(|v| s.add(v));
        assert!(matches!(r, Err(MarkDupError::Io(_))));
    }

    fn t(n: usize) -> Threads {
        Threads::new(n).unwrap()
    }

    thread_local!(static MARKED: std::cell::Cell<bool> = const { std::cell::Cell::new(false) });

    fn on_marked_thread() -> bool {
        MARKED.with(std::cell::Cell::get)
    }

    /// Runs `f` on a new thread marked as the caller (`on_marked_thread`).
    fn on_caller_thread(f: impl FnOnce() + Send + 'static) {
        std::thread::spawn(move || {
            MARKED.with(|m| m.set(true));
            f()
        })
        .join()
        .unwrap();
    }

    /// Defines an `i64` wrapper whose spill encoding calls `$on_encode` first.
    macro_rules! probe_type {
        ($name:ident, $on_encode:expr) => {
            #[derive(Clone, Copy, Debug, PartialEq, Eq)]
            struct $name(i64);
            impl SpillCodec for $name {
                fn encode(&self, w: &mut impl Write) -> std::io::Result<()> {
                    let on_encode: fn() -> std::io::Result<()> = $on_encode;
                    on_encode()?;
                    self.0.encode(w)
                }
                fn decode(r: &mut impl Read) -> std::io::Result<Option<Self>> {
                    Ok(i64::decode(r)?.map($name))
                }
            }
        };
    }

    fn sorted_values<T: SpillCodec, C: Fn(&T, &T) -> Ordering>(s: ExternalSorter<T, C>) -> Vec<T> {
        s.finish().unwrap().map(|r| r.unwrap()).collect()
    }

    fn shuffled(n: i64) -> Vec<i64> {
        let mut r = Rng(0xDEADBEEF);
        let mut v: Vec<i64> = (0..n).collect();
        for i in (1..v.len()).rev() {
            v.swap(i, (r.next() % (i as u64 + 1)) as usize);
        }
        v
    }

    /// Full buffers are sorted and spilled on a background thread; the result is the in-memory
    /// sort at every thread count, and the spill directory is removed afterwards.
    #[test]
    fn background_spill_sort_identical() {
        let items = random_ends(100_000);
        let mut expect = items.clone();
        expect.sort_by(compare_md);
        for n in [1, 2, 4, 8] {
            let tmp = tempfile::tempdir().unwrap();
            let mut s: ExternalSorter<ReadEnds> = ExternalSorter::new(
                1_000,
                &[tmp.path().to_path_buf()],
                compare_md as FnCmp<ReadEnds>,
            )
            .with_threads(t(n));
            for e in &items {
                s.add(*e).unwrap();
            }
            let it = s.finish().unwrap();
            assert_eq!(dir_entries(tmp.path()), 1);
            let out: Vec<_> = it.map(|r| r.unwrap()).collect();
            assert!(out == expect, "{n} threads");
            assert_eq!(dir_entries(tmp.path()), 0);
        }

        // With more than one thread the runs are written on another thread; with one, not.
        static OFF_CALLER: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        probe_type!(Spilled, || {
            if !on_marked_thread() {
                OFF_CALLER.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            }
            Ok(())
        });
        for (n, off_caller) in [(1, false), (4, true)] {
            on_caller_thread(move || {
                OFF_CALLER.store(0, std::sync::atomic::Ordering::SeqCst);
                let mut s = ExternalSorter::new(100, &[], |a: &Spilled, b: &Spilled| a.0.cmp(&b.0))
                    .with_threads(t(n));
                for v in shuffled(2_000) {
                    s.add(Spilled(v)).unwrap();
                }
                let out = sorted_values(s);
                assert!(out.iter().map(|v| v.0).eq(0..2_000));
                let off = OFF_CALLER.load(std::sync::atomic::Ordering::SeqCst);
                assert_eq!(
                    off > 0,
                    off_caller,
                    "{n} threads: {off} items written off the caller"
                );
            });
        }
    }

    /// At most one spill is in flight: the next full buffer waits for it (memory stays within
    /// two buffers).
    #[test]
    fn at_most_one_spill_in_flight() {
        use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
        static ACTIVE: AtomicUsize = AtomicUsize::new(0);
        static MOST: AtomicUsize = AtomicUsize::new(0);
        static WRITTEN: AtomicUsize = AtomicUsize::new(0);
        probe_type!(Slow, || {
            let now = ACTIVE.fetch_add(1, SeqCst) + 1;
            MOST.fetch_max(now, SeqCst);
            if WRITTEN.fetch_add(1, SeqCst).is_multiple_of(50) {
                std::thread::sleep(std::time::Duration::from_micros(200));
            }
            ACTIVE.fetch_sub(1, SeqCst);
            Ok(())
        });
        let mut s =
            ExternalSorter::new(200, &[], |a: &Slow, b: &Slow| a.0.cmp(&b.0)).with_threads(t(8));
        for v in shuffled(5_000) {
            s.add(Slow(v)).unwrap();
        }
        assert!(sorted_values(s).iter().map(|v| v.0).eq(0..5_000));
        assert!(WRITTEN.load(SeqCst) >= 4_800);
        assert_eq!(MOST.load(SeqCst), 1, "two spills were written at once");
    }

    /// The last buffer is sorted as several chunks in parallel and merged (with the spilled runs,
    /// if any): the same order as one in-memory sort, for any count of items and threads.
    #[test]
    fn parallel_final_sort_identical() {
        let items = random_ends(100_000);
        for n in [1, 2, 3, 8, 16] {
            for max_in_ram in [1_000_000, 30_000] {
                for len in [0, 1, 5, 9_000, 100_000] {
                    let tmp = tempfile::tempdir().unwrap();
                    let mut s: ExternalSorter<ReadEnds> = ExternalSorter::new(
                        max_in_ram,
                        &[tmp.path().to_path_buf()],
                        compare_md as FnCmp<ReadEnds>,
                    )
                    .with_threads(t(n));
                    for e in &items[..len] {
                        s.add(*e).unwrap();
                    }
                    let out = sorted_values(s);
                    let mut expect = items[..len].to_vec();
                    expect.sort_by(compare_md);
                    assert!(
                        out == expect,
                        "{n} threads, {max_in_ram} in RAM, {len} items"
                    );
                    assert_eq!(dir_entries(tmp.path()), 0);
                }
            }
        }

        // The final sort compares on other threads with more than one thread, never with one.
        static OFF_CALLER: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
        fn cmp_probe(a: &i64, b: &i64) -> Ordering {
            if !on_marked_thread() {
                OFF_CALLER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            a.cmp(b)
        }
        for (n, off_caller) in [(1, false), (4, true)] {
            on_caller_thread(move || {
                OFF_CALLER.store(0, std::sync::atomic::Ordering::SeqCst);
                let mut s =
                    ExternalSorter::new(1 << 20, &[], cmp_probe as FnCmp<i64>).with_threads(t(n));
                for v in shuffled(100_000) {
                    s.add(v).unwrap();
                }
                assert!(sorted_values(s).into_iter().eq(0..100_000));
                let off = OFF_CALLER.load(std::sync::atomic::Ordering::SeqCst);
                assert_eq!(
                    off > 0,
                    off_caller,
                    "{n} threads: {off} comparisons off the caller"
                );
            });
        }
    }

    /// With threads: cancelling while a spill is written, a failed background spill and dropping
    /// the sorter with a spill in flight all leave the spill directory removed.
    #[test]
    fn threaded_cancel_errors_and_drop_remove_spill_files() {
        use crate::cancel::CHECK_INTERVAL;
        use std::sync::atomic::{AtomicU32, Ordering::SeqCst};
        let tmp = tempfile::tempdir().unwrap();

        // Cancel: adding (and spilling in the background) stops with Interrupted.
        let cancel = CancelFlag::new();
        let mut s =
            ExternalSorter::new(10, &[tmp.path().to_path_buf()], |a: &i64, b: &i64| a.cmp(b))
                .with_cancel(cancel.clone())
                .with_threads(t(4));
        for v in 0..100i64 {
            s.add(v).unwrap();
        }
        cancel.cancel();
        let r = (0..3 * CHECK_INTERVAL as i64).try_for_each(|v| s.add(v));
        assert!(matches!(r, Err(MarkDupError::Interrupted)), "{r:?}");
        drop(s);
        assert_eq!(dir_entries(tmp.path()), 0);

        // A spill that fails on the background thread is reported by a later add or finish.
        static BUDGET: AtomicU32 = AtomicU32::new(15);
        probe_type!(Failing, || {
            if BUDGET
                .try_update(SeqCst, SeqCst, |b| b.checked_sub(1))
                .is_err()
            {
                return Err(std::io::Error::other("injected"));
            }
            Ok(())
        });
        let mut s = ExternalSorter::new(10, &[tmp.path().to_path_buf()], |a: &Failing, b| {
            a.0.cmp(&b.0)
        })
        .with_threads(t(4));
        let added = (0..1_000i64).try_for_each(|v| s.add(Failing(v)));
        let failed = match added {
            Err(e) => {
                drop(s);
                e
            }
            Ok(()) => s.finish().err().expect("the injected error"),
        };
        assert!(failed.to_string().contains("injected"), "{failed}");
        assert_eq!(dir_entries(tmp.path()), 0);

        // Dropped while a (slow) spill is being written: joined, then the directory removed.
        probe_type!(Sleepy, || {
            std::thread::sleep(std::time::Duration::from_micros(100));
            Ok(())
        });
        let mut s = ExternalSorter::new(500, &[tmp.path().to_path_buf()], |a: &Sleepy, b| {
            a.0.cmp(&b.0)
        })
        .with_threads(t(4));
        for v in 0..500 {
            s.add(Sleepy(v)).unwrap();
        }
        drop(s);
        assert_eq!(dir_entries(tmp.path()), 0);
        std::thread::sleep(std::time::Duration::from_millis(100));
        assert_eq!(dir_entries(tmp.path()), 0, "nothing written after the drop");
    }

    #[test]
    fn falls_back_to_next_writable_dir() {
        let tmp = tempfile::tempdir().unwrap();
        let mut s = ExternalSorter::new(
            2,
            &[tmp.path().join("missing"), tmp.path().to_path_buf()],
            |a: &i64, b: &i64| a.cmp(b),
        );
        for v in [3i64, 1, 2, 0] {
            s.add(v).unwrap();
        }
        let out: Vec<i64> = s.finish().unwrap().map(|r| r.unwrap()).collect();
        assert_eq!(out, vec![0, 1, 2, 3]);
    }
}
