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

use crate::cancel::CancelFlag;
use crate::error::MarkDupError;
use crate::read_ends::ReadEnds;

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

/// Sorts items with at most `max_in_ram` held in memory; excess spills to disk.
///
/// The comparator must be a total order on distinct items (no two different items compare
/// equal): runs are sorted with an unstable sort, so ties would come out in arbitrary order.
/// `compare_md` ends on `read1IndexInFile`, unique per record, and `i64::cmp` is total.
///
/// With [`ExternalSorter::with_cancel`], adding, spilling and the sorted iteration poll the flag
/// every `cancel::CHECK_INTERVAL` items and fail with `Interrupted`; dropping the sorter or the
/// iterator then removes the spill directory.
pub struct ExternalSorter<T: SpillCodec, C: Fn(&T, &T) -> Ordering = FnCmp<T>> {
    max_in_ram: usize,
    tmp_dirs: Vec<PathBuf>,
    cmp: C,
    buf: Vec<T>,
    /// Created lazily on first spill; removed when dropped.
    dir: Option<tempfile::TempDir>,
    runs: Vec<PathBuf>,
    cancel: CancelFlag,
    added: u64,
}

impl<T: SpillCodec, C: Fn(&T, &T) -> Ordering> ExternalSorter<T, C> {
    pub fn new(max_in_ram: usize, tmp_dirs: &[PathBuf], cmp: C) -> Self {
        let max_in_ram = max_in_ram.max(1);
        ExternalSorter {
            max_in_ram,
            tmp_dirs: tmp_dirs.to_vec(),
            cmp,
            buf: Vec::with_capacity(max_in_ram.min(1 << 16)),
            dir: None,
            runs: Vec::new(),
            cancel: CancelFlag::default(),
            added: 0,
        }
    }

    /// Polls `cancel` while adding, spilling and iterating.
    pub fn with_cancel(mut self, cancel: CancelFlag) -> Self {
        self.cancel = cancel;
        self
    }

    pub fn add(&mut self, item: T) -> Result<(), MarkDupError> {
        self.cancel.check_every(self.added)?;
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
        let n = self.runs.len();
        let path = self.ensure_dir()?.join(format!("run-{n}.bin"));
        let cmp = &self.cmp;
        self.buf.sort_unstable_by(|a, b| cmp(a, b));
        let mut w = BufWriter::with_capacity(1 << 20, File::create(&path)?);
        // Register before writing so a failed write is still cleaned by the dir drop.
        for (i, item) in self.buf.iter().enumerate() {
            self.cancel.check_every(i as u64)?;
            item.encode(&mut w)?;
        }
        w.flush()?;
        self.runs.push(path);
        self.buf.clear();
        Ok(())
    }

    pub fn finish(mut self) -> Result<SortedIter<T, C>, MarkDupError> {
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
        let mut readers = Vec::with_capacity(self.runs.len());
        for p in &self.runs {
            readers.push(BufReader::with_capacity(1 << 16, File::open(p)?));
        }
        let mut heap = Vec::with_capacity(readers.len());
        let mut it = SortedIter {
            cmp: self.cmp,
            source: Source::Merge {
                readers,
                heap: Vec::new(),
            },
            _dir: self.dir.take(),
            cancel: self.cancel,
            returned: 0,
        };
        for i in 0..it.reader_count() {
            if let Some(item) = it.read_run(i)? {
                heap.push((item, i));
            }
        }
        it.init_heap(heap);
        Ok(it)
    }
}

enum Source<T> {
    Memory(std::vec::IntoIter<T>),
    Merge {
        readers: Vec<BufReader<File>>,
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
    fn reader_count(&self) -> usize {
        match &self.source {
            Source::Merge { readers, .. } => readers.len(),
            Source::Memory(_) => 0,
        }
    }

    fn read_run(&mut self, i: usize) -> Result<Option<T>, MarkDupError> {
        match &mut self.source {
            Source::Merge { readers, .. } => Ok(T::decode(&mut readers[i])?),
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
        let Source::Merge { readers, heap } = &mut self.source else {
            return Ok(None);
        };
        if heap.is_empty() {
            return Ok(None);
        }
        let run = heap[0].1;
        let next = T::decode(&mut readers[run])?;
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
        let mut s: ExternalSorter<ReadEnds> =
            ExternalSorter::new(1_000, &[tmp.path().to_path_buf()], compare_md);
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
