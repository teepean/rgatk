//! A global allocator for the rgatk binary (registered by the rgatk library): the system
//! allocator, except that inside `per_container` a reallocation involving a block of 1 MiB or
//! more is done as allocate, copy, free.
//!
//! Decoding a CRAM container grows large buffers from small: noodles builds each slice's read
//! features in a vector that starts at the record count and doubles, reaching 49 MB per
//! 10,000-record container on a substitution-heavy CRAM, and the container's BAM records are
//! collected the same way (`input::decode_container`). The system allocator on macOS grows such
//! a block in place or moves it, and the final block, freed when the container is done, then
//! stays resident until the kernel reclaims it, well after it was freed: the next container's
//! buffers start small again and never ask for a block that size. Peak RSS reached 1.7 GB at one
//! thread (2.5 GB at ten) on a 10.6 MB CRAM whose decoding never had more than 62 MB live (580 MB
//! at ten threads), and it grew with the decoding rate, up to about 3 GB.
//!
//! Grown by allocate, copy, free instead, every container asks for the same sequence of block
//! sizes, and blocks that are freed are reused for those sizes: peak RSS stays near what is live
//! (130 MB). Only per-container work runs that way: a buffer that grows once and lives long (the
//! read-ends sorter's, up to 112 MB on the 10 Mb gate) is grown in place by the system allocator
//! without holding its old and new block at once, and copying it doubled the gate's peak RSS.
//! Chains of reallocations ending below about 4 MB were not kept resident; 1 MiB leaves a margin,
//! and copying a block of that size costs less than having filled it.
use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;

/// Inside `per_container`, reallocations from or to blocks of at least this many bytes allocate,
/// copy and free.
pub const COPY_REALLOC_FROM: usize = 1 << 20;

thread_local! {
    /// How many `per_container` calls are running on this thread.
    static PER_CONTAINER: Cell<u32> = const { Cell::new(0) };
}

/// Runs `f`, one container's work, with large reallocations on this thread done as allocate,
/// copy, free (when `CopyLargeRealloc` is the global allocator; see the module documentation).
pub fn per_container<T>(f: impl FnOnce() -> T) -> T {
    struct Leave;
    impl Drop for Leave {
        fn drop(&mut self) {
            PER_CONTAINER.with(|n| n.set(n.get() - 1));
        }
    }
    PER_CONTAINER.with(|n| n.set(n.get() + 1));
    let _leave = Leave;
    f()
}

/// Whether this thread is inside `per_container`.
pub fn in_per_container() -> bool {
    // try_with: false while the thread's locals are being torn down.
    PER_CONTAINER.try_with(|n| n.get() > 0).unwrap_or(false)
}

/// See the module documentation.
pub struct CopyLargeRealloc;

unsafe impl GlobalAlloc for CopyLargeRealloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        System.alloc(layout)
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        System.alloc_zeroed(layout)
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        System.dealloc(ptr, layout)
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        if layout.size().max(new_size) < COPY_REALLOC_FROM || !in_per_container() {
            return System.realloc(ptr, layout, new_size);
        }
        // SAFETY: the caller guarantees that `new_size`, rounded up to `layout.align()`, does not
        // overflow `isize` (`GlobalAlloc::realloc`), so this is a valid layout; the new block
        // takes over the first `min(old, new)` bytes of `ptr`, which is then freed.
        let new_layout = Layout::from_size_align_unchecked(new_size, layout.align());
        let new_ptr = System.alloc(new_layout);
        if !new_ptr.is_null() {
            std::ptr::copy_nonoverlapping(ptr, new_ptr, layout.size().min(new_size));
            System.dealloc(ptr, layout);
        }
        new_ptr
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Grows and shrinks a block across `COPY_REALLOC_FROM`, with several alignments, through
    /// `CopyLargeRealloc` directly, inside and outside `per_container`: the contents up to the
    /// smaller size move with it.
    #[test]
    fn realloc_keeps_contents_across_the_threshold() {
        let a = CopyLargeRealloc;
        let fill = |p: *mut u8, n: usize| {
            for i in 0..n {
                unsafe { *p.add(i) = (i % 251) as u8 };
            }
        };
        let check =
            |p: *const u8, n: usize| (0..n).all(|i| unsafe { *p.add(i) } == (i % 251) as u8);
        let sizes = [
            1000,
            COPY_REALLOC_FROM - 1,
            COPY_REALLOC_FROM,
            3 * COPY_REALLOC_FROM + 5,
            COPY_REALLOC_FROM + 1,
            10,
        ];
        for scoped in [false, true] {
            for align in [1, 8, 4096] {
                let run = || {
                    let mut layout = Layout::from_size_align(sizes[0], align).unwrap();
                    let mut p = unsafe { a.alloc(layout) };
                    assert!(!p.is_null());
                    fill(p, sizes[0]);
                    for &size in &sizes[1..] {
                        p = unsafe { a.realloc(p, layout, size) };
                        assert!(!p.is_null());
                        assert_eq!(p as usize % align, 0, "alignment {align}");
                        assert!(
                            check(p, layout.size().min(size)),
                            "{} -> {size}",
                            layout.size()
                        );
                        layout = Layout::from_size_align(size, align).unwrap();
                        fill(p, size);
                    }
                    unsafe { a.dealloc(p, layout) };
                };
                if scoped {
                    per_container(run);
                } else {
                    run();
                }
            }
        }
    }

    #[test]
    fn per_container_nests_and_unwinds() {
        assert!(!in_per_container());
        per_container(|| {
            assert!(in_per_container());
            per_container(|| assert!(in_per_container()));
            assert!(in_per_container());
        });
        assert!(!in_per_container());
        let panicked = std::panic::catch_unwind(|| per_container(|| panic!("inside")));
        assert!(panicked.is_err());
        assert!(!in_per_container());
        std::thread::spawn(|| assert!(!in_per_container()))
            .join()
            .unwrap();
    }

    #[test]
    fn alloc_zeroed_is_zeroed() {
        let a = CopyLargeRealloc;
        let layout = Layout::from_size_align(2 * COPY_REALLOC_FROM, 16).unwrap();
        let p = unsafe { a.alloc_zeroed(layout) };
        assert!(!p.is_null());
        assert!((0..layout.size()).all(|i| unsafe { *p.add(i) } == 0));
        unsafe { a.dealloc(p, layout) };
    }
}
