//! Peak RSS of per-container work growing and freeing large blocks, under the rgatk binary's
//! global allocator (`rgatk_markdup::allocator::CopyLargeRealloc`, registered by the rgatk
//! library).
//!
//! CRAM decoding grows large buffers from small for every container (noodles' per-slice feature
//! vector reached 49 MB per 10,000-record container on a substitution-heavy CRAM). On macOS the
//! system allocator kept each container's final blocks resident well after they were freed (peak
//! RSS 1.7 GB at 1 thread for a 10.6 MB CRAM whose decoding never had more than 62 MB live). This
//! test repeats that pattern inside `allocator::per_container`, as `input::decode_container`
//! runs: 40 chains of doubling reallocations from 64 KiB to 64 MiB, each freed, so at most 96 MiB
//! is live at any time. Its own binary: RSS is per process. Measured with `ps` (no FFI).
#![cfg(unix)]

// The allocator under test is registered by the rgatk library.
extern crate rgatk;

use rgatk_markdup::allocator::per_container;

use std::alloc::{alloc, dealloc, realloc, Layout};
use std::hint::black_box;

/// This process's resident set size in bytes, as `ps` reports it (KiB on macOS and Linux).
fn rss() -> u64 {
    let out = std::process::Command::new("ps")
        .args(["-o", "rss=", "-p", &std::process::id().to_string()])
        .output()
        .expect("ps runs");
    assert!(out.status.success(), "ps failed");
    let kib: u64 = String::from_utf8(out.stdout)
        .unwrap()
        .trim()
        .parse()
        .expect("ps prints the RSS in KiB");
    kib * 1024
}

#[test]
fn freed_reallocated_blocks_do_not_stay_resident() {
    const START: usize = 64 << 10;
    const END: usize = 64 << 20;
    const CHAINS: usize = 40;
    for chain in 0..CHAINS {
        per_container(|| one_chain(chain as u8, START, END));
    }
    // Right after the chains, with nothing of them live: blocks kept resident after being freed
    // (up to ~64 MiB a chain) are still there, the kernel reclaims them only later.
    let resident = rss();
    assert!(
        resident < 256 << 20,
        "RSS {} MiB after {CHAINS} freed realloc chains to {} MiB",
        resident >> 20,
        END >> 20
    );
}

/// Grows a block from `start` to `end` bytes by doubling reallocations, filling it with `fill`
/// and checking that the contents move with it, then frees it.
fn one_chain(fill: u8, start: usize, end: usize) {
    let mut size = start;
    let mut p = unsafe { alloc(Layout::from_size_align(size, 8).unwrap()) };
    assert!(!p.is_null());
    unsafe { p.write_bytes(fill, size) };
    while size < end {
        let new = size * 2;
        p = unsafe { realloc(p, Layout::from_size_align(size, 8).unwrap(), new) };
        assert!(!p.is_null());
        // The old contents moved with the block.
        let old = unsafe { std::slice::from_raw_parts(p, size) };
        assert!([0, size / 2, size - 1].iter().all(|&i| old[i] == fill));
        unsafe { p.add(size).write_bytes(fill, new - size) };
        black_box(p);
        size = new;
    }
    unsafe { dealloc(p, Layout::from_size_align(size, 8).unwrap()) };
}
