//! The chunked reader (`rgatk_hc::chunked`) on worker threads, for tests: the run's regions
//! through `par::run_ordered_with_side` with `find_regions_chunked` as the reader, at a given
//! worker count, chunking and generator mode.
#![allow(dead_code)]

use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference::Reference;
use rgatk_common::threads::Threads;
use rgatk_hc::chunked::{find_regions_chunked, ChunkStats, Chunking, FrontEnd};
use rgatk_hc::par::{run_ordered_with_side, ResultBytes, RngMode, RngTurn, Window};
use rgatk_hc::regions::AssemblyRegion;
use rgatk_hc::{HcError, Interval, ReadSource, ReaderHooks, RegionRunStats};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

/// A test result for the ordered stage, weighed at its inline size.
pub struct Held<T>(pub T);

impl<T> ResultBytes for Held<T> {
    fn result_bytes(&self) -> usize {
        std::mem::size_of::<T>()
    }
}

/// The chunkings every threaded test runs at: every bound at its smallest (one position per
/// chunk, one chunk in flight, one position and one read of run-ahead), two-position chunks,
/// and the defaults.
pub const CHUNKINGS: [(&str, Chunking); 3] = [
    (
        "tiny",
        Chunking {
            positions: 1,
            chunks_in_flight: 1,
            ahead_positions: 1,
            ahead_reads: 1,
        },
    ),
    (
        "two",
        Chunking {
            positions: 2,
            chunks_in_flight: 0,
            ahead_positions: 0,
            ahead_reads: 0,
        },
    ),
    (
        "default",
        Chunking {
            positions: 0,
            chunks_in_flight: 0,
            ahead_positions: 0,
            ahead_reads: 0,
        },
    ),
];

/// The regions of `intervals` through the chunked reader on `workers` worker threads: `work` on
/// the workers for every region (none bypasses them), `ordered` on the calling thread in region
/// order, the run's generator seeded `GATK_RANDOM_SEED` and drawn from as `mode` says. Returns
/// the reader's statistics and the generator after the run.
#[allow(clippy::too_many_arguments)]
pub fn regions_on_threads<R: Send + ResultBytes>(
    source: &mut ReadSource,
    reference: &Reference,
    intervals: &[Interval],
    ploidy: usize,
    workers: usize,
    chunking: Chunking,
    mode: RngMode,
    hooks: &mut ReaderHooks<'_>,
    work: impl Fn(&AssemblyRegion) -> Result<R, HcError> + Sync,
    ordered: impl FnMut(R, RngTurn<'_>) -> Result<(), HcError>,
) -> Result<(RegionRunStats, ChunkStats, JavaRandom), HcError> {
    let ((stats, chunks), rng, _) = run_ordered_with_side(
        Threads::new(workers).expect("at least one worker"),
        &CancelFlag::new(),
        JavaRandom::new(GATK_RANDOM_SEED),
        mode,
        Window::default(),
        |rng, sink, side| {
            find_regions_chunked(
                source,
                reference,
                intervals,
                ploidy,
                rng,
                sink,
                &FrontEnd {
                    side,
                    chunking,
                    mode,
                },
                hooks,
            )
        },
        |_: &AssemblyRegion| None,
        |region: &AssemblyRegion, _| work(region),
        ordered,
    )?;
    Ok((stats, chunks, rng))
}
