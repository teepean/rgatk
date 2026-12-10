//! HaplotypeCaller's regions on worker threads with GATK's exact random-number sequence.
//!
//! GATK runs the traversal on one thread with one `java.util.Random` (`Utils.getRandomGenerator()`,
//! seeded 47382911). Two users draw from it: the positional downsampler (`nextInt`, when a read
//! is pulled) and the QD annotation's fix-up (`nextGaussian`, when region i is applied, which is
//! after region i+1 has been loaded). [`run_ordered`] spreads the pure region stage over threads
//! and keeps that sequence exactly, without speculating:
//!
//! - one **reader** thread runs the traversal (`find_regions`), pulling reads and handing out
//!   regions in order, numbered 0, 1, 2, ...;
//! - `threads` **workers** run the region stage on the regions handed out, in any order; a
//!   region whose region stage is known to be empty (inactive, or without reads: the `bypass`
//!   of [`run_ordered`]) does not go to them, its empty result goes straight to the calling
//!   thread. The workers take the regions from one queue ([`crate::help`]), which also holds the
//!   units of heavy regions that their owners share: a worker without a region helps with those
//!   first;
//! - the **calling thread** puts the results back in region order and runs the ordered stage
//!   ([`RngTurn`]: the QD draws), then writes.
//!
//! [`SharedRandom`] is the one generator. The reader's draw (its [`ReaderRandom`] handle) waits
//! until the ordered stage has finished every region handed out so far, then draws under the
//! lock; the ordered stage draws for region k under the same lock and then marks k finished. A
//! downsampler draw made while region i+1 is loaded comes after the QD draws of regions 0..i-1
//! (all handed out before it, so waited for) and before those of region i (not yet handed out,
//! so the ordered stage cannot have reached it): GATK's order, for any thread count and any
//! worker timing.
//!
//! In GVCF mode ([`RngMode::ReaderOnly`]) the ordered stage never draws (GATK drops the QD
//! annotation there, and nothing else in the ordered stage draws), so the reader owns the
//! generator outright: its draws do not wait, and an [`RngTurn`] asked to draw panics.
//!
//! No wait can block forever. The ordered stage only waits for regions already handed out, which
//! the workers finish without needing anything else: a worker whose region shares its units
//! ([`crate::help::run_chunks`]) runs every unclaimed unit itself and waits only for units a
//! helper has claimed, and a helper running a unit waits for nothing (the argument is in
//! [`crate::help`]). An idle worker waits on the queue only for a job, a help unit, or its end
//! (the queue closed with no job left and no region running, or the run stopped). The reader
//! waits only for the ordered stage to pass regions already handed out (for a draw: all of them;
//! for room in the window: at most [`total_window`] handed out and not yet through it), or for a
//! worker to be done with a region already handed out (at most [`pool_window`] with the workers);
//! never for anything the reader itself has still to produce. When the run stops (the end, the
//! first error in region order, a reached panic, cancellation) the generator is marked stopped,
//! which wakes every waiting reader and lets it go on, and the queue is stopped, which drops the
//! regions not yet taken, wakes every waiting worker and ends the claims of shared units; the
//! reader then stops at its next region, every worker once its current region or unit is done,
//! and every thread is joined before returning.
use std::cell::Cell;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{self, RecvTimeoutError};
use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant};

use rgatk_common::cancel::CancelFlag;
use rgatk_common::panic::{catch_quietly, Caught};
use rgatk_common::threads::Threads;
use rgatk_java::random::JavaRandom;

use crate::help::{Helpers, Next, WorkQueue};
use crate::regions::{AssemblyRegion, RegionRunStats, RegionSink, RunRandom};
use crate::HcError;

/// How long the calling thread waits for a result before it looks at the cancel flag again.
const CANCEL_POLL: Duration = Duration::from_millis(50);

/// Who draws from the run's generator.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RngMode {
    /// VCF mode: the reader (downsampler) and the ordered stage (QD fix-up) both draw; a reader
    /// draw waits for the ordered stage to finish every region handed out.
    Barrier,
    /// GVCF mode: only the reader draws, without waiting; [`RngTurn::draw`] panics.
    ReaderOnly,
}

/// What the lock of [`SharedRandom`] holds.
struct RunState {
    /// The run's generator.
    rng: JavaRandom,
    /// The number of regions the ordered stage has finished.
    finished: u64,
    /// The regions with the workers (queued or being worked on).
    pooled: usize,
    /// How long the reader's draws waited for the ordered stage.
    draw_wait: Duration,
}

/// The run's one generator, shared by the reader (the downsampler's draws) and the ordered
/// stage (the QD fix-up draws), with the counts the reader waits on: regions finished by the
/// ordered stage, and regions with the workers.
pub struct SharedRandom {
    state: Mutex<RunState>,
    mode: RngMode,
    cv: Condvar,
    /// Set (under the lock) when the run stops: draws no longer wait.
    stopped: AtomicBool,
}

impl SharedRandom {
    /// `rng` with no region finished, in [`RngMode::Barrier`].
    pub fn new(rng: JavaRandom) -> Self {
        Self::with_mode(rng, RngMode::Barrier)
    }

    /// `rng` with no region finished, drawn from as `mode` says.
    pub fn with_mode(rng: JavaRandom, mode: RngMode) -> Self {
        SharedRandom {
            state: Mutex::new(RunState {
                rng,
                finished: 0,
                pooled: 0,
                draw_wait: Duration::ZERO,
            }),
            mode,
            cv: Condvar::new(),
            stopped: AtomicBool::new(false),
        }
    }

    /// The lock; a panic while it was held (the run is stopping then) does not matter here.
    fn lock(&self) -> MutexGuard<'_, RunState> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The reader's handle; `handed_out` is the number of regions the reader has handed out,
    /// which its sink keeps up to date.
    pub fn reader<'a>(&'a self, handed_out: &'a Cell<u64>) -> ReaderRandom<'a> {
        ReaderRandom {
            shared: self,
            handed_out,
        }
    }

    /// The ordered stage's turn for region `region`: every region before it must be finished.
    pub fn turn(&self, region: u64) -> RngTurn<'_> {
        RngTurn {
            shared: self,
            region,
            done: false,
        }
    }

    /// Waits until the ordered stage has finished `at_least` regions or the run stops; returns
    /// the lock.
    fn wait_finished(&self, at_least: u64) -> MutexGuard<'_, RunState> {
        let mut state = self.lock();
        while state.finished < at_least && !self.is_stopped() {
            state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
        }
        state
    }

    /// [`SharedRandom::wait_finished`] for a reader's draw: the time it waited, if it did, is
    /// added to [`SharedRandom::reader_draw_wait`].
    fn wait_for_draw(&self, at_least: u64) -> MutexGuard<'_, RunState> {
        let mut state = self.lock();
        if state.finished < at_least && !self.is_stopped() {
            let start = Instant::now();
            while state.finished < at_least && !self.is_stopped() {
                state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
            }
            state.draw_wait += start.elapsed();
        }
        state
    }

    /// How long the reader's draws have waited for the ordered stage ([`RngMode::Barrier`]).
    pub fn reader_draw_wait(&self) -> Duration {
        self.lock().draw_wait
    }

    /// Waits until fewer than `window` regions are with the workers, then counts one more; false
    /// (nothing counted) once the run stops.
    fn enter_pool(&self, window: usize) -> bool {
        let mut state = self.lock();
        while state.pooled >= window && !self.is_stopped() {
            state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
        }
        if self.is_stopped() {
            return false;
        }
        state.pooled += 1;
        true
    }

    /// A worker is done with a region (its reads are dropped): one less with the workers.
    fn leave_pool(&self) {
        let mut state = self.lock();
        state.pooled -= 1;
        drop(state);
        self.cv.notify_all();
    }

    /// Marks region `region` finished and wakes a waiting draw.
    fn finish(&self, mut state: MutexGuard<'_, RunState>, region: u64) {
        state.finished = state.finished.max(region + 1);
        drop(state);
        self.cv.notify_all();
    }

    /// Stops the run: a waiting draw wakes and no draw waits again.
    pub fn stop(&self) {
        let state = self.lock();
        self.stopped.store(true, Ordering::SeqCst);
        drop(state);
        self.cv.notify_all();
    }

    pub fn is_stopped(&self) -> bool {
        self.stopped.load(Ordering::SeqCst)
    }

    /// The number of regions the ordered stage has finished.
    pub fn finished(&self) -> u64 {
        self.lock().finished
    }
}

/// The reader's [`RunRandom`]: in [`RngMode::Barrier`] a draw waits until the ordered stage has
/// finished every region handed out (or the run stops), then draws under the lock; in
/// [`RngMode::ReaderOnly`] it draws at once.
pub struct ReaderRandom<'a> {
    shared: &'a SharedRandom,
    handed_out: &'a Cell<u64>,
}

impl RunRandom for ReaderRandom<'_> {
    fn next_int_bounded(&mut self, bound: i32) -> i32 {
        let mut state = match self.shared.mode {
            RngMode::Barrier => self.shared.wait_for_draw(self.handed_out.get()),
            RngMode::ReaderOnly => self.shared.lock(),
        };
        state.rng.next_int_bounded(bound)
    }
}

/// The ordered stage's turn for one region: [`RngTurn::draw`] runs its draws under the lock and
/// marks the region finished; dropping the turn without drawing marks it finished too.
pub struct RngTurn<'a> {
    shared: &'a SharedRandom,
    region: u64,
    done: bool,
}

impl RngTurn<'_> {
    /// Runs `f` with the generator, then marks the region finished. Panics in
    /// [`RngMode::ReaderOnly`], where the ordered stage must not draw.
    pub fn draw<T>(mut self, f: impl FnOnce(&mut JavaRandom) -> T) -> T {
        assert!(
            self.shared.mode == RngMode::Barrier,
            "the ordered stage drew from the generator in reader-only mode"
        );
        let mut state = self.shared.lock();
        debug_assert_eq!(state.finished, self.region, "regions finish in order");
        let out = f(&mut state.rng);
        self.done = true;
        self.shared.finish(state, self.region);
        out
    }
}

impl Drop for RngTurn<'_> {
    fn drop(&mut self) {
        if !self.done {
            let state = self.shared.lock();
            self.shared.finish(state, self.region);
        }
    }
}

/// The workers' queue: region jobs, numbered in region order.
type Jobs = WorkQueue<(u64, AssemblyRegion)>;

/// Stops the shared generator and the workers' queue when dropped, so a panic on the calling
/// thread also wakes the reader and the workers before the scope joins them.
struct StopOnDrop<'a> {
    shared: &'a SharedRandom,
    queue: &'a Jobs,
}

impl Drop for StopOnDrop<'_> {
    fn drop(&mut self) {
        self.shared.stop();
        self.queue.stop();
    }
}

/// What the threads of a [`run_ordered`] run did, beyond the traversal (`RGATK_HC_STATS`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct PoolStats {
    /// Regions whose units were shared with the helpers ([`crate::help::run_chunks`]).
    pub regions_shared: u64,
    /// Their units.
    pub units: u64,
    /// The units run by a worker other than the region's.
    pub units_by_helpers: u64,
    /// How long the reader's downsampler draws waited for the ordered stage (always zero in
    /// [`RngMode::ReaderOnly`]).
    pub reader_wait: Duration,
}

/// Why [`run_ordered`] stopped early: an error, or the panic of the region whose turn came.
enum Stop {
    Error(HcError),
    Panic(Caught),
}

/// What the reader or a worker sends the calling thread, at an index in region order.
enum Slot<R> {
    /// A region's result from the region stage, by a worker.
    Done(Result<R, HcError>),
    /// A bypassed region's result, from the reader.
    Bypassed(R),
    /// A panic on the reader or a worker.
    Panicked(Caught),
    /// The end of the traversal, at the index after the last region handed out.
    End(Result<RegionRunStats, HcError>),
}

/// The most regions with the workers (queued or being worked on): `max(64, 32 × threads)`.
/// These are the regions holding their reads (shared with their neighbours); a worker drops
/// them when it is done, so this bounds the reads in flight to a few hundred regions' worth (tens
/// of MB at 30x), while keeping every worker supplied.
pub fn pool_window(threads: Threads) -> usize {
    (32 * threads.get()).max(64)
}

/// The most regions handed out and not yet through the ordered stage, bypassed and worked-on
/// ones included: 65,536. A region's stage time is heavy-tailed (most take well under a
/// millisecond, a few take seconds), and the ordered stage cannot pass a slow region at the
/// head; meanwhile the reader and the other workers go on, and the regions they finish wait as
/// results, enough for the seconds a slow region takes at the reader's ~30,000 regions/s. In VCF
/// mode a finished region holds only its result (usually empty or a few records; reads only in a
/// `*` event's likelihoods), about a hundred bytes, so this is a few MB of waiting results. In
/// GVCF mode the result holds one item (at most 64 bytes) per position of the region, about
/// 19 KB for a 300-base region, so a full window is about 1.2 GB.
pub fn total_window(_threads: Threads) -> u64 {
    1 << 16
}

/// The traversal `read` on a reader thread, `work` (the region stage) on `threads` worker
/// threads, and `ordered` (the ordered stage and the output) on the calling thread in region
/// order, with `rng` as the run's one generator, drawn from as `mode` says (see the module
/// documentation). Returns the traversal's statistics, the generator after the run and what the
/// threads did.
///
/// `read` gets the reader's [`RunRandom`] and the sink to hand regions to (it is
/// `find_regions`); `ordered` gets each region's result with its [`RngTurn`]. `bypass` is called
/// on the reader for each region: `Some(result)` for a region whose `work` result is known
/// without working (it must equal what `work` would return), which then goes to `ordered`
/// without a worker. `work` gets the region and the [`Helpers`] of the run's workers, with which
/// it may share its units ([`crate::help::run_chunks`]). At most [`pool_window`] regions are
/// with the workers and at most [`total_window`] are handed out but not yet through `ordered`.
/// The first error in region order wins (an error of the traversal comes after every region
/// handed out before it); a panic on the reader or a worker is raised again on the calling
/// thread when its turn comes, and dropped if an earlier error ends the run first. `cancel` is
/// polled (`Interrupted`).
#[allow(clippy::too_many_arguments)]
pub fn run_ordered<R, Read, Bypass, Work, Ordered>(
    threads: Threads,
    cancel: &CancelFlag,
    rng: JavaRandom,
    mode: RngMode,
    read: Read,
    bypass: Bypass,
    work: Work,
    mut ordered: Ordered,
) -> Result<(RegionRunStats, JavaRandom, PoolStats), HcError>
where
    R: Send,
    Read: FnOnce(&mut dyn RunRandom, &mut RegionSink<'_>) -> Result<RegionRunStats, HcError> + Send,
    Bypass: Fn(&AssemblyRegion) -> Option<R> + Send,
    Work: Fn(&AssemblyRegion, &Helpers<'_>) -> Result<R, HcError> + Sync,
    Ordered: FnMut(R, RngTurn<'_>) -> Result<(), HcError>,
{
    let window = pool_window(threads);
    let total = total_window(threads);
    let shared = SharedRandom::with_mode(rng, mode);
    let shared = &shared;
    let queue = Jobs::new();
    let queue = &queue;
    let work = &work;
    let result = std::thread::scope(|scope| {
        let (done_tx, done_rx) = mpsc::channel::<(u64, Slot<R>)>();
        // Declared last, dropped first: stops the generator and the queue before anything else
        // goes.
        let stop_on_drop = StopOnDrop { shared, queue };

        let reader_done = done_tx.clone();
        scope.spawn(move || {
            let handed_out = Cell::new(0u64);
            let mut handle = shared.reader(&handed_out);
            let outcome = {
                let mut sink = |region: AssemblyRegion, index: u64| -> Result<(), HcError> {
                    debug_assert_eq!(index, handed_out.get());
                    if cancel.is_cancelled() || shared.is_stopped() {
                        return Err(HcError::Interrupted);
                    }
                    // Room in the whole window.
                    if index >= total {
                        drop(shared.wait_finished(index + 1 - total));
                        if shared.is_stopped() {
                            return Err(HcError::Interrupted);
                        }
                    }
                    if let Some(r) = bypass(&region) {
                        drop(region);
                        reader_done
                            .send((index, Slot::Bypassed(r)))
                            .map_err(|_| HcError::Interrupted)?;
                        handed_out.set(index + 1);
                        return Ok(());
                    }
                    // Room with the workers: freed when a worker is done with a region.
                    if !shared.enter_pool(window) {
                        return Err(HcError::Interrupted);
                    }
                    if !queue.push((index, region)) {
                        shared.leave_pool();
                        return Err(HcError::Interrupted);
                    }
                    handed_out.set(index + 1);
                    Ok(())
                };
                catch_quietly(|| read(&mut handle, &mut sink))
            };
            // No more regions: the workers end once every region is done.
            queue.close();
            let slot = match outcome {
                Ok(end) => Slot::End(end),
                Err(panic) => Slot::Panicked(panic),
            };
            let _ = reader_done.send((handed_out.get(), slot));
        });
        for _ in 0..threads.get() {
            let done_tx = done_tx.clone();
            scope.spawn(move || {
                let helpers = queue.helpers();
                while let Some(next) = queue.next() {
                    let (index, region) = match next {
                        Next::Help(task) => {
                            queue.help(&*task);
                            continue;
                        }
                        Next::Job(job) => job,
                    };
                    // A panic is handed on as the region's outcome: raised if its turn comes,
                    // dropped if the run stops before.
                    let slot = match catch_quietly(|| work(&region, &helpers)) {
                        Ok(r) => Slot::Done(r),
                        Err(panic) => Slot::Panicked(panic),
                    };
                    drop(region);
                    queue.job_done();
                    shared.leave_pool();
                    if done_tx.send((index, slot)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(done_tx);

        let mut pending: BTreeMap<u64, Slot<R>> = BTreeMap::new();
        let mut next = 0u64;
        let result = 'run: loop {
            if cancel.is_cancelled() {
                break 'run Err(Stop::Error(HcError::Interrupted));
            }
            match done_rx.recv_timeout(CANCEL_POLL) {
                Ok((index, slot)) => {
                    pending.insert(index, slot);
                    while let Some(slot) = pending.remove(&next) {
                        match slot {
                            Slot::Done(Ok(r)) => {
                                if let Err(e) = ordered(r, shared.turn(next)) {
                                    break 'run Err(Stop::Error(e));
                                }
                                next += 1;
                            }
                            Slot::Bypassed(r) => {
                                if let Err(e) = ordered(r, shared.turn(next)) {
                                    break 'run Err(Stop::Error(e));
                                }
                                next += 1;
                            }
                            Slot::Done(Err(e)) => break 'run Err(Stop::Error(e)),
                            Slot::Panicked(panic) => break 'run Err(Stop::Panic(panic)),
                            Slot::End(end) => break 'run end.map_err(Stop::Error),
                        }
                    }
                }
                Err(RecvTimeoutError::Timeout) => {}
                // The reader always sends its end before it finishes, and every region before
                // it is sent by a worker first: not reached.
                Err(RecvTimeoutError::Disconnected) => {
                    break 'run Err(Stop::Error(HcError::Internal(
                        "the region reader ended without sending its end".into(),
                    )));
                }
            }
        };
        // Stops the reader (no waits, no takers for its regions; it ends at its next region) and
        // the workers (the regions not taken are dropped, no more units are claimed, a waiting
        // worker ends, a busy one once its region or unit is done; nobody takes their results);
        // the scope joins them. Results of regions worked on ahead, panics included, are
        // dropped.
        drop(stop_on_drop);
        drop(done_rx);
        drop(pending);
        result
    });
    let counts = queue.counts();
    let pool = PoolStats {
        regions_shared: counts.regions_shared,
        units: counts.units,
        units_by_helpers: counts.units_by_helpers,
        reader_wait: shared.reader_draw_wait(),
    };
    match result {
        Ok(stats) => Ok((stats, shared_into_rng(shared), pool)),
        Err(Stop::Error(e)) => Err(e),
        Err(Stop::Panic(panic)) => panic.resume(),
    }
}

/// A copy of the generator's state after the run (the threads are joined).
fn shared_into_rng(shared: &SharedRandom) -> JavaRandom {
    shared.lock().rng.clone()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The reader's draw waits for the regions it has handed out, and no longer.
    #[test]
    fn a_reader_draw_waits_for_the_regions_handed_out() {
        let shared = SharedRandom::new(JavaRandom::new(7));
        let drawn = AtomicBool::new(false);
        let value = std::thread::scope(|scope| {
            let reader = scope.spawn(|| {
                let handed_out = Cell::new(2);
                let v = shared.reader(&handed_out).next_int_bounded(1000);
                drawn.store(true, Ordering::SeqCst);
                v
            });
            std::thread::sleep(Duration::from_millis(30));
            assert!(!drawn.load(Ordering::SeqCst), "drew before region 0");
            let g = shared.turn(0).draw(|rng| rng.next_gaussian());
            std::thread::sleep(Duration::from_millis(30));
            assert!(!drawn.load(Ordering::SeqCst), "drew before region 1");
            drop(shared.turn(1)); // a region without draws
            (g, reader.join().unwrap())
        });
        let mut replay = JavaRandom::new(7);
        assert_eq!(value.0.to_bits(), replay.next_gaussian().to_bits());
        assert_eq!(value.1, replay.next_int_bounded(1000));
        assert_eq!(shared.finished(), 2);
        // Nothing handed out: no wait.
        let none = Cell::new(2);
        assert_eq!(
            shared.reader(&none).next_int_bounded(1000),
            replay.next_int_bounded(1000)
        );
    }

    /// The reader waits for room with the workers: a worker done with a region frees it, and
    /// stopping the run ends the wait without counting.
    #[test]
    fn the_pool_window_waits_for_a_worker() {
        let shared = SharedRandom::new(JavaRandom::new(7));
        assert!(shared.enter_pool(2) && shared.enter_pool(2));
        let entered = AtomicBool::new(false);
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| {
                let ok = shared.enter_pool(2);
                entered.store(true, Ordering::SeqCst);
                ok
            });
            std::thread::sleep(Duration::from_millis(30));
            assert!(!entered.load(Ordering::SeqCst), "entered a full pool");
            shared.leave_pool();
            assert!(reader.join().unwrap());
        });
        assert_eq!(shared.lock().pooled, 2);
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| shared.enter_pool(2));
            std::thread::sleep(Duration::from_millis(20));
            shared.stop();
            assert!(!reader.join().unwrap(), "a stopped run counts nothing");
        });
        assert_eq!(shared.lock().pooled, 2);
    }

    /// Reader-only mode: the reader draws without waiting for the ordered stage, and a turn
    /// that draws panics (a turn dropped unused still finishes its region).
    #[test]
    fn reader_only_draws_do_not_wait_and_turns_cannot_draw() {
        let shared = SharedRandom::with_mode(JavaRandom::new(7), RngMode::ReaderOnly);
        let handed_out = Cell::new(5);
        let v = shared.reader(&handed_out).next_int_bounded(1000);
        assert_eq!(v, JavaRandom::new(7).next_int_bounded(1000));
        assert_eq!(shared.finished(), 0);
        drop(shared.turn(0));
        assert_eq!(shared.finished(), 1);
        let drew = catch_quietly(|| shared.turn(1).draw(|rng| rng.next_gaussian()));
        assert!(drew.is_err(), "a reader-only turn drew");
    }

    /// A reader's draw that waits for the ordered stage adds its wait to the reader's draw wait;
    /// a draw that need not wait, or one in reader-only mode, adds nothing.
    #[test]
    fn the_reader_draw_wait_is_timed() {
        let shared = SharedRandom::new(JavaRandom::new(7));
        shared.reader(&Cell::new(0)).next_int_bounded(10);
        assert_eq!(shared.reader_draw_wait(), Duration::ZERO);
        let start = Instant::now();
        std::thread::scope(|scope| {
            scope.spawn(|| {
                std::thread::sleep(Duration::from_millis(300));
                drop(shared.turn(0));
            });
            // Region 0 is handed out: this draw waits for the ordered stage to finish it.
            shared.reader(&Cell::new(1)).next_int_bounded(10);
        });
        let waited = shared.reader_draw_wait();
        assert!(
            waited > Duration::ZERO && waited <= start.elapsed(),
            "{waited:?}"
        );
        let only = SharedRandom::with_mode(JavaRandom::new(7), RngMode::ReaderOnly);
        only.reader(&Cell::new(5)).next_int_bounded(10);
        assert_eq!(only.reader_draw_wait(), Duration::ZERO);
    }

    /// Stopping the run wakes a waiting draw.
    #[test]
    fn stop_wakes_a_waiting_draw() {
        let shared = SharedRandom::new(JavaRandom::new(7));
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| {
                let handed_out = Cell::new(5);
                shared.reader(&handed_out).next_int_bounded(10)
            });
            std::thread::sleep(Duration::from_millis(20));
            shared.stop();
            reader.join().unwrap();
        });
        assert!(shared.is_stopped());
        assert_eq!(shared.finished(), 0);
    }
}
