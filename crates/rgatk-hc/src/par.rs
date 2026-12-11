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
//! The reader runs ahead of the ordered stage within a [`Window`]. Every result is weighed when
//! it is produced (its [`ResultBytes`] and the cost of its slot: by its worker, or by the reader
//! for a bypassed region) and counts as waiting until the ordered stage takes it; the reader
//! stops handing out regions while the waiting results are over a byte budget, or while a count
//! of regions handed out is not finished. So a slow region at the head holds back the ordered
//! stage but not the reader and the other workers, until the results queued behind it fill the
//! window. In VCF mode, whose results are mostly empty, the count is what bounds their memory
//! (at the default count, about 55–70 MiB of waiting results at worst); in GVCF mode, whose
//! results hold an item per position, the byte budget does. The output cannot depend on the
//! window: the results are still taken in region order.
//!
//! No wait can block forever. The ordered stage only waits for regions already handed out, which
//! the workers finish without needing anything else: a worker whose region shares its units
//! ([`crate::help::run_chunks`]) runs every unclaimed unit itself and waits only for units a
//! helper has claimed, and a helper running a unit waits for nothing (the argument is in
//! [`crate::help`]). An idle worker waits on the queue only for a job, a help unit, or its end
//! (the queue closed with no job left and no region running, or the run stopped). The reader
//! waits only for the ordered stage to pass regions already handed out, or for a worker to be
//! done with a region already handed out; never for anything the reader itself has still to
//! produce:
//!
//! - for a draw: until every region handed out is finished;
//! - for room in the window, before handing out region `index` ([`Window`]): while `index −
//!   finished` (the regions handed out and not finished) reaches the count cap, or while the
//!   waiting results are over the budget **and** some region handed out is not finished. Either
//!   way region `finished` is handed out, so it comes to the ordered stage without the reader (a
//!   worker finishes its region stage, or the reader has already sent its bypassed result, or
//!   the ordered stage holds it already), and the ordered stage finishes it, then the next, each
//!   take lowering the waiting bytes, until there is room or every region handed out is
//!   finished. Then nothing is left to wait for, and the reader goes on whatever the waiting
//!   bytes say: the budget is soft, and a result larger than all of it is admitted (it holds
//!   back only the regions after it, until the ordered stage takes it);
//! - for room with the workers: until fewer than [`pool_window`] regions are with them, which
//!   the workers finish without the reader.
//!
//! The wait for room in the window and with the workers is one wait, under the generator's lock,
//! and every change that can end it is made under that lock and notified: a region finished, a
//! worker done with a region, the waiting bytes coming back within the budget as the ordered
//! stage takes a result, the run stopping. When the run stops (the end, the first error in
//! region order, a reached panic, cancellation) the generator is marked stopped, which wakes
//! every waiting reader and lets it go on, and the queue is stopped, which drops the regions not
//! yet taken, wakes every waiting worker and ends the claims of shared units; the reader then
//! stops at its next region, every worker once its current region or unit is done, and every
//! thread is joined before returning.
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

use crate::help::{HelpCounts, Helpers, Next, WorkQueue};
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
    /// The bytes ([`ResultBytes`]) of the results produced and not yet taken by the ordered
    /// stage.
    waiting_bytes: usize,
    /// How long the reader's draws waited for the ordered stage.
    draw_wait: Duration,
}

/// The run's one generator, shared by the reader (the downsampler's draws) and the ordered
/// stage (the QD fix-up draws), with the counts the reader waits on: regions finished by the
/// ordered stage, regions with the workers, and the bytes of the results waiting for the
/// ordered stage.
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
                waiting_bytes: 0,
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

    /// Waits until the ordered stage has finished `at_least` regions or the run stops, for a
    /// reader's draw; returns the lock. The time it waited, if it did, is added to
    /// [`SharedRandom::reader_draw_wait`].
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

    /// Waits until region `index` may be handed out: room in `window` and, for a region to the
    /// workers (`pool` set), fewer than `pool` regions with them. Returns the lock, or None once
    /// the run stops.
    fn wait_for_room(
        &self,
        index: u64,
        window: Window,
        pool: Option<usize>,
    ) -> Option<MutexGuard<'_, RunState>> {
        let mut state = self.lock();
        loop {
            if self.is_stopped() {
                return None;
            }
            let pool_full = pool.is_some_and(|pool| state.pooled >= pool);
            if !pool_full && !window.holds_back(index, &state) {
                return Some(state);
            }
            state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
        }
    }

    /// Waits until fewer than `pool` regions are with the workers and `window` has room for
    /// region `index`, then counts one more with the workers; false (nothing counted) once the
    /// run stops.
    fn enter_pool(&self, pool: usize, index: u64, window: Window) -> bool {
        match self.wait_for_room(index, window, Some(pool)) {
            Some(mut state) => {
                state.pooled += 1;
                true
            }
            None => false,
        }
    }

    /// Waits until `window` has room for region `index`, whose result of `bytes` the reader made
    /// itself (a bypassed region), then counts the result as waiting; false (nothing counted)
    /// once the run stops.
    fn enter_waiting(&self, index: u64, window: Window, bytes: usize) -> bool {
        match self.wait_for_room(index, window, None) {
            Some(mut state) => {
                state.waiting_bytes += bytes;
                true
            }
            None => false,
        }
    }

    /// A worker is done with a region (its reads are dropped): one less with the workers, and
    /// the region's result, of `bytes`, waiting (counted before it is sent, so never after the
    /// ordered stage has taken it).
    fn leave_pool(&self, bytes: usize) {
        let mut state = self.lock();
        state.pooled -= 1;
        state.waiting_bytes += bytes;
        drop(state);
        self.cv.notify_all();
    }

    /// The ordered stage takes a result of `bytes`: it no longer waits. Wakes the reader when
    /// that brings the waiting bytes back within `budget`: the only wait a take can end.
    fn take(&self, bytes: usize, budget: usize) {
        let mut state = self.lock();
        let was_over = state.waiting_bytes > budget;
        state.waiting_bytes -= bytes;
        let back_within = was_over && state.waiting_bytes <= budget;
        drop(state);
        if back_within {
            self.cv.notify_all();
        }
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
    /// What the helpers did ([`crate::help::run_chunks`]).
    pub helpers: HelpCounts,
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
    Done(Result<Waiting<R>, HcError>),
    /// A bypassed region's result, from the reader.
    Bypassed(Waiting<R>),
    /// A panic on the reader or a worker.
    Panicked(Caught),
    /// The end of the traversal, at the index after the last region handed out.
    End(Result<RegionRunStats, HcError>),
}

/// A result on its way to the ordered stage, with its weight (its [`ResultBytes`] and its slot):
/// counted in the waiting bytes from before it is sent until the ordered stage takes it.
struct Waiting<R> {
    result: R,
    bytes: usize,
}

impl<R: ResultBytes> Waiting<R> {
    /// What a waiting result costs the run beyond its own [`ResultBytes`]: its `(u64, Slot<R>)`
    /// entry, first in the channel, then in the calling thread's pending map, whose B-tree nodes,
    /// filled in region order, run about half full. So about twice the entry: 144 bytes for a
    /// VCF result, whose 72-byte entry costs 111–137 bytes in all (measured with a counting
    /// allocator). It makes the waiting bytes honest for the many small results of VCF mode.
    const SLOT_OVERHEAD: usize = 2 * size_of::<(u64, Slot<R>)>();

    /// `result`, weighed once, on the thread that produced it.
    fn new(result: R) -> Self {
        let bytes = result.result_bytes() + Self::SLOT_OVERHEAD;
        Waiting { result, bytes }
    }
}

/// The most regions with the workers (queued or being worked on): `max(64, 32 × threads)`.
/// These are the regions holding their reads (shared with their neighbours); a worker drops
/// them when it is done, so this bounds the reads in flight to a few hundred regions' worth (tens
/// of MB at 30x), while keeping every worker supplied.
pub fn pool_window(threads: Threads) -> usize {
    (32 * threads.get()).max(64)
}

/// The memory a region's result holds while it waits for the ordered stage of [`run_ordered`],
/// as [`Window::result_bytes`] counts it ([`run_ordered`] adds the cost of the result's slot).
/// HaplotypeCaller's results count a deferred result's realigned reads at 16 bytes each, not
/// their full size.
pub trait ResultBytes {
    /// An estimate of the bytes the result holds, inline and on the heap. It need not be exact;
    /// it is taken once, on the thread that produced the result.
    fn result_bytes(&self) -> usize;
}

/// How far the reader of [`run_ordered`] may run ahead of the ordered stage.
///
/// A region's stage time is heavy-tailed (most take well under a millisecond, a few take seconds
/// or more), and the ordered stage cannot pass a slow region at the head; meanwhile the reader
/// and the other workers go on, and the regions they finish wait as results. Those are bounded
/// by their memory and by their number: a result is small in VCF mode (usually empty or a few
/// records; reads only in a `*` event's likelihoods), where the count binds first, and large in
/// GVCF mode (an item of 48 bytes per position, about 14 KB for a 300-base region), where the
/// byte budget does.
///
/// Before handing out region `index` the reader waits, until the run stops, while either
/// - `index − finished ≥ max_regions` (`finished`: the regions the ordered stage has finished),
///   or
/// - the waiting results' bytes are over `result_bytes`, and `index > finished`.
///
/// So the budget is soft: a result is never refused, whatever its size, and the reader waits for
/// bytes only while some region it handed out is not finished, that is while something is
/// waiting to be taken. The output does not depend on the window: the ordered stage still takes
/// the results in region order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Window {
    /// The budget for the results produced and not yet taken by the ordered stage, as their
    /// [`ResultBytes`] and their slots add up: 512 MiB by default. It is what bounds the
    /// waiting results in GVCF mode (the 65,536 regions of the fixed window this replaced held
    /// about 1.2 GB there).
    pub result_bytes: usize,
    /// The most regions handed out and not finished by the ordered stage, bypassed ones
    /// included: 524,288 by default, about 8 times the fixed window this replaced (roughly 5
    /// minutes of deep-data work behind a slow region). It is what bounds the waiting results in
    /// VCF mode, which are mostly empty (each weighed at 168 bytes, its slot included, so 512 MiB
    /// would be over 3 million of them): about 55–70 MiB of them at worst. Taken as 1 when 0.
    pub max_regions: u64,
}

impl Default for Window {
    fn default() -> Self {
        Window {
            result_bytes: 512 << 20,
            max_regions: 1 << 19,
        }
    }
}

impl Window {
    /// Whether the reader must wait before handing out region `index`, in the run's `state`.
    fn holds_back(&self, index: u64, state: &RunState) -> bool {
        let unfinished = index.saturating_sub(state.finished);
        unfinished >= self.max_regions.max(1)
            || (state.waiting_bytes > self.result_bytes && unfinished > 0)
    }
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
/// with the workers, and the reader runs ahead of `ordered` as far as `window` lets it: the
/// results waiting for `ordered`, weighed by [`ResultBytes`] and their slots, within its soft
/// byte budget, and the regions handed out but not yet through `ordered` within its count
/// ([`Window`]).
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
    window: Window,
    read: Read,
    bypass: Bypass,
    work: Work,
    mut ordered: Ordered,
) -> Result<(RegionRunStats, JavaRandom, PoolStats), HcError>
where
    R: Send + ResultBytes,
    Read: FnOnce(&mut dyn RunRandom, &mut RegionSink<'_>) -> Result<RegionRunStats, HcError> + Send,
    Bypass: Fn(&AssemblyRegion) -> Option<R> + Send,
    Work: Fn(&AssemblyRegion, &Helpers<'_>) -> Result<R, HcError> + Sync,
    Ordered: FnMut(R, RngTurn<'_>) -> Result<(), HcError>,
{
    let pool_limit = pool_window(threads);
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
                    if let Some(r) = bypass(&region) {
                        drop(region);
                        // Room in the window; the result waits from here on.
                        let r = Waiting::new(r);
                        if !shared.enter_waiting(index, window, r.bytes) {
                            return Err(HcError::Interrupted);
                        }
                        reader_done
                            .send((index, Slot::Bypassed(r)))
                            .map_err(|_| HcError::Interrupted)?;
                        handed_out.set(index + 1);
                        return Ok(());
                    }
                    // Room in the window and with the workers (freed when a worker is done with
                    // a region), in one wait.
                    if !shared.enter_pool(pool_limit, index, window) {
                        return Err(HcError::Interrupted);
                    }
                    if !queue.push((index, region)) {
                        shared.leave_pool(0);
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
                    let slot = match catch_quietly(|| work(&region, &helpers).map(Waiting::new)) {
                        Ok(r) => Slot::Done(r),
                        Err(panic) => Slot::Panicked(panic),
                    };
                    // An error or a panic weighs nothing: it ends the run when it is reached.
                    let bytes = match &slot {
                        Slot::Done(Ok(w)) => w.bytes,
                        _ => 0,
                    };
                    drop(region);
                    queue.job_done();
                    shared.leave_pool(bytes);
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
                            Slot::Done(Ok(w)) | Slot::Bypassed(w) => {
                                shared.take(w.bytes, window.result_bytes);
                                if let Err(e) = ordered(w.result, shared.turn(next)) {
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
    let pool = PoolStats {
        helpers: queue.counts(),
        reader_wait: shared.reader_draw_wait(),
    };
    match result {
        Ok(stats) => {
            // Every region handed out went through the ordered stage, so every result was taken.
            debug_assert_eq!(shared.lock().waiting_bytes, 0, "a result was never taken");
            Ok((stats, shared_into_rng(shared), pool))
        }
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
        assert!(
            shared.enter_pool(2, 0, Window::default())
                && shared.enter_pool(2, 0, Window::default())
        );
        let entered = AtomicBool::new(false);
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| {
                let ok = shared.enter_pool(2, 0, Window::default());
                entered.store(true, Ordering::SeqCst);
                ok
            });
            std::thread::sleep(Duration::from_millis(30));
            assert!(!entered.load(Ordering::SeqCst), "entered a full pool");
            shared.leave_pool(0);
            assert!(reader.join().unwrap());
        });
        assert_eq!(shared.lock().pooled, 2);
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| shared.enter_pool(2, 0, Window::default()));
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

    // ------------------------------------------------------------ the window

    use crate::profile::RegionSpan;
    use std::sync::atomic::AtomicU64;

    /// How long a run may take before a test calls it a deadlock.
    const WATCHDOG: Duration = Duration::from_secs(60);

    /// `f()` on a thread of its own; a panic in `f` is raised again here, and no result within
    /// [`WATCHDOG`] is a deadlock (the thread is left behind).
    fn watched<T: Send + 'static>(f: impl FnOnce() -> T + Send + 'static) -> T {
        let (tx, rx) = mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)));
        });
        match rx.recv_timeout(WATCHDOG) {
            Ok(Ok(value)) => value,
            Ok(Err(panic)) => std::panic::resume_unwind(panic),
            Err(_) => panic!("no result within {WATCHDOG:?}: a deadlock"),
        }
    }

    /// Region `i` of a test run (it starts at `i + 1`).
    fn region(i: u64) -> AssemblyRegion {
        let at = i as i32 + 1;
        AssemblyRegion::new(
            RegionSpan {
                contig: 0,
                start: at,
                end: at,
                active: true,
            },
            1 << 20,
        )
    }

    /// The number of a test run's region.
    fn index_of(region: &AssemblyRegion) -> u64 {
        (region.span.start - 1) as u64
    }

    /// A test run's result: its region and the bytes it says it holds.
    #[derive(Debug)]
    struct Weighed {
        index: u64,
        bytes: usize,
    }

    impl ResultBytes for Weighed {
        fn result_bytes(&self) -> usize {
            self.bytes
        }
    }

    /// Regions `0..regions` through [`run_ordered`] on `threads` workers with `window`, in `mode`:
    /// region `i`'s result weighs `bytes(i)`, and it bypasses the workers when `bypassed(i)`; the
    /// workers finish out of order. The regions' numbers in the order the ordered stage got them.
    fn run_weighed(
        threads: usize,
        mode: RngMode,
        window: Window,
        regions: u64,
        bytes: impl Fn(u64) -> usize + Sync,
        bypassed: impl Fn(u64) -> bool + Send,
    ) -> Vec<u64> {
        let bytes = &bytes;
        let mut seen = Vec::new();
        run_ordered(
            Threads::new(threads).unwrap(),
            &CancelFlag::new(),
            JavaRandom::new(1),
            mode,
            window,
            |_, sink| {
                for i in 0..regions {
                    sink(region(i), i)?;
                }
                Ok(RegionRunStats::default())
            },
            move |r: &AssemblyRegion| {
                let i = index_of(r);
                bypassed(i).then(|| Weighed {
                    index: i,
                    bytes: bytes(i),
                })
            },
            |r: &AssemblyRegion, _: &Helpers<'_>| {
                let i = index_of(r);
                std::thread::sleep(Duration::from_micros(40 * (i % 5)));
                Ok(Weighed {
                    index: i,
                    bytes: bytes(i),
                })
            },
            |w, turn| {
                drop(turn);
                seen.push(w.index);
                Ok(())
            },
        )
        .unwrap();
        seen
    }

    /// A waiting result weighs its slot too: one that says it holds nothing still counts at
    /// least its entry in the channel and the pending map, and the slot adds the same to any
    /// result.
    #[test]
    fn a_result_counts_its_slot_too() {
        let weigh = |bytes| Waiting::new(Weighed { index: 0, bytes }).bytes;
        let slot = weigh(0);
        assert!(slot >= size_of::<(u64, Slot<Weighed>)>(), "{slot}");
        assert_eq!(weigh(1000), 1000 + slot);
    }

    /// A budget of one byte: the reader hands out a region only when no result waits for the
    /// ordered stage, or every region handed out is finished. Every result still comes, in order,
    /// in both modes, with every third region bypassing the workers.
    #[test]
    fn a_tiny_budget_keeps_the_order() {
        let window = Window {
            result_bytes: 1,
            max_regions: 1 << 22,
        };
        for mode in [RngMode::Barrier, RngMode::ReaderOnly] {
            let seen = watched(move || run_weighed(4, mode, window, 300, |_| 64, |i| i % 3 == 0));
            assert_eq!(seen, (0..300).collect::<Vec<_>>(), "{mode:?}");
        }
    }

    /// A result of 1 MiB against a budget of 1 KiB is admitted (the budget is soft), whether a
    /// worker or the reader (a bypassed region) produces it, at the head of the run or later: the
    /// run completes, in order.
    #[test]
    fn an_oversized_result_is_admitted() {
        let window = Window {
            result_bytes: 1 << 10,
            max_regions: 1 << 22,
        };
        for big in [0, 5] {
            for bypassed in [false, true] {
                let seen = watched(move || {
                    run_weighed(
                        2,
                        RngMode::ReaderOnly,
                        window,
                        10,
                        move |i| if i == big { 1 << 20 } else { 16 },
                        move |i| bypassed && i == big,
                    )
                });
                assert_eq!(
                    seen,
                    (0..10).collect::<Vec<_>>(),
                    "region {big}, bypassed {bypassed}"
                );
            }
        }
    }

    /// The regions with the workers and the waiting bytes.
    fn counts(shared: &SharedRandom) -> (usize, usize) {
        let state = shared.lock();
        (state.pooled, state.waiting_bytes)
    }

    /// `enter` (a reader's wait for room) is still waiting after a while, and gets in once
    /// `release` has run.
    fn waits_until(enter: impl FnOnce() -> bool + Send, release: impl FnOnce()) {
        let entered = AtomicBool::new(false);
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| {
                let ok = enter();
                entered.store(true, Ordering::SeqCst);
                ok
            });
            std::thread::sleep(Duration::from_millis(30));
            assert!(!entered.load(Ordering::SeqCst), "did not wait");
            release();
            assert!(reader.join().unwrap(), "did not get in");
        });
    }

    /// The wait for room in the window, and what ends it: waiting results over the budget hold
    /// a region back, to the workers or bypassed, until the ordered stage takes enough of them,
    /// or until every region handed out is finished whatever the bytes say; the count cap holds
    /// it back until a region is finished (a cap of 0 counts as 1); stopping the run ends the
    /// wait without counting anything.
    #[test]
    fn the_window_waits_for_the_ordered_stage() {
        watched(|| {
            let bytes = Window {
                result_bytes: 100,
                max_regions: 1 << 22,
            };
            // Region 0's result, of 150 bytes, waits: over the budget.
            let over = || {
                let shared = SharedRandom::new(JavaRandom::new(7));
                assert!(shared.enter_pool(8, 0, bytes));
                shared.leave_pool(150);
                shared
            };
            let shared = over();
            waits_until(
                || shared.enter_pool(8, 1, bytes),
                || shared.take(150, bytes.result_bytes),
            );
            assert_eq!(counts(&shared), (1, 0));
            let shared = over();
            waits_until(
                || shared.enter_waiting(1, bytes, 30),
                || shared.take(150, bytes.result_bytes),
            );
            assert_eq!(counts(&shared), (0, 30));
            let shared = over();
            waits_until(|| shared.enter_pool(8, 1, bytes), || drop(shared.turn(0)));
            let shared = over();
            std::thread::scope(|scope| {
                let reader = scope.spawn(|| shared.enter_pool(8, 1, bytes));
                std::thread::sleep(Duration::from_millis(20));
                shared.stop();
                assert!(!reader.join().unwrap(), "a stopped run counts nothing");
            });
            assert_eq!(counts(&shared), (0, 150));

            let count = Window {
                result_bytes: 1 << 20,
                max_regions: 2,
            };
            let shared = SharedRandom::new(JavaRandom::new(7));
            assert!(shared.enter_pool(8, 0, count) && shared.enter_pool(8, 1, count));
            waits_until(|| shared.enter_pool(8, 2, count), || drop(shared.turn(0)));
            let zero = Window {
                max_regions: 0,
                ..count
            };
            let shared = SharedRandom::new(JavaRandom::new(7));
            assert!(shared.enter_pool(8, 0, zero));
            waits_until(|| shared.enter_pool(8, 1, zero), || drop(shared.turn(0)));
        });
    }

    /// The ordered stage is held at region 0 until all 200 results (of 1 KiB each) are produced,
    /// or none has come for a while. With a budget of 16 KiB, the reader stops handing out
    /// regions while results wait: the regions handed out are at most `pool_window` with the
    /// workers, 16 waiting (the budget), the one held and those finished (none while region 0 is
    /// held). Then every result comes, in order.
    #[test]
    fn the_reader_waits_on_waiting_bytes() {
        const REGIONS: u64 = 200;
        /// No result for this long: the reader is held back.
        const QUIET: Duration = Duration::from_millis(300);
        let threads = Threads::new(2).unwrap();
        let bound = pool_window(threads) as u64 + 17;
        assert!(bound < REGIONS, "{bound}");
        let window = Window {
            result_bytes: 16 << 10,
            max_regions: 1 << 22,
        };
        let (seen, most) = watched(move || {
            let produced = (Mutex::new(0u64), Condvar::new());
            // Set by the ordered stage before region 0 is finished: until then `finished` is 0.
            let released = AtomicBool::new(false);
            // The most regions handed out while region 0 was not finished.
            let most = AtomicU64::new(0);
            let mut seen = Vec::new();
            run_ordered(
                threads,
                &CancelFlag::new(),
                JavaRandom::new(1),
                RngMode::ReaderOnly,
                window,
                |_, sink| {
                    for i in 0..REGIONS {
                        sink(region(i), i)?;
                        if !released.load(Ordering::SeqCst) {
                            most.fetch_max(i + 1, Ordering::SeqCst);
                        }
                    }
                    Ok(RegionRunStats::default())
                },
                |_| None,
                |r: &AssemblyRegion, _: &Helpers<'_>| {
                    let (count, cv) = &produced;
                    *count.lock().unwrap() += 1;
                    cv.notify_all();
                    Ok(Weighed {
                        index: index_of(r),
                        bytes: 1 << 10,
                    })
                },
                |w, turn| {
                    if w.index == 0 {
                        let (count, cv) = &produced;
                        let mut n = count.lock().unwrap();
                        while *n < REGIONS {
                            let (guard, wait) = cv.wait_timeout(n, QUIET).unwrap();
                            n = guard;
                            if wait.timed_out() {
                                break;
                            }
                        }
                        released.store(true, Ordering::SeqCst);
                    }
                    drop(turn);
                    seen.push(w.index);
                    Ok(())
                },
            )
            .unwrap();
            (seen, most.load(Ordering::SeqCst))
        });
        assert!(
            most <= bound,
            "{most} regions handed out while region 0 was held (at most {bound})"
        );
        assert_eq!(seen, (0..REGIONS).collect::<Vec<_>>());
    }
}
