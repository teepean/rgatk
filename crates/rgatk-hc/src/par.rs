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
//! - the reader may also hand the workers **side jobs** ([`run_ordered_with_side`],
//!   [`SideJobs`]): computations it may wait for, such as HaplotypeCaller's activity chunks
//!   ([`crate::activity_chunk`]). They go in the same queue ahead of everything else, so a
//!   worker takes a side job before any help unit or region; they have no index in region order
//!   and nothing for the ordered stage;
//! - the **calling thread** puts the results back in region order and runs the ordered stage
//!   ([`RngTurn`]: the QD draws), then writes. When the next result in region order has not
//!   come, it sleeps until that result's sender wakes it: later results wait for their turn
//!   without waking it.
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
//! GenotypeGVCFs ([`crate::ggvcf`]) runs its chunks of gVCF records through the same function:
//! its reader never draws (there are no reads, so no downsampler) and its ordered stage draws the
//! QD fix-ups ([`RngMode::Barrier`]). Its jobs need nothing from each other or from the reader
//! once handed out, so everything below holds for them as for regions: the reader waits only for
//! room.
//!
//! The reader runs ahead of the ordered stage within a [`Window`]. Every result is weighed when
//! it is produced (its [`ResultBytes`] and the cost of its slot: by its worker, or by the reader
//! for a bypassed region) and counts as waiting until the ordered stage takes it; the reader
//! stops handing out regions while the waiting results are over a byte budget, or while a count
//! of regions handed out is not finished. So a slow region at the head holds back the ordered
//! stage but not the reader and the other workers, until the results queued behind it fill the
//! window. In VCF mode, whose results are mostly empty, the count is what bounds their memory
//! (at the default count, about 55–70 MiB of waiting results when they are empty); in GVCF mode,
//! whose results hold an item per position, the byte budget does. The output cannot depend on
//! the window: the results are still taken in region order.
//!
//! No wait can block forever. The ordered stage only waits for regions already handed out, which
//! the workers finish without needing anything else: a worker whose region shares its units
//! ([`crate::help::run_chunks`]) runs every unclaimed unit itself and waits only for units a
//! helper has claimed, and a helper running a unit waits for nothing (the argument is in
//! [`crate::help`]). An idle worker waits on the queue only for a side job, a job, a help unit,
//! or its end (the queue closed with no job of either kind left and none running, or the run
//! stopped). The reader waits only for the ordered stage to pass regions already handed out, for
//! a worker to be done with a region already handed out, or for a side job already pushed; never
//! for anything the reader itself has still to produce:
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
//!   the workers finish without the reader;
//! - for a side job it has pushed: a side job is a computation that waits for nothing (it needs
//!   nothing from the reader, the ordered stage or another job once pushed), and the workers
//!   take side jobs before anything else. A worker busy with a region or a unit finishes it
//!   without the reader (above), so some worker comes to the side job and runs it to its end.
//!   If the run stops first, the side job is dropped unrun, and a dropped side job reports that
//!   it was dropped (an activity chunk's slot then holds `Dropped`), so a reader waiting for it
//!   wakes and stops at its next region. Side jobs change nothing above: a worker running one
//!   waits for nothing, so the regions and units after it still finish without the reader.
//!
//! Once held back, the reader waits for room with a margin: a quarter of the pool free (for a
//! region to the workers), a quarter of the count, and a quarter of the byte budget or every
//! region handed out finished. So it then hands out regions in a run instead of one each time a
//! region is done. The margin changes none of the above: the workers empty the pool, and the
//! ordered stage finishes every region handed out, without the reader.
//!
//! The wait for room in the window and with the workers is one wait, under the generator's lock,
//! and every change that can end it, or a draw's wait, is made under that lock: a region
//! finished, a worker done with a region, the ordered stage taking a result, the run stopping.
//! The reader is the only thread that waits there; it records what it waits for, and a change
//! wakes it only when that ends the wait, not at every region a worker or the ordered stage is
//! done with. When the run stops (the end, the first error in region order, a reached panic,
//! cancellation) the generator is marked stopped, which wakes every waiting reader and lets it
//! go on, and the queue is stopped, which drops the regions and side jobs not yet taken (each
//! dropped side job telling its waiter), wakes every waiting worker and ends the claims of
//! shared units; the reader then stops at its next region, every worker once its current region,
//! side job or unit is done, and every thread is joined before returning.
use std::cell::Cell;
use std::collections::BTreeMap;
use std::fmt;
use std::sync::atomic::{fence, AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::{self, TryRecvError};
use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant};

use rgatk_common::cancel::CancelFlag;
use rgatk_common::panic::{catch_quietly, Caught};
use rgatk_common::threads::Threads;
use rgatk_java::random::JavaRandom;

use crate::help::{HelpCounts, Helpers, Next, QueueWaits, WorkQueue};
use crate::regions::{AssemblyRegion, RegionRunStats, RunRandom};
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
    /// What the reader waits for, if it waits and no change has woken it yet.
    reader: ReaderWait,
    /// How the reader waited for room.
    room: RoomWaits,
}

impl RunState {
    /// Whether a change just made under the lock ends the reader's wait. If so the reader is
    /// woken (the caller notifies once the lock is released) and no longer counted as waiting,
    /// so that the changes made before it runs again do not wake it a second time.
    fn wakes_reader(&mut self) -> bool {
        let wake = self.reader.ends(self);
        if wake {
            self.reader = ReaderWait::No;
        }
        wake
    }
}

/// What the reader waits for, if anything: a change under the lock of [`SharedRandom`] wakes it
/// only when that ends its wait.
#[derive(Clone, Copy, Debug)]
enum ReaderWait {
    /// It does not wait, or a change has woken it.
    No,
    /// A draw: until the ordered stage has finished this many regions.
    Draw(u64),
    /// Room to hand out region `index`, to the workers when `pool` is set: until the window, and
    /// the pool, have room again with a margin (`Window::resumes`, `pool_resumes`).
    Room {
        index: u64,
        window: Window,
        pool: Option<usize>,
    },
}

impl ReaderWait {
    /// Whether the wait ends in `state` (the run's stopping ends any wait too).
    fn ends(self, state: &RunState) -> bool {
        match self {
            ReaderWait::No => false,
            ReaderWait::Draw(at_least) => state.finished >= at_least,
            ReaderWait::Room {
                index,
                window,
                pool,
            } => {
                pool.is_none_or(|pool| pool_resumes(pool, state.pooled))
                    && window.resumes(index, state)
            }
        }
    }
}

/// Whether a reader held back by a full pool of `pool` regions may go on with `pooled` regions
/// with the workers: once a quarter of the pool is free (at least one region).
fn pool_resumes(pool: usize, pooled: usize) -> bool {
    pooled < pool - pool / 4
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
                reader: ReaderWait::No,
                room: RoomWaits::default(),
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
                state.reader = ReaderWait::Draw(at_least);
                state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
            }
            state.reader = ReaderWait::No;
            state.draw_wait += start.elapsed();
        }
        state
    }

    /// How long the reader's draws have waited for the ordered stage ([`RngMode::Barrier`]).
    pub fn reader_draw_wait(&self) -> Duration {
        self.lock().draw_wait
    }

    /// How the reader has waited for room.
    pub fn reader_room_waits(&self) -> RoomWaits {
        self.lock().room
    }

    /// Waits until region `index` may be handed out: room in `window` and, for a region to the
    /// workers (`pool` set), fewer than `pool` regions with them. Once it has to wait, it waits
    /// until there is room with a margin (see the module documentation). Returns the lock, or
    /// None once the run stops.
    fn wait_for_room(
        &self,
        index: u64,
        window: Window,
        pool: Option<usize>,
    ) -> Option<MutexGuard<'_, RunState>> {
        let mut state = self.lock();
        if self.is_stopped() {
            return None;
        }
        let pool_full = pool.is_some_and(|pool| state.pooled >= pool);
        if !pool_full && !window.holds_back(index, &state) {
            return Some(state);
        }
        if pool_full {
            state.room.pool += 1;
        } else if window.count_holds_back(index, &state) {
            state.room.count += 1;
        } else {
            state.room.bytes += 1;
        }
        let start = Instant::now();
        let wait = ReaderWait::Room {
            index,
            window,
            pool,
        };
        loop {
            state.reader = wait;
            state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
            let stopped = self.is_stopped();
            if stopped || wait.ends(&state) {
                state.reader = ReaderWait::No;
                state.room.time += start.elapsed();
                return (!stopped).then_some(state);
            }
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
        self.notify_if(state.wakes_reader(), state);
    }

    /// The ordered stage takes a result of `bytes`: it no longer waits. Wakes the reader if that
    /// ends its wait for room.
    fn take(&self, bytes: usize) {
        let mut state = self.lock();
        state.waiting_bytes -= bytes;
        self.notify_if(state.wakes_reader(), state);
    }

    /// Marks region `region` finished and wakes the reader if that ends its wait (for a draw, or
    /// for room).
    fn finish(&self, mut state: MutexGuard<'_, RunState>, region: u64) {
        state.finished = state.finished.max(region + 1);
        self.notify_if(state.wakes_reader(), state);
    }

    /// Releases the lock, then wakes the reader if `wake`.
    fn notify_if(&self, wake: bool, state: MutexGuard<'_, RunState>) {
        drop(state);
        if wake {
            self.cv.notify_all();
        }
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

/// The consumer of a [`run_ordered`] reader's jobs, each with its index in traversal order (0, 1,
/// 2, ... over the whole run): HaplotypeCaller's regions ([`crate::regions::RegionSink`]), or
/// GenotypeGVCFs' chunks of records.
pub type Sink<'a, J> = dyn FnMut(J, u64) -> Result<(), HcError> + 'a;

/// What the workers' queue holds.
pub(crate) enum Queued<J> {
    /// A job (HaplotypeCaller's region), with its number in region order.
    Region(u64, J),
    /// The reader's side job, queued ahead of every help unit and region
    /// ([`WorkQueue::push_urgent`]).
    Side(SideJob),
}

/// The workers' queue: jobs (HaplotypeCaller's regions), numbered in region order, and the
/// reader's side jobs.
type Jobs<J = AssemblyRegion> = WorkQueue<Queued<J>>;

/// A computation the reader hands to the workers ([`SideJobs::push`]) and may wait for: it waits
/// for nothing itself, catches its own panic, and reports its outcome, or that it was dropped
/// unrun, through whatever it captured (as [`crate::activity_chunk::chunk_job`] does).
pub type SideJob = Box<dyn FnOnce() + Send + 'static>;

/// The reader's handle for side jobs on the run's workers ([`run_ordered_with_side`]).
#[derive(Clone, Copy)]
pub struct SideJobs<'a> {
    queue: &'a dyn SideQueue,
    workers: usize,
}

/// What [`SideJobs`] needs of the queue (the queue's job type erased).
trait SideQueue: Sync {
    fn push_side(&self, job: SideJob) -> bool;
    fn side_stopped(&self) -> bool;
}

impl<J: Send> SideQueue for Jobs<J> {
    fn push_side(&self, job: SideJob) -> bool {
        self.push_urgent(Queued::Side(job))
    }

    fn side_stopped(&self) -> bool {
        self.is_stopped()
    }
}

impl SideJobs<'_> {
    /// Queues `job` ahead of every help unit and region job; the next worker free runs it. False
    /// once the run has stopped: the job is then dropped unrun (and says so to its waiter).
    pub fn push(&self, job: SideJob) -> bool {
        self.queue.push_side(job)
    }

    /// The run's worker threads.
    pub fn workers(&self) -> usize {
        self.workers
    }

    /// Whether the run has stopped: side jobs pushed now are dropped, and those queued were.
    pub fn is_stopped(&self) -> bool {
        self.queue.side_stopped()
    }
}

impl fmt::Debug for SideJobs<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("SideJobs")
            .field("workers", &self.workers)
            .finish()
    }
}

/// Stops the shared generator and the workers' queue when dropped, so a panic on the calling
/// thread also wakes the reader and the workers before the scope joins them.
struct StopOnDrop<'a, J: Send> {
    shared: &'a SharedRandom,
    queue: &'a Jobs<J>,
}

impl<J: Send> Drop for StopOnDrop<'_, J> {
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
    /// How the threads waited for each other.
    pub waits: Waits,
}

/// How the threads of a [`run_ordered`] run waited for each other (`RGATK_HC_STATS`), beyond
/// the reader's draws: each wait puts a thread to sleep until another wakes it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Waits {
    /// The workers, for work.
    pub workers: QueueWaits,
    /// The reader, for room in the window or with the workers.
    pub room: RoomWaits,
    /// The calling thread, for the next result in region order: the times it slept for it (woken
    /// by that result's sender, not by later ones, or after 50 ms to look at the cancel flag).
    pub ordered: u64,
    /// The time the calling thread slept for results in all.
    pub ordered_time: Duration,
}

/// How the reader of a [`run_ordered`] run waited for room before handing out a region
/// (`RGATK_HC_STATS`), by what held it back first.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RoomWaits {
    /// The pool was full ([`pool_window`] regions with the workers).
    pub pool: u64,
    /// The window's count of regions handed out and not finished was reached.
    pub count: u64,
    /// The waiting results were over the window's byte budget.
    pub bytes: u64,
    /// The time the reader waited in all.
    pub time: Duration,
}

/// Why [`run_ordered`] stopped early: an error, or the panic of the region whose turn came.
enum Stop {
    Error(HcError),
    Panic(Caught),
}

/// What the reader or a worker sends the calling thread, at an index in region order; `S` is
/// what the traversal returns at its end (HaplotypeCaller's [`RegionRunStats`]).
enum Slot<R, S = RegionRunStats> {
    /// A region's result from the region stage, by a worker.
    Done(Result<Waiting<R>, HcError>),
    /// A bypassed region's result, from the reader.
    Bypassed(Waiting<R>),
    /// A panic on the reader or a worker.
    Panicked(Caught),
    /// The end of the traversal, at the index after the last region handed out.
    End(Result<S, HcError>),
}

/// A result on its way to the ordered stage, with its weight (its [`ResultBytes`] and its slot):
/// counted in the waiting bytes from before it is sent until the ordered stage takes it.
struct Waiting<R> {
    result: R,
    bytes: usize,
}

impl<R: ResultBytes> Waiting<R> {
    /// What a waiting result costs the run beyond its own [`ResultBytes`], in a run whose
    /// traversal returns `S`: its `(u64, Slot<R, S>)` entry, first in the channel, then in the
    /// calling thread's pending map, whose B-tree nodes, filled in region order, run about half
    /// full. So about twice the entry: 144 bytes for a VCF result, whose 72-byte entry costs
    /// 111–137 bytes in all (measured with a counting allocator). It makes the waiting bytes
    /// honest for the many small results of VCF mode.
    const fn slot_overhead<S>() -> usize {
        2 * size_of::<(u64, Slot<R, S>)>()
    }

    /// `result`, weighed once, on the thread that produced it, in a run whose traversal returns
    /// `S`.
    fn weighed<S>(result: R) -> Self {
        let bytes = result.result_bytes() + Self::slot_overhead::<S>();
        Waiting { result, bytes }
    }

    /// `result` weighed in a HaplotypeCaller run (its traversal returns [`RegionRunStats`]).
    #[cfg(test)]
    fn new(result: R) -> Self {
        Self::weighed::<RegionRunStats>(result)
    }
}

/// Wakes the calling thread of [`run_ordered`] when the result it sleeps for, the next in region
/// order, is sent, and not for the results of later regions: those wait in its pending map until
/// their turn, and each would otherwise wake it to find the next one still missing.
///
/// The results still go through the channel; a sender calls [`Head::sent`] after each send. The
/// calling thread, before it sleeps, says which index it waits for, then looks at the channel
/// once more; a sender looks at that index after its send. Both look after a sequentially
/// consistent fence, so at least one sees the other's write: the calling thread finds the result
/// in the channel and does not sleep, or the sender of that index wakes it. It also wakes after
/// [`CANCEL_POLL`] at the latest, to look at the cancel flag.
struct Head {
    /// The index the calling thread sleeps for, or [`Head::NONE`].
    waits_for: AtomicU64,
    /// Set by the sender of that index; the calling thread clears it.
    woken: Mutex<bool>,
    cv: Condvar,
}

impl Head {
    const NONE: u64 = u64::MAX;

    fn new() -> Self {
        Head {
            waits_for: AtomicU64::new(Head::NONE),
            woken: Mutex::new(false),
            cv: Condvar::new(),
        }
    }

    fn woken(&self) -> MutexGuard<'_, bool> {
        self.woken.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// After the result at `index` was sent: wakes the calling thread if it sleeps for it.
    fn sent(&self, index: u64) {
        fence(Ordering::SeqCst);
        if self.waits_for.load(Ordering::SeqCst) == index {
            *self.woken() = true;
            self.cv.notify_one();
        }
    }

    /// The calling thread will sleep for the result at `index`; it then looks at the channel
    /// once more before [`Head::sleep`] (see [`Head`]).
    fn announce(&self, index: u64) {
        self.waits_for.store(index, Ordering::SeqCst);
        fence(Ordering::SeqCst);
    }

    /// The calling thread no longer sleeps for a result.
    fn withdraw(&self) {
        self.waits_for.store(Head::NONE, Ordering::SeqCst);
    }

    /// Sleeps until the sender of the announced index wakes this thread, or `timeout` passes;
    /// then withdraws.
    fn sleep(&self, timeout: Duration) {
        let mut woken = self.woken();
        if !*woken {
            woken = self
                .cv
                .wait_timeout(woken, timeout)
                .unwrap_or_else(PoisonError::into_inner)
                .0;
        }
        *woken = false;
        drop(woken);
        self.withdraw();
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

/// A bypassed region carries nothing: the front-end-only run of `rgatk-hc-regions`.
impl ResultBytes for () {
    fn result_bytes(&self) -> usize {
        0
    }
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
/// waiting to be taken. Once it waits, it goes on when the window has room with a margin: fewer
/// than three quarters of `max_regions` handed out and not finished, and the waiting bytes within
/// three quarters of `result_bytes` (or no region handed out unfinished). The output does not
/// depend on the window: the ordered stage still takes the results in region order.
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
    /// would be over 3 million of them): about 55–70 MiB of them when they are all empty, more
    /// for the few that hold records or the realigned reads of a deferred call. Taken as 1 when
    /// 0.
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
        self.count_holds_back(index, state)
            || (state.waiting_bytes > self.result_bytes && unfinished > 0)
    }

    /// Whether the count holds the reader back before handing out region `index`.
    fn count_holds_back(&self, index: u64, state: &RunState) -> bool {
        index.saturating_sub(state.finished) >= self.max_regions.max(1)
    }

    /// Whether a reader held back before handing out region `index` may go on in `state`: the
    /// window has room with a margin of a quarter of each limit (see [`Window`]). Room with the
    /// margin is room: `holds_back` is false then.
    fn resumes(&self, index: u64, state: &RunState) -> bool {
        let unfinished = index.saturating_sub(state.finished);
        let cap = self.max_regions.max(1);
        unfinished < cap - cap / 4
            && (unfinished == 0 || state.waiting_bytes <= self.result_bytes - self.result_bytes / 4)
    }
}

/// The traversal `read` on a reader thread, `work` (the region stage) on `threads` worker
/// threads, and `ordered` (the ordered stage and the output) on the calling thread in region
/// order, with `rng` as the run's one generator, drawn from as `mode` says (see the module
/// documentation). Returns what the traversal returned (HaplotypeCaller's statistics), the
/// generator after the run and what the threads did.
///
/// The jobs `J` are HaplotypeCaller's regions, or GenotypeGVCFs' chunks of records: the rules
/// below, written for regions, hold for any job. `read` gets the reader's [`RunRandom`] and the
/// sink to hand jobs to (it is `find_regions`); `ordered` gets each job's result with its
/// [`RngTurn`]. `bypass` is called on the reader for each region: `Some(result)` for a region
/// whose `work` result is known without working (it must equal what `work` would return), which then goes to `ordered`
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
pub fn run_ordered<J, S, R, Read, Bypass, Work, Ordered>(
    threads: Threads,
    cancel: &CancelFlag,
    rng: JavaRandom,
    mode: RngMode,
    window: Window,
    read: Read,
    bypass: Bypass,
    work: Work,
    ordered: Ordered,
) -> Result<(S, JavaRandom, PoolStats), HcError>
where
    J: Send,
    S: Send,
    R: Send + ResultBytes,
    Read: FnOnce(&mut dyn RunRandom, &mut Sink<'_, J>) -> Result<S, HcError> + Send,
    Bypass: Fn(&J) -> Option<R> + Send,
    Work: Fn(&J, &Helpers<'_>) -> Result<R, HcError> + Sync,
    Ordered: FnMut(R, RngTurn<'_>) -> Result<(), HcError>,
{
    run_ordered_with_side(
        threads,
        cancel,
        rng,
        mode,
        window,
        move |random: &mut dyn RunRandom, sink: &mut Sink<'_, J>, _: SideJobs<'_>| {
            read(random, sink)
        },
        bypass,
        work,
        ordered,
    )
}

/// [`run_ordered`], with the reader also given the run's [`SideJobs`]: computations it hands to
/// the workers ahead of every help unit and region, and may wait for (the module documentation
/// says why that cannot deadlock). A side job is not a region: it has no index, no result for
/// the ordered stage, and no room in the window or the pool; the reader bounds its own.
#[allow(clippy::too_many_arguments)]
pub fn run_ordered_with_side<J, S, R, Read, Bypass, Work, Ordered>(
    threads: Threads,
    cancel: &CancelFlag,
    rng: JavaRandom,
    mode: RngMode,
    window: Window,
    read: Read,
    bypass: Bypass,
    work: Work,
    mut ordered: Ordered,
) -> Result<(S, JavaRandom, PoolStats), HcError>
where
    J: Send,
    S: Send,
    R: Send + ResultBytes,
    Read: FnOnce(&mut dyn RunRandom, &mut Sink<'_, J>, SideJobs<'_>) -> Result<S, HcError> + Send,
    Bypass: Fn(&J) -> Option<R> + Send,
    Work: Fn(&J, &Helpers<'_>) -> Result<R, HcError> + Sync,
    Ordered: FnMut(R, RngTurn<'_>) -> Result<(), HcError>,
{
    let pool_limit = pool_window(threads);
    let shared = SharedRandom::with_mode(rng, mode);
    let shared = &shared;
    let queue = Jobs::<J>::new();
    let queue = &queue;
    let head = Head::new();
    let head = &head;
    let work = &work;
    // The calling thread's waits for results: how many, and how long in all.
    let (mut ordered_waits, mut ordered_wait) = (0u64, Duration::ZERO);
    let result = std::thread::scope(|scope| {
        let (done_tx, done_rx) = mpsc::channel::<(u64, Slot<R, S>)>();
        // Declared last, dropped first: stops the generator and the queue before anything else
        // goes.
        let stop_on_drop = StopOnDrop { shared, queue };

        let reader_done = done_tx.clone();
        scope.spawn(move || {
            let handed_out = Cell::new(0u64);
            let mut handle = shared.reader(&handed_out);
            let outcome = {
                let mut sink = |region: J, index: u64| -> Result<(), HcError> {
                    debug_assert_eq!(index, handed_out.get());
                    if cancel.is_cancelled() || shared.is_stopped() {
                        return Err(HcError::Interrupted);
                    }
                    if let Some(r) = bypass(&region) {
                        drop(region);
                        // Room in the window; the result waits from here on.
                        let r = Waiting::weighed::<S>(r);
                        if !shared.enter_waiting(index, window, r.bytes) {
                            return Err(HcError::Interrupted);
                        }
                        reader_done
                            .send((index, Slot::Bypassed(r)))
                            .map_err(|_| HcError::Interrupted)?;
                        head.sent(index);
                        handed_out.set(index + 1);
                        return Ok(());
                    }
                    // Room in the window and with the workers (freed when a worker is done with
                    // a region), in one wait.
                    if !shared.enter_pool(pool_limit, index, window) {
                        return Err(HcError::Interrupted);
                    }
                    if !queue.push(Queued::Region(index, region)) {
                        shared.leave_pool(0);
                        return Err(HcError::Interrupted);
                    }
                    handed_out.set(index + 1);
                    Ok(())
                };
                let side = SideJobs {
                    queue,
                    workers: threads.get(),
                };
                catch_quietly(|| read(&mut handle, &mut sink, side))
            };
            // No more regions: the workers end once every region is done.
            queue.close();
            let slot = match outcome {
                Ok(end) => Slot::End(end),
                Err(panic) => Slot::Panicked(panic),
            };
            if reader_done.send((handed_out.get(), slot)).is_ok() {
                head.sent(handed_out.get());
            }
        });
        for _ in 0..threads.get() {
            let done_tx = done_tx.clone();
            scope.spawn(move || {
                let helpers = queue.helpers();
                // Whether the worker comes back from a job (a region or a side job; not from
                // helping).
                let mut job_done = false;
                // A side job's panic, which it should have caught itself: raised when the worker
                // ends (failing the run), not here, where it would leave the job counted running.
                let mut escaped = None;
                while let Some(next) = queue.next(job_done) {
                    let (index, region) = match next {
                        Next::Help(task) => {
                            queue.help(&*task);
                            job_done = false;
                            continue;
                        }
                        Next::Job(Queued::Side(job)) => {
                            if let Err(panic) = catch_quietly(job) {
                                escaped.get_or_insert(panic);
                            }
                            job_done = true;
                            continue;
                        }
                        Next::Job(Queued::Region(index, region)) => (index, region),
                    };
                    job_done = true;
                    // A panic is handed on as the region's outcome: raised if its turn comes,
                    // dropped if the run stops before.
                    let slot = match catch_quietly(|| {
                        work(&region, &helpers).map(Waiting::weighed::<S>)
                    }) {
                        Ok(r) => Slot::Done(r),
                        Err(panic) => Slot::Panicked(panic),
                    };
                    // An error or a panic weighs nothing: it ends the run when it is reached.
                    let bytes = match &slot {
                        Slot::Done(Ok(w)) => w.bytes,
                        _ => 0,
                    };
                    drop(region);
                    shared.leave_pool(bytes);
                    if done_tx.send((index, slot)).is_err() {
                        break;
                    }
                    head.sent(index);
                }
                if let Some(panic) = escaped {
                    panic.resume();
                }
            });
        }
        drop(done_tx);

        let mut pending: BTreeMap<u64, Slot<R, S>> = BTreeMap::new();
        let mut next = 0u64;
        // The reader always sends its end before it finishes, and every region before it is sent
        // by a worker first: not reached.
        let disconnected = || {
            Err(Stop::Error(HcError::Internal(
                "the region reader ended without sending its end".into(),
            )))
        };
        let result = 'run: loop {
            if cancel.is_cancelled() {
                break 'run Err(Stop::Error(HcError::Interrupted));
            }
            // Every result sent so far, to the pending map.
            let gone = loop {
                match done_rx.try_recv() {
                    Ok((index, slot)) => {
                        pending.insert(index, slot);
                    }
                    Err(TryRecvError::Empty) => break false,
                    Err(TryRecvError::Disconnected) => break true,
                }
            };
            if let Some(slot) = pending.remove(&next) {
                match slot {
                    Slot::Done(Ok(w)) | Slot::Bypassed(w) => {
                        shared.take(w.bytes);
                        if let Err(e) = ordered(w.result, shared.turn(next)) {
                            break 'run Err(Stop::Error(e));
                        }
                        next += 1;
                    }
                    Slot::Done(Err(e)) => break 'run Err(Stop::Error(e)),
                    Slot::Panicked(panic) => break 'run Err(Stop::Panic(panic)),
                    Slot::End(end) => break 'run end.map_err(Stop::Error),
                }
                continue;
            }
            if gone {
                break 'run disconnected();
            }
            // The next result has not come: sleep until its sender wakes this thread (see
            // `Head`), unless a result came meanwhile.
            head.announce(next);
            match done_rx.try_recv() {
                Ok((index, slot)) => {
                    head.withdraw();
                    pending.insert(index, slot);
                    continue;
                }
                Err(TryRecvError::Disconnected) => {
                    head.withdraw();
                    break 'run disconnected();
                }
                Err(TryRecvError::Empty) => {}
            }
            let start = Instant::now();
            head.sleep(CANCEL_POLL);
            ordered_waits += 1;
            ordered_wait += start.elapsed();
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
        waits: Waits {
            workers: queue.waits(),
            room: shared.reader_room_waits(),
            ordered: ordered_waits,
            ordered_time: ordered_wait,
        },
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
            0,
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
            waits_until(|| shared.enter_pool(8, 1, bytes), || shared.take(150));
            assert_eq!(counts(&shared), (1, 0));
            let shared = over();
            waits_until(|| shared.enter_waiting(1, bytes, 30), || shared.take(150));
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

    /// `enter` (a reader's wait for room) is still waiting after `not_enough` has run, and gets
    /// in once `enough` has run too. `waiting` tells that the wait is registered (counted under
    /// the lock the reader waits with), so the steps never run before the reader waits.
    fn held_until(
        waiting: impl Fn() -> bool,
        enter: impl FnOnce() -> bool + Send,
        not_enough: impl FnOnce(),
        enough: impl FnOnce(),
    ) {
        let entered = AtomicBool::new(false);
        std::thread::scope(|scope| {
            let reader = scope.spawn(|| {
                let ok = enter();
                entered.store(true, Ordering::SeqCst);
                ok
            });
            while !waiting() {
                std::thread::yield_now();
            }
            assert!(!entered.load(Ordering::SeqCst), "did not wait");
            not_enough();
            std::thread::sleep(Duration::from_millis(30));
            assert!(
                !entered.load(Ordering::SeqCst),
                "went on without the margin"
            );
            enough();
            assert!(reader.join().unwrap(), "did not get in");
        });
    }

    /// Whether the reader has registered a wait for room.
    fn any_wait(shared: &SharedRandom) -> bool {
        let waits = shared.reader_room_waits();
        waits.pool + waits.count + waits.bytes > 0
    }

    /// Once held back, the reader goes on only when the limit that held it has a quarter free:
    /// the pool of 8 when 3 regions have left it (5 with the workers), the byte budget of 100
    /// when the waiting bytes are down to 75, the count of 4 when 2 regions are finished (2
    /// unfinished). Each wait is counted by what held the reader back.
    #[test]
    fn a_held_back_reader_goes_on_with_a_margin() {
        watched(|| {
            let roomy = Window::default();
            let shared = SharedRandom::new(JavaRandom::new(7));
            for i in 0..8 {
                assert!(shared.enter_pool(8, i, roomy));
            }
            held_until(
                || any_wait(&shared),
                || shared.enter_pool(8, 8, roomy),
                || {
                    shared.leave_pool(0);
                    shared.leave_pool(0);
                },
                || shared.leave_pool(0),
            );
            assert_eq!(counts(&shared), (6, 0));
            let waits = shared.reader_room_waits();
            assert_eq!((waits.pool, waits.count, waits.bytes), (1, 0, 0));
            assert!(waits.time > Duration::ZERO, "{:?}", waits.time);

            let bytes = Window {
                result_bytes: 100,
                max_regions: 1 << 22,
            };
            let shared = SharedRandom::new(JavaRandom::new(7));
            assert!(shared.enter_pool(8, 0, bytes));
            shared.leave_pool(150);
            held_until(
                || any_wait(&shared),
                || shared.enter_pool(8, 1, bytes),
                || shared.take(60),
                || shared.take(20),
            );
            assert_eq!(counts(&shared), (1, 70));
            let waits = shared.reader_room_waits();
            assert_eq!((waits.pool, waits.count, waits.bytes), (0, 0, 1));

            let count = Window {
                result_bytes: 1 << 20,
                max_regions: 4,
            };
            let shared = SharedRandom::new(JavaRandom::new(7));
            for i in 0..4 {
                assert!(shared.enter_pool(8, i, count));
            }
            held_until(
                || any_wait(&shared),
                || shared.enter_pool(8, 4, count),
                || drop(shared.turn(0)),
                || drop(shared.turn(1)),
            );
            let waits = shared.reader_room_waits();
            assert_eq!((waits.pool, waits.count, waits.bytes), (0, 1, 0));
        });
    }

    /// Runs of tiny regions on many workers, the reader slower than the workers (so that they
    /// sleep and are woken all the time), with every fifth region bypassing them: every result
    /// comes, in order, and the statistics count the workers' sleeps, of which the idle wake-ups
    /// are a part, and the calling thread's waits for results.
    #[test]
    fn tiny_regions_on_many_workers_keep_the_order() {
        const REGIONS: u64 = 20_000;
        for threads in [3, 16, 32] {
            let (seen, stats) = watched(move || {
                let mut seen = Vec::with_capacity(REGIONS as usize);
                let (_, _, stats) = run_ordered(
                    Threads::new(threads).unwrap(),
                    &CancelFlag::new(),
                    JavaRandom::new(1),
                    RngMode::ReaderOnly,
                    Window::default(),
                    |_, sink| {
                        for i in 0..REGIONS {
                            sink(region(i), i)?;
                            // A few microseconds of reading.
                            let start = Instant::now();
                            while start.elapsed() < Duration::from_micros(3) {
                                std::hint::spin_loop();
                            }
                        }
                        Ok(RegionRunStats::default())
                    },
                    |r: &AssemblyRegion| {
                        let i = index_of(r);
                        i.is_multiple_of(5)
                            .then_some(Weighed { index: i, bytes: 0 })
                    },
                    |r: &AssemblyRegion, _: &Helpers<'_>| {
                        Ok(Weighed {
                            index: index_of(r),
                            bytes: 0,
                        })
                    },
                    |w, turn| {
                        drop(turn);
                        seen.push(w.index);
                        Ok(())
                    },
                )
                .unwrap();
                (seen, stats)
            });
            assert_eq!(seen, (0..REGIONS).collect::<Vec<_>>(), "{threads} threads");
            let workers = stats.waits.workers;
            assert!(workers.sleeps > 0, "{threads} threads: {workers:?}");
            assert!(
                workers.idle_wakeups <= workers.sleeps,
                "{threads} threads: {workers:?}"
            );
            assert!(
                stats.waits.ordered > 0,
                "{threads} threads: {:?}",
                stats.waits
            );
        }
    }

    /// While region 0 takes 300 ms, the 1,999 regions after it finish and wait for their turn:
    /// the calling thread sleeps for region 0's result and is not woken by theirs (it wakes at
    /// most every 50 ms, to look at the cancel flag). Every result still comes, in order.
    #[test]
    fn later_results_do_not_wake_the_calling_thread() {
        const REGIONS: u64 = 2_000;
        let (seen, stats) = watched(|| {
            let mut seen = Vec::with_capacity(REGIONS as usize);
            let (_, _, stats) = run_ordered(
                Threads::new(4).unwrap(),
                &CancelFlag::new(),
                JavaRandom::new(1),
                RngMode::ReaderOnly,
                Window::default(),
                |_, sink| {
                    for i in 0..REGIONS {
                        sink(region(i), i)?;
                    }
                    Ok(RegionRunStats::default())
                },
                |_| None,
                |r: &AssemblyRegion, _: &Helpers<'_>| {
                    let i = index_of(r);
                    if i == 0 {
                        std::thread::sleep(Duration::from_millis(300));
                    }
                    Ok(Weighed { index: i, bytes: 0 })
                },
                |w, turn| {
                    drop(turn);
                    seen.push(w.index);
                    Ok(())
                },
            )
            .unwrap();
            (seen, stats)
        });
        assert_eq!(seen, (0..REGIONS).collect::<Vec<_>>());
        let ordered = stats.waits.ordered;
        assert!(
            (1..=60).contains(&ordered),
            "{ordered} sleeps for 2,000 results"
        );
        assert!(stats.waits.ordered_time >= Duration::from_millis(250));
    }

    // ------------------------------------------------------------ side jobs

    use crate::activity_chunk::{chunk_job, ActivityChunk, ChunkOutcome};
    use std::sync::{Arc, Barrier};

    /// Yields until `flag` is set (the watchdog of the test calls a lost wake-up a deadlock).
    fn spin_until(flag: &AtomicBool) {
        while !flag.load(Ordering::SeqCst) {
            std::thread::yield_now();
        }
    }

    /// An activity chunk over `[start, end]` without reads, on a reference of 1,000 `A`s: every
    /// position's activity is `(0.0, 0)`.
    fn empty_chunk(start: i32, end: i32) -> ActivityChunk {
        ActivityChunk {
            start,
            end,
            reads: Vec::new(),
            contig_ref: Arc::from(vec![b'A'; 1_000]),
            ploidy: 2,
        }
    }

    /// One worker, busy with region 0 while the reader queues regions 1 to 3 and then a side
    /// job: once region 0 is done, the worker runs the side job before any of the regions. (That
    /// side jobs also come before help units is asserted on the queue, in `help`'s tests.)
    #[test]
    fn side_jobs_come_before_help_and_regions() {
        let order = watched(|| {
            let order = Arc::new(Mutex::new(Vec::<String>::new()));
            let started = AtomicBool::new(false);
            let gate = Barrier::new(2);
            run_ordered_with_side(
                Threads::new(1).unwrap(),
                &CancelFlag::new(),
                JavaRandom::new(1),
                RngMode::ReaderOnly,
                Window::default(),
                |_, sink, side| {
                    sink(region(0), 0)?;
                    spin_until(&started);
                    for i in 1..4 {
                        sink(region(i), i)?;
                    }
                    let mine = Arc::clone(&order);
                    assert!(side.push(Box::new(move || {
                        mine.lock().unwrap().push("side".to_owned());
                    })));
                    gate.wait();
                    Ok(RegionRunStats::default())
                },
                |_| None,
                |r: &AssemblyRegion, _: &Helpers<'_>| {
                    let i = index_of(r);
                    if i == 0 {
                        started.store(true, Ordering::SeqCst);
                        gate.wait();
                    }
                    order.lock().unwrap().push(format!("r{i}"));
                    Ok(Weighed { index: i, bytes: 0 })
                },
                |_, turn| {
                    drop(turn);
                    Ok(())
                },
            )
            .unwrap();
            let order = order.lock().unwrap().clone();
            order
        });
        assert_eq!(order, ["r0", "side", "r1", "r2", "r3"]);
    }

    /// A side job queued when the run stops is dropped unrun, and its slot says so, waking the
    /// reader that waits on it; a side job pushed after the stop is refused and dropped too.
    #[test]
    fn a_side_job_dropped_at_stop_says_so() {
        let (result, queued, late, stopped) = watched(|| {
            // The only worker is busy with region 1 until the reader has its side job's outcome.
            let busy = AtomicBool::new(false);
            let release = AtomicBool::new(false);
            let pushed = AtomicBool::new(false);
            let outcomes = Mutex::new(None);
            let result = run_ordered_with_side(
                Threads::new(1).unwrap(),
                &CancelFlag::new(),
                JavaRandom::new(1),
                RngMode::ReaderOnly,
                Window::default(),
                |_, sink, side| {
                    sink(region(0), 0)?;
                    sink(region(1), 1)?;
                    spin_until(&busy);
                    let (job, slot) = chunk_job(empty_chunk(1, 10));
                    let accepted = side.push(job);
                    pushed.store(true, Ordering::SeqCst);
                    // Region 0's ordered stage now fails: the run stops and drops the side job.
                    let queued = slot.wait();
                    let stopped = side.is_stopped();
                    let (late_job, late_slot) = chunk_job(empty_chunk(1, 10));
                    let late_accepted = side.push(late_job);
                    let late = late_slot.try_take();
                    release.store(true, Ordering::SeqCst);
                    *outcomes.lock().unwrap() =
                        Some(((accepted, queued), (late_accepted, late), stopped));
                    Ok(RegionRunStats::default())
                },
                |r: &AssemblyRegion| {
                    let i = index_of(r);
                    (i == 0).then_some(Weighed { index: i, bytes: 0 })
                },
                |r: &AssemblyRegion, _: &Helpers<'_>| {
                    busy.store(true, Ordering::SeqCst);
                    spin_until(&release);
                    Ok(Weighed {
                        index: index_of(r),
                        bytes: 0,
                    })
                },
                |w, turn| {
                    drop(turn);
                    assert_eq!(w.index, 0);
                    spin_until(&pushed);
                    Err(HcError::Internal("stop here".into()))
                },
            );
            let (queued, late, stopped) = outcomes.into_inner().unwrap().unwrap();
            (result.map(|_| ()), queued, late, stopped)
        });
        assert!(
            matches!(result, Err(HcError::Internal(ref m)) if m == "stop here"),
            "{result:?}"
        );
        assert!(queued.0, "the side job was queued before the stop");
        assert!(matches!(queued.1, ChunkOutcome::Dropped), "{:?}", queued.1);
        assert!(stopped);
        assert!(!late.0, "a side job pushed after the stop was taken");
        assert!(
            matches!(late.1, Some(ChunkOutcome::Dropped)),
            "{:?}",
            late.1
        );
    }

    /// The reader pushes 100 side jobs (activity chunks), handing out a region every tenth, and
    /// then waits for each one's slot: every chunk completes, with its activity, at 1, 2 and 8
    /// workers, and every region still comes in order.
    #[test]
    fn run_ordered_with_side_runs_side_jobs() {
        for threads in [1, 2, 8] {
            let (seen, lens) = watched(move || {
                let mut seen = Vec::new();
                let mut lens = Vec::new();
                let lens_ref = &mut lens;
                run_ordered_with_side(
                    Threads::new(threads).unwrap(),
                    &CancelFlag::new(),
                    JavaRandom::new(1),
                    RngMode::Barrier,
                    Window::default(),
                    |_, sink, side| {
                        assert_eq!(side.workers(), threads);
                        let mut slots = Vec::new();
                        let mut index = 0;
                        for i in 0..100i32 {
                            if i % 10 == 0 {
                                sink(region(index), index)?;
                                index += 1;
                            }
                            let (job, slot) = chunk_job(empty_chunk(i + 1, i + 1 + i % 7));
                            assert!(side.push(job));
                            slots.push(slot);
                        }
                        for slot in slots {
                            match slot.wait() {
                                ChunkOutcome::Done(Ok(values)) => {
                                    assert!(values
                                        .iter()
                                        .all(|v| v.prob.to_bits() == 0 && v.soft_clips == 0));
                                    lens_ref.push(values.len());
                                }
                                other => panic!("{other:?}"),
                            }
                        }
                        assert!(!side.is_stopped());
                        Ok(RegionRunStats::default())
                    },
                    |_| None,
                    |r: &AssemblyRegion, _: &Helpers<'_>| {
                        Ok(Weighed {
                            index: index_of(r),
                            bytes: 0,
                        })
                    },
                    |w, turn| {
                        drop(turn);
                        seen.push(w.index);
                        Ok(())
                    },
                )
                .unwrap();
                (seen, lens)
            });
            assert_eq!(seen, (0..10).collect::<Vec<_>>(), "{threads} workers");
            let want: Vec<usize> = (0..100).map(|i| 1 + i % 7).collect();
            assert_eq!(lens, want, "{threads} workers");
        }
    }
}
