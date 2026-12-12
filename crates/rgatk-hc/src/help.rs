//! Idle workers helping with a heavy region.
//!
//! The workers of [`crate::par::run_ordered`] take their work from one `WorkQueue`: region jobs,
//! which the reader hands out; side jobs, which the reader pushes ahead of everything else
//! ([`crate::par::SideJobs`]: computations it may wait for, such as activity chunks); and help
//! tasks, which a worker publishes for the region it is working on ([`run_chunks`]). A task is a
//! number of units, each a pure function of its index; whoever claims a unit runs it and keeps
//! its outcome (its result or its panic) in the unit's slot, so the outcome does not depend on
//! which thread ran it. The owner then reads the slots in unit order, which gives what running
//! the units in order on one thread gives.
//!
//! The protocol:
//!
//! - The **owner** (the worker whose region calls [`run_chunks`]) publishes the task, then claims
//!   and runs unclaimed units itself until none is left or the run stops. It withdraws the task,
//!   closes it to claims, and waits only for the units a helper has already claimed.
//! - A **helper** is a worker without a region: `WorkQueue::next` gives it side jobs first, then
//!   help units before region jobs, and it claims and runs units of the oldest task until none
//!   is left or the run stops, then goes back to the queue.
//! - Claims go in unit order (one atomic counter per task), so the units claimed are always a
//!   prefix of the units, and a unit runs once.
//! - An idle worker waits on the queue's one condition variable for a side job, a help unit, a
//!   region job, or its end: the run stopped, or the queue closed (the reader is done) with no
//!   job of either kind left and none running (a side job counts as running while it runs, as a
//!   region does). So a heavy region at the end of the run still gets helpers. Every change to
//!   these is made under the queue's lock and notified: a job (side or region) wakes one idle
//!   worker, unless as many workers are already woken as jobs of either kind wait (a woken
//!   worker takes a job when it runs, if one is left); anything else wakes them all.
//!
//! Why it cannot deadlock: a helper running a unit waits for nothing (a unit is a computation),
//! and a helper that finds no unit left goes back to the queue, so it never waits for an owner.
//! A worker running a side job waits for nothing either (a side job is a computation too), and
//! an owner takes no side job while it owns a region (it takes work from the queue only between
//! jobs), so side jobs only delay regions and units, by their own running time.
//! An owner never waits for a unit nobody has started: every unclaimed unit is one it runs
//! itself. The units it waits for are being run by helpers, which finish them without waiting.
//! An owner never helps another task while it waits. So every region a worker takes finishes, as
//! [`crate::par`]'s argument needs. Nor does a job wait for a worker while one sleeps: a job is
//! queued without waking a worker only when as many woken workers are on their way as jobs wait,
//! or every sleeping worker is woken already; a woken worker takes a job when it runs if one is
//! left, and wakes another in its place if it helps instead. (The count of woken workers may be
//! too low, never too high: every worker that wakes, for whatever reason, takes one off it.) When
//! the run stops (`WorkQueue::stop`), the jobs not taken are dropped (a dropped side job tells
//! whoever waits for it), every idle worker wakes and ends, and owners and helpers claim no more
//! units: an owner then waits for at most the one unit each helper is running.

use std::collections::VecDeque;
use std::fmt;
use std::sync::atomic::{AtomicBool, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};

use rgatk_common::panic::{catch_quietly, Caught};

use crate::HcError;

/// A region stage's handle on the run's worker queue: [`run_chunks`] shares a region's units
/// with the idle workers through it. Cheap to copy; [`Helpers::none`] shares nothing.
#[derive(Clone, Copy)]
pub struct Helpers<'a> {
    board: Option<&'a dyn Board>,
}

impl Helpers<'static> {
    /// No helpers: [`run_chunks`] runs every unit on the calling thread.
    pub const fn none() -> Self {
        Helpers { board: None }
    }
}

impl Helpers<'_> {
    /// Whether this handle shares nothing ([`Helpers::none`]).
    pub fn is_none(&self) -> bool {
        self.board.is_none()
    }
}

impl fmt::Debug for Helpers<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Helpers")
            .field("shared", &!self.is_none())
            .finish()
    }
}

/// `f` on units `0..units`, with the idle workers of `helpers`' run: exactly what
/// `(0..units).map(&f).collect()` returns for a pure `f`, that is every unit's value in unit
/// order, or the first error in unit order. If the first failing unit (in unit order) panicked,
/// its panic is raised again here with its payload and message ([`Caught::resume`]: on a worker
/// of [`crate::par::run_ordered`], inside its `catch_quietly`, the message goes with the region's
/// panic and is printed only if and when the calling thread raises it in region order).
///
/// With [`Helpers::none`], or fewer than two units, the units run here, in order. Otherwise they
/// are published to the queue, and this thread runs unclaimed units until none is left; it then
/// waits only for the units a helper has claimed (see the module documentation). A panic in any
/// unit is caught and kept as that unit's outcome. If the run stops before every unit was claimed
/// and no claimed unit failed, the result is [`HcError::Interrupted`] (nobody takes it then).
pub fn run_chunks<T, F>(helpers: &Helpers<'_>, units: usize, f: F) -> Result<Vec<T>, HcError>
where
    T: Send + 'static,
    F: Fn(usize) -> Result<T, HcError> + Send + Sync + 'static,
{
    let board = match helpers.board {
        Some(board) if units >= 2 => board,
        _ => return (0..units).map(f).collect(),
    };
    let chunks = Arc::new(Chunks::new(units, f));
    let task: Arc<dyn Task> = chunks.clone();
    board.publish(Arc::clone(&task), units);
    while !board.is_stopped() {
        let Some(unit) = chunks.claim() else {
            break;
        };
        chunks.run(unit);
    }
    board.withdraw(&task);
    chunks.finish()
}

/// `f` with the helpers of a queue of its own whose `workers` threads only help (tests: a region
/// stage's [`run_chunks`] there shares its units with idle workers as on a run's queue). With 0
/// workers the units are still published, and the calling thread runs them all. The queue is
/// stopped and its threads joined when `f` returns or panics.
pub fn with_idle_helpers<R>(workers: usize, f: impl FnOnce(&Helpers<'_>) -> R) -> R {
    /// Stops the queue when dropped, so its threads end even if `f` panics.
    struct StopOnDrop<'q>(&'q WorkQueue<()>);
    impl Drop for StopOnDrop<'_> {
        fn drop(&mut self) {
            self.0.stop();
        }
    }
    let queue = WorkQueue::<()>::new();
    std::thread::scope(|s| {
        for _ in 0..workers {
            s.spawn(|| {
                while let Some(next) = queue.next(false) {
                    if let Next::Help(task) = next {
                        queue.help(&*task);
                    }
                }
            });
        }
        let _stop = StopOnDrop(&queue);
        f(&queue.helpers())
    })
}

/// What [`run_chunks`] needs of the queue (the queue's job type erased).
trait Board: Sync {
    /// The run has stopped: claim no more units.
    fn is_stopped(&self) -> bool;
    /// Offers `task`, of `units` units, to the idle workers.
    fn publish(&self, task: Arc<dyn Task>, units: usize);
    /// Takes `task` off the queue, if it is still there.
    fn withdraw(&self, task: &Arc<dyn Task>);
}

/// A published [`run_chunks`] call, as the helpers see it.
pub(crate) trait Task: Send + Sync {
    /// Whether a unit is left to claim.
    fn has_unclaimed(&self) -> bool;
    /// Claims the next unit and runs it to its end; false when no unit was left.
    fn run_next(&self) -> bool;
}

/// One unit's outcome.
enum Outcome<T> {
    Ran(Result<T, HcError>),
    Panicked(Caught),
}

/// The outcomes of a task's units, by unit, and how many there are.
struct Slots<T> {
    outcomes: Vec<Option<Outcome<T>>>,
    finished: usize,
}

/// A [`run_chunks`] call: `units` units of `f`.
struct Chunks<T, F> {
    f: F,
    units: usize,
    /// The next unit to claim; never above `units`, and `units` once claims are closed.
    next: AtomicUsize,
    slots: Mutex<Slots<T>>,
    /// Notified when a unit finishes (the owner waits for the helpers' units on it).
    finished: Condvar,
}

impl<T, F> Chunks<T, F>
where
    F: Fn(usize) -> Result<T, HcError>,
{
    fn new(units: usize, f: F) -> Self {
        Chunks {
            f,
            units,
            next: AtomicUsize::new(0),
            slots: Mutex::new(Slots {
                outcomes: (0..units).map(|_| None).collect(),
                finished: 0,
            }),
            finished: Condvar::new(),
        }
    }

    /// The slots; a panic while they were held cannot leave them inconsistent (they are only
    /// assigned and counted).
    fn lock(&self) -> MutexGuard<'_, Slots<T>> {
        self.slots.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The next unit, now claimed; None when every unit is claimed or claims are closed.
    fn claim(&self) -> Option<usize> {
        self.next
            .try_update(Ordering::AcqRel, Ordering::Acquire, |n| {
                (n < self.units).then_some(n + 1)
            })
            .ok()
    }

    /// Runs a claimed unit and keeps its outcome, a panic included.
    fn run(&self, unit: usize) {
        let outcome = match catch_quietly(|| (self.f)(unit)) {
            Ok(result) => Outcome::Ran(result),
            Err(panic) => Outcome::Panicked(panic),
        };
        let mut slots = self.lock();
        slots.outcomes[unit] = Some(outcome);
        slots.finished += 1;
        drop(slots);
        self.finished.notify_all();
    }

    /// Closes the task to claims, waits for the units claimed (by helpers: the owner's own are
    /// done), and gives the outcome in unit order. The units claimed are units `0..claimed`, so
    /// the first failure among them is the first in unit order; with no failure and units left
    /// unclaimed (the run stopped), the result is unknown: [`HcError::Interrupted`].
    fn finish(&self) -> Result<Vec<T>, HcError> {
        let claimed = self.next.swap(self.units, Ordering::AcqRel);
        let mut slots = self.lock();
        while slots.finished < claimed {
            slots = self
                .finished
                .wait(slots)
                .unwrap_or_else(PoisonError::into_inner);
        }
        let outcomes = std::mem::take(&mut slots.outcomes);
        drop(slots);
        let mut values = Vec::with_capacity(claimed);
        for outcome in outcomes.into_iter().take(claimed) {
            match outcome {
                Some(Outcome::Ran(Ok(value))) => values.push(value),
                Some(Outcome::Ran(Err(e))) => return Err(e),
                Some(Outcome::Panicked(panic)) => panic.resume(),
                None => {
                    return Err(HcError::Internal(
                        "a claimed unit finished without an outcome".to_owned(),
                    ))
                }
            }
        }
        if claimed < self.units {
            return Err(HcError::Interrupted);
        }
        Ok(values)
    }
}

impl<T, F> Task for Chunks<T, F>
where
    T: Send,
    F: Fn(usize) -> Result<T, HcError> + Send + Sync,
{
    fn has_unclaimed(&self) -> bool {
        self.next.load(Ordering::Acquire) < self.units
    }

    fn run_next(&self) -> bool {
        match self.claim() {
            Some(unit) => {
                self.run(unit);
                true
            }
            None => false,
        }
    }
}

/// What a worker takes from the queue ([`WorkQueue::next`]).
pub(crate) enum Next<J> {
    /// A task with units to claim: run them with [`WorkQueue::help`].
    Help(Arc<dyn Task>),
    /// A job (a region, or an urgent side job); the worker's next [`WorkQueue::next`] says when
    /// it is done.
    Job(J),
}

/// How the workers waited on a run's queue (`RGATK_HC_STATS`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct QueueWaits {
    /// The times a worker went to sleep for want of work.
    pub sleeps: u64,
    /// Of those, the times a worker went back to sleep at once: it was woken, and found nothing
    /// to do (a worker coming back from its region, or one woken before it, had taken the job).
    pub idle_wakeups: u64,
}

/// What the helpers did in a run.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct HelpCounts {
    /// Tasks published: regions whose units were shared.
    pub regions_shared: u64,
    /// Their units.
    pub units: u64,
    /// The units run by a worker other than the region's.
    pub units_by_helpers: u64,
}

/// The run's worker queue: region jobs and urgent side jobs from the reader, help tasks from the
/// workers that own a heavy region (see the module documentation).
pub(crate) struct WorkQueue<J> {
    state: Mutex<QueueState<J>>,
    /// Idle workers wait on it.
    cv: Condvar,
    /// Set under the lock when the run stops; read without it by owners and helpers.
    stopped: AtomicBool,
    regions_shared: AtomicU64,
    units: AtomicU64,
    units_by_helpers: AtomicU64,
}

/// What the lock of [`WorkQueue`] holds.
struct QueueState<J> {
    /// Urgent jobs ([`WorkQueue::push_urgent`]), taken before help units and jobs.
    urgent: VecDeque<J>,
    jobs: VecDeque<J>,
    /// Published tasks, oldest first. A task with no unclaimed unit left stays until its owner
    /// withdraws it or a worker passes over it.
    tasks: VecDeque<Arc<dyn Task>>,
    /// No more jobs will come.
    closed: bool,
    /// Workers running a job (urgent or not).
    running: usize,
    /// Workers waiting on the condition variable.
    idle: usize,
    /// Of those, the ones woken (notified, not yet running again): each will take a job if one
    /// is left when it runs.
    woken: usize,
    waits: QueueWaits,
}

impl<J> QueueState<J> {
    /// Whether to wake one more idle worker for the jobs (urgent or not): only when fewer
    /// workers are woken than jobs wait, and some idle worker is not woken yet. Counts it as woken.
    /// A job pushed while a woken worker is still on its way would otherwise wake a second worker,
    /// which then finds nothing (the first, or a worker coming back from its region, takes the
    /// job).
    fn wake_for_jobs(&mut self) -> bool {
        let wake = self.woken < self.urgent.len() + self.jobs.len() && self.idle > self.woken;
        self.woken += wake as usize;
        wake
    }

    /// Every idle worker is about to be woken ([`Condvar::notify_all`]).
    fn wake_all(&mut self) {
        self.woken = self.idle;
    }
}

impl<J: Send> WorkQueue<J> {
    pub(crate) fn new() -> Self {
        WorkQueue {
            state: Mutex::new(QueueState {
                urgent: VecDeque::new(),
                jobs: VecDeque::new(),
                tasks: VecDeque::new(),
                closed: false,
                running: 0,
                idle: 0,
                woken: 0,
                waits: QueueWaits::default(),
            }),
            cv: Condvar::new(),
            stopped: AtomicBool::new(false),
            regions_shared: AtomicU64::new(0),
            units: AtomicU64::new(0),
            units_by_helpers: AtomicU64::new(0),
        }
    }

    /// The lock; a panic while it was held (none can happen under it) would not matter.
    fn lock(&self) -> MutexGuard<'_, QueueState<J>> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The handle a region stage on this queue's workers gets.
    pub(crate) fn helpers(&self) -> Helpers<'_> {
        Helpers { board: Some(self) }
    }

    /// Whether the run has stopped.
    pub(crate) fn is_stopped(&self) -> bool {
        self.stopped.load(Ordering::SeqCst)
    }

    /// Hands `job` to the workers, waking an idle one unless one is woken for it already (see
    /// [`QueueState::wake_for_jobs`]); false (the job dropped) once the run has stopped.
    pub(crate) fn push(&self, job: J) -> bool {
        let mut state = self.lock();
        if self.is_stopped() {
            return false;
        }
        state.jobs.push_back(job);
        let wake = state.wake_for_jobs();
        drop(state);
        if wake {
            self.cv.notify_one();
        }
        true
    }

    /// Hands `job` to the workers ahead of every help unit and every job pushed with
    /// [`WorkQueue::push`] (the reader's side jobs, which it may wait for), waking an idle worker
    /// as `push` does; false (the job dropped) once the run has stopped.
    pub(crate) fn push_urgent(&self, job: J) -> bool {
        let mut state = self.lock();
        if self.is_stopped() {
            return false;
        }
        state.urgent.push_back(job);
        let wake = state.wake_for_jobs();
        drop(state);
        if wake {
            self.cv.notify_one();
        }
        true
    }

    /// No more jobs: a worker ends once no job is left and no region runs.
    pub(crate) fn close(&self) {
        let mut state = self.lock();
        state.closed = true;
        state.wake_all();
        drop(state);
        self.cv.notify_all();
    }

    /// Stops the run: the queue is closed, the jobs not taken (urgent or not) are dropped, the
    /// tasks taken off, no unit is claimed any more, and every waiting worker wakes and ends. The
    /// jobs are dropped after the lock is released (dropping one may notify its waiter).
    pub(crate) fn stop(&self) {
        let mut state = self.lock();
        self.stopped.store(true, Ordering::SeqCst);
        state.closed = true;
        let urgent = std::mem::take(&mut state.urgent);
        let jobs = std::mem::take(&mut state.jobs);
        state.tasks.clear();
        state.wake_all();
        drop(state);
        self.cv.notify_all();
        drop(urgent);
        drop(jobs);
    }

    /// A worker's next work, waiting for some: the oldest urgent job first, then units of the
    /// oldest task with units left, then the oldest job (a job of either kind is counted as
    /// running until the worker asks again with `job_done` set: done with it). None when the
    /// worker ends: the run stopped, or the queue is closed with no job of either kind left and
    /// none running (the last worker to see it wakes the others, which end too).
    pub(crate) fn next(&self, job_done: bool) -> Option<Next<J>> {
        let mut state = self.lock();
        if job_done {
            state.running -= 1;
        }
        let mut woke = false;
        loop {
            if self.is_stopped() {
                return None;
            }
            if let Some(job) = state.urgent.pop_front() {
                state.running += 1;
                return Some(Next::Job(job));
            }
            while let Some(task) = state.tasks.front() {
                if task.has_unclaimed() {
                    let task = Arc::clone(task);
                    // A worker woken for a job may be this one: pass the wake-up on.
                    let wake = state.wake_for_jobs();
                    drop(state);
                    if wake {
                        self.cv.notify_one();
                    }
                    return Some(Next::Help(task));
                }
                state.tasks.pop_front();
            }
            if let Some(job) = state.jobs.pop_front() {
                state.running += 1;
                return Some(Next::Job(job));
            }
            if state.closed && state.running == 0 {
                let others = state.idle > state.woken;
                state.wake_all();
                drop(state);
                if others {
                    self.cv.notify_all();
                }
                return None;
            }
            state.waits.sleeps += 1;
            state.waits.idle_wakeups += woke as u64;
            state.idle += 1;
            state = self.cv.wait(state).unwrap_or_else(PoisonError::into_inner);
            state.idle -= 1;
            state.woken = state.woken.saturating_sub(1);
            woke = true;
        }
    }

    /// Runs units of `task` on this idle worker until none is left or the run stops.
    pub(crate) fn help(&self, task: &dyn Task) {
        while !self.is_stopped() && task.run_next() {
            self.units_by_helpers.fetch_add(1, Ordering::Relaxed);
        }
    }

    /// How the workers waited so far.
    pub(crate) fn waits(&self) -> QueueWaits {
        self.lock().waits
    }

    /// What the helpers did so far.
    pub(crate) fn counts(&self) -> HelpCounts {
        HelpCounts {
            regions_shared: self.regions_shared.load(Ordering::Relaxed),
            units: self.units.load(Ordering::Relaxed),
            units_by_helpers: self.units_by_helpers.load(Ordering::Relaxed),
        }
    }
}

impl<J: Send> Board for WorkQueue<J> {
    fn is_stopped(&self) -> bool {
        WorkQueue::is_stopped(self)
    }

    fn publish(&self, task: Arc<dyn Task>, units: usize) {
        let mut state = self.lock();
        if self.is_stopped() {
            // No helper after the stop; the owner sees it and stops too.
            return;
        }
        state.tasks.push_back(task);
        state.wake_all();
        drop(state);
        self.regions_shared.fetch_add(1, Ordering::Relaxed);
        self.units.fetch_add(units as u64, Ordering::Relaxed);
        self.cv.notify_all();
    }

    fn withdraw(&self, task: &Arc<dyn Task>) {
        self.lock().tasks.retain(|t| !Arc::ptr_eq(t, task));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A task with `n` units that do nothing.
    struct Units(AtomicUsize);

    impl Task for Units {
        fn has_unclaimed(&self) -> bool {
            self.0.load(Ordering::SeqCst) > 0
        }

        fn run_next(&self) -> bool {
            self.0
                .try_update(Ordering::SeqCst, Ordering::SeqCst, |n| n.checked_sub(1))
                .is_ok()
        }
    }

    /// The job `next` gives, or a panic for a help task or the end.
    fn job<J>(next: Option<Next<J>>) -> J {
        match next {
            Some(Next::Job(job)) => job,
            Some(Next::Help(_)) => panic!("a help task, not a job"),
            None => panic!("the end, not a job"),
        }
    }

    /// Urgent jobs come before help units, and help units before jobs, whatever the order they
    /// were queued in; an urgent job is counted as running like a job.
    #[test]
    fn urgent_jobs_come_before_help_units_and_jobs() {
        let queue = WorkQueue::<&'static str>::new();
        assert!(queue.push("job 1"));
        let task: Arc<dyn Task> = Arc::new(Units(AtomicUsize::new(2)));
        queue.publish(Arc::clone(&task), 2);
        assert!(queue.push_urgent("urgent 1"));
        assert!(queue.push("job 2"));
        assert!(queue.push_urgent("urgent 2"));
        assert_eq!(job(queue.next(false)), "urgent 1");
        assert_eq!(queue.lock().running, 1);
        assert_eq!(job(queue.next(true)), "urgent 2");
        match queue.next(true) {
            Some(Next::Help(t)) => queue.help(&*t),
            _ => panic!("help units before the jobs"),
        }
        assert!(!task.has_unclaimed());
        assert_eq!(job(queue.next(false)), "job 1");
        assert_eq!(job(queue.next(true)), "job 2");
        queue.close();
        assert!(
            queue.next(true).is_none(),
            "closed, nothing left or running"
        );
    }

    /// An urgent job wakes an idle worker, as a job does (a worker not woken within 60 s is a
    /// lost wake-up: the queue is then stopped, which wakes it, and the test fails).
    #[test]
    fn an_urgent_job_wakes_an_idle_worker() {
        let queue = WorkQueue::<&'static str>::new();
        std::thread::scope(|scope| {
            let (tx, rx) = std::sync::mpsc::channel();
            let queue = &queue;
            scope.spawn(move || {
                let next = queue.next(false);
                let _ = tx.send(next.map(|n| job(Some(n))));
            });
            while queue.lock().idle == 0 {
                std::thread::yield_now();
            }
            assert!(queue.push_urgent("urgent"));
            let got = rx.recv_timeout(std::time::Duration::from_secs(60));
            queue.stop();
            assert_eq!(got, Ok(Some("urgent")), "the idle worker was not woken");
        });
    }

    /// Stopping the run drops the urgent jobs and the jobs not taken, and refuses later ones.
    #[test]
    fn stop_drops_both_lanes() {
        let held = Arc::new(());
        let queue = WorkQueue::<Arc<()>>::new();
        assert!(queue.push(Arc::clone(&held)));
        assert!(queue.push_urgent(Arc::clone(&held)));
        assert_eq!(Arc::strong_count(&held), 3);
        queue.stop();
        assert_eq!(Arc::strong_count(&held), 1);
        assert!(!queue.push_urgent(Arc::clone(&held)));
        assert!(!queue.push(Arc::clone(&held)));
        assert_eq!(Arc::strong_count(&held), 1);
        assert!(queue.next(false).is_none());
    }
}
