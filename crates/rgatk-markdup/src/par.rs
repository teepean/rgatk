//! Ordered parallel work: items are worked on by several threads and come out in input order, so
//! the result does not depend on the thread count (spec "Multithreading").
//!
//! `ordered_map` is the core: one producer thread reads the input, `threads` workers transform
//! items, and the calling thread puts the results back in input order and passes them on. With
//! one thread it is a plain loop on the calling thread. `OrderedIter` (pull: CRAM decoding) and
//! `OrderedPush` (push: CRAM encoding) run it on a background thread, or inline with one thread.
use std::any::Any;
use std::collections::BTreeMap;
use std::panic::AssertUnwindSafe;
use std::sync::mpsc::{self, Receiver, RecvTimeoutError, SyncSender};
use std::sync::{Arc, Mutex};
use std::thread::JoinHandle;
use std::time::Duration;

use crate::cancel::CancelFlag;
use crate::error::MarkDupError;
use crate::threads::Threads;

/// How long the calling thread waits for a result before it looks at the cancel flag again.
const CANCEL_POLL: Duration = Duration::from_millis(50);

/// Applies `work` to every item of `input` and passes the results to `sink` in input order.
///
/// One producer thread reads `input`, `threads` workers run `work`, and the calling thread
/// reorders the results and runs `sink`. At most `2 × threads` items are read but not yet passed
/// to `sink` (a `sync_channel` of credits bounds memory). The first error in input order wins:
/// an `Err` item of `input` is returned after the results of every item before it reached
/// `sink`, and an error of `sink` is returned at once; either way nothing later reaches `sink`
/// and the threads are stopped and joined before returning. `cancel` is polled while waiting
/// (`Interrupted`).
///
/// With `threads = 1` it is a plain loop on the calling thread: no thread is started.
pub fn ordered_map<T: Send, R: Send>(
    threads: Threads,
    cancel: &CancelFlag,
    input: impl Iterator<Item = Result<T, MarkDupError>> + Send,
    work: impl Fn(T) -> R + Sync,
    mut sink: impl FnMut(R) -> Result<(), MarkDupError>,
) -> Result<(), MarkDupError> {
    if threads.is_single() {
        for item in input {
            cancel.check()?;
            sink(work(item?))?;
        }
        return Ok(());
    }

    let window = 2 * threads.get();
    let (job_tx, job_rx) = mpsc::sync_channel::<(usize, T)>(window);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let work = &work;
    // A worker's panic, raised again on the calling thread once every thread is joined (a
    // worker that died would leave the reorder buffer waiting for its item).
    let panicked: Mutex<Option<Box<dyn Any + Send>>> = Mutex::new(None);
    let panicked_ref = &panicked;
    let result = std::thread::scope(|scope| {
        let (credit_tx, credit_rx) = mpsc::sync_channel::<()>(window);
        for _ in 0..window {
            credit_tx.send(()).expect("the receiver is alive");
        }
        let (done_tx, done_rx) = mpsc::channel::<(usize, Result<R, MarkDupError>)>();

        let producer_done = done_tx.clone();
        scope.spawn(move || {
            let mut input = input;
            for i in 0.. {
                // A credit per item: returned once its result has been passed to the sink.
                if credit_rx.recv().is_err() {
                    break;
                }
                match input.next() {
                    None => break,
                    Some(Ok(item)) => {
                        if job_tx.send((i, item)).is_err() {
                            break;
                        }
                    }
                    Some(Err(e)) => {
                        let _ = producer_done.send((i, Err(e)));
                        break;
                    }
                }
            }
        });
        for _ in 0..threads.get() {
            let job_rx = Arc::clone(&job_rx);
            let done_tx = done_tx.clone();
            scope.spawn(move || loop {
                let job = job_rx.lock().expect("no panic while receiving").recv();
                let Ok((i, item)) = job else {
                    break;
                };
                match std::panic::catch_unwind(AssertUnwindSafe(|| work(item))) {
                    Ok(r) => {
                        if done_tx.send((i, Ok(r))).is_err() {
                            break;
                        }
                    }
                    Err(panic) => {
                        *panicked_ref.lock().unwrap_or_else(|p| p.into_inner()) = Some(panic);
                        let _ = done_tx.send((i, Err(MarkDupError::Interrupted)));
                        break;
                    }
                }
            });
        }
        drop(done_tx);

        let mut pending: BTreeMap<usize, Result<R, MarkDupError>> = BTreeMap::new();
        let mut next = 0usize;
        let result = 'run: loop {
            if let Err(e) = cancel.check() {
                break 'run Err(e);
            }
            match done_rx.recv_timeout(CANCEL_POLL) {
                Ok((i, r)) => {
                    pending.insert(i, r);
                    while let Some(r) = pending.remove(&next) {
                        next += 1;
                        if let Err(e) = r.and_then(&mut sink) {
                            break 'run Err(e);
                        }
                        let _ = credit_tx.send(());
                    }
                }
                Err(RecvTimeoutError::Timeout) => {}
                // The producer and every worker are done.
                Err(RecvTimeoutError::Disconnected) => break 'run Ok(()),
            }
        };
        // Stops the producer (no more credits) and the workers (nobody takes their results);
        // the scope joins them.
        drop(credit_tx);
        drop(done_rx);
        result
    });
    if let Some(panic) = panicked.into_inner().unwrap_or_else(|p| p.into_inner()) {
        std::panic::resume_unwind(panic);
    }
    result
}

/// `ordered_map` as an iterator of its results (`ordered_iter`).
pub struct OrderedIter<R> {
    state: IterState<R>,
}

type BoxedResults<R> = Box<dyn Iterator<Item = Result<R, MarkDupError>> + Send>;

enum IterState<R> {
    /// One thread: the items are worked on as `next` asks for them.
    Inline(BoxedResults<R>),
    /// `ordered_map` on a background thread, handing results over a bounded channel.
    Background {
        results: Receiver<Result<R, MarkDupError>>,
        handle: JoinHandle<()>,
    },
    /// After the end or an error.
    Done,
}

/// The results of `work` on every item of `input`, in input order; the first error (of `input`
/// or of `work`, in input order) ends the iteration. With more than one thread `ordered_map`
/// runs on a background thread and works ahead of the consumer, at most a few results beyond
/// `ordered_map`'s window; dropping the iterator stops and joins it. With one thread, each item
/// is read and worked on when `next` asks for it, on the calling thread.
pub fn ordered_iter<T, R, I, F>(
    threads: Threads,
    cancel: CancelFlag,
    input: I,
    work: F,
) -> OrderedIter<R>
where
    T: Send + 'static,
    R: Send + 'static,
    I: Iterator<Item = Result<T, MarkDupError>> + Send + 'static,
    F: Fn(T) -> Result<R, MarkDupError> + Send + Sync + 'static,
{
    if threads.is_single() {
        return OrderedIter {
            state: IterState::Inline(Box::new(input.map(move |item| item.and_then(&work)))),
        };
    }
    let (tx, results) = mpsc::sync_channel(2);
    let handle = std::thread::spawn(move || {
        let ran = ordered_map(threads, &cancel, input, work, |r| {
            // A closed channel: the consumer is gone; stop (the error is not reported).
            tx.send(Ok(r?)).map_err(|_| MarkDupError::Interrupted)
        });
        if let Err(e) = ran {
            let _ = tx.send(Err(e));
        }
    });
    OrderedIter {
        state: IterState::Background { results, handle },
    }
}

impl<R> Iterator for OrderedIter<R> {
    type Item = Result<R, MarkDupError>;

    fn next(&mut self) -> Option<Self::Item> {
        let item = match &mut self.state {
            IterState::Inline(items) => items.next(),
            IterState::Background { results, .. } => match results.recv() {
                Ok(r) => Some(r),
                Err(_) => {
                    // The thread ended without an error: the end, unless it panicked.
                    if let IterState::Background { handle, .. } =
                        std::mem::replace(&mut self.state, IterState::Done)
                    {
                        if let Err(panic) = handle.join() {
                            std::panic::resume_unwind(panic);
                        }
                    }
                    None
                }
            },
            IterState::Done => None,
        };
        if !matches!(item, Some(Ok(_))) {
            self.state = IterState::Done;
        }
        item
    }
}

impl<R> Drop for OrderedIter<R> {
    fn drop(&mut self) {
        if let IterState::Background { results, handle } =
            std::mem::replace(&mut self.state, IterState::Done)
        {
            drop(results);
            let joined = handle.join();
            if let Err(panic) = joined {
                if !std::thread::panicking() {
                    std::panic::resume_unwind(panic);
                }
            }
        }
    }
}

type Work<T, R> = Box<dyn Fn(T) -> R + Send + Sync>;
type Sink<S, R> = Box<dyn FnMut(&mut S, R) -> Result<(), MarkDupError> + Send>;

/// `ordered_map` fed by `push` (`ordered_push`).
pub struct OrderedPush<T, R, S> {
    state: PushState<T, R, S>,
}

enum PushState<T, R, S> {
    /// One thread: `push` works on the item and passes the result to the sink at once.
    Inline {
        work: Work<T, R>,
        sink: Sink<S, R>,
        state: S,
    },
    /// `ordered_map` on a background thread, reading the pushed items from a channel.
    Background {
        items: SyncSender<T>,
        handle: JoinHandle<(S, Result<(), MarkDupError>)>,
    },
    /// After an error, or `finish`.
    Failed,
}

/// Pushed items go through `work`, and the results to `sink` (with `state`, which `finish` gives
/// back) in push order: `ordered_map` with the pushes as its input. With more than one thread it
/// runs on a background thread: `push` returns once the item is handed over, and the error of an
/// item is reported by a later `push`, `finish` or `abandon`. With one thread `push` works on
/// the item and runs the sink before it returns, on the calling thread.
pub fn ordered_push<T, R, S>(
    threads: Threads,
    cancel: CancelFlag,
    state: S,
    work: impl Fn(T) -> R + Send + Sync + 'static,
    sink: impl FnMut(&mut S, R) -> Result<(), MarkDupError> + Send + 'static,
) -> OrderedPush<T, R, S>
where
    T: Send + 'static,
    R: Send + 'static,
    S: Send + 'static,
{
    if threads.is_single() {
        return OrderedPush {
            state: PushState::Inline {
                work: Box::new(work),
                sink: Box::new(sink),
                state,
            },
        };
    }
    let (items, rx) = mpsc::sync_channel::<T>(1);
    let handle = std::thread::spawn(move || {
        let mut state = state;
        let mut sink = sink;
        let ran = ordered_map(threads, &cancel, rx.into_iter().map(Ok), work, |r| {
            sink(&mut state, r)
        });
        (state, ran)
    });
    OrderedPush {
        state: PushState::Background { items, handle },
    }
}

/// Joins the background thread: its state, or the first error of the items pushed.
fn join<S>(handle: JoinHandle<(S, Result<(), MarkDupError>)>) -> Result<S, MarkDupError> {
    match handle.join() {
        Ok((state, Ok(()))) => Ok(state),
        Ok((_, Err(e))) => Err(e),
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

impl<T, R, S> OrderedPush<T, R, S> {
    pub fn push(&mut self, item: T) -> Result<(), MarkDupError> {
        match &mut self.state {
            PushState::Inline { work, sink, state } => {
                let r = work(item);
                let sunk = sink(state, r);
                if sunk.is_err() {
                    self.state = PushState::Failed;
                }
                sunk
            }
            PushState::Background { items, .. } => {
                if items.send(item).is_ok() {
                    return Ok(());
                }
                // The thread stopped: an earlier item failed.
                let PushState::Background { handle, .. } =
                    std::mem::replace(&mut self.state, PushState::Failed)
                else {
                    unreachable!()
                };
                Err(join(handle).err().unwrap_or(MarkDupError::Interrupted))
            }
            PushState::Failed => Err(failed()),
        }
    }

    /// Waits for every pushed item; the state, or the first error in push order.
    pub fn finish(mut self) -> Result<S, MarkDupError> {
        match std::mem::replace(&mut self.state, PushState::Failed) {
            PushState::Inline { state, .. } => Ok(state),
            PushState::Background { items, handle } => {
                drop(items);
                join(handle)
            }
            PushState::Failed => Err(failed()),
        }
    }

    /// The caller stops with `error` after the items pushed so far: waits for them and returns
    /// the first error among them, else `error`. Items whose errors were already reported (and
    /// one thread, where every error is reported by its `push`) give `error`.
    pub fn abandon(mut self, error: MarkDupError) -> MarkDupError {
        match std::mem::replace(&mut self.state, PushState::Failed) {
            PushState::Background { items, handle } => {
                drop(items);
                join(handle).err().unwrap_or(error)
            }
            PushState::Inline { .. } | PushState::Failed => error,
        }
    }
}

fn failed() -> MarkDupError {
    MarkDupError::Unsupported("the output writer already failed".to_string())
}

impl<T, R, S> Drop for OrderedPush<T, R, S> {
    fn drop(&mut self) {
        if let PushState::Background { items, handle } =
            std::mem::replace(&mut self.state, PushState::Failed)
        {
            drop(items);
            let joined = handle.join();
            if let Err(panic) = joined {
                if !std::thread::panicking() {
                    std::panic::resume_unwind(panic);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;
    use std::sync::atomic::{AtomicUsize, Ordering};

    thread_local! {
        static MARKED: Cell<bool> = const { Cell::new(false) };
    }

    fn t(n: usize) -> Threads {
        Threads::new(n).unwrap()
    }

    /// A little work that takes longer for some items, so results arrive out of order.
    fn slow_square(i: u64) -> u64 {
        if i.is_multiple_of(7) {
            std::thread::sleep(Duration::from_micros(300));
        }
        i * i
    }

    #[test]
    fn ordered_map_keeps_order_and_first_error() {
        for threads in [1, 2, 3, 8] {
            let mut got = Vec::new();
            ordered_map(
                t(threads),
                &CancelFlag::new(),
                (0..500u64).map(Ok),
                slow_square,
                |r| {
                    got.push(r);
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(
                got,
                (0..500).map(|i| i * i).collect::<Vec<_>>(),
                "{threads}"
            );

            // An input error: everything before it, then it; nothing after.
            let mut got = Vec::new();
            let input = (0..500u64).map(|i| {
                if i == 200 || i == 300 {
                    Err(MarkDupError::Bam(format!("input {i}")))
                } else {
                    Ok(i)
                }
            });
            let e = ordered_map(t(threads), &CancelFlag::new(), input, slow_square, |r| {
                got.push(r);
                Ok(())
            })
            .unwrap_err();
            assert_eq!(e.to_string(), "BAM error: input 200", "{threads}");
            assert_eq!(got.len(), 200, "{threads}");

            // Work errors (in the results) stop at the first in input order, though later ones
            // may finish first.
            let mut got = Vec::new();
            let e = ordered_map(
                t(threads),
                &CancelFlag::new(),
                (0..500u64).map(Ok),
                |i| {
                    if i == 150 {
                        std::thread::sleep(Duration::from_millis(5));
                    }
                    if i == 150 || i == 151 || i == 400 {
                        Err(MarkDupError::Bam(format!("work {i}")))
                    } else {
                        Ok(i)
                    }
                },
                |r| {
                    got.push(r?);
                    Ok(())
                },
            )
            .unwrap_err();
            assert_eq!(e.to_string(), "BAM error: work 150", "{threads}");
            assert_eq!(got, (0..150).collect::<Vec<_>>(), "{threads}");
        }
    }

    /// Memory is bounded: the producer is never more than the window ahead of the sink.
    #[test]
    fn ordered_map_bounds_items_in_flight() {
        let read = AtomicUsize::new(0);
        let mut sunk = 0;
        let input = (0..1000u64).map(|i| {
            read.fetch_add(1, Ordering::SeqCst);
            Ok(i)
        });
        ordered_map(t(3), &CancelFlag::new(), input, slow_square, |_| {
            sunk += 1;
            let ahead = read.load(Ordering::SeqCst) - sunk;
            assert!(ahead <= 2 * 3, "{ahead} items read ahead");
            Ok(())
        })
        .unwrap();
        assert_eq!(sunk, 1000);
    }

    /// One thread: the input, the work and the sink all run on the calling thread.
    #[test]
    fn one_thread_spawns_nothing() {
        std::thread::spawn(|| {
            MARKED.with(|m| m.set(true));
            let on_caller = || MARKED.with(Cell::get);
            let input = (0..50u64).map(|i| {
                assert!(on_caller());
                Ok(i)
            });
            let mut n = 0;
            ordered_map(
                Threads::ONE,
                &CancelFlag::new(),
                input,
                |i| {
                    assert!(on_caller());
                    i
                },
                |_| {
                    assert!(on_caller());
                    n += 1;
                    Ok(())
                },
            )
            .unwrap();
            assert_eq!(n, 50);

            let input = (0..30u64).map(|i| {
                assert!(MARKED.with(Cell::get));
                Ok(i)
            });
            let it = ordered_iter(Threads::ONE, CancelFlag::new(), input, |i| {
                assert!(MARKED.with(Cell::get));
                Ok(i)
            });
            assert_eq!(it.map(Result::unwrap).count(), 30);

            let mut p = ordered_push(
                Threads::ONE,
                CancelFlag::new(),
                0u64,
                |i: u64| {
                    assert!(MARKED.with(Cell::get));
                    i
                },
                |s, i| {
                    assert!(MARKED.with(Cell::get));
                    *s += i;
                    Ok(())
                },
            );
            for i in 0..10 {
                p.push(i).unwrap();
            }
            assert_eq!(p.finish().unwrap(), 45);
        })
        .join()
        .unwrap();
    }

    #[test]
    fn ordered_iter_and_push_keep_order_and_first_error() {
        for threads in [1, 2, 5] {
            let it = ordered_iter(t(threads), CancelFlag::new(), (0..300u64).map(Ok), |i| {
                if i == 120 || i == 200 {
                    Err(MarkDupError::Bam(format!("work {i}")))
                } else {
                    Ok(slow_square(i))
                }
            });
            let got: Vec<_> = it.collect();
            assert_eq!(got.len(), 121, "{threads}");
            assert_eq!(
                got[120].as_ref().unwrap_err().to_string(),
                "BAM error: work 120"
            );
            assert!(got[..120]
                .iter()
                .enumerate()
                .all(|(i, r)| *r.as_ref().unwrap() == (i * i) as u64));

            // Dropped early: the background thread is stopped and joined.
            let mut it = ordered_iter(t(threads), CancelFlag::new(), (0..100_000u64).map(Ok), Ok);
            assert_eq!(it.next().unwrap().unwrap(), 0);
            drop(it);

            let mut p = ordered_push(
                t(threads),
                CancelFlag::new(),
                Vec::new(),
                slow_square,
                |s: &mut Vec<u64>, r| {
                    s.push(r);
                    Ok(())
                },
            );
            for i in 0..200 {
                p.push(i).unwrap();
            }
            assert_eq!(
                p.finish().unwrap(),
                (0..200).map(|i| i * i).collect::<Vec<_>>()
            );

            // The first failing item's error, whether found by a push or by abandon.
            let mut p = ordered_push(
                t(threads),
                CancelFlag::new(),
                (),
                |i: u64| i,
                |_, i| {
                    if i >= 50 {
                        Err(MarkDupError::Bam(format!("sink {i}")))
                    } else {
                        Ok(())
                    }
                },
            );
            let mut first = None;
            for i in 0..60 {
                if let Err(e) = p.push(i) {
                    first = Some(e);
                    break;
                }
            }
            let e = match first {
                Some(e) => e,
                None => p.abandon(MarkDupError::Bam("caller".into())),
            };
            assert_eq!(e.to_string(), "BAM error: sink 50", "{threads}");
        }
    }

    #[test]
    fn cancel_stops_ordered_map() {
        let cancel = CancelFlag::new();
        cancel.cancel();
        for threads in [1, 4] {
            let e = ordered_map(t(threads), &cancel, (0..10u64).map(Ok), |i| i, |_| Ok(()))
                .unwrap_err();
            assert!(matches!(e, MarkDupError::Interrupted));
        }
    }
}
