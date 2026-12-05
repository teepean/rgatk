//! `par` catches a panic on a worker or producer without the panic hook printing it: a panic on
//! an item only read ahead of an earlier error is dropped and leaves no trace on stderr (as with
//! one thread, where that item is never read), and a reached panic is raised on the caller with
//! its payload. One test in its own binary, so the counting hook it installs comes first.
use std::sync::atomic::{AtomicUsize, Ordering};

use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::par::{ordered_iter, ordered_map};
use rgatk_markdup::threads::Threads;

static HOOK_CALLS: AtomicUsize = AtomicUsize::new(0);

/// Work that sleeps a little (so workers run ahead) and panics on items `from..`.
fn panics_from(from: u64) -> impl Fn(u64) -> u64 + Send + Sync + 'static {
    move |i| {
        std::thread::sleep(std::time::Duration::from_millis(2));
        if i >= from {
            panic!("boom {i}");
        }
        i
    }
}

fn error_at(n: u64) -> impl Iterator<Item = Result<u64, MarkDupError>> + Send + 'static {
    (0..30u64).map(move |i| {
        if i == n {
            Err(MarkDupError::Interrupted)
        } else {
            Ok(i)
        }
    })
}

#[test]
fn read_ahead_panics_are_not_printed() {
    std::panic::set_hook(Box::new(|_| {
        HOOK_CALLS.fetch_add(1, Ordering::SeqCst);
    }));
    let threads = Threads::new(4).unwrap();
    let cancel = CancelFlag::new();

    // ordered_map: an input error at item 5, panics on every item a worker may read after it.
    let mut got = Vec::new();
    let ran = ordered_map(threads, &cancel, error_at(5), panics_from(6), |r| {
        got.push(r);
        Ok(())
    });
    assert!(matches!(ran, Err(MarkDupError::Interrupted)), "{ran:?}");
    assert_eq!(got, [0, 1, 2, 3, 4]);

    // ordered_iter: the same, consumed to the error.
    let work = panics_from(6);
    let results: Vec<_> =
        ordered_iter(threads, cancel.clone(), error_at(5), move |i| Ok(work(i))).collect();
    assert_eq!(results.len(), 6);
    assert!(matches!(results[5], Err(MarkDupError::Interrupted)));

    // ordered_iter dropped after two items while later items panic.
    let work = panics_from(2);
    let mut it = ordered_iter(threads, cancel.clone(), error_at(99), move |i| Ok(work(i)));
    assert_eq!(it.next().unwrap().unwrap(), 0);
    assert_eq!(it.next().unwrap().unwrap(), 1);
    std::thread::sleep(std::time::Duration::from_millis(50));
    drop(it);

    assert_eq!(
        HOOK_CALLS.load(Ordering::SeqCst),
        0,
        "a dropped panic was printed"
    );

    // A reached panic still reaches the caller with its payload.
    let ran = std::panic::catch_unwind(|| {
        ordered_map(threads, &cancel, error_at(99), panics_from(10), |_| Ok(()))
    });
    let payload = ran.unwrap_err();
    assert_eq!(payload.downcast_ref::<String>().unwrap(), "boom 10");

    // A panic outside par still goes to the hook in place before par's.
    let before = HOOK_CALLS.load(Ordering::SeqCst);
    let _ = std::panic::catch_unwind(|| panic!("outside"));
    assert_eq!(HOOK_CALLS.load(Ordering::SeqCst), before + 1);
}
