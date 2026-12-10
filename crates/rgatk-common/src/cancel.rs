//! Cooperative cancellation of a run (Ctrl-C / SIGTERM).
//!
//! GATK removes its temporary files from JVM shutdown hooks. rgatk instead lets the binary set a
//! flag from its signal handler; the long-running loops of each tool poll it and return their
//! tool's "interrupted" error, so the normal error path runs and the destructors clean up. The
//! library installs no handler itself.
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

/// Items (records, read ends, indexes) processed between two polls of the flag.
pub const CHECK_INTERVAL: u64 = 4096;

/// A shared "stop now" flag; clones share it. The default is never cancelled unless
/// [`CancelFlag::cancel`] is called on it or a clone.
#[derive(Debug, Clone, Default)]
pub struct CancelFlag(Arc<AtomicBool>);

impl CancelFlag {
    pub fn new() -> Self {
        Self::default()
    }

    /// Requests cancellation (safe to call from any thread).
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }

    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }

    /// True once cancelled, when `count` (items processed so far) is a multiple of
    /// [`CHECK_INTERVAL`], including 0.
    pub fn is_cancelled_every(&self, count: u64) -> bool {
        count.is_multiple_of(CHECK_INTERVAL) && self.is_cancelled()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clones_share_the_flag() {
        let a = CancelFlag::new();
        let b = a.clone();
        assert!(!a.is_cancelled() && !a.is_cancelled_every(0));
        b.cancel();
        assert!(a.is_cancelled());
        assert!(!a.is_cancelled_every(1));
        assert!(a.is_cancelled_every(CHECK_INTERVAL));
    }
}
