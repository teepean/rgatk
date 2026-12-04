//! Cooperative cancellation of a run (Ctrl-C / SIGTERM).
//!
//! GATK removes its temporary files from JVM shutdown hooks. rgatk instead lets the binary set a
//! flag from its signal handler; pass 1, the external sorters and pass 2 poll it and return
//! `MarkDupError::Interrupted`, so the normal error path runs and the destructors remove the spill
//! directory and the temporary output and metrics files. The library installs no handler itself.
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::Arc;

use crate::error::MarkDupError;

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

    /// `Err(Interrupted)` once cancelled.
    pub fn check(&self) -> Result<(), MarkDupError> {
        if self.is_cancelled() {
            Err(MarkDupError::Interrupted)
        } else {
            Ok(())
        }
    }

    /// [`CancelFlag::check`] when `count` (items processed so far) is a multiple of
    /// [`CHECK_INTERVAL`], including 0.
    pub fn check_every(&self, count: u64) -> Result<(), MarkDupError> {
        if count.is_multiple_of(CHECK_INTERVAL) {
            self.check()
        } else {
            Ok(())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clones_share_the_flag() {
        let a = CancelFlag::new();
        let b = a.clone();
        assert!(a.check().is_ok() && a.check_every(0).is_ok());
        b.cancel();
        assert!(matches!(a.check(), Err(MarkDupError::Interrupted)));
        assert!(a.check_every(1).is_ok());
        assert!(matches!(
            a.check_every(CHECK_INTERVAL),
            Err(MarkDupError::Interrupted)
        ));
    }
}
