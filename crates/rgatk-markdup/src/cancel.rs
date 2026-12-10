//! Cooperative cancellation of a run (Ctrl-C / SIGTERM).
//!
//! GATK removes its temporary files from JVM shutdown hooks. rgatk instead lets the binary set a
//! flag from its signal handler; pass 1, the external sorters and pass 2 poll it and return
//! `MarkDupError::Interrupted`, so the normal error path runs and the destructors remove the spill
//! directory and the temporary output and metrics files. The library installs no handler itself.
//!
//! The flag lives in `rgatk_common::cancel`, shared with HaplotypeCaller; [`CancelCheck`] adds
//! the MarkDuplicates error to it.
pub use rgatk_common::cancel::{CancelFlag, CHECK_INTERVAL};

use crate::error::MarkDupError;

/// The polls of [`CancelFlag`] as MarkDuplicates errors.
pub trait CancelCheck {
    /// `Err(Interrupted)` once cancelled.
    fn check(&self) -> Result<(), MarkDupError>;

    /// [`CancelCheck::check`] when `count` (items processed so far) is a multiple of
    /// [`CHECK_INTERVAL`], including 0.
    fn check_every(&self, count: u64) -> Result<(), MarkDupError>;
}

impl CancelCheck for CancelFlag {
    fn check(&self) -> Result<(), MarkDupError> {
        if self.is_cancelled() {
            Err(MarkDupError::Interrupted)
        } else {
            Ok(())
        }
    }

    fn check_every(&self, count: u64) -> Result<(), MarkDupError> {
        if self.is_cancelled_every(count) {
            Err(MarkDupError::Interrupted)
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
