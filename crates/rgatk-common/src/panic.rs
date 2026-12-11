//! Panics on worker threads, caught quietly and raised again in their turn.
//!
//! Ordered parallel work (MarkDuplicates' `par`, HaplotypeCaller's region stage) runs items on
//! worker threads but must fail as one thread would: a panic is raised on the calling thread only
//! when its item's turn comes, and a panic on an item only worked on ahead of an earlier error
//! (which one thread would never have reached) leaves no trace. [`catch_quietly`] catches a panic
//! without the panic hook printing it and keeps the message; [`Caught::resume`] prints it and
//! raises the panic again. Raised again where a [`catch_quietly`] runs (nested work: a panic of a
//! unit a helper ran for a HaplotypeCaller region, or of a CRAM container MarkDuplicates' reader
//! decodes), the panic keeps its message instead of printing it, and that enclosing catch carries
//! it on: it is printed once, by whoever raises it outside any `catch_quietly`, in its turn.
use std::any::Any;
use std::cell::{Cell, RefCell};
use std::panic::{AssertUnwindSafe, PanicHookInfo};
use std::sync::Once;

/// A panic caught on a worker or producer thread by [`catch_quietly`]: its payload, and the message
/// the panic hook would have printed (None if another hook was installed after ours).
pub struct Caught {
    payload: Box<dyn Any + Send>,
    message: Option<String>,
}

impl Caught {
    /// Raises the panic again on this thread. Outside [`catch_quietly`] its message is printed
    /// first, as the panic hook would have printed it when it happened (`resume_unwind` does not
    /// run the hook). Inside one, nothing is printed: the message goes with the panic to that
    /// catch, which keeps it in its own [`Caught`], to be printed when that one is raised again
    /// (or never, if it is dropped).
    pub fn resume(self) -> ! {
        if QUIET.with(Cell::get) {
            CAUGHT_MESSAGE.with(|m| *m.borrow_mut() = self.message);
        } else if let Some(message) = self.message {
            eprint!("{message}");
        }
        std::panic::resume_unwind(self.payload)
    }
}

thread_local! {
    /// True while `catch_quietly` runs on this thread: the panic hook keeps the message.
    static QUIET: Cell<bool> = const { Cell::new(false) };
    /// The message of the last panic on this thread while `QUIET` (from the panic hook, or from
    /// [`Caught::resume`]).
    static CAUGHT_MESSAGE: RefCell<Option<String>> = const { RefCell::new(None) };
}

/// Installs, once, a panic hook that keeps the message of a panic inside `catch_quietly` instead
/// of printing it, and hands every other panic to the hook it replaces.
fn install_quiet_hook() {
    static INSTALL: Once = Once::new();
    INSTALL.call_once(|| {
        let previous = std::panic::take_hook();
        std::panic::set_hook(Box::new(move |info| {
            if QUIET.with(Cell::get) {
                let message = hook_message(info);
                CAUGHT_MESSAGE.with(|m| *m.borrow_mut() = Some(message));
            } else {
                previous(info);
            }
        }));
    });
}

/// What Rust's default panic hook prints for `info`.
fn hook_message(info: &PanicHookInfo<'_>) -> String {
    let thread = std::thread::current();
    let name = thread.name().unwrap_or("<unnamed>");
    let payload = info
        .payload()
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| info.payload().downcast_ref::<String>().map(String::as_str))
        .unwrap_or("Box<dyn Any>");
    let location = info
        .location()
        .map(|l| format!(" at {l}"))
        .unwrap_or_default();
    let backtrace = std::backtrace::Backtrace::capture();
    let trace = match backtrace.status() {
        std::backtrace::BacktraceStatus::Captured => format!("stack backtrace:\n{backtrace}\n"),
        _ => "note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace\n"
            .to_string(),
    };
    format!("\nthread '{name}' panicked{location}:\n{payload}\n{trace}")
}

/// `catch_unwind` without the panic hook printing anything: the message goes with the payload,
/// to be printed if the panic is raised again (`Caught::resume`).
pub fn catch_quietly<R>(f: impl FnOnce() -> R) -> Result<R, Caught> {
    install_quiet_hook();
    // A message left by an earlier panic that a plain `catch_unwind` caught must not go with a
    // panic caught here that brings none (one raised by `resume_unwind`).
    CAUGHT_MESSAGE.with(|m| m.borrow_mut().take());
    let was_quiet = QUIET.with(|q| q.replace(true));
    let ran = std::panic::catch_unwind(AssertUnwindSafe(f));
    QUIET.with(|q| q.set(was_quiet));
    ran.map_err(|payload| Caught {
        payload,
        message: CAUGHT_MESSAGE.with(|m| m.borrow_mut().take()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Set in the child process of [`a_resume_inside_catch_quietly_prints_nothing`].
    const CHILD: &str = "RGATK_COMMON_PANIC_TEST_CHILD";

    /// The text of a panic payload (`panic!` with a literal or with arguments).
    fn text(payload: &(dyn Any + Send)) -> Option<&str> {
        payload
            .downcast_ref::<&str>()
            .copied()
            .or_else(|| payload.downcast_ref::<String>().map(String::as_str))
    }

    /// A panic caught by an inner `catch_quietly` and raised again inside an outer one keeps its
    /// payload, and the outer `Caught` carries its message.
    #[test]
    fn a_resume_inside_catch_quietly_hands_its_message_on() {
        let outer = catch_quietly(|| -> u32 {
            let inner = catch_quietly(|| -> u32 { panic!("boom inside") }).unwrap_err();
            assert!(inner
                .message
                .as_deref()
                .is_some_and(|m| m.contains("boom inside")));
            inner.resume()
        })
        .unwrap_err();
        assert_eq!(text(&*outer.payload), Some("boom inside"));
        let message = outer.message.as_deref().unwrap_or_default();
        assert!(
            message.contains("panicked") && message.contains("boom inside"),
            "{message:?}"
        );
    }

    /// What the child process of [`a_resume_inside_catch_quietly_prints_nothing`] does: a nested
    /// catch and resume, then the outer panic raised where no `catch_quietly` runs, with markers
    /// on stderr between the steps.
    fn nested_resume_in_child() {
        let outer = catch_quietly(|| -> u32 {
            let inner = catch_quietly(|| -> u32 { panic!("boom inside") }).unwrap_err();
            eprintln!("MARK inner caught");
            inner.resume()
        })
        .unwrap_err();
        eprintln!("MARK outer caught");
        let raised = std::panic::catch_unwind(AssertUnwindSafe(|| outer.resume()));
        assert!(raised.is_err());
        eprintln!("MARK end");
    }

    /// In a nested catch the inner resume prints nothing and the outer `Caught` carries the
    /// message: it is printed once, when the outer panic is raised outside any `catch_quietly`.
    /// The stderr is seen by running this test again in a child process, with [`CHILD`] set.
    #[test]
    fn a_resume_inside_catch_quietly_prints_nothing() {
        if std::env::var_os(CHILD).is_some() {
            nested_resume_in_child();
            return;
        }
        let out = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "panic::tests::a_resume_inside_catch_quietly_prints_nothing",
                "--nocapture",
                "--test-threads",
                "1",
            ])
            .env(CHILD, "1")
            .env("RUST_BACKTRACE", "0")
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "child failed: {stderr}");
        let at = |mark: &str| {
            stderr
                .find(mark)
                .unwrap_or_else(|| panic!("no {mark:?} in {stderr}"))
        };
        let (inner, outer, end) = (
            at("MARK inner caught"),
            at("MARK outer caught"),
            at("MARK end"),
        );
        assert!(inner < outer && outer < end, "{stderr}");
        assert!(
            !stderr[..outer].contains("boom inside"),
            "printed before the outer panic was raised: {stderr}"
        );
        assert_eq!(
            stderr[outer..end].matches("boom inside").count(),
            1,
            "{stderr}"
        );
        assert!(!stderr[end..].contains("boom inside"), "{stderr}");
    }

    /// A message the panic hook kept for a panic that a plain `catch_unwind` caught (inside
    /// `catch_quietly`) does not go with a later caught panic that brings none.
    #[test]
    fn a_message_left_by_a_plain_catch_unwind_goes_with_no_later_panic() {
        let left =
            catch_quietly(|| std::panic::catch_unwind(|| -> u32 { panic!("stale") }).is_err());
        assert!(matches!(left, Ok(true)));
        let caught = catch_quietly(|| -> u32 { std::panic::resume_unwind(Box::new("no message")) })
            .unwrap_err();
        assert_eq!(text(&*caught.payload), Some("no message"));
        assert_eq!(caught.message, None);
    }
}
