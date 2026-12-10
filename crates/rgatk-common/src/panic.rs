//! Panics on worker threads, caught quietly and raised again in their turn.
//!
//! Ordered parallel work (MarkDuplicates' `par`, HaplotypeCaller's region stage) runs items on
//! worker threads but must fail as one thread would: a panic is raised on the calling thread only
//! when its item's turn comes, and a panic on an item only worked on ahead of an earlier error
//! (which one thread would never have reached) leaves no trace. [`catch_quietly`] catches a panic
//! without the panic hook printing it and keeps the message; [`Caught::resume`] prints it and
//! raises the panic again.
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
    /// Raises the panic again on this thread, first printing its message as the panic hook
    /// would have when it happened (`resume_unwind` does not run the hook).
    pub fn resume(self) -> ! {
        if let Some(message) = self.message {
            eprint!("{message}");
        }
        std::panic::resume_unwind(self.payload)
    }
}

thread_local! {
    /// True while `catch_quietly` runs on this thread: the panic hook keeps the message.
    static QUIET: Cell<bool> = const { Cell::new(false) };
    /// The message of the last panic on this thread while `QUIET`.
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
    let was_quiet = QUIET.with(|q| q.replace(true));
    let ran = std::panic::catch_unwind(AssertUnwindSafe(f));
    QUIET.with(|q| q.set(was_quiet));
    ran.map_err(|payload| Caught {
        payload,
        message: CAUGHT_MESSAGE.with(|m| m.borrow_mut().take()),
    })
}
