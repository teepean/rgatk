//! The binary's signal handler: Ctrl-C (and SIGTERM, SIGHUP) sets a run's cancel flag, so the run
//! stops at its next check and removes its temporary files.
use rgatk_common::cancel::CancelFlag;

/// Exit status after an interrupted run: 128 + SIGINT, the shell convention for Ctrl-C. The
/// handler cannot tell which signal arrived, so SIGTERM and SIGHUP exit 130 too.
pub const EXIT_INTERRUPTED: u8 = 130;

/// Sets `cancel` on SIGINT, SIGTERM or SIGHUP (Windows: Ctrl-C, Ctrl-Break, console close) so
/// the run stops at its next check and removes its temporary files; `prefix` (`rgatk <Tool>`)
/// starts the messages. A second signal exits at once, leaving temporary files behind. SIGKILL
/// cannot be handled: after `kill -9` a run's temporary files remain (MarkDuplicates: the spill
/// directory `rgatk-sort-*` in TMP_DIR and the hidden `.<output>.XXXXXX.tmp` files;
/// HaplotypeCaller: the hidden `.<output>.XXXXXX.tmp` beside the output).
pub fn install_cancel_handler(prefix: &str, cancel: &CancelFlag) {
    let flag = cancel.clone();
    let name = prefix.to_string();
    let installed = ctrlc::set_handler(move || {
        if flag.is_cancelled() {
            eprintln!("{name}: interrupted again, exiting without cleanup");
            std::process::exit(i32::from(EXIT_INTERRUPTED));
        }
        eprintln!("{name}: interrupted, removing temporary files");
        flag.cancel();
    });
    if let Err(e) = installed {
        eprintln!(
            "{prefix}: warning: cannot install a signal handler ({e}); an interrupted run may leave temporary files"
        );
    }
}
