//! `rgatk MarkDuplicates`: Picard/GATK-compatible options for flow-mode duplicate marking.
use std::path::PathBuf;
use std::process::ExitCode;

use clap::ArgAction;
use rgatk_markdup::args::{FlowArgs, FlowDupStrategy};
use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::{run, MarkDupArgs};

/// Exit status after an interrupted run: 128 + SIGINT, the shell convention for Ctrl-C. The
/// handler cannot tell which signal arrived, so SIGTERM and SIGHUP exit 130 too.
const EXIT_INTERRUPTED: u8 = 130;

/// Sets `cancel` on SIGINT, SIGTERM or SIGHUP (Windows: Ctrl-C, Ctrl-Break, console close) so
/// the run stops at its next check and removes its temporary files. A second signal exits at
/// once, leaving temporary files behind. SIGKILL cannot be handled: after `kill -9` the spill
/// directory (`rgatk-sort-*` in TMP_DIR) and the hidden `.<output>.XXXXXX.tmp` files remain.
fn install_cancel_handler(cancel: &CancelFlag) {
    let flag = cancel.clone();
    let installed = ctrlc::set_handler(move || {
        if flag.is_cancelled() {
            eprintln!("rgatk MarkDuplicates: interrupted again, exiting without cleanup");
            std::process::exit(i32::from(EXIT_INTERRUPTED));
        }
        eprintln!("rgatk MarkDuplicates: interrupted, removing temporary files");
        flag.cancel();
    });
    if let Err(e) = installed {
        eprintln!(
            "rgatk MarkDuplicates: warning: cannot install a signal handler ({e}); an interrupted run may leave temporary files"
        );
    }
}

/// Picard's `ReadNameParser.DEFAULT_READ_NAME_REGEX`.
const DEFAULT_READ_NAME_REGEX: &str =
    "<optimized capture of last three ':' separated fields as numeric values>";

/// Picard command-line boolean: `true` / `false` (any case).
fn parse_bool(s: &str) -> Result<bool, String> {
    if s.eq_ignore_ascii_case("true") {
        Ok(true)
    } else if s.eq_ignore_ascii_case("false") {
        Ok(false)
    } else {
        Err(format!("expected true or false, got {s:?}"))
    }
}

fn parse_strategy(s: &str) -> Result<FlowDupStrategy, String> {
    match s {
        "FLOW_QUALITY_SUM_STRATEGY" => Ok(FlowDupStrategy::FlowQualitySum),
        "FLOW_END_QUALITY_STRATEGY" => Ok(FlowDupStrategy::FlowEndQuality),
        _ => Err(format!(
            "expected FLOW_QUALITY_SUM_STRATEGY or FLOW_END_QUALITY_STRATEGY, got {s:?}"
        )),
    }
}

/// Flags duplicate reads in a coordinate-sorted BAM (GATK 4.6.2.0 / Picard 3.4.0 MarkDuplicates
/// with --FLOW_MODE true).
///
/// Only the options below are supported. Options marked "only <value>" are accepted for
/// compatibility at that value and rejected otherwise.
#[derive(clap::Args, Debug)]
#[command(allow_negative_numbers = true)]
pub struct MarkDuplicatesArgs {
    /// Input BAM, coordinate sorted (exactly one).
    #[arg(short = 'I', long = "INPUT", required = true, action = ArgAction::Append)]
    input: Vec<PathBuf>,
    /// Output BAM (must end in .bam).
    #[arg(short = 'O', long = "OUTPUT")]
    output: PathBuf,
    /// Duplication metrics file.
    #[arg(short = 'M', long = "METRICS_FILE")]
    metrics_file: PathBuf,
    /// Directory for temporary files (repeatable).
    #[arg(long = "TMP_DIR", action = ArgAction::Append)]
    tmp_dir: Vec<PathBuf>,
    /// Only SILENT (Picard's default is STRICT, so it must be given).
    #[arg(long = "VALIDATION_STRINGENCY")]
    validation_stringency: Option<String>,
    /// Only true (Picard's default is false, so it must be given).
    #[arg(long = "FLOW_MODE", value_parser = parse_bool)]
    flow_mode: Option<bool>,
    #[arg(long = "FLOW_DUP_STRATEGY", value_parser = parse_strategy, default_value = "FLOW_QUALITY_SUM_STRATEGY")]
    flow_dup_strategy: FlowDupStrategy,
    #[arg(long = "FLOW_USE_END_IN_UNPAIRED_READS", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    flow_use_end_in_unpaired_reads: bool,
    #[arg(long = "FLOW_USE_UNPAIRED_CLIPPED_END", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    flow_use_unpaired_clipped_end: bool,
    #[arg(long = "FLOW_UNPAIRED_END_UNCERTAINTY", default_value_t = 0)]
    flow_unpaired_end_uncertainty: i32,
    #[arg(long = "FLOW_UNPAIRED_START_UNCERTAINTY", default_value_t = 0)]
    flow_unpaired_start_uncertainty: i32,
    #[arg(long = "FLOW_SKIP_FIRST_N_FLOWS", default_value_t = 0)]
    flow_skip_first_n_flows: i32,
    #[arg(long = "FLOW_Q_IS_KNOWN_END", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    flow_q_is_known_end: bool,
    #[arg(long = "FLOW_EFFECTIVE_QUALITY_THRESHOLD", default_value_t = 15)]
    flow_effective_quality_threshold: i32,

    /// Only false.
    #[arg(long = "REMOVE_DUPLICATES", value_parser = parse_bool)]
    remove_duplicates: Option<bool>,
    /// Only false.
    #[arg(long = "REMOVE_SEQUENCING_DUPLICATES", value_parser = parse_bool)]
    remove_sequencing_duplicates: Option<bool>,
    /// Only false.
    #[arg(long = "TAG_DUPLICATE_SET_MEMBERS", value_parser = parse_bool)]
    tag_duplicate_set_members: Option<bool>,
    /// Only DontTag.
    #[arg(long = "TAGGING_POLICY")]
    tagging_policy: Option<String>,
    /// Only Picard's default value.
    #[arg(long = "READ_NAME_REGEX")]
    read_name_regex: Option<String>,
    /// Only false.
    #[arg(long = "DUPLEX_UMI", value_parser = parse_bool)]
    duplex_umi: Option<bool>,
    /// Not supported.
    #[arg(long = "BARCODE_TAG")]
    barcode_tag: Option<String>,
    /// Not supported.
    #[arg(long = "READ_ONE_BARCODE_TAG")]
    read_one_barcode_tag: Option<String>,
    /// Not supported.
    #[arg(long = "READ_TWO_BARCODE_TAG")]
    read_two_barcode_tag: Option<String>,
    /// Not supported.
    #[arg(long = "MOLECULAR_IDENTIFIER_TAG")]
    molecular_identifier_tag: Option<String>,

    /// Read ends (and duplicate indexes) held in memory before spilling to TMP_DIR.
    #[arg(
        long = "RGATK_READ_ENDS_IN_RAM",
        hide = true,
        default_value_t = 16_000_000
    )]
    rgatk_read_ends_in_ram: usize,
}

const SUPPORTS_ONLY: &str = "rgatk MarkDuplicates supports only";

impl MarkDuplicatesArgs {
    /// Checks the out-of-scope options; Err is the usage message.
    fn validate(&self) -> Result<(), String> {
        if self.input.len() != 1 {
            return Err(format!(
                "{SUPPORTS_ONLY} one --INPUT (got {})",
                self.input.len()
            ));
        }
        if !self.output.to_string_lossy().ends_with(".bam") {
            return Err(format!(
                "{SUPPORTS_ONLY} BAM output: --OUTPUT must end in .bam (got {})",
                self.output.display()
            ));
        }
        if self.flow_mode != Some(true) {
            return Err(format!("{SUPPORTS_ONLY} --FLOW_MODE true"));
        }
        match self.validation_stringency.as_deref() {
            Some("SILENT") => {}
            v => {
                return Err(format!(
                    "{SUPPORTS_ONLY} --VALIDATION_STRINGENCY SILENT (got {})",
                    v.unwrap_or("the default, STRICT")
                ))
            }
        }
        for (name, value) in [
            ("REMOVE_DUPLICATES", self.remove_duplicates),
            (
                "REMOVE_SEQUENCING_DUPLICATES",
                self.remove_sequencing_duplicates,
            ),
            ("TAG_DUPLICATE_SET_MEMBERS", self.tag_duplicate_set_members),
            ("DUPLEX_UMI", self.duplex_umi),
        ] {
            if value == Some(true) {
                return Err(format!("{SUPPORTS_ONLY} --{name} false"));
            }
        }
        if let Some(p) = self.tagging_policy.as_deref() {
            if p != "DontTag" {
                return Err(format!(
                    "{SUPPORTS_ONLY} --TAGGING_POLICY DontTag (got {p})"
                ));
            }
        }
        if let Some(r) = self.read_name_regex.as_deref() {
            if r != DEFAULT_READ_NAME_REGEX {
                return Err(format!(
                    "{SUPPORTS_ONLY} the default --READ_NAME_REGEX ({DEFAULT_READ_NAME_REGEX:?})"
                ));
            }
        }
        for (name, value) in [
            ("BARCODE_TAG", &self.barcode_tag),
            ("READ_ONE_BARCODE_TAG", &self.read_one_barcode_tag),
            ("READ_TWO_BARCODE_TAG", &self.read_two_barcode_tag),
            ("MOLECULAR_IDENTIFIER_TAG", &self.molecular_identifier_tag),
        ] {
            if value.is_some() {
                return Err(format!(
                    "{SUPPORTS_ONLY} runs without barcodes: --{name} is not supported"
                ));
            }
        }
        Ok(())
    }

    fn flow_args(&self) -> FlowArgs {
        FlowArgs {
            dup_strategy: self.flow_dup_strategy,
            use_end_in_unpaired_reads: self.flow_use_end_in_unpaired_reads,
            use_unpaired_clipped_end: self.flow_use_unpaired_clipped_end,
            unpaired_end_uncertainty: self.flow_unpaired_end_uncertainty,
            unpaired_start_uncertainty: self.flow_unpaired_start_uncertainty,
            skip_first_n_flows: self.flow_skip_first_n_flows,
            q_is_known_end: self.flow_q_is_known_end,
            effective_quality_threshold: self.flow_effective_quality_threshold,
        }
    }
}

/// Runs the subcommand: usage problems exit 2, runtime errors exit 1, an interrupted run 130.
pub fn main(args: MarkDuplicatesArgs, command_line: String) -> ExitCode {
    if let Err(msg) = args.validate() {
        eprintln!("rgatk MarkDuplicates: error: {msg}");
        return ExitCode::from(2);
    }
    let flow = args.flow_args();
    if let Err(e) = flow.validate() {
        eprintln!("rgatk MarkDuplicates: error: {e}");
        return ExitCode::from(2);
    }
    let run_args = MarkDupArgs {
        input: args.input[0].clone(),
        output: args.output,
        metrics: args.metrics_file,
        tmp_dirs: args.tmp_dir,
        flow,
        max_read_ends_in_ram: args.rgatk_read_ends_in_ram,
        command_line,
        cancel: CancelFlag::new(),
    };
    install_cancel_handler(&run_args.cancel);
    match run(&run_args) {
        Ok(s) => {
            eprintln!(
                "rgatk MarkDuplicates: wrote {} records, {} marked as duplicates",
                s.records_written, s.duplicates
            );
            ExitCode::SUCCESS
        }
        Err(MarkDupError::Interrupted) => {
            eprintln!("rgatk MarkDuplicates: interrupted; temporary files removed");
            ExitCode::from(EXIT_INTERRUPTED)
        }
        Err(e) => {
            eprintln!("rgatk MarkDuplicates: error: {e}");
            ExitCode::from(1)
        }
    }
}
