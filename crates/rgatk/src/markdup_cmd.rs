//! `rgatk MarkDuplicates`: Picard/GATK-compatible options for flow-mode duplicate marking.
use std::path::PathBuf;
use std::process::ExitCode;

use clap::ArgAction;
use rgatk_markdup::args::{
    FlowArgs, FlowDupStrategy, ProgramRecordArgs, RecordEdits, TaggingPolicy,
};
use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::output::output_format;
use rgatk_markdup::threads::Threads;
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

/// The command-line value meaning null (see `cli_compat`).
const NULL: &str = "null";

/// A boolean as `cli_compat::normalize` spells it.
fn parse_bool(s: &str) -> Result<bool, String> {
    match s {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(format!("expected true or false, got {s:?}")),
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

/// `TAGGING_POLICY` (picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:116).
/// Null is accepted as GATK accepts it: Java's null is `!= DontTag` and `!= All`
/// (MarkDuplicates.java:272, :369-373), exactly what `OpticalOnly` does.
fn tagging_policy(s: &str) -> Result<TaggingPolicy, String> {
    match s {
        "DontTag" => Ok(TaggingPolicy::DontTag),
        "OpticalOnly" | NULL => Ok(TaggingPolicy::OpticalOnly),
        "All" => Ok(TaggingPolicy::All),
        _ => Err(format!(
            "expected DontTag, OpticalOnly, All or null, got {s:?}"
        )),
    }
}

/// htsjdk `DuplicateScoringStrategy.ScoringStrategy`
/// (htsjdk/src/main/java/htsjdk/samtools/DuplicateScoringStrategy.java:36). Null is refused:
/// GATK accepts it and then fails on the first read end (`switch` on null, :78).
fn scoring_strategy(s: &str) -> Result<String, String> {
    match s {
        "SUM_OF_BASE_QUALITIES" | "TOTAL_MAPPED_REFERENCE_LENGTH" | "RANDOM" => Ok(s.to_string()),
        _ => Err(format!(
            "expected SUM_OF_BASE_QUALITIES, TOTAL_MAPPED_REFERENCE_LENGTH or RANDOM, got {s:?}"
        )),
    }
}

/// A Java `Integer` that may be null (`MAX_RECORDS_IN_RAM`).
fn nullable_int(s: &str) -> Result<String, String> {
    if s == NULL || s.parse::<i32>().is_ok() {
        Ok(s.to_string())
    } else {
        Err(format!("expected an integer or null, got {s:?}"))
    }
}

/// htsjdk `SAMFileHeader.SortOrder` (htsjdk/src/main/java/htsjdk/samtools/SAMFileHeader.java:65),
/// or null.
fn sort_order(s: &str) -> Result<String, String> {
    match s {
        NULL | "unsorted" | "queryname" | "coordinate" | "duplicate" | "unknown" => {
            Ok(s.to_string())
        }
        _ => Err(format!(
            "expected unsorted, queryname, coordinate, duplicate, unknown or null, got {s:?}"
        )),
    }
}

/// A nullable string option's value: None for null.
fn non_null(v: &Option<String>) -> Option<String> {
    v.clone().filter(|v| v != NULL)
}

/// htsjdk `Log.LogLevel`; null makes GATK fail (tests/golden/cli/spellings.exit.tsv,
/// `performance_null_verbosity`).
fn log_level(s: &str) -> Result<String, String> {
    match s {
        "ERROR" | "WARNING" | "INFO" | "DEBUG" => Ok(s.to_string()),
        _ => Err(format!("expected ERROR, WARNING, INFO or DEBUG, got {s:?}")),
    }
}

/// `--RGATK_THREADS`: a positive number of threads.
fn parse_threads(s: &str) -> Result<Threads, String> {
    s.parse::<usize>()
        .ok()
        .and_then(Threads::new)
        .ok_or_else(|| format!("expected a number of threads, 1 or more, got {s:?}"))
}

/// Flags duplicate reads in a coordinate-sorted BAM or CRAM (GATK 4.6.2.0 / Picard 3.4.0
/// MarkDuplicates with --FLOW_MODE true).
///
/// Every GATK/Picard MarkDuplicates option is accepted with its GATK spelling (`--NAME value`,
/// short names such as `-I`, `-PG_NAME`), its Picard spelling (`NAME=value`) or from
/// `--arguments_file`. Options marked "only <value>" are accepted at that value and refused
/// otherwise; performance options are checked and ignored. Every other GATK option is accepted
/// at its default value only.
#[derive(clap::Args, Debug)]
#[command(allow_negative_numbers = true)]
pub struct MarkDuplicatesArgs {
    /// Input BAM or CRAM 3.x (by content, not extension), coordinate sorted (exactly one).
    #[arg(short = 'I', long = "INPUT", required = true, action = ArgAction::Append)]
    input: Vec<PathBuf>,
    /// Reference FASTA (.fasta, .fa, .fas, .fna or .txt, optionally .gz; a .fai beside it is used
    /// if present). Required for CRAM input or output; the header's @SQ lines (LN, M5) must
    /// match it then. Otherwise it must still exist, as in GATK.
    #[arg(short = 'R', long = "REFERENCE_SEQUENCE")]
    reference_sequence: Option<PathBuf>,
    /// Output: CRAM if the name ends in .cram, else BAM (.sam is refused).
    #[arg(short = 'O', long = "OUTPUT")]
    output: PathBuf,
    /// Duplication metrics file.
    #[arg(short = 'M', long = "METRICS_FILE")]
    metrics_file: PathBuf,
    /// Directory for temporary files (repeatable).
    #[arg(long = "TMP_DIR", action = ArgAction::Append)]
    tmp_dir: Vec<PathBuf>,
    /// Only SILENT or LENIENT (Picard's default is STRICT, so it must be given).
    #[arg(long = "VALIDATION_STRINGENCY")]
    validation_stringency: Option<String>,
    /// Only coordinate (or null): the input is coordinate sorted whatever its header says.
    #[arg(long = "ASSUME_SORT_ORDER", value_parser = sort_order)]
    assume_sort_order: Option<String>,
    /// true is ASSUME_SORT_ORDER coordinate.
    #[arg(long = "ASSUME_SORTED", value_parser = parse_bool)]
    assume_sorted: Option<bool>,
    /// ID of the @PG records added (null: none added, records' PG tags kept).
    #[arg(long = "PROGRAM_RECORD_ID", default_value = "MarkDuplicates")]
    program_record_id: String,
    /// PN of the @PG records added.
    #[arg(long = "PROGRAM_GROUP_NAME", default_value = "MarkDuplicates")]
    program_group_name: String,
    /// VN of the @PG records added (default: rgatk's version).
    #[arg(long = "PROGRAM_GROUP_VERSION")]
    program_group_version: Option<String>,
    /// CL of the @PG records added (default: the command line).
    #[arg(long = "PROGRAM_GROUP_COMMAND_LINE")]
    program_group_command_line: Option<String>,
    /// @CO line added to the output header (repeatable).
    #[arg(long = "COMMENT", action = ArgAction::Append)]
    comment: Vec<String>,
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
    /// Write an index beside the output: <out without .bam>.bai for BAM, <out>.crai for CRAM
    /// (GATK writes a BAI named <out>.bai for CRAM).
    #[arg(long = "CREATE_INDEX", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    create_index: bool,
    /// Write the output's MD5 (32 hex digits) to <out>.md5.
    #[arg(long = "CREATE_MD5_FILE", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    create_md5_file: bool,
    /// BGZF compression level of BAM output, 0 to 9 (default: 6; CRAM output ignores it, as GATK
    /// does).
    #[arg(long = "COMPRESSION_LEVEL", value_parser = clap::value_parser!(u8).range(0..=9))]
    compression_level: Option<u8>,
    /// Remove every record's DT tag before tagging.
    #[arg(long = "CLEAR_DT", action = ArgAction::Set, value_parser = parse_bool, default_value = "true")]
    clear_dt: bool,
    /// Set each record's PG tag to the @PG record this run adds.
    #[arg(long = "ADD_PG_TAG_TO_READS", action = ArgAction::Set, value_parser = parse_bool, default_value = "true")]
    add_pg_tag_to_reads: bool,
    /// DontTag, OpticalOnly or All (DT:Z:LB on duplicates). Flow mode finds no optical
    /// duplicates, so OpticalOnly tags nothing.
    #[arg(long = "TAGGING_POLICY", value_parser = tagging_policy, default_value = "DontTag")]
    tagging_policy: TaggingPolicy,
    /// Leave duplicates out of the output (they are still counted in the metrics).
    #[arg(long = "REMOVE_DUPLICATES", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    remove_duplicates: bool,

    // No effect in flow mode (markdup_options.rs cites the sources): checked, then ignored.
    /// No effect in flow mode (the flow score replaces it).
    #[arg(long = "DUPLICATE_SCORING_STRATEGY", value_parser = scoring_strategy)]
    duplicate_scoring_strategy: Option<String>,
    /// No effect in flow mode (no optical duplicates without pairs).
    #[arg(long = "OPTICAL_DUPLICATE_PIXEL_DISTANCE")]
    optical_duplicate_pixel_distance: Option<i32>,
    /// No effect in flow mode (no optical duplicates without pairs).
    #[arg(long = "MAX_OPTICAL_DUPLICATE_SET_SIZE")]
    max_optical_duplicate_set_size: Option<i64>,
    /// No effect in flow mode (no optical duplicates without pairs).
    #[arg(long = "REMOVE_SEQUENCING_DUPLICATES", value_parser = parse_bool)]
    remove_sequencing_duplicates: Option<bool>,

    // Performance options: checked, then ignored.
    /// Ignored (MarkDuplicates overwrites it).
    #[arg(long = "MAX_RECORDS_IN_RAM", value_parser = nullable_int)]
    max_records_in_ram: Option<String>,
    /// Ignored.
    #[arg(long = "SORTING_COLLECTION_SIZE_RATIO")]
    sorting_collection_size_ratio: Option<f64>,
    /// Ignored. GATK short name -MAX_FILE_HANDLES.
    #[arg(long = "MAX_FILE_HANDLES_FOR_READ_ENDS_MAP")]
    max_file_handles_for_read_ends_map: Option<i32>,
    /// Ignored (obsolete in Picard too). GATK short name -MAX_SEQS.
    #[arg(long = "MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP")]
    max_sequences_for_disk_read_ends_map: Option<i32>,
    /// Ignored. GATK short name -use_jdk_deflater.
    #[arg(long = "USE_JDK_DEFLATER", value_parser = parse_bool)]
    use_jdk_deflater: Option<bool>,
    /// Ignored. GATK short name -use_jdk_inflater.
    #[arg(long = "USE_JDK_INFLATER", value_parser = parse_bool)]
    use_jdk_inflater: Option<bool>,
    /// Ignored (ERROR, WARNING, INFO or DEBUG).
    #[arg(long = "VERBOSITY", value_parser = log_level)]
    verbosity: Option<String>,
    /// Ignored.
    #[arg(long = "QUIET", value_parser = parse_bool)]
    quiet: Option<bool>,

    /// Read ends (and duplicate indexes) held in memory before spilling to TMP_DIR.
    #[arg(
        long = "RGATK_READ_ENDS_IN_RAM",
        hide = true,
        default_value_t = rgatk_markdup::DEFAULT_MAX_READ_ENDS_IN_RAM
    )]
    rgatk_read_ends_in_ram: usize,
    /// Threads to use (default: the available parallelism; 1: no worker threads). The output is
    /// the same for any count, BAM byte for byte: this option is left out of the command line
    /// recorded in @PG CL and the metrics header. GATK and Picard MarkDuplicates have no thread
    /// option.
    #[arg(long = "RGATK_THREADS", value_parser = parse_threads)]
    rgatk_threads: Option<Threads>,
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
        for (name, p) in [
            ("OUTPUT", &self.output),
            ("METRICS_FILE", &self.metrics_file),
        ] {
            if p.as_os_str() == NULL {
                return Err(format!("--{name} must not be null"));
            }
        }
        // htsjdk writes SAM for a `.sam` name (output_format); rgatk does not.
        if output_format(&self.output).is_err() {
            return Err(format!(
                "{SUPPORTS_ONLY} BAM or CRAM output, not SAM output (--OUTPUT {})",
                self.output.display()
            ));
        }
        if self.flow_mode != Some(true) {
            return Err(format!("{SUPPORTS_ONLY} --FLOW_MODE true"));
        }
        // SILENT and LENIENT only differ in what htsjdk logs about invalid records.
        match self.validation_stringency.as_deref() {
            Some("SILENT" | "LENIENT") => {}
            v => {
                return Err(format!(
                    "{SUPPORTS_ONLY} --VALIDATION_STRINGENCY SILENT or LENIENT (got {})",
                    v.unwrap_or("the default, STRICT")
                ))
            }
        }
        if let Some(so) = non_null(&self.assume_sort_order) {
            if so != "coordinate" {
                return Err(format!(
                    "{SUPPORTS_ONLY} --ASSUME_SORT_ORDER coordinate (got {so})"
                ));
            }
        }
        // Java writes such a @PG without PN; rgatk does not reproduce that.
        if self.program_group_name == NULL {
            return Err(format!("{SUPPORTS_ONLY} a non-null --PROGRAM_GROUP_NAME"));
        }
        Ok(())
    }

    /// Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:251-258:
    /// `ASSUME_SORTED` means `ASSUME_SORT_ORDER=coordinate` (the only order `validate` lets
    /// through).
    fn assume_coordinate_sorted(&self) -> bool {
        self.assume_sorted == Some(true) || non_null(&self.assume_sort_order).is_some()
    }

    fn program(&self) -> ProgramRecordArgs {
        ProgramRecordArgs {
            record_id: Some(self.program_record_id.clone()).filter(|v| v != NULL),
            group_name: self.program_group_name.clone(),
            group_version: non_null(&self.program_group_version),
            group_command_line: non_null(&self.program_group_command_line),
        }
    }

    fn record_edits(&self) -> RecordEdits {
        RecordEdits {
            clear_dt: self.clear_dt,
            add_pg_tag_to_reads: self.add_pg_tag_to_reads,
            tagging_policy: self.tagging_policy,
            remove_duplicates: self.remove_duplicates,
        }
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
        reference: args
            .reference_sequence
            .clone()
            .filter(|p| p.as_os_str() != NULL),
        tmp_dirs: args.tmp_dir.clone(),
        flow,
        max_read_ends_in_ram: args.rgatk_read_ends_in_ram,
        command_line,
        program: args.program(),
        comments: args.comment.clone(),
        assume_coordinate_sorted: args.assume_coordinate_sorted(),
        records: args.record_edits(),
        create_index: args.create_index,
        create_md5_file: args.create_md5_file,
        compression_level: args.compression_level,
        threads: args.rgatk_threads.unwrap_or_else(Threads::available),
        ..MarkDupArgs::new(args.input[0].clone(), args.output, args.metrics_file)
    };
    install_cancel_handler(&run_args.cancel);
    match run(&run_args) {
        Ok(s) => {
            if s.records_removed == 0 {
                eprintln!(
                    "rgatk MarkDuplicates: wrote {} records, {} marked as duplicates",
                    s.records_written, s.duplicates
                );
            } else {
                eprintln!(
                    "rgatk MarkDuplicates: wrote {} records, {} duplicates found and {} of them removed",
                    s.records_written, s.duplicates, s.records_removed
                );
            }
            ExitCode::SUCCESS
        }
        // A missing --REFERENCE_SEQUENCE is a usage error; the input's format is known only once
        // it is opened.
        Err(e @ MarkDupError::ReferenceRequired { .. }) => {
            eprintln!("rgatk MarkDuplicates: error: {e}");
            ExitCode::from(2)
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

#[cfg(test)]
mod tests {
    use clap::CommandFactory;

    use rgatk::cli_compat::OptionClass;
    use rgatk::markdup_options::MARKDUP_OPTIONS;

    /// The option classes decide what reaches clap: every option `reject_non_defaults` lets
    /// through (all but `RejectedUnlessDefault` and Barclay's special arguments) is a clap
    /// argument, and nothing else is. Flipping an option's class without giving it a field (or
    /// the reverse) fails here.
    #[test]
    fn clap_arguments_follow_option_classes() {
        let cmd = crate::Cli::command();
        let md = cmd.find_subcommand("MarkDuplicates").unwrap();
        let mut clap_longs: Vec<&str> = md
            .get_arguments()
            .filter_map(|a| a.get_long())
            .filter(|l| !["help", "version"].contains(l))
            .collect();
        let mut table: Vec<&str> = MARKDUP_OPTIONS
            .iter()
            .filter(|o| !o.is_barclay_special() && o.class != OptionClass::RejectedUnlessDefault)
            .map(|o| o.long)
            .collect();
        clap_longs.sort_unstable();
        table.sort_unstable();
        assert_eq!(clap_longs, table);
    }
}
