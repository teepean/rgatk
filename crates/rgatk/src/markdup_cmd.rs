//! `rgatk MarkDuplicates`: Picard/GATK-compatible options for flow-mode duplicate marking.
use std::path::PathBuf;
use std::process::ExitCode;

use clap::ArgAction;
use rgatk_markdup::args::{FlowArgs, FlowDupStrategy};
use rgatk_markdup::cancel::CancelFlag;
use rgatk_markdup::error::MarkDupError;
use rgatk_markdup::{run, MarkDupArgs};

use crate::cli_compat::Invocation;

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

/// Picard's `ReadNameParser.DEFAULT_READ_NAME_REGEX`
/// (picard/src/main/java/picard/sam/util/ReadNameParser.java:28).
const DEFAULT_READ_NAME_REGEX: &str =
    "<optimized capture of last three ':' separated fields as numeric values>";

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

/// A Java `Integer` that may be null (`MAX_RECORDS_IN_RAM`).
fn nullable_int(s: &str) -> Result<String, String> {
    if s == NULL || s.parse::<i32>().is_ok() {
        Ok(s.to_string())
    } else {
        Err(format!("expected an integer or null, got {s:?}"))
    }
}

/// htsjdk `Log.LogLevel`; null makes GATK fail (tests/golden/cli/spellings.exit.tsv,
/// `performance_null_verbosity`).
fn log_level(s: &str) -> Result<String, String> {
    match s {
        "ERROR" | "WARNING" | "INFO" | "DEBUG" => Ok(s.to_string()),
        _ => Err(format!("expected ERROR, WARNING, INFO or DEBUG, got {s:?}")),
    }
}

/// Flags duplicate reads in a coordinate-sorted BAM (GATK 4.6.2.0 / Picard 3.4.0 MarkDuplicates
/// with --FLOW_MODE true).
///
/// Every GATK/Picard MarkDuplicates option is accepted with its GATK spelling (`--NAME value`,
/// short names such as `-I`, `-PG_NAME`), its Picard spelling (`NAME=value`) or from
/// `--arguments_file`. Options marked "only <value>" are accepted at that value and refused
/// otherwise; performance options are checked and ignored.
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

    // Accepted only at Picard's default value (`defaults_only`).
    /// Only null (no reference). GATK short name -R.
    #[arg(long = "REFERENCE_SEQUENCE")]
    reference_sequence: Option<String>,
    /// Only MarkDuplicates. GATK short name -PG.
    #[arg(long = "PROGRAM_RECORD_ID")]
    program_record_id: Option<String>,
    /// Only MarkDuplicates. GATK short name -PG_NAME.
    #[arg(long = "PROGRAM_GROUP_NAME")]
    program_group_name: Option<String>,
    /// Only null. GATK short name -PG_VERSION.
    #[arg(long = "PROGRAM_GROUP_VERSION")]
    program_group_version: Option<String>,
    /// Only null. GATK short name -PG_COMMAND.
    #[arg(long = "PROGRAM_GROUP_COMMAND_LINE")]
    program_group_command_line: Option<String>,
    /// Not supported yet (only none). GATK short name -CO.
    #[arg(long = "COMMENT", action = ArgAction::Append)]
    comment: Vec<String>,
    /// Only false. GATK short name -AS.
    #[arg(long = "ASSUME_SORTED")]
    assume_sorted: Option<String>,
    /// Only null. GATK short name -ASO.
    #[arg(long = "ASSUME_SORT_ORDER")]
    assume_sort_order: Option<String>,
    /// Only true.
    #[arg(long = "CLEAR_DT")]
    clear_dt: Option<String>,
    /// Only true.
    #[arg(long = "ADD_PG_TAG_TO_READS")]
    add_pg_tag_to_reads: Option<String>,
    /// Only DontTag.
    #[arg(long = "TAGGING_POLICY")]
    tagging_policy: Option<String>,
    /// Only false.
    #[arg(long = "REMOVE_DUPLICATES")]
    remove_duplicates: Option<String>,
    /// Only false.
    #[arg(long = "REMOVE_SEQUENCING_DUPLICATES")]
    remove_sequencing_duplicates: Option<String>,
    /// Only SUM_OF_BASE_QUALITIES. GATK short name -DS.
    #[arg(long = "DUPLICATE_SCORING_STRATEGY")]
    duplicate_scoring_strategy: Option<String>,
    /// Only 100.
    #[arg(long = "OPTICAL_DUPLICATE_PIXEL_DISTANCE")]
    optical_duplicate_pixel_distance: Option<String>,
    /// Only 300000.
    #[arg(long = "MAX_OPTICAL_DUPLICATE_SET_SIZE")]
    max_optical_duplicate_set_size: Option<String>,
    /// Only false.
    #[arg(long = "CREATE_INDEX")]
    create_index: Option<String>,
    /// Only false.
    #[arg(long = "CREATE_MD5_FILE")]
    create_md5_file: Option<String>,
    /// Only the default (2 as gatk or rgatk, 5 as picard).
    #[arg(long = "COMPRESSION_LEVEL")]
    compression_level: Option<String>,
    /// Only Picard's default value.
    #[arg(long = "READ_NAME_REGEX")]
    read_name_regex: Option<String>,
    /// Only false.
    #[arg(long = "TAG_DUPLICATE_SET_MEMBERS")]
    tag_duplicate_set_members: Option<String>,
    /// Only false.
    #[arg(long = "DUPLEX_UMI")]
    duplex_umi: Option<String>,
    /// Not supported (only null).
    #[arg(long = "BARCODE_TAG")]
    barcode_tag: Option<String>,
    /// Not supported (only null).
    #[arg(long = "READ_ONE_BARCODE_TAG")]
    read_one_barcode_tag: Option<String>,
    /// Not supported (only null).
    #[arg(long = "READ_TWO_BARCODE_TAG")]
    read_two_barcode_tag: Option<String>,
    /// Not supported (only null).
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

/// A Picard default an option is compared with.
#[derive(Debug, Clone, Copy)]
enum PicardDefault {
    Bool(bool),
    /// A Java int/long: compared by value, so `+100` is 100.
    Int(i64),
    Str(&'static str),
    Null,
}

impl PicardDefault {
    fn matches(self, v: &str) -> bool {
        match self {
            PicardDefault::Bool(b) => v == if b { "true" } else { "false" },
            PicardDefault::Int(n) => v.parse::<i64>() == Ok(n),
            PicardDefault::Str(s) => v == s,
            PicardDefault::Null => v == NULL,
        }
    }

    fn display(self) -> String {
        match self {
            PicardDefault::Bool(b) => b.to_string(),
            PicardDefault::Int(n) => n.to_string(),
            PicardDefault::Str(s) => s.to_string(),
            PicardDefault::Null => NULL.to_string(),
        }
    }
}

/// `COMPRESSION_LEVEL`'s default: GATK sets 2 (tests/fixtures/cli/markdup-help.txt), Picard
/// keeps htsjdk's 5 (htsjdk/src/main/java/htsjdk/samtools/Defaults.java:126).
fn default_compression_level(invocation: Invocation) -> i64 {
    match invocation {
        Invocation::Picard => 5,
        Invocation::Gatk | Invocation::Rgatk => 2,
    }
}

impl MarkDuplicatesArgs {
    /// The `RejectedUnlessDefault` options (markdup_options.rs) with their values and Picard
    /// defaults (picard/.../markduplicates/MarkDuplicates.java, AbstractMarkDuplicatesCommandLineProgram.java,
    /// AbstractOpticalDuplicateFinderCommandLineProgram.java, cmdline/CommandLineProgram.java;
    /// DUPLICATE_SCORING_STRATEGY as MarkDuplicates.java:247 sets it).
    fn defaults_only(
        &self,
        invocation: Invocation,
    ) -> Vec<(&'static str, Option<&str>, PicardDefault)> {
        fn s(v: &Option<String>) -> Option<&str> {
            v.as_deref()
        }
        use PicardDefault::{Bool, Int, Null, Str};
        vec![
            ("REFERENCE_SEQUENCE", s(&self.reference_sequence), Null),
            (
                "PROGRAM_RECORD_ID",
                s(&self.program_record_id),
                Str("MarkDuplicates"),
            ),
            (
                "PROGRAM_GROUP_NAME",
                s(&self.program_group_name),
                Str("MarkDuplicates"),
            ),
            (
                "PROGRAM_GROUP_VERSION",
                s(&self.program_group_version),
                Null,
            ),
            (
                "PROGRAM_GROUP_COMMAND_LINE",
                s(&self.program_group_command_line),
                Null,
            ),
            ("ASSUME_SORTED", s(&self.assume_sorted), Bool(false)),
            ("ASSUME_SORT_ORDER", s(&self.assume_sort_order), Null),
            ("CLEAR_DT", s(&self.clear_dt), Bool(true)),
            (
                "ADD_PG_TAG_TO_READS",
                s(&self.add_pg_tag_to_reads),
                Bool(true),
            ),
            ("TAGGING_POLICY", s(&self.tagging_policy), Str("DontTag")),
            ("REMOVE_DUPLICATES", s(&self.remove_duplicates), Bool(false)),
            (
                "REMOVE_SEQUENCING_DUPLICATES",
                s(&self.remove_sequencing_duplicates),
                Bool(false),
            ),
            (
                "DUPLICATE_SCORING_STRATEGY",
                s(&self.duplicate_scoring_strategy),
                Str("SUM_OF_BASE_QUALITIES"),
            ),
            (
                "OPTICAL_DUPLICATE_PIXEL_DISTANCE",
                s(&self.optical_duplicate_pixel_distance),
                Int(100),
            ),
            (
                "MAX_OPTICAL_DUPLICATE_SET_SIZE",
                s(&self.max_optical_duplicate_set_size),
                Int(300_000),
            ),
            ("CREATE_INDEX", s(&self.create_index), Bool(false)),
            ("CREATE_MD5_FILE", s(&self.create_md5_file), Bool(false)),
            (
                "COMPRESSION_LEVEL",
                s(&self.compression_level),
                Int(default_compression_level(invocation)),
            ),
            (
                "READ_NAME_REGEX",
                s(&self.read_name_regex),
                Str(DEFAULT_READ_NAME_REGEX),
            ),
            (
                "TAG_DUPLICATE_SET_MEMBERS",
                s(&self.tag_duplicate_set_members),
                Bool(false),
            ),
            ("DUPLEX_UMI", s(&self.duplex_umi), Bool(false)),
            ("BARCODE_TAG", s(&self.barcode_tag), Null),
            ("READ_ONE_BARCODE_TAG", s(&self.read_one_barcode_tag), Null),
            ("READ_TWO_BARCODE_TAG", s(&self.read_two_barcode_tag), Null),
            (
                "MOLECULAR_IDENTIFIER_TAG",
                s(&self.molecular_identifier_tag),
                Null,
            ),
        ]
    }

    /// Checks the out-of-scope options; Err is the usage message.
    fn validate(&self, invocation: Invocation) -> Result<(), String> {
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
        // Picard: "Cannot be used in conjunction with argument(s) ASSUME_SORT_ORDER", whatever
        // the values (barclay/.../NamedArgumentDefinition.java:389-404,
        // LegacyCommandLineArgumentParser.java:424-436; spellings case assume_sorted_and_order).
        if self.assume_sorted.is_some() && self.assume_sort_order.is_some() {
            return Err(
                "--ASSUME_SORTED cannot be used in conjunction with --ASSUME_SORT_ORDER"
                    .to_string(),
            );
        }
        if !self.comment.is_empty() {
            return Err(format!("{SUPPORTS_ONLY} runs without --COMMENT"));
        }
        for (name, value, default) in self.defaults_only(invocation) {
            if let Some(v) = value {
                if !default.matches(v) {
                    return Err(format!(
                        "{SUPPORTS_ONLY} the default --{name} ({}) (got {v})",
                        default.display()
                    ));
                }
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
pub fn main(args: MarkDuplicatesArgs, invocation: Invocation, command_line: String) -> ExitCode {
    if let Err(msg) = args.validate(invocation) {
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

#[cfg(test)]
mod tests {
    use clap::CommandFactory;

    use crate::cli_compat::BARCLAY_SPECIALS;
    use crate::markdup_options::MARKDUP_OPTIONS;

    /// clap knows every option the normaliser can pass on (all but Barclay's special arguments,
    /// which it consumes), and no other.
    #[test]
    fn every_table_option_is_a_clap_argument() {
        let cmd = crate::Cli::command();
        let md = cmd.find_subcommand("MarkDuplicates").unwrap();
        let mut clap_longs: Vec<&str> = md
            .get_arguments()
            .filter_map(|a| a.get_long())
            .filter(|l| !["help", "version"].contains(l))
            .collect();
        let mut table: Vec<&str> = MARKDUP_OPTIONS
            .iter()
            .map(|o| o.long)
            .filter(|l| !BARCLAY_SPECIALS.contains(l))
            .collect();
        clap_longs.sort_unstable();
        table.sort_unstable();
        assert_eq!(clap_longs, table);
    }
}
