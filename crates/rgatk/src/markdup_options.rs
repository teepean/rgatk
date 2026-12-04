//! The MarkDuplicates option table: every option `gatk MarkDuplicates --help` lists
//! (tests/fixtures/cli/markdup-help.txt, GATK 4.6.2.0 / Picard 3.4.0), with GATK's short names,
//! plus rgatk's own `RGATK_` options.
//!
//! Classes (spec "Command-line compatibility"; what rgatk does with each value is in
//! `markdup_cmd.rs`):
//! - `Implemented`: affects the output and is reproduced (or, for `VALIDATION_STRINGENCY`,
//!   accepted only at `SILENT`). Barclay's `help`, `version` and `arguments_file` are implemented
//!   by the normaliser itself (`cli_compat::normalize`).
//! - `Performance`: parsed and validated (numbers, enum values), then ignored.
//! - `NoEffect`: accepted at any valid value, no effect on rgatk's output.
//! - `RejectedUnlessDefault`: its default value is accepted, anything else is a usage error that
//!   names it. This covers the options the spec rejects outright and, until the task that
//!   implements each one flips it, every option the spec lists as Implemented or NoEffect that
//!   rgatk does not reproduce yet.
//! - `Rgatk`: rgatk extensions; not in GATK's listing.
use crate::cli_compat::OptionClass::{
    Implemented, NoEffect, Performance, RejectedUnlessDefault, Rgatk,
};
use crate::cli_compat::OptionKind::{Flag, List, Value};
use crate::cli_compat::OptionSpec;

const fn opt(
    long: &'static str,
    short: &'static [&'static str],
    kind: crate::cli_compat::OptionKind,
    class: crate::cli_compat::OptionClass,
) -> OptionSpec {
    OptionSpec {
        long,
        short,
        kind,
        class,
    }
}

/// In the order of `markdup-help.txt` (required, optional, advanced), then rgatk's.
pub const MARKDUP_OPTIONS: &[OptionSpec] = &[
    opt("INPUT", &["I"], List, Implemented),
    opt("METRICS_FILE", &["M"], Value, Implemented),
    opt("OUTPUT", &["O"], Value, Implemented),
    opt("ADD_PG_TAG_TO_READS", &[], Flag, RejectedUnlessDefault),
    opt("arguments_file", &[], List, Implemented),
    opt("ASSUME_SORT_ORDER", &["ASO"], Value, RejectedUnlessDefault),
    opt("ASSUME_SORTED", &["AS"], Flag, RejectedUnlessDefault),
    opt("BARCODE_TAG", &[], Value, RejectedUnlessDefault),
    opt("CLEAR_DT", &[], Flag, RejectedUnlessDefault),
    opt("COMMENT", &["CO"], List, RejectedUnlessDefault),
    opt("COMPRESSION_LEVEL", &[], Value, RejectedUnlessDefault),
    opt("CREATE_INDEX", &[], Flag, RejectedUnlessDefault),
    opt("CREATE_MD5_FILE", &[], Flag, RejectedUnlessDefault),
    opt("DUPLEX_UMI", &[], Flag, RejectedUnlessDefault),
    opt(
        "DUPLICATE_SCORING_STRATEGY",
        &["DS"],
        Value,
        RejectedUnlessDefault,
    ),
    opt("FLOW_DUP_STRATEGY", &[], Value, Implemented),
    opt("FLOW_EFFECTIVE_QUALITY_THRESHOLD", &[], Value, Implemented),
    opt("FLOW_MODE", &[], Flag, Implemented),
    opt("FLOW_Q_IS_KNOWN_END", &[], Flag, Implemented),
    opt("FLOW_SKIP_FIRST_N_FLOWS", &[], Value, Implemented),
    opt("FLOW_UNPAIRED_END_UNCERTAINTY", &[], Value, Implemented),
    opt("FLOW_UNPAIRED_START_UNCERTAINTY", &[], Value, Implemented),
    opt("FLOW_USE_END_IN_UNPAIRED_READS", &[], Flag, Implemented),
    opt("FLOW_USE_UNPAIRED_CLIPPED_END", &[], Flag, Implemented),
    opt("help", &["h"], Flag, Implemented),
    opt(
        "MAX_FILE_HANDLES_FOR_READ_ENDS_MAP",
        &["MAX_FILE_HANDLES"],
        Value,
        Performance,
    ),
    opt(
        "MAX_OPTICAL_DUPLICATE_SET_SIZE",
        &[],
        Value,
        RejectedUnlessDefault,
    ),
    opt("MAX_RECORDS_IN_RAM", &[], Value, Performance),
    opt(
        "MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP",
        &["MAX_SEQS"],
        Value,
        Performance,
    ),
    opt(
        "MOLECULAR_IDENTIFIER_TAG",
        &[],
        Value,
        RejectedUnlessDefault,
    ),
    opt(
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE",
        &[],
        Value,
        RejectedUnlessDefault,
    ),
    opt(
        "PROGRAM_GROUP_COMMAND_LINE",
        &["PG_COMMAND"],
        Value,
        RejectedUnlessDefault,
    ),
    opt(
        "PROGRAM_GROUP_NAME",
        &["PG_NAME"],
        Value,
        RejectedUnlessDefault,
    ),
    opt(
        "PROGRAM_GROUP_VERSION",
        &["PG_VERSION"],
        Value,
        RejectedUnlessDefault,
    ),
    opt("PROGRAM_RECORD_ID", &["PG"], Value, RejectedUnlessDefault),
    opt("QUIET", &[], Flag, Performance),
    opt("READ_NAME_REGEX", &[], Value, RejectedUnlessDefault),
    opt("READ_ONE_BARCODE_TAG", &[], Value, RejectedUnlessDefault),
    opt("READ_TWO_BARCODE_TAG", &[], Value, RejectedUnlessDefault),
    opt("REFERENCE_SEQUENCE", &["R"], Value, RejectedUnlessDefault),
    opt("REMOVE_DUPLICATES", &[], Flag, RejectedUnlessDefault),
    opt(
        "REMOVE_SEQUENCING_DUPLICATES",
        &[],
        Flag,
        RejectedUnlessDefault,
    ),
    opt("SORTING_COLLECTION_SIZE_RATIO", &[], Value, Performance),
    opt(
        "TAG_DUPLICATE_SET_MEMBERS",
        &[],
        Flag,
        RejectedUnlessDefault,
    ),
    opt("TAGGING_POLICY", &[], Value, RejectedUnlessDefault),
    opt("TMP_DIR", &[], List, Implemented),
    opt("USE_JDK_DEFLATER", &["use_jdk_deflater"], Flag, Performance),
    opt("USE_JDK_INFLATER", &["use_jdk_inflater"], Flag, Performance),
    opt("VALIDATION_STRINGENCY", &[], Value, Implemented),
    opt("VERBOSITY", &[], Value, Performance),
    opt("version", &[], Flag, Implemented),
    // Only changes what --help lists.
    opt("showHidden", &[], Flag, NoEffect),
    opt("RGATK_READ_ENDS_IN_RAM", &[], Value, Rgatk),
];
