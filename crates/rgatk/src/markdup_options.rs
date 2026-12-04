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
//! - `RejectedUnlessDefault`: its default value is accepted (and dropped), anything else is a
//!   usage error that names it (`cli_compat::reject_non_defaults`, driven by this class). This covers the options the spec rejects outright and, until the task that
//!   implements each one flips it, every option the spec lists as Implemented or NoEffect that
//!   rgatk does not reproduce yet.
//! - `Rgatk`: rgatk extensions; not in GATK's listing.
//!
//! Defaults are GATK's (markdup-help.txt; `table_covers_gatk_help` checks them) and Picard's for
//! `COMPRESSION_LEVEL`, which GATK sets to 2 and Picard leaves at htsjdk's 5
//! (htsjdk/src/main/java/htsjdk/samtools/Defaults.java:126). Every option whose class is not
//! `RejectedUnlessDefault` (and not one of Barclay's special arguments) is a clap argument of
//! `rgatk MarkDuplicates` (`markdup_cmd` test `clap_arguments_follow_option_classes`).
use crate::cli_compat::OptionClass::{
    Implemented, NoEffect, Performance, RejectedUnlessDefault, Rgatk,
};
use crate::cli_compat::OptionDefault::{self, ByInvocation, Is, Null};
use crate::cli_compat::OptionKind::{Flag, List, Value};
use crate::cli_compat::OptionSpec;

const fn opt(
    long: &'static str,
    short: &'static [&'static str],
    kind: crate::cli_compat::OptionKind,
    class: crate::cli_compat::OptionClass,
    default: OptionDefault,
) -> OptionSpec {
    OptionSpec {
        long,
        short,
        kind,
        class,
        default,
    }
}

/// Picard's `ReadNameParser.DEFAULT_READ_NAME_REGEX`
/// (picard/src/main/java/picard/sam/util/ReadNameParser.java:28).
pub const DEFAULT_READ_NAME_REGEX: &str =
    "<optimized capture of last three ':' separated fields as numeric values>";

/// Options that cannot be given together, whatever their values
/// (picard/.../markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java, `mutex`).
pub const MARKDUP_MUTEX: &[(&str, &str)] = &[("ASSUME_SORTED", "ASSUME_SORT_ORDER")];

/// In the order of `markdup-help.txt` (required, optional, advanced), then rgatk's.
pub const MARKDUP_OPTIONS: &[OptionSpec] = &[
    opt("INPUT", &["I"], List, Implemented, Null),
    opt("METRICS_FILE", &["M"], Value, Implemented, Null),
    opt("OUTPUT", &["O"], Value, Implemented, Null),
    opt(
        "ADD_PG_TAG_TO_READS",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("true"),
    ),
    opt("arguments_file", &[], List, Implemented, Null),
    opt(
        "ASSUME_SORT_ORDER",
        &["ASO"],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "ASSUME_SORTED",
        &["AS"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt("BARCODE_TAG", &[], Value, RejectedUnlessDefault, Null),
    opt("CLEAR_DT", &[], Flag, RejectedUnlessDefault, Is("true")),
    opt("COMMENT", &["CO"], List, RejectedUnlessDefault, Null),
    opt(
        "COMPRESSION_LEVEL",
        &[],
        Value,
        RejectedUnlessDefault,
        ByInvocation {
            gatk: "2",
            picard: "5",
        },
    ),
    opt(
        "CREATE_INDEX",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "CREATE_MD5_FILE",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt("DUPLEX_UMI", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt(
        "DUPLICATE_SCORING_STRATEGY",
        &["DS"],
        Value,
        RejectedUnlessDefault,
        Is("SUM_OF_BASE_QUALITIES"),
    ),
    opt(
        "FLOW_DUP_STRATEGY",
        &[],
        Value,
        Implemented,
        Is("FLOW_QUALITY_SUM_STRATEGY"),
    ),
    opt(
        "FLOW_EFFECTIVE_QUALITY_THRESHOLD",
        &[],
        Value,
        Implemented,
        Is("15"),
    ),
    opt("FLOW_MODE", &[], Flag, Implemented, Is("false")),
    opt("FLOW_Q_IS_KNOWN_END", &[], Flag, Implemented, Is("false")),
    opt("FLOW_SKIP_FIRST_N_FLOWS", &[], Value, Implemented, Is("0")),
    opt(
        "FLOW_UNPAIRED_END_UNCERTAINTY",
        &[],
        Value,
        Implemented,
        Is("0"),
    ),
    opt(
        "FLOW_UNPAIRED_START_UNCERTAINTY",
        &[],
        Value,
        Implemented,
        Is("0"),
    ),
    opt(
        "FLOW_USE_END_IN_UNPAIRED_READS",
        &[],
        Flag,
        Implemented,
        Is("false"),
    ),
    opt(
        "FLOW_USE_UNPAIRED_CLIPPED_END",
        &[],
        Flag,
        Implemented,
        Is("false"),
    ),
    opt("help", &["h"], Flag, Implemented, Is("false")),
    opt(
        "MAX_FILE_HANDLES_FOR_READ_ENDS_MAP",
        &["MAX_FILE_HANDLES"],
        Value,
        Performance,
        Is("8000"),
    ),
    opt(
        "MAX_OPTICAL_DUPLICATE_SET_SIZE",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("300000"),
    ),
    opt("MAX_RECORDS_IN_RAM", &[], Value, Performance, Is("500000")),
    opt(
        "MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP",
        &["MAX_SEQS"],
        Value,
        Performance,
        Is("50000"),
    ),
    opt(
        "MOLECULAR_IDENTIFIER_TAG",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("100"),
    ),
    opt(
        "PROGRAM_GROUP_COMMAND_LINE",
        &["PG_COMMAND"],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "PROGRAM_GROUP_NAME",
        &["PG_NAME"],
        Value,
        RejectedUnlessDefault,
        Is("MarkDuplicates"),
    ),
    opt(
        "PROGRAM_GROUP_VERSION",
        &["PG_VERSION"],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "PROGRAM_RECORD_ID",
        &["PG"],
        Value,
        RejectedUnlessDefault,
        Is("MarkDuplicates"),
    ),
    opt("QUIET", &[], Flag, Performance, Is("false")),
    opt(
        "READ_NAME_REGEX",
        &[],
        Value,
        RejectedUnlessDefault,
        Is(DEFAULT_READ_NAME_REGEX),
    ),
    opt(
        "READ_ONE_BARCODE_TAG",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "READ_TWO_BARCODE_TAG",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "REFERENCE_SEQUENCE",
        &["R"],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "REMOVE_DUPLICATES",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "REMOVE_SEQUENCING_DUPLICATES",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "SORTING_COLLECTION_SIZE_RATIO",
        &[],
        Value,
        Performance,
        Is("0.25"),
    ),
    opt(
        "TAG_DUPLICATE_SET_MEMBERS",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "TAGGING_POLICY",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("DontTag"),
    ),
    opt("TMP_DIR", &[], List, Implemented, Null),
    opt(
        "USE_JDK_DEFLATER",
        &["use_jdk_deflater"],
        Flag,
        Performance,
        Is("false"),
    ),
    opt(
        "USE_JDK_INFLATER",
        &["use_jdk_inflater"],
        Flag,
        Performance,
        Is("false"),
    ),
    opt(
        "VALIDATION_STRINGENCY",
        &[],
        Value,
        Implemented,
        Is("STRICT"),
    ),
    opt("VERBOSITY", &[], Value, Performance, Is("INFO")),
    opt("version", &[], Flag, Implemented, Is("false")),
    // Only changes what --help lists.
    opt("showHidden", &[], Flag, NoEffect, Is("false")),
    opt("RGATK_READ_ENDS_IN_RAM", &[], Value, Rgatk, Is("16000000")),
];
