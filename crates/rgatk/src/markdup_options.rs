//! The MarkDuplicates option table: every option `gatk MarkDuplicates --help` lists
//! (tests/fixtures/cli/markdup-help.txt, GATK 4.6.2.0 / Picard 3.4.0), with GATK's short names,
//! plus rgatk's own `RGATK_` options.
//!
//! Classes (spec "Command-line compatibility"; what rgatk does with each value is in
//! `markdup_cmd.rs`):
//! - `Implemented`: affects the output and is reproduced; `markdup_cmd` refuses the values it
//!   does not reproduce (`VALIDATION_STRINGENCY` other than `SILENT`/`LENIENT`,
//!   `ASSUME_SORT_ORDER` other than `coordinate`, `PROGRAM_GROUP_NAME` null). Barclay's `help`,
//!   `version` and `arguments_file` are implemented by the normaliser itself
//!   (`cli_compat::normalize`).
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
    opt("ADD_PG_TAG_TO_READS", &[], Flag, Implemented, Is("true")),
    opt("arguments_file", &[], List, Implemented, Null),
    opt("ASSUME_SORT_ORDER", &["ASO"], Value, Implemented, Null),
    opt("ASSUME_SORTED", &["AS"], Flag, Implemented, Is("false")),
    opt("BARCODE_TAG", &[], Value, RejectedUnlessDefault, Null),
    opt("CLEAR_DT", &[], Flag, Implemented, Is("true")),
    opt("COMMENT", &["CO"], List, Implemented, Null),
    // Implemented: the BGZF level of BAM output (picard/src/main/java/picard/cmdline/CommandLineProgram.java:221,
    // 0 to 9). htsjdk's CRAM writer ignores it (CRAM gzip blocks use Defaults.COMPRESSION_LEVEL,
    // htsjdk/src/main/java/htsjdk/samtools/cram/structure/CRAMEncodingStrategy.java:48). Not
    // given: rgatk's own default, noodles' level 6.
    opt(
        "COMPRESSION_LEVEL",
        &[],
        Value,
        Implemented,
        ByInvocation {
            gatk: "2",
            picard: "5",
        },
    ),
    // Implemented (CommandLineProgram.java:231-238): `<out>.bai` / `<out>.cram.crai`, and
    // `<out>.md5` (rgatk_markdup::companions).
    opt("CREATE_INDEX", &[], Flag, Implemented, Is("false")),
    opt("CREATE_MD5_FILE", &[], Flag, Implemented, Is("false")),
    opt("DUPLEX_UMI", &[], Flag, RejectedUnlessDefault, Is("false")),
    // No effect in flow mode: MarkDuplicates.buildReadEnds computes the strategy's score
    // (picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:665), but
    // MarkDuplicatesForFlowHelper.buildReadEnds overwrites it with the flow score
    // (picard/.../markduplicates/MarkDuplicatesForFlowHelper.java:183, computeFlowDuplicateScore
    // :346, its own transient attribute :55). The strategy's other use, getReadDuplicateScore
    // for the second end of a pair (MarkDuplicates.java:615, :647), is unreachable: flow mode
    // throws on a paired read with a mapped mate (MarkDuplicatesForFlowHelper.java:172-173).
    // Null is refused: GATK fails with a NullPointerException on the first read end
    // (htsjdk/src/main/java/htsjdk/samtools/DuplicateScoringStrategy.java:78).
    opt(
        "DUPLICATE_SCORING_STRATEGY",
        &["DS"],
        Value,
        NoEffect,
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
    // No effect in flow mode: only OpticalDuplicateFinder.findOpticalDuplicates reads it
    // (picard/.../markduplicates/util/OpticalDuplicateFinder.java:128), which is only reached
    // through markDuplicatePairs (OPTICAL_DUPLICATE_PIXEL_DISTANCE below).
    opt(
        "MAX_OPTICAL_DUPLICATE_SET_SIZE",
        &[],
        Value,
        NoEffect,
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
    // No effect in flow mode: only OpticalDuplicateFinder.findOpticalDuplicates reads it
    // (picard/.../markduplicates/util/OpticalDuplicateFinder.java:169, :191, :240), called only
    // from AbstractMarkDuplicatesCommandLineProgram.trackOpticalDuplicates (:346), called only
    // from MarkDuplicates.markDuplicatePairs (picard/.../markduplicates/MarkDuplicates.java:892).
    // Flow mode never reaches it: MarkDuplicatesForFlowHelper.generateDuplicateIndexes
    // (MarkDuplicatesForFlowHelper.java:84) replaces MarkDuplicates.generateDuplicateIndexes
    // (and its handleChunk -> markDuplicatePairs, MarkDuplicates.java:751-757, :801), throws if
    // any pair was collected (:87-88) and marks only fragments (markDuplicateFragments, :134,
    // :150; MarkDuplicates.java:954, no optical code). So READ_PAIR_OPTICAL_DUPLICATES stays 0
    // (AbstractMarkDuplicatesCommandLineProgram.java:172-188).
    opt(
        "OPTICAL_DUPLICATE_PIXEL_DISTANCE",
        &[],
        Value,
        NoEffect,
        Is("100"),
    ),
    opt(
        "PROGRAM_GROUP_COMMAND_LINE",
        &["PG_COMMAND"],
        Value,
        Implemented,
        Null,
    ),
    opt(
        "PROGRAM_GROUP_NAME",
        &["PG_NAME"],
        Value,
        Implemented,
        Is("MarkDuplicates"),
    ),
    opt(
        "PROGRAM_GROUP_VERSION",
        &["PG_VERSION"],
        Value,
        Implemented,
        Null,
    ),
    opt(
        "PROGRAM_RECORD_ID",
        &["PG"],
        Value,
        Implemented,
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
    // Decodes CRAM input (required then). Checked for any input, as GATK opens it whatever the
    // format (rgatk_markdup::reference::check_path); its bases are used only for CRAM.
    opt("REFERENCE_SEQUENCE", &["R"], Value, Implemented, Null),
    opt("REMOVE_DUPLICATES", &[], Flag, Implemented, Is("false")),
    // No effect in flow mode: it skips records with isOpticalDuplicate
    // (picard/.../markduplicates/MarkDuplicates.java:420), true only for indexes in
    // opticalDuplicateIndexes (:314, :358-363), which only markDuplicatePairs fills (:905-912),
    // unreachable in flow mode (OPTICAL_DUPLICATE_PIXEL_DISTANCE above). Its other use, creating
    // that (empty) collection (:272, :724-727), only changes how many duplicate indexes GATK
    // keeps in memory; a spilled SortingLongCollection yields the same ascending indexes.
    opt(
        "REMOVE_SEQUENCING_DUPLICATES",
        &[],
        Flag,
        NoEffect,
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
    // Implemented (MarkDuplicates.java:369-375). OpticalOnly (and null, which Java treats
    // alike) tags nothing in flow mode: isOpticalDuplicate is never true
    // (REMOVE_SEQUENCING_DUPLICATES below), and the indexOpticalDuplicates argument it sets
    // (MarkDuplicates.java:272) only sizes memory (:724-727).
    opt("TAGGING_POLICY", &[], Value, Implemented, Is("DontTag")),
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
    // Default: the available parallelism (`rgatk_markdup::threads::Threads::available`).
    opt("RGATK_THREADS", &[], Value, Rgatk, Null),
];
