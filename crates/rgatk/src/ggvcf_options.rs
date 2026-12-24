//! The GenotypeGVCFs option table: every option `gatk GenotypeGVCFs --help` lists
//! (tests/fixtures/cli/ggvcf-help.txt, GATK 4.6.2.0), with GATK's short names, plus rgatk's own
//! `RGATK_` options. It follows `hc_options.rs`; what rgatk does with each value is in
//! `ggvcf_cmd.rs`.
//!
//! Classes:
//! - `Implemented`: `--reference`, `--variant` (one value: a second `-V` is Barclay's "specified
//!   more than once" error), `--output`, `--create-output-variant-index` and
//!   `--add-output-vcf-command-line`, plus Barclay's `help`, `version` and `arguments_file`, which
//!   the normaliser itself implements (`cli_compat::normalize_gatk_tool`).
//! - `NoEffect`: the general GATK options HaplotypeCaller marks `NoEffect` (`--tmp-dir`,
//!   `--verbosity`, `--QUIET`, `--use-jdk-deflater`, `--use-jdk-inflater`,
//!   `--read-validation-stringency`, `--seconds-between-progress-updates`, `--showHidden`),
//!   checked as there, then ignored.
//! - `RejectedUnlessDefault`: every other option: its default value is accepted (and dropped),
//!   anything else is a usage error naming it (`cli_compat::reject_non_defaults`). GATK's plugin
//!   arguments are refused at any value unless their plugin is one of the tool's defaults
//!   ([`GGVCF_PLUGIN_ARGUMENTS`], `cli_compat::check_plugin_arguments`).
//! - `Rgatk`: rgatk extensions; not in GATK's listing.
//!
//! Defaults are GATK's as `--help` prints them (`table_covers_gatk_help` checks them). Every
//! option whose class is not `RejectedUnlessDefault` (and not one of Barclay's special
//! arguments) is a clap argument of `rgatk GenotypeGVCFs` (`ggvcf_cmd` test
//! `clap_arguments_follow_option_classes`).
use crate::cli_compat::OptionClass::{Implemented, NoEffect, RejectedUnlessDefault, Rgatk};
use crate::cli_compat::OptionDefault::{self, Is, Null};
use crate::cli_compat::OptionKind::{self, Flag, List, Value};
use crate::cli_compat::{OptionClass, OptionSpec};

const fn opt(
    long: &'static str,
    short: &'static [&'static str],
    kind: OptionKind,
    class: OptionClass,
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

/// List options whose `.list`/`.args` values Barclay does not expand (`suppressFileExpansion`:
/// gatk/.../cmdline/argumentcollections/IntervalArgumentCollection.java:59-63 and
/// OptionalIntervalArgumentCollection.java:19-21, and the `--force-output-intervals` argument of
/// GenotypeGVCFs).
pub const GGVCF_NO_FILE_EXPANSION: &[&str] =
    &["intervals", "exclude-intervals", "force-output-intervals"];

/// Options that cannot be given together, whatever their values (`mutex`; the help's "Cannot be
/// used in conjunction with" names their fields).
pub const GGVCF_MUTEX: &[(&str, &str)] = &[
    (
        "keep-combined-raw-annotations",
        "keep-specific-combined-raw-annotation",
    ),
    (
        "only-output-calls-starting-in-intervals",
        "variant-output-filtering",
    ),
    ("ambig-filter-bases", "ambig-filter-frac"),
    (
        "max-soft-clipped-leading-trailing-ratio",
        "max-soft-clipped-ratio",
    ),
];

/// GenotypeGVCFs' default read filter and annotations (the help's `--disable-read-filter` and
/// `--annotations-to-exclude` values). rgatk refuses `--read-filter` and `--annotation`, so these
/// are the only plugins ever enabled.
pub const GGVCF_DEFAULT_PLUGINS: &[&str] = &[
    "WellformedReadFilter",
    "BaseQualityRankSumTest",
    "ChromosomeCounts",
    "Coverage",
    "DepthPerAlleleBySample",
    "ExcessHet",
    "FisherStrand",
    "InbreedingCoeff",
    "MappingQualityRankSumTest",
    "QualByDepth",
    "ReadPosRankSumTest",
    "RMSMappingQuality",
    "StrandOddsRatio",
];

/// Plugin arguments and the read filter or annotation each belongs to (the help's
/// "Valid only if ... is specified"). GATK refuses one, at any value, unless its plugin is
/// enabled, by the tool's defaults or on the command line
/// (`GATKReadFilterPluginDescriptor.isDependentArgumentAllowed`,
/// GATKAnnotationPluginDescriptor.java:279-297).
pub const GGVCF_PLUGIN_ARGUMENTS: &[(&str, &str)] = &[
    ("dirichlet-keep-prior-in-count", "AllelePseudoDepth"),
    ("dirichlet-prior-pseudo-count", "AllelePseudoDepth"),
    ("pseudo-count-weight-decay-rate", "AllelePseudoDepth"),
    ("assembly-complexity-reference-mode", "AssemblyComplexity"),
    ("denovo-depth-threshold", "PossibleDeNovo"),
    ("denovo-parent-gq-threshold", "PossibleDeNovo"),
    (
        "allow-old-rms-mapping-quality-annotation-data",
        "RMSMappingQuality",
    ),
    ("ambig-filter-bases", "AmbiguousBaseReadFilter"),
    ("ambig-filter-frac", "AmbiguousBaseReadFilter"),
    ("max-clipped-bases", "ExcessiveEndClippedReadFilter"),
    (
        "read-filter-max-hmer",
        "FlowBasedTPAttributeValidReadFilter",
    ),
    ("max-fragment-length", "FragmentLengthReadFilter"),
    ("min-fragment-length", "FragmentLengthReadFilter"),
    ("keep-intervals", "IntervalOverlapReadFilter"),
    ("read-filter-expression", "JexlExpressionReadTagValueFilter"),
    ("library", "LibraryReadFilter"),
    ("maximum-mapping-quality", "MappingQualityReadFilter"),
    ("minimum-mapping-quality", "MappingQualityReadFilter"),
    ("mate-too-distant-length", "MateDistantReadFilter"),
    ("dont-require-soft-clips-both-ends", "OverclippedReadFilter"),
    ("filter-too-short", "OverclippedReadFilter"),
    ("platform-filter-name", "PlatformReadFilter"),
    ("black-listed-lanes", "PlatformUnitReadFilter"),
    ("read-group-black-list", "ReadGroupBlackListReadFilter"),
    ("keep-read-group", "ReadGroupReadFilter"),
    ("max-read-length", "ReadLengthReadFilter"),
    ("min-read-length", "ReadLengthReadFilter"),
    ("read-name", "ReadNameReadFilter"),
    ("keep-reverse-strand-only", "ReadStrandFilter"),
    ("read-filter-tag", "ReadTagValueFilter"),
    ("read-filter-tag-comp", "ReadTagValueFilter"),
    ("read-filter-tag-op", "ReadTagValueFilter"),
    ("sample", "SampleReadFilter"),
    (
        "max-soft-clipped-leading-trailing-ratio",
        "SoftClippedReadFilter",
    ),
    ("max-soft-clipped-ratio", "SoftClippedReadFilter"),
];

/// In the order of `ggvcf-help.txt` (required, optional, advanced), then rgatk's.
pub const GGVCF_OPTIONS: &[OptionSpec] = &[
    opt("output", &["O"], Value, Implemented, Null),
    opt("reference", &["R"], Value, Implemented, Null),
    opt("variant", &["V"], Value, Implemented, Null),
    opt(
        "add-output-sam-program-record",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("true"),
    ),
    opt(
        "add-output-vcf-command-line",
        &[],
        Flag,
        Implemented,
        Is("true"),
    ),
    opt(
        "allele-fraction-error",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0.001"),
    ),
    opt(
        "annotate-with-num-discovered-alleles",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt("annotation", &["A"], List, RejectedUnlessDefault, Null),
    opt(
        "annotation-group",
        &["G"],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "annotations-to-exclude",
        &["AX"],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt("arguments_file", &[], List, Implemented, Null),
    opt(
        "call-genotypes",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "cloud-index-prefetch-buffer",
        &["CIPB"],
        Value,
        RejectedUnlessDefault,
        Is("-1"),
    ),
    opt(
        "cloud-prefetch-buffer",
        &["CPB"],
        Value,
        RejectedUnlessDefault,
        Is("40"),
    ),
    opt(
        "create-output-bam-index",
        &["OBI"],
        Flag,
        RejectedUnlessDefault,
        Is("true"),
    ),
    opt(
        "create-output-bam-md5",
        &["OBM"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "create-output-variant-index",
        &["OVI"],
        Flag,
        Implemented,
        Is("true"),
    ),
    opt(
        "create-output-variant-md5",
        &["OVM"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt("dbsnp", &["D"], Value, RejectedUnlessDefault, Null),
    opt(
        "disable-bam-index-caching",
        &["DBIC"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "disable-read-filter",
        &["DF"],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "disable-sequence-dictionary-validation",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "exclude-intervals",
        &["XL"],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "flow-order-for-annotations",
        &[],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "force-output-intervals",
        &[],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt("founder-id", &[], List, RejectedUnlessDefault, Null),
    opt("gatk-config-file", &[], Value, RejectedUnlessDefault, Null),
    opt(
        "gcs-max-retries",
        &["gcs-retries"],
        Value,
        RejectedUnlessDefault,
        Is("20"),
    ),
    opt(
        "gcs-project-for-requester-pays",
        &[],
        Value,
        RejectedUnlessDefault,
        Is(""),
    ),
    opt(
        "genomicsdb-max-alternate-alleles",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("50"),
    ),
    opt(
        "genomicsdb-shared-posixfs-optimizations",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "genomicsdb-use-gcs-hdfs-connector",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "genotype-assignment-method",
        &["gam"],
        Value,
        RejectedUnlessDefault,
        Is("USE_PLS_TO_ASSIGN"),
    ),
    opt("help", &["h"], Flag, Implemented, Is("false")),
    opt(
        "heterozygosity",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0.001"),
    ),
    opt(
        "heterozygosity-stdev",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0.01"),
    ),
    opt(
        "include-non-variant-sites",
        &["all-sites"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "indel-heterozygosity",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1.25E-4"),
    ),
    opt("input", &["I"], List, RejectedUnlessDefault, Null),
    opt(
        "input-is-somatic",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "interval-exclusion-padding",
        &["ixp"],
        Value,
        RejectedUnlessDefault,
        Is("0"),
    ),
    opt(
        "interval-merging-rule",
        &["imr"],
        Value,
        RejectedUnlessDefault,
        Is("ALL"),
    ),
    opt(
        "interval-padding",
        &["ip"],
        Value,
        RejectedUnlessDefault,
        Is("0"),
    ),
    opt(
        "interval-set-rule",
        &["isr"],
        Value,
        RejectedUnlessDefault,
        Is("UNION"),
    ),
    opt("intervals", &["L"], List, RejectedUnlessDefault, Null),
    opt(
        "inverted-read-filter",
        &["XRF"],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "keep-combined-raw-annotations",
        &["keep-combined"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "keep-specific-combined-raw-annotation",
        &["keep-specific-combined"],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt("lenient", &["LE"], Flag, RejectedUnlessDefault, Is("false")),
    opt(
        "max-variants-per-shard",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0"),
    ),
    opt(
        "merge-input-intervals",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "num-reference-samples-if-no-call",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0"),
    ),
    // GATK reads it only when it writes a CRAM, which this tool never does.
    opt("output-cram-version", &[], Value, NoEffect, Is("3.1")),
    opt("pedigree", &["ped"], Value, RejectedUnlessDefault, Null),
    opt(
        "population-callset",
        &["population"],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt("QUIET", &[], Flag, NoEffect, Is("false")),
    opt("read-filter", &["RF"], List, RejectedUnlessDefault, Null),
    opt("read-index", &[], List, RejectedUnlessDefault, Null),
    opt(
        "read-validation-stringency",
        &["VS"],
        Value,
        NoEffect,
        Is("SILENT"),
    ),
    opt(
        "sample-ploidy",
        &["ploidy"],
        Value,
        RejectedUnlessDefault,
        Is("2"),
    ),
    opt(
        "seconds-between-progress-updates",
        &[],
        Value,
        NoEffect,
        Is("10.0"),
    ),
    opt(
        "sequence-dictionary",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "sites-only-vcf-output",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "somatic-quality-threshold",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("3.0"),
    ),
    opt(
        "standard-min-confidence-threshold-for-calling",
        &["stand-call-conf"],
        Value,
        RejectedUnlessDefault,
        Is("30.0"),
    ),
    opt("tmp-dir", &[], Value, NoEffect, Null),
    opt(
        "tumor-lod-to-emit",
        &["emit-lod"],
        Value,
        RejectedUnlessDefault,
        Is("3.5"),
    ),
    opt(
        "use-jdk-deflater",
        &["jdk-deflater"],
        Flag,
        NoEffect,
        Is("false"),
    ),
    opt(
        "use-jdk-inflater",
        &["jdk-inflater"],
        Flag,
        NoEffect,
        Is("false"),
    ),
    opt(
        "use-new-qual-calculator",
        &["new-qual"],
        Flag,
        RejectedUnlessDefault,
        Is("true"),
    ),
    opt(
        "use-posteriors-to-calculate-qual",
        &["gp-qual"],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt("verbosity", &[], Value, NoEffect, Is("INFO")),
    opt("version", &[], Flag, Implemented, Is("false")),
    opt(
        "disable-tool-default-annotations",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "disable-tool-default-read-filters",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "dont-use-dragstr-priors",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "enable-all-annotations",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "genomicsdb-use-bcf-codec",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "max-alternate-alleles",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("6"),
    ),
    opt(
        "max-genotype-count",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1024"),
    ),
    opt(
        "only-output-calls-starting-in-intervals",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt("showHidden", &[], Flag, NoEffect, Is("false")),
    opt(
        "variant-output-filtering",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "dirichlet-keep-prior-in-count",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "dirichlet-prior-pseudo-count",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1.0"),
    ),
    opt(
        "pseudo-count-weight-decay-rate",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1.0"),
    ),
    opt(
        "assembly-complexity-reference-mode",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "denovo-depth-threshold",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0"),
    ),
    opt(
        "denovo-parent-gq-threshold",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("20"),
    ),
    opt(
        "allow-old-rms-mapping-quality-annotation-data",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "ambig-filter-bases",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "ambig-filter-frac",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0.05"),
    ),
    opt(
        "max-clipped-bases",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1000"),
    ),
    opt(
        "read-filter-max-hmer",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("12"),
    ),
    opt(
        "max-fragment-length",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1000000"),
    ),
    opt(
        "min-fragment-length",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0"),
    ),
    opt("keep-intervals", &[], List, RejectedUnlessDefault, Null),
    opt(
        "read-filter-expression",
        &[],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt("library", &[], List, RejectedUnlessDefault, Null),
    opt(
        "maximum-mapping-quality",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "minimum-mapping-quality",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("10"),
    ),
    opt(
        "mate-too-distant-length",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1000"),
    ),
    opt(
        "dont-require-soft-clips-both-ends",
        &[],
        Flag,
        RejectedUnlessDefault,
        Is("false"),
    ),
    opt(
        "filter-too-short",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("30"),
    ),
    opt(
        "platform-filter-name",
        &[],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt("black-listed-lanes", &[], List, RejectedUnlessDefault, Null),
    opt(
        "read-group-black-list",
        &[],
        List,
        RejectedUnlessDefault,
        Null,
    ),
    opt("keep-read-group", &[], Value, RejectedUnlessDefault, Null),
    opt("max-read-length", &[], Value, RejectedUnlessDefault, Null),
    opt(
        "min-read-length",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("1"),
    ),
    opt("read-name", &[], List, RejectedUnlessDefault, Null),
    opt(
        "keep-reverse-strand-only",
        &[],
        Flag,
        RejectedUnlessDefault,
        Null,
    ),
    opt("read-filter-tag", &[], Value, RejectedUnlessDefault, Null),
    opt(
        "read-filter-tag-comp",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("0.0"),
    ),
    opt(
        "read-filter-tag-op",
        &[],
        Value,
        RejectedUnlessDefault,
        Is("EQUAL"),
    ),
    opt("sample", &[], List, RejectedUnlessDefault, Null),
    opt(
        "max-soft-clipped-leading-trailing-ratio",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    opt(
        "max-soft-clipped-ratio",
        &[],
        Value,
        RejectedUnlessDefault,
        Null,
    ),
    // rgatk's own. Default: the available parallelism (`rgatk_common::threads::Threads::available`).
    opt("RGATK_THREADS", &[], Value, Rgatk, Null),
];

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli_compat::Invocation;

    const HELP: &str = include_str!("../../../tests/fixtures/cli/ggvcf-help.txt");

    /// The help's text with every run of whitespace one space.
    fn flat_help() -> String {
        HELP.split_whitespace().collect::<Vec<_>>().join(" ")
    }

    /// Each option's help: its `--long,-short <Type>` line and the description lines after it,
    /// whitespace runs made one space.
    fn help_blocks() -> Vec<String> {
        let mut blocks: Vec<String> = Vec::new();
        for l in HELP.lines() {
            if l.starts_with("--") {
                blocks.push(String::new());
            } else if l.is_empty() || !l.starts_with(' ') {
                continue;
            }
            if let Some(b) = blocks.last_mut() {
                b.push(' ');
                b.push_str(l.trim());
            }
        }
        blocks.into_iter().map(|b| b.trim().to_string()).collect()
    }

    /// Long and short names of tests/fixtures/cli/ggvcf-help.txt (`--long,-short <Type>` lines) equal
    /// GGVCF_OPTIONS minus the rgatk extensions; each option's kind (Boolean → Flag, "may be
    /// specified 0 or more times" / "at least once" → List) and default match the help's.
    #[test]
    fn table_covers_gatk_help() {
        let mut from_help: Vec<(String, Vec<String>)> = HELP
            .lines()
            .filter(|l| l.starts_with("--"))
            .map(|l| {
                let names = l.split([' ', '<']).next().unwrap();
                let mut it = names.split(',');
                let long = it.next().unwrap().trim_start_matches("--").to_string();
                let short = it.map(|s| s.trim_start_matches('-').to_string()).collect();
                (long, short)
            })
            .collect();
        from_help.sort();
        from_help.dedup();
        let mut from_table: Vec<(String, Vec<String>)> = GGVCF_OPTIONS
            .iter()
            .filter(|o| o.class != Rgatk)
            .map(|o| {
                (
                    o.long.to_string(),
                    o.short.iter().map(|s| s.to_string()).collect(),
                )
            })
            .collect();
        from_table.sort();
        assert_eq!(from_help.len(), 118);
        assert_eq!(from_help, from_table);
        let blocks = help_blocks();
        for o in GGVCF_OPTIONS.iter().filter(|o| o.class != Rgatk) {
            let block = blocks
                .iter()
                .find(|b| b[2..].split([',', ' ', '<']).next() == Some(o.long))
                .unwrap_or_else(|| panic!("{}", o.long));
            let ty = block.split_once('<').unwrap().1.split_once('>').unwrap().0;
            let list = block.contains("may be specified 0 or more times")
                || block.contains("must be specified at least once");
            let kind = match ty {
                "Boolean" => Flag,
                _ if list => List,
                _ => Value,
            };
            assert_eq!(o.kind, kind, "{}: {block}", o.long);
            let gatk_default = block.split_once("Default value: ").map(|(_, rest)| {
                let end = rest.find(". ").unwrap_or(rest.trim_end_matches('.').len());
                &rest[..end]
            });
            let gatk_default = gatk_default.filter(|d| *d != "null");
            assert_eq!(
                o.default_value(Invocation::Gatk),
                gatk_default,
                "{}: {block}",
                o.long
            );
        }
        for o in GGVCF_OPTIONS.iter().filter(|o| o.class == Rgatk) {
            assert!(o.long.starts_with("RGATK_"), "{}", o.long);
        }
    }

    /// The classes the spec gives (plan 7, Global Constraints).
    #[test]
    fn classes_follow_the_spec() {
        let class = |long: &str| GGVCF_OPTIONS.iter().find(|o| o.long == long).unwrap().class;
        let mut implemented: Vec<&str> = GGVCF_OPTIONS
            .iter()
            .filter(|o| o.class == Implemented && !o.is_barclay_special())
            .map(|o| o.long)
            .collect();
        implemented.sort_unstable();
        assert_eq!(
            implemented,
            [
                "add-output-vcf-command-line",
                "create-output-variant-index",
                "output",
                "reference",
                "variant",
            ]
        );
        let mut no_effect: Vec<&str> = GGVCF_OPTIONS
            .iter()
            .filter(|o| o.class == NoEffect)
            .map(|o| o.long)
            .collect();
        no_effect.sort_unstable();
        let mut hc_no_effect: Vec<&str> = crate::hc_options::HC_OPTIONS
            .iter()
            .filter(|o| o.class == NoEffect)
            .map(|o| o.long)
            .filter(|l| GGVCF_OPTIONS.iter().any(|o| o.long == *l))
            .collect();
        hc_no_effect.sort_unstable();
        assert_eq!(no_effect, hc_no_effect);
        assert_eq!(
            no_effect,
            [
                "QUIET",
                "output-cram-version",
                "read-validation-stringency",
                "seconds-between-progress-updates",
                "showHidden",
                "tmp-dir",
                "use-jdk-deflater",
                "use-jdk-inflater",
                "verbosity",
            ]
        );
        let rgatk: Vec<&str> = GGVCF_OPTIONS
            .iter()
            .filter(|o| o.class == Rgatk)
            .map(|o| o.long)
            .collect();
        assert_eq!(rgatk, ["RGATK_THREADS"]);
        // `-V` is one value: a second one is Barclay's error.
        assert_eq!(
            GGVCF_OPTIONS
                .iter()
                .find(|o| o.long == "variant")
                .unwrap()
                .kind,
            Value
        );
        for long in [
            "all-sites",
            "include-non-variant-sites",
            "intervals",
            "standard-min-confidence-threshold-for-calling",
            "sample-ploidy",
            "dbsnp",
            "annotation",
            "only-output-calls-starting-in-intervals",
            "input",
            "max-alternate-alleles",
            "genomicsdb-max-alternate-alleles",
        ] {
            let o = GGVCF_OPTIONS.iter().find(|o| o.long == long);
            if let Some(o) = o {
                assert_eq!(o.class, RejectedUnlessDefault, "{long}");
            } else {
                assert!(
                    GGVCF_OPTIONS.iter().any(|o| o.short.contains(&long)),
                    "{long}"
                );
            }
        }
        for (a, b) in GGVCF_MUTEX {
            assert_eq!(class(a), RejectedUnlessDefault, "{a}");
            assert_eq!(class(b), RejectedUnlessDefault, "{b}");
        }
        for long in GGVCF_NO_FILE_EXPANSION {
            assert_eq!(
                GGVCF_OPTIONS.iter().find(|o| o.long == *long).unwrap().kind,
                List
            );
        }
        // The help's three `suppressFileExpansion` lists are these.
        assert_eq!(
            GGVCF_NO_FILE_EXPANSION,
            ["intervals", "exclude-intervals", "force-output-intervals"]
        );
    }

    /// Every "Conditional Arguments" option is in GGVCF_PLUGIN_ARGUMENTS with the plugin the help
    /// names; GGVCF_DEFAULT_PLUGINS are the help's `--disable-read-filter` and
    /// `--annotations-to-exclude` values.
    #[test]
    fn plugin_tables_follow_the_help() {
        let conditional = &HELP[HELP.find("Conditional Arguments for annotation:").unwrap()..];
        let mut plugin = "";
        let mut from_help = Vec::new();
        for l in conditional.lines() {
            if let Some(rest) = l.strip_prefix("Valid only if \"") {
                plugin = rest.split('"').next().unwrap();
            } else if let Some(rest) = l.strip_prefix("--") {
                let long = rest.split([' ', '<', ',']).next().unwrap();
                from_help.push((long.to_string(), plugin.to_string()));
            }
        }
        let table: Vec<(String, String)> = GGVCF_PLUGIN_ARGUMENTS
            .iter()
            .map(|(a, p)| (a.to_string(), p.to_string()))
            .collect();
        assert_eq!(from_help, table);
        let text = flat_help();
        let values = |long: &str| -> Vec<String> {
            let block = &text[text.find(long).unwrap()..];
            let list = block.split_once("Possible values: {").unwrap().1;
            list.split_once('}')
                .unwrap()
                .0
                .split(", ")
                .map(str::to_owned)
                .collect()
        };
        let mut defaults: Vec<String> = values("--disable-read-filter");
        defaults.extend(values("--annotations-to-exclude"));
        assert_eq!(defaults, GGVCF_DEFAULT_PLUGINS);
    }
}
