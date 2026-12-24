// Ported from GATK 4.6.2.0 HaplotypeCallerArgumentCollection.java, LikelihoodEngineArgumentCollection.java,
// AssemblyBasedCallerArgumentCollection.java, FlowBasedAlignmentArgumentCollection.java,
// HaplotypeCallerEngine.java, IntervalArgumentCollection.java, OptionalIntervalArgumentCollection.java,
// GATKReadFilterPluginDescriptor.java and GATKAnnotationPluginDescriptor.java (Copyright Broad
// Institute, Inc.; Apache License 2.0, see LICENSE and NOTICE). Changes: translated to
// Rust by rgatk contributors, 2026.

//! The HaplotypeCaller option table: every option `gatk HaplotypeCaller --help` lists
//! (tests/fixtures/cli/hc-help.txt, GATK 4.7.0.0), with GATK's short names, plus rgatk's own
//! `RGATK_` options.
//!
//! Classes (what rgatk does with each value is in `hc_cmd.rs`):
//! - `Implemented`: reproduced. `--input` and `--read-index` take one value; `-AX` only
//!   `QualByDepth`; `-ERC` only `NONE` and `GVCF`; `--flow-mode` only `NONE` and `ADVANCED`.
//!   Barclay's `help`, `version` and `arguments_file` are implemented by the normaliser itself
//!   (`cli_compat::normalize_gatk_tool`).
//! - `NoEffect`: checked (numbers, enum values; `--tmp-dir` must be a directory, as GATK checks),
//!   then ignored: they change nothing in the VCF.
//! - `RejectedUnlessDefault`: its default value is accepted (and dropped), anything else is a usage
//!   error naming it (`cli_compat::reject_non_defaults`); a list option is refused whenever given.
//!   GATK's plugin arguments (read filter and annotation arguments, "Conditional Arguments" in the
//!   help) are refused at any value unless their plugin is one of the tool's defaults
//!   ([`HC_PLUGIN_ARGUMENTS`], `cli_compat::check_plugin_arguments`), as GATK refuses them.
//! - `Rgatk`: rgatk extensions; not in GATK's listing.
//! - `Mode`: set by `--flow-mode ADVANCED` ([`HC_MODES`]). Accepted at its default, or under the
//!   mode at the mode's value; the value given wins over the mode's, as in GATK.
//! - `HiddenMode`: the options the mode sets that the help does not list ([`HC_HIDDEN_OPTIONS`]).
//!   Accepted only at the mode's value under the mode, and at the default without it; dropped.
//!
//! Defaults are GATK's as `--help` prints them (`table_covers_gatk_help` checks them). Every
//! option of [`HC_OPTIONS`] whose class is not `RejectedUnlessDefault` (and not one of Barclay's
//! special arguments) is a clap argument of `rgatk HaplotypeCaller` (`hc_cmd` test
//! `clap_arguments_follow_option_classes`); the hidden ones never are.
use std::sync::LazyLock;

use crate::cli_compat::OptionClass::{
    HiddenMode, Implemented, Mode, NoEffect, RejectedUnlessDefault, Rgatk,
};
use crate::cli_compat::OptionDefault::{self, Is, Null};
use crate::cli_compat::OptionKind::{self, Flag, List, Value};
use crate::cli_compat::{ModeSpec, OptionClass, OptionSpec};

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

/// List options whose `.list`/`.args` values Barclay does not expand (`suppressFileExpansion`,
/// gatk/.../cmdline/argumentcollections/OptionalIntervalArgumentCollection.java:19-21 and
/// IntervalArgumentCollection.java:59-63): `IntervalUtils` reads `-L x.list` as an interval file.
pub const HC_NO_FILE_EXPANSION: &[&str] = &["intervals", "exclude-intervals"];

/// Options that cannot be given together, whatever their values (`mutex`; the help's "Cannot be
/// used in conjunction with" names their fields).
pub const HC_MUTEX: &[(&str, &str)] = &[
    ("dragen-mode", "dragen-378-concordance-mode"),
    ("ambig-filter-bases", "ambig-filter-frac"),
    (
        "max-soft-clipped-leading-trailing-ratio",
        "max-soft-clipped-ratio",
    ),
];

/// HaplotypeCaller's default read filters (`HaplotypeCallerEngine.makeStandardHCReadFilters`,
/// gatk/.../haplotypecaller/HaplotypeCallerEngine.java:463-476; the help's `--disable-read-filter`
/// values) and default annotations (groups StandardAnnotation and StandardHCAnnotation,
/// HaplotypeCallerEngine.java:284-286; the help's `--annotations-to-exclude` values). rgatk
/// refuses `--read-filter` and `--annotation`, so these are the only plugins ever enabled.
pub const HC_DEFAULT_PLUGINS: &[&str] = &[
    "GoodCigarReadFilter",
    "MappedReadFilter",
    "MappingQualityAvailableReadFilter",
    "MappingQualityReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter",
    "NotDuplicateReadFilter",
    "NotSecondaryAlignmentReadFilter",
    "PassesVendorQualityCheckReadFilter",
    "WellformedReadFilter",
    "BaseQualityRankSumTest",
    "ChromosomeCounts",
    "Coverage",
    "DepthPerAlleleBySample",
    "DepthPerSampleHC",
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
/// gatk/.../cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.java:170-185, and
/// GATKAnnotationPluginDescriptor.java:279-297).
pub const HC_PLUGIN_ARGUMENTS: &[(&str, &str)] = &[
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

/// In the order of `hc-help.txt` (required, optional, advanced, conditional), then rgatk's.
pub const HC_OPTIONS: &[OptionSpec] = &[
    // Required arguments.
    opt("input", &["I"], List, Implemented, Null),
    opt("output", &["O"], Value, Implemented, Null),
    opt("reference", &["R"], Value, Implemented, Null),
    // Optional arguments.
    opt("add-output-sam-program-record", &[], Flag, RejectedUnlessDefault, Is("true")),
    // false: no `##GATKCommandLine` and no `##source` line (GATKTool.getDefaultToolVCFHeaderLines).
    opt("add-output-vcf-command-line", &[], Flag, Implemented, Is("true")),
    opt("alleles", &[], Value, RejectedUnlessDefault, Null),
    opt("annotate-with-num-discovered-alleles", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("annotation", &["A"], List, RejectedUnlessDefault, Null),
    opt("annotation-group", &["G"], List, RejectedUnlessDefault, Null),
    opt("annotations-to-exclude", &["AX"], List, Implemented, Null),
    opt("arguments_file", &[], List, Implemented, Null),
    opt("assembly-region-out", &[], Value, RejectedUnlessDefault, Null),
    opt("assembly-region-padding", &[], Value, RejectedUnlessDefault, Is("100")),
    opt("base-quality-score-threshold", &[], Value, RejectedUnlessDefault, Is("18")),
    opt("cloud-index-prefetch-buffer", &["CIPB"], Value, RejectedUnlessDefault, Is("-1")),
    opt("cloud-prefetch-buffer", &["CPB"], Value, RejectedUnlessDefault, Is("40")),
    opt("contamination-fraction-to-filter", &["contamination"], Value, RejectedUnlessDefault, Is("0.0")),
    opt("create-output-bam-index", &["OBI"], Flag, RejectedUnlessDefault, Is("true")),
    opt("create-output-bam-md5", &["OBM"], Flag, RejectedUnlessDefault, Is("false")),
    opt("create-output-variant-index", &["OVI"], Flag, Implemented, Is("true")),
    opt("create-output-variant-md5", &["OVM"], Flag, RejectedUnlessDefault, Is("false")),
    opt("dbsnp", &["D"], Value, RejectedUnlessDefault, Null),
    opt("disable-bam-index-caching", &["DBIC"], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-read-filter", &["DF"], List, RejectedUnlessDefault, Null),
    opt("disable-sequence-dictionary-validation", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dont-use-dragstr-pair-hmm-scores", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dont-use-soft-clipped-bases", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dragen-mode", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dragstr-het-hom-ratio", &[], Value, RejectedUnlessDefault, Is("2")),
    opt("dragstr-params-path", &[], Value, RejectedUnlessDefault, Null),
    opt("enable-dynamic-read-disqualification-for-genotyping", &[], Flag, Mode, Is("false")),
    opt("exclude-intervals", &["XL"], List, RejectedUnlessDefault, Null),
    opt("flow-order-for-annotations", &[], List, RejectedUnlessDefault, Null),
    opt("founder-id", &[], List, RejectedUnlessDefault, Null),
    opt("gatk-config-file", &[], Value, RejectedUnlessDefault, Null),
    opt("gcs-max-retries", &["gcs-retries"], Value, RejectedUnlessDefault, Is("20")),
    opt("gcs-project-for-requester-pays", &[], Value, RejectedUnlessDefault, Is("")),
    opt("genotype-assignment-method", &["gam"], Value, RejectedUnlessDefault, Is("USE_PLS_TO_ASSIGN")),
    opt("graph-output", &["graph"], Value, RejectedUnlessDefault, Null),
    opt("help", &["h"], Flag, Implemented, Is("false")),
    opt("heterozygosity", &[], Value, RejectedUnlessDefault, Is("0.001")),
    opt("heterozygosity-stdev", &[], Value, RejectedUnlessDefault, Is("0.01")),
    opt("indel-heterozygosity", &[], Value, RejectedUnlessDefault, Is("1.25E-4")),
    opt("interval-exclusion-padding", &["ixp"], Value, RejectedUnlessDefault, Is("0")),
    opt("interval-merging-rule", &["imr"], Value, RejectedUnlessDefault, Is("ALL")),
    opt("interval-padding", &["ip"], Value, RejectedUnlessDefault, Is("0")),
    opt("interval-set-rule", &["isr"], Value, RejectedUnlessDefault, Is("UNION")),
    opt("intervals", &["L"], List, Implemented, Null),
    opt("inverted-read-filter", &["XRF"], List, RejectedUnlessDefault, Null),
    opt("lenient", &["LE"], Flag, RejectedUnlessDefault, Is("false")),
    opt("max-assembly-region-size", &[], Value, RejectedUnlessDefault, Is("300")),
    opt("max-reads-per-alignment-start", &[], Value, RejectedUnlessDefault, Is("50")),
    opt("max-variants-per-shard", &[], Value, RejectedUnlessDefault, Is("0")),
    opt("min-assembly-region-size", &[], Value, RejectedUnlessDefault, Is("50")),
    opt("min-base-quality-score", &["mbq"], Value, Mode, Is("10")),
    // Only the native (GKL) PairHMM reads these two (spec "What wgsextract-cli passes"); rgatk
    // computes GATK's Java PairHMM, which the oracle runs too.
    opt("native-pair-hmm-threads", &[], Value, NoEffect, Is("4")),
    opt("native-pair-hmm-use-double-precision", &[], Flag, NoEffect, Is("false")),
    opt("num-reference-samples-if-no-call", &[], Value, RejectedUnlessDefault, Is("0")),
    // GATK reads it only when it writes a CRAM (`-bamout`), and checks the value only then.
    opt("output-cram-version", &[], Value, NoEffect, Is("3.1")),
    opt("output-mode", &[], Value, RejectedUnlessDefault, Is("EMIT_VARIANTS_ONLY")),
    opt("pedigree", &["ped"], Value, RejectedUnlessDefault, Null),
    opt("ploidy-regions", &[], Value, RejectedUnlessDefault, Null),
    opt("population-callset", &["population"], Value, RejectedUnlessDefault, Null),
    opt("QUIET", &[], Flag, NoEffect, Is("false")),
    opt("read-filter", &["RF"], List, RejectedUnlessDefault, Null),
    opt("read-index", &[], List, Implemented, Null),
    // htsjdk's record validation while decoding: it fails a run or logs, the records read are
    // the same. Only STRICT, LENIENT or SILENT.
    opt("read-validation-stringency", &["VS"], Value, NoEffect, Is("SILENT")),
    opt("recover-dangling-heads", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("sample-name", &["ALIAS"], Value, RejectedUnlessDefault, Null),
    opt("sample-ploidy", &["ploidy"], Value, Implemented, Is("2")),
    opt("seconds-between-progress-updates", &[], Value, NoEffect, Is("10.0")),
    opt("sequence-dictionary", &[], Value, RejectedUnlessDefault, Null),
    opt("sites-only-vcf-output", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("standard-min-confidence-threshold-for-calling", &["stand-call-conf"], Value, RejectedUnlessDefault, Is("30.0")),
    // GATK requires an existing directory with read/write access (CommandLineProgram
    // instanceMainPostParseArgs); rgatk writes nothing there.
    opt("tmp-dir", &[], Value, NoEffect, Null),
    opt("use-jdk-deflater", &["jdk-deflater"], Flag, NoEffect, Is("false")),
    opt("use-jdk-inflater", &["jdk-inflater"], Flag, NoEffect, Is("false")),
    opt("use-new-qual-calculator", &["new-qual"], Flag, RejectedUnlessDefault, Is("true")),
    opt("use-pdhmm", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("use-posteriors-to-calculate-qual", &["gp-qual"], Flag, RejectedUnlessDefault, Is("false")),
    opt("verbosity", &[], Value, NoEffect, Is("INFO")),
    opt("version", &[], Flag, Implemented, Is("false")),
    // Advanced arguments.
    opt("active-probability-threshold", &[], Value, RejectedUnlessDefault, Is("0.002")),
    opt("activeregion-alt-multiplier", &[], Value, RejectedUnlessDefault, Is("1.0")),
    opt("adaptive-pruning", &[], Flag, Mode, Is("false")),
    opt("adaptive-pruning-initial-error-rate", &[], Value, RejectedUnlessDefault, Is("0.001")),
    opt("all-site-pls", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("allele-informative-reads-overlap-margin", &[], Value, RejectedUnlessDefault, Is("2")),
    opt("allow-non-unique-kmers-in-ref", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("apply-bqd", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("apply-frd", &[], Flag, Mode, Is("false")),
    opt("bam-output", &["bamout"], Value, RejectedUnlessDefault, Null),
    opt("bam-writer-type", &[], Value, RejectedUnlessDefault, Is("CALLED_HAPLOTYPES")),
    opt("comparison", &["comp"], List, RejectedUnlessDefault, Null),
    opt("contamination-fraction-per-sample-file", &["contamination-file"], Value, RejectedUnlessDefault, Null),
    opt("debug-assembly", &["debug"], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-cap-base-qualities-to-map-quality", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-optimizations", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-spanning-event-genotyping", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-symmetric-hmm-normalizing", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-tool-default-annotations", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("disable-tool-default-read-filters", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("do-not-correct-overlapping-quality", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("do-not-run-physical-phasing", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dont-increase-kmer-sizes-for-cycles", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dont-use-dragstr-priors", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dragen-378-concordance-mode", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dragen-pd-pair-hmm-implementation", &["pdPpairHMM"], Value, RejectedUnlessDefault, Is("FASTEST_AVAILABLE")),
    opt("emit-ref-confidence", &["ERC"], Value, Implemented, Is("NONE")),
    opt("enable-all-annotations", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("expected-mismatch-rate-for-read-disqualification", &[], Value, RejectedUnlessDefault, Is("0.02")),
    opt("floor-blocks", &[], Flag, Implemented, Is("false")),
    opt("flow-assembly-collapse-partial-mode", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-disallow-probs-larger-than-call", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-fill-empty-bins-value", &[], Value, RejectedUnlessDefault, Is("0.001")),
    opt("flow-filter-alleles", &[], Flag, Mode, Is("false")),
    opt("flow-filter-alleles-qual-threshold", &[], Value, RejectedUnlessDefault, Is("30.0")),
    opt("flow-filter-alleles-sor-threshold", &[], Value, Mode, Is("3.0")),
    opt("flow-filter-lone-alleles", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-lump-probs", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-matrix-mods", &[], Value, RejectedUnlessDefault, Null),
    opt("flow-mode", &[], Value, Implemented, Is("NONE")),
    opt("flow-probability-scaling-factor", &[], Value, RejectedUnlessDefault, Is("10")),
    opt("flow-quantization-bins", &[], Value, RejectedUnlessDefault, Is("121")),
    opt("flow-remove-non-single-base-pair-indels", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-remove-one-zero-probs", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-report-insertion-or-deletion", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-retain-max-n-probs-base-format", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-symmetric-indel-probs", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("flow-use-t0-tag", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("force-active", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("force-call-filtered-alleles", &["genotype-filtered-alleles"], Flag, RejectedUnlessDefault, Is("false")),
    opt("gvcf-gq-bands", &["GQB"], List, Implemented, Is("[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58, 59, 60, 70, 80, 90, 99]")),
    opt("indel-size-to-eliminate-in-ref-model", &[], Value, RejectedUnlessDefault, Is("10")),
    opt("keep-boundary-flows", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("kmer-size", &[], List, RejectedUnlessDefault, Is("[10, 25]")),
    opt("likelihood-calculation-engine", &[], Value, Mode, Is("PairHMM")),
    opt("linked-de-bruijn-graph", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("mapping-quality-threshold-for-genotyping", &[], Value, Mode, Is("20")),
    opt("max-alternate-alleles", &[], Value, RejectedUnlessDefault, Is("6")),
    opt("max-effective-depth-adjustment-for-frd", &[], Value, RejectedUnlessDefault, Is("0")),
    opt("max-genotype-count", &[], Value, RejectedUnlessDefault, Is("1024")),
    opt("max-mnp-distance", &["mnp-dist"], Value, RejectedUnlessDefault, Is("0")),
    opt("max-num-haplotypes-in-population", &[], Value, RejectedUnlessDefault, Is("128")),
    opt("max-prob-propagation-distance", &[], Value, RejectedUnlessDefault, Is("50")),
    opt("native-dragen-pd-pair-avx-level", &[], Value, RejectedUnlessDefault, Is("FASTEST_AVAILABLE")),
    opt("native-dragen-pd-pair-hmm-threads", &[], Value, RejectedUnlessDefault, Is("8")),
    opt("native-dragen-pd-pair-memory-limit", &[], Value, RejectedUnlessDefault, Is("1024")),
    opt("native-dragen-pd-pair-open-mp-settings", &[], Value, RejectedUnlessDefault, Is("FASTEST_AVAILABLE")),
    opt("max-unpruned-variants", &[], Value, RejectedUnlessDefault, Is("100")),
    opt("min-dangling-branch-length", &[], Value, RejectedUnlessDefault, Is("4")),
    opt("min-pruning", &[], Value, RejectedUnlessDefault, Is("2")),
    opt("num-pruning-samples", &[], Value, RejectedUnlessDefault, Is("1")),
    opt("pair-hmm-gap-continuation-penalty", &[], Value, RejectedUnlessDefault, Is("10")),
    opt("pair-hmm-implementation", &["pairHMM"], Value, RejectedUnlessDefault, Is("FASTEST_AVAILABLE")),
    opt("pair-hmm-results-file", &[], Value, RejectedUnlessDefault, Null),
    opt("pcr-indel-model", &[], Value, RejectedUnlessDefault, Is("CONSERVATIVE")),
    opt("phred-scaled-global-read-mismapping-rate", &[], Value, RejectedUnlessDefault, Is("45")),
    opt("pileup-detection", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("pruning-lod-threshold", &[], Value, Mode, Is("2.302585092994046")),
    opt("pruning-seeding-lod-threshold", &[], Value, RejectedUnlessDefault, Is("9.210340371976184")),
    opt("recover-all-dangling-branches", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("reference-model-deletion-quality", &[], Value, RejectedUnlessDefault, Is("30")),
    opt("showHidden", &[], Flag, NoEffect, Is("false")),
    opt("smith-waterman", &[], Value, RejectedUnlessDefault, Is("FASTEST_AVAILABLE")),
    opt("smith-waterman-dangling-end-gap-extend-penalty", &[], Value, RejectedUnlessDefault, Is("-6")),
    opt("smith-waterman-dangling-end-gap-open-penalty", &[], Value, RejectedUnlessDefault, Is("-110")),
    opt("smith-waterman-dangling-end-match-value", &[], Value, RejectedUnlessDefault, Is("25")),
    opt("smith-waterman-dangling-end-mismatch-penalty", &[], Value, RejectedUnlessDefault, Is("-50")),
    opt("smith-waterman-haplotype-to-reference-gap-extend-penalty", &[], Value, RejectedUnlessDefault, Is("-11")),
    opt("smith-waterman-haplotype-to-reference-gap-open-penalty", &[], Value, RejectedUnlessDefault, Is("-260")),
    opt("smith-waterman-haplotype-to-reference-match-value", &[], Value, RejectedUnlessDefault, Is("200")),
    opt("smith-waterman-haplotype-to-reference-mismatch-penalty", &[], Value, RejectedUnlessDefault, Is("-150")),
    opt("smith-waterman-read-to-haplotype-gap-extend-penalty", &[], Value, RejectedUnlessDefault, Is("-5")),
    opt("smith-waterman-read-to-haplotype-gap-open-penalty", &[], Value, RejectedUnlessDefault, Is("-30")),
    opt("smith-waterman-read-to-haplotype-match-value", &[], Value, RejectedUnlessDefault, Is("10")),
    opt("smith-waterman-read-to-haplotype-mismatch-penalty", &[], Value, RejectedUnlessDefault, Is("-15")),
    opt("soft-clip-low-quality-ends", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("transform-dragen-mapping-quality", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("use-filtered-reads-for-annotations", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("use-pdhmm-overlap-optimization", &[], Flag, RejectedUnlessDefault, Is("false")),
    // Conditional arguments: the read filters' and annotations' (HC_PLUGIN_ARGUMENTS).
    opt("dirichlet-keep-prior-in-count", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("dirichlet-prior-pseudo-count", &[], Value, RejectedUnlessDefault, Is("1.0")),
    opt("pseudo-count-weight-decay-rate", &[], Value, RejectedUnlessDefault, Is("1.0")),
    opt("assembly-complexity-reference-mode", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("denovo-depth-threshold", &[], Value, RejectedUnlessDefault, Is("0")),
    opt("denovo-parent-gq-threshold", &[], Value, RejectedUnlessDefault, Is("20")),
    opt("allow-old-rms-mapping-quality-annotation-data", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("ambig-filter-bases", &[], Value, RejectedUnlessDefault, Null),
    opt("ambig-filter-frac", &[], Value, RejectedUnlessDefault, Is("0.05")),
    opt("max-clipped-bases", &[], Value, RejectedUnlessDefault, Is("1000")),
    opt("read-filter-max-hmer", &[], Value, RejectedUnlessDefault, Is("12")),
    opt("max-fragment-length", &[], Value, RejectedUnlessDefault, Is("1000000")),
    opt("min-fragment-length", &[], Value, RejectedUnlessDefault, Is("0")),
    opt("keep-intervals", &[], List, RejectedUnlessDefault, Null),
    opt("read-filter-expression", &[], List, RejectedUnlessDefault, Null),
    opt("library", &[], List, RejectedUnlessDefault, Null),
    opt("maximum-mapping-quality", &[], Value, RejectedUnlessDefault, Null),
    opt("minimum-mapping-quality", &[], Value, Mode, Is("20")),
    opt("mate-too-distant-length", &[], Value, RejectedUnlessDefault, Is("1000")),
    opt("dont-require-soft-clips-both-ends", &[], Flag, RejectedUnlessDefault, Is("false")),
    opt("filter-too-short", &[], Value, RejectedUnlessDefault, Is("30")),
    opt("platform-filter-name", &[], List, RejectedUnlessDefault, Null),
    opt("black-listed-lanes", &[], List, RejectedUnlessDefault, Null),
    opt("read-group-black-list", &[], List, RejectedUnlessDefault, Null),
    opt("keep-read-group", &[], Value, RejectedUnlessDefault, Null),
    opt("max-read-length", &[], Value, RejectedUnlessDefault, Null),
    opt("min-read-length", &[], Value, RejectedUnlessDefault, Is("1")),
    opt("read-name", &[], List, RejectedUnlessDefault, Null),
    opt("keep-reverse-strand-only", &[], Flag, RejectedUnlessDefault, Null),
    opt("read-filter-tag", &[], Value, RejectedUnlessDefault, Null),
    opt("read-filter-tag-comp", &[], Value, RejectedUnlessDefault, Is("0.0")),
    opt("read-filter-tag-op", &[], Value, RejectedUnlessDefault, Is("EQUAL")),
    opt("sample", &[], List, RejectedUnlessDefault, Null),
    opt("max-soft-clipped-leading-trailing-ratio", &[], Value, RejectedUnlessDefault, Null),
    opt("max-soft-clipped-ratio", &[], Value, RejectedUnlessDefault, Null),
    // rgatk's own. Default: the available parallelism (`rgatk_common::threads::Threads::available`).
    opt("RGATK_THREADS", &[], Value, Rgatk, Null),
];

/// `--flow-mode ADVANCED`: the options it sets and their values, in GATK's order
/// (`HaplotypeCallerArgumentCollection.FlowMode`: ADVANCED's pairs, then its parent STANDARD's,
/// gatk/.../haplotypecaller/HaplotypeCallerArgumentCollection.java:341-360). Doubles are spelled
/// with a decimal point, so `cli_compat::same_value` compares them as doubles. `hc_cmd` resolves
/// the visible ones into `rgatk_hc::flow::FlowConfig`.
pub const HC_MODES: &[ModeSpec] = &[ModeSpec {
    option: "flow-mode",
    value: "ADVANCED",
    sets: &[
        ("adaptive-pruning", "true"),
        ("pruning-lod-threshold", "3.0"),
        (
            "enable-dynamic-read-disqualification-for-genotyping",
            "true",
        ),
        ("dynamic-read-disqualification-threshold", "10.0"),
        ("apply-frd", "true"),
        ("minimum-mapping-quality", "1"),
        ("mapping-quality-threshold-for-genotyping", "1"),
        ("min-base-quality-score", "0"),
        ("flow-filter-alleles", "true"),
        ("flow-filter-alleles-sor-threshold", "3.0"),
        ("flow-assembly-collapse-hmer-size", "-1"),
        ("override-fragment-softclip-check", "true"),
        ("flow-likelihood-parallel-threads", "2"),
        ("flow-likelihood-optimized-comp", "true"),
        ("likelihood-calculation-engine", "FlowBased"),
    ],
}];

/// The options `--flow-mode ADVANCED` sets that `--help` does not list (`@Hidden`), with GATK's
/// defaults. Barclay accepts them like any other.
pub const HC_HIDDEN_OPTIONS: &[OptionSpec] = &[
    // LikelihoodEngineArgumentCollection.java:122-124
    // (PairHMMLikelihoodCalculationEngine.DEFAULT_DYNAMIC_DISQUALIFICATION_SCALE_FACTOR).
    opt(
        "dynamic-read-disqualification-threshold",
        &[],
        Value,
        HiddenMode,
        Is("1.0"),
    ),
    // AssemblyBasedCallerArgumentCollection.java:336-339.
    opt(
        "flow-assembly-collapse-hmer-size",
        &[],
        Value,
        HiddenMode,
        Is("0"),
    ),
    // AssemblyBasedCallerArgumentCollection.java:153-155.
    opt(
        "override-fragment-softclip-check",
        &[],
        Flag,
        HiddenMode,
        Is("false"),
    ),
    // FlowBasedAlignmentArgumentCollection.java:18-20.
    opt(
        "flow-likelihood-parallel-threads",
        &[],
        Value,
        HiddenMode,
        Is("0"),
    ),
    // FlowBasedAlignmentArgumentCollection.java:22-26.
    opt(
        "flow-likelihood-optimized-comp",
        &[],
        Flag,
        HiddenMode,
        Is("false"),
    ),
];

/// The table `rgatk HaplotypeCaller` parses with: [`HC_OPTIONS`], then [`HC_HIDDEN_OPTIONS`].
pub fn hc_table() -> &'static [OptionSpec] {
    static TABLE: LazyLock<Vec<OptionSpec>> =
        LazyLock::new(|| [HC_OPTIONS, HC_HIDDEN_OPTIONS].concat());
    &TABLE
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli_compat::Invocation;

    const HELP: &str = include_str!("../../../tests/fixtures/cli/hc-help.txt");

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

    /// Long and short names of tests/fixtures/cli/hc-help.txt (`--long,-short <Type>` lines) equal
    /// HC_OPTIONS minus the rgatk extensions; each option's kind (Boolean → Flag, "may be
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
        let mut from_table: Vec<(String, Vec<String>)> = HC_OPTIONS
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
        assert_eq!(from_help.len(), 216);
        assert_eq!(from_help, from_table);
        let blocks = help_blocks();
        for o in HC_OPTIONS.iter().filter(|o| o.class != Rgatk) {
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
        for o in HC_OPTIONS.iter().filter(|o| o.class == Rgatk) {
            assert!(o.long.starts_with("RGATK_"), "{}", o.long);
        }
    }

    /// The classes the spec gives (plan 5 Task 6).
    #[test]
    fn classes_follow_the_spec() {
        let class = |long: &str| HC_OPTIONS.iter().find(|o| o.long == long).unwrap().class;
        let mut implemented: Vec<&str> = HC_OPTIONS
            .iter()
            .filter(|o| o.class == Implemented && !o.is_barclay_special())
            .map(|o| o.long)
            .collect();
        implemented.sort_unstable();
        assert_eq!(
            implemented,
            [
                "add-output-vcf-command-line",
                "annotations-to-exclude",
                "create-output-variant-index",
                "emit-ref-confidence",
                "floor-blocks",
                "flow-mode",
                "gvcf-gq-bands",
                "input",
                "intervals",
                "output",
                "read-index",
                "reference",
                "sample-ploidy",
            ]
        );
        for long in [
            "tmp-dir",
            "native-pair-hmm-threads",
            "native-pair-hmm-use-double-precision",
            "verbosity",
            "QUIET",
            "use-jdk-deflater",
            "use-jdk-inflater",
            "read-validation-stringency",
            "seconds-between-progress-updates",
            "output-cram-version",
            "showHidden",
        ] {
            assert_eq!(class(long), NoEffect, "{long}");
        }
        assert_eq!(
            HC_OPTIONS.iter().filter(|o| o.class == NoEffect).count(),
            11
        );
        assert_eq!(class("RGATK_THREADS"), Rgatk);
        for long in [
            "indel-size-to-eliminate-in-ref-model",
            "reference-model-deletion-quality",
            "bam-output",
            "dbsnp",
            "alleles",
            "max-reads-per-alignment-start",
            "annotation",
            "smith-waterman-dangling-end-gap-open-penalty",
        ] {
            assert_eq!(class(long), RejectedUnlessDefault, "{long}");
        }
        assert_eq!(class("min-base-quality-score"), Mode);
        for (a, b) in HC_MUTEX {
            assert_eq!(class(a), RejectedUnlessDefault, "{a}");
            assert_eq!(class(b), RejectedUnlessDefault, "{b}");
        }
        for long in HC_NO_FILE_EXPANSION {
            assert_eq!(
                HC_OPTIONS.iter().find(|o| o.long == *long).unwrap().kind,
                List
            );
        }
    }

    /// Every "Conditional Arguments" option is in HC_PLUGIN_ARGUMENTS with the plugin the help
    /// names; HC_DEFAULT_PLUGINS are the help's `--disable-read-filter` and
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
        let table: Vec<(String, String)> = HC_PLUGIN_ARGUMENTS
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
        assert_eq!(defaults, HC_DEFAULT_PLUGINS);
    }

    /// The mode table of the flow-mode design: `--flow-mode ADVANCED` sets 15 options; the ten
    /// the help lists are `Mode`, the five it does not are `HiddenMode` with GATK's defaults.
    #[test]
    fn flow_mode_table_follows_the_spec() {
        let table = hc_table();
        assert_eq!(table.len(), HC_OPTIONS.len() + HC_HIDDEN_OPTIONS.len());
        let spec = |long: &str| table.iter().find(|o| o.long == long).unwrap();
        assert_eq!(spec("flow-mode").class, Implemented);
        assert_eq!(HC_MODES.len(), 1);
        let m = &HC_MODES[0];
        assert_eq!((m.option, m.value), ("flow-mode", "ADVANCED"));
        let expected: [(&str, OptionKind, &str, &str, OptionClass); 15] = [
            ("adaptive-pruning", Flag, "false", "true", Mode),
            (
                "pruning-lod-threshold",
                Value,
                "2.302585092994046",
                "3.0",
                Mode,
            ),
            (
                "enable-dynamic-read-disqualification-for-genotyping",
                Flag,
                "false",
                "true",
                Mode,
            ),
            (
                "dynamic-read-disqualification-threshold",
                Value,
                "1.0",
                "10.0",
                HiddenMode,
            ),
            ("apply-frd", Flag, "false", "true", Mode),
            ("minimum-mapping-quality", Value, "20", "1", Mode),
            (
                "mapping-quality-threshold-for-genotyping",
                Value,
                "20",
                "1",
                Mode,
            ),
            ("min-base-quality-score", Value, "10", "0", Mode),
            ("flow-filter-alleles", Flag, "false", "true", Mode),
            (
                "flow-filter-alleles-sor-threshold",
                Value,
                "3.0",
                "3.0",
                Mode,
            ),
            (
                "flow-assembly-collapse-hmer-size",
                Value,
                "0",
                "-1",
                HiddenMode,
            ),
            (
                "override-fragment-softclip-check",
                Flag,
                "false",
                "true",
                HiddenMode,
            ),
            (
                "flow-likelihood-parallel-threads",
                Value,
                "0",
                "2",
                HiddenMode,
            ),
            (
                "flow-likelihood-optimized-comp",
                Flag,
                "false",
                "true",
                HiddenMode,
            ),
            (
                "likelihood-calculation-engine",
                Value,
                "PairHMM",
                "FlowBased",
                Mode,
            ),
        ];
        let sets: Vec<(&str, &str)> = m.sets.to_vec();
        let want: Vec<(&str, &str)> = expected.iter().map(|e| (e.0, e.3)).collect();
        assert_eq!(sets, want);
        for (long, kind, default, _, class) in expected {
            let o = spec(long);
            assert_eq!(
                (o.kind, o.default_value(Invocation::Gatk), o.class),
                (kind, Some(default), class),
                "{long}"
            );
        }
        // Every Mode / HiddenMode option is one the mode sets; hidden ones only in the hidden
        // table.
        for o in table
            .iter()
            .filter(|o| matches!(o.class, Mode | HiddenMode))
        {
            assert!(m.sets.iter().any(|(l, _)| *l == o.long), "{}", o.long);
            assert_eq!(
                o.class == HiddenMode,
                HC_HIDDEN_OPTIONS.contains(o),
                "{}",
                o.long
            );
        }
        assert_eq!(table.iter().filter(|o| o.class == Mode).count(), 10);
        assert_eq!(table.iter().filter(|o| o.class == HiddenMode).count(), 5);
    }
}
