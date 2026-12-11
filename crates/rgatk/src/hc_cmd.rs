// Ported from GATK 4.6.2.0 GATKReadFilterPluginDescriptor.java, GATKAnnotationPluginDescriptor.java,
// CommandLineProgram.java (plugin argument checks, BadTempDir) and HaplotypeCallerEngine.java
// (validateAndInitializeArgs: the --floor-blocks error) (Copyright Broad Institute, Inc.; Apache
// License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk
// contributors, 2026.

//! `rgatk HaplotypeCaller`: GATK's options for germline calling in normal (VCF) mode and in
//! `-ERC GVCF` mode.
use std::path::PathBuf;
use std::process::ExitCode;

use clap::ArgAction;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::threads::Threads;
use rgatk_hc::call_region::AnnotationOptions;
use rgatk_hc::gvcf::{GvcfOptions, DEFAULT_GQ_BANDS};
use rgatk_hc::run::Tuning;
use rgatk_hc::{run_haplotype_caller, HcError, HcRunConfig};

use crate::cli_compat::ListsGiven;
use crate::signals::{install_cancel_handler, EXIT_INTERRUPTED};

const PREFIX: &str = "rgatk HaplotypeCaller";

/// The command-line value meaning null (see `cli_compat`).
const NULL: &str = "null";

/// The one annotation `-AX` may name: rgatk-hc reproduces the run without it
/// (`AnnotationOptions::exclude_qual_by_depth`).
const QUAL_BY_DEPTH: &str = "QualByDepth";

/// A boolean as `cli_compat::normalize_gatk_tool` spells it.
fn parse_bool(s: &str) -> Result<bool, String> {
    match s {
        "true" => Ok(true),
        "false" => Ok(false),
        _ => Err(format!("expected true or false, got {s:?}")),
    }
}

/// A Java `int` (`Integer.valueOf`; null is refused, as for GATK's primitive fields).
fn java_int(s: &str) -> Result<i32, String> {
    s.parse::<i32>()
        .map_err(|_| format!("expected an integer, got {s:?}"))
}

/// A Java `double` (`Double.valueOf`: surrounding whitespace, a sign, `NaN`, `Infinity`, a
/// decimal with an optional exponent and an `f`/`d` suffix; hexadecimal is not accepted here).
/// Null is refused, as for GATK's primitive fields.
fn java_double(s: &str) -> Result<f64, String> {
    let bad = || format!("expected a number, got {s:?}");
    let t = s.trim_matches(|c: char| c <= ' ');
    let unsigned = t.strip_prefix(['+', '-']).unwrap_or(t);
    match unsigned {
        "NaN" => return Ok(f64::NAN),
        "Infinity" => {
            return Ok(if t.starts_with('-') {
                f64::NEG_INFINITY
            } else {
                f64::INFINITY
            })
        }
        _ => {}
    }
    let number = t.strip_suffix(['f', 'F', 'd', 'D']).unwrap_or(t);
    if !number
        .chars()
        .all(|c| c.is_ascii_digit() || matches!(c, '.' | 'e' | 'E' | '+' | '-'))
    {
        return Err(bad());
    }
    number.parse::<f64>().map_err(|_| bad())
}

/// `--sample-ploidy`: GATK fails on a ploidy below 1 ("does not support negative ploidy" for 0).
fn parse_ploidy(s: &str) -> Result<usize, String> {
    java_int(s).and_then(|p| {
        usize::try_from(p)
            .ok()
            .filter(|&p| p >= 1)
            .ok_or_else(|| format!("expected a ploidy of 1 or more, got {s:?}"))
    })
}

/// htsjdk `Log.LogLevel`.
fn log_level(s: &str) -> Result<String, String> {
    match s {
        "ERROR" | "WARNING" | "INFO" | "DEBUG" => Ok(s.to_string()),
        _ => Err(format!("expected ERROR, WARNING, INFO or DEBUG, got {s:?}")),
    }
}

/// htsjdk `ValidationStringency` (case sensitive, as Barclay converts enums).
fn stringency(s: &str) -> Result<String, String> {
    match s {
        "STRICT" | "LENIENT" | "SILENT" => Ok(s.to_string()),
        _ => Err(format!("expected STRICT, LENIENT or SILENT, got {s:?}")),
    }
}

/// `--emit-ref-confidence`: GATK's `ReferenceConfidenceMode` values (case sensitive, as Barclay
/// converts enums); `BP_RESOLUTION` is not reproduced. True for `GVCF`.
fn parse_erc(s: &str) -> Result<bool, String> {
    match s {
        "NONE" => Ok(false),
        "GVCF" => Ok(true),
        "BP_RESOLUTION" => Err(format!(
            "{SUPPORTS_ONLY} --emit-ref-confidence NONE or GVCF, not BP_RESOLUTION"
        )),
        _ => Err(format!("expected NONE, BP_RESOLUTION or GVCF, got {s:?}")),
    }
}

/// `--RGATK_THREADS`: a positive number of threads.
fn parse_threads(s: &str) -> Result<Threads, String> {
    s.parse::<usize>()
        .ok()
        .and_then(Threads::new)
        .ok_or_else(|| format!("expected a number of threads, 1 or more, got {s:?}"))
}

/// Calls germline SNPs and indels via local re-assembly of haplotypes (GATK 4.6.2.0
/// HaplotypeCaller in normal mode: one sample, VCF or GVCF output).
///
/// Every GATK HaplotypeCaller option is accepted with its GATK spelling (`--name value`, short
/// names such as `-I`, `-ploidy`, `-AX`, `-OVI`, `-VS`) or from `--arguments_file`; options
/// marked "only <value>" are refused otherwise; the options below marked "no effect" are checked
/// and ignored. Every other GATK option is accepted at its default value only.
#[derive(clap::Args, Debug)]
#[command(allow_negative_numbers = true)]
pub struct HaplotypeCallerArgs {
    /// BAM or CRAM file of reads, coordinate sorted and indexed (exactly one; one sample).
    #[arg(short = 'I', long = "input", required = true, action = ArgAction::Append)]
    input: Vec<PathBuf>,
    /// Reference FASTA (a .fai beside it is used if present).
    #[arg(short = 'R', long = "reference", required = true)]
    reference: PathBuf,
    /// Output VCF: BGZF-compressed with a .tbi index for a name ending in .gz, .gzip, .bgz or
    /// .bgzf, otherwise plain VCF (no index); .bcf is refused.
    #[arg(short = 'O', long = "output", required = true)]
    output: PathBuf,
    /// Index of the input (one), when it is not beside it.
    #[arg(long = "read-index", action = ArgAction::Append)]
    read_index: Vec<PathBuf>,
    /// Intervals to call (repeatable): contig[:start[-end]], or a .bed, .intervals, .list or
    /// .interval_list file. Default: every contig of the reads.
    #[arg(short = 'L', long = "intervals", action = ArgAction::Append)]
    intervals: Vec<String>,
    /// Ploidy (number of chromosomes) of the sample. GATK short name -ploidy.
    #[arg(long = "sample-ploidy", value_parser = parse_ploidy, default_value = "2")]
    sample_ploidy: usize,
    /// Only QualByDepth: the run without the QD annotation. GATK short name -AX.
    #[arg(long = "annotations-to-exclude", action = ArgAction::Append)]
    annotations_to_exclude: Vec<String>,
    /// Write the .tbi of BGZF output. GATK short name -OVI.
    #[arg(long = "create-output-variant-index", action = ArgAction::Set, value_parser = parse_bool, default_value = "true")]
    create_output_variant_index: bool,
    /// Write the ##GATKCommandLine and ##source header lines.
    #[arg(long = "add-output-vcf-command-line", action = ArgAction::Set, value_parser = parse_bool, default_value = "true")]
    add_output_vcf_command_line: bool,
    /// NONE (a VCF of calls) or GVCF (calls and reference blocks banded by GQ; ploidy 1 or 2);
    /// BP_RESOLUTION is refused. GATK short name -ERC.
    #[arg(long = "emit-ref-confidence", action = ArgAction::Set, value_parser = parse_erc, default_value = "NONE")]
    emit_ref_confidence: bool,
    /// GVCF: an exclusive upper bound of a GQ band (repeatable, increasing, in [1, 100]); the
    /// values given replace the default list 1..60, 70, 80, 90, 99. GATK short name -GQB.
    #[arg(long = "gvcf-gq-bands", action = ArgAction::Append, value_parser = java_int)]
    gvcf_gq_bands: Vec<i32>,
    /// GVCF: write each block's band lower bound as its GQ (no PL or MIN_DP).
    #[arg(long = "floor-blocks", action = ArgAction::Set, value_parser = parse_bool, default_value = "false")]
    floor_blocks: bool,

    // No effect on the output: checked, then ignored.
    /// No effect; must be an existing directory with read/write access, as in GATK.
    #[arg(long = "tmp-dir")]
    tmp_dir: Option<PathBuf>,
    /// No effect (only GATK's native PairHMM reads it).
    #[arg(long = "native-pair-hmm-threads", value_parser = java_int)]
    native_pair_hmm_threads: Option<i32>,
    /// No effect (only GATK's native PairHMM reads it).
    #[arg(long = "native-pair-hmm-use-double-precision", value_parser = parse_bool)]
    native_pair_hmm_use_double_precision: Option<bool>,
    /// No effect (ERROR, WARNING, INFO or DEBUG).
    #[arg(long = "verbosity", value_parser = log_level)]
    verbosity: Option<String>,
    /// No effect.
    #[arg(long = "QUIET", value_parser = parse_bool)]
    quiet: Option<bool>,
    /// No effect. GATK short name -jdk-deflater.
    #[arg(long = "use-jdk-deflater", value_parser = parse_bool)]
    use_jdk_deflater: Option<bool>,
    /// No effect. GATK short name -jdk-inflater.
    #[arg(long = "use-jdk-inflater", value_parser = parse_bool)]
    use_jdk_inflater: Option<bool>,
    /// No effect (STRICT, LENIENT or SILENT). GATK short name -VS.
    #[arg(long = "read-validation-stringency", value_parser = stringency)]
    read_validation_stringency: Option<String>,
    /// No effect.
    #[arg(long = "seconds-between-progress-updates", value_parser = java_double)]
    seconds_between_progress_updates: Option<f64>,

    /// Worker threads besides the reading and writing ones (default: the available parallelism;
    /// 1: everything on one thread). The VCF records are the same for any count: this option is
    /// left out of the command line recorded in ##GATKCommandLine. GATK has no such option.
    #[arg(long = "RGATK_THREADS", value_parser = parse_threads)]
    rgatk_threads: Option<Threads>,
}

const SUPPORTS_ONLY: &str = "rgatk HaplotypeCaller supports only";

impl HaplotypeCallerArgs {
    /// The run's configuration, or the usage message. `lists_given`: the list options on the
    /// command line (`-GQB` even only as `null`, which leaves the list empty).
    fn config(self, command_line: String, lists_given: &ListsGiven) -> Result<HcRunConfig, String> {
        if self.input.len() != 1 {
            return Err(format!(
                "{SUPPORTS_ONLY} one --input (got {})",
                self.input.len()
            ));
        }
        if self.read_index.len() > 1 {
            return Err(format!(
                "{SUPPORTS_ONLY} one --read-index, for its one --input (got {})",
                self.read_index.len()
            ));
        }
        for (name, p) in [
            ("input", &self.input[0]),
            ("reference", &self.reference),
            ("output", &self.output),
        ] {
            if p.as_os_str() == NULL {
                return Err(format!("--{name} must not be null"));
            }
        }
        // GATK's annotation plugin refuses a name given twice
        // (GATKAnnotationPluginDescriptor.validateAndResolvePlugins).
        let mut excluded: Vec<&str> = Vec::new();
        for a in &self.annotations_to_exclude {
            if a != QUAL_BY_DEPTH {
                return Err(format!(
                    "{SUPPORTS_ONLY} --annotations-to-exclude {QUAL_BY_DEPTH} (got {a})"
                ));
            }
            if excluded.contains(&a.as_str()) {
                return Err(format!(
                    "--annotations-to-exclude: the annotation(s) are disabled more than once: {a}"
                ));
            }
            excluded.push(a);
        }
        // GATK: CommandLineProgram.instanceMainPostParseArgs (UserException.BadTempDir).
        if let Some(dir) = self.tmp_dir.as_ref().filter(|d| d.as_os_str() != NULL) {
            let usable = std::fs::metadata(dir)
                .map(|m| m.is_dir() && !m.permissions().readonly())
                .unwrap_or(false);
            if !usable {
                return Err(format!(
                    "--tmp-dir {}: must be an existing directory with read/write access",
                    dir.display()
                ));
            }
        }
        // HaplotypeCallerEngine.validateAndInitializeArgs.
        if self.floor_blocks && !self.emit_ref_confidence {
            return Err(
                "floor-blocks refers to GVCF blocks, so reference confidence mode \
                 (emit-ref-confidence) must be specified."
                    .to_string(),
            );
        }
        if self.emit_ref_confidence && !(1..=2).contains(&self.sample_ploidy) {
            return Err(format!(
                "{SUPPORTS_ONLY} -ERC GVCF at --sample-ploidy 1 or 2 (got {})",
                self.sample_ploidy
            ));
        }
        // The bands are checked by the run, before any output (GATK's makeVCFWriter). A list
        // given replaces the default, even when `null` left it empty (an error there).
        let gvcf = self.emit_ref_confidence.then(|| GvcfOptions {
            bands: if lists_given.contains("gvcf-gq-bands") {
                self.gvcf_gq_bands
            } else {
                DEFAULT_GQ_BANDS.to_vec()
            },
            floor_blocks: self.floor_blocks,
        });
        Ok(HcRunConfig {
            reference: self.reference,
            input: self.input[0].clone(),
            read_index: self.read_index.first().cloned(),
            intervals: self.intervals,
            ploidy: self.sample_ploidy,
            output: self.output,
            create_index: self.create_output_variant_index,
            annotations: AnnotationOptions {
                exclude_qual_by_depth: !excluded.is_empty(),
                ..Default::default()
            },
            command_line,
            add_output_vcf_command_line: self.add_output_vcf_command_line,
            threads: self.rgatk_threads.unwrap_or_else(Threads::available),
            cancel: CancelFlag::new(),
            gvcf,
            tuning: Tuning::default(),
        })
    }
}

/// Runs the subcommand: usage problems exit 2, runtime errors exit 1, an interrupted run 130.
/// `lists_given`: the list options on the command line, from the same pass as `args`
/// ([`crate::cli_compat::normalize_gatk_tool`]; see [`HaplotypeCallerArgs::config`]).
pub fn main(args: HaplotypeCallerArgs, command_line: String, lists_given: &ListsGiven) -> ExitCode {
    let config = match args.config(command_line, lists_given) {
        Ok(c) => c,
        Err(msg) => {
            eprintln!("{PREFIX}: error: {msg}");
            return ExitCode::from(2);
        }
    };
    install_cancel_handler(PREFIX, &config.cancel);
    match run_haplotype_caller(&config) {
        Ok(s) => {
            eprintln!(
                "{PREFIX}: wrote {} records ({} assembly regions, {} active)",
                s.records, s.regions, s.active
            );
            ExitCode::SUCCESS
        }
        Err(HcError::Interrupted) => {
            eprintln!("{PREFIX}: interrupted; temporary files removed");
            ExitCode::from(EXIT_INTERRUPTED)
        }
        // Found only once the run starts (BCF output).
        Err(e @ HcError::Usage(_)) => {
            eprintln!("{PREFIX}: error: {e}");
            ExitCode::from(2)
        }
        Err(e) => {
            eprintln!("{PREFIX}: error: {e}");
            ExitCode::from(1)
        }
    }
}

#[cfg(test)]
mod tests {
    use clap::CommandFactory;

    use super::{java_double, parse_ploidy};
    use rgatk::cli_compat::OptionClass;
    use rgatk::hc_options::HC_OPTIONS;

    /// Every option `reject_non_defaults` lets through (all but `RejectedUnlessDefault` and
    /// Barclay's special arguments) is a clap argument, and nothing else is.
    #[test]
    fn clap_arguments_follow_option_classes() {
        let cmd = crate::Cli::command();
        let hc = cmd.find_subcommand("HaplotypeCaller").unwrap();
        let mut clap_longs: Vec<&str> = hc
            .get_arguments()
            .filter_map(|a| a.get_long())
            .filter(|l| !["help", "version"].contains(l))
            .collect();
        let mut table: Vec<&str> = HC_OPTIONS
            .iter()
            .filter(|o| !o.is_barclay_special() && o.class != OptionClass::RejectedUnlessDefault)
            .map(|o| o.long)
            .collect();
        clap_longs.sort_unstable();
        table.sort_unstable();
        assert_eq!(clap_longs, table);
    }

    #[test]
    fn java_number_spellings() {
        for (s, v) in [
            ("5", 5.0),
            ("+0.5", 0.5),
            (".5", 0.5),
            ("5.", 5.0),
            ("1e3", 1000.0),
            ("2.5E-1", 0.25),
            ("10d", 10.0),
            ("1.5F", 1.5),
            (" 7 ", 7.0),
            ("-Infinity", f64::NEG_INFINITY),
        ] {
            assert_eq!(java_double(s), Ok(v), "{s}");
        }
        assert!(java_double("NaN").unwrap().is_nan());
        for s in [
            "", "inf", "nan", "infinity", "soon", "1,5", "null", "0x10", "1_000",
        ] {
            assert!(java_double(s).is_err(), "{s}");
        }
        assert_eq!(parse_ploidy("+1"), Ok(1));
        assert_eq!(parse_ploidy("3"), Ok(3));
        for s in ["0", "-1", "null", "1.0", "x"] {
            assert!(parse_ploidy(s).is_err(), "{s}");
        }
    }
}
