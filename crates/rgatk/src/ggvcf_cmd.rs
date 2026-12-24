// Ported from GATK 4.6.2.0 CommandLineProgram.java (BadTempDir) and GenotypeGVCFs.java (onTraversalStart:
// the gVCF input) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE and
// NOTICE). Changes: translated to Rust by rgatk contributors, 2026.

//! `rgatk GenotypeGVCFs`: GATK's options for genotyping one single-sample HaplotypeCaller gVCF.
use std::path::PathBuf;
use std::process::ExitCode;

use clap::ArgAction;
use rgatk::gatk_args::{
    check_tmp_dir, java_double, log_level, parse_bool, parse_threads, stringency,
};
use rgatk_common::cancel::CancelFlag;
use rgatk_common::threads::Threads;
use rgatk_hc::{run_genotype_gvcfs, GgvcfRunConfig, GgvcfTuning, HcError};

use crate::signals::{install_cancel_handler, EXIT_INTERRUPTED};

const PREFIX: &str = "rgatk GenotypeGVCFs";

/// The command-line value meaning null (see `cli_compat`).
const NULL: &str = "null";

const SUPPORTS_ONLY: &str = "rgatk GenotypeGVCFs supports only";

/// Performs joint genotyping on a single-sample gVCF from HaplotypeCaller (GATK 4.7.0.0
/// GenotypeGVCFs: one sample, VCF output).
///
/// Every GATK GenotypeGVCFs option is accepted with its GATK spelling (`--name value`, short
/// names such as `-V`, `-OVI`) or from `--arguments_file`; the options below marked "no effect"
/// are checked and ignored. Every other GATK option is accepted at its default value only.
#[derive(clap::Args, Debug)]
#[command(allow_negative_numbers = true)]
pub struct GenotypeGvcfsArgs {
    /// Reference FASTA, with its .fai and .dict beside it.
    #[arg(short = 'R', long = "reference", required = true)]
    reference: PathBuf,
    /// The gVCF (one single-sample HaplotypeCaller file, BGZF with a .tbi index when it ends in
    /// .gz, .gzip, .bgz or .bgzf); a gendb:// workspace is refused.
    #[arg(short = 'V', long = "variant", required = true)]
    variant: PathBuf,
    /// Output VCF: BGZF-compressed with a .tbi index for a name ending in .gz, .gzip, .bgz or
    /// .bgzf, otherwise plain VCF (no index); .bcf is refused.
    #[arg(short = 'O', long = "output", required = true)]
    output: PathBuf,
    /// Write the .tbi of BGZF output. GATK short name -OVI.
    #[arg(long = "create-output-variant-index", action = ArgAction::Set, value_parser = parse_bool, default_value = "true")]
    create_output_variant_index: bool,
    /// Write the ##GATKCommandLine and ##source header lines.
    #[arg(long = "add-output-vcf-command-line", action = ArgAction::Set, value_parser = parse_bool, default_value = "true")]
    add_output_vcf_command_line: bool,

    // No effect on the output: checked, then ignored.
    /// No effect; must be an existing directory with read/write access, as in GATK.
    #[arg(long = "tmp-dir")]
    tmp_dir: Option<PathBuf>,
    /// No effect (ERROR, WARNING, INFO or DEBUG).
    #[arg(long = "verbosity", value_parser = log_level)]
    verbosity: Option<String>,
    /// No effect (the version of CRAM output, which this tool does not write).
    #[arg(long = "output-cram-version")]
    output_cram_version: Option<String>,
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

impl GenotypeGvcfsArgs {
    /// The run's configuration, or the usage message.
    fn config(self, command_line: String) -> Result<GgvcfRunConfig, String> {
        for (name, p) in [
            ("variant", &self.variant),
            ("reference", &self.reference),
            ("output", &self.output),
        ] {
            if p.as_os_str() == NULL {
                return Err(format!("--{name} must not be null"));
            }
        }
        // GenotypeGVCFs.onTraversalStart: a GenomicsDB workspace is read through the GenomicsDB
        // reader, which rgatk does not have.
        if self.variant.to_string_lossy().starts_with("gendb://") {
            return Err(format!(
                "{SUPPORTS_ONLY} a gVCF file as --variant, not a GenomicsDB workspace ({})",
                self.variant.display()
            ));
        }
        // GATK: CommandLineProgram.instanceMainPostParseArgs (UserException.BadTempDir).
        if let Some(dir) = &self.tmp_dir {
            check_tmp_dir(dir)?;
        }
        Ok(GgvcfRunConfig {
            reference: self.reference,
            variant: self.variant,
            output: self.output,
            create_index: self.create_output_variant_index,
            command_line,
            add_output_vcf_command_line: self.add_output_vcf_command_line,
            threads: self.rgatk_threads.unwrap_or_else(Threads::available),
            cancel: CancelFlag::new(),
            tuning: GgvcfTuning::default(),
        })
    }
}

/// Runs the subcommand: usage problems exit 2, runtime errors exit 1, an interrupted run 130.
pub fn main(args: GenotypeGvcfsArgs, command_line: String) -> ExitCode {
    let config = match args.config(command_line) {
        Ok(c) => c,
        Err(msg) => {
            eprintln!("{PREFIX}: error: {msg}");
            return ExitCode::from(2);
        }
    };
    install_cancel_handler(PREFIX, &config.cancel);
    match run_genotype_gvcfs(&config) {
        Ok(s) => {
            eprintln!(
                "{PREFIX}: wrote {} records ({} gVCF records read, {} reference blocks skipped)",
                s.records_written, s.records_read, s.blocks_skipped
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

    use rgatk::cli_compat::OptionClass;
    use rgatk::ggvcf_options::GGVCF_OPTIONS;

    /// Every option `reject_non_defaults` lets through (all but `RejectedUnlessDefault` and
    /// Barclay's special arguments) is a clap argument, and nothing else is.
    #[test]
    fn clap_arguments_follow_option_classes() {
        let cmd = crate::Cli::command();
        let sub = cmd.find_subcommand("GenotypeGVCFs").unwrap();
        let mut clap_longs: Vec<&str> = sub
            .get_arguments()
            .filter_map(|a| a.get_long())
            .filter(|l| !["help", "version"].contains(l))
            .collect();
        let mut table: Vec<&str> = GGVCF_OPTIONS
            .iter()
            .filter(|o| !o.is_barclay_special() && o.class != OptionClass::RejectedUnlessDefault)
            .map(|o| o.long)
            .collect();
        clap_longs.sort_unstable();
        table.sort_unstable();
        assert_eq!(clap_longs, table);
    }
}
