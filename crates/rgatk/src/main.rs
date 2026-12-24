//! rgatk: pure Rust port of GATK 4.7.0.0 MarkDuplicates (flow mode), HaplotypeCaller (normal
//! mode, and `--flow-mode ADVANCED` for Ultima reads) and GenotypeGVCFs (single-sample gVCFs).
//!
//! Run as `rgatk <Tool> …`, or under the name `gatk` or `picard` (a symlink or copy) with that
//! tool's command line unchanged (`cli_compat`). Picard has no HaplotypeCaller or GenotypeGVCFs.
mod ggvcf_cmd;
mod hc_cmd;
mod markdup_cmd;
mod signals;

use std::ffi::OsString;
use std::process::ExitCode;

use clap::{CommandFactory, Parser, Subcommand};

use rgatk::cli_compat::{self, CliError, Invocation, ModeSpec, OptionSpec, OptionsGiven};
use rgatk::{ggvcf_options, hc_options, markdup_options};

#[derive(Parser, Debug)]
#[command(
    name = "rgatk",
    version,
    about = "Pure Rust port of GATK 4.7.0.0 MarkDuplicates (flow mode), HaplotypeCaller \
             (normal mode and --flow-mode ADVANCED) and GenotypeGVCFs (single-sample gVCFs)",
    after_help = "Also runs as `gatk` or `picard` (symlink or copy), accepting GATK's \
                  `--NAME value` / `-SHORT value` syntax, Picard's `NAME=value` syntax and \
                  `--arguments_file`."
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand, Debug)]
enum Command {
    #[command(name = "MarkDuplicates")]
    MarkDuplicates(Box<markdup_cmd::MarkDuplicatesArgs>),
    #[command(name = "HaplotypeCaller")]
    HaplotypeCaller(Box<hc_cmd::HaplotypeCallerArgs>),
    #[command(name = "GenotypeGVCFs")]
    GenotypeGVCFs(Box<ggvcf_cmd::GenotypeGvcfsArgs>),
}

/// The tools rgatk implements.
const TOOLS: &[&str] = &["MarkDuplicates", "HaplotypeCaller", "GenotypeGVCFs"];

/// HaplotypeCaller and GenotypeGVCFs are GATK tools, not Picard ones.
const NOT_IN_PICARD: &[&str] = &["HaplotypeCaller", "GenotypeGVCFs"];

/// One tool's command-line rules.
struct ToolRules {
    table: &'static [OptionSpec],
    mutex: &'static [(&'static str, &'static str)],
    /// The tool's modes (`cli_compat::reject_non_defaults`).
    modes: &'static [ModeSpec],
    /// A GATK tool: Barclay syntax only, the plugin-argument check, these lists unexpanded.
    gatk: Option<GatkToolRules>,
}

struct GatkToolRules {
    no_file_expansion: &'static [&'static str],
    plugin_arguments: &'static [(&'static str, &'static str)],
    default_plugins: &'static [&'static str],
}

fn tool_rules(tool: &str) -> ToolRules {
    match tool {
        "HaplotypeCaller" => ToolRules {
            table: hc_options::hc_table(),
            mutex: hc_options::HC_MUTEX,
            modes: hc_options::HC_MODES,
            gatk: Some(GatkToolRules {
                no_file_expansion: hc_options::HC_NO_FILE_EXPANSION,
                plugin_arguments: hc_options::HC_PLUGIN_ARGUMENTS,
                default_plugins: hc_options::HC_DEFAULT_PLUGINS,
            }),
        },
        "GenotypeGVCFs" => ToolRules {
            table: ggvcf_options::GGVCF_OPTIONS,
            mutex: ggvcf_options::GGVCF_MUTEX,
            modes: &[],
            gatk: Some(GatkToolRules {
                no_file_expansion: ggvcf_options::GGVCF_NO_FILE_EXPANSION,
                plugin_arguments: ggvcf_options::GGVCF_PLUGIN_ARGUMENTS,
                default_plugins: ggvcf_options::GGVCF_DEFAULT_PLUGINS,
            }),
        },
        _ => ToolRules {
            table: markdup_options::MARKDUP_OPTIONS,
            mutex: markdup_options::MARKDUP_MUTEX,
            modes: &[],
            gatk: None,
        },
    }
}

fn usage_error(prefix: &str, msg: &str) -> ExitCode {
    eprintln!("{prefix}: error: {msg}");
    ExitCode::from(2)
}

fn print_version() -> ExitCode {
    println!("rgatk {}", env!("CARGO_PKG_VERSION"));
    ExitCode::SUCCESS
}

/// A command line parsed for its tool.
struct Parsed {
    cli: Cli,
    /// The command line recorded in `@PG CL` and the metrics header (MarkDuplicates) or in
    /// `##GATKCommandLine` (HaplotypeCaller).
    command_line: String,
    /// The options given (GATK tools; empty for Picard's).
    options_given: OptionsGiven,
}

/// Why parsing stopped short of a [`Parsed`].
#[derive(Debug)]
enum Stop {
    /// `--help` for rgatk itself, or for `tool`.
    Help {
        tool: Option<String>,
    },
    Version,
    /// A usage error (exit 2), `prefix: error: message`.
    Usage {
        prefix: String,
        message: String,
    },
    /// A Picard tool's clap error, printed as clap prints it (exit 2).
    Clap(clap::Error),
}

impl Stop {
    /// Prints the help, version or error: the exit status.
    fn report(self) -> ExitCode {
        match self {
            Stop::Help { tool: None } => {
                let _ = Cli::command().print_long_help();
                ExitCode::SUCCESS
            }
            Stop::Help { tool: Some(tool) } => {
                let mut cmd = Cli::command();
                cmd.build();
                let _ = cmd
                    .find_subcommand_mut(&tool)
                    .expect("every tool is a subcommand")
                    .print_long_help();
                ExitCode::SUCCESS
            }
            Stop::Version => print_version(),
            Stop::Usage { prefix, message } => usage_error(&prefix, &message),
            Stop::Clap(e) => {
                let _ = e.print();
                ExitCode::from(2)
            }
        }
    }
}

/// `main`'s parsing steps, from `argv` (argv\[0\] included) to the tool's clap arguments.
fn try_parse_call(argv: &[OsString]) -> Result<Parsed, Stop> {
    let usage = |prefix: &str, message: String| Stop::Usage {
        prefix: prefix.to_string(),
        message,
    };
    let call = match cli_compat::split_tool(argv.to_vec()) {
        Ok(c) => c,
        Err(CliError::Help) => return Err(Stop::Help { tool: None }),
        Err(CliError::Version) => return Err(Stop::Version),
        Err(CliError::Usage(m)) => return Err(usage("rgatk", m)),
    };
    let name = match call.invocation {
        Invocation::Rgatk => "rgatk",
        Invocation::Gatk => "gatk",
        Invocation::Picard => "picard",
    };
    if call.invocation == Invocation::Picard && NOT_IN_PICARD.contains(&call.tool.as_str()) {
        return Err(usage(
            "rgatk",
            format!(
                "`picard {}` is not supported: Picard has no {}; run it as `gatk {}` or `rgatk {}`",
                call.tool, call.tool, call.tool, call.tool
            ),
        ));
    }
    if !TOOLS.contains(&call.tool.as_str()) {
        return Err(usage(
            "rgatk",
            format!(
                "`{name} {}` is not supported: rgatk implements only {}",
                call.tool,
                TOOLS.join(", ")
            ),
        ));
    }
    let prefix = format!("rgatk {}", call.tool);
    let rules = tool_rules(&call.tool);
    // GATK tools: the options given come from the same single pass over the arguments (an
    // arguments file may be readable only once: a FIFO, process substitution).
    let normalized = match &rules.gatk {
        Some(g) => cli_compat::normalize_gatk_tool(
            &call.args,
            rules.table,
            &call.tool,
            g.no_file_expansion,
        )
        .map(|a| (a.pairs, a.options_given)),
        None => {
            cli_compat::normalize(&call.args, rules.table).map(|p| (p, OptionsGiven::default()))
        }
    };
    let (pairs, options_given) = match normalized {
        Ok(p) => p,
        Err(CliError::Help) => {
            return Err(Stop::Help {
                tool: Some(call.tool),
            })
        }
        Err(CliError::Version) => return Err(Stop::Version),
        Err(CliError::Usage(m)) => return Err(usage(&prefix, m)),
    };
    let pairs = cli_compat::check_mutex(&pairs, rules.mutex)
        .and_then(|()| match &rules.gatk {
            Some(g) => cli_compat::check_plugin_arguments(
                &pairs,
                g.plugin_arguments,
                g.default_plugins,
                &call.tool,
            ),
            None => Ok(()),
        })
        .and_then(|()| {
            cli_compat::reject_non_defaults(
                &pairs,
                rules.table,
                call.invocation,
                &call.tool,
                rules.modes,
            )
        });
    let pairs = match pairs {
        Ok(p) => p,
        Err(CliError::Usage(m)) => return Err(usage(&prefix, m)),
        Err(e) => unreachable!("{e:?}"),
    };
    // The command line recorded in `@PG CL` and the metrics header (MarkDuplicates) or in
    // `##GATKCommandLine` (HaplotypeCaller): argv as given, without the thread count, so the
    // output is the same at any thread count (README "Threads").
    let omitted: Vec<usize> = cli_compat::option_tokens(&call.args, rules.table, "RGATK_THREADS")
        .into_iter()
        .map(|i| call.positions[i])
        .collect();
    let command_line = argv
        .iter()
        .enumerate()
        .filter(|(i, _)| !omitted.contains(i))
        .map(|(_, a)| a.to_string_lossy())
        .collect::<Vec<_>>()
        .join(" ");
    // `--NAME=value`, so clap takes every value verbatim (even one starting with `-`).
    let mut clap_args: Vec<OsString> = vec!["rgatk".into(), call.tool.clone().into()];
    for p in pairs.chunks(2) {
        let mut a = p[0].clone();
        a.push("=");
        a.push(&p[1]);
        clap_args.push(a);
    }
    let cli = match Cli::try_parse_from(&clap_args) {
        Ok(cli) => cli,
        Err(e) if rules.gatk.is_some() => {
            let msg = e.to_string();
            return Err(usage(
                &prefix,
                msg.trim_start_matches("error: ").trim_end().to_string(),
            ));
        }
        Err(e) => return Err(Stop::Clap(e)),
    };
    Ok(Parsed {
        cli,
        command_line,
        options_given,
    })
}

/// [`try_parse_call`], with the help, version or error printed: the exit status.
fn parse_call(argv: &[OsString]) -> Result<Parsed, ExitCode> {
    try_parse_call(argv).map_err(Stop::report)
}

fn main() -> ExitCode {
    let argv: Vec<OsString> = std::env::args_os().collect();
    let Parsed {
        cli,
        command_line,
        options_given,
    } = match parse_call(&argv) {
        Ok(p) => p,
        Err(code) => return code,
    };
    match cli.command {
        Command::MarkDuplicates(args) => markdup_cmd::main(*args, command_line),
        // `-GQB null` alone empties the band list, which the normalised pairs cannot show; a
        // flow-mode option given at its default wins over the mode's value.
        Command::HaplotypeCaller(args) => hc_cmd::main(*args, command_line, &options_given),
        Command::GenotypeGVCFs(args) => ggvcf_cmd::main(*args, command_line),
    }
}

#[cfg(test)]
mod tests {
    use std::ffi::OsString;

    use rgatk_hc::flow::FlowConfig;
    use rgatk_hc::HcRunConfig;

    use super::{try_parse_call, Command, Stop};

    /// `rgatk HaplotypeCaller -R r.fa -I i.bam -O o.vcf <args>` through `main`'s parsing steps
    /// and `HaplotypeCallerArgs::config`: the run's configuration, or the usage message.
    fn hc_config_for(args: &[&str]) -> Result<HcRunConfig, String> {
        let mut argv: Vec<OsString> = ["rgatk", "HaplotypeCaller", "-R", "r.fa", "-I", "i.bam"]
            .iter()
            .map(OsString::from)
            .collect();
        argv.extend(["-O", "o.vcf"].iter().map(OsString::from));
        argv.extend(args.iter().map(OsString::from));
        let parsed = match try_parse_call(&argv) {
            Ok(p) => p,
            Err(Stop::Usage { message, .. }) => return Err(message),
            Err(other) => panic!("{args:?}: {other:?}"),
        };
        match parsed.cli.command {
            Command::HaplotypeCaller(a) => a.config(parsed.command_line, &parsed.options_given),
            other => panic!("{other:?}"),
        }
    }

    fn flow_of(args: &[&str]) -> Option<FlowConfig> {
        hc_config_for(args)
            .unwrap_or_else(|e| panic!("{args:?}: {e}"))
            .flow
    }

    /// GATK's `ModeArgumentUtils.setArgValues`: the mode sets only the options not given, in any
    /// spelling, alias or arguments file; a value given wins even when it is the default.
    #[test]
    fn flow_precedence_follows_gatk() {
        const ADV: FlowConfig = FlowConfig::ADVANCED;
        let fm = ["--flow-mode", "ADVANCED"];
        let with = |extra: &[&str]| {
            let mut v = fm.to_vec();
            v.extend_from_slice(extra);
            flow_of(&v)
        };
        assert_eq!(flow_of(&fm), Some(ADV));
        let mbq10 = FlowConfig {
            min_base_quality: 10,
            ..ADV
        };
        assert_eq!(with(&["-mbq", "10"]), Some(mbq10));
        assert_eq!(with(&["--min-base-quality-score", "10"]), Some(mbq10));
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("args.txt");
        std::fs::write(&file, "-mbq 10\n").unwrap();
        assert_eq!(
            with(&["--arguments_file", file.to_str().unwrap()]),
            Some(mbq10)
        );
        assert_eq!(
            with(&["--minimum-mapping-quality", "20"]),
            Some(FlowConfig {
                min_mapping_quality: 20,
                ..ADV
            })
        );
        assert_eq!(
            with(&["--mapping-quality-threshold-for-genotyping", "20"]),
            Some(FlowConfig {
                genotyping_mapping_quality: 20,
                ..ADV
            })
        );
        assert_eq!(
            with(&["--apply-frd", "false"]),
            Some(FlowConfig {
                apply_frd: false,
                ..ADV
            })
        );
        assert_eq!(
            with(&["--flow-filter-alleles", "false"]),
            Some(FlowConfig {
                filter_alleles: false,
                ..ADV
            })
        );
        assert_eq!(
            with(&["--adaptive-pruning", "false"]),
            Some(FlowConfig {
                adaptive_pruning: false,
                ..ADV
            })
        );
        assert_eq!(
            with(&["--pruning-lod-threshold", "2.302585092994046"]),
            Some(FlowConfig {
                // GATK's default, printed 2.302585092994046.
                pruning_lod_threshold: std::f64::consts::LN_10,
                ..ADV
            })
        );
        assert_eq!(
            with(&[
                "--enable-dynamic-read-disqualification-for-genotyping",
                "false"
            ]),
            Some(FlowConfig {
                dynamic_disqualification: false,
                ..ADV
            })
        );
        // The mode's own values, given: the same configuration.
        assert_eq!(
            with(&[
                "--flow-filter-alleles-sor-threshold",
                "3.0",
                "--likelihood-calculation-engine",
                "FlowBased",
                "-mbq",
                "0",
            ]),
            Some(ADV)
        );
        // The five hidden options at their ADVANCED values.
        assert_eq!(
            with(&[
                "--dynamic-read-disqualification-threshold",
                "10.0",
                "--flow-assembly-collapse-hmer-size",
                "-1",
                "--override-fragment-softclip-check",
                "true",
                "--flow-likelihood-parallel-threads",
                "2",
                "--flow-likelihood-optimized-comp",
                "true",
            ]),
            Some(ADV)
        );
        assert_eq!(flow_of(&["--flow-mode", "NONE"]), None);
        assert_eq!(flow_of(&[]), None);
    }

    /// Values the mode does not allow are usage errors naming the option.
    #[test]
    fn flow_refusals() {
        let refused = |args: &[&str], needle: &str| match hc_config_for(args) {
            Err(m) => assert!(m.contains(needle), "{args:?}: {m}"),
            Ok(c) => panic!("{args:?}: accepted, flow {:?}", c.flow),
        };
        fn fm<'a>(extra: &[&'a str]) -> Vec<&'a str> {
            let mut v = vec!["--flow-mode", "ADVANCED"];
            v.extend_from_slice(extra);
            v
        }
        refused(
            &fm(&["--flow-likelihood-parallel-threads", "4"]),
            "--flow-likelihood-parallel-threads",
        );
        refused(
            &fm(&["--flow-assembly-collapse-hmer-size", "0"]),
            "--flow-assembly-collapse-hmer-size",
        );
        refused(
            &["--override-fragment-softclip-check", "true"],
            "--override-fragment-softclip-check",
        );
        refused(&["-mbq", "0"], "--min-base-quality-score");
        refused(&fm(&["-mbq", "5"]), "--min-base-quality-score");
        refused(&["--flow-mode", "advanced"], "--flow-mode");
        refused(&["--flow-mode", "STANDARD"], "--flow-mode");
        refused(
            &fm(&["--likelihood-calculation-engine", "PairHMM"]),
            "--likelihood-calculation-engine",
        );
        refused(
            &["--likelihood-calculation-engine", "FlowBased"],
            "--likelihood-calculation-engine",
        );
    }

    /// `--flow-mode ADVANCED -ERC GVCF` with wgsextract-cli's bands: the mode and the bands; the
    /// ploidy is limited as in normal GVCF mode.
    #[test]
    fn flow_gvcf_config() {
        let wgse = [
            "--flow-mode",
            "ADVANCED",
            "-ERC",
            "GVCF",
            "-GQB",
            "10",
            "-GQB",
            "20",
            "-GQB",
            "30",
            "-GQB",
            "60",
        ];
        let c = hc_config_for(&wgse).unwrap();
        assert_eq!(c.flow, Some(FlowConfig::ADVANCED));
        assert_eq!(c.gvcf.unwrap().bands, [10, 20, 30, 60]);
        let mut p3 = wgse.to_vec();
        p3.extend(["--sample-ploidy", "3"]);
        let normal = hc_config_for(&p3[2..]).unwrap_err();
        let flow = hc_config_for(&p3).unwrap_err();
        assert!(
            flow.contains("-ERC GVCF at --sample-ploidy 1 or 2"),
            "{flow}"
        );
        assert_eq!(flow, normal);
    }

    /// Without the mode, a hidden mode option at its default changes nothing.
    #[test]
    fn hidden_defaults_without_flow() {
        let c = hc_config_for(&["--flow-likelihood-optimized-comp", "false"]).unwrap();
        assert_eq!(c.flow, None);
    }
}
