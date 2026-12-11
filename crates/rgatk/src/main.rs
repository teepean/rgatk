//! rgatk: pure Rust port of GATK 4.6.2.0 MarkDuplicates (flow mode), HaplotypeCaller (normal
//! mode) and GenotypeGVCFs (single-sample gVCFs).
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

use rgatk::cli_compat::{self, CliError, Invocation, ListsGiven, OptionSpec};
use rgatk::{ggvcf_options, hc_options, markdup_options};

#[derive(Parser, Debug)]
#[command(
    name = "rgatk",
    version,
    about = "Pure Rust port of GATK 4.6.2.0 MarkDuplicates (flow mode), HaplotypeCaller \
             (normal mode) and GenotypeGVCFs (single-sample gVCFs)",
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
            table: hc_options::HC_OPTIONS,
            mutex: hc_options::HC_MUTEX,
            gatk: Some(GatkToolRules {
                no_file_expansion: hc_options::HC_NO_FILE_EXPANSION,
                plugin_arguments: hc_options::HC_PLUGIN_ARGUMENTS,
                default_plugins: hc_options::HC_DEFAULT_PLUGINS,
            }),
        },
        "GenotypeGVCFs" => ToolRules {
            table: ggvcf_options::GGVCF_OPTIONS,
            mutex: ggvcf_options::GGVCF_MUTEX,
            gatk: Some(GatkToolRules {
                no_file_expansion: ggvcf_options::GGVCF_NO_FILE_EXPANSION,
                plugin_arguments: ggvcf_options::GGVCF_PLUGIN_ARGUMENTS,
                default_plugins: ggvcf_options::GGVCF_DEFAULT_PLUGINS,
            }),
        },
        _ => ToolRules {
            table: markdup_options::MARKDUP_OPTIONS,
            mutex: markdup_options::MARKDUP_MUTEX,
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

fn main() -> ExitCode {
    let argv: Vec<OsString> = std::env::args_os().collect();
    let call = match cli_compat::split_tool(argv.clone()) {
        Ok(c) => c,
        Err(CliError::Help) => {
            let _ = Cli::command().print_long_help();
            return ExitCode::SUCCESS;
        }
        Err(CliError::Version) => return print_version(),
        Err(CliError::Usage(m)) => return usage_error("rgatk", &m),
    };
    let name = match call.invocation {
        Invocation::Rgatk => "rgatk",
        Invocation::Gatk => "gatk",
        Invocation::Picard => "picard",
    };
    if call.invocation == Invocation::Picard && NOT_IN_PICARD.contains(&call.tool.as_str()) {
        return usage_error(
            "rgatk",
            &format!(
                "`picard {}` is not supported: Picard has no {}; run it as `gatk {}` or `rgatk {}`",
                call.tool, call.tool, call.tool, call.tool
            ),
        );
    }
    if !TOOLS.contains(&call.tool.as_str()) {
        return usage_error(
            "rgatk",
            &format!(
                "`{name} {}` is not supported: rgatk implements only {}",
                call.tool,
                TOOLS.join(", ")
            ),
        );
    }
    let prefix = format!("rgatk {}", call.tool);
    let rules = tool_rules(&call.tool);
    // GATK tools: the list options given come from the same single pass over the arguments
    // (an arguments file may be readable only once: a FIFO, process substitution).
    let normalized = match &rules.gatk {
        Some(g) => cli_compat::normalize_gatk_tool(
            &call.args,
            rules.table,
            &call.tool,
            g.no_file_expansion,
        )
        .map(|a| (a.pairs, a.lists_given)),
        None => cli_compat::normalize(&call.args, rules.table).map(|p| (p, ListsGiven::default())),
    };
    let (pairs, lists_given) = match normalized {
        Ok(p) => p,
        Err(CliError::Help) => {
            let mut cmd = Cli::command();
            cmd.build();
            let _ = cmd
                .find_subcommand_mut(&call.tool)
                .expect("every tool is a subcommand")
                .print_long_help();
            return ExitCode::SUCCESS;
        }
        Err(CliError::Version) => return print_version(),
        Err(CliError::Usage(m)) => return usage_error(&prefix, &m),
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
            cli_compat::reject_non_defaults(&pairs, rules.table, call.invocation, &call.tool)
        });
    let pairs = match pairs {
        Ok(p) => p,
        Err(CliError::Usage(m)) => return usage_error(&prefix, &m),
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
            return usage_error(&prefix, msg.trim_start_matches("error: ").trim_end());
        }
        Err(e) => {
            let _ = e.print();
            return ExitCode::from(2);
        }
    };
    match cli.command {
        Command::MarkDuplicates(args) => markdup_cmd::main(*args, command_line),
        // `-GQB null` alone empties the band list, which the normalised pairs cannot show.
        Command::HaplotypeCaller(args) => hc_cmd::main(*args, command_line, &lists_given),
        Command::GenotypeGVCFs(args) => ggvcf_cmd::main(*args, command_line),
    }
}
