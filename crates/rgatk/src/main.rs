//! rgatk: pure Rust port of GATK 4.6.2.0 MarkDuplicates (flow mode).
//!
//! Run as `rgatk MarkDuplicates …`, or under the name `gatk` or `picard` (a symlink or copy) with
//! that tool's command line unchanged (`cli_compat`).
mod markdup_cmd;

use std::ffi::OsString;
use std::process::ExitCode;

use clap::{CommandFactory, Parser, Subcommand};

use rgatk::cli_compat::{self, CliError, Invocation};
use rgatk::markdup_options;

#[derive(Parser, Debug)]
#[command(
    name = "rgatk",
    version,
    about = "Pure Rust port of GATK 4.6.2.0 MarkDuplicates (flow mode)",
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
    MarkDuplicates(markdup_cmd::MarkDuplicatesArgs),
}

/// The tools rgatk implements.
const TOOLS: &[&str] = &["MarkDuplicates"];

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
    if !TOOLS.contains(&call.tool.as_str()) {
        let name = match call.invocation {
            Invocation::Rgatk => "rgatk",
            Invocation::Gatk => "gatk",
            Invocation::Picard => "picard",
        };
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
    let pairs = match cli_compat::normalize(&call.args, markdup_options::MARKDUP_OPTIONS) {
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
    let pairs = cli_compat::check_mutex(&pairs, markdup_options::MARKDUP_MUTEX).and_then(|()| {
        cli_compat::reject_non_defaults(
            &pairs,
            markdup_options::MARKDUP_OPTIONS,
            call.invocation,
            &call.tool,
        )
    });
    let pairs = match pairs {
        Ok(p) => p,
        Err(CliError::Usage(m)) => return usage_error(&prefix, &m),
        Err(e) => unreachable!("{e:?}"),
    };
    // The command line recorded in `@PG CL` and the metrics header: argv as given, without the
    // thread count, so the output is the same at any thread count (README "Threads").
    let omitted: Vec<usize> = cli_compat::option_tokens(
        &call.args,
        markdup_options::MARKDUP_OPTIONS,
        "RGATK_THREADS",
    )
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
        Err(e) => {
            let _ = e.print();
            return ExitCode::from(2);
        }
    };
    match cli.command {
        Command::MarkDuplicates(args) => markdup_cmd::main(args, command_line),
    }
}
