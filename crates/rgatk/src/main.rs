//! rgatk: pure Rust port of GATK 4.6.2.0 MarkDuplicates (flow mode).
mod markdup_cmd;

use std::process::ExitCode;

use clap::error::ErrorKind;
use clap::{Parser, Subcommand};

#[derive(Parser, Debug)]
#[command(
    name = "rgatk",
    version,
    about = "Pure Rust port of GATK 4.6.2.0 MarkDuplicates (flow mode)"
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

fn main() -> ExitCode {
    let argv: Vec<std::ffi::OsString> = std::env::args_os().collect();
    let command_line = argv
        .iter()
        .map(|a| a.to_string_lossy())
        .collect::<Vec<_>>()
        .join(" ");
    let cli = match Cli::try_parse_from(&argv) {
        Ok(cli) => cli,
        Err(e) => {
            if e.kind() == ErrorKind::UnknownArgument {
                eprintln!(
                    "rgatk MarkDuplicates supports only the options listed by `rgatk MarkDuplicates --help`."
                );
            }
            let _ = e.print();
            return ExitCode::from(e.exit_code().clamp(0, 255) as u8);
        }
    };
    match cli.command {
        Command::MarkDuplicates(args) => markdup_cmd::main(args, command_line),
    }
}
