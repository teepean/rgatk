use std::path::Path;
use std::process::ExitCode;

fn run() -> anyhow::Result<ExitCode> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 3 {
        eprintln!("usage: metricsdiff EXPECTED ACTUAL");
        return Ok(ExitCode::from(2));
    }
    let d = rgatk_compare::diff_metrics(Path::new(&args[1]), Path::new(&args[2]))?;
    for l in &d {
        println!("{l}");
    }
    Ok(if d.is_empty() {
        ExitCode::SUCCESS
    } else {
        ExitCode::FAILURE
    })
}

fn main() -> ExitCode {
    run().unwrap_or_else(|e| {
        eprintln!("error: {e:#}");
        ExitCode::from(2)
    })
}
