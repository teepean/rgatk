use std::path::Path;
use std::process::ExitCode;

fn run() -> anyhow::Result<ExitCode> {
    let args: Vec<String> = std::env::args().collect();
    if args.len() != 3 {
        eprintln!("usage: bamdiff EXPECTED ACTUAL");
        return Ok(ExitCode::from(2));
    }
    let d = rgatk_compare::diff_bams(Path::new(&args[1]), Path::new(&args[2]))?;
    for l in &d.header_diffs {
        println!("{l}");
    }
    for l in &d.record_diffs {
        println!("{l}");
    }
    if d.record_diff_count > d.record_diffs.len() as u64 {
        println!(
            "... {} more record diffs",
            d.record_diff_count - d.record_diffs.len() as u64
        );
    }
    println!(
        "{} records compared, {} record diffs, {} header diffs",
        d.records_compared,
        d.record_diff_count,
        d.header_diffs.len()
    );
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
