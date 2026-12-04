use std::path::Path;
use std::process::ExitCode;

fn run() -> anyhow::Result<ExitCode> {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    let strict = args.first().map(String::as_str) == Some("--strict");
    if strict {
        args.remove(0);
    }
    if args.len() != 2 {
        eprintln!("usage: bamdiff [--strict] EXPECTED ACTUAL");
        eprintln!("  --strict  compare aux fields as an ordered list including BAM type codes");
        return Ok(ExitCode::from(2));
    }
    let opts = rgatk_compare::BamDiffOptions {
        strict_tags: strict,
    };
    let d = rgatk_compare::diff_bams_with(Path::new(&args[0]), Path::new(&args[1]), &opts)?;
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
