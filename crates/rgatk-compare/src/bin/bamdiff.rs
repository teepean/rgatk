use std::path::Path;
use std::process::ExitCode;

fn usage() -> ExitCode {
    eprintln!("usage: bamdiff [--strict] [--bytes] EXPECTED ACTUAL");
    eprintln!("  --strict  compare aux fields as an ordered list including BAM type codes");
    eprintln!("  --bytes   compare every record's raw decompressed bytes instead of parsed fields");
    ExitCode::from(2)
}

fn run() -> anyhow::Result<ExitCode> {
    let mut strict = false;
    let mut bytes = false;
    let mut paths = Vec::new();
    for a in std::env::args().skip(1) {
        match a.as_str() {
            "--strict" => strict = true,
            "--bytes" => bytes = true,
            s if s.starts_with("--") => return Ok(usage()),
            _ => paths.push(a),
        }
    }
    if paths.len() != 2 {
        return Ok(usage());
    }
    let (e, a) = (Path::new(&paths[0]), Path::new(&paths[1]));
    if bytes {
        let d = rgatk_compare::diff_raw_records(e, a)?;
        for l in &d.diffs {
            println!("{l}");
        }
        if d.diff_count > d.diffs.len() as u64 {
            println!(
                "... {} more record diffs",
                d.diff_count - d.diffs.len() as u64
            );
        }
        println!(
            "{} records compared byte-for-byte, {} record diffs",
            d.records_compared, d.diff_count
        );
        return Ok(if d.is_empty() {
            ExitCode::SUCCESS
        } else {
            ExitCode::FAILURE
        });
    }
    let opts = rgatk_compare::BamDiffOptions {
        strict_tags: strict,
    };
    let d = rgatk_compare::diff_bams_with(e, a, &opts)?;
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
