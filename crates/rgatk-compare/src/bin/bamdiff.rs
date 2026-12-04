use std::path::Path;
use std::process::ExitCode;

fn usage() -> ExitCode {
    eprintln!("usage: bamdiff [--strict] [--bytes] [--records-only] [-R ref.fa] EXPECTED ACTUAL");
    eprintln!("  EXPECTED and ACTUAL are BAM or CRAM files (detected by magic)");
    eprintln!(
        "  --strict        compare aux fields including type codes (in order for two files of"
    );
    eprintln!("                  one format, as a tag-sorted set when the formats differ)");
    eprintln!("  --bytes         compare every record's raw decompressed bytes (BAM only)");
    eprintln!("  --records-only  skip the header comparison");
    eprintln!("  -R ref.fa       reference FASTA, required for CRAM files");
    eprintln!("CRAM is read with two normalisations: an unmapped read without MAPQ reads as 0,");
    eprintln!("and RG is rebuilt from the read-group id and placed last. @SQ M5 is compared");
    eprintln!("only when both headers have it.");
    ExitCode::from(2)
}

fn run() -> anyhow::Result<ExitCode> {
    let mut strict = false;
    let mut bytes = false;
    let mut records_only = false;
    let mut reference: Option<std::path::PathBuf> = None;
    let mut paths = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--strict" => strict = true,
            "--bytes" => bytes = true,
            "--records-only" => records_only = true,
            "-R" => match args.next() {
                Some(r) => reference = Some(r.into()),
                None => return Ok(usage()),
            },
            s if s.starts_with('-') && s.len() > 1 => return Ok(usage()),
            _ => paths.push(a),
        }
    }
    if paths.len() != 2 {
        return Ok(usage());
    }
    let (e, a) = (Path::new(&paths[0]), Path::new(&paths[1]));
    if bytes {
        for p in [e, a] {
            if rgatk_compare::detect_format(p)? != rgatk_compare::AlignmentFormat::Bam {
                anyhow::bail!(
                    "--bytes compares BAM files only; {} is not a BAM",
                    p.display()
                );
            }
        }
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
        reference,
        records_only,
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
