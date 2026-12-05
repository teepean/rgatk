//! rgatk-hc-regions: developer tool printing HaplotypeCaller's assembly regions (no calling).
//!
//! rgatk-hc-regions -R ref.fa -I in.bam|cram [--read-index idx] [-L interval]...
//!     [--sample-ploidy N] [--assembly-region-out regions.igv] [--region-reads-out regions.tsv]
//!     [--downsample-events-out events.tsv]
//!
//! `--assembly-region-out` is GATK's file of the same name; `--region-reads-out` has one row per
//! region with the fields of GATK's DEBUG line `Processing assembly region at <span> isActive:
//! <bool> numReads: <n>`. `--downsample-events-out` lists every alignment start at which the
//! positional downsampler drew random numbers: `contig \t start \t reads seen \t draws`.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use rgatk_common::reference;
use rgatk_hc::region_out::{write_igv_header, write_igv_rows, write_reads_row};
use rgatk_hc::{find_regions, parse_intervals, whole_contigs_in_reads_order, HcError, ReadSource};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

const USAGE: &str = "usage: rgatk-hc-regions -R ref.fa -I in.bam|cram [--read-index idx] \
[-L interval]... [--sample-ploidy N] [--assembly-region-out regions.igv] \
[--region-reads-out regions.tsv] [--downsample-events-out events.tsv]";

#[derive(Default)]
struct Args {
    reference: Option<PathBuf>,
    input: Option<PathBuf>,
    read_index: Option<PathBuf>,
    intervals: Vec<String>,
    sample_ploidy: usize,
    igv_out: Option<PathBuf>,
    reads_out: Option<PathBuf>,
    events_out: Option<PathBuf>,
}

fn parse_args() -> Result<Args, String> {
    let mut args = Args {
        sample_ploidy: 2,
        ..Args::default()
    };
    let mut it = std::env::args().skip(1);
    while let Some(flag) = it.next() {
        let mut value = || it.next().ok_or_else(|| format!("{flag} needs a value"));
        match flag.as_str() {
            "-R" | "--reference" => args.reference = Some(value()?.into()),
            "-I" | "--input" => args.input = Some(value()?.into()),
            "--read-index" => args.read_index = Some(value()?.into()),
            "-L" | "--intervals" => args.intervals.push(value()?),
            "--sample-ploidy" | "-ploidy" => {
                let v = value()?;
                args.sample_ploidy = v
                    .parse()
                    .map_err(|_| format!("--sample-ploidy: not a number: {v}"))?;
            }
            "--assembly-region-out" => args.igv_out = Some(value()?.into()),
            "--region-reads-out" => args.reads_out = Some(value()?.into()),
            "--downsample-events-out" => args.events_out = Some(value()?.into()),
            "-h" | "--help" => return Err(USAGE.to_string()),
            other => return Err(format!("unknown argument {other}\n{USAGE}")),
        }
    }
    if args.reference.is_none() || args.input.is_none() {
        return Err(USAGE.to_string());
    }
    Ok(args)
}

fn create(path: &PathBuf) -> Result<BufWriter<File>, HcError> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|source| HcError::Io {
            path: path.clone(),
            source,
        })
}

fn run(args: Args) -> Result<(), HcError> {
    let ref_path = args.reference.expect("checked");
    let input = args.input.expect("checked");
    let reference = reference::open(&ref_path)?;
    let mut source = ReadSource::open(&input, args.read_index.as_deref(), &reference)?;
    let intervals = if args.intervals.is_empty() {
        whole_contigs_in_reads_order(&source, &reference)?
    } else {
        parse_intervals(&args.intervals, &reference.dictionary())?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let mut igv = args.igv_out.as_ref().map(create).transpose()?;
    let mut reads_out = args.reads_out.as_ref().map(create).transpose()?;
    let io_err = |path: &Option<PathBuf>| {
        let path = path.clone().unwrap_or_default();
        move |source| HcError::Io { path, source }
    };
    if let Some(w) = igv.as_mut() {
        write_igv_header(w).map_err(io_err(&args.igv_out))?;
    }
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let stats = find_regions(
        &mut source,
        &reference,
        &intervals,
        args.sample_ploidy,
        &mut rng,
        &mut |region| {
            let name = &names[region.span.contig];
            if let Some(w) = igv.as_mut() {
                write_igv_rows(w, &region, name).map_err(io_err(&args.igv_out))?;
            }
            if let Some(w) = reads_out.as_mut() {
                write_reads_row(w, &region, name).map_err(io_err(&args.reads_out))?;
            }
            Ok(())
        },
    )?;
    if let Some(w) = igv.as_mut() {
        w.flush().map_err(io_err(&args.igv_out))?;
    }
    if let Some(w) = reads_out.as_mut() {
        w.flush().map_err(io_err(&args.reads_out))?;
    }
    if let Some(path) = &args.events_out {
        let mut w = create(path)?;
        // Events carry reference-dictionary indices.
        for e in &stats.downsample_events {
            writeln!(
                w,
                "{}\t{}\t{}\t{}",
                names[e.contig], e.start, e.reads_seen, e.draws
            )
            .map_err(io_err(&args.events_out))?;
        }
        w.flush().map_err(io_err(&args.events_out))?;
    }
    eprintln!(
        "rgatk-hc-regions: {} regions ({} active), {} downsampled alignment starts",
        stats.regions,
        stats.active,
        stats.downsample_events.len()
    );
    Ok(())
}

fn main() -> ExitCode {
    let args = match parse_args() {
        Ok(a) => a,
        Err(msg) => {
            eprintln!("{msg}");
            return ExitCode::from(2);
        }
    };
    match run(args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("rgatk-hc-regions: {e}");
            ExitCode::FAILURE
        }
    }
}
