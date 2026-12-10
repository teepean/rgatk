//! rgatk-hc-regions: developer tool running HaplotypeCaller's stages (normal mode).
//!
//! rgatk-hc-regions -R ref.fa -I in.bam|cram [--read-index idx] [-L interval]...
//!     [--sample-ploidy N] [-O out.vcf[.gz]] [-AX QualByDepth]
//!     [--assembly-region-out regions.igv] [--region-reads-out regions.tsv]
//!     [--downsample-events-out events.tsv] [--debug-assembly-region-state FILE]
//!     [--haplotypes-out haplotypes.tsv]
//!
//! `-O` writes HaplotypeCaller's VCF (`.gz`: BGZF with a `.tbi`): every region through
//! `callRegion` (`rgatk_hc::call_region`) and its records written as the region is applied, the
//! ordered stage drawing from the same random generator as the downsampler. The header has no
//! `##GATKCommandLine` line. `-AX QualByDepth` (`--annotations-to-exclude`; no other value is
//! accepted) leaves out QD and its fix-up draws, as GATK's does.
//!
//! `--assembly-region-out` is GATK's file of the same name; `--region-reads-out` has one row per
//! region with the fields of GATK's DEBUG line `Processing assembly region at <span> isActive:
//! <bool> numReads: <n>`. `--downsample-events-out` lists every alignment start at which the
//! positional downsampler drew random numbers: `contig \t start \t reads seen \t draws`.
//!
//! With `--debug-assembly-region-state` or `--haplotypes-out`, every active region with reads is
//! assembled and trimmed as HaplotypeCaller's `callRegion` does up to genotyping.
//! `--debug-assembly-region-state` is GATK's file of the same name; `--haplotypes-out` has one
//! row per haplotype record GATK writes to `-bamout` with `--bam-writer-type
//! ALL_POSSIBLE_HAPLOTYPES`: `name \t contig \t pos \t cigar \t mapq \t HC \t CR \t bases`
//! (see `rgatk_hc::assembly_out`).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use rgatk_common::reference;
use rgatk_hc::assembly_out::AssemblyWriter;
use rgatk_hc::call_region::{AnnotationOptions, VcfCaller};
use rgatk_hc::region_out::{write_igv_header, write_igv_rows, write_reads_row};
use rgatk_hc::{find_regions, parse_intervals, whole_contigs_in_reads_order, HcError, ReadSource};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

const USAGE: &str = "usage: rgatk-hc-regions -R ref.fa -I in.bam|cram [--read-index idx] \
[-L interval]... [--sample-ploidy N] [-O out.vcf[.gz]] [-AX QualByDepth] \
[--assembly-region-out regions.igv] \
[--region-reads-out regions.tsv] [--downsample-events-out events.tsv] \
[--debug-assembly-region-state FILE] [--haplotypes-out haplotypes.tsv]";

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
    state_out: Option<PathBuf>,
    haplotypes_out: Option<PathBuf>,
    vcf_out: Option<PathBuf>,
    exclude_qd: bool,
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
            "--debug-assembly-region-state" => args.state_out = Some(value()?.into()),
            "--haplotypes-out" => args.haplotypes_out = Some(value()?.into()),
            "-O" | "--output" => args.vcf_out = Some(value()?.into()),
            "-AX" | "--annotations-to-exclude" => {
                let v = value()?;
                if v != "QualByDepth" {
                    return Err(format!("{flag}: only QualByDepth can be excluded, not {v}"));
                }
                args.exclude_qd = true;
            }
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
    let mut state_out = args.state_out.as_ref().map(create).transpose()?;
    let mut haplotypes_out = args.haplotypes_out.as_ref().map(create).transpose()?;
    let assemble = state_out.is_some() || haplotypes_out.is_some();
    let mut assembler = AssemblyWriter::new(
        state_out.as_mut().map(|w| w as &mut dyn Write),
        haplotypes_out.as_mut().map(|w| w as &mut dyn Write),
    )
    .with_paths(
        args.state_out.clone().unwrap_or_default(),
        args.haplotypes_out.clone().unwrap_or_default(),
    );
    let header = source.header().clone();
    let mut vcf = match &args.vcf_out {
        Some(path) => Some(VcfCaller::create(
            path,
            &header,
            &names,
            args.sample_ploidy,
            AnnotationOptions {
                exclude_qual_by_depth: args.exclude_qd,
            },
            "",
        )?),
        None => None,
    };
    let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
    let stats = find_regions(
        &mut source,
        &reference,
        &intervals,
        args.sample_ploidy,
        &mut rng,
        &mut |region, rng| {
            let name = &names[region.span.contig];
            if let Some(w) = igv.as_mut() {
                write_igv_rows(w, &region, name).map_err(io_err(&args.igv_out))?;
            }
            if let Some(w) = reads_out.as_mut() {
                write_reads_row(w, &region, name).map_err(io_err(&args.reads_out))?;
            }
            if assemble {
                assembler.region(&region, &header, name)?;
            }
            if let Some(vcf) = vcf.as_mut() {
                vcf.region(&region, rng)?;
            }
            Ok(())
        },
    )?;
    assembler.flush()?;
    let records = vcf.map(VcfCaller::finish).transpose()?;
    let asm = assembler.stats().clone();
    drop(assembler);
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
    if let Some(n) = records {
        eprintln!("rgatk-hc-regions: {n} VCF records");
    }
    if assemble {
        eprintln!(
            "rgatk-hc-regions: assembled {} regions ({} haplotypes; {} reference only, {} escalated \
past k=25), {} without variation, {} trimmed, {} reach genotyping ({} haplotype records)",
            asm.assembled,
            asm.haplotypes,
            asm.reference_only,
            asm.escalated,
            asm.no_variation,
            asm.trimmed,
            asm.genotyped,
            asm.haplotype_records
        );
    }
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
