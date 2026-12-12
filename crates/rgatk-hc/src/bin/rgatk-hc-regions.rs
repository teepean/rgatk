//! rgatk-hc-regions: developer tool running HaplotypeCaller's stages.
//!
//! rgatk-hc-regions -R ref.fa -I in.bam|cram [--read-index idx] [-L interval]...
//!     [--sample-ploidy N] [-O out.vcf[.gz]] [-ERC GVCF] [-GQB n]... [-AX QualByDepth]
//!     [--threads N] [--flow-mode ADVANCED]
//!     [--assembly-region-out regions.igv] [--region-reads-out regions.tsv]
//!     [--downsample-events-out events.tsv] [--debug-assembly-region-state FILE]
//!     [--haplotypes-out haplotypes.tsv] [--flow-filter-digest-out digest.tsv]
//!
//! `-O` writes HaplotypeCaller's VCF (`.gz`: BGZF with a `.tbi`) through
//! `rgatk_hc::run_haplotype_caller`: every region through `callRegion` and its records written
//! as the region is applied, the ordered stage drawing from the same random generator as the
//! downsampler, in GATK's order. `--threads N` (default 1) runs the region stage on N worker
//! threads; the output is the same. The header has no `##GATKCommandLine` line.
//! `-AX QualByDepth` (`--annotations-to-exclude`; no other value is accepted) leaves out QD and
//! its fix-up draws, as GATK's does. `-ERC GVCF` (`--emit-ref-confidence`; no other value is
//! accepted) makes `-O` HaplotypeCaller's gVCF (`HcRunConfig::gvcf`, no `--floor-blocks`), with
//! the `-GQB` (`--gvcf-gq-bands`) values as its bands, in order, or GATK's default bands without
//! any; both need `-O`, and `-GQB` needs `-ERC GVCF`.
//!
//! Without `-O`, `--threads N` above 1 runs only the front end (reader, pileups, activity, cutter
//! and region loader) on N threads, as `HaplotypeCaller` does (`rgatk_hc::chunked`), with every
//! region bypassed: no region is processed. `--downsample-events-out` and the summary line are
//! the same at any N, and with `RGATK_HC_STATS=1` the chunked reader's line is printed. N = 1 is
//! the sequential `find_regions`. It is for timing the front end.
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
//!
//! `--flow-filter-digest-out` (with `-O` and `--flow-mode ADVANCED` only, VCF or `-ERC GVCF`)
//! writes one row per active region that reaches flow mode's allele filtering,
//! `contig \t start \t end \t reads \t haplotypes \t suspicious \t filtered \t events`
//! (`rgatk_hc::call_region::FilterDigest`): FNV-1a 64 hashes of the region's finalised reads and
//! of the kept haplotypes' bases, the suspicious locations, the number of haplotypes removed and
//! the kept haplotypes' event starts. It is computed in the run's observer, before each region's
//! stage (`flow_filter_digest`, which repeats the stage's steps up to the filtering), so the
//! reads are those the run's downsampler drew; the output is unchanged. It is for comparing a
//! ploidy-1 run's filtering with a ploidy-2 run's (`scripts/gate/hc-flow-ploidy1.sh`, VCF and
//! `MODE=gvcf`).
//!
//! `--assembly-region-out`, `--region-reads-out`, `--debug-assembly-region-state`,
//! `--haplotypes-out` and `--flow-filter-digest-out` are written in region order on one thread
//! only: with `--threads` above 1 they are an error.
//!
//! `--flow-mode ADVANCED` (no other value is accepted) runs the front end as HaplotypeCaller's
//! flow mode does with none of the mode's options given (`FlowConfig::ADVANCED`): reads of
//! mapping quality 1 and above pass the filters, and `isActive` counts bases of quality 1 and
//! above. `--debug-assembly-region-state` and `--haplotypes-out` then assemble as flow mode does
//! (`assemble_region_in`: the flow finalisation, base gate 0, the adaptive pruner with prune
//! factor 0, the collapse size read from the header). GATK's flow-mode state also has the
//! blocks its allele filtering writes after the likelihoods ("found after subsetting by
//! alleles"), which this tool does not write; and its bamout holds the haplotypes left after
//! that filtering, which `--haplotypes-out` (the assembled ones) does not. With `-O` the VCF is
//! flow mode's, as `rgatk HaplotypeCaller --flow-mode ADVANCED` writes it (with the mode's flow
//! INFO lines; at `--sample-ploidy 1` rgatk's ploidy-1 note).
//!
//! With `RGATK_HC_STATS=1` and `--flow-mode ADVANCED`, an assembling run (and an `-O` run, from
//! its region stage) prints on stderr
//! `RGATK_HC_STATS flow pruner tie cut-off regions <n>`, then `RGATK_HC_STATS flow pruner tie
//! cut-off at <contig>:<start>-<end>` for each such region: where the adaptive pruner stopped at
//! its variant cap with tied chains queued, the only place GATK's assembly may differ (its order
//! there follows the JVM's identity hashes).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::process::ExitCode;

use noodles::sam;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_hc::assembly_out::AssemblyWriter;
use rgatk_hc::call_region::{flow_filter_digest, AnnotationOptions};
use rgatk_hc::chunked::{find_regions_chunked_in, FrontEnd};
use rgatk_hc::flow::{EngineMode, FlowConfig};
use rgatk_hc::gvcf::{GvcfOptions, DEFAULT_GQ_BANDS};
use rgatk_hc::par::{self, RngMode};
use rgatk_hc::region_out::{write_igv_header, write_igv_rows, write_reads_row};
use rgatk_hc::run::{report_chunks, run_haplotype_caller, run_with_observer, HcRunConfig, Tuning};
use rgatk_hc::{
    find_regions_in, parse_intervals, whole_contigs_in_reads_order_in, AssemblyRegion, HcError,
    ReadSource, ReaderHooks,
};
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

const USAGE: &str = "usage: rgatk-hc-regions -R ref.fa -I in.bam|cram [--read-index idx] \
[-L interval]... [--sample-ploidy N] [-O out.vcf[.gz]] [-ERC GVCF] [-GQB n]... \
[-AX QualByDepth] [--threads N] \
[--assembly-region-out regions.igv] \
[--region-reads-out regions.tsv] [--downsample-events-out events.tsv] \
[--debug-assembly-region-state FILE] [--haplotypes-out haplotypes.tsv] [--flow-mode ADVANCED] \
[--flow-filter-digest-out digest.tsv]\n\
without -O, --threads above 1 runs the front end alone on that many threads";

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
    /// `--flow-filter-digest-out`.
    digest_out: Option<PathBuf>,
    exclude_qd: bool,
    /// `-ERC GVCF`.
    gvcf: bool,
    /// The `-GQB` values, in order.
    gq_bands: Vec<i32>,
    threads: usize,
    /// `--flow-mode ADVANCED`.
    flow: Option<FlowConfig>,
}

fn parse_args() -> Result<Args, String> {
    let mut args = Args {
        sample_ploidy: 2,
        threads: 1,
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
            "--flow-filter-digest-out" => args.digest_out = Some(value()?.into()),
            "-O" | "--output" => args.vcf_out = Some(value()?.into()),
            "-AX" | "--annotations-to-exclude" => {
                let v = value()?;
                if v != "QualByDepth" {
                    return Err(format!("{flag}: only QualByDepth can be excluded, not {v}"));
                }
                args.exclude_qd = true;
            }
            "-ERC" | "--emit-ref-confidence" => {
                let v = value()?;
                if v != "GVCF" {
                    return Err(format!("{flag}: only GVCF is accepted, not {v}"));
                }
                args.gvcf = true;
            }
            "-GQB" | "--gvcf-gq-bands" => {
                let v = value()?;
                args.gq_bands.push(
                    v.parse()
                        .map_err(|_| format!("{flag}: not a number: {v}"))?,
                );
            }
            "--threads" => {
                let v = value()?;
                args.threads = v
                    .parse()
                    .ok()
                    .filter(|&n| n > 0)
                    .ok_or_else(|| format!("--threads: not a positive number: {v}"))?;
            }
            "--flow-mode" => {
                let v = value()?;
                if v != "ADVANCED" {
                    return Err(format!("--flow-mode: only ADVANCED is accepted, not {v}"));
                }
                args.flow = Some(FlowConfig::ADVANCED);
            }
            "-h" | "--help" => return Err(USAGE.to_string()),
            other => return Err(format!("unknown argument {other}\n{USAGE}")),
        }
    }
    if args.reference.is_none() || args.input.is_none() {
        return Err(USAGE.to_string());
    }
    if args.gvcf && args.vcf_out.is_none() {
        return Err("-ERC GVCF needs -O".to_string());
    }
    if !args.gq_bands.is_empty() && !args.gvcf {
        return Err("-GQB needs -O and -ERC GVCF".to_string());
    }
    if args.digest_out.is_some() && (args.vcf_out.is_none() || args.flow.is_none()) {
        return Err("--flow-filter-digest-out needs -O and --flow-mode ADVANCED".to_string());
    }
    let debug_outputs = args.igv_out.is_some()
        || args.reads_out.is_some()
        || args.state_out.is_some()
        || args.haplotypes_out.is_some()
        || args.digest_out.is_some();
    if debug_outputs && args.threads > 1 {
        return Err(
            "--assembly-region-out, --region-reads-out, --debug-assembly-region-state, \
--haplotypes-out and --flow-filter-digest-out need --threads 1"
                .to_string(),
        );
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
    let mode = EngineMode::of(args.flow);
    let ref_path = args.reference.clone().expect("checked");
    let input = args.input.clone().expect("checked");
    let reference = reference::open_gatk(&ref_path)?;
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
    let mut digest_out = args.digest_out.as_ref().map(create).transpose()?;
    let assemble = state_out.is_some() || haplotypes_out.is_some();
    let debug_outputs = assemble || igv.is_some() || reads_out.is_some() || digest_out.is_some();
    let mut assembler = AssemblyWriter::new(
        state_out.as_mut().map(|w| w as &mut dyn Write),
        haplotypes_out.as_mut().map(|w| w as &mut dyn Write),
    )
    .with_paths(
        args.state_out.clone().unwrap_or_default(),
        args.haplotypes_out.clone().unwrap_or_default(),
    )
    .with_mode(mode);
    // The debug outputs of one region, in region order (one thread).
    let mut observe = |region: &AssemblyRegion, header: &sam::Header| -> Result<(), HcError> {
        let name = &names[region.span.contig];
        if let Some(w) = igv.as_mut() {
            write_igv_rows(w, region, name).map_err(io_err(&args.igv_out))?;
        }
        if let Some(w) = reads_out.as_mut() {
            write_reads_row(w, region, name).map_err(io_err(&args.reads_out))?;
        }
        if assemble {
            assembler.region(region, header, name)?;
        }
        if let (Some(w), Some(cfg)) = (digest_out.as_mut(), args.flow.as_ref()) {
            if let Some(digest) =
                flow_filter_digest(region, header, &names, args.sample_ploidy, cfg)?
            {
                writeln!(w, "{}", digest.row(name)).map_err(io_err(&args.digest_out))?;
            }
        }
        Ok(())
    };
    let (regions, active, events, records) = match &args.vcf_out {
        Some(output) => {
            let config = HcRunConfig {
                reference: ref_path,
                input,
                read_index: args.read_index.clone(),
                intervals: args.intervals.clone(),
                ploidy: args.sample_ploidy,
                output: output.clone(),
                create_index: true,
                annotations: AnnotationOptions {
                    exclude_qual_by_depth: args.exclude_qd,
                    ..Default::default()
                },
                command_line: String::new(),
                add_output_vcf_command_line: true,
                threads: Threads::new(args.threads).expect("checked"),
                cancel: CancelFlag::new(),
                gvcf: args.gvcf.then(|| GvcfOptions {
                    bands: if args.gq_bands.is_empty() {
                        DEFAULT_GQ_BANDS.to_vec()
                    } else {
                        args.gq_bands.clone()
                    },
                    floor_blocks: false,
                }),
                tuning: Tuning::default(),
                flow: args.flow,
            };
            let summary = if debug_outputs {
                run_with_observer(&config, &mut observe)?
            } else {
                run_haplotype_caller(&config)?
            };
            (
                summary.regions,
                summary.active,
                summary.downsample_events,
                Some(summary.records),
            )
        }
        None => {
            let mut source = ReadSource::open(&input, args.read_index.as_deref(), &reference)?;
            let intervals = if args.intervals.is_empty() {
                whole_contigs_in_reads_order_in(&mut source, &reference, &mode)?
            } else {
                parse_intervals(&args.intervals, &reference.dictionary())?
            };
            let header = source.header().clone();
            let mut rng = JavaRandom::new(GATK_RANDOM_SEED);
            let stats = if args.threads > 1 {
                // The front end alone: every region bypassed, catch-ups included.
                let threads = Threads::new(args.threads).expect("checked");
                let tuning = Tuning::default();
                let ((stats, chunks), _, _) = par::run_ordered_with_side(
                    threads,
                    &CancelFlag::new(),
                    rng,
                    RngMode::Barrier,
                    tuning.window,
                    |rng, sink, side| {
                        find_regions_chunked_in(
                            &mut source,
                            &reference,
                            &intervals,
                            args.sample_ploidy,
                            &mode,
                            rng,
                            sink,
                            &FrontEnd {
                                side,
                                chunking: tuning.chunking,
                                mode: RngMode::Barrier,
                            },
                            &mut ReaderHooks::default(),
                        )
                    },
                    |_: &AssemblyRegion| Some(()),
                    |_, _| unreachable!("every region is bypassed"),
                    |(), _turn| Ok(()),
                )?;
                report_chunks(&chunks);
                stats
            } else {
                find_regions_in(
                    &mut source,
                    &reference,
                    &intervals,
                    args.sample_ploidy,
                    &mode,
                    &mut rng,
                    &mut |region, _| observe(&region, &header),
                )?
            };
            (stats.regions, stats.active, stats.downsample_events, None)
        }
    };
    assembler.flush()?;
    let asm = assembler.stats().clone();
    let tie_spans = assembler.pruner_tie_spans().to_vec();
    drop(assembler);
    if let Some(w) = igv.as_mut() {
        w.flush().map_err(io_err(&args.igv_out))?;
    }
    if let Some(w) = reads_out.as_mut() {
        w.flush().map_err(io_err(&args.reads_out))?;
    }
    if let Some(w) = digest_out.as_mut() {
        w.flush().map_err(io_err(&args.digest_out))?;
    }
    if let Some(path) = &args.events_out {
        let mut w = create(path)?;
        // Events carry reference-dictionary indices.
        for e in &events {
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
        "rgatk-hc-regions: {regions} regions ({active} active), {} downsampled alignment starts",
        events.len()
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
        // (an -O run prints them from its region stage)
        if mode.flow().is_some()
            && records.is_none()
            && std::env::var("RGATK_HC_STATS").is_ok_and(|v| v == "1")
        {
            eprintln!(
                "RGATK_HC_STATS flow pruner tie cut-off regions {}",
                asm.pruner_tied_at_cut_off
            );
            for span in &tie_spans {
                eprintln!("RGATK_HC_STATS flow pruner tie cut-off at {span}");
            }
        }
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
