// Ported from GATK 4.6.2.0 HaplotypeCaller.java, AssemblyRegionWalker.java and HaplotypeCallerEngine.java (makeVCFWriter: the GQ bands checked before any output) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! A HaplotypeCaller run in normal VCF mode or `-ERC GVCF` mode: the inputs opened,
//! `onTraversalStart`'s header, the traversal (`AssemblyRegionWalker.traverse`), every region
//! through `callRegion` and its records written as it is applied (`HaplotypeCaller.apply`), with
//! the run's one random generator (`Utils.getRandomGenerator()`, seeded `GATK_RANDOM_SEED`).
//!
//! With one thread everything runs on the calling thread, region by region as GATK does. With
//! more, the region stage runs on worker threads ([`crate::par::run_ordered`]), the reader
//! running ahead of the ordered stage within [`HcRunConfig::tuning`]'s window, and idle workers
//! help compute a heavy region's read likelihoods ([`crate::help`], split as the tuning says);
//! the records, and every draw from the generator, are the same for any thread count. BGZF output
//! is then encoded, compressed and written on threads of its own ([`crate::bgzf_pipeline`], with
//! a quarter of the threads, 1 to 4, as compressors), the same bytes; when the run fails, the
//! pipeline's error (of a record written earlier) is the one returned.
//!
//! With `--flow-mode ADVANCED` ([`HcRunConfig::flow`]) the reader, the region stage
//! ([`call_region_in`], or in GVCF mode [`call_region_gvcf_in`]) and the header
//! ([`VcfCaller::create_in`] or [`GvcfCaller::create_in`]: the flow INFO lines, and at ploidy 1
//! with allele filtering rgatk's note, also logged once as a warning) run in flow mode; with
//! `RGATK_HC_STATS=1` the run then names, in region order, the regions where the adaptive pruner
//! stopped at its cap with tied chains (`report_pruner_ties`).
//!
//! In GVCF mode ([`HcRunConfig::gvcf`]) the region stage is
//! [`crate::gvcf::region::call_region_gvcf_in`] for every region, inactive ones included (only a
//! region without reads bypasses the workers: its output is the constant no-read sites); the
//! ordered stage is the GVCF block combiner, which never draws, so the reader owns the generator
//! ([`par::RngMode::ReaderOnly`]). The ordered stage also finishes the regions whose events carry
//! a `*` allele against the run-wide upstream-deletion queue
//! ([`crate::gvcf::region::DeferredGvcfRegion`]), so the GVCF is the same for any thread count.
//!
//! With `RGATK_HC_STATS=1` in the environment a GVCF run prints, on stderr when it ends, the
//! ordered stage's busy time (the combiner and the writer, the final flush included) and its share
//! of the run's wall time (`OrderedStats`): the measure that decides whether the block combiner
//! needs moving off the ordered stage (the spec's approach B). A threaded run in either mode
//! then prints what the helpers did and how long the reader waited at downsampler draws, how
//! often the workers slept (and how many of those wake-ups found nothing to do), and how often
//! and how long the reader and the ordered stage waited for room and for results (`report_pool`).
//! The threaded reader hands the per-position work (pileups and `isActive`) to the workers in
//! chunks ([`crate::chunked`], cut and bounded as [`Tuning::chunking`] says); in VCF mode it
//! catches its region cutter up before each downsampler draw, so the draws and the QD fix-ups
//! share the generator in GATK's order. A threaded run then also prints what the chunked reader
//! did (`report_chunks`).

use std::cell::RefCell;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use noodles::sam;

use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

use crate::call_region::{
    call_region_in, region_stage_is_empty, AnnotationOptions, RegionCalls, RegionContext, VcfCaller,
};
use crate::chunked::{find_regions_chunked_in, ChunkStats, Chunking, FrontEnd};
use crate::flow::read_group::FlowOrderReadGroups;
use crate::flow::{EngineMode, FlowConfig};
use crate::gvcf::output::GvcfCaller;
use crate::gvcf::region::{call_region_gvcf_in, no_read_output, GvcfRegionOutput, MAX_GVCF_PLOIDY};
use crate::gvcf::{parse_partitions, GvcfOptions};
use crate::help::Helpers;
use crate::par::PoolStats;
use crate::read_likelihood_engine::LikelihoodSplit;
use crate::regions::{AssemblyRegion, CellRandom, ReaderHooks, RegionRunStats, RunRandom};
use crate::vcf_out::{flow_ploidy1_note_applies, FLOW_PLOIDY1_NOTE_TEXT};
use crate::{
    check_reads_only_contigs, find_regions_in, par, parse_intervals, reads::DEFAULT_SAMPLE,
    reads_order_contigs, DownsampleEvent, HcError, ReadSource,
};

/// What a HaplotypeCaller run reads, writes and how.
#[derive(Debug, Clone)]
pub struct HcRunConfig {
    /// `-R`.
    pub reference: PathBuf,
    /// `-I`.
    pub input: PathBuf,
    /// `--read-index`.
    pub read_index: Option<PathBuf>,
    /// `-L` values, in order (none: every contig of the reads header).
    pub intervals: Vec<String>,
    /// `--sample-ploidy`.
    pub ploidy: usize,
    /// `-O`: the type follows the name ([`crate::vcf_out::output_kind`]: `.gz`, `.gzip`, `.bgz`,
    /// `.bgzf` BGZF with a `.tbi`, `.bcf` an error, anything else plain VCF). Written to a
    /// temporary file beside it and moved into place when the run succeeded.
    pub output: PathBuf,
    /// `--create-output-variant-index`: the `.tbi` of BGZF output (plain VCF gets no index).
    pub create_index: bool,
    pub annotations: AnnotationOptions,
    /// The command line for the `##GATKCommandLine` header line, or empty for no such line.
    pub command_line: String,
    /// `--add-output-vcf-command-line`: false leaves out both `##GATKCommandLine` and `##source`
    /// (`GATKTool.getDefaultToolVCFHeaderLines`), whatever `command_line` is.
    pub add_output_vcf_command_line: bool,
    /// `--RGATK_THREADS`: one runs everything on the calling thread.
    pub threads: Threads,
    /// Polled between regions (`HcError::Interrupted`).
    pub cancel: CancelFlag,
    /// `-ERC GVCF` with its bands and `--floor-blocks`; `None` is `-ERC NONE` (a VCF).
    pub gvcf: Option<GvcfOptions>,
    /// How the threads share the work; no effect on the output.
    pub tuning: Tuning,
    /// `--flow-mode ADVANCED` with its resolved values; `None` is normal mode. The front end
    /// (read filters, `isActive`) follows it, on one thread and on several.
    pub flow: Option<FlowConfig>,
}

/// How a run's threads share the work. It never changes the output; tests change it to take
/// every path.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Tuning {
    /// Where a region's read likelihoods are split into units that idle workers help compute (a
    /// run on one thread never splits).
    pub split: LikelihoodSplit,
    /// How far the reader may run ahead of the ordered stage: the results waiting for it within a
    /// byte budget, and the regions not yet through it within a count ([`par::Window`]; a run on
    /// one thread has no reader of its own).
    pub window: par::Window,
    /// How the threaded reader cuts positions into chunks for the workers and how far it runs
    /// ahead of them ([`Chunking`]; a run on one thread reads sequentially).
    pub chunking: Chunking,
}

/// What a run did.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct HcRunSummary {
    /// Assembly regions traversed, and how many of them active.
    pub regions: usize,
    pub active: usize,
    /// VCF (or GVCF) records written.
    pub records: usize,
    /// Alignment starts at which the downsampler drew (`downsample_events.len()`).
    pub downsampled_starts: usize,
    /// Those starts, in order (reference contig indices).
    pub downsample_events: Vec<DownsampleEvent>,
}

/// A replacement for the region stage ([`run_with_region_stage`]).
pub type RegionStage<'a> = dyn Fn(&AssemblyRegion) -> Result<RegionCalls, HcError> + Sync + 'a;

/// A replacement for the GVCF region stage ([`run_gvcf_with_region_stage`]).
pub type GvcfRegionStage<'a> =
    dyn Fn(&AssemblyRegion) -> Result<GvcfRegionOutput, HcError> + Sync + 'a;

/// Called with every region and the reads header before the region's region stage
/// ([`run_with_observer`]).
pub type RegionObserver<'a> = dyn FnMut(&AssemblyRegion, &sam::Header) -> Result<(), HcError> + 'a;

/// HaplotypeCaller on `config`: the VCF written, on `config.threads` threads.
pub fn run_haplotype_caller(config: &HcRunConfig) -> Result<HcRunSummary, HcError> {
    run(config, Stage::Default, None)
}

/// [`run_haplotype_caller`] with `stage` in place of `call_region` for every region, inactive
/// ones included (tests: delays, injected errors and panics on the worker threads).
pub fn run_with_region_stage(
    config: &HcRunConfig,
    stage: impl Fn(&AssemblyRegion) -> Result<RegionCalls, HcError> + Sync,
) -> Result<HcRunSummary, HcError> {
    run(config, Stage::Every(&stage), None)
}

/// [`run_with_region_stage`] for the regions `call_region` works on only: a region for which
/// [`region_stage_is_empty`] holds gets the empty result without `stage`, and with threads
/// bypasses the workers, as in [`run_haplotype_caller`].
pub fn run_with_active_region_stage(
    config: &HcRunConfig,
    stage: impl Fn(&AssemblyRegion) -> Result<RegionCalls, HcError> + Sync,
) -> Result<HcRunSummary, HcError> {
    run(config, Stage::Active(&stage), None)
}

/// [`run_haplotype_caller`] in GVCF mode (`config.gvcf` must be set) with `stage` in place of
/// `call_region_gvcf` for every region, those without reads included (tests: delays on the
/// worker threads).
pub fn run_gvcf_with_region_stage(
    config: &HcRunConfig,
    stage: impl Fn(&AssemblyRegion) -> Result<GvcfRegionOutput, HcError> + Sync,
) -> Result<HcRunSummary, HcError> {
    run_gvcf_with(config, GvcfStage::Every(&stage))
}

/// [`run_gvcf_with_region_stage`] for the regions with reads only: a region without reads gets
/// its constant sites without `stage`, and with threads bypasses the workers, as in
/// [`run_haplotype_caller`].
pub fn run_gvcf_with_region_stage_for_reads(
    config: &HcRunConfig,
    stage: impl Fn(&AssemblyRegion) -> Result<GvcfRegionOutput, HcError> + Sync,
) -> Result<HcRunSummary, HcError> {
    run_gvcf_with(config, GvcfStage::WithReads(&stage))
}

fn run_gvcf_with(config: &HcRunConfig, stage: GvcfStage<'_>) -> Result<HcRunSummary, HcError> {
    let Some(gvcf) = &config.gvcf else {
        return Err(HcError::Usage(
            "a replacement GVCF region stage runs in GVCF mode only".to_owned(),
        ));
    };
    run_gvcf(config, gvcf, None, stage)
}

/// The region stage of a GVCF run.
#[derive(Clone, Copy)]
enum GvcfStage<'a> {
    /// `call_region_gvcf_in` in the run's mode, regions without reads bypassing it.
    Default,
    /// A replacement called for every region.
    Every(&'a GvcfRegionStage<'a>),
    /// A replacement called for the regions with reads.
    WithReads(&'a GvcfRegionStage<'a>),
}

/// The region stage of a run.
#[derive(Clone, Copy)]
enum Stage<'a> {
    /// `call_region`.
    Default,
    /// A replacement called for every region.
    Every(&'a RegionStage<'a>),
    /// A replacement called for the regions `region_stage_is_empty` does not hold for.
    Active(&'a RegionStage<'a>),
}

impl Stage<'_> {
    /// The known result of `region` without the stage, if any.
    fn bypass(self, region: &AssemblyRegion) -> Option<RegionCalls> {
        match self {
            Stage::Every(_) => None,
            Stage::Default | Stage::Active(_) => {
                region_stage_is_empty(region).then(RegionCalls::default)
            }
        }
    }
}

/// [`run_haplotype_caller`] on the calling thread whatever `config.threads` says, calling
/// `observer` with every region, in order, before its region stage (the developer tool's debug
/// outputs).
pub fn run_with_observer(
    config: &HcRunConfig,
    observer: &mut RegionObserver<'_>,
) -> Result<HcRunSummary, HcError> {
    run(config, Stage::Default, Some(observer))
}

fn run(
    config: &HcRunConfig,
    custom_stage: Stage<'_>,
    observer: Option<&mut RegionObserver<'_>>,
) -> Result<HcRunSummary, HcError> {
    if let Some(gvcf) = &config.gvcf {
        if !matches!(custom_stage, Stage::Default) {
            return Err(HcError::Usage(
                "a replacement region stage runs in VCF mode only".to_owned(),
            ));
        }
        return run_gvcf(config, gvcf, observer, GvcfStage::Default);
    }
    let RunInputs {
        reference,
        mut source,
        intervals,
        names,
        header,
    } = open_inputs(config)?;
    let (ploidy, options) = (config.ploidy, config.annotations);
    let mode = EngineMode::of(config.flow);
    let unthreaded = observer.is_some() || config.threads.is_single();
    let mut vcf = VcfCaller::create_in(
        &config.output,
        &header,
        &names,
        ploidy,
        options,
        config
            .add_output_vcf_command_line
            .then_some(config.command_line.as_str()),
        config.create_index,
        writer_threads(config.threads, unthreaded),
        &mode,
    )?;
    if mode
        .flow()
        .is_some_and(|cfg| flow_ploidy1_note_applies(cfg, ploidy))
    {
        eprintln!("rgatk HaplotypeCaller: warning: {FLOW_PLOIDY1_NOTE_TEXT}");
    }
    // Flow mode: the regions where the adaptive pruner stopped at its cap with tied chains, in
    // region order (RGATK_HC_STATS).
    let mut pruner_ties: Vec<(usize, i32, i32)> = Vec::new();
    let split = config.tuning.split;
    // Flow mode: the header's flow-order read groups, once per run for every region stage.
    let flow_groups = mode
        .flow()
        .map(|_| FlowOrderReadGroups::from_header(&header));
    // A replacement stage ignores the helpers.
    let stage = |region: &AssemblyRegion, helpers: &Helpers<'_>| {
        if let Some(empty) = custom_stage.bypass(region) {
            return Ok(empty);
        }
        match custom_stage {
            Stage::Every(stage) | Stage::Active(stage) => stage(region),
            Stage::Default => {
                let ctx = RegionContext {
                    helpers: *helpers,
                    split,
                    reference_names: &names,
                    flow_groups: flow_groups.as_ref(),
                };
                call_region_in(region, &header, ploidy, options, &mode, &ctx)
            }
        }
    };
    let rng = JavaRandom::new(GATK_RANDOM_SEED);
    type Threaded = (PoolStats, ChunkStats);
    let ran: Result<(RegionRunStats, Option<Threaded>), HcError> = if unthreaded {
        // The downsampler and the QD draws share the generator.
        let rng = RefCell::new(rng);
        serial(
            config,
            &mut source,
            &reference,
            &intervals,
            &header,
            &mut CellRandom(&rng),
            observer,
            &stage,
            &mut |calls| {
                pruner_ties.extend(calls.pruner_tied_at_cut_off);
                let records = vcf.emit(calls, &mut rng.borrow_mut())?;
                vcf.write(records)
            },
        )
        .map(|stats| (stats, None))
    } else {
        // The per-position work goes to the workers too, in chunks (`crate::chunked`); the
        // reader catches its cutter up before each downsampler draw (the draw rule).
        par::run_ordered_with_side(
            config.threads,
            &config.cancel,
            rng,
            par::RngMode::Barrier,
            config.tuning.window,
            |rng, sink, side| {
                find_regions_chunked_in(
                    &mut source,
                    &reference,
                    &intervals,
                    ploidy,
                    &EngineMode::of(config.flow),
                    rng,
                    sink,
                    &FrontEnd {
                        side,
                        chunking: config.tuning.chunking,
                        mode: par::RngMode::Barrier,
                    },
                    &mut ReaderHooks::default(),
                )
            },
            |region: &AssemblyRegion| custom_stage.bypass(region),
            stage,
            |calls, turn| {
                pruner_ties.extend(calls.pruner_tied_at_cut_off);
                let records = turn.draw(|rng| vcf.emit(calls, rng))?;
                vcf.write(records)
            },
        )
        .map(|((stats, chunks), _, pool)| (stats, Some((pool, chunks))))
    };
    let (stats, pool) = match ran {
        Ok(done) => done,
        // The writer pipeline's error concerns a record written before whatever ended the run.
        Err(e) => return Err(vcf.abort().unwrap_or(e)),
    };
    let records = vcf.finish()?;
    report_pool(pool.as_ref().map(|(pool, _)| pool));
    if let Some((_, chunks)) = &pool {
        report_chunks(chunks);
    }
    if mode.flow().is_some() {
        report_pruner_ties(&pruner_ties, &names);
    }
    Ok(summary(stats, records))
}

/// Under `RGATK_HC_STATS=1`, for a flow-mode run, on stderr: `RGATK_HC_STATS flow pruner tie
/// cut-off regions <n>`, then `RGATK_HC_STATS flow pruner tie cut-off at <contig>:<start>-<end>`
/// for each region where the adaptive pruner stopped at its variant cap with tied chains queued
/// (`ties`, in region order; contigs index `names`, the reference dictionary): the only regions
/// where GATK's assembly may differ (its order there follows the JVM's identity hashes).
fn report_pruner_ties(ties: &[(usize, i32, i32)], names: &[String]) {
    if !stats_wanted() {
        return;
    }
    eprintln!(
        "RGATK_HC_STATS flow pruner tie cut-off regions {}",
        ties.len()
    );
    for &(contig, start, end) in ties {
        let name = names.get(contig).map_or("?", String::as_str);
        eprintln!("RGATK_HC_STATS flow pruner tie cut-off at {name}:{start}-{end}");
    }
}

/// What a run reads: the reference, the reads, the intervals to traverse, the reference
/// dictionary's contig names and the reads header.
struct RunInputs {
    reference: reference::Reference,
    source: ReadSource,
    intervals: Vec<crate::Interval>,
    names: Vec<String>,
    header: sam::Header,
}

/// Opens `config`'s inputs, after checking that its output type is supported: the reference,
/// the reads, and the intervals (`-L`, or every contig of the reads). In GVCF mode the checks of
/// a reads contig the reference lacks ([`check_reads_only_contigs`]) are left to `run_gvcf`,
/// which runs them after the GQ bands, in GATK's order.
fn open_inputs(config: &HcRunConfig) -> Result<RunInputs, HcError> {
    crate::vcf_out::output_kind(&config.output)?;
    let reference = reference::open_gatk(&config.reference)?;
    let mut source = ReadSource::open(&config.input, config.read_index.as_deref(), &reference)?;
    if source.name_missing_sample() {
        // Flow mode reads the flow order from the read groups, and there is none to guess from.
        if config.flow.is_some() && !FlowOrderReadGroups::from_header(source.header()).has_any() {
            return Err(HcError::NoFlowOrder);
        }
        eprintln!(
            "rgatk HaplotypeCaller: warning: the reads header names no sample (no @RG line with \
             SM), so all reads are taken as one sample called \"{DEFAULT_SAMPLE}\". To name it, \
             add a read group first, then index the new file: samtools addreplacerg -r ID:1 -r \
             SM:NAME -o named.bam {}",
            config.input.display()
        );
    }
    let intervals = if config.intervals.is_empty() {
        if config.gvcf.is_none() {
            check_reads_only_contigs(&mut source, &reference, &EngineMode::of(config.flow), false)?;
        }
        reads_order_contigs(&source, &reference)
    } else {
        parse_intervals(&config.intervals, &reference.dictionary())?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    Ok(RunInputs {
        reference,
        source,
        intervals,
        names,
        header,
    })
}

/// The compressor threads of a run's BGZF writer pipeline ([`crate::bgzf_pipeline`]): none for
/// a run on the calling thread (`unthreaded`: one thread, or an observer), whose writer stays
/// there too; else a quarter of the threads, from 1 to 4. With them the run has an encoder and a
/// writer thread besides; plain VCF output never uses them.
fn writer_threads(threads: Threads, unthreaded: bool) -> usize {
    if unthreaded {
        0
    } else {
        (threads.get() / 4).clamp(1, 4)
    }
}

fn summary(stats: RegionRunStats, records: usize) -> HcRunSummary {
    HcRunSummary {
        regions: stats.regions,
        active: stats.active,
        records,
        downsampled_starts: stats.downsample_events.len(),
        downsample_events: stats.downsample_events,
    }
}

/// One thread: each region through `observer`, the region stage `stage` and the ordered stage
/// `ordered` as the traversal hands it out, `rng` being the downsampler's generator. The stage
/// gets no helpers, so no region's read likelihoods are split, whatever `config.tuning` says
/// ([`crate::read_likelihood_engine::compute_read_likelihoods_with`]).
#[allow(clippy::too_many_arguments)]
fn serial<R>(
    config: &HcRunConfig,
    source: &mut ReadSource,
    reference: &reference::Reference,
    intervals: &[crate::Interval],
    header: &sam::Header,
    rng: &mut dyn RunRandom,
    mut observer: Option<&mut RegionObserver<'_>>,
    stage: &dyn Fn(&AssemblyRegion, &Helpers<'_>) -> Result<R, HcError>,
    ordered: &mut dyn FnMut(R) -> Result<(), HcError>,
) -> Result<RegionRunStats, HcError> {
    find_regions_in(
        source,
        reference,
        intervals,
        config.ploidy,
        &EngineMode::of(config.flow),
        rng,
        &mut |region, _index| {
            if config.cancel.is_cancelled() {
                return Err(HcError::Interrupted);
            }
            if let Some(observer) = observer.as_mut() {
                observer(&region, header)?;
            }
            ordered(stage(&region, &Helpers::none())?)
        },
    )
}

/// The GVCF output of a region without reads ([`no_read_output`]); `None` for any other region.
fn gvcf_bypass(region: &AssemblyRegion, ploidy: usize) -> Option<GvcfRegionOutput> {
    region
        .reads
        .is_empty()
        .then(|| no_read_output(region, ploidy))
}

/// A run in `-ERC GVCF` mode, normal or flow ([`HcRunConfig::flow`]). The ploidy is limited to 1
/// or 2 (rgatk's limit) first; the bands are checked once the inputs are open, as GATK's
/// `makeVCFWriter` checks them in `onTraversalStart` (the `GQBands` error), before any output is
/// created, and a reads contig the reference lacks after them. The ploidy-1 warning follows the
/// output's creation, so a run those checks stop prints none.
fn run_gvcf(
    config: &HcRunConfig,
    gvcf: &GvcfOptions,
    observer: Option<&mut RegionObserver<'_>>,
    custom_stage: GvcfStage<'_>,
) -> Result<HcRunSummary, HcError> {
    let mut timer = OrderedStats::start();
    let ploidy = config.ploidy;
    if !(1..=MAX_GVCF_PLOIDY).contains(&ploidy) {
        return Err(HcError::Usage(format!(
            "rgatk HaplotypeCaller supports -ERC GVCF at --sample-ploidy 1 or 2 only (got {ploidy})"
        )));
    }
    let RunInputs {
        reference,
        mut source,
        intervals,
        names,
        header,
    } = open_inputs(config)?;
    let options = AnnotationOptions {
        gvcf: true,
        ..config.annotations
    };
    // GATK checks the bands in onTraversalStart, and meets a reads contig the reference lacks
    // only in the traversal.
    let partitions = parse_partitions(&gvcf.bands)?;
    let mode = EngineMode::of(config.flow);
    if config.intervals.is_empty() {
        check_reads_only_contigs(&mut source, &reference, &mode, true)?;
    }
    let unthreaded = observer.is_some() || config.threads.is_single();
    let mut out = GvcfCaller::create_in(
        &config.output,
        &header,
        &names,
        ploidy,
        partitions,
        gvcf.floor_blocks,
        config
            .add_output_vcf_command_line
            .then_some(config.command_line.as_str()),
        config.create_index,
        writer_threads(config.threads, unthreaded),
        &mode,
    )?;
    if mode
        .flow()
        .is_some_and(|cfg| flow_ploidy1_note_applies(cfg, ploidy))
    {
        eprintln!("rgatk HaplotypeCaller: warning: {FLOW_PLOIDY1_NOTE_TEXT}");
    }
    // Flow mode: the regions where the adaptive pruner stopped at its cap with tied chains, in
    // region order (RGATK_HC_STATS).
    let mut pruner_ties: Vec<(usize, i32, i32)> = Vec::new();
    let bypass = |region: &AssemblyRegion| match custom_stage {
        GvcfStage::Every(_) => None,
        GvcfStage::Default | GvcfStage::WithReads(_) => gvcf_bypass(region, ploidy),
    };
    let split = config.tuning.split;
    // Flow mode: the header's flow-order read groups, once per run for every region stage.
    let flow_groups = mode
        .flow()
        .map(|_| FlowOrderReadGroups::from_header(&header));
    // A replacement stage ignores the helpers.
    let stage = |region: &AssemblyRegion, helpers: &Helpers<'_>| {
        if let Some(o) = bypass(region) {
            return Ok(o);
        }
        match custom_stage {
            GvcfStage::Default => {
                let ctx = RegionContext {
                    helpers: *helpers,
                    split,
                    reference_names: &names,
                    flow_groups: flow_groups.as_ref(),
                };
                call_region_gvcf_in(region, &header, ploidy, options, &mode, &ctx)
            }
            GvcfStage::Every(stage) | GvcfStage::WithReads(stage) => stage(region),
        }
    };
    let rng = JavaRandom::new(GATK_RANDOM_SEED);
    type Threaded = (PoolStats, ChunkStats);
    let ran: Result<(RegionRunStats, Option<Threaded>), HcError> = if unthreaded {
        // Only the downsampler draws: the traversal owns the generator.
        let mut rng = rng;
        serial(
            config,
            &mut source,
            &reference,
            &intervals,
            &header,
            &mut rng,
            observer,
            &stage,
            &mut |items| {
                pruner_ties.extend(items.pruner_tied_at_cut_off);
                let records = timer.combine(|| out.emit(items))?;
                timer.write(|| out.write(records))
            },
        )
        .map(|stats| (stats, None))
    } else {
        // The per-position work goes to the workers too, in chunks (`crate::chunked`).
        par::run_ordered_with_side(
            config.threads,
            &config.cancel,
            rng,
            par::RngMode::ReaderOnly,
            config.tuning.window,
            |rng, sink, side| {
                find_regions_chunked_in(
                    &mut source,
                    &reference,
                    &intervals,
                    ploidy,
                    &mode,
                    rng,
                    sink,
                    &FrontEnd {
                        side,
                        chunking: config.tuning.chunking,
                        mode: par::RngMode::ReaderOnly,
                    },
                    &mut ReaderHooks::default(),
                )
            },
            bypass,
            stage,
            |items, turn| {
                drop(turn);
                pruner_ties.extend(items.pruner_tied_at_cut_off);
                let records = timer.combine(|| out.emit(items))?;
                timer.write(|| out.write(records))
            },
        )
        .map(|((stats, chunks), _, pool)| (stats, Some((pool, chunks))))
    };
    let (stats, pool) = match ran {
        Ok(done) => done,
        // The writer pipeline's error concerns a record written before whatever ended the run.
        Err(e) => return Err(out.abort().unwrap_or(e)),
    };
    let records = timer.write(|| out.finish())?;
    timer.report();
    report_pool(pool.as_ref().map(|(pool, _)| pool));
    if let Some((_, chunks)) = &pool {
        report_chunks(chunks);
    }
    if mode.flow().is_some() {
        report_pruner_ties(&pruner_ties, &names);
    }
    Ok(summary(stats, records))
}

/// Whether `RGATK_HC_STATS=1` is in the environment.
pub(crate) fn stats_wanted() -> bool {
    std::env::var("RGATK_HC_STATS").is_ok_and(|v| v == "1")
}

/// Under `RGATK_HC_STATS=1`, for a threaded run (`pool` is None for one thread), two stderr
/// lines:
/// `RGATK_HC_STATS helpers: <a> regions shared, <b> units, <c> run by helpers; reader waited
/// <s>s at downsampler draws` (the wait is zero in GVCF mode, where the reader's draws never
/// wait), and `RGATK_HC_STATS waits: workers slept <n> times (<m> woken for nothing); reader
/// waited for room <r> times (<p> pool, <c> count, <b> bytes), <s>s; ordered stage waited for
/// results <o> times, <s>s` ([`par::Waits`]).
pub(crate) fn report_pool(pool: Option<&PoolStats>) {
    let Some(pool) = pool.filter(|_| stats_wanted()) else {
        return;
    };
    eprintln!(
        "RGATK_HC_STATS helpers: {} regions shared, {} units, {} run by helpers; reader waited \
         {:.3}s at downsampler draws",
        pool.helpers.regions_shared,
        pool.helpers.units,
        pool.helpers.units_by_helpers,
        pool.reader_wait.as_secs_f64()
    );
    let w = &pool.waits;
    let room = w.room.pool + w.room.count + w.room.bytes;
    eprintln!(
        "RGATK_HC_STATS waits: workers slept {} times ({} woken for nothing); reader waited for \
         room {room} times ({} pool, {} count, {} bytes), {:.3}s; ordered stage waited for \
         results {} times, {:.3}s",
        w.workers.sleeps,
        w.workers.idle_wakeups,
        w.room.pool,
        w.room.count,
        w.room.bytes,
        w.room.time.as_secs_f64(),
        w.ordered,
        w.ordered_time.as_secs_f64()
    );
}

/// Under `RGATK_HC_STATS=1`, for a run with the chunked reader, one stderr line: `RGATK_HC_STATS
/// reader: <c> chunks, <p> positions; waited <w> times, <s>s for chunk results; <k> draw
/// catch-ups; at most <f> chunks in flight, <r> reads cached` ([`ChunkStats`]).
pub fn report_chunks(stats: &ChunkStats) {
    if !stats_wanted() {
        return;
    }
    eprintln!(
        "RGATK_HC_STATS reader: {} chunks, {} positions; waited {} times, {:.3}s for chunk \
         results; {} draw catch-ups; at most {} chunks in flight, {} reads cached",
        stats.chunks,
        stats.positions,
        stats.waits,
        stats.wait_time.as_secs_f64(),
        stats.catch_ups,
        stats.max_in_flight,
        stats.max_cached_reads
    );
}

/// The ordered stage's busy time in a GVCF run, against the run's wall time; kept only under
/// `RGATK_HC_STATS=1` and printed by [`OrderedStats::report`]. The time is split into the
/// combiner (the deletion queue, deferred regions and the block combiner: what the spec's approach
/// B would move) and the writer (VCF text, BGZF compression and the index; for threaded BGZF output
/// only handing the records to the writer pipeline, and its end at the finish).
struct OrderedStats {
    /// When the run started; `None` when `RGATK_HC_STATS` is not `1`.
    start: Option<Instant>,
    combine: Duration,
    write: Duration,
}

impl OrderedStats {
    fn start() -> Self {
        let on = stats_wanted();
        OrderedStats {
            start: on.then(Instant::now),
            combine: Duration::ZERO,
            write: Duration::ZERO,
        }
    }

    /// `f()`, its time added to the combiner's.
    fn combine<T>(&mut self, f: impl FnOnce() -> T) -> T {
        let on = self.start.is_some();
        timed(on, &mut self.combine, f)
    }

    /// `f()`, its time added to the writer's.
    fn write<T>(&mut self, f: impl FnOnce() -> T) -> T {
        let on = self.start.is_some();
        timed(on, &mut self.write, f)
    }

    /// One stderr line: `RGATK_HC_STATS ordered stage busy <s>s of <s>s run (<pct>%; combiner
    /// <s>s, writer <s>s)`.
    fn report(&self) {
        let Some(start) = self.start else { return };
        let run = start.elapsed().as_secs_f64();
        let (combine, write) = (self.combine.as_secs_f64(), self.write.as_secs_f64());
        let busy = combine + write;
        let share = if run > 0.0 { 100.0 * busy / run } else { 0.0 };
        eprintln!(
            "RGATK_HC_STATS ordered stage busy {busy:.3}s of {run:.3}s run ({share:.2}%; \
             combiner {combine:.3}s, writer {write:.3}s)"
        );
    }
}

/// `f()`, its time added to `total` when `on`.
fn timed<T>(on: bool, total: &mut Duration, f: impl FnOnce() -> T) -> T {
    if !on {
        return f();
    }
    let t = Instant::now();
    let r = f();
    *total += t.elapsed();
    r
}
