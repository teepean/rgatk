// Ported from GATK 4.6.2.0 HaplotypeCaller.java and AssemblyRegionWalker.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! A HaplotypeCaller run in normal VCF mode: the inputs opened, `onTraversalStart`'s VCF header,
//! the traversal (`AssemblyRegionWalker.traverse`), every region through `callRegion` and its
//! records written as it is applied (`HaplotypeCaller.apply`), with the run's one random
//! generator (`Utils.getRandomGenerator()`, seeded `GATK_RANDOM_SEED`).
//!
//! With one thread everything runs on the calling thread, region by region as GATK does. With
//! more, the region stage runs on worker threads ([`crate::par::run_ordered`]); the records,
//! and every draw from the generator, are the same for any thread count.

use std::cell::RefCell;
use std::path::PathBuf;

use noodles::sam;

use rgatk_common::cancel::CancelFlag;
use rgatk_common::reference;
use rgatk_common::threads::Threads;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

use crate::call_region::{
    call_region, region_stage_is_empty, AnnotationOptions, RegionCalls, VcfCaller,
};
use crate::regions::{AssemblyRegion, CellRandom, RegionRunStats};
use crate::{
    find_regions, par, parse_intervals, whole_contigs_in_reads_order, DownsampleEvent, HcError,
    ReadSource,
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
}

/// What a run did.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct HcRunSummary {
    /// Assembly regions traversed, and how many of them active.
    pub regions: usize,
    pub active: usize,
    /// VCF records written.
    pub records: usize,
    /// Alignment starts at which the downsampler drew (`downsample_events.len()`).
    pub downsampled_starts: usize,
    /// Those starts, in order (reference contig indices).
    pub downsample_events: Vec<DownsampleEvent>,
}

/// A replacement for the region stage ([`run_with_region_stage`]).
pub type RegionStage<'a> = dyn Fn(&AssemblyRegion) -> Result<RegionCalls, HcError> + Sync + 'a;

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
    crate::vcf_out::output_kind(&config.output)?;
    let reference = reference::open(&config.reference)?;
    let mut source = ReadSource::open(&config.input, config.read_index.as_deref(), &reference)?;
    let intervals = if config.intervals.is_empty() {
        whole_contigs_in_reads_order(&source, &reference)?
    } else {
        parse_intervals(&config.intervals, &reference.dictionary())?
    };
    let names: Vec<String> = reference.dictionary().into_iter().map(|(n, _)| n).collect();
    let header = source.header().clone();
    let (ploidy, options) = (config.ploidy, config.annotations);
    let mut vcf = VcfCaller::create(
        &config.output,
        &header,
        &names,
        ploidy,
        options,
        config
            .add_output_vcf_command_line
            .then_some(config.command_line.as_str()),
        config.create_index,
    )?;
    let stage = |region: &AssemblyRegion| {
        if let Some(empty) = custom_stage.bypass(region) {
            return Ok(empty);
        }
        match custom_stage {
            Stage::Every(stage) | Stage::Active(stage) => stage(region),
            Stage::Default => call_region(region, &header, ploidy, options),
        }
    };
    let rng = JavaRandom::new(GATK_RANDOM_SEED);
    let stats: RegionRunStats = if observer.is_some() || config.threads.is_single() {
        serial(
            config,
            &mut source,
            &reference,
            &intervals,
            rng,
            &mut vcf,
            &stage,
            observer,
        )?
    } else {
        let (stats, _) = par::run_ordered(
            config.threads,
            &config.cancel,
            rng,
            |rng, sink| find_regions(&mut source, &reference, &intervals, ploidy, rng, sink),
            |region: &AssemblyRegion| custom_stage.bypass(region),
            stage,
            |calls, turn| {
                let records = turn.draw(|rng| vcf.emit(calls, rng))?;
                vcf.write(records)
            },
        )?;
        stats
    };
    let records = vcf.finish()?;
    Ok(HcRunSummary {
        regions: stats.regions,
        active: stats.active,
        records,
        downsampled_starts: stats.downsample_events.len(),
        downsample_events: stats.downsample_events,
    })
}

/// One thread: each region through `observer`, the region stage and the ordered stage as the
/// traversal hands it out, the generator shared by the downsampler and the QD draws.
#[allow(clippy::too_many_arguments)]
fn serial(
    config: &HcRunConfig,
    source: &mut ReadSource,
    reference: &reference::Reference,
    intervals: &[crate::Interval],
    rng: JavaRandom,
    vcf: &mut VcfCaller,
    stage: &dyn Fn(&AssemblyRegion) -> Result<RegionCalls, HcError>,
    mut observer: Option<&mut RegionObserver<'_>>,
) -> Result<RegionRunStats, HcError> {
    let rng = RefCell::new(rng);
    let header = source.header().clone();
    find_regions(
        source,
        reference,
        intervals,
        config.ploidy,
        &mut CellRandom(&rng),
        &mut |region, _index| {
            if config.cancel.is_cancelled() {
                return Err(HcError::Interrupted);
            }
            if let Some(observer) = observer.as_mut() {
                observer(&region, &header)?;
            }
            let calls = stage(&region)?;
            let records = vcf.emit(calls, &mut rng.borrow_mut())?;
            vcf.write(records)
        },
    )
}
