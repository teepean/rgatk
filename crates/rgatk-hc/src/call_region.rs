// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java, HaplotypeCaller.java and HaplotypeCallerGenotypingEngine.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! One assembly region through `HaplotypeCallerEngine.callRegion` (HaplotypeCallerEngine.java:
//! 754-1035) in normal VCF mode, split into the two stages of the design:
//!
//! - [`call_region`], the **region stage**: a pure function of the region. Assembly and trimming
//!   ([`assemble_region`]), the read likelihoods of the trimmed haplotypes
//!   (`computeReadLikelihoods`), the reads realigned to their best haplotype
//!   (`realignReadsToTheirBestHaplotype` + `changeEvidence`), the per-event genotype likelihoods
//!   (`assignGenotypeLikelihoods` up to `calculateGenotypes`), and then ([`finish_events`]) every
//!   event whose merged alleles have no `*` finished: `calculateGenotypes` (which reads the
//!   upstream-deletion queue only for a `*` allele, so an empty queue gives GATK's call), the
//!   annotations without QD's draw and the reverse trim. No random generator, no state shared
//!   between regions. GATK handles the events one after another, each from genotyping to
//!   annotation, so an exception at an event comes after everything of the events before it:
//!   the region stage stops at the first event that fails and leaves its error in its place
//!   ([`PendingRecord::Failed`]), which the ordered stage raises in event order (after the
//!   `Deferred` events before it, whose own errors come first).
//! - [`OutputStage::emit_region`], the **ordered stage**: the upstream-deletion queue and the QD
//!   fix-up draws, run on the regions in traversal order with the run's one random generator
//!   (see [`crate::output_stage`]).
//!
//! `HaplotypeCaller.apply` writes the records of each region as it is applied
//! (HaplotypeCaller.java:283-285); `RMSMappingQuality.finalizeRawMQ` there is the identity in
//! normal mode (no raw MQ key is ever set).

use std::collections::BTreeSet;
use std::path::Path;
use std::sync::Arc;

use noodles::sam;
use rgatk_java::random::JavaRandom;

use crate::annotate;
pub use crate::annotate::qual_by_depth::QdValue;
use crate::calling::{calculate_genotypes, CallingMode};
use crate::cigar::cigar_string;
use crate::error::HcError;
use crate::events::{event_map_from_haplotype, EventMap};
use crate::flow::allele_filter::{
    filter_alleles, rpl_ploidy, AlleleFilterOutcome, AlleleFilterSummary,
};
use crate::flow::collapse::uncollapse_haplotypes;
use crate::flow::likelihood::compute_flow_read_likelihoods;
use crate::flow::read_group::FlowOrderReadGroups;
use crate::flow::{EngineMode, FlowConfig};
use crate::genotyping::{
    genotype_region_events_in, EventCall, GenotypedEvents, MAX_GENOTYPE_COUNT,
};
use crate::help::Helpers;
use crate::likelihoods::AlleleLikelihoods;
use crate::output_stage::{
    default_annotator, deletion_sizes, make_annotated_call, Annotator, OutputStage,
    UpstreamDeletions,
};
use crate::par::ResultBytes;
use crate::read_likelihood_engine::{compute_read_likelihoods_with, LikelihoodSplit};
use crate::reads::HcRead;
use crate::realign::realign_reads_to_best_haplotype;
use crate::region_assembly::{
    assemble_region, assemble_region_in_with, assemble_region_keeping_reads_in, RegionAssembly,
    TrimmedAssembly,
};
use crate::regions::AssemblyRegion;
use crate::variant::{Allele, VariantContext};
use crate::vcf_out::{RecordOutput, VcfHeader};

/// A call the region stage finished: everything but what needs the run's order.
#[derive(Clone, Debug)]
pub struct FinishedCall {
    /// The annotated, reverse-trimmed call, without the QD key.
    pub vc: VariantContext,
    /// The deletions `recordDeletions` adds for the (untrimmed) call, in order
    /// ([`deletion_sizes`]).
    pub deletion_sizes: Vec<i32>,
    /// The untrimmed call's contig and start, where `recordDeletions` records them.
    pub call_contig: usize,
    pub call_start: i32,
    /// The QD the ordered stage writes, drawing the fix-up when needed.
    pub qd: QdValue,
    /// The haplotypes the (untrimmed) call's alleles map to (`alleleMapper`), as indexes into the
    /// genotyping likelihoods' haplotypes, in allele order: what the call adds to GATK's
    /// `calledHaplotypes` (HaplotypeCallerGenotypingEngine.java:286), which physical phasing reads.
    pub called_haplotypes: Vec<usize>,
}

impl AsRef<VariantContext> for FinishedCall {
    fn as_ref(&self) -> &VariantContext {
        &self.vc
    }
}

/// One event's output of the region stage.
#[derive(Debug)]
pub enum PendingRecord {
    /// An event without `*`, called: finished but for the queue update and the QD.
    Finished(FinishedCall),
    /// An event whose merged alleles carry `*`: `calculateGenotypes` reads the queue, so the
    /// ordered stage runs it whole.
    Deferred(EventCall),
    /// The first event whose genotyping, `calculateGenotypes` or annotation failed: the region
    /// stage stops there, and the ordered stage raises the error when it reaches it.
    Failed(HcError),
}

/// The region stage's output for one region, in event order. Events without `*` that give no
/// call are already dropped; a [`PendingRecord::Failed`], if any, is the last record.
#[derive(Debug, Default)]
pub struct RegionCalls {
    pub records: Vec<PendingRecord>,
    /// Flow mode: the region's contig, start and end (its active span) when the adaptive pruner
    /// stopped at its variant cap with tied chains queued on one of its graphs
    /// (`FlowAssembly::pruner_tied_at_cut_off`), the only place GATK's assembly may differ; `None`
    /// otherwise and in normal mode.
    pub pruner_tied_at_cut_off: Option<(usize, i32, i32)>,
}

/// Its own size, its records' storage and what each record owns: a finished call's size and its
/// alleles' and genotype's heap, a deferred event's read likelihoods (8 bytes per allele and read,
/// 16 per read).
impl ResultBytes for RegionCalls {
    fn result_bytes(&self) -> usize {
        size_of::<Self>() + records_heap_bytes(&self.records)
    }
}

/// An estimate of the heap the records of a region stage hold ([`ResultBytes`]): their storage,
/// and for each finished call its [`FinishedCall::estimated_bytes`], for each deferred event its
/// read likelihoods (8 bytes per allele and read for the matrix, 16 per read for the reads).
pub(crate) fn records_heap_bytes(records: &Vec<PendingRecord>) -> usize {
    let owned: usize = records
        .iter()
        .map(|record| match record {
            PendingRecord::Finished(call) => call.estimated_bytes(),
            PendingRecord::Deferred(event) => {
                let likelihoods = &event.read_likelihoods;
                let (alleles, reads) = (
                    likelihoods.number_of_alleles(),
                    likelihoods.evidence_count(),
                );
                8 * alleles * reads + 16 * reads
            }
            PendingRecord::Failed(_) => 0,
        })
        .sum();
    records.capacity() * size_of::<PendingRecord>() + owned
}

impl FinishedCall {
    /// An estimate of the bytes the call holds ([`ResultBytes`]): its size, which also stands in
    /// for its INFO map and small vectors, and its alleles' and genotype's heap.
    pub(crate) fn estimated_bytes(&self) -> usize {
        let vc = &self.vc;
        let alleles = vc.alleles.capacity() * size_of::<Allele>()
            + vc.alleles.iter().map(|a| a.bases.capacity()).sum::<usize>();
        let genotype = vc.genotype.as_ref().map_or(0, |g| {
            let ints = |v: &Option<Vec<i32>>| v.as_ref().map_or(0, Vec::capacity);
            let text = |s: &Option<String>| s.as_ref().map_or(0, String::capacity);
            g.alleles.capacity() * size_of::<Option<usize>>()
                + (ints(&g.pl) + ints(&g.ad) + ints(&g.sb)) * size_of::<i32>()
                + text(&g.pgt)
                + text(&g.pid)
        });
        size_of::<FinishedCall>() + alleles + genotype
    }
}

/// True for a region [`call_region`] returns no records for without any work: an inactive
/// region or one without reads (`callRegion` returns at once, HaplotypeCallerEngine.java). A
/// threaded run hands such regions to the ordered stage without a worker.
pub fn region_stage_is_empty(region: &AssemblyRegion) -> bool {
    !region.span.active || region.reads.is_empty()
}

/// How a region stage computes, beyond its region: the run's idle workers that may help with
/// the read likelihoods, and where those are split into units for them. Neither changes a
/// result.
#[derive(Clone, Copy, Debug)]
pub struct RegionContext<'a> {
    pub helpers: Helpers<'a>,
    pub split: LikelihoodSplit,
    /// The reference dictionary's contig names, in order (a region's contig indexes them):
    /// flow mode names a region in an error with them.
    pub reference_names: &'a [String],
    /// Flow mode: the reads header's flow-order read groups, built once per run (`None`: each
    /// region builds them from the header it is given, with the same content).
    pub flow_groups: Option<&'a FlowOrderReadGroups>,
}

impl RegionContext<'static> {
    /// No helpers: everything on the calling thread, and the read likelihoods not split (with no
    /// helpers [`compute_read_likelihoods_with`] ignores the split).
    pub fn serial() -> Self {
        RegionContext {
            helpers: Helpers::none(),
            split: LikelihoodSplit::default(),
            reference_names: &[],
            flow_groups: None,
        }
    }
}

/// The region stage of `callRegion`. Empty when the region is inactive or has no reads, when
/// trimming finds no variation, or when no reads reach genotyping (GATK returns its reference
/// model there, which normal mode drops). `header` is the reads header (its read groups give the
/// sample); `ploidy` is `--sample-ploidy`. GATK's exceptions before the event loop are errors;
/// one at an event is a [`PendingRecord::Failed`] in its place.
pub fn call_region(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
) -> Result<RegionCalls, HcError> {
    call_region_with(region, header, ploidy, options, &RegionContext::serial())
}

/// [`call_region`] in the context `ctx` (the run's helpers): the same result.
pub fn call_region_with(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
    ctx: &RegionContext<'_>,
) -> Result<RegionCalls, HcError> {
    if region_stage_is_empty(region) {
        return Ok(RegionCalls::default());
    }
    let Some(ra) = assemble_region(region, header)? else {
        return Ok(RegionCalls::default());
    };
    let Some(t) = ra.trimmed.as_ref() else {
        return Ok(RegionCalls::default());
    };
    if !t.reaches_genotyping {
        return Ok(RegionCalls::default());
    }
    let GenotypedRegion { events, failed, .. } =
        genotype_trimmed_region(region, &ra, t, ploidy, CallingMode::Normal, ctx)?;
    finish_genotyped_events(events, failed, ploidy, options)
}

/// [`call_region_with`] in `mode`. `Normal` is [`call_region_with`]. Under `Flow` the region is
/// assembled and trimmed as flow mode does
/// ([`assemble_region_in`](crate::region_assembly::assemble_region_in), with `ctx`'s flow-order
/// read groups: its read-group errors are raised there), and genotyped with the flow
/// likelihoods ([`genotype_trimmed_region_in`]); nothing falls back to normal mode's
/// likelihoods. A region where the adaptive pruner stopped at its cap with tied chains is named
/// in [`RegionCalls::pruner_tied_at_cut_off`], whatever its calls.
pub fn call_region_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
    mode: &EngineMode,
    ctx: &RegionContext<'_>,
) -> Result<RegionCalls, HcError> {
    if mode.flow().is_none() {
        return call_region_with(region, header, ploidy, options, ctx);
    }
    if region_stage_is_empty(region) {
        return Ok(RegionCalls::default());
    }
    let Some(ra) = assemble_region_in_with(region, header, mode, ctx.flow_groups)? else {
        return Ok(RegionCalls::default());
    };
    let tied = ra
        .flow
        .is_some_and(|f| f.pruner_tied_at_cut_off)
        .then_some((region.span.contig, region.span.start, region.span.end));
    let no_calls = || RegionCalls {
        records: Vec::new(),
        pruner_tied_at_cut_off: tied,
    };
    let Some(t) = ra.trimmed.as_ref() else {
        return Ok(no_calls());
    };
    if !t.reaches_genotyping {
        return Ok(no_calls());
    }
    let GenotypedRegion { events, failed, .. } = genotype_trimmed_region_in(
        region,
        header,
        &ra,
        t,
        ploidy,
        CallingMode::Normal,
        mode,
        ctx,
    )?;
    let mut calls = finish_genotyped_events(events, failed, ploidy, options)?;
    calls.pruner_tied_at_cut_off = tied;
    Ok(calls)
}

/// [`finish_events`] for the events of [`genotype_trimmed_region`], then the error of the event
/// whose genotyping failed (`failed`, after the last event given) as a [`PendingRecord::Failed`]
/// unless an earlier event already failed in `finish_events`: either way the first failure in
/// event order is the last record.
pub fn finish_genotyped_events(
    events: Vec<EventCall>,
    failed: Option<HcError>,
    ploidy: usize,
    options: AnnotationOptions,
) -> Result<RegionCalls, HcError> {
    let mut out = finish_events(events, ploidy, options)?;
    if let Some(e) = failed {
        // an event the region stage finished may have failed first
        if !matches!(out.records.last(), Some(PendingRecord::Failed(_))) {
            out.records.push(PendingRecord::Failed(e));
        }
    }
    Ok(out)
}

/// What [`genotype_trimmed_region`] gives.
pub struct GenotypedRegion {
    /// The genotyping read likelihoods (`computeReadLikelihoods(..., true)`: the poorly modelled
    /// reads moved to the filtered evidence).
    pub likelihoods: AlleleLikelihoods<usize>,
    /// The likelihoods' reads realigned to their best haplotype (`changeEvidence`), in order.
    pub realigned: Vec<Arc<HcRead>>,
    /// The genotyped events in order, up to the first that failed.
    pub events: Vec<EventCall>,
    /// The error of the event that failed, if any.
    pub failed: Option<HcError>,
    /// The haplotypes' event maps, indexed as the likelihoods' haplotypes.
    pub event_maps: Vec<EventMap>,
    /// The bases of the reference haplotype of the haplotype set genotyping used (in flow mode
    /// the uncollapsed set where there is one, else the trimmed set): the variant span's
    /// reference in GVCF mode.
    pub ref_bases: Vec<u8>,
    /// Flow mode's allele filtering, when it ran: the suspicious locations and the haplotype
    /// counts before and removed (`None` in normal mode and without `--flow-filter-alleles`).
    pub allele_filter: Option<AlleleFilterSummary>,
}

/// `callRegion` from the likelihoods to the genotyped events, for a region whose trimmed set
/// `t` (of `ra`, the assembly of `region`) reaches genotyping, in either mode: the read
/// likelihoods of the trimmed haplotypes, the reads realigned to their best haplotype, the
/// per-event genotype likelihoods (`assignGenotypeLikelihoods` up to `calculateGenotypes`). An
/// event off the region's contig is an error. The read likelihoods are computed with `ctx`'s
/// helpers.
pub fn genotype_trimmed_region(
    region: &AssemblyRegion,
    ra: &RegionAssembly,
    t: &TrimmedAssembly,
    ploidy: usize,
    mode: CallingMode,
    ctx: &RegionContext<'_>,
) -> Result<GenotypedRegion, HcError> {
    let likelihoods =
        compute_read_likelihoods_with(&t.haplotypes, &t.reads, &ctx.helpers, ctx.split)?;
    genotype_with_likelihoods(
        region,
        ra,
        t,
        likelihoods,
        ploidy,
        mode,
        &EngineMode::Normal,
        None,
    )
}

/// [`genotype_trimmed_region`] in the engine mode `mode`, calling in `calling` (VCF, or GVCF with
/// `<NON_REF>`): `Normal` is [`genotype_trimmed_region`]. Under `Flow` the read likelihoods
/// are the flow engine's ([`compute_flow_read_likelihoods`], with `ctx`'s helpers; `header`, the
/// reads header, gives its read groups); where the region's collapsing engine exists
/// ([`FlowAssembly::collapsing`](crate::flow::collapse::FlowAssembly::collapsing)) the haplotypes
/// are then uncollapsed and their likelihoods marginalised ([`uncollapse_haplotypes`]); with
/// `--flow-filter-alleles` the alleles are then filtered ([`filter_alleles`], the RPL genotyped
/// at [`rpl_ploidy`]`(ploidy)`), and the kept haplotypes' likelihoods, in GATK's `HashMap` order,
/// go on (HaplotypeCallerEngine.java:925-949). The rest is shared, and runs on the uncollapsed
/// haplotypes where there are some; the events are genotyped in `mode`
/// ([`genotype_region_events_in`]: FRD, with `<NON_REF>` as a full allele under
/// [`CallingMode::Gvcf`], and the allele-filtering INFO keys where filtering ran).
#[allow(clippy::too_many_arguments)]
pub fn genotype_trimmed_region_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    ra: &RegionAssembly,
    t: &TrimmedAssembly,
    ploidy: usize,
    calling: CallingMode,
    mode: &EngineMode,
    ctx: &RegionContext<'_>,
) -> Result<GenotypedRegion, HcError> {
    let Some(cfg) = mode.flow() else {
        return genotype_trimmed_region(region, ra, t, ploidy, calling, ctx);
    };
    let FlowLikelihoods {
        uncollapsed,
        likelihoods,
        allele_filter,
    } = flow_likelihoods(region, header, ra, t, ploidy, cfg, ctx)?;
    let haplotypes_set = uncollapsed.as_ref().unwrap_or(t);
    let mut genotyped = genotype_with_likelihoods(
        region,
        ra,
        haplotypes_set,
        likelihoods,
        ploidy,
        calling,
        mode,
        allele_filter.as_ref(),
    )?;
    genotyped.allele_filter = allele_filter;
    Ok(genotyped)
}

/// What flow mode hands to genotyping ([`flow_likelihoods`]).
struct FlowLikelihoods {
    /// The trimmed region with the uncollapsed haplotypes, where the collapsing engine exists:
    /// the likelihoods' alleles index its haplotypes, else the trimmed set's.
    uncollapsed: Option<TrimmedAssembly>,
    /// The read likelihoods genotyping sees: after the uncollapse and, with
    /// `--flow-filter-alleles`, the kept haplotypes' in GATK's `HashMap` order.
    likelihoods: AlleleLikelihoods<usize>,
    /// The allele filtering's summary, when it ran.
    allele_filter: Option<AlleleFilterSummary>,
}

/// Flow mode's `callRegion` from the trimmed set `t` to genotyping's likelihoods
/// (HaplotypeCallerEngine.java:908-949): the flow likelihoods, the uncollapse where the region's
/// collapsing engine exists, and with `cfg.filter_alleles` the allele filtering, its RPL
/// genotyped at [`rpl_ploidy`]`(ploidy)`. Shared by the region stage and [`flow_filter_digest`].
#[allow(clippy::too_many_arguments)]
fn flow_likelihoods(
    region: &AssemblyRegion,
    header: &sam::Header,
    ra: &RegionAssembly,
    t: &TrimmedAssembly,
    ploidy: usize,
    cfg: &FlowConfig,
    ctx: &RegionContext<'_>,
) -> Result<FlowLikelihoods, HcError> {
    let likelihoods = compute_flow_read_likelihoods(
        &t.haplotypes,
        &t.reads,
        header,
        cfg,
        &ctx.helpers,
        ctx.split,
    )?;
    // possiblyUncollapseHaplotypesInReadLikelihoods: only where the collapsing engine exists
    let collapse = ra
        .flow
        .filter(|f| f.collapsing)
        .map(|f| f.collapse_hmer_size);
    let (uncollapsed, likelihoods) = match collapse {
        None => (None, likelihoods),
        Some(hmer_size) => {
            let (haplotypes, likelihoods) = uncollapse_haplotypes(
                likelihoods,
                &t.haplotypes,
                ra.full_reference_with_padding(),
                ra.padded_reference_loc(),
                hmer_size,
            )?;
            let ref_index = likelihoods.reference_index.ok_or_else(|| {
                HcError::Internal("the uncollapsed haplotypes have no reference haplotype".into())
            })?;
            // the trimmed region with the uncollapsed haplotypes (the likelihoods' alleles index
            // them); the reference haplotype is the trimmed set's own
            let uncollapsed = TrimmedAssembly {
                span: t.span,
                padded_span: t.padded_span,
                haplotypes,
                ref_index,
                reads: t.reads.clone(),
                filtered_reads: t.filtered_reads.clone(),
                reaches_genotyping: t.reaches_genotyping,
            };
            (Some(uncollapsed), likelihoods)
        }
    };
    let haplotypes_set = uncollapsed.as_ref().unwrap_or(t);
    if !cfg.filter_alleles {
        return Ok(FlowLikelihoods {
            uncollapsed,
            likelihoods,
            allele_filter: None,
        });
    }
    // the kept haplotypes' likelihoods index the same list; their order is the HashMap's.
    // Realignment's reference haplotype stays the list's own (only its bases are read).
    let AlleleFilterOutcome {
        likelihoods,
        suspicious,
        assembled_haps,
        filtered_haps,
    } = filter_alleles(
        &likelihoods,
        &haplotypes_set.haplotypes,
        ra.full_reference_with_padding(),
        ra.padded_reference_loc(),
        rpl_ploidy(ploidy),
        &region.span,
        &region_contig_name(ctx.reference_names, region.span.contig),
    )?;
    Ok(FlowLikelihoods {
        uncollapsed,
        likelihoods,
        allele_filter: Some(AlleleFilterSummary {
            suspicious,
            assembled_haps,
            filtered_haps,
        }),
    })
}

/// The name of a region's contig `contig`, a reference-dictionary index: from
/// `reference_names`, the dictionary, never from the reads header, which may order its contigs
/// differently ([`crate::reads::ReadSource::reads_contig`]). A context without the dictionary
/// ([`RegionContext::serial`]) gives the index.
fn region_contig_name(reference_names: &[String], contig: usize) -> String {
    reference_names
        .get(contig)
        .cloned()
        .unwrap_or_else(|| format!("contig index {contig}"))
}

/// FNV-1a 64 ([`FilterDigest`]'s hashes).
struct Fnv1a64(u64);

impl Fnv1a64 {
    fn new() -> Self {
        Fnv1a64(0xcbf2_9ce4_8422_2325)
    }

    fn bytes(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 ^= u64::from(b);
            self.0 = self.0.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
}

/// What flow mode's allele filtering saw and did in one active region ([`flow_filter_digest`]):
/// the developer tool's `--flow-filter-digest-out` row, for comparing a ploidy-1 run's filtering
/// with a ploidy-2 run's on the same reads.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FilterDigest {
    /// The region's contig (a reference dictionary index), start and end (its active span).
    pub contig: usize,
    pub start: i32,
    pub end: i32,
    /// FNV-1a 64 of the region's finalised reads (the assembly's input), in order: per read its
    /// name and a 0 byte, its start (4 bytes little-endian), its CIGAR text and a 0 byte, its
    /// bases and a 0 byte.
    pub reads: u64,
    /// FNV-1a 64 of the bases of the haplotypes the filtering kept, in the order genotyping sees
    /// them, each followed by a 0 byte.
    pub haplotypes: u64,
    /// The suspicious locations (`SUSP_NOISY_ADJACENT_TP_VARIANT`), ascending.
    pub suspicious: Vec<i32>,
    /// The number of haplotypes removed (`FILTERED_HAPS`).
    pub filtered: usize,
    /// The event starts of the kept haplotypes (genotyping's event maps), ascending.
    pub events: Vec<i32>,
}

impl FilterDigest {
    /// The row `contig \t start \t end \t reads \t haplotypes \t suspicious \t filtered \t
    /// events` (hashes as 16 lower-case hex digits, lists comma-separated, an empty list as an
    /// empty field), `contig` being the contig's name; no line end.
    pub fn row(&self, contig: &str) -> String {
        let list = |v: &[i32]| v.iter().map(i32::to_string).collect::<Vec<_>>().join(",");
        format!(
            "{contig}\t{}\t{}\t{:016x}\t{:016x}\t{}\t{}\t{}",
            self.start,
            self.end,
            self.reads,
            self.haplotypes,
            list(&self.suspicious),
            self.filtered,
            list(&self.events)
        )
    }
}

/// The [`FilterDigest`] of `region` in a flow run with `cfg` at `--sample-ploidy` `ploidy`: the
/// region stage's own steps up to the allele filtering ([`call_region_in`]'s assembly, the flow
/// likelihoods, the uncollapse and [`filter_alleles`] at [`rpl_ploidy`]`(ploidy)`), on the
/// calling thread. `None` for a region that does not reach the filtering: without
/// `cfg.filter_alleles`, an inactive region or one without reads, or one whose trimmed set does
/// not reach genotyping. An error is the region stage's own. It changes no output: the
/// developer tool calls it from the run's observer, before each region's stage.
/// `reference_names` are the reference dictionary's contig names, in order (they name the
/// region in an error).
pub fn flow_filter_digest(
    region: &AssemblyRegion,
    header: &sam::Header,
    reference_names: &[String],
    ploidy: usize,
    cfg: &FlowConfig,
) -> Result<Option<FilterDigest>, HcError> {
    if !cfg.filter_alleles || region_stage_is_empty(region) {
        return Ok(None);
    }
    let mode = EngineMode::Flow(*cfg);
    // the finalised reads stay in the assembly result
    let Some(ra) = assemble_region_keeping_reads_in(region, header, &mode)? else {
        return Ok(None);
    };
    let Some(t) = ra.trimmed.as_ref().filter(|t| t.reaches_genotyping) else {
        return Ok(None);
    };
    let FlowLikelihoods {
        uncollapsed,
        likelihoods,
        allele_filter,
    } = flow_likelihoods(
        region,
        header,
        &ra,
        t,
        ploidy,
        cfg,
        &RegionContext {
            reference_names,
            ..RegionContext::serial()
        },
    )?;
    let summary =
        allele_filter.ok_or_else(|| HcError::Internal("allele filtering did not run".into()))?;
    let haplotypes = &uncollapsed.as_ref().unwrap_or(t).haplotypes;
    let mut reads = Fnv1a64::new();
    for read in &ra.untrimmed.region_reads {
        reads.bytes(&read.name);
        reads.bytes(&[0]);
        reads.bytes(&read.start.to_le_bytes());
        reads.bytes(cigar_string(&read.cigar).as_bytes());
        reads.bytes(&[0]);
        reads.bytes(&read.bases);
        reads.bytes(&[0]);
    }
    let mut kept = Fnv1a64::new();
    let mut events = BTreeSet::new();
    for &a in &likelihoods.alleles {
        let h = haplotypes.get(a).ok_or_else(|| {
            HcError::Internal(format!("haplotype {a} of the likelihoods does not exist"))
        })?;
        kept.bytes(&h.bases);
        kept.bytes(&[0]);
        let map = event_map_from_haplotype(
            h,
            ra.full_reference_with_padding(),
            ra.padded_reference_loc().0,
        )?;
        events.extend(map.start_positions());
    }
    Ok(Some(FilterDigest {
        contig: region.span.contig,
        start: region.span.start,
        end: region.span.end,
        reads: reads.0,
        haplotypes: kept.0,
        suspicious: summary.suspicious.into_iter().collect(),
        filtered: summary.filtered_haps,
        events: events.into_iter().collect(),
    }))
}

/// [`genotype_trimmed_region`] from its read likelihoods on: the reads realigned to their best
/// haplotype, the per-event genotype likelihoods (in `engine`, with flow mode's allele-filtering
/// summary where filtering ran: [`genotype_region_events_in`]), the contig check.
#[allow(clippy::too_many_arguments)]
fn genotype_with_likelihoods(
    region: &AssemblyRegion,
    ra: &RegionAssembly,
    t: &TrimmedAssembly,
    likelihoods: AlleleLikelihoods<usize>,
    ploidy: usize,
    mode: CallingMode,
    engine: &EngineMode,
    allele_filter: Option<&AlleleFilterSummary>,
) -> Result<GenotypedRegion, HcError> {
    let realigned = realign_reads_to_best_haplotype(
        &likelihoods,
        &t.haplotypes,
        &t.haplotypes[t.ref_index],
        ra.padded_reference_loc(),
    )?;
    let GenotypedEvents {
        events,
        failed,
        event_maps,
    } = genotype_region_events_in(
        t,
        &likelihoods,
        &realigned,
        ra.full_reference_with_padding(),
        ra.padded_reference_loc(),
        ploidy,
        MAX_GENOTYPE_COUNT,
        mode,
        engine,
        allele_filter,
    )?;
    // events.rs falls back to contig 0 for a haplotype without a location: a call off the
    // region's contig would be written on the wrong contig, so it is an error.
    if let Some(bad) = events
        .iter()
        .find(|c| c.merged.contig != region.span.contig)
    {
        return Err(HcError::Variant(format!(
            "a call at position {} is on contig index {}, not the region's contig index {}",
            bad.loc, bad.merged.contig, region.span.contig
        )));
    }
    Ok(GenotypedRegion {
        likelihoods,
        realigned,
        events,
        failed,
        event_maps,
        ref_bases: t.haplotypes[t.ref_index].bases.clone(),
        allele_filter: None,
    })
}

/// The end of the region stage: [`finish_events_with`] and the default annotations of
/// `options`.
pub fn finish_events(
    events: Vec<EventCall>,
    ploidy: usize,
    options: AnnotationOptions,
) -> Result<RegionCalls, HcError> {
    finish_events_with(events, ploidy, &mut default_annotator(ploidy, options))
}

/// The region's genotyped events (in event order) made into [`PendingRecord`]s: an event whose
/// merged alleles contain `*` is `Deferred`; any other runs `calculateGenotypes` with an empty
/// queue (it is only read for `*`), and a call is annotated by `annotate` and reverse-trimmed
/// (`makeAnnotatedCall`) into a `Finished` record; no call, no record. The first event that
/// fails ends the list as a `Failed` record with its error; this function itself never fails.
pub fn finish_events_with(
    events: Vec<EventCall>,
    ploidy: usize,
    annotate: &mut Annotator<'_>,
) -> Result<RegionCalls, HcError> {
    let no_deletions = UpstreamDeletions::new();
    let mut records = Vec::with_capacity(events.len());
    for event in events {
        if event.merged.alleles.iter().any(Allele::is_span_del) {
            records.push(PendingRecord::Deferred(event));
            continue;
        }
        match finish_event(&event, ploidy, &no_deletions, annotate) {
            Ok(Some(call)) => records.push(PendingRecord::Finished(call)),
            Ok(None) => {}
            Err(e) => {
                records.push(PendingRecord::Failed(e));
                break;
            }
        }
    }
    Ok(RegionCalls {
        records,
        pruner_tied_at_cut_off: None,
    })
}

/// One event through `calculateGenotypes` (reading `deletions` for a `*` allele only), and a call
/// annotated and reverse-trimmed (`makeAnnotatedCall`): the finished call, or None for no call.
/// The call's deletions are not recorded: the caller records them (`recordDeletions`) in event
/// order. For an event without `*` (the region stage) `deletions` is an empty queue.
pub(crate) fn finish_event(
    event: &EventCall,
    ploidy: usize,
    deletions: &UpstreamDeletions,
    annotate: &mut Annotator<'_>,
) -> Result<Option<FinishedCall>, HcError> {
    let Some(call) = calculate_genotypes(event, ploidy, deletions)? else {
        return Ok(None);
    };
    let deletion_sizes = deletion_sizes(&call, &call.alleles);
    let (call_contig, call_start) = (call.contig, call.start);
    // call.getAlleles().stream().map(alleleMapper::get).filter(Objects::nonNull)
    let called_haplotypes: Vec<usize> = call
        .alleles
        .iter()
        .filter_map(|a| event.allele_mapper.iter().find(|(m, _)| m == a))
        .flat_map(|(_, hs)| hs.iter().copied())
        .collect();
    let (vc, qd) = make_annotated_call(call, event, annotate)?;
    Ok(Some(FinishedCall {
        vc,
        deletion_sizes,
        call_contig,
        call_start,
        qd,
        called_haplotypes,
    }))
}

/// Which default annotations the stages write.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AnnotationOptions {
    /// `-AX QualByDepth`: no QD key and no QD fix-up draws from the run's generator.
    pub exclude_qual_by_depth: bool,
    /// `-ERC GVCF`: the GVCF annotation set ([`crate::annotate::annotate_gvcf`]: SB added,
    /// ChromosomeCounts, FisherStrand, StrandOddsRatio and QualByDepth removed, RAW_MQandDP for
    /// MQ), and no QD draws.
    pub gvcf: bool,
}

/// HaplotypeCaller's VCF output for a run (`HaplotypeCaller.onTraversalStart` / `apply`): the
/// header from the **reads** header's sequence dictionary (`getHeaderForReads()
/// .getSequenceDictionary()`) and sample, then every region's records as it is applied.
pub struct VcfCaller {
    out: RecordOutput,
    stage: OutputStage,
    ploidy: usize,
    options: AnnotationOptions,
}

impl VcfCaller {
    /// Creates the output beside `path` (BGZF with a `.tbi` for a block-compressed extension; moved
    /// into place by [`VcfCaller::finish`]) and writes the header. `reference_names` are
    /// the reference dictionary's contig names, in order (region and record contigs index them).
    /// `command_line` is the run's command line for the `##GATKCommandLine` line (dated now), or
    /// empty for no such line; None (`--add-output-vcf-command-line false`) leaves out the
    /// `##source` line as well. `create_index` false writes no `.tbi` for BGZF output.
    /// `writer_threads` is as for [`RecordOutput::create`].
    #[allow(clippy::too_many_arguments)]
    pub fn create(
        path: &Path,
        reads_header: &sam::Header,
        reference_names: &[String],
        ploidy: usize,
        options: AnnotationOptions,
        command_line: Option<&str>,
        create_index: bool,
        writer_threads: usize,
    ) -> Result<VcfCaller, HcError> {
        VcfCaller::create_in(
            path,
            reads_header,
            reference_names,
            ploidy,
            options,
            command_line,
            create_index,
            writer_threads,
            &EngineMode::Normal,
        )
    }

    /// [`VcfCaller::create`] for a run in `mode`: under `Flow` the header has flow mode's lines
    /// ([`VcfHeader::with_flow_lines`] at `ploidy`). `Normal` is [`VcfCaller::create`].
    #[allow(clippy::too_many_arguments)]
    pub fn create_in(
        path: &Path,
        reads_header: &sam::Header,
        reference_names: &[String],
        ploidy: usize,
        options: AnnotationOptions,
        command_line: Option<&str>,
        create_index: bool,
        writer_threads: usize,
        mode: &EngineMode,
    ) -> Result<VcfCaller, HcError> {
        let out = RecordOutput::create(
            path,
            reads_header,
            reference_names,
            command_line,
            create_index,
            writer_threads,
            |dict, sample, command_line_line| {
                let mut header = VcfHeader::haplotype_caller(dict, sample, "", command_line_line);
                if options.exclude_qual_by_depth {
                    header = header.without_info(annotate::qual_by_depth::QUAL_BY_DEPTH_KEY);
                }
                match mode.flow() {
                    Some(cfg) => header.with_flow_lines(cfg, ploidy),
                    None => header,
                }
            },
        )?;
        Ok(VcfCaller {
            out,
            stage: OutputStage::new(),
            ploidy,
            options,
        })
    }

    /// The ordered stage of one region ([`OutputStage::emit_region`]), drawing from `rng`, the
    /// run's generator; the records are not written yet.
    pub fn emit(
        &mut self,
        calls: RegionCalls,
        rng: &mut JavaRandom,
    ) -> Result<Vec<VariantContext>, HcError> {
        self.stage
            .emit_region(calls, self.ploidy, self.options, rng)
    }

    /// Writes one region's records ([`VcfCaller::emit`]), in order.
    pub fn write(&mut self, records: Vec<VariantContext>) -> Result<(), HcError> {
        self.out.write(records)
    }

    /// Flushes the file (and writes the `.tbi` of a `.gz`).
    pub fn finish(self) -> Result<usize, HcError> {
        self.out.finish()
    }

    /// Gives up the output after a failed run ([`RecordOutput::abort`]): the writer pipeline's
    /// first error, which comes before the run's own.
    pub fn abort(self) -> Option<HcError> {
        self.out.abort()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A region's contig indexes the reference dictionary, which may order the contigs
    /// differently from the reads header: its name comes from the dictionary alone (it was the
    /// reads header's name at the same index, wrong for a reads header ordered `chrB, chrA`).
    #[test]
    fn a_region_contig_is_named_from_the_reference_dictionary() {
        let names = ["chrA".to_owned(), "chrB".to_owned()];
        assert_eq!(region_contig_name(&names, 0), "chrA");
        assert_eq!(region_contig_name(&names, 1), "chrB");
        assert_eq!(region_contig_name(&[], 1), "contig index 1");
    }

    /// An empty result (most regions') is estimated at little more than its own size.
    #[test]
    fn an_empty_result_is_estimated_small() {
        let bytes = RegionCalls::default().result_bytes();
        assert!(bytes <= 128, "{bytes}");
    }
}
