// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java (callRegion, containsCalls,
// referenceModelForNoVariation), AssemblyRegionTrimmer.java (Result.nonVariantLeftFlankRegion,
// nonVariantRightFlankRegion), AssemblyRegion.java (trim) and AssemblyBasedCallerUtils.java
// (finalizeRegion, createReferenceHaplotype, createDummyStratifiedReadMap) and
// HaplotypeCallerGenotypingEngine.java (calledHaplotypes, the phaseCalls call) (Copyright Broad
// Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated
// to Rust by rgatk contributors, 2026.
//! The GVCF region stage: one assembly region through `HaplotypeCallerEngine.callRegion` in
//! `-ERC GVCF` mode, as a pure function of the region (no random generator, no state shared
//! between regions).
//!
//! Where `callRegion` finds nothing to call it returns `referenceModelForNoVariation`
//! (HaplotypeCallerEngine.java:1078-1104): the region finalised when asked (`finalizeRegion`),
//! `filterNonPassingReads`, then `calculateRefConfidence` over the region's span with the
//! reference over its padded span and no calls. That happens (HaplotypeCallerEngine.java:754-881)
//! for:
//!
//! - an inactive region, and an active region without reads (finalised here);
//! - an active region whose trimming finds no variation, or whose trimmed set has no variation or
//!   no reads left after the read filters (the region was finalised by `assembleReads`; its
//!   finalised reads are the assembly's `region_reads`).
//!
//! A region without reads needs no model: every position is the same constant site (PLs all 0,
//! GQ 0, DP 0), which [`no_read_output`] builds directly.
//!
//! An active region that reaches genotyping (HaplotypeCallerEngine.java:1009-1026) is genotyped
//! with `<NON_REF>` and finished as in normal mode (likelihoods, realignment, the events in
//! order, annotations); at ploidy 2 the calls are then physically phased ([`crate::phasing`],
//! `phaseCalls` at the end of `assignGenotypeLikelihoods`). Then:
//!
//! - when no call has a called genotype (`containsCalls` false: no calls, or `./.` only), the
//!   calls vanish and the output is `referenceModelForNoVariation(region, false)` over the whole
//!   region's finalised reads; the vanished calls' deletions (`recordDeletions` ran in
//!   `calculateGenotypes`) still go to the upstream-deletion queue;
//! - otherwise the output is, in order: the left flank's `referenceModelForNoVariation` (the
//!   finalised reads hard-clipped to the flank's padded span, empty and non-overlapping reads
//!   dropped, re-sorted: `AssemblyRegion.trim`; then the read filters), `calculateRefConfidence`
//!   over the variant span (the trimmed reference haplotype over the trimmed padded span, the
//!   realigned reads of the genotyping likelihoods, i.e. without the poorly modelled reads, and
//!   the calls inserted at their starts), and the right flank.
//!
//! A region whose events carry a `*` allele cannot be finished here: `calculateGenotypes` decides
//! whether a `*` is spurious from the run-wide upstream-deletion queue
//! (`GenotypingEngine.isVcCoveredByDeletion`), and that decision changes the region's calls,
//! `containsCalls`, the phasing of every call of the region and the call starts at which the
//! variant span's reference model skips the indel-informativeness test (so which position first
//! fills each read's cache). Such a region is a [`GvcfPending::Deferred`] item: the region stage
//! hands over everything that does not depend on the queue ([`DeferredGvcfRegion`]: the events in
//! order, the finished flanks, the whole-region fallback when it may be needed, the realigned
//! variant-span reads and the haplotypes' event maps), and the ordered stage runs the tail in
//! region order ([`DeferredGvcfRegion::finish`]).
//!
//! Under `--flow-mode ADVANCED` ([`call_region_gvcf_in`]) the region is finalised and assembled
//! as flow mode does (`finalize_region_in`, `assemble_region_keeping_reads_in`: every read's soft
//! clips reverted with `os`/`oe`, no low-quality tails clipped), `filterNonPassingReads` uses the
//! mode's `--mapping-quality-threshold-for-genotyping`, flank clips slice the flow tags, and every
//! section's model runs with GATK's flow flags ([`RefModelFlags::of`]: `flowBasedModel` true,
//! `useSoftClippedBases` false), a deferred region's variant span included
//! ([`DeferredGvcfRegion::model`]). A region that reaches genotyping is genotyped as flow VCF
//! mode genotypes it ([`genotype_trimmed_region_in`]: the flow likelihoods, the uncollapse, allele
//! filtering), with `<NON_REF>` added to each event before FRD, which treats it as a full allele.
//! An allele removed by filtering gives no call: its positions are reference sites of the variant
//! span, computed from the reads realigned to the kept haplotypes, and a region left without a
//! called genotype falls back to the whole region. The variant span's reads are the flow engine's
//! survivors (its disqualified reads dropped), realigned copies that keep `os`/`oe`; its
//! reference is the reference haplotype of the set genotyping used. A flow region whose adaptive
//! pruner stopped at its cap with tied chains is named in
//! [`GvcfRegionOutput::pruner_tied_at_cut_off`], whatever its output (deferred ones too).

use std::collections::BTreeSet;
use std::sync::Arc;

use noodles::sam;

use super::{PlVec, RefSite};
use crate::call_region::{
    finish_event, finish_genotyped_events, genotype_trimmed_region_in, records_heap_bytes,
    AnnotationOptions, FinishedCall, GenotypedRegion, PendingRecord, RegionContext,
};
use crate::calling::CallingMode;
use crate::error::HcError;
use crate::events::EventMap;
use crate::finalize::{finalize_region, finalize_region_with};
use crate::flow::read_group::FlowOrderReadGroups;
use crate::flow::EngineMode;
use crate::output_stage::{default_annotator, UpstreamDeletions};
use crate::par::ResultBytes;
use crate::phasing::phase_calls;
use crate::reads::HcRead;
use crate::refmodel::{
    ref_confidence_items_in, ref_confidence_items_of_in, RefModelFlags, RefModelItem, RefSection,
};
use crate::region_assembly::{
    assemble_region_keeping_reads, assemble_region_keeping_reads_with, filter_non_passing_reads_in,
    trim_reads_with, RegionAssembly, TrimmedAssembly,
};
use crate::regions::AssemblyRegion;
use crate::trimmer::Flank;
use crate::variant::VariantContext;

/// The largest ploidy the GVCF path supports (a [`RefSite`] holds at most 3 PLs).
pub const MAX_GVCF_PLOIDY: usize = 2;

/// The one ploidy physical phasing runs at (`HomoSapiensConstants.DEFAULT_PLOIDY`): any other
/// turns it off (HaplotypeCallerEngine.java:378-381).
pub const PHYSICAL_PHASING_PLOIDY: usize = 2;

/// One item of a region's GVCF output, in output order.
#[derive(Debug)]
pub enum GvcfPending {
    /// A reference-confidence site.
    Site(RefSite),
    /// A call finished by the region stage (its QD is [`crate::call_region::QdValue::None`]:
    /// GVCF mode has no QD annotation). Boxed: a region's output is mostly sites, and an unboxed
    /// call would make every item six times a site's size.
    Finished(Box<FinishedCall>),
    /// The deletions `recordDeletions` added for a call that is not output (a region whose calls
    /// vanish because none has a called genotype): the queue records them, nothing is written.
    Deletions {
        contig: usize,
        start: i32,
        sizes: Vec<i32>,
    },
    /// The region stage failed here: the ordered stage raises the error when it reaches it.
    /// Boxed, as [`GvcfPending::Finished`], so that it does not widen every site item.
    Failed(Box<HcError>),
    /// A region whose events carry a `*` allele: the ordered stage finishes it
    /// ([`DeferredGvcfRegion::finish`]) and feeds the items it gives to the combiner. Its
    /// deletions are recorded by the finish, in event order.
    Deferred(Box<DeferredGvcfRegion>),
}

/// The variant span's reference-model inputs (`calculateRefConfidence` in `callRegion`): the
/// trimmed region's span and padded span, the trimmed reference haplotype's bases and the
/// genotyping likelihoods' reads realigned to their best haplotype (without the poorly modelled
/// reads).
#[derive(Debug)]
struct VariantSpan {
    contig: usize,
    span: (i32, i32),
    padded_span: (i32, i32),
    ref_bases: Vec<u8>,
    reads: Vec<Arc<HcRead>>,
}

impl VariantSpan {
    fn section(&self) -> RefSection<'_> {
        RefSection {
            contig: self.contig,
            span: self.span,
            padded_span: self.padded_span,
            ref_bases: &self.ref_bases,
            reads: &self.reads,
        }
    }
}

/// The tail of a region whose events carry a `*` allele, everything of it that does not depend
/// on the upstream-deletion queue. GATK computes the flanks and the fallback after the events,
/// so their errors are kept here and raised only where GATK would reach them.
#[derive(Debug)]
pub struct DeferredGvcfRegion {
    /// The events in order: calls the region stage finished (no `*`; unphased), events with `*`
    /// (`Deferred`), and the first failure, if any, last.
    records: Vec<PendingRecord>,
    /// The genotyping haplotypes' event maps (physical phasing).
    event_maps: Vec<EventMap>,
    ploidy: usize,
    options: AnnotationOptions,
    /// `referenceModelForNoVariation` of the left and right flanks (used when some call has a
    /// called genotype).
    left_flank: Result<Vec<GvcfPending>, HcError>,
    right_flank: Result<Vec<GvcfPending>, HcError>,
    /// `referenceModelForNoVariation(region, false)` (used when no call has a called genotype);
    /// None when a finished call already has one, so the fallback cannot be needed.
    fallback: Option<Result<Vec<GvcfPending>, HcError>>,
    variant_span: VariantSpan,
    /// The run's reference-model flags ([`RefModelFlags::of`] its mode), for the variant span.
    model: RefModelFlags,
}

impl DeferredGvcfRegion {
    /// The reference-model flags the region's variant span is finished with: the run's
    /// ([`RefModelFlags::of`] its mode).
    pub fn model(&self) -> RefModelFlags {
        self.model
    }

    /// The same region finished with the model's flags `model` (tests: a flow region finished
    /// with [`RefModelFlags::NORMAL`] shows what the flags change).
    #[doc(hidden)]
    pub fn with_model(self, model: RefModelFlags) -> Self {
        DeferredGvcfRegion { model, ..self }
    }

    /// The rest of `callRegion` for the region, against the run's upstream-deletion queue
    /// `deletions` (in region order): per event in order, a finished call's deletions recorded,
    /// an event with `*` through `calculateGenotypes` with the live queue (its deletions
    /// recorded, then annotated and trimmed as in the region stage); the first failure raised
    /// in its place; then phasing, `containsCalls`, and the region's reference-confidence items
    /// with the calls in place (flanks and variant span), or the whole-region fallback. The
    /// items are sites and calls only (every deletion is already recorded).
    pub fn finish(self, deletions: &mut UpstreamDeletions) -> Result<Vec<GvcfPending>, HcError> {
        let DeferredGvcfRegion {
            records,
            event_maps,
            ploidy,
            options,
            left_flank,
            right_flank,
            fallback,
            variant_span,
            model,
        } = self;
        let mut annotate = default_annotator(ploidy, options);
        let mut calls = Vec::new();
        for record in records {
            let call = match record {
                PendingRecord::Finished(call) => call,
                PendingRecord::Deferred(event) => {
                    match finish_event(&event, ploidy, deletions, &mut annotate)? {
                        Some(call) => call,
                        None => continue,
                    }
                }
                PendingRecord::Failed(e) => return Err(e),
            };
            // recordDeletions(vc, outputAlleles), in calculateGenotypes
            deletions.record(call.call_contig, call.call_start, &call.deletion_sizes);
            calls.push(call);
        }
        match region_tail(calls, &event_maps, ploidy)? {
            // the calls' deletions are recorded above
            RegionTail::Vanished(_) => fallback.unwrap_or_else(|| {
                Err(HcError::Internal(
                    "a deferred region without a called finished call has no fallback".to_owned(),
                ))
            }),
            RegionTail::Calls(calls) => {
                let mut items = left_flank?;
                items.extend(variant_span_items(&variant_span, calls, ploidy, model)?);
                items.extend(right_flank?);
                Ok(items)
            }
        }
    }
}

/// The region's calls after phasing, and whether `containsCalls` holds for them.
enum RegionTail {
    /// No call has a called genotype: the calls vanish (their deletions stay recorded).
    Vanished(Vec<FinishedCall>),
    Calls(Vec<FinishedCall>),
}

/// The end of `assignGenotypeLikelihoods` and `callRegion`'s `containsCalls` for the region's
/// calls in order: at ploidy 2 the calls physically phased, then the test.
fn region_tail(
    calls: Vec<FinishedCall>,
    event_maps: &[EventMap],
    ploidy: usize,
) -> Result<RegionTail, HcError> {
    let calls = if ploidy == PHYSICAL_PHASING_PLOIDY {
        phase_finished_calls(calls, event_maps)?
    } else {
        calls
    };
    Ok(if contains_calls(calls.iter().map(|c| &c.vc)) {
        RegionTail::Calls(calls)
    } else {
        RegionTail::Vanished(calls)
    })
}

/// `calculateRefConfidence` over the variant span with `calls` (in order) inserted at their
/// starts, the model's flags `model`.
fn variant_span_items(
    span: &VariantSpan,
    calls: Vec<FinishedCall>,
    ploidy: usize,
    model: RefModelFlags,
) -> Result<Vec<GvcfPending>, HcError> {
    let items_of_span = ref_confidence_items_of_in(&span.section(), &calls, ploidy, model)?;
    let starts: Vec<i32> = calls.iter().map(|c| c.vc.start).collect();
    let mut slots: Vec<Option<FinishedCall>> = calls.into_iter().map(Some).collect();
    let mut items = Vec::with_capacity(items_of_span.len());
    for item in items_of_span {
        items.push(match item {
            RefModelItem::Site { site, .. } => GvcfPending::Site(site),
            RefModelItem::Call(k) => {
                let call = slots[k].take().ok_or_else(|| {
                    HcError::Internal(format!("call {k} of the region is output twice"))
                })?;
                GvcfPending::Finished(Box::new(call))
            }
        });
    }
    if let Some(k) = slots.iter().position(Option::is_some) {
        return Err(HcError::Internal(format!(
            "the call at {} does not start within the variant span {}-{}",
            starts[k], span.span.0, span.span.1
        )));
    }
    Ok(items)
}

/// The GVCF region stage's output for one region.
#[derive(Debug, Default)]
pub struct GvcfRegionOutput {
    pub items: Vec<GvcfPending>,
    /// Flow mode: the region's contig, start and end (its active span) when the adaptive pruner
    /// stopped at its variant cap with tied chains queued on one of its graphs, as
    /// [`crate::call_region::RegionCalls::pruner_tied_at_cut_off`]; `None` otherwise and in
    /// normal mode.
    pub pruner_tied_at_cut_off: Option<(usize, i32, i32)>,
}

/// Its own size, its items' storage and their boxed parts: a finished call as in VCF mode, a
/// deferred region's records (as in VCF mode), flanks, fallback and variant span.
impl ResultBytes for GvcfRegionOutput {
    fn result_bytes(&self) -> usize {
        size_of::<Self>() + items_heap_bytes(&self.items)
    }
}

/// An estimate of the heap GVCF items hold ([`ResultBytes`]): their storage and their boxed
/// parts, a finished call as in VCF mode ([`FinishedCall::estimated_bytes`]), a deferred region
/// as [`DeferredGvcfRegion::estimated_bytes`] says.
fn items_heap_bytes(items: &Vec<GvcfPending>) -> usize {
    let owned: usize = items
        .iter()
        .map(|item| match item {
            GvcfPending::Site(_) => 0,
            GvcfPending::Finished(call) => call.estimated_bytes(),
            GvcfPending::Deletions { sizes, .. } => sizes.capacity() * size_of::<i32>(),
            GvcfPending::Failed(_) => size_of::<HcError>(),
            GvcfPending::Deferred(region) => region.estimated_bytes(),
        })
        .sum();
    items.capacity() * size_of::<GvcfPending>() + owned
}

impl DeferredGvcfRegion {
    /// An estimate of the bytes the region holds ([`ResultBytes`]): its size, its records as in
    /// VCF mode ([`records_heap_bytes`]), the items of its flanks and fallback, its event maps'
    /// storage, and its variant span's reference and 16 bytes per read.
    fn estimated_bytes(&self) -> usize {
        let section =
            |items: &Result<Vec<GvcfPending>, HcError>| items.as_ref().map_or(0, items_heap_bytes);
        let span = &self.variant_span;
        size_of::<Self>()
            + records_heap_bytes(&self.records)
            + section(&self.left_flank)
            + section(&self.right_flank)
            + self.fallback.as_ref().map_or(0, section)
            + self.event_maps.capacity() * size_of::<EventMap>()
            + span.ref_bases.capacity()
            + 16 * span.reads.len()
    }
}

/// `callRegion` in GVCF mode for `region` (see the module documentation). `header` is the reads
/// header; `ploidy` is `--sample-ploidy` (1 or 2); `options` the annotations (GVCF set). A
/// region whose genotyped events carry a `*` allele is one [`GvcfPending::Deferred`] item.
/// GATK's exceptions are errors (the first in event order; in a deferred region, the ordered
/// stage raises them).
pub fn call_region_gvcf(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
) -> Result<GvcfRegionOutput, HcError> {
    call_region_gvcf_with(region, header, ploidy, options, &RegionContext::serial())
}

/// [`call_region_gvcf`] in the context `ctx` (the run's helpers): the same output.
pub fn call_region_gvcf_with(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
    ctx: &RegionContext<'_>,
) -> Result<GvcfRegionOutput, HcError> {
    if region.reads.is_empty() {
        // Not active, or no reads here: referenceModelForNoVariation(region, true) over no reads.
        return Ok(no_read_output(region, ploidy));
    }
    if !region.span.active {
        // Not active so nothing to do!
        let reads = finalize_region(region)?;
        return reference_model_for_no_variation(region, reads, ploidy);
    }
    let Some(mut ra) = assemble_region_keeping_reads(region, header)? else {
        return Err(HcError::Internal(
            "an active region with reads was not assembled".to_owned(),
        ));
    };
    if let Some(t) = ra.trimmed.take_if(|t| t.reaches_genotyping) {
        return call_genotyped_region(region, header, ra, t, ploidy, options, NORMAL_SECTIONS, ctx);
    }
    // Trimming found no variation; or no variation / no reads after the filters
    // (referenceModelForNoVariation(region, false): the region was finalised by assembleReads).
    let reads = std::mem::take(&mut ra.untrimmed.region_reads);
    reference_model_for_no_variation(region, reads, ploidy)
}

/// [`call_region_gvcf_with`] in `mode`. `Normal` is [`call_region_gvcf_with`]. Under `Flow`
/// (see the module documentation) an inactive region is finalised in flow mode and goes to
/// [`reference_model_for_no_variation_in`]; an active one is assembled in flow mode (its
/// read-group errors are raised there), and when trimming finds no variation, or none reaches
/// genotyping, its finalised reads go to [`reference_model_for_no_variation_in`]. A region that
/// reaches genotyping is genotyped with the flow likelihoods and `<NON_REF>` (FRD treating it as
/// a full allele, allele filtering before it), and its sections (flanks, variant span, fallback,
/// a deferred region's tail) all use the flow model. A region without reads gives
/// [`no_read_output`], as in normal mode (every flag is moot without reads).
pub fn call_region_gvcf_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
    mode: &EngineMode,
    ctx: &RegionContext<'_>,
) -> Result<GvcfRegionOutput, HcError> {
    if mode.flow().is_none() {
        return call_region_gvcf_with(region, header, ploidy, options, ctx);
    }
    if region.reads.is_empty() {
        // Not active, or no reads here: referenceModelForNoVariation(region, true) over no reads.
        return Ok(no_read_output(region, ploidy));
    }
    // the header's flow-order read groups, for the region's finalisation, trimming and flanks:
    // the run's, or built here once for the region
    let built;
    let groups = match ctx.flow_groups {
        Some(groups) => groups,
        None => {
            built = FlowOrderReadGroups::from_header(header);
            &built
        }
    };
    if !region.span.active {
        // Not active so nothing to do!
        let reads = finalize_region_with(region, mode, groups)?;
        return reference_model_for_no_variation_in(region, reads, ploidy, mode);
    }
    let Some(mut ra) = assemble_region_keeping_reads_with(region, header, mode, Some(groups))?
    else {
        return Err(HcError::Internal(
            "an active region with reads was not assembled".to_owned(),
        ));
    };
    let tied = ra
        .flow
        .as_ref()
        .is_some_and(|f| f.pruner_tied_at_cut_off)
        .then_some((region.span.contig, region.span.start, region.span.end));
    if let Some(t) = ra.trimmed.take_if(|t| t.reaches_genotyping) {
        let sections = SectionMode {
            mode,
            groups: Some(groups),
        };
        let mut out = call_genotyped_region(region, header, ra, t, ploidy, options, sections, ctx)?;
        out.pruner_tied_at_cut_off = tied;
        return Ok(out);
    }
    // Trimming found no variation; or no variation / no reads after the filters
    // (referenceModelForNoVariation(region, false): the region was finalised by assembleReads).
    let reads = std::mem::take(&mut ra.untrimmed.region_reads);
    let mut out = reference_model_for_no_variation_in(region, reads, ploidy, mode)?;
    out.pruner_tied_at_cut_off = tied;
    Ok(out)
}

/// `callRegion` from the likelihoods on, for a region of assembly `ra` whose trimmed set `t`
/// (taken out of `ra`) reaches genotyping, in `sections.mode` (`header` is the reads header, the
/// flow likelihoods' read groups). A region with an event carrying `*` is handed to the ordered
/// stage ([`GvcfPending::Deferred`]); otherwise its first failure in event order is the error.
/// Every section (flanks, variant span, whole-region fallback) runs in `sections`.
#[allow(clippy::too_many_arguments)]
fn call_genotyped_region(
    region: &AssemblyRegion,
    header: &sam::Header,
    mut ra: RegionAssembly,
    t: TrimmedAssembly,
    ploidy: usize,
    options: AnnotationOptions,
    sections: SectionMode<'_>,
    ctx: &RegionContext<'_>,
) -> Result<GvcfRegionOutput, HcError> {
    let mode = sections.mode;
    // realigned: changeEvidence(realignReadsToTheirBestHaplotype(...)), the genotyping
    // likelihoods' reads (without the poorly modelled ones: PairHMM's, or the flow engine's
    // disqualified reads) realigned; the variant span's pileups read these. A realigned read is
    // a copy that keeps the finalised read's tags, `os`/`oe` among them.
    let GenotypedRegion {
        realigned,
        events,
        failed,
        event_maps,
        ref_bases,
        ..
    } = genotype_trimmed_region_in(
        region,
        header,
        &ra,
        &t,
        ploidy,
        CallingMode::Gvcf,
        mode,
        ctx,
    )?;
    // calculateRefConfidence(assemblyResult.getReferenceHaplotype(), calledHaplotypes, ...):
    // the reference haplotype of the set genotyping used (flow mode's uncollapsed set keeps the
    // trimmed reference's bases), which calledHaplotypes must contain
    if ref_bases != t.haplotypes[t.ref_index].bases {
        return Err(HcError::Internal(
            "the genotyped haplotypes' reference differs from the trimmed reference haplotype"
                .to_owned(),
        ));
    }
    let records = finish_genotyped_events(events, failed, ploidy, options)?.records;
    let model = RefModelFlags::of(mode);
    let variant_span = VariantSpan {
        contig: region.span.contig,
        span: t.span,
        padded_span: t.padded_span,
        ref_bases,
        reads: realigned,
    };
    let trim = ra.trim;
    if records
        .iter()
        .any(|r| matches!(r, PendingRecord::Deferred(_)))
    {
        // GATK computes the flanks and the fallback after the events (errors kept for then)
        let finalised = &ra.untrimmed.region_reads;
        let flank = |f: Option<Flank>| match f {
            Some(f) => flank_reference_model(region, finalised, f, ploidy, sections),
            None => Ok(Vec::new()),
        };
        let (left_flank, right_flank) = (flank(trim.left_flank), flank(trim.right_flank));
        let finished_call_is_called = records.iter().any(|r| match r {
            PendingRecord::Finished(c) => contains_calls([&c.vc]),
            _ => false,
        });
        let fallback = (!finished_call_is_called).then(|| {
            let reads = std::mem::take(&mut ra.untrimmed.region_reads);
            reference_model_for_no_variation_in(region, reads, ploidy, mode).map(|o| o.items)
        });
        let deferred = DeferredGvcfRegion {
            records,
            event_maps,
            ploidy,
            options,
            left_flank,
            right_flank,
            fallback,
            variant_span,
            model,
        };
        return Ok(GvcfRegionOutput {
            items: vec![GvcfPending::Deferred(Box::new(deferred))],
            ..Default::default()
        });
    }
    let mut calls: Vec<FinishedCall> = Vec::with_capacity(records.len());
    for record in records {
        match record {
            PendingRecord::Finished(call) => calls.push(call),
            PendingRecord::Failed(e) => return Err(e),
            PendingRecord::Deferred(_) => {
                return Err(HcError::Internal(
                    "a region with a `*` event was not deferred".to_owned(),
                ))
            }
        }
    }

    let calls = match region_tail(calls, &event_maps, ploidy)? {
        RegionTail::Vanished(calls) => {
            // No call has a called genotype: the calls vanish, the whole region is reference
            // model (referenceModelForNoVariation(region, false)); their deletions stay recorded.
            let mut items: Vec<GvcfPending> = calls
                .into_iter()
                .map(|c| GvcfPending::Deletions {
                    contig: c.call_contig,
                    start: c.call_start,
                    sizes: c.deletion_sizes,
                })
                .collect();
            let reads = std::mem::take(&mut ra.untrimmed.region_reads);
            items.extend(reference_model_for_no_variation_in(region, reads, ploidy, mode)?.items);
            return Ok(GvcfRegionOutput {
                items,
                ..Default::default()
            });
        }
        RegionTail::Calls(calls) => calls,
    };

    let finalised = &ra.untrimmed.region_reads;
    let mut items = Vec::new();
    // the left-flanking non-variant section, then the variant-containing section, then the
    // right flank
    if let Some(flank) = trim.left_flank {
        items.extend(flank_reference_model(
            region, finalised, flank, ploidy, sections,
        )?);
    }
    items.extend(variant_span_items(&variant_span, calls, ploidy, model)?);
    if let Some(flank) = trim.right_flank {
        items.extend(flank_reference_model(
            region, finalised, flank, ploidy, sections,
        )?);
    }
    Ok(GvcfRegionOutput {
        items,
        ..Default::default()
    })
}

/// `phaseCalls(returnCalls, calledHaplotypes)` at the end of `assignGenotypeLikelihoods`
/// (HaplotypeCallerGenotypingEngine.java:290), on the region's finished calls: the called
/// haplotypes are every call's [`FinishedCall::called_haplotypes`]; `event_maps` are the
/// haplotypes' event maps.
fn phase_finished_calls(
    mut calls: Vec<FinishedCall>,
    event_maps: &[EventMap],
) -> Result<Vec<FinishedCall>, HcError> {
    let called: BTreeSet<usize> = calls
        .iter()
        .flat_map(|c| c.called_haplotypes.iter().copied())
        .collect();
    // the contexts moved out (an empty context left behind) and the phased ones moved back
    let vcs: Vec<VariantContext> = calls
        .iter_mut()
        .map(|c| std::mem::replace(&mut c.vc, empty_context()))
        .collect();
    let phased = phase_calls(vcs, &called, event_maps)?;
    if phased.len() != calls.len() {
        return Err(HcError::Internal(format!(
            "phasing returned {} calls for {}",
            phased.len(),
            calls.len()
        )));
    }
    for (c, vc) in calls.iter_mut().zip(phased) {
        c.vc = vc;
    }
    Ok(calls)
}

/// A context without alleles, the placeholder a call holds while phasing has its context.
fn empty_context() -> VariantContext {
    VariantContext {
        contig: 0,
        start: 0,
        end: 0,
        alleles: Vec::new(),
        genotype: None,
        info: Default::default(),
        qual: None,
        filters: None,
    }
}

/// `HaplotypeCallerEngine.containsCalls`: some call's genotype is called (not all its alleles
/// no-call).
fn contains_calls<'a>(calls: impl IntoIterator<Item = &'a VariantContext>) -> bool {
    calls.into_iter().any(|vc| {
        vc.genotype
            .as_ref()
            .is_some_and(|g| g.alleles.iter().any(Option::is_some))
    })
}

/// How a region's reference-model sections treat their reads in the run's mode: `mode` (the
/// model's flags and `filterNonPassingReads`' MQ threshold) and, in flow mode, the header's
/// flow-order read groups, whose reads' flank clips slice their flow tags.
#[derive(Clone, Copy)]
struct SectionMode<'a> {
    mode: &'a EngineMode,
    groups: Option<&'a FlowOrderReadGroups>,
}

/// Normal mode's sections: today's read filters, clips and model.
const NORMAL_SECTIONS: SectionMode<'static> = SectionMode {
    mode: &EngineMode::Normal,
    groups: None,
};

/// `referenceModelForNoVariation(flank, false)` for a flank of `region` whose finalised reads are
/// `finalised`: the flank region of `AssemblyRegion.trim(flank, padding)` (the reads
/// hard-clipped to the flank's padded span, empty and non-overlapping reads dropped, sorted; in
/// flow mode the clips slice the flow tags of a read in `sections.groups`), then the read filters
/// and the model over the flank, in `sections.mode`.
fn flank_reference_model(
    region: &AssemblyRegion,
    finalised: &[HcRead],
    flank: Flank,
    ploidy: usize,
    sections: SectionMode<'_>,
) -> Result<Vec<GvcfPending>, HcError> {
    let reads = trim_reads_with(finalised, flank.padded_span, sections.groups)?;
    Ok(section_reference_model(
        region,
        flank.span,
        flank.padded_span,
        reads,
        ploidy,
        sections.mode,
    )?
    .items)
}

/// `referenceModelForNoVariation` for `region` whose finalised reads are `reads`:
/// `filterNonPassingReads`, then `calculateRefConfidence` over the region's span (the reference
/// haplotype over its padded span, the dummy read map of the remaining reads, no calls). This is
/// normal mode's, [`reference_model_for_no_variation_in`] with [`EngineMode::Normal`].
pub fn reference_model_for_no_variation(
    region: &AssemblyRegion,
    reads: Vec<HcRead>,
    ploidy: usize,
) -> Result<GvcfRegionOutput, HcError> {
    reference_model_for_no_variation_in(region, reads, ploidy, &EngineMode::Normal)
}

/// [`reference_model_for_no_variation`] in `mode`: `filterNonPassingReads` with the mode's
/// `--mapping-quality-threshold-for-genotyping` ([`EngineMode::genotyping_min_mq`]), then the
/// model with the mode's flags ([`RefModelFlags::of`]).
pub fn reference_model_for_no_variation_in(
    region: &AssemblyRegion,
    reads: Vec<HcRead>,
    ploidy: usize,
    mode: &EngineMode,
) -> Result<GvcfRegionOutput, HcError> {
    section_reference_model(
        region,
        (region.span.start, region.span.end),
        (region.padded_start, region.padded_end),
        reads,
        ploidy,
        mode,
    )
}

/// `referenceModelForNoVariation` of a section of `region` (the region itself or one of its
/// flanks) with span `span`, padded span `padded_span` and reads `reads`, in `mode`.
fn section_reference_model(
    region: &AssemblyRegion,
    span: (i32, i32),
    padded_span: (i32, i32),
    mut reads: Vec<HcRead>,
    ploidy: usize,
    mode: &EngineMode,
) -> Result<GvcfRegionOutput, HcError> {
    filter_non_passing_reads_in(&mut reads, mode.genotyping_min_mq());
    let reads: Vec<Arc<HcRead>> = reads.into_iter().map(Arc::new).collect();
    let ref_bases = padded_reference(region, padded_span)?;
    let section = RefSection {
        contig: region.span.contig,
        span,
        padded_span,
        ref_bases,
        reads: &reads,
    };
    let items = ref_confidence_items_in(&section, &[], ploidy, RefModelFlags::of(mode))?
        .into_iter()
        .map(|item| match item {
            RefModelItem::Site { site, .. } => Ok(GvcfPending::Site(site)),
            RefModelItem::Call(_) => Err(HcError::Internal(
                "the reference model returned a call without calls".to_owned(),
            )),
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(GvcfRegionOutput {
        items,
        ..Default::default()
    })
}

/// The reference over `padded_span` of the region's contig (`createReferenceHaplotype(region,
/// paddedSpan)`).
fn padded_reference(region: &AssemblyRegion, padded_span: (i32, i32)) -> Result<&[u8], HcError> {
    let (start, end) = padded_span;
    if start < 1 || end < start || end as usize > region.contig_ref.len() {
        return Err(HcError::Internal(format!(
            "the padded span {start}-{end} is not within the region's contig reference of {} \
             bases",
            region.contig_ref.len()
        )));
    }
    Ok(&region.contig_ref[(start - 1) as usize..end as usize])
}

/// The output of a region without reads: one site per position of its span, `ploidy` × REF with
/// PLs all 0, GQ 0 and DP 0, the reference base from the region's contig reference. Equal to
/// `referenceModelForNoVariation` over no reads; an error (a ploidy outside 1..=2, a span outside
/// the reference) is the output's one [`GvcfPending::Failed`] item.
pub fn no_read_output(region: &AssemblyRegion, ploidy: usize) -> GvcfRegionOutput {
    match no_read_sites(region, ploidy) {
        Ok(items) => GvcfRegionOutput {
            items,
            ..Default::default()
        },
        Err(e) => GvcfRegionOutput {
            items: vec![GvcfPending::Failed(Box::new(e))],
            ..Default::default()
        },
    }
}

fn no_read_sites(region: &AssemblyRegion, ploidy: usize) -> Result<Vec<GvcfPending>, HcError> {
    if !(1..=MAX_GVCF_PLOIDY).contains(&ploidy) {
        return Err(HcError::Usage(format!(
            "the reference-confidence model supports ploidy 1 or 2, not {ploidy}"
        )));
    }
    let (start, end) = (region.span.start, region.span.end);
    if start < 1 || end < start || end as usize > region.contig_ref.len() {
        return Err(HcError::Internal(format!(
            "the region span {start}-{end} is not within the region's contig reference of {} \
             bases",
            region.contig_ref.len()
        )));
    }
    let pl = PlVec::from_slice(&[0; MAX_GVCF_PLOIDY + 1][..=ploidy]).expect("at most 3 PLs");
    Ok((start..=end)
        .map(|pos| {
            GvcfPending::Site(RefSite {
                contig: region.span.contig,
                pos,
                // Allele.create(refBase, true) upper-cases.
                ref_base: region.contig_ref[(pos - 1) as usize].to_ascii_uppercase(),
                ploidy: ploidy as u8,
                pl,
                gq: 0,
                dp: 0,
            })
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::profile::RegionSpan;

    fn region(active: bool, start: i32, end: i32, contig_ref: &[u8]) -> AssemblyRegion {
        let span = RegionSpan {
            contig: 0,
            start,
            end,
            active,
        };
        AssemblyRegion::with_reference(span, span.contig, Arc::from(contig_ref.to_vec()))
    }

    fn sites(out: &GvcfRegionOutput) -> Vec<RefSite> {
        out.items
            .iter()
            .map(|i| match i {
                GvcfPending::Site(s) => *s,
                other => panic!("{other:?}"),
            })
            .collect()
    }

    /// The no-read fast path equals `referenceModelForNoVariation` over no reads, at both
    /// ploidies, for inactive and active regions, at a contig edge, over N and lower-case bases.
    #[test]
    fn no_read_fast_path_equals_the_full_model() {
        let contig: Vec<u8> = b"ACGTNNNNacgtRYACGTTTGCA".repeat(40);
        for ploidy in 1..=2 {
            for (active, start, end) in [(false, 1, 300), (true, 150, 420), (false, 700, 920)] {
                let r = region(active, start, end, &contig);
                let fast = no_read_output(&r, ploidy);
                let full = reference_model_for_no_variation(&r, Vec::new(), ploidy).unwrap();
                assert_eq!(sites(&fast), sites(&full), "{ploidy} {start}-{end}");
                assert_eq!(fast.items.len(), (end - start + 1) as usize);
                let header = sam::Header::default();
                let staged =
                    call_region_gvcf(&r, &header, ploidy, AnnotationOptions::default()).unwrap();
                assert_eq!(sites(&staged), sites(&full));
            }
        }
        let r = region(false, 1, 3, b"ACGT");
        let s = sites(&no_read_output(&r, 2));
        assert_eq!(s[0].pl.as_slice(), [0, 0, 0]);
        assert_eq!((s[0].gq, s[0].dp, s[0].ploidy), (0, 0, 2));
        assert_eq!(sites(&no_read_output(&r, 1))[2].pl.as_slice(), [0, 0]);
    }

    /// `containsCalls`: a call with a called genotype (any allele called, as htsjdk's
    /// `isCalled`); no calls, `./.` calls and calls without a genotype are not.
    #[test]
    fn contains_calls_needs_a_called_allele() {
        use crate::variant::{Allele, Genotype};
        let call = |gt: Option<Vec<Option<usize>>>| {
            let mut vc = VariantContext::new(
                0,
                10,
                10,
                vec![
                    Allele::create(b"A", true).unwrap(),
                    Allele::create(b"C", false).unwrap(),
                    Allele::create(b"<NON_REF>", false).unwrap(),
                ],
            )
            .unwrap();
            vc.genotype = gt.map(|alleles| Genotype {
                alleles,
                ..Default::default()
            });
            vc
        };
        assert!(!contains_calls(&[]));
        assert!(!contains_calls(&[call(None), call(Some(vec![None, None]))]));
        assert!(!contains_calls(&[call(Some(vec![None]))]));
        assert!(contains_calls(&[
            call(Some(vec![None, None])),
            call(Some(vec![Some(0), Some(0)]))
        ]));
        assert!(contains_calls(&[call(Some(vec![Some(0)]))]));
        assert!(contains_calls(&[call(Some(vec![None, Some(1)]))]));
    }

    /// A deferred region's finished call: a deletion `ACG>A` at `start` with genotype `gt`.
    fn deletion_call(start: i32, gt: Vec<Option<usize>>) -> FinishedCall {
        use crate::variant::{Allele, Genotype};
        let mut vc = VariantContext::new(
            0,
            start,
            start + 2,
            vec![
                Allele::create(b"ACG", true).unwrap(),
                Allele::create(b"A", false).unwrap(),
                Allele::create(b"<NON_REF>", false).unwrap(),
            ],
        )
        .unwrap();
        vc.genotype = Some(Genotype {
            alleles: gt,
            ..Default::default()
        });
        FinishedCall {
            vc,
            // the deletion, and the <NON_REF> pseudo-deletion
            deletion_sizes: vec![2, 3],
            call_contig: 0,
            call_start: start,
            qd: crate::call_region::QdValue::None,
            called_haplotypes: Vec::new(),
        }
    }

    fn site_at(pos: i32) -> GvcfPending {
        GvcfPending::Site(RefSite {
            contig: 0,
            pos,
            ref_base: b'A',
            ploidy: 1,
            pl: PlVec::from_slice(&[0, 30]).unwrap(),
            gq: 30,
            dp: 10,
        })
    }

    fn deferred(
        records: Vec<PendingRecord>,
        fallback: Option<Result<Vec<GvcfPending>, HcError>>,
    ) -> DeferredGvcfRegion {
        DeferredGvcfRegion {
            records,
            event_maps: Vec::new(),
            ploidy: 1,
            options: AnnotationOptions {
                gvcf: true,
                ..Default::default()
            },
            left_flank: Err(HcError::Internal("left flank".into())),
            right_flank: Ok(vec![site_at(90)]),
            fallback,
            variant_span: VariantSpan {
                contig: 0,
                span: (10, 20),
                padded_span: (1, 30),
                ref_bases: b"A".repeat(30),
                reads: Vec::new(),
            },
            model: RefModelFlags::NORMAL,
        }
    }

    /// A deferred region whose calls all vanish (`containsCalls` false: a `./.` deletion) gives
    /// the whole-region fallback, never reaching the flanks (whose error GATK would not raise),
    /// and its calls' deletions (the `<NON_REF>` pseudo-deletion included) stay recorded, in
    /// event order, for the `*` alleles of later regions.
    #[test]
    fn a_deferred_region_whose_calls_vanish_keeps_their_deletions() {
        let mut queue = UpstreamDeletions::new();
        let region = deferred(
            vec![
                PendingRecord::Finished(deletion_call(12, vec![None])),
                PendingRecord::Finished(deletion_call(15, vec![None])),
            ],
            Some(Ok(vec![site_at(10), site_at(11)])),
        );
        let items = region.finish(&mut queue).unwrap();
        assert_eq!(items.len(), 2);
        assert!(items.iter().all(|i| matches!(i, GvcfPending::Site(_))));
        // the second call's record polls the first's deletion ending before it (12-14)
        let mut ends: Vec<(i32, i32)> = queue.entries().iter().map(|d| (d.start, d.end)).collect();
        ends.sort_unstable();
        assert_eq!(ends, [(12, 15), (15, 17), (15, 18)]);
        assert!(queue.is_vc_covered_by_deletion(0, 18));
        assert!(!queue.is_vc_covered_by_deletion(0, 19));

        // a vanished region always has its fallback; its absence is an internal error
        let region = deferred(
            vec![PendingRecord::Finished(deletion_call(12, vec![None]))],
            None,
        );
        let e = region.finish(&mut UpstreamDeletions::new()).unwrap_err();
        assert!(matches!(e, HcError::Internal(_)), "{e}");
    }

    /// A deferred region with a called call goes on to its flanks: the left flank's error comes
    /// before anything of the variant span (GATK computes the left flank first); the event
    /// failure comes before both, after the deletions of the calls before it are recorded.
    #[test]
    fn deferred_region_errors_come_in_gatk_order() {
        let mut queue = UpstreamDeletions::new();
        let region = deferred(
            vec![PendingRecord::Finished(deletion_call(12, vec![Some(1)]))],
            None,
        );
        let e = region.finish(&mut queue).unwrap_err();
        assert_eq!(
            e.to_string(),
            HcError::Internal("left flank".into()).to_string()
        );
        assert_eq!(queue.len(), 2);

        let mut queue = UpstreamDeletions::new();
        let region = deferred(
            vec![
                PendingRecord::Finished(deletion_call(12, vec![Some(1)])),
                PendingRecord::Failed(HcError::Variant("event".into())),
            ],
            None,
        );
        let e = region.finish(&mut queue).unwrap_err();
        assert!(matches!(e, HcError::Variant(_)), "{e}");
        assert_eq!(queue.len(), 2);
    }

    /// A GVCF output of 300 sites is estimated at its items' storage, and at most twice that.
    #[test]
    fn a_gvcf_output_is_estimated_by_its_items() {
        let contig = b"ACGT".repeat(100);
        let out = no_read_output(&region(false, 1, 300, &contig), 2);
        assert_eq!(out.items.len(), 300);
        let item = size_of::<GvcfPending>();
        let bytes = out.result_bytes();
        assert!(
            (300 * item..=2 * 300 * item).contains(&bytes),
            "{bytes} bytes for 300 items of {item}"
        );
    }

    #[test]
    fn no_read_fast_path_errors_are_items() {
        let r = region(false, 1, 3, b"ACGT");
        let out = no_read_output(&r, 3);
        assert!(matches!(
            &out.items[..],
            [GvcfPending::Failed(e)] if matches!(**e, HcError::Usage(_))
        ));
        let r = region(false, 1, 10, b"ACGT");
        assert!(matches!(
            &no_read_output(&r, 2).items[..],
            [GvcfPending::Failed(e)] if matches!(**e, HcError::Internal(_))
        ));
    }

    /// A `*` event at `start` whose `calculateGenotypes` fails in the ordered stage: seven
    /// alternates (more than `--max-alternate-alleles` 6) at ploidy 0, which
    /// `calculateMostLikelyAlleles` refuses.
    fn failing_star_event(start: i32) -> crate::genotyping::EventCall {
        use crate::variant::Allele;
        let mut alleles = vec![Allele::create(b"A", true).unwrap(), Allele::span_del()];
        for b in [&b"C"[..], b"G", b"T", b"AC", b"AG", b"AT"] {
            alleles.push(Allele::create(b, false).unwrap());
        }
        let merged = VariantContext::new(0, start, start, alleles.clone()).unwrap();
        let pls = vec![0];
        crate::genotyping::EventCall {
            loc: start,
            merged,
            merged_allele_count_before_trimming: alleles.len(),
            allele_mapper: Vec::new(),
            relevant_overlap: (start - 2, start + 2),
            gls: crate::gatk_math::gls_from_pls(&pls),
            pls,
            read_likelihoods: crate::likelihoods::AlleleLikelihoods::new(
                alleles,
                Some(0),
                Vec::<Arc<HcRead>>::new(),
            ),
            overlapping_filtered_reads: Vec::new(),
            mode: CallingMode::Gvcf,
        }
    }

    /// A `Deferred` event that fails in the ordered stage raises its own error, ahead of the
    /// region stage's later failure (the `Failed` record after it) and of the flanks', after the
    /// deletions of the call before it are recorded, as GATK's event loop would.
    #[test]
    fn a_failing_deferred_event_comes_before_a_later_failure() {
        let mut queue = UpstreamDeletions::new();
        let mut region = deferred(
            vec![
                PendingRecord::Finished(deletion_call(12, vec![Some(1)])),
                PendingRecord::Deferred(failing_star_event(16)),
                PendingRecord::Failed(HcError::Variant("later worker failure".into())),
            ],
            None,
        );
        region.ploidy = 0;
        let e = region.finish(&mut queue).unwrap_err();
        assert!(matches!(e, HcError::Genotyping(_)), "{e}");
        assert!(e.to_string().contains("default ploidy must be > 0"), "{e}");
        assert_eq!(queue.len(), 2);
    }
}
