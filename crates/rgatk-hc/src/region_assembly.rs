// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java, AssemblyResultSet.java, AssemblyRegion.java, AlignmentUtils.java and ReadFilterLibrary.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! One assembly region through `HaplotypeCallerEngine.callRegion` (HaplotypeCallerEngine.java:
//! 754-873) in normal mode, up to the point where the region's haplotypes and reads go to the
//! PairHMM:
//!
//! 1. an inactive region, or one without reads, is not assembled (GATK emits its reference
//!    model, which normal mode drops);
//! 2. local assembly ([`assemble_reads`]) and the assembled events
//!    (`getVariationEvents(0)`; no pileup or given-allele events in normal mode);
//! 3. trimming ([`trimmer::trim`]): a region whose events all lie outside its active span stops
//!    here;
//! 4. `AssemblyRegion.trim` (the finalised reads hard-clipped to the trimmed padded span, empty
//!    and non-overlapping reads dropped, re-sorted) and `AssemblyResultSet.trimTo` (every
//!    haplotype trimmed to that span, duplicates merged with the reference winning, in
//!    `SIZE_AND_BASE_ORDER`);
//! 5. read stubs (fewer than 10 unclipped bases) removed, then `filterNonPassingReads`;
//! 6. the region reaches genotyping when the trimmed set has variation and reads remain. These
//!    are the regions whose haplotypes GATK writes to the bamout.
//!
//! The `_in` functions take the run's [`EngineMode`]. Under `--flow-mode ADVANCED` the region is
//! assembled by [`assemble_reads_in`](crate::assembler::assemble_reads_in) (the flow
//! finalisation, base gate and pruner, and the collapse size read from the header at every
//! assembled region, so its read-group errors come there), the trimmed reads' clips slice their
//! flow tags, and `filterNonPassingReads` uses the mode's
//! `--mapping-quality-threshold-for-genotyping`.

use std::sync::Arc;

use noodles::sam;

use crate::assembler::{assemble_reads_with, AssemblyResultSet};
use crate::clipping::ReadClipper;
use crate::error::HcError;
use crate::events::{variation_events, Event};
use crate::flow::collapse::FlowAssembly;
use crate::flow::read_group::FlowOrderReadGroups;
use crate::flow::EngineMode;
use crate::haplotype::Haplotype;
use crate::profile::RegionSpan;
use crate::read_order::{is_paired, mate_is_unmapped, read_coordinate_cmp, read_end, read_start};
use crate::reads::{CigarOp, HcRead};
use crate::regions::AssemblyRegion;
use crate::trimmer;

/// `AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING`.
pub const MINIMUM_READ_LENGTH_AFTER_TRIMMING: i32 = 10;
/// `HaplotypeCallerEngine.READ_LENGTH_FILTER_THRESHOLD`.
pub const READ_LENGTH_FILTER_THRESHOLD: i32 = 10;
/// `--mapping-quality-threshold-for-genotyping` default
/// (`HaplotypeCallerEngine.DEFAULT_READ_QUALITY_FILTER_THRESHOLD`).
pub const MAPPING_QUALITY_THRESHOLD: u8 = 20;

/// The region after trimming, as genotyping receives it.
#[derive(Clone, Debug)]
pub struct TrimmedAssembly {
    /// The trimmed active span (the variant span).
    pub span: (i32, i32),
    /// The trimmed padded span: the haplotypes' location and the reads' clip window.
    pub padded_span: (i32, i32),
    /// The trimmed haplotypes in `SIZE_AND_BASE_ORDER` (`getHaplotypeList()` of the trimmed set).
    pub haplotypes: Vec<Haplotype>,
    pub ref_index: usize,
    /// The reads of the trimmed region after stub removal and `filterNonPassingReads`, in
    /// `ReadCoordinateComparator` order (shared with the read likelihoods).
    pub reads: Vec<Arc<HcRead>>,
    /// The reads `filterNonPassingReads` removed (GATK's `LinkedHashSet`: first of equal reads).
    pub filtered_reads: Vec<Arc<HcRead>>,
    /// The trimmed set has variation (`isVariationPresent`) and reads remain: GATK computes
    /// likelihoods, genotypes and writes the bamout haplotypes.
    pub reaches_genotyping: bool,
}

/// What `callRegion` did with an assembled region.
#[derive(Clone, Debug)]
pub struct RegionAssembly {
    pub span: RegionSpan,
    /// The assembly result before trimming (`untrimmedAssemblyResult`). Its `region_reads` (the
    /// finalised region's reads) are emptied once trimming has used them when the region reaches
    /// genotyping in normal mode (nothing after trimming reads them there); otherwise, and always
    /// in GVCF mode ([`assemble_region_keeping_reads`]), they are kept for the reference model
    /// (the whole region, or the flanks clipped from them).
    pub untrimmed: AssemblyResultSet,
    /// `getVariationEvents(0)` of the untrimmed set, in `HAPLOTYPE_EVENT_COMPARATOR` order.
    pub events: Vec<Event>,
    /// The trimmer's result (`AssemblyRegionTrimmer.Result`): the variant span and the
    /// non-variant flanks.
    pub trim: trimmer::TrimResult,
    /// `None` when no event overlaps the active span.
    pub trimmed: Option<TrimmedAssembly>,
    /// Flow mode's record of the assembly (`None` in normal mode).
    pub flow: Option<FlowAssembly>,
}

/// `callRegion` in normal mode up to genotyping: `None` for an inactive region or one without
/// reads; otherwise the assembly, its events and, if trimming finds variation, the trimmed
/// region. `region.contig_ref` must hold the region's contig. GATK's exceptions on the way
/// (assembly, event maps, trimming that loses the reference) are errors.
pub fn assemble_region(
    region: &AssemblyRegion,
    header: &sam::Header,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble_region_with(region, header, &mut |_, _| Ok(()))
}

/// [`assemble_region`] in `mode` (`Normal` is [`assemble_region`]).
pub fn assemble_region_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(region, header, mode, None, &mut |_, _| Ok(()), false)
}

/// [`assemble_region_in`] with the header's flow-order read groups `groups`, built once by the
/// caller (`None`: built here in flow mode; unread in normal mode).
pub(crate) fn assemble_region_in_with(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
    groups: Option<&FlowOrderReadGroups>,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(region, header, mode, groups, &mut |_, _| Ok(()), false)
}

/// [`assemble_region`] for GVCF mode: the finalised region's reads
/// (`untrimmed.region_reads`) are kept even when the region reaches genotyping, as the flanks'
/// reference model and the `containsCalls` fallback read them.
pub fn assemble_region_keeping_reads(
    region: &AssemblyRegion,
    header: &sam::Header,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(
        region,
        header,
        &EngineMode::Normal,
        None,
        &mut |_, _| Ok(()),
        true,
    )
}

/// [`assemble_region_keeping_reads`] in `mode`.
pub fn assemble_region_keeping_reads_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(region, header, mode, None, &mut |_, _| Ok(()), true)
}

/// [`assemble_region_keeping_reads_in`] with the header's flow-order read groups `groups`, built
/// once by the caller (`None`: built here in flow mode; unread in normal mode).
pub(crate) fn assemble_region_keeping_reads_with(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
    groups: Option<&FlowOrderReadGroups>,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(region, header, mode, groups, &mut |_, _| Ok(()), true)
}

/// [`assemble_region`] with a hook called after local assembly and before the events and
/// trimming, as GATK writes its `--debug-assembly-region-state` haplotypes there. The hook
/// receives the region and the untrimmed assembly result; its error stops the region. It is not
/// called for an inactive region or one without reads.
pub fn assemble_region_with(
    region: &AssemblyRegion,
    header: &sam::Header,
    on_assembled: &mut dyn FnMut(&AssemblyRegion, &AssemblyResultSet) -> Result<(), HcError>,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(
        region,
        header,
        &EngineMode::Normal,
        None,
        on_assembled,
        false,
    )
}

/// [`assemble_region_with`] in `mode`.
pub fn assemble_region_with_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
    on_assembled: &mut dyn FnMut(&AssemblyRegion, &AssemblyResultSet) -> Result<(), HcError>,
) -> Result<Option<RegionAssembly>, HcError> {
    assemble(region, header, mode, None, on_assembled, false)
}

/// The region's assembly in `mode`. `groups` are the header's flow-order read groups when the
/// caller built them (once per run); `None` builds them here, once for the region
/// (finalisation and trimming), in flow mode.
fn assemble(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
    groups: Option<&FlowOrderReadGroups>,
    on_assembled: &mut dyn FnMut(&AssemblyRegion, &AssemblyResultSet) -> Result<(), HcError>,
    keep_region_reads: bool,
) -> Result<Option<RegionAssembly>, HcError> {
    if !region.span.active {
        // Not active so nothing to do!
        return Ok(None);
    }
    if region.reads.is_empty() {
        // No reads here so nothing to do!
        return Ok(None);
    }
    // the header's flow-order read groups: the caller's, or built once for the region
    // (finalisation and trimming)
    let built = match (mode.flow(), groups) {
        (Some(_), None) => Some(FlowOrderReadGroups::from_header(header)),
        _ => None,
    };
    let groups = mode.flow().and(groups.or(built.as_ref()));
    let (untrimmed, flow) = assemble_reads_with(region, header, mode, groups)?;
    on_assembled(region, &untrimmed)?;
    let reads = ReadsInMode {
        groups,
        min_mq: mode.genotyping_min_mq(),
    };
    finish_region(region, untrimmed, flow, keep_region_reads, reads).map(Some)
}

/// How trimming treats the reads in the run's mode: the flow-order read groups whose reads'
/// clips slice their flow tags (flow mode), and `filterNonPassingReads`' MQ threshold.
#[derive(Clone, Copy)]
struct ReadsInMode<'a> {
    groups: Option<&'a FlowOrderReadGroups>,
    min_mq: u8,
}

impl ReadsInMode<'_> {
    const NORMAL: ReadsInMode<'static> = ReadsInMode {
        groups: None,
        min_mq: MAPPING_QUALITY_THRESHOLD,
    };
}

/// The steps of `callRegion` after local assembly (`untrimmed` is `assemble_reads`' result for
/// `region`): the assembled events, trimming and the trimmed region. `keep_region_reads` keeps
/// the finalised reads in every case (GVCF mode).
fn finish_region(
    region: &AssemblyRegion,
    mut untrimmed: AssemblyResultSet,
    flow: Option<FlowAssembly>,
    keep_region_reads: bool,
    reads_in_mode: ReadsInMode<'_>,
) -> Result<RegionAssembly, HcError> {
    let events = variation_events(&untrimmed)?;
    let trim = trimmer::trim(region, &events)?;
    let trimmed = trim_assembly_with(region, &untrimmed, &trim, reads_in_mode)?;
    // A region that reaches genotyping holds its own (clipped) reads from here on. Otherwise
    // the finalised reads stay: GVCF mode runs the reference model over them
    // (`referenceModelForNoVariation(region, false)`), as it does over its flanks.
    if !keep_region_reads && trimmed.as_ref().is_some_and(|t| t.reaches_genotyping) {
        untrimmed.region_reads = Vec::new();
    }
    Ok(RegionAssembly {
        span: region.span,
        untrimmed,
        events,
        trim,
        trimmed,
        flow,
    })
}

impl RegionAssembly {
    /// The reference over [`RegionAssembly::padded_reference_loc`] (the untrimmed set's
    /// `getFullReferenceWithPadding`; trimming keeps it).
    pub fn full_reference_with_padding(&self) -> &[u8] {
        &self.untrimmed.full_reference_with_padding
    }

    /// The padded reference location, 1-based inclusive (`getPaddedReferenceLoc`).
    pub fn padded_reference_loc(&self) -> (i32, i32) {
        self.untrimmed.padded_reference_loc
    }
}

/// The steps of `callRegion` after trimming: `None` without variation; otherwise the trimmed
/// region (`getVariantRegion`: `AssemblyRegion.trim` over `untrimmed`'s finalised reads),
/// `untrimmed.trimTo` it, the read stubs removed, `filterNonPassingReads`, and whether the
/// region reaches genotyping.
pub fn trim_assembly(
    region: &AssemblyRegion,
    untrimmed: &AssemblyResultSet,
    trim: &trimmer::TrimResult,
) -> Result<Option<TrimmedAssembly>, HcError> {
    trim_assembly_with(region, untrimmed, trim, ReadsInMode::NORMAL)
}

fn trim_assembly_with(
    region: &AssemblyRegion,
    untrimmed: &AssemblyResultSet,
    trim: &trimmer::TrimResult,
    reads_in_mode: ReadsInMode<'_>,
) -> Result<Option<TrimmedAssembly>, HcError> {
    let (Some(variant_span), Some(trim_padded)) = (trim.variant_span, trim.padded_span) else {
        return Ok(None);
    };
    // getVariantRegion(): AssemblyRegion.trim(variantSpan, paddedSpan)
    let span = intersect((region.span.start, region.span.end), variant_span);
    let padded_span = intersect((region.padded_start, region.padded_end), trim_padded);
    let mut reads = trim_reads_with(&untrimmed.region_reads, padded_span, reads_in_mode.groups)?;
    let (haplotypes, ref_index) = trim_haplotypes(&untrimmed.haplotypes, padded_span)?;
    // trimTo: the variationPresent flag looks at the untrimmed haplotypes
    let variation_present_flag = untrimmed.haplotypes.iter().any(Haplotype::is_non_reference);

    remove_read_stubs(&mut reads);
    let filtered_reads = filter_non_passing_reads_in(&mut reads, reads_in_mode.min_mq);
    let is_variation_present = variation_present_flag && haplotypes.len() > 1;
    let reaches_genotyping = is_variation_present && !reads.is_empty();
    Ok(Some(TrimmedAssembly {
        span,
        padded_span,
        haplotypes,
        ref_index,
        reads: reads.into_iter().map(Arc::new).collect(),
        filtered_reads: filtered_reads.into_iter().map(Arc::new).collect(),
        reaches_genotyping,
    }))
}

/// `SimpleInterval.intersect` of overlapping intervals.
fn intersect(a: (i32, i32), b: (i32, i32)) -> (i32, i32) {
    (a.0.max(b.0), a.1.min(b.1))
}

/// The reads of `AssemblyRegion.trim(span, paddedSpan)`: each read hard-clipped to
/// `padded_span` (`ReadClipper.hardClipToRegion`), empty reads and reads not overlapping the
/// span dropped, sorted (stably) by `ReadCoordinateComparator`.
pub fn trim_region_reads(
    reads: &[HcRead],
    padded_span: (i32, i32),
) -> Result<Vec<HcRead>, HcError> {
    trim_reads_with(reads, padded_span, None)
}

/// [`trim_region_reads`] in `mode`: in flow mode the region clip of a read whose read group in
/// `header` has a flow order also slices its flow tags (`ReadClipper.hardClipToRegion` through
/// `hardClipAttributes`).
pub fn trim_region_reads_in(
    reads: &[HcRead],
    padded_span: (i32, i32),
    header: &sam::Header,
    mode: &EngineMode,
) -> Result<Vec<HcRead>, HcError> {
    match mode.flow() {
        None => trim_region_reads(reads, padded_span),
        Some(_) => trim_reads_with(
            reads,
            padded_span,
            Some(&FlowOrderReadGroups::from_header(header)),
        ),
    }
}

/// `AssemblyRegion.trim`'s reads, each clipped by [`ReadClipper::NORMAL`] or, given the flow
/// read groups (flow mode: [`trim_region_reads_in`] with the groups built once by the caller), by
/// a clipper that slices the flow tags of a read in one of them.
pub(crate) fn trim_reads_with(
    reads: &[HcRead],
    padded_span: (i32, i32),
    flow_groups: Option<&FlowOrderReadGroups>,
) -> Result<Vec<HcRead>, HcError> {
    let mut out = Vec::with_capacity(reads.len());
    for read in reads {
        let clipper = ReadClipper {
            flow_tags: flow_groups.is_some_and(|g| g.has_flow_order(read)),
        };
        let clipped = clipper.hard_clip_to_region(read, padded_span.0, padded_span.1)?;
        let overlaps = !clipped.is_unmapped()
            && read_start(&clipped) <= padded_span.1
            && read_end(&clipped) >= padded_span.0;
        if !crate::clipping::is_empty(&clipped) && overlaps {
            out.push(clipped);
        }
    }
    out.sort_by(read_coordinate_cmp);
    Ok(out)
}

/// `AssemblyResultSet.trimTo`'s haplotypes: every haplotype trimmed to `padded_span`
/// (`Haplotype.trim(span, true)`, so all non-reference); a haplotype that cannot be trimmed is
/// dropped, but losing the reference is an error. Haplotypes equal after trimming are merged: the
/// first stays unless a later one is the reference, which then replaces it. The reference's
/// trimmed copy is marked reference again, and the list is sorted in `SIZE_AND_BASE_ORDER`.
/// Returns the list and the reference's index.
pub fn trim_haplotypes(
    haplotypes: &[Haplotype],
    padded_span: (i32, i32),
) -> Result<(Vec<Haplotype>, usize), HcError> {
    // trimDownHaplotypes' HashMap<trimmed, original>: keys are unique by bases (all trimmed
    // haplotypes are non-reference), and the result is sorted by bases, so a Vec in insertion
    // order with the original's reference flag reproduces it.
    let mut trimmed: Vec<(Haplotype, bool)> = Vec::new();
    for h in haplotypes {
        match h.trim(padded_span.0, padded_span.1, true)? {
            Some(t) => match trimmed.iter().position(|(x, _)| *x == t) {
                Some(i) => {
                    if h.is_ref {
                        trimmed[i] = (t, true);
                    }
                }
                None => trimmed.push((t, h.is_ref)),
            },
            None if h.is_ref => {
                return Err(HcError::Assembly(
                    "trimming eliminates the reference haplotype".into(),
                ))
            }
            None => {}
        }
    }
    let mut out: Vec<Haplotype> = trimmed
        .into_iter()
        .map(|(mut t, original_is_ref)| {
            if original_is_ref {
                t.is_ref = true;
            }
            t
        })
        .collect();
    out.sort_by(Haplotype::size_and_base_cmp);
    let ref_index = out.iter().position(|h| h.is_ref).ok_or_else(|| {
        HcError::Assembly("missing reference haplotype in the trimmed set".into())
    })?;
    Ok((out, ref_index))
}

/// `AlignmentUtils.unclippedReadLength`: the read's length less its soft-clipped bases.
pub fn unclipped_read_length(read: &HcRead) -> i32 {
    let soft: u32 = read
        .cigar
        .iter()
        .filter(|(op, _)| *op == CigarOp::SoftClip)
        .map(|&(_, n)| n)
        .sum();
    read.bases.len() as i32 - soft as i32
}

/// callRegion's read stubs: reads with fewer than [`MINIMUM_READ_LENGTH_AFTER_TRIMMING`]
/// unclipped bases are removed (`List.removeAll`: every read equal to a stub goes).
pub fn remove_read_stubs(reads: &mut Vec<HcRead>) {
    let stubs: Vec<HcRead> = reads
        .iter()
        .filter(|r| unclipped_read_length(r) < MINIMUM_READ_LENGTH_AFTER_TRIMMING)
        .cloned()
        .collect();
    if !stubs.is_empty() {
        reads.retain(|r| !stubs.contains(r));
    }
}

/// `ReadFilterLibrary.MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE`.
fn mate_on_same_contig_or_no_mapped_mate(read: &HcRead) -> bool {
    !is_paired(read)
        || mate_is_unmapped(read)
        || (!read.is_unmapped() && read.mate_contig == Some(read.contig))
}

/// `HaplotypeCallerEngine.filterNonPassingReads` (HaplotypeCallerEngine.java:1136-1153): reads
/// with fewer than 10 unclipped bases, a mapping quality below 20, or a mapped mate on another
/// contig are removed from `reads`; returned once each (GATK's `LinkedHashSet`), in order.
pub fn filter_non_passing_reads(reads: &mut Vec<HcRead>) -> Vec<HcRead> {
    filter_non_passing_reads_in(reads, MAPPING_QUALITY_THRESHOLD)
}

/// [`filter_non_passing_reads`] with `--mapping-quality-threshold-for-genotyping` `min_mq`
/// ([`EngineMode::genotyping_min_mq`]: 20 in normal mode, 1 under the flow mode).
pub fn filter_non_passing_reads_in(reads: &mut Vec<HcRead>, min_mq: u8) -> Vec<HcRead> {
    let mut to_remove: Vec<HcRead> = Vec::new();
    for rec in reads.iter() {
        let fails = unclipped_read_length(rec) < READ_LENGTH_FILTER_THRESHOLD
            || rec.mapq < min_mq
            || !mate_on_same_contig_or_no_mapped_mate(rec);
        if fails && !to_remove.contains(rec) {
            to_remove.push(rec.clone());
        }
    }
    if !to_remove.is_empty() {
        reads.retain(|r| !to_remove.contains(r));
    }
    to_remove
}
