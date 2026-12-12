// Ported from GATK 4.6.2.0 HaplotypeCallerGenotypingEngine.java, ReferenceConfidenceUtils.java, AssemblyBasedCallerUtils.java, GATKVariantContextUtils.java, EventMap.java, SimpleInterval.java, DRAGENGenotypesModel.java, HaplotypeFilteringAnnotation.java and GATKVCFConstants.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The overlap predicates follow htsjdk 4.2.0 (MIT) Locatable.java and CoordMath.java.
//! The region stage of genotyping: `HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods`
//! (HaplotypeCallerGenotypingEngine.java:120-292) in normal mode up to, not including,
//! `calculateGenotypes`. For every position where some haplotype has an event, inside the active
//! window, in position order:
//!
//! 1. the events overlapping the position on the haplotypes
//!    (`AssemblyBasedCallerUtils.getVariantsFromActiveHaplotypes`, spanning events included), one
//!    per distinct event in haplotype order, each starting before the position replaced by
//!    `REF[pos]/*` (`replaceSpanDels`);
//! 2. merged into one site (`makeMergedVariantContext` = `GATKVariantContextUtils.simpleMerge`
//!    with `PRIORITIZE` on the sources `"HC<i>"`): the longest reference allele, every other
//!    event's alleles padded with the extra reference bases (`createAlleleMapping`), alleles in
//!    first-seen order, the reference first;
//! 3. the allele mapper (`createAlleleMapper`, a `LinkedHashMap`): the reference, the
//!    non-symbolic alternates, each haplotype to the allele of its event at the position (its
//!    alternate padded when its reference is shorter), to the reference without an overlapping
//!    event, and to `*` at the first overlapping event that starts earlier (then `break`);
//! 4. `removeAltAllelesIfTooManyGenotypes` (`--max-genotype-count` 1024): above
//!    `computeMaxAcceptableAlleleCount` alleles, the alleles ranked by their best and second-best
//!    haplotype scores (a `PriorityQueue`, the reference first) are kept, in map order;
//! 5. the read likelihoods marginalised to the alleles, then only reads overlapping the merged
//!    site widened by 2 (clipped to the contig) kept (`retainEvidence(target.overlaps(read))`);
//! 6. the genotype likelihoods (`calculateGLsForThisEvent`: `IndependentSampleGenotypesModel`,
//!    `getAsPLs`);
//! 7. the annotation likelihoods (`prepareReadAlleleLikelihoodsForAnnotation`): the genotyping
//!    likelihoods plus the reads `filterNonPassingReads` removed that overlap the widened site, at
//!    likelihood 0. GATK builds them only for a call (`calculateGenotypes` non-null); in normal
//!    mode they do not depend on the call (no contamination, no `<NON_REF>`), so each event keeps
//!    the overlapping filtered reads and [`EventCall::annotation_likelihoods_for`] builds them when
//!    a call is annotated.
//!
//! In GVCF mode ([`CallingMode::Gvcf`], `emitReferenceConfidence`), after step 5 (there is no
//! contamination step) the merged site gets `<NON_REF>` appended (`addNonRefSymbolicAllele`), the
//! read likelihoods get its row ([`AlleleLikelihoods::add_non_reference_allele`]) and the allele
//! count before trimming grows by one (HaplotypeCallerGenotypingEngine.java:255-259), so the GLs
//! and PLs of step 6 cover `<NON_REF>`; the allele mapper does not. For a call that lost alleles
//! the annotation likelihoods recompute the `<NON_REF>` row over the call's alleles first
//! (`updateNonRefAlleleLikelihoods(call alleles)`, :618-620).
//!
//! Under `--flow-mode ADVANCED` with `--apply-frd` ([`genotype_region_events_in`]) step 5 keeps
//! the reads whose soft-unclipped span overlaps the widened site and step 6 is
//! `DRAGENGenotypesModel` with FRD ([`crate::frd`]); flow mode's allele-filtering INFO keys ride
//! on the merged site.
//!
//! The reads are shared (`Arc<HcRead>`) throughout: an event's likelihoods hold pointers to the
//! realigned reads, never copies.
//!
//! Simplifications (each a GATK default): no given alleles,
//! `--max-mnp-distance` 0, spanning events genotyped, no DRAGstr, no contamination, no bamout, no
//! partially determined haplotypes. Physical phasing (GVCF mode) runs on the finished calls
//! ([`crate::phasing`]), with the event maps [`genotype_region_events_with_maps`] returns. The
//! merged site carries no attributes, genotypes, filters, ID or QUAL: the events' contexts have
//! none, so `simpleMerge`'s attribute, DP, filter and PL-stripping steps do nothing.
//!
//! Events of one region must be genotyped in order and from one haplotype-likelihood collection:
//! each `marginalize` + `retain_evidence` shrinks the shared filtered evidence (see
//! [`crate::likelihoods`]), as in GATK.

use std::collections::BTreeSet;
use std::sync::Arc;

use rgatk_java::jcompare::double_compare;
use rgatk_java::priority_queue::JavaPriorityQueue;

use crate::calling::CallingMode;
use crate::error::HcError;
use crate::events::{event_map_from_haplotype, Event, EventMap};
use crate::flow::allele_filter::AlleleFilterSummary;
use crate::flow::collapse::EXT_COLLAPSED_TAG;
use crate::flow::EngineMode;
use crate::frd::dragen_log10_genotype_likelihoods;
use crate::gatk_math::pls_from_log10;
use crate::genotype_counts::compute_max_acceptable_allele_count;
use crate::genotype_likelihoods::compute_log10_genotype_likelihoods;
use crate::haplotype::Haplotype;
use crate::likelihoods::AlleleLikelihoods;
use crate::read_order;
use crate::reads::{coord_overlaps, HcRead};
use crate::region_assembly::TrimmedAssembly;
use crate::variant::{Allele, Genotype, InfoValue, VariantContext};

/// `--informative-read-overlap-margin` default.
pub const INFORMATIVE_READ_OVERLAP_MARGIN: i32 = 2;
/// `--max-genotype-count` default.
pub const MAX_GENOTYPE_COUNT: i32 = 1024;
/// `GATKVCFConstants.HAPLOTYPES_BEFORE_FILTERING_KEY`.
pub const HAPLOTYPES_BEFORE_FILTERING_KEY: &str = "ASSEMBLED_HAPS";
/// `GATKVCFConstants.HAPLOTYPES_FILTERED_KEY`.
pub const HAPLOTYPES_FILTERED_KEY: &str = "FILTERED_HAPS";
/// `GATKVCFConstants.POSSIBLE_FP_ADJACENT_TP_KEY`.
pub const POSSIBLE_FP_ADJACENT_TP_KEY: &str = "SUSP_NOISY_ADJACENT_TP_VARIANT";

fn err(msg: impl Into<String>) -> HcError {
    HcError::Genotyping(msg.into())
}

fn verr(msg: impl Into<String>) -> HcError {
    HcError::Variant(msg.into())
}

/// One genotyped event site, everything `calculateGenotypes` and the annotations need.
#[derive(Debug)]
pub struct EventCall {
    /// The event position (`loc`): the merged site's start.
    pub loc: i32,
    /// `mergedVC` after `removeAltAllelesIfTooManyGenotypes`: contig, start, end and alleles;
    /// no genotype, QUAL or filters, and in INFO only flow mode's `XC=1` (when a merged event
    /// carries [`Event::xc`]).
    pub merged: VariantContext,
    /// `mergedAllelesListSizeBeforePossibleTrimming`: the merged allele count before the
    /// genotype-count cut (`makeAnnotatedCall` reverse-trims a call with fewer alleles).
    pub merged_allele_count_before_trimming: usize,
    /// The allele mapper in its `LinkedHashMap` order (the merged alleles' order): each allele
    /// with the haplotypes supporting it, as indexes into the haplotype likelihoods' alleles.
    pub allele_mapper: Vec<(Allele, Vec<usize>)>,
    /// `variantCallingRelevantOverlap`: the merged site widened by
    /// [`INFORMATIVE_READ_OVERLAP_MARGIN`], clipped to the contig (1-based inclusive).
    pub relevant_overlap: (i32, i32),
    /// The log10 genotype likelihoods over `merged.alleles` in VCF genotype order.
    pub gls: Vec<f64>,
    /// `GenotypeLikelihoods.fromLog10Likelihoods(gls).getAsPLs()`.
    pub pls: Vec<i32>,
    /// The read likelihoods marginalised to `merged.alleles`, only reads overlapping
    /// `relevant_overlap` retained (the evidence is the realigned reads).
    pub read_likelihoods: AlleleLikelihoods<Allele>,
    /// The MQ-filtered reads (`TrimmedAssembly::filtered_reads`) overlapping `relevant_overlap`
    /// (`Locatable.overlaps`, read → target), in their order: what
    /// [`EventCall::annotation_likelihoods_for`] adds.
    pub overlapping_filtered_reads: Vec<Arc<HcRead>>,
    /// The mode the event was genotyped in: in [`CallingMode::Gvcf`] `merged`, the likelihoods,
    /// GLs and PLs carry `<NON_REF>` last, and `calculateGenotypes` runs with the GVCF settings.
    pub mode: CallingMode,
}

impl EventCall {
    /// [`EventCall::annotation_likelihoods_for`] a call with every genotyped allele (no
    /// `<NON_REF>` update).
    pub fn annotation_likelihoods(&self) -> AlleleLikelihoods<Allele> {
        let mut annotation_likelihoods = self.read_likelihoods.shared_copy();
        annotation_likelihoods.add_evidence(&self.overlapping_filtered_reads, 0.0);
        annotation_likelihoods
    }

    /// `prepareReadAlleleLikelihoodsForAnnotation` for this event's call with `call_alleles`:
    /// `read_likelihoods` (the same collection, so sharing its filtered evidence); when the call
    /// has a different number of alleles, its `<NON_REF>` row (if any) recomputed over the call's
    /// alleles ([`AlleleLikelihoods::update_non_ref_allele_likelihoods`]); then
    /// `overlapping_filtered_reads` added at likelihood 0 after the genotyping reads (equal reads
    /// once). Built on demand, as GATK builds it only for a call; reads are shared.
    pub fn annotation_likelihoods_for(&self, call_alleles: &[Allele]) -> AlleleLikelihoods<Allele> {
        let mut annotation_likelihoods = self.read_likelihoods.shared_copy();
        if call_alleles.len() != annotation_likelihoods.number_of_alleles() {
            annotation_likelihoods.update_non_ref_allele_likelihoods(Some(call_alleles));
        }
        annotation_likelihoods.add_evidence(&self.overlapping_filtered_reads, 0.0);
        annotation_likelihoods
    }

    /// The context `calculateGenotypes` receives: `merged` with a no-call genotype of `ploidy`
    /// alleles carrying the PLs.
    pub fn vc_with_genotype(&self, ploidy: usize) -> VariantContext {
        let mut vc = self.merged.clone();
        vc.genotype = Some(Genotype::no_call(ploidy, Some(self.pls.clone())));
        vc
    }
}

/// [`genotype_region_events_with_max_genotype_count`] with `--max-genotype-count` 1024.
pub fn genotype_region_events(
    trimmed: &TrimmedAssembly,
    likelihoods: &AlleleLikelihoods<usize>,
    realigned: &[Arc<HcRead>],
    full_ref: &[u8],
    ref_loc: (i32, i32),
    ploidy: usize,
) -> Result<Vec<EventCall>, HcError> {
    genotype_region_events_with_max_genotype_count(
        trimmed,
        likelihoods,
        realigned,
        full_ref,
        ref_loc,
        ploidy,
        MAX_GENOTYPE_COUNT,
    )
}

/// [`genotype_region_events_in_order`], its first event error returned as the error.
pub fn genotype_region_events_with_max_genotype_count(
    trimmed: &TrimmedAssembly,
    likelihoods: &AlleleLikelihoods<usize>,
    realigned: &[Arc<HcRead>],
    full_ref: &[u8],
    ref_loc: (i32, i32),
    ploidy: usize,
    max_genotype_count: i32,
) -> Result<Vec<EventCall>, HcError> {
    let (calls, failed) = genotype_region_events_in_order(
        trimmed,
        likelihoods,
        realigned,
        full_ref,
        ref_loc,
        ploidy,
        max_genotype_count,
        CallingMode::Normal,
    )?;
    match failed {
        Some(e) => Err(e),
        None => Ok(calls),
    }
}

/// `assignGenotypeLikelihoods` up to `calculateGenotypes` (see the module documentation).
///
/// - `trimmed`: the region for genotyping; its `span` is the active window, its `haplotypes`
///   the haplotypes `likelihoods.alleles` index, its `filtered_reads` the MQ-filtered reads.
/// - `likelihoods`: the haplotype likelihoods (`compute_read_likelihoods`), alleles in the
///   order GATK genotypes them (its `"HC<i>"` sources follow it).
/// - `realigned`: one realigned read per evidence, in evidence order
///   (`realign_reads_to_best_haplotype`; GATK's `changeEvidence` before genotyping).
/// - `full_ref`, `ref_loc`: the padded reference and its 1-based inclusive location
///   (`getFullReferenceWithPadding`, `getPaddedReferenceLoc`). The location is padded by 500
///   bases and clipped only at the contig end, so it also clips the read overlap to the contig.
/// - `mode`: [`CallingMode::Gvcf`] adds `<NON_REF>` to every event (see the module
///   documentation).
///
/// GATK's argument checks and its exceptions before the event loop are errors. GATK runs the
/// rest of each event (`calculateGenotypes`, the annotations) inside the same loop, so an
/// exception at an event comes after everything of the events before it: the events genotyped
/// before the first failing one are returned with that event's error, for the caller to raise
/// in its place ([`crate::call_region::PendingRecord::Failed`]).
#[allow(clippy::too_many_arguments)]
pub fn genotype_region_events_in_order(
    trimmed: &TrimmedAssembly,
    likelihoods: &AlleleLikelihoods<usize>,
    realigned: &[Arc<HcRead>],
    full_ref: &[u8],
    ref_loc: (i32, i32),
    ploidy: usize,
    max_genotype_count: i32,
    mode: CallingMode,
) -> Result<(Vec<EventCall>, Option<HcError>), HcError> {
    let g = genotype_region_events_with_maps(
        trimmed,
        likelihoods,
        realigned,
        full_ref,
        ref_loc,
        ploidy,
        max_genotype_count,
        mode,
    )?;
    Ok((g.events, g.failed))
}

/// What [`genotype_region_events_with_maps`] gives.
#[derive(Debug)]
pub struct GenotypedEvents {
    /// The genotyped events in order, up to the first that failed.
    pub events: Vec<EventCall>,
    /// The error of the event that failed, if any.
    pub failed: Option<HcError>,
    /// The haplotypes' event maps (`EventMap.buildEventMapsForHaplotypes`), indexed as
    /// `likelihoods.alleles` (the index space of [`EventCall::allele_mapper`]): what physical
    /// phasing reads (`Haplotype.getEventMap`).
    pub event_maps: Vec<EventMap>,
}

/// [`genotype_region_events_in_order`], also returning the haplotypes' event maps: normal mode's
/// [`genotype_region_events_in`].
#[allow(clippy::too_many_arguments)]
pub fn genotype_region_events_with_maps(
    trimmed: &TrimmedAssembly,
    likelihoods: &AlleleLikelihoods<usize>,
    realigned: &[Arc<HcRead>],
    full_ref: &[u8],
    ref_loc: (i32, i32),
    ploidy: usize,
    max_genotype_count: i32,
    mode: CallingMode,
) -> Result<GenotypedEvents, HcError> {
    genotype_region_events_in(
        trimmed,
        likelihoods,
        realigned,
        full_ref,
        ref_loc,
        ploidy,
        max_genotype_count,
        mode,
        &EngineMode::Normal,
        None,
    )
}

/// [`genotype_region_events_with_maps`] in the engine mode `engine`. In normal mode, and in
/// flow mode without `--apply-frd`, it is exactly that. Under flow mode with `--apply-frd`
/// (HaplotypeCallerGenotypingEngine.java:164, 194-197, 342-364; DGM):
///
/// - each event keeps the reads whose soft-unclipped span overlaps the widened site
///   ([`soft_unclipped_overlaps`]), the genotyping reads and the shared filtered list alike;
/// - the genotype likelihoods are `DRAGENGenotypesModel`'s with FRD
///   ([`dragen_log10_genotype_likelihoods`] at the widened site's start plus the padding).
///
/// The annotation's filtered-read overlap stays `Locatable.overlaps`. Where flow mode's allele
/// filtering ran (`allele_filter`), every event's `merged.info` carries `ASSEMBLED_HAPS` and
/// `FILTERED_HAPS` (`HaplotypeFilteringAnnotation`, Integer) and, at a suspicious location,
/// `SUSP_NOISY_ADJACENT_TP_VARIANT` (a Flag; GATK sets it on the annotated call, HCGE:271-273),
/// for `make_annotated_call` to copy.
#[allow(clippy::too_many_arguments)]
pub fn genotype_region_events_in(
    trimmed: &TrimmedAssembly,
    likelihoods: &AlleleLikelihoods<usize>,
    realigned: &[Arc<HcRead>],
    full_ref: &[u8],
    ref_loc: (i32, i32),
    ploidy: usize,
    max_genotype_count: i32,
    mode: CallingMode,
    engine: &EngineMode,
    allele_filter: Option<&AlleleFilterSummary>,
) -> Result<GenotypedEvents, HcError> {
    let apply_frd = engine.flow().is_some_and(|c| c.apply_frd);
    // sanity check input arguments
    if likelihoods.alleles.is_empty() {
        return Err(err("haplotypes input should be non-empty and non-null"));
    }
    if full_ref.is_empty() {
        return Err(err("ref bytes input should be non-empty and non-null"));
    }
    if i64::from(ref_loc.1) - i64::from(ref_loc.0) + 1 != full_ref.len() as i64 {
        return Err(err(" refLoc length must match ref bytes"));
    }
    let window = trimmed.span;
    if !(ref_loc.0 <= window.0 && window.1 <= ref_loc.1) {
        return Err(err("refLoc must contain activeRegionWindow"));
    }
    if realigned.len() != likelihoods.evidence_count() {
        return Err(err(format!(
            "{} realigned reads for {} reads",
            realigned.len(),
            likelihoods.evidence_count()
        )));
    }
    let haplotypes: Vec<&Haplotype> = likelihoods
        .alleles
        .iter()
        .map(|&h| {
            trimmed
                .haplotypes
                .get(h)
                .ok_or_else(|| err(format!("haplotype {h} of the likelihoods does not exist")))
        })
        .collect::<Result<_, _>>()?;

    // EventMap.buildEventMapsForHaplotypes, then getEventStartPositions (a TreeSet)
    let maps: Vec<EventMap> = haplotypes
        .iter()
        .map(|h| event_map_from_haplotype(h, full_ref, ref_loc.0))
        .collect::<Result<_, _>>()?;
    let event_starts: BTreeSet<i32> = maps.iter().flat_map(EventMap::start_positions).collect();

    let mut practical_allele_count: Option<usize> = None;
    let mut calls = Vec::new();
    for loc in event_starts {
        if loc < window.0 || loc > window.1 {
            continue;
        }
        let event = genotype_event(
            loc,
            trimmed,
            likelihoods,
            realigned,
            &maps,
            &haplotypes,
            full_ref,
            ref_loc,
            ploidy,
            max_genotype_count,
            &mut practical_allele_count,
            mode,
            apply_frd,
        );
        match event {
            Ok(Some(mut call)) => {
                if let Some(summary) = allele_filter {
                    add_allele_filter_info(&mut call, summary);
                }
                calls.push(call)
            }
            Ok(None) => {}
            Err(e) => {
                return Ok(GenotypedEvents {
                    events: calls,
                    failed: Some(e),
                    event_maps: maps,
                })
            }
        }
    }
    Ok(GenotypedEvents {
        events: calls,
        failed: None,
        event_maps: maps,
    })
}

/// One event start of [`genotype_region_events_in_order`]: None when the merge leaves no site.
#[allow(clippy::too_many_arguments)]
fn genotype_event(
    loc: i32,
    trimmed: &TrimmedAssembly,
    likelihoods: &AlleleLikelihoods<usize>,
    realigned: &[Arc<HcRead>],
    maps: &[EventMap],
    haplotypes: &[&Haplotype],
    full_ref: &[u8],
    ref_loc: (i32, i32),
    ploidy: usize,
    max_genotype_count: i32,
    practical_allele_count: &mut Option<usize>,
    mode: CallingMode,
    apply_frd: bool,
) -> Result<Option<EventCall>, HcError> {
    let events_at_loc = variants_from_active_haplotypes(loc, maps);
    let ref_allele = Allele::create(&[full_ref[(loc - ref_loc.0) as usize]], true)?;
    let replaced = replace_span_dels(events_at_loc, &ref_allele, loc);
    let Some(merged) = simple_merge(&replaced)? else {
        return Ok(None);
    };
    let mut merged_allele_count_before_trimming = merged.alleles.len();
    let mut mapper = create_allele_mapper(&merged, loc, maps)?;

    let practical = match *practical_allele_count {
        Some(p) => p,
        None => {
            let p = compute_max_acceptable_allele_count(ploidy, max_genotype_count)?;
            *practical_allele_count = Some(p);
            p
        }
    };
    let mut merged =
        remove_alt_alleles_if_too_many_genotypes(&mut mapper, merged, practical, haplotypes)?;

    // marginalize, then changeEvidence(realigned) (done before the loop in GATK; the
    // filtered evidence is untouched by it)
    let mut read_likelihoods = likelihoods.marginalize_with_evidence(&mapper, realigned)?;
    let overlap = (
        (merged.start - INFORMATIVE_READ_OVERLAP_MARGIN).max(1),
        (merged.end + INFORMATIVE_READ_OVERLAP_MARGIN).min(ref_loc.1),
    );
    if apply_frd {
        // the soft-unclipped span (composeReadQualifiesForGenotypingPredicate)
        read_likelihoods.retain_evidence(|r| soft_unclipped_overlaps(overlap, r));
    } else {
        // the comparison is made in target -> read order (SimpleInterval.overlaps)
        read_likelihoods.retain_evidence(|r| interval_overlaps_read(overlap, r));
    }

    if mode == CallingMode::Gvcf {
        // ReferenceConfidenceUtils.addNonRefSymbolicAllele: <NON_REF> last
        merged.alleles.push(Allele::non_ref());
        read_likelihoods.add_non_reference_allele(Allele::non_ref())?;
        merged_allele_count_before_trimming += 1;
    }

    let gls = if apply_frd {
        // variantOffset = getVariantCallingSubsetApplied().getStart() + allelePadding
        dragen_log10_genotype_likelihoods(
            ploidy,
            &read_likelihoods,
            overlap.0 + INFORMATIVE_READ_OVERLAP_MARGIN,
        )?
    } else {
        compute_log10_genotype_likelihoods(ploidy, &read_likelihoods)?
    };
    let pls = pls_from_log10(&gls);

    // for prepareReadAlleleLikelihoodsForAnnotation: the overlapping filtered reads
    // (Locatable.overlaps, read -> target)
    let overlapping_filtered_reads: Vec<Arc<HcRead>> = trimmed
        .filtered_reads
        .iter()
        .filter(|r| !r.is_unmapped() && coord_overlaps(r.start, r.end, overlap.0, overlap.1))
        .cloned()
        .collect();

    Ok(Some(EventCall {
        loc,
        merged,
        merged_allele_count_before_trimming,
        allele_mapper: mapper,
        relevant_overlap: overlap,
        gls,
        pls,
        read_likelihoods,
        overlapping_filtered_reads,
        mode,
    }))
}

/// `HaplotypeCallerGenotypingEngine.softUnclippedReadOverlapsInterval(read, target)`
/// (HCGE:359-364), the retain predicate under FRD: the read is on the target's contig (every
/// read of a region is on the region's contig, so: mapped), `softStart <= end`, `softEnd >=
/// start` and `softStart <= softEnd`.
pub fn soft_unclipped_overlaps(interval: (i32, i32), read: &HcRead) -> bool {
    let soft_start = read_order::soft_start(read);
    let soft_end = read_order::soft_end(read);
    !read.is_unmapped()
        && soft_start <= interval.1
        && soft_end >= interval.0
        && soft_start <= soft_end
}

/// Flow mode's allele-filtering INFO keys on an event's merged site (see
/// [`genotype_region_events_in`]).
fn add_allele_filter_info(call: &mut EventCall, summary: &AlleleFilterSummary) {
    let info = &mut call.merged.info;
    info.insert(
        HAPLOTYPES_BEFORE_FILTERING_KEY.to_string(),
        InfoValue::Int(summary.assembled_haps as i32),
    );
    info.insert(
        HAPLOTYPES_FILTERED_KEY.to_string(),
        InfoValue::Int(summary.filtered_haps as i32),
    );
    if summary.suspicious.contains(&call.loc) {
        info.insert(POSSIBLE_FP_ADJACENT_TP_KEY.to_string(), InfoValue::Flag);
    }
}

/// `SimpleInterval.overlaps(read)`: the read is mapped (has a contig; every read of a region is
/// on the region's contig) and `start <= read.end && read.start <= end`.
fn interval_overlaps_read(interval: (i32, i32), read: &HcRead) -> bool {
    !read.is_unmapped() && interval.0 <= read.end && read.start <= interval.1
}

/// One event's site before merging (`Event.convertToVariantContext(source)`, then possibly
/// `replaceWithSpanDelVC`, which keeps the attributes): its contig, span, reference and
/// alternate allele, the index of the haplotype it was first found on (its source `"HC<i>"`),
/// and the event's `XC` attribute ([`Event::xc`]).
#[derive(Clone, Debug)]
struct SiteVc {
    contig: usize,
    start: i32,
    end: i32,
    ref_allele: Allele,
    alt_allele: Allele,
    source: usize,
    xc: bool,
}

/// `getVariantsFromActiveHaplotypes(loc, haplotypes, true)`: every distinct event (`Event`
/// equality) overlapping `loc`, in haplotype order then each haplotype's event order. GATK's
/// `HashSet<Event>` only deduplicates; the result is its `ArrayList`.
fn variants_from_active_haplotypes(loc: i32, maps: &[EventMap]) -> Vec<SiteVc> {
    let mut seen: Vec<&Event> = Vec::new();
    let mut result = Vec::new();
    for (hap_number, map) in maps.iter().enumerate() {
        for event in map.overlapping_events(loc) {
            if !seen.contains(&event) {
                seen.push(event);
                result.push(SiteVc {
                    contig: event.contig,
                    start: event.start,
                    end: event.end,
                    ref_allele: Allele {
                        bases: event.ref_allele.clone(),
                        is_ref: true,
                    },
                    alt_allele: Allele {
                        bases: event.alt_allele.clone(),
                        is_ref: false,
                    },
                    source: hap_number,
                    xc: event.xc,
                });
            }
        }
    }
    result
}

/// `replaceSpanDels`: a site starting before `loc` becomes `ref_allele/*` at `loc`.
fn replace_span_dels(sites: Vec<SiteVc>, ref_allele: &Allele, loc: i32) -> Vec<SiteVc> {
    sites
        .into_iter()
        .map(|s| {
            if s.start == loc {
                s
            } else {
                SiteVc {
                    start: loc,
                    end: loc,
                    ref_allele: ref_allele.clone(),
                    alt_allele: Allele::span_del(),
                    ..s
                }
            }
        })
        .collect()
}

/// `GATKVariantContextUtils.determineReferenceAllele(ref1, ref2)`: the longer; equal lengths
/// must be equal alleles.
fn determine_reference_allele(
    ref1: Option<Allele>,
    ref2: &Allele,
    site: &SiteVc,
) -> Result<Allele, HcError> {
    let Some(ref1) = ref1 else {
        return Ok(ref2.clone());
    };
    if ref1.length() < ref2.length() {
        Ok(ref2.clone())
    } else if ref2.length() < ref1.length() {
        Ok(ref1)
    } else if ref1 != *ref2 {
        Err(verr(format!(
            "The provided variant file(s) have inconsistent references for the same position(s) at {}:{}, {ref1} vs. {ref2}",
            site.contig, site.start
        )))
    } else {
        Ok(ref1)
    }
}

/// `GATKVariantContextUtils.createAlleleMapping(refAllele, inputRef, inputAlts)` (a
/// `LinkedHashMap` as pairs): with a longer `ref_allele`, every alternate that is not the
/// reference, symbolic or `*` gets the extra reference bases appended; `*` maps to itself;
/// symbolic alternates are dropped. Equal lengths map every alternate to itself.
fn create_allele_mapping(
    ref_allele: &Allele,
    input_ref: &Allele,
    input_alts: &[Allele],
) -> Result<Vec<(Allele, Allele)>, HcError> {
    if ref_allele.length() < input_ref.length() {
        return Err(verr(format!(
            "BUG: inputRef={input_ref} is longer than refAllele={ref_allele}"
        )));
    }
    let mut map: Vec<(Allele, Allele)> = Vec::new();
    let mut put = |k: Allele, v: Allele| match map.iter_mut().find(|(a, _)| *a == k) {
        Some(e) => e.1 = v,
        None => map.push((k, v)),
    };
    if ref_allele.length() == input_ref.length() {
        for a in input_alts {
            put(a.clone(), a.clone());
        }
        return Ok(map);
    }
    let extra = &ref_allele.bases[input_ref.length()..];
    for a in input_alts {
        if !(a.is_reference() || a.is_symbolic() || a.is_span_del()) {
            put(a.clone(), a.extend(extra)?);
        } else if a.is_span_del() {
            put(a.clone(), a.clone());
        }
    }
    Ok(map)
}

/// `makeMergedVariantContext` = `simpleMerge(vcs, sources, KEEP_IF_ANY_UNFILTERED,
/// PRIORITIZE, false)`: `None` without sites. The `PRIORITIZE` sort is by the first index of each
/// site's source in the list of sources, which never decreases along the list, so the (stable)
/// sort keeps the order. The only attribute a site can carry is `XC`, always `"1"`, so the
/// consistent-attribute rule gives the merged site `XC=1` when any site has it.
fn simple_merge(sites: &[SiteVc]) -> Result<Option<VariantContext>, HcError> {
    if sites.is_empty() {
        return Ok(None);
    }
    debug_assert!(sites.windows(2).all(|w| w[0].source <= w[1].source));
    let mut ref_allele: Option<Allele> = None;
    for s in sites {
        ref_allele = Some(determine_reference_allele(ref_allele, &s.ref_allele, s)?);
    }
    let ref_allele = ref_allele.expect("at least one site");

    let size = |s: &SiteVc| s.end - s.start + 1;
    let mut longest = &sites[0];
    let mut alleles: Vec<Allele> = Vec::new(); // a LinkedHashSet
    for s in sites {
        if longest.start != s.start {
            return Err(verr(
                "BUG: attempting to merge VariantContexts with different start sites",
            ));
        }
        if size(s) > size(longest) {
            longest = s;
        }
        // resolveIncompatibleAlleles(refAllele, vc).values()
        let values: Vec<Allele> = if ref_allele == s.ref_allele {
            vec![s.ref_allele.clone(), s.alt_allele.clone()]
        } else {
            let mut map = create_allele_mapping(
                &ref_allele,
                &s.ref_allele,
                std::slice::from_ref(&s.alt_allele),
            )?;
            map.push((s.ref_allele.clone(), ref_allele.clone()));
            map.into_iter().map(|(_, v)| v).collect()
        };
        for a in values {
            if !alleles.contains(&a) {
                alleles.push(a);
            }
        }
    }
    let mut merged = VariantContext::new(longest.contig, longest.start, longest.end, alleles)?;
    if sites.iter().any(|s| s.xc) {
        merged.info.insert(
            EXT_COLLAPSED_TAG.to_string(),
            InfoValue::Str("1".to_string()),
        );
    }
    Ok(Some(merged))
}

/// `AssemblyBasedCallerUtils.createAlleleMapper(mergedVC, loc, haplotypes, true)`.
fn create_allele_mapper(
    merged: &VariantContext,
    loc: i32,
    maps: &[EventMap],
) -> Result<Vec<(Allele, Vec<usize>)>, HcError> {
    let reference = merged.reference().clone();
    let merged_ref_len = reference.length();
    let mut result: Vec<(Allele, Vec<usize>)> = vec![(reference.clone(), Vec::new())];
    for a in merged.alternate_alleles() {
        if !a.is_symbolic() {
            result.push((a.clone(), Vec::new()));
        }
    }
    let index_of =
        |result: &[(Allele, Vec<usize>)], a: &Allele| result.iter().position(|(k, _)| k == a);

    for (h, map) in maps.iter().enumerate() {
        let overlapping = map.overlapping_events(loc);
        if overlapping.is_empty() {
            // no events --> this haplotype supports the reference at this locus
            result[0].1.push(h);
            continue;
        }
        for event in overlapping {
            if event.start == loc {
                let alt = Allele {
                    bases: event.alt_allele.clone(),
                    is_ref: false,
                };
                let event_ref_len = event.ref_allele.len();
                if event_ref_len == merged_ref_len {
                    if let Some(i) = index_of(&result, &alt) {
                        result[i].1.push(h);
                    }
                } else if event_ref_len < merged_ref_len {
                    let event_ref = Allele {
                        bases: event.ref_allele.clone(),
                        is_ref: true,
                    };
                    let mapping =
                        create_allele_mapping(&reference, &event_ref, std::slice::from_ref(&alt))?;
                    if let Some((_, remapped)) = mapping.iter().find(|(k, _)| *k == alt) {
                        if let Some(i) = index_of(&result, remapped) {
                            result[i].1.push(h);
                        }
                    }
                }
                // else: the merged reference should already cover it (given alleles only)
            } else {
                // the event starts before the location: a spanning deletion
                let span_del = Allele::span_del();
                let i = match index_of(&result, &span_del) {
                    Some(i) => i,
                    None => {
                        result.push((span_del, Vec::new()));
                        result.len() - 1
                    }
                };
                result[i].1.push(h);
                // GATK breaks at the first spanning event
                break;
            }
        }
    }
    Ok(result)
}

/// `removeAltAllelesIfTooManyGenotypes`: above `practical` alleles, only
/// `whichAllelesToKeepBasedonHapScores` stay, in the mapper and in the merged site.
fn remove_alt_alleles_if_too_many_genotypes(
    mapper: &mut Vec<(Allele, Vec<usize>)>,
    merged: VariantContext,
    practical: usize,
    haplotypes: &[&Haplotype],
) -> Result<VariantContext, HcError> {
    if mapper.len() <= practical {
        return Ok(merged);
    }
    let keep = which_alleles_to_keep_based_on_hap_scores(mapper, practical, haplotypes);
    mapper.retain(|(a, _)| keep.contains(a));
    remove_excess_alt_alleles_from_vc(merged, &keep)
}

/// `AlleleScoredByHaplotypeScores`.
struct ScoredAllele {
    allele: Allele,
    best: f64,
    second_best: f64,
}

/// Java `Double.equals`: equal `doubleToLongBits` (every NaN equal, 0.0 ≠ −0.0).
fn java_double_equals(a: f64, b: f64) -> bool {
    (a.is_nan() && b.is_nan()) || a.to_bits() == b.to_bits()
}

/// `AlleleScoredByHaplotypeScores.compareTo`: the reference first, then the higher best score,
/// then the higher second-best score, then `Allele.compareTo` (unboxed `>`/`<`, so NaN scores
/// compare as neither).
fn scored_allele_cmp(a: &ScoredAllele, b: &ScoredAllele) -> std::cmp::Ordering {
    use std::cmp::Ordering::{Greater, Less};
    if a.allele.is_reference() && b.allele.is_non_reference() {
        Less
    } else if a.allele.is_non_reference() && b.allele.is_reference() {
        Greater
    } else if a.best > b.best {
        Less
    } else if a.best < b.best {
        Greater
    } else if !java_double_equals(a.second_best, b.second_best) {
        if a.second_best > b.second_best {
            Less
        } else {
            Greater
        }
    } else {
        a.allele.compare_to(&b.allele)
    }
}

/// `whichAllelesToKeepBasedonHapScores`: the first `desired` alleles polled from a
/// `PriorityQueue` of the alleles scored by their haplotypes' best and second-best scores
/// (sorted by `Double.compareTo`; −∞ when missing), returned in mapper order.
fn which_alleles_to_keep_based_on_hap_scores(
    mapper: &[(Allele, Vec<usize>)],
    desired: usize,
    haplotypes: &[&Haplotype],
) -> Vec<Allele> {
    if mapper.len() <= desired {
        return mapper.iter().map(|(a, _)| a.clone()).collect();
    }
    let mut queue = JavaPriorityQueue::new(scored_allele_cmp);
    for (allele, haps) in mapper {
        let mut scores: Vec<f64> = haps.iter().map(|&h| haplotypes[h].score).collect();
        scores.sort_by(|&x, &y| double_compare(x, y));
        let n = scores.len();
        queue.add(ScoredAllele {
            allele: allele.clone(),
            best: if n > 0 {
                scores[n - 1]
            } else {
                f64::NEG_INFINITY
            },
            second_best: if n > 1 {
                scores[n - 2]
            } else {
                f64::NEG_INFINITY
            },
        });
    }
    let mut retain: Vec<Allele> = Vec::new(); // a LinkedHashSet
    while retain.len() < desired {
        let Some(s) = queue.poll() else { break };
        if !retain.contains(&s.allele) {
            retain.push(s.allele);
        }
    }
    mapper
        .iter()
        .map(|(a, _)| a)
        .filter(|a| retain.contains(a))
        .cloned()
        .collect()
}

/// `removeExcessAltAllelesFromVC`: the site with only `keep`'s alleles, in their order.
fn remove_excess_alt_alleles_from_vc(
    mut vc: VariantContext,
    keep: &[Allele],
) -> Result<VariantContext, HcError> {
    if !keep.iter().any(Allele::is_reference) {
        return Err(err("alleles to keep doesn't contain reference allele!"));
    }
    if !keep.iter().all(|a| vc.alleles.contains(a)) {
        return Err(err("alleles to keep is not a subset of input VC alleles"));
    }
    if vc.alleles.len() == keep.len() {
        return Ok(vc);
    }
    vc.alleles.retain(|a| keep.contains(a));
    Ok(vc)
}
