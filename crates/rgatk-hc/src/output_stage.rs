// Ported from GATK 4.6.2.0 GenotypingEngine.java and HaplotypeCallerGenotypingEngine.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The ordered output stage: the state GATK's genotyping engine carries across regions, the
//! upstream-deletion queue (`GenotypingEngine.upstreamDeletionsLoc`), and the draws from the run's
//! single `JavaRandom` (`Utils.getRandomGenerator()`, seeded 47382911) that the QD annotation
//! makes. It must see the regions in genomic order, one at a time.
//!
//! [`OutputStage::emit_region`] completes the calling half of
//! `HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods` (HaplotypeCallerGenotypingEngine.java:
//! 261-287) for the region stage's records ([`RegionCalls`]), in event order:
//!
//! - a [`PendingRecord::Finished`] call (genotyped, annotated and trimmed by the region stage,
//!   which may: its event has no `*` allele, so `calculateGenotypes` never read the queue): its
//!   deletions recorded (`recordDeletions`, which GATK runs inside `calculateGenotypes` for every
//!   call), then its QD resolved, drawing the fix-up for a QD ≥ 35;
//! - a [`PendingRecord::Deferred`] event (merged alleles with `*`): plan 4's path, per event
//!   `calculateGenotypes` with the live queue, then for a call the annotations
//!   (`makeAnnotatedCall`: the caller's `annotate`) and the reverse trim when the call has fewer
//!   alleles than the merged site had before the genotype-count cut (both in `finish_event`),
//!   then its deletions recorded from the untrimmed call (the annotations read no queue, so this
//!   is GATK's order), then its QD resolved, drawing the fix-up for a QD ≥ 35;
//! - a [`PendingRecord::Failed`] event: its error, raised here so that it comes after the
//!   errors of the `Deferred` events before it, in event order as in GATK.
//!
//! The only read of the queue in `calculateGenotypes` is `isVcCoveredByDeletion(vc)`, reached
//! only for an allele `GATKVCFConstants.isSpanningDeletion` accepts
//! (GenotypingEngine.java:314, `calculateOutputAlleleSubset`), so a call without `*` is the same
//! for every queue; only the order of its `recordDeletions` among the region's calls matters,
//! which the ordered stage keeps.

use rgatk_java::priority_queue::JavaPriorityQueue;
use rgatk_java::random::JavaRandom;

use crate::annotate::qual_by_depth::{QdValue, QUAL_BY_DEPTH_KEY};
use crate::annotate::{annotate_except_qd, annotate_gvcf};
use crate::call_region::{finish_event, AnnotationOptions, PendingRecord, RegionCalls};
use crate::calling::reverse_trim_alleles;
use crate::error::HcError;
use crate::flow::collapse::EXT_COLLAPSED_TAG;
use crate::genotyping::{
    EventCall, HAPLOTYPES_BEFORE_FILTERING_KEY, HAPLOTYPES_FILTERED_KEY,
    POSSIBLE_FP_ADJACENT_TP_KEY,
};
use crate::variant::{Allele, VariantContext};

/// One recorded deletion: `new SimpleInterval(contig, start, start + deletionSize)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DeletionLoc {
    pub contig: usize,
    pub start: i32,
    pub end: i32,
}

/// `GenotypingEngine.upstreamDeletionsLoc`: a `PriorityQueue<Locatable>` ordered by end, holding
/// the emitted deletions that may still cover a later site.
pub struct UpstreamDeletions {
    queue: JavaPriorityQueue<DeletionLoc>,
}

impl Default for UpstreamDeletions {
    fn default() -> Self {
        Self::new()
    }
}

impl std::fmt::Debug for UpstreamDeletions {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list().entries(self.queue.iter()).finish()
    }
}

impl UpstreamDeletions {
    /// An empty queue (`Comparator.comparingInt(Locatable::getEnd)`).
    pub fn new() -> Self {
        UpstreamDeletions {
            queue: JavaPriorityQueue::new(|a: &DeletionLoc, b: &DeletionLoc| a.end.cmp(&b.end)),
        }
    }

    /// `recordDeletions(vc, emittedAlleles)`: [`UpstreamDeletions::record`] of `vc`'s contig,
    /// start and [`deletion_sizes`].
    pub fn record_deletions(&mut self, vc: &VariantContext, emitted_alleles: &[Allele]) {
        self.record(vc.contig, vc.start, &deletion_sizes(vc, emitted_alleles));
    }

    /// The queue update of `recordDeletions` for a call at `contig:start`: first drops, from the
    /// head, the deletions on another contig or ending before `start`; then adds
    /// `(contig, start, start + size)` per size of `deletion_sizes`, in order.
    pub fn record(&mut self, contig: usize, start: i32, deletion_sizes: &[i32]) {
        while let Some(head) = self.queue.peek() {
            if head.contig != contig || head.end < start {
                self.queue.poll();
            } else {
                break;
            }
        }
        for &deletion_size in deletion_sizes {
            self.queue.add(DeletionLoc {
                contig,
                start,
                end: start + deletion_size,
            });
        }
    }

    /// `isVcCoveredByDeletion(vc)`: some recorded deletion on the contig starts before `start`
    /// and ends at or after it (a deletion starting at `start` does not count).
    pub fn is_vc_covered_by_deletion(&self, contig: usize, start: i32) -> bool {
        self.queue
            .iter()
            .any(|l| l.contig == contig && l.start < start && start <= l.end)
    }

    /// `clearUpstreamDeletionsLoc()`.
    pub fn clear(&mut self) {
        while self.queue.poll().is_some() {}
    }

    /// The entries in the queue's internal array order (`PriorityQueue.toArray()`).
    pub fn entries(&self) -> Vec<DeletionLoc> {
        self.queue.iter().copied().collect()
    }

    pub fn len(&self) -> usize {
        self.queue.len()
    }

    pub fn is_empty(&self) -> bool {
        self.queue.is_empty()
    }
}

/// The deletions `recordDeletions(vc, emittedAlleles)` adds: per emitted allele shorter than the
/// reference, in order, `refLength - alleleLength`. A `*` (length 1) at a longer reference counts
/// too, as GATK does, and so does `<NON_REF>` (symbolic, length 0): every GVCF call records a
/// pseudo-deletion `[start, start + refLength]`.
pub fn deletion_sizes(vc: &VariantContext, emitted_alleles: &[Allele]) -> Vec<i32> {
    let ref_length = vc.reference().length() as i32;
    emitted_alleles
        .iter()
        .map(|allele| ref_length - allele.length() as i32)
        .filter(|&deletion_size| deletion_size > 0)
        .collect()
}

/// The annotator both stages run on a call (`makeAnnotatedCall`'s annotation engine): the
/// untrimmed call and its event give the annotated call **without** a QD key, and the call's
/// QD before `fixTooHighQD`. No random generator: the ordered stage draws.
pub type Annotator<'a> =
    dyn FnMut(VariantContext, &EventCall) -> Result<(VariantContext, QdValue), HcError> + 'a;

/// The default annotations ([`annotate_except_qd`] on the event's annotation likelihoods for the
/// call's alleles, built once per call); with `-AX QualByDepth` the QD is [`QdValue::None`].
pub fn default_annotator(
    ploidy: usize,
    options: AnnotationOptions,
) -> impl FnMut(VariantContext, &EventCall) -> Result<(VariantContext, QdValue), HcError> {
    move |vc, event| {
        let likelihoods = event.annotation_likelihoods_for(&vc.alleles);
        if options.gvcf {
            return Ok((annotate_gvcf(vc, &likelihoods, ploidy)?, QdValue::None));
        }
        let (vc, qd) = annotate_except_qd(vc, &likelihoods, ploidy)?;
        let qd = if options.exclude_qual_by_depth {
            QdValue::None
        } else {
            qd
        };
        Ok((vc, qd))
    }
}

/// The flow-mode keys of the merged site that a call carries: `XC` (copied by
/// `makeAnnotatedCall`) and allele filtering's `ASSEMBLED_HAPS`, `FILTERED_HAPS` and
/// `SUSP_NOISY_ADJACENT_TP_VARIANT` (set on the annotated call, HaplotypeCallerGenotypingEngine.java:
/// 263-273). None is ever set in normal mode.
const FLOW_CALL_KEYS: [&str; 4] = [
    EXT_COLLAPSED_TAG,
    HAPLOTYPES_BEFORE_FILTERING_KEY,
    HAPLOTYPES_FILTERED_KEY,
    POSSIBLE_FP_ADJACENT_TP_KEY,
];

/// `makeAnnotatedCall` for a call of `event`: `annotate`, the merged site's flow-mode keys (`XC`
/// and allele filtering's three, [`FLOW_CALL_KEYS`]) copied onto the call, then
/// `reverseTrimAlleles` when the annotated call has a different number of alleles than the merged
/// site before the genotype-count cut (the trim keeps INFO). The QD is left to the caller.
pub(crate) fn make_annotated_call(
    call: VariantContext,
    event: &EventCall,
    annotate: &mut Annotator<'_>,
) -> Result<(VariantContext, QdValue), HcError> {
    let (mut annotated, qd) = annotate(call, event)?;
    // propagate the tag indicating that the VC was collapsed (flow mode's XC), and the allele
    // filtering's haplotype counts and suspicious-site flag
    for key in FLOW_CALL_KEYS {
        if let Some(v) = event.merged.info.get(key) {
            annotated.info.insert(key.to_string(), v.clone());
        }
    }
    let vc = if annotated.alleles.len() == event.merged_allele_count_before_trimming {
        annotated
    } else {
        reverse_trim_alleles(&annotated)?
    };
    Ok((vc, qd))
}

/// The ordered output stage: one per run (GATK's one `HaplotypeCallerGenotypingEngine`), fed
/// the regions in order. The run's random generator is lent to each [`OutputStage::emit_region`]
/// call (the downsampler draws from it between regions).
#[derive(Debug, Default)]
pub struct OutputStage {
    pub deletions: UpstreamDeletions,
}

impl OutputStage {
    /// An empty queue.
    pub fn new() -> Self {
        OutputStage {
            deletions: UpstreamDeletions::new(),
        }
    }

    /// The records of one region (see the module documentation) with the default annotations
    /// of `options`, drawing the QD fix-ups from `rng`, the run's one generator.
    pub fn emit_region(
        &mut self,
        calls: RegionCalls,
        ploidy: usize,
        options: AnnotationOptions,
        rng: &mut JavaRandom,
    ) -> Result<Vec<VariantContext>, HcError> {
        self.emit_region_with(calls, ploidy, &mut default_annotator(ploidy, options), rng)
    }

    /// [`OutputStage::emit_region`] with `annotate` run on the `Deferred` events' calls.
    pub fn emit_region_with(
        &mut self,
        calls: RegionCalls,
        ploidy: usize,
        annotate: &mut Annotator<'_>,
        rng: &mut JavaRandom,
    ) -> Result<Vec<VariantContext>, HcError> {
        let mut out = Vec::with_capacity(calls.records.len());
        for record in calls.records {
            let (mut vc, qd) = match record {
                PendingRecord::Finished(f) => {
                    self.deletions
                        .record(f.call_contig, f.call_start, &f.deletion_sizes);
                    (f.vc, f.qd)
                }
                PendingRecord::Deferred(event) => {
                    let Some(f) = finish_event(&event, ploidy, &self.deletions, annotate)? else {
                        continue;
                    };
                    // recordDeletions(vc, outputAlleles): the untrimmed call's contig, start and
                    // deletions
                    self.deletions
                        .record(f.call_contig, f.call_start, &f.deletion_sizes);
                    (f.vc, f.qd)
                }
                PendingRecord::Failed(e) => return Err(e),
            };
            // fixTooHighQD: QualByDepth's draw, in event order; the reverse trim keeps INFO
            if let Some(v) = qd.resolve(rng) {
                vc.info.insert(QUAL_BY_DEPTH_KEY.to_string(), v);
            }
            out.push(vc);
        }
        Ok(out)
    }
}
