// Ported from GATK 4.6.2.0 GenotypingEngine.java and HaplotypeCallerGenotypingEngine.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The ordered output stage: the state GATK's genotyping engine carries across regions — the
//! upstream-deletion queue (`GenotypingEngine.upstreamDeletionsLoc`) — and the run's single
//! `JavaRandom` (`Utils.getRandomGenerator()`, seeded 47382911, read by the QD annotation). It
//! must see the regions in genomic order, one at a time.
//!
//! [`OutputStage::emit_region`] is the calling half of
//! `HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods` (HaplotypeCallerGenotypingEngine.java:
//! 261-287) for the events the region stage produced, in their order: per event
//! `calculateGenotypes` (which records the call's deletions), then — for a call — the annotations
//! (`makeAnnotatedCall`: the caller's `annotate`) and the reverse trim when the call has fewer
//! alleles than the merged site had before the genotype-count cut.

use rgatk_java::priority_queue::JavaPriorityQueue;
use rgatk_java::random::{JavaRandom, GATK_RANDOM_SEED};

use crate::calling::{calculate_genotypes, reverse_trim_alleles};
use crate::error::HcError;
use crate::genotyping::EventCall;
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

    /// `recordDeletions(vc, emittedAlleles)`: first drops, from the head, the deletions on another
    /// contig or ending before `vc`'s start; then adds, per emitted allele shorter than the
    /// reference, `(contig, start, start + refLength - alleleLength)`. A `*` (length 1) at a
    /// longer reference is recorded too, as GATK does.
    pub fn record_deletions(&mut self, vc: &VariantContext, emitted_alleles: &[Allele]) {
        while let Some(head) = self.queue.peek() {
            if head.contig != vc.contig || head.end < vc.start {
                self.queue.poll();
            } else {
                break;
            }
        }
        let ref_length = vc.reference().length() as i32;
        for allele in emitted_alleles {
            let deletion_size = ref_length - allele.length() as i32;
            if deletion_size > 0 {
                self.queue.add(DeletionLoc {
                    contig: vc.contig,
                    start: vc.start,
                    end: vc.start + deletion_size,
                });
            }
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

/// The annotator `emit_region` runs on each call (Task 8's `annotate`): the untrimmed call, its
/// event (for the likelihoods) and the run's random generator.
pub type Annotator<'a> =
    dyn FnMut(VariantContext, &EventCall, &mut JavaRandom) -> Result<VariantContext, HcError> + 'a;

/// The ordered output stage: one per run (GATK's one `HaplotypeCallerGenotypingEngine` and its
/// one random generator), fed the regions in order.
pub struct OutputStage {
    pub rng: JavaRandom,
    pub deletions: UpstreamDeletions,
}

impl Default for OutputStage {
    fn default() -> Self {
        Self::new()
    }
}

impl OutputStage {
    /// An empty queue and `new Random(GATK_RANDOM_SEED)`.
    pub fn new() -> Self {
        OutputStage {
            rng: JavaRandom::new(GATK_RANDOM_SEED),
            deletions: UpstreamDeletions::new(),
        }
    }

    /// The records of one region's events (`calls` in event order, as the region stage returns
    /// them): for each event, `calculateGenotypes`; for a call, its deletions recorded (inside
    /// GATK's `calculateGenotypes`, before the annotations), then `annotate`, then
    /// `reverseTrimAlleles` when the annotated call has a different number of alleles than the
    /// merged site before the genotype-count cut (`makeAnnotatedCall`).
    pub fn emit_region(
        &mut self,
        calls: Vec<EventCall>,
        ploidy: usize,
        annotate: &mut Annotator<'_>,
    ) -> Result<Vec<VariantContext>, HcError> {
        let mut out = Vec::new();
        for event in &calls {
            let Some(call) = calculate_genotypes(event, ploidy, &self.deletions)? else {
                continue;
            };
            // recordDeletions(vc, outputAlleles): the call has vc's contig, start and reference,
            // and the output alleles
            self.deletions.record_deletions(&call, &call.alleles);
            let annotated = annotate(call, event, &mut self.rng)?;
            out.push(
                if annotated.alleles.len() == event.merged_allele_count_before_trimming {
                    annotated
                } else {
                    reverse_trim_alleles(&annotated)?
                },
            );
        }
        Ok(out)
    }
}
