// Ported from GATK 4.6.2.0 GenotypeGVCFs.java (apply), GenotypeGVCFsEngine.java (callRegion, regenotypeVC), GenotypingEngine.java (recordDeletions), QualByDepth.java (fixTooHighQD) and GATKVariantContextUtils.java (isSpanningDeletionOnly) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.

//! GenotypeGVCFs' work on one gVCF record, split as the run's threads share it (recon §4, §6.2,
//! §8):
//!
//! - [`process_line`] does what needs no other record: the decoding, the merge, gate 1, and, for
//!   a record without `*`, the genotyping against an empty upstream-deletion queue, the
//!   annotations (all but the QD draw) and the cleanup. A merged record carrying `*` reads the
//!   queue, so it is returned [`RecordOutcome::Deferred`].
//! - [`OrderedStage`] takes the outcomes in file order: it records each call's deletions in the
//!   run's one queue, finishes the deferred records against it, and [`OrderedStage::draw`]s the QD
//!   fix-ups from the run's one generator, dropping a spanning-deletion-only record after its
//!   draw, as `GenotypeGVCFs.apply` does.

use super::annotate::annotate_and_clean;
use super::genotype::{has_span_del, is_spanning_deletion, passes_gate_one, regenotype, Genotyped};
use super::header::InputHeader;
use super::merge::merge_record;
use super::reader::{decode_record, RawRecord};
use crate::annotate::qual_by_depth::{QdValue, QUAL_BY_DEPTH_KEY};
use crate::error::HcError;
use crate::output_stage::UpstreamDeletions;
use crate::variant::VariantContext;
use rgatk_java::random::JavaRandom;

/// What became of one gVCF record before the ordered stage.
// Outcomes are moved through, not stored in bulk; the deferred record is boxed, as it is rare.
#[allow(clippy::large_enum_variant)]
#[derive(Debug)]
pub enum RecordOutcome {
    /// Genotyped: `recordDeletions` ran with `deletion_sizes` for the record at `contig:start`;
    /// `record` is the annotated record with its QD before `fixTooHighQD`, or `None` when
    /// `isProperlyPolymorphic` or gate 2 dropped it.
    Called {
        contig: usize,
        start: i32,
        deletion_sizes: Vec<i32>,
        record: Option<(VariantContext, QdValue)>,
    },
    /// A merged record with `*` that passed gate 1, to be genotyped against the live queue.
    Deferred(Box<VariantContext>),
    /// GATK's failure on this record.
    Failed(HcError),
}

/// The record of `raw` (a gVCF variant line, never a block) as far as it goes without the
/// upstream-deletion queue (see the module documentation). `None` means skipped: gate 1 or
/// `calculateGenotypes` dropped it, and `recordDeletions` never ran.
pub fn process_line(raw: &RawRecord, header: &InputHeader) -> Option<RecordOutcome> {
    process(raw, header).unwrap_or_else(|e| Some(RecordOutcome::Failed(e)))
}

fn process(raw: &RawRecord, header: &InputHeader) -> Result<Option<RecordOutcome>, HcError> {
    let merged = merge_record(decode_record(raw, header)?, header)?;
    if has_span_del(&merged) {
        return Ok(passes_gate_one(&merged)?.then(|| RecordOutcome::Deferred(Box::new(merged))));
    }
    // A record without `*` never reads the queue: an empty one gives the same call.
    genotype_and_annotate(&merged, &UpstreamDeletions::new())
}

/// `regenotypeVC` of `merged` against `deletions`, then the annotations and the cleanup of a
/// kept record.
fn genotype_and_annotate(
    merged: &VariantContext,
    deletions: &UpstreamDeletions,
) -> Result<Option<RecordOutcome>, HcError> {
    match regenotype(merged, deletions)? {
        Genotyped::Skipped => Ok(None),
        Genotyped::Called {
            deletion_sizes,
            record,
        } => Ok(Some(RecordOutcome::Called {
            contig: merged.contig,
            start: merged.start,
            deletion_sizes,
            record: record.map(annotate_and_clean).transpose()?,
        })),
    }
}

/// The ordered stage's state: the run's one upstream-deletion queue, and the records taken and
/// not yet drawn, in file order.
#[derive(Default)]
pub struct OrderedStage {
    pub deletions: UpstreamDeletions,
    pub pending: Vec<(VariantContext, QdValue)>,
}

impl OrderedStage {
    /// Takes the next outcome in file order:
    /// - `Called`: its deletions are recorded in the queue (`recordDeletions`, which also pops
    ///   the entries the record has passed) and its record, if any, waits for its draw;
    /// - `Deferred`: re-genotyped against the live queue, then as `Called` (a skipped record
    ///   leaves the queue untouched);
    /// - `Failed`: its error.
    pub fn take(&mut self, outcome: RecordOutcome) -> Result<(), HcError> {
        match outcome {
            RecordOutcome::Failed(e) => Err(e),
            RecordOutcome::Called {
                contig,
                start,
                deletion_sizes,
                record,
            } => {
                self.deletions.record(contig, start, &deletion_sizes);
                self.pending.extend(record);
                Ok(())
            }
            // genotype_and_annotate returns only `Called`
            RecordOutcome::Deferred(merged) => {
                match genotype_and_annotate(&merged, &self.deletions)? {
                    Some(called) => self.take(called),
                    None => Ok(()),
                }
            }
        }
    }

    /// The records taken since the last draw, in file order, ready to write: each QD is
    /// resolved (`fixTooHighQD` draws one `nextGaussian` from `rng` for a QD of 35 or more, or
    /// NaN), then a spanning-deletion-only record (exactly one alt, `*`) is dropped
    /// (`GenotypeGVCFs.apply`), after its draw.
    pub fn draw(&mut self, rng: &mut JavaRandom) -> Vec<VariantContext> {
        let mut out = Vec::with_capacity(self.pending.len());
        for (mut vc, qd) in self.pending.drain(..) {
            if let Some(v) = qd.resolve(rng) {
                vc.info.insert(QUAL_BY_DEPTH_KEY.to_string(), v);
            }
            if !is_spanning_deletion_only(&vc) {
                out.push(vc);
            }
        }
        out
    }
}

/// `GATKVariantContextUtils.isSpanningDeletionOnly`: exactly one alternate allele, and it is a
/// spanning deletion.
fn is_spanning_deletion_only(vc: &VariantContext) -> bool {
    vc.alleles.len() == 2 && is_spanning_deletion(&vc.alleles[1])
}
