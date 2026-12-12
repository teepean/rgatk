// Ported from GATK 4.6.2.0 HaplotypeCaller.java (onTraversalStart, apply, closeTool),
// HaplotypeCallerEngine.java (makeVCFWriter, the GVCF header) and GVCFWriter.java (add, close)
// (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE).
// Changes: translated to Rust by rgatk contributors, 2026.
//! The ordered GVCF output stage and the GVCF file of a run.
//!
//! [`GvcfOutputStage`] holds the state GATK carries across regions in GVCF mode, run on the
//! regions in traversal order: the upstream-deletion queue (`recordDeletions` of every call) and
//! the block combiner (`GVCFWriter`: the open block and the deletion marker). It also finishes
//! the regions whose events carry a `*` allele (their tail reads the queue). It never draws from
//! the run's random generator (GVCF mode has no QD annotation).
//!
//! [`GvcfCaller`] is HaplotypeCaller's GVCF output for a run: the GVCF header, then every
//! region's records as the combiner finalises them, then the last open block at the end.

use std::path::Path;

use noodles::sam;

use super::region::{GvcfPending, GvcfRegionOutput};
use super::{GvcfBlockCombiner, GvcfItem};
use crate::error::HcError;
use crate::flow::EngineMode;
use crate::output_stage::UpstreamDeletions;
use crate::variant::VariantContext;
use crate::vcf_out::{RecordOutput, VcfHeader};

/// The ordered GVCF stage: one per run, fed the regions in order.
pub struct GvcfOutputStage {
    pub deletions: UpstreamDeletions,
    pub combiner: GvcfBlockCombiner,
}

impl GvcfOutputStage {
    /// An empty queue and a combiner over `partitions` (from [`super::parse_partitions`]), with
    /// `--floor-blocks` when `floor_blocks`.
    pub fn new(partitions: Vec<(i32, i32)>, floor_blocks: bool) -> GvcfOutputStage {
        GvcfOutputStage {
            deletions: UpstreamDeletions::new(),
            combiner: GvcfBlockCombiner::new(partitions, floor_blocks),
        }
    }

    /// The records one region's items finalise, in order: each site goes to the combiner; each
    /// call records its deletions in the queue, then goes to the combiner; the deletions of a
    /// call that is not output go to the queue only; a failed item raises its error; a deferred
    /// region is finished against the queue
    /// ([`super::region::DeferredGvcfRegion::finish`], which records its deletions) and its
    /// items go to the combiner. The open block stays open (it may continue in the next region).
    pub fn emit_region(&mut self, out: GvcfRegionOutput) -> Result<Vec<VariantContext>, HcError> {
        let mut records = Vec::new();
        for item in out.items {
            if let GvcfPending::Deferred(region) = item {
                for item in region.finish(&mut self.deletions)? {
                    self.submit(item, false, &mut records)?;
                }
            } else {
                self.submit(item, true, &mut records)?;
            }
        }
        Ok(records)
    }

    /// One item to the combiner; a call's (or vanished call's) deletions go to the queue first
    /// unless already `recorded`.
    fn submit(
        &mut self,
        item: GvcfPending,
        record: bool,
        records: &mut Vec<VariantContext>,
    ) -> Result<(), HcError> {
        match item {
            GvcfPending::Site(site) => self.combiner.submit(GvcfItem::Site(site), records),
            GvcfPending::Finished(f) => {
                if record {
                    self.deletions
                        .record(f.call_contig, f.call_start, &f.deletion_sizes);
                }
                let f = *f;
                self.combiner
                    .submit(GvcfItem::Record(Box::new(f.vc)), records)
            }
            GvcfPending::Deletions {
                contig,
                start,
                sizes,
            } => {
                if record {
                    self.deletions.record(contig, start, &sizes);
                }
                Ok(())
            }
            GvcfPending::Failed(e) => Err(*e),
            GvcfPending::Deferred(_) => Err(HcError::Internal(
                "a deferred region inside a deferred region".to_owned(),
            )),
        }
    }

    /// The end of input (`GVCFWriter.close` → `signalEndOfInput`): the open block, if any.
    pub fn finish(mut self) -> Vec<VariantContext> {
        let mut records = Vec::new();
        self.combiner.finish(&mut records);
        records
    }
}

/// HaplotypeCaller's GVCF output for a run (`onTraversalStart` / `apply` / `closeTool` with a
/// `GVCFWriter`): the GVCF header, then every region's records as the ordered stage finalises
/// them, then the open block at the end.
pub struct GvcfCaller {
    out: RecordOutput,
    stage: GvcfOutputStage,
}

impl GvcfCaller {
    /// Creates the output beside `path` (moved into place by [`GvcfCaller::finish`]) and writes
    /// the GVCF header for `ploidy` and the GQ band `partitions` ([`super::parse_partitions`] of
    /// the bands), which the combiner then uses. `reference_names`, `command_line`,
    /// `create_index` and `writer_threads` are as for [`RecordOutput::create`].
    #[allow(clippy::too_many_arguments)]
    pub fn create(
        path: &Path,
        reads_header: &sam::Header,
        reference_names: &[String],
        ploidy: usize,
        partitions: Vec<(i32, i32)>,
        floor_blocks: bool,
        command_line: Option<&str>,
        create_index: bool,
        writer_threads: usize,
    ) -> Result<GvcfCaller, HcError> {
        GvcfCaller::create_in(
            path,
            reads_header,
            reference_names,
            ploidy,
            partitions,
            floor_blocks,
            command_line,
            create_index,
            writer_threads,
            &EngineMode::Normal,
        )
    }

    /// [`GvcfCaller::create`] for a run in `mode`: under `Flow` the header has flow mode's lines
    /// ([`VcfHeader::with_flow_lines`] at `ploidy`). `Normal` is [`GvcfCaller::create`].
    #[allow(clippy::too_many_arguments)]
    pub fn create_in(
        path: &Path,
        reads_header: &sam::Header,
        reference_names: &[String],
        ploidy: usize,
        partitions: Vec<(i32, i32)>,
        floor_blocks: bool,
        command_line: Option<&str>,
        create_index: bool,
        writer_threads: usize,
        mode: &EngineMode,
    ) -> Result<GvcfCaller, HcError> {
        let out = RecordOutput::create(
            path,
            reads_header,
            reference_names,
            command_line,
            create_index,
            writer_threads,
            |dict, sample, command_line_line| {
                let header = VcfHeader::haplotype_caller_gvcf(
                    dict,
                    sample,
                    command_line_line,
                    ploidy,
                    &partitions,
                );
                match mode.flow() {
                    Some(cfg) => header.with_flow_lines(cfg, ploidy),
                    None => header,
                }
            },
        )?;
        Ok(GvcfCaller {
            out,
            stage: GvcfOutputStage::new(partitions, floor_blocks),
        })
    }

    /// The ordered stage of one region ([`GvcfOutputStage::emit_region`]); the records are not
    /// written yet.
    pub fn emit(&mut self, out: GvcfRegionOutput) -> Result<Vec<VariantContext>, HcError> {
        self.stage.emit_region(out)
    }

    /// Writes records ([`GvcfCaller::emit`]), in order.
    pub fn write(&mut self, records: Vec<VariantContext>) -> Result<(), HcError> {
        self.out.write(records)
    }

    /// Writes the open block, flushes the file (and writes the `.tbi` of a `.gz`); the number of
    /// records written. When writing the open block fails, the writer pipeline's error of an
    /// earlier record comes first ([`GvcfCaller::abort`]).
    pub fn finish(self) -> Result<usize, HcError> {
        let GvcfCaller { mut out, stage } = self;
        if let Err(e) = out.write(stage.finish()) {
            return Err(out.abort().unwrap_or(e));
        }
        out.finish()
    }

    /// Gives up the output after a failed run ([`RecordOutput::abort`]; the open block is not
    /// written): the writer pipeline's first error, which comes before the run's own.
    pub fn abort(self) -> Option<HcError> {
        self.out.abort()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::call_region::FinishedCall;
    use crate::gvcf::{parse_partitions, PlVec, RefSite, DEFAULT_GQ_BANDS};
    use crate::variant::{Allele, Genotype};

    fn site(pos: i32, gq: i32, dp: i32) -> GvcfPending {
        GvcfPending::Site(RefSite {
            contig: 0,
            pos,
            ref_base: b'A',
            ploidy: 2,
            pl: PlVec::from_slice(&[0, gq, gq * 2]).unwrap(),
            gq,
            dp,
        })
    }

    /// A block runs on across regions; a failed item raises its error after the records before
    /// it; the open block comes out at the end.
    #[test]
    fn blocks_span_regions_and_errors_come_in_order() {
        let parts = parse_partitions(&DEFAULT_GQ_BANDS).unwrap();
        let mut stage = GvcfOutputStage::new(parts.clone(), false);
        let r1 = stage
            .emit_region(GvcfRegionOutput {
                items: (1..=10).map(|p| site(p, 99, 30)).collect(),
                ..Default::default()
            })
            .unwrap();
        assert!(r1.is_empty());
        let r2 = stage
            .emit_region(GvcfRegionOutput {
                items: (11..=20).map(|p| site(p, 99, 30)).collect(),
                ..Default::default()
            })
            .unwrap();
        assert!(r2.is_empty());
        let r3 = stage
            .emit_region(GvcfRegionOutput {
                items: vec![site(21, 5, 2)],
                ..Default::default()
            })
            .unwrap();
        assert_eq!(r3.len(), 1);
        assert_eq!((r3[0].start, r3[0].end), (1, 20));
        let last = stage.finish();
        assert_eq!((last[0].start, last[0].end), (21, 21));

        let mut stage = GvcfOutputStage::new(parts, false);
        let e = stage
            .emit_region(GvcfRegionOutput {
                items: vec![
                    site(1, 10, 3),
                    GvcfPending::Failed(Box::new(HcError::Internal("boom".into()))),
                ],
                ..Default::default()
            })
            .unwrap_err();
        assert!(e.to_string().contains("boom"));
    }

    /// A call records its deletions and breaks the block; the reference sites it covers are
    /// dropped.
    #[test]
    fn a_call_records_deletions_and_drops_covered_sites() {
        let parts = parse_partitions(&DEFAULT_GQ_BANDS).unwrap();
        let mut stage = GvcfOutputStage::new(parts, false);
        let mut vc = VariantContext::new(
            0,
            3,
            5,
            vec![
                Allele::create(b"ACG", true).unwrap(),
                Allele::create(b"A", false).unwrap(),
                Allele::create(b"<NON_REF>", false).unwrap(),
            ],
        )
        .unwrap();
        vc.genotype = Some(Genotype {
            alleles: vec![Some(0), Some(1)],
            ..Genotype::default()
        });
        let call = FinishedCall {
            vc,
            deletion_sizes: vec![2],
            call_contig: 0,
            call_start: 3,
            qd: crate::call_region::QdValue::None,
            called_haplotypes: Vec::new(),
        };
        let mut items = vec![
            site(1, 50, 20),
            site(2, 50, 20),
            GvcfPending::Finished(Box::new(call)),
        ];
        items.extend((3..=8).map(|p| site(p, 50, 20)));
        let out = stage
            .emit_region(GvcfRegionOutput {
                items,
                ..Default::default()
            })
            .unwrap();
        assert_eq!(out.len(), 2);
        assert_eq!((out[0].start, out[0].end), (1, 2));
        assert_eq!(out[1].start, 3);
        assert_eq!(stage.deletions.len(), 1);
        let last = stage.finish();
        assert_eq!((last[0].start, last[0].end), (6, 8));
    }

    /// The deletions of a call that is not output go to the queue only: no record, and the
    /// block runs on over the call's span.
    #[test]
    fn deletions_of_vanished_calls_are_queued_only() {
        let parts = parse_partitions(&DEFAULT_GQ_BANDS).unwrap();
        let mut stage = GvcfOutputStage::new(parts, false);
        let mut items = vec![GvcfPending::Deletions {
            contig: 0,
            start: 3,
            sizes: vec![1],
        }];
        items.extend((1..=8).map(|p| site(p, 50, 20)));
        let out = stage
            .emit_region(GvcfRegionOutput {
                items,
                ..Default::default()
            })
            .unwrap();
        assert!(out.is_empty());
        assert_eq!(stage.deletions.len(), 1);
        let last = stage.finish();
        assert_eq!(last.len(), 1);
        assert_eq!((last[0].start, last[0].end), (1, 8));
    }
}
