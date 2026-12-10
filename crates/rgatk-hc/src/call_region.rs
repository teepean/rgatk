// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java and HaplotypeCaller.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! One assembly region through `HaplotypeCallerEngine.callRegion` (HaplotypeCallerEngine.java:
//! 754-1035) in normal VCF mode, split into the two stages of the design:
//!
//! - [`call_region`], the **region stage**: a pure function of the region. Assembly and trimming
//!   ([`assemble_region`]), the read likelihoods of the trimmed haplotypes
//!   (`computeReadLikelihoods`), the reads realigned to their best haplotype
//!   (`realignReadsToTheirBestHaplotype` + `changeEvidence`) and the per-event genotype
//!   likelihoods (`assignGenotypeLikelihoods` up to `calculateGenotypes`). No random generator,
//!   no state shared between regions.
//! - [`emit_calls`], the **ordered stage**: [`OutputStage::emit_region`] with the default
//!   annotations (`calculateGenotypes`, the upstream-deletion queue, `makeAnnotatedCall`), run
//!   on the regions in traversal order with the run's one random generator.
//!
//! `HaplotypeCaller.apply` writes the records of each region as it is applied
//! (HaplotypeCaller.java:283-285); `RMSMappingQuality.finalizeRawMQ` there is the identity in
//! normal mode (no raw MQ key is ever set).

use std::path::Path;

use noodles::sam;
use rgatk_java::random::JavaRandom;

use crate::annotate;
use crate::error::HcError;
use crate::genotyping::{genotype_region_events, EventCall};
use crate::output_stage::OutputStage;
use crate::read_likelihood_engine::compute_read_likelihoods;
use crate::realign::realign_reads_to_best_haplotype;
use crate::region_assembly::assemble_region;
use crate::regions::{samples_from_header, AssemblyRegion};
use crate::variant::VariantContext;
use crate::vcf_out::{VcfHeader, VcfWriter};

/// The region stage of `callRegion`: the region's genotyped events, in event order. Empty when
/// the region is inactive or has no reads, when trimming finds no variation, or when no reads
/// reach genotyping (GATK returns its reference model there, which normal mode drops).
/// `header` is the reads header (its read groups give the sample); `ploidy` is
/// `--sample-ploidy`. GATK's exceptions on the way are errors.
pub fn call_region(
    region: &AssemblyRegion,
    header: &sam::Header,
    ploidy: usize,
) -> Result<Vec<EventCall>, HcError> {
    let Some(ra) = assemble_region(region, header)? else {
        return Ok(Vec::new());
    };
    let Some(t) = ra.trimmed.as_ref() else {
        return Ok(Vec::new());
    };
    if !t.reaches_genotyping {
        return Ok(Vec::new());
    }
    let likelihoods = compute_read_likelihoods(&t.haplotypes, &t.reads)?;
    let realigned = realign_reads_to_best_haplotype(
        &likelihoods,
        &t.haplotypes,
        &t.haplotypes[t.ref_index],
        ra.padded_reference_loc(),
    )?;
    let calls = genotype_region_events(
        t,
        &likelihoods,
        &realigned,
        ra.full_reference_with_padding(),
        ra.padded_reference_loc(),
        ploidy,
    )?;
    // events.rs falls back to contig 0 for a haplotype without a location: a call off the
    // region's contig would be written on the wrong contig, so it is an error.
    if let Some(bad) = calls.iter().find(|c| c.merged.contig != region.span.contig) {
        return Err(HcError::Variant(format!(
            "a call at position {} is on contig index {}, not the region's contig index {}",
            bad.loc, bad.merged.contig, region.span.contig
        )));
    }
    Ok(calls)
}

/// Which default annotations the ordered stage writes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct AnnotationOptions {
    /// `-AX QualByDepth`: no QD key and no QD fix-up draws from the run's generator.
    pub exclude_qual_by_depth: bool,
}

/// The ordered stage for one region's events: [`OutputStage::emit_region`] with the default
/// annotations, drawing from `rng`, the run's one generator (the one the downsampler of
/// [`crate::find_regions`] draws from, lent to the stage for this region). Call it on the
/// regions in traversal order, at the point the walker applies them.
pub fn emit_calls(
    stage: &mut OutputStage,
    calls: Vec<EventCall>,
    ploidy: usize,
    options: AnnotationOptions,
    rng: &mut JavaRandom,
) -> Result<Vec<VariantContext>, HcError> {
    if calls.is_empty() {
        return Ok(Vec::new());
    }
    std::mem::swap(&mut stage.rng, rng);
    let out = if options.exclude_qual_by_depth {
        stage.emit_region(calls, ploidy, &mut |vc, event, rng| {
            // QualByDepth is the only annotation that draws: a scratch copy of the generator
            // keeps the run's generator where GATK's is without the annotation.
            let mut scratch = rng.clone();
            let mut vc =
                annotate::annotate(vc, &event.annotation_likelihoods, &mut scratch, ploidy)?;
            vc.info.remove(annotate::qual_by_depth::QUAL_BY_DEPTH_KEY);
            Ok(vc)
        })
    } else {
        stage.emit_region(calls, ploidy, &mut annotate::annotator(ploidy))
    };
    std::mem::swap(&mut stage.rng, rng);
    out
}

/// HaplotypeCaller's VCF output for a run (`HaplotypeCaller.onTraversalStart` / `apply`): the
/// header from the **reads** header's sequence dictionary (`getHeaderForReads()
/// .getSequenceDictionary()`) and sample, then every region's records as it is applied.
pub struct VcfCaller {
    writer: VcfWriter,
    stage: OutputStage,
    header: sam::Header,
    ploidy: usize,
    options: AnnotationOptions,
    /// Reference-dictionary contig index → the VCF header's (reads dictionary) index.
    contig_map: Vec<Option<usize>>,
    records: usize,
}

impl VcfCaller {
    /// Creates `path` (`.gz`: BGZF with a `.tbi`) and writes the header. `reference_names` are
    /// the reference dictionary's contig names, in order (region and record contigs index them).
    /// `command_line` is the complete `##GATKCommandLine` line, or empty for none.
    pub fn create(
        path: &Path,
        reads_header: &sam::Header,
        reference_names: &[String],
        ploidy: usize,
        options: AnnotationOptions,
        command_line: &str,
    ) -> Result<VcfCaller, HcError> {
        let samples = samples_from_header(reads_header);
        let sample = samples
            .first()
            .ok_or_else(|| HcError::Variant("the reads header names no sample".into()))?;
        let dict: Vec<(String, u64)> = reads_header
            .reference_sequences()
            .iter()
            .map(|(name, rs)| {
                (
                    String::from_utf8_lossy(name).into_owned(),
                    usize::from(rs.length()) as u64,
                )
            })
            .collect();
        let contig_map = reference_names
            .iter()
            .map(|n| dict.iter().position(|(d, _)| d == n))
            .collect();
        let mut vcf_header = VcfHeader::haplotype_caller(&dict, sample, "", command_line);
        if options.exclude_qual_by_depth {
            vcf_header = vcf_header.without_info(annotate::qual_by_depth::QUAL_BY_DEPTH_KEY);
        }
        Ok(VcfCaller {
            writer: VcfWriter::create(path, vcf_header)?,
            stage: OutputStage::new(),
            header: reads_header.clone(),
            ploidy,
            options,
            contig_map,
            records: 0,
        })
    }

    /// `apply(region)`: the region stage, then the ordered stage with the run's generator `rng`,
    /// and the records written.
    pub fn region(&mut self, region: &AssemblyRegion, rng: &mut JavaRandom) -> Result<(), HcError> {
        let calls = call_region(region, &self.header, self.ploidy)?;
        let records = emit_calls(&mut self.stage, calls, self.ploidy, self.options, rng)?;
        for mut vc in records {
            vc.contig = self
                .contig_map
                .get(vc.contig)
                .copied()
                .flatten()
                .ok_or_else(|| {
                    HcError::Variant(format!(
                        "contig index {} of a record is not in the reads dictionary",
                        vc.contig
                    ))
                })?;
            self.writer.write(&vc)?;
            self.records += 1;
        }
        Ok(())
    }

    /// The number of records written so far.
    pub fn records(&self) -> usize {
        self.records
    }

    /// Flushes the file (and writes the `.tbi` of a `.gz`).
    pub fn finish(self) -> Result<usize, HcError> {
        self.writer.finish()?;
        Ok(self.records)
    }
}
