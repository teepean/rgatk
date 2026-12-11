//! GenotypeGVCFs (GATK 4.6.2.0) on one single-sample HaplotypeCaller gVCF.
//!
//! - [`header`]: the input gVCF's header and the output header GATK builds from it.
//! - [`reader`]: the gVCF reader (GATK's startup checks, the per-record contig checks, block
//!   records skipped) and htsjdk's decoding of a record.
//! - [`merge`]: the merger's handling of one record (`<NON_REF>` removed, PL/AD cut, GT rules,
//!   INFO re-typed).
//! - [`genotype`]: the re-genotyping of a merged record, up to the annotations.
//! - [`annotate`]: the annotations of a kept record (MQ, AC/AN/AF, ExcessHet, FS, SOR, QD) and the
//!   genotype cleanup.
//! - [`stage`]: one record as far as it goes alone, and the ordered stage (the upstream-deletion
//!   queue, the deferred `*` records, the QD draws).
//! - [`run`]: a whole run ([`run_genotype_gvcfs`]).

pub mod annotate;
pub mod genotype;
pub mod header;
pub mod merge;
pub mod reader;
pub mod run;
pub mod stage;

pub use run::{
    run_genotype_gvcfs, run_genotype_gvcfs_with_hook, ChunkHook, GgvcfRunConfig, GgvcfRunSummary,
    GgvcfTuning,
};
