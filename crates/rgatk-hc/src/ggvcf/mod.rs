//! GenotypeGVCFs (GATK 4.6.2.0) on one single-sample HaplotypeCaller gVCF.
//!
//! - [`header`]: the input gVCF's header and the output header GATK builds from it.
//! - [`reader`]: the gVCF reader (GATK's startup checks, the per-record contig checks, block
//!   records skipped) and htsjdk's decoding of a record.

pub mod header;
pub mod reader;
