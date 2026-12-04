//! rgatk-compare: strict comparators for BAM files and Picard metrics files.
//!
//! "Equal" means equal DNA results (every record's fields, FLAG and tag values),
//! not equal bytes.

pub mod bam;
pub mod metrics;

pub use bam::{diff_bams, diff_bams_with, BamDiff, BamDiffOptions};
pub use metrics::diff_metrics;
