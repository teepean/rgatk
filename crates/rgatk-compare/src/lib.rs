//! rgatk-compare: strict comparators for BAM files and Picard metrics files.
//!
//! "Equal" means equal DNA results (every record's fields, FLAG and tag values),
//! not equal bytes.

pub mod alignment;
pub mod bam;
pub mod index;
pub mod metrics;
pub mod raw;

pub use alignment::{detect_format, AlignmentFormat, AlignmentReader};
pub use bam::{diff_bams, diff_bams_with, BamDiff, BamDiffOptions};
pub use index::check_index;
pub use metrics::diff_metrics;
pub use raw::{diff_raw_records, RawDiff};
