//! rgatk-hc: GATK 4.6.2.0 HaplotypeCaller (normal mode) in Rust.

pub mod activity;
pub mod assembler;
pub mod assembly_out;
pub mod cigar;
pub mod cigar_utils;
pub mod clipping;
pub mod downsample;
pub mod error;
pub mod events;
pub mod filters;
pub mod finalize;
pub mod gatk_math;
pub mod graph;
pub mod haplotype;
pub mod intervals;
pub mod pileup;
pub mod profile;
pub mod read_order;
pub mod reads;
pub mod region_assembly;
pub mod region_out;
pub mod regions;
pub mod sw;
pub mod trimmer;

pub use activity::{is_active, ActivityKind, ActivityState};
pub use downsample::{DownsampleEvent, PositionalDownsampler};
pub use error::HcError;
pub use filters::{failing_hc_filter, passes_hc_filters, HcReadFilter};
pub use intervals::{padded, parse_intervals, whole_contigs, Interval};
pub use pileup::{LocusIterator, LocusPoll, PileupElement};
pub use profile::{BandPassActivityProfile, RegionSpan};
pub use reads::{iupac_transform, CigarOp, HcRead, ReadSource};
pub use regions::{find_regions, whole_contigs_in_reads_order, AssemblyRegion, RegionRunStats};
