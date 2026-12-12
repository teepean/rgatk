//! rgatk-hc: GATK 4.6.2.0 HaplotypeCaller (normal and GVCF modes) and GenotypeGVCFs in Rust.

pub mod activity;
#[doc(hidden)]
pub mod activity_chunk;
pub mod af_calculator;
pub mod annotate;
pub mod assembler;
pub mod assembly_out;
pub mod bgzf_pipeline;
pub mod call_region;
pub mod calling;
pub mod chunked;
pub mod cigar;
pub mod cigar_utils;
pub mod clipping;
pub mod downsample;
pub mod error;
pub mod events;
pub mod filters;
pub mod finalize;
pub mod flow;
pub mod frd;
pub mod gatk_math;
pub mod genotype_counts;
pub mod genotype_likelihoods;
pub mod genotyping;
pub mod ggvcf;
pub mod graph;
pub mod gvcf;
pub mod haplotype;
pub mod help;
pub mod intervals;
pub mod likelihoods;
pub mod output_stage;
pub mod pairhmm;
pub mod par;
pub mod phasing;
pub mod pileup;
pub mod profile;
#[doc(hidden)]
pub mod read_front;
pub mod read_likelihood_engine;
pub mod read_order;
pub mod reads;
pub mod realign;
pub mod refmodel;
pub mod region_assembly;
pub mod region_out;
pub mod regions;
pub mod run;
pub mod sw;
pub mod trimmer;
pub mod variant;
pub mod vcf_out;

pub use activity::{is_active, ActivityKind, ActivityState};
pub use downsample::{DownsampleEvent, PositionalDownsampler};
pub use error::HcError;
pub use filters::{failing_hc_filter, failing_hc_filter_in, passes_hc_filters, HcReadFilter};
pub use ggvcf::{run_genotype_gvcfs, GgvcfRunConfig, GgvcfRunSummary, GgvcfTuning};
pub use intervals::{padded, parse_intervals, whole_contigs, Interval};
pub use pileup::{LocusIterator, LocusPoll, PileupElement};
pub use profile::{BandPassActivityProfile, RegionSpan};
pub use reads::{iupac_transform, CigarOp, HcRead, ReadSource};
pub use regions::{
    check_reads_only_contigs, find_regions, find_regions_in, reads_order_contigs,
    whole_contigs_in_reads_order, whole_contigs_in_reads_order_in, AssemblyRegion, CellRandom,
    RegionRunStats, RegionSink, RunRandom,
};
#[doc(hidden)]
pub use regions::{find_regions_traced, ReaderHooks, TraceEvent};
pub use run::{run_haplotype_caller, HcRunConfig, HcRunSummary};
