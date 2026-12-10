//! `--RGATK_THREADS`: how many threads a run uses (an rgatk extension; GATK and Picard
//! MarkDuplicates have no thread option and run on one thread).
//!
//! Every place that runs work on other threads takes its count from this one setting: BGZF
//! decompression and compression (`bam_io`), BAM indexing (`companions`), CRAM container
//! decoding (`input`) and encoding (`output`), pass 1's per-record work (`pass1`) and pass 2's
//! record rewriting (`pass2`), the last four through `par::ordered_map`, and the external
//! sorters' background spills and final sort (`sorting`). One thread means none are started:
//! everything runs on the calling thread. The output is the same for any count (spec
//! "Multithreading").
//!
//! The type lives in `rgatk_common::threads`, shared with HaplotypeCaller.
pub use rgatk_common::threads::Threads;
