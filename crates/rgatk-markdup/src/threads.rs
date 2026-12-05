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
use std::num::NonZeroUsize;

/// A thread count of at least one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Threads(NonZeroUsize);

impl Threads {
    /// One thread: no worker threads at all.
    pub const ONE: Threads = Threads(NonZeroUsize::MIN);

    /// The available parallelism (`std::thread::available_parallelism`), or 1 when it cannot be
    /// determined: the default.
    pub fn available() -> Threads {
        Threads(std::thread::available_parallelism().unwrap_or(NonZeroUsize::MIN))
    }

    /// `n` threads; None for 0.
    pub fn new(n: usize) -> Option<Threads> {
        NonZeroUsize::new(n).map(Threads)
    }

    pub fn get(self) -> usize {
        self.0.get()
    }

    /// The count as noodles' worker counts take it.
    pub fn non_zero(self) -> NonZeroUsize {
        self.0
    }

    /// True for one thread (run everything on the calling thread).
    pub fn is_single(self) -> bool {
        self.0.get() == 1
    }
}

impl Default for Threads {
    fn default() -> Threads {
        Threads::available()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts() {
        assert_eq!(Threads::new(0), None);
        assert_eq!(Threads::new(3).unwrap().get(), 3);
        assert!(Threads::ONE.is_single() && !Threads::new(2).unwrap().is_single());
        assert!(Threads::available().get() >= 1);
    }
}
