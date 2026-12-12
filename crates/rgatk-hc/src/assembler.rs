// Ported from GATK 4.6.2.0 ReadThreadingAssembler.java, AssemblyBasedCallerUtils.java, AssemblyResultSet.java, AssemblyResult.java, ReferenceConfidenceModel.java, AssemblyRegion.java, HaplotypeCallerReadThreadingAssemblerArgumentCollection.java, ReadThreadingAssemblerArgumentCollection.java, AssemblyBasedCallerArgumentCollection.java and ReadUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Local assembly: `AssemblyBasedCallerUtils.assembleReads` with HaplotypeCaller's normal-mode
//! arguments ([`assemble_reads`]) and the `ReadThreadingAssembler` it runs
//! ([`ReadThreadingAssembler`], seq-graph mode only).
//!
//! `assembleReads` finalises the region's reads, takes the reference over the padded span
//! (the reference haplotype) and over the padded span plus 500 bases each side (clipped to the
//! contig), and runs `runLocalAssembly`:
//!
//! 1. every read is hard-clipped of its soft clips (no read error correction in normal mode);
//! 2. `assemble`: a graph for every kmer size (10 and 25), and only if every one of them is
//!    `null`, 35, 45, ... 85 until one is not; the last attempt allows non-unique reference
//!    kmers and low-complexity graphs. `createGraph` gives a FAILED result when the reference is
//!    shorter than the kmer, and `null` for non-unique reference kmers, a cycle after pruning or
//!    a low-quality graph; otherwise it recovers dangling tails and heads, removes the paths not
//!    connected to the reference and cleans the sequence graph;
//! 3. `findBestPaths` over the graphs with variation, in order: the k-best paths (128 per graph)
//!    aligned to the reference haplotype (`CigarUtils.calculateCigar`, soft-clip overhangs),
//!    dropping failed alignments, paths with an `N` operator or under 30 reference bases, and
//!    paths whose alignment length cannot be fixed by the indel strategy; after each graph a
//!    non-reference copy of the reference is removed and the reference haplotype appended (if
//!    any haplotype was found), and the result set becomes that list.
//!
//! Under `--flow-mode ADVANCED` ([`assemble_reads_in`]) the region is finalised the flow way,
//! the assembler is [`ReadThreadingAssembler::flow_mode`] (the mode's base gate; with
//! `--adaptive-pruning`, GATK's `AdaptiveChainPruner` and prune factor 0, which also reaches
//! dangling-end recovery) and the collapse size is read from the header before assembly
//! ([`FlowAssembly`]).
//!
//! Haplotypes keep GATK's `LinkedHashSet` order (insertion order, `equals` = bases and the
//! reference flag). The `HashMap<SeqGraph, AssemblyResult>` of `assembleKmerGraphsAndHaplotypeCall`
//! only feeds debug output and the discovered-haplotype bookkeeping, so it is not kept.

use noodles::sam;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;

use crate::cigar::{cigar_string, reference_length};
use crate::cigar_utils::calculate_cigar;
use crate::clipping::hard_clip_soft_clipped_bases;
use crate::error::HcError;
use crate::finalize::{finalize_region, finalize_region_with};
use crate::flow::collapse::FlowAssembly;
use crate::flow::read_group::{collapse_hmer_size, FlowOrderReadGroups};
use crate::flow::{EngineMode, FlowConfig};
use crate::graph::adaptive_pruner::{prune_adaptive, AdaptivePruning};
use crate::graph::chain_pruner::prune_low_weight_chains;
use crate::graph::kbest::find_best_haplotypes;
use crate::graph::read_threading::ReadThreadingGraph;
use crate::graph::{BaseEdge, SeqGraph, SeqVertex};
use crate::haplotype::Haplotype;
use crate::reads::{CigarOp, HcRead};
use crate::regions::{AssemblyRegion, MIN_BASE_QUALITY_SCORE};
use crate::sw::{SwOverhang, NEW_SW_PARAMETERS};

/// `AssemblyBasedCallerUtils.REFERENCE_PADDING_FOR_ASSEMBLY`.
pub const REFERENCE_PADDING_FOR_ASSEMBLY: i32 = 500;
/// `ReadThreadingAssembler.MIN_HAPLOTYPE_REFERENCE_LENGTH`.
pub const MIN_HAPLOTYPE_REFERENCE_LENGTH: i32 = 30;
/// `ReadThreadingAssembler.DEFAULT_NUM_PATHS_PER_GRAPH` (`--max-num-haplotypes-in-population`).
pub const DEFAULT_NUM_PATHS_PER_GRAPH: usize = 128;
const KMER_SIZE_ITERATION_INCREASE: usize = 10;
const MAX_KMER_ITERATIONS_TO_ATTEMPT: usize = 6;

/// The pending-sequence key of reads whose sample is Java `null` (no read group, or one without
/// `SM`): a key no SAM sample name can spell.
const NULL_SAMPLE: &str = "\u{0}null";

fn err(msg: impl Into<String>) -> HcError {
    HcError::Assembly(msg.into())
}

/// `AssemblyResult.Status`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AssemblyStatus {
    Failed,
    JustAssembledReference,
    AssembledSomeVariation,
}

/// `AssemblyResult` (seq-graph mode: no read-threading graph is kept).
#[derive(Clone, Debug)]
pub struct AssemblyResult {
    pub status: AssemblyStatus,
    /// `None` only for [`AssemblyStatus::Failed`].
    pub seq_graph: Option<SeqGraph>,
    pub kmer_size: usize,
}

/// What `createGraph` gave for one kmer size.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KmerOutcome {
    /// A FAILED result: the reference haplotype is shorter than the kmer.
    Failed,
    /// `null`: the reference has non-unique kmers.
    NonUniqueReference,
    /// `null`: the pruned read-threading graph has a cycle.
    Cycle,
    /// `null`: `isLowQualityGraph`.
    LowQuality,
    /// `JUST_ASSEMBLED_REFERENCE`.
    JustReference,
    /// `ASSEMBLED_SOME_VARIATION`.
    Variation,
}

impl KmerOutcome {
    /// One letter: F, U, C, L, R or V.
    pub fn code(self) -> char {
        match self {
            KmerOutcome::Failed => 'F',
            KmerOutcome::NonUniqueReference => 'U',
            KmerOutcome::Cycle => 'C',
            KmerOutcome::LowQuality => 'L',
            KmerOutcome::JustReference => 'R',
            KmerOutcome::Variation => 'V',
        }
    }
}

/// The kmer sizes `createGraph` tried, in order, with what each gave.
pub type KmerTrace = Vec<(usize, KmerOutcome)>;

/// `AssemblyResultSet` as `runLocalAssembly` leaves it.
#[derive(Clone, Debug)]
pub struct AssemblyResultSet {
    /// `getHaplotypeList()`: the result-set order (GATK's `LinkedHashSet`).
    pub haplotypes: Vec<Haplotype>,
    /// The index of the reference haplotype in `haplotypes` (`getReferenceHaplotype()`).
    pub ref_index: usize,
    /// The reference over `padded_reference_loc`.
    pub full_reference_with_padding: Vec<u8>,
    /// The padded span plus [`REFERENCE_PADDING_FOR_ASSEMBLY`] each side, clipped to the contig
    /// (1-based, inclusive).
    pub padded_reference_loc: (i32, i32),
    /// The finalised reads of the region (`getRegionForGenotyping().getReads()`).
    pub region_reads: Vec<HcRead>,
    /// The `variationPresent` field: set once a non-reference haplotype entered the set.
    pub variation_present: bool,
    /// Every kmer size `createGraph` tried, in order, with what it gave (diagnostics).
    pub kmer_outcomes: KmerTrace,
    /// `findBestPaths`' `failedCigars`: paths whose alignment failed or needed the indel strategy.
    pub failed_cigars: usize,
    /// Paths dropped for an `N` operator or fewer than 30 reference bases (diagnostics).
    pub skipped_paths: usize,
}

impl AssemblyResultSet {
    /// `getReferenceHaplotype()`.
    pub fn reference_haplotype(&self) -> &Haplotype {
        &self.haplotypes[self.ref_index]
    }

    /// `isVariationPresent()`: the flag and more than one haplotype.
    pub fn is_variation_present(&self) -> bool {
        self.variation_present && self.haplotypes.len() > 1
    }
}

/// The haplotype set of an `AssemblyResultSet` under construction (`add`, `replaceAllHaplotypes`).
struct HaplotypeSet {
    haplotypes: Vec<Haplotype>,
    has_ref: bool,
    variation_present: bool,
}

impl HaplotypeSet {
    /// `add(h)`: appended unless an equal haplotype is present.
    fn add(&mut self, h: Haplotype) -> Result<bool, HcError> {
        if self.haplotypes.contains(&h) {
            return Ok(false);
        }
        if h.is_ref {
            // updateReferenceHaplotype
            if self.has_ref {
                return Err(err(
                    "the assembly-result-set already have a reference haplotype that is different",
                ));
            }
            self.has_ref = true;
        }
        self.haplotypes.push(h);
        Ok(true)
    }

    /// `replaceAllHaplotypes(list)`.
    fn replace_all(&mut self, list: &[Haplotype]) -> Result<(), HcError> {
        self.haplotypes.clear();
        self.has_ref = false;
        for h in list {
            self.add(h.clone())?;
            if h.is_non_reference() {
                self.variation_present = true;
            }
        }
        Ok(())
    }
}

/// The `ChainPruner` a `ReadThreadingAssembler` runs on each read-threading graph.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ChainPrunerKind {
    /// `LowWeightChainPruner(pruneFactor)`.
    LowWeight(u32),
    /// `AdaptiveChainPruner` (`--adaptive-pruning`).
    Adaptive(AdaptivePruning),
}

/// GATK's `ReadThreadingAssembler` (seq-graph mode).
#[derive(Clone, Debug)]
pub struct ReadThreadingAssembler {
    kmer_sizes: Vec<usize>,
    dont_increase_kmer_sizes_for_cycles: bool,
    allow_non_unique_kmers_in_ref: bool,
    num_pruning_samples: usize,
    /// The prune factor of dangling-end recovery (and of the low-weight pruner).
    prune_factor: u32,
    chain_pruner: ChainPrunerKind,
    num_best_haplotypes_per_graph: usize,
    min_matching_bases_to_dangling_end_recovery: i32,
    recover_dangling_branches: bool,
    min_dangling_branch_length: usize,
    remove_paths_not_connected_to_ref: bool,
    just_return_raw_graph: bool,
    min_base_quality_to_use_in_assembly: u8,
}

impl ReadThreadingAssembler {
    /// `hcArgs.createReadThreadingAssembler()` with every default: kmer sizes 10 and 25 with
    /// escalation, unique reference kmers required, one pruning sample, prune factor 2, 128
    /// haplotypes per graph, `--num-matching-bases-in-dangling-end-to-recover` -1 (legacy head
    /// merging), dangling branches recovered with minimum length 4, minimum base quality 10.
    pub fn normal_mode() -> Self {
        ReadThreadingAssembler {
            kmer_sizes: vec![10, 25],
            dont_increase_kmer_sizes_for_cycles: false,
            allow_non_unique_kmers_in_ref: false,
            num_pruning_samples: 1,
            prune_factor: 2,
            chain_pruner: ChainPrunerKind::LowWeight(2),
            num_best_haplotypes_per_graph: DEFAULT_NUM_PATHS_PER_GRAPH,
            min_matching_bases_to_dangling_end_recovery: -1,
            recover_dangling_branches: true,
            min_dangling_branch_length: 4,
            remove_paths_not_connected_to_ref: true,
            just_return_raw_graph: false,
            min_base_quality_to_use_in_assembly: MIN_BASE_QUALITY_SCORE,
        }
    }

    /// `hcArgs.createReadThreadingAssembler()` under `--flow-mode ADVANCED` with `cfg`'s values:
    /// as [`ReadThreadingAssembler::normal_mode`], but the minimum base quality is
    /// `cfg.min_base_quality` (`setMinBaseQualityToUseInAssembly(minBaseQualityScore)`, 0 under
    /// the mode), and with `cfg.adaptive_pruning` the pruner is `AdaptiveChainPruner(0.001,
    /// cfg.pruning_lod_threshold, 9.210340371976184, 100)` with prune factor 0
    /// (`useAdaptivePruning ? 0 : minPruneFactor`, which dangling-end recovery also gets: it then
    /// follows every edge); without it, `LowWeightChainPruner(2)` and prune factor 2.
    pub fn flow_mode(cfg: &FlowConfig) -> Self {
        let (prune_factor, chain_pruner) = if cfg.adaptive_pruning {
            (
                0,
                ChainPrunerKind::Adaptive(AdaptivePruning::with_lod(cfg.pruning_lod_threshold)),
            )
        } else {
            (2, ChainPrunerKind::LowWeight(2))
        };
        ReadThreadingAssembler {
            prune_factor,
            chain_pruner,
            min_base_quality_to_use_in_assembly: cfg.min_base_quality,
            ..Self::normal_mode()
        }
    }

    /// The assembler of `mode`: [`ReadThreadingAssembler::normal_mode`] or
    /// [`ReadThreadingAssembler::flow_mode`].
    pub fn for_mode(mode: &EngineMode) -> Self {
        match mode.flow() {
            None => Self::normal_mode(),
            Some(cfg) => Self::flow_mode(cfg),
        }
    }

    /// The chain pruner it runs.
    pub fn chain_pruner(&self) -> ChainPrunerKind {
        self.chain_pruner
    }

    /// The prune factor dangling-end recovery gets.
    pub fn prune_factor(&self) -> u32 {
        self.prune_factor
    }

    /// The minimum base quality a kmer's bases need to be threaded.
    pub fn min_base_quality(&self) -> u8 {
        self.min_base_quality_to_use_in_assembly
    }

    /// The `@VisibleForTesting` constructor `(maxAllowedPaths, kmerSizes, pruneFactor)`: no kmer
    /// escalation, non-unique reference kmers allowed, 3 matching bases for dangling-end
    /// recovery, minimum dangling branch length 0. Panics if `max_allowed_paths` is 0 (GATK's
    /// `IllegalArgumentException`).
    pub fn for_testing(
        max_allowed_paths: usize,
        kmer_sizes: Vec<usize>,
        prune_factor: u32,
    ) -> Self {
        assert!(
            max_allowed_paths >= 1,
            "numBestHaplotypesPerGraph should be >= 1 but got {max_allowed_paths}"
        );
        let mut kmer_sizes = kmer_sizes;
        kmer_sizes.sort_unstable();
        ReadThreadingAssembler {
            kmer_sizes,
            dont_increase_kmer_sizes_for_cycles: true,
            allow_non_unique_kmers_in_ref: true,
            num_pruning_samples: 1,
            prune_factor,
            chain_pruner: ChainPrunerKind::LowWeight(prune_factor),
            num_best_haplotypes_per_graph: max_allowed_paths,
            min_matching_bases_to_dangling_end_recovery: 3,
            recover_dangling_branches: true,
            min_dangling_branch_length: 0,
            remove_paths_not_connected_to_ref: true,
            just_return_raw_graph: false,
            min_base_quality_to_use_in_assembly: 10,
        }
    }

    /// `new ReadThreadingAssembler()` (tests): 128 paths, kmer 25, prune factor 2.
    pub fn default_for_testing() -> Self {
        Self::for_testing(DEFAULT_NUM_PATHS_PER_GRAPH, vec![25], 2)
    }

    pub fn set_recover_dangling_branches(&mut self, value: bool) {
        self.recover_dangling_branches = value;
    }

    pub fn set_remove_paths_not_connected_to_ref(&mut self, value: bool) {
        self.remove_paths_not_connected_to_ref = value;
    }

    pub fn set_just_return_raw_graph(&mut self, value: bool) {
        self.just_return_raw_graph = value;
    }

    pub fn set_min_dangling_branch_length(&mut self, value: usize) {
        self.min_dangling_branch_length = value;
    }

    /// `getExpandedKmerList`: the kmer sizes, then (unless escalation is off) six more, each 10
    /// above the previous, from the largest.
    pub fn expanded_kmer_list(&self) -> Vec<usize> {
        let mut out = self.kmer_sizes.clone();
        if !self.dont_increase_kmer_sizes_for_cycles {
            let mut k = self.max_kmer() + KMER_SIZE_ITERATION_INCREASE;
            for _ in 0..MAX_KMER_ITERATIONS_TO_ATTEMPT {
                out.push(k);
                k += KMER_SIZE_ITERATION_INCREASE;
            }
        }
        out
    }

    fn max_kmer(&self) -> usize {
        *self
            .kmer_sizes
            .iter()
            .max()
            .expect("Array size cannot be 0!")
    }

    /// `assemble(reads, refHaplotype, header, ...)`: the non-null `createGraph` results, in
    /// order. The reads' samples come from their read groups in `header`.
    pub fn assemble(
        &self,
        reads: &[HcRead],
        header: &sam::Header,
        ref_haplotype: &Haplotype,
    ) -> Result<Vec<AssemblyResult>, HcError> {
        let samples = sample_names(reads, header);
        Ok(self
            .assemble_traced(reads, &samples, ref_haplotype, &mut false)?
            .0)
    }

    /// `assemble`, with the kmer trace; `pruner_ties` is set when the adaptive pruner stopped at
    /// its variant cap with tied chains on one of the graphs.
    fn assemble_traced(
        &self,
        reads: &[HcRead],
        samples: &[String],
        ref_haplotype: &Haplotype,
        pruner_ties: &mut bool,
    ) -> Result<(Vec<AssemblyResult>, KmerTrace), HcError> {
        let mut results = Vec::new();
        let mut trace = Vec::new();
        for &k in &self.kmer_sizes {
            let (outcome, result) = self.create_graph(
                reads,
                samples,
                &ref_haplotype.bases,
                k,
                self.dont_increase_kmer_sizes_for_cycles,
                self.allow_non_unique_kmers_in_ref,
                pruner_ties,
            )?;
            trace.push((k, outcome));
            results.extend(result);
        }
        if results.is_empty() && !self.dont_increase_kmer_sizes_for_cycles {
            let mut k = self.max_kmer() + KMER_SIZE_ITERATION_INCREASE;
            let mut num_iterations = 1;
            while results.is_empty() && num_iterations <= MAX_KMER_ITERATIONS_TO_ATTEMPT {
                // on the last attempt we will allow low complexity graphs
                let last_attempt = num_iterations == MAX_KMER_ITERATIONS_TO_ATTEMPT;
                let (outcome, result) = self.create_graph(
                    reads,
                    samples,
                    &ref_haplotype.bases,
                    k,
                    last_attempt,
                    last_attempt,
                    pruner_ties,
                )?;
                trace.push((k, outcome));
                results.extend(result);
                k += KMER_SIZE_ITERATION_INCREASE;
                num_iterations += 1;
            }
        }
        Ok((results, trace))
    }

    /// `createGraph`: the outcome, and the result unless GATK returns `null`; `pruner_ties` is
    /// set when the adaptive pruner stopped at its variant cap with tied chains.
    #[allow(clippy::too_many_arguments)]
    fn create_graph(
        &self,
        reads: &[HcRead],
        samples: &[String],
        ref_bases: &[u8],
        kmer_size: usize,
        allow_low_complexity_graphs: bool,
        allow_non_unique_kmers_in_ref: bool,
        pruner_ties: &mut bool,
    ) -> Result<(KmerOutcome, Option<AssemblyResult>), HcError> {
        if ref_bases.len() < kmer_size {
            // happens in cases where the assembled region is just too small
            let failed = AssemblyResult {
                status: AssemblyStatus::Failed,
                seq_graph: None,
                kmer_size,
            };
            return Ok((KmerOutcome::Failed, Some(failed)));
        }
        if !allow_non_unique_kmers_in_ref
            && !ReadThreadingGraph::determine_non_unique_kmers(ref_bases, kmer_size).is_empty()
        {
            return Ok((KmerOutcome::NonUniqueReference, None));
        }
        let mut rtgraph = ReadThreadingGraph::with_options(
            kmer_size,
            self.min_base_quality_to_use_in_assembly,
            self.num_pruning_samples,
            self.min_matching_bases_to_dangling_end_recovery,
        );
        rtgraph.set_threading_start_only_at_existing_vertex(!self.recover_dangling_branches);
        rtgraph.add_sequence_ref(ref_bases)?;
        for (read, sample) in reads.iter().zip(samples) {
            rtgraph.add_read(read, sample)?;
        }
        rtgraph.build_graph_if_necessary()?;
        // prune before the cycle check (pruneBeforeCycleCounting: no legacy cycle detection)
        match &self.chain_pruner {
            ChainPrunerKind::LowWeight(factor) => prune_low_weight_chains(&mut rtgraph, *factor),
            ChainPrunerKind::Adaptive(p) => {
                *pruner_ties |= prune_adaptive(&mut rtgraph, p)?.tied_at_cut_off;
            }
        }
        if rtgraph.has_cycles() {
            return Ok((KmerOutcome::Cycle, None));
        }
        if !allow_low_complexity_graphs && rtgraph.is_low_quality_graph() {
            return Ok((KmerOutcome::LowQuality, None));
        }
        let result = self.get_assembly_result(rtgraph)?;
        let outcome = match result.status {
            AssemblyStatus::Failed => KmerOutcome::Failed,
            AssemblyStatus::JustAssembledReference => KmerOutcome::JustReference,
            AssemblyStatus::AssembledSomeVariation => KmerOutcome::Variation,
        };
        Ok((outcome, Some(result)))
    }

    /// `getAssemblyResult` (seq-graph mode).
    fn get_assembly_result(
        &self,
        mut rtgraph: ReadThreadingGraph,
    ) -> Result<AssemblyResult, HcError> {
        let kmer_size = rtgraph.kmer_size();
        if self.recover_dangling_branches {
            rtgraph.recover_dangling_tails(self.prune_factor, self.min_dangling_branch_length)?;
            rtgraph.recover_dangling_heads(self.prune_factor, self.min_dangling_branch_length)?;
        }
        if self.remove_paths_not_connected_to_ref {
            rtgraph.remove_paths_not_connected_to_ref()?;
        }
        let mut seq_graph = rtgraph.to_sequence_graph()?;
        if self.just_return_raw_graph {
            return Ok(AssemblyResult {
                status: AssemblyStatus::AssembledSomeVariation,
                seq_graph: Some(seq_graph),
                kmer_size,
            });
        }
        seq_graph.clean_non_ref_paths();
        let status = cleanup_seq_graph(&mut seq_graph)?;
        Ok(AssemblyResult {
            status,
            seq_graph: Some(seq_graph),
            kmer_size,
        })
    }

    /// `runLocalAssembly`: assembles `region_reads` (the finalised reads of the region whose
    /// padded span is `padded_span`, as (contig, start, end)) against `ref_haplotype` (the
    /// reference over the padded span, its CIGAR and offset set), `full_reference_with_padding`
    /// covering `padded_reference_loc`.
    pub fn run_local_assembly(
        &self,
        region_reads: Vec<HcRead>,
        header: &sam::Header,
        ref_haplotype: Haplotype,
        full_reference_with_padding: Vec<u8>,
        padded_reference_loc: (i32, i32),
        padded_span: (usize, i32, i32),
    ) -> Result<AssemblyResultSet, HcError> {
        self.run_local_assembly_traced(
            region_reads,
            header,
            ref_haplotype,
            full_reference_with_padding,
            padded_reference_loc,
            padded_span,
        )
        .map(|(set, _)| set)
    }

    /// [`ReadThreadingAssembler::run_local_assembly`], and whether the adaptive pruner stopped
    /// at its variant cap with tied chains on one of the kmer graphs.
    fn run_local_assembly_traced(
        &self,
        region_reads: Vec<HcRead>,
        header: &sam::Header,
        mut ref_haplotype: Haplotype,
        full_reference_with_padding: Vec<u8>,
        padded_reference_loc: (i32, i32),
        padded_span: (usize, i32, i32),
    ) -> Result<(AssemblyResultSet, bool), HcError> {
        let loc_size = i64::from(padded_reference_loc.1) - i64::from(padded_reference_loc.0) + 1;
        if full_reference_with_padding.len() as i64 != loc_size {
            return Err(err(
                "Reference bases and reference loc must be the same size.",
            ));
        }
        // revert clipped bases if necessary (since we do not want to assemble them)
        let corrected = region_reads
            .iter()
            .map(hard_clip_soft_clipped_bases)
            .collect::<Result<Vec<_>, _>>()?;
        let samples = sample_names(&corrected, header);

        ref_haplotype.location = Some(padded_span);
        let mut set = HaplotypeSet {
            haplotypes: Vec::new(),
            has_ref: false,
            variation_present: false,
        };
        set.add(ref_haplotype.clone())?;

        let mut pruner_ties = false;
        let (results, kmer_outcomes) =
            self.assemble_traced(&corrected, &samples, &ref_haplotype, &mut pruner_ties)?;
        let mut graphs = Vec::new();
        for result in results {
            if result.status == AssemblyStatus::AssembledSomeVariation {
                let graph = result.seq_graph.expect("a graph with variation");
                sanity_check_reference_graph(&graph, &ref_haplotype)?;
                graphs.push(graph);
            }
        }
        let (failed_cigars, skipped_paths) =
            self.find_best_paths(&graphs, &ref_haplotype, padded_span, &mut set)?;

        let ref_index = set
            .haplotypes
            .iter()
            .position(|h| h.is_ref)
            .expect("the reference haplotype is always in the set");
        let set = AssemblyResultSet {
            haplotypes: set.haplotypes,
            ref_index,
            full_reference_with_padding,
            padded_reference_loc,
            region_reads,
            variation_present: set.variation_present,
            kmer_outcomes,
            failed_cigars,
            skipped_paths,
        };
        Ok((set, pruner_ties))
    }

    /// `findBestPaths` into the result set; returns (failed cigars, skipped paths).
    fn find_best_paths(
        &self,
        graphs: &[SeqGraph],
        ref_haplotype: &Haplotype,
        active_region_window: (usize, i32, i32),
        set: &mut HaplotypeSet,
    ) -> Result<(usize, usize), HcError> {
        // LinkedHashSet<Haplotype>: insertion order, membership by equals
        let mut return_haplotypes: Vec<Haplotype> = Vec::new();
        let active_region_start = ref_haplotype.alignment_start_hap_wrt_ref;
        let ref_cigar_length = reference_length(&ref_haplotype.cigar);
        let mut failed_cigars = 0;
        let mut skipped = 0;
        for graph in graphs {
            let (Some(source), Some(sink)) = (
                graph.reference_source_vertex(),
                graph.reference_sink_vertex(),
            ) else {
                return Err(err("Both source and sink cannot be null"));
            };
            let best =
                find_best_haplotypes(graph, source, sink, self.num_best_haplotypes_per_graph)?;
            for k_best in best {
                // KBestHaplotype.isReference() is always false, so the reference haplotype's
                // score is never set here
                let mut h = k_best.haplotype();
                if return_haplotypes.contains(&h) {
                    continue;
                }
                let cigar = calculate_cigar(
                    &ref_haplotype.bases,
                    &h.bases,
                    &NEW_SW_PARAMETERS,
                    SwOverhang::SoftClip,
                )?;
                let Some(cigar) = cigar else {
                    // couldn't produce a meaningful alignment of haplotype to reference
                    failed_cigars += 1;
                    continue;
                };
                if cigar.is_empty() {
                    return Err(err(format!(
                        "Smith-Waterman alignment failure. Cigar = {} with reference length 0 but \
                         expecting reference length of {ref_cigar_length}",
                        cigar_string(&cigar)
                    )));
                }
                let cigar_ref_length = reference_length(&cigar);
                if path_is_too_divergent_from_reference(&cigar)
                    || cigar_ref_length < MIN_HAPLOTYPE_REFERENCE_LENGTH
                {
                    // N cigar elements: a bubble too divergent from the reference
                    skipped += 1;
                    continue;
                }
                if cigar_ref_length != ref_cigar_length {
                    // SW failure: retry with the indel strategy
                    let with_indel = calculate_cigar(
                        &ref_haplotype.bases,
                        &h.bases,
                        &NEW_SW_PARAMETERS,
                        SwOverhang::Indel,
                    )?
                    .ok_or_else(|| {
                        err("Smith-Waterman alignment failure: no alignment with the INDEL strategy \
                             (GATK NullPointerException)")
                    })?;
                    if reference_length(&with_indel) == ref_cigar_length {
                        failed_cigars += 1;
                        continue;
                    }
                    return Err(err(format!(
                        "Smith-Waterman alignment failure. Cigar = {} with reference length {} \
                         but expecting reference length of {} ref = {} path {}",
                        cigar_string(&cigar),
                        cigar_ref_length,
                        ref_cigar_length,
                        String::from_utf8_lossy(&ref_haplotype.bases),
                        String::from_utf8_lossy(&h.bases)
                    )));
                }
                h.set_cigar(&cigar)?;
                h.alignment_start_hap_wrt_ref = active_region_start;
                h.location = Some(active_region_window);
                return_haplotypes.push(h.clone());
                set.add(h)?;
            }

            // the reference haplotype goes last, replacing a non-reference copy of it, unless
            // nothing was found (which keeps the signal that assembly failed)
            if !return_haplotypes.is_empty() {
                let tmp_ref = Haplotype::new(&ref_haplotype.bases, false);
                if let Some(i) = return_haplotypes.iter().position(|h| *h == tmp_ref) {
                    return_haplotypes.remove(i);
                }
                if !return_haplotypes.contains(ref_haplotype) {
                    return_haplotypes.push(ref_haplotype.clone());
                }
                set.replace_all(&return_haplotypes)?;
            }
        }
        Ok((failed_cigars, skipped))
    }
}

/// `pathIsTooDivergentFromReference`: an `N` operator.
fn path_is_too_divergent_from_reference(cigar: &[(CigarOp, u32)]) -> bool {
    cigar.iter().any(|&(op, _)| op == CigarOp::Skip)
}

/// `cleanupSeqGraph`: zip, drop orphans and what is not connected to the reference, simplify;
/// `JUST_ASSEMBLED_REFERENCE` if the reference source or sink is gone; else drop the paths not
/// connected to the reference, simplify again, and give a single-vertex graph an empty sink
/// behind a reference edge of multiplicity 0.
fn cleanup_seq_graph(seq_graph: &mut SeqGraph) -> Result<AssemblyStatus, HcError> {
    // the very first thing we need to do is zip up the graph, or pruneGraph will be too aggressive
    seq_graph.zip_linear_chains();
    // now go through and prune the graph, removing vertices no longer connected to the reference chain
    seq_graph.remove_singleton_orphan_vertices();
    seq_graph.remove_vertices_not_connected_to_ref_regardless_of_edge_direction();
    seq_graph.simplify_graph()?;
    if seq_graph.reference_source_vertex().is_none() || seq_graph.reference_sink_vertex().is_none()
    {
        return Ok(AssemblyStatus::JustAssembledReference);
    }
    seq_graph.remove_paths_not_connected_to_ref()?;
    seq_graph.simplify_graph()?;
    if seq_graph.vertex_count() == 1 {
        // perfectly assembled into a single reference haplotype: add an empty vertex so the
        // k-best search has a sink to reach
        let complete = seq_graph.vertices().next().expect("one vertex");
        let dummy = seq_graph.add_vertex(SeqVertex::new(Vec::new()));
        seq_graph.add_edge(complete, dummy, BaseEdge::new(true, 0));
    }
    Ok(AssemblyStatus::AssembledSomeVariation)
}

/// `sanityCheckReferenceGraph`.
fn sanity_check_reference_graph(
    graph: &SeqGraph,
    ref_haplotype: &Haplotype,
) -> Result<(), HcError> {
    let Some(source) = graph.reference_source_vertex() else {
        return Err(err(
            "All reference graphs must have a reference source vertex.",
        ));
    };
    let Some(sink) = graph.reference_sink_vertex() else {
        return Err(err(
            "All reference graphs must have a reference sink vertex.",
        ));
    };
    let bytes = graph.reference_bytes(source, sink, true, true);
    if bytes.as_deref() != Some(ref_haplotype.bases.as_slice()) {
        return Err(err(format!(
            "Mismatch between the reference haplotype and the reference assembly graph path. \
             graph = {} haplotype = {}",
            bytes.map_or_else(
                || "null".to_string(),
                |b| String::from_utf8_lossy(&b).into_owned()
            ),
            String::from_utf8_lossy(&ref_haplotype.bases)
        )));
    }
    Ok(())
}

/// `ReadUtils.getSampleName(read, header)` per read: the `SM` of the read's read group, or
/// [`NULL_SAMPLE`] for Java `null` (no `RG`, an unknown read group, or no `SM`).
fn sample_names(reads: &[HcRead], header: &sam::Header) -> Vec<String> {
    reads
        .iter()
        .map(|read| {
            let Some(Value::String(id)) = read.data.get(&Tag::READ_GROUP) else {
                return NULL_SAMPLE.to_string();
            };
            header
                .read_groups()
                .get(id.as_slice())
                .and_then(|rg| rg.other_fields().get(&rg_tag::SAMPLE))
                .map_or_else(|| NULL_SAMPLE.to_string(), |s| s.to_string())
        })
        .collect()
}

/// `AssemblyBasedCallerUtils.assembleReads` in normal mode: finalises `region`'s reads, builds
/// the reference haplotype over the padded span (`ReferenceConfidenceModel.createReferenceHaplotype`)
/// from `region.contig_ref` (the whole contig as `Reference::contig_bases` gives it: index 0 is
/// position 1, upper-cased, IUPAC codes as `N`, which is how GATK's `CachingIndexedFastaSequenceFile`
/// presents it) and runs [`ReadThreadingAssembler::normal_mode`]'s `runLocalAssembly`. `header`
/// gives the reads' samples.
pub fn assemble_reads(
    region: &AssemblyRegion,
    header: &sam::Header,
) -> Result<AssemblyResultSet, HcError> {
    assemble_reads_with(region, header, &EngineMode::Normal, None).map(|(set, _)| set)
}

/// `AssemblyBasedCallerUtils.assembleReads` in `mode`. `Normal` is [`assemble_reads`] (and gives
/// no [`FlowAssembly`]). `Flow`: the region finalised as `finalize_region_in` does, then (as
/// GATK, after the reference haplotype is made and before assembly) the collapse size from the
/// header's read groups (`determineFlowAssemblyColapseHmer`: its read-group errors are raised
/// here, at every assembled region) and whether the padded span's reference needs collapsing,
/// then [`ReadThreadingAssembler::flow_mode`]'s `runLocalAssembly`.
pub fn assemble_reads_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
) -> Result<(AssemblyResultSet, Option<FlowAssembly>), HcError> {
    let groups = mode
        .flow()
        .map(|_| FlowOrderReadGroups::from_header(header));
    assemble_reads_with(region, header, mode, groups.as_ref())
}

/// [`assemble_reads_in`] with the header's flow-order read groups (`Some` in flow mode).
pub(crate) fn assemble_reads_with(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
    groups: Option<&FlowOrderReadGroups>,
) -> Result<(AssemblyResultSet, Option<FlowAssembly>), HcError> {
    let contig_ref: &[u8] = &region.contig_ref;
    if contig_ref.is_empty() {
        return Err(err(
            "the assembly region has no reference (its contig_ref is empty)".to_string(),
        ));
    }
    let reads = match (mode.flow(), groups) {
        (Some(_), Some(groups)) => finalize_region_with(region, mode, groups)?,
        (Some(_), None) => {
            finalize_region_with(region, mode, &FlowOrderReadGroups::from_header(header))?
        }
        (None, _) => finalize_region(region)?,
    };
    let contig_len = contig_ref.len() as i32;
    let (start, end) = (region.padded_start, region.padded_end);
    if start < 1 || end > contig_len || end < start {
        return Err(err(format!(
            "the padded span {start}-{end} does not lie within the contig of {contig_len} bases"
        )));
    }
    // getPaddedReferenceLoc / getAssemblyRegionReference(referenceReader, 500)
    let pad_left = (start - REFERENCE_PADDING_FOR_ASSEMBLY).max(1);
    let pad_right = (end + REFERENCE_PADDING_FOR_ASSEMBLY).min(contig_len);
    let full_reference_with_padding =
        contig_ref[(pad_left - 1) as usize..pad_right as usize].to_vec();
    // createReferenceHaplotype: the bases of the padded span
    let alignment_start = start - pad_left;
    let mut ref_haplotype = Haplotype::new(&contig_ref[(start - 1) as usize..end as usize], true);
    ref_haplotype.location = Some((region.span.contig, start, end));
    ref_haplotype.alignment_start_hap_wrt_ref = alignment_start;
    ref_haplotype.set_cigar(&[(CigarOp::Match, ref_haplotype.len() as u32)])?;
    // the collapse size (--flow-assembly-collapse-hmer-size -1 under the mode; 0, unread, in
    // normal mode)
    let collapse_size = match mode.flow() {
        Some(_) => Some(collapse_hmer_size(header)?),
        None => None,
    };
    // whether the collapsing engine exists, from the reference haplotype before assembly
    // (needsCollapsing(refHaplotype.getBases(), size), AssemblyBasedCallerUtils.java:370-374)
    let flow = collapse_size.map(|size| FlowAssembly::new(size, &ref_haplotype.bases, false));
    let (set, pruner_ties) = ReadThreadingAssembler::for_mode(mode).run_local_assembly_traced(
        reads,
        header,
        ref_haplotype,
        full_reference_with_padding,
        (pad_left, pad_right),
        (region.span.contig, start, end),
    )?;
    let flow = flow.map(|f| FlowAssembly {
        pruner_tied_at_cut_off: pruner_ties,
        ..f
    });
    Ok((set, flow))
}
