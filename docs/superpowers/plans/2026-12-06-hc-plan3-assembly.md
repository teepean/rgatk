# HaplotypeCaller Plan 3: region finalisation, local assembly, Smith-Waterman, events and trimming — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** For every assembly region plan 2 cuts, reproduce GATK 4.6.2.0 HaplotypeCaller's (normal mode, macOS arm64) assembled haplotypes, their events, the trimmed region and the trimmed haplotypes with their CIGARs — gated against GATK's own `--debug-assembly-region-state` file and the haplotype records of `-bamout --bam-writer-type ALL_POSSIBLE_HAPLOTYPES`.

**Architecture:** New modules in `crates/rgatk-hc` porting `HaplotypeCallerEngine.callRegion` up to the likelihood step (HCE:734-~910): region finalisation (`AssemblyBasedCallerUtils.finalizeRegion`, `ReadClipper`), the Java Smith-Waterman aligner and `CigarUtils`/`AlignmentUtils`, an insertion-ordered graph matching jgrapht 1.1.0's `DefaultDirectedGraph`, the read-threading graph with `LowWeightChainPruner(2)` and dangling-end recovery, sequence-graph simplification, the k-best haplotype finder, `ReadThreadingAssembler`, event maps, `AssemblyRegionTrimmer` and `AssemblyResultSet.trimTo`. Output of a region is a `RegionAssembly` value that plan 4 (PairHMM, genotyping) consumes. Everything stays single-threaded and per region; plan 5 parallelises. The developer binary `rgatk-hc-regions` gains the two gate outputs.

**Tech Stack:** Rust, noodles 0.121, `rgatk-java` (jmath, hash, hash_order, new `priority_queue`), `rgatk-common` (reference), GATK 4.6.2.0 jar (with its bundled jgrapht 1.1.0) as oracle through `scripts/oracle/gatk` and jshell.

**Spec:** `docs/superpowers/specs/2026-12-05-haplotypecaller-design.md` ("Per-region work", "Verification"). Recon (leads, verify against source): `docs/superpowers/research/2026-12-05-haplotypecaller/assembly.md` §1.2–4 (written for flow ADVANCED) with the normal-mode deltas in `normal-mode-pairhmm.md` §0 and §3 — in normal mode: soft clips hard-clipped unless the read has a well-defined fragment (then reverted), low-quality tails (qual ≤ 9) hard-clipped, assembly base gate `qual >= 10 && base != 'N'`, `LowWeightChainPruner(2)` (also used by dangling-end `findPath`), no haplotype collapsing, no allele filtering, no pileup caller.

## Global Constraints

- Truth: GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, GKL not loaded → `SmithWatermanJavaAligner`), normal mode, `GATK_XMX=16g`. GATK source: `reference/gatk` (Apache-2.0); htsjdk: `reference/htsjdk` (MIT).
- **Every Rust file that ports GATK code starts with:** `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.` (each Java source file listed). Ported GATK unit-test cases carry the same header naming the test file. htsjdk ports name htsjdk (MIT).
- **Never read OpenJDK source**, and **never read jgrapht source**: Java and jgrapht behaviour come only from `rgatk-java`, the Java SE / jgrapht API docs, black-box tests in jshell against the oracle jar (which bundles jgrapht 1.1.0), or a clean-room spec written by a separate agent (`docs/superpowers/research/2026-12-05-java-behaviour-specs/`).
- Workspace `clippy.toml` bans Java-divergent float methods; numeric code uses `rgatk_java::jmath` (`log10` for the k-best scores) in Java's operation order. SW is pure `i32`, as GATK.
- Normal-mode values: kmer sizes 10 and 25, then 35, 45, …, 85 only when every first-round graph is null; `--min-pruning` 2; `--max-num-haplotypes-in-population` 128; `--min-dangling-branch-length` 4; `num-matching-bases-in-dangling-end-to-recover` -1 (legacy merge); `--max-mnp-distance` 0; mbq 10 (tail clip `qual <= 9`); `REFERENCE_PADDING_FOR_ASSEMBLY` 500; `MIN_HAPLOTYPE_REFERENCE_LENGTH` 30; `MINIMUM_READ_LENGTH_AFTER_TRIMMING` 10; trimming padding SNP 20, indel 75, STR 75; region padding 100; SW parameters NEW_SW_PARAMETERS (200, -150, -260, -11), STANDARD_NGS (25, -50, -110, -6), ALIGNMENT_TO_BEST_HAPLOTYPE (10, -15, -30, -5).
- Order is output: every list, set and map whose iteration order reaches haplotypes, events or reads follows GATK's container (LinkedHashSet/LinkedHashMap → insertion order; `TreeSet` → its comparator; `HashMap`/`HashSet` of value-hashed keys → `rgatk_java::hash_order`; jgrapht → the Task 4 graph). A GATK `HashMap`/`HashSet` keyed by identity hash whose order reaches output is a GATK nondeterminism: record it in the ledger and the results doc, use insertion order, never guess.
- GATK's hard failures (`IllegalStateException` on a SW ref-length mismatch after the INDEL retry, two ref sources, an unsupported compound event) become `HcError` variants, never panics.
- Private data: never commit anything from `~/Downloads` or `data/`; results docs hold aggregate numbers only (no coordinates, read names or haplotypes from the user's data). The CRAM file name may appear.
- Shell safety: never `rm -rf` an unguarded variable path; `mktemp -d` dirs or the guarded `"${S:?}/${x:?}"` form; never retry a blocked command as written.
- Every task ends with `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo fmt --check`, and a commit ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **Assembly failure paths**: tandem repeats making the k=10 graph cyclic but not k=25; both cyclic → escalation to 35…85 (85 allows low-complexity and non-unique ref kmers); a ref haplotype shorter than the kmer (FAILED result suppresses escalation); non-unique kmers in the ref; no haplotypes → ref only, no variation. Fixtures in Tasks 7 and 9.
2. **Reads clipped to nothing**: all-low-quality reads, reads whose soft clips were all that overlapped the padded span, reads under 10 bases after trimming, a region left with zero reads after finalisation or after `filterNonPassingReads` (then no bamout haplotypes, as GATK). Tests in Tasks 2 and 8.
3. **Contig edges**: reference padding ±500 clipped at both ends, a soft-clip revert reaching position ≤ 0 (hard clip to start 1), events at haplotype position 0 (the `refPos > 0` rule drops leading indels), trimming whose padded span hits the contig end. Fixture `edge` in Task 9.
4. **Paired reads**: well-defined fragments (soft clips reverted, adaptor clipped), overlapping mates (`correctOverlappingBaseQualities`), mates on another contig (removed by `filterNonPassingReads`). The user's Ultima reads are single-end and hide all of this; fixture `pairs` in Task 9 and tests in Task 2.
5. **N and low-quality bases**: N in reads and in the reference (kmer runs split, non-ACGT events skipped), qual < 10 splitting kmer runs, IUPAC reference. Tests in Tasks 5 and 8.

---

### Task 1: `JavaPriorityQueue` and tie rules, clean-room

**Files:** Create `docs/superpowers/research/2026-12-05-java-behaviour-specs/priority-queue.md` (spec agent), `crates/rgatk-java/src/priority_queue.rs`, `scripts/oracle/java-fixtures-pq.jsh`, `crates/rgatk-java/tests/priority_queue.rs`.

**Interfaces:**
- Produces: `pub struct JavaPriorityQueue<T>` with `new(cmp: fn(&T,&T)->Ordering)` (or a boxed comparator), `add(&mut self, t: T)`, `poll(&mut self) -> Option<T>`, `peek`, `len`, `is_empty`, giving `java.util.PriorityQueue`'s poll order **including among comparator-equal elements**; `pub fn stream_max_by<'a, T>(items: impl IntoIterator<Item=&'a T>, cmp) -> Option<&'a T>` with `Stream.max(Comparator)`'s choice among equal maxima (black-box measured).

- [ ] **Step 1:** A separate spec agent (never reads OpenJDK) writes `priority-queue.md` from the Java SE API docs and black-box jshell experiments: poll order of tagged elements with heavy ties for add/poll interleavings, `addAll`, `remove(Object)` if GATK's k-best or pruners call it (check GATK sources for which methods are used), and `Stream.max`/`Collections.max` tie choice.
- [ ] **Step 2:** The implementer (spec only) writes failing tests: explicit cases from the spec plus a digest test — `java-fixtures-pq.jsh` drives 100,000 XorShift64-generated add/poll sequences with keys in 0..8 (many ties) and tagged values, and writes the poll sequence digest (Fnv64, the `rgatk-java` fixture convention) to `crates/rgatk-java/tests/data/`.
- [ ] **Step 3:** Implement; tests pass; commit `feat(java): PriorityQueue poll order and Stream.max ties, clean-room`.

### Task 2: Region finalisation and read clipping

**Files:** Create `crates/rgatk-hc/src/{clipping.rs,finalize.rs,read_order.rs}`, `scripts/oracle/hc-clipping-fixtures.jsh`, `crates/rgatk-hc/tests/{clipping.rs,finalize.rs}`, `crates/rgatk-hc/tests/data/clipping*.tsv`.

**Interfaces:**
- Consumes: `HcRead`, `CigarOp`, `AssemblyRegion` (plan 2).
- Produces, each matching the named GATK method (a returned read with no bases is GATK's empty read):
  - `clipping::{hard_clip_low_qual_ends(read: &HcRead, low_qual: u8) -> HcRead, hard_clip_soft_clipped_bases(&HcRead) -> HcRead, revert_soft_clipped_bases(&HcRead) -> HcRead, hard_clip_to_region(&HcRead, start: i32, end: i32) -> HcRead, hard_clip_adaptor_sequence(&HcRead) -> HcRead}` (`ReadClipper`/`ClippingOp`, including `BI`/`BD` tag clipping, deletion/insertion handling at the clip point and the start shift);
  - `read_order::{read_coordinate_cmp(a: &HcRead, b: &HcRead, header: &sam::Header) -> Ordering, has_well_defined_fragment_size(&HcRead) -> bool, adaptor_boundary(&HcRead) -> Option<i32>, unclipped_start(&HcRead) -> i32, unclipped_end(&HcRead) -> i32}` (`ReadCoordinateComparator`, `ReadUtils`);
  - `finalize::finalize_region(region: &AssemblyRegion, header: &sam::Header) -> Vec<HcRead>` = `AssemblyBasedCallerUtils.finalizeRegion` with normal-mode arguments (ABCU:121-189): soft clips hard-clipped, or reverted for well-defined fragments (revert to start ≤ 0 → hard clip to 1); `hard_clip_low_qual_ends(read, 9)`; adaptor clip; clip to the padded span; keep rule; stable sort by `read_coordinate_cmp`; `cleanOverlappingReadPairs` with base-quality correction of overlapping mates (`FragmentUtils`).

- [ ] **Step 1:** `hc-clipping-fixtures.jsh` builds reads with `ArtificialReadUtils.createArtificialRead` from XorShift64-generated CIGARs (M/I/D/S/H/N-free, leading/trailing S and H, indels next to clip points), bases, quals (incl. ≤ 9 runs, 0, > 127 as signed bytes), optional BI/BD, paired flags/TLEN, and records for each op the result's start, CIGAR, bases, quals, BI/BD (explicit TSV for 300 cases, Fnv64 digest for 50,000). Also `finalizeRegion` on 200 generated regions (padded span, 1–40 reads incl. overlapping mate pairs) with the default `HaplotypeCallerArgumentCollection`, dumping read order and contents.
- [ ] **Step 2:** Failing tests on those fixtures, `ReadClipperUnitTest`, `ReadCoordinateComparatorUnitTest` and `FragmentUtilsUnitTest` cases ported, plus hand cases: a read entirely low quality → empty; a read whose only overlap with the padded span was soft-clipped → dropped; revert reaching position 0 → starts at 1; overlapping mates get GATK's corrected quals; sort ties broken by name, flags, MAPQ, mate.
- [ ] **Step 3:** Implement; commit `feat(hc): region finalisation and read clipping as GATK`.

### Task 3: Smith-Waterman, CIGAR building and left alignment

**Files:** Create `crates/rgatk-hc/src/{cigar.rs,sw.rs,cigar_utils.rs}`, `scripts/oracle/hc-sw-fixtures.jsh`, `crates/rgatk-hc/tests/sw.rs`, `crates/rgatk-hc/tests/data/sw*.tsv`.

**Interfaces:**
- Produces: `pub type Cigar = Vec<(CigarOp, u32)>` and `cigar::CigarBuilder` (GATK `CigarBuilder`: merging, leading/trailing deletion removal rules, `make`); `sw::{SwParameters { match_value, mismatch_penalty, gap_open_penalty, gap_extend_penalty: i32 }, NEW_SW_PARAMETERS, STANDARD_NGS, ALIGNMENT_TO_BEST_HAPLOTYPE, SwOverhang { SoftClip, Indel, LeadingIndel, Ignore }, SwAlignment { cigar: Cigar, offset: i32 }, align(reference: &[u8], alternate: &[u8], p: &SwParameters, o: SwOverhang) -> SwAlignment}` (`SmithWatermanJavaAligner`, incl. the `lastIndexOf` exact-match shortcut for SoftClip/Ignore); `cigar_utils::{calculate_cigar(reference: &[u8], alt: &[u8], o: SwOverhang) -> Result<Option<Cigar>, HcError>, left_align_indels(cigar: &Cigar, reference: &[u8], read: &[u8], read_start: i32) -> Cigar, trim_cigar_by_bases(...), get_bases_covering_ref_interval(...)}` (`CigarUtils.calculateCigar` with NEW_SW_PARAMETERS and the 10-N padding, `AlignmentUtils`).

- [ ] **Step 1:** `hc-sw-fixtures.jsh` calls `SmithWatermanJavaAligner.getInstance().align` on XorShift64-generated pairs (lengths 0–400, alt = ref with random SNPs/indels/repeats, plus unrelated pairs) for all four overhangs and the three parameter sets, and `CigarUtils.calculateCigar` and `AlignmentUtils.leftAlignIndels` on generated haplotypes (indels inside tandem repeats); explicit TSV for 500, digests for 200,000.
- [ ] **Step 2:** Failing tests on those plus GATK's `SmithWatermanJavaAlignerUnitTest`/`SmithWatermanAlignerAbstractUnitTest`, `CigarUtilsUnitTest` (calculateCigar cases), `CigarBuilderUnitTest` and `AlignmentUtilsUnitTest` (leftAlignIndels, trimCigarByBases, getBasesCoveringRefInterval) data providers ported to Rust.
- [ ] **Step 3:** Implement; commit `feat(hc): Java Smith-Waterman aligner, CigarBuilder and left alignment`.

### Task 4: Insertion-ordered graph matching jgrapht 1.1.0, and base-graph operations

**Files:** Create `crates/rgatk-hc/src/graph/{mod.rs,digraph.rs,base_graph.rs}`, `scripts/oracle/hc-jgrapht-fixtures.jsh`, `crates/rgatk-hc/tests/{digraph.rs,base_graph.rs}`.

**Interfaces:**
- Produces: `graph::digraph::DiGraph<V, E>` with stable `VertexId`/`EdgeId` handles: `add_vertex`, `add_edge(src, tgt, e) -> Option<EdgeId>` (`None` if an edge src→tgt exists; self-loops allowed), `remove_edge`, `remove_vertex` (and its edges), `vertices()`, `edges()`, `outgoing(v)`, `incoming(v)`, `source/target(e)`, `in_degree/out_degree`, each iterating in the order jgrapht 1.1.0 `DefaultDirectedGraph` (as GATK builds it) does after any sequence of adds and removes; `has_cycles()` = `CycleDetector.detectCycles`. `graph::base_graph` (GATK `BaseGraph`, `BaseEdge`, `BaseVertex`, `MultiSampleEdge`, `SeqVertex`, `MultiDeBruijnVertex`, `Path`): `sources()`, `sinks()`, `reference_source/sink`, `is_reference_node`, `incoming/outgoing_vertices_of`, `remove_singleton_orphan_vertices`, `remove_vertices_not_connected_to_ref_regardless_of_edge_direction`, `remove_paths_not_connected_to_ref` (error on several sources/sinks), `get_heaviest_incoming/outgoing_edge` (ties via `stream_max_by`), `graph_equals`, `clone`.

- [ ] **Step 1:** `hc-jgrapht-fixtures.jsh` drives `DefaultDirectedGraph` (the class GATK's `BaseGraph` extends, with GATK's edge supplier) through 20,000 XorShift64 add/remove sequences and dumps `vertexSet`, `edgeSet`, `outgoingEdgesOf`, `incomingEdgesOf` orders and `CycleDetector` results (digest + explicit for 200).
- [ ] **Step 2:** Failing tests on that plus `BaseGraphUnitTest`, `BaseEdgeUnitTest`, `MultiSampleEdgeUnitTest`, `PathUnitTest`, `SeqVertexUnitTest` cases ported.
- [ ] **Step 3:** Implement; commit `feat(hc): insertion-ordered assembly graph as jgrapht 1.1.0 and BaseGraph operations`.

### Task 5: Read-threading graph, pruning, dangling ends, sequence graph

**Files:** Create `crates/rgatk-hc/src/graph/{kmer.rs,read_threading.rs,chain_pruner.rs,dangling.rs}`, `crates/rgatk-hc/tests/read_threading.rs`.

**Interfaces:**
- Consumes: Task 3 `sw::align` (STANDARD_NGS, LeadingIndel), Task 4 graph.
- Produces: `read_threading::ReadThreadingGraph` = GATK `ReadThreadingGraph`/`AbstractReadThreadingGraph`: `new(kmer_size: usize, min_base_quality: u8 /*10*/)`, `add_sequence_ref(bases)`, `add_read(read: &HcRead, sample: &str)`, `build_graph_if_necessary()` (non-unique kmers per sequence, `findStart`, back-propagated counts, `extendChainByOne`, per-sample multiplicity flush), `is_low_quality_graph()`, `has_cycles()`, `recover_dangling_tails(prune_factor: u32 /*2*/, min_dangling_branch_length: usize /*4*/)`, `recover_dangling_heads(...)`, `to_sequence_graph() -> SeqGraph`; `chain_pruner::prune_low_weight_chains(graph, min_prune_factor: u32 /*2*/)` (`LowWeightChainPruner` + `ChainPruner.findAllChains`).

- [ ] **Step 1:** Failing tests: `ReadThreadingGraphUnitTest`, `ChainPrunerUnitTest` (low-weight cases), `MultiDeBruijnVertexUnitTest`, `KmerUnitTest` ported; hand cases for a read with an N and a qual-9 base (runs split, runs shorter than k dropped), a dangling tail merged and one rejected (cigar > 3 elements), a dangling head through `bestPrefixMatchLegacy`, `findPath` resetting at a pruning-multiplicity-1 edge.
- [ ] **Step 2:** Implement; commit `feat(hc): read-threading graph, low-weight pruning and dangling-end recovery`.

### Task 6: Sequence-graph simplification

**Files:** Create `crates/rgatk-hc/src/graph/{seq_graph.rs,merge.rs,split.rs}`, `crates/rgatk-hc/tests/seq_graph.rs`.

**Interfaces:**
- Produces: `seq_graph::SeqGraph` with `zip_linear_chains() -> bool` and `simplify_graph()` (= `SeqGraph.simplifyGraph`: up to 100 rounds of MergeDiamonds, MergeTails, SplitCommonSuffices, MergeCommonSuffices, zipLinearChains; the round-6 `graph_equals` oscillation check), the transformers restarting their `vertexSet` scan after every success (`VertexBasedTransformer`), `SharedVertexSequenceSplitter`, `CommonSuffixSplitter`, `SharedSequenceMerger`, with GATK's edge multiplicity bookkeeping.

- [ ] **Step 1:** Failing tests: `SeqGraphUnitTest`, `CommonSuffixSplitterUnitTest`, `CommonSuffixMergerUnitTest`, `SharedVertexSequenceSplitterUnitTest`, `SharedSequenceMergerUnitTest`, `GraphUtilsUnitTest` ported (graphs compared with `graph_equals` and by vertex/edge order).
- [ ] **Step 2:** Implement; commit `feat(hc): sequence-graph simplification as GATK`.

### Task 7: K-best haplotypes and the read-threading assembler

**Files:** Create `crates/rgatk-hc/src/{haplotype.rs,assembler.rs}`, `crates/rgatk-hc/src/graph/kbest.rs`, `scripts/oracle/hc-assembly-fixtures.jsh`, `crates/rgatk-hc/tests/{kbest.rs,assembler.rs}`, `crates/rgatk-hc/tests/data/assembly*.tsv`.

**Interfaces:**
- Consumes: Tasks 1–6.
- Produces: `haplotype::Haplotype { bases: Vec<u8>, is_ref: bool, cigar: Cigar, alignment_start_hap_wrt_ref: i32, location: Option<(usize, i32, i32)>, score: f64 /*NaN default*/ }` with `java_hash_code()` (`Arrays.hashCode(bases)`, the bamout `HC` tag) and `size_and_base_cmp`; `graph::kbest::find_best_haplotypes(graph: &SeqGraph, max: usize /*128*/) -> Vec<KBestHaplotype>` (`GraphBasedKBestHaplotypeFinder`: cycle removal, `JavaPriorityQueue` by score desc then bases reversed, 128 expansions per vertex, score `+= log10(m) - log10(total)` with `jmath::log10`); `assembler::AssemblyResultSet { haplotypes: Vec<Haplotype> /*result-set order*/, ref_index: usize, full_reference_with_padding: Vec<u8>, padded_reference_loc: (i32, i32), region_reads: Vec<HcRead>, variation_present: bool }`; `assembler::assemble_reads(region: &AssemblyRegion, contig_ref: &[u8], header: &sam::Header) -> Result<AssemblyResultSet, HcError>` = `AssemblyBasedCallerUtils.assembleReads` with normal-mode arguments (Task 2 finalisation, ref haplotype over the padded span, ±500 reference, `ReadThreadingAssembler.runLocalAssembly`: every kmer of 10 and 25, escalation, `createGraph` null rules, `findBestPaths` with `calculate_cigar`, the 30-base and N-op skips, INDEL retry, ref re-added at the end of each graph).

- [ ] **Step 1:** `hc-assembly-fixtures.jsh` generates 3,000 XorShift64 regions (random ref 150–600 bp with optional tandem repeats and Ns; 1–3 alt haplotypes with SNPs/indels; 5–80 reads of 50–150 bp tiled from them with errors, low-quality runs and soft clips; some regions near contig start/end), writes each as a temp FASTA + reads, runs `AssemblyBasedCallerUtils.assembleReads` with a default `HaplotypeCallerArgumentCollection` and `hcArgs.createReadThreadingAssembler()`, and dumps per region the haplotypes in result-set order (bases, is_ref, CIGAR, alignmentStartHapwrtRef) and the sorted variation events (explicit TSV for 300, Fnv64 digest for all). The generator is specified in the script header so the Rust test rebuilds identical inputs.
- [ ] **Step 2:** Failing tests on that plus `GraphBasedKBestHaplotypeFinderUnitTest` and `ReadThreadingAssemblerUnitTest` (non-junction-tree cases) ported; hand cases from Review Focus 1.
- [ ] **Step 3:** Implement; commit `feat(hc): k-best haplotype finder and read-threading assembler`.

### Task 8: Events, region trimming and the per-region pipeline

**Files:** Create `crates/rgatk-hc/src/{events.rs,trimmer.rs,region_assembly.rs}`, `crates/rgatk-hc/tests/{events.rs,trimmer.rs}`; Modify `crates/rgatk-hc/src/regions.rs` (region reference), `crates/rgatk-hc/src/lib.rs`.

**Interfaces:**
- Consumes: Task 7 `assemble_reads`, Task 2 clipping, Task 3 `get_bases_covering_ref_interval`.
- Produces:
  - `AssemblyRegion` gains `pub contig_ref: Arc<[u8]>` (the whole contig as `Reference::contig_bases` gives it, loaded once per contig by `find_regions`; verify GATK's walker reference applies the same case/IUPAC handling).
  - `events::Event { contig: usize, start: i32, end: i32, ref_allele: Vec<u8>, alt_allele: Vec<u8> }`, `events::haplotype_event_cmp` (`HAPLOTYPE_EVENT_COMPARATOR`, htsjdk `Allele.compareTo`), `events::event_map_from_haplotype(h: &Haplotype, full_ref: &[u8], ref_loc_start: i32) -> Result<EventMap, HcError>` (`EventMap.fromHaplotype`, `maxMnpDistance` 0, compound events, `makeMinimalRepresentation`), `events::variation_events(set: &AssemblyResultSet) -> Vec<Event>` (sorted, deduplicated).
  - `trimmer::trim(region: &AssemblyRegion, events: &[Event]) -> TrimResult { variant_span: Option<(i32, i32)>, padded_span: Option<(i32, i32)> }` (`AssemblyRegionTrimmer.trim`, non-legacy, with `TandemRepeat.getNumTandemRepeatUnits` over the padded-span reference window).
  - `region_assembly::RegionAssembly { span: RegionSpan, untrimmed: AssemblyResultSet, events: Vec<Event>, trimmed: Option<TrimmedAssembly> }`, `TrimmedAssembly { span: (i32, i32), padded_span: (i32, i32), haplotypes: Vec<Haplotype> /*SIZE_AND_BASE_ORDER, trimmed*/, ref_index: usize, reads: Vec<HcRead> /*after stub removal, passing*/, filtered_reads: Vec<HcRead>, reaches_genotyping: bool }`; `region_assembly::assemble_region(region: &AssemblyRegion, header: &sam::Header) -> Result<Option<RegionAssembly>, HcError>` = `callRegion` HCE:754-~890 in normal mode: `None` for inactive or read-less regions; `trimmed` `None` when trimming finds no variation; `AssemblyResultSet.trimTo` (Haplotype.trim with `ignoreRefState`, duplicate merge with the ref winning, error if the ref is lost); `AssemblyRegion.trim` re-clipping and re-sorting reads; read stubs (< 10 unclipped bases) removed; `filterNonPassingReads` (HCE:1136-1153); `reaches_genotyping` = variation present and reads left (the condition under which GATK writes bamout haplotypes).

- [ ] **Step 1:** Failing tests: `EventMapUnitTest`, `HaplotypeUnitTest` (trim), `AssemblyResultSetUnitTest` (trimTo) cases ported; hand cases: SNP+insertion compound at one start, an unsupported combination → `Err`, an insertion at haplotype position 0 dropped, an event with N skipped, STR indel padding beyond 75, trimming clipped to the padded span at a contig end, all reads becoming stubs → `reaches_genotyping == false`.
- [ ] **Step 2:** Implement; the plan 2 region goldens still pass unchanged; commit `feat(hc): event maps, region trimming and the per-region assembly pipeline`.

### Task 9: Assembly oracle cases, the assembly gate and results

**Files:** Modify `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs`, `scripts/oracle/make-hc-region-fixtures.py`; Create `crates/rgatk-hc/src/assembly_out.rs`, new fixtures under `tests/fixtures/hc/`, `tests/fixtures/hc/assembly_cases.tsv`, `scripts/oracle/make-hc-assembly-cases.sh`, `tests/golden/hc/assembly/`, `crates/rgatk-hc/tests/assembly_golden.rs`, `scripts/gate/hc-assembly.sh`, `docs/superpowers/results/2026-12-hc-assembly.md`.

**Interfaces:**
- `assembly_out::write_region_state(w, region: &AssemblyRegion, header, set: &AssemblyResultSet)` — byte-identical to GATK's `--debug-assembly-region-state` stream (HCE:770-792): `"\n\n\n\n" + span + "\nNumber of reads in region: " + n + "     they are:\n"`, one `name + "   " + flags + "\n"` per region read, `"\nThere were " + k + " haplotypes found. Here they are:\n"`, the untrimmed haplotype base strings sorted, each + `\n`; only for regions that reach assembly.
- `assembly_out::write_haplotype_rows(w, ra: &RegionAssembly, counter: &mut u64)` — one TSV row per bamout haplotype record for regions with `reaches_genotyping`: `HC_<counter>_<index>\tcontig\tpos\tcigar\t60\tHC:i\tCR:Z\tbases` (`HaplotypeBAMWriter.writeHaplotype`, ALL_POSSIBLE_HAPLOTYPES: `pos = paddedRefLoc.start + alignmentStartHapwrtRef`, MQ 60, `HC` = `java_hash_code`, `CR` = trimmed span `contig:start-end`).
- `rgatk-hc-regions` gains `--debug-assembly-region-state FILE` and `--haplotypes-out FILE`; it assembles each region when either is given.

- [ ] **Step 1:** Extend `make-hc-region-fixtures.py` with fixtures: `snv_indel` (het/hom SNPs, 1–20 bp insertions and deletions, MNP-like neighbours, multi-allelic site), `str` (indels in tandem repeats; one region cyclic at k=10, one at 10 and 25), `softclip` (soft clips, low-quality tails, all-low-quality reads), `pairs` (overlapping mates, short fragments with adaptor, mate on another contig), `edge` (variants within 100 bp of both contig ends), `ns` (N in reads and reference), `dense_haps` (more than 128 paths). `make-hc-assembly-cases.sh` runs GATK per case with `--debug-assembly-region-state <case>.state -bamout <tmp>.bam --bam-writer-type ALL_POSSIBLE_HAPLOTYPES` and stores `<case>.state` and `<case>.haplotypes.tsv` (`samtools view -r ArtificialHaplotypeRG`, sorted by the counter in the name). Cases: every new fixture plus `synthetic`, `pileup`, `adaptor`, `iupac`, at ploidy 1 and 2, one CRAM, one BED `-L`.
- [ ] **Step 2:** `assembly_golden.rs` requires byte-identical `.state` and identical `.haplotypes.tsv` for every case.
- [ ] **Step 3:** `scripts/gate/hc-assembly.sh INPUT REF [ploidy] [-L …] [OUTDIR]` runs GATK (same flags) and `rgatk-hc-regions`, compares both files, prints `GATE PASS`/`GATE FAIL` with the first differing region (span only) and counts. Run on the user CRAM chr20 ploidy 2; the user CRAM X with the plan-2 BED partitions (non-PAR ploidy 1, rest ploidy 2); `data/ug_chr20_10mb.sorted.bam` on GRCh38 chr20:1-10,000,000. All must pass; a difference is debugged to its cause before this task completes, and only a proven GATK nondeterminism may be listed instead of fixed.
- [ ] **Step 4:** Results doc: cases, gate results, timings (GATK run vs rgatk single-threaded assembly), count of regions assembled/trimmed/escalated, any GATK nondeterminism found. Commit `test(hc): GATK assembly goldens and real-data assembly gate`.
