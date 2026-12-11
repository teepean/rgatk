# HaplotypeCaller `--flow-mode ADVANCED`, VCF (plan 3c-1b): likelihoods to VCF, gates, ploidy 1, legacy reads — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk HaplotypeCaller --flow-mode ADVANCED`, and `gatk HaplotypeCaller` through the symlink, writes GATK 4.6.2.0's VCF at ploidy 2. Every record and header line except `##GATKCommandLine` is equal:
- with or without `-L`;
- for BAM and CRAM;
- at every thread count.

At ploidy 1 it follows the user's rule and its checks. Legacy `kr`/`ti` reads work as in GATK.

**Starts after** plan 3c-1a (`2026-12-11-hc-flow-mode-vcf-1a.md`) has merged. This plan consumes its interfaces by the names given there: `FlowConfig`, `EngineMode`, `HcError::Flow`, `flow::read_group`, `ReadClipper`, `finalize_region_in`, `assemble_region_in`, `RegionAssembly::flow`, `call_region_in`, `gatk_math` LLR and the tables, `precision::equals`, the goldens of `tests/golden/hc/flow/`, `flowcases.rs` and `scripts/gate/hc-flow.sh`.

**Architecture:**
- **Region stage.** The flow branch of `call_region_in`, after trimming:
  1. `flow::likelihood` (FlowBasedRead, FlowBasedHaplotype, the score, normalisation at −4.5, disqualification) fills the matrix, split across `run_chunks` helpers.
  2. `flow::collapse::uncollapse_haplotypes` runs when `RegionAssembly::flow.collapsing`.
  3. `flow::allele_filter` hands on a haplotype list in Java `HashMap` order.
  4. Realignment runs against that list.
  5. Genotyping runs with the soft-unclipped retain predicate and `frd::dragen_log10_genotype_likelihoods`.
- **Flow INFO.** `XC`, `ASSEMBLED_HAPS`, `FILTERED_HAPS` and `SUSP_NOISY_ADJACENT_TP_VARIANT` travel on `EventCall::merged.info`. `XC` is GATK's own `mergedVC` attribute; the other three are carried there for transport. `make_annotated_call` copies all four onto the annotated call before the reverse trim, so deferred `*` events get them too.
- **Shared pieces.** `TrimmedAssembly` is cloned with the filtered haplotype list, so realignment, events, annotations, the ordered stage and the writer run unchanged.

**Tech Stack:** as 3c-1a.

**Spec:** `docs/superpowers/specs/2026-12-11-hc-flow-mode-design.md`, with the recon in `docs/superpowers/research/2026-12-11-flow-mode/` (R2 §2.3–2.4, R3 §3–7, R1 §1.4). Every implementer reads the sections named in their task.

### Recon references at 90ec3f1

| Recon (aa72fa3) | Now |
|---|---|
| `R/likelihoods.rs:233, 396-418, 495-530, 6-13` | `normalize_likelihoods` `:233`; `filter_poorly_modeled_evidence` `:396-418`; `marginalize` `:508-571`; shared filtered list `:88-99` |
| `R/read_likelihood_engine.rs:226-238, 322-391` | `log10_min_true_likelihood` `:226-238`; `compute_read_likelihoods_with` `:339-391`; `LikelihoodSplit` `:247-302` |
| `R/help.rs:91` | `run_chunks` `:91` |
| `R/genotyping.rs:384-389, 398, 426-428` | retain `:389`; GLs `:398`; `interval_overlaps_read` `:426`; `variants_from_active_haplotypes` `:446-471` |
| `R/call_region.rs:112-121` | `genotype_trimmed_region` `:257-300`; `call_region_with` `:192` |
| `R/events.rs:408-420` | the SNP/MNP branch of `event_map_from_haplotype_with_mnp_distance`, `:405-440`; `Event` `:64`, its `PartialEq` `:121` (ignores attributes) |
| `R/haplotype.rs:18-30` | unchanged; `Haplotype` is built only through `Haplotype::new` |
| `R/vcf_out.rs:41-66` | `INFO_LINES` `:52-68`; `VcfHeader::finish` `:222-230`; `VcfCaller::create` is in `call_region.rs:409` |
| `R/annotate/strand_bias.rs:35, 151` | `contingency_table` `:37`; `calculate_sor` `:153` |

## Global Constraints

Every line of plan 3c-1a's Global Constraints applies, the mode table included. In addition:
- **The four INFO header lines**, verbatim from the Mac oracle:
  ```
  ##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description="Haplotypes detected by the assembly region before haplotype filtering is applied">
  ##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description="Haplotypes filtered out by the haplotype filtering code">
  ##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=0,Type=Flag,Description="Indicates a locus where false positive allele might be affecting a true positive allele">
  ##INFO=<ID=XC,Number=1,Type=Integer,Description="Indicates longer hmer collapsing took place (this is a flow-based specific tag)">
  ```
  - They go into the INFO block in `String.compareTo` order: `ASSEMBLED_HAPS` after `AN`, `FILTERED_HAPS` after `ExcessHet`, `SUSP…` after `SOR`, and `XC` last.
  - `XC` is written whenever flow mode is on, since the collapse size is always −1.
  - The other three are written only when `filter_alleles` is set.
- **The ploidy-1 note**, verbatim:
  ```
  ##rgatkNote=<ID=FlowModePloidy1,Description="--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.">
  ```
  - It is written iff flow mode, `--sample-ploidy 1` and `filter_alleles` are all in effect.
  - Its place is between the last `##contig` and `##source`, where the header sort puts it. It stays with `--add-output-vcf-command-line false`.
  - The same text is logged once on stderr as `rgatk HaplotypeCaller: warning: <text>`.
- **Allele filtering's ploidy.** The RPL genotyping uses ploidy `max(2, --sample-ploidy)`. That is GATK's at 2 and above, and the user's rule at 1. Everything else runs at the sample ploidy.
- **The pruner divergence.** A gate record difference is accepted only inside a region that the `RGATK_HC_STATS flow pruner tie cut-off at …` lines name. It goes to the user in the results doc.
- **Speed and memory are reported, not gated.** The aims:
  - ug10mb at 10 threads at least 5× faster than GATK's 328 s, about 65 s or less;
  - at 1 thread no slower than 328 s;
  - peak footprint at most GATK's 1.2 GiB.
- **Flow matrices** are built on the worker per region and dropped after the fill. They never enter a region result, so `ResultBytes` is unchanged.

## Review Focus

1. **The first error in genomic order, with helpers.** Examples:
   - an error region after regions that succeed;
   - two error regions;
   - an error raised inside a helper's chunk of the fill.

   The returned error must be the first region's, and no output file is left, at 1, 2, 3 and 8 threads (Task 2 `flow_errors_first_in_genomic_order`).
2. **Java `HashMap` order and tree bins.** The output order of `removeAllelesToSubset` and of the `activeHaplotypes` set drives the ALT order, the `XC` source and realignment ties. A bin that would treeify is an `HcError::Internal` naming the region, never a guess (Task 4 `tree_bin_is_an_error`).
3. **FRD with disqualified reads.** The shared filtered list shrinks event by event. Disqualified reads set the thresholds but are never scored. A strand group with only disqualified reads gives `0/0` and is never consumed. Ploidy 1 raises every GL (Task 5 `frd_matches_gatk`, cases `only_disqualified_reverse`, `shared_list_shrinks`).
4. **`tp` byte forms.** These must behave as in GATK:
   - a `tp:B:C` read that region clipping slices passes, and an unclipped one fails;
   - a `t0` that is not a `Z` fails although it is unused;
   - an RG with `mc:20` makes the call probability 0.98, and no `mc` makes it 0.988;
   - hmer runs of 128 or more bases (the `& 0xff` mask in the score, and `equalUpToHmerChange`'s boxed-`Integer` comparison).

   Tasks 1, 2 and 4.
5. **Ploidy 1.**
   - The note is present exactly once with filtering, and absent at ploidy 2 and with `--flow-filter-alleles false`.
   - `-ERC GVCF` with flow mode is still refused.
   - Output is identical at 1, 2, 3, 8 and 10 threads.

   Task 8.

---

### Task 1: Flow keys, `FlowBasedRead` (the `tp` path), `FlowBasedHaplotype`

**Files:**
- Create:
  - `crates/rgatk-hc/src/flow/{key.rs,read.rs,haplotype.rs}`;
  - `crates/rgatk-hc/tests/flow_read.rs`, `crates/rgatk-hc/tests/data/flow_reads.tsv`.
- Modify: `crates/rgatk-hc/src/flow/mod.rs`, `scripts/oracle/hc-flow-fixtures.jsh` (its `reads` section).

**Interfaces:**
- Consumes: R3 §3.3–3.5.
- Produces:
  - **`flow::key`:**
    - `base_array_to_key(bases: &[u8], order: &[u8; 4]) -> Result<Vec<i32>, HcError>` (`N` matches every flow; more than 4 zero flows in a row is `HcError::Flow` with GATK's text);
    - `key_to_base(key: &[i32]) -> Result<Vec<i32>, HcError>`;
    - `flow_to_base(order: &[u8; 4], n: usize) -> Vec<u8>`;
    - `find_left_clipping(base_clip: i32, flow2base: &[i32], key: &[i32]) -> [i32; 2]` and `find_right_clipping` (FlowBasedReadUtils.java:229-272).
  - **`flow::read::FlowBasedRead`:**
    - `new(read: &HcRead, order: &[u8; 4], max_hmer: i32) -> Result<FlowBasedRead, HcError>`. It does:
      - the `tp` check (`B:C` gives GATK's "Value for tag tp is not signed");
      - the `t0` parse (not a `Z`, or a character outside 33..126, is an error);
      - the fill, which **replaces** a cell exactly equal to 0.001 and otherwise adds;
      - the call probability, `max(0.1, 1 − Σ rows 0..maxHmer−1)`;
      - `clipProbs` (≤ 0.003, rows below `maxHmer`), after the call probability;
      - the boundary spread at an end with no `H`.
    - `apply_alignment(&mut self)`.
    - `apply_base_clipping(&mut self, left: i32, right: i32, spread: bool)`: invalid below 10 bases. `apply_clipping` strips zero flows, `shift_column_up` fills **0**, and `spread` spreads both ends again.
    - `prob(flow: usize, hmer: i32) -> f64` (`min(·,1)`), `is_valid()`, `key()`, `flow_order()`, `trimmed_start()`, `trimmed_end()`.
    - `length()`: the HcRead's base count, never reduced.

    The matrix layout is the builder's choice: dense `(max_hmer+1) × flows`, or sparse with an implicit 0.001, provided the doubles are the same.
  - **`flow::haplotype::FlowBasedHaplotype`:** `new(h: &Haplotype, order: &[u8; 4]) -> Result<Self, HcError>`, with `key()`, `flow_order()`, `start()`, `end()`, `cigar()`, `find_left_clipping(bases)` and `find_right_clipping(bases)`. The key is never modified.

- [ ] **Step 1: Fixtures.** The `reads` section of `hc-flow-fixtures.jsh` builds SAMRecords with `rg1` (FO `TGCA…`). The cases:
  - forward and reverse reads;
  - `mc` 12 and 20;
  - `tp` with ±1/±2 values and q≈0 bases (cells above 1);
  - left, right and both hard clips, and none;
  - reads starting with a non-`T` base (a leading zero flow);
  - `N` bases;
  - a 130-base poly-A read;
  - a read clipped below 10 bases (invalid).

  It dumps, per case: the key, `flow2base`, every matrix cell's bits after construction, and the same after `applyAlignment` and `applyBaseClipping(l, r, true)` for 3 `(l, r)` pairs each, plus validity. It also dumps `baseArrayToKey`, `findLeftClipping` and `findRightClipping` on haplotype byte arrays. Errors are dumped as `ERR <class>: <message>`. Expected: `flow_reads.tsv` is written.
- [ ] **Step 2: Failing tests** in `flow_read.rs`: `flow_keys_match_gatk`, `flow_read_matrix_matches_gatk` and `flow_read_errors_match_gatk`. Run `cargo test -p rgatk-hc --test flow_read`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Commit** `feat(hc): flow keys, FlowBasedRead and FlowBasedHaplotype`.

### Task 2: The flow likelihood engine: score, matrix, normalisation, disqualification, errors

**Files:**
- Create: `crates/rgatk-hc/src/flow/likelihood.rs`, `crates/rgatk-hc/tests/flow_likelihood.rs`, `crates/rgatk-hc/tests/data/flow_likelihood.tsv`.
- Modify: `crates/rgatk-hc/src/{call_region.rs,read_likelihood_engine.rs}`, `scripts/oracle/hc-flow-fixtures.jsh` (its `engine` section).

**Interfaces:**
- Consumes: Task 1; `precision::equals`; `run_chunks`; `LikelihoodSplit`.
- Produces:
  - **`flow::likelihood`:**
    - `haplotype_read_matching(hap: &FlowBasedHaplotype, read: &FlowBasedRead) -> f64` (FBALE:243-310). It uses the **untrimmed** read length, `ALIGNMENT_UNCERTAINTY` 4, and returns −∞ for an invalid read or an out-of-range clip.
    - `optimized_flow_likelihood_score(hap, read, clip_left: usize, clip_right: usize) -> f64` (FBALE:403-460). It applies the `& 0xff` mask, the 1-ulp `precision::equals` fast paths to `log10(0.988)` and `log10(0.001)`, a sequential `+=`, and the early break.
    - `flow_log10_min_true_likelihood(read_len: usize) -> f64` (FBALE:133-144).
    - `dynamic_log10_min_likelihood(quals: &[u8], threshold: f64) -> f64` (ReadLikelihoodCalculationEngine.java:137-178, its table).
    - `disqualification_threshold(read: &HcRead, dynamic: bool) -> f64`: `dynamic < static ? dynamic : static`, so NaN goes to static.
    - `compute_flow_read_likelihoods(haplotypes: &[Haplotype], reads: &[Arc<HcRead>], header: &sam::Header, cfg: &FlowConfig, helpers: &Helpers<'_>, split: LikelihoodSplit) -> Result<AlleleLikelihoods<usize>, HcError>` (FBALE:97-220). It works in this order:
      1. `read_group_info` of the first read: "read must be flow based: …" without flow tags, and GATK's texts for a missing RG, a non-flow `PL` and `FO` shorter than 4;
      2. `FlowBasedRead::new` for every read in order, then `apply_alignment`;
      3. `trimToHaplotype` from haplotype 0's location, for every read, even at 0/0;
      4. the fill, in `split`'s read units through `run_chunks`;
      5. `normalize_likelihoods(-4.5, true)`;
      6. `filter_poorly_modeled_evidence(disqualification_threshold)`.
  - `call_region::genotype_trimmed_region_in(region, header, ra, t, ploidy, mode, ctx) -> Result<GenotypedRegion, HcError>`. Under `Flow` the likelihoods come from `compute_flow_read_likelihoods`. Tasks 3–5 extend it; `genotype_trimmed_region` is the `Normal` wrapper. `call_region_in` calls it, instead of returning 3c-1a's internal error.

- [ ] **Step 1: Fixtures.** The `engine` section builds `FlowBasedAlignmentLikelihoodEngine(fbargs, -4.5, 0.02, dynamic, 10.0)` with the ADVANCED `fbargs`, and per case:
  - `haplotypeReadMatching` bits over Task 1's reads × haplotypes, including a haplotype with a 260-base hmer and a deletion near the read start;
  - the static and dynamic thresholds over quality strings;
  - the normalised, filtered matrix and the filtered read names, from the engine's public `computeReadLikelihoods` over 4 hand-built regions (haplotypes with cigars and locations, reads), at dynamic on and off.

  Expected: `flow_likelihood.tsv` is written.
- [ ] **Step 2: Failing tests.**
  - `flow_scores_match_gatk`, `disqualification_matches_gatk` and `flow_matrix_matches_gatk`.
  - `flow_fill_is_split_invariant`: helpers from a `WorkQueue` with `LikelihoodSplit { min_work: 0, unit_work: 1 }` give the serial bits.
  - `flow_errors_match_gatk`: each `err_<x>` row of `flow_cases.tsv` through `call_region_in` fails with its `fail:` text.
  - `flow_errors_first_in_genomic_order`, in `flow_likelihood.rs`, through `run::run_with_region_stage` at 1, 2, 3 and 8 threads, with a stage that calls `call_region_in` and delays early regions. It covers two error rows on one input (`err_no_tp_first` merged with `err_tp_unsigned` further on) and a helper-chunk error. The first region's error wins, and no output file is left.

  Run `cargo test -p rgatk-hc --test flow_likelihood`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Commit** `feat(hc): flow likelihood engine with GATK's disqualification and errors`.

### Task 3: Homopolymer uncollapse after the likelihoods; `XC` on events

**Files:**
- Modify:
  - `crates/rgatk-hc/src/flow/collapse.rs`;
  - `crates/rgatk-hc/src/{haplotype.rs,events.rs,genotyping.rs,call_region.rs}`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `uncollapse` section).
- Create: `crates/rgatk-hc/tests/flow_uncollapse.rs`, `crates/rgatk-hc/tests/data/flow_uncollapse.tsv`.

**Interfaces:**
- Consumes: R2 §2.3.2; `sw::align` with `SwOverhang::Indel` and `NEW_SW_PARAMETERS`; `AlleleLikelihoods::marginalize`.
- Produces:
  - **`Haplotype` fields:**
    - `uniqueness: i32`, 0 by default and part of `PartialEq`, as GATK's `equals`;
    - `collapsed: bool`.

    Neither is part of `Hash`. Normal mode is unchanged, since both are always 0 and false there.
  - **`Event.xc: bool`:**
    - It is set only on SNP/MNP events of a `collapsed` haplotype (EventMap.java:131-133).
    - It is not part of `PartialEq`.
    - `SiteVc` carries it.
    - The merged site gets `merged.info["XC"] = Str("1")` when any merged event has it (`simpleMerge`'s consistent-attribute rule; the value is always `"1"`).
    - `make_annotated_call` copies `XC` from `event.merged.info` before the reverse trim.
  - **`flow::collapse`:**
    - `uncollapse_by_ref(bases: &[u8], reference: &[u8], t: i32, rev: bool) -> Result<Uncollapsed, HcError>`, where `Uncollapsed { bases: Vec<u8>, offset: i32, collapsed: bool }` (LHCE:315-445);
    - `on_homopolymer(reference: &[u8], ofs: i32, base: u8, t: i32) -> bool`;
    - `uncollapse_haplotypes(likelihoods: AlleleLikelihoods<usize>, haplotypes: &[Haplotype], full_ref: &[u8], padded_ref_loc: (i32, i32), t: i32) -> Result<(Vec<Haplotype>, AlleleLikelihoods<usize>), HcError>`. It works in this order:
      1. every non-ref haplotype goes through `uncollapse_by_ref`, forward and reverse; reverse wins only if it is strictly longer;
      2. every haplotype gets `uniqueness = index`;
      3. each non-ref haplotype is re-cigared with the raw INDEL SW against the ref haplotype's bases, offset + `ref.alignment_start_hap_wrt_ref`. There is no left-align and no `CigarBuilder` merge: the cigar is set as SW returns it;
      4. `identicalBySequence` groups the haplotypes (a `LinkedHashMap`; the ref group moves to the end when a non-ref haplotype with ref bases came first);
      5. `marginalize` over those groups (per-read max).

      Allele indexes are positions in the returned list, so GATK's `changeAlleles` is the identity there.
  - `genotype_trimmed_region_in` runs it when `ra.flow.collapsing`, before allele filtering.

- [ ] **Step 1: Fixtures.** The `uncollapse` section calls `LongHomopolymerHaplotypeCollapsingEngine(t, false, fullRef, paddedLoc, …)` with `uncollapseHmersInHaplotypes` and `identicalBySequence` on hand-built haplotype sets. The sets include:
  - a ref run of 21+ bases;
  - deletions inside, before and after the run;
  - forward/reverse ties;
  - an uncollapsed non-ref equal to the ref;
  - a deletion at the haplotype's first base.

  It dumps the bases, cigar, offset, `collapsed`, `uniqueness`, the group order and the marginalised matrix bits. Expected: `flow_uncollapse.tsv` is written.
- [ ] **Step 2: Failing tests.**
  - `uncollapse_matches_gatk`.
  - `xc_comes_from_first_haplotype_carrying_the_event`: two haplotypes share a SNP, the first not collapsed, and there is no `XC`. With the order swapped, `XC=1`.
  - The `flow_collapse` golden's events at the `XC=1` sites carry the flag, after Task 6 wiring (marked `#[ignore]` until Task 6 removes the attribute).

  Run `cargo test -p rgatk-hc --test flow_uncollapse`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.** `events`, `genotyping` and `calling` tests are unchanged.
- [ ] **Step 4: Commit** `feat(hc): flow homopolymer uncollapse and the XC attribute`.

### Task 4: Allele filtering, suspicious locations, the `HashMap`-ordered haplotype list

**Files:**
- Create: `crates/rgatk-hc/src/flow/allele_filter.rs`, `crates/rgatk-hc/tests/flow_allele_filter.rs`, `crates/rgatk-hc/tests/data/flow_allele_filter.tsv`.
- Modify:
  - `crates/rgatk-hc/src/{haplotype.rs,annotate/strand_bias.rs,call_region.rs,error.rs}`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `filter` section).

**Interfaces:**
- Consumes: R2 §2.4 in full; `JavaHashOrder`; `arrays_hash_code_bytes`; `genotype_likelihoods`; `pls_from_log10`; `best_alleles_breaking_ties`; `calculate_sor`.
- Produces:
  - `Haplotype::insert_allele(&self, ref_allele: &[u8], alt_allele: &[u8], ref_start: i32) -> Option<Haplotype>` (Haplotype.java:258-292).
  - `flow::allele_filter::equal_up_to_hmer_change(a: &[u8], b: &[u8]) -> bool` (BaseUtils.java:360-428). Equal hmer lengths of 128 or more compare **unequal** (boxed `Integer` identity).
  - `flow::allele_filter::FilterAllele::{Inverse, Alt}`, which implements `ReferenceFlag` (`Inverse` is GATK's reference-flagged `InverseAllele`). It is the allele type of the per-allele matrices that `marginalize` builds.
  - `strand_bias::contingency_table_wrt_all<A: ReferenceFlag>(likelihoods: &AlleleLikelihoods<A>, not_allele: usize, alt: usize, min_count: i32) -> Table` (StrandBiasTest.java:151-233; ties go to the reference-flagged `notAllele`).
  - `flow::allele_filter::identify_bad_alleles(rpl: &[i32], sor: &[f64], qual_threshold: f64, sor_threshold: f64) -> Vec<usize>` (AF:284-318: stable sort, the scan from the end, then the SOR pass with `contains`).
  - **`flow::allele_filter::filter_alleles`:**
    ```rust
    pub fn filter_alleles(
        likelihoods: &AlleleLikelihoods<usize>, haplotypes: &[Haplotype], full_ref: &[u8],
        padded_ref_loc: (i32, i32), rpl_ploidy: usize, region: &RegionSpan,
    ) -> Result<AlleleFilterOutcome, HcError>
    pub struct AlleleFilterOutcome {
        pub likelihoods: AlleleLikelihoods<usize>,   // removeAllelesToSubset: HashMap order
        pub suspicious: std::collections::BTreeSet<i32>,
        pub assembled_haps: usize,                     // pre-filter allele count
        pub filtered_haps: usize,                      // before - after
    }
    ```
    - Event maps are rebuilt from the post-uncollapse cigars (`maxMnp` 0).
    - The pairs are the distance ≤ 3 pairs, plus the ≤ 20 pairs that pass `equal_up_to_hmer_change`.
    - Sets come from a clean-room union-find; every event is in some set.
    - **`activeHaplotypes`** is `JavaHashOrder::with_initial_capacity(max((n as f32 / 0.75) as usize + 1, 16))`, filled in allele order. Removals go through `remove`. `activeAlleles` iterates it, `distinct` keeping the first.
    - **RPL** is `min(pl[1]-pl[0], pl[2]-pl[0])` from `[notAllele, allele]` genotyped at `rpl_ploidy`.
    - **SOR** is `calculate_sor(contingency_table_wrt_all(…, 1))`.
    - **The thresholds** are 30.0 and 3.0, then the stringent pass (1, `i32::MAX`).
    - A non-empty candidate list flags every active allele's start.
    - **The removal rule** is AF:222-224, with `filterLoneAlleles` false.
    - **The output.** `eventualAlleles`, the non-disabled haplotypes in allele order, goes into `JavaHashOrder::new()`, then into a second `JavaHashOrder::new()` in that iteration order; the result is `marginalize`d in the second's order.
    - `Err(TreeBin)` from any of these is `HcError::Internal("Java HashMap tree bin in allele filtering at <contig>:<start>-<end>")`.
  - `genotype_trimmed_region_in` runs it when `cfg.filter_alleles`, with `rpl_ploidy = max(2, ploidy)`. Realignment then gets the outcome's likelihoods and the uncollapsed list. The ref haplotype for realignment stays `t.haplotypes[t.ref_index]`.

- [ ] **Step 1: Fixtures.** The `filter` section builds `AlleleFilteringHC` as HaplotypeCallerEngine.java:926-938 does, at the ADVANCED arguments with a diploid genotyping engine. It calls `filterAlleles` on hand-built `AlleleLikelihoods<GATKRead, Haplotype>`. The cases:
  - a lone weak allele (flagged, kept);
  - two close alleles where one goes;
  - an hmer-change pair 15 bases apart;
  - equal RPLs (the later index first);
  - SOR > 3;
  - 13 and 25 haplotypes (table growth);
  - a ref haplotype that lands mid-list.

  It dumps the output haplotype order (bases), the suspicious set, the filtered count, and the RPL/SOR per iteration. It also dumps `equalUpToHmerChange` on pairs that include 127/128/200-base runs, and `insertAllele` cases. Expected: `flow_allele_filter.tsv` is written.
- [ ] **Step 2: Failing tests.**
  - `allele_filter_matches_gatk`, `equal_up_to_hmer_change_matches_gatk` and `insert_allele_matches_gatk`.
  - `tree_bin_is_an_error`: 48 haplotypes, 9 of whose base arrays share the low 7 bits of their spread hash. It expects the `Internal` error naming the region.
  - `rpl_ploidy_two_at_haploid`: at `rpl_ploidy = 2` a haploid run's outcome equals the diploid fixture's.

  Run `cargo test -p rgatk-hc --test flow_allele_filter`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Commit** `feat(hc): flow allele filtering with GATK's HashMap haplotype order`.

### Task 5: Genotyping under flow: MQ 1, the soft-unclipped read set, FRD and the DRAGEN model

**Files:**
- Create: `crates/rgatk-hc/src/frd.rs`, `crates/rgatk-hc/tests/flow_frd.rs`, `crates/rgatk-hc/tests/data/flow_frd.tsv`.
- Modify:
  - `crates/rgatk-hc/src/{genotyping.rs,region_assembly.rs,call_region.rs,lib.rs}`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `frd` section).

**Interfaces:**
- Consumes: R3 §5.3–5.8; `approximate_log10_sum_log10`; `compute_log10_genotype_likelihoods`; `genotype_counts`; `read_order::{soft_start, soft_end, unclipped_start, unclipped_end, read_index_for_reference_coordinate}`.
- Produces:
  - **`frd`:**
    - `phred_mq(mq: u8) -> f64` (DRAGENMappingQualityReadTransformer.java:30-40);
    - `dragen_log10_genotype_likelihoods(ploidy: usize, likelihoods: &AlleleLikelihoods<Allele>, variant_offset: i32) -> Result<Vec<f64>, HcError>` (DGM:68-295, GLCD:221-445):
      - **Containers.** The genotyping reads and the shared filtered reads as they are at this moment (index −1).
      - **Sorts.** Two stable feather-end sorts with `i32` subtraction comparators, concatenated forward then reverse.
      - **Baseline.** The baseline GLs, then `jmath::max(GL, FRD)` per genotype.
      - **FRD.** It covers every foreign allele, the reference included. The critical values are the sorted distinct `pf`. The three strand models keep the strict-`<` choice and Java `min`/`max`, and `0/0` is kept, never "fixed".
  - **`genotyping::genotype_region_events_in(…, mode: &EngineMode)`.** Under flow it does three things:
    - `retain_evidence` uses `soft_unclipped_overlaps(interval, read)` (HCGE:359-364) when `apply_frd`;
    - the GLs come from `dragen_log10_genotype_likelihoods(ploidy, &rl, overlap.0)` when `apply_frd`, and from the baseline otherwise;
    - `merged.info` gets `ASSEMBLED_HAPS`/`FILTERED_HAPS` (`Int`) when filtering ran, and `SUSP_NOISY_ADJACENT_TP_VARIANT` (`Flag`) when `loc` is suspicious.

    The annotation filtered-read overlap is unchanged (`coord_overlaps`). `genotype_region_events_with_maps` is the `Normal` wrapper.
  - `region_assembly` uses `filter_non_passing_reads_in(reads, mode.genotyping_min_mq())` in `trim_assembly`'s flow path.

- [ ] **Step 1: Fixtures.** The `frd` section calls `DRAGENGenotypesModel(false, true, 2, 0, null).calculateLikelihoods` at ploidy 1 and 2 on hand-built matrices, with per-read MQ (0, 1, 19, 60, 255), strands, soft clips and BQs, and disqualified reads in `filteredSampleEvidence`. The cases:
  - `only_disqualified_reverse`;
  - `shared_list_shrinks` (two events in turn on one shared list);
  - multi-allelic;
  - `phredMQ` for 0..256.

  It dumps the GL bits. Expected: `flow_frd.tsv` is written.
- [ ] **Step 2: Failing tests.**
  - `frd_matches_gatk` and `phred_mq_matches_gatk`.
  - `soft_unclipped_predicate`: a read whose soft clip alone reaches the window is kept under FRD and dropped without it.
  - `calling`, `genotyping` and `stages` are unchanged.

  Run `cargo test -p rgatk-hc --test flow_frd`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Commit** `feat(hc): FRD and the DRAGEN genotypes model for flow mode`.

### Task 6: Wiring: header, INFO, the run, the CLI; synthetic goldens at every thread count

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{vcf_out.rs,output_stage.rs,call_region.rs,run.rs,bin/rgatk-hc-regions.rs}`;
  - `crates/rgatk/src/{hc_cmd.rs,main.rs}` (the 3c-1a refusal goes);
  - `crates/rgatk/tests/hc_cli.rs`: `flow_mode_not_yet_available` is replaced by `flow_mode_runs`;
  - `tests/fixtures/cli/hc-spellings.tsv` and `tests/golden/cli/hc-spellings.exit.tsv`;
  - `scripts/oracle/make-cli-spellings.sh`: `{FLOW_REF}` = `tests/fixtures/hc/flow/ref_flow.fa`, `{FLOW_BAM}` = `tests/golden/hc/inputs/flow_basic.bam`;
  - `crates/rgatk-hc/tests/flow_golden.rs`, `README.md` (usage, Status).
- Create: `crates/rgatk-hc/tests/flow_threads.rs`.

**Interfaces:**
- Consumes: Tasks 1–5.
- Produces:
  - `VcfHeader::with_flow_lines(self, cfg: &FlowConfig, ploidy: usize) -> VcfHeader`, which adds the Global Constraints' lines and note in place.
  - `VcfCaller::create_in(…, mode: &EngineMode)`; `create` is the `Normal` wrapper.
  - `make_annotated_call` copies `XC`, `ASSEMBLED_HAPS`, `FILTERED_HAPS` and `SUSP…` from `event.merged.info` onto the annotated call before the reverse trim.
  - **`run.rs`** passes `EngineMode::Flow(cfg)` to the reader, the region stage and the header. It logs the ploidy-1 warning once. Under `RGATK_HC_STATS=1` it prints:
    - `RGATK_HC_STATS flow pruner tie cut-off regions <n>`;
    - one `… at <contig>:<start>-<end>` line per such region, in region order, from the ordered stage. `RegionCalls` gains `pruner_tied_at_cut_off: bool`, set by the region stage.
  - `rgatk-hc-regions -O` honours `--flow-mode ADVANCED`.
  - **Spelling rows** (expect as `hc-spellings.tsv`):
    - `ok`: `flow_base`, `flow_mbq_default` (`-mbq 10`), `flow_mbq_alias` (`--min-base-quality-score 10`), `flow_mq_default`, `flow_frd_false`, `flow_filter_false`, `flow_hidden_values`, `flow_args_file`, `hidden_default_without_flow`;
    - `usage`: `flow_hidden_other`, `flow_pairhmm`, `flow_gvcf`, `hidden_without_flow`;
    - `fail`: `flow_lowercase`.

- [ ] **Step 1: Failing tests.**
  - In `flow_golden.rs`, `flow_matches_gatk_goldens`: every `ok` row of `flow_cases.tsv` through `run_haplotype_caller` with `flow_config_of`, at threads `[1, 2, 3, 8]` × split `{default, every read}`, equals `<case>.vcf` byte for byte. Each `fail:` row errors with its text and leaves no output. The golden record total is asserted as a constant.
  - `flow_threads.rs`:
    - `flow_bgzf_bytes_identical_across_threads` (`flow_weak`, `.vcf.gz` and `.tbi` at 1, 2, 3 and 8 threads);
    - `flow_small_window_same_output` (`Window { result_bytes: 1, max_regions: 1 }`).
  - `hc_cli.rs`:
    - `flow_mode_runs`: `gatk HaplotypeCaller --flow-mode ADVANCED` on `flow_basic` equals its golden, with one `##GATKCommandLine` holding argv;
    - `spellings_match_gatk` over the new rows.
  - Remove the `#[ignore]` from Task 3's golden check.

  Run `scripts/oracle/make-cli-spellings.sh hc <new cases>` in the background first. Then run `cargo test -p rgatk-hc --test flow_golden --test flow_threads` and `cargo test -p rgatk --test hc_cli`. Expected: the new tests FAIL; `vcf_golden`, `gvcf_golden`, `threads` and `stages` PASS.
- [ ] **Step 2: Implement until all pass.** The README usage shows the wgsextract-cli flow command.
- [ ] **Step 3: Commit** `feat(hc): HaplotypeCaller --flow-mode ADVANCED writes GATK's VCF`.

### Task 7: Mac real-data gates

**Files:** `docs/superpowers/results/2026-12-hc-flow-vcf.md`.

**Interfaces:**
- Consumes: Task 6, and the 3c-1a GATK outputs in `data/hc/flow/`.

- [ ] **Step 1: The gates.** Run `SKIP_GATK=1 scripts/gate/hc-flow.sh` (`ug10mb`, `ug10mb.cram`, `ploidy1-nofilter`; threads 1 and 10) in the background. Expected: `ALL GATES PASS`, and every thread count `cmp`-identical.
  - Any difference is triaged to its cause. It is accepted only inside a region named by a pruner tie cut-off line, and then listed for the user.
- [ ] **Step 2: Idle-machine timings.** Run with no other JVM or build. Record GATK's wall time and peak footprint from `gatk.log`, and rgatk's at 1 and 10 threads from the gate logs, against the Global Constraints' aims. A miss is recorded with a `samply` profile of the 10-thread run; tuning is a follow-up.
- [ ] **Step 3: Normal mode is still green.** Run in the background: `scripts/gate/hc-gate-all.sh` and `scripts/gate/hc-gvcf-gate-all.sh` (every case). Expected: `ALL GATES PASS` for both.
- [ ] **Step 4: Commit** `test(hc): flow-mode VCF gates on ug10mb (BAM, CRAM, ploidy 1 without filtering)`. The results doc gets the PASS lines, aggregate counts (records, SUSP, `XC=1`, `FILTERED_HAPS>0`), tie cut-off regions and timings.

### Task 8: Ploidy 1 with allele filtering: the note and its checks

**Files:**
- Create: `crates/rgatk-hc/tests/flow_ploidy1.rs`, `scripts/gate/hc-flow-ploidy1.sh`.
- Modify:
  - `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs` (`--flow-filter-digest-out FILE`, one thread);
  - `crates/rgatk-hc/src/call_region.rs` (`pub fn flow_filter_digest(region, header, ploidy, cfg) -> Result<Option<FilterDigest>, HcError>`);
  - the results doc.

**Interfaces:**
- Produces:
  - **`FilterDigest`** has one row per active region that reaches allele filtering: `contig\tstart\tend\treads\thaplotypes\tsuspicious\tfiltered\tevents`.
    - `reads` is the FNV-1a 64 of the finalised reads (name, start, cigar, bases).
    - `haplotypes` is the FNV-1a 64 of the surviving haplotypes' bases, in order.
    - `suspicious` is a comma list.
    - `events` is the surviving haplotypes' event starts.
    - `rgatk-hc-regions -O … --flow-filter-digest-out` computes it in the run's observer, before each region stage, so the read sets reflect the real draws.
  - `flow_ploidy1.rs`: `haploid_record_checks(vcf: &str, p2_vcf: &str, p1_digest: &str, p2_digest: &str) -> Vec<String>` (empty means pass). Its checks:
    - GT is one allele, PL has n entries, and `PL[GT] == 0`;
    - GQ is `min(99, smallest other PL)`;
    - `AN == 1`, AC is 1 at GT's ALT and 0 at the others, and AF equals AC;
    - QUAL is at least 30;
    - every POS is an event start in its region's p1 digest;
    - in digest-equal regions, `ASSEMBLED_HAPS`, `FILTERED_HAPS` and SUSP equal the p2 run's at shared positions.
  - **`scripts/gate/hc-flow-ploidy1.sh`** runs from the repository root, with `OUTDIR` `data/hc/flow/ploidy1`:
    1. rgatk at `--sample-ploidy 1` on ug10mb's bed, at threads 1, 2, 3, 8 and 10. The records must be `cmp`-identical, with exactly one note line.
    2. `rgatk-hc-regions -O` with digests at ploidy 1 and 2.
    3. A join on regions with equal `reads`. Every such row must agree on `haplotypes`, `suspicious` and `filtered`. It prints the share compared.
    4. `cargo test --release -p rgatk-hc --test flow_ploidy1 -- --ignored`, with `FLOW_P1_VCF`, `FLOW_P2_VCF`, `FLOW_P1_DIGEST` and `FLOW_P2_DIGEST` set.
    5. Reported, not gated: the share of p2 hom-alt sites that are alt at p1, and the records that `ploidy1-nofilter` has and p1 lacks within its 500 kb slice.

    It prints `GATE PASS`/`GATE FAIL`, with aggregates only.

- [ ] **Step 1: Failing tests** in `flow_ploidy1.rs`:
  - `flow_ploidy1_runs_with_note`: `flow_basic.p1` and `flow_weak.p1` through the run succeed at 1, 2, 3 and 8 threads with identical bytes and exactly one note, before `##source`. With `--add-output-vcf-command-line false` the note stays. `haploid_record_checks` against the p2 goldens passes, with 100% of regions compared, since the synthetic data has no downsampling.
  - `no_note_otherwise`: `flow_basic`, `flow_basic.p1nf` and normal-mode p1 runs have none.
  - `flow_ploidy1_real_data_checks` (`#[ignore]`) reads the env paths.

  Run `cargo test -p rgatk-hc --test flow_ploidy1`. Expected: FAIL.
- [ ] **Step 2: Implement until they pass.** The rule itself is Task 4's `rpl_ploidy`; this task adds the digest and the checks.
- [ ] **Step 3: Real data.** Run `scripts/gate/hc-flow-ploidy1.sh` in the background. Expected: `GATE PASS`, and the share compared is printed. Record the reported figures in the results doc.
- [ ] **Step 4: Commit** `test(hc): flow mode at ploidy 1: header note, filter-equivalence digest, haploid checks`.

### Task 9: Linux handoff (ug.chr20 BAM and CRAM), results

**Files:** `docs/superpowers/results/2026-12-hc-flow-vcf.md`, `README.md` (Status, Benchmarks).

- [ ] **Step 1: Hand off to the Linux session.** Send it these steps. It runs them on the pushed branch, with `data/ug_chr20.sorted.bam`, `data/ug_chr20.cram` and `data/hc/regions/ref38/` in place, and sends back the printed lines only:
  ```
  git fetch && git checkout <branch>
  export GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic' GATK_XMX=16g
  scripts/oracle/jmath-math-check.sh                         # expect: JMATH MATH == STRICTMATH
  GATK_ONLY=1 scripts/gate/hc-flow.sh ug.chr20.spot           # background; its GATK md5 must equal the Mac's
  GATK_ONLY=1 scripts/gate/hc-flow.sh ug.chr20 ug.chr20.cram  # background, one JVM at a time
  SKIP_GATK=1 THREADS='1 32' scripts/gate/hc-flow.sh ug.chr20 ug.chr20.cram   # background
  ```
  Expected:
  - the jmath line;
  - the spot md5 equal to the one 3c-1a Task 1 printed on the Mac;
  - `ALL GATES PASS` with 1 and 32 threads `cmp`-identical;
  - no `Java HashMap tree bin` error;
  - the tie cut-off counts and timings.

  A spot md5 mismatch stops the step: that Linux JVM is not truth.
- [ ] **Step 2: Results.** The doc gets, all as aggregates:
  - the design's gate table with PASS lines;
  - the ploidy-1 figures;
  - the tree-bin count (0, or the decision taken);
  - every accepted pruner divergence;
  - timings and memory against GATK.

  The README gets Status and Benchmarks. Commit `docs(hc): flow-mode VCF results (Mac and Linux gates)`.

### Task 10: Legacy `kr`/`ti` reads (late, separable)

**Files:**
- Modify:
  - `crates/rgatk-hc/src/flow/read.rs`;
  - `scripts/oracle/make-hc-flow-fixtures.py` (`flow_legacy_kr`, `flow_legacy_ti`, `flow_legacy_mixed`);
  - `tests/fixtures/hc/flow_cases.tsv`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `legacy` section);
  - `crates/rgatk-hc/tests/{flow_read.rs,flow_golden.rs}`;
  - the results doc.

**Interfaces:**
- Produces: `FlowBasedRead::new` falls back, when `tp` is absent, to `readVestigialFlowMatrixFromKR` (with `kh`/`kf`/`kd`), then to `readVestigialFlowMatrixFromTI` (FlowBasedRead.java:214-223, 482-497, 999-1106).
  - These reads keep the SYNTHESIS direction. `apply_alignment` flips the matrix and key for reverse-strand reads (`:454-476`, `flipMatrix` `:520`).
  - Tag clipping of `kr, ti, kh, kf, kd` is already 3c-1a's.

- [ ] **Step 1: Fixtures and goldens.** The generator writes reads in the formats GATK reads, from FBR:999-1106: forward and reverse, hard-clipped and not, with `kr`-only, `ti`-only, and `tp` and `kr` reads in one region. Add rows `flow_legacy_{kr,ti,mixed}` (`ok`) and run `scripts/oracle/make-hc-flow-cases.sh flow_legacy_kr flow_legacy_ti flow_legacy_mixed` in the background. The `legacy` jsh section dumps their matrices as Task 1 does. Expected: GATK exits 0 on all three, and the fixture is written.
- [ ] **Step 2: Failing tests.** `flow_legacy_matrix_matches_gatk`, and the three rows in `flow_matches_gatk_goldens` at 1, 2, 3 and 8 threads. Run `cargo test -p rgatk-hc --test flow_read --test flow_golden`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.** The `tp` goldens and the gates are unchanged.
- [ ] **Step 4: Commit** `feat(hc): legacy kr/ti flow reads, as GATK reads them`.
