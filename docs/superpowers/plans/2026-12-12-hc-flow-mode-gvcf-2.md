# HaplotypeCaller `--flow-mode ADVANCED -ERC GVCF` (plan 3c-2) — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk HaplotypeCaller --flow-mode ADVANCED -ERC GVCF`, and `gatk HaplotypeCaller` through the symlink, writes GATK 4.6.2.0's gVCF. Every record and every header line except `##GATKCommandLine` is equal:
- with wgsextract-cli's bands (`-GQB 10 -GQB 20 -GQB 30 -GQB 60`) and with GATK's default bands;
- for BAM and CRAM, with or without `-L`;
- at every thread count.

`GenotypeGVCFs` on those gVCFs equals GATK's. At ploidy 1 the design's rule and its note hold, and the note survives into `GenotypeGVCFs`.

**Starts from** `main` at 3cdcec1, with plans 3c-1a (#18) and 3c-1b (#19) merged. It consumes their interfaces by name: `FlowConfig`, `EngineMode`, `finalize_region_in`, `revert_soft_clipped_bases_with_tags`, `ORIGINAL_SOFTCLIP_START_TAG`/`ORIGINAL_SOFTCLIP_END_TAG`, `trim_region_reads_in`, `filter_non_passing_reads_in`, `assemble_region_keeping_reads_in`, `RegionAssembly::flow`, `genotype_trimmed_region_in`, `genotype_region_events_in`, `dragen_log10_genotype_likelihoods`, `filter_alleles`, `flow_filter_digest`, `VcfHeader::with_flow_lines`, `flow_ploidy1_note_applies`, `FLOW_PLOIDY1_NOTE_TEXT`, `flowcases.rs`, `flow_cases.tsv`, `make-hc-flow-cases.sh`, `make-hc-flow-fixtures.py`, `hc-flow-fixtures.jsh`, `hc-flow.sh` and `hc-flow-ploidy1.sh`. It is one PR.

**Architecture:**
- **Reference model.** `refmodel::RefModelFlags { flow_based_model, use_soft_clipped_bases }` is GATK's two constructor flags (HCE:310-317). Flow mode is `{ true, false }`, which gives three changes in every reference-model section (`readsWereRealigned` is hard-coded true at RCM:280):
  - a deletion's quality is the next read base's quality when that base equals the reference base, else 30;
  - a deletion at quality ≤ 6 is skipped;
  - an element whose locus is outside the read's `[os, oe]` is skipped.

  `isActive` keeps the non-flow call (R4 §4.1.3: the flags are inert there).
- **Region stage.** `gvcf::region::call_region_gvcf_in(…, mode, ctx)` runs `callRegion` in GVCF mode under either engine mode. Under `Flow`:
  - every section's reads come from the flow front end: `finalize_region_in`, `trim_region_reads_in`, and `filter_non_passing_reads_in` at `mode.genotyping_min_mq()`;
  - every section's model uses `RefModelFlags::FLOW`;
  - a genotyped region goes through `genotype_trimmed_region_in` with `CallingMode::Gvcf`. That is the flow likelihoods, uncollapse, allele filtering in `HashMap` order, and FRD with `<NON_REF>` as a full allele.

  Alleles removed by filtering never become calls, so their positions fall into the variant span's sites, or into the whole-region fallback when `containsCalls` fails. The existing `GvcfPending`, deferred `*` regions, combiner and phasing run unchanged.
- **Output.**
  - `GvcfCaller::create_in` adds `with_flow_lines` to the GVCF header.
  - `run_gvcf` runs the reader, the stage and the header in the mode, with `RngMode::ReaderOnly` as normal GVCF does.
  - It logs the ploidy-1 warning, and reports pruner tie cut-offs from `GvcfRegionOutput::pruner_tied_at_cut_off`.
  - The CLI refusal goes.
- **GenotypeGVCFs** needs no new mode. Its synthetic goldens and gates check that the flow INFO keys and the `##rgatkNote` line pass through as GATK passes them.

**Tech Stack:** as 3c-1a and 3c-1b. Rust (`rgatk-hc`, `rgatk-java`, `rgatk`); noodles; samtools for fixture inputs; GATK 4.6.2.0 through `scripts/oracle/gatk`; jshell against its jar for component fixtures.

**Spec:** `docs/superpowers/specs/2026-12-11-hc-flow-mode-design.md`. This plan implements:
- §9 "GVCF";
- the GVCF parts of "Ploidy 1";
- the gate-table row "3c-2: ug10mb `-ERC GVCF`, wgsextract bands and default bands";
- "Plans: one design, two plans".

GATK's behaviour is in `docs/superpowers/research/2026-12-11-flow-mode/4-gvcf-flow.md` (R4), with §4.8 T1–T16. The normal-mode GVCF design is `docs/superpowers/specs/2026-12-10-hc-gvcf-design.md` (plan `2026-12-10-hc-plan6-gvcf.md`). Every implementer reads R4 §4.1–4.6 and the sections named in their task.

### Recon references at 3cdcec1

| R4 (aa72fa3) | Now |
|---|---|
| `R/activity.rs:31-33, 153-158` | `REF_MODEL_DELETION_QUALITY` `:33`; the quality and skip in `calc_genotype_likelihoods_of_ref_vs_any` `:153-160` |
| `R/refmodel/mod.rs:4-9, 30-32, 200-208` | module doc `:4-9`; `BASE_QUAL_THRESHOLD` `:32`; the call in `ref_confidence_items_of` `:200-208` |
| `R/gvcf/region.rs:383-390, 535-578` | `call_region_gvcf_with` `:336-364`; `call_genotyped_region` `:370-474` (genotyping `:381-387`); `flank_reference_model` `:535-543`; `section_reference_model` `:564-591` |
| `R/finalize.rs:69-73` (no `os`/`oe`) | `revert_soft_clipped_bases_with_tags` `:125-140`; `finalize_region_in` `:148-158` (3c-1a) |
| `R/realign.rs:146` | `create_read_aligned_to_ref` `:112`. The copy is `original.clone()`, so `os`/`oe` survive, and on SW failure the original read is kept |
| `R/vcf_out.rs:120-131` | `GVCF_INFO_LINES` `:153-164`; `haplotype_caller_gvcf` `:227-253`; `with_flow_lines` `:295-338` |
| `R/gvcf/combiner.rs:520-535` | the reference-site test `:521` |
| `crates/rgatk/src/hc_options.rs:273` (refusal) | `hc_cmd.rs:319-325`; `run.rs:511-514` (`HcError::Internal("flow-mode GVCF: plan 3c-2")`); test `main.rs:492` |
| — | `genotype_trimmed_region_in` `call_region.rs:357-387` passes `CallingMode::Normal` at `:381`; `<NON_REF>` is added before FRD in `genotyping.rs:463-478` |

## Global Constraints

Each of these holds for every task.
- **Truth** is GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, `-Duser.language=en -Duser.country=US`, `GATK_XMX` 16g).
  - **One oracle JVM runs at a time. Never kill a java process you did not start.**
  - Large ug.chr20 truth comes from the Linux session, and only with `GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic'`. A Linux flow run without those flags is not truth.
  - The Linux box is shared with another project. A Linux handoff asks the user first.
- **On disk, git-ignored:**
  - `data/hc/flow/ug10mb/` (VCF, ploidy 2): record md5 `e894f2d1ace52f2df999121e1afbf170`;
  - `data/hc/flow/ploidy1-nofilter/`: md5 `074f820067407c111a1260b2e32c8bae`;
  - `data/hc/flow/ug10mb.cram/input.cram`.

  The record md5 is `gzip -dc | grep -v '^#' | md5`.
- **Port header.** Every Rust file that ports GATK code starts with `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.`, listing every Java file it follows. htsjdk ports name htsjdk 4.2.0 (MIT). The licence is GPL-3.0-or-later.
- **Clean room.** Never read `reference/openjdk17` or jgrapht source. Java behaviour comes from GATK, htsjdk, Picard, Commons Math, the Java SE API docs, black-box JVM tests, or the clean-room specs in `docs/superpowers/research/2026-12-05-java-behaviour-specs/`. Java `HashMap`/`HashSet` order goes through `rgatk_java::hash_order::JavaHashOrder` only.
- **Numbers.**
  - Numeric code uses `rgatk_java::jmath` in GATK's operation order.
  - There is no `mul_add`, and no vectorised or pairwise reduction, in the flow score, matrix sums, FRD sums or the reference-model sums.
  - Tests compare doubles by raw bits, with NaN folded by `common::java_bits`.
- **The mode table** of 3c-1a holds unchanged:

  | Option (alias) | Kind | Default | ADVANCED | Table, class |
  |---|---|---|---|---|
  | `adaptive-pruning` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `pruning-lod-threshold` | Value | `2.302585092994046` | `3.0` | `HC_OPTIONS`, `Mode` |
  | `enable-dynamic-read-disqualification-for-genotyping` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `dynamic-read-disqualification-threshold` | Value | `1.0` | `10.0` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `apply-frd` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `minimum-mapping-quality` | Value | `20` | `1` | `HC_OPTIONS`, `Mode` |
  | `mapping-quality-threshold-for-genotyping` | Value | `20` | `1` | `HC_OPTIONS`, `Mode` |
  | `min-base-quality-score` (`mbq`) | Value | `10` | `0` | `HC_OPTIONS`, `Mode` |
  | `flow-filter-alleles` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `flow-filter-alleles-sor-threshold` | Value | `3.0` | `3.0` | `HC_OPTIONS`, `Mode` |
  | `flow-assembly-collapse-hmer-size` | Value | `0` | `-1` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `override-fragment-softclip-check` | Flag | `false` | `true` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `flow-likelihood-parallel-threads` | Value | `0` | `2` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `flow-likelihood-optimized-comp` | Flag | `false` | `true` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `likelihood-calculation-engine` | Value | `PairHMM` | `FlowBased` | `HC_OPTIONS`, `Mode` |

  `-ERC GVCF` with ADVANCED becomes accepted in Task 5, and only there. `override-fragment-softclip-check` is accepted only at `true` under the mode, and `--dont-use-soft-clipped-bases` only at `false` in every mode. So under flow, `useSoftClippedBases` is always false and `os`/`oe` are always set. **`--dont-use-soft-clipped-bases true` stays refused** (usage, exit 2) rather than reproducing GATK's `GATKException` (R4 T16; user decision 2026-12-12).
- **The reference model under flow.**
  - `flowBasedModel = true`, `useSoftClippedBases = false`.
  - `BASE_QUAL_THRESHOLD` stays 6 whatever `-mbq` is (RCM:87, 280).
  - The deletion fallback quality stays 30, and the indel size 10.
  - Comparisons are on Java signed bytes.
- **The four INFO header lines**, verbatim from the Mac oracle:
  ```
  ##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description="Haplotypes detected by the assembly region before haplotype filtering is applied">
  ##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description="Haplotypes filtered out by the haplotype filtering code">
  ##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=0,Type=Flag,Description="Indicates a locus where false positive allele might be affecting a true positive allele">
  ##INFO=<ID=XC,Number=1,Type=Integer,Description="Indicates longer hmer collapsing took place (this is a flow-based specific tag)">
  ```
  - In the GVCF INFO block, sorted by `String.compareTo`: `ASSEMBLED_HAPS` first (before `BaseQRankSum`), `FILTERED_HAPS` after `ExcessHet`, `SUSP…` after `ReadPosRankSum`, and `XC` last.
  - `XC` is written whenever flow mode is on. The other three are written only when `filter_alleles` is set.
- **The ploidy-1 note**, verbatim:
  ```
  ##rgatkNote=<ID=FlowModePloidy1,Description="--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.">
  ```
  - It is written iff flow mode, `--sample-ploidy 1` and `filter_alleles` are all in effect. That holds in GVCF mode too, even where no region reaches filtering.
  - Its place is between the last `##contig` and `##source`.
  - The same text is logged once as `rgatk HaplotypeCaller: warning: <text>`.
- **Allele filtering's ploidy** is `max(2, --sample-ploidy)`. Everything else runs at the sample ploidy, the reference model included.
- **Bands.** wgsextract-cli's are `GATK_BANDS = "10,20,30,60"` (`core/reference_evidence.py:98` at dd521ecc8), passed as `-GQB 10 -GQB 20 -GQB 30 -GQB 60` after `--sample-ploidy`. The default bands are GATK's `DEFAULT_GQ_BANDS`.
- **The pruner divergence.** A gate record difference is accepted only inside a region that a `RGATK_HC_STATS flow pruner tie cut-off at …` line names. It goes to the user in the results doc.
- **Speed and memory are reported, not gated.**
- **Normal mode and flow VCF are byte-identical.** Every existing test and golden passes unchanged, apart from mechanical edits named in a task. Byte-identical covers `vcf_golden`, `gvcf_golden`, `ggvcf_golden`, `flow_golden` (`GOLDEN_RECORDS` changes only by the new VCF row), `threads`, `stages` and `hc_cli`. `tests/fixtures/hc/flow/ref_flow.fa` is not modified.
- **Threads.** Records and rgatk's own `.g.vcf.gz`/`.tbi` bytes are identical at every `--RGATK_THREADS`. Golden tests run at 1, 2, 3 and 8 threads.
- **Errors.**
  - GATK's failures are `HcError` values whose text contains GATK's message, never panics.
  - In a threaded run the first error in genomic order wins.
  - Exit codes are usage 2, runtime 1, interrupted 130.
- **CI** runs on macOS, ubuntu and windows. `.gitattributes` is `* -text`.
- **Private data.**
  - Nothing from `~/Downloads` or `data/` is committed.
  - Committed docs and tests hold aggregate numbers only: no coordinates, alleles or records from real data.
- **Shell safety.**
  - No `rm` of any kind on a path built from a variable unless it is guarded as `"${VAR:?}"/…`. Prefer `mktemp -d` and overwriting with `>`. Never retry a blocked command as written.
  - No polling loops (`pgrep -f`, `sleep`). Long runs go in the background with a completion notification.
  - Never edit a `scripts/gate/` script while a background job runs it.
  - Do not commit `resuumi.sh` or the file named `claude --dangerously-skip-permissions --resume …`.
- **Every task ends with:**
  - `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo fmt --check`;
  - a commit whose message ends with:
    ```
    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
    Claude-Session: https://claude.ai/code/session_01Pv2N6GR8vWjrCyHy5qTc72
    ```
- **Machine.** 10 cores, 32 GB.

## Review Focus

1. **`os`/`oe` provenance across copies.** The skip must use the tags set at `finalizeRegion`, never the current read's span, through:
   - the flank's `hardClipToRegion`;
   - realignment that moves bases outside the original span;
   - the SW-failure path, which keeps the original read;
   - a reverted soft clip that starts before position 1.

   A missing tag is GATK's error. The start is checked first, and the end only when the start does not already skip. Task 2 `flow_ref_vs_any_matches_gatk` (cases `os_*`, `oe_*`, `os_missing`, `oe_missing_after_start_skip`); Task 4 `os_oe_survive_realignment_and_flank_trim`.
2. **The deletion's next base.**
   - `…I` directly before `D`: the offset is the last inserted base.
   - `D` directly before `I`: the next base is the first inserted base.
   - Every locus of a multi-base deletion compares its own reference base with the same next base.
   - A next-base quality of 128 or more is a negative byte, so the element is skipped.
   - A lower-case or `N` next base never matches.

   Task 2, cases `ins_then_del`, `del_then_ins`, `multi_base_del`, `del_next_q200`, `del_next_lower`, `del_next_n`.
3. **Ploidy 1 in GVCF.**
   - The note is present exactly once, also in regions that never reach filtering, and absent with `--flow-filter-alleles false` and at ploidy 2.
   - It survives `GenotypeGVCFs`, in GATK and in rgatk.
   - Output is identical at 1, 2, 3, 8 and 10 threads.

   Tasks 5, 6 and 8.
4. **Allele filtering empties a region.** When filtering leaves no called genotype, the whole region falls back to `referenceModelForNoVariation` with the flow model. A deferred `*` region of flow mode finishes in the ordered stage with the flow model too (`DeferredGvcfRegion::model`). Task 4 goldens `fg_calls.g` (sub-fixtures c and d) and `deferred_region_keeps_the_flow_model`.
5. **Flow INFO keys through `GenotypeGVCFs`.**
   - the Flag `SUSP_NOISY_ADJACENT_TP_VARIANT`;
   - `XC`, the string `"1"` under an Integer header line;
   - the integer haplotype counts;
   - a `0/0` variant record that keeps them.

   They must pass the attribute merge as GATK passes them. Task 6 `flow.*` rows of `ggvcf_golden`.

---

### Task 1: GVCF flow fixtures, Mac oracle goldens and truths, gate scripts

**Files:**
- Modify:
  - `scripts/oracle/make-hc-flow-fixtures.py`: new fixtures and reference; existing outputs byte-identical;
  - `tests/fixtures/hc/flow_cases.tsv` (new rows), `scripts/oracle/make-hc-flow-cases.sh`;
  - `scripts/oracle/make-ggvcf-cases.sh`: derived `flow.<case>` rows;
  - `tests/fixtures/cli/hc-spellings.tsv` (one row);
  - `crates/rgatk-hc/tests/common/flowcases.rs`, `crates/rgatk-hc/tests/flow_golden.rs`;
  - `scripts/gate/hc-flow.sh`, `scripts/gate/ggvcf.sh`.
- Create:
  - `tests/fixtures/hc/flow/ref_flow_gvcf.fa` (+ `.fai`, `.dict`), `tests/fixtures/hc/flow/fg_*.sam`, `tests/fixtures/hc/flow/gvcf_loci.tsv`;
  - `tests/golden/hc/flow/<case>.{exit,g.vcf,igv,error}` for the GVCF rows, and `<case>.{exit,vcf,igv,state}` for the one new VCF row;
  - `tests/golden/ggvcf/flow.<case>.{exit,vcf}`;
  - `docs/superpowers/results/2026-12-hc-flow-gvcf.md`.

**Interfaces:**
- Consumes: R4 §4.8 and its fixture notes.
- Produces:
  - **The generator** writes `ref_flow_gvcf.fa` with three contigs. It is random with no 10-mer twice, except for the features below:
    - `gvA`, 4,000 bases, for the inactive loci;
    - `gvB`, 3,000 bases, for the active loci;
    - `gvE`, 600 bases, which no read touches.

    Reads follow 3c-1a's rules (150 bases, `tp:B:c`, `t0:Z`, RG `rg1` `PL:ULTIMA FO:<TGCA×110>`). Alt counts are tuned so that each inactive locus lies in an inactive region of GATK's `.igv`. `gvcf_loci.tsv` (`fixture\tT\tcontig\tpos\tnote`) names each locus for the tests.

    | Fixture | R4 | Content |
    |---|---|---|
    | `fg_delqual` | T1–T4 | On `gvA`, ≥ 400 bases apart, 25 reference reads each, plus: (T1) 2 reads with a left-aligned 1D in `GCAAAAAGT`, next-base q25; (T2) the same with next-base q6 and q7; (T3) a non-hmer `1M2D1M` (next base `T`), and a right-aligned hmer deletion; (T4) `10M1D2I10M` with the first inserted base equal to the reference; also `10M2I1D10M`, next-base q200, and next bases `n` and `N` |
    | `fg_softclip` | T5, T6 | `gvA`: single-end `20S130M` reads with clip bases matching and mismatching the reference (T5); properly paired reads with a well-defined fragment, `8S142M`, both strands (T6) |
    | `fg_lowmq_tails` | T7, T8 | `gvA`: reads at MQ 1, 19 and 20 at one locus (T7); reads whose last 8 bases have qualities 2–9 at another (T8) |
    | `fg_disq` | T9 | `gvB`: a het SNP 30 bases from a 1-base hmer deletion; one read whose `tp` contradicts its bases at high quality, so that dynamic disqualification drops it |
    | `fg_calls` | T10, T11, T14 | `gvB`: (a) a site that genotypes `0/0` with a real alt (T11); (b) an FRD site, alt reads clustered at one start, both strands (T14); (c) a lone very weak allele that filtering removes, so its region has no called genotype (T10); (d) a 3-base deletion with a SNP under it in the next region (a deferred `*` region); (e) two het SNPs 10 bases apart on one haplotype (phasing) |

  - **`flow_cases.tsv` rows.** `wgse` below means `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60`; `default` means `-ERC GVCF`. Every args field starts `--flow-mode ADVANCED`, except the `.normal` twins.
    - On the existing fixtures:
      - `flow_basic.g` (wgse), `flow_basic.g.default`, `flow_basic.g.cram`, `flow_basic.g.L` (`-L flowA:800-1200`);
      - `flow_weak.g` (T10), `flow_collapse.g` (T13), `flow_lowmq.g`, `flow_hardclip.g`, `flow_noisy.g`, `flow_mc20.g`, `flow_legacy_mixed.g`;
      - `flow_nofrd.g` (`--apply-frd false`), `flow_nofilter.g` (`--flow-filter-alleles false`), `flow_mbq10.g` (`-mbq 10`), `flow_mq20.g` (`flow_lowmq`, `--minimum-mapping-quality 20`).
    - Ploidy 1:
      - `flow_basic.g.p1nf` and `flow_weak.g.p1nf` (`--flow-filter-alleles false`): `ok`;
      - `flow_basic.g.p1` and `flow_weak.g.p1`: `gatk-crash:Index 2 out of bounds for length 2` (T12).
    - New fixtures, all wgse:
      - `fg_delqual.g`, `fg_softclip.g`, `fg_lowmq_tails.g`, each with a `.normal` twin (no `--flow-mode`) and a `.p1` row (ploidy 1 with filtering);
      - `fg_disq.g` and `fg_disq.g.nodyn` (`--enable-dynamic-read-disqualification-for-genotyping false`);
      - `fg_calls.g`, `fg_calls.g.nofrd`, and `fg_calls`, the one new VCF row (T14 compares it);
      - `fg_empty.g` (`fg_delqual`, `-L gvE:1-600`, T15).
    - **New expect kind `ok+note`.** GATK exits 0, and rgatk must equal GATK's gVCF plus the note line in its place. It is used for a `.p1` row where no region reaches allele filtering with an active allele. Each `.p1` row takes the expect GATK's outcome gives (`ok+note` or `gatk-crash:…`).
  - **`make-hc-flow-cases.sh`.** A row whose args contain `-ERC GVCF` writes `-O "$tmp/out.g.vcf"` and keeps `--assembly-region-out`, but not `--debug-assembly-region-state`. On exit 0 it writes `<case>.g.vcf` (without `##GATKCommandLine`, checked to sit after the last `##FORMAT` and before the first `##GVCFBlock`) and `<case>.igv`. It treats `ok+note` as `ok`. `clear_case` adds `.g.vcf`.
  - **`flowcases.rs`:**
    - `FlowCase::is_gvcf(&self) -> bool`, `FlowCase::is_flow(&self) -> bool` and `FlowCase::expects_note(&self) -> bool`;
    - `flow_cases()` returns the non-GVCF rows only, so the existing tests, `GOLDEN_RECORDS` (+ `fg_calls`'s records), `flow_regions` and `flow_assembly_golden` see what they saw plus `fg_calls`;
    - `flow_gvcf_cases() -> Vec<FlowCase>`;
    - `active_regions(igv: &[u8]) -> usize` (rows with a `size=` feature and a positive value);
    - `flow_gvcf_run_config(case, dir, ext, threads) -> HcRunConfig`: `gvcf: Some(GvcfOptions { bands: the row's -GQB or DEFAULT_GQ_BANDS, floor_blocks: false })`, and `flow: case.is_flow().then(|| flow_config_of(&case.args))`;
    - `gvcf_locus(fixture, t) -> (String, i32)`.
  - **`hc-spellings.tsv`** gets `flow_gvcf_dont_use_soft_clips` (`usage`): `-ERC GVCF --flow-mode ADVANCED --dont-use-soft-clipped-bases true` on `{FLOW_BAM}`.
  - **`hc-flow.sh`.** A case whose `extra` contains `-ERC GVCF` writes `gatk.g.vcf.gz` and `rgatk.t<N>.g.vcf.gz`, and its counts line adds `blocks <b>` (records with `END=`). New cases (reference `ref38`):

    | Case | `-I` | `-L` | p | extra |
    |---|---|---|---|---|
    | `ug10mb.gvcf` | ug10mb BAM | 10 Mb bed | 2 | wgse |
    | `ug10mb.gvcf.default` | ug10mb BAM | 10 Mb bed | 2 | default |
    | `ug10mb.cram.gvcf`, `ug10mb.cram.gvcf.default` | `data/hc/flow/ug10mb.cram/input.cram` | 10 Mb bed | 2 | wgse, default |
    | `ploidy1-nofilter.gvcf` | ug10mb BAM | `chr20:5000000-5500000` | 1 | `--flow-filter-alleles false` wgse |
    | `ug.chr20.spot.gvcf` | `data/ug_chr20.sorted.bam` | `chr20:30000000-31000000` | 2 | wgse |
    | `ug.chr20.gvcf`, `ug.chr20.cram.gvcf` | `data/ug_chr20.sorted.bam`, `data/ug_chr20.cram` | `chr20` | 2 | wgse |

    The default case list becomes the three VCF cases plus the first five above. Pins are filled in by Step 3.
  - **`ggvcf.sh`.** A spec may name its input. The new cases are `flow.<hc case>` for each `hc-flow.sh` GVCF case, with input `data/hc/flow/<hc case>/gatk.g.vcf.gz`, threads `1,10` (`ug.chr20*`: `${FLOW_CHR20_THREADS:-1,32}`).
    - `flow.ploidy1.gvcf` reads rgatk's `data/hc/flow/ploidy1.gvcf/rgatk.t1.g.vcf.gz` (Task 8).
    - A case whose input is rgatk-made records the input's md5 in `gatk.cmd`, so a changed input forces a GATK rerun.
  - **`make-ggvcf-cases.sh`** derives `flow.<case>` from every `ok`/`ok+note` GVCF row of `flow_cases.tsv`, with input `plain:tests/golden/hc/flow/<case>.g.vcf` and ref `hc/<ref>`.

- [ ] **Step 1: Generator.** Run `python3 -I scripts/oracle/make-hc-flow-fixtures.py`. Expected: the new SAMs, `ref_flow_gvcf.fa`, `.fai`, `.dict` and `gvcf_loci.tsv` are written, and every existing fixture file is byte-identical (`git diff --exit-code tests/fixtures/hc/flow/*.sam tests/fixtures/hc/flow/ref_flow.fa`).
- [ ] **Step 2: Synthetic oracle runs,** in the background, chained in one job:
  1. `scripts/oracle/make-hc-flow-cases.sh <every new row>`;
  2. `scripts/oracle/make-ggvcf-cases.sh <every derived flow.* case>`;
  3. `scripts/oracle/make-cli-spellings.sh hc flow_gvcf_dont_use_soft_clips`.

  Expected: each row prints an exit agreeing with its expect (adjust the `.p1` rows to GATK's outcome and rerun those), every `flow.*` GenotypeGVCFs case exits 0, and the spelling row records GATK's non-zero exit.
- [ ] **Step 3: Real-data GATK runs,** in the background, chained, one JVM at a time:
  1. `GATK_ONLY=1 scripts/gate/hc-flow.sh ug10mb.gvcf ug10mb.gvcf.default ug10mb.cram.gvcf ug10mb.cram.gvcf.default ploidy1-nofilter.gvcf ug.chr20.spot.gvcf`;
  2. `GATK_ONLY=1 scripts/gate/ggvcf.sh flow.ug10mb.gvcf flow.ug10mb.gvcf.default flow.ug10mb.cram.gvcf flow.ug10mb.cram.gvcf.default flow.ploidy1-nofilter.gvcf`.

  Wait for the notification. Expected: every `gatk.log` ends `exit=0`. Pin the six printed record md5s in `hc-flow.sh`, since its pins are part of truth.
- [ ] **Step 4: `flow_gvcf_goldens_answer_recon`** in `flow_golden.rs`, on GATK's files only. It asserts:
  - **Header.** Every exit-0 GVCF header has `##ALT=<ID=NON_REF…>`, its `##GVCFBlock` lines and the `XC` line. The three filtering lines appear exactly when filtering is effective, at the Global Constraints' positions. `fg_empty.g` has blocks only, with DP 0, and the same header as `fg_delqual.g` (T15).
  - **T1/T3.** At `gvcf_locus`, `fg_delqual.g` and `.normal` differ at T1, and agree at T3.
  - **T2.** The q6 read is missing from the flow DP and the q7 read counted.
  - **T5/T6.** The flow DP is below the normal twin's at the clip loci.
  - **T7.** The flow DP is at least the normal twin's + 2 at the MQ locus.
  - **T8.** The flow DP includes the q7–9 tail bases and excludes q2–6.
  - **T9.** `fg_disq.g` differs from `.nodyn` only inside the variant span.
  - **T10.** `flow_weak.g` has a variant record with SUSP and `FILTERED_HAPS>0`.
  - **T11.** `fg_calls.g` has a `0/0` variant record carrying `ASSEMBLED_HAPS`.
  - **T12.** The two `.g.p1` crash texts.
  - **T13.** `flow_collapse.g` has `XC=1`.
  - **T14.** The REF/ALT PLs at the FRD site differ between `fg_calls.g` and both `fg_calls` and `fg_calls.g.nofrd`.
  - **Inactivity.** `active_regions` is 0 for `fg_delqual`, `fg_softclip` and `fg_lowmq_tails`.

  Where the oracle contradicts R4, the assertion message says so and the commit lists it. Run `cargo test -p rgatk-hc --test flow_golden`. Expected: PASS, and `flow_matches_gatk_goldens` PASS with the new `GOLDEN_RECORDS`.
- [ ] **Step 5: Commit** `test(hc): flow-mode GVCF fixtures, GATK goldens and truths, gate cases`. The results doc starts with the oracle answers that contradicted R4 (aggregate only) and the pinned md5s.

### Task 2: The reference model's flow flags

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{activity.rs,refmodel/mod.rs}`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (new `refmodel` section; add it to `FLOW_FIXTURE_SECTIONS`).
- Create: `crates/rgatk-hc/tests/flow_refmodel.rs`, `crates/rgatk-hc/tests/data/flow_refmodel.tsv`.

**Interfaces:**
- Consumes: R4 §4.1.2; `finalize::ORIGINAL_SOFTCLIP_{START,END}_TAG`; `PileupElement::offset`.
- Produces:
  - **`refmodel::RefModelFlags { pub flow_based_model: bool, pub use_soft_clipped_bases: bool }`** (`Copy`, `PartialEq`, `Debug`), with:
    - `NORMAL` = `{ false, true }`;
    - `FLOW` = `{ true, false }`;
    - `of(mode: &EngineMode) -> RefModelFlags`.
  - **`activity::calc_genotype_likelihoods_of_ref_vs_any_in(ploidy, pileup, reads, ref_base, mbq, hq_soft_clips, reads_were_realigned, flags: RefModelFlags, locus: i32) -> Result<RefVsAnyResult, HcError>`** (RCM:399-471). Per element:
    - the quality is `get_deletion_quality` for a deletion (flow and `reads_were_realigned`: `reads[p.read].bases[p.offset + 1] == ref_base` gives `quals[p.offset + 1]`, else 30), and otherwise the base's;
    - skip if `qual as i8 <= mbq as i8 && (flags.flow_based_model || !p.is_deletion)`;
    - then, if `!flags.use_soft_clipped_bases && reads_were_realigned`, skip if `os > locus || oe < locus`. `os` is read first; a missing `os` gives `HcError::Gvcf("Attempt to read soft clip start that was not saved")`, and a missing `oe`, when it is read, `…soft clip end…`;
    - then as today, with the deletion contributing at that quality.

    `calc_genotype_likelihoods_of_ref_vs_any` is the `NORMAL` wrapper (infallible, as today). `is_active` is unchanged.
  - **`refmodel::ref_confidence_items_in(section, calls, ploidy, flags) -> Result<Vec<RefModelItem>, HcError>`**, and `pub(crate) ref_confidence_items_of_in<C: AsRef<VariantContext>>(…, flags)`. The site loop passes `flags` and `pos`; the indel-informativeness test is unchanged (R4 §4.1.2(d)). The existing functions are the `NORMAL` wrappers.

- [ ] **Step 1: Fixture.** The `refmodel` section builds `new ReferenceConfidenceModel(samples, header, 10, numRefIfMissing, 30, useSoftClipped, flowBased)` at `(false, true)` and `(true, false)`. It parses SAM lines (`os:i`/`oe:i` set explicitly, as `finalizeRegion` would) and runs exactly what `referenceModelForNoVariation` runs: `createDummyStratifiedReadMap`, then `calculateRefConfidence(refHap, List.of(refHap), paddedLoc, region, map, ploidyModel, List.of())` at ploidy 1 and 2. It dumps per site the PL, GQ, DP and AD, or `EXC <message>`. The cases:
  - `del_next_equal_q25`, `del_q6`, `del_q7`, `del_non_hmer`, `del_right_aligned`;
  - `del_then_ins`, `ins_then_del`, `multi_base_del`, `del_next_q200`, `del_next_lower`, `del_next_n`;
  - `tails_q2_9`;
  - `os_inside`, `os_boundaries` (loci os−1, os, oe, oe+1), `os_missing`, `oe_missing_after_start_skip`, `oe_missing`.

  Expected: `flow_refmodel.tsv` is written.
- [ ] **Step 2: Failing tests** in `flow_refmodel.rs`:
  - `flow_ref_vs_any_matches_gatk`: every case, under both flags, through `ref_confidence_items_in`.
  - `model_threshold_stays_six`: under `FLOW`, a q6 base is skipped and a q7 base counted.
  - `flags_of_mode`: `of(&Normal)` is `NORMAL` and `of(&Flow(ADVANCED))` is `FLOW`.

  `refmodel`, `activity` and `gvcf_golden` are unchanged. Run `cargo test -p rgatk-hc --test flow_refmodel`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Commit** `feat(hc): reference-confidence model with GATK's flow flags`.

### Task 3: Flow GVCF sections without genotyping: inactive regions, no variation, flanks

**Files:**
- Modify: `crates/rgatk-hc/src/gvcf/region.rs`.
- Create: `crates/rgatk-hc/tests/flow_gvcf.rs`.

**Interfaces:**
- Consumes: Task 2's `RefModelFlags` and `ref_confidence_items_in`; 3c-1a's `finalize_region_in`, `assemble_region_keeping_reads_in`, `trim_region_reads_in` and `filter_non_passing_reads_in`.
- Produces:
  - **`gvcf::region::call_region_gvcf_in(region, header, ploidy, options, mode: &EngineMode, ctx) -> Result<GvcfRegionOutput, HcError>`.** `call_region_gvcf_with` is its `Normal` wrapper. Under `Flow`:
    - an inactive region uses `finalize_region_in(region, header, mode)`;
    - an active region is assembled with `assemble_region_keeping_reads_in`;
    - a region without variation falls back to `reference_model_for_no_variation_in`.

    A region that reaches genotyping returns `HcError::Internal("flow GVCF genotyping: Task 4")` until Task 4.
  - **`reference_model_for_no_variation_in(region, reads, ploidy, header, mode) -> Result<GvcfRegionOutput, HcError>`.** It runs `filter_non_passing_reads_in(reads, mode.genotyping_min_mq())`, then `ref_confidence_items_in` with `RefModelFlags::of(mode)`. `flank_reference_model` and `section_reference_model` take `header` and `mode`, and the flank reads come from `trim_region_reads_in`. The `Normal` paths call exactly today's functions.
  - **`GvcfRegionOutput { items, pruner_tied_at_cut_off: Option<(usize, i32, i32)> }`.** It is set from `RegionAssembly::flow` as `call_region_in` sets it. Struct literals elsewhere gain `..Default::default()`.

- [ ] **Step 1: Failing test** in `flow_gvcf.rs`: `flow_gvcf_inactive_records_match_gatk`. For every `flow_gvcf_cases()` row with `active_regions(<case>.igv) == 0`, flow and `.normal` alike, run `run_gvcf_with_region_stage(&config, |r| call_region_gvcf_in(r, &header, p, opts, &mode, &RegionContext::serial()))` at 1 thread. It compares the records only, since the header is Task 5's. It asserts that at least the `fg_delqual`, `fg_softclip` and `fg_lowmq_tails` rows (`.g`, `.normal`, `.p1`) and `fg_empty.g` ran. Run `cargo test -p rgatk-hc --test flow_gvcf`. Expected: FAIL.
- [ ] **Step 2: Implement until it passes.** `gvcf_golden`, `stages` and `threads` are unchanged.
- [ ] **Step 3: `FlowOrderReadGroups` once per run** (user decision, 2026-12-12). Today it is built per region in `assembler.rs` and `finalize.rs`. In GVCF mode every region, inactive ones included, reaches the flow front end, so build it once per run from the header and hand it to the region stage through `RegionContext` (or the existing per-run state). Its content and lookup order are unchanged. Every flow VCF golden, `flow_threads` and the new `flow_gvcf` test stay byte-identical; no new test is needed beyond those (the change has no observable output). Run `cargo test -p rgatk-hc --test flow_golden --test flow_threads --test flow_gvcf`. Expected: PASS.
- [ ] **Step 4: Commit** `feat(hc): flow-mode GVCF reference model for inactive regions, flanks and fallbacks` (Step 3 may be a separate `perf(hc): FlowOrderReadGroups once per run` commit).

### Task 4: Flow GVCF genotyped regions: `<NON_REF>` with FRD, filtered alleles into blocks, deferred regions

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{call_region.rs,gvcf/region.rs}`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (`frd` section: `<NON_REF>` cases);
  - `crates/rgatk-hc/tests/{flow_frd.rs,flow_gvcf.rs}`, `crates/rgatk-hc/tests/data/flow_frd.tsv`.

**Interfaces:**
- Consumes: Task 3; R4 §4.2–4.3; `genotype_region_events_in` (which adds `<NON_REF>` before FRD, `genotyping.rs:463-478`).
- Produces:
  - **`call_region::genotype_trimmed_region_in(region, header, ra, t, ploidy, calling: CallingMode, mode, ctx)`** gains `calling`, which is passed to `genotype_with_likelihoods` in place of the hard-coded `CallingMode::Normal`. `call_region_in` passes `CallingMode::Normal`.
  - **`gvcf::region::call_genotyped_region`** takes `header` and `mode`. Under `Flow`:
    - it calls `genotype_trimmed_region_in(…, CallingMode::Gvcf, mode, ctx)`;
    - the variant span's reads are its `realigned` (flow survivors only, with their `os`/`oe` copies), and its reference haplotype is `t.haplotypes[t.ref_index]`;
    - the flanks and the fallback use Task 3's `_in` paths.
  - **`DeferredGvcfRegion` gains `model: RefModelFlags`**, used by `variant_span_items` in `finish`. `variant_span_items(span, calls, ploidy, model)`.
  - **`pruner_tied_at_cut_off`** is set on every output of a flow region, deferred ones included.

- [ ] **Step 1: Fixture.** The `frd` section adds cases with `<NON_REF>` as the last allele, its row filled as `addNonReferenceAllele` fills it. The cases are biallelic plus `<NON_REF>`, multi-allelic plus `<NON_REF>`, and only `REF,<NON_REF>`, at ploidy 1 and 2, with disqualified reads. Expected: new `flow_frd.tsv` rows.
- [ ] **Step 2: Failing tests.**
  - `frd_with_non_ref_matches_gatk` (`flow_frd.rs`).
  - `flow_gvcf_records_match_gatk` (`flow_gvcf.rs`): every `ok`/`ok+note` GVCF row's records, at 1 thread, through the Task 3 stage. The `gatk-crash` rows run and are compared with each other in Task 5.
  - `os_oe_survive_realignment_and_flank_trim` (`flow_gvcf.rs`, unit level): a finalised read whose realignment moves its first base left of `os`, one whose SW fails, and a flank-trimmed read. Each keeps the original `os`/`oe`, and the variant span's sites skip by them.
  - `deferred_region_keeps_the_flow_model`: `fg_calls.g`'s deferred region (sub-fixture d) gives GATK's records at 1 and 8 threads.

  Run `cargo test -p rgatk-hc --test flow_frd --test flow_gvcf`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.** `flow_golden`, `gvcf_golden`, `calling` and `genotyping` are unchanged.
- [ ] **Step 4: Commit** `feat(hc): flow-mode GVCF genotyping with <NON_REF>, FRD and allele filtering`.

### Task 5: Wiring: GVCF header, the run, the CLI; goldens at every thread count

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{gvcf/output.rs,run.rs}`;
  - `crates/rgatk/src/{hc_cmd.rs,main.rs}`: the refusal goes;
  - `crates/rgatk/tests/hc_cli.rs`;
  - `tests/fixtures/cli/hc-spellings.tsv` (`flow_gvcf`: `usage` becomes `ok`; its GATK golden already exists);
  - `crates/rgatk-hc/tests/{flow_gvcf.rs,flow_threads.rs}`, `README.md` (usage, Status).

**Interfaces:**
- Consumes: Tasks 3–4.
- Produces:
  - `GvcfCaller::create_in(…, mode: &EngineMode)`: `haplotype_caller_gvcf(…)` then, under `Flow`, `.with_flow_lines(cfg, ploidy)`. `create` is the `Normal` wrapper.
  - **`run_gvcf`** under flow:
    - the `Internal` refusal goes;
    - it uses `call_region_gvcf_in` with `EngineMode::of(config.flow)` and `GvcfCaller::create_in`;
    - it logs the ploidy-1 warning once when `flow_ploidy1_note_applies`;
    - it collects `pruner_tied_at_cut_off` before `emit` and calls `report_pruner_ties`.

    `RngMode::ReaderOnly` is unchanged.
  - **`hc_cmd`.** `flow_config` no longer refuses `-ERC GVCF`. The ploidy and band checks are as in normal GVCF.
  - **`main.rs` tests.** `flow_refusals` drops the `-ERC GVCF` row. `flow_gvcf_config` checks two things:
    - `--flow-mode ADVANCED -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60` gives `flow == Some(ADVANCED)` and `gvcf.bands == [10, 20, 30, 60]`;
    - with `--sample-ploidy 3` it is refused as in normal mode.

- [ ] **Step 1: Failing tests.**
  - In `flow_gvcf.rs`, `flow_gvcf_matches_gatk_goldens`: every GVCF row through `run_haplotype_caller` with `flow_gvcf_run_config`, at threads `[1, 2, 3, 8]` × split `{default, every read}`.
    - `ok` rows equal `<case>.g.vcf` byte for byte.
    - `ok+note` rows equal it with exactly one note line before `##source`.
    - `gatk-crash` rows run, carry the note, and give the same bytes in every run.
    - A constant `GVCF_GOLDEN_RECORDS` asserts the golden record total.
  - In `flow_threads.rs`:
    - `flow_gvcf_bgzf_bytes_identical_across_threads` (`flow_weak.g`, `.g.vcf.gz` and `.tbi` at 1, 2, 3 and 8 threads);
    - `flow_gvcf_small_window_same_output` (`Window { result_bytes: 1, max_regions: 1 }`).
  - In `hc_cli.rs`:
    - `flow_gvcf_wgsextract_command_equals_golden`: `gatk HaplotypeCaller -R … -I flow_basic.bam -O <tmp>/out.g.vcf.gz --tmp-dir <tmp> --flow-mode ADVANCED --sample-ploidy 2 -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60`, in wgsextract-cli's order. Its records and header equal `flow_basic.g`, with one `##GATKCommandLine` holding argv, and it has a `.tbi`;
    - `spellings_match_gatk` with `flow_gvcf` `ok`.
  - Run `cargo test -p rgatk-hc --test flow_gvcf --test flow_threads` and `cargo test -p rgatk`. Expected: the new tests FAIL; `gvcf_golden`, `flow_golden` and `threads` PASS.
- [ ] **Step 2: Implement until all pass.** The README usage shows wgsextract-cli's flow GVCF command, followed by `gatk GenotypeGVCFs -R -V -O --tmp-dir`.
- [ ] **Step 3: Commit** `feat(hc): HaplotypeCaller --flow-mode ADVANCED -ERC GVCF writes GATK's gVCF`.

### Task 6: GenotypeGVCFs on flow gVCFs; the note through GenotypeGVCFs

**Files:**
- Modify:
  - `crates/rgatk-hc/tests/common/ggvcfcases.rs` (derive `flow.<case>` as the oracle script does);
  - `tests/fixtures/ggvcf/cases.tsv` (row `flow_p1_note`);
  - `crates/rgatk-hc/src/ggvcf/*` only if a goldens difference needs it.
- Create: `tests/fixtures/ggvcf/flow_p1_note.g.vcf`, `tests/golden/ggvcf/flow_p1_note.{exit,vcf}`.

**Interfaces:**
- Consumes: Task 1's `flow.*` goldens; Task 5's run.
- Produces:
  - `ggvcf_cases()` includes the `flow.*` cases.
  - `flow_p1_note.g.vcf` is rgatk's output of `flow_weak.g.p1`, without `##GATKCommandLine`, so GATK's GenotypeGVCFs is the truth for the GenotypeGVCFs step at ploidy 1 with filtering.

- [ ] **Step 1: Oracle.** Write `flow_p1_note.g.vcf` with `target/release/rgatk HaplotypeCaller` (the row's arguments, plain `.g.vcf` output), then drop its `##GATKCommandLine` line with `grep -v`, as the goldens do. Run `scripts/oracle/make-ggvcf-cases.sh flow_p1_note` in the background. Expected: exit 0.
- [ ] **Step 2: Failing tests** in `ggvcf_golden.rs`:
  - the existing `ggvcf_matches_gatk_goldens` now covers `flow.*` and `flow_p1_note` at its thread counts;
  - `flow_note_survives_genotype_gvcfs`: GATK's `flow_p1_note.vcf` and rgatk's output each hold the note exactly once, verbatim;
  - `flow_info_keys_pass_as_gatk_passes_them`: across the `flow.*` goldens, the presence of `ASSEMBLED_HAPS`, `FILTERED_HAPS`, `SUSP…` and `XC` in GATK's output equals rgatk's, and at least one golden record has each key that GATK keeps.

  Run `cargo test -p rgatk-hc --test ggvcf_golden`. Expected: the new rows FAIL if the merge differs from GATK's (Review Focus 5), and PASS otherwise.
- [ ] **Step 3: Fix until they pass,** in `ggvcf/merge.rs` or `ggvcf/header.rs` only, with a port citation. The normal `ggvcf` goldens are unchanged.
- [ ] **Step 4: Commit** `test(ggvcf): GenotypeGVCFs on flow-mode gVCFs and the ploidy-1 note`.

### Task 7: Mac real-data gates

**Files:** `docs/superpowers/results/2026-12-hc-flow-gvcf.md`.

**Interfaces:**
- Consumes: Task 5; Task 1's GATK outputs.

- [ ] **Step 1: HaplotypeCaller gates.** Run `SKIP_GATK=1 RGATK_HC_STATS=1 scripts/gate/hc-flow.sh` (the default cases: three VCF, five GVCF; threads 1 and 10) in the background. Expected: `ALL GATES PASS`, and every thread count `cmp`-identical.
  - Each difference is triaged to its cause. It is accepted only inside a region named by a pruner tie cut-off line, and then listed for the user.
- [ ] **Step 2: GenotypeGVCFs gates.** Run `SKIP_GATK=1 scripts/gate/ggvcf.sh flow.ug10mb.gvcf flow.ug10mb.gvcf.default flow.ug10mb.cram.gvcf flow.ug10mb.cram.gvcf.default flow.ploidy1-nofilter.gvcf` in the background. Expected: `ALL GATES PASS`. Since rgatk's gVCF records equal GATK's (Step 1), rgatk HC → rgatk GenotypeGVCFs equals GATK HC → GATK GenotypeGVCFs.
- [ ] **Step 3: Nothing else moved.** Run in the background:
  - `scripts/gate/hc-gate-all.sh myh.chr20 myh.xnonpar myh.xpar ug10mb ug.chr20`;
  - `scripts/gate/hc-gvcf-gate-all.sh myh.chr20 myh.xnonpar myh.mt ug10mb ug10mb.default`;
  - `SKIP_GATK=1 scripts/gate/ggvcf.sh myh.mt myh.xnonpar myh.chr20 ug10mb ug10mb.default`.

  Expected: `ALL GATES PASS` for each.
- [ ] **Step 4: Idle-machine timings.** Run with no other JVM or build. Record GATK's wall time and peak footprint (`gatk.log`) against rgatk's at 1 and 10 threads, for `ug10mb.gvcf` and `ug10mb.gvcf.default`. A 10-thread run slower than GATK ÷ 5 gets a `samply` profile. Tuning is a follow-up (`FlowOrderReadGroups` is already built once per run, Task 3 Step 3).
- [ ] **Step 5: Commit** `test(hc): flow-mode GVCF gates on ug10mb (BAM, CRAM, both band sets) and GenotypeGVCFs`. The results doc gets, as aggregates: the PASS lines, record/block/SUSP/`XC=1`/`FILTERED_HAPS>0` counts, tie cut-off regions and timings.

### Task 8: Ploidy 1 in GVCF mode: note, indirect checks, GenotypeGVCFs

**Files:**
- Modify:
  - `scripts/gate/hc-flow-ploidy1.sh` (`MODE=gvcf`; VCF remains the default);
  - `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs` (`-ERC GVCF` and `-GQB` with `-O`);
  - `crates/rgatk-hc/tests/flow_ploidy1.rs`;
  - the results doc.

**Interfaces:**
- Consumes: Task 5; 3c-1b's `FilterDigest` and `haploid_record_checks`.
- Produces:
  - `rgatk-hc-regions -O x.g.vcf -ERC GVCF [-GQB n]…` sets `HcRunConfig::gvcf`, and `--flow-filter-digest-out` works there. The digest is computed in the observer, which `run_gvcf` already takes.
  - **`flow_ploidy1.rs`: `haploid_gvcf_record_checks(gvcf: &str, p2_gvcf: &str, p1_digest: &str, p2_digest: &str) -> Vec<String>`** (empty means pass).
    - **Variant records:**
      - ALT ends with `<NON_REF>`;
      - GT is one allele, PL has one entry per allele, `PL[GT] == 0`, and GQ is `min(99, smallest other PL)`;
      - POS is an event start of its region's p1 digest;
      - in digest-equal regions, `ASSEMBLED_HAPS`, `FILTERED_HAPS` and SUSP equal the p2 gVCF's at shared positions.
    - **Blocks:** GT `0`, two PLs with `PL[0] == 0`, `MIN_DP <= DP`, and GQ inside the block's `##GVCFBlock` band.
  - **`hc-flow-ploidy1.sh` with `MODE=gvcf`**, `OUTDIR` `data/hc/flow/ploidy1.gvcf`, wgse bands:
    1. rgatk at ploidy 1 with threads 1, 2, 3, 8 and 10: records `cmp`-identical, one note, one warning per log;
    2. `rgatk-hc-regions` digests at ploidy 1 and 2. The p1 records equal step 1's; the p2 record md5 equals `ug10mb.gvcf`'s pin;
    3. **the join.** GVCF mode draws only for the downsampler, so the read sets match at both ploidies. The share compared must be 100.00%, and anything less is triaged before PASS;
    4. `cargo test --release -p rgatk-hc --test flow_ploidy1 -- --ignored`, with `FLOW_P1_GVCF`, `FLOW_P2_GVCF`, `FLOW_P1_GVCF_DIGEST` and `FLOW_P2_GVCF_DIGEST` set;
    5. `scripts/gate/ggvcf.sh flow.ploidy1.gvcf` (a GATK GenotypeGVCFs run on rgatk's t1 gVCF is allowed here): `GATE PASS`, and the note once in both outputs;
    6. reported, not gated: the share of p2 hom-alt sites that are alt at p1, and the variant records of `ploidy1-nofilter.gvcf` missing from the p1 gVCF's slice.

- [ ] **Step 1: Failing tests** in `flow_ploidy1.rs`:
  - `flow_ploidy1_gvcf_runs_with_note`: `flow_basic.g.p1` and `flow_weak.g.p1` at 1, 2, 3 and 8 threads give identical bytes, exactly one note before `##source`, and `haploid_gvcf_record_checks` passing against the `.g` goldens with 100% of regions compared;
  - `no_gvcf_note_otherwise`: `flow_basic.g`, `flow_basic.g.p1nf` and normal-mode GVCF p1 runs have no note;
  - `haploid_gvcf_checks_catch_broken_records` (a two-allele GT, a missing `<NON_REF>`, a block with three PLs);
  - `flow_ploidy1_gvcf_real_data_checks` (`#[ignore]`), which reads the env paths.

  Run `cargo test -p rgatk-hc --test flow_ploidy1`. Expected: FAIL.
- [ ] **Step 2: Implement until they pass.**
- [ ] **Step 3: Real data.** Run `MODE=gvcf scripts/gate/hc-flow-ploidy1.sh` in the background. Expected: `GATE PASS` with 100.00% compared. Record the reported figures.
- [ ] **Step 4: Commit** `test(hc): flow-mode GVCF at ploidy 1: note, haploid checks, GenotypeGVCFs`.

### Task 9: Linux handoff (ug.chr20 BAM and CRAM GVCF), results

**Files:** `docs/superpowers/results/2026-12-hc-flow-gvcf.md`, `README.md` (Status, Benchmarks).

- [ ] **Step 1: Ask the user** whether the Linux box is free. It is shared with another project. Do not queue anything there until they say yes.
- [ ] **Step 2: Hand off to the Linux session.** Send it these steps. It runs them on the pushed branch, with `data/ug_chr20.sorted.bam`, `data/ug_chr20.cram` and `data/hc/regions/ref38/` in place, and returns only the printed lines:
  ```
  git fetch && git checkout <branch>
  export GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic' GATK_XMX=16g
  scripts/oracle/jmath-math-check.sh                                    # expect: JMATH MATH == STRICTMATH
  GATK_ONLY=1 scripts/gate/hc-flow.sh ug.chr20.spot.gvcf                 # background; md5 must equal the Mac pin
  GATK_ONLY=1 scripts/gate/hc-flow.sh ug.chr20.gvcf ug.chr20.cram.gvcf   # background, one JVM at a time
  SKIP_GATK=1 RGATK_HC_STATS=1 THREADS='1 32' scripts/gate/hc-flow.sh ug.chr20.gvcf ug.chr20.cram.gvcf
  GATK_ONLY=1 scripts/gate/ggvcf.sh flow.ug.chr20.gvcf flow.ug.chr20.cram.gvcf
  SKIP_GATK=1 scripts/gate/ggvcf.sh flow.ug.chr20.gvcf flow.ug.chr20.cram.gvcf
  ```
  Expected:
  - the jmath line;
  - the spot md5 equal to the Mac pin (a mismatch stops the step: that JVM is not truth);
  - `ALL GATES PASS` from both gates, with 1 and 32 threads `cmp`-identical;
  - no tree-bin or "Nondeterministic" error;
  - the tie cut-off counts and timings.

  Pin the two ug.chr20 GVCF md5s in `hc-flow.sh`.
- [ ] **Step 3: Results.** The doc gets, as aggregates:
  - the design's 3c-2 gate-table row with its PASS lines (Mac and Linux);
  - the ploidy-1 figures;
  - every accepted pruner divergence;
  - timings and memory against GATK.

  The README gets Status and Benchmarks. Commit `docs(hc): flow-mode GVCF results (Mac and Linux gates)`.
