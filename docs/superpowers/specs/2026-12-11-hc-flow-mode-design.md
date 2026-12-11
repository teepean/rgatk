# HaplotypeCaller `--flow-mode ADVANCED` — design

Date: 2026-12-11. Phase 3c of `2026-12-04-rust-gatk-port-design.md`. It builds on normal-mode
HaplotypeCaller (Phase 3a), `-ERC GVCF` (plan 6, `2026-12-10-hc-gvcf-design.md`) and the
performance work. Main is at 7fcc63c. This is a draft for the project lead's review.

## Intent and why

wgsextract-cli adds `--flow-mode ADVANCED` to HaplotypeCaller for Ultima input that carries flow
tags, and its `--scatter` path accepts only such input. For Ultima data, HaplotypeCaller is the last
step that still needs Java. The output must equal GATK 4.6.2.0's and, as for the other modes, be
faster and multithreaded.

GATK's behaviour, with file:line citations, is in `docs/superpowers/research/2026-12-11-flow-mode/`:
- `flow-mode.md` (§0.n below);
- `1-reads-frontend.md` (R1);
- `2-assembly.md` (R2);
- `3-likelihood-genotyping.md` (R3);
- `4-gvcf-flow.md` (R4).

This design says what to build. The recon says how GATK behaves.

## Decided by the user

1. **Ploidy 1.** GATK crashes with `--flow-mode ADVANCED --sample-ploidy 1`, exit 3:
   `AlleleFilteringHC` reads `pls[2]` from a two-entry haploid PL array (§0.4). wgsextract-cli runs
   chrM, and a male's X/Y outside the PARs, at ploidy 1. The user chose "use your fix with the
   header note":
   - rgatk runs only the allele-filtering step as if the ploidy were 2;
   - everything else runs at ploidy 1;
   - the header gets a note saying these calls are rgatk's own and have no GATK equivalent.

   This is the first deliberate exception to "equal to GATK". It applies only where GATK has no
   answer. Verification is under "Ploidy 1".
2. **Truth** is GATK 4.6.2.0 on macOS arm64. Linux GATK run with
   `-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic` was byte-identical to the Mac on ug10mb
   (§0.3). So it may produce the large flow-mode oracle runs. Small goldens stay on the Mac.
3. **The standing goals** (memory `rgatk-goals`):
   - output equal to GATK's at every thread count;
   - pure Rust, GATK-compatible flags, GPL-3.0-or-later;
   - no OpenJDK or jgrapht source read;
   - code reaches `main` only through a PR with CI green on macOS, ubuntu and windows.
4. **Private data.** The user's MyHeritage CRAM stays local, and committed docs hold aggregate
   numbers only. The flow-mode corpus is the Ultima test data.

## What wgsextract-cli passes (commit 709de61; §0.1)

```
gatk HaplotypeCaller -R ref.fa -I in.{bam,cram} -O out[.g].vcf.gz --flow-mode ADVANCED
     --sample-ploidy {1,2} [-L file] [-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60]
```

- **Flow-aware** means a read group has `PL:ULTIMA` and an `FO`, and the first 200 reads carry
  `tp:B:`.
- **Nothing else is flow-specific.** There are no flow arguments and no `-A`/`-AX`.
- **`--scatter`** runs one ordinary process per interval shard. It refuses GVCF and sex/PAR ploidy
  partitions. rgatk matches a scatter run if it matches a single run on the shard's `-L`.

## Goals

1. **Flag.** `rgatk HaplotypeCaller`, and `gatk HaplotypeCaller` through the symlink, accepts
   `--flow-mode ADVANCED` in exact case, as Barclay's `Enum.valueOf` requires. The mode's values
   apply with GATK's precedence (part 1).
2. **VCF output, plan 3c-1.** At ploidy 2, every record and every header line except
   `##GATKCommandLine` equals Mac GATK's, with or without `-L`, for BAM and CRAM input.
   - The ug10mb target is on disk: `data/hc/flow/ug10mb/gatk.vcf.gz`.
   - It has 18,081 records, with record md5 `e894f2d1ace52f2df999121e1afbf170`, re-checked today.
3. **Ploidy 1.**
   - With allele filtering, the output is produced and passes the checks under "Ploidy 1".
   - With `--flow-filter-alleles false` given explicitly, GATK completes. This was checked on the
     Mac on 2026-12-11: ug10mb `chr20:5,000,000-5,500,000`, exit 0, 200 haploid records, 18 s.
     There rgatk must equal GATK.
4. **GVCF output, plan 3c-2.** As goal 2, for `-ERC GVCF` with wgsextract-cli's bands and with the
   default bands.
5. **Threads.** Records, and rgatk's own `.gz`/`.tbi` bytes, are identical at every
   `--RGATK_THREADS`.
6. **Errors.** Bad flow input fails where GATK fails, with GATK's message (R1 §1.4). The cases:
   - no `tp`;
   - a non-flow `PL`;
   - `ULTIMA` without `FO`;
   - `FO` shorter than 4;
   - `tp` stored as `B:C`;
   - a malformed `t0`;
   - an RG missing from the header.

   Reads without `tp` are never filtered out, and nothing falls back to PairHMM.

## Non-goals

- `--flow-mode STANDARD` and LS454 data. Both are refused.
- The flow read filters, `StandardFlowBasedAnnotation`, `--flow-use-t0-tag`, the matrix switches
  and `FlowBasedHMM`. Like every flow option the mode does not set, they are accepted only at their
  defaults.
- DRAGEN mode, multi-sample input, `-ERC BP_RESOLUTION`, `--dont-genotype`.
- Known gap, shared by normal and flow mode: `assembleReads` passes `trackHardclippedReads` true, and
  rgatk does not port the second list it feeds (`hardClipLowQualEnds(hardClipSoftClippedBases(originalRead))`).

## Anti-goals

- **Unexplained differences.** No record or header difference against Mac GATK at ploidy 2 that
  the user has not understood and accepted. The only documented divergence is the pruner case
  under "Determinism".
- **Thread dependence.** No output that depends on the thread count.
- **"Correcting" GATK** (R3 §9, R1 §1.8). None of these:
  - reversing `tp` for reverse-strand reads;
  - honouring the read group's `tp:reference`;
  - filtering non-flow reads;
  - the plain score in place of the 1-ulp `Precision.equals` fast path;
  - fixing FRD's `0/0` NaN;
  - skipping the second spread of a boundary column.
- **Reordered arithmetic.** No vectorised or pairwise reductions, and no `mul_add`, in the flow
  score, the matrix sums or the FRD sums.
- **Ploidy-1 behaviour beyond the allele-filter rule.** Anything else without an oracle at ploidy
  1 goes back to the user.

## Approaches considered

- **Mode as resolved switches on the existing pipeline. Chosen.**
  - The CLI resolves the 15 mode values into a `FlowConfig` in `HcRunConfig`.
  - Each stage branches on the value it consumes. GATK itself never reads `flowMode` past the mode
    table (R1 §1.1).
  - New components sit behind those switches. Normal mode stays byte-identical.
- *A separate flow `call_region` pipeline.* Rejected. It would duplicate the region outcomes,
  realignment, annotations, the GVCF reference model and the ordered stage, and the copies would
  drift.
- *PairHMM for flow reads.* Rejected. GATK builds no PairHMM in this mode (R3 §1).

## Design

### Parts, mapped to the recon

1. **CLI and precedence** (R1 §1.1, D1–D4).
   - `--flow-mode` takes `NONE` or `ADVANCED`.
   - GATK applies a mode value only to an option that was not given. "Given" is per definition and
     covers any alias, so an explicit value equal to the default still blocks the mode.
   - Today `reject_non_defaults` drops default-valued options (`cli_compat.rs:329-364`), which
     loses that fact. The fix:
     - it records an `OptionsGiven` set of canonical long names before dropping anything,
       generalising `ListsGiven`;
     - `hc_cmd.rs` resolves each of the 15 values as `given ? user value : ADVANCED value`.
   - **The ten visible mode options**, under flow mode, accept the ADVANCED value or GATK's
     default, with GATK's effect (see "Calls I made"). Any other value is refused, as today.
   - **The five hidden options** are not in `--help`, so they are added to the table by hand, with
     citations: `dynamic-read-disqualification-threshold`, `flow-assembly-collapse-hmer-size`,
     `override-fragment-softclip-check`, `flow-likelihood-parallel-threads` and
     `flow-likelihood-optimized-comp`.
     - With flow mode, each is accepted only at exactly its ADVANCED value. The effective value is
       then the same whether it was given or not.
     - Without flow mode, each is accepted at its default only.
   - `##GATKCommandLine` stays argv as given (D4).
2. **Front end** (R1 §1.2–1.5, D5–D17).
   - The MQ read filter becomes a parameter, 1 under the mode.
   - `mbq` reaches `is_active`: the reader-step-2 chunk job carries it in place of the constant 10.
   - `finalize_region`:
     - reverts every soft clip;
     - sets `os`/`oe` to the pre-revert aligned start and end on every read it reverts;
     - clips tails at quality −1.
   - `HcRead` stores `tp`, `t0`, `kr`, `ti`, `kh`, `kf` and `kd`. Every hard clip slices them,
     with GATK's guards: the RG has `FO`, and the tag length equals the pre-clip length. Arrays are
     re-stored as signed.
   - A shared RG helper parses:
     - `PL`, as a case-insensitive substring match in enum order;
     - `FO`, using its first 4 characters;
     - `mc`, defaulting to 12.
   - Lazy errors are raised at GATK's trigger points. In a threaded run the first in genomic order
     wins.
3. **Assembly** (R2 §2.1–2.2).
   - The base gate is `qual >= 0`.
   - The prune factor is 0 in dangling-end recovery.
   - `AdaptiveChainPruner` is ported in full: chain log odds from `getMultiplicity()`, the
     classification maps, seeds, growth to 100 variants, and the `Double.compare` queue order. Its
     `logLikelihoodRatio` needs:
     - `errorProbToQual`, where `+Inf` saturates to qual 93;
     - the `qualToErrorProb` and `qualToLogProb` tables;
     - `fastBernoulliEntropy`.

     It reuses `find_all_chains`, `JavaPriorityQueue`, `stream_max_by` and `BASES_COMPARATOR`.
4. **Collapse and uncollapse** (R2 §2.3).
   - The threshold is `max(mc)` over the header RGs. The engine exists iff `needsCollapsing` holds
     on the padded-span reference.
   - After the likelihoods, every non-ref haplotype is uncollapsed by `uncollapseByRef` in both
     directions (ties go forward) and re-cigared with the raw INDEL-overhang SW.
   - Then `identicalBySequence` groups them, with the ref group moving to the end, followed by
     `changeAlleles` and a max-`marginalize`.
   - `Haplotype` gains a uniqueness value, a collapsed flag and event attributes.
5. **The flow likelihood engine** (R3 §3–4, §5.1), in a new `flow/` module:
   - the key codec;
   - `FlowBasedRead`: the fill with its replace-at-0.001 rule, `clipProbs`, the spreads,
     `applyClipping` with `shiftColumnUp` filling 0, and validity;
   - `FlowBasedHaplotype`, `trimToHaplotype`, `haplotypeReadMatching`;
   - `optimizedFlowLikelihoodScore`, with the `& 0xff` mask;
   - normalisation at −4.5;
   - the static and dynamic disqualification thresholds, taking the lower, with NaN going to
     static.

   The flow order and `maxClass` come from the first evidence read. Cells are pure, so the fill
   splits across `run_chunks` and the heavy-region helpers.
6. **Allele filtering** (R2 §2.4).
   - `OccurrenceMatrix`, then the distance and same-up-to-hmer pairs (`insertAllele`;
     `equalUpToHmerChange`, whose boxed `Integer` makes equal hmer lengths of 128 or more compare
     unequal).
   - Connected sets, by a clean-room union-find.
   - `InverseAllele`, RPL, `WrtAll` SOR, `identifyBadAlleles`, the removal loop and
     `suspiciousLocations`.
   - `removeAllelesToSubset`, which returns the haplotypes in Java `HashMap` order.
   - **The ploidy rule:** the RPL step always uses a diploid ploidy model. At ploidy 2 this is
     GATK's path unchanged.
7. **Genotyping** (R3 §5.2–5.8).
   - The MQ threshold for genotyping is 1.
   - With FRD, reads are kept by the soft-unclipped overlap predicate.
   - `DRAGENGenotypesModel`:
     - read containers, including the disqualified reads;
     - two stable feather-end sorts, concatenated forward then reverse;
     - the baseline, then `max(GL, FRD)`.
   - The FRD likelihoods use `phredMQ`, the critical values, three strand models and Java
     `min`/`max`.
   - FRD is the first consumer of the shared filtered-evidence list, which is already ported.
8. **Annotations and header** (R3 §6).
   - `ASSEMBLED_HAPS` and `FILTERED_HAPS` go on every call.
   - `SUSP_NOISY_ADJACENT_TP_VARIANT` goes on each call at a suspicious location.
   - `XC=1` comes from the first haplotype in list order that carries the event. It merges by
     `simpleMerge`'s consistent-attribute rule and is copied before `reverseTrimAlleles`.
   - The four INFO lines are taken verbatim from the Mac oracle, where SUSP has `Number=0`. They
     follow the effective options:
     - `XC` whenever the collapse size is −1 or above 0;
     - SUSP and the two haplotype counts only with allele filtering.
9. **GVCF** (R4, plan 3c-2).
   - The reference model is built with `flowBasedModel` and `useSoftClippedBases = false`:
     - deletion quality comes from the next read base;
     - deletions with quality ≤ 6 are skipped;
     - the `[os, oe]` skip applies in every section.
   - `os`/`oe` survive clipping, flank trims, realignment and the SW-failure path.
   - FRD treats `<NON_REF>` as a full allele.
   - Alleles removed by filtering become block positions, with the `containsCalls` fallback.
   - The model's quality threshold stays 6.

### Ploidy 1

- **Rule.** It applies when the effective `flow-filter-alleles` is true at `--sample-ploidy 1`.
  - `getAlleleLikelihoodVsInverse` genotypes `[notAllele, allele]` at ploidy 2 and returns
    `min(pl[1]-pl[0], pl[2]-pl[0])`.
  - Everything else runs at ploidy 1: activity (already `max(2, ploidy)`), FRD (every genotype
    homozygous), genotyping, annotations and the GVCF reference model.
- **Note.** One header line, placed by rgatk's usual header sort, with the same text logged once
  as a warning:

  ```
  ##rgatkNote=<ID=FlowModePloidy1,Description="--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.">
  ```

  - It is absent at ploidy 2 and with `--flow-filter-alleles false`.
  - In GVCF mode it survives into GenotypeGVCFs' output, which keeps input header lines verbatim.
- **Verification with no oracle.** A chain of checks, each against something that has an answer:
  1. Every other part of flow mode is checked against GATK at ploidy 2 (goal 2).
  2. Normal-mode haploid calling is already checked against GATK: the X non-PAR VCF gate, and the
     MT and X non-PAR GVCF gates.
  3. **Haploid flow genotyping against GATK.** `--sample-ploidy 1 --flow-filter-alleles false`
     must equal GATK on ug10mb and on synthetic goldens. That covers FRD at ploidy 1, the flow read
     set and haploid annotations. GATK completes this run, as noted under goal 3.
  4. **Filter equivalence.** The filter's input, the uncollapsed likelihood matrix, does not depend
     on ploidy.
     - A test-only digest per region (surviving haplotypes in order, suspicious locations, the
       filtered count) is compared between rgatk's ploidy-1 and ploidy-2 runs.
     - Only regions whose finalized read set is identical are compared. In VCF mode the QD draws
       share the downsampler's generator, so the read sets can diverge after the first differing
       call. The share compared is reported.
  5. **Consistency of the haploid output:**
     - GT has one allele, and PL has n entries;
     - GQ and QUAL follow from the PLs, and AC/AN agree;
     - every ALT comes from a surviving haplotype;
     - `ASSEMBLED_HAPS`, `FILTERED_HAPS` and SUSP equal the ploidy-2 run's at shared sites in
       digest-equal regions.
  6. **Thread invariance** at 1, 2, 3, 8 and 10 threads.
  7. **Reported, not gated:**
     - concordance with the ploidy-2 run (a ploidy-2 hom-alt should be an alt at ploidy 1);
     - the sites that filtering removes, compared with check 3's output.

### Determinism

- **The haplotype list after allele filtering is in Java `HashMap` order.**
  `removeAllelesToSubset` builds a `new HashMap` from the `eventualAlleles` `HashSet`.
  - `JavaHashOrder` emulates both: keys are `Arrays.hashCode` of the signed bases, the default
    capacity is 16, and growth is at 0.75.
  - `activeHaplotypes` is sized with `tableSizeFor(max(n/0.75f+1, 16))` (R2 §2.4.4).
  - The order drives event attribution (`XC`, the `HC#` source), the ALT order, the per-locus VC
    order and realignment tie-breaks.
  - `JavaHashOrder` signals a treeified bin as `Err(TreeBin)`. The builder counts it on ug.chr20:
    - if it is never hit, rgatk stops with an internal error naming the region;
    - if it is hit, treeified order is pinned by black-box jsh fixtures, never from OpenJDK
      source.
- **The flow likelihood fill is order-independent.** Each cell is written once by a pure function,
  with no reduction (R3 §4). GATK's 2-thread pool does not shape the output, so rgatk may split it
  any way.
- **`AdaptiveChainPruner` beyond 100 variants is GATK nondeterminism** (R2 §2.6.2): the multimap is
  keyed by the vertex identity hash. This is a documented divergence, never a test target.
  - rgatk uses vertex creation order, so its own output is fixed.
  - rgatk counts the regions where the cut-off is reached with tied chains queued. A gate
    difference counts as this divergence only inside such a region.
  - The Mac and Linux JVMs agreed on ug10mb, which suggests the case does not change that output.
- **Random generator.** No new consumer. MQ 1 means more downsampler draws, and the VCF-mode
  barrier is unchanged.
- **Other ordered points:**
  - the FRD stable sorts, which set the summation order;
  - `identicalBySequence`'s `LinkedHashMap`;
  - `Event` dedup in haplotype-list order;
  - the stable coordinate sort after the revert.

### New `jmath` and `rgatk-java` functions

- **`jmath::expm1`.** It is written from netlib fdlibm 5.3 `s_expm1.c`, with the Sun notice kept in
  the file and in NOTICE. This is the same method as the existing `log1p` and `exp`. It never comes
  from OpenJDK.
  - The fixtures add `StrictMath.expm1` specials and digests.
  - A `Math.expm1 == StrictMath.expm1` digest runs on the Mac JVM and on flagged Linux.
  - There are exact rows for `q · (−ln 10 / 10)`, q = 1..3: the `expm1` branch of `log1mexp`.
- **Also new:**
  - `log1mexp`;
  - `error_prob_to_qual` and `bound_qual`, with a fixture for `round(+Inf)` to 93;
  - a public `Precision::equals` at 1 ulp, from the private `precision_equals_ulps`;
  - the 94-entry `qualToErrorProb` and `qualToLogProb` tables, checked bit for bit against a jsh
    dump.

### Memory and speed

- **GATK's numbers on ug10mb.**
  - Mac: 328 s wall, 160 s of it in Java Smith-Waterman (the oracle log). Uncollapse adds INDEL SW
    calls, and rgatk's SIMD SW already covers that cost.
  - Linux with the flag: 188 s, with a peak RSS of about 1.7 GiB.
- **The flow matrix memory.** A read's flow matrix is `(mc+1) × flows` doubles, about 80 KB for an
  Ultima read, so a deep region holds tens to hundreds of MB.
  - Matrices are built per region on the worker and dropped after the fill.
  - They count against the memory window's budget.
  - A sparse layout with an implicit 0.001 is allowed if the doubles are the same.
- **Goals** (a call, below):
  - ug10mb on the Mac at 10 threads at least 5× faster than GATK, about 65 s or less;
  - at 1 thread no slower than GATK;
  - peak RSS no larger than GATK's;
  - ug.chr20 at 32 threads on Linux reported.

## Verification

- **Component oracles:** `scripts/oracle/hc-flow-fixtures.jsh`, on the existing jsh pattern. They
  cover:
  - the key codec;
  - `FlowBasedRead` matrices for `mc` 12 and 20, with clipping and spreads;
  - scores and disqualification thresholds;
  - LLR, the qual tables, and the pruner on built graphs;
  - uncollapse;
  - allele filtering with its output order;
  - FRD on given matrices;
  - `equalUpToHmerChange`.
- **Synthetic end-to-end goldens** in `tests/golden/hc/flow/`: hand-built SAM/FASTA with valid
  Ultima tags, run through the Mac oracle. They cover:
  - reverse-strand reads;
  - hard clips at region edges, for tag slicing;
  - no `mc`, and `mc:20`;
  - a reference run of 21 or more bases, which triggers collapse;
  - MQ 1–19 and low-quality tails;
  - an adjacent weak allele, giving SUSP and `FILTERED_HAPS`;
  - each error case of goal 6;
  - each accepted default-valued override;
  - ploidy 1 with `--flow-filter-alleles false`;
  - for plan 3c-2, R4 §4.8 T1–T16.

  All of them run at 1, 2, 3 and 8 threads.
- **Real-data gate:** `scripts/gate/hc-flow.sh`, on the `hc-vcf.sh` model. It compares records
  and header, except `##GATKCommandLine`, at 1 and 10 threads, and the thread counts must be
  `cmp`-identical.

  | Case | Truth |
  |---|---|
  | ug10mb BAM, ploidy 2 | Mac, on disk |
  | ug10mb as CRAM, ploidy 2 (the `B:c` round trip, D12) | Mac |
  | ug.chr20 BAM and `data/ug_chr20.cram`, ploidy 2 | Linux with the flag, after one Mac spot check |
  | ug10mb, ploidy 1, `--flow-filter-alleles false` | Mac |
  | ug10mb, ploidy 1 | none: the "Ploidy 1" checks |
  | 3c-2: ug10mb `-ERC GVCF`, wgsextract bands and default bands | Mac |

  - The ug10mb oracle exercises the new code well: 3,331 records carry SUSP, 307 carry `XC=1`, and
    10,210 have `FILTERED_HAPS > 0`.
  - `scripts/oracle/gatk` gains a `GATK_JAVA_OPTS` hook for the Linux flags. A Linux flow run
    without them is not truth.
  - Each Linux oracle run starts by re-running `jmath_math_digests` on that JVM.
- **No regression:** every normal-mode VCF and GVCF gate and golden stays byte-identical.
- **Timings,** idle machine: Mac ug10mb at 1 and 10 threads, and Linux ug.chr20 at 32 threads,
  against GATK.

## Calls I made (correct me if wrong)

- **Hidden mode arguments** (the lead's recommendation). With flow mode, each is accepted only at
  its ADVANCED value. Without it, each is accepted only at its default. `flow-likelihood-parallel-threads`
  could safely take any value, since it does not affect output, but it follows the same rule.
- **Visible mode options.** A given default value is honoured under flow mode with GATK's effect,
  for example `--min-base-quality-score 10` or `--apply-frd false`. Each is a switch between two
  paths rgatk has anyway, with one golden each.
  - `--flow-filter-alleles false` has to work, because it is the haploid oracle path.
  - `--likelihood-calculation-engine PairHMM` is refused under flow mode. It would send PairHMM
    likelihoods through uncollapse and allele filtering, which nobody runs.
- **Scope** (the lead's recommendation): VCF first (3c-1), then GVCF (3c-2) under this design.
  `--scatter` needs flow mode and never uses GVCF.
- **The `AdaptiveChainPruner` identity-hash case** is a documented divergence, never a test target
  (the lead's recommendation).
- **The note's key** is `##rgatkNote`, together with a logged warning. The name can change.
- **Legacy `kr`/`ti` reads are ported, not refused** (user, 2026-12-11: older Ultima reads should
  work).
  - GATK accepts them: `FlowBasedRead` falls back to `kr`/`ti` (with `kh`/`kf`/`kd`) when `tp` is
    absent (R1, `FlowBasedRead.java:214-223, 999-1100`).
  - The `kr` path is the only place GATK flips the matrix and key for reverse-strand reads
    (`:455-460`).
  - rgatk ports that path. Synthetic goldens with `kr`/`ti`-only reads are run through the GATK
    oracle, and those reads give the same result there.
  - It goes into plan 3c-1 as a late, separable task, after the `tp` path passes its gates.
- **The speed target** is at least 5× faster than GATK at 10 threads on ug10mb.

## Left to the builder

- **Module layout.** Suggested: `flow/`, `graph/adaptive_pruner.rs`, `allele_filter.rs`,
  `uncollapse.rs` and `genotyping/frd.rs`.
- **The flow matrix layout** (dense or sparse), and how the fill splits across helpers.
- **How `OptionsGiven` replaces `ListsGiven`.**
- **The TreeBin decision,** after counting it on ug.chr20.
- **Suggested order** (§0.7, adjusted):
  1. Plumbing, precedence and the front end. Gate: `rgatk-hc-regions` against GATK
     `--assembly-region-out` in flow mode.
  2. `expm1` and the qual tables.
  3. The flow likelihood engine.
  4. The adaptive pruner.
  5. Uncollapse and allele filtering, with the HashMap order.
  6. FRD, the annotations and the header. Gate: ug10mb against `e894f2d1…`.
  7. The ploidy-1 rule and its checks.
  8. Plan 3c-2, GVCF.

## Answers to the builder check (my calls)

- **Plans.** One design, two plans: 3c-1 is VCF and 3c-2 is GVCF.
  - 3c-1 already stores the `os`/`oe` tags and the flow fields on `HcRead`, and keeps the reference
    model's flow branches out. 3c-2 then adds only the GVCF parts, with no VCF rework.
  - Each plan is its own PR.
- **Speed and memory are reported, not gated.**
  - The 5x target and "no larger than GATK's footprint" are aims.
  - A miss is reported with its profile, and tuning becomes a follow-up. Merging needs exact
    records, CI green and the gates.
  - The Mac baseline: GATK flow mode on ug10mb took 328 s wall, with a 1.2 GiB peak RSS.
- **Oracle generation is part of the plans.**
  - Every Mac oracle artefact is a plan task: synthetic goldens, jsh fixtures, the ug10mb CRAM copy
    and the ploidy-1 outputs.
  - The Linux flagged runs (ug.chr20 BAM/CRAM truth, then the GVCF truth) are handoff tasks for the
    Linux session, with the command lines and the expected checks written out.
  - Already on disk: `data/hc/flow/ug10mb/` (ploidy 2) and `data/hc/flow/ploidy1-nofilter/`
    (ploidy 1 with `--flow-filter-alleles false`, 500 kb).
- **Gates are byte for byte.**
  - Any record difference is triaged to its cause. A difference is accepted only if it is shown to
    be the pruner's identity-hash cut-off: more than 100 variants and tied chains queued.
  - Accepted differences go to the user in the results doc.
  - Anything else blocks the step.
- **The CLI change.** The `OptionsGiven` change keeps normal mode's CLI behaviour. The existing
  HaplotypeCaller spellings oracle and `hc_cli` tests guard it, plus new flow-mode spelling rows run
  through the oracle.
- **Errors.** The message contains GATK's text, with paths normalised as in the other goldens. The
  exit code follows rgatk's convention: usage 2, runtime 1. The first error in genomic order wins,
  as in normal mode.

## Open points for the lead

1. **The haploid oracle path:** resolved. GATK completes at ploidy 1 with `--flow-filter-alleles
   false` (goal 3).
