# 1. Read input and front end under `--flow-mode ADVANCED`

Scope: everything between the input file and the finalised reads of an assembly region. That covers the mode switch itself, the read filters and transformers, the flow tags and read-group fields, `isActive`, the activity profile, region cutting and the downsampler, for one sample with VCF or `-ERC GVCF` output. Assembly, likelihoods, genotyping, annotations and reference confidence are left to the other three sections. Where this area hands data or a decision to one of them, the hand-off is noted.

Paths: `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/` (GATK 4.6.2.0), `htsjdk:` = `reference/htsjdk/src/main/java/htsjdk/`, `B/` = `reference/barclay/src/main/java/org/broadinstitute/barclay/argparser/`, `R/` = `crates/rgatk-hc/src/`, and `RC/` = `crates/rgatk/src/`.
All `R/` and `RC/` line numbers are from **`main` = aa72fa3**, read with `git show main:<path>`. The checkout used for this recon was a detached HEAD at 0d9b1d0, which is a different branch: it has no GVCF code, and `activity.rs`, `hc_options.rs` and `main.rs` differ. Line numbers taken from that working tree would be wrong for `main`.

Every claim below was checked at the cited line. The earlier recon (`2026-12-05-haplotypecaller/walker-and-determinism.md` §0-§2, `normal-mode-pairhmm.md` §0/§4, `2026-12-10-haplotypecaller-gvcf/gvcf-mode.md` §1.1/§1.4.6) holds up apart from the corrections in §1.4.

---

### 1.1 The mode table and how it is applied

**Where.** `--flow-mode` is an enum field that defaults to `NONE` (`H/tools/walkers/haplotypecaller/HaplotypeCallerArgumentCollection.java:174-176`). `isFlowBasedCallingMode()` is `flowMode != NONE` (:320-322). The enum is at :338-376. `getNameValuePairs()` (:370-375) returns the mode's own pairs **followed by** its parent's, so ADVANCED yields its 7 pairs first, then STANDARD's 8.
The only thing `flowMode` itself does is feed `ModeArgumentUtils`. Every downstream behaviour keys off the argument values the mode sets; nothing in the engine reads `flowMode` again. That was checked by grepping `isFlowBasedCallingMode|.flowMode|FlowMode.`: the only HC hits are `HaplotypeCaller.java:188,202,205`.

| # | argument (as named in the pair list) | normal default | ADVANCED value | set by | `@Hidden` | rgatk option table today | who consumes it |
|---|---|---|---|---|---|---|---|
| 1 | `adaptive-pruning` | false | true | ADV | no | `RC/hc_options.rs:237` RejectedUnlessDefault | assembly |
| 2 | `pruning-lod-threshold` | 2.302585092994046 | 3.0 | ADV | no | `:307` RUD | assembly |
| 3 | `enable-dynamic-read-disqualification-for-genotyping` | false | true | ADV | no | `:178` RUD | likelihood |
| 4 | `dynamic-read-disqualification-threshold` | 1.0 | 10 | ADV | **yes** (`H/.../LikelihoodEngineArgumentCollection.java:121-124`) | absent | likelihood |
| 5 | `apply-frd` | false | true | ADV | no | `:243` RUD | genotyping |
| 6 | `minimum-mapping-quality` (MappingQualityReadFilter plugin arg) | 20 (tool default instance) | **1** | ADV | no | `:347` RUD, plugin table `:120` | **front end** (read filter) |
| 7 | `mapping-quality-threshold-for-genotyping` | 20 (`HaplotypeCallerArgumentCollection.java:200`) | 1 | ADV | no | `:290` RUD | in-engine filter (`HaplotypeCallerEngine.java:1142`), hand-off |
| 8 | `mbq` (= `min-base-quality-score`) | 10 (`AssemblyBasedCallerArgumentCollection.java:162-163`) | **0** | STD | no | `:202` RUD | **front end** (`isActive`, tail clip) and assembly |
| 9 | `flow-filter-alleles` | false | true | STD | no | `:267` RUD | assembly/genotyping, header, annotation |
| 10 | `flow-filter-alleles-sor-threshold` | 3.0 | 3 | STD | no | `:269` RUD | allele filtering |
| 11 | `flow-assembly-collapse-hmer-size` | 0 (`AssemblyBasedCallerArgumentCollection.java:336-340`) | -1 (`DETERMINE_COLLAPSE_THRESHOLD`, `AssemblyBasedCallerUtils.java:57`) | STD | **yes** | absent | assembly (reads RG `mc`, see §1.4) |
| 12 | `override-fragment-softclip-check` | false (`AssemblyBasedCallerArgumentCollection.java:152-155`) | **true** | STD | **yes** | absent | **front end** (`finalizeRegion`) and GVCF refconf |
| 13 | `flow-likelihood-parallel-threads` | 0 | 2 | STD | **yes** (`FlowBasedAlignmentArgumentCollection.java:17-19`) | absent | likelihood (thread pool) |
| 14 | `flow-likelihood-optimized-comp` | false | true | STD | **yes** (:22-24) | absent | likelihood |
| 15 | `likelihood-calculation-engine` | PairHMM (`LikelihoodEngineArgumentCollection.java:42`) | FlowBased | STD | no | `:288` RUD | likelihood, and **`isFlowBased` for the refconf model** (§1.5) |

The table in `walker-and-determinism.md` §0 is correct in content and order. For the front end only rows 6, 8, 12 and 15 matter, and row 15 matters only through the `isFlowBased` flag.

**Application** (`H/tools/walkers/haplotypecaller/HaplotypeCaller.java:186-210`, `customCommandLineValidation`):
1. DRAGEN mode and flow mode together throw `UserException("dragen mode and flow mode can't be both specified")` (:188-190). rgatk already refuses `--dragen-mode` at any non-default value (`RC/hc_options.rs:175`), so this check can never be reached there, but the error message would differ.
2. `ModeArgumentUtils.setArgValues(parser, flowMode.getNameValuePairs(), "flow-mode")` (:202-207 → `H/cmdline/ModeArgumentUtils.java:54-67`). For each pair:
   * `hasBeenSet(parser, alias)` (:69-78) looks the definition up **by alias** (`B/CommandLineArgumentParser.java:181-183`; every alias is registered at :302-303) and returns its `hasBeenSet` flag. The flag belongs to the definition, not to the spelling, so `--min-base-quality-score 10` blocks the mode's `mbq 0`. The flag is set by any explicit value on the command line, **including a value equal to the default**.
   * If the argument is not set, `setValue` (:80-94) calls `NamedArgumentDefinition.setArgumentValues` (`B/NamedArgumentDefinition.java:276-287`). That parses the string exactly as the command line would. Enums go through `Enum.valueOf`, which is case-sensitive (`B/ArgumentDefinition.java:249-260`), so `--flow-mode advanced` is a usage error. The call writes the real field and sets `hasBeenSet = true` (:286).
   * If the argument is set, the mode logs an INFO line and skips it (:61-63).
   * An alias that does not exist throws `IllegalArgumentException("alias not found")` (:83-85). All 15 exist for HC. The enum's javadoc mentions a `/o` "optional" suffix (`HaplotypeCallerArgumentCollection.java:331-337`), but `ModeArgumentUtils` does not implement it.
   * A WARN banner then lists the overwritten arguments (:96-109). It goes to the log only.
3. `minimum-mapping-quality` is a **plugin argument**. `GATKReadFilterPluginDescriptor.createInstanceForPlugin` reuses the tool's default `MappingQualityReadFilter(20)` instance (`H/tools/walkers/haplotypecaller/HaplotypeCallerEngine.java:465`) as the argument target (`H/cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.java:154-158`). The mode's value therefore lands in that instance's `minMappingQualityScore` (`H/engine/filters/MappingQualityReadFilter.java:24-25`). The `CountingReadFilter` is built later, in `traverse()` (`H/engine/AssemblyRegionWalker.java:159`), from that same instance, so MQ ≥ 1 is what actually filters.

**`##GATKCommandLine` timing (verified).** `CommandLineProgram.parseArgs` stores `commandLine = parser.getCommandLine()` at `H/cmdline/CommandLineProgram.java:245`, before `customCommandLineValidation()` runs at :249. Barclay's `getCommandLine` (`B/CommandLineArgumentParser.java:220-245`) prints the explicitly set arguments first (here `--flow-mode ADVANCED` and the user's own arguments), then **every** other argument at its default value, hidden ones included. The header therefore shows the pre-mode values, for example `--min-base-quality-score 10`, `--minimum-mapping-quality 20`, `--override-fragment-softclip-check false` and `--likelihood-calculation-engine PairHMM`.
For rgatk this is moot today. rgatk records argv as given, without `--RGATK_THREADS` (`RC/main.rs:171-184`), and writes `Version="rgatk …"`, so its `##GATKCommandLine` is already not Barclay's string. The point only matters if that policy ever changes: the mode must be applied *after* the command-line string is captured.

**What rgatk's CLI layer does today, and what must change.**
* `--flow-mode` is `RejectedUnlessDefault` (`RC/hc_options.rs:273`), so `ADVANCED` is a usage error.
* `reject_non_defaults` **drops** default-valued `RejectedUnlessDefault` options from the argument list (`RC/cli_compat.rs:329-364`: there is no `out.extend` for them). After that, rgatk cannot tell "user wrote `--mbq 10`" from "user wrote nothing", but GATK treats the two differently under a mode. A port must record "given" per option before dropping it, as `main` already does for list options (`ListsGiven`, `RC/hc_cmd.rs:214,313`).
* Rows 4, 11, 12, 13 and 14 are `@Hidden`. They are absent from rgatk's table, which is built from `--help`, so passing them gives "is not a recognized option" (`RC/cli_compat.rs:698`). GATK accepts them. The wgsextract command passes none of them, so this is a fidelity gap only.

---

### 1.2 Read filters in flow mode

The framework filter list is **unchanged**. `HaplotypeCaller.getDefaultReadFilters()` = `HaplotypeCallerEngine.makeStandardHCReadFilters()` (`HaplotypeCaller.java:178-181`; `HaplotypeCallerEngine.java:463-476`), and nothing in the mode adds, removes or reorders filters. The list is a short-circuit AND, in this order:

1. `MappingQualityReadFilter`: **MQ ≥ 1** under ADVANCED (20 otherwise); no maximum. MQ 0 reads are still removed. Reads with MQ 1-19 now pass.
2. `MappingQualityAvailable` (MQ ≠ 255).
3. `Mapped`.
4. `NotSecondaryAlignment`. Supplementary reads pass.
5. `NotDuplicate`.
6. `PassesVendorQualityCheck`.
7. `NonZeroReferenceLengthAlignment`.
8. `GoodCigar`.
9. `WellformedReadFilter`. `HasReadGroup` only checks that the read's RG is non-null (`H/engine/filters/ReadFilterLibrary.java:76-79`). It does not check that the RG exists in the header.

**Flow filters (`H/engine/filters/flow/*`) are not on by default in ADVANCED.** They exist as static instances in `ReadFilterLibrary` (:336-339) and as plugins, and run only with `--read-filter`, which rgatk refuses (`RC/hc_options.rs:213`). For reference, so they are not mistaken for defaults:
* `ReadGroupHasFlowOrderReadFilter`: the RG exists in the header and has `FO`.
* `FlowBasedTPAttributeValidReadFilter`: for every hmer, `tp + hmerLength ∈ [0, read-filter-max-hmer=12]`. Its argument is in `RC/hc_options.rs:111,340`.
* `FlowBasedTPAttributeSymetricReadFilter`: `tp` is a palindrome within each hmer.
* `HmerQualitySymetricReadFilter`: base qualities are a palindrome within each hmer.
* `WellformedFlowBasedReadFilter`: `WellformedReadFilter` AND all four of the above.
The three hmer filters skip an edge hmer whose end is hard-clipped (`FlowBasedHmerBasedReadFilterHelper.java`).

**`override-fragment-softclip-check` is not a filter.** It is consumed in two places:
* `AssemblyBasedCallerUtils.finalizeRegion`, as `!(override || hasWellDefinedFragmentSize)` (`AssemblyBasedCallerUtils.java:141-142`). See §1.3.
* The `ReferenceConfidenceModel` constructor, as `useSoftClippedBases = !override` (`HaplotypeCallerEngine.java:312-317`; `ReferenceConfidenceModel.java:139-163`). This matters only after assembly in GVCF mode; hand-off to the GVCF section (§1.5).

**In-engine read removal** (not framework filters; hand-off to the likelihood/genotyping section): `filterNonPassingReads` uses `mappingQualityThreshold`, which becomes 1 (`HaplotypeCallerEngine.java:1136-1153`), so MQ 1-19 reads also survive to genotyping. rgatk hard-codes 20 at `R/region_assembly.rs:40,319`.

---

### 1.3 Read transformers, read conversion and clipping

* **Pre-filter transformer:** `IUPACReadTransformer(strict=true)`, unchanged (`HaplotypeCaller.java:213`, `HaplotypeCallerEngine.java:481-483`). It does not touch tags, so a base turned into `N` leaves `tp` as it was.
* **Post-filter transformer:** identity, unchanged (`HaplotypeCaller.java:222-224`).
* **No `FlowBasedRead` exists in the front end.** `GATKRead → FlowBasedRead` happens only in `FlowBasedAlignmentLikelihoodEngine.computeReadLikelihoods` (`H/tools/walkers/haplotypecaller/FlowBasedAlignmentLikelihoodEngine.java:158-172`), after assembly, on the finalised (clipped) region reads. That is the likelihood section's territory. The front end only has to deliver the reads, with their tags correctly clipped (below).
* **`finalizeRegion` in flow mode** (`AssemblyBasedCallerUtils.java:121-172`, called from `assembleReads` at :336-346 with `minTailQuality = (byte)(mbq-1)` at **:340**, and from `referenceModelForNoVariation` in GVCF mode at `HaplotypeCallerEngine.java:1081-1092`):
  1. **Soft clips are always reverted, never hard-clipped.** The condition `dontUseSoftClippedBases || !(overrideSoftclipFragmentCheck || hasWellDefinedFragmentSize)` is false whenever `override` is true. Every read therefore goes through the private `revertSoftClippedBases` (:1026-1033): `ReadClipper.revertSoftClippedBases` turns S into M and moves the start to the soft start, then the copy gets the attributes `os` = original aligned start and `oe` = original aligned end (`ReferenceConfidenceModel.java:59-60`).
     In normal mode the single-end Ultima reads take the **hard-clip** branch instead. The revert always works on a copy (`ClippingOp.java:77`), so the original read in the region (shared with the next region and LIBS) is not mutated.
     A read whose soft start would be ≤ 0 is moved to position 1 and its overhang is hard-clipped (`ClippingOp.java:133-145`). rgatk already ports that path at `R/clipping.rs:272-292`.
  2. **No low-quality tail clipping.** `minTailQuality = (byte)(0-1) = -1`. `hardClipLowQualEnds` clips tails with `qual <= -1` as a signed byte, i.e. only raw qualities 128-254 (`HaplotypeCallerEngine.java:295`; `ReadClipper.hardClipLowQualEnds`). In practice nothing is clipped. `errorCorrectReads` stays false, so the `MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION = 6` override (:161) does not apply.
  3. Adaptor clipping, clipping to the padded region, the coordinate sort and overlapping-mate correction are unchanged. The adaptor and mate steps only act on paired reads, so they are no-ops for single-end Ultima data.
  4. **Flow tags are hard-clipped along with the bases.** `ClippingOp.applyHardClipBases` calls `hardClippedRead.hardClipAttributes(copyStart, newLength, originalLength)` (`H/utils/clipping/ClippingOp.java:204-205`). `SAMRecordToGATKReadAdapter.hardClipAttributes` (`H/utils/read/SAMRecordToGATKReadAdapter.java:764-811`) does this:
     * It acts **only if the read's RG has `FO`**; with no RG or no `FO` it returns at :768-770.
     * It walks `FlowBasedRead.HARD_CLIPPED_TAGS` = `tp, kr, ti, kh, kf, kd, t0` (`FlowBasedRead.java:66-69`).
     * It slices each one that is an array or String **whose length equals the pre-clip read length**. A tag of any other length is left alone.
     * Arrays are re-set through `setAttribute(tag, byte[])`, which stores them as signed (`B:c`).
     This happens in normal mode too, but nothing reads those tags there. In flow mode it is what keeps `tp`/`t0` aligned to the clipped bases for the likelihood engine. Hard clips come from region clipping, the near-contig-start revert, and the adaptor clip on paired reads.
     **rgatk does not port this** (`R/clipping.rs:9-10` says so explicitly). `apply_hard_clip_bases` (`R/clipping.rs:229-269`) slices only bases, quals and `BI`/`BD`, and keeps every other tag unchanged through `read.clone()`.
  5. **The CIGAR ends matter downstream.** `FlowBasedRead` spreads the boundary-flow probabilities at an end whose CIGAR has **no H** (`FlowBasedRead.java:228-235`, `keep-boundary-flows` false). So the exact H elements produced by step 1 and the region clip feed the likelihood engine (hand-off). Because soft clips are now reverted rather than hard-clipped, an Ultima read typically has H only where the padded-region clip cut it.
* **`mbq 0` effects in this area:**
  * `isActive` skips only elements with qual ≤ 0 (§1.5).
  * The tail-clip value is -1 (above).
  * `PileupBasedAlleles` would use it, but pileup detection is off.
  * The assembly gate `setMinBaseQualityToUseInAssembly(0)` (`AssemblyBasedCallerArgumentCollection.java:78`) belongs to the assembly section.
* **Base qualities.** The front end never rewrites base qualities in either mode. There is no BQ-to-MQ cap in the front end, and overlapping-mate correction applies only to pairs. The PairHMM-side `modifyReadQualities` and the BQ cap are not on the flow path (likelihood section).

---

### 1.4 Flow tags and the read group

**Tags GATK reads in HC flow mode** (constants in `H/utils/read/FlowBasedRead.java:54-69`). All of them are read in the likelihood stage, not in the front end:

| tag | where | how | notes |
|---|---|---|---|
| read `tp` | `FlowBasedRead.java:301` | `getSignedByteArrayAttribute("tp")` | It must be `B:c`. A `B:C` (unsigned) array throws `SAMException("Value for tag tp is not signed")` (`htsjdk:samtools/SAMRecord.java:1408-1411,1491-1493`). It is indexed by SEQ offset, i.e. in alignment/reference orientation. |
| read `t0` | `FlowBasedRead.java:304-311` | `SAMUtils.fastqToPhred(getStringAttribute("t0"))` | It is **parsed unconditionally**: a non-String throws `SAMException`, and a character outside 33..126 throws `IllegalArgumentException` (`htsjdk:samtools/SAMUtils.java:396-406,423-428`). It is **used only with `--flow-use-t0-tag`**, which defaults to false (`H/tools/FlowBasedArgumentCollection.java:39,43-44`) and is not set by the mode. Its length is checked against `tp` only when used (:309-311). |
| read `kr`, `ti` (`kh`, `kf`, `kd`) | :214-223, :999-1100 | vestigial formats | These are used only when `tp` is absent. The `kr` path never sets REFERENCE direction, so `applyAlignment` **does** flip the matrix and key for reverse-strand reads there (:455-460). That is the only reversal in the code. |
| read `tm` | `FlowBasedReadUtils.java:97-113` | clip markers | Used by MarkDuplicates only, not HC. |
| RG `PL` | `FlowBasedReadUtils.java:60-77` | `NGSPlatform.fromReadGroupPL` | This is a case-insensitive **substring** match in enum order (`H/utils/NGSPlatform.java:18-28,83-95`). |
| RG `FO` | :69, :79 | `SAMReadGroupRecord.getFlowOrder()` | The likelihood engine uses only `FO.substring(0, flow-order-cycle-length=4)` from the **first evidence read's** RG (`FlowBasedAlignmentLikelihoodEngine.java:159-164`; `FlowBasedArgumentCollection.java:38`). For the test BAM that is `TGCA`. Characters 5-440 are never used. |
| RG `mc` | :80-81 | `Integer.parseInt(rg.getAttribute("mc"))`, default `MAX_CLASS = 12` (`FlowBasedRead.java:38`) | It becomes `maxHmer` for the flow matrix (likelihood). Separately, `max(mc)` over **all header RGs** becomes the collapse hmer size (`AssemblyBasedCallerUtils.java:370-373,418-428`, assembly). For the test BAM both are **20**. A non-integer value throws `NumberFormatException`. |

**RG `tp:reference` is ignored.** htsjdk stores any unknown RG key as a String attribute (`htsjdk:samtools/SAMTextHeaderCodec.java:142-148,161-170`). No GATK code reads an RG attribute `tp`: the only `"tp"` reads in GATK are read attributes, at `FlowBasedRead.java:56` and `GroundTruthScorer.java:696`. Whatever the value says about orientation, GATK behaves the same.

**No reversal of `tp`/`t0` for reverse-strand reads.** `readFlowMatrix` sets `Direction.REFERENCE` first (:278). It builds the key from `getReadBases()`, which are stored in reference orientation, using the **forward** flow order (:280-282). It reads `tp[i]` and `quals[i]` at SEQ offset `i` (:296-336, `parseSingleHmer` :352-364). `applyAlignment` flips only when the direction is still SYNTHESIS (:455), which never happens on the `tp` path. `ReadGroupInfo.getReversedFlowOrder()` exists (:88-93) but HC never calls it; only `GroundTruthReadsBuilder` does.
In short, GATK assumes `tp`/`t0` are aligned with SEQ as stored in the file, and it treats reverse-strand reads with the forward `TGCA` cycle. A port must do exactly the same and must not "correct" it.

**Failure behaviour.** There is no start-up validation of read groups or tags in flow mode: `HaplotypeCallerEngine.initialize` (:288-358) never touches `FlowBasedReadUtils`. All errors are **lazy**, and they abort the run (nothing catches them).

| input | where it fails | exception and message |
|---|---|---|
| A region's first evidence read (for likelihoods) has no `tp`/`kr`/`ti` | `FlowBasedReadUtils.getReadGroupInfo` (:195-199) via `FlowBasedAlignmentLikelihoodEngine.java:160` | `IllegalArgumentException("read must be flow based: …")` |
| Any later read in that list has no flow tag | `new FlowBasedRead` (`FlowBasedRead.java:201`, `Utils.validate` → `H/utils/Utils.java:812-816`) | `IllegalStateException("FlowBasedRead can only be used on flow reads. failing read: …")` |
| RG `PL` is not a flow platform (e.g. ILLUMINA) or is absent, and the reads have `tp` | `ReadGroupInfo` gives `isFlowPlatform=false`, `flowOrder=null` (:61-64,74-76,82-85); then `rgInfo.flowOrder.substring` (`FlowBasedAlignmentLikelihoodEngine.java:163`) | `NullPointerException`. The collapse-size scan gives `maxClass=0` and does not fail. |
| RG `PL:ULTIMA` without `FO` | `new ReadGroupInfo` (:68-73). The first caller is `determineFlowAssemblyColapseHmer`, which builds a `ReadGroupInfo` for **every header RG** at **every assembled region** (`AssemblyBasedCallerUtils.java:370-373,418-428`), so it fails at the first active region, before any likelihood. | `RuntimeException("Malformed Ultima read group identified, aborting: …")`. In GVCF mode, inactive regions do not assemble, so the run gets as far as the first active region. |
| RG `PL:LS454` (or any PL containing `454`) without `FO` | `isFlowPlatform=true`, `flowOrder=null` (:65-67); NPE at `substring` | `NullPointerException`. `hardClipAttributes` also skips such reads, so their `tp` would not be clipped anyway. |
| Read RG name is not in the header (passes `HasReadGroup`) | `new ReadGroupInfo(null)` → `readGroup.getPlatform()` | `NullPointerException` |
| `FO` shorter than 4 | `substring(0,4)` | `StringIndexOutOfBoundsException` |
| `tp` is `B:C` | `getSignedByteArrayAttribute` | `SAMException` |
| `tp` length ≠ SEQ length (e.g. tags kept full-length on a supplementary record with hard clips in the input) | `parseSingleHmer` indexes `tp[i]` for `i <` SEQ length | Shorter: `ArrayIndexOutOfBoundsException`. Longer: silently misaligned. `hardClipAttributes` also refuses to clip a tag whose length does not match (`SAMRecordToGATKReadAdapter.java:787-795`). |

In short: ADVANCED on non-Ultima data crashes at the first region that reaches likelihoods. A file mixing flow and non-flow reads crashes as soon as a non-flow read reaches a likelihood list. Reads without `tp` are **not filtered**; they crash the run. A faithful port reproduces these failures as errors with the same trigger points; it does not filter.

`ReadGroupInfo` objects are cached in a static `LinkedHashMap` keyed by RG name (`FlowBasedReadUtils.java:35,195-208`, `synchronized`). This is deterministic and has no output effect.

---

### 1.5 `isActive`, activity profile, regions and the downsampler

* **`isActive`** (`HaplotypeCallerEngine.java:661-725`) passes `hcArgs.minBaseQualityScore` (now 0) to `calcGenotypeLikelihoodsOfRefVsAny(..., readsWereRealigned=false)` (:694-698). In `ReferenceConfidenceModel.java:399-435`:
  * **Skip rule** (:417): `qual <= mbq && (flowBasedModel || !isDeletion)`. `flowBasedModel` is true because the engine is FlowBased (`HaplotypeCallerEngine.java:310-317`).
  * **Deletion quality**: `getDeletionQuality(p, refBase, notInIsActive=false)` (:457-469) returns the constant `refModelDeletionQuality = 30`. The hmer rule (quality of the next base) runs only when `notInIsActive` is true, i.e. after assembly.
  * **Net effect**: with qual 30 > 0, deletions are never skipped. So the `flowBasedModel` clause has **no effect** in `isActive` unless the user also sets `--mbq ≥ 30` or `--reference-model-deletion-quality ≤ mbq`. The only real change is **mbq 10 → 0**: base elements with qualities 1-10 now count in the ref-vs-any likelihoods (only qual 0 is skipped).
  * This is the largest front-end behaviour change. Ultima quality strings carry low values at hmer ends, so many more low-quality mismatches reach the activity score, which moves region boundaries.
  * Ploidy `max(2, --sample-ploidy)`, the alt test `isAltBeforeAssembly`, HQ soft-clip counting (> 28) and PL quantisation are all unchanged.
* **Activity profile and regions:** unchanged. No `AssemblyRegionArgumentCollection` value is in the mode, and `AssemblyRegionWalker`, `AssemblyRegionIterator`, `BandPassActivityProfile` and LIBS contain no flow code (grep for `flow` in `H/engine/*.java`, `H/utils/{locusiterator,activityprofile,pileup}` gives nothing relevant). The parameters stay min 50, max 300, padding 100, threshold 0.002 and propagation 50.
* **LIBS pileup:** unchanged. Soft clips are still absent from the `isActive` pileup (the reverting happens only in `finalizeRegion`), and the adaptor drop still applies only to paired reads.
* **Downsampler:** unchanged: `PositionalDownsampler(50)`, created per shard, using the same global `Random(47382911)` (`AssemblyRegionWalker.java:143-145,170`). Its **input** changes, though: MQ 1-19 reads now pass the filter, so start-position groups are larger, more groups exceed 50, and more `nextInt` draws are made. Region read sets and RNG state differ from a normal-mode run on the same file even before any flow-specific computation.
* **GVCF:** the front end is identical to VCF mode (`gvcf-mode.md` §1.1, which still holds in flow mode). Hand-offs to the GVCF section:
  * Inactive regions are finalised by `referenceModelForNoVariation` with the same flow-mode `finalizeRegion` (soft clips reverted, `os`/`oe` set), then filtered by `filterNonPassingReads` with MQ threshold 1.
  * `calculateRefConfidence` then runs `calcGenotypeLikelihoodsOfRefVsAny(..., BASE_QUAL_THRESHOLD=6, null, readsWereRealigned=true)` (`ReferenceConfidenceModel.java:280`). There `flowBasedModel` **does** matter: the hmer deletion quality applies, and deletions with qual ≤ 6 are skipped.
  * `useSoftClippedBases=false` makes it skip bases outside `[os, oe]` (:420-426), throwing `GATKException` if the tags are missing.
  * rgatk's refconf (`R/refmodel/mod.rs:32,200-205`) and its `finalize_region` (`R/finalize.rs:65-85`) set and read no `os`/`oe` today.
* **Anything else in the walker:** no. The other flow-mode effects reachable from `HaplotypeCaller` are the `HaplotypeFilteringAnnotation` (`HaplotypeCaller.java:238-240`) and the `XC`/`SUSP_NOISY_ADJACENT_TP_VARIANT` header lines (`HaplotypeCallerEngine.java:561-567`). Both belong to the annotation section. The traversal (shards, `-L` handling, query intervals, CRAM decoding) does not change.

---

### 1.6 Determinism hazards in this area

* **RNG.** Flow mode adds no new user of `Utils.getRandomGenerator()` or any other RNG. A grep of the haplotypecaller, read, haplotype, annotator, genotyper, pileup, locusiterator, downsampling, clipping, filters and pairhmm packages finds only `QualByDepth`, `ReservoirDownsampler`, `FractionalDownsampler` (not reached) and test and merge-alignment code. The existing hazard (downsampler draws interleaved with QD jitter, `walker-and-determinism.md` §2) is unchanged in kind but **larger in practice**, because more reads survive MQ 1 and so more groups exceed 50.
* **Hash order.** `readGroupInfo` is a `LinkedHashMap` and order-irrelevant. The collapse-size scan iterates header RGs in header order and takes the max. No `HashMap`/`HashSet` iteration order leaks out of this area.
* **Threads.** None in the front end. The `ForkJoinPool(2)` of the flow likelihood engine (`FlowBasedAlignmentLikelihoodEngine.java:68-70`) computes independent cells (likelihood section).
* **Order dependence that is new in flow mode:**
  * The likelihood engine takes the flow order and `mc` from the **first read** of the per-sample evidence list. With one RG this has no effect. With several RGs carrying different `FO`/`mc` values, region read order would decide them. rgatk must keep GATK's exact read order there, which it already does for other reasons.
  * The reverted soft clips change read starts, and so the `ReadCoordinateComparator` sort order in `finalizeRegion` (stable sort, ties kept in arrival order). rgatk's sort is also stable (`R/finalize.rs:81-82`).

---

### 1.7 Delta table

| # | change under ADVANCED | GATK location | rgatk today (`main`) | work |
|---|---|---|---|---|
| D1 | Accept `--flow-mode ADVANCED` (and STANDARD?); exact enum spelling | `HaplotypeCallerArgumentCollection.java:174-176,338-376`; `B/ArgumentDefinition.java:249-260` | `RC/hc_options.rs:273` RejectedUnlessDefault | small |
| D2 | Mode applies its 15 values only to options not given on the command line (`hasBeenSet` per definition, any alias, **default values count as given**) | `ModeArgumentUtils.java:54-94`; `HaplotypeCaller.java:202-207` | Default-valued options are dropped before any later stage sees them (`RC/cli_compat.rs:329-364`), so "given" is lost | small-medium (carry a per-option "given" set, like `ListsGiven`) |
| D3 | Hidden mode args are accepted by GATK | rows 4, 11-14 of §1.1 | "not a recognized option" (`RC/cli_compat.rs:698`) | small (add them as RejectedUnlessDefault-style entries, or document the gap) |
| D4 | `##GATKCommandLine` shows pre-mode values | `CommandLineProgram.java:245,249` | Raw argv (`RC/main.rs:171-184`); no change needed | none |
| D5 | MQ read filter threshold 20 → 1 | `HaplotypeCallerEngine.java:465` + mode; `MappingQualityReadFilter.java:24-25` | Constant `HC_MIN_MAPPING_QUALITY = 20` (`R/filters.rs:14,74`) | small (make it a parameter) |
| D6 | In-engine MQ threshold 20 → 1 (hand-off) | `HaplotypeCallerEngine.java:1142` | `R/region_assembly.rs:40,319` | small |
| D7 | `isActive` mbq 10 → 0 | `HaplotypeCallerEngine.java:694-698` | `R/regions.rs:45,445` pass the constant 10; `R/activity.rs:218-241` already takes `mbq` as an argument | small |
| D8 | `flowBasedModel` term in the skip rule (a no-op in `isActive` at defaults; live in GVCF refconf) | `ReferenceConfidenceModel.java:417,457-469` | `R/activity.rs:153-160` hard-codes the non-flow rule and constant deletion qual 30 | small for `isActive` (add the flag); GVCF part is a hand-off |
| D9 | `finalizeRegion`: always revert soft clips (override) and set `os`/`oe` | `AssemblyBasedCallerUtils.java:141-142,1026-1033` | `R/finalize.rs:69-73` branches on `has_well_defined_fragment_size` only; no `os`/`oe` | small-medium |
| D10 | `finalizeRegion`: tail-clip quality 9 → -1 (no clipping) | `HaplotypeCallerEngine.java:295`; `AssemblyBasedCallerUtils.java:340` | `R/finalize.rs:29,74` constant 9; `R/clipping.rs:417-452` already compares as signed bytes, so passing `0xFF` (-1) works | small |
| D11 | Hard clipping also clips `tp/kr/ti/kh/kf/kd/t0` when the RG has `FO` and the tag length equals the read length; arrays re-stored as signed | `ClippingOp.java:204-205`; `SAMRecordToGATKReadAdapter.java:764-811` | Not ported (`R/clipping.rs:9-10,229-269`); tags kept full length | medium (handle String and int8/int16/int32/float arrays, the length guard, the FO guard, signedness) |
| D12 | Tags must survive decoding byte-exactly (`tp` as `B:c`, `t0` as `Z`) | `FlowBasedRead.java:301,304` | `R/reads.rs:785-789` copies all aux fields into `Data` (noodles keeps the array subtype) | none (verify CRAM `B:c` round-trip) |
| D13 | RG `FO`, `mc`, `PL` parsing (case-insensitive substring PL match; `mc` integer; `FO` first 4 chars) | `FlowBasedReadUtils.java:54-95`; `NGSPlatform.java:18-28,83-95` | Nothing reads them | small (shared helper used by the assembly and likelihood sections) |
| D14 | Lazy failures: no flow tags, non-flow PL, ULTIMA without FO, RG not in header, FO < 4, `tp` unsigned or of the wrong length | §1.4 failure table | n/a | small-medium (reproduce at the same trigger points with matching messages) |
| D15 | `os`/`oe` and `useSoftClippedBases=false` in GVCF refconf (hand-off) | `ReferenceConfidenceModel.java:280,420-426` | `R/refmodel/mod.rs:200-205` | GVCF section |
| D16 | Downsampler, profile, region cutting, LIBS, IUPAC, other filters | unchanged | unchanged | none (only thread the new MQ/mbq values) |
| D17 | Run config has no mode knobs | n/a | `R/run.rs:63-93` `HcRunConfig` | small (add a flow-mode struct: min MQ, mbq, override, `is_flow_based`, plus later-stage fields) |

---

### 1.8 Surprises a faithful port could get wrong (most dangerous first)

1. **Missing `tp` crashes the run; it does not drop the read.** No default filter removes non-flow reads, and the `engine/filters/flow` filters are off. A port that "helpfully" filters non-flow reads, or falls back to PairHMM for them, would produce output where GATK produces an error. Conversely, GATK accepts any `tp`-carrying read set and never checks `tp` validity up front.
2. **Tag clipping in `hardClipAttributes`.** If `tp`/`t0` are not sliced in step with the bases, every flow likelihood is wrong for every read that was hard-clipped, and nothing fails visibly. The length guard (skip a tag whose length ≠ the pre-clip read length) and the FO guard (skip when the RG has no `FO`) must both be reproduced.
3. **No orientation handling.** `tp`, `t0` and quals are used in SEQ (reference) orientation, with the forward 4-base flow cycle for both strands. RG `tp:reference` is ignored. Reversing for reverse-strand reads, or using the reverse-complement flow order, would look "more correct" and would be wrong. Only the vestigial `kr` path flips.
4. **The `hasBeenSet` semantics vs rgatk dropping default-valued options.** `--flow-mode ADVANCED --min-base-quality-score 10` gives mbq 10 in GATK; rgatk as written today would give 0. The same applies to `--minimum-mapping-quality 20` and to every other mode argument.
5. **Soft clips are reverted for single-end reads.** Under normal mode the same reads have their soft clips hard-clipped. Missing this changes the assembly input, the read starts (and so the sort order), the H/S composition of the CIGAR, and therefore the `FlowBasedRead` boundary-flow spreading (which keys on hard clips at the read ends).
6. **mbq 0 in `isActive` moves regions.** Low-quality (1-10) bases now vote. Leaving the constant at 10 would silently give different active regions, and so different calls, with no error.
7. **MQ 1 changes the downsampler's RNG consumption.** More reads per start means more `nextInt` draws and a different RNG state downstream, which also shifts QD jitter. This must be threaded through the same single RNG.
8. **`flowBasedModel` in the skip rule looks important but is a no-op in `isActive`.** The earlier recon said it "changes the isActive base-skip rule", which is true of the predicate but not of the result at default settings. It does matter in the GVCF refconf (qual ≤ 6, and hmer deletion qualities).
9. **`t0` is parsed even when unused.** A malformed `t0` (wrong type, or a character outside `!`..`~`) aborts the run although `--flow-use-t0-tag` is false.
10. **Collapse size comes from `max(mc)` over all header RGs, `maxHmer` from the first read's RG.** With one RG both are `mc`=20. A port that hard-codes 12 (`MAX_CLASS`) or reads `mc` from the wrong RG diverges silently.
11. **`PL` matching is a substring match, case-insensitive, in enum order.** For example, `PL:ultima-v2` counts as ULTIMA, and anything containing `454` counts as LS454 and needs no `FO`.

### 1.9 Corrections to the earlier recon

* `walker-and-determinism.md` §0: `(byte)(mbq-1)` is at `AssemblyBasedCallerUtils.java:340`, not :338.
* `walker-and-determinism.md` §0, last bullet ("This changes the `isActive` base-skip rule"): the predicate changes but the outcome does not at default settings (§1.5). §1.5 of that report states the outcome correctly.
* `normal-mode-pairhmm.md` §0, "PL:ULTIMA / FO have NO effect in normal mode": this holds for output. One code path does run in normal mode on such files: `hardClipAttributes` slices `tp`/`t0` whenever the RG has `FO` (`SAMRecordToGATKReadAdapter.java:768`). Nothing reads them afterwards.
* `walker-and-determinism.md` §0 lists the mode's effects without noting that 5 of the 15 arguments are `@Hidden` (rows 4, 11-14). That matters for rgatk's `--help`-derived option table.
* Everything else reused here was confirmed at the cited lines: the filter list and order, no flow default filters, the downsampler, the `##GATKCommandLine` timing, the plugin-instance sharing for `minimum-mapping-quality`, the `finalizeRegion` revert branch, and the `gvcf-mode.md` §1.4.6 note.
