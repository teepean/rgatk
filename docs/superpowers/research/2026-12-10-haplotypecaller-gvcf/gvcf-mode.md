# HaplotypeCaller 4.6.2.0 recon: `-ERC GVCF` in normal (non-flow) mode, and GenotypeGVCFs on its output

Scope: `gatk HaplotypeCaller -R ref.fa -I in.{bam,cram} -O x.g.vcf.gz --sample-ploidy {1,2} [-L file] -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60`,
one sample, PairHMM likelihood engine (no `--flow-mode`), everything else at its default. Then `gatk GenotypeGVCFs -R ref.fa -V x.g.vcf.gz -O y.vcf.gz`.
This is a recon for the rgatk design. It gives leads, not truth: every claim below should be confirmed against a GATK oracle (jsh fixture or a real run) before it becomes a test expectation.

Path abbreviations:
- `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/` (tag 4.6.2.0)
- `HJ/` = `reference/htsjdk/src/main/java/htsjdk/` (4.2.0)
- `B/` = `reference/barclay/src/main/java/org/broadinstitute/barclay/` (5.0.0)
- `CM/` = `reference/commons-math3/src/org/apache/commons/math3/` (3.5, pinned strictly at `reference/gatk/build.gradle:279-284`)
- `W/` = wgsextract-cli, commit `e5748a3e80f27601abe569722a2522820ed302e8` (HEAD of `WGSExtract/wgsextract-cli`, committed 2026-12-10T08:29:44Z), read with `gh api .../contents/<path>?ref=<sha>`
- `R/` = `crates/rgatk-hc/src/` (branch `hc-threads`, b3652f7)

Earlier recon this builds on: `docs/superpowers/research/2026-12-05-haplotypecaller/{walker-and-determinism,likelihood-genotyping}.md`.
Those were written for flow mode ADVANCED; only the activity/regions/downsampler parts carry over unchanged here.

---

## 0. What wgsextract-cli passes (commit e5748a3)

### 0.1 HaplotypeCaller in GVCF mode
`W/src/wgsextract_cli/commands/vcf/callers.py:370-589` (`_run_gatk`). The GVCF path is taken when `--reference-evidence gvcf` is set (`callers.py:326-341`).
It is rejected together with `--gpu` or `--scatter` (`callers.py:328-334`), so **GVCF mode is always one HaplotypeCaller process per ploidy partition**. The command it builds (`callers.py:518-550`):

```
gatk HaplotypeCaller -R <ref> -I <reads> [--read-index <crai>] -O <work>/raw.g.vcf.gz --tmp-dir <tmp>
     [--flow-mode ADVANCED]                      # only for Ultima flow-aware input (callers.py:449-460)
     --sample-ploidy {1|2}
     [-L <file>]                                 # region args (callers.py:100-116, 481, 532)
     [--native-pair-hmm-threads N]               # only with --pair-hmm-cuda/--pair-hmm-neon (callers.py:534-535)
     [--native-pair-hmm-use-double-precision true]   # only with --pair-hmm-neon (536-542)
     -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60   # callers.py:543-550
```

* Bands: `GATK_BANDS = "10,20,30,60"` (`W/src/wgsextract_cli/core/reference_evidence.py:96-98`). The comment there says GATK's default bands give a ~6.5 GB genome gVCF and these give ~1.4 GB "with the same GQ >= 20 states". Each value is passed as its own `-GQB` (`callers.py:549-550`).
  `GATK_MIN_MAPPING_QUALITY = 20` (`reference_evidence.py:99`) is only provenance metadata. No `--minimum-mapping-quality` is passed, so GATK's default of 20 applies.
* No `-A`/`-AX`/`-G`, no `--floor-blocks`, no `--stand-call-conf`, no `--max-alternate-alleles`, no `-bamout`.
* **Ploidy handling** (`W/src/wgsextract_cli/commands/vcf/caller_ploidy.py:113-203, 282-469`):
  * `calling_ploidy` turns the sample's sex plus the reference library's bcftools-style ploidy rules into zero-based half-open `PloidyInterval`s.
    With no X/Y in the selection and no ploidy file, every contig is diploid except the mitochondrion, which is haploid (`caller_ploidy.py:159-170`).
    So a whole-genome run is in practice always partitioned: chrM (and X/Y non-PAR for a male) at ploidy 1, the rest at 2. A female's Y is ploidy 0 and is called in neither partition.
  * If everything is diploid, there is one run with the user's `--region` (an `-L .intervals` file, or no `-L` at all) (`caller_ploidy.py:345-379`).
  * Otherwise there is one run per ploidy in `sorted(active)` order, i.e. ploidy 1 first, each with `-L <part>/regions.bed`. The BED is zero-based (`write_intervals`, `caller_ploidy.py:239-257`; region replaced at line 408).
    The raw gVCF of each partition is then cut by Python's `clip_gvcf` (`W/.../commands/vcf/reference_evidence.py:273-...`): blocks are cut at partition edges and their REF rewritten. The parts are gathered (`caller_ploidy.py:430-460`) and published as `gatk.g.vcf.gz` (`caller_ploidy.py:331`).
    Post-processing is wgsextract's concern. rgatk only has to match the raw `raw.g.vcf.gz`.
* Output name: HaplotypeCaller writes `<work>/raw.g.vcf.gz` (`caller_ploidy.py:358, 405`). GATK picks BGZF + `.tbi` from the `.gz` suffix. Nothing in GATK depends on the `.g.` infix (section 1.10).
* Ultima reads: the GVCF path does not exclude `--flow-mode ADVANCED` (`callers.py:449-460`). Flow-mode GVCF is out of scope here; section 1.4.6 lists its two known differences.

### 0.2 GenotypeGVCFs
Run right after HaplotypeCaller, in the same `_run_gatk`, once per partition (`callers.py:551-566`):

```
gatk GenotypeGVCFs -R <ref> -V <work>/raw.g.vcf.gz -O <staged gatk.vcf.gz> --tmp-dir <tmp>
```

There is no `-L`, no `--sample-ploidy` (so the default 2 applies, but genotype ploidy comes from the GVCF GT), no `-all-sites`, no `-stand-call-conf` (so the default 30 applies), and no annotation arguments.
The per-partition VCFs are restricted with `bcftools view -R bed --regions-overlap 0`, then concatenated and sorted (`caller_ploidy.py:413-429, 446-454`).

---

## 1. Everything `-ERC GVCF` changes in HaplotypeCaller

### 1.1 Argument side effects (applied after parsing, so `##GATKCommandLine` shows the pre-mode values)
`H/tools/walkers/haplotypecaller/HaplotypeCallerEngine.java:377-414` (`validateAndInitializeArgs`), called from `initialize` at line 294:
* `standardConfidenceForCalling = -0.0` (line 388). The user's value is ignored (documented at `HaplotypeCaller.java:148-150`).
  The mutation happens inside the engine, after `CommandLineProgram.parseArgs` has saved the command line (see walker report §0), so `##GATKCommandLine` still shows `--standard-min-confidence-threshold-for-calling 30.0`.
* `annotateAllSitesWithPLs = true` (line 393).
* Physical phasing: `doNotRunPhysicalPhasing` stays `false` in GVCF mode for ploidy 2. In VCF mode it is forced to `true` (lines 394-397). For any ploidy other than 2 it is forced to `true` (lines 378-381).
  **Diploid gVCF calls are therefore phased (PGT/PID/PS); haploid ones are not.**
* Errors: `--dont-genotype` together with GVCF (383-385); more than one sample (405-407: "Can only be used in single sample mode currently"); `--floor-blocks` without `-ERC` (409-413).
* The isActive genotyper copies these args (`initializeActiveRegionEvaluationGenotyperEngine`, 435-458). Its confidence becomes `min(4.0, -0.0) = -0.0`, but the single-sample path (`isActive` 705-707 → `calculateSingleSampleRefVsAnyActiveStateProfileValue`, `GenotypingEngine.java:482-485`) never reads the threshold.
  **Activity, regions, read stream and downsampler are identical to VCF mode.** `HaplotypeCaller` does not override any `AssemblyRegionArgumentCollection` default either.
* `-GQB`/`--gvcf-gq-bands` (`HaplotypeCallerArgumentCollection.java:101-123`): the default is the list `1..60, 70, 80, 90, 99`, built in an instance initializer. A user value **replaces** the default list.
  Barclay clears a collection once, before the first value, unless the parser runs with `APPEND_TO_COLLECTIONS`, which GATK does not use (`B/argparser/NamedArgumentDefinition.java:293-302`, `CommandLineArgumentParser.java:207`).
  So `-GQB 10 -GQB 20 -GQB 30 -GQB 60` gives exactly those 4 bounds, and the combiner adds `[60,100)` (§1.8).
  In `##GATKCommandLine`, a set collection is shown as one `--gvcf-gq-bands <v>` per element, joined with spaces (`NamedArgumentDefinition.java:222-237, 457-467`): `--emit-ref-confidence GVCF ... --gvcf-gq-bands 10 --gvcf-gq-bands 20 --gvcf-gq-bands 30 --gvcf-gq-bands 60`.
  The position of these arguments follows Barclay's definition order, as rgatk already implements for other args.
* Bands are validated when the writer is built: `makeVCFWriter` (492-517) wraps the `IllegalArgumentException` from `GVCFBlockCombiner.parsePartitions` in `CommandLineException.BadArgumentValue("GQBands", "are malformed: ...")` (511-514).
  The rules (`H/utils/variant/writers/GVCFBlockCombiner.java:62-88`) are: non-empty; no null; value < 0 → "non-positive"; value > 100 → error; value < previous → "out of order"; value == previous → "appears more than once".
  The previous value starts at 0, so a first value of `0` fails as a duplicate.
* Related args that are only used in GVCF mode, at their defaults: `--indel-size-to-eliminate-in-ref-model 10` (`HaplotypeCallerArgumentCollection.java:139-141`), `--reference-model-deletion-quality 30` (`AssemblyBasedCallerArgumentCollection.java:198-202`), `--floor-blocks false` (`HaplotypeCallerArgumentCollection.java:125-130`).
  rgatk's `crates/rgatk/src/hc_options.rs:259,262,283,284` currently rejects non-default `-ERC`, `--floor-blocks`, `-GQB` and `indel-size-...`.

### 1.2 Annotations
* `HaplotypeCaller.makeVariantAnnotations` (`HaplotypeCaller.java:234-242`) → `HaplotypeCallerEngine.filterReferenceConfidenceAnnotations` (`HaplotypeCallerEngine.java:264-281`).
  It **adds `StrandBiasBySample`** and **removes `ChromosomeCounts`, `FisherStrand`, `StrandOddsRatio`, `QualByDepth`**, even if the user asked for them.
  The resulting default set is BaseQualityRankSumTest, Coverage, DepthPerAlleleBySample, DepthPerSampleHC, ExcessHet, InbreedingCoeff (never writes, since it needs ≥10 samples), MappingQualityRankSumTest, RMSMappingQuality, ReadPosRankSumTest, StrandBiasBySample.
* The engine is built with `useRaw = true` (`HaplotypeCaller.java:264-265`). For each `ReducibleAnnotation`, the engine calls `annotateRawData` instead of `annotate` (`H/tools/walkers/annotator/VariantAnnotatorEngine.java:391-395`).
  In the default set only `RMSMappingQuality` is reducible (AS_* are not in the default groups). The result: **`RAW_MQandDP=<sum MQ²>,<n reads>`** is written as one string, `String.format("%d,%d")` (`RMSMappingQuality.java:106-120, 138-140`), and `MQ` is not written.
  The read set is the same as the normal-mode `MQ` (`calculateRawData`, 213-230): every read in the annotation likelihoods whose MQ != 255.
  In VCF mode `callRegion` applies `finalizeRawMQ` (`HaplotypeCallerEngine.java:1029-1035`); in GVCF mode that step is skipped.
* `SB` (FORMAT, 4 ints) = `FisherStrand.getContingencyTable(likelihoods, vc, 0, [sample])`, flattened `[0][0],[0][1],[1][0],[1][1]` (`StrandBiasBySample.java`, annotate + `getContingencyArray`). It is written only if the genotype `isCalled()`.
  rgatk has the FS contingency table already (`R/annotate/strand_bias.rs`).
* Rank sums stay `String.format("%.3f", z)` (`RankSumTest.java:55`). They are not reducible, so their output is the same as in VCF mode, given the same likelihoods.
* Header descriptions: `getVCFAnnotationDescriptions(useRaw=true)` (`VariantAnnotatorEngine.java:173-189`) emits only the raw lines for reducible annotations. So there is `##INFO=<ID=RAW_MQandDP,...>` and no `MQ` line.

### 1.3 Genotyping with `<NON_REF>`
`H/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingEngine.java`, per event, in `assignGenotypeLikelihoods`:
1. After the read filtering and the contamination step, and before the GLs: `mergedVC = addNonRefSymbolicAllele(mergedVC)`, which appends `<NON_REF>` last (`ReferenceConfidenceUtils.java:13-16`). Then `readAlleleLikelihoods.addNonReferenceAllele(NON_REF)` and `mergedAllelesListSizeBeforePossibleTrimming++` (lines 255-259).
2. **NON_REF read likelihood** (`H/utils/genotyper/AlleleLikelihoods.java:956-1009`): the NON_REF row is added filled with -∞, then `updateNonRefAlleleLikelihoods()` runs.
   For each read: find `best = searchBestAllele(s, r, canBeReference=true)`. Collect every *other* allele's likelihood that is `< best` (strictly), not NaN, and in `allelesToConsider`.
   NON_REF = `new Median().evaluate(that array, 0, n)`.
   * The median is commons-math3 `Percentile(50)`, `EstimationType.LEGACY` (`CM/stat/descriptive/rank/Median.java:48-51`, `Percentile.java:335-355, 724-737, 1000-1018`).
     n = 0 → NaN. n = 1 → the value. Otherwise `pos = 0.5*(n+1)`, `lower + (pos-floor(pos))*(upper-lower)` on sorted values (so for even n it is `lower + 0.5*(upper-lower)`, **not** `(lower+upper)/2`).
   * If the median is NaN, NON_REF = `best` when there are ≥2 non-symbolic alleles in the matrix, else NaN. HC always has ≥2.
   * NON_REF is therefore never strictly above the best allele. In ties it loses because it is last, and `>` comparisons are strict. So **NON_REF is never a read's best allele**: AD for NON_REF is 0, and informativeness is unchanged from VCF mode (it is never a closer second best than an existing allele).
3. GLs (`calculateGLsForThisEvent`) are computed over ref + alts + NON_REF. The ref/alt genotype GLs are the same as in VCF mode; the genotypes that contain NON_REF are new.
   The PL vector is longer (diploid, 1 alt: 6 values). The normalisation max is unchanged unless a NON_REF genotype is the most likely one.
4. `calculateGenotypes` (`H/tools/walkers/genotyper/GenotypingEngine.java:128-207`), with the GVCF settings:
   * `maxAltAlleles(6) < vc.getAlternateAlleles().size()` counts NON_REF (line 138). With 6 real alts + NON_REF this enters `calculateMostLikelyAlleles`, which does not count NON_REF and returns every allele (`AlleleSubsettingUtils.java:336-351`).
     The genotypes are still re-subset with `BEST_MATCH_TO_ORIGINAL` (139-144). Worth a test.
   * AF calculator: the prior pseudocount of each allele is ref / SNP (same length as REF) / indel (`AlleleFrequencyCalculator.java:174-175`). `<NON_REF>` has `length() == 0` (`HJ/variant/variantcontext/SimpleAllele.java:254-256`), so it **gets the indel pseudocount** whatever the event type.
     QUAL and MLEAC therefore differ slightly from VCF mode.
   * `log10Confidence = log10ProbOnlyRefAlleleExists` for every site, because `annotateAllSitesWithPLs` is set (158-160). For a polymorphic site this is the same expression VCF mode uses.
   * `calculateOutputAlleleSubset` (296-327): `isPlausible = log10PosteriorOfAlleleAbsent + 1e-10 < qualToErrorProbLog10(-0.0) = 0` (`AFCalculationResult.java:24, 136-139`).
     `HaplotypeCallerGenotypingEngine.forceKeepAllele` returns **true for every allele** whenever `-ERC` is on (`HaplotypeCallerGenotypingEngine.java:90-93`). So every alt allele that is not a spurious `*` is output, plausible or not, and NON_REF is always output.
     `siteIsMonomorphic` still means "no plausible, non-spurious alt".
   * Emission (166-170): `EMIT_VARIANTS_ONLY` needs `!siteIsMonomorphic` and `conf >= -0.0` (always true), **or** the first output alt is NON_REF.
     The second case happens when every real alt was a spurious `*`. Such a site then comes out as a REF + `<NON_REF>` "call" (§1.8 test 27).
   * The `*`-only drop (172-175) never fires in GVCF mode, because NON_REF makes the output alt list ≥ 2. **`[REF, *, <NON_REF>]` sites are emitted** when `*` is plausible and not spurious. VCF mode drops them.
   * `recordDeletions(vc, outputAlleles)` (179, 343-355): deletion size = `refLength - allele.length()`. For NON_REF (length 0) that is `refLength > 0`.
     **Every GVCF call therefore records a pseudo-deletion `[start, start + refLength]`** in `upstreamDeletionsLoc`. A later `*` allele whose site starts in `(start, start+refLength]` is no longer spurious.
     rgatk's `deletion_sizes` (`R/output_stage.rs:128-135`) uses `Allele::length()`, which is already 0 for symbolic alleles, so the quirk follows as long as NON_REF reaches it.
   * There is never a `LowQual` filter (`conf >= -0.0`, 184-186).
   * Genotype assignment (`GATKVariantContextUtils.makeGenotypeCall`, `H/utils/variant/GATKVariantContextUtils.java:310-360`, default `USE_PLS_TO_ASSIGN`):
     **if the most likely genotype contains `<NON_REF>`, the GT becomes hom-ref, `PL` becomes all zeros (`new int[len]`) and `log10PError(0)` gives GQ 0** (347-350).
     The existing no-call rule (`maxIdx == 0 && gq > -0.1` → `./.`, 351-352) still applies.
   * MLEAC/MLEAF are lists over the output alts, including NON_REF (`composeCallAttributes`, 434-460). For example, a het SNP gives `MLEAC=1,0;MLEAF=0.500,0.00`.
5. Annotation likelihoods (`prepareReadAlleleLikelihoodsForAnnotation`, 584-625): the genotyping matrix is reused (no contamination). If the call has fewer alleles than the matrix (a `*` was dropped), `updateNonRefAlleleLikelihoods(call alleles)` runs again.
   Now the previous NON_REF value can be the `best` found by `searchBestAllele`, which is an edge case to test.
6. `makeAnnotatedCall` (532-550) reverse-trims only when the allele count changed. Because every allele is kept, **GVCF calls are rarely reverse-trimmed**; VCF mode trims every time an implausible allele is dropped.
   Multi-allelic GVCF records with long REFs are normal.
7. **Physical phasing** (line 290 → `AssemblyBasedCallerUtils.phaseCalls`, `AssemblyBasedCallerUtils.java:728-1000`). It runs over the region's annotated calls and the set of called haplotypes (`calledHaplotypes`: for each call, the haplotypes of every call allele via `alleleMapper`, line 286).
   * `constructHaplotypeMapping` (750-776): a call takes part only if it has exactly one "site-specific" alt (not ref, not NON_REF, not `*`). Its haplotypes are those whose `EventMap` holds an event with the same start and an `altAllele()` equal to the **call's** alt.
     A call whose alleles were extended (multi-allelic merge with a longer REF) or reverse-trimmed may match no event and is then left out.
   * `constructPhaseSetMapping` (790-900) does pairwise set logic over calls in order: in phase if the haplotype sets are equal, or the call sits on all alt haplotypes, or the comp does; out of phase if the sets are disjoint and together cover all alt haplotypes.
     If a comp is already mapped when its call is not, the whole region's phasing is abandoned (`clear()`).
     Haplotype sets are `HashSet<Haplotype>` and are compared by size and `containsAll` only, so iteration order does not matter.
   * `constructPhaseGroups`/`phaseVC` (911-1000): each group of ≥2 calls (fewer → `IllegalStateException`) gets `PID = "<start>_<REF>_<ALT0>"` built from the group's first call, using `getAlternateAllele(0)`, which can be `*`.
     It also gets `PS = <start of first call>` (an Integer), `PGT = "0|1"` or `"1|0"`, and `phased(true)` on **every** genotype of the call (so `0|0` and `1|1` appear too).
     A het genotype is reversed when its allele at `phaseGT.getAltAlleleIndex()` is not the site-specific alt.

### 1.4 The reference confidence model
`H/tools/walkers/haplotypecaller/ReferenceConfidenceModel.java`. It is built in `HaplotypeCallerEngine.java:312-317` with `indelInformativeDepthIndelSize = 10`, `numRefIfMissing` (only used with priors), `refModelDelQual = 30`, `useSoftClippedBases = !overrideSoftclipFragmentCheck = true`, and `flowBasedModel = false`.

#### 1.4.1 Where `callRegion` produces reference-confidence records (`HaplotypeCallerEngine.java:740-1035`)
| case | line | output |
|---|---|---|
| region inactive | 754-757 | `referenceModelForNoVariation(region, needsToBeFinalized=true)` |
| active, no reads (and no given alleles) | 765-768 | same, `true` |
| trimming finds no variation | 811-814 | `referenceModelForNoVariation(region, false)`; the region was already finalized in `assembleReads` |
| no variation after GGA / no reads after the MQ filter | 867-881 | same, `false` |
| genotyped, but `containsCalls` false (no call has a called GT; `./.` everywhere or no calls) | 1009-1012, 1064-1068 | whole region, `false`: **the calls vanish** |
| genotyped with calls | 1013-1026 | left flank via `referenceModelForNoVariation(flank,false)` + `calculateRefConfidence` over the variant span (calls inserted) + right flank |

`referenceModelForNoVariation` (1078-1104):
* `finalizeRegion` when asked (inactive regions: the same clipping, soft-clip reversion and overlapping-mate quality fix as active regions; `AssemblyBasedCallerUtils.java:121-170`; ported in `R/finalize.rs`).
* Then `filterNonPassingReads(region)` (1136-1153), which removes reads with unclipped length < 10, MQ < 20, or a mate on another contig (this mutates the region).
* Then `refHaplotype` over the padded span, and a "dummy" read map with that single haplotype (`createDummyStratifiedReadMap`, `AssemblyBasedCallerUtils.java:568-574`).
* Then `calculateRefConfidence` with no calls.

Flanks (`AssemblyRegionTrimmer.Result`, `AssemblyRegionTrimmer.java:127-148`):
* left = `[region.start, variantSpan.start-1]`, right = `[variantSpan.end+1, region.end]`. Each is `originalRegion.trim(flank, padding=100)`: the padded span is `flank ± 100` within the contig, intersected with the original padded span.
* Reads are hard-clipped to that padded span, dropped if empty or non-overlapping, and re-sorted by coordinate (`H/engine/AssemblyRegion.java:226-275`).
* `variantSpan` is the unpadded event span intersected with the region (`AssemblyRegionTrimmer.java:181`). rgatk's `R/trimmer.rs` computes the spans but not the flank regions.

The **three sections read different read sets**:
* flanks: the finalized original-region reads, clipped to the flank padding, then MQ/length-filtered;
* variant span: `subsettedReadLikelihoodsFinal.sampleEvidence(0)`. These are the trimmed region's reads after the MQ/length filter, **minus the poorly-modelled reads that `computeReadLikelihoods(..., true)` dropped**, and **after `changeEvidence`, i.e. realigned to their best haplotype** (`HaplotypeCallerEngine.java:918, 963-966`; `R/realign.rs`);
* fallback (`containsCalls` false): the whole finalized region, MQ/length-filtered.

`GATKRead` copies keep `previousRegionReads` from seeing these mutations (`H/engine/AssemblyRegionIterator.java:114, 192-200` copy the list; `HardClipAndPossiblyAddToCollection` copies unchanged reads, `AssemblyBasedCallerUtils.java:174-188`). **Finalizing inactive regions therefore cannot change later regions.**

#### 1.4.2 `calculateRefConfidence` (`ReferenceConfidenceModel.java:207-264`)
* The pileups come from `AssemblyBasedCallerUtils.getPileupsOverReference` (`AssemblyBasedCallerUtils.java:579-602`): the likelihood map's reads, **re-sorted with `ReadCoordinateComparator`**, go through a fresh `LocusIteratorByState(NO_DOWNSAMPLING, includeReadsWithDeletionAtLoci=true)`.
  This yields one pileup per span position, empty where there is no coverage. LIBS drops bases inside the adaptor (`isBaseInsideAdaptor`) even for realigned reads, which keep their mate fields. Leads: `R/pileup.rs`.
* For each position: `overlappingSite = getOverlappingVariantContext(pos, calls)` picks the overlapping call with the **largest start**, the first one winning ties (`GATKVariantContextUtils.java:471-481`).
  If that call **starts** at this position, the call is added. Otherwise a reference record is built, even inside a deletion. The GVCF combiner drops it later (§1.8).
* At the end, the per-read indel-informativeness cache is cleared on the map's reads (258-261).

#### 1.4.3 One reference record (`makeReferenceConfidenceVariantContext`, 268-299; `calcGenotypeLikelihoodsOfRefVsAny`, 399-435; `applyPileupElement...`, 473-500)
* `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, minBaseQual = BASE_QUAL_THRESHOLD = 6, hqSoftClips = null, readsWereRealigned = true)`.
  The isActive call differs in three ways: mbq is 10 there, there are no soft-clip stats here, and the "after assembly" alt test is used here.
  * Skip an element if `qual <= 6 && !isDeletion` (Java signed byte, so 128-255 are skipped). Deletions use qual 30.
  * `useSoftClippedBases` is true, so the original-soft-clip skip (420-426) is **off**. Soft clips reverted by `finalizeRegion` (`os`/`oe` tags) **count as aligned bases**, usually as mismatches.
  * Alt test = `isAltAfterAssembly`: `base != ref || isDeletion` (507-509). Insertion and soft-clip adjacency do **not** count, unlike `isActive`.
  * The per-element sums use `qualToProbLog10`, `qualToErrorProbLog10 + LOG10_ONE_THIRD`, and `approximateLog10SumLog10` for the het terms. `readCount*log10(ploidy)` is subtracted at the end.
    rgatk already has the isActive variant of this (`R/activity.rs:90-160`); it needs a `readsWereRealigned` switch and mbq 6.
* `AD = [refDepth, nonRefDepth]`, `DP = refDepth + nonRefDepth`. Only elements that were not skipped count (`ReferenceConfidenceResult.java`).
* SNP GLs: `getGenotypeLikelihoodsCappedByHomRefLikelihood` → `min(gl[i], gl[0])` (`RefVsAnyResult.java`), as **doubles**: `GenotypeLikelihoods.fromLog10Likelihoods`, not PL-quantised.
* Indel GLs (`doIndelRefConfCalc`, 301-317):
  * `n = calcNReadsWithNoPlausibleIndelsReads(pileup, refOffset, refHaplotypeBases, 10)` (785-810), capped at 40.
  * `indelPLCache(ploidy)[n]` (343-381), a static cache: `PL[0] = n*NO_INDEL_LIKELIHOOD`, `PL[k] = n*(approximateLog10SumLog10(NO_INDEL + log10(ploidy-k), INDEL + log10(k)) - log10(ploidy))`, with `INDEL_QUAL = round(45)`.
    For ploidy 1 the term `log10(0) = -∞` goes through `approximateLog10SumLog10`.
* `getGLwithWorstGQ(indelGLs, snpGLs)` (332-341) returns indel if `GQlog10(indel) > GQlog10(snp)`, else snp; **ties go to snp**.
  `GQlog10` is `HJ GenotypeLikelihoods.getGQLog10FromLikelihoods(0, vector)`, which has a `normalizeFromLog10` branch when hom-ref is not the max.
* `PL = chosen.getAsPLs()` (a fresh array per call, so no cache aliasing), `GQ = calculateGQFromPLs(PL)` (second-smallest minus smallest, `GATKVariantContextUtils.java:1854-1876`). **No cap at 99 here.** VCFEncoder caps GQ at 99 when it writes (`HJ/variant/variantcontext/writer/IntGenotypeFieldAccessors.java:83`).
* Record: source "HC", alleles `[refBase, <NON_REF>]`, GT = ploidy × ref, AD, DP, PL, GQ. No QUAL (`.`) and no INFO.

#### 1.4.4 Indel informativeness (`readHasNoPlausibleIdealsOfSize`, 594-727; `traverseEndOfReadForIndelMismatches`, 729-769)
* Elements that are `isBeforeDeletionStart`, `isBeforeInsertion` or `isDeletion` do not count (793-795).
* `offset = getCigarModifiedOffset(p)` (813-825) counts M/=/X/D/N/**S** lengths before the current element, plus the in-element offset.
* `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne(read)` (`H/utils/read/AlignmentUtils.java:243-300`):
  * With no I/D in the CIGAR, it returns the raw bases (soft clips included).
  * Otherwise it **skips inserted *and* soft-clipped bases** and pads deletions with `'-'` (qual 0), in an array sized ref bases + soft clips.
  * For a read with an indel *and* a leading soft clip, the `offset` (which counts S) is therefore misaligned with the padded array. This is a GATK quirk to reproduce. After `finalizeRegion` soft clips are mostly reverted or hard-clipped, but realigned reads may still carry them (verify).
* **Cache semantics (the main exactness risk in this model).** A read's `BitSet` is computed **once**, at the first query: the first position, in span order, where the read is in the pileup and not excluded above, *and* where a reference record is built at all (call-start positions skip `doIndelRefConfCalc`).
  It is computed relative to that position's `readStart`/`refStart` and stored as a transient attribute. Later positions only read `bitset.get(readStart)`.
  If the first query is within 10 bp of the read end or of the **padded-span reference end** (603), an *empty* bitset is cached, and the read stays uninformative for the rest of the section.
  The cache is cleared at the end of each `calculateRefConfidence` call, so each flank and the variant span start fresh.
* Base comparison: `!Nucleotide.intersect(readBase, refBase) && readBase != '-'` (771-773); IUPAC-aware, so `N` matches everything.

#### 1.4.5 Header
`getVCFHeaderLines` (169-173): `##ALT=<ID=NON_REF,Description="Represents any possible alternative allele not already represented at this location by REF and ALT">`.

#### 1.4.6 Flow mode (out of scope; noted because wgsextract may combine it with GVCF)
`flowBasedModel = true` changes `getDeletionQuality` (457-465: the hmer-deletion qual comes from the next base, since `notInIsActive = true` here) and the skip rule (`qual <= 6` also skips deletions, 417).

### 1.5 Ploidy in GVCF mode
* Haploid (`--sample-ploidy 1`): ref records have `GT 0` and 2 PLs; there is no phasing.
  isActive still uses ploidy max(2, p) (walker report §1.5).
  The indel PL cache has a ploidy-1 entry (`log10(0)` term).
* Blocks need equal ploidy and PL length (§1.8). One run has one ploidy, so blocks never break on ploidy.

### 1.6 Header lines (normal-mode differences)
Built in `HaplotypeCallerEngine.makeVCFHeader` (526-585) plus `GVCFWriter.writeHeader` → `GVCFBlockCombiner.addRangesToHeader` (`GVCFBlockCombiner.java:90-107`).
htsjdk writes them sorted by `toString()` (`HJ/variant/vcf/VCFHeader.java:466-467`, `VCFHeaderLine.java:131-133`; contig lines compare by index). That sort gives: `##ALT` < `##FILTER` < `##FORMAT` < `##GATKCommandLine` < `##GVCFBlock…` < `##INFO` < `##contig` < `##source`.
* Removed vs VCF mode: INFO `AC`, `AF`, `AN`, `FS`, `MQ`, `QD`, `SOR`.
* Added:
  * `##ALT=<ID=NON_REF,...>`.
  * FORMAT `MIN_DP` ("Minimum DP observed within the GVCF block") and `SB` (Number=4, Integer, "Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.") (`H/utils/variant/GATKVCFHeaderLines.java:129,132`).
  * For ploidy 2 only: FORMAT `PGT`, `PID` (lines 130-131) and `PS` ("Phasing set (typically the position of the first variant in the set)", `HJ/variant/vcf/VCFStandardHeaderLines.java:168`).
  * INFO `END` ("Stop position of the interval", `VCFStandardHeaderLines.java:172`).
  * INFO `RAW_MQandDP` (Number=2, Integer, "Raw data (sum of squared MQ and total depth) for improved RMS Mapping Quality calculation. Incompatible with deprecated RAW_MQ formulation.", `GATKVCFHeaderLines.java:172`).
  * One `##GVCFBlock<lo>-<hi>=minGQ=<lo>(inclusive),maxGQ=<hi>(exclusive)` per band (`GVCFBlockCombiner.java:101-107`).
    Sorted as strings: with wgsextract's bands this is `0-10, 10-20, 20-30, 30-60, 60-100`. The default bands sort lexicographically: `0-1, 1-2, 10-11, …, 19-20, 2-3, 20-21, …`.
* Kept: FILTER `LowQual` (always declared, never used in GVCF), `InbreedingCoeff`, `MLEAC`, `MLEAF`, `BaseQRankSum`, `MQRankSum`, `ReadPosRankSum`, `ExcessHet`, `DP`, and FORMAT `AD`, `DP`, `GQ`, `GT`, `PL`.
  rgatk's constant lists (`R/vcf_out.rs:30-58`) need a GVCF variant.

### 1.7 Records: what a GVCF line looks like
* Reference block: `chr POS . <REF base at POS> <NON_REF> . . END=<end> GT:DP:GQ:MIN_DP:PL 0/0:<medianDP>:<GQ>:<minDP>:<minPLs>`.
  ID, QUAL and FILTER are `.`. INFO holds only END: `toVariantContext` clears the attributes (`GVCFBlock.java:49-58`).
* Variant record: `GT:AD:DP:GQ:PL:SB`, or `GT:AD:DP:GQ:PGT:PID:PL:PS:SB` when phased (htsjdk: GT first, then keys sorted).
  INFO: `BaseQRankSum, DP, ExcessHet, MLEAC, MLEAF, MQRankSum, RAW_MQandDP, ReadPosRankSum`, sorted. The rank sums appear only when computable, as in VCF mode.
  The ALT list ends with `<NON_REF>`. There is no FILTER (`.`).

### 1.8 `GVCFWriter` / `GVCFBlockCombiner` / `HomRefBlock`
`H/utils/variant/writers/GVCFWriter.java` (`add` → `submit` → write the finalized items; `close` → `signalEndOfInput` flushes the last block), `GVCFBlockCombiner.java`, `GVCFBlock.java`, `HomRefBlock.java`.
* Partitions (`parsePartitions`, 62-88): `[0,b1), [b1,b2), …` and, if the last bound ≤ 99, `[last, 100)`. With wgsextract's bands: `[0,10) [10,20) [20,30) [30,60) [60,100)`.
* `submit(vc)` (180-210):
  1. Exactly one genotype is required.
  2. If a block is open and `!block.isContiguous(vc)`, the block is emitted. `isContiguous` = `vc.withinDistanceOf(block, 1)` = same contig and overlapping `[blockStart-1, blockEnd+1]` (`GVCFBlock.java:96-98`, `HJ/samtools/util/Locatable.java:53-56`). This **breaks blocks at `-L` gaps and contig changes.**
  3. A record is a "ref site" iff (`GT` hom-ref, or no-call with `PL[0]==0`) **and** it has `<NON_REF>` **and** it is biallelic. Anything else is "variant", including a 0/0 call with real alts and the NON_REF→0/0 PL-zero call of §1.3.
  4. A variant emits the open block, sets `nextAvailableStart = vc.getEnd()` and its contig, and is emitted as is.
  5. A ref site goes to `addHomRefSite` (115-138). If `nextAvailableStart != -1`, the same contig, `vc.start <= nextAvailableStart` and `vc.end <= nextAvailableStart`, the site is **dropped**. Otherwise the marker is reset to -1.
     **Quirks:**
     * Ref sites inside an emitted deletion are dropped. The deletion record's POS is the padding base, which is the call itself.
     * The marker holds only the **last** variant's end. A SNP called inside a deletion moves it back, so the ref sites after the SNP but still inside the deletion start a new block.
     * The marker persists across regions, so a deletion called at the end of region *i* drops ref sites at the start of region *i+1*.
  6. A ref site merges into the open block iff `withinBounds(min(GQ,99))` of the block's band, the ploidy is equal, and the PL lengths are equal (140-145). Otherwise the open block is emitted and a new one starts. The new block's band comes from `min(GQ,99)` (`createNewBlock`, 155-170; a missing GQ counts as 0).
     **A block is therefore a maximal run of contiguous ref sites whose per-site GQ falls in one band.**
* `HomRefBlock` (`HomRefBlock.java`):
  * `minPLs` = element-wise min of the sites' PLs. The starting genotype's array is mutated in place (56, 131); this is harmless in HC.
  * **Block GQ = `calculateGQFromPLs(minPLs)`**, recomputed on every add (64, 153). This is *not* the min of the per-site GQs, and it can fall below the band's lower bound.
  * `DPs` = every site's `max(DP,0)` (`GVCFBlock.java:35`, `HomRefBlock.java:157-159`).
  * Output (`createHomRefGenotype`, 74-104):
    * `GT` = ploidy × REF of the first site (unphased);
    * `PL` = minPLs; `GQ` = min-PL GQ (capped at 99 by the encoder);
    * `MIN_DP` = `Collections.min(DPs)`;
    * `DP` = `(int) Math.round(MathUtils.median(DPs))`. The median is commons `Median` (LEGACY) over doubles: for an even count, `lower + 0.5*(upper-lower)`, then Java round-half-up. For ints this equals `floor(mid + 0.5)`.
  * `--floor-blocks`: GQ = the band's lower bound, no PL and no MIN_DP; DP is still written.
  * The record is a copy of the first site's VC (REF base, `<NON_REF>`) with `stop = end` and `END = end` (`GVCFBlock.java:49-58`).
* Index: htsjdk's on-the-fly tabix uses `vc.getEnd()`, which for blocks is END. rgatk's writer indexes with `vc.end` (`R/vcf_out.rs:571-585`), so block VCs must carry `end = END`.

### 1.9 Interleaving of calls and blocks
Output order is genomic. Within a region, the list is per position (left flank, then variant span, then right flank). A call replaces the ref record at its start, and ref records it overlaps are dropped by the combiner.
Block boundaries fall:
* before every variant record (it flushes);
* at the first ref site after `nextAvailableStart`;
* at every band change;
* at `-L` gaps and contig changes;
* at end of input.

Region boundaries are **not** block boundaries: one block can span many inactive regions.

### 1.10 Output naming
HC has no GVCF-specific naming. `GATKVariantContextUtils.createVCFWriter` (`GATKVariantContextUtils.java:95-130`) uses htsjdk's extension-based type: `.g.vcf.gz` → BGZF + `.tbi` (`--create-output-variant-index` defaults to true), `.g.vcf` → plain text.
The `.g.vcf` extension only matters to `IndexFeatureFile` (`H/tools/IndexFeatureFile.java:62,113`).
rgatk's `output_kind` (`R/vcf_out.rs:319-355`) already gives the right type.

---

## 2. The random generator in GVCF mode

* There is one JVM-wide `java.util.Random(47382911)` (`H/utils/Utils.java:52-56`); see walker report §2.
* In normal VCF mode there are two consumers: the positional downsampler (`nextInt`, while reads are pulled) and `QualByDepth.fixTooHighQD` (`nextGaussian`, when a region is applied).
* **In GVCF mode `QualByDepth` is removed from the annotation set (§1.2), so the only consumer left is the downsampler.** None of the following draw: `ReferenceConfidenceModel`, `GVCFBlockCombiner`, `HomRefBlock`, `StrandBiasBySample`, `RMSMappingQuality` raw, phasing.
  A grep for `getRandomGenerator|getRandomDataGenerator|new Random(|Math.random|ThreadLocalRandom` over `H/` finds only `QualByDepth` among annotators, plus downsampling, test utils and unrelated tools.
  Contamination downsampling (Well19937c) is off by default.
* The downsampler draws exactly as in VCF mode. Activity, regions and the read stream are unchanged (§1.1), and `finalizeRegion` on inactive regions works on copies and draws nothing.
* **Consequence for `R/par.rs`.** The reader-waits-for-ordered-stage rule (`SharedRandom::reader`) exists only so that the downsampler's draws interleave correctly with QD's ordered draws. In GVCF mode the ordered stage never draws.
  The reader can own the generator outright, with no waits. Recommend a mode flag ("reader-only RNG") rather than a separate code path; that also keeps `-ERC NONE` unchanged.
  If a future `-A QualByDepth` request ever came through, GATK still strips it in GVCF mode (`filterReferenceConfidenceAnnotations`), so the flag can depend on `-ERC` alone.

---

## 3. Per-region pure work vs. ordered state

**Pure per region, on workers:**
* inactive and no-variation regions: finalize, filter, LIBS pileups, ref-model records;
* active regions: everything rgatk already does, plus NON_REF genotyping, raw MQ/SB annotations, phasing, the three-section ref model, and the `containsCalls` fallback.
  This holds as long as the region has **no `Deferred` event** (an event with `*`, `R/call_region.rs:64-76`).

**Ordered (calling thread, region order):**
1. The upstream-deletion queue (already in `R/output_stage.rs`). In GVCF mode it is fed by every call's NON_REF pseudo-deletion as well (§1.3 step 4).
2. `Deferred` regions. The `*` decision can change:
   * whether the event becomes a call;
   * `containsCalls`, which switches between "flanks + variant span" and the "whole region" fallback, with different read sets;
   * phasing of the *other* calls in the region (`phaseCalls` runs over all of them);
   * the call-start positions, which decide where `doIndelRefConfCalc` runs and so **which position first fills each read's indel cache** (§1.4.4).

   So for a `Deferred` region the ordered stage should run the tail itself: genotype the `*` events → `containsCalls` → phasing → ref model of the variant span (and the fallback). Such regions are rare.
   The region stage can still precompute the flanks, which do not depend on the calls (except through `containsCalls`), and the per-position SNP GLs/AD/DP of the variant span, which depend only on the realigned reads. The indel counts cannot be precomputed.
3. The GVCF combiner state: the open block and `nextAvailableStart`/contig.

**Making the combiner cheap.** Writing one `VariantContext` per base and running them through a single thread would cost about 3·10⁹ items for a genome. Instead:
* Workers emit compact per-position ref records (ref base, GQ, PLs, DP), or better, **pre-combined runs**. Inside a region a block is just a maximal same-band contiguous run (§1.8), and that does not depend on prior state, except:
  * (a) the region's first run, which may merge with the carried open block (same band, contiguous, same ploidy and PL length);
  * (b) the region's leading ref sites at positions ≤ the carried `nextAvailableStart`, which are dropped.

  So workers keep per-site detail for the region's head up to the longest possible reach of an earlier call. Bounding this is easy: no call can end beyond the previous region's padded span, so ≤ 100 + region bases. Workers summarise the rest as runs carrying `minPLs`, a DP multiset (a counting map is enough for the exact median), and the start/end positions.
* The ordered stage then replays the head site by site and splices in the runs.
* A region with no reads is a single run (PL all 0, GQ 0, DP 0) and needs no pileup work at all. This is the common case for unplaced/decoy contigs and N stretches in a whole-genome `-L` BED.
* Thread-count invariance follows, because all ordered decisions are made in region order.

Throughput note: GATK notes that the ref model dominates GVCF runtime (`ReferenceConfidenceModel.java:234`). In rgatk this work is on the workers, and so is the new work on inactive regions, which `R/run.rs:117-128`'s `bypass` currently skips. Inactive regions must stop bypassing the workers in GVCF mode, except for the no-read fast path.

---

## 4. Number formatting specific to GVCF records

* QUAL: htsjdk `formatQualValue` = `String.format("%.2f")` with a trailing `.00` cut (`HJ/variant/variantcontext/writer/VCFEncoder.java:204-210`).
  GVCF emits very low-quality calls, so **`0`** (QUAL < 0.005) and `0.01`-style values appear. Blocks have `.`.
* `MLEAF` for NON_REF is `0.0` → `formatVCFDouble` → `0.00` (`VCFEncoder.java:261-285`: |d|<1e-20 → `0.00`; <0.01 → `%.3e`; <1 → `%.3f`; else `%.2f`). `MLEAC` includes the trailing `0`.
* `RAW_MQandDP` is a single String `"%d,%d"` (long values), not a list.
* `SB` is 4 ints.
* `END`, `MIN_DP` and `PS` are ints. `PID` is `"<pos>_<REF>_<ALT0>"` built from display strings (ALT0 may be `*`). `PGT` is the literal `"0|1"`/`"1|0"`.
* GT uses `|` for phased genotypes, including `0|0`/`1|1` group members; blocks are unphased `0/0` or `0`.
* GQ: the encoder writes `min(GQ, 99)` (`IntGenotypeFieldAccessors.java:83`). This matters for blocks and ref sites, whose model GQ can exceed 99.
* Block DP uses Java `Math.round` on the commons median (round half up: 10.5 → 11).
* `PL` of a block is the element-wise min, which may not be a valid normalised PL vector (it may lack a 0). That is fine and written as is.
* Rank sums `%.3f` (can print `-0.000`), `ExcessHet`: same code as VCF mode.
* FORMAT key order: `GT` then sorted (`AD:DP:GQ:MIN_DP:PGT:PID:PL:PS:SB`, using whichever keys are present).

---

## 5. GenotypeGVCFs on one single-sample GVCF (short; a fuller report should follow)

Command as in §0.2. Code: `H/tools/walkers/GenotypeGVCFs.java`, `GenotypeGVCFsEngine.java`, `ReferenceConfidenceVariantContextMerger.java`.
* **Traversal**: without `-all-sites` or `--force-output-intervals` it is by variant (`GenotypeGVCFs.java:284-286`; `H/engine/VariantLocusWalker.java:129-150`).
  `apply(loc = the record's span, variants = [that record])` runs once per GVCF record, in order, on one thread. **Each record is processed independently.** There is no cross-record merging: no `*` from upstream deletions, since that needs by-locus mode.
* **Annotations**: the default group is `StandardAnnotation` only (`GenotypeGVCFs.java:254-257`), so not `DepthPerSampleHC` or `StrandBiasBySample`.
  The engine has `useRaw=false` and `keepCombined=false` (292). `keepSB` is false (301), so `SB` is removed from the genotypes on output (`GenotypeGVCFsEngine.java:454-456`).
* **Per record** (`callRegion` 124-139 → `regenotypeVC` 148-197):
  1. `merger.merge([vc], loc, refBase, removeNonRefSymbolicAllele=true, …)` (`ReferenceConfidenceVariantContextMerger.java:128-220`): drops `<NON_REF>` and subsets PLs/AD.
     It re-parses every non-reducible numeric INFO value through the input header's type (`addReferenceConfidenceAttributes` 453-511, `parseNumericInfoAttributeValue` 513-540). With one sample the parsed value is stored as is (374).
     So rank sums become `Double`s and are **re-formatted by `formatVCFDouble`**: `-0.552` → `-5.520e-01`, `1.234` → `1.23`, `0.004` → `4.000e-03`. `RAW_MQandDP` is collected as reducible data.
     `DP` becomes `String.valueOf(depth)`, where `depth` = INFO DP, or else the MIN_DP/DP sum (`calculateVCDepth` 353-361).
  2. Reference blocks are not variant after NON_REF removal → `result = originalVC` → not polymorphic → `null` (not written).
  3. Variant records with `DP > 0` → `calculateGenotypes` with a `MinimalGenotypingEngine` (`createMinimalArgs` 373-382):
     * default `stand-call-conf 30`, `EMIT_VARIANTS_ONLY`, `PREFER_PLS`, `annotateAllSitesWithPLs=false`;
     * `forceKeepAllele` = `annotateAllSitesWithPLs` = false (`MinimalGenotypingEngine.java:63-65`), so implausible alleles are now dropped and QUAL < 30 sites are dropped;
     * **QUAL is recomputed** by the same `AlleleFrequencyCalculator` (default pseudocounts: het 0.001, indel 1.25e-4, sd 0.01), from the GVCF's **integer PLs** after NON_REF subsetting, not from read likelihoods.
  4. Then `isProperlyPolymorphic`, `addGenotypingAnnotations` (MLEAC/MLEAF recomputed), `finalizeAnnotations` (RAW_MQandDP → `MQ`, `"%.2f"`, `RMSMappingQuality.java:144-196`), `reverseTrimAlleles`, and allele-indexed FORMAT subsetting (159-171).
  5. `annotateContext(vc, features, ref, likelihoods=null, all)` (186-190). With no likelihoods:
     * AC/AF/AN are computed;
     * FS/SOR come from the genotypes' `SB`;
     * QD = QUAL / AD-based depth;
     * ExcessHet is recomputed;
     * rank sums, MQ and DP keep their merged values.
  6. `cleanupGenotypeAnnotations` (440-497): MIN_DP → DP, SB removed, `PGT` set to `1|1` for hom-var.
* **Random generator**: a fresh JVM, so a fresh `Random(47382911)`. **The only consumer is `QualByDepth.fixTooHighQD`** (QD ≥ 35 → `30 + 3·nextGaussian()`, `QualByDepth.java:50-54, 103-109`), drawn in output order. There are no reads, so there is no downsampler.
  A parallel port can regenotype records anywhere and draw the QD values in record order in an ordered stage.
* **Output header** (`setupVCFWriter`, 394-421):
  * the input header lines, minus `##GVCFBlock*` (399);
  * the tool's own `##GATKCommandLine`/`##source` (the HaplotypeCaller ones are kept, since their IDs differ);
  * the non-raw annotation lines (MQ, QD, FS, SOR, AC/AF/AN, …), `MLEAC`/`MLEAF`, FORMAT `RGQ`, INFO `DP`, FILTER `LowQual`;
  * samples in a `TreeSet`.
  `##ALT=<NON_REF>`, `END`, `MIN_DP`, `RAW_MQandDP` and `SB` lines are carried over from the input.
* To verify in the fuller report:
  * phasing after the `PREFER_PLS` re-call: the copied genotypes keep `phased=true`, but the alleles are re-derived in canonical order, so `1|0` may become `0|1`;
  * `subsetAlleleSpecificFormatFields` on `SB` (Number=4);
  * the merger's `generatePL` and AD subsetting;
  * the `GATKVariantContextUtils.isSpanningDeletionOnly` drop (`GenotypeGVCFs.java:326-329`).

---

## 6. Synthetic test cases, and a proposed order of work

Fixtures should follow the existing pattern: a hand-built SAM/FASTA (`scripts/gen-hc-pileup-fixtures.py` style), GATK expectations from a jsh oracle section (`scripts/oracle/hc-*-fixtures.jsh`), and an end-to-end gate (`scripts/gate/hc-vcf.sh` → a new `hc-gvcf.sh`) that diffs rgatk against GATK at 1 and N threads.

### 6.1 Test cases (each names the branch it exercises)
**CLI / header / writer**
1. `-ERC GVCF` with default bands: 65 `##GVCFBlock` lines in string order; ALT/END/MIN_DP/SB/RAW_MQandDP present; AC/AF/AN/FS/SOR/QD/MQ absent; PGT/PID/PS present for ploidy 2 and absent for ploidy 1; `##GATKCommandLine` shows `--emit-ref-confidence GVCF` and 30.0 for the calling threshold.
2. wgsextract bands `-GQB 10 -GQB 20 -GQB 30 -GQB 60`: 5 band lines, command-line display, partition `[60,100)` added.
3. Band errors: `-GQB 100` as the last value (no extra band), `101`, `0`, `20 10`, `10 10`, `-GQB null` (empty), `--floor-blocks` without `-ERC`, `--dont-genotype` with GVCF, a two-sample BAM. Check the messages and that no output is left behind.
4. `.g.vcf.gz` → BGZF + `.tbi` whose bins use END; `.g.vcf` → plain text.

**Reference model, no variation**
5. A contig with no reads, both under `-L` and over a whole contig: one block, `DP 0, GQ 0, MIN_DP 0, PL 0,0,0` (haploid `0,0`), REF = first base, including `N`.
6. Flat all-ref coverage with depth steps across band edges (9/10, 19/20, 59/60, ≥99). Also an even-length DP list whose median is `.5` (round half up) and a block GQ (from min PLs) below the band floor.
7. Base qualities 6 vs 7 (the skip threshold is 6, not 10); quals ≥128; deletions in the pileup (Q30, non-ref); bases next to insertions or soft clips (alt in isActive, ref here).
8. Overlapping mates (quality correction changes DP), and paired reads with soft clips (reverted, counted as mismatches).
9. Indel informativeness: reads ending <10 bp past the position; a homopolymer/STR where a shifted alignment costs ≤ baseline; >40 informative reads (cap); reads with D in the CIGAR (gap path); a read with I/D *and* a leading soft clip (offset quirk); a read whose first query is within 10 bp of the padded-span end (empty cache).
10. GQ > 99 at a site and in a block (encoder cap).
11. `-L` with a gap (block break), abutting intervals (merged), an interval ending at the contig end, two contigs (flush at contig change), and a BED (0-based) interval file.
12. Haploid run: GT `0`, 2 PLs, ploidy-1 indel PLs.
13. One long all-ref stretch covering many inactive regions → one block across region boundaries.

**Calls in GVCF**
14. Het SNP: `<NON_REF>` last, `AD x,y,0`, 6 PLs, `MLEAC=1,0`, `MLEAF=0.500,0.00`, RAW_MQandDP, SB; QUAL slightly different from VCF mode (NON_REF in the AF calc with the indel pseudocount); the previous block ends at POS-1.
15. A low-quality het that VCF mode drops (QUAL < 30) is emitted; one with QUAL that prints as `0`.
16. A multi-allelic event with one implausible allele: kept (`forceKeepAllele`) with `MLEAC 0`, no reverse trim, long REF.
17. A site whose best genotype contains NON_REF (e.g. reads supporting a third, unassembled allele): GT `0/0`, all-zero PL, GQ 0, written as a variant record.
18. A 0/0 call with a plausible alt (variant record GT 0/0).
19. A region whose only calls are `./.`: the calls disappear and the whole region becomes blocks.
20. Calls in the middle of an active region: left flank / variant span / right flank, each from its own read set. Include a poorly modelled read (dropped from the variant-span pileup), a realigned read near an adaptor boundary (LIBS drop), and flank reads clipped to the flank's padding.
21. Deletion: ref sites inside it are dropped and the next block starts at END+1. Also a deletion at the end of region *i* reaching into region *i+1*, and a SNP inside a deletion (the marker reset starts a block inside the deletion).
22. `*`: a `[REF,*,<NON_REF>]` site (emitted in GVCF, dropped in VCF); a `*` made non-spurious only by the NON_REF pseudo-deletion of the call just before it; a spurious `*` that leaves REF+`<NON_REF>` only (it becomes a block site, maybe with a multi-base REF).
23. Six real alt alleles (the max-alt check counts NON_REF).
24. Phasing (ploidy 2): two hets on one haplotype (`0|1`, `0|1`, same PID/PS); on opposite haplotypes (`0|1`/`1|0`, GT reversed); a hom-var on all alt haplotypes (`1|1`); an unphasable triple (the region's phasing is dropped); a call whose alleles were extended and match no event (not phased); a group whose first call's ALT0 is `*` (PID ends in `_*`).
25. Downsampling (>50 reads at one start): the draw sequence equals VCF mode's downsampler draws; no QD anywhere.
26. Threads 1 vs N byte-identical, including a `Deferred` region and a deletion that crosses a region boundary.

**GenotypeGVCFs**
27. Run on the outputs of 14-24: QUAL recomputed and sites < 30 dropped; implausible alleles dropped and trimmed; MQ from raw; rank sums in `formatVCFDouble` form (`%.3e` for negatives); FS/SOR from SB; SB removed; AC/AF/AN; `PGT 1|1` for hom-var; blocks not written; haploid GT; QD ≥ 35 jitter draws in record order (several such sites).

### 6.2 Proposed order of work
1. **CLI and output plumbing**:
   * accept `-ERC GVCF`, `-GQB` (replace semantics, validation, display) and `--floor-blocks`;
   * the GVCF header;
   * `GVCFBlockCombiner`/`HomRefBlock` as a pure state machine over (ref-site | variant) items;
   * END-aware index entries.
   Unit-test the combiner on synthetic item streams against a jsh oracle that drives GATK's `GVCFWriter` directly (tests 1-4, plus the combiner rules of 6, 10, 11, 21).
2. **Ref model for no-variation regions**:
   * `calcGenotypeLikelihoodsOfRefVsAny` with `readsWereRealigned` and mbq 6;
   * LIBS pileups over the finalized region;
   * indel informativeness with exact cache semantics;
   * the indel PL cache and worst-GQ choice.
   jsh fixtures per position (tests 5-9, 12, 13).
3. **Traversal**: send inactive regions to the workers (with a no-read fast path) and add the reader-only RNG mode in `par.rs`. Gate: whole-contig GVCF on a region set with no calls, at 1 and N threads (test 25).
4. **NON_REF genotyping**:
   * median NON_REF likelihoods;
   * the symbolic-allele pseudocount;
   * `forceKeepAllele`, the -0.0 threshold, `annotateAllSitesWithPLs`;
   * the NON_REF→0/0 branch in `makeGenotypeCall`;
   * MLEAC with NON_REF, and the NON_REF pseudo-deletions.
   Reuse the existing calling fixtures with `<NON_REF>` added (tests 14-18, 22, 23).
5. **Annotation set**: drop QD/FS/SOR/ChromosomeCounts; add raw MQ and SB.
6. **Variant-region ref model**: the flanks (trimmer flank regions), the variant span from the realigned and filtered reads, call insertion, the `containsCalls` fallback (tests 19-21).
7. **Physical phasing** (test 24).
8. **Ordered stage**: `Deferred` regions run their tail in order; head replay plus run splicing for the combiner; thread-count invariance (test 26).
9. **Real-data gate**: wgsextract's exact command lines (ploidy 2 with a BED `-L`, ploidy 1 over chrM) on a chr20 slice and chrM, compared with GATK.
10. **GenotypeGVCFs**: write the fuller recon, then the port (test 27). It is per-record pure, with QD drawn in order.

### 6.3 Biggest risks for exact matching
1. **Indel-informativeness cache** (§1.4.4): a per-read bitset computed at the first query position, whose placement depends on call starts and section boundaries; empty-cache cases; the soft-clip/indel offset quirk.
2. **Three read sources in active regions** (§1.4.1): flank reads clipped to the flank padding, realigned reads minus poorly-modelled ones in the variant span, and the whole-region fallback; LIBS on realigned reads (adaptor drop, re-sort).
3. **`<NON_REF>` numerics** (§1.3):
   * commons-math LEGACY median interpolation;
   * the indel pseudocount for the symbolic allele (QUAL, MLEAC);
   * keep-all-alleles with no reverse trim;
   * the NON_REF-best → 0/0 all-zero-PL rule;
   * NON_REF pseudo-deletions that change `*` decisions.
4. **Physical phasing** (§1.3 step 7): new code with order-sensitive group building, GT reversal, abandon rules and event/allele matching after allele extension.
5. **Combiner state across regions** (§1.8, §3):
   * the `nextAvailableStart` drop/reset quirk;
   * min-PL block GQ and round-half-up median DP, with the GQ cap at write time;
   * blocks spanning many regions while inactive regions stop being bypassed, without disturbing the downsampler sequence.
