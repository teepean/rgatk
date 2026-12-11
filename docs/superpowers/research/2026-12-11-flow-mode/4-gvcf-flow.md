# 4. `--flow-mode ADVANCED` combined with `-ERC GVCF`

Scope: what changes in the reference-confidence model, the GVCF records and blocks, the GVCF annotations and the header when `--flow-mode ADVANCED` is added to `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60 --sample-ploidy {1,2}`. The baseline is normal-mode GVCF as rgatk implements it today (main `aa72fa3`; the GVCF recon is `docs/superpowers/research/2026-12-10-haplotypecaller-gvcf/gvcf-mode.md`, called "the GVCF recon" below).

Path prefixes:
* `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/`.
* `R/` = `crates/rgatk-hc/src/` at `aa72fa3`.

Short names used in citations:

| short | file |
|---|---|
| RCM | `H/tools/walkers/haplotypecaller/ReferenceConfidenceModel.java` |
| HCE | `H/tools/walkers/haplotypecaller/HaplotypeCallerEngine.java` |
| HC | `H/tools/walkers/haplotypecaller/HaplotypeCaller.java` |
| HCAC | `H/tools/walkers/haplotypecaller/HaplotypeCallerArgumentCollection.java` |
| ABCAC | `H/tools/walkers/haplotypecaller/AssemblyBasedCallerArgumentCollection.java` |
| ABCU | `H/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java` |
| HCGE | `H/tools/walkers/haplotypecaller/HaplotypeCallerGenotypingEngine.java` |
| FBALE | `H/tools/walkers/haplotypecaller/FlowBasedAlignmentLikelihoodEngine.java` |
| DGM | `H/tools/walkers/genotyper/DRAGENGenotypesModel.java` |
| GLCD | `H/tools/walkers/genotyper/GenotypeLikelihoodCalculatorDRAGEN.java` |
| AL | `H/utils/genotyper/AlleleLikelihoods.java` |
| AF / AFHC | `H/tools/walkers/haplotypecaller/AlleleFiltering.java` / `AlleleFilteringHC.java` |

Hand-offs to the other sections are marked **[→ front end]**, **[→ assembly/allele filtering]** or **[→ likelihood/genotyping]**.

### 4.0 Summary

1. The reference-confidence model is built with `flowBasedModel = true` **and** with `useSoftClippedBases = false`. The second flag comes from `--override-fragment-softclip-check true` in the STANDARD mode table that ADVANCED inherits (HCAC:346, HCE:316). The GVCF recon §1.4.6 lists only the first.
   Together they make three changes: deletion quality is read from the next read base, a deletion with quality ≤ 6 is skipped, and bases outside the read's original (pre-revert) alignment are skipped.
2. All three apply to **every** reference-confidence section: inactive regions, flanks, no-variation fallbacks and variant spans. The reason is that `makeReferenceConfidenceVariantContext` hard-codes `readsWereRealigned = true` (RCM:280), even where the reads were never realigned.
3. The reads feeding the model change upstream: MQ 1–19 reads are kept, no low-quality tails are clipped (mbq 0, so `minTailQuality` is −1), all soft clips are reverted with `os`/`oe` tags, and the flow engine's dynamically disqualified reads are dropped from the variant span.
   The model's own base-quality threshold stays 6 (RCM:87, 280). `--min-base-quality-score 0` does **not** reach it.
4. Genotyping with `<NON_REF>` uses the same `<NON_REF>` likelihood algorithm (AL:977-1008). Three things are new:
   * the DRAGEN FRD model (`--apply-frd true`) runs with `<NON_REF>` as a full allele;
   * allele filtering removes alleles before genotyping, so those sites end up in reference blocks;
   * GVCF variant records gain four INFO keys, and the header gains their four INFO lines.
5. No argument is set both by the flow table and by the GVCF adjustments, so there is no ordering conflict. `##GATKCommandLine` records the **pre-mode** argument values.
6. A likely crash: `AlleleFilteringHC` reads `pls[2]` from a two-genotype PL array at ploidy 1 (AFHC:61-67). This would hit the wgsextract ploidy-1 parts (chrM, male X/Y) in flow mode. Verify it with the GATK oracle before planning around it.

### 4.1 `ReferenceConfidenceModel` with the flow flags

#### 4.1.1 How the model is built

`HCE:310-317`:
```java
boolean isFlowBased = (likelihoodEngineImplementation == FlowBased) || (... == FlowBasedHMM);
referenceConfidenceModel = new ReferenceConfidenceModel(samplesList, readsHeader,
        hcArgs.indelSizeToEliminateInRefModel,        // 10 (HCAC:141), not in the flow table
        hcArgs.standardArgs.genotypeArgs.numRefIfMissing,
        hcArgs.refModelDelQual,                       // 30 (ABCAC:202, RCM:81), not in the flow table
        !hcArgs.overrideSoftclipFragmentCheck,        // flow STANDARD sets override=true (HCAC:346) -> FALSE
        isFlowBased);                                 // STANDARD sets engine FlowBased (HCAC:349) -> TRUE
```
The fields are stored at RCM:160-162. The class has exactly three behavioural uses of them, at RCM:417, RCM:420 and RCM:464 (checked with grep). Nothing else in the class branches on flow.

#### 4.1.2 `calcGenotypeLikelihoodsOfRefVsAny` (RCM:399-436), per pileup element `p`

```java
final byte qual = p.isDeletion() ? getDeletionQuality(p, refBase, readsWereRealigned) : p.getQual();   // 416
if ( (qual <= minBaseQual) && (flowBasedModel || !p.isDeletion())) continue;                          // 417
if (!useSoftClippedBases && readsWereRealigned){                                                        // 420
    int loc = pileup.getLocation().getStart();
    if ((getOriginalSoftStart(p.getRead()) > loc) || (getOriginalSoftEnd(p.getRead()) < loc)) continue; // 423-424
}
readCount++;                                                                                            // 428
applyPileupElementRefVsNonRefLikelihoodAndCount(..., qual, ...);                                        // 429
```
The reference-model call site is `calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, BASE_QUAL_THRESHOLD = 6, null, true)` (RCM:280). The comparisons are on Java signed bytes.

**(a) Deletion quality** (`getDeletionQuality`, RCM:463-471; the javadoc is at 455-462, so the GVCF recon's "457-465" is off by a few lines):
```java
if (flowBasedModel && notInIsActive) {                    // notInIsActive = readsWereRealigned = true here
    if (read.getBase(p.getOffset()+1) == refBase)         // hmer deletion, assumed left-aligned
        return read.getBaseQuality(p.getOffset()+1);
}
return refModelDeletionQuality;                           // 30
```
* For a deletion element, `p.getOffset()` is the offset of the last read base **before** the deletion. In `AlignmentStateMachine.stepForwardOnGenome` (`H/utils/locusiterator/AlignmentStateMachine.java:270-276`), a D leaves `readOffset` unchanged; after an I it is the last inserted base.
  So `offset+1` is the first read base after the deletion, or the first inserted base for `…D…I…`. A read cannot end with D (`MalformedRead`, same file 240-241), so `offset+1` is within the read.
* `refBase` is the reference base at the current locus. It is upper case: `CachingIndexedFastaSequenceFile` upper-cases unless `preserveCase` is set, `H/utils/fasta/CachingIndexedFastaSequenceFile.java:30, 324`. rgatk's contig reference is also upper-cased (`R/regions.rs:58-60`).
  The test is plain byte equality: no IUPAC, and a lower-case or `N` read base never matches.
* Every locus inside a multi-base deletion has the same `offset`, so each deleted reference base is compared with the **same** next read base. Example: ref `C A G T`, read `C T` with `1M2D1M`. Locus A gives `T≠A` → 30, and locus G gives `T≠G` → 30.
  For ref `C A A A G` and read `C A A G` with `1M1D3M` (left-aligned), the deleted A is compared with read[1] = `A`, which is equal, so the quality is `quals[1]`.
* In variant spans the reads were realigned and left-aligned (`H/utils/read/AlignmentUtils.java:104` `leftAlignIndels`). In inactive and no-variation sections the reads keep the aligner's placement.
  If the aligner did not left-align an hmer deletion, the next base is not the hmer base and the quality falls back to 30.

**(b) Skip rule** (RCM:417): with `flowBasedModel` true, a deletion whose (next-base) quality is ≤ 6 is skipped like a base. In normal mode a deletion is never skipped, because its quality is the constant 30.
A skipped element adds nothing to `readCount`, `refDepth` or `nonRefDepth`, so DP and AD drop (`ReferenceConfidenceResult.getDP` = `refDepth + nonRefDepth`, `H/tools/walkers/haplotypecaller/ReferenceConfidenceResult.java:14-23`). Its read still counts in the indel test (see (d)).
A quality byte ≥ 128 is negative as a Java byte, so it is always skipped. The `& 0xFF` table lookups (`H/utils/QualityUtils.java:114-116, 174-176`) are never reached with such a value.

**(c) Original-soft-clip skip** (RCM:420-426, 438-452): `useSoftClippedBases` is false, so this check is **on** in every reference-model call. Positions use the pileup locus, 1-based.
* `os` = `inputRead.getStart()` and `oe` = `inputRead.getEnd()` of the read as it entered `finalizeRegion`, **before** `revertSoftClippedBases` (ABCU:1026-1033). These are its original aligned start and end, soft clips excluded.
  They are stored as real SAM attributes `os`/`oe` (Integer). They survive `ReadClipper` copies, `hardClipToRegion`, `AssemblyRegion.trim` and realignment, because `createReadAlignedToRef` does `originalRead.copy()` (`H/utils/read/AlignmentUtils.java:76`).
* An element is skipped when its locus is `< os` or `> oe`. That covers the formerly soft-clipped bases, which are now reverted to M, and **any** base that realignment moved outside the original span.
* A missing tag throws `GATKException("Attempt to read soft clip start that was not saved")` (RCM:439-440). In flow mode every read reaching the model went through `revertSoftClippedBases`, so the exception only fires with an extra `--dont-use-soft-clipped-bases` (see §4.5).
* The check comes **after** the quality skip and **before** `readCount++`, so skipped elements count nowhere in the SNP likelihoods, DP or AD.

The rest of `applyPileupElementRefVsNonRefLikelihoodAndCount` (RCM:473-500) is unchanged:
* `isAltAfterAssembly` = `base != refBase || isDeletion` (RCM:507-509).
* A deletion is alt. Its contribution uses the next-base quality `q`: `nonRef = log10(1-10^(-q/10))`, `ref = -q/10 + log10(1/3)`.
* Het terms use `approximateLog10SumLog10`, and `readCount*log10(ploidy)` is subtracted at the end.

**(d) Indel informativeness** (`calcNReadsWithNoPlausibleIndelsReads`, RCM:785-803, and the BitSet machinery at 594-768): **no flow branch, and no soft-clip or quality skip.**
It still excludes only `isBeforeDeletionStart`, `isBeforeInsertion` and `isDeletion` elements (RCM:789). In flow mode the formerly soft-clipped bases (now M), the unclipped low-quality tails, the MQ 1–19 reads and the deletions skipped in (b) all **still take part** in the indel test.
The per-read BitSet is computed at the read's first queried position (GVCF recon §1.4.4). In flow mode that position can be inside a reverted soft clip. Same algorithm, different inputs.

**(e) What does not change.**
* The indel PL cache (RCM:352-387).
* `getGLwithWorstGQ` (RCM:332-338).
* `addGenotypeData` (RCM:319-323).
* The pileup builder (`getPileupsOverReference`, ABCU:579-602).
* The overlap rule (RCM:241-253).
* The IDL cache clear (RCM:259-261).
* `BASE_QUAL_THRESHOLD` = 6.

#### 4.1.3 `isActive` (shared object, readsWereRealigned = false) [→ front end]

`HCE:694-698` calls the same method with `minBaseQual = hcArgs.minBaseQualityScore` (0 in flow mode) and `readsWereRealigned = false`:
* `getDeletionQuality` returns 30, because `notInIsActive` is false (RCM:464).
* The soft-clip check is off (RCM:420).
* The skip becomes `qual <= 0`, now also for deletions. A deletion has quality 30, so it is never skipped.

So in `isActive` the flow flag has **no effect** at the default `--reference-model-deletion-quality`; only mbq 0 matters. This agrees with the walker recon (`docs/superpowers/research/2026-12-05-haplotypecaller/walker-and-determinism.md:38, 140`).

### 4.2 Which reads reach the reference model in flow mode

Every reference-model section reads either the finalized region reads or the realigned genotyping evidence. The table runs in pipeline order.

| stage | flow ADVANCED | normal mode | GATK | rgatk today |
|---|---|---|---|---|
| walker read filter `MappingQualityReadFilter` | `--minimum-mapping-quality 1` → MQ ≥ 1 (MQ 255 still dropped by `MAPPING_QUALITY_AVAILABLE`) | MQ ≥ 20 | HCAC:358; HCE:463-470; [→ front end] | `R/filters.rs:12-14` const 20 |
| `finalizeRegion` soft clips | **all** reads reverted (`dontUse \|\| !(override=true \|\| …)` = false), each tagged `os`/`oe` | reverted only when `hasWellDefinedFragmentSize`, otherwise hard-clipped. Ultima single-end reads would be hard-clipped | ABCU:141-142, 1026-1033 | `R/finalize.rs:69-73`; no `os`/`oe` on `HcRead` (`R/reads.rs:41-65`) |
| `finalizeRegion` tail clip | `minTailQuality = (byte)(0-1) = -1`: `hardClipLowQualEnds` clips while `qual <= -1`, so only Java-negative (≥128) qualities | `≤ 9` clipped | HCE:295; ABCU:134, 144-145, 340; `H/utils/clipping/ReadClipper.java:239-242` | `R/finalize.rs:28-29` const 9 |
| `filterNonPassingReads` | `MQ < 1` (the walker filter already removed these), `unclippedLength < 10`, mate on another contig | `MQ < 20` | HCAC:359; HCE:1136-1153 | `R/region_assembly.rs:38-40, 315-331` const 20 |
| variant span only: poorly modelled reads | flow engine `filterPoorlyModeledEvidence` with `--enable-dynamic-read-disqualification-for-genotyping true`, `--dynamic-read-disqualification-threshold 10`; dropped reads go to `filteredEvidence` | PairHMM threshold | FBALE:114-119; `H/tools/walkers/haplotypecaller/ReadLikelihoodCalculationEngine.java:98-131`; AL:1351-1376; [→ likelihood/genotyping] | `R/gvcf/region.rs:383-390` (PairHMM path) |
| variant span only: realignment | unchanged (`realignReadsToTheirBestHaplotype`, read copies) | same | HCE:963-966 | `R/realign.rs:146` clones |
| flanks / fallback | finalized reads (clipped to the flank) + `filterNonPassingReads`; **disqualified reads are present here** | same | HCE:1078-1099 | `R/gvcf/region.rs:535-578` |

Flow-specific read transforms before the model:
* The `FlowBasedRead` objects built by the likelihood engine (FBALE:167-174) are **wrappers**. `AlleleLikelihoods` keeps the original `GATKRead` as evidence (FBALE:109), and the reference model reads that evidence. No flow base or quality rewriting reaches the model.
* One side effect: `new FlowBasedRead(read, …)` calls `read.convertToSAMRecord(null)`, which returns the **same** `SAMRecord` after `setHeaderStrict(null)` (`H/utils/read/FlowBasedRead.java:188-190`; `H/utils/read/SAMRecordToGATKReadAdapter.java:814-817`). It nulls the shared record's header but changes no bases, qualities or CIGAR.
  The model's `LocusIteratorByState` takes the header as an argument (ABCU:586), so this has no effect on output. **[→ likelihood/genotyping: confirm `applyAlignment`/`applyBaseClipping` do not write through to the record.]**
* `trimToHaplotype` clipping (FBALE:181-195) acts on the `FlowBasedRead` copy only.
* Any flow read transformer or filter applied by the walker before `finalizeRegion` is front-end scope. If one exists, `os`/`oe` reflect the transformed read. **[→ front end]**

Net effect on blocks: DP/MIN_DP rise from the MQ 1–19 reads and the unclipped tails. They fall wherever reverted soft clips sit, because those bases are skipped, and at deletions with a next-base quality ≤ 6. GQ moves in both directions.

### 4.3 Genotyping with `<NON_REF>` in flow mode

* **`<NON_REF>` likelihoods**: computed exactly as in normal mode.
  * `addNonReferenceAllele` → `updateNonRefAlleleLikelihoods` (AL:956-1008): per read, the median of the concrete-allele likelihoods strictly below the best.
  * When there are none it is the best likelihood (≥2 concrete alleles) or NaN (≤1).
  * It is called at HCGE:255-258, and again for annotations at HCGE:605-611.
  * The inputs differ: flow likelihoods, normalized with `symmetricallyNormalizeAllelesToReference = true` (FBALE:66, 114-116), after uncollapsing and `marginalize` (HCE:1046-1061) and after allele filtering. There is no flow-specific `<NON_REF>` code. [→ likelihood/genotyping]
* **FRD (`--apply-frd true`, HCAC:357)**: `genotypingModel = new DRAGENGenotypesModel(applyBQD=false, applyFRD=true, informativeReadOverlapMargin=2, maxEffectiveDepthAdjustment=0, dragstrParams=null)` (HCGE:76-78; defaults at ABCAC:214, HCAC:204). With `-ERC GVCF` the allele list passed in already ends with `<NON_REF>` (HCGE:255-261). As a result:
  * `calculateFRDLikelihoods` (GLCD:221-306) loops `fAlleleIndex` and `gtAlleleIndex` over **all** alleles, `<NON_REF>` included. `<NON_REF>` acts as a "foreign" allele that can raise the hom-ref and hom-alt genotype likelihoods. The hom-`<NON_REF>` genotype also gets an FRD value.
    The baseline is then replaced per genotype by `max(baseline, FRD)` (DGM:164-173). So GVCF-mode PLs for the REF/ALT genotypes can differ from VCF-mode PLs by more than the added columns.
  * `isIndel` for `<NON_REF>` is `length() != ref.length()` (GLCD:232), and `Allele.length()` of a symbolic allele is 0 (`reference/htsjdk/src/main/java/htsjdk/variant/variantcontext/SimpleAllele.java:254-256`). So `<NON_REF>` always counts as an indel, but this has no effect here:
    * `dragstrParams` is null, so `dragstrs` is null (HCGE:327-333);
    * so `api = FLAT_SNP_HET_PRIOR = 34.77` (DGM:76-88), the same value as the SNP prior.
  * The read set changes too. With FRD on, evidence is kept when its **soft-unclipped** span overlaps the event window ± 2 (HCGE:342-364, 194-197). FRD reads the engine's `filteredSampleEvidence` (the disqualified reads; DGM:107-126).
  * The ordering comparators can tie and rely on `List.sort` stability (DGM:127-128, 256-295). [→ likelihood/genotyping]
* **Read disqualification**: changes which reads are in the likelihoods. That changes `<NON_REF>` values, AD/DP of variant records and the variant span's reference sites (§4.2). There is no GVCF-specific branch.
* **Allele filtering** (`--filter-alleles true`, HCAC:343; HCE:927-941): runs before genotyping in both modes. Its GVCF-visible consequences [→ assembly/allele filtering]:
  * A removed allele produces no call. Its positions become reference sites computed from reads realigned to the **remaining** haplotypes, so they go into blocks instead of appearing as low-QUAL variant records. GVCF mode emits every call with QUAL ≥ 0, because `standardConfidenceForCalling = -0.0` (HCE:387-393).
  * If filtering leaves no called genotype, `containsCalls` is false and the whole region falls back to `referenceModelForNoVariation` (HCE:1009-1012).
  * "very weak candidates are filtered out in any case … even in the GVCF mode" (AF:198-204): the RPL ≤ 1 rule has no GVCF exemption.
  * `AlleleFilteringHC.getAlleleLikelihoodVsInverse` uses its own `IndependentSampleGenotypesModel`, not FRD, with the genotyping engine's ploidy model, and then reads `Math.min(pls[1]-pls[0], pls[2]-pls[0])` (AFHC:55-67).
    At `--sample-ploidy 1` the PL array has 2 entries, so this **should throw `ArrayIndexOutOfBoundsException`** for any region with an active allele. **Oracle check required** (§4.8 T12).
* **`calculateRefConfidence` precondition**: `calledHaplotypes.contains(refHaplotype)` (RCM:218) has to hold after uncollapsing. `uncollapseHmersInHaplotypes` keeps the reference haplotype's bases (`H/tools/walkers/haplotypecaller/LongHomopolymerHaplotypeCollapsingEngine.java:192-225`), so it should hold. [→ assembly: confirm Haplotype equality after uncollapse]

### 4.4 GVCF annotations and header in flow mode

**Annotation set.**
* `makeVariantAnnotations` (HC:235-242) adds `HaplotypeFilteringAnnotation` when `filterAlleles` is set (238-240), then applies the reference-confidence filter (HCE:264-279). That filter adds `StrandBiasBySample` and removes `ChromosomeCounts`, `FisherStrand`, `StrandOddsRatio` and `QualByDepth`. `HaplotypeFilteringAnnotation` survives.
* The engine is built with `useRaw = true` for GVCF (HC:264-265).
* No flow-aware annotation is in the default groups. The `annotator/flow/*` classes belong to `StandardFlowBasedAnnotation`, which is not a default HC group (HCE:284-286).

**INFO keys on GVCF *variant* records** (reference sites carry no INFO; blocks carry only END):

| key | value | where set | condition |
|---|---|---|---|
| `ASSEMBLED_HAPS` | `haplotypeLikelihoods.alleles().size()`: the haplotype count of the likelihoods **before** allele filtering, after uncollapsing (`preFilteringAlleleLikelihoods` = `readLikelihoods`, HCE:994; HCGE:539) | `H/tools/walkers/annotator/HaplotypeFilteringAnnotation.java:28-40`; jumbo path `H/tools/walkers/annotator/VariantAnnotatorEngine.java:401-407` | every annotated call |
| `FILTERED_HAPS` | `numberOfAlleles(before) - numberOfAlleles(after)` set on the pre-filter likelihoods | AF:78; same annotation | every annotated call (0 when nothing was filtered) |
| `SUSP_NOISY_ADJACENT_TP_VARIANT` | Flag | HCGE:271-273, positions from AF:207-211 | call start ∈ `suspiciousLocations` |
| `XC` | the string `"1"` (header type Integer) | event attribute `EventMap.java:131-132` (`H/utils/haplotype/`), copied to the call at HCGE:541-545 | the event came from a collapsed haplotype [→ assembly] |

INFO is written sorted by key (`reference/htsjdk/src/main/java/htsjdk/variant/vcf/VCFEncoder.java:145`, `TreeMap`). The new keys therefore fall as follows:
* `ASSEMBLED_HAPS` first;
* `FILTERED_HAPS` between `ExcessHet` and `MLEAC`;
* `SUSP_NOISY_ADJACENT_TP_VARIANT` after `ReadPosRankSum`;
* `XC` last.

A variant record that ends up biallelic `REF,<NON_REF>` with a hom-ref (or `./.` with PL[0]=0) genotype is absorbed into a block by `GVCFBlockCombiner.submit` (`H/utils/variant/writers/GVCFBlockCombiner.java:194-200`), and its INFO, these keys included, is lost. rgatk does the same (`R/gvcf/combiner.rs:520-535`).

**Header additions** (`HCE:526-571`; the lines come from `H/utils/variant/GATKVCFHeaderLines.java:251-252, 268-269`):
```
##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description="Haplotypes detected by the assembly region before haplotype filtering is applied">
##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description="Haplotypes filtered out by the haplotype filtering code">
##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=1,Type=Flag,Description="Indicates a locus where false positive allele might be affecting a true positive allele">
##INFO=<ID=XC,Number=1,Type=Integer,Description="Indicates longer hmer collapsing took place (this is a flow-based specific tag)">
```
* `XC` is added whenever `flowAssemblyCollapseHKerSize > 0 || == DETERMINE_COLLAPSE_THRESHOLD (-1)` (HCE:561-563). STANDARD sets -1 (HCAC:345), so the line is present **even if no region ever collapses**.
* `SUSP_NOISY_ADJACENT_TP_VARIANT`: HCE:565-567.
* `ASSEMBLED_HAPS` and `FILTERED_HAPS` come from the annotation engine (HCE:532; `VariantAnnotatorEngine.java:189`).
* Nothing else changes: `##ALT=<ID=NON_REF>`, the FORMAT set, `LowQual`, and `##GVCFBlock` stay as in normal mode. FRD and dynamic disqualification add no header lines. DRAGstr lines need `--dragstr-params` (HCE:573-575).
* At ploidy 1, `PGT`/`PID`/`PS` are absent as in normal mode (HCE:378-381, 551-555).
* rgatk's GVCF INFO table is `R/vcf_out.rs:120-131`. In the full-line sort it builds, `ASSEMBLED_HAPS` precedes `BaseQRankSum`, `FILTERED_HAPS` follows `ExcessHet`, `SUSP_…` follows `ReadPosRankSum`, and `XC` is last.

**`##GATKCommandLine` quirk.** `CommandLineProgram.parseArgs` captures `commandLine = parser.getCommandLine()` **before** `customCommandLineValidation()` applies the mode (`H/cmdline/CommandLineProgram.java:244-250`; HC:187-210).
GATK's line therefore shows `--flow-mode ADVANCED` next to the **pre-mode** values of every mode-controlled argument. For example: `--min-base-quality-score 10`, `--filter-alleles false`, `--apply-frd false`, `--likelihood-calculation-engine PairHMM`, `--override-fragment-softclip-check false`, `--minimum-mapping-quality 20`, `--mapping-quality-threshold-for-genotyping 20`.
rgatk records its own argv instead (`crates/rgatk/src/main.rs:172`), so this only matters if the line is ever compared. A port that "fixes" it to show the effective values would diverge.

### 4.5 Argument interactions: the mode table vs GVCF adjustments

Order of events:

| step | where | what |
|---|---|---|
| 1 | `H/cmdline/CommandLineProgram.java:244-245` | Barclay parses argv; `##GATKCommandLine` text frozen |
| 2 | HC:187-207 | dragen+flow together → `UserException`; `ModeArgumentUtils.setArgValues(ADVANCED + STANDARD pairs)` |
| 3 | `H/cmdline/ModeArgumentUtils.java:54-67` | each pair is set **only if not given on the command line** (`hasBeenSet`), ADVANCED pairs first, then STANDARD (`HCAC:370-375`, `ArrayUtils.addAll(own, parent)`) |
| 4 | HC:255-266 | `onTraversalStart`: annotations (+`HaplotypeFilteringAnnotation`, then the GVCF filter), annotation engine with `useRaw` |
| 5 | HCE:377-414 | `validateAndInitializeArgs`: GVCF sets `standardConfidenceForCalling = -0.0` and `annotateAllSitesWithPLs = true`; ploidy ≠ 2 → no physical phasing; `--dont-genotype` + GVCF refused; multi-sample GVCF refused |
| 6 | HCE:295 | `minTailQuality = mbq - 1` = −1 (post-mode mbq) |
| 7 | HCE:297, 435-458 | active-region genotyper: `min(4.0, -0.0)` |
| 8 | HCE:299; HCGE:76-78 | genotyping engine with FRD |
| 9 | HCE:310-317 | reference model with the flow flags |

The flow table sets 15 arguments: STANDARD (HCAC:341-350) and ADVANCED (352-360). The GVCF path sets three: `standardConfidenceForCalling`, `annotateAllSitesWithPLs` and `doNotRunPhysicalPhasing`. **The two sets do not overlap**, so neither wins over the other. `-ERC` is not in the mode table.
An explicit user value beats the mode for any table argument. Combinations worth knowing:
* `--flow-mode ADVANCED -ERC GVCF --dont-use-soft-clipped-bases`: reads are hard-clipped without `os`/`oe` (ABCU:141-142), but `useSoftClippedBases` is still false. The first unskipped pileup element in any reference section then throws `GATKException` (RCM:438-443).
* `--flow-mode ADVANCED -ERC GVCF --override-fragment-softclip-check false`: back to normal-mode soft-clip handling and no `os`/`oe` skip. Deletion quality stays flow.
* `--stepwise-filtering` with the FlowBased engine → `UserException` (HCE:341-344).

### 4.6 Determinism hazards specific to flow + GVCF

1. **`os`/`oe` provenance.** Both must be taken from the read as it enters `finalizeRegion`, before reversion, and carried unchanged through clipping, flank `trim`, realignment copies and the SW-failure path (`createReadAlignedToRef` returns the original read; `H/utils/read/AlignmentUtils.java:68-71`).
   Recomputing them from the current read (after realignment or clipping) gives different skips.
2. **Deletion offset semantics.** `offset+1` depends on LIBS's deletion offset (last base before the D, or the last inserted base). rgatk's `PileupElement.offset` already documents this (`R/pileup.rs:53-55`). The case `…I` directly before `D` and the case `D` directly before `I` must index the same base as Java.
3. **Signed-byte comparisons.** Quality ≥ 128 is skipped (RCM:417); tail clipping at −1 clips only those qualities.
4. **IDL cache first-query position.** The per-read informativeness BitSet is anchored at the first position where the read is queried (RCM:594-692). Flow mode adds reverted soft-clip bases and unclipped tails, so more reads reach their first query in previously absent positions. The cache is cleared per `calculateRefConfidence` call (RCM:259-261), as in normal mode.
5. **Allele-filtering iteration order** (AF:112-113, 149 `HashSet<Haplotype>`; `getIndependentSets`). Which alleles survive decides variant record vs. block, `containsCalls`, and therefore which read set (variant span or whole-region fallback) feeds the model. Haplotype hash = bases. [→ assembly/allele filtering]
6. **FRD sorting ties** (DGM:127-128, 256-295): stable `List.sort` over the evidence order plus the filtered-evidence order; FRD sums depend on it. [→ likelihood/genotyping]
7. **Flow likelihood thread pool** (`--flow-likelihood-parallel-threads 2`, FBALE:68-70, 197-…): one task per haplotype column. Nothing in the reference model depends on completion order, but the likelihood section should confirm there are no cross-task reductions. [→ likelihood/genotyping]
8. **`FlowBasedRead` header side effect** (§4.2): harmless as long as nothing downstream reads the record's own header.
9. **Static caches**: `indelPLCache` (RCM:99, 360-387) and the IDL transient attribute behave as in normal mode.

### 4.7 Delta table

| # | change | GATK location | rgatk today | work |
|---|---|---|---|---|
| 1 | reference model built flow-aware (`flowBasedModel`, `useSoftClippedBases = false`) | HCE:310-317; RCM:160-162; HCAC:346, 349 | non-flow only; documented as such (`R/refmodel/mod.rs:4-9`; `R/activity.rs:123-140`) | small (plumbing) |
| 2 | deletion quality = next read base's quality when it equals refBase, else 30; reference model only | RCM:416, 463-471 | constant 30 (`R/activity.rs:31-33, 153-157`) | small |
| 3 | quality skip (≤ 6) also applies to deletions | RCM:417 | non-deletions only (`R/activity.rs:158`) | small |
| 4 | skip elements outside `[os, oe]` (reference model only) | RCM:420-426, 438-452 | absent | medium: needs `os`/`oe` on `HcRead` (`R/reads.rs:41-65`), set in finalize, kept through `R/clipping.rs` and `R/realign.rs`, read in `R/activity.rs` |
| 5 | revert **all** soft clips and record `os`/`oe` | ABCU:141-142, 1026-1033 | revert only for a well-defined fragment, else hard-clip; no tags (`R/finalize.rs:65-73`) | small–medium [→ front end, but required by #4] |
| 6 | tail clip at mbq−1 = −1 | HCE:295; ABCU:134, 144-145, 340 | const 9 (`R/finalize.rs:28-29`) | small [→ front end] |
| 7 | MQ thresholds 1 (walker filter and `filterNonPassingReads`) | HCAC:358-359; HCE:465, 1142 | const 20 (`R/filters.rs:12-14`; `R/region_assembly.rs:38-40, 320`) | small [→ front end] |
| 8 | the model's threshold stays 6 regardless of mbq | RCM:87, 280 | 6 (`R/refmodel/mod.rs:30-32, 200-208`) | none; do not wire mbq into it |
| 9 | variant-span reads = flow-engine survivors (dynamic disqualification), realigned | FBALE:114-119; HCE:913-918, 963-966 | PairHMM survivors (`R/gvcf/region.rs:378-390`) | large [→ likelihood/genotyping] |
| 10 | `<NON_REF>` likelihoods (same median rule, flow inputs) | AL:956-1008; HCGE:255-258, 605-611 | implemented for PairHMM inputs (`R/calling.rs:28-41`) | none beyond #9 |
| 11 | FRD with `<NON_REF>` in the allele list; soft-unclipped read retention | HCGE:76-78, 194-197, 342-364; DGM:68-162; GLCD:221-306 | `IndependentSampleGenotypesModel` only | large [→ likelihood/genotyping]; GVCF tests needed |
| 12 | allele filtering before genotyping (sites move into blocks; `containsCalls` fallback) | HCE:927-941, 1009-1012; AF:72-78, 198-211 | absent | large [→ allele filtering]; GVCF tests needed |
| 13 | `SUSP_NOISY_ADJACENT_TP_VARIANT` on variant records | HCGE:271-273 | absent | small after #12 |
| 14 | `XC=1` on variant records | HCGE:541-545; `H/utils/haplotype/EventMap.java:131-132` | absent | small after collapsing [→ assembly] |
| 15 | `ASSEMBLED_HAPS`, `FILTERED_HAPS` on every variant record | HC:238-240; `HaplotypeFilteringAnnotation.java:28-46`; `VariantAnnotatorEngine.java:401-407`; AF:78 | absent (`R/annotate/mod.rs:214-245`) | small after #12 |
| 16 | four INFO header lines (`XC` unconditional in flow) | HCE:532, 561-567; `GATKVCFHeaderLines.java:251-252, 268-269` | `R/vcf_out.rs:120-131` | small |
| 17 | accept `--flow-mode ADVANCED` with `-ERC GVCF` | HC:202-207 | rejected (`crates/rgatk/src/hc_options.rs:273`; design spec `docs/superpowers/specs/2026-12-10-hc-gvcf-design.md:50-51, 80`) | small |
| 18 | `isActive`: mbq 0; flow flag inert | HCE:694-698; RCM:416-417, 464 | mbq 10, non-flow (`R/activity.rs:4-12`) | small [→ front end] |
| 19 | ploidy 1 + allele filtering: probable `ArrayIndexOutOfBounds` | AFHC:61-67 | n/a | verify first; then reproduce the error or document it |
| 20 | `##GATKCommandLine` shows pre-mode values | `CommandLineProgram.java:244-250` | argv as given (`crates/rgatk/src/main.rs:172`) | none (cosmetic) |
| 21 | GVCF recon §1.4.6 is incomplete (misses #4/#5) and its line cite 457-465 should be 463-471 | — | `docs/superpowers/research/2026-12-10-haplotypecaller-gvcf/gvcf-mode.md:217-218` | doc fix |

### 4.8 Proposed synthetic tests, and surprises ranked

Fixture notes:
* Give every read valid Ultima tags (`tp`, `t0`) and a read group with a flow order, so that an active region does not fail in `FlowBasedRead` or `determineFlowAssemblyColapseHmer` (ABCU:370-373, 418-423) [→ front end for the exact required tags].
* Keep most fixtures **inactive** (low alt fraction). Inactive regions reach the reference model without the flow likelihood engine (HCE:754-768, 1078-1099), which isolates #2–#7 from #9–#15.
* Run each fixture through GATK twice, with and without `--flow-mode ADVANCED`, so that every difference is attributable.

| id | fixture | exercises | expected difference vs normal GVCF |
|---|---|---|---|
| T1 | ref `…GCAAAAAGT…`; 25 reference reads + 2 reads with a left-aligned 1D in the A-run, next-base quality 25 | #2 | the deletion locus's non-ref weight uses q25 instead of q30; GQ/PL change |
| T2 | as T1 but next-base quality 6 and 7 (two reads) | #3 boundary | q6 deletion skipped (DP −1, AD unchanged on the ref side); q7 counted |
| T3 | non-hmer deletion (`C A G T` → `1M2D1M`, next base T) and a right-aligned hmer deletion | #2 fallback | both loci use q30 |
| T4 | deletion immediately followed by an insertion (`10M1D2I10M`) | hazard 2 | quality from the first inserted base when it equals refBase |
| T5 | single-end reads `10S90M`, clip bases matching and mismatching the reference | #4, #5 | normal: clipped bases absent; flow: present in the pileup but skipped in the SNP likelihoods, DP excludes them, indel-informative count includes them |
| T6 | properly paired reads with a well-defined fragment, `8S92M` | #4 alone | both modes revert; flow skips, normal counts them (often as mismatches): DP/GQ differ |
| T7 | reads at MQ 1, 19, 20 | #7 | flow DP includes MQ 1 and 19 |
| T8 | reads with tail qualities 2–9 | #6, #8 | flow keeps the tails; qualities 7–9 counted in the SNP likelihoods, ≤ 6 skipped but used in the indel test |
| T9 | an active region with a het SNP 30 bp from an hmer deletion, one read engineered to be disqualified | #9, #2 in the variant span, hazard 1 (realigned `os`/`oe`) | disqualified read absent from the variant-span DP, present in flank DP |
| T10 | true SNP plus a weak adjacent error allele (≤ 3 bp, non-co-occurring) | #12, #13, #15 | `SUSP_NOISY_ADJACENT_TP_VARIANT`, `FILTERED_HAPS>0`; a lone very weak allele (RPL ≤ 1) disappears into a block |
| T11 | a site called hom-ref with a real alt, and a site whose only alt is `<NON_REF>` | §4.4 combiner | the first keeps `ASSEMBLED_HAPS`/`FILTERED_HAPS`; the second's INFO is lost in the block |
| T12 | `--sample-ploidy 1`, one clear SNP | #19 | expected GATK crash (AIOOBE in `AlleleFilteringHC`); determines the ploidy-1 plan |
| T13 | homopolymer longer than the collapse threshold with an hmer indel | #14 | `XC=1` on the record; the `XC` header line present in all runs |
| T14 | FRD site: alt reads clustered at one start position, both strands | #11 | compare GVCF vs VCF-mode PLs for REF/ALT genotypes (`<NON_REF>` as foreign allele) |
| T15 | empty interval (no reads) | #16 | header-only diff: the four INFO lines in sorted position |
| T16 | `--dont-use-soft-clipped-bases` with flow + GVCF | §4.5 | GATK `GATKException` (error parity) |

Surprises a faithful port could get wrong, most to least likely:
1. **`useSoftClippedBases = false`** (#4/#5). It is not a flow flag at the call site; it comes from `--override-fragment-softclip-check true` in STANDARD. The GVCF recon missed it, and it changes DP/GQ at every read end with soft clips.
2. **`readsWereRealigned = true` is hard-coded** at RCM:280. The flow deletion quality and the `os`/`oe` skip therefore also apply to inactive regions and flanks, not only to realigned variant spans.
3. **Ploidy-1 crash in allele filtering** (#19), if real. It decides whether flow GVCF at ploidy 1 is even a GATK-supported target.
4. **Deletions can now be skipped** (quality ≤ 6), which changes DP and AD. Every locus of a multi-base deletion compares its own reference base with the same next read base.
5. **Front-end read-set changes** (MQ 1–19, no tail clipping, all soft clips reverted) show up first in block DP/MIN_DP and GQ banding, long before any variant differs.
6. **The indel-informativeness asymmetry**: the indel test sees bases the SNP test skips (reverted soft clips, quality ≤ 6 tails, skipped deletions).
7. **FRD sees `<NON_REF>`**: GVCF REF/ALT PLs are not VCF-mode PLs plus extra columns.
8. **Allele filtering turns would-be low-QUAL GVCF records into block positions** and can trigger the whole-region fallback.
9. **Header**: `XC` is unconditional; `ASSEMBLED_HAPS`/`FILTERED_HAPS` appear on every variant record, including `0/0` records with a real alt.
10. **mbq 0 must not lower the reference model's threshold of 6**, and the flow flag is inert in `isActive`.
11. **`##GATKCommandLine` shows pre-mode values** (cosmetic).
