# GATK 4.6.2.0 HaplotypeCaller, flow mode ADVANCED: haplotypes + reads -> VCF records

Scope: everything after assembly has produced haplotypes, up to the VCF text line. The run is `HaplotypeCaller --flow-mode ADVANCED`, one sample, VCF output (not gVCF), other arguments at their defaults.

Path abbreviations:
- `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/`
- `HJ/` = `reference/htsjdk/src/main/java/htsjdk/`

Line numbers refer to tag 4.6.2.0.

---------------------------------------------------------------------------------------------------

## 0. Pipeline order inside `HaplotypeCallerEngine.callRegion` (this area only)

`H/tools/walkers/haplotypecaller/HaplotypeCallerEngine.java`

1. Read filtering for genotyping (before likelihoods), lines 857-864:
   - Drop read stubs: `AlignmentUtils.unclippedReadLength(r) < 10`.
   - `filterNonPassingReads` (lines 1136-1153) removes reads with any of:
     - `unclippedReadLength < 10`
     - `MQ < hcArgs.mappingQualityThreshold` (`--mapping-quality-threshold-for-genotyping`; ADVANCED sets 1, so only MQ0 is removed, and MQ0 reads are already gone because of `--minimum-mapping-quality 1`)
     - mate on another contig
     - `keepRG`
   - The removed reads are kept as `perSampleFilteredReadList`. They come back later **for annotations only**, with likelihood 0 (see §2.4).
2. `likelihoodCalculationEngine.computeReadLikelihoods(assemblyResult, samples, reads, filterPoorly=true)` (lines 913-918). With `--likelihood-calculation-engine FlowBased` this is `FlowBasedAlignmentLikelihoodEngine` (created at `AssemblyBasedCallerUtils.java:258-281`). It is wrapped by `possiblyUncollapseHaplotypesInReadLikelihoods` (lines 1046-1061), which marginalizes uncollapsed haplotypes through a **LinkedHashMap**, so the order is deterministic.
3. `--flow-filter-alleles true` (STANDARD): `AlleleFilteringHC.filterAlleles(...)` (lines 927-941) removes "weak" haplotypes and records `suspiciousLocations`.
4. `haplotypes = subsettedReadLikelihoodsFinal.alleles()` (line 949). **The haplotype order here is Java `HashMap` order** (see §2.5).
5. `realignReadsToTheirBestHaplotype` (lines 961-966): the reads are replaced by reads re-aligned to their best haplotype. Ties are broken by `HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY` (`AssemblyBasedCallerUtils.java:65-69`). Downstream overlap tests, FRD and the rank-sum annotations all use these realigned reads.
6. `localGenotypingEngine.assignGenotypeLikelihoods(...)` (line 980). This is `HaplotypeCallerGenotypingEngine` (§3).
7. **Physical phasing is OFF in VCF mode.** `validateAndInitializeArgs` (lines 394-397) sets `doNotRunPhysicalPhasing = true` whenever no reference-confidence mode is used, for every ploidy. A ploidy other than 2 also disables it (line 379). Consequences:
   - There is never PGT/PID/PS in this run.
   - FORMAT is always `GT:AD:DP:GQ:PL`.
   - GTs are unphased (`/`).

---------------------------------------------------------------------------------------------------

## 1. FlowBasedAlignmentLikelihoodEngine and the flow-space read/haplotype model

### 1.1 Effective arguments (ADVANCED = STANDARD + ADVANCED)

The flow-mode table is `HaplotypeCallerArgumentCollection.java:338-371`. It is applied in `HaplotypeCaller.customCommandLineValidation` through `ModeArgumentUtils.setArgValues`, `HaplotypeCaller.java:202-207`.

| arg | value | where used |
|---|---|---|
| likelihood-calculation-engine | FlowBased | `AssemblyBasedCallerUtils.java:272-273` |
| flow-likelihood-parallel-threads | 2 | `FlowBasedAlignmentLikelihoodEngine.java:68-70` |
| flow-likelihood-optimized-comp | true | `FlowBasedAlignmentLikelihoodEngine.java:307-309` |
| trim-to-haplotype (hidden) | true (default) | `FlowBasedAlignmentArgumentCollection.java:31` |
| exact-matching (hidden) | false | `:36` |
| flow-fill-empty-bins-value | 0.001 | `FlowBasedArgumentCollection.java:29,60` |
| flow-order-cycle-length | 4 | `:39,89` |
| flow-use-t0-tag | false, so `t0` is parsed but ignored | `:40,44`; `FlowBasedRead.java:304-312` |
| flow-matrix-mods | null | `:94` |
| keep-boundary-flows | false, so boundary spreading is ON | `:98` |
| other matrix filters (lump, symmetric, remove-*, retain-max-n, disallow-larger) | all false | `:30-38` |
| enable-dynamic-read-disqualification-for-genotyping | true | `ReadLikelihoodCalculationEngine.java:98-104` |
| dynamic-read-disqualification-threshold | 10 | same |
| expected-mismatch-rate-for-read-disqualification | 0.02 (default) | `LikelihoodEngineArgumentCollection.java:65`; `ReadLikelihoodCalculationEngine.java:190` |
| phred-scaled-global-read-mismapping-rate | 45, so log10 = `45 * -0.1` (`QualityUtils.qualToErrorProbLog10`) | `AssemblyBasedCallerUtils.java:286-289`; `QualityUtils.java:188-191` |
| apply-frd | true | `HaplotypeCallerGenotypingEngine.java:76-78` |
| flow-filter-alleles | true | `HaplotypeCallerEngine.java:927` |
| flow-filter-alleles-sor-threshold | 3 (a **float** field) | `AssemblyBasedCallerArgumentCollection.java:364,386` |
| flow-filter-alleles-qual-threshold | 30 (a **float** field) | `:363,381` |

### 1.2 Per-sample likelihood computation

`FlowBasedAlignmentLikelihoodEngine.computeReadLikelihoods`, lines 97-121 and 152-220.

- **Flow order.** It comes from the read group of the **first** read in the sample: `rgInfo.flowOrder.substring(0, 4)` (lines 159-164). The `ReadGroupInfo` constructor is at `FlowBasedReadUtils.java:60-86`:
  - PL=ULTIMA requires FO, otherwise it throws.
  - PL=LS454 is accepted.
  - Any other PL gives `flowOrder = null`, which ends in a NullPointerException.
  - `maxClass` = RG attribute `mc`, or 12 if absent (`FlowBasedRead.MAX_CLASS`, line 38).
  - That single first-read `maxClass` is used for **all** reads (line 170).
- **Reads.** `new FlowBasedRead(read, flowOrder, maxClass, fbargs)`, then `applyAlignment()` (lines 167-174).
  - Every read must carry `tp` (or the legacy `kr`/`ti`). Otherwise the constructor throws (`FlowBasedRead.java:202, 208-224`).
  - **There is no PairHMM fallback for any read.**
- **Haplotypes.** `new FlowBasedHaplotype(hap, flowOrder)` (lines 176-179).
- **trimToHaplotype.** Every read gets `applyBaseClipping(max(0, hapStart - readStart), max(0, readEnd - hapEnd), spread=true)` (lines 181-195). `hapStart`/`hapEnd` come from haplotype 0's genome location.
  - This runs even when both clips are 0, so **boundary spreading runs again on every read** (§1.4).
  - If `length - clipL - clipR < 10`, the read is flagged invalid: every haplotype gets likelihood -inf, and the read is later disqualified.
- **All-vs-all fill (lines 197-219).** With `threadPool != null` (2 threads), each haplotype submits `IntStream.range(0, nReads).parallel().forEach(j -> likelihoods.set(h, j, score))`.
  - Each cell is written exactly once from a pure function of (haplotype, read).
  - There is no reduction, no shared mutable state, and `submit().get()` provides the happens-before edge.
  - **The result is deterministic and independent of the thread count.** A Rust port can parallelize freely.
- **Normalization.** `result.normalizeLikelihoods(-4.5, symmetric=true)` (line 115). For each read: `cap = best + (-4.5)`, and every value below `cap` is raised to `cap` (`AlleleLikelihoods.java:416-455`). If all values are -inf, the cap is -inf and nothing changes.
- **Disqualification.** `filterPoorlyModeledEvidence` (line 118) is described in §2.1.

### 1.3 Flow key conversion

`FlowBasedKeyCodec.java`:

- `baseArrayToKey(bases, "TGCA")`:
  - Cycles the flow order starting at flow 0.
  - Emits 0 for a flow whose base does not match.
  - For a match, emits the run length; **`N` matches any flow base**.
  - Throws if more than 4 consecutive zero flows (an unknown base).
  - Reads and haplotypes are keyed in **reference orientation from flow 0**, regardless of strand.
- `getKeyToBase(key)`: `f2b[0] = -1; f2b[i] = f2b[i-1] + key[i-1]`.
- `getFlowToBase(order, n)`: the flow base of each key index, `order[i % 4]`.
- `findLeftClipping(baseClip, f2b, key)` / `findRightClipping` (`FlowBasedReadUtils.java:229-272`): return `[flowIndex, hmerBasesClipped]`. `flowIndex` is the first `i` with `f2b[i] + key[i] >= baseClip`, and `hmer = baseClip - f2b[i] - 1`.

### 1.4 FlowBasedRead flow matrix (production `tp` path)

All values are `double[maxHmer+1][nFlows]`; `key` is `int[]`; `flowOrder` is `byte[]` (`FlowBasedRead.java:82-112`). `readFlowMatrix` is at lines 275-348.

1. Build the key from `getReadBases()` (the current, possibly hard-clipped bases). Hard clipping also clips `tp`/`t0` consistently (`SAMRecordToGATKReadAdapter.hardClipAttributes`, lines 765-800; called from `ClippingOp.java:205`).
2. `perHmerMinErrorProb = totalMinErrorProb = 0.001`. Every cell starts at 0.001 (lines 293-297).
3. `probs[i] = Math.pow(10, -q/10)` with `q = (double) quals[i]`, where quals are **signed bytes** (lines 314-323).
4. For each flow `i` with `run = key[i] > 0`: `parseSingleHmer` (lines 352-364). For each base of the hmer with `tp[b] != 0`:
   - `loc = clamp(run + tp[b], 0, maxHmer)`.
   - If `M[loc][i] == 0.001` (exact `==`), set `M[loc][i] = p`; otherwise `M[loc][i] += p`.
   - `tp` is read as a signed byte array (`getSignedByteArrayAttribute`, which requires the B:c type).
5. `totalErrorProb = sum_{k=0..maxHmer-1} M[k][i]`, sequential.
   - This **includes the call row's own 0.001** and excludes row `maxHmer`.
   - `M[min(run, maxHmer)][i] = max(0.1, 1 - totalErrorProb)` (lines 337-345).
6. `applyFilteringFlowMatrix` (lines 784-814): only `clipProbs` is active (lines 821-831). For `i < maxHmer` (row `maxHmer` excluded), every `j`: if `M[i][j] <= 0.003 && key[j] != i` then `M[i][j] = 0.001`.
7. `implementMatrixMods(null)` is a no-op (lines 226, 498-517).
8. **Boundary spreading** (lines 228-237, 253-270). The left end is spread if the read has no left **hard** clip; the same rule applies on the right.
   - Spreading at flow `f`: `call = key[f]`.
   - `total = sum_{i=call..maxHmer} M[i][f]`.
   - `fill = max(total / (maxHmer - call + 1), 0.001)`.
   - Set every `M[i][f]`, `i >= call`, to `fill`.
9. `applyAlignment()` (lines 454-476): the direction is already REFERENCE. It calls `applyClipping(0,0,0,0,false)`, which **strips leading and trailing zero flows** of the key, flowOrder and matrix (lines 584-633; the `while key[...]==0` loops).
10. `applyBaseClipping(..., spread=true)` (lines 563-582): converts base clips to flow clips, subtracts partial hmers, and calls `shiftColumnUp` on a partially clipped boundary column (lines 548-556, 619-625).
    - It then **spreads both ends again, unconditionally**. Spreading an already spread column recomputes `sum / n`, which can differ by an ulp; replicate it exactly.
    - It sets `baseClipped = true` and `trimLeftBase`/`trimRightBase`.
11. `getProb(flow, hmer) = min(M[min(hmer, maxHmer)][flow], 1)` (lines 444-447).

### 1.5 FlowBasedHaplotype

`FlowBasedHaplotype.java:26-36`: `key`, reversed key, `flow2base`, and `flowOrderArray` built from the haplotype bases with the same `"TGCA"` cycle. Start, end and cigar come from the Haplotype (its genome location and its cigar against the reference).

### 1.6 Score of one read against one haplotype (exactMatching=false)

`haplotypeReadMatching`, lines 243-310:

1. If the read is invalid, return -inf.
2. `hapStart = getReadIndexForReferenceCoordinate(hap.getStart(), hap.getCigar(), read.getTrimmedStart()).left`, and the same for `hapEnd` with `getTrimmedEnd()`. `getTrimmedStart() = trimLeftBase + getStart()` (lines 772-777). The function is at `ReadUtils.java:683-706`; it returns -1 when the coordinate is outside.
3. `hapLen = hapEnd - hapStart`. `uncertainty = max(readLen - hapLen, 0)`, where `readLen = read.getLength()` (bases).
4. `leftClip = max(hapStart - unc, 0)`. `rightClip = max(hap.length() - hapEnd - 1 - unc, 0)`. If either is `>= hap.length()`, return -inf.
5. Convert to flow clips with `hap.findLeftClipping` / `findRightClipping`. If a flow clip is `>= keyLength`, return -inf.
6. Widen by `ALIGNMENT_UNCERTAINTY = 4` flows:
   - `clipLeft = max(clipLeft - 4, 0)`.
   - `clipRight = (orig - clipRight + 4 < orig) ? orig - clipRight + 4 : orig`. Note this is the exclusive end index, not a clip.

`optimizedFlowLikelihoodScore`, lines 403-460 (flow-likelihood-optimized-comp=true):

1. `startingPoint` = first `i` in `[0, clipRight - clipLeft)` with `hapFlowOrder[clipLeft + i] == readFlowOrder[0]`, else 0.
2. For `s = startingPoint; s + readKeyLen <= clipRight - clipLeft; s += 4`:
   - `loc[i] = min(hapKey[clipLeft + s + i] & 0xff, maxHmer + 1)`.
   - `result = sum_i log10(getProb(i, loc[i]))`, summed sequentially in i order.
     - If `Precision.equals(prob, 0.988)` (commons-math3, **within 1 ulp**), use the constant `Math.log10(0.988)`.
     - Else if `Precision.equals(prob, 0.001)`, use `Math.log10(0.001)`.
     - Otherwise `Math.log10(prob)`.
   - Early exit when `result < best`. This does not change the maximum, because every term is ≤ 0.
   - `best = max(best, result)`.
3. Return `best`, which is -inf if no window fits.

The non-optimized `flowLikelihoodScore` (lines 351-394) differs only in always calling `Math.log10(prob)`. That gives ulp-level differences, so **port the optimized version**.

Everything is `double`. No `float` appears anywhere in the flow likelihood path.

---------------------------------------------------------------------------------------------------

## 2. Read disqualification, FRD read selection, MQ threshold, marginalization

### 2.1 Dynamic read disqualification

Code: `ReadLikelihoodCalculationEngine.java:98-156`, with the flow override at `FlowBasedAlignmentLikelihoodEngine.java:133-144`.

With `enableDynamicReadDisqualification=true`:

```
threshold(read) = min( dynamic(read), flowStatic(read) )
```

(`daynamicLog10MinLiklihoodModel`, lines 106-119: returns `dynamic` if `dynamic < static`.)

- `flowStatic(read)`, with `capLikelihoods = false` in the dynamic branch:
  - `= ceil(len * 0.02) * log10(0.02) + ceil(len * max(0.001, 1e-6)) * log10(0.001)`, where `len = read.getLength()` (after region hard-clipping).
  - Computed as `maxErrors * log10ErrorRate + maxCatastrophic * log10CatastrophicRate`.
- `dynamic(read)`:
  - For each base quality `bq = q & 0xFF`: `idx = (bq <= 1) ? 0 : min(40, bq) - 1`.
  - `sumMean += table[idx*3 + 1]`; `sumVar += table[idx*3 + 2]` (table at lines 163-178).
  - `threshold = (sumMean + 10 * sqrt(sumVar)) * -0.1`.
  - The `HMMQuals` transient attribute is never set in the flow path, so the read's real base qualities are used.
- A read is removed when `max_over_haplotypes(lik) < threshold(read)` (`AlleleLikelihoods.java:1351-1375`). This is evaluated **after** normalization.
- Removed reads go into `filteredEvidenceBySampleIndex`. They are not genotyped, but they **do feed FRD's critical MQ thresholds** (§3.6).

### 2.2 Which reads take part in genotyping an event

`HaplotypeCallerGenotypingEngine.java:164-199`, `342-364`:

- `variantCallingRelevantOverlap = mergedVC interval expanded by informativeReadOverlapMargin = 2`, clipped to the contig (line 194; default at `AssemblyBasedCallerArgumentCollection.java:214`).
- Because `applyFRD = true`, the retain predicate is **soft-unclipped overlap**: `softStart <= end && softEnd >= start`, evaluated on the realigned read (line 343-344). Without FRD/BQD it would be `target.overlaps(read)`. **FRD therefore changes the read set used for genotyping and for annotations.**
- `retainEvidence` also filters the per-sample filtered-evidence lists (`AlleleLikelihoods.java:1179-1196`).

### 2.3 GATK aliasing bug a faithful port must copy

The filtered-evidence lists are shared between likelihood objects:

- `marginalize` passes **the same outer `List<List<EVIDENCE>>` object** (`filteredEvidenceBySampleIndex`) into the new `AlleleLikelihoods` (`AlleleLikelihoods.java:741-748`). The private constructor stores the reference as-is (lines 165-182).
- `retainEvidence` then does `filteredEvidenceBySampleIndex.set(s, filteredList)` (line 1194) **on that shared outer list**.
- The per-event `retainEvidence` (`HaplotypeCallerGenotypingEngine.java:197`) therefore permanently shrinks the disqualified-read list of the region-level haplotype likelihoods.
- Result: event k sees only the disqualified reads that overlap the windows of **all earlier events in the region, plus its own**.
- `removeAllelesToSubset` in allele filtering is also built on `marginalize`, so the sharing reaches back to the pre-filter likelihoods.
- Only FRD reads these reads (for critical thresholds). AD/DP do not see them.

### 2.4 MQ threshold for genotyping

`--mapping-quality-threshold-for-genotyping 1` controls `filterNonPassingReads` (`HaplotypeCallerEngine.java:1140-1143`). Those reads are skipped by likelihoods and genotyping. Later, `prepareReadAlleleLikelihoodsForAnnotation` adds the ones overlapping the event window back **with likelihood 0 for every allele** (`HaplotypeCallerGenotypingEngine.java:614-618`, `addEvidence(..., 0)`).

Effects on annotations:
- INFO `DP` (`Coverage`, evidence count) includes them.
- `RMSMappingQuality` counts them.
- They are never informative, so AD and FORMAT DP exclude them.

### 2.5 Marginalizing haplotypes to alleles

- **Allele mapper** (`AssemblyBasedCallerUtils.createAlleleMapper`, lines 647-726). It is a `LinkedHashMap`:
  - Key order: ref first, then `mergedVC` alternate alleles in `mergedVC` order (`*` is **not** symbolic in htsjdk, so it is included in place), then `*` appended if first met during the haplotype loop.
  - A haplotype with no overlapping event goes to ref.
  - An event starting at `loc` maps to its alt, with the alt padded by `createAlleleMapping` when its ref is shorter.
  - An event starting before `loc` (a spanning event) maps to `*`, then **`break`** after the first spanning event.
- **`marginalize`** (`AlleleLikelihoods.java:718-750, 783-805`): `new[a][r] = max over old alleles in the BitSet of old[a][r]`, using `DoubleStream.max`, which is Java `Math.max` semantics (NaN-propagating, `-0.0 < 0.0`). New alleles come out in the key iteration order of the map.
- **Ordering hazard: `removeAllelesToSubset`** (lines 215-230) builds a **`HashMap<Haplotype,…>`** keyed by the surviving set (itself a `HashSet`, `AlleleFiltering.java:250-260`).
  - In flow mode this always runs, so **the haplotype order after filtering is Java HashMap iteration order**.
  - `Haplotype.hashCode() = Arrays.hashCode(bases)` (`Haplotype.java:172-174`).
  - Java HashMap iteration: bucket index `(h ^ (h >>> 16)) & (cap - 1)`; capacity 16, doubled when `size > 0.75 * cap`; insertion order within a bucket.
  - This order drives:
    - the `"HC"+i` event sources and the order of ALT alleles in `mergedVC`, hence the **VCF ALT order**;
    - best-haplotype tie-breaks in realignment, which change read cigars and therefore which reads overlap events, FRD offsets and rank sums.
  - **A port must emulate Java's HashMap/HashSet iteration order exactly.**

---------------------------------------------------------------------------------------------------

## 3. Genotyping

### 3.1 Per-event loop

`HaplotypeCallerGenotypingEngine.assignGenotypeLikelihoods`, lines 120-292:

1. `EventMap.buildEventMapsForHaplotypes(haplotypes, ref, refLoc, maxMnpDistance=0)`. `EventMap` is a `TreeMap<Integer,Event>`. Events from a cigar (`EventMap.java:55-150`):
   - I: allowed only if not the first or last cigar element and `refPos > 0`; ref = previous base.
   - D: ref = previous base plus the deleted bases.
   - M/X/=: each mismatch is a SNP (maxMnpDistance 0, so no MNPs).
   - Collapsed haplotypes give SNP events tagged `XC=1`.
   - Two events at the same start are combined into one compound event (`makeCompoundEvents`, lines 170-192).
2. `eventStarts` = sorted union of all event starts; only starts inside the active window are kept.
3. For each `loc`:
   - a. `getVariantsFromActiveHaplotypes(loc, haps, includeSpanning=true)` (`AssemblyBasedCallerUtils.java:617-635`): one VC per distinct Event overlapping `loc`, in **haplotype order**, with source `"HC"+i`. Overlapping events come from `EventMap.getOverlappingEvents` (lines 280-286): deletions ending at `loc` are excluded when an insertion starts there.
   - b. `replaceSpanDels`: any VC starting before `loc` becomes `REF[loc]/*` at `loc` (lines 380-397).
   - c. `makeMergedVariantContext` calls `GATKVariantContextUtils.simpleMerge` (lines 1134-1290):
     - The reference allele is the longest one (`determineReferenceAllele`).
     - Each VC's alts are extended by the extra reference bases (`createAlleleMapping`, lines 1335-1358).
     - Alleles are collected in a LinkedHashSet in VC order.
   - d. `createAlleleMapper` (§2.5). Then `removeAltAllelesIfTooManyGenotypes` (lines 413-428): with `maxGenotypeCount = 1024`, the allele limit is 1024 for ploidy 1 and 44 for ploidy 2. Above it, alleles are ranked by best and second-best haplotype score, with ref first.
   - e. `readLikelihoods.marginalize(alleleMapper)`, then `retainEvidence` (§2.2).
   - f. `calculateGLsForThisEvent` (lines 558-571). The GL ordering is the read-likelihood allele list when the size matches `mergedVC.getAlleles()`, which it does because both are in mergedVC order. Genotypes get `alleles = noCall × ploidy` and **`PL = getAsPLs()` (integers)**.
   - g. `calculateGenotypes` (§3.3).
   - h. Annotate (§4), copy `XC`, set the `SUSP_NOISY_ADJACENT_TP_VARIANT` flag if `loc` is in `suspiciousLocations` (lines 271-273). If the call has fewer alleles than `mergedVC`, apply `reverseTrimAlleles` (lines 548-549; `GATKVariantContextUtils.java:1443-1535`).

### 3.2 Genotype likelihoods (DRAGENGenotypesModel because FRD is on)

`DRAGENGenotypesModel.java:68-162`:

- Baseline is `GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods(ploidy, matrix)` (`GenotypeLikelihoodCalculator.java:63-110`).
- Genotype index order is the VCF order (`GenotypeAlleleCounts`): for ploidy 2, 0/0, 0/1, 1/1, 0/2, 1/2, 2/2…; for ploidy 1, allele index.
- **Homozygous** genotype: `MathUtils.sum(row)`, a sequential double sum.
- **Two distinct alleles** (ploidy 2 het, count 1 each): `IndexRange.sum(r -> approximateLog10SumLog10(l1[r] + log10(1), l2[r] + log10(1))) - n * Math.log10(2)`. Only `log10(1) = 0` and `Math.log10(ploidy)` appear for ploidy ≤ 2.
- The non-log path (`perReadBuffer`, `Math.pow(10, x)`, rescaling) runs only when ploidy > 2 **and** there are more than 2 alleles. It is unused for ploidy 1 and 2.
- FRD adjustment (§3.6) replaces entries with `max(baseline[gt], frd[gt])` on homozygous genotypes only (lines 164-173).
- Then `GenotypeLikelihoods.fromLog10Likelihoods`, `getAsPLs`. `GLsToPLs` (`HJ/variant/variantcontext/GenotypeLikelihoods.java:299-307`): `PL_i = (int) Math.round(min(-10 * (GL_i - max GL), Integer.MAX_VALUE))`. -inf maps to 2147483647.

### 3.3 QUAL / AF calculation

`GenotypingEngine.calculateGenotypes`, lines 128-207. AF calculation: `AlleleFrequencyCalculator.java:169-262`.

- **Input GLs are `-PL / 10.0` (integers re-read).** `Genotype.getLikelihoods()` is `GenotypeLikelihoods.fromPLs(getPL())` (`HJ/.../Genotype.java:316-318`; `PLsToGLs` at line 316 of GenotypeLikelihoods.java). QUAL therefore depends only on the integer PLs.
- If `nAlts > maxAltAlleles (6)`: `calculateMostLikelyAlleles` (sum of `|GL(best non-ref gt) - GL(hom-ref)|`), then subset with `BEST_MATCH_TO_ORIGINAL` (lines 137-144; `AlleleSubsettingUtils.java:342-399`).
- **Pseudocounts** (`makeCalculator`, lines 46-51):
  - `ref = 0.001 / Math.pow(0.01, 2)`
  - `snp = 0.001 * ref`
  - `indel = (1.0 / 8000) * ref`
  - The per-allele choice: an allele is an indel when its length differs from the reference allele's length (line 176).
- **Iteration:**
  - Initial log10 AF = `-Math.log10(nAlleles)` for every allele.
  - Loop: `newCounts = effectiveAlleleCounts`, then `maxDiff = max |old - new|`, then `posterior = prior + counts`, then `log10AF = Dirichlet.log10MeanWeights() = Math.log10(x / sum)` (`Dirichlet.java:65-68`).
  - Continue while `maxDiff > 0.1`. The first `maxDiff` is computed against an initial all-zero counts array.
  - `effectiveAlleleCounts`: for each genotype, `log10SumLog10(acc, post[g] + Math.log10(count))` using the two-argument exact form `a + log10(1 + 10^(b-a))` (`MathUtils.java:648-650`), then `Math.pow(10, ·)`.
  - `log10NormalizedGenotypePosteriors` (lines 74-99): `post[g] = gac.log10CombinationCount() + GL[g] + Σ count·log10AF[a]`, then `MathUtils.normalizeLog10` (array `log10SumLog10` with `Math.pow` and `Math.log10`, lines 622-646, 729-733).
  - `log10CombinationCount = logToLog10(CombinatoricsUtils.factorialLog(ploidy) - Σ factorialLog(count))`, computed with **commons-math `FastMath.log`** (`GenotypeAlleleCounts.java:356-362`). For a diploid het this is `FastMath.log(2.0) * Math.log10(Math.E)`, **not** `Math.log10(2)`.
- `log10PNoVariant = Σ_samples post[homref]`, or with `*` present, `min(0, log10SumLog10(posteriors of ref/* genotypes))` (lines 212-223).
- **Biallelic** (no `*`): `log10P(allele absent) = log10PNoVariant`. **Multiallelic**: per allele, `log10SumLog10` over genotypes lacking that allele, capped at 0 (lines 230-245).
- **MLE counts** = `(int) Math.round(effective counts)` (line 254).
- **Allele kept** iff `log10PAbsent + 1e-10 < 30 * -0.1` (`AFCalculationResult.java` `passesThreshold`; `standard-min-confidence-threshold-for-calling` default 30, `GenotypeCalculationArgumentCollection.java:28,132`). A spurious `*` (no emitted upstream deletion covering it) is dropped (`GenotypingEngine.java:296-328`).
- **QUAL**: `log10Confidence = log10PNoVariant + 0.0`; `phred = -10 * log10Confidence + 0.0` (lines 158-163). Emit only if not monomorphic and `phred >= 30` (lines 167-170, 425-432). In VCF mode **LowQual can never appear**, because the emission and calling thresholds are equal.
- **A call is never emitted when its only output alt is `*`** (lines 173-175).
- `recordDeletions` keeps an engine-wide `PriorityQueue` of emitted deletions (by end) that **persists across regions** (`GenotypingEngine.java:52, 343-371`). It decides whether a later `*` is spurious.
- **Genotype assignment**: `AlleleSubsettingUtils.subsetAlleles(..., USE_PLS_TO_ASSIGN)` is **always** applied, even when no allele is dropped (`GenotypingEngine.java:190-191`; `AlleleSubsettingUtils.java:63-150`).
  - The new likelihoods are `scaleLogSpaceArrayForNumericalStability` (subtract the max) of the subset of `-PL/10`.
  - `makeGenotypeCall` (`GATKVariantContextUtils.java`): GT is the argmax (**first** max index on ties).
  - It becomes no-call when `argmax == 0 && GQlog10 > -0.1`.
  - `GQ = (int) Math.round(-10 * getGQLog10FromLikelihoods(...))` (`HJ/.../GenotypeBuilder.java:265-270`; `GenotypeLikelihoods.java:208-231`).
  - GQ is written as `min(GQ, 99)` by `IntGenotypeFieldAccessors.GQAccessor` (`HJ/.../writer/IntGenotypeFieldAccessors.java:82-83`).
  - `usePosteriorProbabilitiesToCalculateQual` is false, so QUAL is not updated.
- **INFO MLEAC / MLEAF** (lines 434-474): `MLEAF = min(1.0, AC / AN)`, where AN = called alleles in the subset genotypes.

### 3.4 Ploidy 1 and 2

- Genotype counts: ploidy 1 has n entries; ploidy 2 has n(n+1)/2 entries.
- `ExcessHet` needs diploid called genotypes, so it is **absent for ploidy 1** (`GenotypeUtils.java:26-28`; `ExcessHet.java:76-93`).
- **Likely crash for ploidy 1 with flow-filter-alleles (verify against the oracle).** `AlleleFilteringHC.getAlleleLikelihoodVsInverse` reads `pls[2]` (`AlleleFilteringHC.java:66-67`), but with ploidy 1 and 2 alleles `pls.length == 2`. Static reading says `ArrayIndexOutOfBoundsException` in the first assembly region that has any event. No integration test covers flow mode with ploidy 1.

### 3.5 Allele filtering (flow-filter-alleles)

`AlleleFiltering.java:71-318`, `AlleleFilteringHC.java:49-73`, `OccurrenceMatrix.java:40-130`.

1. `haplotypeAlleleMap` (a HashMap) maps each haplotype to its events.
2. The `OccurrenceMatrix` gives pairs of events that never co-occur on any haplotype. Edges are kept for:
   - pairs within distance 3 (`|startA - startB| <= 3`), and
   - pairs within distance 20 whose single-allele insertions into the reference haplotype are equal up to one hmer-length change (`BaseUtils.equalUpToHmerChange`, `BaseUtils.java:393-430`). That function compares boxed `Integer` lengths with `==`, which is only correct for values up to 127.
   - Connected components come from jgrapht `ConnectivityInspector.connectedSets()`.
3. For each component, iterate:
   - `activeAlleles` = events of the active haplotypes, in **`HashSet<Haplotype>` iteration order**, then `distinct`.
   - For each allele, marginalize to `{allele, InverseAllele(allele, isRef=true)}` (`getAlleleLikelihoodMatrix`, lines 332-350).
   - **RPL** = `min(PL[het] - PL[homNot], PL[homAllele] - PL[homNot])` from `IndependentSampleGenotypesModel` (no FRD) with alleles `[not, allele]`; then the minimum over samples.
   - **SOR** = `StrandOddsRatio.calculateSOR(getContingencyTableWrtAll(...))`. `WrtAll` adds the alt row into the ref row (`StrandBiasTest.java` `getContingencyTableWrtAll`).
   - `identifyBadAlleles(RPLs, SORs, alleles, 30f, 3f)` (lines 284-318):
     - Stable sort by RPL.
     - Walk from the worst (highest RPL) while `RPL > -30`.
     - Then add any allele with `SOR > 3`, in the same RPL order.
   - The stringent list is the same with thresholds `(1, Integer.MAX_VALUE)`.
   - If there are candidates, mark every active allele start as suspicious (lines 209-211).
   - Remove the first candidate's haplotypes when any of these holds:
     - candidates exist and there is more than one active allele;
     - there is one active allele and a stringent candidate exists;
     - `filterLoneAlleles`.
   - Repeat until nothing is removed.
4. Result: `readLikelihoods.removeAllelesToSubset(survivors)`, with HashMap order (§2.5). `setFilteredHaplotypeCount(before - after)` is set on the **pre-filter** object, which feeds the `ASSEMBLED_HAPS` / `FILTERED_HAPS` annotation.

### 3.6 FRD (apply-frd)

`GenotypeLikelihoodCalculatorDRAGEN.java:221-430`; `DRAGENGenotypesModel.java:100-160`.

1. **Read containers.**
   - Genotyping reads plus HMM-disqualified reads (`index = -1`).
   - The SNP offset is `getReadIndexForReferenceCoordinate(read, subsetStart + 2)`, the stranded unclipped start.
   - Forward reads are sorted by feather end descending, then BQ ascending; reverse reads likewise. `List.sort` is a **stable** TimSort.
   - Concatenated forward then reverse (lines 107-128, 150). **The order fixes the floating-point summation order.**
2. `api = 34.77` (no DRAGstr params), and `snpHet = 34.77`.
3. For each `fAllele` (**ref included**):
   - `log10MapqPriorAdjustment = 0` for ref, otherwise `-0.1 * 34.77`.
   - Each container's critical value: `phredMQ(read) * -0.1 + adj`, where phredMQ is the piecewise-linear `mQTableX = {0,30,60,100,200,256}` → `{0,30,40,45,50,50}` (`DRAGENMappingQualityReadTransformer.java:21-40`; MQ > 256 throws).
   - The distinct values go into a `HashSet<Double>`, sorted ascending.
4. For each `gtAllele != f`, three strand models: forward, reverse, both (`computeFRDModelForStrandData`, lines 318-400). For each critical `t`, over containers not disqualified:
   - `LPdF = (container.pf + 1e-7 <= t) ? -inf : L[f][r]`
   - `ratio += Math.pow(10, LPdF - approximateLog10SumLog10(LPdF, L[gt][r]))`; `denom++` for reads matching the predicate.
   - `beta = Math.min(ratio / denom, 0.5)`. This is NaN when `denom = 0`: **Java `Math.min` propagates NaN, Rust `f64::min` does not.**
   - Second pass: `cum += approximateLog10SumLog10(log10(beta) + LPdF, log10(1 - beta) + L[gt][r])` for matching reads, otherwise `cum += L[gt][r]`.
   - `LPsi = t + cum`. Track the maximum (strict `>`) and the `t` that produced it.
   - The best of the three models (strict `<` comparisons in the order forward, reverse, both) goes into `out[homIndex(gt)] = max(out, best[0])`. `maxEffectiveDepthAdjustment = 0`, so the depth adjustment is off.
5. Combined: `GL[g] = max(baseline[g], frd[g])`. Non-homozygous entries in `frd` are -inf.

### 3.7 Spanning deletions and trimming, summary

- `*` enters through `replaceSpanDels` and the mapper.
- `*` stays in output only if an upstream emitted deletion covers the site and it passes the QUAL test. A record whose only alt is `*` is never emitted.
- When alleles are dropped, `reverseTrimAlleles` (`trimAlleles(vc, false, true)`, using `AlignmentUtils.normalizeAlleles`) shortens common suffixes, keeping at least one base. Genotypes are remapped; `*` is untouched.

---------------------------------------------------------------------------------------------------

## 4. Annotations in the output VCF and how their values are formatted

### 4.1 Which annotations are active

- HaplotypeCaller's default groups are `StandardAnnotation` and `StandardHCAnnotation` (`HaplotypeCallerEngine.java:284-286`; `HaplotypeCaller.java:215-216`).
- With `filterAlleles` on, `HaplotypeFilteringAnnotation` is added (`HaplotypeCaller.java:235-242`).
- **No flow annotations (`StandardFlowBasedAnnotation`) are added by default.**
- InbreedingCoeff needs at least 10 samples, so it never appears here (`InbreedingCoeff.java:55,76`).

| Key | Class | Value / formatting |
|---|---|---|
| AC, AF, AN | ChromosomeCounts (`HJ/.../VariantContextUtils.java:109-154`) | AC and AN are ints. AF is a `Double` formatted by `formatVCFDouble` (below). |
| DP (INFO) | Coverage (`Coverage.java:41-51`) | Count of evidence in the annotation likelihoods, **including the MQ-filtered reads added back** (§2.4). Formatted with `"%d"`. |
| QD | QualByDepth (`QualByDepth.java:56-139`) | `-10 * log10PError / depth`. `depth` = Σ AD over het/hom-var genotypes, replaced by the AD-restricted depth when that is greater than 0. **If QD ≥ 35: `30 + rng.nextGaussian() * 3`**, using the global `java.util.Random(47382911)` (`Utils.java:52-56`). Formatted with `"%.2f"`. |
| FS | FisherStrand | Table rows ref/alt × fwd/rev from informative best alleles (`bestAllelesBreakingTies`, ref priority, confidence > 0.2). Normalized to sum ≤ 200 by `(int)(x / (sum / 200))`. `FisherExactTest.twoSidedPValue` uses commons-math `HypergeometricDistribution.logProbability` and `REL_ERR = 1 - 10e-7`. Result: `phredScaleErrorRate(max(p, 1e-320))`, formatted with `"%.3f"`. |
| SOR | StrandOddsRatio (`StrandOddsRatio.java:139-176`) | `Math.log` of the ratio terms, each count + 1. Formatted with `"%.3f"`. |
| MQ | RMSMappingQuality (`RMSMappingQuality.java:184-194`) | `sqrt(Σ MQ² / n)` over all annotation reads with `MQ != 255`. Formatted with `"%.2f"`. |
| BaseQRankSum, MQRankSum, ReadPosRankSum | RankSumTest + MannWhitneyU | Only informative reads with `MQ != 0`. alt vs ref, `FIRST_DOMINATES`. If n1 ≥ 10 **or** n2 ≥ 10, normal approximation with continuity correction. Otherwise an exact permutation test, followed by `NormalDistribution.inverseCumulativeProbability`. **Ranks are `float`** (`MannWhitneyU.java:28, 199-246`). Formatted with `"%.3f"`. Omitted when NaN. |
| ExcessHet | ExcessHet (`ExcessHet.java:76-176`) | Diploid only. Genotype counts are rounded from normalized PL probabilities. Formatted with `"%.4f"`. One het sample gives `3.0103`. |
| MLEAC, MLEAF | GenotypingEngine | `List<Integer>` and `List<Double>`; MLEAF uses `formatVCFDouble`. |
| ASSEMBLED_HAPS, FILTERED_HAPS | HaplotypeFilteringAnnotation (`HaplotypeFilteringAnnotation.java:31-40`) | Integers: the pre-filter haplotype count and the number filtered. |
| SUSP_NOISY_ADJACENT_TP_VARIANT | allele filtering | INFO Flag (header lists Number=1). Written as the bare key. |
| XC | collapse tag from `mergedVC` | Integer `1` when a collapsed haplotype produced the event. |
| FORMAT GT:AD:DP:GQ:PL | DepthPerAlleleBySample, DepthPerSampleHC, genotyping | AD and FORMAT DP = counts of informative best alleles after marginalizing to the call's alleles (`Collectors.toMap`, i.e. a HashMap). GQ is capped at 99 on write. |

### 4.2 Text formatting rules

The locale is forced to US (`Main.java:45`, `Utils.java:1267-1269`), so the decimal separator is always `.`.

**Encoder** (`HJ/variant/vcf/VCFEncoder.java`):
- QUAL: `String.format("%.2f")`, then strip a trailing `".00"` (lines 204-210).
- INFO is written in **TreeMap (alphabetical) key order** (line 145).
- `Double` values go through `formatVCFDouble` (lines 261-279):
  - `d < 1e-20` in absolute value (and `d < 0.01`) → `"0.00"`
  - `d < 0.01` → `%.3e`
  - `d < 1` → `%.3f`
  - otherwise → `%.2f`
- Strings (QD, FS, …) are written verbatim.
- FORMAT keys: GT first, then the others alphabetically (`HJ/.../VariantContext.java:274-314`).
- Trailing missing FORMAT values are stripped (`VCFEncoder.java:380-387`).

**Java `%.Nf` / `%.3e` semantics.** `java.util.Formatter` gets its digits from `FormattedFloatingDecimal`:
- It takes the `FloatingDecimal` (≈ `Double.toString`) decimal digit string.
- It rounds **HALF_UP on that string**, not on the exact binary value.

Example: `String.format("%.2f", 1.005)` gives `"1.01"` in Java, where Rust and C give `"1.00"`. Rust's `format!` rounds the exact binary value half-to-even, so a port needs its own formatter: shortest-repr digits, then half-up. On JDK ≤ 18, `FloatingDecimal` digits are occasionally not the shortest; confirm the oracle's JDK version.

---------------------------------------------------------------------------------------------------

## 5. Floating-point details a port must copy

### 5.1 Data types

`double` everywhere except:
- `float` ranks in MannWhitneyU;
- the `float` thresholds `prefilterQualThreshold` (30f) and `prefilterSorThreshold` (3f), which widen exactly to double;
- integer PLs as the input to QUAL;
- `Math.round` → `long` → `int` for PL, GQ and MLE counts.

### 5.2 Java math calls and how they map to Rust

The oracle runs on HotSpot, macOS arm64:
- `Math.log10`, `Math.pow`, `Math.exp`: I believe there is **no aarch64 intrinsic**, so they fall back to `SharedRuntime` fdlibm (`__ieee754_log10/pow/exp`), which should match `StrictMath` / JDK `FdLibm`.
- `Math.log` **may** use an aarch64 stub (`generate_dlog`).
- **Verify both with probe vectors from the oracle JVM.**

Rust `f64::{log10, powf, ln, exp}` call Apple libm, which differs from fdlibm in the last ulp for some inputs. Recommendation:
- Port fdlibm `log10`, `pow` and `exp` bit-exactly from JDK `FdLibm.java`, **or** precompute tables from Java where the domain is small:
  - `Math.pow(10, -q/10)` for q in -128..127
  - the JacobianLogTable (80001 entries)
  - `qualToErrorProbCache`
- **Java `FastMath`** (commons-math3) is pure Java and deterministic but uses its own tables. It is used in:
  - `CombinatoricsUtils.factorialLog` (`log10CombinationCount`)
  - `HypergeometricDistribution` / `SaddlePointExpansion` (FS)
  - `Erf.erfInv` / `NormalDistribution` (rank sums)
  - `FastMath.max` / `round`

  Port these routines exactly, or bake in constants: for ploidy ≤ 2 only `FastMath.log(2.0)` is needed for combination counts.

### 5.3 Specific constants and helpers

- **`approximateLog10SumLog10`** (`MathUtils.java:406-430, 467-480`):
  - `JacobianLogTable.cache[k] = Math.log10(1 + Math.pow(10, -k * 0.0001))`, k = 0..80000.
  - Lookup is `fastRound(diff * (1.0 / 0.0001))` with `fastRound(d) = (int)(d + 0.5)` for d > 0.
  - It is applied only if `diff < 8.0`.
  - The two-argument form returns `b` when `a == -inf`.
  - Used in: the het genotype likelihood, FRD, `PairHMM`-free paths.
- **`log10SumLog10`** (exact form):
  - Array version: max-shifted `Σ Math.pow(10, ·)`, then `max + Math.log10(sum)` only if `sum != 1.0`. It **throws** if the sum is NaN or +inf.
  - Two-argument version: `a + Math.log10(1 + Math.pow(10, b - a))`.
- **`QualityUtils.qualToErrorProbLog10(q) = q * -0.1`** (a multiply, not a divide). **`phredScaleErrorRate(x) = abs(-10 * max(log10(x), -Inf…))`**.
- **`Precision.equals(a, b)`** means "within 1 ulp" (bit distance ≤ 1), used in the optimized flow score.
- **Pseudocount** `Math.pow(0.01, 2)`: HotSpot may compute `pow(x, 2)` as `x * x`. Check the bits of `refPseudocount` against the oracle.
- **`Math.round(x)`** is `floor(x + 0.5)` computed exactly. For x ≥ 0 this equals Rust `x.round()`. For negative halves they differ: Java rounds -2.5 to -2, Rust to -3.
- **`(int)` of a double** saturates and maps NaN to 0, exactly like Rust `as i32`.
- **`Math.max` / `Math.min`** propagate NaN and order `-0.0` below `0.0`. Rust `f64::max` / `min` ignore NaN. Use Java-semantics helpers. This matters at least in FRD (`beta`), `marginalize`, and FS/SOR edge cases.
- **Summation order** is sequential, left to right, everywhere (`MathUtils.sum`, `IndexRange.sum`, flow score, FRD containers in sorted order). Never use pairwise or SIMD reductions.
- **QD jitter** uses `java.util.Random(47382911).nextGaussian()`. That is the polar method with `StrictMath.log` and `StrictMath.sqrt`; it caches the second Gaussian. The same global RNG is consumed by `ReservoirDownsampler` (positional downsampling) during read ingestion. To match, emulate the Java LCG, the Gaussian cache, and the exact interleaving of consumers.

---------------------------------------------------------------------------------------------------

## 6. Classes reached, with line counts (size estimate)

Paths are under `H/` unless prefixed `HJ/`. "Relevant" counts are rough estimates of the portion actually reached.

| Area | Files (total lines → relevant) |
|---|---|
| Flow likelihood | FlowBasedAlignmentLikelihoodEngine 477; FlowBasedRead 1124 (→ ~500); FlowBasedReadUtils 489 (→ ~150); FlowBasedKeyCodec 152; FlowBasedHaplotype 74; FlowBasedArgumentCollection 101 + FlowBasedAlignmentArgumentCollection 38; ReadLikelihoodCalculationEngine (→ ~200); ReadUtils.getReadIndexForReferenceCoordinate (~40) |
| Likelihood container | AlleleLikelihoods 1472 (→ ~800); LikelihoodMatrix 150; IndexedAlleleList / permutations (~250) |
| Allele filtering | AlleleFiltering 578 (→ ~350); AlleleFilteringHC 75; OccurrenceMatrix 131; InverseAllele 75; BaseUtils.equalUpToHmerChange (~60); Haplotype.insertAllele (~40); jgrapht connected components (~50 to reimplement) |
| Genotyping | HaplotypeCallerGenotypingEngine 642; GenotypingEngine 486; DRAGENGenotypesModel 296; GenotypeLikelihoodCalculatorDRAGEN 463 (FRD → ~250); GenotypeLikelihoodCalculator 152; IndependentSampleGenotypesModel 45; GenotypeAlleleCounts 657; GenotypeIndexCalculator 206; GenotypesCache 88; AlleleFrequencyCalculator 313; AFCalculationResult 167; AlleleSubsettingUtils 592 (→ ~200); GATKVariantContextUtils 2281 (→ ~450: simpleMerge, createAlleleMapping, trimAlleles, makeGenotypeCall); EventMap 287; Event 139; AssemblyBasedCallerUtils 1035 (→ ~250 without phasing); Dirichlet 72; DRAGENMappingQualityReadTransformer 51; GenotypeUtils 198 |
| Math | MathUtils 1121 (→ ~350); QualityUtils 419 (→ ~100); IndexRange 254 (→ ~40); commons-math pieces: FastMath.log (~300), CombinatoricsUtils.factorialLog, HypergeometricDistribution + SaddlePointExpansion (~250), NormalDistribution + Erf (~300), Precision.equals |
| Annotations | ChromosomeCounts 59, Coverage 55, DepthPerAlleleBySample 83, DepthPerSampleHC 91, QualByDepth 150, FisherStrand 122, StrandOddsRatio 184, StrandBiasTest 293, RMSMappingQuality 448 (→ ~120), RankSumTest 110, BaseQ/MQ/ReadPos rank sums 45 + 45 + 81, MannWhitneyU 545, FisherExactTest 48, ExcessHet 276, HaplotypeFilteringAnnotation 47, VariantAnnotatorEngine 643 (→ ~200) |
| VCF text | HJ VCFEncoder 472; HJ GenotypeLikelihoods 597 (→ ~150); HJ VariantContextUtils.calculateChromosomeCounts; a Java-compatible double formatter (Rust, ~300) |

**Totals.** About 15k Java lines are touched; roughly **7-8k lines are actually reached**. A faithful Rust port of this area is estimated at **~6-9k lines**:
- ~1.5k flow likelihoods
- ~1k allele filtering
- ~2.5k genotyping, AF calculation and FRD
- ~1.5k annotations and statistics
- ~1k fdlibm/FastMath/commons-math ports and the Java formatter / HashMap-order emulation

---------------------------------------------------------------------------------------------------

## 7. Surprises and reproducibility risks, ranked

1. **Java HashMap iteration order is semantically load-bearing.** `removeAllelesToSubset` and `HashSet`s in AlleleFiltering determine haplotype order, which determines:
   - the VCF ALT allele order,
   - realignment tie-breaks, and through them read retention, FRD and rank sums,
   - the choice of allele-filter candidates.

   The port must emulate `Arrays.hashCode`, `Event` `HashCodeBuilder(17, 37)`, `SimpleAllele.hashCode`, and Java HashMap bucket/resize order.
2. **Shared filtered-evidence list** between marginalized likelihood objects (§2.3). FRD's disqualified-read thresholds shrink cumulatively across the events of a region.
3. **QUAL is computed from integer PLs**, not raw GLs. Any 0.5-boundary difference in PL rounding propagates into QUAL, QD and GQ.
4. **Java `String.format` rounds HALF_UP on the `Double.toString` digit string.** This affects QUAL, QD, FS, SOR, MQ, the rank sums, ExcessHet, AF and MLEAF.
5. **QD > 35 uses a seeded, globally shared `java.util.Random`.** The value depends on the global consumption order, including the downsampler.
6. **Ploidy 1 with flow-filter-alleles appears to crash** (`pls[2]`). Check the oracle.
7. **fdlibm vs Apple libm** ulp differences in `Math.pow`, `log10`, `exp` and `log`. Most hits pass through rounding, but the JacobianLogTable index, `Precision.equals` and the `> -30` / `> 3` filter thresholds can flip on one ulp.
8. **FlowBasedRead double spreading** and the exact-`==` comparison against 0.001 in matrix fill. Both are bit-sensitive.
9. **Physical phasing is disabled in VCF mode.** That simplifies the port: no PGT/PID/PS.
10. **No PairHMM fallback.** A read without `tp` aborts the run; an invalid or too-short read gets -inf for every haplotype and is disqualified.
