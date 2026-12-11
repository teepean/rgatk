# 3. Read likelihoods, genotyping, annotations and VCF output under `--flow-mode ADVANCED`

Scope: from the trimmed haplotypes and the genotyping reads of one assembly region to the VCF text line. One sample, VCF output (`-ERC NONE`), ploidy 1 or 2, every argument at its `ADVANCED` value. The GVCF reference model, the front end (read filters, clipping, `tp` hard-clipping), assembly, haplotype collapsing and allele filtering belong to the other sections; where this area depends on them, the dependency is marked **hand-off**.

Path abbreviations:

- `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/` (tag 4.6.2.0, checked with `git describe`)
- `HJ/` = `reference/htsjdk/src/main/java/htsjdk/`
- `R/` = `crates/rgatk-hc/src/` at `main` = `aa72fa3`, read through `git show aa72fa3:...`. The working tree was a detached `0d9b1d0` that differs in 36 files under `R/`.
- `RJ/` = `crates/rgatk-java/src/` at `aa72fa3`

Every claim cites the line it was checked at. Section 10 lists what changed from the 2026-12-05 recon (`likelihood-genotyping.md`).

---

### 1. Which likelihood engine runs

**`FlowBasedAlignmentLikelihoodEngine`, and nothing else.** `FlowBasedHMMEngine` and `FlowBasedPairHMM` are never reached with this command.

- `ADVANCED` inherits `STANDARD` (`H/tools/walkers/haplotypecaller/HaplotypeCallerArgumentCollection.java:352-360`, parent `STANDARD` at `:360`). `STANDARD` sets `--likelihood-calculation-engine` to `Implementation.FlowBased.toString()`, which is `"FlowBased"` (`:349`).
- The values are installed in `HaplotypeCaller.customCommandLineValidation` through `ModeArgumentUtils.setArgValues` (`H/tools/walkers/haplotypecaller/HaplotypeCaller.java:202-207`). An argument the user gave explicitly is never overwritten (`H/cmdline/ModeArgumentUtils.java`, `setArgValues`, `hasBeenSet` check).
- The engine is built once, at `H/tools/walkers/haplotypecaller/HaplotypeCallerEngine.java:337`, by `AssemblyBasedCallerUtils.createLikelihoodCalculationEngine`. Its switch (`H/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java:265-280`) maps:
  - `FlowBased` → `new FlowBasedAlignmentLikelihoodEngine(fbargs, log10GlobalReadMismappingRate, expectedErrorRatePerBase, enableDynamicReadDisqualification, readDisqualificationThresholdConstant)` (`:272-273`);
  - `FlowBasedHMM` → `FlowBasedHMMEngine` (`:274-277`). Only this case constructs `FlowBasedHMMEngine`, which is the only user of `FlowBasedPairHMM` (`H/tools/walkers/haplotypecaller/FlowBasedHMMEngine.java:40,70`). The only other caller is the separate tool `FlowPairHMMAlignReadsToHaplotypes` (`H/tools/walkers/featuremapping/FlowPairHMMAlignReadsToHaplotypes.java:135`).
- The two alternative engines in `HaplotypeCallerEngine` are off:
  - `filterStepLikelihoodCalculationEngine` exists only with `--stepwise-filtering` (`:350-352`);
  - `pdhmmLikelihoodCalculationEngine` exists only with pileup-detection PD haplotypes (`:353-359`).
- The call site is `HaplotypeCallerEngine.java:913-918`. With both flags off it is `likelihoodCalculationEngine.computeReadLikelihoods(assemblyResult, samplesList, reads, true)`, wrapped by `possiblyUncollapseHaplotypesInReadLikelihoods`.

Consequence for rgatk: the PairHMM, its qualities preparation and the PCR indel model (`R/pairhmm.rs`, `R/pairhmm/`, `R/read_likelihood_engine.rs:1-220`) are not used at all in flow mode. There is no PairHMM fallback for any read.

---

### 2. Arguments that matter for this area

| Argument | `ADVANCED` value | Source | Read at |
|---|---|---|---|
| likelihood-calculation-engine | FlowBased | `HaplotypeCallerArgumentCollection.java:349` | `AssemblyBasedCallerUtils.java:272` |
| flow-likelihood-parallel-threads | 2 | `:347` | `FlowBasedAlignmentLikelihoodEngine.java:68-70` |
| flow-likelihood-optimized-comp | true | `:348` | `FlowBasedAlignmentLikelihoodEngine.java:307-309` |
| trim-to-haplotype (hidden) | true (default) | `H/tools/walkers/haplotypecaller/FlowBasedAlignmentArgumentCollection.java` (`trimToHaplotype = true`) | `FlowBasedAlignmentLikelihoodEngine.java:181` |
| exact-matching (hidden) | false (default) | same file (`exactMatching = false`) | `:203`, `:215` |
| flow-fill-empty-bins-value | 0.001 (default) | `H/tools/FlowBasedArgumentCollection.java` (`DEFAULT_FILLING_VALUE = 0.001`) | `FlowBasedRead.java:209-210`; `FlowBasedAlignmentLikelihoodEngine.java:136` |
| flow-order-cycle-length | 4 (default) | same file | `FlowBasedAlignmentLikelihoodEngine.java:163` |
| flow-use-t0-tag | false (default) | same file | `FlowBasedRead.java:306` |
| keep-boundary-flows | false (default), so spreading is on | same file | `FlowBasedRead.java:230` |
| other matrix switches (lump, symmetric, remove-*, retain-max-n, disallow-larger, matrix-mods) | all off / null | same file | `FlowBasedRead.java:226, 784-814` |
| enable-dynamic-read-disqualification-for-genotyping | true | `HaplotypeCallerArgumentCollection.java:355` | `ReadLikelihoodCalculationEngine.java:98-104` |
| dynamic-read-disqualification-threshold | 10 (a `double`) | `:356`; field at `LikelihoodEngineArgumentCollection.java:124` | `ReadLikelihoodCalculationEngine.java:150` |
| expected-mismatch-rate-for-read-disqualification | 0.02 (default) | `LikelihoodEngineArgumentCollection.java:65` | `FlowBasedAlignmentLikelihoodEngine.java:135` |
| phred-scaled-global-read-mismapping-rate | 45 (default), so the normalisation cap is −4.5 | `LikelihoodEngineArgumentCollection.java:101` | `AssemblyBasedCallerUtils.java:286-289` |
| apply-frd | true | `HaplotypeCallerArgumentCollection.java:357` | `HaplotypeCallerGenotypingEngine.java:76-78` |
| max-effective-depth-adjustment-for-frd | 0 (default) | `HaplotypeCallerArgumentCollection.java:204` | `GenotypeLikelihoodCalculatorDRAGEN.java:278` |
| informative-read-overlap-margin | 2 (default) | `AssemblyBasedCallerArgumentCollection.java:214` | `HaplotypeCallerGenotypingEngine.java:77,194` |
| mapping-quality-threshold-for-genotyping | 1 | `HaplotypeCallerArgumentCollection.java:359` | `HaplotypeCallerEngine.java:1142` |
| minimum-mapping-quality (read filter) | 1 | `:358` | front end, **hand-off** |
| flow-filter-alleles | true | `:343` | `HaplotypeCaller.java:238-240`; `HaplotypeCallerEngine.java:565, 927` |
| flow-assembly-collapse-hmer-size | `DETERMINE_COLLAPSE_THRESHOLD` | `:345` | header line `HaplotypeCallerEngine.java:561-563` |

Not set by the mode and still at their defaults: DRAGstr (no `--dragstr-params`), BQD (`applyBQD = false`, `HaplotypeCallerArgumentCollection.java:180`), contamination, and `transformDRAGENMapQ` (no `XQ` remapping).

---

### 3. The flow-space model, end to end

All of it is in `H/tools/walkers/haplotypecaller/FlowBasedAlignmentLikelihoodEngine.java` (FBALE below) and `H/utils/read/FlowBasedRead.java` (FBR below).

#### 3.1 Per-region driver

`FBALE.computeReadLikelihoods(...)`, `:97-121`:

1. Build `AlleleLikelihoods(samples, haplotypes, perSampleReadList)`.
2. For each sample, `computeReadLikelihoods(sampleMatrix, hdr)` (`:152-220`).
3. `normalizeLikelihoods(−4.5, true)` (`:115`).
4. `filterPoorlyModeledEvidence(...)` (`:118`).

The per-sample step, `:152-220`:

1. **Flow order.** `rgInfo = getReadGroupInfo(hdr, firstRead)`, then `flowOrder = rgInfo.flowOrder.substring(0, 4)` (`:159-164`). Only the **first** read of the sample is looked at.
2. **One `maxClass` for every read.** All reads use `rgInfo.maxClass` from that first read (`:170`).
3. **Reads.** For each read: `new FlowBasedRead(read, flowOrder, maxClass, fbargs)`, then `applyAlignment()` (`:167-174`).
4. **Haplotypes.** For each haplotype: `new FlowBasedHaplotype(hap, flowOrder)` (`:176-179`).
5. **`trimToHaplotype`** (`:181-195`). `hapStart`/`hapEnd` come from **haplotype 0's** genome location. Every read then gets `applyBaseClipping(max(0, hapStart − readStart), max(0, readEnd − hapEnd), spread=true)`, where `readStart`/`readEnd` are `getStart()`/`getEnd()`: the aligned span, soft clips excluded. This runs **for every read, even when both clips are 0** (see 3.4).
6. **Fill the matrix** (`:197-219`; section 4). With `exactMatching = false`, each cell is `haplotypeReadMatching(hap, read)`.

#### 3.2 Read-group requirements (and `tp:reference`)

`ReadGroupInfo` is at `H/utils/read/FlowBasedReadUtils.java:54-95`; it is cached per RG name in a static map (`:195-208`).

- **`getReadGroupInfo` requires the read to carry flow tags.** It needs `tp`, or the legacy `kr`/`ti` (`:197-199`, `hasFlowTags` `:174-178`); otherwise it throws `IllegalArgumentException`.
- **Platform rules:**
  - The PL is matched by `NGSPlatform.fromReadGroupPL`: upper-cased, then a **substring** test against each platform's names in enum order (`H/utils/NGSPlatform.java:83-98`).
  - `ULTIMA` requires `FO`, otherwise `RuntimeException` (`FlowBasedReadUtils.java:68-73`).
  - `LS454` is accepted with or without `FO` (`:65-67`). Without `FO`, `flowOrder` is null and the `substring` at FBALE `:163` throws a `NullPointerException`.
  - Any other PL, or no PL, gives `flowOrder = null` (`:83-85`) and the same NPE.
- **`maxClass` (maxHmer).** It is the RG attribute `mc`, or `FlowBasedRead.MAX_CLASS = 12` when absent (`FlowBasedReadUtils.java:80-81`; `FBR:38`).
- **GATK reads exactly three things from the read group in this path: `PL`, `FO` and `mc`.**
  - The only RG `getAttribute` in the flow code is `mc` (`FlowBasedReadUtils.java:80`). A grep of `H/` finds no other RG attribute read except `ReadGroupBlackListReadFilter` and `GroundTruthScorer`, neither of which runs here.
  - **So an RG tag `tp:reference` is ignored.** It happens to match what GATK assumes: the `tp` path sets the direction to `REFERENCE` and never flips (`FBR:278`; `applyAlignment` only flips a `SYNTHESIS` read, `FBR:455-461`).

#### 3.3 FlowBasedRead construction (the production `tp` path)

The constructor is at `FBR:199-247`. It wraps `read.convertToSAMRecord(null)` (`FBR:189`).

1. **Flow tags.** `Utils.validate(hasFlowTags)` (`:202`): a missing `tp` throws `IllegalStateException`. With `tp` present, the fill value is set: `perHmerMinErrorProb = totalMinErrorProb = 0.001` (`:209-210`). Then `readFlowMatrix(flowOrder)` runs (`:212`).
2. **`readFlowMatrix`** (`:275-348`):
   - a. **Key** = `FlowBasedKeyCodec.baseArrayToKey(getReadBases(), "TGCA")` (section 3.5); `flow2base = getKeyToBase(key)`; `flowOrder = getFlowToBase(order, key.length)` (`:280-282`). The bases are the current ones: already hard-clipped by region trimming, soft clips included.
   - b. **Matrix** `double[maxHmer+1][nFlows]`, every cell 0.001 (`:293-297`).
   - c. **`tp`** = `getSignedByteArrayAttribute("tp")` (`:301`). The tag must be a `byte[]` (`HJ/samtools/SAMRecord.java:1379-1386`) and must **not** be the unsigned `B:C` type (`requireSigned`, `:1408-1412, 1491-1493`); otherwise `SAMException`.
   - d. **`t0`** = `fastqToPhred(getStringAttribute("t0"))` (`:304`). It is parsed even though `useT0Tag` is false. If `t0` exists but is not a `Z` string, `getStringAttribute` throws (`HJ/samtools/SAMRecord.java:1337-1344`). Its values are otherwise unused (`:306`).
   - e. **Per-base error probabilities.** `probs[i] = Math.pow(10, -q/10)` with `final double q = quals[i]`, where quals is a **signed `byte`** widened to double; `-q/10` is a double division (`:314-323`).
   - f. **Per flow `i`, left to right** (`:327-346`):
     - If `run = key[i] > 0`, `parseSingleHmer` (`:352-364`) runs. For each base `b` of the hmer with `tp[b] != 0`:
       - `loc = max(min(run + tp[b], maxHmer), 0)`;
       - if `M[loc][i] == 0.001` (exact `==`), the cell is **replaced** by `probs[b]`; otherwise `probs[b]` is **added**.
     - `totalErrorProb = Σ_{k=0}^{maxHmer−1} M[k][i]`, summed sequentially. This includes the call row's own value when `run < maxHmer` and excludes row `maxHmer` (`:337-340`).
     - `M[min(run, maxHmer)][i] = Math.max(0.1, 1 − totalErrorProb)` (`:342-344`).
     - `qualOfs += run`.
   - g. **`applyFilteringFlowMatrix`** (`:784-814`). With the defaults only `clipProbs` runs (`:821-831`). For rows `i < maxHmer` (row `maxHmer` excluded) and every flow `j`: if `M[i][j] <= 0.001*3` and `key[j] != i`, then `M[i][j] = 0.001`. Here `0.001*3` evaluates to the double 0.003. This runs **after** the call probabilities were set.
3. **`implementMatrixMods(null)`** is a no-op (`:226`, `:498-517`).
4. **Boundary spreading** (`:228-237`). It applies to the first non-zero flow if the CIGAR has no left **hard** clip, and to the last non-zero flow if there is no right hard clip.
   - `spreadFlowLengthProbsAcrossCountsAtFlow(f)` (`:253-270`): `call = key[f]`; `total = Σ_{i=call}^{maxHmer} M[i][f]` (sequential); `fill = Math.max(total / (maxHmer − call + 1), 0.001)`; every row `i >= call` is set to `fill`.
   - A `call` of 0 throws (unreachable because `f` is a non-zero flow). `f = −1` (an all-zero key) returns.

**Where the common probability values come from.** With `mc` absent (maxHmer 12) and no `tp` error on a flow, rows 0..11 are each 0.001, so the call row gets `1 − (0.001 summed 12 times)`. The sum is `0.012000000000000004`, and the result is **exactly** the double `0.988`; checked with IEEE doubles in Python, which matches Java `double` + and −. That is why FBALE fast-paths `0.988` and `0.001` (3.6).

With `mc = 20` the same value is `0.98`, so only the `0.001` fast path ever applies.

#### 3.4 Alignment, clipping and trimming of reads in flow space

- **`applyAlignment()`** (`FBR:454-476`). The direction is already `REFERENCE`, and `isBaseFormat()` is true for `tp` (`:478-480`), so it calls `applyClipping(0, 0, 0, 0, spread=false)`.
- **`applyClipping`** (`:584-633`):
  - It validates the clips (throws on out-of-range values).
  - It subtracts the partial hmer: `key[clipLeft] -= leftHmerClip`. **While `key[clipLeft] == 0`, `clipLeft++`**, and the same on the right (`:595-606`). This strips leading/trailing zero flows; for example, a read starting with `G` under `TGCA` begins with a 0 flow.
  - It copies the key, flowOrder and matrix columns to the new range, then rebuilds `flow2base`.
  - If the boundary flow was partially clipped and not stripped, it calls `shiftColumnUp(M, col, hmerClip)` (`:548-556`). This moves rows up and fills the vacated top rows with **0** (not 0.001).
  - If `spread`, it spreads **both** ends unconditionally (`:628-632`).
- **`applyBaseClipping(l, r, spread=true)`** (`:563-582`):
  - It converts base clips to `[flowsToDrop, hmerBasesClipped]`. Left clipping uses `FlowBasedReadUtils.findLeftClipping`: the first `i` with `f2b[i] + key[i] >= baseClip`, and `hmer = baseClip − f2b[i] − 1`. Right clipping is the same on the reversed key (`FlowBasedReadUtils.java:229-272`; `FBR:651-685`). A clip of 0 returns `[0,0]`.
  - If `getLength() − l − r < 10` (`minimalReadLength`, a static that only `SNVMapper` changes), the read is marked **invalid** (`validKey = false`), with no clipping (`:570-575`).
  - Otherwise it runs `applyClipping(..., spread)` and records `trimLeftBase = l` and `trimRightBase = r`. In both cases `baseClipped = true`.
- **Every read is spread at least once, and ends without a hard clip are spread twice.** `trimToHaplotype` always calls `applyBaseClipping(…, true)`, so both ends are spread after trimming. An end that was not hard-clipped was already spread in the constructor.
  - Re-spreading an already spread column recomputes `(n × fill summed sequentially) / n`. That can differ from `fill` by an ulp, so do it, don't skip it.
  - `trimToHaplotype` clips **bases from the start of the read's base array** (soft clips included) by an amount computed from the **aligned** start. That is GATK's behaviour; copy it.
- **Accessors used later:**
  - `getProb(flow, hmer) = min(M[min(hmer, maxHmer)][flow], 1)`, written `(p <= 1) ? p : 1` (`:444-447`). Cells can exceed 1: `probs` sums for q≈0 bases.
  - `getTrimmedStart() = trimLeftBase + getStart()` and `getTrimmedEnd() = getEnd() − trimRightBase` (`:772-777`).
  - `getLength()` is the **underlying SAM record's base count** (`H/utils/read/SAMRecordToGATKReadAdapter.java:273-276`). It is not reduced by flow clipping.
- **Hand-off: `tp`/`t0` must already be hard-clipped with the bases.**
  - GATK does this in `ClippingOp` → `hardClipAttributes` (`H/utils/clipping/ClippingOp.java:205`; `SAMRecordToGATKReadAdapter.java:765-805`). It applies **only if the read's RG has an `FO`**, and only to tags whose length equals the old base count.
  - `R/clipping.rs` has no equivalent; it only clears/keeps `RG` in `emptyRead`, `:58-61`.

#### 3.5 Flow keys and FlowBasedHaplotype

`H/utils/read/FlowBasedKeyCodec.java`:

- **`baseArrayToKey(bases, "TGCA")`** (`:18-49`):
  - Cycles the flow order from flow 0.
  - Emits 0 for a flow whose base doesn't match.
  - Otherwise emits the run length, where **`N` matches every flow base** and joins the current run.
  - Throws `GATKException` after more than 4 consecutive zero flows, i.e. any base outside `TGCA`/`N` (an IUPAC code, a lower-case base).
  - Reads and haplotypes are both keyed in reference orientation from flow 0.
- **`getKeyToBase(key)`**: `f2b[0] = −1; f2b[i] = f2b[i−1] + key[i−1]` (`:56-64`). It throws on an empty key.
- **`getFlowToBase(order, n)`**: `order[i % 4]` (`:73-79`).

`H/utils/haplotype/FlowBasedHaplotype.java:26-36`:

- `key`, its reverse `rKey`, `flow2base`, `rFlow2Base` and `flowOrderArray` are built from the full haplotype bases.
- `getStart/getEnd` are the haplotype's genome location; `getCigar` is its cigar against the reference.
- **The haplotype's key is never modified.** Clipping only picks a window (3.6).

#### 3.6 Score of one read against one haplotype

**`haplotypeReadMatching(hap, read)`**, FBALE `:243-310`:

1. **Preconditions and invalid reads.** It throws unless the direction is `REFERENCE` and the read is `baseClipped` (`:245-251`). An invalid read returns **−∞** (`:253-255`).
2. **Read span on the haplotype.**
   - `hapStart = getReadIndexForReferenceCoordinate(hap.getStart(), hap.getCigar(), read.getTrimmedStart()).left` (`:260-261`), and `hapEnd` likewise with `getTrimmedEnd()` (`:263-264`).
   - The function is at `H/utils/read/ReadUtils.java:683-706`. It returns −1 (`READ_INDEX_NOT_FOUND`, `:50`) before the start or past the end, and the first index after a deletion.
3. **Uncertainty.** `hapLen = hapEnd − hapStart`; `readLen = read.getLength()`, which is the **untrimmed** SAM length (3.4); `uncertainty = max(readLen − hapLen, 0)` (`:266-279`).
4. **Base clips on the haplotype.** `leftClip = max(hapStart − unc, 0)` and `rightClip = max(hap.length() − hapEnd − 1 − unc, 0)`. If either is `>= hap.length()`, return −∞ (`:280-284`).
5. **Flow clips.** `hap.findLeftClipping(leftClip)[0]` and `hap.findRightClipping(rightClip)[0]`. If either is `>= keyLength`, return −∞ (`:286-296`).
6. **Widen by `ALIGNMENT_UNCERTAINTY = 4`** (`:41, 302-305`):
   - `clipLeft = clipLeft − 4 > 0 ? clipLeft − 4 : 0`;
   - `clipRight = (orig − clipRight + 4 < orig) ? orig − clipRight + 4 : orig`. This is an **exclusive end index**, not a clip count.

**`optimizedFlowLikelihoodScore(hap, read, clipLeft, clipRight)`**, `:403-460` (`flow-likelihood-optimized-comp=true`):

```
startingPoint = first i in [0, clipRight−clipLeft) with hapFlowOrder[clipLeft+i] == readFlowOrder[0], else 0
best = −∞
for s = startingPoint; s + readKeyLen <= clipRight − clipLeft; s += 4:
    loc[i] = hapKey[clipLeft+s+i] & 0xff, then clamped to maxHmer+1      (i = 0..readKeyLen−1)
    result = 0.0
    for i in 0..readKeyLen−1:                       // sequential, double
        p = read.getProb(i, loc[i])
        t = Precision.equals(p, 0.988) ? Math.log10(0.988)       // constant, computed once
          : Precision.equals(p, 0.001) ? Math.log10(0.001)
          : Math.log10(p)
        result += t
        if result < best: break                     // shortcut; cannot change the max
    if result > best: best = result
return best                                         // −∞ if no window fits
```

- **`Precision.equals(double, double)` means "equal within 1 ulp"** (Commons Math `equals(x, y, 1)`). rgatk already has the port as the private `precision_equals_ulps` (`RJ/commons_math/gamma.rs:438-470`).
  - Because the fast path accepts a value 1 ulp away and returns the constant, the optimized score can differ by an ulp from the plain version (`flowLikelihoodScore`, `:351-394`, which always calls `Math.log10`). **Port the optimized version.**
- **`& 0xff` wraps a haplotype hmer of 256+ bases** before the clamp. A faithful port keeps the mask.
- **Zero cells give −∞.** A cell of 0 (from `shiftColumnUp`) gives `log10(0) = −∞` for that window.
- **No `float` anywhere in this path**, no `StrictMath`, no `FastMath`.

#### 3.7 Normalisation

`AlleleLikelihoods.normalizeLikelihoods(−4.5, true)` is the same code as in normal mode (`H/utils/genotyper/AlleleLikelihoods.java:416-455`). Per read, `cap = best + (−4.5)`, and every value below `cap` is raised to `cap`.

- A read with −∞ for some haplotypes is lifted to `best − 4.5` for them.
- A read that is −∞ everywhere stays −∞ and is disqualified next.

rgatk already has this (`R/likelihoods.rs:233`).

---

### 4. `flow-likelihood-parallel-threads 2`: how it splits, and determinism

Code: FBALE `:68-70, 197-219`.

- **Pool.** One `ForkJoinPool(2)` per engine, built in the constructor and never shut down (`close()` is empty, `:463`).
- **Split.** For each haplotype `h`, in order, the engine:
  1. submits a `Callable` running `IntStream.range(0, nReads).parallel().forEach(j -> likelihoods.set(h, j, haplotypeReadMatching(hap_h, read_j)))`;
  2. blocks on `.get()`.

  A parallel stream started from inside a ForkJoin task runs in that task's pool, so this is a 2-thread split of the **reads** of one haplotype. The haplotypes run sequentially.
- **Why it is deterministic:**
  - Each cell is written exactly once by `SampleMatrix.set`, which is a bounds check plus a plain array store (`AlleleLikelihoods.java:1416-1421`).
  - Each value is a pure function of `(FlowBasedHaplotype, FlowBasedRead)`. `haplotypeReadMatching` and the score only read the shared objects and allocate their own scratch (`locationsToFetch`, the clipping arrays).
  - The only lazily cached state touched is htsjdk's alignment-end cache behind `getEnd()`, an idempotent `int`.
  - There is no reduction, no accumulation across cells, and no ordering dependence. `Future.get()` gives the happens-before edge before the next haplotype and before normalisation.
  - Java does not contract `a*b+c` into FMA, and every operation is IEEE double.
- **Conclusion: the matrix is bit-identical regardless of thread count or scheduling.** A Rust port may partition cells any way it likes. The existing `run_chunks` helper split (`R/help.rs:91`, used at `R/read_likelihood_engine.rs:362-375`) carries over unchanged.
- **Caveat (not checkable from these sources).** HotSpot may run `Math.log10`/`Math.pow` through an intrinsic stub instead of fdlibm. That makes results platform-dependent, though not thread-dependent. See 7.2.

---

### 5. After the likelihoods

#### 5.1 Dynamic read disqualification (threshold 10)

`ReadLikelihoodCalculationEngine.filterPoorlyModeledEvidence` (`H/tools/walkers/haplotypecaller/ReadLikelihoodCalculationEngine.java:98-104`). Dynamic mode is on, so the per-read threshold is `daynamicLog10MinLiklihoodModel(10, FBALE.log10MinTrueLikelihood(0.02, false))` (`:106-119`). It returns the dynamic threshold when `dynamic < static`, otherwise the static one: `min`, with NaN going to static.

- **Flow static threshold** (FBALE `:133-144`, `capLikelihoods = false`):

  ```
  len = read.getLength()                       // the GATKRead in the matrix (region-trimmed), not the FlowBasedRead
  static = ceil(len * 0.02) * Math.log10(0.02) + ceil(len * Math.max(0.001, 1e-6)) * Math.log10(0.001)
  ```

  This replaces normal mode's `min(2, ceil(len·0.02)) · −4` (`R/read_likelihood_engine.rs:226-238`).
- **Dynamic threshold** (`:137-153`):
  - Base qualities come from the transient `HMMQuals` if present, else the read's own. `HMMQuals` is only set by the PairHMM engines (`PairHMMLikelihoodCalculationEngine.java:300`, `PDPairHMMLikelihoodCalculationEngine.java:297`), so in flow mode the read's real BQs are used.
  - For each BQ `b = q & 0xFF`: `idx = (b <= 1) ? 0 : min(40, b) − 1`; `sumMean += T[idx*3+1]`; `sumVar += T[idx*3+2]` (sequential doubles; table `T` at `:163-178`).
  - `threshold = (sumMean + 10 * Math.sqrt(sumVar)) * −0.1` (`QualityUtils.qualToErrorProbLog10(double)` is `qual * −0.1`, `H/utils/QualityUtils.java:188-191`).
- **Removal.** A read is removed iff `max_h lik < threshold` **after normalisation** (`AlleleLikelihoods.java:1351-1376`, sequential `IntStream.filter`).
  - Removed reads are appended, in matrix order, to the **shared** filtered-evidence list (5.4).
  - They are not genotyped, not annotated and not realigned, but they do feed FRD's critical MQ values (5.6).
- **rgatk.** The removal itself exists and is generic (`R/likelihoods.rs:396-418`). Missing are the flow static formula, the dynamic table, and the choice between them.

#### 5.2 Between likelihoods and genotyping (hand-offs, listed for order)

1. **Uncollapse** (`HaplotypeCallerEngine.java:913, 1046-1061`; assembly section). The likelihoods are computed against the **collapsed** haplotypes. `changeAlleles(uncollapsed)` and a `marginalize` over a `LinkedHashMap` of identical sequences follow (`LongHomopolymerHaplotypeCollapsingEngine.java:142-170`).
2. **Allele filtering** (`:927-941`; allele-filtering section). This produces `suspiciousLocations` and calls `removeAllelesToSubset`. That method builds a `HashMap<Haplotype, …>` (`AlleleLikelihoods.java:215-230`; `Haplotype.hashCode = Arrays.hashCode(bases)`, `Haplotype.java:172-174`), so **haplotype order after filtering is Java HashMap order**, and that order becomes the order of `haplotypes` (`:949`). It also calls `setFilteredHaplotypeCount` on the **pre-filter** object (`AlleleFiltering.java:78`).
3. **Realignment to the best haplotype** (`:961-966`). It is the same code as normal mode (rgatk has it). Ties follow `HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY` (`AssemblyBasedCallerUtils.java:65-70`), so the HashMap haplotype order of item 2 reaches the realigned CIGARs. `changeEvidence` does **not** touch the filtered evidence (`AlleleLikelihoods.java:567-585`), so disqualified reads keep their original alignment.

None of these call `retainEvidence` (grep of `AlleleFiltering.java`, `AlleleFilteringHC.java` and the collapsing engine), so the filtered-evidence list reaches genotyping unchanged.

**rgatk gaps:**

- `removeAllelesToSubset` and `changeAlleles` are not ported (`R/likelihoods.rs:25-27`).
- Java HashMap order is available (`RJ/hash_order.rs`; `RJ/hash.rs:21` `arrays_hash_code_bytes`).

#### 5.3 Which reads take part in genotyping an event (FRD changes it)

`HaplotypeCallerGenotypingEngine.java` (HCGE below):

- The overlap window is `new SimpleInterval(mergedVC).expandWithinContig(2, dict)` (`:194`).
- With FRD on, the retain predicate is **soft-unclipped overlap** (`:164, 197, 342-349, 359-364`):

  ```
  read.getContig().equalsIgnoreCase(target.getContig())
      && read.getSoftStart() <= target.end && read.getSoftEnd() >= target.start
      && read.getSoftStart() <= read.getSoftEnd()
  ```

  It is evaluated on the **realigned** reads, and on the filtered-evidence list (whose reads are not realigned).
- Without FRD/BQD it would be `target.overlaps(read)`. rgatk does only that today (`R/genotyping.rs:384-389, 426-428`).
- **This changes the read set for genotyping, FRD, AD/DP and every annotation of the event.**
- rgatk already has `soft_start`/`soft_end` (`R/read_order.rs:74, 87`).

#### 5.4 The shared filtered-evidence list (verified; already ported)

- `marginalize` passes its own outer `filteredEvidenceBySampleIndex` to the new object (`AlleleLikelihoods.java:741-748`), and the private constructor stores the reference (`:165-182`).
- `retainEvidence` then **replaces element `s` of that shared outer list** (`:1192-1194`).
- **Result.** Each event's `marginalize` + `retainEvidence` (HCGE `:188, 197`) permanently shrinks the disqualified-read list seen by every later event of the region. Event *k* sees only disqualified reads that pass the overlap predicate of events 1..*k*.
- Uncollapse and `removeAllelesToSubset` also go through `marginalize`, so all likelihood objects of the region share one list.
- rgatk ports this exactly with an `Arc<Mutex<…>>` (`R/likelihoods.rs:6-13, 448-456, 522-571`). **What is new in flow mode is a consumer:** FRD (5.6) is the first code that reads the list, so the bug now reaches the output.

#### 5.5 MQ threshold 1 for genotyping

- `filterNonPassingReads` (`HaplotypeCallerEngine.java:1136-1153`) removes reads with any of:
  - `unclippedReadLength < 10`;
  - `MQ < 1`;
  - a mate on another contig;
  - (`keepRG`).
- The removed reads return for annotation only, at likelihood 0 (HCGE `:610-618`; `addEvidence(..., 0)`).
- With the MQ read filter also at 1 (front end), the MQ term removes nothing. The structure is the same as normal mode, where both values are 20. Effectively only mate-on-other-contig reads come back with likelihood 0.
- **The visible change is that reads with MQ 1-19 now enter likelihoods, genotyping, FRD and annotations.**
- rgatk hard-codes 20 (`R/region_assembly.rs:40, 315-319`); the read filter is front end.

#### 5.6 Genotype likelihoods: `DRAGENGenotypesModel` with FRD

`applyFRD` selects `DRAGENGenotypesModel(applyBQD=false, applyFRD=true, allelePadding=2, maxEffectiveDepthAdjustment=0, dragstrParams=null)` (HCGE `:76-78`). The code is at `H/tools/walkers/genotyper/DRAGENGenotypesModel.java` (DGM) and `H/tools/walkers/genotyper/GenotypeLikelihoodCalculatorDRAGEN.java` (GLCD).

**Per sample, `DGM.calculateLikelihoods`, `:68-162`:**

1. **Indel prior.** `api = 34.77` (`FLAT_SNP_HET_PRIOR`, `:37, 76-88`): no DRAGstr, and `constructDragstrReferenceSTRAnalyzerIfNecessary` returns null without `dragstrParams`, HCGE `:304-332`.
2. **Read containers** (`:98-128`).
   - `variantOffset = subset.getStart() + 2` (`:98`). The subset is the window of 5.3, so `variantOffset` is the merged VC start unless it is clamped at the contig start.
   - **Genotyping reads:** `DragenReadContainer(read, offset = getReadIndexForReferenceCoordinate(read, variantOffset).left, getStrandedUnclippedStart(read), readIndex)`. Here `getReadIndexForReferenceCoordinate(read, c)` uses `read.getSoftStart()` (`ReadUtils.java:713-714`).
   - **Disqualified reads:** the same, with `index = −1`. They are taken from `filteredSampleEvidence` at this moment (5.4).
   - Reads go into a forward or reverse list by strand.
3. **Sort and concatenate.** Each list is sorted with `List.sort` (stable TimSort) (`:127-128`):
   - forward: `featherFwd = (softStart − unclippedStart) + offset`, **descending**, then BQ at `offset` **ascending** (0 when `offset == −1`) (`:217-219, 256-272`);
   - reverse: `featherRev = (unclippedEnd − softEnd) + (length − offset)`, descending, then BQ ascending (`:221-223, 279-295`).

   Comparators are plain `int` subtraction. The FRD list is **forward then reverse** (`:150`). **This order is the floating-point summation order below.** The stranded-unclipped-start field is stored but not used for sorting.
4. **Baseline.** `GenotypeLikelihoodCalculator.computeLog10GenotypeLikelihoods(ploidy, matrix)` (`:135`; `GenotypeLikelihoodCalculator.java:63-110`). This is the same calculator normal mode uses; rgatk has it (`R/genotype_likelihoods.rs`).
5. **FRD.** `calculateFRDLikelihoods` (GLCD `:221-303`). Then **`GL[g] = Math.max(GL[g], frd[g])`** for every `g` (DGM `:164-173`); non-homozygous `frd` entries are −∞.
6. **PLs.** `GenotypeLikelihoods.fromLog10Likelihoods(GL)` → `getAsPLs()` (DGM `:155`; HCGE `:568`). From here on it is normal mode: QUAL from the integer PLs, and so on.

**`calculateFRDLikelihoods`**, GLCD `:221-303`:

```
out[*] = −∞
for f in 0..nAlleles−1:                                  // the foreign allele, the REFERENCE INCLUDED
    adj = (f == 0) ? 0 : 34.77 * −0.1                    // isIndel picks api vs snpHet; both are 34.77 here (:233-235)
    for each container c (ALL of them, disqualified included):
        c.pf = phredMQ(c.read.MQ) * −0.1 + adj           // mutates the container (:411-433)
    T = sorted ascending (Double::compareTo) distinct values of c.pf   // HashSet<Double> → sort (:418, 440-445)
    for g in 0..nAlleles−1, g != f:                      // the homozygous genotype g/g (all alleles at ploidy 1)
        hom = GenotypeIndexCalculator.alleleCountsToIndex(g, ploidy)
        fw = model(c -> !c.reverse), rv = model(c -> c.reverse), both = model(c -> true)
        best = fw; if best[0] < rv[0]: best = rv; if best[0] < both[0]: best = both   // strict <
        out[hom] = Math.max(out[hom], best[0])           // maxEffectiveDepthAdjustment = 0 branch (:296-298)
```

`phredMQ` (`H/tools/walkers/haplotypecaller/DRAGENMappingQualityReadTransformer.java:30-40`) is piecewise linear on `X = {0,30,60,100,200,256}` → `Y = {0,30,40,45,50,50}`:

- For the first `i >= 1` with `MQ <= X[i]`: `Y[i−1] + (1.0*(MQ−X[i−1])/(X[i]−X[i−1])) * (Y[i]−Y[i−1])`.
- MQ > 256 throws. MQ 255 maps to 50.

**`model(pred)`**, the strand model (`computeFRDModelForStrandData`, GLCD `:318-400`):

```
if containers empty: return {−∞, 0}
maxL = −∞, lpf = 0
for t in T (ascending):
    ratio = 0.0, denom = 0.0
    for c in containers (fwd-sorted then rev-sorted), skipping c.index == −1:
        if pred(c):
            LPdF = (c.pf + 0.0000001 <= t) ? −∞ : L[f][c.index]
            ratio += Math.pow(10, LPdF − approximateLog10SumLog10(LPdF, L[g][c.index]))
            denom++
    beta = Math.min(ratio / denom, 0.5)                  // 0/0 = NaN when denom == 0 (see note)
    lb = Math.log10(beta), lnb = Math.log10(1.0 − beta)
    cum = 0.0
    for c in containers (same order), skipping c.index == −1:
        if pred(c):
            LPdF = (c.pf + 0.0000001 <= t) ? −∞ : L[f][c.index]
            cum += approximateLog10SumLog10(lb + LPdF, lnb + L[g][c.index])
        else:
            cum += L[g][c.index]
    LPsi = t + cum
    if LPsi > maxL: maxL = LPsi, lpf = t                 // strict >
return {maxL, lpf}
```

FRD notes:

- **The NaN `beta` is harmless.** `denom == 0` means no non-disqualified read matches `pred`, so the second loop never uses `lb`/`lnb`. Port it with Java `Math.min` semantics anyway (`RJ/jmath.rs:751`).
- **Two-argument `approximateLog10SumLog10`** (`H/utils/MathUtils.java:467-480`): it swaps so that `a <= b`, returns `b` when `a == −∞`, and otherwise returns `b + (diff < 8.0 ? JacobianLogTable.get(diff) : 0.0)`. rgatk has it (`R/gatk_math.rs:97`).
  - With `LPdF = −∞`, the first loop adds `Math.pow(10, −∞) = 0`.
  - With `beta = 0`, `lb = −∞` and the term reduces to `L[g]` (since `lnb = 0`).
- **Disqualified reads set thresholds but are never scored.** They are part of `T` (their MQ values), but they are skipped in both loops.
- **Ploidy 1:** every genotype is homozygous, so FRD can raise **every** GL.
- **Ploidy 2:** only hom-ref and hom-alt entries change. FRD with `f = ref` raises hom-alt GLs; FRD with `f = alt` raises hom-ref (and other hom-alt) GLs.

#### 5.7 AF, QUAL and genotype assignment

**Unchanged from normal mode.** `GenotypingEngine.calculateGenotypes`, the AF calculator, the QUAL threshold of 30, `USE_PLS_TO_ASSIGN`, GQ and MLEAC/MLEAF contain no flow-specific code: a grep for "flow" in `H/tools/walkers/genotyper/` hits only comments about integer overflow. The genotype prior calculator is `assumingHW` because there are no DRAGstr params (HCGE `:368-369`).

They see different inputs:

- the FRD-raised PLs;
- the soft-unclipped read set;
- the HashMap-ordered haplotypes, which give the ALT order through the `"HC"+i` sources (`AssemblyBasedCallerUtils.java:617-634`).

Physical phasing stays off in VCF mode, whatever the ploidy (`HaplotypeCallerEngine.java:378-380, 393-396`).

#### 5.8 Ploidy 1 and 2

- **Genotype counts.** Ploidy 1 has `n` genotypes; ploidy 2 has `n(n+1)/2`. The baseline het formula (`approximateLog10SumLog10(l1 + log10(1), l2 + log10(1))` summed − `n·log10(2)`) is only used at ploidy 2. The linear-space path needs ploidy > 2 and more than 2 alleles (`GenotypeLikelihoodCalculator.java:70`).
- **FRD** behaves as in 5.6.
- **ExcessHet** is absent at ploidy 1, as in normal mode.
- **Hand-off, high priority: ploidy 1 very likely crashes in GATK.**
  - `AlleleFilteringHC.getAlleleLikelihoodVsInverse` reads `pls[2]` (`H/tools/walkers/haplotypecaller/AlleleFilteringHC.java:66-67`). Its genotypes come from the engine's ploidy model (`:55`) over the two alleles `[not, allele]`, so at ploidy 1 `pls.length == 2`.
  - It is called for **every** active allele of every connected component (`AlleleFiltering.java:187`). So any region with at least one event should throw `ArrayIndexOutOfBoundsException`, unless `--flow-filter-alleles false` is given explicitly.
  - Confirm with the oracle before planning ploidy-1 parity: without a working GATK run there is nothing to match.

---

### 6. Annotations, header lines, record differences

#### 6.1 Active annotations

| Source | What | Where |
|---|---|---|
| default groups | `StandardAnnotation` + `StandardHCAnnotation`, the same set as normal mode (AC/AF/AN, BaseQRankSum, DP, ExcessHet, FS, MLEAC/MLEAF from calling, MQ, MQRankSum, QD, ReadPosRankSum, SOR; FORMAT GT:AD:DP:GQ:PL) | `HaplotypeCallerEngine.java:284-286`; rgatk `R/annotate/mod.rs:3-20` |
| added because `filterAlleles` | `HaplotypeFilteringAnnotation` → `ASSEMBLED_HAPS`, `FILTERED_HAPS` | `HaplotypeCaller.java:235-242` |
| flag | `SUSP_NOISY_ADJACENT_TP_VARIANT` when `loc ∈ suspiciousLocations` | HCGE `:271-273` |
| collapse tag | `XC` copied from the merged site | HCGE `:541-545` |
| not added | `StandardFlowBasedAnnotation` (CycleSkipStatus, GcContent, HmerIndelLength, …) | the group is not in the defaults; implementers in `H/tools/walkers/annotator/flow/` |

The annotation classes have no flow-specific code. Their inputs change:

- **Read set:** soft-unclipped overlap (5.3), and MQ 1-19 reads (5.5).
- **Likelihood values:** flow scores normalised at −4.5. They decide `BestAllele.isInformative` (AD, FORMAT DP, FS/SOR tables, rank sums).
- **Calls:** FRD PLs reach QUAL, QD, GQ, AC/AF.

#### 6.2 New INFO keys, values and formatting

- **`ASSEMBLED_HAPS` / `FILTERED_HAPS`** (`H/tools/walkers/annotator/HaplotypeFilteringAnnotation.java:24-40`).
  - A `JumboInfoAnnotation`. It runs on every call because HCGE passes `Optional.ofNullable(preFilteringAlleleLikelihoods)` (`:539`; `H/tools/walkers/annotator/VariantAnnotatorEngine.java:401-407`).
  - Values: `Integer` `preFilter.alleles().size()` (haplotypes after uncollapse, before filtering) and `preFilter.getFilteredHaplotypeCount()` (set at `AlleleFiltering.java:78`). Both are constant within a region.
  - Written with `Integer.toString`.
- **`SUSP_NOISY_ADJACENT_TP_VARIANT`.** The value is `Boolean true`, written as the bare key.
- **`XC`.**
  - An event gets the attribute `"1"` (a **String**) only for SNP/MNP events on a collapsed haplotype (`H/utils/haplotype/EventMap.java:131-133`). `Event.convertToVariantContext` copies the attributes to the event's VC (`H/utils/haplotype/Event.java:70-76`).
  - `getVariantsFromActiveHaplotypes` deduplicates events with a `HashSet<Event>`, whose equality ignores attributes (`Event.java:115-128`). So the **first haplotype carrying the event decides** whether its VC has `XC`.
  - `simpleMerge` keeps an attribute present in some VCs and consistent among those that have it (`H/utils/variant/GATKVariantContextUtils.java:1210-1226`; INFO in a `TreeMap`, `:1277`). So the merged site has `XC=1` iff any merged VC had it.
  - It is copied onto the annotated call **after** annotation and **before** `reverseTrimAlleles` (HCGE `:541-549`).
  - Written as `XC=1`.
- **Order.** INFO keys are written in TreeMap order (as rgatk already does), so `ASSEMBLED_HAPS` sorts between `AN` and `BaseQRankSum`, `FILTERED_HAPS` before `FS`, `SUSP_…` after `SOR`, and `XC` last.

#### 6.3 Header lines added

- **New lines,** from `HaplotypeCallerEngine.makeVCFHeader` and the annotation descriptions:

  ```
  ##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description="Haplotypes detected by the assembly region before haplotype filtering is applied">
  ##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description="Haplotypes filtered out by the haplotype filtering code">
  ##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT,Number=0,Type=Flag,Description="Indicates a locus where false positive allele might be affecting a true positive allele">
  ##INFO=<ID=XC,Number=1,Type=Integer,Description="Indicates longer hmer collapsing took place (this is a flow-based specific tag)">
  ```

  Sources:
  - `H/utils/variant/GATKVCFHeaderLines.java:251-252, 268-269`;
  - `XC` is added iff the collapse size is `> 0` or `DETERMINE_COLLAPSE_THRESHOLD`, which `STANDARD` sets (`HaplotypeCallerEngine.java:561-563`);
  - `SUSP_…` is added iff `filterAlleles` (`:565-567`).
- **The flag line is written with `Number=0`,** although GATK declares it with count 1 (`GATKVCFHeaderLines.java:252`): htsjdk forces flags to count 0 (`HJ/variant/vcf/VCFCompoundHeaderLine.java:271-272`, encoded at `:301-305`). `XC` is declared `Integer` while the value is the String `"1"`; the text is the same.
- **No other header change.** In particular there is no `PGT/PID/PS` (phasing off). rgatk's INFO list is static (`R/vcf_out.rs:41-66`); `R/variant.rs:218-228` already supports `Str` and `Flag` values.
- **`##GATKCommandLine` hand-off.** GATK captures the command line in `parseArgs` **before** `customCommandLineValidation` installs the mode (`H/cmdline/CommandLineProgram.java:243-249`). The header therefore lists the **pre-mode** values, e.g. `--likelihood-calculation-engine PairHMM`, `--apply-frd false`, `--flow-filter-alleles false`, next to `--flow-mode ADVANCED`. rgatk's command-line line (`R/vcf_out.rs:524`) must reproduce that, not the effective values.

#### 6.4 Record differences, summarised

- **Same layout:** FORMAT `GT:AD:DP:GQ:PL`, unphased `/`, never `LowQual` (VCF mode).
- **Extra INFO:** `ASSEMBLED_HAPS`, `FILTERED_HAPS` on every record; `SUSP_NOISY_ADJACENT_TP_VARIANT` and `XC=1` on some.
- **Value changes:** values change through the flow likelihoods, FRD and the soft-unclipped read set.
- **ALT order** follows the HashMap haplotype order (5.2).

---

### 7. Floating-point and Java-math details a bit-exact port must copy

#### 7.1 Types and operations in the flow path

| Item | Type / operation | Where |
|---|---|---|
| flow matrix, probabilities, scores, thresholds | `double` only; no `float` | FBR `:82-112`; FBALE throughout |
| base quality → prob | `Math.pow(10, -(double)q/10)` with `q` a **signed byte** | FBR `:316-317` |
| `tp` | signed byte, added to an `int` run | FBR `:356` |
| matrix fill | `==` against 0.001, else `+=`; then sequential sum over rows `0..maxHmer−1`; `Math.max(0.1, 1−sum)` | FBR `:356-360, 339-342` |
| clipProbs threshold | `0.001*3` (= 0.003), `<=` | FBR `:822-825` |
| spreading | sequential sum, `/ (double)(maxHmer−call+1)`, `Math.max(·, 0.001)` | FBR `:262-266` |
| score | `Math.log10` per flow, sequential `+=`; `Precision.equals` 1-ulp fast path to the constants `Math.log10(0.988)` and `Math.log10(0.001)` | FBALE `:34-35, 439-447` |
| key → row | `& 0xff`, clamp to `maxHmer+1`, then `min(·, maxHmer)` in `getProb`; `p > 1 → 1` | FBALE `:434-435`; FBR `:444-447` |
| static disqualification | `Math.ceil`, `Math.log10(0.02)`, `Math.log10(0.001)` | FBALE `:135-142` |
| dynamic disqualification | sequential sums, `Math.sqrt`, `* −0.1` | `ReadLikelihoodCalculationEngine.java:137-153` |
| FRD | `Math.pow(10,·)`, `Math.log10(beta)`, `Math.log10(1.0−beta)`, `approximateLog10SumLog10` (Jacobian table), Java `Math.min`/`Math.max`, `Double::compareTo` sort, `+ 0.0000001 <=` | GLCD `:340-398, 418-445` |
| MQ → phred | `1.0*(int)/(int)` then `int + double*int` | `DRAGENMappingQualityReadTransformer.java:30-36` |
| baseline GL | `MathUtils.sum` and `IndexRange.sum`, both sequential (`H/utils/IndexRange.java:181-188`) | `GenotypeLikelihoodCalculator.java:86-98` |

No `StrictMath`, no `FastMath` and no `float` are reached in the flow-specific code at ploidy ≤ 2. (`FastMath.max` appears only in the ploidy > 2 rescale, `GenotypeLikelihoodCalculator.java:132`.) The Commons Math dependency is `Precision.equals`.

#### 7.2 Math vs StrictMath, by platform

- **On the oracle so far (JDK 17.0.21, arm64),** rgatk pins `Math.* == StrictMath.*` (fdlibm) bit for bit for `log`, `log10`, `exp`, `pow` (`RJ/jmath.rs:1-16` and the fixtures it names). So `jmath::log10` and `jmath::pow` are the right functions there, and the earlier recon's uncertainty is settled for that platform.
- **Not settled for Linux x86-64.** HotSpot on x86-64 is commonly built with intrinsic stubs for `Math.log10/pow/exp/log` that are not guaranteed equal to `StrictMath`. This is background knowledge, not checked: OpenJDK source is off limits here.
  - The flow path calls `Math.log10` once per flow per read per haplotype and `Math.pow` once per base, so an ulp difference would show up there first.
  - **If any flow oracle is produced on Linux x86-64, re-run `jmath_math_digests.tsv` on that JVM first.**
- **Determinism is not affected:** the interpreter and compiled code use the same routine within a JVM.

#### 7.3 Things that look harmless but are not

- **Use Java `Math.max`/`Math.min` semantics** (NaN wins; −0.0 < 0.0) for `callProb`, `fill`, `beta` and the FRD `out[]` max (`RJ/jmath.rs:731, 751`).
- **No FMA.** Rust does not contract `a*b+c` by default; keep it so, and never use `mul_add`.
- **Strict operation order in the summations.** Never vectorise the score loop or the FRD sums into pairwise reductions. Doing the haplotype × read matrix in parallel is fine (section 4).

---

### 8. Delta table

"Java lines" are the GATK lines that must be read and ported, comments excluded, rounded.

| # | Change in flow ADVANCED | GATK location | rgatk today (`R/` at aa72fa3) | Work | Java lines |
|---|---|---|---|---|---|
| 1 | Likelihood engine = FlowBasedAlignmentLikelihoodEngine (driver, trimToHaplotype, all-vs-all fill, normalise, disqualify) | FBALE `:57-121, 152-220` | PairHMM engine only: `read_likelihood_engine.rs:322-391`; `pairhmm.rs` | medium | ~120 |
| 2 | Read ↔ haplotype score (`haplotypeReadMatching` + optimized score) | FBALE `:243-310, 403-460`; `ReadUtils.java:683-706` (rgatk has `read_order.rs:172-206`) | none | medium | ~130 |
| 3 | FlowBasedRead `tp` matrix: key, fill, call prob, clipProbs, spreading, applyAlignment, base/flow clipping, shiftColumnUp, getProb, validity | FBR `:199-348, 352-364, 444-476, 548-685, 772-777, 784-831` | none | large | ~350 |
| 4 | Flow key codec, FlowBasedHaplotype, RG info (PL/FO/mc), flow clipping helpers | `FlowBasedKeyCodec.java:18-79`; `FlowBasedHaplotype.java:26-73`; `FlowBasedReadUtils.java:54-95, 168-178, 195-208, 229-272`; `NGSPlatform.java:83-98` | none | medium | ~200 |
| 5 | `Precision.equals(x, y)` (1 ulp) as a public helper | Commons Math 3.5 (used at FBALE `:441-444`) | private `precision_equals_ulps` in `RJ/commons_math/gamma.rs:438` | small | ~30 |
| 6 | Disqualification: flow static formula + dynamic BQ table, min of the two | FBALE `:133-144`; `ReadLikelihoodCalculationEngine.java:98-178` | static PairHMM formula only (`read_likelihood_engine.rs:226-238, 386-389`); removal generic (`likelihoods.rs:396-418`) | small | ~70 |
| 7 | Parallel fill (2 threads) | FBALE `:68-70, 197-219` | `help.rs:91` `run_chunks` reusable as is | small | ~25 |
| 8 | MQ genotyping threshold 1 | `HaplotypeCallerEngine.java:1136-1153`; arg `HaplotypeCallerArgumentCollection.java:359` | const 20: `region_assembly.rs:40, 315-319` | small | ~5 |
| 9 | Soft-unclipped retain predicate (FRD on) | HCGE `:164, 194-197, 342-364` | `target.overlaps(read)`: `genotyping.rs:384-389, 426-428` | small | ~20 |
| 10 | DRAGENGenotypesModel: read containers, feather-end sorts, baseline + max | DGM `:68-295` | `IndependentSampleGenotypesModel` only: `genotyping.rs:398`; baseline reusable `genotype_likelihoods.rs` | medium | ~200 |
| 11 | FRD likelihoods (critical MQ values, 3 strand models, β, max over thresholds) + DRAGEN MQ→phred | GLCD `:221-303, 318-445`; `DRAGENMappingQualityReadTransformer.java:30-40` | none | medium | ~170 |
| 12 | `SUSP_NOISY_ADJACENT_TP_VARIANT` flag from `suspiciousLocations` | HCGE `:271-273`; `HaplotypeCallerEngine.java:928-940` | none (needs the allele filter, **hand-off**) | small | ~5 |
| 13 | `XC` attribute: event attribute → VC → `simpleMerge` attribute merge → call | `EventMap.java:131-133`; `Event.java:70-76, 107-110`; `GATKVariantContextUtils.java:1209-1226`; HCGE `:541-545` | events/sites carry no attributes (`genotyping.rs:46-51`) | small | ~40 |
| 14 | `ASSEMBLED_HAPS` / `FILTERED_HAPS` | `HaplotypeFilteringAnnotation.java:24-40`; `VariantAnnotatorEngine.java:401-407`; `AlleleFiltering.java:78` | none | small | ~20 |
| 15 | Header lines: XC, SUSP (Number=0), ASSEMBLED_HAPS, FILTERED_HAPS | `HaplotypeCallerEngine.java:561-567`; `GATKVCFHeaderLines.java:251-252, 268-269`; `HJ/.../VCFCompoundHeaderLine.java:271-272` | static list `vcf_out.rs:41-66` | small | ~10 |
| 16 | `##GATKCommandLine` shows pre-mode argument values | `CommandLineProgram.java:243-249` | `vcf_out.rs:524` (CLI section, **hand-off**) | small | — |
| 17 | `AlleleLikelihoods.removeAllelesToSubset`, `changeAlleles` (needed by uncollapse and filtering) | `AlleleLikelihoods.java:215-230` + `changeAlleles` | not ported (`likelihoods.rs:25-27`) | small (**hand-off**) | ~40 |
| — | Unchanged: normalisation, marginalize + shared filtered list, baseline GLs, AF/QUAL, subsetting, GQ, annotation code, number formatting | — | present | none | — |

Rough total for this area: **~1,400 Java lines**, giving an estimated ~1,500-2,000 lines of Rust plus tests. About two-thirds is the flow read/haplotype model (rows 1-4); about a quarter is FRD/DRAGEN (rows 10-11).

---

### 9. Surprises a faithful port could get wrong, ranked

1. **Ploidy 1 probably cannot produce an oracle.** `AlleleFilteringHC` reads `pls[2]` on a two-genotype haploid array in every region with an event (5.8). Run GATK once with `--sample-ploidy 1` before committing to ploidy-1 parity.
2. **Platform-dependent `Math.log10`/`Math.pow`.** Bit-parity is pinned on arm64 only (7.2). The flow path is the heaviest user of both.
3. **The shared filtered-evidence bug becomes visible.** It is already ported. FRD is its first consumer: event *k*'s FRD thresholds come from disqualified reads that survived every earlier event's overlap test, with their **original** (not realigned) alignment (5.4, 5.2.3).
4. **FRD summation order.** The order comes from two stable sorts (feather end descending, BQ ascending, `int` subtraction comparators) concatenated forward then reverse. Disqualified reads take part in the sort and the thresholds but not the sums. A different order changes the last bits of the GLs, and then PLs at .5 boundaries.
5. **Read-model quirks that are easy to "fix" by mistake:**
   - `parseSingleHmer` **replaces** instead of adding when a cell equals 0.001 exactly;
   - `clipProbs` runs after the call probability;
   - `shiftColumnUp` fills 0, not 0.001;
   - boundary columns are spread twice;
   - `trimToHaplotype` counts soft-clipped bases;
   - `haplotypeReadMatching` uses the **untrimmed** read length;
   - `& 0xff` on haplotype hmers.
6. **The retain predicate changes the read set everywhere.** It is soft-unclipped overlap with `equalsIgnoreCase` on the contig and the realigned reads' soft bounds. It changes AD/DP/QD/FS/SOR/rank sums as well as genotypes (5.3).
7. **`Precision.equals` fast path.** It is a 1-ulp tolerance that substitutes a constant: port the optimized score, not the plain one (3.6).
8. **FRD at ploidy 1 touches every genotype;** at ploidy 2 `f = ref` adjusts hom-alt (5.6).
9. **Read-group handling.**
   - The flow order and `maxClass` come from the **first read** of the sample, and only `FO[0..4]` is used.
   - `mc` changes the dominant call probability: 0.988 at 12, 0.98 at 20.
   - Wrong PL/FO causes an NPE rather than a fallback.
   - `tp:reference` is ignored (3.2).
   - `tp` must be `B:c`, and `t0`, if present, must be `Z`.
10. **VCF text details:** `Number=0` for the flag header; `XC` decided by the first haplotype carrying the event; `##GATKCommandLine` with pre-mode values (6.2-6.3).
11. **HashMap haplotype order** (from allele filtering) drives the ALT order and realignment ties. The infrastructure exists (`RJ/hash_order.rs`), but allele filtering must use it (**hand-off**).
12. **The NaN in FRD `beta`** looks like a bug but is never consumed. Do not "fix" the 0/0, and keep Java `Math.min` semantics.

---

### 10. Check of the 2026-12-05 recon (`likelihood-genotyping.md`)

Verified as written: 0.1-0.7, 1.1 (except as noted), 1.2-1.6, 2.1, 2.2, 2.3, 2.5, 3.1, 3.2, 3.4 (ploidy-1 crash: same reading), 3.6 steps 2-5, 4.1 (except the flag), 5.3.

| Earlier claim | Correction |
|---|---|
| §1.2 "PL=LS454 is accepted" | It is accepted by `ReadGroupInfo` (`FlowBasedReadUtils.java:65-67`), but without `FO` the flow order is null and FBALE `:163` throws an NPE. |
| §1.4 item 1, `tp`/`t0` hard-clipped with the bases | True, but **only if the RG has `FO`** (`SAMRecordToGATKReadAdapter.java:768-770`) and the tag length equals the old base count. |
| §1.6 step 3, `readLen = read.getLength()` | It is the untrimmed SAM base count: `applyBaseClipping` changes only the key/matrix (`SAMRecordToGATKReadAdapter.java:273-276`). |
| §2.1, threshold `min(dynamic, static)` | Exactly: `dynamic < static ? dynamic : static` (`ReadLikelihoodCalculationEngine.java:106-119`); NaN goes to static. |
| §3.6 item 1, "SNP offset is `getReadIndexForReferenceCoordinate(read, subsetStart + 2)`, the stranded unclipped start" | The offset is the read index at `subsetStart + 2` (from the soft start). The stranded unclipped start is a separate container field, unused by the sorts (DGM `:98, 116-119, 217-223`). |
| §3.6 item 4, "NaN when denom = 0: Java `Math.min` propagates NaN, Rust does not" | The NaN is real but never reaches a result: no matching read uses it (5.6 note). Keep Java semantics anyway. |
| §3.6, FRD reads | Add: disqualified reads are not realigned (`changeEvidence` skips the filtered list, `AlleleLikelihoods.java:567-585`). |
| §4.1, `SUSP_NOISY_ADJACENT_TP_VARIANT` "header lists Number=1" | The header is **written with `Number=0`**: htsjdk resets flag counts (`VCFCompoundHeaderLine.java:271-272`). |
| §4.1, `XC` | Add: the value is the String `"1"`, the first haplotype carrying the event wins, and it is merged by `simpleMerge`'s consistent-attribute rule (6.2). |
| §5.2, Math vs StrictMath on arm64 "verify with probes" | Settled by rgatk's fixtures (`RJ/jmath.rs:1-16`, JDK 17.0.21 arm64: `Math == StrictMath`). Still open for any x86-64 oracle (7.2). |
| (new) | `##GATKCommandLine` records the pre-mode values (`CommandLineProgram.java:243-249`). |
| (new) | With `mc` absent, the dominant call probability is exactly `0.988` (3.3), so the 0.988 fast path is exact in the common case. |

---

### 11. Hand-offs from this section

- **Front end.** Things this section relies on:
  - the `tp`/`t0` hard-clip with the bases (only when the RG has `FO`);
  - MQ read filter 1;
  - `--min-base-quality-score 0` (`minTailQuality = −1`, `HaplotypeCallerEngine.java:295`);
  - read-group PL/FO/mc parsing;
  - `tp` must be `B:c`.
- **Assembly / collapsing.**
  - The likelihoods are computed on **collapsed** haplotypes, then uncollapsed by `changeAlleles` + `marginalize` over a LinkedHashMap of identical sequences (`HaplotypeCallerEngine.java:1046-1061`).
  - The `XC` source is `haplotype.isCollapsed()` (`EventMap.java:131`).
- **Allele filtering.**
  - `suspiciousLocations`;
  - `removeAllelesToSubset` and the HashMap haplotype order;
  - `setFilteredHaplotypeCount` (feeds `FILTERED_HAPS`);
  - the ploidy-1 `pls[2]` crash.
- **GVCF.** Not covered: the reference model, `<NON_REF>`, GQ bands.
