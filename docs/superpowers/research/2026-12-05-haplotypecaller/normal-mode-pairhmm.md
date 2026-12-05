# HaplotypeCaller 4.6.2.0, NORMAL mode on macOS arm64: PairHMM, likelihood engine, normal-mode deltas, filters, numerics

Paths are relative to `reference/gatk/src/main/java/org/broadinstitute/hellbender/`. Abbreviations: `HC/` = `tools/walkers/haplotypecaller/`, `PH/` = `utils/pairhmm/`, `HCE` = `HC/HaplotypeCallerEngine.java`, `ABCU` = `HC/AssemblyBasedCallerUtils.java`, `PHLCE` = `HC/PairHMMLikelihoodCalculationEngine.java`, `RLCE` = `HC/ReadLikelihoodCalculationEngine.java`, `AL` = `utils/genotyper/AlleleLikelihoods.java`.

Unlike the assembly report, the key claims here were **checked by running code** against the oracle jar and JDK 17.0.21 (Homebrew openjdk@17, arm64). The JVM is the one `scripts/oracle/gatk` uses. The probe sources and outputs are in `/private/tmp/claude-501/s/591292232259/scratchpad/hmmnum.W6qL/`; §7 describes them.

---

## 0. Run configuration in NORMAL mode vs the ADVANCED report (`assembly.md`)

`flowMode` defaults to `NONE` (`HC/HaplotypeCallerArgumentCollection.java:176`), so `isFlowBasedCallingMode()` is false (HCArgColl:320-322). `ModeArgumentUtils.setArgValues` is never called (`HC/HaplotypeCaller.java:202-207`). Every value is the plain `@Argument` default.

| item | NORMAL (this run) | ADVANCED (assembly.md) | cite |
|---|---|---|---|
| likelihood engine | **PairHMM** | FlowBased | `HC/LikelihoodEngineArgumentCollection.java:42` |
| `--pair-hmm-implementation` | FASTEST_AVAILABLE, which becomes **LoglessPairHMM** on arm64 (§1.1) | n/a | LEAC:72 |
| `--pcr-indel-model` | **CONSERVATIVE** (rate factor 3.0) | n/a | LEAC:85, PHLCE:61 |
| `--pair-hmm-gap-continuation-penalty` | 10 | n/a | LEAC:61 |
| `--base-quality-score-threshold` | 18 | n/a | LEAC:48, `PH/PairHMM.java:31` |
| `--phred-scaled-global-read-mismapping-rate` | 45, giving log10 = 45 * -0.1 = **-4.5 exactly** | same | LEAC:101, ABCU:286-289, `utils/QualityUtils.java:188-190` |
| `--expected-mismatch-rate-for-read-disqualification` | 0.02 | same | LEAC:65, RLCE:190 |
| dynamic read disqualification | **off** (threshold constant 1.0 unused) | on, 10 | LEAC:116,124 |
| `--disable-cap-base-qualities-to-map-quality` | false, so BQ is **capped to MQ** | n/a | LEAC:109 |
| symmetric normalizing | on (`!disableSymmetricallyNormalizeAllelesToReference`) | n/a | LEAC:105, ABCU:271 |
| `modifySoftclippedBases` (engine ctor arg) | `!softClipLowQualityEnds` = **true**, so the HMM does NOT re-clip soft clips | n/a | HCE:337, PHLCE:287 |
| DRAGstr | off: `dragstrParams` path null, `DragstrParamUtils.parse(null)` returns null | same | LEAC:51, `utils/dragstr/DragstrParamUtils.java:76-79`, PHLCE:144,339-341 |
| `min-base-quality-score` (mbq) | **10** | 0 | `HC/AssemblyBasedCallerArgumentCollection.java:163` |
| assembly base gate | `qual >= 10` and base != N | `>= 0` | ABCArgColl:78, `HC/readthreading/AbstractReadThreadingGraph.java:1072-1073` |
| low-quality tail clip | **hard clip of tails with qual <= 9** (`(byte)(mbq-1)`) | none | ABCU:340, 144-145; `utils/clipping/ReadClipper.java:229-258` |
| `override-fragment-softclip-check` | false | true | ABCArgColl:155 |
| soft clips in finalizeRegion | **hard-clipped** for unpaired reads (see §3.1) | reverted to M | ABCU:141-142 |
| `adaptive-pruning` | **false**, so `LowWeightChainPruner(minPruneFactor = 2)` | Adaptive, pruneFactor 0 | `HC/HaplotypeCallerReadThreadingAssemblerArgumentCollection.java:24,44`; `HC/readthreading/ReadThreadingAssembler.java:103-104` |
| `minimum-mapping-quality` read filter | **20** | 1 | HCE:194,465 |
| `mapping-quality-threshold-for-genotyping` | **20** | 1 | HCArgColl:200, HCE:1142 |
| `flow-filter-alleles` (`filterAlleles`) | **false**, so no AlleleFiltering and no `HaplotypeFilteringAnnotation` | true | ABCArgColl:377; HCE:927-941; `HC/HaplotypeCaller.java:238-240` |
| `flow-assembly-collapse-hmer-size` | **0**, so no `LongHomopolymerHaplotypeCollapsingEngine`, no uncollapse, no XC header | -1 | ABCArgColl:340; ABCU:370-377; HCE:561, 1046-1061 |
| apply-frd / apply-bqd | false / false: standard genotyping model; read-overlap predicate is `target.overlaps(read)` | frd true | HCArgColl:180,184; `HC/HaplotypeCallerGenotypingEngine.java:77,342-350` |
| kmer sizes, max haplotypes, dangling-branch length, maxMnpDistance, pileup/PDHMM | unchanged: 10/25, 128, 4, 0, off | same | assembly.md §0 |
| active-region pileup | `calcGenotypeLikelihoodsOfRefVsAny(..., minBaseQualityScore=10, ...)` | mbq 0 | HCE:694-698 (walker area) |
| physical phasing | **forced off when `--sample-ploidy` != 2** (logged) | same | HCE:378-381 (genotyping area) |

### PL:ULTIMA / FO have NO effect in normal mode
- Platform checks happen only through `FlowBasedReadUtils.getReadGroupInfo` / `isFlowPlatform`. Both first require flow tags (`hasFlowTags`, `utils/read/FlowBasedReadUtils.java:168-205`).
- Their only HC callers are `FlowBasedHMMEngine:224`, `FlowBasedAlignmentLikelihoodEngine:160` and `determineFlowAssemblyColapseHmer`. The last is ABCU:418, reached only when collapse size == -1. None of these is reachable with engine=PairHMM and collapse size 0.
- `FlowBasedRead` is never constructed.
- The flow annotators (`HmerIndelLength`, `HmerIndelNuc`, ...) implement `StandardFlowBasedAnnotation` (`tools/walkers/annotator/flow/StandardFlowBasedAnnotation.java:8`). That group is not in HC's defaults, which are `StandardAnnotation` + `StandardHCAnnotation` (HCE:284-286).
- `NGSPlatform`/`getPlatform` is used only by the BQSR "non-Illumina" warning (`utils/Utils.java:1097-1102`, called from BQSR tools only). Nothing in the HC path uses it.
- Flow read filters (`engine/filters/flow/*`) are not in the default filter list.
- Result: reads with PL:ULTIMA + FO but no `tp`/`t0` are treated exactly like Illumina reads.

---

## 1. PairHMM selection and exact math

### 1.1 Selection on macOS arm64 (verified by running it)
`PairHMM.Implementation.FASTEST_AVAILABLE` (`PH/PairHMM.java:79-98`) runs this chain:
1. `new VectorLoglessPairHMM(OMP, args)`. This calls `IntelPairHmmOMP.load(null)` (`PH/VectorLoglessPairHMM.java:69-75`).
   - GKL `IntelPairHmm.load` (javap) first calls `IntelGKLUtils.load`. That extracts `com/intel/gkl/native/libgkl_utils.dylib`, which is **x86_64 only**. `dlopen` fails with "incompatible architecture (have 'x86_64', need 'arm64')".
   - `NativeLibraryLoader.load` catches `Exception`/`Error` and returns false (javap exception table). `load` returns false, so `HardwareFeatureException` is thrown. It is caught and logged at INFO "OpenMP ... not supported".
   - There is also no `libgkl_pairhmm_omp.dylib` in the jar at all.
2. `new VectorLoglessPairHMM(AVX, args)` fails the same way. That logs the WARN "Machine does not have the AVX instruction set ... Falling back to the MUCH slower LOGLESS_CACHING implementation!" and returns **`new LoglessPairHMM()`** (PairHMM.java:88-97).
3. Probe output: `FASTEST_AVAILABLE -> org.broadinstitute.hellbender.utils.pairhmm.LoglessPairHMM`.

`--native-pair-hmm-use-double-precision` and `--native-pair-hmm-threads` have **no effect**:
- They live only in `PairHMMNativeArguments` (`HC/PairHMMNativeArgumentCollection.java:11-22`).
- Those arguments reach only `VectorLoglessPairHMM`'s constructor (`pairHmm.initialize(args)`, VLPH:81).
- `new LoglessPairHMM()` takes no arguments.

Class chain: `LoglessPairHMM` (105 lines) extends `N2MemoryPairHMM` (65), which extends `PairHMM` (403). It uses `PairHMMModel` (419) and `QualityUtils` (419).

### 1.2 Driver: `PairHMM.computeLog10Likelihoods` (PairHMM.java:196-247)
- Called once per sample matrix (PHLCE:196-198, 272).
- `initialize(readMaxLen, hapMaxLen)` is called whenever lengths grow (L206-210). `PHLCE.initializePairHMM` also calls `pairHMM.initialize(haplotypes, reads, ...)` once **per region** (PHLCE:252-258). That reaches PairHMM:162-164, then N2MemoryPairHMM:27-36. So all matrices are **freshly allocated (zeroed) every region**, and `previousHaplotypeBases = null` (PairHMM:148).
  - Sizes: `match/insertion/deletion/prior[readMax+1][hapMax+1]`, `transition[readMax+1][6]`.
- Loop order: reads outer, haplotypes inner, in `logLikelihoods.alleles()` order.
- Per read, the imputator (§2.3) supplies GOP/GCP arrays.
- `isFirstHaplotype` is the constant **`true`** (L228) and is passed as `recacheReadValues`.
- The result is stored with `logLikelihoods.set(a, readIndex, lk)`.

**Caching is effectively disabled.** Because `recacheReadValues` is always true:
- `hapStartIndex` is reset to 0 on every call (L297), so the "haplotype prefix reuse" never happens. `nextHapStartIndex` (L301, 313) is computed but overwritten next call.
- `initializeProbabilities` (transitions) is recomputed for every (read, haplotype) (LoglessPairHMM.java:38-43).
- `initializePriors` recomputes the full read x hap prior matrix (L45, 79-93).

The only cross-call state is deletion row 0:
- It is (re)written only when `previousHaplotypeBases == null || previousHaplotypeBases.length != haplotypeBases.length` (L30-36).
- Its value depends only on the haplotype length, so the skip is value-neutral.
- Row 0 of M/I and column 0 of M/I/D are never written (loops start at 1). They stay at the allocation zeros.

**Conclusion: each (read, haplotype) likelihood is a pure function of (hap bases, read bases, quals, GOPs, GCP). Order and caching cannot change results.**

Validation (`PairHMM.computeReadLikelihoodGivenHaplotypeLog10`, L275-316):
- Lengths must match.
- `result <= 0.0`, otherwise `IllegalStateException` via `Utils.validate`.
- `isValidLog10Probability` (`result <= 0.0`, `utils/MathUtils.java:866`), so **-Infinity is accepted**.

### 1.3 The recurrence: `LoglessPairHMM.subComputeReadLikelihoodGivenHaplotypeLog10` (L20-68)
All values are `double`. `R` = read length and `H` = haplotype length; matrices are 1-based with row/col 0 as padding.

```
INITIAL_CONDITION      = Math.pow(2, 1020)             // = 2^1020 exactly, bits 0x7fb0000000000000 (L8)
INITIAL_CONDITION_LOG10 = Math.log10(2^1020)           // = 307.0505955772608, bits 0x407330cf3d4eda85 (L9)
TRISTATE_CORRECTION    = 3.0                           (L12)

D[0][j] = INITIAL_CONDITION / H   for j = 0..H         (L30-35; "free deletions" = local start on haplotype)
M[0][*] = I[0][*] = 0; M[i][0] = I[i][0] = D[i][0] = 0 for i>=1

prior[i+1][j+1] = (x==y || x=='N' || y=='N') ? qualToProb(q_i) : qualToErrorProb(q_i) / 3.0    (L84-91)
   x = read[i], y = hap[j]; byte equality (case-sensitive), so 'N' on either side counts as a match

for i in 1..=R:                      // read rows outer
  t = transition[i]                  // from read base i-1
  for j in 1..=H:                    // hapStartIndex is always 0
    M[i][j] = prior[i][j] * ( M[i-1][j-1]*t[mm] + I[i-1][j-1]*t[gapToMatch] + D[i-1][j-1]*t[gapToMatch] )
    I[i][j] = M[i-1][j]*t[matchToIns] + I[i-1][j]*t[insToIns]
    D[i][j] = M[i][j-1]*t[matchToDel] + D[i][j-1]*t[delToDel]

sum = 0.0; for j in 1..=H: sum += (M[R][j] + I[R][j])       // left-to-right; inner pair added first (L62-66)
return Math.log10(sum) - INITIAL_CONDITION_LOG10            (L67)
```

Port notes:
- Java `a*b + c*d + e*f` is evaluated `((a*b) + (c*d)) + (e*f)`. There is **no FMA**: Java never contracts, and Rust/LLVM does not contract without fast-math. Do **not** use `mul_add`, and do not reassociate.
- Do not use `f32` or SIMD lanes that change the order.
- `INITIAL_CONDITION / H` is a double division by `(double)H`.
- Note the initial transition: M[1][j] = prior * D[0][j-1] * `transition[1][indelToMatch]`. The start enters through the **gap-to-match** probability of read base 0. M[1][1] uses D[0][0], which is also set.
- The alignment is global in the read and local in the haplotype (free start through D row 0, free end through the sum over all j of the last row). Paths ending in D are excluded.

**Verified:** an independent Rust re-implementation of exactly this recurrence (`hmm.rs`) reproduced Java's pre-log `sum` **bit-for-bit on 3000/3000 random cases**. The cases had haplotypes of 20-620 bp, reads of 10-390 bp, random N bases, mismatches and 1-bp deletions, BQ 6-60, GOP 6-45, GCP 10. The transition and prior tables were taken from Java. The only final-result mismatches (2/3000) came from Rust's `f64::log10` (§5).

### 1.4 Transition and prior tables (`PH/PairHMMModel.java`, `utils/QualityUtils.java`)
Transition slots are `matchToMatch=0, indelToMatch=1, matchToInsertion=2, insertionToInsertion=3, matchToDeletion=4, deletionToDeletion=5` (PHM:21-51). `qualToTransProbs(dest, ins, del, gcp)` (PHM:107-117):
- `mm = matchToMatchProb(ins & 0xFF, del & 0xFF)`
- `matchToIns = qualToErrorProb(ins)`
- `matchToDel = qualToErrorProb(del)`
- `gapToMatch = qualToProb(gcp)`
- `insToIns = delToDel = qualToErrorProb(gcp)`

Each read position i fills `transition[i+1]` (PHM:158-172). It throws if any qual < 0 (signed byte), which a qual > 127 would trigger.

`qualToErrorProb(byte q)` = `qualToErrorProbCache[q & 0xff]` (QU:156-158). The cache is filled at class init as `Math.pow(10.0, q / -10.0)` for q = 0..254 (QU:48-57, 138-141).
- **Note: it divides by -10.0; it does not multiply by -0.1.** A port must use the same operation.
- `qualToProb(byte q) = 1.0 - qualToErrorProb(q)` (QU:83-85).

`matchToMatchProb` is a triangular table, built in a static block (PHM:71-94):
```
for i in 0..=254, offset accumulating (offset += ++i):
  for j in 0..=i:
    log10Sum = MathUtils.approximateLog10SumLog10(-0.1*i, -0.1*j)    // table-based approximation!
    log10mm  = Math.log1p(-Math.min(1, Math.pow(10, log10Sum))) * INV_LN10     // INV_LN10 = 1.0/Math.log(10)
    prob[offset+j] = Math.pow(10, log10mm)
lookup(ins, del): min/max of the two; index ((max*(max+1))>>1)+min; if max>254 use 1 - pow(10, approx(...)) (unreachable for byte quals <=127)
```
`approximateLog10SumLog10(a, b)` (`utils/MathUtils.java:467-480`):
- Swap so that a <= b. If a == -inf, return b.
- Otherwise return `b + (diff < 8.0 ? JacobianLogTable.get(diff) : 0)` with `diff = b - a`.

`JacobianLogTable` (MathUtils:406-429):
- `TABLE_STEP=0.0001`, `INV_STEP = 1.0/TABLE_STEP` (compute it the same way; do not write the literal 10000.0).
- `cache[k] = Math.log10(1.0 + Math.pow(10.0, -k * TABLE_STEP))` for k = 0..80000. Note `-k` is an int negation and then `(double)(-k) * 0.0001`.
- `get(d) = cache[fastRound(d * INV_STEP)]`, where `fastRound(d) = d>0 ? (int)(d+0.5) : (int)(d-0.5)` (MathUtils:428-430).

The mm values measured from the oracle (Java) are sufficient to cross-check a port:

| (ins, del) | mm | bits |
|---|---|---|
| 45, 45 | 0.9999367544467966 | 3fefff7b5d4d5b21 |
| 40, 40 | 0.9998 | 3feffe5c91d14e3c |
| 40, 45 | 0.9998683772233983 | 3feffeebf78f54ae |
| 30, 30 | 0.998 | 3fefef9db22d0e56 |
| 10, 10 | 0.8 | 3fe999999999999a |
| 6, 6 | 0.49762271369808414 | 3fdfd90cf0451f6b |

The full 0..100 x 0..100 table and qual 0..254 err/prob tables are dumped in `hmmnum.W6qL/dump.txt` (`err q errBits probBits`, `mm i d bits`).

### 1.5 Underflow and rounding
- There are no explicit guards: no rescaling, and no float-then-double retry like GKL has. Everything is real-space double, with the start scaled by 2^1020/H.
- Subnormals: the sum goes subnormal below about log10 = -614.7 (2.2e-308 / 2^1020), with progressively lost precision.
- It underflows to 0 below about -630.4, and then `Math.log10(0) = -Infinity` passes validation.
- `normalizeLikelihoods` (§2.4) later lifts such values to `best - 4.5`. So -Inf is harmless, *provided the port also does IEEE subnormal arithmetic with no flush-to-zero*. Rust on aarch64 leaves FPCR.FZ = 0 by default; do not enable FTZ or DAZ.
- Long Ultima reads (≥300 bp) against a badly mismatching haplotype can plausibly reach this range.

---

## 2. `PairHMMLikelihoodCalculationEngine` in normal mode

### 2.1 Construction (ABCU:258-271; PHLCE:119-162)
- Created with `(byte)gcpHMM=10`, dragstr null, `hmmType=FASTEST_AVAILABLE`, `resultsFile=null`, log10 mismapping -4.5, `pcrErrorModel=CONSERVATIVE`, `baseQualityScoreThreshold=18`, `dynamicDisq=false`, scale 1.0, expected error 0.02, `symmetricNormalize=true`, `disableCapToMQ=false`, `modifySoftclippedBases=true`.
- `pcrErrorModel` stays CONSERVATIVE because dragstr is null (PHLCE:144).
- `baseQualityScoreThreshold < 6` would throw (PHLCE:158-160).

### 2.2 Which reads enter the HMM (HCE:853-918)
1. `regionForGenotyping = assemblyResult.getRegionForGenotyping()`, i.e. reads after `finalizeRegion` and `trimTo` re-clipping to the trimmed padded span (see assembly.md §1.6).
2. Remove reads whose `AlignmentUtils.unclippedReadLength(r) < 10` (HCE:854-856).
3. `filterNonPassingReads(regionForGenotyping)` (HCE:863, 1136-1153) **removes** reads from the region when any of these hold:
   - unclipped length < 10 (`READ_LENGTH_FILTER_THRESHOLD`, HCE:188)
   - MQ < 20
   - `!MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE`
   - `keepRG` mismatch (keepRG is null)

   The removed reads are kept separately as `perSampleFilteredReadList`, which genotyping/annotations use.
4. `reads = splitReadsBySample(samplesList, header, regionForGenotyping.getReads())` (HCE:890). For one sample this is the region's read order, which is the coordinate sort from finalizeRegion/trimTo.
5. `likelihoodCalculationEngine.computeReadLikelihoods(assemblyResult, samples, reads, true)` (HCE:918). It goes to PHLCE:171-178, then 181-203, with `haplotypeList = assemblyResult.getHaplotypeList()` (the `SIZE_AND_BASE_ORDER`-sorted trimmed haplotypes).
   - The `filterPoorly` flag is **ignored**: poorly-modelled filtering always runs (PHLCE:201).
   - Note the default-method variant in RLCE:53-61 is overridden by PHLCE:171-178.

### 2.3 Read preparation: `modifyReadQualities` (PHLCE:283-305)
For each read, in order:
1. `maybeUnclipped = read`, because `modifySoftclippedBases` is true (PHLCE:287). In normal mode the soft clips were already hard-clipped in finalizeRegion (§3.1), so the HMM read has no clipped bases.
2. `readQuals = getBaseQualities().clone()`.
3. `readInsQuals = ReadUtils.getBaseInsertionQualities(read).clone()` and `readDelQuals` likewise. If the read has a **`BI`/`BD` tag** it is used. Otherwise a flat **45** array is used (`utils/read/ReadUtils.java:44, 838-846`). **Check whether the Ultima CRAM carries BI/BD**: if it does, those values are the starting GOPs, and ClippingOp keeps them aligned under hard clipping (`utils/clipping/ClippingOp.java:214-219`).
4. `applyPCRErrorModel(bases, ins, del)` (PHLCE:361-371). With CONSERVATIVE:
   - `for i in 1..len: rl = findTandemRepeatUnits(bases, i-1).right; ins[i-1] = min(ins[i-1], cache[rl]); del[i-1] = min(del[i-1], cache[rl])`.
   - **The last base (index len-1) is never adjusted**, so it keeps 45 (or its BI/BD value).
   - The cache comes from `getErrorModelAdjustedQual(rl, 3.0)` = `(byte) max(10, fastRound(40.0 - Math.exp(rl / (3.0*Math.PI)) + 1.0))` (PHLCE:32-35, 347-358).
   - Oracle values for rl = 0..20: **`40,40,40,40,39,39,39,39,39,38,38,38,37,37,37,36,36,35,34,33,33`**. These can be hard-coded; see §5 for exp.
   - So in practice the GOP is ≤40 on every base except the last, which is 45.
   - `findTandemRepeatUnits` (RLCE:193-253; `MAX_STR_UNIT_LENGTH=8`, `MAX_REPEAT_LENGTH=20` cap) must be copied verbatim. Quirks:
     - The backward loop keeps the **last computed** `maxBW` when no unit has more than 1 repeat (not the max).
     - When the forward and backward units differ, the backward count is recomputed as trailing repeats of the forward unit over `bases[0..=offset]`.
     - It uses `GATKVariantContextUtils.findNumberOfRepetitions` (`utils/variant/GATKVariantContextUtils.java:949-1012`; the leading/trailing variants).
5. `capMinimumReadQualities` (PHLCE:307-316), per base:
   - `q = (byte) min(q & 0xff, MQ)` (BQ capped by mapping quality)
   - then `q < 18 ? 6 : q`
   - `ins < 6 ? 6 : ins`, `del < 6 ? 6 : del`

   The comparisons are on **signed bytes**, so a qual > 127 would become 6.
6. `read.setTransientAttribute("HMMQuals", readQuals)` on the **original** read (PHLCE:300). It is used by the poorly-modelled filter.
7. A new read `ReadUtils.emptyRead(maybeUnclipped)` gets bases, quals and BI/BD set to the modified arrays (PHLCE:226-241). BI/BD are stored as a FASTQ string (+33), so values ≤93 round-trip.

GCP: `StandardPairHMMInputScoreImputator(constantGCP=10)` (`HC/StandardPairHMMInputScoreImputator.java:30-49`). It returns BI/BD of the processed read as GOP and a fresh `byte[len]` filled with 10 as GCP.

### 2.4 After the HMM: normalization (cap) and poorly-modelled filtering
`result.normalizeLikelihoods(-4.5, true)` (PHLCE:200 → AL:416-458):
- No-op if there are 0 or 1 alleles.
- For each read: `best = max over ALL haplotypes` (via `searchBestAllele(..., canBeReference=true)`, AL:505-561, ties keep the lowest index). Then `cap = best + (-4.5)`, and every value `< cap` is set to `cap`.
- **It does not shift to 0**, despite the javadoc. The values stay raw log10 except for the floor.

`filterPoorlyModeledEvidence(result, false, 0.02, 1.0)` (RLCE:98-104) calls `log10MinTrueLikelihood(0.02, capLikelihoods=true)` (RLCE:124-132):
- `len = HMMQuals.length` (= read length).
- `maxErrors = min(2.0, ceil(len * 0.02))`.
- `threshold = maxErrors * -4.0`. That is -4.0 for reads ≤50 bp and **-8.0 for reads ≥51 bp**.

`AL.filterPoorlyModeledEvidence` (AL:1351-1376) then:
- removes reads whose `max over haplotypes` (after the cap) `< threshold`
- appends them to `filteredEvidenceBySampleIndex`, which is still used downstream (genotyping/annotation counts)
- removes them from the matrix

Dynamic disqualification (RLCE:106-156, table L163-178, `Math.sqrt`) is **not reached**.

### 2.5 Haplotype → allele likelihoods
- The read x haplotype matrix is the HMM output after the cap and filter above. With collapse size 0 there is no uncollapse/marginalize step (HCE:1048 is false).
- With `filterAlleles=false` there is no AlleleFiltering (HCE:927-941).
- `realignReadsToTheirBestHaplotype` (HCE:964, ABCU:107-119) only replaces evidence objects (new alignments for coordinates and annotations). The likelihood values are unchanged.
- Per event, the genotyping engine calls `readLikelihoods.marginalize(alleleMapper)` (`HC/HaplotypeCallerGenotypingEngine.java:184-197`). That is AL:718-749 → `marginalLikelihoodsDirect` (AL:783-806): **each allele's value = MAX over the haplotypes mapped to it** (`BitSet.stream().mapToDouble(...).max()`, -inf if empty). It is **not a sum**.
- Duplicate old→new mappings are ignored with a debug log (AL:825-829).
- Then `retainEvidence(read -> overlaps(mergedVC ± informativeReadOverlapMargin=2))` (HCGE:194-197, 342-350; margin ABCArgColl:214). The read here is the **realigned** read.
- How `createAlleleMapper` assigns haplotypes, and everything after it, belongs to the genotyping report.

---

## 3. Assembly-side behaviour that differs from the ADVANCED report

### 3.1 `finalizeRegion` (ABCU:121-172) with normal args
- **Soft clips.** The rule is `dontUseSoftClippedBases(false) || !(override(false) || hasWellDefinedFragmentSize(read))` → `hardClipSoftClippedBases`, else `revertSoftClippedBases` (ABCU:141-142).
  - `hasWellDefinedFragmentSize` (`utils/read/ReadUtils.java:547-580`) is false for TLEN 0, unpaired reads, unmapped read or mate, and same-strand pairs. It is also false for a forward read with the mate to its left and a reverse read with mate start ≥ end (L573-579).
  - **Unpaired Ultima reads therefore have their soft clips hard-clipped** (no reversion). Alignment starts are unchanged, which changes the `ReadCoordinateComparator` sort key compared with ADVANCED.
  - Properly oriented paired reads would instead get soft clips *reverted*.
- **Tail clipping.** `ReadClipper.hardClipLowQualEnds(read, 9)` (`softClipLowQualityEnds=false`). From each end it clips the run of bases with **qual ≤ 9** (signed-byte compare) and returns an empty read if the runs cross (ReadClipper:229-258).
- **Region clipping.** `HardClipAndPossiblyAddToCollection` (adaptor clip, which is a no-op for unpaired reads; `hardClipToRegion(paddedSpan)`), the sort, and `cleanOverlappingReadPairs` behave as in assembly.md §1.2. `trackHardclippedReads=true` (ABCU:346) builds the second list, but only the pileup caller uses it (off).
- `ReadThreadingAssembler.runLocalAssembly`'s `hardClipSoftClippedBases` is a no-op (no S left).

### 3.2 Graph threading
`baseIsUsableForAssembly` is `base != 'N' && qual >= 10` (ARTG:1072-1073; set via ABCArgColl:78 → RTA:802-804 → ARTG ctor:90). Reads are split into runs at bases with qual < 10 as well as at N bases. Only runs of ≥ kmerSize are added (assembly.md §2.2).

### 3.3 Pruning: `LowWeightChainPruner(2)` (`HC/graphs/LowWeightChainPruner.java:16-31`, `ChainPruner.java:11-60`)
- `findAllChains` is the same BFS as in assembly.md §2.3.
- A chain is removed iff **every** edge has `getPruningMultiplicity() < 2 && !isRef()` (LWCP:29-31). Then `removeSingletonOrphanVertices`.
- `getPruningMultiplicity()` = max single-sample multiplicity, where the ref pseudo-sample counts as a sample (`HC/graphs/MultiSampleEdge.java:80-82`, assembly.md §2.2). There is no probabilistic model and no FP arithmetic.
- **pruneFactor 2 also enters dangling-end recovery** (RTA:688-689 → ARTG:400-445, 778-807). In `findPath`, each step whose edge has pruning multiplicity < 2 **clears the path accumulated so far** (adding those vertices to `visitedNodes`) and continues. With ADVANCED (pruneFactor 0) this never fired.
- Pruning happens before the cycle check, as in assembly.md (RTA:655, 680).

### 3.4 Unchanged from assembly.md
Kmer loop, cycle/complexity checks, dangling-end SW parameters, seq-graph simplification, k-best finder, cigar/left-align, trimming, event maps. The `LongHomopolymerHaplotypeCollapsingEngine` and `AlleleFiltering` sections of assembly.md **do not apply**.

---

## 4. Read filters and transformers, in order

The pipeline is `GATKTool.getTransformedReadStream` / `AssemblyRegionWalker` read shard (`engine/GATKTool.java:382-390`; `engine/AssemblyRegionWalker.java:159-171`). It runs, in order: **pre-filter transformer → filter → post-filter transformer**, then positional downsampling (`maxReadsPerAlignmentStart=50`, `PositionalDownsampler`, AssemblyRegionWalker:144; `engine/spark/AssemblyRegionArgumentCollection.java:25,124`; walker report).

1. **Pre-filter transformer:** `IUPACReadTransformer(strict=true)` (HC/HaplotypeCaller.java:213; HCE:481-483; `transformers/IUPACReadTransformer.java`).
   - `BaseUtils.convertIUPACtoN(bases, true, false)` (`utils/BaseUtils.java:122-137`) converts IUPAC ambiguity codes to 'N' and **throws UserException.BadInput** on non-IUPAC bytes.
   - Lowercase acgt are *not* uppercased. The HMM compares bytes case-sensitively against uppercase reference haplotypes.
2. **Read filters.** `HaplotypeCaller.getDefaultReadFilters()` = `makeStandardHCReadFilters()` (HC/HaplotypeCaller.java:179-181; HCE:463-476). They are composed with AND in this order:
   1. `MappingQualityReadFilter(20)`: `mq >= 20` and (max null) (`engine/filters/MappingQualityReadFilter.java`). The DRAGEN-mode override to 1 (HaplotypeCaller:192-196) is not active.
   2. `MAPPING_QUALITY_AVAILABLE`: MQ != 255 (ReadFilterLibrary:100-103).
   3. `MAPPED`: `!isUnmapped()` (L93-96).
   4. `NOT_SECONDARY_ALIGNMENT` (L166-169). **Supplementary reads are kept.**
   5. `NOT_DUPLICATE` (L152-155).
   6. `PASSES_VENDOR_QUALITY_CHECK` (L187-190).
   7. `NON_ZERO_REFERENCE_LENGTH_ALIGNMENT`: some cigar op consumes ref with length > 0 (L142-148).
   8. `GOOD_CIGAR`: `CigarUtils.isGood`. The cigar must be valid, have no consecutive I/D, and not start or end with D ignoring clips (`utils/read/CigarUtils.java:96-140`).
   9. `WellformedReadFilter` (`engine/filters/WellformedReadFilter.java:63-72`), which ANDs:
      - valid start (unmapped or start > 0)
      - valid end (end - start + 1 >= 0)
      - `AlignmentAgreesWithHeader`
      - has read group
      - `length == baseQualityCount` (so reads with QUAL `*` are filtered)
      - read length equals cigar length
      - `SEQ_IS_STORED` (`length > 0`, so **mapped SEQ `*` reads are filtered**)
      - cigar has no N
3. **Post-filter transformer:** identity, since `transformDRAGENMapQ=false` (HaplotypeCaller:222-224).
4. **Later, inside the engine** (not framework filters):
   - `finalizeRegion` clipping (§3.1)
   - read stubs < 10 bp (HCE:854-856)
   - `filterNonPassingReads` (HCE:1136-1153: unclipped length < 10, MQ < 20, mate on another contig)
   - poorly-modelled read removal (§2.4)

---

## 5. Java Math vs StrictMath vs Rust in this path

**Measured on the oracle JVM (JDK 17.0.21, arm64):** `Math.log10`, `Math.pow`, `Math.exp`, `Math.log` and `Math.log1p` are **bit-identical to `StrictMath` (fdlibm)**:
- on 300,000 random inputs each, plus all table inputs
- in interpreted (`-Xint`), C1 (`-XX:TieredStopAtLevel=1`) and default C2 modes, with byte-identical outputs across modes

HotSpot/aarch64 has no active intrinsic stubs for these, so it calls the fdlibm-derived `SharedRuntime::d*` routines. `Math.log1p` delegates to `StrictMath` by spec.

(Contrast: on x86_64, HotSpot uses Intel LIBM intrinsics for log/log10/exp/pow, which do NOT match StrictMath. An x86 oracle could therefore differ from this arm64 oracle in the last bits. On x86 with AVX, GKL's float/double native PairHMM would also be used. Target **fdlibm** for this oracle.)

**Rust `std` on macOS calls Apple libm, which is NOT fdlibm.** Mismatch rates against the Java values:

| function / use | mismatches | max ulp |
|---|---|---|
| `log10` (random wide-range x; the per-(read,hap) final step) | 691 / 300k (0.23%) | 2 |
| `powf(10, y)` (y in [-30, 0]) | 29,304 / 300k (9.8%) | 1 |
| `pow(10, q/-10.0)` (the QualityUtils err table, q = 0..254) | 28 / 255 | 1 |
| `log10(1 - err[q])` | 54 / 255 | 3 |
| Jacobian table `log10(1+pow(10,-k*1e-4))` | 23,228 / 80,002 | 443 (pow error amplified) |
| `exp` (random) | 29,458 / 300k | 1 |
| PCR `exp(rl/(3π))` | 7 / 63 (after `fastRound` the qual table is unaffected; hard-code it anyway) | 1 |
| `ln_1p` | 21,512 / 300k | 1 |
| `ln` | 301 / 300k | 1 |
| `log10(2^1020)` | 0 / 1 (hard-code bits 0x407330cf3d4eda85 anyway) | 0 |

Every Math call in this area, and what to do in Rust:

| site | call | Rust |
|---|---|---|
| QualityUtils:54 (err cache) | `Math.pow(10.0, q / -10.0)` | fdlibm pow, or embed the 255 bit patterns |
| QualityUtils:55 (`qualToProbLog10Cache`; not used by the HMM) | `Math.log10(1 - p)` | fdlibm log10 |
| QualityUtils:84 | `1.0 - err` | plain |
| MathUtils:428 JacobianLogTable cache | `Math.log10(1.0 + Math.pow(10.0, -k*1e-4))` | fdlibm log10 + pow, or embed the 80,002 entries |
| PairHMMModel:56,61 | `Math.log(10)`, `1.0/LN10` | fdlibm log (or bits) |
| PairHMMModel:89-92 (mm table) | `Math.pow(10, x)`, `Math.log1p(-min(1, ·)) * INV_LN10`, `Math.pow(10, ·)` | fdlibm pow and log1p, or embed the 32,640-entry table |
| LoglessPairHMM:8-9 | `Math.pow(2,1020)`, `Math.log10(·)` | constants (bits above) |
| **LoglessPairHMM:67 (hot path)** | `Math.log10(finalSum)` | **fdlibm `__ieee754_log10` (which uses `__ieee754_log`)**; Apple libm gives 0.07-0.23% 1-2 ulp mismatches |
| PHLCE:357 | `Math.exp(rl/(rf*Math.PI))` + `fastRound` | hard-code `[40,40,40,40,39,39,39,39,39,38,38,38,37,37,37,36,36,35,34,33,33]` |
| ABCU:288 / QU:190 | `45 * -0.1` | plain (= -4.5) |
| RLCE:128 | `Math.ceil(len*0.02)`, `Math.min` | plain |
| HMM recurrence and sum | `*`, `+` only | plain f64, no FMA, same order |

Recommendation: write a small pure-Rust `fdlibm` module (about 600-800 lines) by transliterating OpenJDK's `java.lang.FdLibm` classes (JDK 21+ has Java ports of Log, Log10, Log1p, Exp and Pow that are bit-exact with StrictMath). Use it for every transcendental in the port. The `libm` crate (musl) is **not** a safe stand-in: musl's pow and log are ARM optimized-routines rewrites and its log10 follows newer FreeBSD code. Verify it with the probe files below before relying on it. Alternatively, embed the static tables (err/prob, mm, Jacobian) as generated constants and port only `log10` for the hot path. `sqrt`, `ceil` and `floor` in Rust match Java.

---

## 6. Classes reached in this area (lines)

PairHMM core:
- PairHMM 403 (relevant ~120)
- N2MemoryPairHMM 65
- LoglessPairHMM 105
- PairHMMModel 419 (relevant ~120)
- QualityUtils 419 (relevant ~40)
- MathUtils 1121 (relevant: approximateLog10SumLog10 and JacobianLogTable ~60, fastRound)
- VectorLoglessPairHMM 169 (only the failing constructor)

Engine:
- PairHMMLikelihoodCalculationEngine 373 (relevant ~200)
- ReadLikelihoodCalculationEngine 256 (relevant: findTandemRepeatUnits, log10MinTrueLikelihood, filter ~110)
- StandardPairHMMInputScoreImputator 49
- PairHMMInputScoreImputator/Imputation 29
- GATKVariantContextUtils.findNumberOfRepetitions ~70
- ReadUtils BI/BD helpers ~40
- AlleleLikelihoods 1472 (relevant: ctor, normalize, searchBestAllele, filterPoorlyModeledEvidence, removeEvidenceByIndex, marginalize, retainEvidence ~400)
- LikelihoodMatrix 150
- IndexedAlleleList 76

Args:
- LikelihoodEngineArgumentCollection 151
- PairHMMNativeArgumentCollection 25

Normal-mode assembly deltas:
- LowWeightChainPruner 32 + ChainPruner 63
- ReadClipper 575 / ClippingOp 224 (hardClipSoftClippedBases, hardClipLowQualEnds; relevant ~250)
- ReadUtils.hasWellDefinedFragmentSize ~35

Filters:
- ReadFilterLibrary 340 (relevant ~80)
- WellformedReadFilter 79
- MappingQualityReadFilter 47
- AlignmentAgreesWithHeaderReadFilter 35
- CigarUtils.isGood ~50
- IUPACReadTransformer 42 + BaseUtils.convertIUPACtoN ~20

Estimate: about 7.1k Java lines touched, about 1.6-1.9k lines of logic to port, plus about 0.7k for the fdlibm module.
- The PairHMM itself (recurrence + tables) is about 250 lines of Rust.
- AlleleLikelihoods (the subset) is the largest piece, and the genotyping port shares it.

---

## 7. Verification artifacts (scratch, reproducible)

Directory: `/private/tmp/claude-501/s/591292232259/scratchpad/hmmnum.W6qL/`
- `NumProbe.java` and `jit.txt` / `xint.txt` / `c1.txt`: Math vs StrictMath across JIT modes (0 mismatches, files identical).
- `cmp.rs`: Rust std vs Java (the table in §5).
- `org/.../pairhmm/HmmProbe.java`: FASTEST_AVAILABLE → LoglessPairHMM; mm table samples; INITIAL_CONDITION bits; PCR table; four hand test vectors. All quals use BQ 30 with q[0]=6 and q[last]=20; ins[2]=25, del[3]=16, other ins/del 45; GCP 10. Results:

  | hap | read | result | bits |
  |---|---|---|---|
  | `ACGTACGTACGTACGTACGT` | `ACGTACGTAC` | -1.0157516813396796 | bff04084d5c36000 |
  | same | `ACGTTCGTAC` | -4.487205548439704 | c011f2e602e3e9c0 |
  | `AAAAAAAAAACCCCCCCCCC` | `AAAAAAAACCCCC` | -1.4816021742893781 | bff7b4a47b441600 |
  | `ACGTACGTACGTACGTACGTACGTACGTACGT` | `GTACGTACNTACG` | -0.9994075777697162 | bfeffb2599bca800 |

- `org/.../pairhmm/HmmDump.java` and `dump.txt`: err/prob tables, the mm table (0..100)², and 3000 random cases. Each case has hap, read, quals (hex), ins, del, Java pre-log sum bits, Java result bits, and StrictMath.log10(sum) bits. `hmm.rs` re-implements §1.3 and matches every pre-log sum bit-for-bit. These files are a ready-made golden test set for the Rust port.

## 8. Surprises / port hazards (summary)
1. "LOGLESS_CACHING" caches nothing in HC: `recacheReadValues` is hard-wired true (PairHMM:228). The per-haplotype prefix cache is dead, so order cannot matter.
2. `matchToMatchProb` is built from the **approximate** (table-quantized) log-sum, not an exact one. Copy the Jacobian table, fastRound and the order of operations exactly.
3. The err table uses `q / -10.0` (division), not `q * -0.1`.
4. PCR CONSERVATIVE never adjusts the read's last base (it keeps GOP 45). Everywhere else the GOP is ≤40, even outside repeats.
5. `normalizeLikelihoods` only floors at best-4.5; it does not zero the best.
6. The poorly-modelled filter keys off the **unclipped HMM read length** (≤50 bp → -4, else -8). It always runs; the `filterPoorly=true` flag is ignored. Removed reads persist in `filteredEvidence`.
7. Haplotype → allele marginalization takes the MAX, not a sum.
8. Normal mode hard-clips soft clips of unpaired reads and clips tails with qual ≤9; ADVANCED reverted soft clips and clipped nothing. The assembly base gate is qual ≥10.
9. Pruning is LowWeightChainPruner(2), and that pruneFactor also changes dangling-end `findPath` behaviour.
10. PL:ULTIMA/FO are inert in normal mode.
11. Numerics: Java on this oracle is fdlibm everywhere. Rust std (Apple libm) differs for log10/pow/exp/log1p, so ship an fdlibm port. Keep IEEE subnormals (no FTZ), no FMA, and the exact summation order. Results can be -Infinity (accepted).
