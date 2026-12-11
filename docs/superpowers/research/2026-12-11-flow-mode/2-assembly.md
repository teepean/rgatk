# 2. Region preparation, assembly, haplotype handling and trimming under `--flow-mode ADVANCED`

Scope: what `--flow-mode ADVANCED` changes between `callRegion` entry and the genotyping hand-off, for one sample, VCF and `-ERC GVCF`. The read front end, the FlowBased likelihood engine, genotyping/annotations and reference confidence are covered by other sections. Where this section's code feeds them, it says so under **Hand-off**.

Path abbreviations:
- `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/`
- `HC/` = `H/tools/walkers/haplotypecaller/`
- `htsjdk/` = `reference/htsjdk/src/main/java/htsjdk/`
- `R/` = `crates/rgatk-hc/src/`
- `RJ/` = `crates/rgatk-java/src/`

Everything here comes from reading the source. Nothing was run. Statements about JDK or library behaviour that could not be checked against the sources allowed here (OpenJDK, jgrapht, commons-math, GKL) are marked **VERIFY**.

### 2.0 How the mode reaches this area, and verification of earlier recon

`HaplotypeCaller.customCommandLineValidation` calls `ModeArgumentUtils.setArgValues(parser, hcArgs.flowMode.getNameValuePairs(), ...)` (HC/HaplotypeCaller.java:202-207). That call sets each pair only if the argument was not given on the command line (H/cmdline/ModeArgumentUtils.java:54-67). `ADVANCED` contributes its own list plus its parent `STANDARD`'s list (HC/HaplotypeCallerArgumentCollection.java:338-375).

These settings matter in this area:

| setting | ADVANCED value | normal default | cite |
|---|---|---|---|
| `mbq` (`minBaseQualityScore`) | 0 | 10 | HCArgColl:342; HC/AssemblyBasedCallerArgumentCollection.java:162-163 |
| `flow-filter-alleles` | true | false | HCArgColl:343; ABCArgColl:376-378 |
| `flow-filter-alleles-sor-threshold` | 3 (float) | 3 | HCArgColl:344; ABCArgColl:363, 385-387 |
| `flow-filter-alleles-qual-threshold` | 30 (not set by the mode; the default) | 30 | ABCArgColl:362, 380-382 |
| `flow-filter-lone-alleles` | false (default) | false | ABCArgColl:389-391 |
| `flow-assembly-collapse-hmer-size` | -1 (`DETERMINE_COLLAPSE_THRESHOLD`) | 0 | HCArgColl:345; HC/AssemblyBasedCallerUtils.java:56; ABCArgColl:338-340 |
| `flow-assembly-collapse-partial-mode` | false (default) | false | ABCArgColl:343-344 |
| `override-fragment-softclip-check` | true | false | HCArgColl:346; ABCArgColl:154-155 |
| `adaptive-pruning` | true | false | HCArgColl:353; HC/HaplotypeCallerReadThreadingAssemblerArgumentCollection.java:23-24 |
| `pruning-lod-threshold` | 3.0 (a natural-log value; the default is `log10ToLog(1.0)` = ln 10) | 2.302585092994046 | HCArgColl:354; HC/ReadThreadingAssemblerArgumentCollection.java:19, 140 |
| `mapping-quality-threshold-for-genotyping` | 1 | 20 | HCArgColl:359; HC/HaplotypeCallerEngine.java:1141-1142 |

Unchanged by the mode, and so the same as rgatk today:
- kmer sizes 10 and 25 with escalation (RTAArgColl:60)
- `pruning-seeding-lod-threshold` = `log10ToLog(4.0)` = `4.0 * Math.log(10)` (RTAArgColl:20, 147; H/utils/MathUtils.java:34, 872)
- `adaptive-pruning-initial-error-rate` 0.001 (RTAArgColl:133)
- `max-unpruned-variants` 100 (RTAArgColl:154)
- 128 haplotypes per graph (RTAArgColl:112)
- `min-dangling-branch-length` 4 (RTAArgColl:92)
- `num-matching-bases-in-dangling-end-to-recover` -1 (RTAArgColl:214)
- `num-pruning-samples` 1 (RTAArgColl:83)
- `max-mnp-distance` 0
- pileup detection and PDHMM off: the ADVANCED and STANDARD lists do not include the pileup arguments, which appear only in the DRAGEN lists (HCArgColl:253-305)
- assembly-region and trimming arguments

**Verification of `2026-12-05-haplotypecaller/assembly.md`** (written for ADVANCED). Claims reused below were re-checked at the cited lines. Corrections:
- §0: `min-pruning` becomes 0 under adaptive pruning at HCRTAArgColl:**44** (`useAdaptivePruning ? 0 : minPruneFactor`), not "~38".
- §1.2: the `os`/`oe` tags hold the **pre-revert aligned** start and end (`inputRead.getStart()/getEnd()`), not the soft start (ABCU:1026-1033). They are set on every read that takes the revert path, including reads with no soft clip.
- §1.5: the `XC` event attribute is set only for SNP/MNP events (the M/EQ/X branch, H/utils/haplotype/EventMap.java:131-133). Insertions and deletions never get it. The old text cited "EventMap L~117".
- §4 (allele filtering): `identifyBadAlleles` is at HC/AlleleFiltering.java:**284-318**, not "~139-160".
- §5.6: the `OccurrenceMatrix` column order and the `ConnectivityInspector` set order do **not** affect the output (see §2.4.4). The order-sensitive hash iterations are the `activeHaplotypes` `HashSet` (tie-breaks) and the `removeAllelesToSubset` `HashMap`, which sets the final haplotype order. The old text did not mention the second one.
- §2.3: confirmed, with one addition. Adaptive pruning uses `getMultiplicity()` (total count, including the reference's +1 on reference edges), not `getPruningMultiplicity()` (HC/graphs/AdaptiveChainPruner.java:41-42, 146-150; HC/graphs/BaseEdge.java:41, 67-68; HC/graphs/MultiSampleEdge.java:80-82).
- Confirmed as written: the collapse engine does not act during assembly (§1.5); `--do-not-recover-dangling-branches` is overridden (§2.4); all kmer sizes are tried and unioned (§2.1, HC/readthreading/ReadThreadingAssembler.java:553-575).

**Verification of `normal-mode-pairhmm.md` §3.** Confirmed:
- §3.1: soft clips are hard-clipped for unpaired reads (ABCU:141-142), and tails with qual <= 9 are clipped (ABCU:144-145, 339).
- §3.2: the assembly base gate is `qual >= 10` (HC/readthreading/AbstractReadThreadingGraph.java:1072-1073; ABCArgColl:78).
- §3.3: `LowWeightChainPruner(2)` is used, and pruneFactor 2 also enters dangling-end `findPath` (ARTG:790).

---

### 2.1 `finalizeRegion` and read preparation before assembly

`assembleReads` calls `finalizeRegion(region, errorCorrectReads=false, dontUseSoftClippedBases=false, minTailQuality=(byte)(mbq-1), header, samples, correctOverlappingBaseQualities=true, softClipLowQualityEnds=false, overrideSoftclipFragmentCheck, trackHardclippedReads=true)` (ABCU:336-346). In ADVANCED, `minTailQuality` = `(byte)(0-1)` = **-1** and the override is **true**.

Per read, in region order (ABCU:136-157):

1. **Soft clips are reverted, not hard-clipped.** The rule is `dontUseSoftClippedBases || !(override || hasWellDefinedFragmentSize(read))` → hard clip; otherwise revert (ABCU:141-142). With override=true, every read takes the revert path, whatever its pairing.
   - The revert goes through the private wrapper at ABCU:1026-1033. It records `softStart = read.getStart()` and `softEnd = read.getEnd()` (aligned coordinates **before** the revert). It then calls `ReadClipper.revertSoftClippedBases` (H/utils/clipping/ReadClipper.java:384-401). It then sets the attributes `os` and `oe` (`ReferenceConfidenceModel.ORIGINAL_SOFTCLIP_START/END_TAG`, HC/ReferenceConfidenceModel.java:59-60).
   - `applyRevertSoftClippedBases` (H/utils/clipping/ClippingOp.java:123-159) turns S into M and moves the start to the soft start. If that start is <= 0, it sets start 1, hard-clips `-newStart` leading bases, and sets start 1 again unless the read became empty.
   - If the read is empty, `revertSoftClippedBases` returns the same object (ReadClipper:385-386), so the wrapper sets `os`/`oe` on the **original** read object. This is an edge case.
2. **No low-quality tail clipping.** `hardClipLowQualEnds(read, -1)` clips a tail while `getBaseQuality(i) <= -1` (signed byte compare, ReadClipper:229-258). Phred 0..93 is never <= -1, so nothing is clipped. An empty read is returned unchanged.
3. `HardClipAndPossiblyAddToCollection` (ABCU:174-189) works as in normal mode: adaptor clip (a no-op for unpaired reads), `hardClipToRegion(paddedSpan)`, the keep tests, and a defensive copy. Because the read now starts at its soft start, more reads overlap the padded span and are clipped at different points.
4. **Flow-specific: hard clips also clip the flow tag arrays.** Every `ClippingOp` hard clip calls `read.copy().hardClipAttributes(copyStart, newLength, originalLength)` (ClippingOp:205). For a read whose read group has a flow order (`FO`), this trims each tag in `FlowBasedRead.HARD_CLIPPED_TAGS` = `tp, kr, ti, kh, kf, kd, t0` (H/utils/read/FlowBasedRead.java:56-70) to `[newStart, newStart+newLength)`. It does this only when the tag is an array of length == the read length, or a String of that length. Otherwise the tag is skipped. Supported value types are `byte[]`, `short[]`, `int[]`, `float[]` and `String`; any other array type throws `GATKException` (H/utils/read/SAMRecordToGATKReadAdapter.java:765-810).
   - This applies to the hard clips above, to the region clip in `AssemblyRegion.trim` after trimming, and to the start<=0 hard clip inside the revert.
   - It does not apply to the revert itself: bases are not removed, and SAM tags already cover the soft-clipped bases.
   - **Hand-off (likelihood):** the FlowBased engine reads the clipped `tp`/`t0`.
5. Sort by `ReadCoordinateComparator` (ABCU:157), and `cleanOverlappingReadPairs` (a no-op for unpaired reads), as in normal mode. The sort key is the post-revert start, so the threading order differs from normal mode.
6. `trackHardclippedReads=true` builds a second list (`hardClipLowQualEnds(hardClipSoftClippedBases(read), -1)`, ABCU:149-153). Only the pileup caller reads it, and that caller is off, so it has no effect.

Inside `runLocalAssembly`, `ReadClipper::hardClipSoftClippedBases` is mapped over the reads (RTA:161). After step 1 no S remains, so it is a no-op.

Other `mbq = 0` effects in this area:
- **Assembly base gate:** `baseIsUsableForAssembly` = `base != 'N' && qual >= 0` (ARTG:1072-1073, set through ABCArgColl:75-79). Only uppercase `N` splits a read into runs.
- **Hand-off (front end):** the activity-profile pileup also uses mbq. See the front-end section.

After trimming, `filterNonPassingReads` removes reads with MQ < **1** instead of 20 (HCE:1136-1153; R/region_assembly.rs:40, 280-290). This is a constant swap in rgatk.

**Hand-off (GVCF):** `os`/`oe` are read by `ReferenceConfidenceModel` (HC/ReferenceConfidenceModel.java:439-442). The model is built with `!overrideSoftclipFragmentCheck` = false and `isFlowBased` = true (HCE:310-317).

rgatk today: R/finalize.rs:63-80 always uses `has_well_defined_fragment_size`, hard-codes tail quality 9 (R/finalize.rs:29), and does not set `os`/`oe`. HcRead does not carry or clip flow tags (R/clipping.rs:10: "the flow-based `hardClipAttributes` are not ported").

---

### 2.2 Assembly configuration that differs

#### 2.2.1 Pruner selection, prune factor, and everything else

`chainPruner = useAdaptivePruning ? new AdaptiveChainPruner<>(0.001, 3.0, 9.210340371976184, 100) : new LowWeightChainPruner<>(pruneFactor)` (RTA:103-104). The assembler gets `pruneFactor = 0` (HCRTAArgColl:44-46).

The pruner runs once per kmer graph, right after `buildGraphIfNecessary` and before the cycle and low-complexity checks (RTA:654-667). Adaptive pruning therefore also changes **which kmer sizes succeed** and whether the 35..85 escalation happens (RTA:553-575).

`pruneFactor = 0` reaches dangling-end recovery (RTA:688-689 → ARTG:400-445 → `findPath` ARTG:778-806). The test `edge.getPruningMultiplicity() < 0` never fires, so the path is never cleared and every low-weight edge is followed. Normal mode clears the path at edges with pruning multiplicity < 2.

Nothing else in assembly changes. These are mode-independent:
- kmer sizes
- the non-unique-ref-kmer, cycle and low-complexity checks
- dangling SW parameters
- seq-graph simplification
- the k-best finder
- haplotype cigar computation (`CigarUtils.calculateCigar`, SOFTCLIP then INDEL)
- `removePathsNotConnectedToRef`

The only differences come from the different inputs (reverted soft clips, all qualities usable, adaptive pruning).

#### 2.2.2 `AdaptiveChainPruner` in full

Entry: `ChainPruner.pruneLowWeightChains(graph)` (HC/graphs/ChainPruner.java:11-16).
1. `chains = findAllChains(graph)` (ChainPruner:19-37). This is a BFS from `getSources()` (vertexSet order, HC/graphs/BaseGraph.java:83-84) over `outgoingEdgesOf`. Each out-edge starts one chain. `findChain` extends while the last vertex has exactly one out-edge, in-degree <= 1, and is not the first vertex (ChainPruner:43-60). A chain's end is enqueued the first time it is reached. rgatk already ports this: `find_all_chains`, R/graph/chain_pruner.rs:85-117.
2. `chainsToRemove(chains)` (AdaptiveChainPruner:31-46). With no chains, nothing is removed. Otherwise:
   1. `probableErrorChains = likelyErrorChains(chains, graph, 0.001)`
   2. `errorCount` = Σ over those chains of `lastEdge.getMultiplicity()` (int)
   3. `totalBases` = Σ over **all** chains of Σ `edge.getMultiplicity()` (int; each edge is counted once, because chains partition the edges reachable from sources)
   4. `errorRate = (double) errorCount / totalBases`
   5. Return `likelyErrorChains(chains, graph, errorRate)` minus any chain that has **any** reference edge.
3. Remove all edges of the returned chains, then `removeSingletonOrphanVertices()` (ChainPruner:14-15). rgatk's `PrunableGraph::prune_edges` / `prune_orphans` already dispatch these the way GATK's overrides do (R/graph/chain_pruner.rs:22-58).

`likelyErrorChains(chains, graph, errorRate)` (AdaptiveChainPruner:48-133):
- **Log odds per chain** (`chainLogOdds`, L145-158). These are computed once per call into a `HashMap<Path,Pair>`. `Path` has identity equality, and the map is used for lookups only.
  - `leftTotal` = Σ `getMultiplicity()` over `outgoingEdgesOf(firstVertex)`
  - `rightTotal` = Σ over `incomingEdgesOf(lastVertex)`
  - `leftMult` = first edge's multiplicity; `rightMult` = last edge's multiplicity
  - `left = isSource(first) ? 0.0 : LLR(leftTotal - leftMult, leftMult, errorRate)`
  - `right = isSink(last) ? 0.0 : LLR(rightTotal - rightMult, rightMult, errorRate)`
- **Classification** (L58-73), in chain-list order. For each chain:
  - if `right >= 3.0` or the **first** edge is ref: add to `goodIncoming[lastVertex]`
  - if `left >= 3.0` or the first edge is ref: add to `goodOutgoing[firstVertex]`
  - if `right >= 9.2103...` **and** `left >= 9.2103...`: add to `seedable[firstVertex]` and `seedable[lastVertex]`
  - The three are Guava `ArrayListMultimap`s: a HashMap keyed by vertex, with value lists in insertion order.
- **Priority queue** (L79-82). Java `PriorityQueue<Pair<Path,Double>>` with comparator:
  1. `Double.compare(-score)`, so higher score first and `+Inf` first. Because of `Double.compare`, -0.0 < 0.0.
  2. `BASES_COMPARATOR` on `firstVertex.getSequence()`: signed bytes, then length (H/utils/BaseUtils.java:311-323)
  3. `BASES_COMPARATOR` on `chain.getBases()`: the first vertex's full sequence plus each target's additional sequence (HC/graphs/Path.java:209-217)
- **Seeds** (L88-97):
  - The max-weight chain is added with score `+Inf`. `getMaxWeightChain` (L136-142) is `Stream.max` with key 1 = the chain's max edge multiplicity, key 2 = `Path.length()` (edge count), key 3 = first-vertex sequence (`BASES_COMPARATOR`).
  - Then, for each vertex in `seedable.keySet()` with more than 2 entries (a chain is counted at both its ends), enqueue all its `goodOutgoing` chains with their left score and all its `goodIncoming` chains with their right score. Mark the vertex processed (`LinkedHashSet`).
- **Growth** (L99-130). `goodChains` and `verticesWithOutgoingGood` are `LinkedHashSet`s; `variantCount` starts at 0. While the queue is non-empty and `variantCount <= 100`:
  1. Poll a chain. If it is already in `goodChains`, continue.
  2. Otherwise add it. If `!verticesWithOutgoingGood.add(chain.firstVertex)`, then `variantCount++`.
  3. If that made `variantCount > 100`, continue without expanding. The loop then exits.
  4. Otherwise, for `[firstVertex, lastVertex]` in that order, for each vertex not yet processed: enqueue its `goodOutgoing` chains (left score) and its `goodIncoming` chains (right score), then mark it processed.
- Return every chain not in `goodChains`, in chain-list order (L132).

**Log-likelihood ratio** (`Mutect2Engine.logLikelihoodRatio(refCount, altCount, p)`, H/tools/walkers/mutect/Mutect2Engine.java:655-658 → 621-647):
- `qual = QualityUtils.errorProbToQual(p)` (H/utils/QualityUtils.java:208-228):
  - `Utils.validateArg(0 <= p <= 1)`
  - `d = (double) Math.round(-10.0 * Math.log10(p))` (`Math.round` returns a long, stored into a double)
  - `boundQual((int) d, 93)` = `max(min(q, 93), 1)` (L367-369)
  - **p = 0** (no likely-error chain in pass 1, the common clean case) gives `-10*log10(0) = +Inf`. `Math.round` gives `Long.MAX_VALUE`; as a double that is 9.22e18; the `(int)` cast saturates to `Integer.MAX_VALUE`; the bound gives **qual 93**. p = 0.001 gives qual 30.
- Then `logLikelihoodRatio(nRef=refCount, [qual], repeatFactor=altCount)`:
  - `nAlt = altCount`, `n = nRef + nAlt` (ints)
  - `fTildeRatio = FastMath.exp(digamma(nRef+1) - digamma(nAlt+1))`. `MathUtils.digamma(int)` is a `DigammaCache` over commons-math `Gamma.digamma` (H/utils/MathUtils.java:375-377; H/utils/DigammaCache.java). The cache stores exactly `Gamma.digamma(n)`, so caching does not change values.
  - `eps = QualityUtils.qualToErrorProb(byte)`. This is a table built at class init as `Math.pow(10.0, q / -10.0)` (QualityUtils:48-57, 138-141, 156-158).
  - `zBarAlt = (1 - eps) / (1 - eps + eps * fTildeRatio)`
  - `logEps = q * PHRED_TO_LOG_ERROR_PROB_FACTOR`, where the factor is `-Math.log(10)/10` (H/utils/NaturalLogUtils.java:12, 124-141)
  - `log1mEps = NaturalLogUtils.qualToLogProb(byte)`. This is a table of `log1mexp(q * factor)` (NaturalLogUtils:14-15, 143-145). `log1mexp(a)` = `a < Math.log(0.5) ? Math.log1p(-Math.exp(a)) : Math.log(-Math.expm1(a))` (L105-109). **q = 1, 2, 3 take the `expm1` branch.**
  - `readSum = zBarAlt * (log1mEps - logEps) + fastBernoulliEntropy(zBarAlt)`, where `fastBernoulliEntropy(z)` = `z*(1-z)*(11 + 33*z*(1-z)) / (2 + 20*z*(1-z))` (MathUtils:1088-1091)
  - `betaEntropy = -Math.log(n + 1) - CombinatoricsUtils.binomialCoefficientLog(n, nAlt)`
  - return `betaEntropy + readSum * altCount`

Every input to LLR is an integer `(nRef, nAlt, qual ∈ [1,93])`, so the result is a deterministic function of three ints.

rgatk today: only `prune_low_weight_chains` (R/graph/chain_pruner.rs:62-79), called at R/assembler.rs:396 with `prune_factor: 2` (R/assembler.rs:219). Dangling recovery gets `self.prune_factor` (R/assembler.rs:419-420).

Reusable pieces already in rgatk:
- `find_all_chains`
- `Path::bases`, `first_vertex`, `edges`, `last_edge` (R/graph/path.rs)
- `is_source` / `is_sink` (R/graph/base_graph.rs:120-130)
- edge `multiplicity()` / `pruning_multiplicity()` (R/graph/edge.rs:47, 125, 149)
- the `BASES_COMPARATOR` port (R/graph/kbest.rs:71)
- `JavaPriorityQueue` and `stream_max_by` (RJ/priority_queue.rs:22, 137)
- `double_compare` (RJ/jcompare.rs)
- `digamma`, `FastMath.exp`, `binomial_coefficient_log` (RJ/commons_math/gamma.rs:195, fast_math.rs:191, combinatorics.rs:124)
- `jmath::{log, log10, log1p, exp, pow, round}` (RJ/jmath.rs)

Missing: **`Math.expm1`** (needed by `log1mexp` for q <= 3), `log1mexp`, `errorProbToQual`, and the pruner itself.

---

### 2.3 `LongHomopolymerHaplotypeCollapsingEngine` (HC/LongHomopolymerHaplotypeCollapsingEngine.java, "LHCE")

#### 2.3.1 Threshold and when the engine exists

In `assembleReads` (ABCU:366-377):
- `collapseHmerSize = -1` → `determineFlowAssemblyColapseHmer(header)` (ABCU:418-428). This is the max, with `>=` and starting from 0, over **all** header read groups of `new ReadGroupInfo(rg).maxClass` (H/utils/read/FlowBasedReadUtils.java:54-86).
- `ReadGroupInfo`:
  - `PL` null, or `NGSPlatform` UNKNOWN or any non-flow platform: `maxClass = 0`
  - `PL` = LS454: flow platform
  - `PL` = ULTIMA with `FO`: flow platform
  - `PL` = ULTIMA without `FO`: **throws `RuntimeException`**
  - For a flow platform: `maxClass = Integer.parseInt(rg.getAttribute("mc"))`, or `FlowBasedRead.MAX_CLASS = 12` if `mc` is absent (FlowBasedRead.java:38, 64). A non-integer `mc` throws `NumberFormatException`.
  - **Test BAM `mc:20` → threshold T = 20.**
- The engine is built only if `T > 0 && needsCollapsing(refHaplotype.getBases(), T)` (ABCU:370-374).
  - `refHaplotype` covers the region's **padded span only**, not the 500-base assembly padding.
  - `needsCollapsing(bases, t)` (LHCE:102-131): `lastBase = 0`, `count = 0`; for each base, if it equals `lastBase` and `++count >= t`, return true; otherwise reset. That is true iff there is a homopolymer run of length **>= t+1**.
  - **With mc:20 the engine exists iff the padded reference span contains a run of >= 21 identical bases** (for example a long poly-A). The reads do not matter.
- It is handed to `runLocalAssembly`, which only logs it and stores it on the result set (RTA:165-175). It is stored again at ABCU:396. **Assembly is not collapsed in 4.6.2.0.** `trimTo` does not copy it (HC/AssemblyResultSet.java:90-120), but HCE passes the **untrimmed** set to the uncollapse step, so that does not matter.

**VCF header:** `##INFO=<ID=XC,...>` is added whenever `flowAssemblyCollapseHKerSize > 0 || == -1` (HCE:561-563; H/utils/variant/GATKVCFHeaderLines.java:251). In ADVANCED it is **always present**, whether or not any region collapses.

#### 2.3.2 Where it acts: post-likelihood uncollapse

`readLikelihoods = possiblyUncollapseHaplotypesInReadLikelihoods(untrimmedAssemblyResult, likelihoodEngine.computeReadLikelihoods(trimmedAssemblyResult, ...))` (HCE:911-917, 1046-1061). With a null engine this is the identity. Otherwise:

1. `haplotypes = engine.uncollapseHmersInHaplotypes(readLikelihoods.alleles(), limit=false, refBasesArg=null)` (LHCE:184-227). The inputs are the **trimmed** haplotypes in the likelihood matrix's order, which is `SIZE_AND_BASE_ORDER` from `trimTo` unless the FlowBased engine reorders them (**hand-off, likelihood**).
   - `refBases` = the bases of the first reference haplotype in the list, and `alignmentStartHapwrtRef` = its offset (L192-197).
   - Each non-ref haplotype `h` → `uncollapseSingleHaplotype` (L229-262):
     - `ref` = `fullReferenceWithPadding[h.loc.start - paddedRefLoc.start, +h.loc.length)`. This is the trimmed padded span, cached by location in a `LinkedHashMap` (L301-313).
     - `fwd = uncollapseByRef(h.bases, ref, false)`, `rev = uncollapseByRef(h.bases, ref, true)`. Pick `rev` only if `rev.bases.length > fwd.bases.length` (L241-243), so **ties go to forward**.
     - `new Haplotype(result.bases, false)`, copying score, genome location and eventMap. Set `alignmentStartHapwrtRef = result.offset`, which is overwritten later. Set `collapsed = result.collapsed`. The kmer size is not copied.
   - The ref haplotype is returned as the same object.
   - Each result gets `setUniquenessValue(index in list)` (L210). `Haplotype.equals` includes the uniqueness value, but `hashCode` is the bases only (H/utils/haplotype/Haplotype.java:164-174).
   - **Every non-ref haplotype is then re-aligned**, whether or not its bases changed: `aligner.align(refBases, h.bases, NEW_SW_PARAMETERS(200,-150,-260,-11), INDEL)`, then `setCigar(raw SW cigar)` and `setAlignmentStartHapwrtRef(offset(=0 for INDEL) + ref.alignmentStartHapwrtRef)` (L214-224).
     - This **replaces** the left-aligned cigar that `CigarUtils.calculateCigar` produced during assembly. There is no N-padding, no `leftAlignIndels`, and no `CigarBuilder` normalisation.
     - INDEL overhang may start with a `D` or `I` element (H/utils/smithwaterman/SmithWatermanJavaAligner.java:363-375). INDEL never takes the exact-substring shortcut (SWJA:80-86).
2. `identicalBySequence(haplotypes)` (LHCE:142-172):
   - A `LinkedHashMap<String bases, List<Haplotype>>` in list order. Each key is the group's first haplotype.
   - If the reference haplotype is not a key (because a non-ref haplotype with identical bases came first), the ref is `put` at the **end** of the map, with that group's list, and the old key is removed. The reference group therefore moves to the last position.
   - If there is no ref haplotype, it throws `IllegalArgumentException`.
3. `readLikelihoods.changeAlleles(haplotypes)` (H/utils/genotyper/AlleleLikelihoods.java:1226-1228). This is a positional replacement: allele i becomes uncollapsed haplotype i. **The likelihoods are not recomputed**; an uncollapsed haplotype keeps the likelihoods computed for its collapsed origin.
4. `readLikelihoods.marginalize(identicalMap)` (AL:718-748, 773-795). Each new allele gets the per-read **max** over its group. The new allele order is the map's key order.

`uncollapseByRef(bases, ref, rev)` (LHCE:315-417):
- If `rev`, work on reverse-complemented copies of both.
- `aln = align(ref, bases, NEW_SW, INDEL)`.
- The result buffer has length `bases.length + Σ D lengths`.
- Walk the cigar with `basesOfs = aln.offset` (0), `refOfs = 0`, `resultOfs = 0`:
  - **Non-D elements:** if the element consumes read bases, copy them.
  - **D elements:** let `fwdSlice = bases[basesOfs, min(basesOfs+T, len))` and `bckSlice = bases[max(0, basesOfs-T), basesOfs)`.
    - If `needsCollapsing(fwdSlice, T-1) || needsCollapsing(bckSlice, T-1)`, that is, a run of >= T identical bases in the up-to-T haplotype bases right after or right before the deletion point:
      - If `onHomoPolymer(ref, refOfs - T, ref[refOfs], T)`, fill `len` copies of `ref[refOfs]`, and set `collapsed = true`. `onHomoPolymer(ref, ofs, base, T)` is true iff some window `ref[ofs+tick, ofs+tick+T)` with `tick ∈ [0,T)` is all `base`. A window that starts below 0 is false (`AIOOBE` caught), and so is one running past the end (L419-445).
      - Else if `onHomoPolymer(ref, refOfs + len, ref[refOfs + len - 1], T)`, fill `len` copies of `ref[refOfs+len-1]`, and set `collapsed = true`.
      - In partial mode (off here) the fill stops at the first ref base that differs.
    - Otherwise the deletion stays: nothing is written.
  - Every element that consumes the reference advances `refOfs`.
- Trim the buffer to `resultOfs`; reverse-complement back if `rev`.

Net effect: a deletion relative to the reference, inside or next to a >= T homopolymer that the haplotype also carries as >= T bases, is filled back in.

#### 2.3.3 Downstream visibility

- `Haplotype.isCollapsed()` → `EventMap.fromHaplotype` sets `XC=1` on **SNP/MNP events only** (EventMap.java:131-133).
- The genotyping engine copies `XC` from the merged VC onto the call (HC/HaplotypeCallerGenotypingEngine.java:542-545).
- Events at a locus are deduplicated across haplotypes by `HashSet<Event>.add` in **haplotype-list order**, and `Event.equals` ignores attributes (ABCU:617-633; Event.java:115-128). So whether `XC` appears depends on which haplotype carrying the event comes **first** (see §2.4.5 on haplotype order).
- **Hand-off (genotyping, realignment):** the re-cigared haplotypes feed `buildEventMapsForHaplotypes` (HCE:932; HCGE:147) and `realignReadsToTheirBestHaplotype` (HCE:964).

rgatk today: nothing. `Haplotype` has no uniqueness value, collapsed flag, event map or `insertAllele` (R/haplotype.rs:5-8, 18-30). `assemble_reads` (R/assembler.rs:699-736) builds no engine. `call_region` goes straight from likelihoods to realignment (R/call_region.rs:112-121). What exists: SW with `SwOverhang::Indel` (R/sw.rs:50-53, 312-330) and `AlleleLikelihoods::marginalize` with max semantics (R/likelihoods.rs:495-530).

---

### 2.4 Allele filtering (`flow-filter-alleles`, `AlleleFilteringHC`)

#### 2.4.1 Position in the pipeline

The order in `callRegion` (HCE:782-995) is:
1. assemble (untrimmed)
2. events → `trimmer.trim`
3. `trimTo`
4. read stubs and `filterNonPassingReads`
5. likelihoods on the trimmed haplotypes
6. **uncollapse** (§2.3.2)
7. **allele filtering** (HCE:925-941)
8. `haplotypes = subsetted.alleles()` (HCE:949)
9. realign reads to their best haplotype using `subsetted` (HCE:964-965)
10. `assignGenotypeLikelihoods(haplotypes, subsetted, ..., suspiciousLocations, readLikelihoods /* pre-filter */)` (HCE:980-995)

`-ERC GVCF` takes the same path. Its reference-confidence call receives `subsetted` (HCE:1019-1022).

The filter step itself (HCE:926-938):
- `suspiciousLocations = new HashSet<Integer>()`
- `new AlleleFilteringHC(hcArgs, debugStream, localGenotypingEngine)`
- `EventMap.buildEventMapsForHaplotypes(readLikelihoods.alleles(), fullRefWithPadding, paddedRefLoc, debug, maxMnp=0)`. The event maps are rebuilt from the post-uncollapse cigars.
- `filterAlleles(readLikelihoods, paddedRefLoc.start, suspiciousLocations)`. The second argument is not used by the algorithm.

#### 2.4.2 Algorithm (`HC/AlleleFiltering.java` "AF", `HC/AlleleFilteringHC.java` "AFHC")

`subsetHaplotypesByAlleles` (AF:108-270):
1. Collect each haplotype's events (AF:112-114). `haplotypeAlleleMap` is an htsjdk `DefaultingMap` (a `HashMap`) from haplotype to the events from its `getEventMap().getEvents()`, in start order. `disabledHaplotypes` is a `HashSet`.
2. Build clusters (AF:122-128).
   - `OccurrenceMatrix(haplotypeAlleleMap)` (HC/OccurrenceMatrix.java:40-70). Its columns are the distinct events, in first-appearance order over the map's keys.
   - `nonCoOcurringColumns()` (L76-99): all pairs `(i<j)` that never share a haplotype.
   - `close` = pairs with `|start_i - start_j| <= 3` (and >= 0) (AF:124, `filterByDistance` AF:365-376).
   - `pairs` = pairs with `|Δstart| <= 20` that pass `filterSameUpToHmerPairs` (AF:378-402), then `pairs.addAll(close)`. Duplicates are possible, and harmless.
   - `filterSameUpToHmerPairs`: `refHap.insertAllele(ref_i, alt_i, start_i)` and the same for j, using the trimmed reference haplotype (Haplotype.java:258-292). Keep the pair iff `BaseUtils.equalUpToHmerChange(bases_i, bases_j)` (BaseUtils.java:360-428): walk both haplotypes hmer by hmer; every hmer must have the same base, at most one hmer may differ in length, and both must run out together.
     - `insertAllele` returns null for an event outside the haplotype or inside a deletion, which would cause an NPE here. This should be unreachable for events taken from the same span.
   - `getIndependentSets(pairs)` (L106-130): a jgrapht `SimpleGraph` with every event as a vertex and the pairs as edges, then `ConnectivityInspector.connectedSets()`. **Every event is in some set, singletons included.**
3. For each set (AF:131-241). Sets are independent of each other (see §2.4.4).
   - `activeHaplotypes = new HashSet<>(readLikelihoods.alleles())`, **all** haplotypes, ref included, re-created for each set.
   - Loop while something was removed:
     1. `activeAlleles` = stream over `activeHaplotypes` (**HashSet iteration order**) → each haplotype's events in start order that are in the set → `distinct()` (first occurrence kept) (AF:155-158).
     2. `alleleHaplotypeMap[event]` = active haplotypes carrying it, in `readLikelihoods.alleles()` order (AF:160-167).
     3. For each active allele, `getAlleleLikelihoodMatrix` (AF:332-350):
        - `notAllele = InverseAllele.of(event.altAllele(), true)`, a symbolic allele flagged as **reference** (HC/graphs/InverseAllele.java:27-33).
        - Map `{alt → enabled haplotypes carrying the event, notAllele → enabled haplotypes without it}`, in a `HashMap`.
        - `readLikelihoods.marginalize(map)`: per-read max; an empty group gives `-Inf`.
     4. `RPL_i = AFHC.getAlleleLikelihoodVsInverse(m_i, alt_i)` (AFHC:50-73):
        - `GenotypingData(genotypingEngine.getPloidyModel(), m_i)`
        - `IndependentSampleGenotypesModel.calculateLikelihoods([notAllele, alt], data, null, 0, null)`. This permutes the matrix to the given allele order (H/tools/walkers/genotyper/IndependentSampleGenotypesModel.java:22-44), so the `HashMap` order in step 3 does not matter.
        - `pls = sampleLikelihoods(s).getAsPLs()`, where `pl[i] = (int)Math.round(min(-10*(GL_i - max GL), MAX_PL))` (htsjdk/variant/variantcontext/GenotypeLikelihoods.java:121-124, 298-307).
        - Per sample, `min(pls[1]-pls[0], pls[2]-pls[0])`; the result is `Collections.min` over samples.
        - For diploid, `pl[0]` = notAllele/notAllele, `pl[1]` = het, `pl[2]` = alt/alt. A strongly supported allele has a very negative RPL.
     5. `SOR_i = getAlleleSOR(m_i, alt_i)` (AF:355-363):
        - `StrandBiasTest.getContingencyTableWrtAll(m_i, notAllele, [alt], minCount=1)` (H/tools/walkers/annotator/StrandBiasTest.java:151-162, 186-204, 222-233):
          - Per sample, over `bestAllelesBreakingTies(sample)` that are informative. Ties go to the reference-flagged allele, which is `notAllele` here.
          - A read counts in row 0 if its best allele equals `notAllele`, or in row 1 if it is `alt`; the column is its strand.
          - The sample counts only if its total is `> 1`.
          - Then row 0 += row 1, so row 0 is all informative reads.
        - `calculateSOR(table)` (H/tools/walkers/annotator/StrandOddsRatio.java:120, 150-162), pseudocount 1:
          - `ratio = (t00/t01)*(t11/t10) + (t01/t00)*(t10/t11)`
          - `Math.log(ratio) + Math.log(min(t00,t01)/max(t00,t01)) - Math.log(min(t10,t11)/max(t10,t11))`
     6. `candidates = identifyBadAlleles(RPL, SOR, activeAlleles, 30.0, 3.0)` (AF:284-318):
        - `idx` = indices sorted by RPL ascending; the sort is stable, so ties keep `activeAlleles` order (AF:423-428).
        - From the end, while `RPL[idx[i]] > -30.0`, append (worst quality first; among equal RPLs the **later** index comes first).
        - Then again from the end over all indices, append those with `SOR > 3.0` that are not already listed (`List.contains`, which uses `Event.equals`).
     7. `stringent = identifyBadAlleles(RPL, SOR, activeAlleles, 1, Integer.MAX_VALUE)`. These are alleles with RPL > -1, that is RPL >= 0: the allele has no support. The SOR clause can never fire.
     8. If `candidates` is non-empty, **add every active allele's start** to `suspiciousLocations` (AF:209-211). This happens even when step 9 removes nothing; for example, a lone allele with -30 < RPL < 0 is flagged but kept.
     9. Remove if `(candidates>0 && active>1) || (active==1 && stringent>0) || (candidates>0 && filterLoneAlleles=false)` (AF:222-224). The removal: `victim = candidates[0]`, then `disabledHaplotypes += alleleHaplotypeMap[victim]`, `activeHaplotypes -= those`, and loop again (AF:231-236). (`stringent>0 && candidates==0` throws `ShouldNeverReachHere`; this cannot happen.)
4. `eventualAlleles = new HashSet<>()` of non-disabled haplotypes (AF:250-251). Then `removeAllelesToSubset(eventualAlleles)` (AF:260; AL:215-230). That puts each one into a **`new HashMap<>()`** and calls `marginalize`. **The output allele (haplotype) order is Java `HashMap` iteration order.** This happens on every call, including when nothing was removed. The reference haplotype can land at any index.
5. Back in `filterAlleles` (AF:71-97): `readLikelihoods.setFilteredHaplotypeCount(before - after)` on the **pre-filter** matrix.

#### 2.4.3 What it records, and the hand-offs

- `suspiciousLocations` (`Set<Integer>`, event starts). **Hand-off (genotyping/annotation):** a call whose `loc` is in the set gets the INFO flag `SUSP_NOISY_ADJACENT_TP_VARIANT` (HCGE:271-273; H/utils/variant/GATKVCFConstants.java:51; header HCE:565-567, GATKVCFHeaderLines.java:252).
- The pre-filter matrix goes to annotations as `preFilteringAlleleLikelihoods`. `HaplotypeFilteringAnnotation` is added when `filterAlleles` is on (HC/HaplotypeCaller.java:238-240). It writes `ASSEMBLED_HAPS` = the pre-filter allele count (after uncollapse merging) and `FILTERED_HAPS` = the removed count (H/tools/walkers/annotator/HaplotypeFilteringAnnotation.java:27-38; GATKVCFConstants.java:150-151). **Hand-off: annotations.**
- The haplotype list and matrix for genotyping are the subsetted matrix, in `HashMap` order (§2.4.2 step 4).
- **Ploidy 1 (predicted crash):** `getAlleleLikelihoodVsInverse` always reads `pls[2]` (AFHC:67). With `--sample-ploidy 1` the 2-allele genotype count is 2 (`HomogeneousPloidyModel(samples, samplePloidy)`, HCGE:74; `log10GenotypeLikelihoods(samplePloidy, ...)`, ISGM:37-41). `pls[2]` therefore throws `ArrayIndexOutOfBoundsException` at the first region that reaches allele filtering with at least one event.
  - I found no catch on this path (HCE:925-941).
  - **VERIFY with one oracle run:** `--flow-mode ADVANCED --sample-ploidy 1` on a region with a variant. If it crashes, the port must either reproduce the crash or document the divergence. `--flow-filter-alleles false` given on the command line avoids it, because the mode does not override arguments that were set explicitly.

#### 2.4.4 Determinism inside allele filtering

- **Order-insensitive** (membership only, or result independent of order):
  - the `OccurrenceMatrix` column order (it only decides which edges exist)
  - the order of the connected sets: each set restarts from all haplotypes, and the outputs are unions
  - `disabledHaplotypes`
  - the `HashMap` key order inside `getAlleleLikelihoodMatrix` (the genotyping permutes; SOR tests by identity; exact ties are non-informative)
- **Order-sensitive:**
  1. **`activeAlleles` order** = iteration over `new HashSet<>(readLikelihoods.alleles())`, which decides which allele is removed first among equal RPLs. HashSet capacity = `tableSizeFor(max((int)(n/0.75f)+1, 16))`. Bucket = `(h ^ h>>>16) & (cap-1)` with `h = Arrays.hashCode(bases)` (signed bytes). Within a bucket, list order. Treeification is possible at >= 8 in a bucket with cap >= 64.
  2. **`removeAllelesToSubset` order** (§2.4.2 step 4). The `HashMap` uses default capacity 16 and doubles when size > 0.75·cap, so the final capacity for n entries is 16 (n<=12), 32 (<=24), 64 (<=48), 128 (<=96), 256 (<=192). Final order is by bucket, then by insertion order, which is the `eventualAlleles` `HashSet` order. That set has the same capacity sequence, so within a final bucket the order is the `readLikelihoods.alleles()` order.
  - rgatk already has a Java `HashMap`/`HashSet` order emulator: `JavaHashOrder` (RJ/hash_order.rs:19-165), with `arrays_hash_code_bytes` (RJ/hash.rs:21).

#### 2.4.5 Why the haplotype order matters (hand-off to genotyping)

Normal mode hands genotyping the `SIZE_AND_BASE_ORDER` list. With `flow-filter-alleles` it gets **Java HashMap order**. That order then feeds:
- `getVariantsFromActiveHaplotypes`: the first haplotype wins an event's attributes and `HC#` source name, and decides the order of the per-locus VCs (ABCU:617-633).
- The haplotype → allele mapping.
- Read realignment tie-breaks (`HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY`, ABCU:64-69).

The genotyping section should check which of its outputs depend on haplotype list order.

rgatk today: none of this exists.

Reusable pieces:
- marginalize (R/likelihoods.rs:501)
- `best_alleles_breaking_ties` (R/likelihoods.rs:352-371)
- genotype likelihoods (R/genotype_likelihoods.rs:18, 107) and `pls_from_log10` (R/gatk_math.rs)
- `calculate_sor` / `contingency_table` (R/annotate/strand_bias.rs:35, 151). The latter needs a variant that takes an explicit ref and alt and the `WrtAll` row fold.
- `JavaHashOrder`

Missing:
- `Haplotype.insertAllele` and per-haplotype event maps
- `equalUpToHmerChange`
- `OccurrenceMatrix`
- connected components (a plain union-find is enough, since order is irrelevant)
- `InverseAllele`
- the filter loop
- `removeAllelesToSubset` with HashMap order
- the `SUSP_NOISY_ADJACENT_TP_VARIANT` and `XC` header lines

---

### 2.5 `AssemblyRegionTrimmer` and event extraction

- **Trimmer: no flow-specific code.** `trimmer = new AssemblyRegionTrimmer(assemblyRegionArgs, dict)` (HCE:253); `trim` (HC/AssemblyRegionTrimmer.java:162-) and the `Result` flanks (L100-150) are mode-independent. Its inputs differ:
  - The events come from the untrimmed assembly (HCE:797-810). These are the **assembled** haplotypes, because uncollapse happens later.
  - The reads re-clipped by `AssemblyRegion.trim` start at the reverted soft starts, and their flow tags are hard-clipped too (§2.1 item 4).
  - rgatk's `trimmer::trim` (R/region_assembly.rs:114-116; R/trimmer.rs) needs no change.
- **`trimTo` and `Haplotype.trim`:** unchanged (AssemblyResultSet:90-165; Haplotype.java:121-160). The trimmed haplotypes get `genomeLocation` = the trimmed padded span. That location is what uncollapse uses to cut the partial reference.
- **Event extraction:** `EventMap.fromHaplotype` is unchanged except for:
  1. `XC=1` on SNP/MNP events of collapsed haplotypes (EventMap.java:131-133).
  2. When the collapse engine exists, the cigars it reads are the raw INDEL-SW cigars from §2.3.2. These are not left-aligned or parsimony-normalised, and may start with a `D` (which gives a deletion event at the left edge when `refPos > 0`) or an `I` (dropped, because `cigarIndex > 0` is required) (EventMap.java:74-103).
  - Event maps are rebuilt three times on the flow path: for trimming (untrimmed set), before allele filtering (HCE:932), and in genotyping (HCGE:147).
- Read stubs (< 10 unclipped bases) and `filterNonPassingReads` (MQ < 1) are as in §2.1.

---

### 2.6 Determinism and floating-point hazards (this area)

1. **Adaptive pruning numerics.**
   - Thresholds are `>= 3.0` and `>= 9.210340371976184`. A one-ulp error matters only right at a threshold.
   - The quantisation step `errorProbToQual` matters more:
     - The error rate is an exact int ratio. `Math.log10` and `Math.round` must match Java at `.5` boundaries.
     - `Math.round(+Inf)` → `Long.MAX_VALUE` → `(int)(double)` saturates → 93.
     - `RJ/jmath::round` returns `i64::MAX` for +inf, and a Rust `as i32` cast saturates. That matches, but the step should have a test.
   - Use `Double.compare` semantics in the priority queue: the key is `-score`, so a literal `0.0` score becomes `-0.0`, and that is less than `+0.0`.
   - Required math: `FastMath.exp`, `Gamma.digamma`, `binomialCoefficientLog` (commons-math 3.5, already ported); `Math.pow`, `Math.log`, `Math.log1p`, `Math.exp`, and **`Math.expm1`**.
   - The `qualToErrorProb` and `qualToLogProb` tables have only 94 entries each. They could be extracted from the oracle JVM once as a fixture and compared bit for bit.
2. **AdaptiveChainPruner hash order.**
   - `ArrayListMultimap` keyed by `MultiDeBruijnVertex`, whose `hashCode` is `System.identityHashCode` (HC/readthreading/MultiDeBruijnVertex.java:31-37, 47-59). The `seedable.keySet()` order therefore differs between JVM runs, and with it the order chains enter the queue.
   - This changes nothing as long as `variantCount` stays <= 100. The final good set is the closure of the seeds under the good-chain relation, whatever the poll order. Seeding marks vertices processed, but only as a set.
   - Past 100 variants, the cut-off depends on poll order among chains with **equal** (score, first-vertex sequence, bases). Such chains can exist when a non-unique kmer gets duplicate vertices. That case is nondeterministic in GATK itself, so record it as a known divergence.
3. **`getMaxWeightChain` ties:** `Stream.max` with a 3-key comparator. Full ties (same max multiplicity, edge count and first-vertex sequence) go to the JDK `maxBy` rule. **VERIFY**: the expected rule is that the first element in encounter order wins; rgatk's `stream_max_by` was presumably fixture-checked (`scripts/oracle/java-fixtures-pq.jsh`). The encounter order is the `findAllChains` order, which is deterministic.
4. **Allele filtering hash order:** see §2.4.4. These are deterministic across runs, because `Arrays.hashCode` of the bases does not depend on the JVM run, but they must be emulated exactly.
5. **Allele filtering numerics:**
   - The RPL is an int (`Math.round` of a PL difference); compare `> -30.0` exactly.
   - The SOR is a double compared `> 3.0`. `3.0f` widens exactly.
   - `Math.log` must be bit-exact for SOR values near 3.
   - The genotype likelihood sums must follow the genotyping engine's order of operations (**hand-off, genotyping**).
6. **`equalUpToHmerChange` boxing:** `p1.getRight() == p2.getRight()` compares `Integer` objects by identity (BaseUtils.java:412). Values in -128..127 are cached and compare correctly. **Two equal hmer lengths >= 128 compare unequal.** That only matters for >=128-base homopolymers.
7. **Uncollapse:** the SW is integer-only. The maps are `LinkedHashMap`s. The forward/reverse choice uses strict `>`. It is deterministic.
8. **Platform (cross-cutting; VERIFY on the Linux oracle):**
   - `SmithWatermanAligner.FASTEST_AVAILABLE` loads GKL's native Intel SW when the CPU supports it. The Mac oracle ran the Java SW ("GKL not loaded", docs/superpowers/plans/2026-12-06-hc-plan3-assembly.md:15). A Linux x86-64 oracle may load GKL. Flow mode adds INDEL-overhang SW calls (uncollapse), on top of the dangling and haplotype SW calls.
   - `RJ/jmath.rs` pins `Math.* == StrictMath.*` only for JDK 17.0.21 arm64 (RJ/jmath.rs:15). HotSpot on x86-64 may intrinsify `Math.log/log10/exp/pow` with different last-ulp results.
   - Check the oracle log line for the SW implementation, and re-run the `jmath_math_digests` fixture on the Linux JVM.

---

### 2.7 Delta table

Java line counts are the logic that must be ported, not whole files.

| # | Change | GATK location | rgatk today | Work (Java LOC) |
|---|---|---|---|---|
| 1 | Mode plumbing: mbq 0, override-softclip, filter-alleles, collapse -1, adaptive pruning, pruning LOD 3.0, MQ-for-genotyping 1 | HCArgColl:338-375; ModeArgumentUtils:54-67; HaplotypeCaller.java:202-207 | constants: R/regions.rs:45 (mbq 10), R/finalize.rs:29 (tail 9), R/assembler.rs:212-227 (`normal_mode`), R/region_assembly.rs:40 (MQ 20) | small (~20) |
| 2 | Revert soft clips for every read; tail clip with -1 (none) | ABCU:136-145; ReadClipper:229-258, 384-401; ClippingOp:123-159 | R/finalize.rs:68-72 (fragment-size test, tail 9); `revert_soft_clipped_bases` exists (R/clipping.rs:527-532) | small (~10) |
| 3 | Set `os`/`oe` (pre-revert aligned start/end) on reverted reads | ABCU:1026-1033 | absent (consumer is GVCF) | small (~8) |
| 4 | Hard-clip flow tags `tp, t0, kr, ti, kh, kf, kd` on every hard clip | ClippingOp:205; SAMRecordToGATKReadAdapter:765-810; FlowBasedRead:56-70 | not ported (R/clipping.rs:10); HcRead has no tag store for them | small-medium (~45, plus tag storage in HcRead) |
| 5 | Assembly base gate `qual >= 0` | ARTG:1072-1073; ABCArgColl:75-79 | R/assembler.rs:226 uses `MIN_BASE_QUALITY_SCORE` 10 | small (~1) |
| 6 | `AdaptiveChainPruner` in place of `LowWeightChainPruner(2)` | RTA:103-104; AdaptiveChainPruner:31-158; ChainPruner:11-60 | R/graph/chain_pruner.rs:62-79 (low-weight only), called at R/assembler.rs:396 | medium (~130) |
| 7 | LLR math: `Mutect2Engine.logLikelihoodRatio`, `errorProbToQual`/`boundQual`, `qualToErrorProb` table, `qualToLogErrorProb`, `qualToLogProb` (`log1mexp`), `fastBernoulliEntropy`, `digamma` cache | Mutect2Engine:621-658; QualityUtils:48-57, 138-158, 208-228, 367-369; NaturalLogUtils:11-15, 105-145; MathUtils:375-377, 1088-1091 | digamma, FastMath.exp, binomialCoefficientLog, jmath log/log10/log1p/exp/pow/round exist; **no `expm1`** | small-medium (~60 Java, plus an fdlibm `expm1` port of ~150 C lines, or a fixture table for q=1..3) |
| 8 | pruneFactor 0 into dangling-end recovery | HCRTAArgColl:44-46; RTA:688-689; ARTG:778-806 | R/assembler.rs:219, 419-420 pass 2 | small (~1) |
| 9 | Collapse threshold from RG `PL`/`FO`/`mc`; `needsCollapsing` on the padded-span reference; engine on the result set | ABCU:366-377, 418-428; FlowBasedReadUtils:54-86; LHCE:102-131 | absent (R/assembler.rs:699-736) | small (~50) |
| 10 | Uncollapse after likelihoods: `uncollapseHmersInHaplotypes`, `uncollapseByRef`, `onHomoPolymer`/`sameBase`, INDEL-SW re-cigar of all non-ref haplotypes, `identicalBySequence`, `changeAlleles` + `marginalize` | HCE:911-917, 1046-1061; LHCE:142-262, 301-445; AL:1226-1228 | absent; SW INDEL overhang (R/sw.rs:50-53) and max-marginalize (R/likelihoods.rs:501-530) exist; Haplotype lacks uniqueness value, collapsed flag, event map (R/haplotype.rs:18-30) | medium (~250) |
| 11 | `XC` INFO header (always in ADVANCED); `XC=1` on SNP/MNP events of collapsed haplotypes; copied onto calls | HCE:561-563; EventMap:131-133; HCGE:542-545 | absent (R/events.rs:408-420 SNP branch, R/vcf_out.rs header) | small (~10) |
| 12 | Allele filtering: clusters, iterative RPL/SOR removal, suspicious locations | HCE:925-941; AF:71-318, 332-431; AFHC:50-73; OccurrenceMatrix:40-130; InverseAllele:27-74; Haplotype.insertAllele:258-292; BaseUtils:360-428; StrandBiasTest:151-233; StrandOddsRatio:150-162; jgrapht `ConnectivityInspector` (clean-room union-find) | absent; reusable: marginalize, `best_alleles_breaking_ties` (R/likelihoods.rs:352), genotype likelihoods (R/genotype_likelihoods.rs:107), `calculate_sor` (R/annotate/strand_bias.rs:151), `JavaHashOrder` (RJ/hash_order.rs) | large (~550) |
| 13 | `removeAllelesToSubset` → **HashMap-ordered** haplotype list passed to realignment and genotyping | AF:250-260; AL:215-230, 718-748 | R/call_region.rs:112-121 passes `t.haplotypes` in SIZE_AND_BASE order | small to port (~15) but **high risk**: every downstream consumer of haplotype order is affected (hand-off, genotyping) |
| 14 | `SUSP_NOISY_ADJACENT_TP_VARIANT` flag and header; `HaplotypeFilteringAnnotation` (`ASSEMBLED_HAPS`, `FILTERED_HAPS`) | HCGE:271-273; HCE:565-567; HaplotypeCaller.java:238-240; HaplotypeFilteringAnnotation:27-38 | absent | small (~20); hand-off: annotations |
| 15 | Ploidy-1 behaviour of allele filtering (predicted AIOOBE) | AFHC:67 | n/a | decision plus one oracle run |
| 16 | Trimmer, `trimTo`, k-best, seq graph, dangling SW, kmer escalation | unchanged | R/trimmer.rs, R/region_assembly.rs, R/graph/* | none |

Total for this area: roughly **1,150 Java lines** of logic, plus an `expm1` port and flow-tag storage on reads. Rows 6-7, 10 and 12 are most of it.

---

### 2.8 Surprises a faithful port could get wrong (ranked)

1. **Allele filtering hands genotyping a haplotype list in Java `HashMap` order.** `removeAllelesToSubset` always re-marginalises through a `HashMap` (AF:260; AL:215-230). The reference can be at any index, event attributes such as `XC` come from whichever haplotype is first, and per-locus VC order follows. Use `JavaHashOrder` on `Arrays.hashCode(bases)`.
2. **`--sample-ploidy 1` with ADVANCED probably crashes** in `AlleleFilteringHC` (`pls[2]` on a 2-entry PL array, AFHC:67). Confirm with the oracle before porting a behaviour.
3. **The collapse engine re-cigars every non-ref haplotype with raw INDEL SW** when the padded reference span contains a run of >= 21 bases (mc:20), even if no bases change (LHCE:214-224). Indel events can then sit at different positions than the left-aligned assembly cigars would give, and an edge `D` creates an event. The trigger is reference content alone.
4. **Adaptive pruning edge cases:**
   - An error rate of 0 gives qual 93 through `Math.round(+Inf)` saturation.
   - `log1mexp` needs `Math.expm1` for qual <= 3.
   - The pruner uses `getMultiplicity()` (with the reference's +1), not pruning multiplicity.
   - Score 0.0 for source/sink sides, and `Double.compare(-0.0, 0.0)`.
   - Chains with any ref edge are never removed.
   - The seeding vertex condition is "more than 2 entries", counting a chain at both of its ends.
5. **Soft clips are reverted for every read.** `os`/`oe` are set to the **pre-revert aligned** start and end (not the soft start), even on reads without clips. The sort key and the threading order change.
6. **Flow tags (`tp`, `t0`, ...) are hard-clipped with the bases** at every hard clip, but only when the read group has `FO` and the tag length equals the read length. Without this, the FlowBased likelihood engine sees misaligned arrays.
7. **The tie-break for which weak allele goes first** comes from `HashSet<Haplotype>` iteration (capacity `tableSizeFor(max(n/0.75f+1, 16))`) plus a stable sort plus a scan from the end, so the later index wins among equal RPLs.
8. **`suspiciousLocations` flags every active allele of the cluster**, not just the removed one, and also flags when nothing is removed (a lone weak allele with -30 < RPL < 0).
9. **`identicalBySequence` moves the reference group to the end** of the allele list when an uncollapsed non-ref haplotype with reference bases comes first. Uncollapsed haplotypes keep their collapsed origin's likelihoods, merged with per-read max.
10. **`XC` placement:** it goes on SNP/MNP events only; the header line is always present in ADVANCED; and the attribute only reaches the output if the first haplotype carrying the event in list order is a collapsed one.
11. **pruneFactor 0 in dangling recovery:** the normal-mode "clear path at a low-weight edge" never happens.
12. **The `maxUnprunedVariants` (100) cut-off depends on JVM identity hashes** when tied chains exist. GATK is nondeterministic there, so accept it as a divergence.
13. **`equalUpToHmerChange` compares boxed `Integer`s by identity**, so equal hmer lengths >= 128 count as different.
14. **Linux oracle (VERIFY):** GKL native SW may be active, and HotSpot x86-64 `Math` intrinsics may differ from fdlibm by one ulp. Both affect thresholds in this area: pruning LOD and SOR > 3.
