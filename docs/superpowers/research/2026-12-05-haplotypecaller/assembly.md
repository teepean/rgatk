# HaplotypeCaller 4.6.2.0 (flow ADVANCED): AssemblyRegion -> haplotypes -> event map

Paths are relative to `reference/gatk/src/main/java/org/broadinstitute/hellbender/` (abbrev. `HC/` = `tools/walkers/haplotypecaller/`, `UTIL/` = `utils/`).
All of this is read from source only. Nothing was run. Statements about jgrapht 1.1.0, htsjdk and GKL are from memory (no jars on disk) and are marked VERIFY.

## 0. Effective configuration for `--flow-mode ADVANCED`, other args default

Flow-mode args are applied by `ModeArgumentUtils.setArgValues` (cmdline/ModeArgumentUtils.java), which skips any arg already set on the command line. It is called from `HC/HaplotypeCaller.java:204-206` (`customCommandLineValidation`). `FlowMode.ADVANCED.getNameValuePairs()` is ADVANCED's own list plus the parent STANDARD list (`HC/HaplotypeCallerArgumentCollection.java:338-375`).

| arg | value | cite |
|---|---|---|
| `adaptive-pruning` | true | HCArgColl:353 |
| `pruning-lod-threshold` | 3.0 (natural log; NOT converted. The default is `log10ToLog(1.0)`=2.3026) | HCArgColl:354, `HC/ReadThreadingAssemblerArgumentCollection.java:19,140` |
| `flow-assembly-collapse-hmer-size` | **-1** (DETERMINE_COLLAPSE_THRESHOLD, from the header `mc` tag; see §1.5) | HCArgColl:345, `AssemblyBasedCallerUtils.java:57` |
| `override-fragment-softclip-check` | true | HCArgColl:346 |
| `min-base-quality-score` (`mbq`) | **0** (default 10) | HCArgColl:342 |
| `flow-filter-alleles` | true | HCArgColl:343 |
| `flow-filter-alleles-sor-threshold` | 3 (also the default) | HCArgColl:344 |
| `minimum-mapping-quality` | 1 | HCArgColl:358 |
| `mapping-quality-threshold-for-genotyping` | 1 | HCArgColl:359 |
| likelihood engine | FlowBased (not PairHMM) | HCArgColl:349 |
| dynamic read disqualification | true, threshold 10 | HCArgColl:355-356 |
| apply-frd | true | HCArgColl:357 |
| flow-likelihood-parallel-threads / optimized-comp | 2 / true | HCArgColl:347-348 |

Not changed by ADVANCED, so these stay at defaults:
- kmer sizes 10 and 25
- `min-pruning` 2, but it becomes 0 when adaptive pruning is on (`HC/HaplotypeCallerReadThreadingAssemblerArgumentCollection.java:~38`)
- `pruning-seeding-lod-threshold` = `log10ToLog(4.0)`=9.2103
- `adaptive-pruning-initial-error-rate` 0.001
- `max-unpruned-variants` 100
- `max-num-haplotypes-in-population` 128
- `min-dangling-branch-length` 4
- `num-matching-bases-in-dangling-end-to-recover` -1 (legacy dangling-head merge)
- `max-mnp-distance` 0 (HCArgColl:63)
- `linked-de-bruijn-graph` false
- `error-correct-reads` false
- pileup detection and PDHMM off (`HC/PileupDetectionArgumentCollection.java:56,67`)
- `allow-non-unique-kmers-in-ref` false
- `dont-increase-kmer-sizes-for-cycles` false
- assembly-region args: padding 100, min 50, max 300, snp padding 20, indel padding 75, str padding 75, legacy trimming false (engine/spark/AssemblyRegionArgumentCollection.java:22-128)

Consequences of `mbq=0`:
- Assembly base-quality gate is `qual >= 0` (`AssemblyBasedCallerArgumentCollection.java:78` -> `AbstractReadThreadingGraph.baseIsUsableForAssembly` line ~1085). Only N bases are excluded.
- `finalizeRegion` low-quality-tail clipping uses `(byte)(mbq-1) = -1` (`AssemblyBasedCallerUtils.java:~362`), and `clipLowQualEnds` clips `qual <= lowQual` (`UTIL/clipping/ReadClipper.java:225-246`). So nothing is clipped.

## 1. Region processing before assembly

Call order is in `HC/HaplotypeCallerEngine.callRegion` (L734-1010):
1. `assembleReads` (L782)
2. variation events -> `trimmer.trim` (L810)
3. `untrimmedAssemblyResult.trimTo(...)` (L816)
4. `addGivenAlleles` (L817, a no-op without `--alleles`)
5. read-stub removal (L856) and `filterNonPassingReads` (L863)
6. likelihoods (L913)
7. uncollapse (inside the L913 call, see §1.5)
8. allele filtering (L927)
9. read realignment to best haplotype (L964)
10. `assignGenotypeLikelihoods` (L980)

### 1.1 `AssemblyBasedCallerUtils.assembleReads` (L~340-415)
It calls `finalizeRegion(... errorCorrectReads=false, dontUseSoftClippedBases=false, minTailQuality=-1, correctOverlappingBaseQualities = !doNotCorrect... (true), softClipLowQualityEnds=false, overrideSoftclipFragmentCheck=true, trackHardclippedReads=true)`.

### 1.2 `finalizeRegion` (L121-173), idempotent via `region.isFinalized()`
Per read, in region order:
- Because `overrideSoftclipFragmentCheck` is true, soft clips are **reverted to M** (`ReadClipper.revertSoftClippedBases`, ClippingOp.applyRevertSoftClippedBases L123-159; start moves left to the soft start). They are not hard-clipped. The `hasWellDefinedFragmentSize` check (ReadUtils:547) is bypassed. Ultima reads are unpaired anyway.
  - If the new start is <= 0 the read is hard-clipped to start at 1.
  - This sets the attrs `ORIGINAL_SOFTCLIP_START_TAG` and `ORIGINAL_SOFTCLIP_END_TAG` (L1026-1033).
- Then `ReadClipper.hardClipLowQualEnds(read, -1)`. This is a no-op unless the whole read is empty.
- `HardClipAndPossiblyAddToCollection` (L174-189):
  1. read must have start<=end and be mapped
  2. `hardClipAdaptorSequence` (no-op for unpaired reads, `getAdaptorBoundary` = CANNOT_COMPUTE)
  3. `hardClipToRegion(paddedSpan.start, paddedSpan.end)` (ReadClipper:337-361)
  4. keep if nonempty, start<=end, length>0, and the adaptor-clipped read overlaps the padded span
  5. defensive copy if unchanged
- `readsToUse.sort(ReadCoordinateComparator)` (L156). Order is: contig index, **assigned start (post-clipping)**, reverse strand (fwd first), name (String.compareTo), SAM flags, MAPQ, mate index/start (paired only), fragment length. The sort is stable.
  - This order is the read-threading order and so determines vertex and edge insertion order. A port must copy it exactly (UTIL/read/ReadCoordinateComparator.java).
- `cleanOverlappingReadPairs` (FragmentCollection; no-op for unpaired).
- A second "hard-clipped pileup reads" copy of the reads (`trackHardclippedReads=true`) is built but is only used by the pileup caller (off).

### 1.3 Reference haplotype and padding (`assembleReads` L~370-)
- `fullReferenceWithPadding` = ref over `paddedSpan` +/- 500 (`REFERENCE_PADDING_FOR_ASSEMBLY`, L52), clipped to the contig (`getPaddedReferenceLoc`).
- `refHaplotype` = ref over the region `paddedSpan` only (`createReferenceHaplotype` -> `HC/ReferenceConfidenceModel.java:833-849`). It is created with:
  - `isRef=true`
  - cigar `nM`
  - `alignmentStartHapwrtRef = paddedSpan.start - paddedRefLoc.start`
  - `genomeLocation = paddedSpan`
- `readErrorCorrector` is null (error correction off). `NearbyKmerErrorCorrector` / `PileupReadErrorCorrector` are not reached.

### 1.4 `ReadThreadingAssembler.runLocalAssembly` (readthreading/ReadThreadingAssembler.java:~140-200)
- `ReadClipper::hardClipSoftClippedBases` is applied to all reads (L161). After the revert in §1.2 there are no soft clips left, so it is a no-op except for reads whose cigar still carries S.
- `resultSet.add(refHaplotype)` first. Then, because `generateSeqGraph` (= `!linked-de-bruijn-graph` = true), `assembleKmerGraphsAndHaplotypeCall` (L208) is used. The JunctionTree path (L~232) is NOT reached.

### 1.5 Flow-specific: `LongHomopolymerHaplotypeCollapsingEngine` (460 lines)
- `collapseHmerSize = -1` -> `determineFlowAssemblyColapseHmer(header)` (L418-428) = max over read groups of `ReadGroupInfo.maxClass`. That is the RG `mc` attribute; if a flow-platform RG has no `mc`, it is `FlowBasedRead.MAX_CLASS=12` (UTIL/read/FlowBasedReadUtils.java:54-86, FlowBasedRead:38,64). A non-flow RG gives 0. ULTIMA RGs without FO throw.
- The engine is constructed only if `needsCollapsing(refHaplotype, hmer)` (L~372). That means the reference haplotype has a run of >= hmer+1 identical bases (`++baseSameCount >= threshold` where the count starts at 0 for the first base). Otherwise null, so there is **no behaviour change**.
- **In 4.6.2.0 assembly itself is NOT collapsed.** The engine is only stored in the result set (`AssemblyBasedCallerUtils:~395`; ReadThreadingAssembler only logs it). It is used after the likelihood computation in `HaplotypeCallerEngine.possiblyUncollapseHaplotypesInReadLikelihoods` (L1046-1061), which `callRegion` calls at L913. The flow:
  1. `uncollapseHmersInHaplotypes(readLikelihoods.alleles(), false, null)` (LHCE:184).
  2. For each non-ref haplotype it takes the partial ref for `h.getGenomeLocation()` from `fullRef`.
  3. It runs `uncollapseByRef` forward and on reverse-complement. Each is an SW of hap vs ref with NEW_SW_PARAMETERS and **INDEL** overhang (LHCE:~338). Deletions that sit next to a >=hmer homopolymer are refilled with the ref base. The longer result wins; **ties go to forward** (`resultRev.length > resultFwd.length`).
  4. A new Haplotype is built (copies score, location, eventMap, setCollapsed). `uniquenessValue = index`.
  5. Non-ref haplotypes are re-aligned to the ref haplotype with INDEL SW. This sets cigar and `alignmentStartHapwrtRef = offset + refhap.start`.
  6. `identicalBySequence` (LinkedHashMap by base string) and `readLikelihoods.marginalize` merge identical sequences. The marginalization semantics (max vs sum) are in the likelihood area, not here.
- The `collapsed` flag sets the `XC` attribute on events (EventMap L~117), which gets a VCF INFO header `EXT_COLLAPSED_KEY` (HCE:561).

### 1.6 `AssemblyRegionTrimmer.trim` (HC/AssemblyRegionTrimmer.java:94-135; legacy path off)
- Input is the sorted set of events from the untrimmed assembly (comparator `HAPLOTYPE_EVENT_COMPARATOR`, AssemblyResultSet:47-50 = start, ref length, alt allele `Allele.compareTo`).
- Pileup events are empty, and given alleles are empty here.
- Events are filtered by `region::overlaps` (the **non-padded** span). No events -> `noVariation` -> `referenceModelForNoVariation` -> `NO_CALLS` (no `--emit-ref-confidence`).
- `variantSpan` = [min start, max end] intersect region. Each event extends `[start-pad, end+pad]` (SNP 20, indel 75).
  - For indels, `TandemRepeat.getNumTandemRepeatUnits(referenceContext, event)` (tools/walkers/annotator/TandemRepeat.java:52-56) can raise the padding to `strPadding(75) + maxRepeats*unitLength`. `referenceContext.getWindow()` bounds the repeat search.
  - `minStart` is clamped to >=1.
  - `paddedVariantSpan` is intersected with `region.getPaddedSpan()`.
- `trimTo(region.trim(variantSpan, paddedSpan))` (HCE:816; AssemblyRegion.trim L255-275) re-hard-clips reads to the new padded span and re-sorts them.
- Reads shorter than 10 unclipped bases after trimming are removed (`MINIMUM_READ_LENGTH_AFTER_TRIMMING`, ABCU:~63, HCE:854-856).

## 2. Read-threading assembly

Entry: `ReadThreadingAssembler.assembleKmerGraphsAndHaplotypeCall` (L208) -> `assemble` (L553) -> per-kmer `createGraph` (L610) -> `getAssemblyResult` (L678) -> `cleanupSeqGraph` (L468) -> `findBestPaths` (L323).

### 2.1 Kmer sizes
- `assemble()` (L553-575) loops over **every** kmer in sorted `kmerSizes` (10, 25), always, and keeps each non-null result. It does NOT stop at the first success. This differs from the (unused) junction-tree path, which stops at the first adequate graph.
- Only if `results.isEmpty()` (every createGraph returned null) and `!dontIncreaseKmerSizesForCycles`: sizes 35, 45, ..., 85 (6 iterations, +10 each) are tried until one yields a non-null result. The last attempt (85) allows low-complexity graphs and non-unique ref kmers.
  - `createGraph` returns a non-null `AssemblyResult` with status FAILED when `refHaplotype.length() < kmerSize` (L~617). That still counts as "results non-empty" and suppresses the escalation.
- Allow flags for the first sizes: `allowLowComplexityGraphs = dontIncreaseKmerSizesForCycles (false)`, `allowNonUniqueKmersInRef = false`.
- `createGraph` returns null if:
  - the ref has any non-unique kmer (`determineNonUniqueKmers(ref)` non-empty, L~625)
  - `rtgraph.hasCycles()` after pruning (L~655, unless `enableLegacyGraphCycleDetection`)
  - `isLowQualityGraph()` (`nonUniqueKmers.size()*4 > kmerToVertexMap.size()`, RTG:83)
- Only results with `Status.ASSEMBLED_SOME_VARIATION` are kept as graphs (L214). `JUST_ASSEMBLED_REFERENCE` (null ref source or sink after cleanup) and FAILED are dropped.

### 2.2 Graph build (`createGraph`; AbstractReadThreadingGraph, ARTG)
1. `addSequence("ref", refBases, count=1, isRef=true)`, then `addRead` for every read in region order (ARTG:1039-). `pending` is a `LinkedHashMap<sample, List<SequenceForKmers>>`. The ref goes under pseudo-sample `"XXX_UNNAMED_XXX"`, which is first, so it is threaded first. Reads go under their sample name.
2. `addRead` splits a read into maximal runs of usable bases (not N and qual >= 0). A run is added only if `len >= kmerSize`. Soft clips were already converted, so they are included.
3. `buildGraphIfNecessary` (ARTG:327-):
   - `preprocessReads` computes the non-unique kmers set: kmers that occur >1 time **within a single sequence** (read or ref), by `determineNonUniqueKmers` (RTG:157). It is not a cross-read count.
   - Each sequence is threaded via `threadSequence` (ARTG:270):
     - `findStart` (ARTG:200): ref starts at 0. Reads start at the first kmer `i` in `[start, stop-kmerSize)` (note: strict `<`) that is not in `nonUniqueKmers` (`startThreadingOnlyAtExistingVertex = !recoverDanglingBranches = false`).
     - `increaseCountsInMatchedKmers` back-propagates counts through the in-degree-1 chain (INCREASE_COUNTS_BACKWARDS=true).
     - Then `extendChainByOne` (ARTG:1009): follow an outgoing edge whose target suffix equals the next base (iteration order = edge insertion order) and inc multiplicity. Else look up the unique merge vertex via `kmerToVertexMap`. Else create a new vertex. `addEdge` silently does nothing if an edge prev->next already exists.
   - `trackKmer` (RTG:89) records a kmer->vertex only if it is not non-unique and not already present. Non-unique kmers get a **fresh vertex each time** (MultiDeBruijnVertex uses identity equals/hash).
   - After **each sample** all edges `flushSingleSampleMultiplicity` (MultiSampleEdge:~60). For `numPruningSamples=1`, `getPruningMultiplicity()` = max over {ref pseudo-sample, real sample} contributions. `getMultiplicity()` is the total across everything.
4. Prune first (`pruneBeforeCycleCounting = true`): `chainPruner.pruneLowWeightChains(rtgraph)` (L~650), then the cycle check, then the low-complexity check.

### 2.3 Adaptive pruning (`graphs/AdaptiveChainPruner.java`; `ChainPruner.java`)
- `ChainPruner.findAllChains`: BFS from `graph.getSources()` (insertion-ordered LinkedHashSet) over `outgoingEdgesOf`. A chain extends while the end vertex has exactly 1 out-edge, in-degree <= 1, and is not the start. Chains are collected in a LinkedList.
- `chainsToRemove`:
  1. `likelyErrorChains(initialErrorRate=0.001)` -> `errorCount = sum(lastEdge multiplicity of those)`.
  2. `totalBases = sum(multiplicity of all edges of all chains)`; `errorRate = errorCount/totalBases` (double division).
  3. `likelyErrorChains(errorRate)` filtered to chains with **no ref edge**.
  4. All those chains' edges are removed, then `removeSingletonOrphanVertices` (AbstractReadThreadingGraph:376, which also calls `removeVertex(null)`).
- `likelyErrorChains(errRate)` (L48-130):
  - `chainLogOdds` (L145): the left log-odds is 0.0 if the first vertex is a source, otherwise `Mutect2Engine.logLikelihoodRatio(leftTotalOutMult - leftMult, leftMult, errRate)`. The right is symmetric (total incoming multiplicity at the last vertex; 0.0 at a sink).
  - `logLikelihoodRatio(refCount, altCount, p)` (mutect/Mutect2Engine.java:655-658) quantizes: `qual = QualityUtils.errorProbToQual(p)` = `round(-10*log10(p))` bounded to [1?..93] (`MAX_SAM_QUAL_SCORE`), then calls the full LLR (L621-647) with a singleton qual list and `repeatFactor=altCount`.
    - That uses `FastMath.exp(digamma(nRef+1) - digamma(nAlt+1))` (commons-math FastMath and `MathUtils.DigammaCache`), `QualityUtils.qualToErrorProb`, `NaturalLogUtils.qualToLogErrorProb` (`qual * -ln(10)/10`) and `qualToLogProb` (a cache of `log1mexp`), and `MathUtils.fastBernoulliEntropy(z)=product*(11+33*product)/(2+20*product)`.
    - The beta term is `-Math.log(n+1) - CombinatoricsUtils.binomialCoefficientLog(n,nAlt)`.
    - The result is `betaEntropy + readSum*repeatFactor`.
  - "Good" membership: a chain is a good incoming chain of its last vertex if `rightLogOdds >= logOddsThreshold (3.0)` or its first edge is ref. It is a good outgoing chain of its first vertex if `leftLogOdds >= 3.0` or first edge is ref. It is seedable at both endpoints if both log-odds are >= seeding threshold 9.2103.
  - Grow a "good" set with a `PriorityQueue<Pair<Path,Double>>` ordered by:
    1. score descending
    2. first-vertex sequence `BaseUtils.BASES_COMPARATOR`
    3. chain bases `BASES_COMPARATOR`
  - Seeds: the max-weight chain (max edge multiplicity, then path length, then first-vertex sequence; `getMaxWeightChain` L136) with score +Inf. Plus all good chains of any vertex that has >2 seedable chains.
  - Loop `while (!queue.isEmpty() && variantCount <= maxUnprunedVariants(100))`. Each polled chain is added to `goodChains`. If its first vertex already had a good outgoing chain, that is a new "variant" and `variantCount++`; if `variantCount > 100` the chain is added but not expanded. Otherwise, for both endpoint vertices not yet processed, all their good out/in chains are enqueued.
  - Chains that are not good are the error chains. The `variantCount > max` break makes the result depend on poll order among equal scores.
- With adaptive pruning `pruneFactor` passed to the assembler is 0, so `findPath` in dangling recovery never discards low-multiplicity edges.
- `LowWeightChainPruner` is not used.

### 2.4 Dangling ends (`recoverDanglingTails/Heads`, ARTG:400-; `recoverDanglingBranches` effectively always true)
- `setRecoverAllDanglingBranches` unconditionally sets `recoverDanglingBranches = true` (ReadThreadingAssembler:855). So `--do-not-recover-dangling-branches` is ineffective.
- Tails: for each `v` in `vertexSet()` (insertion order) with out-degree 0 and not the ref sink: `generateCigarAgainstDownwardsReferencePath` (ARTG:~650-690):
  - alt path = up to the lowest common ancestor (give-up at branches, `recoverAll=false`)
  - require `altPath.size() >= max(1, minDanglingBranchLength=4)+1`
  - ref path goes down the ref from the LCA, with the heaviest incoming edge of `altPath[1]` blacklisted
  - SW(ref, alt, **STANDARD_NGS (25,-50,-110,-6), `LEADING_INDEL`**)
  - `AlignmentUtils.removeTrailingDeletions`
  - `cigarIsOkayToMerge(cigar, requireFirstM=false, requireLastM=true)`: <=3 elements
  - `mergeDanglingTail` (ARTG:549-586): `matchingSuffix = min(longestSuffixMatch, lastElement.length)`. Reject if it is 0 (legacy mode, `minMatching=-1`). There is the leading-deletion edge case. Reject if `refIndexToMerge==0`. Then `addEdge(dangling[altIdx], ref[refIdx], ref-edge(false, mult 1))`.
- Heads: collected first (in-degree 0, not ref source, vertexSet order), then `generateCigarAgainstUpwardsReferencePath` (SW with LEADING_INDEL, `expandSource=true`), `cigarIsOkayToMerge(true,false)`, and `mergeDanglingHeadLegacy` (ARTG:590-):
  - `bestPrefixMatchLegacy` allows `max(1, len/kmerSize)` mismatches and returns the last mismatch index
  - reject `indexesToMerge <= 0`
  - possibly `extendDanglingPathAgainstReference`
  - `addEdge(refPath[idx+1], danglingPath[idx])`
- `findPath` (ARTG:778) uses `System.err` and returns null on loops. It uses a HashSet only for membership.
- `getHeaviestIncomingEdge` / `getHeaviestOutgoingEdge` use `stream().max(comparingInt(multiplicity))` (single-edge case short-circuited). From memory of the JDK, `BinaryOperator.maxBy` is `(a,b) -> comparator.compare(a,b) >= 0 ? a : b`, so ties resolve to the **first** maximal edge in insertion order. VERIFY on the target JDK.
- After recovery: `removePathsNotConnectedToRef` (BaseGraph:499-530) keeps only vertices on a path from ref source to ref sink. It throws if multiple sources or sinks remain.
- Cycle check after recovery is only done when `recoverAllDanglingBranches` is true (off).

### 2.5 RT graph -> SeqGraph and simplification
- `toSequenceGraph` (BaseGraph:~118): for each vertex in `vertexSet()` order, make a SeqVertex of `getAdditionalSequence(isSource)` (source = the full kmer, others = the 1-base suffix). Then for each edge in `edgeSet()` order, `addEdge(e.copy())`. SeqVertex has identity equals/hash.
- `cleanupSeqGraph` (RTA:468): `zipLinearChains`, `removeSingletonOrphanVertices`, `removeVerticesNotConnectedToRefRegardlessOfEdgeDirection`, `simplifyGraph`. If the ref source or sink is null, status is JUST_ASSEMBLED_REFERENCE. Then `removePathsNotConnectedToRef`, `simplifyGraph`, and a dummy empty SeqVertex if there is a single vertex.
- `SeqGraph.simplifyGraph` (SeqGraph.java:~50-110): `zipLinearChains`, then up to 100 rounds of {MergeDiamonds, MergeTails, SplitCommonSuffices, MergeCommonSuffices, zipLinearChains}, stopping when no work is done. From round 6 on it compares against a clone via `graphEquals` to detect oscillation.
- `VertexBasedTransformer.transformUntilComplete` **restarts the scan of `vertexSet()` after every successful transform**, so the result depends on vertexSet iteration order. New vertices are appended to the end.
- Order dependence: `MergeDiamonds`, `MergeTails` (`MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES=10`), `SplitCommonSuffices` (uses a `HashSet` only for already-split membership), `MergeCommonSuffices`/`SharedSequenceMerger`, `CommonSuffixSplitter`, `SharedVertexSequenceSplitter` (313 lines: prefix/suffix, `makeOREdge`, `addOrUpdateEdge`).
- Edge multiplicity bookkeeping during these splits/merges (`BaseEdge.add`, `copy`, `makeOREdge(..., 1)`) feeds the later k-best scores, so it must be copied exactly.

### 2.6 K-best haplotype finder (`graphs/GraphBasedKBestHaplotypeFinder.java`, `KBestHaplotype`, `Path`)
- `findBestPaths` (RTA:323-450) runs one finder per graph (k=10 graph, then k=25 graph) over **a shared LinkedHashSet** `returnHaplotypes`. Per graph:
  - `new GraphBasedKBestHaplotypeFinder(graph, refSource, refSink).findBestHaplotypes(128)`.
  - If the graph has cycles, `removeCyclesAndVerticesThatDontLeadToSinks` (KBestHaplotypeFinder:~30-80) runs: DFS with HashSets only for membership, iterating `outgoingEdgesOf` in order. `Utils.validate` throws if no path.
  - Best-first search: a `PriorityQueue` ordered by `score` DESC (`Comparator.comparingDouble(score).reversed()`), then bases with `BASES_COMPARATOR.reversed()` (GBKBHF:18-19). Each vertex is expanded at most 128 times (`vertexCounts`). A path is emitted when its last vertex is a sink. Stop at 128 results.
  - Score: `score += log10(edgeMult) - log10(totalOutgoingMult)` (KBestHaplotype:31), i.e. `Math.log10(m) - Math.log10(total)` summed along the path in order. It is compared with exact double equality as the primary key.
  - **`KBestHaplotype.isReference` is never set to true** (field default false, L15; `&=` keeps it false). So every graph haplotype is non-ref, the `refHaplotype.setScore(...)` at RTA:355 never runs, and the ref haplotype keeps NaN score unless set elsewhere.
  - `Path.getBases()`: source gets its full sequence, others get their additional sequence.
- Per haplotype `h` not already in `returnHaplotypes` (Haplotype.equals = bases + isRef + uniquenessValue, Haplotype.java:164-169):
  - `CigarUtils.calculateCigar(refBases, h, aligner, NEW_SW_PARAMETERS, SOFTCLIP)` (RTA:358; §3)
  - null cigar -> `failedCigars++`, skip
  - empty cigar -> throws `IllegalStateException`
  - has N op **or refLength < 30** (`MIN_HAPLOTYPE_REFERENCE_LENGTH`) -> skip
  - cigar ref length != ref haplotype's -> retry with INDEL. If that gives the right ref length, skip; otherwise throw `IllegalStateException` (this crashes the run; there is no fallback)
  - else `setCigar`, `setAlignmentStartHapwrtRef(refHap.alignmentStart)`, `setGenomeLocation(refHap.paddedSpan)`, add
- After each graph: tmpRef = non-ref Haplotype with ref bases. If present in the set, remove it. Add `refHaplotype` (so the ref goes to the END of the LinkedHashSet or keeps its earlier position) only `if (!returnHaplotypes.isEmpty())`. `resultSet.replaceAllHaplotypes(returnHaplotypes)` resets the set and re-adds in this order.
  - So if **no** haplotypes are produced (all graphs failed or no graphs), the result set holds only the ref haplotype, `isVariationPresent()` is false (`variationPresent && size>1`, ARS:~210), and the region is emitted as no-call.
- `Haplotype.setKmerSize` is debug only.

### 2.7 How the ref haplotype is added
`resultSet.add(refHaplotype)` at the start (RTA L~177). It is re-added in `findBestPaths`. See §2.6. In `AssemblyResultSet.updateReferenceHaplotype` a second ref throws.

### 2.8 Failure modes
- `catch (Exception e)` in `assembleReads` only writes the failure BAM if requested, then rethrows. Hard failures (SW inconsistency, "found two refSources", sanity check in `sanityCheckReferenceGraph`) kill the run.
- Soft failures: null graphs (cycle, non-unique ref kmers, low complexity), skipped haplotypes (`failedCigars`), empty result -> reference only.

## 3. Smith-Waterman

- Selection: `SmithWatermanAligner.Implementation.FASTEST_AVAILABLE` (default, AssemblyBasedCallerArgumentCollection.java:168-169; UTIL/smithwaterman/SmithWatermanAligner.java:44-53) tries `new SmithWatermanIntelAligner()` (GKL `IntelSmithWaterman.load(null)`). On `HardwareFeatureException` it logs "falling back to the Java implementation" and uses `SmithWatermanJavaAligner.getInstance()`. GKL 0.8.11 (build.gradle:75): VERIFY from the log line. If the native lib fails to load, `load()` returns false and the Java aligner is used. That is the only implementation a port needs, assuming it did not load.
- GKL's wrapper has the same exact-substring shortcut (`SWNativeAlignerWrapper:36-55`).
- `SmithWatermanJavaAligner.align` (UTIL/smithwaterman/SmithWatermanJavaAligner.java:~60-105):
  1. If the overhang is SOFTCLIP or IGNORE, first try `Utils.lastIndexOf(reference, alternate)` (UTIL/Utils.java:1124-1138; **last** exact occurrence, scanning from the right). On a hit return `nM` with offset = that index. INDEL and LEADING_INDEL never take the shortcut.
  2. Else a full `int[n][m]` DP.
- DP (`calculateMatrix`, L109-): exact-int arithmetic. Key points to copy:
  - `MATRIX_MIN_CUTOFF = -1e8`
  - `best_gap_v/h` initialised to `Integer.MIN_VALUE/2`
  - linear gap trick: `prev_gap = last + open`; `best_gap += extend`; if `prev_gap > best_gap` then reset `best=prev_gap`, `size=1`, else `size++`
  - priority is **diag if `diag >= down && diag >= right`**, else right (`right >= down`), else down
  - backtrack stores `0`, `-ki` (insertion) or `+kd` (deletion)
  - for INDEL and LEADING_INDEL the first row and column are initialised with `open + (k-1)*extend`
- Backtrace (`calculateCigar`, L261-):
  - INDEL starts at the corner.
  - Otherwise pick `p1` = argmax of the last column, scanning i=1..n with `>=` (so the LAST maximal row wins).
  - Unless LEADING_INDEL, then scan the bottom row j=1..: take it if `score > max` or (`score == max` && `|refLen-j| < |p1-p2|`).
  - Loop while `p1>0 && p2>0`; a segment is emitted when the state changes.
  - Final handling: SOFTCLIP appends an `S` of `p2` (and offset = p1). IGNORE folds p2 into the last element (offset = p1-p2). INDEL/LEADING_INDEL append a leading D (p1>0) else I (p2>0), offset 0.
- Parameter sets (`SmithWatermanAlignmentConstants.java`, AssemblyBasedCallerArgumentCollection:61-69):

| use | params (match, mismatch, open, extend) | overhang |
|---|---|---|
| dangling ends (`getDanglingEndSWParameters`) | STANDARD_NGS (25, -50, -110, -6) | LEADING_INDEL (ARTG:680, 711) |
| haplotype -> ref (`getHaplotypeToReferenceSWParameters`) | NEW_SW_PARAMETERS (200, -150, -260, -11) | SOFTCLIP first, INDEL on ref-length mismatch (RTA:358, 370); INDEL for uncollapse (LHCE:218, 338) |
| read -> haplotype (`getReadToHaplotypeSWParameters`) | ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS (10, -15, -30, -5) | SOFTCLIP (AlignmentUtils:67) |

- `CigarUtils.calculateCigar` (UTIL/read/CigarUtils.java:156-223):
  - Empty alt -> `nD`.
  - `Arrays.equals(ref, alt)` -> `nM` (no SW).
  - Else pad both with `"NNNNNNNNNN"` (10 N each side) and align.
  - `isSWFailure` (offset > 0 or any S op) -> return null.
  - `AlignmentUtils.trimCigarByBases` strips the padding and records leading and trailing deletions removed. Trailing deletions are re-added for left-alignment.
  - `leftAlignIndels(cigar, ref, alt, trimmedLeadingDeletions)` (AlignmentUtils.java:731-793, `normalizeAlleles` L818-849) left-aligns indels and parsimony-trims. The leading and trailing removed deletions are re-added.
  - Net effect: haplotype cigars are **left-aligned**, so events come out left-aligned.
- Dangling-end SW `ref` and `alt` byte arrays: `getBasesForPath` (ARTG:~735).
- Read-to-haplotype SW is used in `realignReadsToTheirBestHaplotype` (HCE:964; `AlignmentUtils.createReadAlignedToRef` L50-125; ties among best haplotypes use `HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY` = `(isRef?1:0) + (1 - numCigarElements)`, ABCU:65). That is after likelihoods, and it feeds annotations/genotyping.

## 4. Event extraction

- `AssemblyResultSet.getVariationEvents(0)` (ARS:~249-270) -> `regenerateVariationEvents` -> `EventMap.buildEventMapsForHaplotypes(haplotypes, fullReferenceWithPadding, paddedReferenceLoc, debug, maxMnpDistance=0)` -> `EventMap.fromHaplotype` (UTIL/haplotype/EventMap.java:~40-140). Events are collected into a `TreeSet<Event>` with `HAPLOTYPE_EVENT_COMPARATOR`: start, then ref length, then alt `Allele.compareTo` (ARS:47-50). Equal events from different haplotypes dedupe.
- Event extraction from the cigar:
  - `refPos = haplotype.alignmentStartHapwrtRef`; start is `refLoc.start + refPos`.
  - **I**: only if `refPos>0 && cigarIndex>0 && cigarIndex<last`. Alleles are ref pad base -> pad + inserted bases; both must be all regular bases (ACGT).
  - **D**: if `refPos>0`; pad base + deleted ref bases.
  - **M/EQ/X**: collect mismatch offsets (ref and alt both regular). With `maxMnpDistance=0` each SNP is its own event, because MNP merging requires `nextOffset - end <= 0`, which is never true for strictly increasing offsets.
  - `S` just advances alignmentPos. N, H, P throw.
  - `Event` constructor trims only a shared **right** suffix (`makeMinimalRepresentation`, Event.java:~35-60). It does not trim the left base.
- `EventMap extends TreeMap<Integer,Event>` keyed by start. `addEvent` merges a second event at the same start into a compound (`makeCompoundEvents`: SNP+ins, SNP+del, ins+del; any other combination throws `IllegalArgumentException`).
- `haplotype.isCollapsed()` -> events get attribute `XC=1`.
- Position of event maps in the pipeline:
  - The untrimmed assembly gets events for trimming (HCE:~795-810).
  - The trimmed set gets maps again inside the genotyping engine (`assignGenotypeLikelihoods`).
  - When `filterAlleles` is on, maps are rebuilt on the (uncollapsed) likelihood alleles right before filtering (HCE:932).
- "Merging" of events across haplotypes happens in `HaplotypeCallerGenotypingEngine` (out of my area); it is not in `EventMap`.
- **Haplotype trimming (`trimTo`, ARS:90-165)**: each haplotype is `Haplotype.trim(paddedSpan, ignoreRefState=true)` (Haplotype.java:~118-155; `AlignmentUtils.getBasesCoveringRefInterval` returns null if an edge falls inside a deletion; leading and trailing insertions are dropped).
  - Trimmed duplicates are merged (a reference original wins and marks the trimmed copy ref).
  - If the ref gets eliminated an exception is thrown.
  - **The final list is sorted by `Haplotype.SIZE_AND_BASE_ORDER`** (length, then base string; ARS:138). This is the haplotype order downstream.
  - The `HashMap<Haplotype,Haplotype>` iteration order is therefore irrelevant after the sort.
- **No pileup caller, no PDHMM**: `usePileupDetection=false` -> `goodAndBadPileupEvents` returns empty sets (`utils/pileup/PileupBasedAlleles.java:52-55`). `injectPileupEvents` / `removeHaplotypesWithBadAlleles` are no-ops on empty sets. `generatePDHaplotypes=false`. `addGivenAlleles` is a no-op (no `--alleles`).

### Allele filtering (flow-filter-alleles = true), when it happens
- After the read likelihood matrix is computed on the trimmed haplotypes and after `possiblyUncollapse...` (HCE:913), **before** read realignment (L964) and genotyping (L980). `HaplotypeCallerEngine.callRegion` L927-938.
- Flow: `EventMap.buildEventMapsForHaplotypes(readLikelihoods.alleles(), ...)`, then `AlleleFilteringHC.filterAlleles(readLikelihoods, paddedRefLoc.start, suspiciousLocations)`. It removes whole haplotypes (`readLikelihoods.removeAllelesToSubset`) and fills `suspiciousLocations`, which is passed to the genotyping engine.
- Algorithm (`HC/AlleleFiltering.java`, 578 lines):
  - `OccurrenceMatrix` (haplotype x event) -> non-co-occurring event pairs -> keep pairs with `|dist|<=20` that are `equalUpToHmerChange` after inserting each event into the ref haplotype (`BaseUtils.equalUpToHmerChange`, BaseUtils:393-), plus all pairs with `|dist|<=3`.
  - Connected components (jgrapht `ConnectivityInspector`) of these pairs = independent allele sets.
  - Per set, loop: compute for each active allele the marginalized allele likelihoods (`readLikelihoods.marginalize({alt -> haps with it, notAllele -> others})`), `getAlleleLikelihoodVsInverse` (HC/AlleleFilteringHC: PL via `IndependentSampleGenotypesModel` with ploidy model, `min(pl[1]-pl[0], pl[2]-pl[0])`, min over samples) and `getAlleleSOR` (`StrandOddsRatio.getContingencyTableWrtAll` + `calculateSOR`).
  - `identifyBadAlleles` (L~139-160): sort indices by RPL (int, stable); walk from the highest (least negative) RPL while `RPL > -qualThreshold (-30)` (add); then add (not yet included) alleles with `SOR > 3` in the same index order.
  - Remove the **first** candidate's haplotypes only if `(candidates>0 && activeAlleles>1)` or `(activeAlleles==1 && stringent(1, +inf) candidates>0)` or `filterLoneAlleles`. Repeat until none removed.
  - `suspiciousLocations.add(start)` for active alleles whenever there are any candidates.
- This allele-filtering step needs the full likelihood engine, so it belongs more to the likelihood/genotyping port; the haplotype and event logic above is what feeds it.

## 5. Floating-point / hash-order hazards in this area

1. **jgrapht 1.1.0 iteration order** (`BaseGraph extends DefaultDirectedGraph`; VERIFY): vertex set is a `LinkedHashMap`, edge set a `LinkedHashMap`, and per-vertex incoming/outgoing are insertion-ordered lists (`ArrayUnenforcedSet`). All of `vertexSet()`, `edgeSet()`, `outgoingEdgesOf`, `incomingEdgesOf` and `getSources()` are insertion-ordered. Re-adding a removed edge appends it. A port needs an insertion-ordered multi-index graph with the same removal semantics. `DefaultDirectedGraph` forbids parallel edges (`addEdge` returns false/null silently) but allows self-loops.
2. **Identity hashing**: `MultiDeBruijnVertex` and `SeqVertex` hash on `System.identityHashCode` (run-dependent). Any HashMap/HashSet keyed by them is order-unstable across JVM runs. Where used:
   - `AdaptiveChainPruner.likelyErrorChains` uses `ArrayListMultimap` (HashMap-backed) keyed by vertex, and iterates `vertexToSeedableChains.keySet()` to enqueue seeds. Insertion order into the PQ therefore varies, but the PQ has a total order except exact duplicates, so output is stable unless scores tie exactly and `variantCount` hits 100.
   - `toSequenceGraph` (vertexMap lookup only), cycle removal (membership only), `removeVertex*` (membership only).
   - Everything else that affects output uses LinkedHash* or lists.
3. **Heap ordering with ties**: `PriorityQueue` poll order for comparator-equal elements depends on the binary-heap sift sequence. Two chains with the same score, first-vertex sequence and bases are exact duplicates, so harmless. Two K-best paths with equal `score` and equal bases are the same haplotype.
4. **K-best score ties**: `Comparator.comparingDouble(score).reversed()` uses `Double.compare` on sums of `Math.log10(m)-Math.log10(total)`. Paths that are mathematically equal but accumulate in a different order can differ by 1 ulp and so order differently from the bases tiebreak. A port must (a) add terms in the same order as `Path` extension, (b) reproduce Java's `Math.log10` bit-for-bit (HotSpot: intrinsic or fdlibm-derived `SharedRuntime::dlog10`, not necessarily `libm`/Rust `f64::log10`; VERIFY on the actual JVM/arch).
5. **Adaptive pruning numerics**: `Math.round(-10*Math.log10(p))` quantization (`QualityUtils.errorProbToQual`, QualityUtils:224-228), `FastMath.exp`, `Gamma.digamma` (DigammaCache) and `CombinatoricsUtils.binomialCoefficientLog` from commons-math3, `Math.log`. Comparisons against 3.0 / 9.2103 are the only consumers, so 1-ulp differences matter only if a value lands within an ulp of a threshold. But the quantization `errorRate -> byte qual` can flip at rounding boundaries (`errorCount/totalBases` is an exact integer ratio; port with the same double ops).
6. **`HashSet<Haplotype>` / `HashMap<Haplotype,..>` iteration** in `AlleleFiltering` (L~66 `activeHaplotypes = new HashSet<>(readLikelihoods.alleles())`, `OccurrenceMatrix` over a `DefaultingMap`, `disabledHaplotypes`, `eventualAlleles`): Haplotype.hashCode = `Arrays.hashCode(bases)` (deterministic), but iteration order = Java HashMap bucket order (table size from `new HashSet<>(Collection)` = `max((int)(n/.75f)+1, 16)` rounded up to power of 2; spread `h ^ (h>>>16)`). It determines (a) event column order in the occurrence matrix, (b) order of `activeAlleles`, and therefore, via stable sort on integer RPLs, which allele is removed first among ties. `Event.hashCode` (HashCodeBuilder over start + htsjdk `Allele.hashCode`; VERIFY) similarly drives the `independentAlleles` order from `ConnectivityInspector.connectedSets()` (LinkedHashSet-based in jgrapht 1.1.0; VERIFY). A faithful port must emulate `java.util.HashMap` ordering for these keys, or establish that results are insensitive.
7. **Sorting stability/ties**:
   - Region read sort: `ReadCoordinateComparator` has a full lexicographic tie-break, stable sort.
   - `SIZE_AND_BASE_ORDER` total.
   - `HAPLOTYPE_EVENT_COMPARATOR`: `Allele.compareTo` (htsjdk, base-wise) total for distinct alleles.
   - `AlleleFiltering.getSortedIndexList`: `sorted(comparingInt)` is stable.
   - `identifyBadAlleles`: iterates from the end, so among equal RPLs the **later** index wins first.
8. **`Stream.max` ties** in `getHeaviestIncomingEdge/OutgoingEdge` (ARTG:739-): JDK `maxBy` should keep the first maximal element (VERIFY). `AdaptiveChainPruner.getMaxWeightChain` uses `Stream.max` with a 3-key comparator.
9. SW is pure `int`; no FP. `ChainPruner` multiplicity sums are `int`.
10. `HashMap<SeqGraph,AssemblyResult>` (RTA:~210), `Set<Haplotype>` in `trimDownHaplotypes`, `kmerToVertexMap` (LinkedHashMap): lookups only, plus `trimTo` sorts afterwards.

## 6. Classes reached and sizes (whole-file lines; "rel." = relevant portion)

Assembly:
- ReadThreadingAssembler 953 (rel. ~400)
- AbstractReadThreadingGraph 1152 (rel. ~900, dangling code ~400)
- ReadThreadingGraph 204
- MultiDeBruijnVertex 138
- MultiSampleEdge 101
- BaseGraph 787 (rel. ~500)
- BaseEdge 135
- BaseVertex 179
- SeqGraph 280
- SeqVertex 90
- ChainPruner 63
- AdaptiveChainPruner 160
- Path 231
- KBestHaplotype 46
- KBestHaplotypeFinder 119
- GraphBasedKBestHaplotypeFinder 91
- GraphUtils 74
- MergeDiamonds 69
- MergeTails 58
- SplitCommonSuffices 39
- MergeCommonSuffices 28
- SharedSequenceMerger 99
- SharedVertexSequenceSplitter 313
- CommonSuffixSplitter 183
- VertexBasedTransformer 63
- Kmer 191
- Subtotal ~5,900 lines (rel. ~4,200)

Haplotype/events/SW/CIGAR:
- SmithWatermanJavaAligner 396 (+ constants 69, interface 87)
- CigarUtils.calculateCigar (~70 of 489)
- AlignmentUtils: leftAlignIndels, normalizeAlleles, trimCigar*, createReadAlignedToRef, applyCigarToCigar (~400 of 1203)
- CigarBuilder 220
- Haplotype 346
- EventMap 287
- Event 139
- AssemblyResultSet 793 (rel. ~300)
- AssemblyResult 77
- AssemblyRegionTrimmer 268
- TandemRepeat/GATKVariantContextUtils.getNumTandemRepeatUnits (~80)
- Subtotal ~3,200

Region prep and flow:
- AssemblyBasedCallerUtils (finalizeRegion, assembleReads) (~250 of 1035)
- ReadClipper 575 + ClippingOp 224 (rel. ~350)
- ReadCoordinateComparator ~60
- AssemblyRegion trim (~80)
- LongHomopolymerHaplotypeCollapsingEngine 460
- Subtotal ~1,200

Math/numerics:
- Mutect2Engine.logLikelihoodRatio (~50)
- MathUtils/QualityUtils/NaturalLogUtils snippets (~80)
- commons-math FastMath.exp, Gamma.digamma, binomialCoefficientLog (external)

Allele filtering (if the port includes it):
- AlleleFiltering 578
- AlleleFilteringHC 75
- OccurrenceMatrix ~110
- InverseAllele 75
- StrandOddsRatio parts, IndependentSampleGenotypesModel (outside this area)
- Subtotal ~900

Estimate: roughly 9-10k Java lines read, ~6-7k lines of logic to port (more with the likelihood-dependent parts of allele filtering). Not reached with these args: JunctionTreeLinkedDeBruijnGraph (742), JunctionTreeKBestHaplotypeFinder (398), JTBestHaplotype (257), PartiallyDeterminedHaplotype*(839+208), NearbyKmerErrorCorrector, PileupReadErrorCorrector, PileupBasedAlleles, LowWeightChainPruner, RampedHaplotypeCaller*.

## 7. Surprises / things a faithful port could easily get wrong

- `KBestHaplotype.isReference` is always false (§2.6).
- `--do-not-recover-dangling-branches` is silently overridden (§2.4).
- The flow "collapse" engine does not act during assembly in this version, only post-likelihood (§1.5).
- ADVANCED lowers mbq to 0, so all non-N bases (any quality) are assembled and no tail clipping occurs.
- Soft clips are reverted to aligned bases (overrideSoftclipFragmentCheck), so reads start earlier and the sort key changes.
- `pruning-lod-threshold 3.0` is a natural-log value (default is `ln(10)`).
- Dangling-end SW uses a special parameter set with LEADING_INDEL.
- All kmer sizes (10 and 25) are always tried and their haplotypes unioned (not first success), and higher kmers are only a fallback when both are null.
- No-op for the usual case: haplotype ref cigar is `nM`, so Event indices rely on `alignmentStartHapwrtRef` relative to the **500-padded** ref (`fullReferenceWithPadding`, `paddedReferenceLoc`).
