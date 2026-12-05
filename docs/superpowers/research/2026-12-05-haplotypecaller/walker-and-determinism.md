# HaplotypeCaller 4.6.2.0 recon: input → AssemblyRegion, and cross-cutting determinism

Scope: `gatk HaplotypeCaller -R ref.fa -I in.cram -O out.vcf.gz --sample-ploidy N [-L ...] --flow-mode ADVANCED`,
one sample, VCF (not gVCF), macOS arm64.
All paths are relative to `reference/gatk/src/main/java/org/broadinstitute/hellbender/` unless prefixed `htsjdk:` (= `reference/htsjdk/src/main/java/`, tag 4.2.0, which is the htsjdk version GATK 4.6.2.0 pins: `gatk/build.gradle:62`) or `barclay:` (= `reference/barclay/src/main/java/`, 5.0.0, pinned at `build.gradle:64`).

---

## 0. Flow mode ADVANCED: what it sets, and where

`tools/walkers/haplotypecaller/HaplotypeCallerArgumentCollection.java`
* `--flow-mode` field: line 176 (`FlowMode flowMode = FlowMode.NONE`).
* Enum `FlowMode`: lines 338-376.
  * STANDARD (341-350): `mbq 0`, `flow-filter-alleles true`, `flow-filter-alleles-sor-threshold 3`,
    `flow-assembly-collapse-hmer-size -1` (`AssemblyBasedCallerUtils.DETERMINE_COLLAPSE_THRESHOLD`, `AssemblyBasedCallerUtils.java:57`, meaning "take the max `maxClass` over the read groups", `AssemblyBasedCallerUtils.java:418-428`),
    `override-fragment-softclip-check true`, `flow-likelihood-parallel-threads 2`, `flow-likelihood-optimized-comp true`,
    `likelihood-calculation-engine FlowBased`.
  * ADVANCED (352-360, parent STANDARD): `adaptive-pruning true`, `pruning-lod-threshold 3.0`,
    `enable-dynamic-read-disqualification-for-genotyping true`, `dynamic-read-disqualification-threshold 10`,
    `apply-frd true`, `minimum-mapping-quality 1`, `mapping-quality-threshold-for-genotyping 1`.
  * `getNameValuePairs()` (370-375) = own pairs followed by the parent's. The list you were given is correct.
* Applied in `tools/walkers/haplotypecaller/HaplotypeCaller.java:202-207` (`customCommandLineValidation`) through
  `cmdline/ModeArgumentUtils.java:54-67`. Any argument the user set explicitly is skipped (`hasBeenSet`, 69-78). Values are pushed through
  Barclay's `NamedArgumentDefinition.setArgumentValues` (80-94), so they land in the real fields.
  * `minimum-mapping-quality` belongs to the `MappingQualityReadFilter` instance that HC supplies as a tool default
    (`HaplotypeCallerEngine.java:465`, constructed with 20). The plugin descriptor reuses that same instance as the argument
    target (`cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.java:154-158`), so the mode sets that filter's
    `minMappingQualityScore` (`engine/filters/MappingQualityReadFilter.java:24-25`) to 1 before the filter is used.
    The read filter is built later, in `traverse()` (`engine/AssemblyRegionWalker.java:159`).
  * Timing quirk: `CommandLineProgram.parseArgs` saves `commandLine` at `cmdline/CommandLineProgram.java:245`, before
    `customCommandLineValidation()` runs at line 249. As a result the `##GATKCommandLine` header shows the pre-mode
    defaults (e.g. `--minimum-mapping-quality 20`, `--flow-filter-alleles false`, `--mbq 10`) and lists `--flow-mode ADVANCED` as explicitly set.
* Side effects of these values that matter in my area:
  * `mbq 0` → `isActive` drops only pileup elements with qual ≤ 0 (section 1.5). `minTailQuality = mbq-1 = -1`
    (`HaplotypeCallerEngine.java:295`, and `(byte)(mbq-1)` in `AssemblyBasedCallerUtils.java:338`), so low-quality tail clipping does nothing.
  * The `flow-assembly-collapse-hmer-size == -1` branch adds `##INFO=<ID=XC...>` (`HaplotypeCallerEngine.java:561-563`).
  * `flow-filter-alleles` adds `##INFO=<ID=SUSP_NOISY_ADJACENT_TP_VARIANT>` (565-567) and the `HaplotypeFilteringAnnotation` (`HaplotypeCaller.java:238-240`).
  * `FlowBased` likelihood engine → `isFlowBased=true` passed into `ReferenceConfidenceModel` (`HaplotypeCallerEngine.java:310-317`). This changes the `isActive` base-skip rule (1.5).

---

## 1. Walker framework: shards, intervals, activity profile, regions

### 1.1 Shards = one per contig (no read-shard size in 4.6.2.0)
* `engine/AssemblyRegionWalker.java:78-87` (`onStartup`): `intervals = userIntervals` if `-L` was given, otherwise
  `IntervalUtils.getAllIntervalsForReference(readsHeader.getSequenceDictionary())` (whole contigs from the **reads** (CRAM) dictionary).
* `makeReadShards` (99-108): `IntervalUtils.groupIntervalsByContig` → **one `MultiIntervalLocalReadShard` per contig**, containing every interval on
  that contig, with padding = `assemblyRegionPadding` (100). There is no `--read-shard-size` or shard padding in this walker anymore.
* `engine/MultiIntervalLocalReadShard.java:48-62`: `intervals` are sorted unpadded intervals. `paddedIntervals` are padded by 100, then merged and clipped to the contig
  (`IntervalUtils.getIntervalsWithFlanks`, `utils/IntervalUtils.java:1024`).
* `-L` processing (`engine/GATKTool.java:525-537`): intervals are parsed against `getBestAvailableSequenceDictionary()`, which is the reference `.dict`
  (`GATKTool.java:673-680`). Defaults are `UNION`, merging rule `ALL` (so abutting intervals are merged), padding 0
  (`cmdline/argumentcollections/IntervalArgumentCollection.java:75,82,97`). The list is sorted in dictionary order.
* Traversal order: shards in contig (dictionary) order (`AssemblyRegionWalker.java:165-174`). Inside a shard, regions come out in increasing position.
  Unmapped reads are never traversed.

### 1.2 Read stream of one shard (order of operations)
`MultiIntervalLocalReadShard.iterator()` (129-153), set up per shard in `AssemblyRegionWalker.traverse` (157-177):
1. `readsSource.setTraversalBounds(paddedIntervals)`. `ReadsPathDataSource` (`engine/ReadsPathDataSource.java:285-293, 341-365`) runs **one**
   `SamReaderQueryingIterator` over all padded intervals of the contig, which calls `reader.queryOverlapping(QueryInterval.optimizeIntervals(...))`
   (`utils/iterators/SamReaderQueryingIterator.java`). Each read is returned once, in coordinate order. "Overlap" is computed on the alignment span.
   Validation stringency is SILENT (`utils/read/ReadConstants.java:14`). The CRAM is decoded against `-R` (`GATKTool.java:470-473`).
2. **Pre-filter transformer** `IUPACReadTransformer(strict=true)` (`HaplotypeCaller.java:213`, `HaplotypeCallerEngine.java:481-483`,
   `transformers/IUPACReadTransformer.java`). It runs on **every** read, including ones that are filtered out later. It replaces IUPAC ambiguity codes
   (upper and lower case) with `N` in place, leaves `acgt` unchanged, and **throws** on any other byte such as `*` or `.`
   (`utils/BaseUtils.java:122-137`, maps 44-83). A read with SEQ `*` has empty bases and passes.
3. **Read filter**: `CountingReadFilter` built from tool defaults in the order listed (`GATKReadFilterPluginDescriptor.java:198-219`, `engine/filters/CountingReadFilter.java:51-62`).
   It is a short-circuit AND, so the order only changes the per-filter counts in the log summary. The HC defaults (`HaplotypeCallerEngine.java:463-476`) are:
   1. `MappingQualityReadFilter`: MQ ≥ 1 under ADVANCED (20 otherwise). No upper limit.
   2. `MappingQualityAvailable`: MQ != 255.
   3. `Mapped`: not unmapped.
   4. `NotSecondaryAlignment`. **Supplementary reads are NOT filtered.**
   5. `NotDuplicate`.
   6. `PassesVendorQualityCheck`.
   7. `NonZeroReferenceLengthAlignment`.
   8. `GoodCigar`.
   9. `WellformedReadFilter` (`engine/filters/WellformedReadFilter.java:61-71`): valid start; valid end; alignment agrees with header; has RG;
      `len(bases) == len(quals)`, so QUAL `*` is dropped; read length == CIGAR read length; SEQ stored (length > 0); no `N` CIGAR op.
   * There are **no flow-specific default filters**. `engine/filters/flow/*` (`ReadGroupHasFlowOrderReadFilter`, `WellformedFlowBasedReadFilter`,
     `FlowBasedTPAttribute*`, `HmerQualitySymetricReadFilter`) only run if requested with `--read-filter`.
4. **Post-filter transformer**: identity. The DRAGEN MapQ transformer is off (`HaplotypeCaller.java:222-224`).
5. **Downsampler** `PositionalDownsampler(maxReadsPerAlignmentStart=50)` (`AssemblyRegionWalker.java:143-145`). A new instance is made per shard (line 170).
   `nonRandomDownsamplingMode()` is false for HC (258-260). Only `RampedHaplotypeCaller` overrides it. See section 2.
6. Then `ReadCachingIterator` → `LocusIteratorByState` (LIBS) (`engine/AssemblyRegionIterator.java:88,95`).

### 1.3 Locus iteration
* `AssemblyRegionIterator.java:95-97`: `LocusIteratorByState(readCachingIterator, DownsamplingMethod.NONE, samples, header, includeReadsWithDeletionAtLoci=true)`
  is wrapped in `IntervalAlignmentContextIterator` (`utils/locusiterator/IntervalAlignmentContextIterator.java`). That wrapper yields **every locus of the unpadded
  intervals**, using an empty pileup where there is no coverage. So whole-genome runs evaluate `isActive` at every reference base.
* LIBS pileup (`utils/locusiterator/LocusIteratorByState.java:285-326`):
  * Includes deletions. N cigar elements are skipped, which is moot because N reads are filtered.
  * Drops a base if `ReadUtils.isBaseInsideAdaptor` (337-339). That only applies to reads with a well-defined fragment size (paired). Ultima single-end reads are unaffected.
  * Soft-clipped bases never appear in the pileup.
  * Element order follows read arrival order, which is the downsampler output order (`ReadStateManager.java:124-158`).

### 1.4 Activity profile → regions
* Parameters are HC defaults, never overridden (`engine/spark/AssemblyRegionArgumentCollection.java:22-27,70-128`):
  min region 50, max 300, padding 100, `active-probability-threshold` 0.002, `max-prob-propagation-distance` 50, `max-reads-per-alignment-start` 50,
  `padding-around-indels` 75, `padding-around-snps` 20, `padding-around-strs` 75, `enable-legacy-assembly-region-trimming` false.
* `BandPassActivityProfile(50, 0.002, MAX_FILTER_SIZE=50, sigma=17.0, adaptive=true)` (`AssemblyRegionIterator.java:90`;
  `utils/activityprofile/BandPassActivityProfile.java:19-21,30-55`).
  * Kernel: `normalDistribution(50, 17, i)` for i in 0..100, normalised to sum 1 (69-76).
  * `determineFilterSize` (57-67) keeps every tap ≥ 1e-5. The tail at ±50 is about 3.1e-4, so **filterSize = 50 (101 taps)**.
  * `getMaxProbPropagationDistance()` = 50 + 50 = **100** (86-89).
* `processState` (`BandPassActivityProfile.java:127-146`):
  * A state with prob > 0 is spread into 101 states `prob*kernel[i]`, at `getLocForOffset(justAddedState.getLoc(), i)`. Offsets outside [1, contigLen] are dropped.
  * A state with prob 0 is passed through unchanged.
  * **Quirk:** when the parent `ActivityProfile.processState` expands a `HIGH_QUALITY_SOFT_CLIPS` state into `2*n+1` copies
    (`ActivityProfile.java:222-239`, n = `min((int)avgHQSoftClips, 100)`, using the overridden propagation distance), the band-pass recentres **every** copy
    on `justAddedState.getLoc()`. The real effect is that the kernel at that locus is multiplied by the number of in-contig copies. It is not spread ±n.
* `ActivityProfile.add` / `incorporateSingleState` (158-203): contributions to positions before the current profile start are dropped. Overlapping contributions are
  **summed in arrival order** (FP order matters).
* `popReadyAssemblyRegions` / `popNextReadyAssemblyRegion` / `findEndOfRegion` / `findBestCutSite` / `findFirstActivityBoundary` / `isMinimum`
  (269-467):
  * No region is emitted until `stateList.size() >= maxRegionSize + propagation = 300 + 100 = 400`, unless `forceConversion`.
  * Region type = `first.prob > 0.002`. It extends to the first state whose activity flips, capped at 300.
  * An active region that hits 300 is cut at the lowest strict local minimum (`p[i] <= p[i+1] && p[i] < p[i-1]`), scanning from index 299 down to `minRegionSize-1 = 49`.
    If there is no minimum, it is cut at 300.
  * `forceConversion` (310-311) first discards the states beyond `regionStopLoc` (the forward kernel tail), then emits regions with no lookahead requirement.
* Driver: `AssemblyRegionIterator.loadNextAssemblyRegion` (119-190).
  * For each locus, `forceConversion = (locus != profile.end+1)`. That is true only at a gap between `-L` intervals; a new contig starts a new iterator.
  * Pop regions, then `isActive` → `activityProfile.add`.
  * A pending region becomes "ready" only once the locus is **after its padded span** (152-156).
  * At end of shard: drain LIBS (166-168) and pop once more with `forceConversion=true` (170-173).
* Region reads (`fillNextAssemblyRegionWithReads`, 192-225): the previous region's reads that overlap the new padded span, followed by cache reads in coordinate order
  until one starts after the padded end. Reads that end before the padded start are discarded.
  This is equivalent to "all post-filter, post-downsample reads overlapping `[start-100, end+100]` (clipped to contig)", kept in arrival order.
  Ties are not re-sorted. `AssemblyRegion.add` only checks start ordering (`engine/AssemblyRegion.java:287-308`).
* `AssemblyRegion` is constructed with padding 100 → `paddedSpan = span.expandWithinContig(100)`.
* `apply(region, ReferenceContext(paddedSpan), FeatureContext(paddedSpan))` (`AssemblyRegionWalker.java:187-207`).
  Inactive regions return `NO_CALLS` in VCF mode (`HaplotypeCallerEngine.java:754-757,1078-1103`).

### 1.5 `isActive` (`tools/walkers/haplotypecaller/HaplotypeCallerEngine.java:661-725`)
* Empty pileup → 0.0 (669-672). Force-call alleles are not used.
* Single sample → `splitContextBySampleName(sample0)` (678-683).
* Ploidy for activity = `max(2, --sample-ploidy)` (`initializeActiveRegionEvaluationGenotyperEngine`, 435-458).
  Calling confidence = `min(4.0, stand-call-conf)`.
* Per-sample likelihoods come from `ReferenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny(ploidy, pileup, refBase, mbq, hqSoftClipsAvg, readsWereRealigned=false)`
  (`tools/walkers/haplotypecaller/ReferenceConfidenceModel.java:399-435,473-505`):
  * Deletion qual = `refModelDeletionQuality` = 30 (`ReferenceConfidenceModel.java:81`). The flow hmer rule (457-465) is **not** used in `isActive` because `notInIsActive=false`.
  * Skip rule: `qual <= mbq && (flowBasedModel || !isDeletion)`. With flow mode and mbq 0, any element with qual 0 is skipped, and deletions (qual 30) are kept.
  * Alt test before assembly (`isAltBeforeAssembly`, 507-510): base != ref, deletion, before or after a deletion, before or after an insertion, or next to a soft clip.
  * Likelihoods are summed per element: `qualToProbLog10`, `qualToErrorProbLog10 + log10(1/3)`, and the het terms use `MathUtils.approximateLog10SumLog10`
    (a table-driven approximation; it must be bit-exact). At the end, `readCount*log10(ploidy)` is subtracted. This is an FP sum in pileup order.
  * HQ soft clips: for alt elements next to a soft clip, `RunningAverage.add(countHighQualitySoftClips(read, 28))`. This counts **all** soft-clipped bases with qual > 28
    anywhere in the read (`utils/read/AlignmentUtils.java:486-513`). It is a Welford incremental mean (`utils/MathUtils.java:257-277`).
* **PL quantisation:** the doubles go through `GenotypeBuilder.PL(double[])` → `GenotypeLikelihoods.fromLog10Likelihoods(..).getAsPLs()`,
  which takes `round(-10*(gl-max))`. They are read back with `getLikelihoods().getAsVector()` = PL/-10 (`HaplotypeCallerEngine.java:699,707`;
  `htsjdk:htsjdk/variant/variantcontext/GenotypeBuilder.java:327-330`, `GenotypeLikelihoods.java:298-307`, `Genotype.java:316-318`).
  The activity probability is computed from these **integer PLs**.
* Probability: `AlleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(gls, returnZeroIfRefIsMax=true)`
  (`tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java:272-286`). It returns 0 if argmax is ref. Otherwise it uses
  `binomialCoefficientLog`, `Gamma.logGamma` (Apache Commons Math3) and the pseudocounts from `makeCalculator` (46-51)
  (heterozygosity 0.001, sd 0.01, so refPseudocount = 10, snpPseudocount = 0.01).
* State type: `HIGH_QUALITY_SOFT_CLIPS` if mean > 6.0, with value = mean (`HaplotypeCallerEngine.java:719`).
* The likelihood model used for activity is the plain Illumina-style ref-vs-any model. It is **not** the flow likelihood engine. Flow mode changes only the skip rule above.

### 1.6 Do region boundaries depend on shard boundaries?
* Shards are contigs, so contig ends are the only "shard" boundaries.
* Region boundaries do depend on `-L` interval structure:
  * Each interval gap forces conversion.
  * Loci outside intervals contribute no activity.
  * The query range (interval ±100) also changes which reads are seen, and so which groups the downsampler draws for.
  * As a result, **a `-L` run is not a sub-slice of the whole-genome run.**
* A parallel Rust design can still split a contig, as long as the split is made where it cannot change the result:
  * Region starts after an inactive stretch do not depend on phase: an inactive region always ends at the first active position.
  * The cut chain inside an active run depends only on where that run starts.
  * Inactive regions produce nothing in VCF mode.
  * So you may split at any locus p that lies in an inactive run longer than the smoothing reach on both sides. Each worker must evaluate raw `isActive` for ±(100 + 50) loci
    beyond its range, to rebuild the band-pass sums and HQ-soft-clip expansions exactly.
  * Each worker also needs every read overlapping `[regionStart-100, regionEnd+100]`.
  * The only part that cannot be split this way is the downsampler RNG (section 2).

---

## 2. Downsampler and all randomness

* `utils/downsampling/PositionalDownsampler.java`:
  * Groups reads by `(assignedRefIndex, assignedStart)` (`ReadCoordinateComparator.compareCoordinates`, `utils/read/ReadCoordinateComparator.java:64-81`).
    That is the alignment start, **after** filters and transformers.
  * A group is finalised when a read with a different start arrives (`handlePositionalChange`).
* `utils/downsampling/ReservoirDownsampler.java:105-130`: the first 50 reads fill slots 0..49. For read number t > 50,
  `slot = Utils.getRandomGenerator().nextInt(t)`, and the read **replaces** that slot if slot < 50.
  * Output order is **slot order**, not arrival order. That order feeds the LIBS pileup order and the AssemblyRegion read order (and so FP sums and graph build order).
  * One `nextInt` is drawn per read beyond 50 at a start. `java.util.Random.nextInt(bound)` uses 1 LCG step when bound is a power of two; otherwise it can reject and retry
    (`u - u%bound + (bound-1) < 0`).
* RNG: `utils/Utils.java:52-61`: `static final Random randomGenerator = new Random(47382911L)`, a single JVM-wide instance created once at class load.
  * `resetRandomGenerator()` is called only by `FilterMutectCalls` (`tools/walkers/mutect/filtering/FilterMutectCalls.java:115`). **Nothing resets it in HC.**
  * It is not reset per shard or per contig, so the draw order is strictly sequential across the whole run.
* Other users of that same RNG reachable in this run:
  * **`QualByDepth.fixTooHighQD`** (`tools/walkers/annotator/QualByDepth.java:99-110`): when QD ≥ 35 it returns `30 + nextGaussian()*3`.
    QD is in `StandardAnnotation`, so it runs on every emitted call through `VariantAnnotatorEngine.annotateContext`.
    `annotateContext` is called exactly once per emitted call (`HaplotypeCallerGenotypingEngine.java:263-280,532-539`).
    `nextGaussian` uses `StrictMath.log/sqrt`, takes 4·k LCG steps in a rejection loop, and **caches the second Gaussian** (`haveNextNextGaussian`), so every other call takes 0 steps.
  * `AS_QualByDepth` also calls it, but AS annotations are not active in VCF mode (and would throw, `HaplotypeCallerEngine.java:320-322`).
  * Not reached with defaults:
    * Contamination downsampling (`AlleleBiasedDownsamplingUtils` via `MathUtils.sampleIndicesWithoutReplacement` → `Utils.getRandomDataGenerator()`, a Well19937c),
      only when `-contamination > 0` (`HaplotypeCallerGenotypingEngine.java:201-209`, `StandardCallerArgumentCollection.java:50-51,67-69`).
    * `LevelingDownsampler` and `FractionalDownsampler`: not in this path.
    * `BaseUtils.fillWithRandomBases`: test utility.
  * No other `new Random` / `Math.random` / `ThreadLocalRandom` exists in the haplotypecaller, genotyper, annotator, pileup, locusiterator, downsampling or flow-read code.
* **Draw interleaving (shared state across the run):**
  * Downsampler draws happen when reads are *pulled*. QD draws happen during `apply(region i)`.
  * `AssemblyRegionWalker.processReadShard` calls `iter.next()` (which loads region i+1) **before** `apply(region i)` (`AssemblyRegionWalker.java:191-202`, `AssemblyRegionIterator.java:107-117`).
  * So when region i's QD draws run, the downsampler has drawn for every group the read pipeline pulled while advancing loci to
    `max(paddedEnd(i+1)+1, locus at which region i+1 was popped)`, plus the read-pull lookahead.
  * The lookahead chain is:
    1. `IntervalAlignmentContextIterator` holds 1 alignment context ahead.
    2. LIBS loads the next context lazily in `hasNext`.
    3. `ReadStateManager` pulls the reads that start at the current position through an eager htsjdk `PeekableIterator` (one read ahead).
    4. `PushToPullIterator` is eager one element ahead (`utils/iterators/PushToPullIterator.java`). It fills a whole start-group (and submits the first read of the following group) as soon as the previous group's cache is exhausted.
  * Net effect: the draws for start-group G fire about when LIBS takes the last reads of the previous non-empty start group.
* **Consequence for parallelism:** QD jitter in region i changes the RNG state that later downsampling groups see. Those groups decide which reads exist in later regions.
  This is a true sequential dependency, but it only bites where both of these occur: (a) a start position with more than 50 surviving reads, and (b) an earlier QD ≥ 35 call.
  The RNG state is fully described by (number of LCG steps consumed, haveNextNextGaussian flag, cached value), so it can be replayed cheaply. Suggested approach:
  1. A cheap sequential pre-pass finds the downsampling groups (count > 50) and the "pull watermark" for each region.
  2. Regions are called in parallel.
  3. A sequential stitcher replays the RNG in exact order: downsampling draws interleaved with QD draws at each region's apply point. It fills in the QD jitter, which affects only the QD string and nothing downstream.
  4. Optimistic speculation: a region that contains a downsampled group is redone when the RNG state it assumed differs from the replayed one.
     If no group in the run exceeds 50 reads, the downsampler never touches the RNG and only QD jitter needs ordering.

---

## 3. State carried between assembly regions / order dependence

* **Walker / iterator:** the activity profile and pending regions (sections 1.4, 1.6), plus the shared read objects between consecutive regions (`previousRegionReads`).
  Reads are not mutated by calling:
  * `AssemblyBasedCallerUtils.finalizeRegion` (`AssemblyBasedCallerUtils.java:121-193`) builds clipped copies. It makes an explicit `copy()` when nothing was clipped (186-190).
    After that, region reads are new objects, so `cleanOverlappingReadPairs` and realignment do not reach the LIBS or next-region copies.
  * `IUPACReadTransformer` mutates in place, but it runs before filtering, once per read.
* **HaplotypeCallerEngine fields** (`HaplotypeCallerEngine.java:82-159`) are all configuration, or debug-only accumulators:
  * Configuration: engines, aligner, `ReferenceConfidenceModel`, `trimmer`, `CachingIndexedFastaSequenceFile` cache.
  * Debug-only: `assembledEventMapVariants` queue (only with `--debug-assembly-variants-out`), `assemblyDebugOutStream`, BAM-out writer, allele-likelihood writer.
  * `callRegion` (734-1036) creates per-region objects (`AlleleFilteringHC`, haplotype collapsing engine, trimmer result).
* **HaplotypeCallerGenotypingEngine / GenotypingEngine / VariantAnnotatorEngine:** only final configuration fields
  (`HaplotypeCallerGenotypingEngine.java:48-62`, `GenotypingEngine.java:33-54`, `VariantAnnotatorEngine.java:38-49`). There is no "already called" set, no upstream-deletion memory, and no cross-region de-dup.
* **ReadThreadingAssembler:** histograms and debug paths only (`readthreading/ReadThreadingAssembler.java:48-82`). The static `counter`
  (`AbstractReadThreadingGraph.java:47`) is used only for naming debug `.dot` files.
* **FlowBasedAlignmentLikelihoodEngine:** a `ForkJoinPool(2)` computes each (haplotype, read) cell independently (`FlowBasedAlignmentLikelihoodEngine.java:68-70,197-217`). This is deterministic.
* **VCF output order and overlaps:**
  * Calls are restricted to event starts inside the trimmed `variantSpan`, which is intersected with the region's own active span (`AssemblyRegionTrimmer.java:173-205`;
    `HaplotypeCallerGenotypingEngine.java:148,166-168`). Active spans are disjoint and increasing, so records come out sorted, and two regions can never emit the same start.
  * Spanning deletions (`*`) are resolved inside each region from that region's own haplotypes. An upstream deletion called by region i is not remembered by region i+1.
  * The writer only appends; there is no sorting writer (`HaplotypeCaller.java:283-285`).
  * So a parallel design can process regions independently and concatenate their outputs in region order, provided it handles **the RNG** (section 2) and **identical region boundaries and read sets** (section 1.6).
* Things to flag to the other recon areas:
  * `SeqVertex.hashCode()` = `System.identityHashCode` (`graphs/SeqVertex.java:62-64`), and `MultiDeBruijnVertex` too when `!mergeIdenticalNodes` (`readthreading/MultiDeBruijnVertex.java:36`).
    Any HashSet/HashMap iteration over these that affects output would make GATK itself non-reproducible.
  * Elsewhere, hashes are content-based: `Haplotype` = `Arrays.hashCode(bases)`, `Event` = HashCodeBuilder, `SAMRecord.hashCode` is content-based.
    Java HashMap/HashSet iteration order over those is deterministic but must be emulated wherever it affects output.

---

## 4. Header and non-deterministic output

* Writer: `HaplotypeCallerEngine.makeVCFWriter` (492-518) → `GATKVariantContextUtils.createVCFWriter` (`utils/variant/GATKVariantContextUtils.java:95-129`).
  * The builder starts with `clearOptions()`, then adds `INDEX_ON_THE_FLY`, because `--create-output-variant-index` defaults to true (`GATKTool.java:94`). MD5 is off (99) and sites-only is off (131).
  * A `.vcf.gz` output is BGZF with a `.tbi` created on the fly.
* Header (`HaplotypeCallerEngine.makeVCFHeader`, 526-585):
  * Tool lines `##source=HaplotypeCaller` and `##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="...",Version="4.6.2.0",Date="...">`
    (`GATKTool.java:978-986`, `GATKVariantContextUtils.java:70-82`). The field order ID, CommandLine, Version, Date comes from Java HashMap iteration.
  * INFO/FORMAT lines from the annotation engine, then `MLEAC`, `MLEAF`; FORMAT `GT`, `GQ`, `DP`, `PL`; FILTER `LowQual`; INFO `XC` (flow collapse); INFO `SUSP_NOISY_ADJACENT_TP_VARIANT`.
  * No PGT/PID/PS lines: phasing is forced off in VCF mode, and also when ploidy != 2 (377-397). No GP/PRI lines (`USE_PLS_TO_ASSIGN` is the default, `GenotypeCalculationArgumentCollection.java:195`).
  * `##contig` lines come from the **reads** dictionary, with ID and length, plus assembly if `@SQ AS` is present (`htsjdk:htsjdk/variant/vcf/VCFHeader.java:285-299`, `VCFContigHeaderLine.java:69-70`).
  * The sample column is the read-group SM.
* Line ordering: `VCFWriter.writeHeader` uses `getMetaDataInSortedOrder()`. That is `##fileformat=VCFv4.2` first, then a TreeSet ordered by `toString()` (`htsjdk:.../VCFHeader.java:465-480`, `VCFHeaderLine.java:131-133`),
  with contig lines compared by index among themselves (`VCFContigHeaderLine.java:125-131`). The result: FILTER, FORMAT, GATKCommandLine, INFO, contig (in dictionary order), source.
  INFO keys within a record are sorted (`VCFEncoder.java:145`, TreeMap).
* **Non-deterministic or environment-dependent output:**
  1. `Date` uses `ZonedDateTime.now()` with `FormatStyle.LONG` in the JVM default zone and locale (`utils/Utils.java:47,1260-1262`).
  2. `CommandLine` is Barclay's `getCommandLine()` (`barclay:org/broadinstitute/barclay/argparser/CommandLineArgumentParser.java:220-247`): the tool simple name, then explicitly set args, then **every** arg with a non-null default, in registration order.
     It holds the literal paths as given and the pre-mode defaults (section 0). Reproducing it exactly requires mirroring GATK's whole argument registry, so a comparison harness should mask this line.
  3. The QD jitter for QD ≥ 35 is deterministic only if the RNG draw sequence is reproduced exactly (section 2).
  4. BGZF bytes depend on the deflater. On macOS arm64 GKL does not load: `IntelDeflaterFactory` falls back to the JDK `Deflater` (level 5 by htsjdk default)
     (`cmdline/CommandLineProgram.java:187-191,442-445`). This changes compressed bytes, not records.
* **GKL on macOS arm64 (Java fallbacks):**
  * Deflater and inflater → JDK.
  * Smith-Waterman `FASTEST_AVAILABLE` → `SmithWatermanJavaAligner`, because `SmithWatermanIntelAligner` throws `HardwareFeatureException` when the GKL load fails
    (`utils/smithwaterman/SmithWatermanAligner.java:44-53`, `SmithWatermanIntelAligner.java:30-35`).
  * PairHMM is **not instantiated**: the `FlowBased` engine replaces it (`AssemblyBasedCallerUtils.java:258-283`), and PDHMM is off (`HaplotypeCallerEngine.java:353-359`).
  * The Java aligner is what this run actually uses, so it is the oracle.
* Reference bases: both readers (the walker's `ReferenceFileSource` and the engine's `CachingIndexedFastaSequenceFile`) uppercase and turn IUPAC codes into N,
  and **throw** on non-IUPAC bytes. Quirk: the first byte is not converted when `start < 1` (direct fetch) or `cache.start == 0` (cached fetch) (`utils/fasta/CachingIndexedFastaSequenceFile.java:324-325,343-344`). In practice this only affects a contig's first base.

---

## 5. Classes reached in this area (line counts)

| lines | file |
|---|---|
| 298 | tools/walkers/haplotypecaller/HaplotypeCaller.java |
| 377 | tools/walkers/haplotypecaller/HaplotypeCallerArgumentCollection.java |
| 1173 | tools/walkers/haplotypecaller/HaplotypeCallerEngine.java (isActive 661-725, callRegion 734-1036) |
| 850 | tools/walkers/haplotypecaller/ReferenceConfidenceModel.java (isActive part: 399-510) |
| 50 | tools/walkers/haplotypecaller/RefVsAnyResult.java |
| 103 | tools/walkers/genotyper/MinimalGenotypingEngine.java |
| 486 | tools/walkers/genotyper/GenotypingEngine.java (482-485 used) |
| 313 | tools/walkers/genotyper/afcalc/AlleleFrequencyCalculator.java (46-51, 272-286) |
| 150 | tools/walkers/annotator/QualByDepth.java (RNG) |
| 261 | engine/AssemblyRegionWalker.java |
| 267 | engine/AssemblyRegionIterator.java |
| 402 | engine/AssemblyRegion.java |
| 22 | engine/AssemblyRegionEvaluator.java |
| 187 | engine/spark/AssemblyRegionArgumentCollection.java |
| 155 | engine/MultiIntervalLocalReadShard.java |
| 468 | utils/activityprofile/ActivityProfile.java |
| 147 | utils/activityprofile/BandPassActivityProfile.java |
| 133 | utils/activityprofile/ActivityProfileState.java |
| 1141 | engine/GATKTool.java (startup, filters, header lines) |
| 547 | cmdline/CommandLineProgram.java |
| 110 | cmdline/ModeArgumentUtils.java |
| 449 | cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.java |
| 261 | cmdline/argumentcollections/IntervalArgumentCollection.java |
| 542 | engine/ReadsPathDataSource.java |
| 171 | utils/iterators/SamReaderQueryingIterator.java |
| 49 / 65 | utils/iterators/ReadTransformingIterator.java / ReadFilteringIterator.java |
| 42 | transformers/IUPACReadTransformer.java |
| 340 | engine/filters/ReadFilterLibrary.java |
| 79 / 47 / 35 | engine/filters/WellformedReadFilter.java / MappingQualityReadFilter.java / AlignmentAgreesWithHeaderReadFilter.java |
| 290 / 170 | engine/filters/CountingReadFilter.java / ReadFilter.java |
| 168 / 220 / 134 / 29 / 22 | utils/downsampling/PositionalDownsampler / ReservoirDownsampler / Downsampler / ReadsDownsampler / ReadsDownsamplingIterator |
| 93 / 60 / 74 | utils/iterators/PushToPullIterator / ReadCachingIterator / IntervalLocusIterator |
| 341 / 191 / 209 / 315 / 141 / 118 | utils/locusiterator/LocusIteratorByState / ReadStateManager / PerSampleReadStateManager / AlignmentStateMachine / SamplePartitioner / IntervalAlignmentContextIterator |
| 141 / 533 / 523 | engine/AlignmentContext / utils/pileup/ReadPileup / PileupElement |
| 433 / 107 / 99 / 378 | engine/ReferenceContext / ReferenceDataSource / ReferenceFileSource / utils/fasta/CachingIndexedFastaSequenceFile |
| 331 | engine/FeatureContext.java (empty: no feature inputs) |
| 1499 / 429 / 1121 / 419 | utils/Utils (RNG) / BaseUtils / MathUtils / QualityUtils (partial use) |
| 1631 / 1200 / 82 | utils/IntervalUtils / read/ReadUtils / read/ReadCoordinateComparator (partial) |
| 2281 | utils/variant/GATKVariantContextUtils.java (writer, header lines: partial) |
| 87 / 55 / 396 | utils/smithwaterman/SmithWatermanAligner / IntelAligner (fails) / JavaAligner |

Also used: htsjdk `VariantContextWriterBuilder`, `VCFWriter`, `VCFEncoder`, `VCFHeader`, `GenotypeLikelihoods`, `GenotypeBuilder`, the CRAM reader and `PeekableIterator`;
Barclay `CommandLineArgumentParser`; Apache Commons Math3 `Gamma`, `CombinatoricsUtils`.
In total, roughly 6-7k lines of GATK code are meaningfully exercised in this area. Many of the larger utility files are used only in small parts.
