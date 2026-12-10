# GenotypeGVCFs 4.6.2.0 recon: one single-sample HaplotypeCaller GVCF, as wgsextract-cli runs it

Scope: `gatk GenotypeGVCFs -R ref.fa -V raw.g.vcf.gz -O out.vcf.gz --tmp-dir tmp`, everything else at its default.
The input is one single-sample GVCF written by GATK HaplotypeCaller `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60` (ploidy 1 or 2, normal non-flow mode, default annotations).
This is a recon for the rgatk design. It gives leads, not truth: every claim below should be confirmed against a GATK oracle (jsh fixture or a real run) before it becomes a test expectation.
It expands `docs/superpowers/research/2026-12-10-haplotypecaller-gvcf/gvcf-mode.md` §5 and answers that section's "to verify" list.

Path abbreviations:
- `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/` (tag 4.6.2.0)
- `HJ/` = `reference/htsjdk/src/main/java/htsjdk/` (4.2.0)
- `B/` = `reference/barclay/src/main/java/org/broadinstitute/barclay/` (5.0.0)
- `R/` = `crates/rgatk-hc/src/`, `C/` = `crates/rgatk/src/`, `J/` = `crates/rgatk-java/src/` (main at 500b46d)

No OpenJDK or jgrapht source was read. JDK behaviour is stated at spec level and marked "to verify"; rgatk's Java-exact ports in `J/` already cover `Random`, `String.format` and `Double.toString`.

**Corrections to `gvcf-mode.md` §5:**
- "Each record is processed independently. There is no cross-record merging." Not quite. No records are *merged*, but the genotyping engine keeps an **upstream-deletion queue across records**, and it decides whether a `*` allele survives (§6).
- The htsjdk encoder is `HJ/variant/vcf/VCFEncoder.java`, not `HJ/variant/variantcontext/writer/VCFEncoder.java` (also cited that way in `gvcf-mode.md` §4).

---

## 0. The command

wgsextract-cli runs GenotypeGVCFs once per ploidy partition, right after HaplotypeCaller (`gvcf-mode.md` §0.2, wgsextract-cli commit e5748a3, `callers.py:551-566`):

```
gatk GenotypeGVCFs -R <ref> -V <work>/raw.g.vcf.gz -O <staged gatk.vcf.gz> --tmp-dir <tmp>
```

No `-L`, no `--sample-ploidy`, no `-all-sites`, no `-stand-call-conf`, no annotation arguments. The input always has a `.tbi` (HaplotypeCaller writes it).

---

## 1. Command-line arguments

`GenotypeGVCFs extends VariantLocusWalker` (`H/tools/walkers/GenotypeGVCFs.java:112`), not `MultiVariantWalker`. `-V` is a single `String` (`H/engine/VariantLocusWalker.java:35-36`); a second `-V` is a Barclay error (`B/argparser/NamedArgumentDefinition.java:351-354`).
"Out" below means the argument changes the VCF records or header; "–" means no effect in this scope.

**The tool's own** (`GenotypeGVCFs.java:122-196`):

| arg | default | in scope |
|---|---|---|
| `-O/--output` | required | output type by name (§10) |
| `-all-sites/--include-non-variant-sites` | false | out if set: by-locus traversal, `EMIT_ALL_ACTIVE_SITES`, RGQ records (`:284-286, 323`; `GenotypeGVCFsEngine.java:112-121, 373-383`) |
| `--merge-input-intervals` | false | – without `-L` (`:217-224`) |
| `--input-is-somatic`, `-emit-lod`, `--allele-fraction-error` | false, 3.5, 1e-3 | somatic path only (`GenotypeGVCFsEngine.java:137`) |
| `-keep-combined/--keep-combined-raw-annotations` | false | out if set (raw and AS_QUAL header lines, `setupVCFWriter` 409-412); mutex with `--keep-specific-combined-raw-annotation` (`:163-165`) |
| `--only-output-calls-starting-in-intervals` | false | deprecated; mutex with `--variant-output-filtering` (`:176-182`); sets STARTS_IN in `onTraversalStart` (`:266-269`), which needs `-L` (§13 Q10) |
| `--force-output-intervals` | [] | out if set; incompatible with `-all-sites` (`:184-186, 271-277`) |
| `-D/--dbsnp` | null | out if set: ID column and the `DB` header line (`setupVCFWriter` 413-415) |

**GenotypeCalculationArgumentCollection** (`H/tools/walkers/genotyper/GenotypeCalculationArgumentCollection.java`):

| arg | default | in scope |
|---|---|---|
| `-stand-call-conf` | 30.0 (`:28, 131-132`) | out: the emit and call threshold (§5.4) |
| `--max-alternate-alleles` | 6 (`:29, 147-148`) | out only with > 6 alts after NON_REF removal (`GenotypingEngine.java:135-143`); HaplotypeCaller caps alts, so probably dead (§13 Q11) |
| `--max-genotype-count` | 1024 (`:30, 168-169`) | –: read only by HaplotypeCaller's engine and GenomicsDB |
| `-ploidy/--sample-ploidy` | 2 (`:175-176`) | – in practice: every step uses the genotype's own ploidy (§5.1) |
| `-gam/--genotype-assignment-method` | USE_PLS_TO_ASSIGN | **– always**: `createMinimalArgs` overrides it with `PREFER_PLS` (`GenotypeGVCFsEngine.java:375-377`) |
| `--heterozygosity` / `--indel-heterozygosity` / `--heterozygosity-stdev` | 0.001 / 1.25e-4 / 0.01 (`:104-118`) | out: AF priors, hence QUAL |
| `-gp-qual`, `--annotate-with-num-discovered-alleles` | false | out if set (`GenotypingEngine.java:90-96, 193-200`) |
| `--dont-use-dragstr-priors`, `-new-qual`, `-population`, `--num-reference-samples-if-no-call` | – | –: `dragStrParams` is never set in `GenotypeGVCFsEngine` (`:65, 107, 130`) |

**GenomicsDB arguments** (`H/tools/genomicsdb/GenomicsDBArgumentCollection.java:31-64`): act only on `gendb://` inputs. rgatk should reject `gendb://`.

**Annotations** (`GenotypeGVCFsAnnotationArgumentCollection`, `GenotypeGVCFs.java:195-196, 244-257`): `-A`, `-AX`, `-G` default `[]` (`H/cmdline/GATKPlugin/DefaultGATKVariantAnnotationArgumentCollection.java:21-37`). The tool's default is the group `StandardAnnotation` only (§7).

**Read side, accepted but unused** (no reads): `-I`, `--read-index`, `--read-validation-stringency`, `--disable-bam-index-caching`, and the read-filter plugin (`GATKTool.java:62-63, 236-247, 280-285`).

**GATKTool / CommandLineProgram** (`H/engine/GATKTool.java:59-131`, `H/cmdline/CommandLineProgram.java:65-100`):
* `-R` is required (`GenotypeGVCFs.java:226-229`).
* `-OVI/--create-output-variant-index` true: writes `.tbi`. `--add-output-vcf-command-line` true: out, adds this tool's `##GATKCommandLine` and `##source` (§10).
* `--sites-only-vcf-output`, `--max-variants-per-shard`, `-LE/--lenient`: out if set (`GATKTool.java:911-935`).
* `--sequence-dictionary`, `--disable-sequence-dictionary-validation`: change only the error behaviour (§2).
* `--tmp-dir`: – for the output, but must exist and be readable and writable (`CommandLineProgram.java:156-175`). rgatk HaplotypeCaller already treats it this way (`C/hc_options.rs:226`).
* –: `--seconds-between-progress-updates`, `--verbosity`, `--QUIET`, `--use-jdk-deflater`/`--use-jdk-inflater` (compressed bytes only), `--gatk-config-file`, `--cloud-*`, `--gcs-*`.

**rgatk:** a `C/ggvcf_options.rs` on the `C/hc_options.rs` pattern, its `OptionSpec` table checked against a captured `gatk GenotypeGVCFs --help` (a new `tests/fixtures/cli/ggvcf-help.txt`).
Implement `-R`, `-V`, `-O`, `--tmp-dir`, `-OVI`, `--add-output-vcf-command-line`; everything else `RejectedUnlessDefault`.
Reuse `cli_compat::{normalize_gatk_tool, reject_non_defaults, check_mutex, check_plugin_arguments}` and add the tool to `C/main.rs` (`TOOLS`, `NOT_IN_PICARD`, `tool_rules`).

---

## 2. Startup, inputs and validation (`GATKTool.onStartup`, `GATKTool.java:727-751`)

Order: `initializeReference` → `initializeFeatures` → `initializeIntervals` (no-op without `-L`, `:524-537`) → `validateSequenceDictionaries` → `checkToolRequirements`. Then `onTraversalStart` → `traverse` → `closeTool` (`:1113-1125`).

* **Reference**: `CachingIndexedFastaSequenceFile` needs **both `.fai` and `.dict`** (`H/utils/fasta/CachingIndexedFastaSequenceFile.java:183-192`; messages at `H/exceptions/UserException.java:262-285`). Bases are upper-cased and IUPAC → N; a non-IUPAC byte is an error (`:324-325, 343-344`).
  rgatk: `crates/rgatk-common/src/reference.rs` reads `.fai` only; check whether rgatk HaplotypeCaller already enforces the `.dict` rule (the same rule applies).
* **The GVCF**: opened with `requireIndex=false` (`H/engine/FeatureDataSource.java:317-322`), but **an unindexed block-compressed file is refused** at startup, with or without `-L`: `UserException.MissingIndex` "… Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input." (`FeatureDataSource.java:336-340`).
  A plain `.g.vcf` without an index is accepted. rgatk should copy the check, keyed on the same suffix list as `R/vcf_out.rs` `output_kind`.
  The file is registered twice, as driving variants (lookahead 100 000) and in the `FeatureManager` (`VariantLocusWalker.java:70-84`; `VariantWalkerBase.java:39, 63-77`); this only doubles the validation below.
* **Dictionaries** (`GATKTool.java:773-831`): the GVCF's dictionary is its `##contig` lines (`FeatureDataSource.java:473-489`). Default rules (`H/utils/SequenceDictionaryUtils.java:91-99, 143-233`):
  * no common contig name → error "No overlapping contigs found";
  * a common contig with a different length → `UNEQUAL_COMMON_CONTIGS` error;
  * order, extra contigs and missing contigs are accepted.

  So a GVCF contig absent from the reference passes validation and fails at its first record, in `ReferenceContext.setWindow`: "Given reference file does not have data at the requested contig(X)!" (`H/engine/ReferenceContext.java:376-393`).
  rgatk has no dictionary validator yet; it is a small port (names and lengths, 0 = unknown length, `SequenceDictionaryUtils.java:302-345`).

---

## 3. Traversal: one record per `apply`, in file order, on one thread

* `onTraversalStart` calls `changeTraversalModeToByVariant()` when neither `-all-sites` nor `--force-output-intervals` is given (`GenotypeGVCFs.java:284-286`).
* `traverse` (`VariantLocusWalker.java:129-148`) streams the whole file **in file order**, sequentially (`StreamSupport.stream(source, false)`, `VariantWalkerBase.java:199-208`), with `forEachOrdered`. There is no threading argument and no parallelism anywhere in the tool.
* Each record → `apply(loc = the record's span (start..END), variants = [record], empty ReadsContext, ReferenceContext(span), FeatureContext(span))`.
* **No grouping**: two records with the same start are applied one by one (the "more than one variant starting at" error exists only for `-all-sites`, `GenotypeGVCFsEngine.java:349-366`). HaplotypeCaller never writes two records with the same start (`gvcf-mode.md` §1.8–1.9).
* **Cross-record state: the upstream-deletion queue only** (§6). The genotyping engine is one `MinimalGenotypingEngine` for the whole run (`GenotypeGVCFsEngine.java:107-108`), and GenotypeGVCFs never clears its queue (`GenotypingEngine.java:52, 331`). Nothing else carries over; the JVM-wide random generator is the other piece of run-wide state (§8).
* There is no spanning-deletion synthesis in by-variant mode: `*` appears only where HaplotypeCaller wrote it.
* **Reference per record** (`GenotypeGVCFsEngine.callRegion`, 124-141): `ref.setWindow(10, 10)` fetches the span ±10, clipped to the contig. For a block that is the whole block span (memory only).
  The reference base reaches the merger, but is used only when no record starts at `loc` (`ReferenceConfidenceVariantContextMerger.java:417-428`), which never happens in by-variant mode. **REF always comes from the GVCF; the reference never reaches the output.** It matters only for the startup checks and the per-record errors (missing contig, non-IUPAC base within ±10).
  `genotypingEngine.setReferenceContext(ref)` is used only on the DRAGstr path, which is not taken (`MinimalGenotypingEngine.java:73-96`).

---

## 4. One record, end to end (`GenotypeGVCFsEngine.callRegion` 124-141 → `regenotypeVC` 148-198 → `GenotypeGVCFs.apply` 319-331)

Each "drop" means the record is not written.

1. **Merge** (§5): `merger.merge([record], loc, refBase, removeNonRefSymbolicAllele=true, samplesAreUniquified=false)` (`:136`). Removes `<NON_REF>`, cuts PL and AD, re-types INFO values.
2. **Gate 1** (`:154`): `mergedVC.isVariant()` and INFO `DP > 0`, else `result = mergedVC`, which is not polymorphic → drop (`:184-196`).
   * Every hom-ref block drops here: `<NON_REF>` was its only ALT, so the allele list is `[REF]` (`HJ/variant/variantcontext/VariantContext.java:1204-1207, 1455-1462`).
   * A variant record with `DP=0` or **no INFO DP** drops here (`getAttributeAsInt("DP", 0)`, `HJ/variant/variantcontext/CommonInfo.java:312-317`), even though FORMAT DP exists.
3. **Genotype** (§5.4): `genotypingEngine.calculateGenotypes(mergedVC, gpc=null, givenAlleles=[])` (`:156, 247-249`). Returns null → drop when the site is monomorphic, QUAL < 30, or the only output alt is `*`.
   This is also where the record's deletions enter the queue (§6).
4. **`isProperlyPolymorphic`** (`:160`; `H/utils/variant/GATKVariantContextUtils.java:489-500`): false only for a biallelic `*` or symbolic alt, which step 3 already dropped. A backstop.
5. **`addGenotypingAnnotations`** (`:164, 233-245`): the merged INFO plus the genotyper's `MLEAC`/`MLEAF`, which overwrite the GVCF's.
6. **`finalizeAnnotations`** (`:165`; §7.2): `RAW_MQandDP` → `MQ`.
7. **`relevantIndices`** (`:166`), **`reverseTrimAlleles`** (`:167`; §6.4), **`subsetAlleleSpecificFormatFields`** (`:168`; §6.5).
8. **Gate 2** (`:184`): `result.isPolymorphicInSamples() && DP > 0`, else drop.
   `isMonomorphicInSamples` = `!isVariant() || calledChrCount(ref) == calledChrCount()` (`VariantContext.java:1204-1218`). **A re-called `0/0` or `./.` drops here even with QUAL ≥ 30, and draws no random number.**
9. `assignNoCallsAnnotationExcludedGenotypes` (`:188, 502-523`): hom-ref or no-call, DP absent or 0, GQ 0 → no-call. Never fires on a polymorphic single sample.
10. **`annotateContext(vc, features, ref, likelihoods=null, all)`** (`:189`; §7.3). The QD random draw happens here.
11. **`cleanupGenotypeAnnotations(vc, createRefGTs=false, keepSB=false)`** (`:190, 440-497`; §6.6): `SB` removed; `PGT=1|1` for hom-var.
12. **`apply`** writes the record unless `isSpanningDeletionOnly` (exactly one alt, `*` or `<*:DEL>`; `GenotypeGVCFs.java:326-329`; `GATKVariantContextUtils.java:2089-2091`). Unreachable in scope (step 3 already dropped those), but keep the check.

Records written: variant records whose PL-based re-call is polymorphic with QUAL ≥ 30. ID is always `.` and FILTER always `.` (§5.4).

---

## 5. The merger and the re-genotyping

### 5.1 `ReferenceConfidenceVariantContextMerger.merge` with one record (`ReferenceConfidenceVariantContextMerger.java:110-114, 128-213`)

**Alleles.**
* `determineReferenceAllele` takes the longest REF among records starting at `loc.start` (`GATKVariantContextUtils.java:218-246`): the record's own REF. **No REF extension ever happens.**
* `isSpanningEvent` (`loc.start != vc.start`) is false, so `remapAlleles(vc, refAllele)` runs (`:151, 259-283`) with `extraBaseCount = 0`: the identity. `<NON_REF>` and `*` are copied as they are (`*` is the `Allele.SPAN_DEL` singleton, `HJ/variant/variantcontext/Allele.java:180-182`).
* `collectTargetAlleles` (`:325-348`): REF, then the remapped alleles minus `<NON_REF>`, minus REF. A record with `<NON_REF>` plus a real alt is `MIXED` (`VariantContext.java:671-673, 1468-1494`), so the `add(SPAN_DEL)` at 340-342 is a no-op and **`*` keeps its GVCF position**.
* **Target alleles = the GVCF alleles with the last one (`<NON_REF>`) removed, in the same order.**
* `END` is removed (`:441`); the end is `start + len(REF) − 1` (`:195-201`).

**Index map.** `AlleleSubsettingUtils.getIndexesOfRelevantAllelesForGVCF` (`H/tools/walkers/genotyper/AlleleSubsettingUtils.java:457-489`) throws a `UserException` if `<NON_REF>` is absent (every HaplotypeCaller GVCF record has it). With one record **the map is the identity `[0 … n−2]`** (n = GVCF allele count).

**PL** (`mergeRefConfidenceGenotypes` 584-591 → `GenotypeIndexCalculator.newToOldGenotypeMap`, `H/tools/walkers/genotyper/GenotypeIndexCalculator.java:195-205` → `generatePL` 716-723).
In canonical order every genotype over alleles `{0..m−1}` comes before the first genotype containing allele `m`. `<NON_REF>` is last and the map is the identity, so **the new PL is the prefix of the old PL of length C(p+n−2, p)**. Plain copying: no re-normalisation yet.
* Ploidy 1: `A,G,<NON>` keeps 2 of 3; a triallelic record (n = 4) keeps 3 of 4.
* Ploidy 2: `A,G,<NON>` keeps `00,01,11` of 6; triallelic keeps 6 of 10.
* rgatk: `R/genotype_counts.rs` `new_to_old_genotype_map`, `genotype_count`; in this scope `pl[..genotype_count(p, n−1)]` is the same.

**AD** (`generateAD` → `remapRLengthList`, `AlleleSubsettingUtils.java:526-529, 548-553, 577-591`): **the last entry (the NON_REF AD, always 0 from HaplotypeCaller) is dropped.**

**Other genotype fields.** `new GenotypeBuilder(g)` copies the alleles, the **phased** flag, GQ, DP, AD, PL and the extended attributes `SB`, `PGT`, `PID`, `PS` (`HJ/variant/variantcontext/GenotypeBuilder.java:148-168`).
htsjdk decoded the extended values as raw `String`s (`HJ/variant/vcf/AbstractVCFCodec.java:822`); `phased` = the GT contains `|` (`:836`). The merger does no SB subsetting, no GQ recomputation and no DP change.

**GT in the merger** (`:652-665`; the merger is built with `callGTAlleles = true`, `GenotypeGVCFs.java:294`).
* Method `BEST_MATCH_TO_ORIGINAL` iff `GenotypeUtils.shouldBeCalled(g)` = `!g.isNonInformative() || GQ > 0` (`H/utils/GenotypeUtils.java:195-197`); otherwise `SET_TO_NO_CALL`.
* `makeGenotypeCall` (`GATKVariantContextUtils.java:310-370`):
  * BEST_MATCH pre-step (321-328): an original hom-ref or no-call with GQ 0 becomes no-call; if it also has DP 0, the genotype is stripped to GT only.
  * `SET_TO_NO_CALL` (329-330): GT `./.` (or `.`), the rest kept. This is the all-zero-PL, GQ-0 HaplotypeCaller genotype (`gvcf-mode.md` §1.3).
  * BEST_MATCH (364-370): `GQ == 0 && (no PL || PL[0] == 0)` → no-call; otherwise `bestMatchToOriginalGT` (397-404) keeps each original allele that is a target (else REF), **in the original order**.
* The genotyper overwrites GT again (§5.4), so in practice the merger's GT matters only through the GQ-0 rules.
* rgatk: `R/calling.rs` `make_genotype_call` (pre-step and BEST_MATCH done), `best_match_to_original_gt`. It needs a `SetToNoCall` arm.

**ID, QUAL, FILTER.** QUAL is discarded (`log10PError(NO_LOG10_PERROR)`, `:203`) and FILTER cleared (`:202`). `calculateGenotypes` builds a fresh VC (`GenotypingEngine.java:181`), so the output **ID is `.` unless `--dbsnp`**.

### 5.2 INFO in the merger (`addReferenceConfidenceAttributes` 453-506, `mergeAttributes` 363-388)

* htsjdk parsed one value as a `String` and a comma list as `List<String>` (`AbstractVCFCodec.java:525-558`).
* **Reducible keys**: only `RAW_MQandDP` (`isRequestedReducibleRawKey`, `H/tools/walkers/annotator/VariantAnnotatorEngine.java:449-451`). `RMSMappingQuality.combineRawData` re-emits `String.format("%d,%d", ssq, dp)` (`RMSMappingQuality.java:124-140`); with one record that is the input text, unless it had leading zeros or `+`.
  `ExcessHet` is not a `ReducibleAnnotation` (`ExcessHet.java:56`).
* **Every other key** goes through `parseNumericInfoAttributeValue(header, key, s)` (`:513-536`): `Integer` type → `Integer.parseInt`, `Float` → `Double.parseDouble`, other types → `NumberFormatException` (caught, dropped with a warning). A key without a header line → `Double` if the text has `.`, else `Integer`.
  * `BaseQRankSum`, `MQRankSum`, `ReadPosRankSum`, `ExcessHet` (Float) → **`Double`**, re-formatted on output (§11).
  * Lists (`MLEAC=1,0`): `List.toString()` = `"[1, 0]"`, split on `\[|,|\]` → `"1"`, `" 0"`; `Integer.parseInt(" 0")` throws (spec: no whitespace), caught and logged once (`:491-503`). **No output effect**: `MLEAC`/`MLEAF` are removed as stale (`:435-444`) and replaced by the genotyper's.
* `mergeAttributes`: one value is stored as is (`:373-374`); then `DP = String.valueOf(depth)` when `depth > 0` (`:381-383`), where `depth` = INFO DP, else the sum of `MIN_DP` or FORMAT DP (`calculateVCDepth`, 353-361); then stale keys go (AC, AF, AN, MLEAC, MLEAF, END, …, `:435-444`); the result is a `TreeMap` (`:203`).
* **Merged INFO of a HaplotypeCaller variant record**: `BaseQRankSum`, `ExcessHet`, `MQRankSum`, `ReadPosRankSum` as `Double`; `DP` as `String`; `RAW_MQandDP` as `String "ssq,dp"`.
* rgatk: `R/variant.rs` `InfoValue::{Double, Str, Int}` already carries the distinction, and `R/vcf_out.rs` `format_info` formats `Double` the htsjdk way.

### 5.3 Engine configuration (`createMinimalArgs(false)`, `GenotypeGVCFsEngine.java:373-385`)

* `genotypeAssignmentMethod = PREFER_PLS` (`:378`), `outputMode = EMIT_VARIANTS_ONLY` (`:383`), `annotateAllSitesWithPLs = false`, so `forceKeepAllele(a) = false` (`MinimalGenotypingEngine.java:62-65`). `callSourceString = "UG_call"` (not visible in the VCF).
* AF calculator (`GenotypingEngine.java:76`; `afcalc/AlleleFrequencyCalculator.java:46-51`): `refPseudocount = 0.001 / 0.01² = 10`, `snp = 0.001 · ref`, `indel = 1.25e-4 · ref`: **the same as HaplotypeCaller's**.
* **Ploidy**: `defaultPloidy` (= `--sample-ploidy`, 2) is used only for genotypes of ploidy 0, which never occur (`AlleleFrequencyCalculator.java:208`; `AlleleSubsettingUtils.java:79`). Everything uses `g.getPloidy()`, so a haploid GVCF needs no `-ploidy`.
* The second engine, `forceOutputGenotypingEngine` (`EMIT_ALL_ACTIVE_SITES`, `:109`), is never used here.

### 5.4 `GenotypingEngine.calculateGenotypes(vc, null, [])` (`H/tools/walkers/genotyper/GenotypingEngine.java:128-207`)

* `cannotBeGenotyped` (396-415): > 50 alleles, or a called non-hom-ref genotype without PL, or no PL at all → null. HaplotypeCaller variant records always carry PL.
* **GLs = `PL / −10.0`** (`HJ/variant/variantcontext/GenotypeLikelihoods.java:315-321`; `0` → `−0.0`). rgatk already uses this (`R/gatk_math.rs` `gls_from_pls`).
* **AF calculation** (`AlleleFrequencyCalculator.calculate`, 130-262): pseudocounts by allele length versus REF (175-176; `*` gets `snp` when REF has one base); EM from flat `−log10(n)` until the largest count change ≤ 0.1 (178-192); `log10PNoVariant` = the hom-ref posterior, or with `*` the `min(0, log10Σ)` over the ref/`*`-only genotypes (214-223); per-alt absence posteriors (226-250); MLE counts `(int) Math.round` (254-255).
* **Allele survival** (`calculateOutputAlleleSubset`, 296-328): an alt is output iff it is plausible (`log10PAbsent + 1e-10 < 30 · −0.1`, `AFCalculationResult.java:136-139`; `QualityUtils.java:188-191`) **and** not a spurious `*` (§6).
* **QUAL**: `log10Confidence = log10PNoVariant + 0.0` when not monomorphic (158-160); `phred = −10 · log10Confidence + 0.0` (163). Same code path as HaplotypeCaller normal mode, fed the GVCF's integer PLs after NON_REF removal.
* **Null** (167-175) when monomorphic, `phred < 30`, or the only output alt is `*`. `noAllelesOrFirstAlleleIsNotNonRef` is always true (NON_REF is gone).
* **No `LowQual`, ever**: its test (184-186) is `!passesCallThreshold`, and every such call already returned null. FILTER stays `.`.
* `recordDeletions(vc, outputAlleles)` (179) runs here, after the null checks (§6).
* **Subsetting always runs** (`AlleleSubsettingUtils.subsetAlleles(…, PREFER_PLS)`, 190-191; `AlleleSubsettingUtils.java:63-158`), even when no allele was dropped:
  * GLs subset and shifted to max 0 (89-93); **PL re-normalised** with `(int) Math.round(min(−10 · (gl − max), Integer.MAX_VALUE))` (`GenotypeBuilder.java:327-330`; `GenotypeLikelihoods.java:298-307`).
  * **GQ recomputed** (`getGQLog10FromLikelihoods`, `GenotypeLikelihoods.java:208-233`): the second-smallest new PL, set only if the GVCF genotype had a GQ (128-130), and again in `makeGenotypeCall` (`GATKVariantContextUtils.java:356-359`). It can differ from the GVCF's GQ when HaplotypeCaller's runner-up genotype contained `<NON_REF>`. The 99 cap is applied only when writing.
  * **AD** subset by the permutation (141-151). **`SB`, `PGT`, `PID`, `PS` copied unchanged** (108-127): SB is not re-subset when an allele is dropped.
  * **GT** (`makeGenotypeCall` with `PREFER_PLS`, `GATKVariantContextUtils.java:310-361`): the GQ-0 pre-step as in §5.1; if the subset GLs are not informative (`sum(GL) ≥ −0.1`, i.e. all PL 0) the GVCF alleles are kept via `bestMatchToOriginalGT`; otherwise the **first** maximum (`MathUtils.maxElementIndex`, strict `>`) and `GenotypeAlleleCounts.asAlleleList` in **ascending allele order** (`GenotypeAlleleCounts.java:611-620`). `argmax == 0 && gq > −0.1` → no-call (gate 2 then drops it).
  * The **phased flag is kept** (`GenotypeBuilder(g)`), but the alleles are rewritten in ascending order: **a HaplotypeCaller `1|0` very likely comes out `0|1`, with `PGT` still `1|0`** (§13 Q2).
* **MLEAC/MLEAF** (`composeCallAttributes`, 434-474): `MLEAC` = the AF-calc MLE counts of the output alts (from the calculation over all alleles); `MLEAF = min(1.0, (double) AC / AN)`, AN = called alleles. Both are lists, even with one alt.
* rgatk: `R/calling.rs` `calculate_genotypes_vc` (389-485) needs a GenotypeGVCFs variant: a `PreferPls` assignment method (the only difference from `UsePlsToAssign` is the non-informative branch), genotypes that carry `phased` and the extended attributes through `subset_alleles`, and `record_deletions` on its own queue. `R/af_calculator.rs` `calculate`, `R/gatk_math.rs` and `J/jmath.rs` are reusable as is.

---

## 6. Spanning deletions, trimming, FORMAT subsetting, cleanup

### 6.1 What HaplotypeCaller writes
* `*` comes from `createAlleleMapper` when an upstream event spans the position (`H/tools/walkers/haplotypecaller/AssemblyBasedCallerUtils.java:699-706`) and from `replaceWithSpanDelVC` (`HaplotypeCallerGenotypingEngine.java:385-397`). GVCF mode keeps every non-spurious alt (`gvcf-mode.md` §1.3), so `REF *,<NON_REF>` and `REF ALT,*,<NON_REF>` lines occur.
* `<*:DEL>` is never written by 4.6.2.0; it is only matched (`GATKVCFConstants.java:234-242`).

### 6.2 The cross-record queue
* `*` is not symbolic (length 1, `Allele.java:245-247`). The merger copies it at its GVCF position (§5.1).
* `calculateOutputAlleleSubset` marks a `*` **spurious** unless `isVcCoveredByDeletion(vc)` (`GenotypingEngine.java:314, 365-371`): some queued `[s, e]` on the same contig has `s < vc.start ≤ e`. A spurious `*` is never output and does not make the site polymorphic (316-318).
* `recordDeletions(vc, outputAlleles)` (`:179, 343-357`) runs for **every record that passes the emit and `*`-only checks** (167-175), **even if gate 2 drops it later**. It first pops entries on another contig or with `end < vc.start`, then adds `[start, start + len(REF) − len(allele)]` for each output allele with a positive length difference (a `*` counts when `len(REF) > 1`). NON_REF is already gone, so HaplotypeCaller's NON_REF pseudo-deletion (`gvcf-mode.md` §1.3) does not occur.
* So **a `*` survives only if an earlier GVCF record, passing QUAL ≥ 30, had a deletion allele covering this position**. A parallel port must replay the queue in record order.
* rgatk: `R/output_stage.rs` `UpstreamDeletions::{record_deletions, is_vc_covered_by_deletion}` and `deletion_sizes` implement exactly this. Reuse with one queue owned by the ordered stage.

### 6.3 Drops of `*`
Output alts `[*]` → null (`GenotypingEngine.java:173-175`); biallelic `*` fails `isProperlyPolymorphic` (`GATKVariantContextUtils.java:493-494`); `apply` drops `isSpanningDeletionOnly`. A multi-allelic record that keeps `*` is written with it, e.g. `A G,*`. Trimming never touches `*` (`GATKVariantContextUtils.java:1458-1463, 1499-1501`).

### 6.4 `reverseTrimAlleles` = `trimAlleles(vc, false, true)` (`GATKVariantContextUtils.java:1443-1522`)
* **No-op** if ≤ 1 allele, or **any allele other than `*` has length 1** (1458). So it acts only when the genotyper dropped every 1-base allele.
* Otherwise `AlignmentUtils.normalizeAlleles(seqs, ranges, 0, true)` (`H/utils/read/AlignmentUtils.java:818-849`) finds the shared end bases; `endTrim − (restoreOneBaseAtEnd ? 1 : 0)` bases are clipped from the end of every trimmable allele (1469-1477, 1504). The start never moves; `stop = start + len(newREF) − 1`; genotypes are remapped by allele; AD, PL, INFO, QUAL untouched.
* Examples: `ATT AT,A` with `A` dropped → `AT A`; `AC GC,A` with `A` dropped → `A G`.
* rgatk: `R/calling.rs` `reverse_trim_alleles` (same rules).

### 6.5 `subsetAlleleSpecificFormatFields` (`GenotypeGVCFsEngine.java:204-224`)
Per extended FORMAT key only (never AD/PL/GQ/DP): `Number=1` keys (`PGT`, `PID`, `PS`) pass as is; others through `generateAnnotationValueVector` (A → `remapALengthList`, R → `remapRLengthList`, else unchanged; `ReferenceConfidenceVariantContextMerger.java:734-745`). `SB` (`Number=4`) becomes an `ArrayList<String>` with the same values (`H/utils/variant/VariantContextGetters.java:210-225`).
**Output-neutral in scope**: HaplotypeCaller GVCFs have no A/R-typed extended FORMAT keys, and SB is removed later.

### 6.6 `cleanupGenotypeAnnotations(vc, createRefGTs=false, keepSB=false)` (`GenotypeGVCFsEngine.java:440-497`), per genotype
1. `MIN_DP` → `DP` (447-454): blocks only, never in scope.
2. **`SB` removed** (456-458).
3. **Hom-var with `PGT` → `PGT = "1|1"`** (`GenotypeGVCFs.PHASED_HOM_VAR_STRING`, `GenotypeGVCFs.java:114`; 461-463). Hets keep HaplotypeCaller's `PGT`; `PID`, `PS` untouched.
4. AD missing, variant site, `depth > 0` → `AD = [depth, 0, …]` (466-470): not reachable in scope.
5. The `createRefGTs` block (472-492) is skipped.

**Output FORMAT**: `GT:AD:DP:GQ:PL`, or `GT:AD:DP:GQ:PGT:PID:PL:PS` when phased.
rgatk: needs extended genotype attributes and phased GT in `R/variant.rs` `Genotype` and `R/vcf_out.rs` `encode_genotype` (shared with plan 6, which adds PGT/PID/PS on the HaplotypeCaller side).

---

## 7. Annotations

### 7.1 The set
* Default group `[StandardAnnotation]` (`GenotypeGVCFs.java:254-257`), no default annotations (`GATKTool.java:308-310`). `getResolvedInstances` orders them in a `TreeSet` by **simple class name** (`H/cmdline/GATKPlugin/GATKAnnotationPluginDescriptor.java:405-410, 477-496`):
  `BaseQualityRankSumTest`, `ChromosomeCounts`, `Coverage`, `DepthPerAlleleBySample` (genotype), `ExcessHet`, `FisherStrand`, `InbreedingCoeff`, `MappingQualityRankSumTest`, `QualByDepth`, `RMSMappingQuality`, `ReadPosRankSumTest`, `StrandOddsRatio` (`RMS…` before `Rea…`: `'M' < 'e'`).
* Not included: every `AS_*` (group `AS_StandardAnnotation`), `DepthPerSampleHC`, `StrandBiasBySample` (so `keepSB = false`, `GenotypeGVCFs.java:301`).
* The engine: `useRaw = false`, `keepCombined = false`, no keep list, no dbSNP (`GenotypeGVCFs.java:290-292`).
* `GenotypeGVCFsEngine.infoFieldAnnotationKeyNamesToRemove` (`:52, 95-104`) is filled but never read (dead code).

### 7.2 `finalizeAnnotations` (`VariantAnnotatorEngine.java:275-322`), before `annotateContext`
* Only `RMSMappingQuality.finalizeRawData` acts (`RMSMappingQuality.java:144-194`): parse `RAW_MQandDP` (`parseRawDataString`, 304-316: two `long`s) and write **`MQ = String.format("%.2f", Math.sqrt(sumSq / (double) depth))`**. There is no `depth > 0` guard: depth 0 gives `Infinity`, or `NaN` when sumSq is 0 too (§13 Q7).
* Then `RAW_MQandDP` is removed (297-301), plus the absent `AS_QUAL`, `QUALapprox`, `VarDP`, `RAW_GT_COUNT` (307-312).

### 7.3 `annotateContext(vc, …, likelihoods = null, all)` (`VariantAnnotatorEngine.java:350-379`)
Genotype annotations first (412-442): `DepthPerAlleleBySample` returns at once without likelihoods (`DepthPerAlleleBySample.java:49-51`). Then each INFO annotation, in the order of §7.1, `putAll`s into a copy of the attributes (381-410):

| annotation | with `likelihoods = null` | written |
|---|---|---|
| BaseQualityRankSumTest, MappingQualityRankSumTest, ReadPosRankSumTest | empty map (`RankSumTest.java:37-44`) | **the merged `Double`** (§5.2) |
| ChromosomeCounts | `calculateChromosomeCounts(vc, map, true, ∅)` (`ChromosomeCounts.java:44-53`; `HJ/variant/variantcontext/VariantContextUtils.java:109-155`) | `AN` Integer; `AC` Integer (List if > 1 alt); `AF = (double) AC / AN`, Double or List |
| Coverage | empty (`Coverage.java:45-47`) | **the merged `DP` String** |
| ExcessHet | recomputed from the re-called genotype's PLs (`ExcessHet.java:77-119, 137-213`) | `"%.4f"`, overwriting the GVCF value (`0.0000` for one diploid sample in practice); haploid → nothing |
| FisherStrand | from FORMAT `SB` | `"%.3f"` (below) |
| InbreedingCoeff | < 10 samples → empty, one-shot warning (`InbreedingCoeff.java:55, 76-86`) | — |
| QualByDepth | below | `"%.2f"` |
| RMSMappingQuality | empty (`RMSMappingQuality.java:236-238`) | **the `MQ` from §7.2** |
| StrandOddsRatio | from FORMAT `SB` | `"%.3f"` |

* **FS / SOR from SB** (`StrandBiasTest.java:31-48, 62-104, 241-290`): `SB = [refF, refR, altF, altR]`, the HaplotypeCaller table over **all** GVCF alts (not re-subset after a drop). A sample is added only if its sum is `> minCount`: FS `minCount = 2` (`FisherStrand.java:45`), SOR `0` (`StrandOddsRatio.java:121`). FS = `"%.3f"` of `|−10 · max(log10 p, MIN_LOG10_SCALED_QUAL)|` with `p = FisherExactTest.twoSidedPValue` on the table scaled to 200 when its sum exceeds 400 (`FisherStrand.java:84-112`; `QualityUtils.java:304-323`). SOR = `"%.3f"` of `ln(R) + ln(refRatio) − ln(altRatio)` with +1 pseudocounts (`StrandOddsRatio.java:150-177`). An all-zero table gives `FS=0.000`, `SOR=0.693`.
* **QD** (`QualByDepth.java:57-146`): `qual = −10 · log10PError`; depth over het and hom-var genotypes only: the AD sum when non-zero (also into `ADrestricted` when `sum − AD[0] > 1`), else **FORMAT DP** (the null-likelihoods branch, 136-138); `ADrestricted` wins if > 0. AD is the re-subset AD. Depth 0 → no QD. `QD = qual / depth`, then `fixTooHighQD` (§8), then `"%.2f"`.

rgatk:
* reuse `R/annotate/counts.rs` `chromosome_counts`, `R/annotate/excess_het.rs`;
* FS/SOR: `R/annotate/strand_bias.rs` needs an entry point that builds the table from FORMAT SB with the `> minCount` rule (p-value, `fisher_strand_value`, `calculate_sor`, `sor_value` reused);
* QD: `R/annotate/qual_by_depth.rs` needs a likelihood-free depth (FORMAT DP fallback); `QdValue::resolve`, `fix_too_high_qd` reused;
* MQ from `RAW_MQandDP`: **missing** (`R/annotate/mapping_quality.rs` is reads-based only);
* a new GenotypeGVCFs annotation driver beside `R/annotate/mod.rs` `annotate`: finalize MQ; AC/AN/AF, ExcessHet, FS, QD, SOR; keep DP, rank sums, MQ; then the cleanup of §6.6.

---

## 8. The random generator and parallelism

* One JVM-wide `java.util.Random(47382911)` (`H/utils/Utils.java:52-57`), fresh for each `gatk` process; nothing resets it on this path.
* **The only consumer is `QualByDepth.fixTooHighQD`**: QD ≥ 35 (NaN counts too) → `30 + 3 · nextGaussian()` (`QualByDepth.java:50-54, 88-89, 103-109`). A grep for `getRandomGenerator|getRandomDataGenerator|new Random(|Math.random|ThreadLocalRandom` finds no other user on this path. There are no reads, so no downsampler.
* Draws happen inside `annotateContext` (§4 step 10): **once per written record with QD ≥ 35, in file order**. Records dropped at gate 2 draw nothing. `java.util.Random` caches the polar method's second Gaussian, so draws alternate between computing a pair and using the cached value (to verify, §13 Q1).
* **Parallel port**: records are independent except for the deletion queue (§6.2) and the QD draws. Workers can do the merge, gate 1 and the AF calculation; the ordered stage replays the deletion queue (which decides `*` survival, and so the output alleles, QUAL and annotations of `*`-carrying records) and resolves the QD draws.
  A record without `*` does not depend on the queue, so only `*` records need their genotyping finished in the ordered stage. They are rare.
* rgatk: `J/random.rs` `JavaRandom`, `GATK_RANDOM_SEED`; `R/annotate/qual_by_depth.rs` `QdValue` is already the "compute in workers, draw in order" split; `R/par.rs` `run_ordered`.

---

## 9. Haploid records (GVCF `GT` with one allele)

* AF calculation and subsetting use ploidy 1: the genotype index is the allele index, `log10CombinationCount = 0`. GT is `1` or `0`; a `0` drops at gate 2.
* `AN=1`, `AC=1`, `AF=1.00`; `MLEAF = min(1, AC/1)`. No ExcessHet. QD from AD; FS/SOR from SB as for diploid.
* No PGT/PID/PS: HaplotypeCaller disables phasing for ploidy ≠ 2.

---

## 10. Output file and header

* Writer: `createVCFWriter(outputFile)` (`GenotypeGVCFs.java:298` → `GATKTool.java:906-951` → `GATKVariantContextUtils.createVCFWriter`, `GATKVariantContextUtils.java:95-129`), `INDEX_ON_THE_FLY`. The type follows the name (`.vcf.gz` → BGZF + `.tbi`, `.vcf` → text, else text with a warning). **The `.g.` infix is irrelevant.**
  Records must be in order for tabix (`HJ/tribble/index/tabix/TabixIndexCreator.java:78-90`): output order is input order and trimming never moves the start.
  rgatk: `R/vcf_out.rs` `output_kind`, `VcfWriter::create_with` reusable as is. BGZF and `.tbi` bytes are outside the byte-identity goal, as for HaplotypeCaller.
* **Header assembly** (`setupVCFWriter`, `GenotypeGVCFsEngine.java:394-421`):
  1. `LinkedHashSet(inputHeader.getMetaDataInInputOrder())` (includes a synthetic `fileformat` line, `HJ/variant/vcf/VCFHeader.java:462-481`).
  2. The tool's `##source=GenotypeGVCFs` and `##GATKCommandLine=<ID=GenotypeGVCFs,…>` (`GATKTool.java:978-987`; `GATKVariantContextUtils.java:70-82`), absent with `--add-output-vcf-command-line false`.
  3. Every `GVCFBlock*` line removed (`:399`).
  4. The annotation descriptions with `useRaw=false` (`VariantAnnotatorEngine.java:173-190`): `MQ` added; the input's `RAW_MQandDP` line stays.
  5. `MLEAC`, `MLEAF`, FORMAT `RGQ`, INFO `DP`, FILTER `LowQual` (`:404-416`).
  6. `new VCFHeader(lines, TreeSet(samples))`: version lines removed; lookup maps built first-wins, so **the input's line wins for encoding when an ID is duplicated** (`VCFHeader.java:122-127, 334-379, 419-430`).
* **Header text** (`HJ/variant/variantcontext/writer/VCFWriter.java:170-216`): `##fileformat=VCFv4.2` first, then `getMetaDataInSortedOrder()` (`TreeSet`, `VCFHeader.java:466-467`), ordered by `toString()` (`VCFHeaderLine.java:131-133`) except contig-vs-contig, which keeps input order (`VCFContigHeaderLine.java:125-130`).
  The `TreeSet` **dedups identical text**; two lines with the same ID but different text are **both written**. The input's `##source` and `##GATKCommandLine` are plain `VCFHeaderLine`s (`AbstractVCFCodec.java:213-215`), kept verbatim beside the new ones.
* **Predicted header** (diploid; haploid lacks PGT/PID/PS):
  ```
  ##fileformat=VCFv4.2
  ##ALT=<ID=NON_REF,...>                       (input)
  ##FILTER=<ID=LowQual,...>                    (input = added; deduped)
  ##FORMAT AD DP GQ GT MIN_DP PGT PID PL PS RGQ SB      (RGQ added; rest input)
  ##GATKCommandLine=<ID=GenotypeGVCFs,...>     (new; excluded from comparison)
  ##GATKCommandLine=<ID=HaplotypeCaller,...>   (input, verbatim)
  ##INFO AC AF AN BaseQRankSum DP END ExcessHet FS InbreedingCoeff MLEAC MLEAF MQ MQRankSum QD RAW_MQandDP ReadPosRankSum SOR
  ##contig=...                                 (input, input order)
  ##source=GenotypeGVCFs
  ##source=HaplotypeCaller
  #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT <sample>
  ```
  `END`, `MIN_DP`, `SB`, `RAW_MQandDP` and `##ALT=<NON_REF>` survive although no record uses them.
* rgatk: `R/vcf_out.rs` `VcfHeader` is built from constant lists. GenotypeGVCFs needs a generic builder (input lines kept as text, added lines, sorted and deduped as above). `gatk_command_line_header` hard-codes `ID=HaplotypeCaller` (parametrise the tool), and `without_tool_lines` must drop only the GenotypeGVCFs pair when comparing.

---

## 11. Number formatting

* Encoder: `HJ/variant/vcf/VCFEncoder.java`. INFO in `TreeMap` key order (145-156). `String` as is; `Integer` with `toString`; `Double` with `formatVCFDouble`; lists comma-joined per element (222-249).
* `formatVCFDouble` (261-279): `d ≥ 1` → `%.2f`; `0.01 ≤ d < 1` → `%.3f`; `d < 0.01` and `|d| ≥ 1e-20` → `%.3e`; `|d| < 1e-20` → `"0.00"`. `Locale.US`. **Every negative value prints as `%.3e`.**
* Java `%.Nf`/`%.Ne` round **half up on the shortest decimal digit string** (`docs/superpowers/research/2026-12-05-java-behaviour-specs/formatter.md` §3: 2.675 → `2.68`). Rust's `format!` does not; use `J/jformat` `format_fixed`, `format_sci`, `jformat/vcf.rs` `vcf_format_double`.
* QUAL: `formatQualValue` = `%.2f`, trailing `.00` cut (204-210; rgatk `vcf_format_qual`). From the genotyper, never from the GVCF.
* FORMAT: GT first, then the other keys sorted (`VariantContext.java:274-314`); GT `|` if phased (393-399); GQ `min(GQ, 99)` (`IntGenotypeFieldAccessors.java:83`); trailing missing values stripped (366-375).

| field | type → format | examples |
|---|---|---|
| QUAL | double → `%.2f`, `.00` cut | `296.64`, `120` |
| AC, AN, MLEAC | Integer / List | `AC=1`, `MLEAC=1,0` |
| AF, MLEAF | Double / List → `formatVCFDouble` | `0.500`, `1.00`, `0.00`, `0.333` |
| BaseQRankSum, MQRankSum, ReadPosRankSum | merged Double → `formatVCFDouble` | `-0.552` → `-5.520e-01`; `-12.345` → `-1.235e+01`; `±0.000` → `0.00`; `0.004` → `4.000e-03`; `0.552` → `0.552`; `1.234` → `1.23`; `1.235` → `1.24` |
| DP | merged String | `30` |
| MQ | String `%.2f` | `RAW_MQandDP=108000,30` → `MQ=60.00` |
| QD | String `%.2f` | `18.54`; jittered `31.72` |
| FS, SOR | String `%.3f` | `0.000`, `0.693` |
| ExcessHet | String `%.4f` | `0.0000` |
| FORMAT PL, AD, DP, GQ | int / int[] | GQ 120 → `99` |

End-to-end example, diploid het SNP (derived from the rules, not yet from an oracle):
`A G,<NON_REF> … GT:AD:DP:GQ:PL:SB 0/1:14,16,0:30:99:520,0,430,562,478,1040:7,7,8,8`
→ alleles `A G`, PL `520,0,430`, AD `14,16`, SB used for FS/SOR then removed
→ `GT:AD:DP:GQ:PL 0/1:14,16:30:99:520,0,430`, ID `.`, FILTER `.`, INFO `AC=1;AF=0.500;AN=2;BaseQRankSum=-5.520e-01;DP=30;ExcessHet=0.0000;FS=…;MLEAC=1;MLEAF=0.500;MQ=60.00;MQRankSum=0.00;QD=…;ReadPosRankSum=1.24;SOR=…`.

---

## 12. What rgatk has, and what is missing

**Reusable as is**: `C/cli_compat.rs`; the `C/hc_options.rs` pattern; `crates/rgatk-common/src/reference.rs`; `R/vcf_out.rs` `output_kind`, `VcfWriter`, `encode_record`, `java_date_string`; `R/af_calculator.rs`; `R/gatk_math.rs`; `R/genotype_counts.rs`; `R/calling.rs` `make_genotype_call`, `best_match_to_original_gt`, `subset_alleles`, `reverse_trim_alleles`; `R/output_stage.rs` `UpstreamDeletions`; `R/annotate/{counts,excess_het}.rs`; `R/annotate/qual_by_depth.rs` `QdValue`, `fix_too_high_qd`; `R/par.rs` `run_ordered`; `J/random.rs`, `J/jformat`, `J/jmath.rs`.

**Needs an extension**:
* `R/calling.rs`: `PreferPls` and `SetToNoCall` assignment methods; a GenotypeGVCFs entry to `calculate_genotypes_vc`.
* `R/variant.rs` `Genotype`: the phased flag and extended attributes (PGT, PID, PS, SB), carried through `subset_alleles` (shared with plan 6).
* `R/vcf_out.rs`: phased GT, sorted extended FORMAT keys, a generic header builder, a tool-name parameter for `##GATKCommandLine`.
* `R/annotate/strand_bias.rs`: FS/SOR from a FORMAT SB table. `R/annotate/qual_by_depth.rs`: depth without likelihoods.

**Missing**:
* a VCF/GVCF reader (noodles `vcf` is a dependency of `rgatk-hc`, but unused);
* the merger (§5.1–5.2: a slice and re-typing, given one record);
* MQ from `RAW_MQandDP`;
* the GenotypeGVCFs annotation driver and cleanup;
* the input-index check and a sequence-dictionary validator;
* `C/ggvcf_options.rs` and the `--help` fixture.

---

## 13. Open questions and synthetic test cases

Each needs a GATK oracle run: a hand-made or HaplotypeCaller-written GVCF (with `.tbi`) through `scripts/oracle/gatk GenotypeGVCFs`.

1. **QD draw order.** Two hom-var SNP records, each `PL=2000,150,0,2000,150,2000`, `AD=0,40,0`, `SB=0,0,20,20` (QD ≈ 49). Expect `30+3·g1`, `30+3·g2` from a fresh `Random(47382911)` (the second from the cached Gaussian). Insert a record with QD < 35 between them: it draws nothing.
2. **Phasing after the PREFER_PLS re-call.** Two het SNPs 10 bp apart in opposite phase (`0|1` and `1|0`, PID/PS set), plus a phased hom-var with `PGT=0|1`. Expect `1|0` → `0|1` with `PGT=1|0` kept; hom-var `PGT=1|1`.
3. **Rank-sum formatting.** Hand-edit INFO to `BaseQRankSum=-0.552`, `MQRankSum=-0.000`, `ReadPosRankSum=1.235`, then `-12.345`. Expect `-5.520e-01`, `0.00`, `1.24`, `-1.235e+01`.
4. **Allele dropping.** `A C,G,<NON_REF>` with G implausible. Expect G dropped, PL 6 → 3 re-normalised, recomputed GQ, AD subset, one-entry `MLEAC`, scalar AC/AF, FS/SOR from the unsubset SB.
5. **GQ differs from the GVCF.** A het whose runner-up was `0/<NON_REF>`: `PL=40,0,300,10,310,320` (HaplotypeCaller GQ 10). Expect GQ 40.
6. **QUAL boundary.** `PL=30,0,400` and `PL=33,0,400`. Find the emit boundary; no `LowQual` ever.
7. **`*` across records.** (a) `ATTT A,<NON_REF>` at 100 (strong), then `T *,C,<NON_REF>` at 102: `*` kept. (b) The same `*` record without the deletion: `*` dropped, the site written as `T C` if C passes. (c) The deletion below QUAL 30: `*` dropped. (d) A deletion that passes QUAL but re-calls to `0/0` (dropped at gate 2): its deletion is still queued, so a following `*` is kept.
8. **Re-call to `0/0` with QUAL ≥ 30.** Is it reachable with one sample? Try `PL=0,20,3000`. Expect a drop at gate 2 and no QD draw.
9. **Merger GT rules.** (a) `0/1`, GQ 0, `PL=0,0,20,…` → no-call, dropped; (b) `0/0`, GQ 0, DP 0 → stripped; (c) all-zero PL, GQ 0 → `SET_TO_NO_CALL`. Nothing written, no exception.
10. **`reverseTrimAlleles`.** `ATT AT,A,<NON_REF>` with `A` implausible → `AT A` at the same POS.
11. **SB thresholds.** `SB=1,0,1,0` → `FS=0.000` (sum ≤ 2), SOR from the real table; `SB=0,0,0,0` → `SOR=0.693`.
12. **Haploid.** `GT=1`, `PL=900,0`: `AC=1;AF=1.00;AN=1;MLEAC=1;MLEAF=1.00`, no ExcessHet, QD from AD. Also `A G,C,<NON_REF>` haploid: PL 4 → 3, AD 3 → 2.
13. **`RAW_MQandDP=0,0` and `x,0`**: `MQ=NaN` / `Infinity`?
14. **Missing INFO DP** on a variant record: dropped at gate 1 although FORMAT DP exists. **AD all zero** on a het: QD from FORMAT DP.
15. **Header.** A real ploidy-2 and ploidy-1 run diffed against §10's prediction: both `##source` and both `##GATKCommandLine` lines; no ID duplicated with different text (INFO `DP`, `MQ`, FILTER `LowQual`); input lines round-trip with unchanged text. `--add-output-vcf-command-line false` keeps the input's HaplotypeCaller lines.
16. **Errors.** `.g.vcf.gz` without `.tbi` (exit code, message); plain `.g.vcf` without index runs; a reference missing a GVCF contig or with a different length; a reference without `.dict`. Is partial output left behind?
17. **`--max-alternate-alleles`.** Confirm HaplotypeCaller GVCF records never carry > 6 real alts, so the reduction is dead in scope.
18. **`--only-output-calls-starting-in-intervals` without `-L`**: error or no-op? rgatk can simply refuse it.
19. **MLEAC parse warning** (`" 0"`): log-only, records unchanged.
20. **Default `Locale`** for `MQ`, `QD`, `FS`, `SOR`, `ExcessHet` (`String.format` without a Locale): same question as HaplotypeCaller; low priority.

---

## 14. Proposed order of work

1. **Oracle goldens first**: the cases of §13 as hand-made GVCFs under `tests/golden/ggvcf/`, plus GenotypeGVCFs runs on the plan 6 real-data GVCFs (chr20, X non-PAR ploidy 1, ug10mb). These pin every claim above.
2. **GVCF reader** (noodles `vcf`): records with typed INFO by header, FORMAT values as strings, phased flag.
3. **Merger** (§5.1–5.2): drop `<NON_REF>`, PL prefix, AD slice, INFO re-typing, `DP` string, stale keys.
4. **Genotyping** (§5.3–5.4): reuse `calculate_genotypes_vc` with `PreferPls`, the phased/extended genotype, the deletion queue.
5. **Annotations and cleanup** (§6–7): MQ finalize, SB-based FS/SOR, likelihood-free QD, AC/AN/AF, ExcessHet, SB removal, `PGT=1|1`.
6. **Writer and header** (§10–11).
7. **CLI** (`C/ggvcf_options.rs`, the `--help` fixture), the input-index check and the dictionary validator.
8. **Threads**: per-record work on workers; the deletion queue, `*` records and QD draws in the ordered stage.

**Biggest risks for exact matching**: the phased-GT reordering (§13 Q2); the Double re-formatting of merged INFO values (Q3); the cross-record `*` queue (Q7); the QD random draw order (Q1); header line text and ordering (Q15).
