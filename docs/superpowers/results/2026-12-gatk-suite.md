# GATK's and Picard's own tests, run against rgatk

2026-12-24, macOS arm64 (M5). GATK 4.6.2.0 and Picard 3.4.0 test sources; design:
[2026-12-24-gatk-suite-design.md](../specs/2026-12-24-gatk-suite-design.md).

GATK's test helper starts either GATK or the rgatk executable; GATK's inputs and assertions are
unchanged. `AVX_LOGLESS_CACHING` needs an Intel CPU, so GATK gets `LOGLESS_CACHING` instead.

## Results

GATK passes all 191 of its own tests here, and Picard its 25. rgatk was then judged per distinct
command, by comparing its whole VCF (header and records, without `##GATKCommandLine`) with GATK's:

| Tests | Distinct commands | Equal to GATK | Refused | Different |
|---|---|---|---|---|
| `HaplotypeCallerIntegrationTest` | 101 | 22 | 79 | 0 |
| `GenotypeGVCFsIntegrationTest` | 73 | 1 | 72 | 0 |
| the same, without the test helper's extra option | 5 | 5 | - | 0 |
| `MarkDuplicatesForFlowHelperTest` (Picard) | 17 | 15 | 2 | 0 |

These are the results after the two fixes below. GATK's GenotypeGVCFs helper adds
`--allow-old-rms-mapping-quality-annotation-data` to most commands, which rgatk refuses. The third
row reruns, in both tools and without that option, the commands rgatk then accepts.

**What this does and does not show.** Where rgatk accepts a command, it gives GATK's output. Most
of GATK's cases use features rgatk does not have, so GenotypeGVCFs in particular is only lightly
exercised here: 6 commands on 5 small gVCFs.

## Bugs found and fixed

1. **CRAM with a `.cram.bai` index** (`testAdjacentIUPACBasesinReads`). GATK writes this index and
   reads it; rgatk HaplotypeCaller accepted only a `.crai`. Checked further on 1 Mb of NA12878
   written by GATK's PrintReads: 691 records, equal to the BAM run.
2. **Outdated standard header lines in a gVCF** (`testIndexIsCreated`). htsjdk replaces a standard
   FORMAT or INFO line whose Number or Type is not the standard one (`AD` with `Number=.` in old
   files). rgatk kept the old line and wrote a second one. Records were not affected. A review of
   the fix showed that rgatk copied header lines where htsjdk parses and rewrites them, so
   GenotypeGVCFs now does the same for every structured line: spaces after commas, needless quotes,
   extra tags, `Number=1` on a Flag, `GL` without `PL`. Malformed lines GATK refuses are refused.
   The golden `header_rewrite` is GATK's output for such a header.

The review also found that the type of a CRAM index must be told by content, not by name
(`samtools index x.cram x.cram.bai` writes a CRAI); fixed before the merge.

GATK also accepts options it hides from `--help` (pileup-calling details,
`--enable-legacy-graph-cycle-detection`, ...). rgatk refuses them as unrecognized; usage.md now says
so.

## Why HaplotypeCaller commands are refused

The first refused option of each of the 79 commands: `--ploidy-regions` 8; `-G` annotation groups 6;
`--likelihood-calculation-engine` 6 (flow options without the mode); `-bamout`, `-ip`,
`--max-mnp-distance` and pileup calling 5 each (pileup indels 2 more); contamination 6; `--alleles`,
DRAGEN 3.7.8 mode 4 each; `--max-alternate-alleles`, legacy cycle detection 3 each; the others 1 or 2.

## Unit tests: audit

About 35 of GATK's unit test classes are ported (named in the headers of `crates/rgatk-hc/tests/`):
assembly graphs, k-best haplotypes, Smith-Waterman, CIGARs, clipping, event maps, trimming, genotype
index and likelihood calculators, PCR error model. The rest, found by name search and not by
reading every test:

- **rgatk has the feature, but GATK's test class is not ported.** The behaviour is covered to
  varying degree by fixtures captured from GATK's classes and by whole-tool goldens:
  `ReferenceConfidenceModel`, `GVCFWriter`, `HomRefBlock`, `AlleleFrequencyCalculator`,
  `AlleleSubsettingUtils`, `GenotypingEngine`, `AlleleFiltering`, `FlowBasedRead`,
  `FlowBasedReadUtils`, `FlowBasedHaplotype`, `FlowBasedKeyCodec`, `LocusIteratorByState`, the
  activity profile classes, `PositionalDownsampler`, `ReservoirDownsampler`, `AlleleLikelihoods`,
  `PairHMM`, `PairHMMModel`, `PileupElement`, `ReadUtils`, `MathUtils`, `QualityUtils`, and the
  annotations `FisherStrand`, `StrandOddsRatio`, `RMSMappingQuality`, `QualByDepth`, `ExcessHet`,
  the rank sum tests, `Coverage`, `DepthPerAlleleBySample`.
- **Not applicable:** junction-tree graphs, partially determined haplotypes, pileup error
  correction, native PairHMM and Smith-Waterman wrappers, allele-specific annotations, other
  read and variant filters, contamination downsampling, BAM output, sharded and somatic writers,
  heterogeneous ploidy, Spark, and test utilities.

The first group is the next place to look for gaps.

## Reproducing

See [development.md](../../development.md#gatks-own-test-suite).
