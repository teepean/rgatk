# Known differences from GATK 4.7.0.0

rgatk's goal is GATK 4.7.0.0's output records (4.6.2.0's up to rgatk 0.2.1;
[what changed](superpowers/results/2026-12-gatk-4.7.md)). This page lists every known place where rgatk
behaves differently, and the inputs and options it refuses. None of the differences changes a
record that both tools write from the same input, except in the CRAM edge cases below.

The differential test against the htslib, samtools and bcftools test files classifies every
divergence it found (K1-K10):
[2026-12-hts-corpus.md](superpowers/results/2026-12-hts-corpus.md#known-or-accepted-divergences-10-kinds-243-rows-k9-and-k10-have-no-row).

## Accepted by rgatk, refused by GATK

- **HaplotypeCaller: reads that name no sample.** Some companies deliver BAM files without a read
  group. GATK stops on a header without any `@RG` `SM`. rgatk prints a warning and takes all reads
  as one sample called `sample`; the records are the ones GATK writes after a read group is added
  (`samtools addreplacerg`). Every such file gets the same sample name, so add a read group with a
  name of your own before combining results from several files. `--flow-mode ADVANCED` still needs an
  `@RG` line with a flow order (`FO`); only its `SM` may be missing. A header that names a sample
  is treated as in GATK: reads without `RG` are filtered out.

## Scope: what rgatk refuses

| Tool | Refused | GATK |
|---|---|---|
| any | tools other than MarkDuplicates, HaplotypeCaller and GenotypeGVCFs | many more tools |
| MarkDuplicates | `--FLOW_MODE false` (non-flow duplicate marking) (K1) | supported |
| MarkDuplicates | SAM input (K2) and SAM output | supported |
| MarkDuplicates | CRAM 2.x input (K3) | reads CRAM 2.1 |
| MarkDuplicates | input whose `@HD SO` is not `coordinate`, e.g. queryname-sorted (K5); records out of order (GATK fails too) | marks queryname-sorted input |
| MarkDuplicates | more than one input, UMI/barcode options, a non-default `READ_NAME_REGEX`, `TAG_DUPLICATE_SET_MEMBERS true`, `VALIDATION_STRINGENCY STRICT` | supported |
| HaplotypeCaller | reads with more than one sample (K6) | joint calling |
| HaplotypeCaller | BCF output (and SAM input: HaplotypeCaller reads BAM and CRAM only) | writes BCF |
| HaplotypeCaller | `-ERC BP_RESOLUTION`; `-ERC GVCF` at ploidy above 2; `--flow-mode STANDARD` | supported |
| HaplotypeCaller | `-bamout`, `--dbsnp`, `--alleles`, extra annotations and read filters, and every other option at a non-default value | supported |
| GenotypeGVCFs | multi-sample or sites-only gVCFs, `gendb://`, `-L` and the other interval options, `-all-sites`, and every other option at a non-default value | supported |

A refused option exits 2 with a message naming it; a refused input exits 1. Nothing is written in
either case.

## All tools

- **Exit codes and messages.** rgatk exits 1 on runtime errors and 2 on usage errors; GATK uses
  other codes (for example 3 for a bad value such as `--COMPRESSION_LEVEL 10`). Log and error
  messages differ.
- **CRAM 3.1 input** (K4) is read by rgatk and GATK 4.7.0.0, not by GATK 4.6.2.0.
- **CRAM edge cases** (both tools that read CRAM), from the vendored noodles-cram
  ([`vendor/noodles-cram/RGATK-PATCHES.md`](../vendor/noodles-cram/RGATK-PATCHES.md)):
  - A read stored with the name `*` comes out named with its record number; GATK keeps `*` (K7).
  - In a CRAM written by htsjdk (not samtools), a mapped read stored without a quality array gets
    Q0 where GATK gives 30 or `*`.
  - In a CRAM written by htsjdk, a mapped read with SEQ `*` keeps its CIGAR. GATK 4.7.0.0 gives `0M`
    (4.6.2.0 kept it too).
  - A multi-reference slice holding a read that starts past its contig's end is decoded with `N`
    bases; GATK fails (K9). No known writer produces it.
  - A slice whose stored MD5 is all zeros is not checked against the reference; GATK always checks
    it and fails with a wrong reference (K10).
- **Output bytes.** Compression differs (BAM: rgatk level 6 by default, GATK 2, and a different
  deflate implementation), so files differ in size and bytes; the decompressed records are
  identical. BGZF VCF and `.tbi` bytes are not reproduced; the records are.

## MarkDuplicates

Details: [2026-12-phase1-markdup.md](superpowers/results/2026-12-phase1-markdup.md) and
[2026-12-markdup-cram.md](superpowers/results/2026-12-markdup-cram.md#known-differences-all-this-phase).

- **GATK 4.6.2.0's spilling** (fixed in 4.7.0.0, whose result is rgatk's). When GATK 4.6.2.0's
  read-end sort spills to disk (whole genomes at the JVM's default heap), Picard's spill codec
  drops every read's end coordinate. GATK then silently ignores
  `--FLOW_USE_END_IN_UNPAIRED_READS true` and flags more duplicates, depending on its heap size.
  rgatk always uses the end coordinate: it is deterministic, equals non-spilling GATK, and is what
  wgsextract-cli intends. To make GATK match, give it enough heap not to spill: it keeps up to
  floor(maxHeap x `SORTING_COLLECTION_SIZE_RATIO` (default 0.25) / 69) read ends in memory. At
  `-Xmx8g` that is about 31M read ends (enough for chr20, 9.7M); at `-Xmx16g` about 62M (enough
  for a genome of about 31M reads). A genome of about 450M reads would need roughly 124 GB of heap
  at the default ratio, so on typical machines GATK still spills on deep whole genomes. Details:
  [2026-12-phase1-markdup.md, "Known difference: GATK spilling"](superpowers/results/2026-12-phase1-markdup.md#known-difference-gatk-spilling).
- **CRAM output is version 3.0**; GATK 4.7.0.0 writes 3.1 and MarkDuplicates has no option for it. The
  records are the same, and programs that cannot read 3.1 can read it.
- **`MD` and `NM` in CRAM output.** As GATK 4.7.0.0, rgatk does not store values that readers compute
  themselves. It does store them for a read that ends with an insertion, where GATK's reader can
  compute a wrong `NM`.
- **CRAM output** files are not byte-identical to GATK's (nor from run to run); their records are.
  BAM to CRAM output carries `M5` on every `@SQ` (GATK's has none).
- **`CREATE_INDEX true` with CRAM output** writes a CRAM index `<out>.cram.crai`; GATK writes a BAI
  over the CRAM named `<out>.cram.bai`, which only htsjdk (and rgatk HaplotypeCaller) reads.
- **Reads rgatk cannot write as CRAM** (K8): a mapped read with SEQ `*`, a CIGAR over 65,535
  operations, a CIGAR/SEQ length mismatch, or a read past its contig's end. rgatk stops with an
  error naming the read and suggests BAM output; GATK writes all but the third. Full list:
  [2026-12-markdup-cram.md, "Known differences (CRAM)"](superpowers/results/2026-12-markdup-cram.md#known-differences-cram).
- **Reference checks.** With CRAM, an `@SQ` whose `LN` differs from the FASTA (even without reads
  on it), or whose `M5` differs or is missing from the FASTA, is refused before any output; GATK
  completes such a run. Without a `.fai`, rgatk indexes the FASTA in memory where GATK fails.
- **`@RG DT`.** Non-ISO values that contain digits are rejected (GATK re-parses them with Java's
  date parsers; rgatk ports only htsjdk's ISO 8601 parser). Values without digits are kept
  verbatim, as in GATK. `DT` is rewritten in the local time zone, as GATK does, so output equals
  GATK's only when both run in the same zone (`TZ`).
- **Headers with duplicate `@SQ` / `@RG` / `@PG` IDs** are rejected by noodles, rgatk's BAM/CRAM
  library.

## HaplotypeCaller

Details: [2026-12-hc-vcf.md](superpowers/results/2026-12-hc-vcf.md#known-differences),
[2026-12-hc-gvcf-gate.md](superpowers/results/2026-12-hc-gvcf-gate.md),
[2026-12-hc-flow-gvcf.md](superpowers/results/2026-12-hc-flow-gvcf.md).

- **Plain `.vcf` output** has no index; GATK also writes a Tribble `.idx` beside it.
  (wgsextract-cli writes `.vcf.gz`, which gets a `.tbi` from both.)
- **`##GATKCommandLine`** records rgatk's own command line.
- **Flow mode at `--sample-ploidy 1` with allele filtering**: GATK stops with an
  exception; rgatk completes the run as described in [usage](usage.md#haplotypecaller) and marks
  the header with `##rgatkNote=<ID=FlowModePloidy1,...>`. There is no GATK output to compare
  with; an indirect check passed
  ([2026-12-hc-flow-gvcf.md](superpowers/results/2026-12-hc-flow-gvcf.md#ploidy-1-with-allele-filtering-in-gvcf-mode-task-8-gate-pass)).
- **GATK on x86 with Intel GKL** (not an rgatk difference, but one users see). On Linux x86 GATK
  loads Intel's GKL AVX-512 PairHMM and Smith-Waterman, whose results differ from GATK's own Java
  code in a few records. rgatk reproduces the Java code, as GATK runs on Apple Silicon, so its
  records are the same on macOS and Linux and equal macOS GATK's. Measured through wgsextract-cli on
  Linux, with GATK's default float PairHMM, on chr20 of a private whole genome: 2 of 38,092 VCF
  records (the same calls; QUAL and QD differ slightly) and 4 of 1,341,415 gVCF records differ
  from GKL GATK. With `--native-pair-hmm-use-double-precision true`: 2 of 38,093 records on
  that chr20 and 6 of 162,958 on the Ultima HG002 chr20. Flow mode does not use the PairHMM and
  matched Linux GATK exactly. See
  [2026-12-linux.md](superpowers/results/2026-12-linux.md#haplotypecaller).
- **Read-pull lookahead** (internal): GATK's `IntervalAlignmentContextIterator` lookahead is not
  emulated, and a malformed read lying only past the last interval locus is not reported (GATK
  throws). No record difference was seen on any gate.

- **rgatk 0.2.1 and earlier against GATK 4.6.2.0, CRAM input.** For read pairs that run past each
  other's start and whose template length the CRAM leaves out, GATK 4.6.2.0 computes another length
  than GATK 4.7.0.0 and rgatk do, and can call from CRAM differently than from BAM
  ([details](superpowers/results/2026-12-gatk-4.7.md#template-length-of-read-pairs-in-cram)).

## GenotypeGVCFs

Details: [2026-12-ggvcf-gate.md](superpowers/results/2026-12-ggvcf-gate.md).

- When a record's contig is missing from the reference, GATK leaves a partial output file (the
  records before it); rgatk leaves none.
- Records past the end of their contig, and non-IUPAC reference bases within 10 bases of a record,
  are not checked (GATK fails on the latter).
- Block (`<NON_REF>`-only) lines are never decoded, so a malformed block line passes.
- FORMAT and GT rules stricter than htsjdk's fail loudly (a FORMAT key HaplotypeCaller never
  writes, a multi-sample or sites-only gVCF).
