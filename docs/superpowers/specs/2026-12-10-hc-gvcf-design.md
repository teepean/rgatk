# HaplotypeCaller `-ERC GVCF` — design

Date: 2026-12-10. Phase 3b of `2026-12-04-rust-gatk-port-design.md`. It builds on Phase 3a
(`2026-12-05-haplotypecaller-design.md`, HaplotypeCaller in normal mode, merged to `main` at
b2d31e8 with threads and the exact GATK random order).

## Intent and why

wgsextract-cli can ask for "reference evidence". When it does, it runs `gatk HaplotypeCaller` in
GVCF mode once per ploidy partition, and then `gatk GenotypeGVCFs` on each result. The user
wants both steps to run inside `rgatk`, without Java, and to give the same output as GATK 4.6.2.0.
They also want them faster than GATK. This document covers the first step, HaplotypeCaller with
`-ERC GVCF`. GenotypeGVCFs is plan 7. It gets its own recon and a short addendum to this design
before it is built.

Everything GATK does in this mode is written down, with file:line citations, in
`docs/superpowers/research/2026-12-10-haplotypecaller-gvcf/gvcf-mode.md` (written "the recon"
below, sections as `§n`). This design says what to build. The recon says how GATK behaves.

## Decided by the user

- The scope is GATK and Picard only, and only what wgsextract-cli calls.
- The work comes in two plans: plan 6 is HaplotypeCaller `-ERC GVCF`, plan 7 is GenotypeGVCFs.
- Approach A for the block writer (below). Approach B only if A is measured to be the slow part.
- **Truth is GATK 4.6.2.0 on macOS arm64**: Java Smith-Waterman and Java `LoglessPairHMM` in
  `double`. GKL is not emulated.
- The standing goals still hold (memory `rgatk-goals`):
  - records equal to GATK's;
  - pure Rust;
  - output identical for every thread count;
  - GATK-compatible flags;
  - code only in https://github.com/teepean/rgatk, GPL-3.0-or-later;
  - no OpenJDK or jgrapht source read or ported;
  - merge to `main` when the gate is green.
- The user's CRAM stays local. Committed documents hold aggregate numbers only.

## What wgsextract-cli passes (commit e5748a3, recon §0)

```
gatk HaplotypeCaller -R ref.fa -I in.{bam,cram} [--read-index in.crai] -O <work>/raw.g.vcf.gz
     --tmp-dir DIR --sample-ploidy {1|2} [-L regions.bed | -L x.intervals]
     [--native-pair-hmm-threads N] [--native-pair-hmm-use-double-precision true]
     -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60
```

- A whole genome is almost always split by ploidy. chrM, and X/Y outside the PARs for a male,
  run at ploidy 1, each with `-L <part>/regions.bed`. Everything else runs at ploidy 2.
- wgsextract-cli then cuts and gathers the gVCFs in Python. rgatk only has to match
  `raw.g.vcf.gz` and its `.tbi`.
- `--flow-mode ADVANCED` can be combined with GVCF in wgsextract-cli. That combination belongs to
  Phase 3c (recon §1.4.6) and is rejected here, as it is today.

## Goals

1. `rgatk HaplotypeCaller` accepts:
   - `-ERC`/`--emit-ref-confidence GVCF`;
   - `-GQB`/`--gvcf-gq-bands`, where a user value replaces the default list (recon §1.1), with
     GATK's validation and messages;
   - `--floor-blocks`;
   - the GVCF-only defaults (`--indel-size-to-eliminate-in-ref-model 10`,
     `--reference-model-deletion-quality 30`).

   They take GATK's spellings, and `##GATKCommandLine` shows them as GATK does. `-ERC NONE`
   output does not change by a single byte.
2. The output is a GVCF (`.g.vcf.gz` gives BGZF plus `.tbi`; `.g.vcf` gives plain text):
   - every record and every header line except `##GATKCommandLine` equal to Mac GATK's;
   - at ploidy 1 and 2;
   - with the default bands and with wgsextract-cli's bands;
   - with and without `-L` (BED and `.intervals`);
   - for BAM and CRAM input.

   The `.tbi` indexes blocks by `END` (recon §1.8, last bullet).
3. Records are byte-identical at every `--RGATK_THREADS` value.
4. On the whole genome rgatk is faster than GATK at 10 threads, with memory no larger than
   GATK's peak footprint.

## Non-goals (plan 6)

- GenotypeGVCFs (plan 7).
- `--flow-mode` together with GVCF (Phase 3c).
- `-ERC BP_RESOLUTION`, `--dont-genotype`, multi-sample input, and `-A`/`-AX` changes beyond
  what is already accepted.
- Approach B (pre-combined blocks) unless measurement asks for it.

## Anti-goals

- Any record difference against Mac GATK on the gate corpus that is not understood and accepted
  by the user.
- Output that depends on the thread count.
- Approximating commons-math's median, Java rounding or htsjdk number formatting.
- Re-inventing an order or a tie-break that GATK defines.
- A `-ERC NONE` regression.

## Approaches considered (for handing reference records to the block writer)

- **A, chosen.** Worker threads compute every position's reference-confidence record (ref base,
  GQ, PL, DP) and every call. They send them, per region and in genomic order, to the ordered
  stage. That one thread runs GATK's `GVCFBlockCombiner` logic record by record, exactly as GATK
  does (recon §1.8).
  - It is simple to get exact, and it is one state machine that a direct oracle can test.
  - Its cost is about 3·10⁹ small records through one thread on a whole genome, estimated at
    tens of seconds against hours of total run time. Plan 6 measures it.
- **B, deferred.** Workers pre-merge each region into same-band runs. The ordered stage replays
  only the region's head site by site and joins the runs (recon §3).
  - It is faster in the ordered stage.
  - The combiner's hardest quirks (the `nextAvailableStart` drop/reset, joining an open block,
    the min-PL GQ) would then live in two places.
  - Taken up only if A's ordered stage is shown to bound the run time.
- *Run the combiner on workers per chunk.* Rejected: blocks and the deletion marker cross region
  boundaries, so chunk edges would change the output.

## Design

### Parts, each mapped to the recon

1. **CLI and header** (§1.1, §1.6).
   - Accept the GVCF arguments. Each band list item is its own argument in `##GATKCommandLine`.
   - Bands are validated when the writer is built, with GATK's messages.
   - The GVCF header variant: `##ALT NON_REF`; FORMAT `MIN_DP`, `SB`, and `PGT`/`PID`/`PS` at
     ploidy 2 only; INFO `END` and `RAW_MQandDP`; one `##GVCFBlock` line per band, in string
     order.
   - The VCF-mode INFO lines that GVCF drops are left out.
2. **Block combiner** (§1.8, §4).
   - A pure state machine over a stream of `RefSite | Variant` items. It has GATK's ref-site
     test, contiguity test, `nextAvailableStart` drop/reset, band choice from `min(GQ, 99)`,
     min-PL block GQ and `MIN_DP`.
   - The block's `DP` is the commons LEGACY median, rounded half up.
   - `--floor-blocks` output.
   - Block records carry `end = END` for the index.
3. **Reference-confidence model** (§1.4).
   - `calcGenotypeLikelihoodsOfRefVsAny` with `readsWereRealigned` and minimum base quality 6.
   - The indel-informativeness count with GATK's exact per-read cache: computed once, at the
     first position that queries it in each section; the empty-cache cases; the soft-clip/indel
     offset quirk.
   - The static indel PL cache, `getGLwithWorstGQ` (ties go to SNP), and PL/GQ with no cap until
     write time.
   - Pileups come from a fresh LIBS pass over the section's reads, re-sorted by coordinate.
4. **Region outcomes** (§1.4.1).
   - The six cases of `callRegion`. Each has its own read set:
     - inactive and no-variation regions use the finalized region, MQ/length-filtered;
     - active regions with calls are split into a left flank, the variant span and a right flank;
     - flanks use reads clipped to the flank's padding;
     - the variant span uses the realigned reads minus the poorly modelled ones;
     - the `containsCalls == false` fallback uses the whole region.
   - Inactive regions stop bypassing the worker pool in GVCF mode. A region with no reads keeps a
     fast path: one constant record per position, no pileup.
5. **NON_REF genotyping** (§1.3 steps 1-6).
   - The NON_REF likelihood is the median of the other alleles below the best one.
   - The symbolic allele gets the indel pseudocount.
   - The calling threshold is -0.0, `annotateAllSitesWithPLs` is on, and `forceKeepAllele`
     keeps every allele.
   - When NON_REF is the best genotype, the call becomes hom-ref with an all-zero PL and GQ 0.
   - `MLEAC`/`MLEAF` include NON_REF.
   - Every call records a NON_REF pseudo-deletion in the upstream-deletion queue.
   - `[REF,*,<NON_REF>]` sites are emitted.
6. **Annotations** (§1.2).
   - The GVCF set: `StrandBiasBySample` added; `ChromosomeCounts`, `FisherStrand`,
     `StrandOddsRatio` and `QualByDepth` removed.
   - Raw `RAW_MQandDP` instead of `MQ`.
   - `SB` on called genotypes only.
7. **Physical phasing** (§1.3 step 7). `phaseCalls` at ploidy 2: haplotype mapping, phase-set
   building with GATK's abandon rule, PID/PS/PGT, and GT reversal.
8. **Random generator** (§2).
   - In GVCF mode the downsampler is the only consumer, so the reader owns the generator and
     never waits on the ordered stage.
   - A mode flag in `par.rs` chosen from `-ERC` alone. `-ERC NONE` keeps today's barrier.
9. **Ordered stage** (§3).
   - The upstream-deletion queue, now also fed by the pseudo-deletions.
   - The block combiner.
   - Regions with a `Deferred` (`*`) event run their tail in order: genotype the `*` events, then
     `containsCalls`, phasing and the variant-span reference model. Their realigned reads and
     flanks travel with them from the worker.
   - Every other region arrives finished.

### Memory

A block can span tens of megabases of all-ref sequence. Its `DP` median must stay exact without
keeping one value per site, so the builder keeps a DP histogram, or something equally exact.
Region items are dropped once the combiner has consumed them. The memory goal is measured on the
whole genome.

## Verification and the accuracy gate

- **Oracles.** New jsh sections follow the existing pattern
  (`scripts/oracle/hc-*-fixtures.jsh`, hand-built SAM/FASTA from
  `scripts/gen-hc-pileup-fixtures.py`).
  - One oracle drives GATK's `GVCFWriter` directly on synthetic item streams to test the
    combiner.
  - Per-position oracles cover the reference model.
  - End-to-end fixtures run GATK HaplotypeCaller `-ERC GVCF`.
  - The recon's §6.1 lists the cases (1-26). Each part's plan task takes the cases named for it
    in recon §6.2.
- **Real-data gate**: `scripts/gate/hc-gvcf.sh`, modelled on `hc-vcf.sh`, compares records and
  header (except `##GATKCommandLine`) against GATK. It runs wgsextract-cli's exact command
  shape, `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60` with a BED `-L`, on:
  - user CRAM chr20, ploidy 2;
  - user CRAM X non-PAR, ploidy 1;
  - user CRAM MT, ploidy 1;
  - UG chr20 10 Mb, ploidy 2;
  - one default-bands case;
  - the whole genome at ploidy 2.

  Each runs at 1 and 10 threads, and the records must be `cmp`-identical across thread counts.
  GATK's whole-genome GVCF run takes most of a day, so it starts in the background as soon as
  the gate script exists.
- **No regression**: every existing `-ERC NONE` gate and golden stays green.
- **Timings**: on an idle machine, as in plan 5. The ordered stage's share of the run time is
  reported, to decide between A and B.

## Calls I made (correct me if wrong)

- `--floor-blocks` is supported. wgsextract-cli never passes it, but it is a cheap and exact
  part of the combiner, and GATK-compatible flags are a standing goal.
- `-ERC BP_RESOLUTION` stays rejected. wgsextract-cli never uses it.
- Physical phasing is ported in full. Its tags survive GenotypeGVCFs into the final VCF, so
  skipping it would break "same output".
- The thread flag works as in plan 5 (N workers, plus the reader and the ordered stage).
- The gate adds MT at ploidy 1, because it is the partition every wgsextract-cli run has.

## Left to the builder

- Crate and module layout inside `rgatk-hc` (for example `refmodel/`, `gvcf/`, `phasing.rs`).
- The item and record types sent to the ordered stage, and their compact encoding.
- How the DP median is kept exact (a histogram or something equivalent).
- Task order inside plan 6. The recon's §6.2 order is a reasonable default.
