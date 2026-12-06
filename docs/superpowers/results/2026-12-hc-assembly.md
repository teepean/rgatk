# HaplotypeCaller plan 3 results: local assembly, haplotypes and trimming

Date: 2026-12-06. rgatk at the commit that adds this file; GATK 4.6.2.0 (htsjdk 4.2.0, Java 17,
GKL not loaded, so `SmithWatermanJavaAligner`), normal mode, `GATK_XMX=16g`.

## Verdict

- **Golden gate: PASS.** 24 GATK oracle cases in `tests/fixtures/hc/assembly_cases.tsv`;
  `crates/rgatk-hc/tests/assembly_golden.rs` gives a byte-identical
  `--debug-assembly-region-state` file and identical bamout haplotype records for every case.
- **Real-data assembly gate: PASS on all 4 runs.** chr20, X non-PAR, X PAR and the Ultima 10 Mb
  run give a byte-identical state file (every assembled region's reads and untrimmed
  haplotypes) and identical haplotype records (trimmed haplotypes, positions, CIGARs, hash codes,
  callable spans). Two runs use GATK with `-AX QualByDepth` (see the plan-5 RNG interleaving
  below); the default chr20 run, also recorded, differs only in the 2 regions that hold the
  only downsampled read start.
- **No assembly fix was needed.** Every golden case and every real-data region matched on the
  first run of the Task 1-8 code.
- **Speed:** rgatk finds and assembles every region of chr20 of a private whole-genome CRAM in
  102 s single-threaded, and the deep Ultima 10 Mb run in 76 s. GATK's times are for the full
  HaplotypeCaller run (PairHMM, genotyping, bamout), so they bound GATK's assembly work from
  above; they are not a like-for-like comparison.

## What is compared

`rgatk-hc-regions` gains `--debug-assembly-region-state FILE` and `--haplotypes-out FILE`; with
either, every active region with reads goes through `callRegion` up to genotyping
(`rgatk_hc::assembly_out::AssemblyWriter`: finalisation, read-threading assembly with k-mer
escalation, k-best haplotypes, SW alignment to the reference, events, trimming, read stubs and
`filterNonPassingReads`).

- **State file:** GATK's `--debug-assembly-region-state`, byte for byte. For every region that
  reaches assembly: the span, the region's reads before finalisation (name and SAM flags), the
  number of untrimmed haplotypes and their bases in Java `String` order.
- **Haplotype records:** GATK's `-bamout` with `--bam-writer-type ALL_POSSIBLE_HAPLOTYPES`, read
  group `ArtificialHaplotypeRG`: one row per trimmed haplotype of each region that reaches
  genotyping, `HC_<counter>_<index> \t contig \t pos \t cigar \t MAPQ \t HC:i \t CR:Z \t bases`,
  in counter order (the counter is global over the run, as GATK's `uniqueNameCounter`).

## Golden cases (`tests/golden/hc/assembly/`)

Fixtures are written by `scripts/oracle/make-hc-region-fixtures.py` (deterministic) on a
reference whose 10-mers are unique except for designed repeats; GATK's outputs per case are
`<case>.{exit,state,haplotypes.tsv}` from `scripts/oracle/make-hc-assembly-cases.sh`.

| Case (ploidy 1 and 2) | Assembled | Haplotypes | Ref only | Escalated | No variation | Genotyped | Records | What it covers |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| snv_indel | 11 | 33 | 0 | 0 | 0 | 11 | 33 | het/hom SNPs, adjacent SNPs, 1-20 bp insertions and deletions, multi-allelic SNP and indel sites, SNP next to a deletion |
| str | 5 | 10 | 0 | 3 | 0 | 5 | 10 | indels in tandem repeats: non-unique reference k-mers at 10, at 10 and 25 (escalation to 35), up to 75 (k=85, last attempt); graph cycles at 10, and at 10 and 25 (escalation) |
| softclip | 6 | 11 | 1 | 0 | 2 | 4 | 8 | soft clips at either end, low-quality tails, all-low-quality reads dropped in finalisation, a deletion shown as a soft clip |
| pairs | 4 | 8 | 0 | 0 | 0 | 4 | 8 | overlapping mates (quality correction), fragments reading into the adaptor, mates on another contig, unmapped mates |
| edge | 4 | 12 | 0 | 0 | 0 | 4 | 12 | variants within 100 bp of both contig ends (padding clipped, haplotype at position 1) |
| ns | 3 | 11 | 0 | 0 | 0 | 3 | 11 | N runs and single Ns in the reference, N bases in reads |
| dense_haps | 3 | 289 | 0 | 0 | 0 | 3 | 189 | more than 128 paths (the haplotype cap; 129 untrimmed, deduplicated by trimming) and exactly 128 |
| synthetic | 9 | 271 | 0 | 0 | 0 | 9 | 148 | plan-2 fixture: both contigs, a dense SNP run (113 records in one region), soft clips, downsampling |
| pileup | 11 | 31 | 3 | 0 | 5 | 6 | 19 | plan-2 fixture: events outside the active span, reference-only assemblies |
| adaptor | 2 | 2 | 2 | 0 | 2 | 0 | 0 | plan-2 fixture: assemblies to the reference alone (empty record list) |
| iupac | 2 | 8 | 0 | 0 | 0 | 2 | 8 | plan-2 fixture: IUPAC and lowercase reference and reads |
| snv_indel.cram (ploidy 2) | 11 | 33 | 0 | 0 | 0 | 11 | 33 | CRAM 3.0 input |
| snv_indel.bed (ploidy 2) | 6 | 18 | 0 | 0 | 0 | 6 | 18 | BED `-L` cutting regions at the interval edges |

Ploidy 1 and 2 give identical goldens for every fixture (the same regions are active).
Mutation checks: reversing the haplotype sort, or starting the record counter at 0, each fail
the golden test.

## Real-data gate (`scripts/gate/hc-assembly.sh`)

Inputs stay in the git-ignored `data/`. Three runs use a private whole-genome Ultima CRAM
(`MyHeritage_full_sequencing.cram`, GRCh37 hs37d5); only aggregate numbers from it are reported
here. GATK ran HaplotypeCaller with `--debug-assembly-region-state`, `-bamout` and
`--bam-writer-type ALL_POSSIBLE_HAPLOTYPES` (the five GATK runs concurrently, on a 10-core
Apple M5, 32 GB); rgatk ran `rgatk-hc-regions` (release build, one thread) afterwards, one run at
a time on the idle machine. The X partitions are plan 2's: the non-PAR body of X at ploidy 1,
the rest (GRCh37 PAR1 X:60,001-2,699,520 and PAR2 X:154,931,044-155,260,560, extended to the
contig ends) at ploidy 2.

| Run | Reference, input | Ploidy, `-L` | GATK extra | Assembled | Haplotypes | Ref only | Escalated | No variation | Genotyped | Records | Result | GATK (full HC) | rgatk |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|---|
| wgs.chr20 | GRCh37, private WGS CRAM | 2, `-L 20` | `-AX QualByDepth` | 215,814 | 341,123 | 173,801 | 6,584 | 183,792 | 32,022 | 92,543 | **PASS** | 404 s, 1,685 MiB | 101.8 s, 368 MiB |
| wgs.chr20 (default) | same | same | none | 215,814 | 341,123 | | | | | 92,546 (GATK) | 2 regions differ (plan 5) | 469 s, 1,701 MiB | 101.5 s, 312 MiB |
| wgs.xnonpar | GRCh37, private WGS CRAM | 1, X outside the PARs | `-AX QualByDepth` | 373,358 | 420,012 | 341,114 | 8,708 | 348,523 | 24,835 | 57,273 | **PASS** | 585 s, 1,448 MiB | 106.7 s, 679 MiB |
| wgs.xpar | GRCh37, private WGS CRAM | 2, X PARs to the contig ends | none | 9,283 | 16,691 | 6,759 | 1,442 | 7,355 | 1,928 | 5,827 | **PASS** | 20.7 s, 1,211 MiB | 10.8 s, 491 MiB |
| ug10mb | GRCh38, Ultima HG002 BAM (deep) | 2, chr20:1-10,000,000 | none | 24,185 | 154,484 | 2,801 | 1,017 | 4,478 | 19,707 | 86,569 | **PASS** | 542 s, 2,129 MiB | 75.6 s, 147 MiB |

Columns: *Assembled* = regions reaching assembly (active, with reads); *Haplotypes* = untrimmed
haplotypes, reference included; *Ref only* = regions assembling to the reference alone;
*Escalated* = regions whose first-round k-mer sizes (10, 25) all failed, so 35, 45, ... were
tried; *No variation* = regions with no assembled event in the active span (trimming stops
them); *Genotyped* = trimmed regions reaching genotyping (on these data every trimmed region
kept reads and variation); *Records* = bamout haplotype records.

Timings are wall clock (`/usr/bin/time -l`), peak RSS is the maximum resident set size. rgatk's
time includes the region front end (plan 2: 16 s for chr20) and reading the reference to check
its MD5s. GATK's include PairHMM, genotyping and writing the bamout, and ran five at a time.
A profile of the deep Ultima run shows the Smith-Waterman alignment of haplotypes as the
largest cost; the read-stub and read-filter removal (`Vec::contains`) does not appear in it, so
nothing was changed for speed.

### The plan-5 RNG interleaving (not an assembly difference)

GATK's `PositionalDownsampler` and `QualByDepth.fixTooHighQD` (a `nextGaussian` for every call
with QD >= 35) draw from the same random generator; rgatk makes no calls, so its generator is at
the seed state at every downsampled read start, while GATK's has moved by every earlier fix-up
(plan 2's results). The downsampler then keeps the same number of reads, but not the same reads.

- **chr20 (default run):** chr20 has one downsampled read start, after about 19,000 calls (each
  with a QD of 35 or more makes a draw). The 2 regions holding its reads list different reads in the
  state file, and their assemblies differ (GATK writes 3 more haplotype records); every other
  region of the 215,814, and every other record, is
  identical. GATK rerun with `-AX QualByDepth` (no QD, so no fix-up draws) is byte-identical to
  rgatk over the whole chromosome, these 2 regions included.
- **X non-PAR:** run with `-AX QualByDepth` from the start, as plan 2 showed that its single
  downsampled start moves 2 region boundaries in the default run. The flag changes
  GATK's output only through the random-number interleaving (no QD fix-up draws), which is what
  makes GATK's downsampling choices match rgatk's; assembly code paths are unaffected.

Plan 5 replays GATK's QD draws; until then the gate uses `-AX QualByDepth` where a downsampled
start follows calls.

## GATK nondeterminism found

None found. The goldens were generated twice with identical results (Task 9 Step 1); the
real-data GATK runs were each run once, and their comparisons need no tolerance.

## Known differences

Only the plan-5 RNG interleaving above. Carried from plan 2: the read-pull watermark does not
emulate `IntervalAlignmentContextIterator`'s lookahead (matters only for plan 5), and a malformed
read lying only past the last interval locus is not reported (GATK throws).

## Reproduce

    scripts/oracle/make-hc-assembly-cases.sh             # goldens (GATK)
    cargo test -p rgatk-hc --test assembly_golden
    scripts/gate/hc-assembly.sh INPUT REF [PLOIDY] [-L x]... [OUTDIR]
    #   GATK_EXTRA='-AX QualByDepth' for GATK-only arguments; GATK_ONLY=1 to run GATK alone
    #   (e.g. several concurrently); SKIP_GATK=1 to reuse GATK's outputs and time rgatk alone.

`scripts/oracle/make-hc-region-cases.sh` (plan 2) now deletes only its own fixtures' inputs on a
full run, so the assembly inputs in `tests/golden/hc/inputs/` survive it.
