# rgatk

A pure Rust port of the GATK 4.6.2.0 / Picard 3.4.0 tools that
wgsextract-cli uses, in one executable (`rgatk`,
also runnable as `gatk` or `picard` through a symlink). The goal is the same results as GATK, with
no Java or C library dependency, using every core.

## Status

| Tool | State |
|---|---|
| `MarkDuplicates` (flow mode, BAM and CRAM) | **Done.** Same duplicate flags, records and metrics as GATK on the test corpus and real Ultima data; GATK/Picard command lines accepted. |
| `HaplotypeCaller` (normal mode, VCF) | **Done.** `rgatk HaplotypeCaller` runs normal mode (see Usage). The whole normal-mode pipeline is built and gives GATK's VCF: the same header (apart from `##GATKCommandLine`) and the same records (plans 1–4; the BGZF and `.tbi` bytes are not reproduced). It covers the Java-behaviour layer (`rgatk-java`), the read pipeline and assembly-region cutting, and local assembly. It also covers the PairHMM read likelihoods, genotyping (QUAL, genotypes, the spanning-deletion queue), the default annotations and VCF/BGZF output. Plan 5 added threads (`--RGATK_THREADS`) with GATK's exact random-number order. The real-data gate passed at 1, 2, 3 and 10 threads on 6 cases, the whole genome included (1,777,261 identical records; rgatk 3,927 s at 10 threads against GATK's 18,962 s, peak footprint 974 MiB against 4,078 MiB; timings on a shared machine): `docs/superpowers/results/2026-12-hc-threads-gate.md`. Flow mode: next row. |
| `HaplotypeCaller --flow-mode ADVANCED` (Ultima flow-based reads, VCF) | **Done.** The Mac and Linux gates pass. `rgatk HaplotypeCaller --flow-mode ADVANCED` (see Usage) runs GATK's flow mode: the mode's option values with GATK's precedence, the flow read front end (`tp` reads, and legacy `kr`/`ti` reads as GATK reads them), the flow likelihood engine with read disqualification, the adaptive pruner, homopolymer uncollapsing (`XC`), allele filtering (`ASSEMBLED_HAPS`, `FILTERED_HAPS`, `SUSP_NOISY_ADJACENT_TP_VARIANT`) and FRD genotyping (plans 3c-1a and 3c-1b). On the synthetic Ultima goldens the VCF equals GATK's, header and records, at 1, 2, 3 and 8 threads (31 cases, 130 records), and GATK's errors on bad flow input are reproduced. On real Ultima data (Mac gates, 1 and 10 threads) the header and records equal GATK's: the 10 Mb BAM and its CRAM copy (18,081 records each) and a 500 kb ploidy-1 run with `--flow-filter-alleles false` (200 records); rgatk took 35.6 s at 10 threads against GATK's 328 s on the 10 Mb BAM. At `--sample-ploidy 1` with allele filtering GATK stops; rgatk runs the filter at ploidy 2 and everything else at ploidy 1, with a header note (`##rgatkNote=<ID=FlowModePloidy1,...>`) and a warning, and its indirect gate passed on the 10 Mb BAM (7,205 records, identical at 1, 2, 3, 8 and 10 threads; the filter's outcome equal to the ploidy-2 run's in every region). On Linux (Ryzen 9 9950X, 32 threads) the full Ultima chromosome 20 BAM (127,067 records) and CRAM (127,022 records) also equal GATK's, header and records, at 1 and 32 threads. Results: `docs/superpowers/results/2026-12-hc-flow-vcf.md`. `-ERC GVCF` with flow mode: next row. Not ported: `--flow-mode STANDARD`. |
| `HaplotypeCaller --flow-mode ADVANCED -ERC GVCF` (Ultima flow-based reads, wgsextract-cli's gVCF) | **Done.** The Mac and Linux gates pass. `rgatk HaplotypeCaller --flow-mode ADVANCED -ERC GVCF` (see Usage) runs GATK's reference-confidence model with its flow flags (the original soft-clip span, the flow deletion quality), `<NON_REF>` with FRD, the alleles that allele filtering removes going into reference blocks, and the flow gVCF header (`XC`, and with allele filtering `ASSEMBLED_HAPS`, `FILTERED_HAPS`, `SUSP_NOISY_ADJACENT_TP_VARIANT`) (plan 3c-2). On the synthetic Ultima goldens the gVCF equals GATK's, header and records, at 1, 2, 3 and 8 threads (30 flow cases, 2,880 records). On real Ultima data (Mac gates, 1 and 10 threads) the header and records equal GATK's on the 10 Mb BAM and its CRAM copy, with wgsextract-cli's bands (199,645 records) and with the default bands (1,118,454), and on a 500 kb ploidy-1 run with `--flow-filter-alleles false` (2,651 records); rgatk took 39.6 s at 10 threads against GATK's 422.9 s on the 10 Mb BAM. At `--sample-ploidy 1` with allele filtering rgatk runs with its note as in VCF mode (indirect gate passed, 50,359 records, identical at 1, 2, 3, 8 and 10 threads). On Linux (Ryzen 9 9950X) the full Ultima chromosome 20 BAM (1,408,835 records) and CRAM (1,408,782 records) equal GATK's, header and records, at 1 and 32 threads, byte-identical across thread counts (rgatk 120.5 s at 32 threads against GATK's 1,877.7 s). GenotypeGVCFs on the flow gVCFs equals GATK's on the Mac (10 cases, 1 and 10 threads) and on Linux at 1 and 32 threads (127,031 and 127,024 records). No pruner divergence had to be accepted. Results: `docs/superpowers/results/2026-12-hc-flow-gvcf.md`. |
| `HaplotypeCaller -ERC GVCF` (wgsextract-cli's gVCF) | **Done.** `rgatk HaplotypeCaller -ERC GVCF` (see Usage) gives GATK's GVCF: the same header (apart from `##GATKCommandLine`) and the same records, reference blocks included, at any thread count (plan 6). It covers the reference-confidence model, `<NON_REF>` genotyping and annotations, the block combiner with `-GQB` bands and `--floor-blocks`, physical phasing and the spanning-deletion queue. Checked on 89 synthetic goldens and 71.2 million real-data records, the whole genome included (`docs/superpowers/results/2026-12-hc-gvcf-gate.md`). Ploidy 1 and 2 only. |
| `GenotypeGVCFs` (single-sample HaplotypeCaller gVCF) | **Done.** `rgatk GenotypeGVCFs` / `gatk GenotypeGVCFs` (see Usage) gives GATK's VCF from a single-sample HaplotypeCaller gVCF: the same header (apart from its own `##GATKCommandLine`) and the same records, at any thread count (plan 7). It covers the merger, re-genotyping, the spanning-deletion queue across records, the annotations with the QD fix-ups in GATK's random-number order, and GATK's errors. Checked on the synthetic oracle goldens at 1, 2, 3 and 8 threads and on 6 real-data gVCFs at 1 and 10 threads, the whole genome included (1,777,249 identical records; rgatk 5.5 s at 10 threads against GATK's 130 s): `docs/superpowers/results/2026-12-ggvcf-gate.md`. Tested at ploidy 1 and 2; not ported: multi-sample input, `gendb://`, `-all-sites` and the interval options. |

What "checked against GATK" means for HaplotypeCaller so far:

- **Java behaviour** (`crates/rgatk-java`): `Math.log10`/`pow`/`exp`/`log`/`log1p` (fdlibm),
  `java.util.Random`, `HashMap`/`HashSet` iteration order, `PriorityQueue` tie order,
  `Double.toString`/`String.format`, and the Apache Commons Math pieces GATK uses: bit-identical
  to the JVM on millions of generated inputs.
- **Assembly regions**: identical to GATK's `--assembly-region-out` on 38 synthetic cases and on
  real data: a private Ultima whole-genome CRAM (GRCh37, about 2.5x; chr20 and both X
  partitions) and the public Ultima HG002 chr20:1-10 Mb (GRCh38, about 30–40x). See
  `docs/superpowers/results/2026-12-hc-regions.md`.
- **Local assembly**: each stage (clipping, Smith-Waterman, the assembly graphs, k-best
  haplotypes, events, trimming) equals GATK's own Java classes on tens of thousands of generated
  cases; the haplotypes of 3,000 generated regions equal GATK's `assembleReads` and trimming. The
  real-data assembly gate (GATK `--debug-assembly-region-state` and `-bamout`, compared on the
  per-region assembly state and every haplotype record) **passed** on all 24 goldens and 4 real-data
  runs (private WGS CRAM chr20, X outside the PARs, X PARs; Ultima HG002 chr20:1-10 Mb). See
  `docs/superpowers/results/2026-12-hc-assembly.md`.
- **Calls (VCF)**: read likelihoods, realignment, genotype likelihoods, calling and each
  annotation equal GATK's own Java classes on tens of thousands of generated cases.
  - The VCF record gate compares GATK's VCF with default annotations: the same header (apart
    from `##GATKCommandLine`) and the same records. It **passed** on all 39 synthetic goldens.
  - It also passed on 4 real-data runs: the private WGS CRAM's chr20, X outside the PARs at
    ploidy 1 and the X PARs, and Ultima HG002 chr20:1-10 Mb. That is 90,455 identical records,
    including those at downsampled read starts, where GATK's downsampler and QD fix-up share
    one random generator.
  - See `docs/superpowers/results/2026-12-hc-vcf.md`.
- **GVCF (`-ERC GVCF`)**: the GVCF gate compares GATK's `-ERC GVCF` output, header (apart from
  `##GATKCommandLine`) and every record, blocks included. It **passed** on all 89 synthetic
  goldens at 1, 2, 3 and 8 threads, and on 5 real-data runs (the private WGS CRAM's chr20 at
  ploidy 2, X outside the PARs and MT at ploidy 1; Ultima HG002 chr20:1-10 Mb with
  wgsextract-cli's bands and with GATK's default bands): 12,484,266 identical records, the same at
  every thread count. The whole genome at ploidy 2 (10 threads) passed with 58,749,130 identical
  records. See
  `docs/superpowers/results/2026-12-hc-gvcf-gate.md`.
- **Output files**: the type follows the `-O` name as htsjdk and GATK decide it: `.gz`, `.gzip`,
  `.bgz`, `.bgzf` give BGZF with a `.tbi`; `.bcf` is refused (rgatk writes no BCF); any other name
  is plain VCF text (as GATK, which defaults to VCF with a warning). Ruling: GATK also writes a
  Tribble `.idx` beside a plain `.vcf`; rgatk does not (wgsextract-cli writes `.vcf.gz`). The
  output is written to a hidden temporary file beside it and moved into place only when the run
  succeeded, so an error or Ctrl-C leaves no partial file and an existing output (and its `.tbi`)
  stays (the `.tbi` is moved first; only if the final move of the VCF itself then fails, the new
  `.tbi` is removed and the earlier one is gone too); an `-O` that exists and is not a regular file (`/dev/stdout`, a pipe) is written directly.
  With the index off, a `.tbi` left by an earlier run is not touched or removed (as GATK, which
  just does not write one). Known
  difference: GATK calls a reads file with several samples; rgatk refuses it (one sample).

Developer tool for the gates (not the final CLI): `rgatk-hc-regions -R ref.fa -I in.cram -L x
[--sample-ploidy N] [-O out.vcf.gz] [-AX QualByDepth] [--assembly-region-out regions.igv]
[--debug-assembly-region-state state.txt] [--haplotypes-out haplotypes.tsv]`.

## Benchmarks

Apple M5 (10 cores), 32 GB RAM, macOS; GATK 4.6.2.0 on OpenJDK 17 (`-Xmx16g`). Wall time,
median of 3 runs where marked. rgatk's output is identical for any thread count.

Linux x86-64 (Ryzen 9 9950X, 16 cores / 32 threads, against GATK with GKL):
`docs/superpowers/results/2026-12-linux.md`. MarkDuplicates is 9.9–11.9x faster than GATK there
with identical output. HaplotypeCaller records are identical to the Mac (no-GKL) GATK on every gate,
so rgatk gives the same calls on both platforms; GATK with GKL itself differs from them in a few
records.

**MarkDuplicates** (`docs/superpowers/results/2026-12-markdup-cram.md`):

| Workload | GATK | rgatk, 1 thread | rgatk, all cores | Peak RSS GATK / rgatk |
|---|---:|---:|---:|---:|
| Whole genome CRAM → BAM (32.7M records) | 397.5 s | 369.1 s | **66.7 s** (6.0x) | 5455 / 2532 MiB |
| Whole genome CRAM → CRAM | 608.7 s | 391.8 s | **74.6 s** (8.2x) | 5171 / 2809 MiB |
| chr20 BAM → BAM (10.1M records) | 112.7 s | 129.5 s | **21.9 s** (5.1x) | 4638 / 661 MiB |
| chr20:1-10 Mb BAM → BAM (1.4M records) | 16.9 s | 17.4 s | **2.9 s** (5.8x) | 5722 / 186 MiB |

**HaplotypeCaller assembly regions** (`docs/superpowers/results/2026-12-hc-regions.md`). rgatk's
region front end (reads, filters, downsampling, pileups, activity, region cutting), one thread,
against a full GATK HaplotypeCaller run. GATK's time includes calling, so this is not a like-for-like
speed-up; it shows the front end is not a bottleneck:

| Run | Regions | GATK HaplotypeCaller (full) | rgatk regions, 1 thread |
|---|---:|---:|---:|
| Private WGS CRAM, chr20 | 474,146 | 1155 s, 968 MiB | 16.2 s, 253 MiB |
| Private WGS CRAM, X outside the PARs (ploidy 1) | 965,306 | 1978 s, 1062 MiB | 21.6 s, 522 MiB |
| Ultima HG002 chr20:1-10 Mb (~30–40x) | 63,187 | 554 s, 595 MiB | 16.9 s, 73 MiB |

**HaplotypeCaller assembly** (`docs/superpowers/results/2026-12-hc-assembly.md`). rgatk's front end
plus local assembly (`rgatk-hc-regions`, one thread, release build, including the reference MD5
check) against a full GATK HaplotypeCaller run with `--debug-assembly-region-state` and
`-bamout`. Not like-for-like: GATK's time includes PairHMM, genotyping and writing the bamout, and
the five GATK runs were executed concurrently (5 JVMs on 10 cores), so its times are inflated;
rgatk ran one at a time on the idle machine. Peak RSS is for the same runs:

| Run | Assembled regions | GATK HaplotypeCaller (full) | rgatk assembly, 1 thread |
|---|---:|---:|---:|
| Private WGS CRAM, chr20 (`-AX QualByDepth`) | 215,814 | 404 s, 1,685 MiB | 101.8 s, 368 MiB |
| Private WGS CRAM, X outside the PARs (ploidy 1, `-AX QualByDepth`) | 373,358 | 585 s, 1,448 MiB | 106.7 s, 679 MiB |
| Private WGS CRAM, X PARs (ploidy 2) | 9,283 | 20.7 s, 1,211 MiB | 10.8 s, 491 MiB |
| Ultima HG002 chr20:1-10 Mb (~30–40x) | 24,185 | 542 s, 2,129 MiB | 75.6 s, 147 MiB |

**HaplotypeCaller, VCF** (`docs/superpowers/results/2026-12-hc-vcf.md`). The whole normal-mode
pipeline (`rgatk-hc-regions -O`, one thread, release build, not yet optimised) against GATK
HaplotypeCaller with default arguments. The output is identical. The four GATK runs were executed
concurrently, which inflates GATK's times; rgatk ran one at a time on the idle machine:

| Run | Records | GATK HaplotypeCaller | rgatk, 1 thread |
|---|---:|---:|---:|
| Private WGS CRAM, chr20 | 38,092 | 372 s, 2,258 MiB | 146 s, 212 MiB |
| Private WGS CRAM, X outside the PARs (ploidy 1) | 25,993 | 477 s, 1,472 MiB | 124 s, 483 MiB |
| Private WGS CRAM, X PARs (ploidy 2) | 2,784 | 19.2 s, 1,268 MiB | 11.9 s, 478 MiB |
| Ultima HG002 chr20:1-10 Mb (~30–40x) | 23,586 | 441 s, 922 MiB | 375 s, 153 MiB |

These are one-thread runs from plan 4; since plan 5, `--RGATK_THREADS` runs the regions on all
cores with the same records (the GVCF table below has 10-thread times).

**HaplotypeCaller, normal mode** (`docs/superpowers/results/2026-12-hc-threads-gate.md`). VCF with
default annotations. All timings were measured while other jobs ran on the machine, so they are
conservative. Peak footprint is macOS's "peak memory footprint" (max RSS overcounts):

| Run | GATK | rgatk, 1 thread | rgatk, 10 threads | Peak footprint GATK / rgatk (10 threads) |
|---|---:|---:|---:|---:|
| Private WGS CRAM, whole genome (1,777,261 records) | 18,962 s | 11,187 s | **3,927 s** (4.8x) | 4,078 / 974 MiB |
| Private WGS CRAM, chr20 (38,092 records) | 372 s (328 s alone) | 155 s | **35.1 s** (10.6x) | 3,845 / 428 MiB |
| Ultima HG002 chr20 (~30-40x, 162,958 records) | 5,578 s | 5,974 s | **1,519 s** (3.7x) | 2,770 / 261 MiB |

**HaplotypeCaller, flow mode, VCF** (`docs/superpowers/results/2026-12-hc-flow-vcf.md`).
`--flow-mode ADVANCED` on Ultima reads, VCF; the header and records are identical to GATK's at every
thread count. Mac: wall time and peak memory footprint, idle machine. Linux: GATK with
`-XX:-UseLibmIntrinsic` (the truth), wall time and max RSS, idle machine:

| Run | Records | GATK HaplotypeCaller | rgatk, 1 thread | rgatk, all threads |
|---|---:|---:|---:|---:|
| Mac, Ultima HG002 chr20:1-10 Mb BAM (~30-40x) | 18,081 | 328.2 s, 1,211 MiB | 200.9 s, 188 MiB | **35.6 s** (9.2x), 282 MiB (10 threads) |
| Linux, Ultima HG002 chr20 BAM | 127,067 | 1,523.8 s, 2,952 MiB | 1,313.4 s, 314 MiB | **111.1 s** (13.7x), 1,996 MiB (32 threads) |
| Linux, Ultima HG002 chr20 CRAM | 127,022 | 1,592.0 s, 2,816 MiB | 1,339.1 s, 380 MiB | **128.3 s** (12.4x), 2,139 MiB (32 threads) |

**HaplotypeCaller, flow mode, GVCF** (`docs/superpowers/results/2026-12-hc-flow-gvcf.md`).
`--flow-mode ADVANCED -ERC GVCF` on Ultima reads; the header and records are identical to GATK's.
Mac: wall time and peak memory footprint, idle machine, wgsextract-cli's bands. Linux: GATK with
`-XX:-UseLibmIntrinsic` (the truth), wall time and max RSS, idle machine, default bands:

| Run | Records | GATK | rgatk, 1 thread | rgatk, all threads |
|---|---:|---:|---:|---:|
| Mac, Ultima HG002 chr20:1-10 Mb BAM (~30-40x), HaplotypeCaller | 199,645 | 422.9 s, 1,663 MiB | 222.0 s, 216 MiB | **39.6 s** (10.7x), 385 MiB (10 threads) |
| Linux, Ultima HG002 chr20 BAM, HaplotypeCaller | 1,408,835 | 1,877.65 s, 3,011 MiB | 1,631.43 s, 326 MiB | **120.52 s** (15.6x), 2,469 MiB (32 threads) |
| Linux, Ultima HG002 chr20 CRAM, HaplotypeCaller | 1,408,782 | 2,043.65 s, 3,855 MiB | 1,684.18 s, 386 MiB | **133.91 s** (15.3x), 2,592 MiB (32 threads) |
| Linux, GenotypeGVCFs on the BAM gVCF | 127,031 | 9.24 s, 1,393 MiB | 2.24 s, about 10 MiB | **0.54 s** (17.1x), 326 MiB (32 threads) |
| Linux, GenotypeGVCFs on the CRAM gVCF | 127,024 | 9.39 s, 1,332 MiB | 2.21 s, about 10 MiB | **0.49 s** (19.2x), 345 MiB (32 threads) |

**HaplotypeCaller, GVCF** (`docs/superpowers/results/2026-12-hc-gvcf-gate.md`). `-ERC GVCF` with
wgsextract-cli's bands (`-GQB 10 -GQB 20 -GQB 30 -GQB 60`); the output is identical. Provisional:
measured while other jobs (a GATK JVM and a single-threaded rgatk run) shared the machine; wall
time and peak memory footprint. The whole genome's 1-thread run will be done on Linux:

| Run | Records | GATK HaplotypeCaller | rgatk, 1 thread | rgatk, 10 threads |
|---|---:|---:|---:|---:|
| Private WGS CRAM, chr20 | 1,341,415 | 417 s, 1,962 MiB | 190 s, 212 MiB | **43 s**, 942 MiB |
| Private WGS CRAM, X outside the PARs (ploidy 1) | 9,463,757 | 568 s, 2,985 MiB | – | **49 s**, 1,272 MiB |
| Private WGS CRAM, MT (ploidy 1) | 28 | 342 s, 559 MiB | 353 s, 37 MiB | **104 s**, 133 MiB |
| Ultima HG002 chr20:1-10 Mb (~30–40x) | 309,193 | 519 s, 1,079 MiB | 599 s, 87 MiB | **97 s**, 267 MiB |
| Private WGS CRAM, whole genome | 58,749,130 | 22,580 s, 5,581 MiB | – | **2,941 s** (7.7x), 2,535 MiB |

**HaplotypeCaller, after the performance work** (`docs/superpowers/results/2026-12-hc-performance.md`).
Helpers for heavy regions, a memory-bounded read window and a BGZF writer pipeline, on top of the
vectorised PairHMM. The output is identical to GATK's. Measured on the Mac (10 cores) while other
jobs ran on the machine, so conservative; rgatk at 10 threads, peak memory footprint:

| Run | GATK | rgatk, 10 threads |
|---|---:|---:|
| VCF, private WGS CRAM, whole genome | 18,962 s, 4,078 MiB | **1,426 s** (13.3x), 1,051 MiB |
| VCF, Ultima HG002 chr20 | 5,578 s, 2,770 MiB | **412 s** (13.5x), 215 MiB |
| VCF, private WGS CRAM, chr20 | 372 s, 3,845 MiB | **26.3 s**, 410 MiB |
| GVCF, private WGS CRAM, whole genome | 22,580 s, 5,581 MiB | **1,701 s** (13.3x), 1,729 MiB |
| GVCF, private WGS CRAM, X outside the PARs | 568 s, 2,985 MiB | **32.8 s**, 757 MiB |
| GVCF, private WGS CRAM, chr20 | 417 s, 1,962 MiB | **27.9 s**, 590 MiB |

On Linux x86-64 (Ryzen 9 9950X, 32 threads, idle box) the Ultima chr20 VCF takes **179.2 s**, 671 MiB
(GATK with GKL: 1,039 s), against 245.7 s before the performance work.

**GenotypeGVCFs** (`docs/superpowers/results/2026-12-ggvcf-gate.md`). On the plan-6 GATK gVCFs;
the output is identical to GATK's. Measured on the Mac with no other JVM or build running (a shared
desktop machine); rgatk the median of 3 runs, GATK one run; wall time and peak memory footprint:

| Run | Records | GATK GenotypeGVCFs | rgatk, 1 thread | rgatk, 10 threads |
|---|---:|---:|---:|---:|
| Private WGS CRAM, whole genome (58.7 M gVCF records) | 1,777,249 | 130.1 s, 1,297 MiB | 22.6 s, 30 MiB | **5.49 s** (23.7x), 55 MiB |
| Private WGS CRAM, chr20 | 38,092 | 8.68 s, 1,238 MiB | 0.54 s, 4 MiB | **0.15 s**, 25 MiB |

## Usage (MarkDuplicates)

Build (Rust toolchain from `rust-toolchain.toml`; no C or Java toolchain needed):

    export PATH="$HOME/.cargo/bin:$PATH"
    cargo build --release -p rgatk      # binary: target/release/rgatk

The command line wgsextract-cli uses for GATK works unchanged with `rgatk` in place of `gatk`:

    rgatk MarkDuplicates -I sorted.bam -O out.bam -M metrics.txt --TMP_DIR tmpdir \
      --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true \
      --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0

**CRAM.** The input may be a coordinate-sorted BAM or CRAM (3.0 or 3.1, detected by content); the
output is CRAM 3.0 when `-O` ends in `.cram`, otherwise BAM (SAM output is refused). CRAM input or
output needs the reference with `-R` / `--REFERENCE_SEQUENCE`, as in GATK:

    rgatk MarkDuplicates -I sample.cram -R hs37d5.fa -O out.cram -M metrics.txt ...

rgatk never downloads a reference. With CRAM, an `@SQ` whose `LN` or `M5` disagrees with the FASTA,
or that has an `M5` but is not in the FASTA, stops rgatk before it writes anything. A `.fai` beside
the FASTA is used; without one rgatk indexes the FASTA in memory (GATK needs the `.fai` for CRAM).

**GATK and Picard command lines.** Every GATK 4.6.2.0 / Picard 3.4.0 MarkDuplicates option is
accepted in GATK syntax (`--NAME value`, `--NAME=value`, short names such as `-I`, `-PG_NAME`,
`--arguments_file`) and Picard syntax (`NAME=value`). An option either has the same effect as in
GATK, has no effect on the output in flow mode (and is accepted), is a performance knob (accepted
and ignored), or is refused by name unless it is at its default; nothing that would change the
output is silently ignored. Run under the name `gatk` or `picard` (a symlink or copy), rgatk takes
that tool's command line directly, so existing scripts need no change; `gatk --java-options "..."`
is accepted and ignored:

    ln -s "$PWD/target/release/rgatk" ~/bin/gatk      # gatk MarkDuplicates -I in.cram -R ref.fa ...
    ln -s "$PWD/target/release/rgatk" ~/bin/picard    # picard MarkDuplicates I=in.bam O=out.bam M=m.txt ...

`rgatk MarkDuplicates --help` lists every option with what it does. Still refused: `FLOW_MODE
false`, more than one input, UMI/barcode options (`BARCODE_TAG`, `DUPLEX_UMI`, ...), a non-default
`READ_NAME_REGEX`, `TAG_DUPLICATE_SET_MEMBERS true`, `ASSUME_SORT_ORDER` other than `coordinate`
and `VALIDATION_STRINGENCY STRICT` (Picard's default, so wgsextract's `SILENT` or `LENIENT` must be
given).

**Threads.** `--RGATK_THREADS N` (an rgatk extension; GATK and Picard have no thread option for
MarkDuplicates) sets how many threads rgatk uses: default all available cores, `1` = no worker
threads at all. CRAM decoding and encoding, BGZF compression, the per-record work of both passes
and the read-end sort run in parallel. The output is the same for any thread count: BAM byte for
byte, CRAM record for record, and the same metrics and errors. `--RGATK_THREADS` (in any spelling:
`--RGATK_THREADS N`, `--RGATK_THREADS=N`, `RGATK_THREADS=N`) is left out of the command line
rgatk records in the `@PG CL` field and the metrics header, so giving it or not, with any value,
does not change a byte of the BAM. On a 10-core Apple M5, a 32.7M-read
whole-genome CRAM takes 67 s to BAM and 75 s to CRAM, against GATK's 398 s and 609 s
(`docs/superpowers/results/2026-12-markdup-cram.md`, "Thread scaling and speed").

Memory: the hidden option `--RGATK_READ_ENDS_IN_RAM N` (default 16,000,000) caps how many read ends
(one per primary mapped read) and duplicate indexes are held in memory before they are spilled to
`--TMP_DIR` (system temp directory if not given). A read end takes about 56 bytes in memory, so the
default is about 0.9 GB; spill files take about 51 bytes per read end. The result does not depend on
this value.

Output files are written to hidden temporary files beside `-O` / `-M` (`.<name>.XXXXXX.tmp`) and
renamed into place only when everything succeeded; on any error, or on Ctrl-C / SIGTERM / SIGHUP,
rgatk stops, removes them and its spill directory (`rgatk-sort-*` in TMP_DIR), and leaves no output.
A second signal exits at once without cleaning up. SIGKILL (`kill -9`) cannot be handled and
leaves those temporary files behind.

Exit codes:

| Code | Meaning |
|---|---|
| 0 | success |
| 1 | runtime error (unreadable or invalid input, I/O error, ...); no output written |
| 2 | usage error (unknown, missing or out-of-scope option or value) |
| 130 | interrupted by SIGINT, SIGTERM or SIGHUP (the handler cannot tell them apart, so all give 130) |

## Usage (HaplotypeCaller)

Normal mode (VCF output, one sample). The command line wgsextract-cli uses works unchanged with
`gatk` a symlink to `rgatk` (or with `rgatk` in its place):

    gatk --java-options -Xmx4g HaplotypeCaller -R hs37d5.fa -I sample.cram --read-index sample.cram.crai \
      -O out.vcf.gz --tmp-dir tmpdir --sample-ploidy 2 -L regions.bed \
      --native-pair-hmm-threads 4 --native-pair-hmm-use-double-precision true

- **Input**: one coordinate-sorted, indexed BAM or CRAM (2.1, 3.0 or 3.1; GATK reads 2.1 and
  3.0) (`--read-index` when the index is not beside it). **Output**: `-O` ending in `.gz` (also `.gzip`, `.bgz`, `.bgzf`) is BGZF-compressed
  with a `.tbi` (`--create-output-variant-index false`: none), anything else plain VCF without an
  index (GATK writes a Tribble `.idx` there); `.bcf` is refused. The records and the header equal
  GATK's except the `##GATKCommandLine` line (`--add-output-vcf-command-line false` drops it and
  `##source`, as GATK does).
- **GVCF mode** (`-ERC GVCF`): the command wgsextract-cli builds for its gVCF
  (`--reference-evidence gvcf`) works unchanged:

      gatk HaplotypeCaller -R hs37d5.fa -I sample.cram --read-index sample.cram.crai \
        -O raw.g.vcf.gz --tmp-dir tmpdir --sample-ploidy 2 -L regions.bed \
        -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60

  `-GQB`/`--gvcf-gq-bands` (repeatable) replaces GATK's default bands (1..60, 70, 80, 90, 99)
  and is checked with GATK's messages before any output is created; `--floor-blocks` writes each
  block's band floor as its GQ (GATK's error without `-ERC GVCF`). Ploidy 1 and 2 only; `-ERC
  BP_RESOLUTION` is refused. The records and the header equal GATK's (apart from
  `##GATKCommandLine`), reference blocks and calls alike, at any `--RGATK_THREADS`.
- **Flow mode** (`--flow-mode ADVANCED`, Ultima reads with flow tags): wgsextract-cli adds the
  flag to the same command for flow-aware input, and that works unchanged:

      gatk HaplotypeCaller -R hs38.fa -I ultima.cram --read-index ultima.cram.crai \
        -O out.vcf.gz --tmp-dir tmpdir --flow-mode ADVANCED --sample-ploidy 2 -L regions.bed

  The mode sets GATK's 15 option values; a visible one given at GATK's default (for example
  `-mbq 10`, `--apply-frd false`, `--flow-filter-alleles false`) wins over the mode's value, as in
  GATK, and the hidden ones are accepted only at the mode's values.
  `--likelihood-calculation-engine PairHMM` with the mode is refused. The header has the mode's
  INFO lines (`XC`, and with allele filtering `ASSEMBLED_HAPS`, `FILTERED_HAPS`,
  `SUSP_NOISY_ADJACENT_TP_VARIANT`). At `--sample-ploidy 1`
  with allele filtering, where GATK 4.6.2.0 stops with an exception, rgatk runs allele filtering
  at ploidy 2 and everything else at ploidy 1, writes `##rgatkNote=<ID=FlowModePloidy1,...>` and
  prints a warning; with `--flow-filter-alleles false` GATK completes the haploid run and rgatk
  gives its VCF (the synthetic goldens and the real-data gate). Reads with the legacy `kr` or
  `ti` flow tags instead of `tp` are read as GATK reads them. Bad flow input (no flow tags
  (`tp`, `kr` or `ti`), a non-Ultima read group, no or a short `FO`, a malformed `tp`/`t0`, a
  read group missing from the header) fails with GATK's message.
- **Flow mode GVCF** (`--flow-mode ADVANCED -ERC GVCF`): wgsextract-cli's gVCF command for
  flow-aware input (`--reference-evidence gvcf`) works unchanged; wgsextract-cli then runs
  GenotypeGVCFs on the gVCF:

      gatk HaplotypeCaller -R hs38.fa -I ultima.cram --read-index ultima.cram.crai \
        -O raw.g.vcf.gz --tmp-dir tmpdir --flow-mode ADVANCED --sample-ploidy 2 -L regions.bed \
        -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60
      gatk GenotypeGVCFs -R hs38.fa -V raw.g.vcf.gz -O out.vcf.gz --tmp-dir tmpdir

  The mode's options, bands, ploidy limit (1 or 2) and errors are as above and as in GVCF mode.
  The gVCF's header and records equal GATK's (apart from `##GATKCommandLine`) at any
  `--RGATK_THREADS`; at `--sample-ploidy 1` with allele filtering rgatk writes its note and
  warning as in VCF mode.
- **Options**: GATK syntax (`--name value`, short names such as `-I`, `-L`, `-ploidy`, `-AX`,
  `--arguments_file`; GATK tools have no Picard `NAME=value` syntax; rgatk also takes
  `--name=value`). Implemented: `-R`, `-I`, `--read-index`, `-O`, `-L` (repeatable; `contig`,
  `contig:start-end`, `.bed`, `.intervals`, `.list`, `.interval_list`), `--sample-ploidy`,
  `-AX QualByDepth`, `--create-output-variant-index`, `--add-output-vcf-command-line`,
  `-ERC NONE|GVCF`, `-GQB`, `--floor-blocks`, `--flow-mode NONE|ADVANCED` and the options the
  mode sets. Accepted
  with no effect on the output: `--tmp-dir` (must exist, as in GATK), both
  `--native-pair-hmm-*` options, `--verbosity`, `--QUIET`, `--use-jdk-deflater`,
  `--use-jdk-inflater`, `--read-validation-stringency`, `--seconds-between-progress-updates`.
  Every other GATK HaplotypeCaller option is accepted at its default value and refused by name
  otherwise (`-ERC BP_RESOLUTION`, `--flow-mode STANDARD`, `-bamout`, `--dbsnp`, `--alleles`, `-A`, `-RF`, the
  Smith-Waterman penalties, ...); a read-filter or annotation argument whose filter or annotation
  is not one of HaplotypeCaller's defaults is refused, as GATK refuses it. `rgatk
  HaplotypeCaller --help` lists the options.
- **Threads**: `--RGATK_THREADS N` (default all cores) runs N region workers besides a reader
  thread and the writing thread; `1` runs everything on one thread. Workers that have no region
  of their own help compute a heavy region's read likelihoods. With BGZF output and N > 1 the
  records are encoded, compressed and written on threads of their own: an encoder, a writer and
  N/4 compressors (1 to 4). The VCF records are the same for any count (and so are the `.gz` and
  `.tbi` bytes, but for the date in `##GATKCommandLine`), and the option is left out of
  `##GATKCommandLine`. `RGATK_HC_STATS=1` in the environment prints on stderr at the end: in
  GVCF mode, the ordered stage's busy time and share of the run (combiner and writer); for any
  run with N > 1, what the helpers did and how long the reader waited at downsampler draws, and
  how often the workers slept (and how many of those wake-ups found nothing to do), and how often
  and how long the reader and the ordered stage waited for room and for results; in flow mode, the
  regions where the adaptive pruner stopped at its variant cap with tied chains
  (`RGATK_HC_STATS flow pruner tie cut-off regions <n>`, then one `... at <contig>:<start>-<end>`
  line each), the only places GATK's own assembly order depends on the JVM's identity hashes.
- **Errors and Ctrl-C**: the VCF is written to a hidden `.<name>.XXXXXX.tmp` beside `-O` and
  renamed into place on success; on an error or a signal nothing is left behind (except when `-O` is written directly, to a pipe
  or device, and after a second Ctrl-C, which ends the process at once and can leave the output
  or temporary files). A failed run that writes BGZF directly to a device or FIFO with N > 1 ends
  that output without its last block and the BGZF end-of-file block. Exit codes as for
  MarkDuplicates (0, 1 runtime error, 2 usage error, 130 interrupted).

## Usage (GenotypeGVCFs)

Joint genotyping of one single-sample HaplotypeCaller gVCF (`-ERC GVCF`). The command line
wgsextract-cli uses works unchanged with `gatk` a symlink to `rgatk` (or with `rgatk` in its
place):

    gatk GenotypeGVCFs --java-options -Xmx4g -R hs37d5.fa -V raw.g.vcf.gz -O out.vcf.gz --tmp-dir tmpdir

- **Input**: the gVCF in `-V` (one value; a block-compressed file needs its `.tbi`, as in GATK; a
  `gendb://` workspace, a multi-sample or sites-only gVCF are refused) and the reference with its
  `.fai` and `.dict`. **Output**: `-O` ending in `.gz` (also `.gzip`, `.bgz`, `.bgzf`) is
  BGZF-compressed with a `.tbi` (`--create-output-variant-index false`: none), anything else plain
  VCF; `.bcf` is refused. The header is GATK's (the input's HaplotypeCaller lines kept, the
  `##GVCFBlock` lines dropped) and the records equal GATK's, apart from the `##GATKCommandLine`
  line (`--add-output-vcf-command-line false` drops it and `##source=GenotypeGVCFs`, as GATK does).
- **Options**: GATK syntax, as for HaplotypeCaller. Implemented: `-R`, `-V`, `-O`,
  `--create-output-variant-index`, `--add-output-vcf-command-line`, `--arguments_file`. Accepted
  with no effect: `--tmp-dir` (must exist, as in GATK), `--verbosity`, `--QUIET`,
  `--use-jdk-deflater`, `--use-jdk-inflater`, `--read-validation-stringency`,
  `--seconds-between-progress-updates`. Every other GATK GenotypeGVCFs option is accepted at its
  default value and refused by name otherwise (`-L`, `-all-sites`, `-stand-call-conf`, `-ploidy`,
  `--dbsnp`, `-A`, ...). `rgatk GenotypeGVCFs --help` lists the options.
- **Threads, errors, exit codes**: as for HaplotypeCaller (`--RGATK_THREADS`, left out of
  `##GATKCommandLine`; the records are the same for any count; a failed or interrupted run leaves
  no output; exit 0, 1 runtime error, 2 usage error, 130 interrupted).

## Known differences from GATK (GenotypeGVCFs)

- When a record's contig is missing from the reference, GATK leaves a partial output file (the
  records before it); rgatk leaves none.
- Records past the end of their contig, and non-IUPAC reference bases within 10 bases of a
  record, are not checked (GATK fails on the latter).
- Block (`<NON_REF>`-only) lines are never decoded, so a malformed block line passes.
- FORMAT and GT rules stricter than htsjdk's fail loudly (a FORMAT key HaplotypeCaller never
  writes, a multi-sample or sites-only gVCF).
- Exit codes follow rgatk: 1 for runtime errors, 2 for usage errors.

## Known differences from GATK (MarkDuplicates)

The duplicate flags, records and metrics equal GATK 4.6.2.0's on the test corpus and on real Ultima
data, BAM and CRAM (see `docs/superpowers/results/2026-12-phase1-markdup.md` and
`docs/superpowers/results/2026-12-markdup-cram.md`), with these known differences:

- **GATK spilling.** When GATK's read-end sort spills to disk (whole genomes at the JVM's default
  heap), Picard's spill codec drops every read's end coordinate, so GATK silently ignores
  `--FLOW_USE_END_IN_UNPAIRED_READS true` and flags more duplicates, depending on its heap size.
  rgatk always uses the end coordinate (deterministic; equal to non-spilling GATK and to what
  wgsextract-cli intends). To make GATK match, give it enough heap not to spill: it keeps up to
  floor(maxHeap x `SORTING_COLLECTION_SIZE_RATIO` (default 0.25) / 69) read ends in memory, so
  `--java-options -Xmx<N>g` (and/or a higher `--SORTING_COLLECTION_SIZE_RATIO`) raises the limit.
  At `-Xmx8g` that is ~31M read ends (enough for chr20, 9.7M), at `-Xmx16g` ~62M (enough for a
  ~31M-read genome); a ~450M-read whole genome would need roughly 124 GB of heap at the default
  ratio, so on typical machines GATK still spills on deep WGS. A higher ratio risks running out of
  memory, as the in-heap objects are larger than the 69 bytes the limit assumes. rgatk needs no
  such tuning. Details and measurements:
  [results, "Known difference: GATK spilling"](docs/superpowers/results/2026-12-phase1-markdup.md#known-difference-gatk-spilling).
- **Input must be a coordinate-sorted BAM or CRAM.** SAM input, and inputs whose `@HD SO` is not
  `coordinate` (e.g. queryname-sorted) or whose records are out of order, are rejected (exit 1).
- **CRAM.** CRAM output files are not byte-identical to GATK's (nor from run to run); their records
  are. CRAM 3.1 input is accepted (GATK reads only 2.1/3.0). With `CREATE_INDEX true` rgatk writes a
  CRAM index `<out>.cram.crai`, where GATK writes a BAI over the CRAM named `<out>.cram.bai` that
  only htsjdk reads. BAM→CRAM output carries `M5` on every `@SQ` (GATK's has none). A few rare
  records cannot be written as CRAM by rgatk (a mapped read with SEQ `*`, a CIGAR over 65,535
  operations, a CIGAR/SEQ length mismatch, a read past its contig's end): rgatk stops with an error
  naming the read and suggests BAM output. Full list:
  [results, "Known differences (CRAM)"](docs/superpowers/results/2026-12-markdup-cram.md#known-differences-cram).
- **Non-ISO `@RG DT` values that contain digits are rejected.** GATK re-parses `DT` with htsjdk's
  ISO 8601 parser and then Java's `DateFormat` / `Date` parsers; rgatk ports only the first. Values
  without any digit are kept verbatim, as GATK does.
- **Headers with duplicate `@SQ` / `@RG` / `@PG` IDs are rejected** by noodles, rgatk's BAM/CRAM
  library.
- **`@RG DT` is rewritten in the local time zone, like GATK** (`TZ`, else the system zone): output
  equals GATK's only when both run in the same zone.
- **Exit codes and messages.** Refused options exit 2; GATK exits 3 for a bad value such as
  `--COMPRESSION_LEVEL 10` where rgatk exits 2 (usage). Log and error messages differ.
- **Compression differs** (BAM: rgatk level 6 by default, GATK 2; a different deflate
  implementation at any level), so file sizes and bytes differ; the decompressed records are
  identical.

## Tests

    export PATH="$HOME/.cargo/bin:$PATH"
    cargo test --workspace
    cargo test -p rgatk-java --release   # also runs the release-gated digest tests

The Java-behaviour fixtures under `crates/rgatk-java/tests/data/hc/` are regenerated against the
oracle JVM with the `jshell` command in the header of `scripts/oracle/java-fixtures-hc.jsh`
(run from the repo root, after `scripts/oracle/install.sh`). The HaplotypeCaller fixtures follow
the same pattern: each `scripts/oracle/hc-*.jsh` drives GATK's own classes from the oracle jar on
generated inputs, and its header gives the command; `scripts/oracle/make-hc-region-cases.sh` and
`make-hc-assembly-cases.sh` and `make-hc-vcf-cases.sh` rebuild the GATK goldens under
`tests/golden/hc/`.

## Oracle (real GATK, for golden tests)

    scripts/oracle/install.sh            # JDK 17 (macOS: Homebrew openjdk@17; Linux: Temurin 17 into oracle/jdk-17),
                                         # and GATK 4.6.2.0 into oracle/
    scripts/oracle/gatk --version
    scripts/fetch-reference-sources.sh   # shallow clones Picard 3.4.0 and htsjdk 4.2.0 into reference/

`ORACLE_JAVA_HOME` points the oracle at another JDK 17 (`scripts/oracle/java-home` prints the one in
use; the `*.jsh` fixture generators run its `jshell`). The gate and bench scripts time runs with
`scripts/lib/time-l`, which is BSD `time -l` on macOS and GNU time (`/usr/bin/time`, package `time`)
on Linux, reported in the same layout. `oracle/` and `reference/` are git-ignored.

## Licence

GNU General Public License v3.0 or later (GPL-3.0-or-later; see `LICENSE`). Third-party licences and
notices (the Apache License 2.0 text for GATK and Apache Commons Math is in `LICENSE-APACHE-2.0`; Picard, htsjdk, Apache Commons Math, fdlibm, GATK, W3C, Barclay) are in `NOTICE`.
