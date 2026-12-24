# Accuracy gates and benchmarks

What has been checked against GATK 4.6.2.0 (for 4.7.0.0 see
[2026-12-gatk-4.7.md](superpowers/results/2026-12-gatk-4.7.md)), and how fast rgatk ran. Every figure comes from the
result documents in [`superpowers/results/`](superpowers/results/), which hold the commands,
the machines and the full tables. Results on the private whole-genome sample are aggregate
numbers only.

Data used throughout:

- **Private WGS CRAM**: an Ultima single-end whole genome, CRAM 3.0, GRCh37 (hs37d5), about
  2.5x, 32.7M records.
- **Ultima HG002**: chr20 of the public Ultima HG002 CRAM (GRCh38, about 30-40x, 10.1M records),
  as CRAM and as BAM, and its chr20:1-10 Mb part (1.4M records).

Machines: Apple M5 (10 cores), 32 GB, macOS, GATK on OpenJDK 17 at `-Xmx16g` (no Intel GKL on
arm64). Linux: AMD Ryzen 9 9950X (16 cores, 32 threads), 123 GiB, GATK with Intel GKL unless
stated otherwise.

## Accuracy

What "equal" means: for BAM output, every record and the header (apart from each tool's own
`@PG`), compared field by field and as raw bytes, plus the metrics file; for CRAM output, every
record decoded with the same reader; for VCF and gVCF output, the header apart from
`##GATKCommandLine`, and every record line.

### MarkDuplicates

- Zero differences on six real-data workloads on the Mac, each also with forced read-end
  spilling: the private whole-genome CRAM to BAM and to CRAM (32.7M records), Ultima chr20 CRAM to
  BAM and to CRAM, and the Ultima chr20 and chr20:1-10 Mb BAMs. BAM output from CRAM input is
  byte-identical to GATK's, record for record
  ([2026-12-markdup-cram.md](superpowers/results/2026-12-markdup-cram.md),
  [2026-12-phase1-markdup.md](superpowers/results/2026-12-phase1-markdup.md)).
- Zero differences on four gates on Linux, and identical output in all 33 repeated benchmark runs
  ([2026-12-linux.md](superpowers/results/2026-12-linux.md)).

### HaplotypeCaller

- **Java behaviour** (`crates/rgatk-java`): `Math.log10`/`pow`/`exp`/`log`/`log1p` (fdlibm),
  `java.util.Random`, `HashMap`/`HashSet` iteration order, `PriorityQueue` tie order,
  `Double.toString`/`String.format`, and the Apache Commons Math pieces GATK uses: bit-identical
  to the JVM on millions of generated inputs
  ([2026-12-hc-java-compat.md](superpowers/results/2026-12-hc-java-compat.md)).
- **Assembly regions**: identical to GATK's `--assembly-region-out` on 38 synthetic cases and on
  real data ([2026-12-hc-regions.md](superpowers/results/2026-12-hc-regions.md)).
- **Local assembly**: each stage equals GATK's own Java classes on tens of thousands of generated
  cases; the real-data assembly gate (per-region assembly state and every haplotype) passed on all
  24 goldens and 4 real-data runs
  ([2026-12-hc-assembly.md](superpowers/results/2026-12-hc-assembly.md)).
- **VCF**: all 39 synthetic goldens and 4 real-data runs (90,455 identical records)
  ([2026-12-hc-vcf.md](superpowers/results/2026-12-hc-vcf.md)); then the whole genome, 1,777,261
  identical records, at 1, 2, 3 and 10 threads on 6 cases
  ([2026-12-hc-threads-gate.md](superpowers/results/2026-12-hc-threads-gate.md)).
- **GVCF** (`-ERC GVCF`): all 89 synthetic goldens at 1, 2, 3 and 8 threads; 5 regional real-data
  runs (12,484,266 identical records) and the whole genome (58,749,130 identical records): 71.2
  million identical records in all
  ([2026-12-hc-gvcf-gate.md](superpowers/results/2026-12-hc-gvcf-gate.md)).
- **Flow mode, VCF** (`--flow-mode ADVANCED`): 31 synthetic Ultima cases (130 records) at 1, 2, 3
  and 8 threads, GATK's errors on bad flow input included; Ultima chr20:1-10 Mb BAM and CRAM
  (18,081 records each) on the Mac; the full Ultima chr20 BAM (127,067 records) and CRAM (127,022)
  on Linux at 1 and 32 threads
  ([2026-12-hc-flow-vcf.md](superpowers/results/2026-12-hc-flow-vcf.md)).
- **Flow mode, GVCF**: 30 synthetic flow cases (2,880 records); the 10 Mb BAM and CRAM with
  wgsextract-cli's bands (199,645 records) and with the default bands (1,118,454); the full Ultima
  chr20 BAM (1,408,835 records) and CRAM (1,408,782) on Linux at 1 and 32 threads. No record
  difference had to be accepted
  ([2026-12-hc-flow-gvcf.md](superpowers/results/2026-12-hc-flow-gvcf.md)).
- **Flow mode at ploidy 1 with allele filtering**, where GATK stops: an indirect gate passed
  (7,205 VCF and 50,359 gVCF records, identical at 1, 2, 3, 8 and 10 threads).
- **Files from DNA testing companies** (tellmeGen, MyHeritage, Nebula Genomics, Dante Labs, YSEQ,
  Sequencing.com), on Linux: every gVCF and GenotypeGVCFs record compared is identical to GATK
  with its Java PairHMM, on whole chromosomes of three files and small regions of ten
  ([2026-12-company-files.md](superpowers/results/2026-12-company-files.md)).

### GenotypeGVCFs

- Synthetic goldens at 1, 2, 3 and 8 threads, and 6 real-data gVCFs at 1 and 10 threads, the whole
  genome included: 1,777,249 identical records
  ([2026-12-ggvcf-gate.md](superpowers/results/2026-12-ggvcf-gate.md)).
- On the flow gVCFs: 10 cases on the Mac; the Ultima chr20 BAM and CRAM gVCFs on Linux at 1 and 32
  threads (127,031 and 127,024 records)
  ([2026-12-hc-flow-gvcf.md](superpowers/results/2026-12-hc-flow-gvcf.md)).

### Differential corpus (htslib, samtools, bcftools test files)

1,332 input variants from the three projects' test suites, run through both tools in five cases
(6,126 rows). 806 rows give the same output; most other rows are inputs both tools refuse or
that a case cannot use. Every row that differs is a documented scope limit or an accepted
difference (K1-K8); 8 rgatk bugs found there were fixed
([2026-12-hts-corpus.md](superpowers/results/2026-12-hts-corpus.md)).

### Linux and Intel GKL

rgatk's records are the same on macOS and Linux. GATK on x86 uses Intel's GKL PairHMM and
Smith-Waterman, which differ from GATK's Java code in a few records; rgatk equals the Java code
(see [known differences](known-differences.md#haplotypecaller)). Linux GATK run in Java mode
matched the macOS oracle on the dataset checked
([2026-12-linux.md](superpowers/results/2026-12-linux.md#linux-gatk-in-java-mode-against-the-mac-oracle)).

## Benchmarks

Wall time; "all cores" is rgatk's default thread count. rgatk's output is identical at every
thread count.

### MarkDuplicates

Mac, medians of 3 runs (GATK once on the whole genome)
([2026-12-markdup-cram.md](superpowers/results/2026-12-markdup-cram.md#thread-scaling-and-speed)):

| Workload | GATK | rgatk, 1 thread | rgatk, all cores | Peak RSS GATK / rgatk |
|---|---:|---:|---:|---:|
| Whole genome CRAM to BAM (32.7M records) | 397.5 s | 369.1 s | **66.7 s** (6.0x) | 5455 / 2532 MiB |
| Whole genome CRAM to CRAM | 608.7 s | 391.8 s | **74.6 s** (8.2x) | 5171 / 2809 MiB |
| chr20 BAM to BAM (10.1M records) | 112.7 s | 129.5 s | **21.9 s** (5.1x) | 4638 / 661 MiB |
| chr20:1-10 Mb BAM to BAM (1.4M records) | 16.9 s | 17.4 s | **2.9 s** (5.8x) | 5722 / 186 MiB |

Linux, medians of 3 runs (GATK once on the whole genome)
([2026-12-linux.md](superpowers/results/2026-12-linux.md#benchmarks-scriptsgatemarkdup-benchsh)):

| Workload | GATK | rgatk, 1 thread | 4 threads | 16 threads | all (32) |
|---|---:|---:|---:|---:|---:|
| Whole genome CRAM to BAM (32.7M records) | 489.0 s | 413.8 s | 77.0 s | 41.7 s | **41.0 s** (11.9x) |
| chr20 BAM to BAM (10.1M) | 96.8 s | 140.5 s | 29.4 s | 11.1 s | **9.8 s** (9.9x) |
| chr20:1-10 Mb BAM to BAM (1.4M) | 14.7 s | 18.9 s | 4.0 s | 1.5 s | **1.4 s** (10.5x) |

Wall time levels off at 16 threads, the core count. At one thread rgatk is slower than GATK on
the BAM inputs: it compresses at level 6 where GATK (with Intel's deflater on x86) uses level 2.

### HaplotypeCaller, normal mode

Mac, 10 threads, after the performance work (helpers for heavy regions, a memory-bounded read
window, a BGZF writer pipeline, vectorised PairHMM and Smith-Waterman). Measured while other jobs
ran on the machine, so conservative; peak memory footprint
([2026-12-hc-performance.md](superpowers/results/2026-12-hc-performance.md)):

| Run | GATK | rgatk, 10 threads |
|---|---:|---:|
| VCF, private WGS CRAM, whole genome (1,777,261 records) | 18,962 s, 4,078 MiB | **1,426 s** (13.3x), 1,051 MiB |
| VCF, Ultima HG002 chr20 (162,958 records) | 5,578 s, 2,770 MiB | **412 s** (13.5x), 215 MiB |
| VCF, private WGS CRAM, chr20 (38,092 records) | 372 s, 3,845 MiB | **26.3 s**, 410 MiB |
| GVCF, private WGS CRAM, whole genome (58,749,130 records) | 22,580 s, 5,581 MiB | **1,701 s** (13.3x), 1,729 MiB |
| GVCF, private WGS CRAM, X outside the PARs | 568 s, 2,985 MiB | **32.8 s**, 757 MiB |
| GVCF, private WGS CRAM, chr20 | 417 s, 1,962 MiB | **27.9 s**, 590 MiB |

Linux, 32 threads, idle machine: the Ultima HG002 chr20 VCF takes **179.2 s**, 671 MiB, against
GATK with GKL's 1,039 s ([2026-12-hc-performance.md](superpowers/results/2026-12-hc-performance.md#linux-x86-64-32-threads)).

On deep data, normal mode scales less well with threads: to keep GATK's exact
random-number order, the reader waits for the pipeline to drain before every downsampler draw,
and on the Ultima chr20 those draws cluster in a few very deep regions
([2026-12-linux.md](superpowers/results/2026-12-linux.md#haplotypecaller-thread-scaling)).

### HaplotypeCaller, flow mode

`--flow-mode ADVANCED` on Ultima reads. Mac: 10 threads, idle machine, peak memory footprint.
Linux: GATK with `-XX:-UseLibmIntrinsic` (the truth), 32 threads, idle machine, max RSS
([2026-12-hc-flow-vcf.md](superpowers/results/2026-12-hc-flow-vcf.md),
[2026-12-hc-flow-gvcf.md](superpowers/results/2026-12-hc-flow-gvcf.md)):

| Run | Records | GATK | rgatk, 1 thread | rgatk, all threads |
|---|---:|---:|---:|---:|
| VCF, Mac, Ultima chr20:1-10 Mb BAM | 18,081 | 328.2 s, 1,211 MiB | 200.9 s, 188 MiB | **35.6 s** (9.2x), 282 MiB |
| VCF, Linux, Ultima chr20 BAM | 127,067 | 1,523.8 s, 2,952 MiB | 1,313.4 s, 314 MiB | **111.1 s** (13.7x), 1,996 MiB |
| VCF, Linux, Ultima chr20 CRAM | 127,022 | 1,592.0 s, 2,816 MiB | 1,339.1 s, 380 MiB | **128.3 s** (12.4x), 2,139 MiB |
| GVCF, Mac, Ultima chr20:1-10 Mb BAM, wgsextract-cli's bands | 199,645 | 422.9 s, 1,663 MiB | 222.0 s, 216 MiB | **39.6 s** (10.7x), 385 MiB |
| GVCF, Linux, Ultima chr20 BAM | 1,408,835 | 1,877.65 s, 3,011 MiB | 1,631.43 s, 326 MiB | **120.52 s** (15.6x), 2,469 MiB |
| GVCF, Linux, Ultima chr20 CRAM | 1,408,782 | 2,043.65 s, 3,855 MiB | 1,684.18 s, 386 MiB | **133.91 s** (15.3x), 2,592 MiB |

### GenotypeGVCFs

| Run | Records | GATK | rgatk, 1 thread | rgatk, all threads |
|---|---:|---:|---:|---:|
| Mac, private WGS gVCF, whole genome (58.7M gVCF records) | 1,777,249 | 130.1 s, 1,297 MiB | 22.6 s, 30 MiB | **5.49 s** (23.7x), 55 MiB |
| Mac, private WGS gVCF, chr20 | 38,092 | 8.68 s, 1,238 MiB | 0.54 s, 4 MiB | **0.15 s**, 25 MiB |
| Linux, Ultima chr20 BAM flow gVCF | 127,031 | 9.24 s, 1,393 MiB | 2.24 s, about 10 MiB | **0.54 s** (17.1x), 326 MiB |
| Linux, Ultima chr20 CRAM flow gVCF | 127,024 | 9.39 s, 1,332 MiB | 2.21 s, about 10 MiB | **0.49 s** (19.2x), 345 MiB |

Mac: rgatk median of 3 runs, GATK one run
([2026-12-ggvcf-gate.md](superpowers/results/2026-12-ggvcf-gate.md)); Linux: 32 threads
([2026-12-hc-flow-gvcf.md](superpowers/results/2026-12-hc-flow-gvcf.md)).

### Earlier HaplotypeCaller milestones

The result documents also hold the timings of each development stage, before the performance
work: the region front end and local assembly on one thread
([2026-12-hc-regions.md](superpowers/results/2026-12-hc-regions.md),
[2026-12-hc-assembly.md](superpowers/results/2026-12-hc-assembly.md)), the first one-thread VCF
pipeline ([2026-12-hc-vcf.md](superpowers/results/2026-12-hc-vcf.md)), the first threaded runs
([2026-12-hc-threads-gate.md](superpowers/results/2026-12-hc-threads-gate.md),
[2026-12-hc-gvcf-gate.md](superpowers/results/2026-12-hc-gvcf-gate.md)), and the vectorised
kernels on Linux ([2026-12-linux.md](superpowers/results/2026-12-linux.md)).
