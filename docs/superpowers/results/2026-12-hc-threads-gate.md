# HaplotypeCaller plan 5 results: threads, CLI and the normal-mode real-data gate

Date: 2026-12-10. rgatk at the commit that adds this file (`rgatk HaplotypeCaller`, release
build, `--RGATK_THREADS N`). GATK 4.6.2.0 (htsjdk 4.2.0, Java 17, GKL not loaded) ran with
`GATK_XMX=16g`. Normal mode (VCF, default annotations). The gate is `scripts/gate/hc-gate-all.sh`
(one case runs `scripts/gate/hc-vcf.sh`).

## Verdict

- **Real-data gate: PASS on all cases at every thread count, the whole genome included.** The
  header is identical apart from `##GATKCommandLine`, and every record is identical to GATK's.
  The records at 2, 3 and 10 threads are `cmp`-identical to those at 1 thread.
- **Known differences: none.** (BGZF and `.tbi` bytes are not reproduced.)
- **Timings were measured on a shared machine.** All rgatk timings and the GATK whole-genome and
  Ultima chr20 timings were measured while other jobs ran (GATK JVMs and benchmarks on the same
  10 cores). They are conservative, i.e. slower than an idle machine would give. The decision is
  not to re-run them on an idle machine.

## Cases

| Case | Input | Ploidy | Threads | Records | Result |
|---|---|---:|---|---:|---|
| `myh.chr20` | private WGS CRAM (`MyHeritage_full_sequencing.cram`, ~2.5x), hs37d5, chromosome 20 | 2 | 1, 2, 3, 10 | 38,092 | PASS |
| `myh.xnonpar` | the same CRAM, X outside the PARs | 1 | 10 | 25,993 | PASS |
| `myh.xpar` | the same CRAM, X PARs | 2 | 10 | 2,784 | PASS |
| `ug10mb` | public Ultima HG002 chr20:1-10 Mb (~30-40x), GRCh38 | 2 | 1, 10 | 23,586 | PASS |
| `ug.chr20` | the same Ultima HG002, whole chr20 | 2 | 1, 2, 3, 10 | 162,958 | PASS |
| `myh.wg` | the private CRAM, whole genome, no `-L` | 2 | 1, 10 | 1,777,261 | PASS |

The headers have 109 lines (the private CRAM, hs37d5) and 3,390 lines (Ultima, GRCh38) without
`##GATKCommandLine`; all are identical. Every gate printed `GATE PASS`; every second and later
thread count also printed `threads N records byte-identical to threads 1`.

Downsampled alignment starts (the places where GATK's downsampler shares one random generator
with the QD fix-up, so the thread count could matter): 1 on `myh.chr20`; about 300 in the whole
genome (307 counted by the region front end); 38 on `ug.chr20`, 33 of them in a cluster of
regions of 1,000-5,900 reads. The records at these starts are identical to GATK's at every
thread count.

## Timings and memory

Wall time. Memory is macOS "peak memory footprint" in MiB (bytes / 1,048,576) from `time -l`;
max RSS counts freed allocator memory and overcounts on macOS, so it is a note only. The
10 cores of the Apple M5 were shared with other jobs throughout.

| Case | GATK | rgatk, 1 thread | rgatk, 10 threads | 10 vs 1 thread | GATK / rgatk 10 |
|---|---:|---:|---:|---:|---:|
| `myh.chr20` | 371.8 s, 3,845 MiB | 155.3 s, 363 MiB | **35.1 s**, 428 MiB | 4.4x | 10.6x |
| `ug.chr20` | 5,578.2 s, 2,770 MiB | 5,973.7 s, 166 MiB | **1,519.1 s**, 261 MiB | 3.9x | 3.7x |
| `myh.wg` | 18,962.2 s (5.3 h), 4,078 MiB | 11,186.9 s (3.1 h), 802 MiB | **3,927.4 s** (65.5 min), 974 MiB | 2.8x | 4.8x |

Intermediate thread counts (the first run of the gate, with a GATK JVM running; memory there is
max RSS only, so no footprint):

| Case | 1 thread | 2 threads | 3 threads | 10 threads |
|---|---:|---:|---:|---:|
| `myh.chr20` (phase A) | 157.7 s | 87.2 s (246 MiB RSS) | 63.3 s (247 MiB RSS) | 39.3 s |
| `ug.chr20` | 5,973.7 s | 3,578.7 s (211 MiB) | 2,476.4 s (220 MiB) | 1,519.1 s |

Smaller cases (first run of the gate, JVM running, max RSS only): `myh.xnonpar` at 10 threads
37.3 s (528 MiB RSS) against GATK's 477.2 s; `myh.xpar` 7.4 s (521 MiB RSS) against 19.2 s;
`ug10mb` 397.2 s at 1 thread (95 MiB RSS) and 82.1 s at 10 threads (1,091 MiB RSS) against
GATK's 441.3 s.

- GATK's `myh.chr20` time in the table (371.8 s) is from the oracle run, which shared the machine.
  Run alone, one JVM, `GATK_XMX=16g`, the same case took **328.0 s** real (349.0 s user, 3.6 s
  sys), peak footprint 1,883,539,616 bytes (**1,796 MiB**). On that figure rgatk at 10 threads
  is 9.3x faster, and at 1 thread 2.1x.
- GATK's whole-genome and Ultima chr20 times (18,962 s and 5,578 s) are slower than they would
  be alone because other jobs ran at the same time; the speed-ups against them are therefore
  optimistic. rgatk's own numbers carry the same caveat, in the other direction.
- GATK's footprint depends on its heap (16g here); rgatk's is 166-974 MiB in every case.
- On `ug.chr20` rgatk at 1 thread is slightly slower than GATK (5,974 s against 5,578 s).

## Known behaviour: deep data scales poorly in normal mode

On deep data (the public Ultima chr20) normal mode scales to 3.9x at 10 threads (2.4x at 3),
against 4.4x on the private CRAM's chr20 and 2.8x on its whole genome. One cause is known:

- To reproduce GATK's random order exactly, the reader waits for the ordered stage to finish
  before every downsampler draw. Regions that are downsampled are rare on shallow data (1 on
  `myh.chr20`) but 33 of the 38 on `ug.chr20` sit in a cluster of 1,000-5,900-read regions, so
  the pipeline drains over and over while a few threads work.

GVCF mode has no such barrier (plan 6). A performance plan follows: removing the barrier, a
memory-bounded window, and SIMD PairHMM and Smith-Waterman. The output must stay identical.
