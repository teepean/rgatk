# HaplotypeCaller reader step 2: pileups and activity on the workers (results)

Mac gates and timings of branch `hc-reader-chunks` (Tasks 1-6, head 8548dab) against GATK 4.6.2.0's
existing outputs, and against main 7a6ebf1 (main 90ec3f1 plus docs only, so the same code). The
CRAM is `MyHeritage_full_sequencing.cram`; numbers below are aggregates only.

All timings were measured on a shared Mac (M5, 10 cores, 32 GB) with nothing else heavy running
(load average about 4 at the start), one job at a time. Footprint is macOS's peak memory footprint
from `time -l`. Output is unchanged: the records of every run equal main's and GATK's.

## Mac gates

Every case printed `GATE PASS` (header identical apart from `##GATKCommandLine`, records identical
to GATK's), and records at every thread count are `cmp`-identical to the first thread count's.

| Mode | Case | Threads | Records | Result |
|---|---|---|---:|---|
| VCF | `myh.chr20` | 1, 2, 3, 10 | 38,092 | PASS x4, all identical to 1 |
| VCF | `ug10mb` | 1, 10 | 23,586 | PASS x2, identical |
| GVCF | `myh.chr20` | 1, 2, 10 | 1,341,415 | PASS x3, identical |
| GVCF | `ug10mb` | 1, 10 | 309,193 | PASS x2, identical |
| GVCF | `myh.mt` | 1, 10 | 28 | PASS x2, identical |
| GVCF | `myh.xnonpar` | 1, 10 | 9,463,757 | PASS x2, identical |
| GVCF | `myh.wg` | 10 | 58,749,130 (56,755,213 blocks, 1,993,917 variant records) | PASS, 1,121 s, 1,547 MiB footprint |

The whole genome's records have md5 `0240f5da58dd80b361eac7f95eb9cff8`, the same as Mac GATK's.
Gate scripts exited 0 (`ALL GATES PASS`).

## Timings, before (main 7a6ebf1) against after

`scripts/gate/hc-reader-bench.sh @7a6ebf1 target/release ...`, two runs each, interleaved. Mean
real seconds (peak footprint); ratio is after/before, the bar is at most 1.03.

| Case | Threads | Before | After | Ratio | Verdict |
|---|---:|---:|---:|---:|---|
| `fe.ug10mb` (front end) | 1 | 8.84 s (74 MB) | 8.48 s (73 MB) | 0.959 | PASS |
| `fe.ug10mb` | 10 | (1 thread only) | 4.14 s (106 MB) | 2.13x gain over before at 1 | |
| `fe.myh.chr20` (front end) | 1 | 8.22 s (476 MB) | 7.79 s (467 MB) | 0.948 | PASS |
| `fe.myh.chr20` | 10 | (1 thread only) | 3.88 s (491 MB) | 2.12x gain over before at 1 | |
| `vcf.ug10mb` | 1 | 182.63 s (85 MB) | 174.71 s (86 MB) | 0.957 | PASS |
| `vcf.ug10mb` | 10 | 30.78 s (164 MB) | 30.68 s (176 MB) | 0.997 | PASS |
| `vcf.myh.chr20` | 1 | 101.55 s (285 MB) | 101.08 s (281 MB) | 0.995 | PASS |
| `vcf.myh.chr20` | 10 | 19.73 s (415 MB) | 19.11 s (422 MB) | 0.969 | PASS |
| `gvcf.ug10mb` | 1 | 194.19 s (89 MB) | 193.81 s (89 MB) | 0.998 | PASS |
| `gvcf.ug10mb` | 10 | 35.12 s (142 MB) | 35.05 s (174 MB) | 0.998 | PASS |
| `gvcf.myh.xnonpar` | 1 | 129.19 s (588 MB) | 132.38 s (545 MB) | 1.025 | PASS |
| `gvcf.myh.xnonpar` | 10 | 25.27 s (769 MB) | 26.06 s (742 MB) | 1.031 | SLOWER (noise, see below) |
| `gvcf.myh.xnonpar` rerun, 4 runs | 10 | 26.12 s (770 MB) | 24.75 s (724 MB) | 0.948 | PASS |

All full-run md5s equal main's (VCF ug10mb `a3474b18...`, GVCF xnonpar `1aa06b48...`, and so on).
The front-end md5 is that of the downsample-events file, which is empty for these cases (identical
both sides).

The one `SLOWER` row (1.031, a 0.001 miss) was noise: the same case at 1 thread, where the chunked
reader is not used, read 1.025, and the rerun with four interleaved runs per side gave 0.948. No
row is slower than main on repeat.

The 10-thread front end is 2.1x faster than main's 1-thread front end on both cases, over the 1.5x
trigger. The full-run gain at 10 threads on the Mac is nil (ratio about 1.0): the Mac at 10 threads
is bound by the workers, not by the reader. The gain is expected on the 32-thread Linux machine.

## RGATK_HC_STATS reader lines (10 threads)

| Case | Chunks | Positions | Reader waits (chunk results) | Draw catch-ups | In-flight max | Reads cached |
|---|---:|---:|---|---:|---:|---:|
| `fe.ug10mb` | 9,766 | 10,000,000 | 2, 0.000 s | 0 | 40 | 553 |
| `fe.myh.chr20` | 61,549 | 63,025,520 | 28, 0.007 s | 1 | 40 | 623 |
| `vcf.ug10mb` | 9,766 | 10,000,000 | 2, 0.004 s | 0 | 40 | 5,019 |
| `vcf.myh.chr20` | 61,549 | 63,025,520 | 152, 0.120 s | 1 | 40 | 1,179 |
| `gvcf.ug10mb` | 9,766 | 10,000,000 | 2, 0.026 s | 0 | 40 | 9,211 |
| `gvcf.myh.xnonpar` | 148,664 | 152,231,523 | 431, 0.428 s | 0 | 40 | 1,937 |

## Performance items from the reviews

1. **Short chunks near a bound (Task 4).** Chunks average about 1,020 positions in every case
   (positions per chunk over chunks), the reader waited for chunk results for under 0.5 s of runs
   of 4 to 35 s, and the bounds were never reached with deep pile-ups on any of these inputs.
   Decision: no change.
2. **VCF draw catch-ups (Task 5).** 0 catch-ups on heavily downsampled `ug10mb` (VCF 0.997 of
   main at 10 threads, 0.957 at 1) and 1 on `myh.chr20` (0.969). Decision: no change.
3. **Read-front allocations (Task 2).** The reader is not the bound: in `gvcf.myh.xnonpar` at 10
   threads the reader waited for room 4,658 times, 12.2 s of the 24.2 s run, and for chunk results
   0.45 s. Decision: no change.

## Chosen defaults

Unchanged: positions 1,024, chunks in flight 4 x workers, ahead positions 65,536, ahead reads
262,144. No row stayed `SLOWER` and the front end gains over 1.5x, so no tuning sweep was run, and
no code changed in this task.

## GVCF no-read output

`gvcf.myh.xnonpar`, 10 threads (one run, `RGATK_HC_STATS=1`): ordered stage busy 7.541 s of the
24.164 s run (31.2%; combiner 5.463 s, writer 2.079 s); ordered stage waited for results 15.6 s;
the reader waited for room 12.2 s. The reader's own busy share is therefore at most about 50%
(24.2 s minus 12.2 s waiting for room, minus 0.45 s for chunk results), and the ordered stage is
31% busy. Moving `no_read_output` to the workers is left to the user's decision; the numbers do
not show the reader or ordered stage as the bound on the Mac.

## Linux

Pending: the 32-thread handoff (design "Calls I made"; md5s `vcf.ug10mb` `a3474b18...`,
`vcf.ug.chr20` `01aecab5...`, `gvcf.myh.xnonpar` `1aa06b48...`, `gvcf.myh.wg` `0240f5da...`).
