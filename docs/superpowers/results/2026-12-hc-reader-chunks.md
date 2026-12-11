# HaplotypeCaller reader step 2: pileups and activity on the workers (results)

Mac gates and timings of branch `hc-reader-chunks` (Tasks 1-6, head 8548dab) against GATK 4.6.2.0's
existing outputs, and against main 7a6ebf1 (main 90ec3f1 plus docs only, so the same code). The
CRAM is `MyHeritage_full_sequencing.cram`; numbers below are aggregates only.

All timings were measured on a shared Mac (M5, 10 cores, 32 GB) with nothing else heavy running
(load average about 4 at the start), one job at a time. Footprints are macOS's peak memory footprint
from `time -l`, in MiB throughout (the bench script prints "MB" but divides by 1,048,576). Output is unchanged: the records of every run equal main's and GATK's.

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

## ug.chr20 VCF gate (draw rule on real data)

Run on the Mac on this branch (head 8aa2506), reusing GATK's existing output. This is the case that
exercises the VCF downsampler draw rule on real data: 38 downsampled starts, against 0 on `ug10mb`
and 1 on `myh.chr20`. Timings are from a shared machine.

| Threads | Result | Records | Real time | Max RSS | Peak footprint |
|---:|---|---:|---:|---:|---:|
| 3 | GATE PASS | 162,958, identical to GATK's | 838.66 s | 439 MiB | 174 MiB |
| 10 | GATE PASS | 162,958, identical to GATK's | 408.87 s | 573 MiB | 260 MiB |

GATK 4.6.2.0 took 5,578.17 s (the earlier oracle run). Main's earlier `ug.chr20` VCF run at 10
threads was 412 s (see `2026-12-hc-performance.md`); cite it as an earlier-session comparison, not
an interleaved bench.

`RGATK_HC_STATS` at 10 threads: 62,957 chunks over 64,444,167 positions; the reader waited 100 times
(2.939 s) for chunk results; 38 draw catch-ups; at most 40 chunks in flight and 11,390 reads cached;
the reader waited 113.223 s at downsampler draws and 245.033 s for room (1,489 times, pool).

## Timings, before (main 7a6ebf1) against after

`scripts/gate/hc-reader-bench.sh @7a6ebf1 target/release ...`, two runs each, interleaved. Mean
real seconds (peak footprint); ratio is after/before, the bar is at most 1.03.

| Case | Threads | Before | After | Ratio | Verdict |
|---|---:|---:|---:|---:|---|
| `fe.ug10mb` (front end) | 1 | 8.84 s (74 MiB) | 8.48 s (73 MiB) | 0.959 | PASS |
| `fe.ug10mb` | 10 | (1 thread only) | 4.14 s (106 MiB) | 2.13x gain over before at 1 | |
| `fe.myh.chr20` (front end) | 1 | 8.22 s (476 MiB) | 7.79 s (467 MiB) | 0.948 | PASS |
| `fe.myh.chr20` | 10 | (1 thread only) | 3.88 s (491 MiB) | 2.12x gain over before at 1 | |
| `vcf.ug10mb` | 1 | 182.63 s (85 MiB) | 174.71 s (86 MiB) | 0.957 | PASS |
| `vcf.ug10mb` | 10 | 30.78 s (164 MiB) | 30.68 s (176 MiB) | 0.997 | PASS |
| `vcf.myh.chr20` | 1 | 101.55 s (285 MiB) | 101.08 s (281 MiB) | 0.995 | PASS |
| `vcf.myh.chr20` | 10 | 19.73 s (415 MiB) | 19.11 s (422 MiB) | 0.969 | PASS |
| `gvcf.ug10mb` | 1 | 194.19 s (89 MiB) | 193.81 s (89 MiB) | 0.998 | PASS |
| `gvcf.ug10mb` | 10 | 35.12 s (142 MiB) | 35.05 s (174 MiB) | 0.998 | PASS |
| `gvcf.myh.xnonpar` | 1 | 129.19 s (588 MiB) | 132.38 s (545 MiB) | 1.025 | PASS |
| `gvcf.myh.xnonpar` | 10 | 25.27 s (769 MiB) | 26.06 s (742 MiB) | 1.031 | SLOWER (noise, see below) |
| `gvcf.myh.xnonpar` rerun, 4 runs | 10 | 26.12 s (770 MiB) | 24.75 s (724 MiB) | 0.948 | PASS |

All full-run md5s equal main's (VCF ug10mb `a3474b18...`, GVCF xnonpar `1aa06b48...`, and so on).
The front-end md5 is that of the downsample-events file (identical both sides). It is empty for
`fe.ug10mb` (no downsampled starts) and holds one row for `fe.myh.chr20` (one downsampled start,
matching its 1 draw catch-up).

The one `SLOWER` row (1.031, a 0.001 miss) was rerun, and **only that row was rerun**. The other
rows were not repeated: they passed on their first two-run pair, at ratios from 0.948 to 1.025
(`gvcf.myh.xnonpar` at 1 thread, 1.025, is the closest).

The rerun was four interleaved runs per side in a second session, 0.948 (26.12 s before, 24.75 s
after). The "before" mean moved from 25.27 s to 26.12 s between the two sessions, so one pair of
runs on this shared machine is not precise to the 3% bar. Pooled over all six runs per side (the
two from the first session and the four from the rerun): before 25.84 s (25.15, 25.38, 25.82,
26.58, 27.20, 24.90), after 25.19 s (25.64, 26.48, 24.34, 24.99, 25.48, 24.21), ratio 0.975.

That `gvcf.myh.xnonpar` reads 1.025 at 1 thread, where the chunked reader is not used, shows a
spread of about 2.5% between two-run pairs on this machine. That 1.025 is left unexplained here:
it does not by itself prove the 1.031 was noise. The pooled six-run ratio of 0.975 is the evidence
that the 10-thread row is not slower; it comes from one case only.

The 10-thread front end is 2.1x faster than main's 1-thread front end on both cases, over the 1.5x
trigger. The full-run gain at 10 threads on the Mac is nil (ratios 0.969 to 1.0 on the VCF and
GVCF cases that passed first time). The stats lines below suggest the workers, not the reader, set
the pace there: in `gvcf.myh.xnonpar` at 10 threads the reader waited for room 12.2 s of a 24.2 s
run and for chunk results 0.45 s, and the ordered stage was busy 7.5 s of 24.2 s. This is from
one case and one run; it is not tested further. The gain is expected on the 32-thread Linux machine.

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
2. **VCF draw catch-ups (Task 5).** 0 catch-ups on `ug10mb`, which has no downsampled starts (VCF
   0.997 of main at 10 threads, 0.957 at 1), and 1 on `myh.chr20` (0.969). Neither stresses the
   rule; the `ug.chr20` run below (38 catch-ups, 113.223 s of reader wait at draws) does.
   Decision: no change.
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

Run by the "Linux version port" session after the merge. Before is main 90ec3f1, after is main
9ad2a3d (#17). The machine is the 32-thread x86 Ryzen box, `THREADS=32`, `RUNS=2`, interleaved. A
15 s CPU sampler saw no competing load above 50% for the whole run (one brief desktop blip).

**Every record md5 matched the expected value in every run, before and after**, and the bench ended
`ALL NOT SLOWER`.

| Case | Before | After | Ratio | Peak RSS before → after |
|---|---:|---:|---:|---|
| `fe.ug10mb` | (no t32 before) | 4.68 s (4.72, 4.64) | – | – → 139 MB |
| `vcf.ug10mb` | 18.89 s (18.89, 18.89) | 11.61 s (11.59, 11.62) | 0.615 | 158 → 234 MB |
| `vcf.ug.chr20` | 157.93 s (158.00, 157.85) | 116.61 s (116.60, 116.63) | 0.738 | 699 → 816 MB |
| `gvcf.myh.xnonpar` | 26.73 s (26.05, 27.41) | 22.29 s (22.06, 22.52) | 0.834 | 468 → 1,086 MB |
| `gvcf.myh.wg` | 879.60 s (881.23, 877.97) | 694.55 s (694.25, 694.86) | 0.790 | 1,978 → 2,276 MB |

Expected md5 of the records (Mac GATK's records, without GKL), matched in every run:

| Case | md5 | Records |
|---|---|---:|
| `vcf.ug10mb` | `a3474b1844c06e97f7d3f81c07d524bb` | 23,586 |
| `vcf.ug.chr20` | `01aecab5833825f5513ae218fb23f753` | 162,958 |
| `gvcf.myh.xnonpar` | `1aa06b48cf031b2925424260901e60ff` | 9,463,757 |
| `gvcf.myh.wg` | `0240f5da58dd80b361eac7f95eb9cff8` | 58,749,130 |

`fe.ug10mb` wrote no downsampling events (empty file), as on the Mac.

### RGATK_HC_STATS reader lines (32 threads, after, run 1)

| Case | Chunks | Positions | Reader waits (chunk results) | Draw catch-ups | In-flight max | Reads cached |
|---|---:|---:|---|---:|---:|---:|
| `fe.ug10mb` | 9,766 | 10,000,000 | 3, 0.001 s | 0 | 58 | 831 |
| `vcf.ug10mb` | 9,766 | 10,000,000 | 1, 0.001 s | 0 | 58 | 995 |
| `vcf.ug.chr20` | 62,956 | 64,444,167 | 45, 0.592 s | 38 | 111 | 12,476 |
| `gvcf.myh.xnonpar` | 148,679 | 152,231,523 | 5, 0.014 s | 0 | 128 | 1,418 |
| `gvcf.myh.wg` | 3,029,703 | 3,101,976,562 | 565, 7.294 s | 0 | 128 | 24,027 |

`vcf.ug.chr20` shows the same 38 draw catch-ups as the Mac t3/t10 gate.

### Ordered stage, helpers and waits (run 1, before → after)

| Case | Ordered busy | Ordered waited for results | Workers slept (woken for nothing) | Reader waited for room |
|---|---|---|---|---|
| `gvcf.myh.wg` | 167.7 of 881.2 s (19.0%) → 283.2 of 694.2 s (40.8%) | 1,486,524×, 706.2 s → 558,929×, 397.0 s | 21.40M (2.50M) → 21.46M (3.70M) | 64×, 41.0 s → 156×, 44.5 s |
| `gvcf.myh.xnonpar` | 17.7 of 26.1 s (68.1%) → 21.1 of 22.1 s (95.6%) | 20,876×, 7.9 s → 8×, 0.2 s | 918,568 → 959,663 | 0 → 9×, 1.2 s |
| `vcf.ug.chr20` | – | 48,245×, 156.0 s → 23,509×, 113.4 s | 536,919 (138,717) → 327,339 (44,652) | 3×, 1.7 s → 17×, 6.6 s |
| `vcf.ug10mb` | – | 7,836×, 18.6 s → 3,713×, 11.2 s | 88,070 → 55,784 | – |

Ordered busy splits (after): `gvcf.myh.wg` combiner 178.2 s, writer 105.0 s; `gvcf.myh.xnonpar`
combiner 12.3 s, writer 8.8 s. On `gvcf.myh.wg`, helpers shared 7,095 regions and 608,126 units;
helpers ran 488,636 units before and 472,993 after. On `vcf.ug.chr20` the reader waited at
downsampler draws 24.4 s before and 29.0 s after.

### What the Linux run shows

- At 32 threads the change pays: 0.62–0.83 of main's time, against 0.95–1.00 on the 10-core Mac.
  The reader was the limit at 32 threads; at 10 it was not.
- `gvcf.myh.xnonpar` is now bound by the ordered stage (95.6% busy, combiner and writer on one
  thread). That stage is the next ceiling for ploidy-1 GVCF at high thread counts.
- On `gvcf.myh.wg` the ordered stage still waits 397 s of 694 s, so the workers or the reader remain
  the limit there.
- Peak RSS rises in every case, most on `gvcf.myh.xnonpar` (2.3×, 468 → 1,086 MB); `gvcf.myh.wg`
  rises 15% (1,978 → 2,276 MB). The rise follows from more chunks and cached reads in flight.
