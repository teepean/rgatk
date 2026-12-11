# HaplotypeCaller performance: helpers, memory-bounded window, writer pipeline

Results of the performance plan (helpers for heavy regions, a memory-bounded read window, and the
BGZF writer pipeline) on top of the vectorised PairHMM and Smith-Waterman. Branch `hc-perf`,
HEAD e116bb0 for the Mac gates below (the final fix wave, 9db3d74, came after; see its section). Output is unchanged: every gate below compares against the same GATK 4.6.2.0
outputs as the plan 5 (`2026-12-hc-threads-gate.md`) and plan 6 (`2026-12-hc-gvcf-gate.md`)
gates.

All Mac timings were measured on a machine where other jobs were running (load average about 35
at the end of the runs), so they are conservative and not comparable to an idle machine. The
baselines are the plan 5 and 6 figures, also from a shared machine. Peak footprint is macOS's
"peak memory footprint" from `time -l`.

## Mac gates (Apple M5, 10 cores, 32 GB)

The Mac gate numbers in this section and the next were measured at e116bb0, before the final fix
wave. The fix wave changes wake-ups and freeing only; the records are identical (its own Mac A/B is
in "Final fix wave" below).

Every case printed `GATE PASS` (header identical apart from `##GATKCommandLine`, records
identical to GATK's), and the records at 10 threads are `cmp`-identical to those at 1 thread
where both were run.

| Mode | Case | Threads | Records | Result |
|---|---|---|---:|---|
| VCF | `ug10mb` | 1, 10 | 23,586 | PASS, PASS, 10 identical to 1 |
| VCF | `myh.chr20` | 1, 10 | 38,092 | PASS, PASS, 10 identical to 1 |
| VCF | `ug.chr20` | 10 | 162,958 | PASS |
| VCF | `myh.wg` | 10 | 1,777,261 | PASS |
| GVCF | `myh.chr20` | 1, 10 | 1,341,415 | PASS, PASS, 10 identical to 1 (and to the earlier 2-thread run) |
| GVCF | `myh.xnonpar` | 10 | 9,463,757 | PASS (identical to the earlier 1-thread run) |
| GVCF | `myh.wg` | 10 | 58,749,130 (56,755,213 blocks, 1,993,917 variant records) | PASS |

## Wall time and memory against plan 5 and 6

rgatk wall time (peak footprint), this plan against the baseline:

| Mode | Case | Threads | GATK | Baseline (plan 5/6) | This plan |
|---|---|---:|---:|---:|---:|
| VCF | `myh.wg` | 10 | 18,962 s, 4,078 MiB | 3,927 s, 974 MiB | **1,426 s**, 1,051 MiB |
| VCF | `ug.chr20` | 10 | 5,578 s, 2,770 MiB | 1,519 s, 261 MiB | **412 s**, 215 MiB |
| VCF | `myh.chr20` | 10 | 372 s, 3,845 MiB | 35.1 s, 428 MiB | **26.3 s**, 410 MiB |
| VCF | `myh.chr20` | 1 | 372 s | 155.3 s, 363 MiB | **110.8 s**, 328 MiB |
| VCF | `ug10mb` | 10 | 441 s, 933 MiB | 82.1 s (first gate run) | **37.6 s**, 167 MiB |
| VCF | `ug10mb` | 1 | 441 s | 397.2 s (first gate run) | **187.5 s**, 84 MiB |
| GVCF | `myh.wg` | 10 | 22,580 s, 5,581 MiB | 2,941 s, 2,535 MiB | **1,701 s**, 1,729 MiB |
| GVCF | `myh.xnonpar` | 10 | 568 s, 2,985 MiB | 48.8 s, 1,272 MiB | **32.8 s**, 757 MiB |
| GVCF | `myh.chr20` | 10 | 417 s, 1,962 MiB | 43.3 s, 942 MiB | **27.9 s**, 590 MiB |
| GVCF | `myh.chr20` | 1 | 417 s | 190.1 s, 212 MiB | **129.6 s**, 351 MiB |

Whole genome against GATK: VCF 13.3x faster, GVCF 13.3x faster (plan 5/6: 4.8x and 7.7x). The 1-thread
`ug10mb` and the baseline `ug10mb` 10-thread figure come from the first plan 5 gate run, which
shared the machine with a JVM; the 1-thread gains also include the vectorised PairHMM merged from
main.

### Memory against the design's anti-goal (within 10% of the baseline)

| Whole genome, 10 threads | Baseline | Limit (+10%) | This plan | Verdict |
|---|---:|---:|---:|---|
| VCF | 974 MiB | 1,071 MiB | 1,051 MiB (+7.9%) | within 10% |
| GVCF | 2,535 MiB | 2,789 MiB | 1,729 MiB (-31.8%) | well under |

The VCF figure is close to the limit (max RSS 1,435 MiB); the GVCF whole genome now needs a third
less memory than before.

## Helper and ordered-stage statistics (`RGATK_HC_STATS=1`)

```
VCF  myh.wg 10     helpers: 7094 regions shared, 611616 units, 373591 run by helpers; reader waited 169.952s at downsampler draws
VCF  ug.chr20 10   helpers: 21661 regions shared, 757775 units, 493560 run by helpers; reader waited 119.439s at downsampler draws
VCF  myh.chr20 10  helpers: 221 regions shared, 4992 units, 3229 run by helpers; reader waited 0.450s at downsampler draws
VCF  ug10mb 10     helpers: 2958 regions shared, 60974 units, 43609 run by helpers; reader waited 0.000s at downsampler draws
GVCF myh.wg 10     ordered stage busy 96.696s of 1700.616s run (5.69%; combiner 88.811s, writer 7.885s)
                   helpers: 7095 regions shared, 608126 units, 367547 run by helpers; reader waited 0.000s at downsampler draws
GVCF myh.xnonpar 10 ordered stage busy 6.869s of 32.772s run (20.96%; combiner 5.132s, writer 1.738s)
                   helpers: 24 regions shared, 2485 units, 1806 run by helpers; reader waited 0.000s at downsampler draws
GVCF myh.chr20 10  ordered stage busy 2.111s of 27.906s run (7.56%; combiner 1.912s, writer 0.199s)
                   helpers: 221 regions shared, 4990 units, 3116 run by helpers; reader waited 0.000s at downsampler draws
GVCF myh.chr20 1   ordered stage busy 2.276s of 129.564s run (1.76%; combiner 0.907s, writer 1.369s)
```

About 60% of the helper units run on helper threads. The VCF runs show reader waits at the
downsampler draws (170 s of 1,426 s on the whole genome, 119 s of 412 s on `ug.chr20`).

The GVCF whole genome's ordered stage is busy 5.7% of the run (plan 6: 7.2%), `myh.xnonpar` 21.0%
(plan 6: 42.5%).

## Byte check

`myh.chr20` in GVCF mode, `--RGATK_THREADS 1` and `10`, with `--add-output-vcf-command-line
false`: the `.g.vcf.gz` files are `cmp`-identical and the `.tbi` files are `cmp`-identical (both
`cmp` exit 0). The writer pipeline therefore produces the same bytes as the synchronous writer at
one thread.

## Final fix wave (Mac A/B)

Fewer worker wake-ups and earlier freeing, no change to the records. Apple M5, mostly idle, runs
alternating; main = f835e7f, fix = 9db3d74. The X non-PAR GVCF and Ultima 10 Mb VCF records were
identical in every run.

| Run | main | fix |
|---|---|---|
| X non-PAR GVCF t32 wall | 33.4, 33.3 s | 31.7, 31.7 s |
| ... sys / involuntary ctx | 2.35, 2.38 s / 290k, 312k | 1.75, 1.72 s / 286k, 288k |
| ... ordered busy / footprint | 52 %, 54 % / 1390, 1193 MiB | 25 %, 23 % / 710, 727 MiB |
| X non-PAR GVCF t10 wall | 31.4, 31.9, 31.9 s | 32.0, 31.7, 31.7 s |
| ... sys / ctx / footprint | 2.36, 2.28, 2.27 s / 264k, 233k, 237k / 1004, 992, 998 MiB | 1.65, 1.57, 1.65 s / 225k, 212k, 226k / 748, 722, 742 MiB |
| Ultima 10 Mb VCF t10 wall | 36.2, 36.8 s | 36.8, 36.9 s |
| ... sys / ctx / footprint | 1.98, 1.99 s / 197k, 203k / 283, 265 MiB | 1.62, 1.66 s / 94k, 106k / 161, 160 MiB |

Wall time is a tie; system time, context switches and memory drop.

## Linux x86-64, 32 threads

Ryzen 9 9950X, 16 cores / 32 threads, idle box, one run at a time, `RGATK_HC_STATS=1`. Record
md5s matched in every run: `ug.chr20` 01aecab5833825f5513ae218fb23f753 (162,958 records); X non-PAR
GVCF 1aa06b48cf031b2925424260901e60ff (9,463,757 records).

`ug.chr20` VCF, 32 threads:

| Build | Wall | CPU | Peak memory |
|---|---:|---:|---:|
| main f835e7f | 245.7 s | 1,845 s user+sys | 783 MiB |
| e116bb0 | 174.8 s | 2,359 s | 661 MiB |
| fix 9db3d74 | 179.2 s | 2,356 s user, 35.0 s sys | 671 MiB |

Helpers (fix): 21,661 regions shared, 757,775 units, 660,887 run by helpers; the reader waited
22.7 s at downsampler draws. Target "under 600 s": met. GATK with GKL took 1,039 s on this box
(`docs/superpowers/results/2026-12-linux.md`).

X non-PAR GVCF: wall ties main at every thread count.

- t8: fix 29.20 s, main 28.94 s. t16: 31.07 s against 30.92 s. t32: fix 34.49, 34.05, 34.82 s
  against main 32.87, 33.98, 34.39 s.
- At t8 and t16 the fix uses less system time (2.72 against 3.78 s; 9.09 against 12.01 s), fewer
  context switches (0.59 M against 0.73 M; 2.17 M against 3.05 M) and less memory (455 against
  569 MiB; 455 against 624 MiB). Writer time is 1.96 against 10.89 s and 1.63 against 8.64 s.
- At t32 system time is about twice main's (55.9-62.5 s against 27.6-29.6 s), context switches
  9.3-10.2 M against 5.6-5.7 M, and peak RSS about 465 against 680 MiB. The cause left is idle
  workers parking and unparking about once per region (about 918 k worker sleeps at t16 and t32,
  about 13 % woken for nothing) while the run is reader-bound; it does not change wall time. A
  follow-up (spinning before parking, or capping the waiting workers) is noted.
- The unfixed e116bb0 at t32 had 39-41 s wall, 79-87 s system time and 12.0 M context switches.

Ordered-stage target "under 25 % busy at 32 threads": missed at t32 (40-59 %; main 50-62 %); met
at t16 (19.9 %) and on the Mac at t32 (23-25 %). Per the design a missed target is reported, not
blocking.

## Targets

Linux x86-64, 32 threads: `ug.chr20` VCF 179.2 s (target under 600 s: met); X non-PAR GVCF
ordered stage 40-59 % busy at t32 (target under 25 %: missed, see above).

On the Mac at 10 threads (not the targets, for reference): `ug.chr20` VCF 412 s; `myh.xnonpar`
GVCF ordered stage 21.0% busy.
