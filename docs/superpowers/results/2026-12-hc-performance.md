# HaplotypeCaller performance: helpers, memory-bounded window, writer pipeline

Results of the performance plan (helpers for heavy regions, a memory-bounded read window, and the
BGZF writer pipeline) on top of the vectorised PairHMM and Smith-Waterman. Branch `hc-perf`,
HEAD e116bb0. Output is unchanged: every gate below compares against the same GATK 4.6.2.0
outputs as the plan 5 (`2026-12-hc-threads-gate.md`) and plan 6 (`2026-12-hc-gvcf-gate.md`)
gates.

All Mac timings were measured on a machine where other jobs were running (load average about 35
at the end of the runs), so they are conservative and not comparable to an idle machine. The
baselines are the plan 5 and 6 figures, also from a shared machine. Peak footprint is macOS's
"peak memory footprint" from `time -l`.

## Mac gates (Apple M5, 10 cores, 32 GB)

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

## Targets

Linux x86-64, 32 threads: pending. The controller fills in this section: `ug.chr20` VCF
(target under 600 s) and `myh.xnonpar` GVCF (target: ordered stage busy under 25%), each with
wall time, peak memory and record md5.

On the Mac at 10 threads (not the targets, for reference): `ug.chr20` VCF 412 s; `myh.xnonpar`
GVCF ordered stage 21.0% busy.
