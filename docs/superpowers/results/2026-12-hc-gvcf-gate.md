# HaplotypeCaller plan 6 results: `-ERC GVCF` real-data gate

Date: 2026-12-10. rgatk at the commit that adds this file. GATK 4.6.2.0 (htsjdk 4.2.0, Java 17)
ran with GKL not loaded. The whole-genome oracle ran with `GATK_XMX=12g` (`-Xmx12g`, another JVM
ran alongside). The regional oracle logs do not record the heap: the `GATK_XMX=16g` the gate
printed for them was the gate's own default, not the reused run's (the gate now prints `reused
run` there). GVCF mode with wgsextract-cli's bands (`-GQB 10 -GQB 20 -GQB 30 -GQB 60`) unless
noted.

## Verdict

- **Golden gate: PASS.** The 89 GATK oracle cases in `tests/fixtures/hc/gvcf_cases.tsv`
  (`crates/rgatk-hc/tests/gvcf_golden.rs`) give GATK's GVCF at 1, 2, 3 and 8 threads.
- **Real-data gate: PASS on all six cases, the whole genome included.** The header is identical
  apart from `##GATKCommandLine`. Every record is identical, and the records are `cmp`-identical
  across thread counts.
  - The five regional cases give 12,484,266 identical records.
  - The whole genome (ploidy 2, no `-L`, 10 threads) gives 58,749,130.
  - That is 71,233,396 identical records in all.
- **The whole genome ran at 10 threads on the Mac.** Its 1-thread and 32-thread runs will be done
  on the Linux machine.
- **No fix was needed.** Every real-data record matched on the first run.
- **Known differences: none.** (BGZF and `.tbi` bytes are not reproduced, as in normal mode.)

## Cases (`scripts/gate/hc-gvcf-gate-all.sh`)

| Case | Input | Ploidy | Intervals / bands | Threads | Result |
|---|---|---:|---|---|---|
| `myh.chr20` | private WGS CRAM (`MyHeritage_full_sequencing.cram`, ~2.5x), hs37d5 | 2 | chromosome 20 bed | 1, 2, 10 | PASS |
| `myh.xnonpar` | the same CRAM | 1 | X outside the PARs (bed) | 1, 10 | PASS |
| `myh.mt` | the same CRAM | 1 | `-L MT` | 1, 10 | PASS |
| `ug10mb` | Ultima HG002 chr20:1-10 Mb (~30–40x), GRCh38 | 2 | its bed | 1, 10 | PASS |
| `ug10mb.default` | the same | 2 | its bed, GATK's default bands | 10 only | PASS |
| `myh.wg` | the private CRAM, whole genome | 2 | none | 10 (Mac; 1 and 32 on Linux later) | PASS |

Records (identical in GATK and rgatk):

| Case | Records | Reference blocks | Variant records |
|---|---:|---:|---:|
| `myh.chr20` | 1,341,415 | 1,297,823 | 43,592 |
| `myh.xnonpar` | 9,463,757 | 9,435,156 | 28,601 |
| `myh.mt` | 28 | 16 | 12 |
| `ug10mb` | 309,193 | 278,507 | 30,686 |
| `ug10mb.default` | 1,369,873 | 1,339,187 | 30,686 |
| `myh.wg` | 58,749,130 | 56,755,213 | 1,993,917 |

"Variant records" are the records that are not `<NON_REF>` blocks (`END=`): the called sites,
with an alternate allele besides `<NON_REF>`.

PASS lines (each gate prints `header: identical`, `records: identical (<n> records)` and, for
the second and later thread counts, `threads: identical to rgatk.t<N>`):

    myh.chr20 t1/t2/t10      records: identical (1341415 records)   GATE PASS (t2, t10 identical to t1)
    myh.xnonpar t1/t10       records: identical (9463757 records)   GATE PASS (t1 identical to t10)
    myh.mt t1/t10            records: identical (28 records)        GATE PASS (t10 identical to t1)
    ug10mb t1/t10            records: identical (309193 records)    GATE PASS (t10 identical to t1)
    ug10mb.default t10       records: identical (1369873 records)   GATE PASS
    myh.wg t10               records: identical (58749130 records)  GATE PASS
    ALL GATES PASS

## Timings and memory

**Provisional: measured while other jobs ran.** The Mac was shared: a single-threaded rgatk
benchmark from another checkout ran the whole time, and GATK's whole-genome GVCF oracle run (one
JVM, about 1 core) ran during the regional cases. 10-thread times in particular are inflated. Final idle-machine timings come later.
Under `scripts/lib/time-l` (BSD `time -l`); peak footprint is macOS's "peak memory footprint"
(max RSS counts freed allocator memory). GATK ran once per case, also while other jobs ran.

| Case | GATK | rgatk, 1 thread | rgatk, 2 threads | rgatk, 10 threads |
|---|---:|---:|---:|---:|
| `myh.chr20` | 416.9 s, 1,962 MiB | 190.1 s, 212 MiB | 99.1 s, 371 MiB | 43.3 s, 942 MiB |
| `myh.xnonpar` | 568.4 s, 2,985 MiB | 164.8 s, 619 MiB | – | 48.8 s, 1,272 MiB |
| `myh.mt` | 342.1 s, 559 MiB | 353.3 s, 37 MiB | – | 103.5 s, 133 MiB |
| `ug10mb` | 519.3 s, 1,079 MiB | 598.8 s, 87 MiB | – | 96.6 s, 267 MiB |
| `ug10mb.default` | 461.2 s, 1,031 MiB | – | – | 94.3 s, 258 MiB |
| `myh.wg` | 22,579.6 s, 5,581 MiB | Linux, later | – | 2,940.9 s, 2,535 MiB |

(rgatk's 10-thread chr20 and X non-PAR figures are from the reruns with the split counter
below. The X non-PAR 1-thread run was added in the final fix wave, at commit 5a89977, with the
same arguments as `hc-gvcf-gate-all.sh` and GATK's output reused; a GATK benchmark JVM from
another checkout ran during it.)

Memory: every rgatk footprint is below GATK's for the same case. On the whole genome, rgatk at 10
threads peaks at 2,535 MiB against GATK's 5,581 MiB (5.85 GB, `-Xmx12g`). At 10 threads rgatk
took 2,941 s against GATK's 22,580 s, 7.7 times faster (both provisional).

## Ordered stage (approach A) busy time

`RGATK_HC_STATS=1` makes rgatk print, at the end of a GVCF run, the ordered stage's busy time and
its share of the run's wall time (`crates/rgatk-hc/src/run.rs`, `OrderedStats`), split into the
combiner (deletion queue, deferred `*` regions, the block combiner: what approach B would move to
the workers) and the writer (VCF text, BGZF compression, the index):

| Case | Threads | Run | Ordered stage busy | Share | Combiner | Writer |
|---|---:|---:|---:|---:|---:|---:|
| `myh.chr20` | 1 | 190.0 s | 2.7 s | 1.4 % | – | – |
| `myh.chr20` | 2 | 99.0 s | 5.2 s | 5.3 % | – | – |
| `myh.chr20` | 10 | 43.3 s | 4.7 s | 10.8 % | 2.1 s | 2.6 s |
| `myh.xnonpar` | 1 | 164.8 s | 10.6 s | 6.4 % | 2.6 s | 8.0 s |
| `myh.xnonpar` | 10 | 48.7 s | 20.7 s | 42.5 % | 5.8 s | 14.9 s |
| `myh.mt` | 10 | 103.5 s | 0.02 s | 0.02 % | – | – |
| `ug10mb` | 10 | 96.5 s | 1.2 s | 1.2 % | – | – |
| `ug10mb.default` | 10 | 94.2 s | 2.9 s | 3.1 % | – | – |
| `myh.wg` | 10 | 2,940.2 s | 210.5 s | 7.2 % | 96.1 s | 114.4 s |

(– : the run was made before the split was added; the total is the same counter.)

Reading: the ordered stage never bounds these runs (its busy share stays below 50 % even on the
X non-PAR case: low-coverage haploid, about one block per 16 bases), and in the worst case
the writer, not the combiner, is most of it: approach B would remove at most the combiner's
5.8 s of 48.7 s.

On the whole genome, which is the deciding number, the ordered stage is busy 7.2 % of the run at
10 threads. The combiner accounts for 96 s of 2,940 s (3.3 %) and the writer for 114 s. **Approach
A stands; B is not taken up.** If the region work scaled linearly, the ordered stage would bound
the run only beyond about ten times today's thread count. If it ever does, the writer (BGZF compression) is the larger part to
move.

## Reproduce

    # GATK oracle outputs (once, in the background; the whole genome takes most of a day):
    GATK_ONLY=1 scripts/gate/hc-gvcf.sh INPUT REF PLOIDY [-L x]... [--default-bands] data/hc/gvcf/<case>
    # every gate (GATK outputs reused; a case whose GATK run is unfinished is NOT READY):
    scripts/gate/hc-gvcf-gate-all.sh [CASE]...

The exact GATK argument lists are in `data/hc/gvcf/<case>/gatk.cmd` (not committed).
