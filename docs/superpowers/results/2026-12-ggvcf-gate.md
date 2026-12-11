# GenotypeGVCFs plan 7 results: real-data gate, whole genome

Date: 2026-12-11. rgatk at the commit that adds this file (branch `ggvcf`; the code is at
37b5573, Task 7). GATK 4.6.2.0 (htsjdk 4.2.0, Java 17, `-Xmx16g`, GKL not loaded) ran one JVM at a
time, in Task 1; its outputs were reused here (`SKIP_GATK=1`), not rerun.

## Verdict

- **Real-data gate: PASS on all six cases, the whole genome included** (`ALL GATES PASS`). The
  header is identical apart from GenotypeGVCFs' own `##GATKCommandLine` line (the input's
  HaplotypeCaller `##GATKCommandLine` and `##source` lines are compared and identical). Every
  record is identical, and rgatk's records are `cmp`-identical across thread counts.
  - The five regional cases give 87,290 identical records at 1 and 10 threads.
  - The whole genome gives 1,777,249 identical records at 1 and 10 threads.
- **No fix was needed.** Every real-data record matched on the first run.
- **The conditional `*` variant (workers compute both `*` outcomes) was not built**: its trigger
  does not hold (see "Ordered stage and deferred `*` records").
- **Speed.** Whole genome: GATK 130.1 s, rgatk 22.6 s at 1 thread (5.8x) and **5.49 s at 10
  threads (23.7x)**.
- **Memory.** Whole genome at 10 threads: 55 MiB peak footprint against GATK's 1,297 MiB, 2.2
  times chr20's 25 MiB. Investigated (see "Memory"): the excess is the `.tbi` index built in
  memory, which follows the reference span the output covers, and the threads' working set, which
  levels off at about 32 MiB from chromosomes 1–6 on (42 % of the variant lines); chr20 is too
  short to reach it. Both are bounded whatever the input's length (the index by the
  reference). The chunk size and pool stay at their defaults.
- **Known differences: none.** (BGZF and `.tbi` bytes are not compared with GATK's, as for
  HaplotypeCaller.)

## Cases (`scripts/gate/ggvcf.sh`)

The inputs are the plan-6 Mac GATK HaplotypeCaller gVCFs (`data/hc/gvcf/<case>/gatk.g.vcf.gz`,
`docs/superpowers/results/2026-12-hc-gvcf-gate.md`).

| Case | gVCF from | Ploidy | Reference | Threads | Result |
|---|---|---:|---|---|---|
| `myh.mt` | private WGS CRAM (`MyHeritage_full_sequencing.cram`, ~2.5x), `-L MT` | 1 | hs37d5 | 1, 10 | PASS, PASS |
| `myh.xnonpar` | the same CRAM, X outside the PARs | 1 | hs37d5 | 1, 10 | PASS, PASS |
| `myh.chr20` | the same CRAM, chromosome 20 | 2 | hs37d5 | 1, 10 | PASS, PASS |
| `ug10mb` | Ultima HG002 chr20:1-10 Mb (~30–40x), wgsextract-cli's bands | 2 | GRCh38 | 1, 10 | PASS, PASS |
| `ug10mb.default` | the same, GATK's default bands | 2 | GRCh38 | 1, 10 | PASS, PASS |
| `myh.wg` | the private CRAM, whole genome | 2 | hs37d5 | 1, 10 | PASS, PASS |

Records (identical in GATK and rgatk; aggregate counts only):

| Case | gVCF records | gVCF variant records | Output records | Multi-allelic | With `*` | Deferred `*` records |
|---|---:|---:|---:|---:|---:|---:|
| `myh.mt` | 28 | 12 | 12 | 0 | 0 | 0 |
| `myh.xnonpar` | 9,463,757 | 28,601 | 26,010 | 0 | 0 | 90 |
| `myh.chr20` | 1,341,415 | 43,592 | 38,092 | 30 | 8 | 146 |
| `ug10mb` | 309,193 | 30,686 | 23,588 | 257 | 93 | 335 |
| `ug10mb.default` | 1,369,873 | 30,686 | 23,588 | 257 | 93 | 335 |
| `myh.wg` | 58,749,130 | 1,993,917 | 1,777,249 | 1,655 | 519 | 8,476 |

"gVCF variant records" are the input records that are not `<NON_REF>` blocks: the reader skips
the blocks, which always drop at gate 1. "Deferred" records are those whose merged alleles hold
`*`, finished in the ordered stage against the live deletion queue (`RGATK_HC_STATS`); most of
them are written without `*` or dropped.

PASS lines (`SKIP_GATK=1 scripts/gate/ggvcf.sh`, then `WG_THREADS=1,10` for the whole genome's
1-thread run; each also printed `header: identical`):

    myh.mt t1/t10           records: identical (12 records)        GATE PASS, t10 identical to t1
    myh.xnonpar t1/t10      records: identical (26010 records)     GATE PASS, t10 identical to t1
    myh.chr20 t1/t10        records: identical (38092 records)     GATE PASS, t10 identical to t1
    ug10mb t1/t10           records: identical (23588 records)     GATE PASS, t10 identical to t1
    ug10mb.default t1/t10   records: identical (23588 records)     GATE PASS, t10 identical to t1
    myh.wg t10              records: identical (1777249 records)   GATE PASS
    ALL GATES PASS
    myh.wg t1/t10 (x3)      records: identical (1777249 records)   GATE PASS, t10 identical to t1

The whole genome at 32 threads (Linux, `WG_THREADS=32` against the Mac GATK output) was not run
in this task.

## Timings

Apple M5, 10 cores, 32 GB. **Measured on a shared machine**: no other JVM or build ran, but the
desktop session was in use (load average about 3 before the runs; Spotlight indexed the new
outputs during them). rgatk: three rounds, run one after another, the median shown (each round
`SKIP_GATK=1 WG_THREADS=1,10 scripts/gate/ggvcf.sh myh.chr20 myh.wg`). GATK: its one Task 1 run
per case (one JVM at a time, `-Xmx16g`). Under `scripts/lib/time-l` (BSD `time -l`); peak
footprint is macOS's "peak memory footprint" (max RSS counts freed allocator memory).

| Case | GATK | rgatk, 1 thread | rgatk, 10 threads | Speed-up at 10 threads |
|---|---:|---:|---:|---:|
| `myh.chr20` | 8.68 s, 1,238 MiB | 0.54 s, 4 MiB | **0.15 s**, 25 MiB | 58x |
| `myh.wg` | 130.09 s, 1,297 MiB | 22.60 s, 30 MiB | **5.49 s**, 55 MiB | 23.7x |

The three rounds: chr20 1 thread 0.52, 0.54, 0.55 s (4, 4, 4 MiB); 10 threads 0.13, 0.15, 0.15 s
(29, 23, 25 MiB); whole genome 1 thread 22.60, 22.50, 22.89 s (30, 29, 30 MiB); 10 threads 5.36,
5.54, 5.49 s (55, 53, 55 MiB).

The other cases, from the full gate run (one run each, same conditions):

| Case | GATK | rgatk, 1 thread | rgatk, 10 threads |
|---|---:|---:|---:|
| `myh.mt` | 0.75 s, 327 MiB | 0.01 s, 3 MiB | 0.00 s, 3 MiB |
| `myh.xnonpar` | 26.66 s, 2,832 MiB | 1.22 s, 5 MiB | 0.83 s, 13 MiB |
| `ug10mb` | 4.02 s, 389 MiB | 0.33 s, 6 MiB | 0.08 s, 42 MiB |
| `ug10mb.default` | 4.58 s, 1,151 MiB | 0.45 s, 6 MiB | 0.14 s, 22 MiB |

At 10 threads the whole genome is bound by the reader (decompressing and splitting the 794 MB
gVCF, 59 M lines): the ordered stage waited for results 4.0 s of the 5.5 s run, the workers slept
about 1,960 times and the reader never waited for room (`reader waited for room 0 times`).

## Memory

The whole genome's peak footprint at 10 threads (median 55 MiB) is 2.2 times chr20's (25 MiB).
The plan asks for anything above 1.5 times to be investigated (design Goal 4: memory independent
of the input size). It has two parts; both are bounded whatever the input's length.

**1. The `.tbi` index, built in memory.** One run each, by output type (the same build, run one
after another):

| Output | chr20, 1 thread | chr20, 10 threads | Whole genome, 1 thread | Whole genome, 10 threads |
|---|---:|---:|---:|---:|
| `.vcf.gz` with `.tbi` | 4 MiB | 26 MiB | 29 MiB | 49 MiB |
| `.vcf.gz`, `--create-output-variant-index false` | – | – | 25 MiB | 56 MiB |
| plain `.vcf` | 3 MiB | 21 MiB | 3 MiB | 33 MiB |

At one thread the whole genome takes 3 MiB with plain output and 25–29 MiB with BGZF output.
The difference is the tabix indexer (noodles `tabix::index::Indexer`, in the `VcfWriter` that
HaplotypeCaller shares). It keeps one bin, with its merged chunk list, per occupied 16 kb window,
and an 8-byte linear-index entry per 16 kb, and builds a second bin map when it finishes the index
at the end. Its size follows the reference span the output covers (hs37d5's 3.1 Gb is at most
about 190,000 leaf windows), not the number of records. htsjdk's on-the-fly index holds the same
in GATK's heap. `VcfWriter` feeds the indexer even with `--create-output-variant-index false`
(only the `.tbi` file is not written), hence the same figure in that row. Skipping the indexer
there is a possible small follow-up (it is HaplotypeCaller's writer too); it does not affect
wgsextract-cli, which writes the index.

**2. The threads.** At 10 threads the plain-output footprint is 21 MiB on chr20 and 33 MiB on the
whole genome. It does not keep growing with the input. Nested subsets of the whole-genome gVCF
(the same file cut after a chromosome, bgzipped and indexed; plain output, 10 threads, two runs
each):

| Input | Variant lines | Output records | Peak footprint |
|---|---:|---:|---:|
| chromosome 1 | 154,030 | 137,856 | 22, 19 MiB |
| chromosomes 1–6 | 834,769 | 751,960 | 31, 33 MiB |
| chromosomes 1–12 | 1,414,579 | 1,270,398 | 31, 33 MiB |
| whole genome | 1,993,917 | 1,777,249 | 32, 33 MiB |

The footprint levels off at about 32 MiB from chromosomes 1–6 on, for 2.4 times more input. chr20
(43,592 variant lines, about 43 chunks) is too short to reach that level.

What the threads hold: the gVCF decompression and BGZF writer pipeline queues (fixed), and the
chunks in flight. At most `pool_window` = max(64, 32 × threads) chunks (320 at 10 threads) of
`chunk_records` (1,024) raw lines are with the workers; that is outside the results' byte budget.
The whole genome's variant lines average 188.6 bytes, so with the 48-byte `RawRecord` and
allocator rounding a full pool is about 320 × 1,024 × 250 bytes ≈ 80 MiB. It fills only when the
workers fall behind the reader, which did not happen here: the run is reader-bound and the reader
never waited for room. Waiting results are under `par::Window`'s byte budget, as in
HaplotypeCaller; the ordered stage is busy a quarter of the run, so they stay few.

A run with `chunk_records` = 256 (a local build, not committed) gave 26–28 MiB on the whole genome
and 13–14 MiB on chr20, plain output, at the same speed (5.28 and 5.41 s), with records identical
to the gate's.

**Decision: the defaults stay** (`chunk_records` 1,024, the pool at `pool_window`). The whole
genome peaks at 55 MiB at 10 threads, about 3–5 % of HaplotypeCaller's whole-genome footprint
(1,051 MiB VCF, 1,729 MiB GVCF, `2026-12-hc-performance.md`) and 4 % of GATK GenotypeGVCFs'
1,297 MiB; the worst case of the raw lines is about 80 MiB. 256-line chunks would save about 7 MiB
and are noted as an option, not taken.

## Ordered stage and deferred `*` records

`RGATK_HC_STATS=1` prints the ordered stage's busy time against the run's wall time, and the
part spent finishing the deferred `*` records (`crates/rgatk-hc/src/ggvcf/run.rs`,
`OrderedTimes`):

| Case | Threads | Run | Ordered stage busy | Share | Deferred records | Their time |
|---|---:|---:|---:|---:|---:|---:|
| `myh.chr20` | 1 | 0.527 s | 0.090 s | 17.1 % | 146 | 0.001 s |
| `myh.chr20` | 10 | 0.135 s | 0.030 s | 21.9 % | 146 | 0.001 s |
| `myh.xnonpar` | 10 | 0.831 s | 0.020 s | 2.4 % | 90 | 0.000 s |
| `ug10mb` | 10 | 0.080 s | 0.029 s | 36.1 % | 335 | 0.003 s |
| `ug10mb.default` | 10 | 0.139 s | 0.021 s | 15.3 % | 335 | 0.003 s |
| `myh.wg` | 1 | 22.594 s | 3.890 s | 17.2 % | 8,476 | 0.045 s |
| `myh.wg` | 10 | 5.492 s | 1.356 s | 24.7 % | 8,476 | 0.064 s |

(The 1-thread rows and the whole genome at 10 threads are each the median timing round; the
other 10-thread rows are from the Step 1 and full gate runs.)

The plan's trigger for the both-outcomes variant (workers return `regenotype` with `*` kept and
dropped, `OrderedStage::take` picking one) was: at 10 threads, the ordered stage busy more than
half the run, and the deferred records most of that time. On chr20 the stage is busy 21.9 % and
the deferred records take 0.001 s of its 0.030 s; on the whole genome 24.7 %, and 0.064 s of
1.356 s (4.7 %). **Neither condition holds; the variant was not built.** The rest of the
ordered stage's time is taking the called records (the deletion queue), the QD draws and handing
the records to the writer.

## Recon §13 answers that differed from the recon

The oracle (Task 1, `goldens_answer_recon_questions` in `crates/rgatk-hc/tests/ggvcf_golden.rs`)
confirmed the recon on every question but these:

- **Q14 (a variant record without INFO `DP`).** The recon (§4 step 2, §13 Q14) predicted a drop at
  gate 1. GATK writes the record, with `DP` filled from FORMAT `DP` by the merger
  (`ReferenceConfidenceVariantContextMerger`, as the plan's note said). INFO `DP=0` does drop at
  gate 1. rgatk follows the oracle.
- **Q8 (a re-call to `0/0` with QUAL ≥ 30).** The recon's suggested input (`PL=0,20,3000`) falls
  below QUAL 30 and is never written. The case is reachable another way: a spurious `*` whose
  QUAL comes from the `*|C` genotype, re-called over {REF, C} to `0/0`. It drops at gate 2 and
  draws no QD number.
- **Q16 (partial output).** The recon asked; GATK leaves a partial `out.vcf` when a record's
  contig is missing from the reference (every record before it). rgatk deliberately leaves no
  `-O` file and no `.tbi` on any failure (Global Constraints); the error text is GATK's.

Answered where the recon left the question open:

- **Q6 (QUAL boundary).** `PL=n,0,400` gives QUAL n − 7.36; n ≤ 37 is not written, n ≥ 38
  is.
- **Q18 (`--only-output-calls-starting-in-intervals` without `-L`).** GATK errors (exit 3); rgatk
  refuses it at a non-default value (Task 7).

## Reproduce

    # every gate (GATK outputs in data/ggvcf/<case>/ reused; SKIP_GATK=0 reruns GATK):
    SKIP_GATK=1 scripts/gate/ggvcf.sh [CASE]...
    # the whole genome at 1 and 10 threads:
    SKIP_GATK=1 WG_THREADS=1,10 scripts/gate/ggvcf.sh myh.wg

The exact GATK argument lists are in `data/ggvcf/<case>/gatk.cmd` (not committed).
