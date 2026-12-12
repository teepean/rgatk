# HaplotypeCaller flow mode results: front end and assembly (plan 3c-1a), VCF (plan 3c-1b)

The VCF gates of plan 3c-1b are in [their own section](#plan-3c-1b-flow-mode-vcf-gates) below.

Date: 2026-12-11. rgatk at the commit that adds this file. GATK 4.6.2.0 (htsjdk 4.2.0, Java 17
on the Mac, GKL not loaded), `--flow-mode ADVANCED -AX QualByDepth`, `GATK_XMX=16g`. Real data:
the deep Ultima 10 Mb BAM (`data/ug_chr20_10mb.sorted.bam`, GRCh38, the 10 Mb bed), ploidy 2.
Aggregate numbers only.

## Verdict

- **Region gate (Task 4): PASS.** `scripts/gate/hc-regions.sh` under the mode:
  62,915 regions (23,979 active); `--assembly-region-out` and the region rows identical.
- **Assembly gate (Task 6): PASS** (the part of the state that assembly writes).
  - GATK's flow-mode `--debug-assembly-region-state` holds, besides each region's reads and
    assembled haplotypes, the block allele filtering writes after the likelihoods
    (`AlleleFiltering.filterAlleles`: "There were N haplotypes found after subsetting by
    alleles"). That is plan 3c-1b work, and `rgatk-hc-regions` does not write it.
  - `scripts/gate/hc-assembly.sh` has an opt-in `ASSEMBLY_PART_ONLY=1` for this. It strips
    exactly those blocks (the header and its N lines) from a temporary copy of GATK's state, and
    fails if rgatk's state holds such a header. The same transform is `assembly_state` in
    `crates/rgatk-hc/tests/common/flowcases.rs`. With the flag off, the script compares the
    whole state as before. Flow-mode assembly gates keep the flag on, in 3c-1b too (see the
    3c-1b section).
  - The command:
    ```
    SKIP_GATK=1 STATE_ONLY=1 ASSEMBLY_PART_ONLY=1 \
      GATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' \
      RGATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' RGATK_HC_STATS=1 \
      scripts/gate/hc-assembly.sh data/ug_chr20_10mb.sorted.bam data/hc/regions/ref38/ref.fasta 2 \
      -L data/hc/regions/ug10mb/regions.bed data/hc/flow/ug10mb-assembly
    ```
  - Its result: 23,352 allele-filtering blocks stripped (one per region that reaches
    genotyping); `state: identical (2586578 lines)`; `GATE PASS`. Without the flag the same
    run differs in exactly those 23,352 regions.
  - Counts, both sides: 23,979 regions assembled, 475,707 haplotypes. rgatk: 327 assembled
    to the reference alone, 1,053 escalated past k=25, 627 without variation after trimming,
    23,352 reach genotyping.
- **Pruner tie cut-offs:** 16 regions where the adaptive pruner stopped at its 100-variant
  cap with tied chains queued (the documented identity-hash divergence). All 16 are identical
  to GATK, so no difference had to be accepted.
- **Golden gate: PASS.** The 28 exit-0 rows of `tests/fixtures/hc/flow_cases.tsv` give
  GATK's state up to assembly (`flow_assembly_golden.rs`), sequentially and on 1, 2, 3 and 8
  worker threads. The `flow_noisy` overrides (`-mbq 10`, `--adaptive-pruning false`,
  `--pruning-lod-threshold 2.302585092994046`) each change GATK's assembly, and rgatk follows
  each. The read-group errors (`err_no_fo`, `err_mc_text`) come at the first active region.
- **Pruner fixtures: PASS.** `AdaptiveChainPruner` on GATK-built read-threading graphs: 11 hand
  cases (a clean graph, reference-edge chains, more than 100 variant forks, seeding from 2 and
  from 3 seedable chain ends) and 1,500 random cases, at lod 3.0 and 2.302585092994046.
- **Normal mode unchanged: ALL GATES PASS on both gate sets**, re-run after the flow assembly
  was wired (`SKIP_GATK=1`, against the existing normal-mode GATK outputs):
  - `scripts/gate/hc-gate-all.sh ug10mb ug.chr20 myh.chr20`: 10 runs, every one `GATE PASS`,
    with records byte-identical across thread counts. That is 23,586 records (ug10mb, 1 and 10
    threads), 162,958 (ug.chr20, 1, 2, 3 and 10 threads) and 38,092 (myh.chr20, 1, 2, 3 and
    10 threads).
  - `scripts/gate/hc-gvcf-gate-all.sh ug10mb myh.mt`: 4 runs, every one `GATE PASS`, with
    records byte-identical across thread counts. That is 309,193 records (ug10mb, 1 and 10
    threads) and 28 (myh.mt, 1 and 10 threads).
  - Normal-mode workspace tests: all pass (1,079 passed, 0 failed).

## Timings (ug10mb, Mac, 10 cores)

| Run | rgatk | GATK |
|---|---|---|
| Regions only, 1 thread | 8.3 s, 78 MiB | 6,902 s, 976 MiB (full HaplotypeCaller at DEBUG verbosity) |
| Assembly (`rgatk-hc-regions`, 1 thread) | 132 s, 199 MiB | 319 s, 1,243 MiB (full HaplotypeCaller) |

GATK's times are for its whole run, so they bound its assembly work from above.

## Plan 3c-1b: flow-mode VCF gates

Date: 2026-12-12. rgatk at the commit that adds this section (branch `flow-3c1b`). GATK 4.6.2.0
on the Mac (Java 17, `GATK_XMX=16g`); its outputs are the 3c-1a oracle runs, reused with
`SKIP_GATK=1`. Real data: the deep Ultima 10 Mb BAM (`data/ug_chr20_10mb.sorted.bam`, GRCh38,
the 10 Mb bed) and its CRAM 3.0 copy. Aggregate numbers only.

### Verdict: ALL GATES PASS

`SKIP_GATK=1 scripts/gate/hc-flow.sh` (cases `ug10mb`, `ug10mb.cram`, `ploidy1-nofilter`;
`--RGATK_THREADS` 1 and 10; `RGATK_HC_STATS=1`):

```
GATE PASS ug10mb t1
GATE PASS ug10mb t10
GATE PASS ug10mb.cram t1
GATE PASS ug10mb.cram t10
GATE PASS ploidy1-nofilter t1
GATE PASS ploidy1-nofilter t10
ALL GATES PASS
```

Every run's header (without `##GATKCommandLine`) and records are `cmp`-identical to GATK's,
and the 10-thread run's to the 1-thread run's.

| Case | Ploidy, options | GATK record md5 (pinned) | Records | SUSP | `XC=1` | `FILTERED_HAPS>0` | Tie cut-off regions |
|---|---|---|---|---|---|---|---|
| `ug10mb` | 2 | `e894f2d1ace52f2df999121e1afbf170` | 18,081 | 3,331 | 307 | 10,210 | 16 |
| `ug10mb.cram` | 2 | `e894f2d1ace52f2df999121e1afbf170` (same as the BAM) | 18,081 | 3,331 | 307 | 10,210 | 16 |
| `ploidy1-nofilter` | 1, `--flow-filter-alleles false`, a 500 kb interval | `074f820067407c111a1260b2e32c8bae` | 200 | 0 | 4 | 0 | 0 |

The counts are the same on both sides (GATK and rgatk at 1 and 10 threads). SUSP is
`SUSP_NOISY_ADJACENT_TP_VARIANT`.

- **Pruner tie cut-offs.** rgatk reports 16 regions (`RGATK_HC_STATS flow pruner tie cut-off`)
  where the adaptive pruner stopped at its cap with tied chains queued, the same 16 in the BAM
  and the CRAM run and at 1 and 10 threads. Every record in them is identical to GATK's: **no
  record difference had to be accepted** under the pruner-divergence rule (0 differing records,
  0 of them outside a tie region).
- **Threads.** The records and header are identical at 1 and 10 threads. The `.vcf.gz` files
  differ only in their `##GATKCommandLine` line, which holds the run's own argv
  (`--RGATK_THREADS`, the output path) and date.
- **Assembly state.** `rgatk-hc-regions` still does not write the allele-filtering blocks that
  GATK puts into `--debug-assembly-region-state` after the likelihoods (ruling R3: debug output
  only, not part of the VCF). The flow assembly gates therefore keep `ASSEMBLY_PART_ONLY=1`.
  Allele filtering itself is checked by the allele-filtering fixtures (Task 4) and by the VCF
  gates above.
- **Ploidy 1 with filtering** (the rgatk-only `FlowModePloidy1` path) has no GATK truth; it is
  covered by the `flow_basic.p1` golden row and by Task 8's indirect checks (below).

### Timings (idle Mac, 10 cores)

From `gatk.log` and the gate's `rgatk.t<N>.log` (BSD `time -l`; peak memory footprint).

| Case | GATK | rgatk, 1 thread | rgatk, 10 threads |
|---|---|---|---|
| `ug10mb` | 328.2 s, 1,211 MiB | 200.9 s, 188 MiB | 35.6 s, 282 MiB |
| `ug10mb.cram` | 324.2 s, 1,419 MiB | 204.6 s, 302 MiB | 36.4 s, 407 MiB |
| `ploidy1-nofilter` | 18.4 s, 804 MiB | 10.3 s, 99 MiB | 1.8 s, 183 MiB |

Against the aims (reported, not gated), all met on `ug10mb`:
- 10 threads at least 5x faster than GATK's 328 s (about 65 s or less): 35.6 s, 9.2x;
- 1 thread no slower than 328 s: 200.9 s, 1.6x faster;
- peak footprint at most GATK's 1.2 GiB: 188 MiB (1 thread), 282 MiB (10 threads).

No profile was needed.

### ug.chr20: BAM and CRAM truths differ

The full chromosome 20 cases (`ug.chr20`, `ug.chr20.cram`, and the spot interval
`ug.chr20.spot`) are pinned in `scripts/gate/hc-flow.sh` and are run on the Linux box. Their
GATK truth comes from Linux with `-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic`, verified
by reproducing the Mac md5s of `ug10mb`, `ploidy1-nofilter` and `ug.chr20.spot`. The BAM truth
(127,067 records) and the CRAM truth (127,022 records) differ, although both files hold the same
reads: GATK flow mode depends on the input order among reads with equal start positions, and the
two files order some of those reads differently. rgatk reads each file in its own order and must
match each truth.

### Gate script fixes

`scripts/gate/hc-flow.sh` (committed before the runs):
- record md5 pins for `ug.chr20.spot` (Mac), `ug.chr20` and `ug.chr20.cram` (Linux truth);
- any CRAM input without a `.crai` is indexed with `samtools index`, then checked for the
  `tp:B:c` flow tag;
- `split_vcf` returns non-zero on a failed decompression, and that is a gate failure;
- `cram_ok` drops samtools' broken-pipe messages, and lets any other message through;
- a GATK run records `GATK_JAVA_OPTS` and `GATK_XMX` in `gatk.jvm`. `gatk.cmd` is unchanged, so
  existing GATK outputs stay reusable.

### Normal mode unchanged: ALL GATES PASS on both gate sets

Re-run with this branch's release build (`SKIP_GATK=1` against the existing normal-mode GATK
outputs), every case except `myh.wg` (hours on the Mac; its code paths are covered by the
chromosome, X and MT cases):
- `scripts/gate/hc-gate-all.sh myh.chr20 myh.xnonpar myh.xpar ug10mb ug.chr20`: 12 runs, every
  one `GATE PASS`, `ALL GATES PASS`. Records are byte-identical across thread counts: 38,092
  (myh.chr20, 1, 2, 3 and 10 threads), 25,993 (myh.xnonpar, 10), 2,784 (myh.xpar, 10), 23,586
  (ug10mb, 1 and 10) and 162,958 (ug.chr20, 1, 2, 3 and 10).
- `scripts/gate/hc-gvcf-gate-all.sh myh.chr20 myh.xnonpar myh.mt ug10mb ug10mb.default`: 10
  runs, every one `GATE PASS`, `ALL GATES PASS`. Records are byte-identical across thread
  counts: 1,341,415 (myh.chr20, 1, 2 and 10 threads), 9,463,757 (myh.xnonpar, 1 and 10), 28
  (myh.mt, 1 and 10), 309,193 (ug10mb, 1 and 10) and 1,369,873 (ug10mb.default, 10).

### Ploidy 1 with allele filtering (Task 8): GATE PASS

GATK stops at `--sample-ploidy 1` with allele filtering, so there is no truth. rgatk runs the
filtering's RPL genotyping at ploidy 2 and writes its `##rgatkNote=<ID=FlowModePloidy1,...>`
line. `scripts/gate/hc-flow-ploidy1.sh` checks this indirectly on ug10mb (Mac, 10 cores):
- **Threads.** Ploidy 1 at 1, 2, 3, 8 and 10 threads: 7,205 records, byte-identical across
  thread counts. Each header has exactly one note line, verbatim, and each log has its warning
  once. Times: 205 s (1 thread), 108 s (2), 78 s (3), 43 s (8), 39 s (10). Peak footprint was
  at most 275 MiB.
- **The observer changes no output.** `rgatk-hc-regions -O … --flow-filter-digest-out` runs on
  one thread, at about 382 s for each ploidy. At ploidy 1 its records equal the 1-thread run's.
  At ploidy 2 they have GATK's pinned ug10mb record md5.
- **Filter equivalence.** Both digests have 23,352 regions that reach allele filtering. All
  23,352 ploidy-1 regions (100.00%) have a ploidy-2 region with the same span and reads. None
  of them differs in its kept haplotypes, suspicious locations or filtered count.
- **Haploid record checks** (`flow_ploidy1_real_data_checks`): all 7,205 ploidy-1 records pass,
  with 0 failures.
  - **Known gap: the plan made spec check 5 weaker.** The spec says QUAL follows from the PLs;
    the check is only that QUAL is at least 30. The spec says every ALT comes from a surviving
    haplotype; the check is only that each POS is an event start of its region's ploidy-1
    digest (the surviving haplotypes' event starts), not that the ALT allele is one of their
    events. Both are documented here as a known gap, not closed.
- **Reported, not gated:**
  - 6,195 of the 6,197 ploidy-2 hom-alt sites (99.97%) are alt at ploidy 1.
  - In its 500 kb slice, 1 of the 200 records of GATK's `ploidy1-nofilter` run is missing from
    the ploidy-1 run with filtering.

### Legacy `kr`/`ti` reads (Task 10): PASS

rgatk now reads a flow read without `tp` as GATK does, through FlowBasedRead's vestigial paths:
`kr` (with the sparse `kh`/`kf`/`kd`) first, then `ti`. Before, such a read stopped the run.
- **What GATK does with them** (FlowBasedRead.java:214-223, 454-476, 999-1106):
  - Neither vestigial path sets `perHmerMinErrorProb`, so an empty cell is 0, not 0.001. A
    haplotype hmer that the matrix does not cover scores `log10(0)`.
  - A `kr` key is in the synthesis direction. `applyAlignment` flips the key and matrix of a
    reverse-strand read. Unless the read also has `ti`, it then clips the flows of the CIGAR's
    leading and trailing hard clips, so `kr` covers the read before its hard clips.
  - A `ti` read is keyed from its bases in the reference direction (`setDirection(REFERENCE)`)
    and is never flipped. The plan's "these reads keep the SYNTHESIS direction" holds for `kr`
    only.
  - `kd` phreds are quantized with a `float` bin size before `10^(-kd/10)`.
- **Matrices** (`flow_legacy_matrix_matches_gatk`, `tests/data/flow_legacy_reads.tsv`, section
  `legacy` of `hc-flow-fixtures.jsh`): 469 rows from 70 reads, all bit-identical to GATK.
  - There are 58 hand-made reads: both strands; hard, soft and mixed clips; every array type of
    `kr`/`kh`/`kf`/`kd` and `ti`; `kr` with `ti` or `tp`; and edge values.
  - The other 12 reads are sampled from the VCF fixtures.
  - The rows include 50 GATK errors, at GATK's trigger points: wrong tag types, short or
    out-of-range arrays, a missing `kd`, no qualities, hard clips beyond the key, and mc −1 and
    −2 (mc 0 builds).
- **VCF goldens** (`flow_matches_gatk_goldens`, at 1, 2, 3 and 8 threads and both splits):
  `flow_legacy_kr`, `flow_legacy_ti` and `flow_legacy_mixed` match byte for byte. The mixed
  fixture puts `tp`, `kr`, `ti` and `tp`+`kr` reads in the same regions. GATK exits 0 on each
  and writes 2 records (a het SNP and a het 2-base insertion). Their `.igv` and `.state`
  goldens match too (`flow_regions`, `flow_assembly_golden`). The flow goldens now hold 41
  rows, 31 of them `ok`, with 130 records in all.
- GATK logs `Vestigial read format detected: <read>` once per run on such reads. rgatk does not
  log this.

### Java `HashMap` tree bins in allele filtering (Task 11): modelled, region PASS

- **What happened.** On Linux the `ug.chr20` flow gate stopped with rgatk's internal error
  `Java HashMap tree bin in allele filtering` in 1 region. An error ends the run, so later
  regions were not reached. Allele filtering keeps haplotypes in Java `HashSet`s and a
  `HashMap`, and their iteration order decides the haplotype order genotyping sees. A bin of
  9 or more haplotypes in a table of 64 or more bins becomes a red-black *tree bin*, whose order
  rgatk did not model.
- **The fix.** `rgatk_java::hash_order::JavaHashOrder` now models tree bins from the clean-room
  spec `hashmap-tree-bins.md` (black-box JVM experiments; no OpenJDK source). It covers
  treeify, insertion, the growth split, `remove` and iterator removal, `removeAll`'s choice
  between them, and the copy constructors.
  - It matches the JVM on all 3,224 rows of `hash_order_tree.tsv`: 2,238 rows with tree bins,
    and the 164 `NONDET` rows as errors.
  - Allele filtering now takes GATK's `removeAll` path (`AbstractSet.removeAll`): `remove` per
    element when the set is larger than the list, and iterator removal otherwise.
- **What stays an error.** Two different haplotypes with equal hash codes meeting in a tree
  bin. `Haplotype` is not self-comparable, so Java orders them by identity hash codes, which
  no run reproduces. The error text now says so.
- **Count.** With `RGATK_HC_STATS=1`, rgatk names each region whose allele filtering built a
  tree bin (`RGATK_HC_STATS flow allele filter tree bin at …`).
- **Mac check of the failing region** (GATK 4.6.2.0, `GATK_XMX=16g`; rgatk at 1 and 8
  threads):
  - The run completes. Header (without `##GATKCommandLine`) and records are `cmp`-identical to
    GATK's, at both thread counts: 7 records, all with `FILTERED_HAPS>0`.
  - The region's allele filtering builds a tree bin, but never takes the `removeAll` iterator
    path: per-element `remove` gives the same records there.
  - The binary before the fix still stops there with the old error.
  - The full `ug.chr20` gate was rerun on Linux with this fix: see the Linux section below.

## Linux gates: ug.chr20 BAM and CRAM (Task 9): ALL GATES PASS

Date: 2026-12-12. Linux, Ryzen 9 9950X (32 threads), otherwise idle; rgatk on branch `flow-3c1b`
at `fd4c607`. Command: `RGATK_HC_STATS=1 SKIP_GATK=1 THREADS='1 32' scripts/gate/hc-flow.sh
ug.chr20 ug.chr20.cram`, with GATK's truth from earlier runs on the same box
(`GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic'`, `GATK_XMX=16g`). That
JVM printed `JMATH MATH == STRICTMATH` in the `jmath` check, and its GATK reproduced the Mac md5s
of `ug10mb`, `ploidy1-nofilter` and `ug.chr20.spot`. Aggregate numbers only.

```
GATE PASS ug.chr20 t1
GATE PASS ug.chr20 t32
GATE PASS ug.chr20.cram t1
GATE PASS ug.chr20.cram t32
ALL GATES PASS
```

- The header (3,394 lines) and the records equal GATK's in every run, and the 32-thread run's
  header and records are `cmp`-identical to the 1-thread run's, for both inputs.
- The earlier run on `21b11c5` (before Task 11) was GATE FAIL on all four: the tree-bin internal
  error in one region.

| Case | GATK record md5 (pinned) | Records | SUSP | `XC=1` | `FILTERED_HAPS>0` |
|---|---|---:|---:|---:|---:|
| `ug.chr20` BAM | `d060eb16c8a1215ca3f4907372dd34d1` | 127,067 | 22,957 | 1,714 | 77,041 |
| `ug.chr20.cram` | `467cabab44d59995f8cc2d6ab0f21305` | 127,022 | 22,942 | 1,714 | 77,011 |

The counts are equal to GATK's.

- **Tree-bin count (the design's "tree-bin count: 0, or the decision taken").** 1 region per run
  has an allele-filtering tree bin: the region that stopped the run on `21b11c5`. The decision is
  Task 11's clean-room model of Java's tree bins, which emulates it. Tree-bin errors: 0, and
  equal-hash ("Nondeterministic") errors: 0.
- **Pruner tie regions.** 170 per run (`RGATK_HC_STATS flow pruner tie cut-off`). No record
  differs from GATK's, so no divergence is accepted under the pruner rule.

### Timings and memory (idle Linux, 32 threads)

| Run | Time | Max RSS | Speed-up over GATK |
|---|---:|---:|---:|
| GATK BAM | 1,523.75 s | 2,952 MiB | |
| rgatk BAM, 1 thread | 1,313.38 s | 314 MiB | 1.16x |
| rgatk BAM, 32 threads | 111.12 s | 1,996 MiB | 13.7x |
| GATK CRAM | 1,591.97 s | 2,816 MiB | |
| rgatk CRAM, 1 thread | 1,339.10 s | 380 MiB | 1.19x |
| rgatk CRAM, 32 threads | 128.30 s | 2,139 MiB | 12.4x |

## Design gate table: every gate's result

| Design gate | Result |
|---|---|
| ug10mb BAM, ploidy 2 (Mac) | `GATE PASS ug10mb t1`, `GATE PASS ug10mb t10`; 18,081 records |
| ug10mb as CRAM, ploidy 2 (Mac) | `GATE PASS ug10mb.cram t1`, `GATE PASS ug10mb.cram t10`; 18,081 records |
| ug10mb, ploidy 1, `--flow-filter-alleles false` (Mac) | `GATE PASS ploidy1-nofilter t1`, `GATE PASS ploidy1-nofilter t10`; 200 records |
| ug10mb, ploidy 1 (no truth) | Task 8 indirect gate: PASS (7,205 records, identical at 1, 2, 3, 8, 10 threads) |
| ug.chr20 BAM, ploidy 2 (Linux) | `GATE PASS ug.chr20 t1`, `GATE PASS ug.chr20 t32`; 127,067 records |
| ug.chr20 CRAM, ploidy 2 (Linux) | `GATE PASS ug.chr20.cram t1`, `GATE PASS ug.chr20.cram t32`; 127,022 records |

Plan 3c-2 (`-ERC GVCF`) is not part of this plan.

## Oracle answers that contradicted the recon

- A read whose read group the header lacks fails at the downsampler's sample partitioner, in
  both modes, not at the likelihoods (R1 §1.4 predicted a `NullPointerException` there).
- Several error texts are GATK's exception messages rather than the recon's wording; the
  triggers are as R1 says. The flow-mode error goldens are 9 cases.
- On clean synthetic reads, the mode's overrides (`-mbq 10`, `--adaptive-pruning false`, the
  default lod, disqualification off, `mc:20`) leave GATK's output unchanged; a noisier fixture
  (`flow_noisy`) was needed for each to change it.
- GATK's flow-mode assembly-state file also carries allele filtering's blocks (above), which
  the plan's assembly gate did not allow for; hence `ASSEMBLY_PART_ONLY=1`.
