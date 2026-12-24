# HaplotypeCaller flow mode GVCF results (plan 3c-2)

Date: 2026-12-12. GATK 4.6.2.0 on the Mac (Java 17, `GATK_XMX` 8g for the synthetic goldens and
16g for real data). Real data: the deep Ultima 10 Mb BAM and its CRAM copy (GRCh38, the 10 Mb
bed), and a 1 Mb spot of the Ultima chr20 BAM. Aggregate numbers only.

## Where GATK contradicted R4 (Task 1)

R4 is `docs/superpowers/research/2026-12-11-flow-mode/4-gvcf-flow.md`. The synthetic fixtures
of §4.8 were run through GATK; `flow_gvcf_goldens_answer_recon` (`crates/rgatk-hc/tests/
flow_golden.rs`) asserts GATK's answers. Three of them refine or differ from R4 or the plan:

- **T4 / hazard 2 (§4.6): the input-CIGAR form is unreachable; the hazard is live through
  realignment.**
  - R4 asked that a deletion next to an insertion index its next base as Java does. GATK's
    default `GoodCigarReadFilter` (`CigarUtils.isGood`: no consecutive indels) drops *input* reads
    whose CIGAR has one: the 4 `1D2I`/`2I1D` reads of `fg_delqual`. Both loci equal normal mode's.
  - Reads in a variant span reach the reference model realigned to their best haplotype
    (`AlignmentUtils.createReadAlignedToRef`). CigarBuilder writes a deletion before an adjacent
    insertion, so realigned reads can carry `D` directly followed by `I`.
  - `fg_delins` covers this. Its haplotype's 6-base replacement aligns as 6D6I; GATK's `-bamout`
    holds 13 reads realigned `76M6D6I…`. The first inserted base equals the third deleted base.
  - In flow mode its deletion quality there is that base's (Q40), not 30. The D3-D5 block's
    hom-var PL is 0 in flow mode and 120 in normal mode, and every other block is identical.
    Hazard 2 is live in GATK and covered.
- **T14 (§4.3, surprise 7): the GVCF REF/ALT PLs at the FRD site equal VCF mode's.** R4
  predicted that FRD with `<NON_REF>` as a foreign allele makes them differ. At the biallelic
  FRD site the gVCF's first three PLs are the VCF's, and differ only from `--apply-frd false`.
  `<NON_REF>`'s per-read likelihood is the worse concrete allele's, so as the foreign allele it
  lifts no homozygous genotype. No `fg_calls` site shows a difference.
- **T5 (plan Step 4): the flow DP equals normal mode's at single-end soft clips.** The plan
  expected it below. R4 predicted equal, and GATK agrees: normal mode hard-clips single-end
  reads' clips (no well-defined fragment), and flow mode reverts them and skips them by
  `os`/`oe`. Both leave them out of DP. The records still differ (GQ 75 against 69), since
  the reverted bases count in flow mode's indel-informativeness test. T6 (paired reads, reverted
  in both modes) gives the lower flow DP.

Every other T case answered as R4 predicted. T12 (ploidy 1 with allele filtering) crashes as in
VCF mode.

## Pinned GATK record md5s (Task 1 Step 3)

`gzip -dc gatk.g.vcf.gz | grep -v '^#' | md5`, pinned in `scripts/gate/hc-flow.sh`:

| case | record md5 | records | blocks | GATK time |
|---|---|---|---|---|
| `ug10mb.gvcf` | `d314c96ec9089f5a43e1e9f4efc03d24` | 199,645 | 175,668 | 423 s |
| `ug10mb.gvcf.default` | `15feb3e9c45d03a1367dfd61ffa0dd4d` | 1,118,454 | 1,094,477 | 395 s |
| `ug10mb.cram.gvcf` | `d314c96ec9089f5a43e1e9f4efc03d24` | 199,645 | 175,668 | 358 s |
| `ug10mb.cram.gvcf.default` | `15feb3e9c45d03a1367dfd61ffa0dd4d` | 1,118,454 | 1,094,477 | 358 s |
| `ploidy1-nofilter.gvcf` | `ddb33319f2926ea5cde15f4cddb628fc` | 2,651 | 1,405 | 19 s |
| `ug.chr20.spot.gvcf` | `60868e589437c3850a14f4d735e511e3` | 40,182 | 31,528 | 98 s |

- The CRAM gVCFs equal the BAM gVCFs record for record.
- The ploidy-2 10 Mb gVCFs carry 8,791 SUSP records, 465 XC=1 records and 14,927 with
  FILTERED_HAPS>0, in both band settings. The ploidy-1 run has no filtering keys; 42 records carry
  XC=1.
- `ug.chr20.gvcf` and `ug.chr20.cram.gvcf` are unpinned: their truth is the Linux task's.
- GenotypeGVCFs (`GATK_ONLY=1 scripts/gate/ggvcf.sh`) on the first five exits 0. The four 10 Mb
  cases give 18,081 records each, and `flow.ploidy1-nofilter.gvcf` gives 200.

## Synthetic goldens (Task 1)

- **Fixtures** (`scripts/oracle/make-hc-flow-fixtures.py`, reference `ref_flow_gvcf.fa`, loci
  in `tests/fixtures/hc/flow/gvcf_loci.tsv`):
  - `fg_delqual`: T1-T4, 9 loci;
  - `fg_softclip`: T5, T6;
  - `fg_lowmq_tails`: T7, T8;
  - `fg_disq`: T9;
  - `fg_calls`: T10, T11, T14, a `*` region and phasing;
  - `fg_delins`: hazard 2 through realignment.

  The existing fixture files are byte-identical.
- **Rows:** `flow_cases.tsv` has 36 GVCF rows and one new VCF row (`fg_calls`).
  - 34 GVCF rows exit 0. That includes the three `fg_*.g.p1` rows: no region reaches allele
    filtering, so their expect is `ok+note`.
  - The two `.g.p1` rows on `flow_basic` and `flow_weak` exit 3 with
    `Index 2 out of bounds for length 2`.
- **GenotypeGVCFs:** all 34 derived `flow.*` cases (`make-ggvcf-cases.sh`) exit 0.
- **Spelling:** `flow_gvcf_dont_use_soft_clips` (`--dont-use-soft-clipped-bases true` with
  flow GVCF) exits 3 in GATK. rgatk keeps refusing it with exit 2.
- **Fixture notes:**
  - The inactive fixtures have no active region in any of their rows.
  - A Q200 base cannot be written in SAM text. `fg_delqual`'s BAM is built by
    `scripts/oracle/sam-raw-qual-bam.py`.
  - GATK also stops ("Base quality score -56 is invalid", in every mode) when a region
    hard-clips a read holding such a base. So the Q200 reads lie inside both padded inactive
    regions they meet.
  - T11's 0/0 needs FRD: 6 alt reads at MQ 5, at a site deepened by 25 reference reads. Weak
    flow alleles that survive allele filtering stay 0/1, with hom-ref PL 1-3.

## Real-data gates (Task 7): ALL GATES PASS

Run on the Mac with this branch's release build, against Task 1's GATK outputs (`SKIP_GATK=1`:
no GATK was run).

### HaplotypeCaller flow mode (`scripts/gate/hc-flow.sh`, default cases)

`SKIP_GATK=1 RGATK_HC_STATS=1 scripts/gate/hc-flow.sh`: 16 runs (8 cases at 1 and 10 threads),
every one `GATE PASS`, then `ALL GATES PASS`.

| Case | GATK record md5 (pinned) | Records | Blocks | SUSP | `XC=1` | `FILTERED_HAPS>0` | Tie cut-off regions |
|---|---|---|---|---|---|---|---|
| `ug10mb` | `e894f2d1ace52f2df999121e1afbf170` | 18,081 | - | 3,331 | 307 | 10,210 | 16 |
| `ug10mb.cram` | `e894f2d1ace52f2df999121e1afbf170` | 18,081 | - | 3,331 | 307 | 10,210 | 16 |
| `ploidy1-nofilter` | `074f820067407c111a1260b2e32c8bae` | 200 | - | 0 | 4 | 0 | 0 |
| `ug10mb.gvcf` | `d314c96ec9089f5a43e1e9f4efc03d24` | 199,645 | 175,668 | 8,791 | 465 | 14,927 | 16 |
| `ug10mb.gvcf.default` | `15feb3e9c45d03a1367dfd61ffa0dd4d` | 1,118,454 | 1,094,477 | 8,791 | 465 | 14,927 | 16 |
| `ug10mb.cram.gvcf` | `d314c96ec9089f5a43e1e9f4efc03d24` | 199,645 | 175,668 | 8,791 | 465 | 14,927 | 16 |
| `ug10mb.cram.gvcf.default` | `15feb3e9c45d03a1367dfd61ffa0dd4d` | 1,118,454 | 1,094,477 | 8,791 | 465 | 14,927 | 16 |
| `ploidy1-nofilter.gvcf` | `ddb33319f2926ea5cde15f4cddb628fc` | 2,651 | 1,405 | 0 | 42 | 0 | 0 |

- The counts are the same for GATK and for rgatk at 1 and 10 threads. The header and record
  lines are `cmp`-identical to GATK's at both thread counts, and the 10-thread run's are
  identical to the 1-thread run's. The `.g.vcf.gz`/`.vcf.gz` files of the two thread counts
  differ only in their `##GATKCommandLine` line (the run's own argv).
- **Pruner tie cut-offs.** Every ploidy-2 case reports the same 16 regions
  (`RGATK_HC_STATS flow pruner tie cut-off`) at both thread counts, in BAM and CRAM, VCF and
  GVCF (the same 16 lines in every log). Every record in them, blocks included, is identical to
  GATK's: **no record difference had to be accepted** (0 differing records, 0 of them outside a
  tie region).

### GenotypeGVCFs on the flow gVCFs (`scripts/gate/ggvcf.sh`)

`SKIP_GATK=1 scripts/gate/ggvcf.sh flow.ug10mb.gvcf flow.ug10mb.gvcf.default
flow.ug10mb.cram.gvcf flow.ug10mb.cram.gvcf.default flow.ploidy1-nofilter.gvcf`: 10 runs, every
one `GATE PASS`, `ALL GATES PASS`, with 10-thread records byte-identical to 1-thread ones.
- The four 10 Mb cases give 18,081 records each: 219 multi-allelic, 68 with `*`.
- `flow.ploidy1-nofilter.gvcf` gives 200 records.

The flow gVCFs rgatk writes equal GATK's record for record (above), so rgatk HaplotypeCaller
followed by rgatk GenotypeGVCFs gives GATK's genotyped VCF.

### Normal mode unchanged: ALL GATES PASS on all three gate sets

`myh.wg` was left out (hours on the Mac; its code paths are covered by the chromosome, X and MT
cases).
- `scripts/gate/hc-gate-all.sh myh.chr20 myh.xnonpar myh.xpar ug10mb ug.chr20`: 12 runs, every
  one `GATE PASS`. Records are byte-identical across thread counts:
  - 38,092 (myh.chr20; 1, 2, 3 and 10 threads);
  - 25,993 (myh.xnonpar, 10);
  - 2,784 (myh.xpar, 10);
  - 23,586 (ug10mb, 1 and 10);
  - 162,958 (ug.chr20; 1, 2, 3 and 10).
- `scripts/gate/hc-gvcf-gate-all.sh myh.chr20 myh.xnonpar myh.mt ug10mb ug10mb.default`: 10
  runs, every one `GATE PASS`. Records are byte-identical across thread counts:
  - 1,341,415 (myh.chr20; 1, 2 and 10 threads);
  - 9,463,757 (myh.xnonpar, 1 and 10);
  - 28 (myh.mt, 1 and 10);
  - 309,193 (ug10mb, 1 and 10);
  - 1,369,873 (ug10mb.default, 10).
- `SKIP_GATK=1 scripts/gate/ggvcf.sh myh.mt myh.xnonpar myh.chr20 ug10mb ug10mb.default`: 10
  runs, every one `GATE PASS`. The record counts are 12, 26,010, 38,092, 23,588 and 23,588, the
  same at 1 and 10 threads.

### Mutation check of the flow section sites (review ruling R13)

Three call sites in `crates/rgatk-hc/src/gvcf/region.rs` choose the flow reference model, but
the synthetic goldens do not catch it if they are switched to the normal model. In a scratch
worktree (never committed), each site was switched to normal mode, built, and run on the gate
cases at 10 threads. The records were then compared with GATK's:
- the deferred region's flanks: `NORMAL_SECTIONS`;
- the deferred region's whole-region fallback: `EngineMode::Normal`;
- the `containsCalls` whole-region fallback: `EngineMode::Normal`.

Normal mode changes both the reference-model flags and the
`--mapping-quality-threshold-for-genotyping`.

| Mutation | `ug10mb.gvcf`: lines only in GATK's / only in the mutant's | `ploidy1-nofilter.gvcf`: the same |
|---|---|---|
| all three sites | 16,749 / 64,875 (FAIL) | not run |
| deferred-region flanks | 330 / 992 (FAIL) | 60 / 43 (FAIL) |
| deferred-region fallback | 0 / 0 (**not discriminated**) | 18 / 22 (FAIL) |
| `containsCalls` fallback | 16,424 / 63,888 (FAIL) | 127 / 141 (FAIL) |

- `ug10mb.gvcf` never reaches the deferred-region fallback. A scratch probe counted 72 deferred
  regions (regions with a `*` event), and each of them has a called finished call, so the
  fallback is never computed. It counted 7,052 regions using the `containsCalls` fallback.
- `ploidy1-nofilter.gvcf`, a default gate case, reaches it: 38 deferred regions use the
  fallback, and 318 regions use the `containsCalls` fallback.
- So every site is discriminated by the default `hc-flow.sh` cases. The deferred fallback is
  discriminated only by the ploidy-1 case.

### Timings (idle Mac, 10 cores)

GATK's figures are from Task 1's `gatk.log`. rgatk's are from a separate idle-machine run of
`hc-flow.sh ug10mb.gvcf ug10mb.gvcf.default`, which passed again. Each cell gives the wall time
and the peak memory footprint (BSD `time -l`).

| Case | GATK | rgatk, 1 thread | rgatk, 10 threads |
|---|---|---|---|
| `ug10mb.gvcf` | 422.9 s, 1,663 MiB | 222.0 s, 216 MiB | 39.6 s, 385 MiB |
| `ug10mb.gvcf.default` | 395.3 s, 1,385 MiB | 236.5 s, 214 MiB | 41.5 s, 410 MiB |

- At 10 threads rgatk is 10.7x (`ug10mb.gvcf`) and 9.5x (`.default`) faster than GATK. Both are
  below GATK ÷ 5 (84.6 s and 79.1 s), so no profile was taken.
- At 1 thread it is 1.9x and 1.7x faster than GATK.
- Its peak footprint is 13-30% of GATK's.

## Ploidy 1 with allele filtering in GVCF mode (Task 8): GATE PASS

GATK stops at `--sample-ploidy 1` with allele filtering, in GVCF mode as in VCF mode, so there
is no truth. rgatk runs the filtering at ploidy 2 and everything else at ploidy 1, and writes its
`##rgatkNote=<ID=FlowModePloidy1,...>` line. `MODE=gvcf scripts/gate/hc-flow-ploidy1.sh`
checks this indirectly on ug10mb with the wgsextract-cli bands (`-GQB 10 -GQB 20 -GQB 30 -GQB
60`), on the Mac. Its outputs are in `data/hc/flow/ploidy1.gvcf/`.

- **Threads.** The ploidy-1 runs at 1, 2, 3, 8 and 10 threads all give 50,359 records, and the
  records and headers (without `##GATKCommandLine`) are cmp-identical across thread counts.
  Each header has exactly one note line, verbatim, and each log has its warning once. Times:
  269.7 s (1 thread), 132.1 s (2), 95.5 s (3), 55.3 s (8), 41.7 s (10). Peak footprint was at
  most 380 MiB. A workspace test run shared the machine during these runs.
- **The observer changes no output.** `rgatk-hc-regions -ERC GVCF -GQB … -O …
  --flow-filter-digest-out` runs on one thread, in 387 s at ploidy 1 and 394 s at ploidy 2. At
  ploidy 1 its records equal the 1-thread run's. At ploidy 2 they have `ug10mb.gvcf`'s pinned
  GATK record md5 (199,645 records).
- **Filter equivalence.** Both digests have 23,352 regions that reach allele filtering. All
  23,352 ploidy-1 regions (100.00%) have a ploidy-2 region with the same span and reads, as
  GVCF mode requires: only the downsampler draws random numbers. None of them differs in its
  kept haplotypes, suspicious locations or filtered count.
- **Haploid gVCF checks** (`flow_ploidy1_gvcf_real_data_checks`): 23,493 variant records and
  26,866 blocks are checked, with 0 failures. The INFO values of 23,421 variant records are
  compared with the ploidy-2 gVCF's. The ploidy-1 run reports no pruner tie cut-off regions.
- **GenotypeGVCFs** (`scripts/gate/ggvcf.sh flow.ploidy1.gvcf`, GATK and rgatk on rgatk's
  1-thread ploidy-1 gVCF): GATE PASS at 1 and 10 threads. Headers and records are identical
  (7,205 records, none multi-allelic, none with `*`). The note appears exactly once in GATK's
  output and in each of rgatk's. The 7,205 sites equal the record count of the ploidy-1 VCF-mode
  run (3c-1b).
- **Reported, not gated:**
  - 6,353 of the 6,353 ploidy-2 hom-alt sites (100.00%) are alt at ploidy 1.
  - In its 500 kb slice, 496 of the 1,246 variant records of GATK's `ploidy1-nofilter.gvcf`
    have no record with the same position and alleles in the ploidy-1 gVCF. The groups overlap
    (384 + 3 + 160 = 547, so 51 records are in two of them): 384 are hom-ref (GT `0`) and 3 are
    no-calls, candidate alleles that filtering removes; 160 are at a position where the
    ploidy-1 gVCF has a record with other alleles. Of the 642 alt-called
    `ploidy1-nofilter.gvcf` records, 23 are at a position with no ploidy-1 variant record.
- **The haploid no-call.** GATK's own ploidy-1 gVCF (`ploidy1-nofilter.gvcf`) has variant
  records with GT `.`: two PLs tie at 0, and GQ is 0. The checks accept that form, and only that
  form, as "one allele". The ploidy-1 gVCF with filtering has 19 of them.

## Linux gates: ug.chr20 BAM and CRAM, GVCF and GenotypeGVCFs (Task 9, part 1): GATE PASS at 1 thread

Date: 2026-12-12. Linux, Ryzen 9 9950X (32 threads), otherwise idle; rgatk on commit `14c6d1f`
(the flow GVCF source is unchanged since). GATK ran with `GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions
-XX:-UseLibmIntrinsic'` and `GATK_XMX=16g`. Aggregate numbers only.

- `scripts/oracle/jmath-math-check.sh` printed `JMATH MATH == STRICTMATH`.
- `ug.chr20.spot.gvcf` on that JVM has the Mac pin's md5 (`60868e58...`; 40,182 records; 62.24 s,
  1,457 MiB), so the JVM is truth. Both ug.chr20 md5s are now pinned in `scripts/gate/hc-flow.sh`.
- **Part 2 (main `91829d1`):** `THREADS=32 hc-flow.sh` and `FLOW_CHR20_THREADS=32 ggvcf.sh` on both
  ug.chr20 cases: `ALL GATES PASS`. In every case the 32-thread header and records are `cmp`-identical
  to the 1-thread output and to GATK's. 1 tree-bin region (emulated) and 168 (BAM) / 170 (CRAM) tie
  cut-off regions, as at 1 thread; 0 tree-bin errors.

### HaplotypeCaller GVCF (`scripts/gate/hc-flow.sh ug.chr20.gvcf ug.chr20.cram.gvcf`)

`SKIP_GATK=1 RGATK_HC_STATS=1`, 1 thread: `GATE PASS` on both, the header (3,400 lines) and the
records identical to GATK's. 0 record differences, 0 tree-bin errors.

| Case | GATK records | Blocks | SUSP | `XC=1` | `FILTERED_HAPS>0` | Tree-bin regions | Tie cut-off regions |
|---|---:|---:|---:|---:|---:|---:|---:|
| `ug.chr20.gvcf` (BAM) | 1,408,835 | 1,225,921 | 65,496 | 2,711 | 121,652 | 1 | 168 |
| `ug.chr20.cram.gvcf` | 1,408,782 | 1,225,894 | 65,476 | 2,711 | 121,624 | 1 | 170 |

The counts equal GATK's (the CRAM's GATK gVCF has 53 fewer records than the BAM's, as does rgatk's).
Stats note: the tie counts differ between BAM and CRAM (168 and 170) although the outputs are
identical to GATK's. Not investigated further; it is not a divergence. **No pruner
divergence was accepted anywhere: 0 differing records in every gate, Mac and Linux.**

### GenotypeGVCFs on the flow gVCFs (`scripts/gate/ggvcf.sh flow.ug.chr20.gvcf flow.ug.chr20.cram.gvcf`)

GATK GenotypeGVCFs on GATK's gVCFs gives 127,031 records (BAM) and 127,024 (CRAM); rgatk at 1
thread: `GATE PASS` on both.

### Timings and memory (idle Linux)

| Run | GATK | rgatk, 1 thread | rgatk, 32 threads |
|---|---:|---:|---|
| `ug.chr20.gvcf` | 1,877.65 s, 3,011 MiB | 1,631.43 s (1.15x), 326 MiB | 120.52 s (15.6x), 2,469 MiB |
| `ug.chr20.cram.gvcf` | 2,043.65 s, 3,855 MiB | 1,684.18 s (1.21x), 386 MiB | 133.91 s (15.3x), 2,592 MiB |
| GenotypeGVCFs, BAM gVCF | 9.24 s, 1,393 MiB | 2.24 s (4.1x), about 10 MiB | 0.54 s (17.1x), 326 MiB |
| GenotypeGVCFs, CRAM gVCF | 9.39 s, 1,332 MiB | 2.21 s (4.2x), about 10 MiB | 0.49 s (19.2x), 345 MiB |

Max RSS. The 10 MiB for GenotypeGVCFs was checked twice on Linux: GNU `time` on rgatk directly,
and `/proc` `VmHWM`.

## Design gate table: plan 3c-2

| Design gate | Result |
|---|---|
| 3c-2: ug10mb `-ERC GVCF`, wgsextract bands and default bands (Mac) | `GATE PASS` at 1 and 10 threads for `ug10mb.gvcf`, `ug10mb.gvcf.default` and the CRAM pair; 199,645 and 1,118,454 records; then `ALL GATES PASS` |
| ug10mb ploidy 1, `--flow-filter-alleles false` GVCF (Mac) | `GATE PASS ploidy1-nofilter.gvcf` at 1 and 10 threads; 2,651 records |
| ug10mb ploidy 1 with filtering, GVCF (no truth) | Task 8 indirect gate: PASS (50,359 records, identical at 1, 2, 3, 8, 10 threads) |
| GenotypeGVCFs on the flow gVCFs (Mac) | `ALL GATES PASS`, 10 runs; 18,081 records on the four 10 Mb cases, 200 on `flow.ploidy1-nofilter.gvcf` |
| ug.chr20 BAM GVCF, ploidy 2 (Linux) | `GATE PASS` at 1 thread; 1,408,835 records. `GATE PASS` at 32 threads, identical to 1 thread |
| ug.chr20 CRAM GVCF, ploidy 2 (Linux) | `GATE PASS` at 1 thread; 1,408,782 records. `GATE PASS` at 32 threads, identical to 1 thread |
| GenotypeGVCFs on the ug.chr20 gVCFs (Linux) | `GATE PASS` at 1 thread; 127,031 and 127,024 records. `GATE PASS` at 32 threads, identical to 1 thread |
