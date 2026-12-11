# HaplotypeCaller flow mode (plan 3c-1a) results: front end and assembly

Date: 2026-12-11. rgatk at the commit that adds this file. GATK 4.6.2.0 (htsjdk 4.2.0, Java 17
on the Mac, GKL not loaded), `--flow-mode ADVANCED -AX QualByDepth`, `GATK_XMX=16g`. Real data:
the deep Ultima 10 Mb BAM (`data/ug_chr20_10mb.sorted.bam`, GRCh38, the 10 Mb bed), ploidy 2.
Aggregate numbers only.

## Verdict

- **Region gate (Task 4): PASS.** `scripts/gate/hc-regions.sh` under the mode:
  62,915 regions (23,979 active); `--assembly-region-out` and the region rows identical.
- **Assembly gate (Task 6): the assembly part is identical; the script's raw comparison
  fails on blocks assembly does not write.**
  - GATK's flow-mode `--debug-assembly-region-state` holds, besides each region's reads and
    assembled haplotypes, the block allele filtering writes after the likelihoods
    (`AlleleFiltering.filterAlleles`: "There were N haplotypes found after subsetting by
    alleles"). That is plan 3c-1b work, and `rgatk-hc-regions` does not write it.
  - `hc-assembly.sh` as run (`SKIP_GATK=1 STATE_ONLY=1`) prints `GATE FAIL`, with 23,352
    differing regions: exactly the regions that reach genotyping, each one block.
  - With those 23,352 blocks removed from GATK's state, it is **byte-identical** to rgatk's
    (2,586,578 lines). The removal is mechanical (the block header and its N lines); the same
    transform is `assembly_state` in `crates/rgatk-hc/tests/common/flowcases.rs`.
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
| Assembly (`rgatk-hc-regions`, 1 thread) | 131 s, 199 MiB | 319 s, 1,243 MiB (full HaplotypeCaller) |

GATK's times are for its whole run, so they bound its assembly work from above. Part of the
rgatk assembly run overlapped the workspace test suite (8 jobs).

## Oracle answers that contradicted the recon

- A read whose read group the header lacks fails at the downsampler's sample partitioner, in
  both modes, not at the likelihoods (R1 §1.4 predicted a `NullPointerException` there).
- Several error texts are GATK's exception messages rather than the recon's wording; the
  triggers are as R1 says. The flow-mode error goldens are 9 cases.
- On clean synthetic reads, the mode's overrides (`-mbq 10`, `--adaptive-pruning false`, the
  default lod, disqualification off, `mc:20`) leave GATK's output unchanged; a noisier fixture
  (`flow_noisy`) was needed for each to change it.
- GATK's flow-mode assembly-state file also carries allele filtering's blocks (above), which
  the plan's assembly gate did not allow for.
