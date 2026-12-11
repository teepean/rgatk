# HaplotypeCaller `--flow-mode ADVANCED`, VCF (plan 3c-1a): oracle, CLI, front end, assembly — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Under `--flow-mode ADVANCED`, rgatk's assembly regions and assembled haplotypes equal GATK 4.6.2.0's (`--assembly-region-out`, `--debug-assembly-region-state`) on synthetic Ultima goldens and on ug10mb. The CLI resolves the mode's 15 values with GATK's precedence. Every Mac oracle artefact plan 3c-1 needs exists.

**Split.** Plan 3c-1 (the design's VCF part) is two plans, because one would run past 700 lines:
- **3c-1a, this plan:** it ends at the assembly gate, the last point before likelihoods where GATK writes something to compare with.
- **3c-1b** (`2026-12-11-hc-flow-mode-vcf-1b.md`): likelihoods through to the VCF, the real-data gates, ploidy 1, the Linux handoff, and legacy `kr`/`ti` reads.

Each plan is its own PR. Between them, `rgatk HaplotypeCaller --flow-mode ADVANCED` exits 2 ("not available in this build"), so `main` never writes a partial flow VCF. Only the developer tool `rgatk-hc-regions` runs flow mode in 3c-1a.

**Architecture:**
- **Mode.** `rgatk_hc::flow::FlowConfig` holds the effective values of the mode options. `flow::EngineMode::{Normal, Flow(FlowConfig)}` is threaded through the region stage.
  - Every existing public function keeps its signature as the normal-mode wrapper of a new `…_in(…, mode)` twin.
  - `HcRunConfig` gains `flow: Option<FlowConfig>`.
- **CLI.** `cli_compat::OptionsGiven` replaces `ListsGiven`. New option classes `Mode` and `HiddenMode`, and a `ModeSpec` table, let `reject_non_defaults` accept the ADVANCED values. `hc_cmd` then resolves `given ? user value : ADVANCED value`.
- **Front end:**
  - the MQ read filter becomes a parameter;
  - mbq reaches `is_active`;
  - flow `finalize_region` reverts every soft clip, sets `os`/`oe` (Int32 tags in `HcRead::data`, as GATK stores attributes) and clips tails at −1;
  - `clipping::ReadClipper { flow_tags }` slices `tp, kr, ti, kh, kf, kd, t0` at every hard clip, with GATK's two guards.
- **Assembly:**
  - the base gate is `qual >= mbq`;
  - with adaptive pruning, the prune factor is 0 (dangling ends included);
  - `graph::adaptive_pruner` uses the LLR math, built on the new `jmath::expm1`;
  - the collapse threshold and the engine-exists flag go on `RegionAssembly::flow`, ready for 3c-1b's uncollapse.

**Tech Stack:**
- Rust, using `rgatk-hc`, `rgatk-java` (`jmath`, `commons_math`, `priority_queue`, `hash_order`) and `rgatk` (`cli_compat`).
- noodles; samtools for fixture inputs.
- GATK 4.6.2.0 through `scripts/oracle/gatk`, and jshell against its jar for component fixtures.

**Spec:** `docs/superpowers/specs/2026-12-11-hc-flow-mode-design.md` (binding). GATK's behaviour, with citations, is in `docs/superpowers/research/2026-12-11-flow-mode/`:
- `flow-mode.md` (§0.n);
- `1-reads-frontend.md` (R1);
- `2-assembly.md` (R2);
- `3-likelihood-genotyping.md` (R3);
- `4-gvcf-flow.md` (R4).

Every implementer reads the recon sections named in their task. The recon's `R/` line numbers were taken at aa72fa3; the map below gives the current ones.

**Starts from** `main` at 90ec3f1. The reader-step-2 design (7fcc63c) is not implemented. If it merges first, mbq rides in its chunk job instead of `find_regions_in` (Task 4).

### Recon references at 90ec3f1 (checked for this plan)

| Recon (aa72fa3) | Now |
|---|---|
| `RC/cli_compat.rs:329-364` `reject_non_defaults`; `RC/hc_cmd.rs:214,313` `ListsGiven` | `crates/rgatk/src/cli_compat.rs:329-364`; `ListsGiven` at `cli_compat.rs:463`, used at `hc_cmd.rs:156,247` and `main.rs:149`. `parse_bool`, `java_double` and `check_tmp_dir` moved to `crates/rgatk/src/gatk_args.rs` |
| `RC/hc_options.rs` rows of R1 §1.1 | the same rows: `:178, 202, 237, 243, 267, 269, 273, 288, 290, 307, 347` |
| `R/filters.rs:14,74` MQ 20 | unchanged; also `regions.rs:425` and `reads.rs:173` |
| `R/regions.rs:45,445` mbq 10 | `regions.rs:45` (const), `:463` (`is_active` call in `run_shard`) |
| `R/finalize.rs:29,65-85` | `finalize.rs:29` (`MIN_TAIL_QUALITY`), `:63-87` |
| `R/clipping.rs:9-10,229-269,272-292` | unchanged |
| `R/region_assembly.rs:40,280-320` | `:40` (const), `:215-230` (`trim_region_reads`), `:315-329` (`filter_non_passing_reads`) |
| `R/assembler.rs:212-227,396,419-420,699-736` | `normal_mode` `:213-228`; prune `:396`; dangling `:419-420`; `assemble_reads` `:699-736` |
| `R/graph/chain_pruner.rs:62-79,85-117` | unchanged |
| `R/run.rs:63-93` `HcRunConfig` | `run.rs:61-92`; `find_regions` call `:308` |
| `R/reads.rs:785-789` aux copy | `reads.rs:841-844` |

## Global Constraints

These hold for 3c-1a and 3c-1b alike.
- **Truth** is GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, `-Duser.language=en -Duser.country=US`, `GATK_XMX` 16g).
  - One oracle JVM runs at a time, and oracle jobs are never killed.
  - Large ug.chr20 truth comes from the Linux session, only with `GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic'`. A Linux flow run without those flags is not truth.
- **On disk, git-ignored:**
  - `data/hc/flow/ug10mb/` (ploidy 2): 18,081 records, record md5 `e894f2d1ace52f2df999121e1afbf170`;
  - `data/hc/flow/ploidy1-nofilter/` (ploidy 1, `--flow-filter-alleles false`, `chr20:5000000-5500000`): 200 records, md5 `074f820067407c111a1260b2e32c8bae`.

  The record md5 is `gzip -dc | grep -v '^#' | md5`. Their `gatk.log` files have no `exit=` line.
- **Port header.** Every Rust file that ports GATK code starts with `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.`, listing every Java file it follows. htsjdk ports name htsjdk 4.2.0 (MIT). The licence is GPL-3.0-or-later.
- **Clean room.**
  - Never read OpenJDK or jgrapht source; `reference/openjdk17` stays closed. Java behaviour comes only from `rgatk-java`, the Java SE API docs, or black-box jshell runs.
  - `Math.expm1` is written from netlib fdlibm 5.3 `s_expm1.c`, with the Sun notice in the file and in `NOTICE`, as `jmath::log1p` was.
  - Java `HashMap`/`HashSet` order goes through `rgatk_java::hash_order::JavaHashOrder` only.
- **Numbers.**
  - Numeric code uses `rgatk_java::jmath` (Java `Math.max`/`min` semantics included) in GATK's operation order.
  - No `mul_add`, no vectorised or pairwise reductions in the flow score, matrix sums, FRD sums or LLR.
  - Tests compare doubles by raw bits, with NaN folded by `common::java_bits` (`crates/rgatk-hc/tests/common/mod.rs`).
- **The mode table.** These are the ADVANCED values, exact strings. Double options are written with a decimal point, so `cli_compat::same_value` compares them as doubles.

  | Option (alias) | Kind | Default | ADVANCED | Table, class |
  |---|---|---|---|---|
  | `adaptive-pruning` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `pruning-lod-threshold` | Value | `2.302585092994046` | `3.0` | `HC_OPTIONS`, `Mode` |
  | `enable-dynamic-read-disqualification-for-genotyping` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `dynamic-read-disqualification-threshold` | Value | `1.0` | `10.0` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `apply-frd` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `minimum-mapping-quality` | Value | `20` | `1` | `HC_OPTIONS`, `Mode` |
  | `mapping-quality-threshold-for-genotyping` | Value | `20` | `1` | `HC_OPTIONS`, `Mode` |
  | `min-base-quality-score` (`mbq`) | Value | `10` | `0` | `HC_OPTIONS`, `Mode` |
  | `flow-filter-alleles` | Flag | `false` | `true` | `HC_OPTIONS`, `Mode` |
  | `flow-filter-alleles-sor-threshold` | Value | `3.0` | `3.0` | `HC_OPTIONS`, `Mode` |
  | `flow-assembly-collapse-hmer-size` | Value | `0` | `-1` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `override-fragment-softclip-check` | Flag | `false` | `true` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `flow-likelihood-parallel-threads` | Value | `0` | `2` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `flow-likelihood-optimized-comp` | Flag | `false` | `true` | `HC_HIDDEN_OPTIONS`, `HiddenMode` |
  | `likelihood-calculation-engine` | Value | `PairHMM` | `FlowBased` | `HC_OPTIONS`, `Mode` |

  - `--flow-mode` takes `NONE` or `ADVANCED`, case-sensitive. `STANDARD` is a usage error, and so is any spelling other than those three values.
  - Under ADVANCED, a `Mode` option accepts its default or its ADVANCED value. A `HiddenMode` option accepts only its ADVANCED value.
  - Without ADVANCED, both kinds accept only the default.
  - `likelihood-calculation-engine PairHMM` under ADVANCED is a usage error (design call), and so is `-ERC GVCF` with ADVANCED (GVCF is plan 3c-2).
- **Normal mode is byte-identical.** Every existing test passes, with these edits and no others:
  - `flow: None` in the two `HcRunConfig` literals (`crates/rgatk-hc/tests/common/vcfcases.rs`, `crates/rgatk-hc/tests/output_files.rs`);
  - `hc_options.rs`'s `classes_follow_the_spec` moves `flow-mode` and `min-base-quality-score` to their new classes.

  The suites that must pass include `vcf_golden`, `gvcf_golden`, `threads`, `stages`, `region_golden`, `assembly_golden`, `help`, `finalize`, `clipping`, and `crates/rgatk` `hc_cli` with its spellings. The normal-mode Mac gates are re-run in Task 6.
- **Threads.** Records and rgatk's own `.vcf.gz`/`.tbi` bytes are identical at every `--RGATK_THREADS`. Golden tests run at 1, 2, 3 and 8 threads.
- **Errors.**
  - GATK's flow failures become `HcError::Flow(String)` values whose text contains GATK's message (paths normalised as the `.error` goldens are). They are never panics.
  - Errors are raised at GATK's trigger points. In a threaded run, the first error in genomic order wins.
  - Exit codes are usage 2, runtime 1, interrupted 130.
  - Reads without `tp` are never filtered out, and nothing falls back to PairHMM.
- **CI** runs on macOS, ubuntu and windows, and every test passes on all three. `.gitattributes` is `* -text`.
- **Private data.**
  - Nothing from `~/Downloads` or `data/` is committed.
  - Committed docs and tests hold aggregate numbers only: no coordinates, alleles or records from real data.
- **Shell safety.**
  - No `rm` of any kind on a path built from a variable unless guarded as `"${S:?}"/…`. Prefer `mktemp -d` and overwriting with `>`. Never retry a blocked command as written.
  - No `pgrep -f`/`sleep` wait loops. Long runs go in the background with a completion notification.
  - Never edit a `scripts/gate/` script while a background job runs it.
  - Do not commit `resuumi.sh` or the file named `claude --dangerously-skip-permissions --resume …`.
- **Every task ends with:**
  - `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo fmt --check`;
  - a commit whose message ends with:
    ```
    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
    Claude-Session: https://claude.ai/code/session_01Pv2N6GR8vWjrCyHy5qTc72
    ```
- **Machine.** 10 cores, 32 GB.

## Review Focus

1. **A mode option given at its default.** Users expect GATK's precedence: the given value wins over the mode's, in any spelling, alias or `--arguments_file`. For example `--flow-mode ADVANCED -mbq 10` gives mbq 10, tail clip 9 and assembly gate 10. Tested in Task 3 `flow_precedence_follows_gatk`, and end to end by the `flow_mbq10*` goldens in 3c-1b.
2. **Tags that must not be sliced.** These are left exactly as they are:
   - a `tp` whose length is not the read length (an input hard clip with a full-length tag);
   - every tag of a read whose RG has no `FO`, or whose RG is absent from the header;
   - a tag outside the seven.

   A `tp:B:C` that is sliced comes back signed (`B:c`). Task 5 `flow_clipping_matches_gatk`.
3. **The soft-clip revert reaching position ≤ 0.** The leading overhang is hard-clipped, and the flow tags with it. `os`/`oe` are the pre-revert aligned start and end, and an empty read keeps the original's tags. Task 5 fixtures `near_start`, `empty_after_clip`.
4. **Adaptive-pruner edges:**
   - error rate 0 gives qual 93 through `round(+Inf)`;
   - `Double.compare` on `-score` orders `-0.0` before `0.0`;
   - a chain with any reference edge is never removed;
   - a vertex seeds only with more than 2 entries;
   - the 100-variant cut-off, with tied chains counted, not guessed.

   Task 6 `adaptive_pruner_matches_gatk`.
5. **Flow mode on input that is not flow, or is malformed.** An RG `PL:ULTIMA` without `FO` fails at the first assembled region, with GATK's text; inactive regions before it do not fail. A non-integer `mc` fails at the same point. Task 6 `flow_assembly_errors_match_gatk`. The likelihood-stage errors are 3c-1b's.

---

### Task 1: Synthetic flow fixtures, Mac oracle goldens, gate scripts

**Files:**
- Create:
  - `scripts/oracle/make-hc-flow-fixtures.py`, writing `tests/fixtures/hc/flow/*.sam` and `tests/fixtures/hc/flow/ref_flow.fa` (+ `.fai`, `.dict` via samtools);
  - `tests/fixtures/hc/flow_cases.tsv`;
  - `scripts/oracle/make-hc-flow-cases.sh`;
  - `tests/golden/hc/flow/<case>.{exit,vcf,error,igv,state}`;
  - `tests/golden/hc/inputs/<fixture>.{bam,bam.bai,cram,cram.crai}`;
  - `crates/rgatk-hc/tests/common/flowcases.rs`, `crates/rgatk-hc/tests/flow_golden.rs`;
  - `scripts/gate/hc-flow.sh`.
- Modify:
  - `scripts/oracle/gatk`: `GATK_JAVA_OPTS`, word-split, placed before `-jar`; unset changes nothing;
  - `scripts/gate/hc-regions.sh` and `scripts/gate/hc-assembly.sh`: `GATK_EXTRA`/`RGATK_EXTRA`, `GATK_ONLY` and `STATE_ONLY`.

**Interfaces:**
- Produces:
  - **The generator** is deterministic: fixed seeds, run with `python3 -I`. All reads are single-end and 150 bases, with `tp:B:c` (per-base int8, mostly 0, ±1 at hmer ends), `t0:Z` (FASTQ characters `!`–`I`) and qualities that drop at the `tp != 0` bases. The RG is `@RG ID:rg1 SM:s1 PL:ULTIMA FO:<TGCA×110>`, with `mc` only where noted.

    | Fixture | Content |
    |---|---|
    | `ref_flow.fa` | `flowA` 3000 and `flowB` 1200 bases, random, no 10-mer twice, except a 24-base poly-A at flowA:1500 and a 12-base poly-C at flowA:2400 |
    | `flow_basic` | ~30× over both contigs, both strands, no `mc`. Het SNPs at flowA:300 and 900, a 1-base deletion in the poly-C, a het 3-base insertion at 1100. Reads with 20-base soft clips, and reads at flowA:1-40 whose soft clip reaches before position 1 |
    | `flow_mc20` | `flow_basic` with `mc:20` |
    | `flow_collapse` | `mc:20`. Reads over the poly-A with a 1-base deletion in it, and a het SNP 30 bases away |
    | `flow_lowmq` | `flow_basic` with MQ 0, 1, 5 and 19 on a quarter of the reads, and qualities 0–5 on the last 5 bases of others |
    | `flow_weak` | A strong het SNP at flowA:700, and an alt 2 bases away carried by 2 forward-strand reads |
    | `flow_hardclip` | Reads across region edges. Reads with input `H` whose `tp`/`t0` keep the pre-clip length. One `tp:B:C` read crossing the only active region's padded edge |
    | `err_<x>` | `flow_basic`, one change each: `no_tp_first` (the first read of the first active region lacks `tp`), `no_tp_later`, `pl_illumina`, `no_fo`, `fo_short` (`FO:TGC`), `tp_unsigned` (a `B:C` read that no clip touches), `t0_type` (`t0:i:5`), `rg_missing` (a read with `RG:Z:rg9`), `mc_text` (`mc:x`) |

  - **`flow_cases.tsv`** has `vcf_cases.tsv`'s seven columns. `args` holds everything after `--sample-ploidy`, `--flow-mode ADVANCED` included. `expect` is one of:
    - `ok`;
    - `fail:<GATK text>`;
    - `gatk-crash:<GATK text>`: GATK fails, and rgatk is expected to run (the ploidy-1 rule).

    The rows:
    - one `ok` row per non-error fixture at ploidy 2, plus `flow_basic.cram` (input `cram`) and `flow_basic.L` (`-L flowA:800-1200`);
    - `flow_basic.p3`;
    - the overrides, each on `flow_basic` (`flow_lowmq` for the two MQ rows):
      - `flow_mbq10` (`-mbq 10`) and `flow_mbq10_long` (`--min-base-quality-score 10`);
      - `flow_nofrd` (`--apply-frd false`), `flow_nofilter` (`--flow-filter-alleles false`), `flow_noadaptive` (`--adaptive-pruning false`);
      - `flow_lod_default` (`--pruning-lod-threshold 2.302585092994046`), `flow_nodyn` (`--enable-dynamic-read-disqualification-for-genotyping false`);
      - `flow_mq20` (`--minimum-mapping-quality 20`), `flow_mqgeno20` (`--mapping-quality-threshold-for-genotyping 20`);
      - `flow_sor_default` (`--flow-filter-alleles-sor-threshold 3.0`);
      - `flow_hidden` (all five hidden options at their ADVANCED values);
    - ploidy 1: `flow_basic.p1nf` and `flow_weak.p1nf` (`--flow-filter-alleles false`), and `flow_basic.p1` (`gatk-crash:Index 2 out of bounds for length 2`);
    - each `err_<x>` with its `fail:` text from R1 §1.4. Adjust each to GATK's actual text.
  - **`make-hc-flow-cases.sh [case…]`** follows `make-hc-vcf-cases.sh`: the same inputs build, `rm -f "${OUT:?}/${c:?}".*`, and logs in `data/golden-logs/hc-flow/`. Per case it runs:
    ```
    scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/<ref> -I <input> -O "$tmp/out.vcf" \
      --sample-ploidy <p> <args> --assembly-region-out "$tmp/out.igv" \
      --debug-assembly-region-state "$tmp/out.state"
    ```
    It writes:
    - `.exit`;
    - `.vcf` without `##GATKCommandLine`, on exit 0;
    - `.igv` and `.state` on exit 0;
    - `.error` as `make-hc-vcf-cases.sh` extracts it, otherwise.
  - **`flowcases.rs`:**
    - `FlowCase { name, fixture, reference, input, ploidy, expect, args: Vec<String> }`;
    - `flow_cases() -> Vec<FlowCase>`;
    - `flow_golden(name, ext) -> Vec<u8>`;
    - `flow_input(case) -> PathBuf`;
    - `intervals_of(args) -> Vec<String>`.

    Task 3 adds `flow_config_of`.

    It reuses `vcfcases::{records, first_difference}`.
  - **`scripts/gate/hc-flow.sh [CASE]…`** follows `hc-vcf.sh`. It runs from the repository root with repository-relative paths, so the `gatk.cmd` files on disk match.
    - GATK side: `HaplotypeCaller -R data/hc/regions/ref38/ref.fasta -I <in> -O data/hc/flow/<case>/gatk.vcf.gz --sample-ploidy <p> -L <L> --flow-mode ADVANCED [extra]`. The cases:

      | Case | `-I` | `-L` | p | extra | Pinned md5 |
      |---|---|---|---|---|---|
      | `ug10mb` (default) | `data/ug_chr20_10mb.sorted.bam` | `data/hc/regions/ug10mb/regions.bed` | 2 | – | `e894f2d1…` |
      | `ug10mb.cram` (default) | `data/hc/flow/ug10mb.cram/input.cram`, built if missing (`samtools view -C -T <ref> --output-fmt-option version=3.0`, then `samtools index`), refused unless all of its first 200 records carry `tp:B:c` | as above | 2 | – | – |
      | `ploidy1-nofilter` (default) | ug10mb BAM | `chr20:5000000-5500000` | 1 | `--flow-filter-alleles false` | `074f8200…` |
      | `ug.chr20.spot` | `data/ug_chr20.sorted.bam` | `chr20:30000000-31000000` | 2 | – | – |
      | `ug.chr20`, `ug.chr20.cram` | `data/ug_chr20.sorted.bam`, `data/ug_chr20.cram` | `chr20` | 2 | – | – |

    - **Reuse.** GATK's output is reused when `gatk.vcf.gz` exists, `gatk.cmd` matches, and either `gatk.log` ends `exit=0` or the record md5 equals the pinned one. `SKIP_GATK`, `GATK_ONLY` and `GATK_XMX` work as in `hc-vcf.sh`.
    - **Linux.** On a non-Darwin system it refuses to run GATK unless `GATK_JAVA_OPTS` contains `-XX:-UseLibmIntrinsic`.
    - rgatk side: `target/release/rgatk HaplotypeCaller` with the same arguments, at each of `THREADS` (default `1 10`), with `RGATK_HC_STATS=1`.
    - **Comparison.** The header without `##GATKCommandLine`, and the records with `cmp`. Every thread count is checked against the first.
    - **Output.** Aggregate lines only:
      - the GATK record md5;
      - counts of records, SUSP records, `XC=1` records and `FILTERED_HAPS>0` records;
      - the `RGATK_HC_STATS flow` lines;
      - timings and peak footprint;
      - `GATE PASS`/`GATE FAIL` per run, `NOT READY`, and `ALL GATES PASS`.
    - The script contains no `rm`, and every file is overwritten with `>`.
  - **`hc-regions.sh`:**
    - `GATK_EXTRA` is appended to GATK's arguments and `RGATK_EXTRA` to `rgatk-hc-regions`';
    - `GATK_ONLY=1` stops after GATK;
    - the DEBUG log filter keeps only non-`DEBUG` lines and `Processing assembly region at` lines, because FlowBasedRead logs every read at DEBUG.
  - **`hc-assembly.sh`:** the same `RGATK_EXTRA`. `STATE_ONLY=1` drops `-bamout` from GATK and compares only `.state`: in flow mode, the bamout holds post-filter haplotypes.

- [ ] **Step 1: Generator, fixtures and case table.** Run `python3 -I scripts/oracle/make-hc-flow-fixtures.py`. Expected: the SAMs, `ref_flow.fa`, `.fai` and `.dict` are written, and `samtools quickcheck` passes on each BAM built from them.
- [ ] **Step 2: Oracle runs, in the background, chained in one job.**
  1. `scripts/oracle/make-hc-flow-cases.sh`;
  2. `GATK_ONLY=1 GATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' scripts/gate/hc-regions.sh data/ug_chr20_10mb.sorted.bam data/hc/regions/ref38/ref.fasta 2 -L data/hc/regions/ug10mb/regions.bed data/hc/flow/ug10mb-regions`;
  3. the same with `STATE_ONLY=1 scripts/gate/hc-assembly.sh … data/hc/flow/ug10mb-assembly`;
  4. `GATK_ONLY=1 scripts/gate/hc-flow.sh ug10mb.cram ug.chr20.spot`.

  Wait for the completion notification. Expected:
  - every case row prints `<case> exit=<rc>` agreeing with its `expect`, and the script exits 0;
  - the three gate logs end `exit=0`;
  - `hc-flow.sh` prints both GATK md5s.
- [ ] **Step 3: `flow_goldens_answer_recon`** in `flow_golden.rs`, on GATK's files only. It asserts:
  - every exit-0 header has the `XC` line;
  - `ASSEMBLED_HAPS`, `FILTERED_HAPS` and `SUSP_NOISY_ADJACENT_TP_VARIANT` (`Number=0`) appear exactly when `flow-filter-alleles` is effective;
  - the `flow_mbq10` records equal `flow_mbq10_long`'s;
  - the `flow_hidden` and `flow_sor_default` records equal `flow_basic`'s;
  - `flow_basic.p1` exited 3 with its text;
  - each `err_<x>` `.error` contains its `fail:` text;
  - `flow_weak` has at least one SUSP record and one `FILTERED_HAPS>0`, and `flow_collapse` at least one `XC=1`.

  Where the oracle contradicts R1–R3, the assertion message says so, and the commit message lists it. Run `cargo test -p rgatk-hc --test flow_golden`. Expected: PASS.
- [ ] **Step 4: Commit** `test(hc): flow-mode synthetic fixtures, GATK goldens and gate scripts`.

### Task 2: `jmath::expm1`, `Precision.equals`, GATK quality and LLR math

**Files:**
- Modify:
  - `crates/rgatk-java/src/jmath.rs`, `crates/rgatk-java/src/commons_math/{mod.rs,gamma.rs}`;
  - `crates/rgatk-java/tests/jmath.rs`, `NOTICE`;
  - `scripts/oracle/java-fixtures-hc.jsh`;
  - `crates/rgatk-hc/src/gatk_math.rs`.
- Create:
  - `crates/rgatk-java/src/commons_math/precision.rs`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `quality` section);
  - `scripts/oracle/jmath-math-check.sh`;
  - `crates/rgatk-hc/tests/data/flow_quality.tsv`, `crates/rgatk-hc/tests/flow_quality.rs`.

**Interfaces:**
- Produces:
  - `rgatk_java::jmath::expm1(x: f64) -> f64`, from fdlibm `s_expm1.c`.
  - `rgatk_java::commons_math::precision::{equals(x: f64, y: f64) -> bool, equals_ulps(x: f64, y: f64, max_ulps: i32) -> bool, equals_eps(x: f64, y: f64, eps: f64) -> bool}`. `equals` is `Precision.equals(double,double)`, 1 ulp. `gamma.rs` uses these in place of its private copies.
  - In `rgatk_hc::gatk_math`:
    - `QUAL_TO_ERROR_PROB: [f64; 94]` and `QUAL_TO_LOG_PROB: [f64; 94]`, built once (`OnceLock`) as `QualityUtils`/`NaturalLogUtils` build them;
    - `log1mexp(a: f64) -> f64`;
    - `error_prob_to_qual(p: f64) -> Result<u8, HcError>` (`validateArg`, then `round` → `(int)` saturating → `bound_qual(q, 93)`);
    - `bound_qual(q: i32, max: u8) -> u8`;
    - `fast_bernoulli_entropy(z: f64) -> f64`;
    - `log_likelihood_ratio(ref_count: i32, alt_count: i32, error_probability: f64) -> Result<f64, HcError>` (Mutect2Engine.java:621-658, R2 §2.2.2).
  - `scripts/oracle/jmath-math-check.sh` runs `java-fixtures-hc.jsh` with `-R-Djmath.mathdigests=<mktemp dir>/m.tsv`, which writes only the Math digests, with every `GATK_JAVA_OPTS` word passed as `-R<word>`. It then compares against the committed `jmath_math_digests.tsv` with `cmp`, and prints `JMATH MATH == STRICTMATH` or `JMATH FAIL`.

- [ ] **Step 1: Fixtures.**
  - `java-fixtures-hc.jsh` gains:
    - `expm1` specials, with exact rows for `q * (-Math.log(10)/10)` at q = 1, 2, 3;
    - `expm1` digests over the `raw` and `[-1,1]` domains;
    - their `Math.expm1` twins in `jmath_math_digests.tsv`.
  - `hc-flow-fixtures.jsh` `quality` writes `flow_quality.tsv` (raw-bit hex):
    - both 94-entry tables;
    - `errorProbToQual` at 0, 1e-300, 0.001, 0.5, 1, and 2^-k for k = 1..60;
    - `logLikelihoodRatio(r, a, p)` for r, a in 0..40 and p in {0, 1e-4, 0.001, 0.01, 0.1, 0.5}.

  Use reflection where a method is not public. Run both jsh files (header commands as in `java-fixtures-hc.jsh`). Expected: the new rows are written, and existing fixture files are byte-identical.
- [ ] **Step 2: Failing tests.**
  - In `crates/rgatk-java/tests/jmath.rs`, `call1` and `input` learn `expm1`; `specials_match_java`, `digests_match_java` and `math_digests_equal_strictmath` then cover it unchanged.
  - In `flow_quality.rs`:
    - `quality_tables_match_gatk` (bit for bit);
    - `error_prob_to_qual_matches_gatk` (0 gives 93; 0.001 gives 30; NaN is an `Err`);
    - `llr_matches_gatk`;
    - `log1mexp_takes_expm1_below_ln_half`.

  Run `cargo test -p rgatk-java --test jmath` and `cargo test -p rgatk-hc --test flow_quality`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.** Add the `s_expm1.c` Sun notice to the file header and to `NOTICE`'s fdlibm block. Run `scripts/oracle/jmath-math-check.sh`. Expected: `JMATH MATH == STRICTMATH`.
- [ ] **Step 4: Commit** `feat(java): Math.expm1 from fdlibm; Precision.equals; GATK quality tables and LLR`.

### Task 3: `--flow-mode` on the command line, with GATK's precedence

**Files:**
- Create: `crates/rgatk-hc/src/flow/mod.rs`.
- Modify:
  - `crates/rgatk-hc/src/{lib.rs,run.rs}`: `HcRunConfig.flow`;
  - `crates/rgatk/src/{cli_compat.rs,hc_options.rs,hc_cmd.rs,main.rs}`;
  - the two `HcRunConfig` test literals;
  - `crates/rgatk-hc/tests/common/flowcases.rs`: `flow_config_of(args: &[String]) -> FlowConfig`, which applies a row's mode arguments to `FlowConfig::ADVANCED` as `config()` does;
  - `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs`: `flow: None` for now.

**Interfaces:**
- Produces:
  - **`rgatk_hc::flow::FlowConfig`** (`Copy`, `PartialEq`, `Debug`): `min_mapping_quality: u8`, `genotyping_mapping_quality: u8`, `min_base_quality: u8`, `adaptive_pruning: bool`, `pruning_lod_threshold: f64`, `dynamic_disqualification: bool`, `apply_frd: bool`, `filter_alleles: bool`.
    - `FlowConfig::ADVANCED` sets the table's values.
    - Constants for the fixed values: `flow::DYNAMIC_DISQUALIFICATION_THRESHOLD = 10.0`, `flow::FILTER_ALLELES_SOR_THRESHOLD = 3.0`, `flow::FILTER_ALLELES_QUAL_THRESHOLD = 30.0`, `flow::COLLAPSE_HMER_SIZE_FROM_RG = -1`.
  - **`flow::EngineMode`** is `Normal` or `Flow(FlowConfig)`, with:
    - `read_filter_min_mq() -> u8` (20 or the config's);
    - `genotyping_min_mq() -> u8`;
    - `min_base_quality() -> u8` (10 or the config's);
    - `min_tail_quality() -> u8`, as `(mbq as i8).wrapping_sub(1) as u8`;
    - `flow() -> Option<&FlowConfig>`.
  - `HcRunConfig { …, flow: Option<FlowConfig> }`.
  - **In `cli_compat`:**
    - `OptionClass::{Mode, HiddenMode}`;
    - `ModeSpec { option: &'static str, value: &'static str, sets: &'static [(&'static str, &'static str)] }`;
    - `OptionsGiven` (replaces `ListsGiven`): `contains(long) -> bool` and `names() -> &[&'static str]`, covering options of every kind given in any spelling, alias or arguments file, `null` included;
    - `GatkArgs.options_given`;
    - `reject_non_defaults(pairs, table, invocation, tool, modes: &[ModeSpec])`.
  - **What `reject_non_defaults` does.** A mode is active when the pairs hold `--<option> <value>` exactly.
    - `Mode`: accepted at the default, or at the active mode's value, and kept.
    - `HiddenMode`: accepted at the active mode's value only, or at the default only when no mode is active, then dropped.
    - Messages: today's text when no mode is active; under one, `rgatk {tool} supports only the default --{long} ({d}) or its --flow-mode ADVANCED value ({v}) (got {x})`.
  - **In `hc_options`:**
    - `HC_MODES: &[ModeSpec]` (`flow-mode` `ADVANCED` with the table's 15 pairs);
    - `HC_HIDDEN_OPTIONS: &[OptionSpec]` (the five);
    - `hc_table() -> &'static [OptionSpec]` (`LazyLock`, `HC_OPTIONS` then `HC_HIDDEN_OPTIONS`), which `tool_rules` uses;
    - `flow-mode` becomes `Implemented`, and the ten visible mode options `Mode`.
  - **`hc_cmd`.** `--flow-mode` is a clap value parsed by `parse_flow_mode`: `NONE` gives `false`, `ADVANCED` gives `true`, `STANDARD` is "supports only --flow-mode NONE or ADVANCED", and anything else is "expected NONE, STANDARD or ADVANCED".
    - Each visible mode option is an `Option<…>` clap argument.
    - `config()` builds `FlowConfig::ADVANCED`, then sets every option `options_given.contains(long)`.
    - Under flow it refuses `-ERC GVCF` and `--likelihood-calculation-engine PairHMM` with usage errors.
    - **For 3c-1a only:** `main` exits 2 on `config.flow.is_some()` with `--flow-mode ADVANCED is not available in this build`.
  - **`main.rs`.** The parsing steps move into `parse_call(call) -> Result<Parsed, ExitCode>`, which `main` and the tests share. Its test helper is `hc_config_for(args: &[&str]) -> Result<HcRunConfig, String>`.

- [ ] **Step 1: Failing tests.** In `main.rs` tests, `flow_precedence_follows_gatk`:
  - `--flow-mode ADVANCED` gives `Some(ADVANCED)`;
  - each of these sets only its field: `-mbq 10`, `--min-base-quality-score 10`, the same inside `--arguments_file`, `--minimum-mapping-quality 20`, `--mapping-quality-threshold-for-genotyping 20`, `--apply-frd false`, `--flow-filter-alleles false`, `--adaptive-pruning false`, `--pruning-lod-threshold 2.302585092994046`, `--enable-dynamic-read-disqualification-for-genotyping false`;
  - the five hidden options at their ADVANCED values give `ADVANCED`;
  - `--flow-mode NONE` gives `None`.

  `flow_refusals` checks each of these is an `Err` naming the option:
  - `--flow-likelihood-parallel-threads 4` with flow;
  - `--flow-assembly-collapse-hmer-size 0` with flow;
  - `--override-fragment-softclip-check true` without flow;
  - `-mbq 0` without flow;
  - `--flow-mode advanced` and `STANDARD`;
  - `PairHMM` with flow, and `FlowBased` without;
  - `-ERC GVCF` with flow.

  `hidden_defaults_without_flow` checks that `--flow-likelihood-optimized-comp false` alone is `Ok` with `flow: None`. In `crates/rgatk/tests/hc_cli.rs`, `flow_mode_not_yet_available` checks the binary exits 2 with that text. Run `cargo test -p rgatk`. Expected: the new tests FAIL; `hc_cli` spellings PASS.
- [ ] **Step 2: Implement until all pass,** `hc_cli` and `cli_compat` unchanged.
- [ ] **Step 3: Commit** `feat(hc): --flow-mode ADVANCED on the command line with GATK's precedence`.

### Task 4: Front end: MQ filter, mbq in activity, read-group fields; the region gate

**Files:**
- Create: `crates/rgatk-hc/src/flow/read_group.rs`, `crates/rgatk-hc/tests/flow_regions.rs`.
- Modify:
  - `crates/rgatk-hc/src/{filters.rs,regions.rs,reads.rs,run.rs,error.rs,lib.rs}`;
  - `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs` (`--flow-mode ADVANCED`; other values are an error).

**Interfaces:**
- Consumes: Task 3's `EngineMode`.
- Produces:
  - `filters::failing_hc_filter_in(read, header, min_mq: u8) -> Option<HcReadFilter>`; `failing_hc_filter` and `passes_hc_filters` keep 20.
  - `regions::find_regions_in(source, reference, intervals, sample_ploidy, mode: &EngineMode, rng, sink) -> Result<RegionRunStats, HcError>`. It passes `mode.read_filter_min_mq()` to the filter and `mode.min_base_quality()` to `is_active`. `find_regions` is the `Normal` wrapper. The `flowBasedModel` skip term is not added: with deletion quality 30 and mbq at most 10 it changes nothing (R1 §1.5).
  - `run.rs` calls `find_regions_in` with the config's mode.
  - **`flow::read_group`:**
    - `NgsPlatform`, in `NGSPlatform`'s enum order, and `from_read_group_pl(pl: Option<&str>) -> NgsPlatform` (upper-cased, substring match, R1 §1.4);
    - `ReadGroupInfo { is_flow_platform: bool, flow_order: Option<String>, max_class: i32 }`;
    - `read_group_info(header, rg: Option<&[u8]>) -> Result<ReadGroupInfo, HcError>` (FlowBasedReadUtils.java:54-95). Its errors carry GATK's texts: ULTIMA without `FO` ("Malformed Ultima read group identified, aborting: …"), a non-integer `mc` (`For input string: "…"`), and an RG not in the header (the `err_rg_missing` golden's text);
    - `collapse_hmer_size(header) -> Result<i32, HcError>` (max over header RGs, starting from 0);
    - `FlowOrderReadGroups::from_header(header)` and `.has_flow_order(read: &HcRead) -> bool` (the read's `RG` names a header RG with `FO`).
  - `HcError::Flow(String)`.

- [ ] **Step 1: Failing tests.**
  - `read_group_parsing`: `ultima-v2` is ULTIMA; anything containing `454` is LS454; no `PL` is UNKNOWN; `mc` absent gives 12; `mc:20`; and the three errors.
  - `flow_regions_match_gatk_goldens`: for every exit-0 row, the `--assembly-region-out` that `find_regions_in` gives, with the row's `flow_config_of`, equals `<case>.igv`.
  - The normal-mode `region_golden` is unchanged.

  Run `cargo test -p rgatk-hc --test flow_regions`. Expected: FAIL.
- [ ] **Step 2: Implement until they pass.**
- [ ] **Step 3: Region gate.** Run in the background:
  ```
  SKIP_GATK=1 GATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' \
    RGATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' scripts/gate/hc-regions.sh \
    data/ug_chr20_10mb.sorted.bam data/hc/regions/ref38/ref.fasta 2 \
    -L data/hc/regions/ug10mb/regions.bed data/hc/flow/ug10mb-regions
  ```
  Expected: `GATE PASS`, the `.igv` and region rows identical. Any difference is debugged to its cause; none is accepted.
- [ ] **Step 4: Commit** `feat(hc): flow-mode front end (MQ filter, mbq in activity, read-group fields)`.

### Task 5: Flow `finalizeRegion`: revert, `os`/`oe`, tail −1, flow-tag hard clipping

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{clipping.rs,finalize.rs,region_assembly.rs}`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `clipping` section).
- Create: `crates/rgatk-hc/tests/data/flow_{clipping,finalize}.tsv`, `crates/rgatk-hc/tests/flow_clipping.rs`.

**Interfaces:**
- Consumes: Task 4's `FlowOrderReadGroups`; Task 3's `EngineMode`.
- Produces:
  - **`clipping::ReadClipper`:**
    - `ReadClipper { pub flow_tags: bool }` and `ReadClipper::NORMAL`;
    - methods `hard_clip_low_qual_ends`, `hard_clip_soft_clipped_bases`, `hard_clip_to_region`, `hard_clip_adaptor_sequence` and `revert_soft_clipped_bases`, with today's signatures. The free functions are `ReadClipper::NORMAL`'s.
  - **Tag slicing.** With `flow_tags`, every `apply_hard_clip_bases` slices `tp, kr, ti, kh, kf, kd, t0` as `hardClipAttributes` does (SAMRecordToGATKReadAdapter.java:764-811).
    - Only a `Z` string or a `B` array whose length equals the pre-clip base count is sliced.
    - Every `B` subtype is re-stored as the signed type of its width (`C`→`c`, `S`→`s`, `I`→`i`; `f` stays).
    - An `H` value is htsjdk's `byte[]`, so it is re-stored as `B:c`.
    - Other value types are left alone.
  - `finalize::ORIGINAL_SOFTCLIP_START_TAG` (`os`) and `ORIGINAL_SOFTCLIP_END_TAG` (`oe`).
  - **`finalize::finalize_region_in(region, header, mode: &EngineMode) -> Result<Vec<HcRead>, HcError>`.** Under `Flow`, per read:
    - `ReadClipper { flow_tags: has_flow_order(read) }`;
    - every read is reverted, and `os`/`oe` get the pre-revert `start`/`end` as `Int32`. An empty read returns the original with the tags (R2 §2.1);
    - tails are clipped at `mode.min_tail_quality()`;
    - then GATK's steps as today.

    `Normal` is today's `finalize_region` and sets no tags. GATK's tags there are never read.
  - `region_assembly::trim_region_reads_in(reads, padded_span, header, mode) -> Result<Vec<HcRead>, HcError>`.
  - `region_assembly::filter_non_passing_reads_in(reads, min_mq: u8) -> Vec<HcRead>`.

- [ ] **Step 1: Fixtures.** The `clipping` section of `hc-flow-fixtures.jsh` builds SAMRecords with a header whose `rg1` has `FO` and whose `rg2` has none, and dumps, after GATK's own call, `start`, CIGAR, bases, quals and every tag with its type letter.
  - `flow_clipping.tsv`: `ReadClipper` hard clips (left, right, to region, low-qual ends at −1 and 9, soft-clip revert, with the start ≤ 0 case `near_start`). The reads carry:
    - `tp:B:c`, `tp:B:C`, `t0:Z`;
    - `kr:B:s`, `ti:B:i`, `kh:B:f`;
    - an `H` value;
    - a `tp` one shorter than the read;
    - an `XX:B:c` outside the seven.

    There are rg1, rg2 and missing-RG variants, and an `empty_after_clip` read.
  - `flow_finalize.tsv`: `AssemblyBasedCallerUtils.finalizeRegion(region, false, false, (byte) -1, header, samples, true, false, true, true)` over 4 hand-built regions, which include reads with soft clips, a paired read, and reads before position 1.

  Run it. Expected: both files are written.
- [ ] **Step 2: Failing tests** in `flow_clipping.rs`: `flow_clipping_matches_gatk` and `flow_finalize_matches_gatk`, every field and tag equal, `os`/`oe` included. `finalize` and `clipping` (normal mode) are unchanged. Run `cargo test -p rgatk-hc --test flow_clipping`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Commit** `feat(hc): flow finalizeRegion: soft clips reverted with os/oe, flow tags hard-clipped`.

### Task 6: Flow assembly: base gate, prune factor 0, `AdaptiveChainPruner`, collapse threshold; the assembly gate

**Files:**
- Create:
  - `crates/rgatk-hc/src/graph/adaptive_pruner.rs`, `crates/rgatk-hc/src/flow/collapse.rs`;
  - `crates/rgatk-hc/tests/{flow_pruner.rs,flow_assembly_golden.rs}`;
  - `crates/rgatk-hc/tests/data/flow_pruner.tsv`;
  - `docs/superpowers/results/2026-12-hc-flow-vcf.md`.
- Modify:
  - `crates/rgatk-hc/src/{assembler.rs,region_assembly.rs,graph/mod.rs,call_region.rs}`;
  - `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs`;
  - `scripts/oracle/hc-flow-fixtures.jsh` (its `pruner` section).

**Interfaces:**
- Consumes: Tasks 2–5.
- Produces:
  - **`graph::adaptive_pruner`:**
    - `AdaptivePruning { initial_error_rate: f64 /*0.001*/, log_odds_threshold: f64, seeding_log_odds_threshold: f64 /*9.210340371976184*/, max_unpruned_variants: usize /*100*/ }`;
    - `prune_adaptive<G: PrunableGraph>(graph: &mut G, p: &AdaptivePruning) -> Result<PruneOutcome, HcError>`, following R2 §2.2.2;
    - `PruneOutcome { cut_off: bool, tied_at_cut_off: bool }`. `tied_at_cut_off` is set when the loop stopped at the variant cap while two chains, polled or queued, compare `Equal` under the queue comparator.

    It reuses `find_all_chains`, `JavaPriorityQueue`, `stream_max_by`, `double_compare` and `BASES_COMPARATOR`. Multiplicities are `multiplicity()`. The `seedable` keys iterate in vertex creation order (design: GATK's identity-hash order is a documented divergence).
  - **`assembler`:**
    - `ChainPrunerKind::{LowWeight(u32), Adaptive(AdaptivePruning)}`;
    - `ReadThreadingAssembler::flow_mode(cfg: &FlowConfig) -> Self`:
      - with adaptive pruning, `Adaptive { log_odds_threshold: cfg.pruning_lod_threshold, .. }` and prune factor 0 (dangling recovery included);
      - otherwise `LowWeight(2)` and 2;
      - the assembly base quality is `cfg.min_base_quality`.

    `normal_mode()` is unchanged.
  - **`flow::collapse`:**
    - `needs_collapsing(bases: &[u8], t: i32) -> bool` (LHCE:102-131);
    - `FlowAssembly { collapse_hmer_size: i32, collapsing: bool, pruner_tied_at_cut_off: bool }`.
  - **`region_assembly`:**
    - `assemble_region_in(region, header, mode) -> Result<Option<RegionAssembly>, HcError>` and `assemble_region_keeping_reads_in`;
    - `RegionAssembly { …, flow: Option<FlowAssembly> }`. Under `Flow`, `collapse_hmer_size(header)?` is computed at every assembled region, so the RG errors fire there; `collapsing` is `t > 0 && needs_collapsing(padded-span reference, t)`.
  - `call_region::call_region_in(region, header, ploidy, options, mode, ctx)`. Under `Flow` it returns `HcError::Internal("flow likelihoods: plan 3c-1b")` once assembly is done. Only tests and the developer tool reach it, since `main` refuses flow.
  - `rgatk-hc-regions`:
    - `--debug-assembly-region-state` and `--haplotypes-out` run `assemble_region_in`;
    - under `RGATK_HC_STATS=1` it prints `RGATK_HC_STATS flow pruner tie cut-off regions <n>`, and one `RGATK_HC_STATS flow pruner tie cut-off at <contig>:<start>-<end>` line per such region.

- [ ] **Step 1: Pruner fixtures.** The `pruner` section of `hc-flow-fixtures.jsh` builds `ReadThreadingGraph`s as `hc-rtg-fixtures.jsh` does (kmer 10 and 25, seeded reads with errors). It runs `new AdaptiveChainPruner<>(0.001, lod, 9.210340371976184, 100).pruneLowWeightChains(g)` at lod 3.0 and `2.302585092994046`, and dumps the surviving edges in the `rtg` dump format. The cases:
  - a clean graph (error rate 0);
  - graphs with ref-edge chains;
  - a graph with more than 100 variant forks and no ties;
  - a seeding edge case with exactly 2 entries.

  Expected: `flow_pruner.tsv` is written.
- [ ] **Step 2: Failing tests.**
  - `adaptive_pruner_matches_gatk`, and `queue_orders_negative_zero_first` (a source and a sink chain at score 0).
  - `flow_assembly_matches_gatk_goldens`: every exit-0 row's `--debug-assembly-region-state` from `assemble_region_in` equals `<case>.state`.
  - `flow_assembly_errors_match_gatk`: `err_no_fo` and `err_mc_text` fail with their texts at the first active region, after earlier inactive regions.
  - `assembly_golden` is unchanged.

  Run `cargo test -p rgatk-hc --test flow_pruner --test flow_assembly_golden`. Expected: FAIL.
- [ ] **Step 3: Implement until they pass.**
- [ ] **Step 4: Assembly gate**, in the background:
  ```
  SKIP_GATK=1 STATE_ONLY=1 GATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' \
    RGATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' RGATK_HC_STATS=1 \
    scripts/gate/hc-assembly.sh data/ug_chr20_10mb.sorted.bam data/hc/regions/ref38/ref.fasta 2 \
    -L data/hc/regions/ug10mb/regions.bed data/hc/flow/ug10mb-assembly
  ```
  Expected: `GATE PASS` (states identical). A differing region counts as the pruner divergence only if the stats line names it. Anything else blocks this step.
- [ ] **Step 5: Normal mode is still green.** Run in the background: `scripts/gate/hc-gate-all.sh ug10mb ug.chr20 myh.chr20` and `scripts/gate/hc-gvcf-gate-all.sh ug10mb myh.mt`. Expected: `ALL GATES PASS` for both.
- [ ] **Step 6: Results doc and commit.**
  - Start `docs/superpowers/results/2026-12-hc-flow-vcf.md` with:
    - the region and state gate PASS lines;
    - region and active counts;
    - pruner tie cut-off regions;
    - the oracle answers that contradicted the recon (aggregate only).
  - Commit `feat(hc): flow assembly: adaptive pruning, collapse threshold; ug10mb assembly gate`.
