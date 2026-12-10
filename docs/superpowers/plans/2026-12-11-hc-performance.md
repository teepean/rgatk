# HaplotypeCaller performance: helpers for heavy regions, a memory-bounded window, a BGZF writer pipeline — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk HaplotypeCaller` uses idle threads on heavy regions, bounds waiting results by memory, and moves BGZF encoding and compression off the ordered thread — without changing one output byte.

**Architecture:**
- A batch PairHMM entry point, `pairhmm::compute_likelihoods`, is shared with the Linux session's vectorised PairHMM. Task 1 lands it on `main` first.
- Worker threads take region jobs and help tasks from one queue. A region with much PairHMM work is cut into units of whole reads, with `help::run_chunks`; idle workers run units, and the owner never waits for a unit nobody has claimed.
- The reader stops handing out regions when the results waiting for the ordered stage exceed a byte budget, replacing the fixed 65,536-region count.
- BGZF output goes through a pipeline: one thread encodes records and cuts blocks exactly where noodles' writer cuts them, a small pool compresses them with noodles' own writer, and one thread writes the blocks in order and feeds the tabix indexer.

**Tech Stack:** Rust (std threads, `Mutex`/`Condvar`, `mpsc`), noodles 0.121 (bgzf 0.54, tabix, csi), the existing `rgatk-hc` pipeline (`par.rs`, `run.rs`, `vcf_out.rs`).

**Spec:** `docs/superpowers/specs/2026-12-11-hc-performance-design.md` (approved 2026-12-11). The Linux session's half is `docs/superpowers/specs/2026-12-11-simd-pairhmm-design.md` (PR #7), whose entry point is Task 1's.

## Global Constraints

- **No output byte changes.**
  - VCF and GVCF records and headers are byte-identical to today's at every `--RGATK_THREADS` value.
  - For a given header, the BGZF file and its `.tbi` are byte-identical to today's writer's (noodles `bgzf::io::Writer`, compression level 6, `zlib-rs`). The header's `##GATKCommandLine` carries the run's date, so byte comparisons across runs use `--add-output-vcf-command-line false`, or tests with a fixed header.
- **Existing tests.** Every existing test and golden passes. Test files may only gain a field in a config literal (`tuning: Tuning::default()`) or a call-site argument; no existing assertion or expected value changes. Existing function names keep their signatures as the "no helpers" form (`compute_read_likelihoods`, `call_region`, `call_region_gvcf`).
- **Dependencies.** No new dependency that is not pure Rust. No rayon: help tasks ride on `par.rs`'s worker threads.
- **Thread count.** `--RGATK_THREADS N` runs N workers, the reader and the calling thread (plan 5, Ruling 7). With BGZF output and N > 1 it adds the writer pipeline: one encoder thread, one writer thread, and `clamp(N / 4, 1, 4)` compressor threads. With N = 1 everything stays on the calling thread, with today's synchronous writer.
- **Numerics.** Only through `rgatk_java::jmath`/`jformat`. No FMA, no reassociation. `pairhmm.rs` changes only in Task 1; after that the file belongs to the Linux session.
- **Licence.** GPL-3.0-or-later. A Rust file that ports GATK code keeps or gets the GATK header (`// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.`). New files that port nothing (`help.rs`, `bgzf_pipeline.rs`) need none. Never read OpenJDK or jgrapht source.
- **Private data.** Never commit anything from `~/Downloads` or `data/`. Committed docs hold aggregate numbers only; the CRAM's file name may appear.
- **Shell safety.**
  - No `rm` of any kind (`-f`, `-rf`, globs) on a path built from a variable unless it is guarded as `"${S:?}"/…` or `"${S:?}/${x:?}"`.
  - Prefer fresh `mktemp -d` directories and overwriting files with `>`, so nothing needs deleting.
  - Never retry a blocked command as written.
  - Never kill a process you did not start.
  - Do not commit `resuumi.sh` or the file named `claude --dangerously-skip-permissions --resume …`.
- **Every task ends with:**
  - `cargo test --workspace`;
  - `cargo clippy --workspace --all-targets -- -D warnings`;
  - `cargo fmt --check`;
  - a commit ending with these two lines:
    ```
    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
    Claude-Session: https://claude.ai/code/session_01Pv2N6GR8vWjrCyHy5qTc72
    ```
- **Work location.** All work happens on branch `hc-perf`, in the worktree `/Users/teemu/sorsa/gatkinvestigation-perf`. Its `data/`, `oracle/` and `reference/` are symlinks to the main tree. The Mac has 10 cores and 32 GB. The Linux machine (16 cores, 32 threads) is reached only through the controller's messages to the Linux session.

## Review Focus

1. **Every worker owns a split region at once.** No idle helper exists, and in VCF mode the reader is waiting at a downsampler draw. The run must finish, each owner running its own units, in about the time of the unsplit run. (Task 2 test `all_workers_own_split_regions`.)
2. **Ctrl-C, or an error in another region, while a region is split.** The run ends promptly with the right error, no thread is left running, and no `-O` or temporary file remains. (Task 2 `cancel_while_split_ends_the_run`; Task 4 `pipeline_failure_leaves_no_files`.)
3. **A panic in a unit run by a helper.** It is raised on the calling thread when the owner's region's turn comes, with its message. The helper thread keeps serving later regions. (Task 2 `a_helper_panic_is_raised_in_region_order`.)
4. **The output fails mid-run** (disk full, a closed pipe). The error is reported, not hung on or turned into a panic. The pipeline threads are joined and the temporary files removed. (Task 4 `a_failing_writer_reports_its_error`.)
5. **One region result larger than the whole byte budget** (a deferred or very long GVCF region). It is admitted, with no deadlock and output unchanged. (Task 3 `an_oversized_result_is_admitted`.)

---

### Task 1: The batch PairHMM entry point (lands on `main` on its own)

**Files:**
- Modify:
  - `crates/rgatk-hc/src/pairhmm.rs`;
  - `crates/rgatk-hc/src/read_likelihood_engine.rs`.
- Test: `crates/rgatk-hc/tests/pairhmm.rs`.

**Interfaces:**
- Produces:
  - `pairhmm::HmmRead`: the struct moves here unchanged (fields `bases`, `quals`, `ins_gop`, `del_gop`, `gcp`, all `Vec<u8>`; derives `Clone, Debug, PartialEq, Eq`). `read_likelihood_engine.rs` re-exports it (`pub use crate::pairhmm::HmmRead;`), so existing paths keep working.
  - `pub fn compute_likelihoods(scratch: &mut PairHmm, haplotypes: &[&[u8]], reads: &[HmmRead], out: &mut [f64]) -> Result<(), HcError>` in `pairhmm.rs`:
    - `out` is row-major, `out[r * H + h]` with `H = haplotypes.len()`.
    - It panics unless `out.len() == reads.len() * H`.
    - Pairs run in (read, haplotype) order through `compute_read_likelihood_given_haplotype_log10`, so the error returned is the first in that order.
    - The body is the scalar loop; the Linux session later replaces only the body.
  - `read_likelihood_engine::compute_read_likelihoods` calls `compute_likelihoods` once per region and copies `out` into its `AlleleLikelihoods`. Its signature and results are unchanged.

- [ ] **Step 1: Failing tests in `tests/pairhmm.rs`.** Cases are generated from a fixed seed: reads and haplotypes of lengths 1 to 300 with N bases, qualities 0 to 93, and GOP/GCP values as `modify_read_qualities` produces them.
  - `batch_equals_single_pairs`: every `out[r*H+h]` has the same bits as `compute_read_likelihood_given_haplotype_log10` for that pair.
  - `batch_is_independent_of_chunking_and_scratch`: for 50 generated regions, the whole call equals, bit for bit, the calls over every two-way split point and over three random chunkings of whole reads.
    - Run it once with a fresh `PairHmm` per call.
    - Run it once with one `PairHmm` reused after an unrelated call on longer sequences.
  - `batch_returns_the_first_error_in_read_haplotype_order`: two failing pairs, at read 3 and read 5.
    - The failing input: haplotype = read = `AAAAAAAAAA`, quals 40, `ins_gop` = `del_gop` = 0, gcp 40. GATK's "Log Probability cannot be greater than 0" check fails here (the sum before the log is 8.53e307).
    - The error equals the pairwise loop's (read 3).
    - A chunking whose boundary falls between reads 3 and 5 gives the same error from the chunk holding read 3.
  - `batch_panics_on_a_wrong_out_length`: `#[should_panic]`.
- [ ] **Step 2:** Run `cargo test -p rgatk-hc --test pairhmm`. Expected: FAIL, because `compute_likelihoods` is not defined.
- [ ] **Step 3: Implement.**
  - Move `HmmRead` into `pairhmm.rs` and add `compute_likelihoods` there.
  - Switch `compute_read_likelihoods` to build `haplotypes: Vec<&[u8]>` once and call it.
  - Every existing test, the `read_likelihoods` goldens included, must pass unchanged.
- [ ] **Step 4:** Commit `refactor(hc): batch PairHMM entry point compute_likelihoods`.

After the task review, the controller pushes this commit to `main` on its own, ahead of the rest of the branch, and sends the Linux session its hash. If `origin/main` has moved, rebase onto it first.

### Task 2: Idle workers help with heavy regions

**Files:**
- Create:
  - `crates/rgatk-hc/src/help.rs`;
  - `crates/rgatk-hc/tests/help.rs`.
- Modify:
  - `crates/rgatk-hc/src/{lib.rs,par.rs,run.rs,read_likelihood_engine.rs,call_region.rs,gvcf/region.rs}`;
  - `crates/rgatk/src/hc_cmd.rs`;
  - `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs`;
  - `crates/rgatk-hc/tests/common/vcfcases.rs` (the `tuning` field);
  - `crates/rgatk-hc/tests/threads.rs`.

**Interfaces:**
- Consumes: Task 1's `compute_likelihoods` and `HmmRead`.
- Produces:
  - `help::Helpers<'a>`:
    - a cheap `Copy` handle on the run's worker queue;
    - `Helpers::none()` is a `Helpers<'static>` that shares nothing;
    - `fn is_none(&self) -> bool`.
  - `help::run_chunks<T, F>(helpers: &Helpers<'_>, units: usize, f: F) -> Result<Vec<T>, HcError>`, with `T: Send + 'static`, `F: Fn(usize) -> Result<T, HcError> + Send + Sync + 'static`:
    - **Result.** It returns exactly what `(0..units).map(&f).collect()` returns for a pure `f`: every unit's value in unit order, or the first error in unit order. If the first failing unit (in unit order) panicked, the panic is resumed on the caller with its payload.
    - **Sharing.** With `Helpers::none()`, or fewer than two units, it runs the units on the caller. Otherwise it publishes the units to the queue and runs unclaimed units itself until none is left. It then waits only for units a helper has claimed, and withdraws the task.
    - **Panics and errors.** A panic in any unit is caught (`rgatk_common::panic::catch_quietly`) and kept as that unit's outcome.
  - `read_likelihood_engine::LikelihoodSplit { pub min_work: u64, pub unit_work: u64 }`:
    - The work of a region is `Σ_r len(read_r) · Σ_h len(hap_h)`, in DP cells.
    - A region is split when its work is at least `min_work`. Its units are consecutive whole reads, each with work at least `unit_work` except the last.
    - `Default` is `{ min_work: 8_000_000, unit_work: 1_000_000 }`, about 10 ms and 1 ms of scalar PairHMM.
    - `min_work: 0, unit_work: 1` splits every region with two or more reads into one read per unit.
  - `read_likelihood_engine::compute_read_likelihoods_with(haplotypes: &[Haplotype], reads: &[Arc<HcRead>], helpers: &Helpers<'_>, split: LikelihoodSplit) -> Result<AlleleLikelihoods<usize>, HcError>`:
    - `modify_read_qualities` runs on the caller first; its errors come first, as today.
    - The matrix comes from `run_chunks` over the units. Each unit calls `compute_likelihoods` with its own `PairHmm` (fresh, or thread-local; the builder's choice).
    - Normalisation and filtering then run on the caller, as today.
    - `compute_read_likelihoods(h, r)` stays, as `_with(h, r, &Helpers::none(), LikelihoodSplit::default())`.
  - `call_region::RegionContext<'a> { pub helpers: Helpers<'a>, pub split: LikelihoodSplit }`, with `RegionContext::serial()` (no helpers, default split).
    - New entry points: `call_region_with(region, header, ploidy, options, ctx: &RegionContext<'_>)` and `gvcf::region::call_region_gvcf_with(…, ctx)`.
    - `genotype_trimmed_region` gains `ctx: &RegionContext<'_>`.
    - `call_region` and `call_region_gvcf` keep their signatures and pass `RegionContext::serial()`.
  - `par::run_ordered`'s `Work` becomes `Fn(&AssemblyRegion, &Helpers<'_>) -> Result<R, HcError> + Sync`.
    - Its workers take region jobs and help units from one queue. Help units come first.
    - A worker exits only when the queue is closed, no job is left, and no worker is still running a region, so a heavy region at the end of the run still gets helpers.
    - Stopping the run (`StopOnDrop`) closes the queue and wakes every waiting worker.
  - `run::Tuning { pub split: LikelihoodSplit }`, with `Default`, and a new field `HcRunConfig.tuning: Tuning`.
    - `hc_cmd.rs`, `rgatk-hc-regions.rs` and `tests/common/vcfcases.rs` set it to `Tuning::default()`.
    - `run.rs` builds `RegionContext { helpers, split: config.tuning.split }` for the default stages. The serial path uses `Helpers::none()`.
    - Custom test stages (`run_with_region_stage` and its kin) keep their `Fn(&AssemblyRegion)` type, wrapped to ignore the helpers.
  - Under `RGATK_HC_STATS=1`, both modes print one more stderr line at the end of a threaded run:

    `RGATK_HC_STATS helpers: <a> regions shared, <b> units, <c> run by helpers; reader waited <s>s at downsampler draws`

    The reader wait is `0.000s` in GVCF mode.

- [ ] **Step 1: Failing tests in `tests/help.rs`.**
  - `run_chunks_equals_sequential`, using a test pool with 0, 1 and 7 helper threads, built from `par::run_ordered` with one region whose work calls `run_chunks`, or from a small test hook `help::test_pool(n)`; the builder's choice:
    - 100 units returning `u * 3` give `0, 3, …, 297`;
    - units 7 and 40 returning errors give unit 7's error;
    - unit 9 panicking and unit 12 erroring give the resumed panic with unit 9's message;
    - unit 9 erroring and unit 12 panicking give unit 9's error.
  - `the_owner_finishes_with_no_helper`: a pool whose other workers are all busy for the test's length (blocked on a barrier the test releases at the end). `run_chunks` with 50 units of 1 ms returns all values before the barrier is released.
  - `idle_workers_run_units`: 4 workers, one region, 32 units of 20 ms recording `std::thread::current().id()`. At least 2 distinct thread ids ran units.
  - `all_workers_own_split_regions`: 2 workers and 2 regions, each region running 16 units of 10 ms, under a watchdog (a 60 s `recv_timeout`). Both results are complete.
  - `split_likelihoods_equal_unsplit`: 40 generated regions (2 to 300 reads, 1 to 24 haplotypes) through `compute_read_likelihoods_with` with `LikelihoodSplit { min_work: 0, unit_work: 1 }` and 0, 1 and 7 helpers. Each must equal `compute_read_likelihoods` in values (bits), evidence order and filtered evidence.
  - `a_helper_panic_is_raised_in_region_order`: through `run_ordered` with 4 workers, region 3's units panic and region 5 errors. The run resumes region 3's panic. A second run on the same thread pool size after it still completes. Use the `threads.rs` panic-message pattern.
  - `cancel_while_split_ends_the_run`: a region whose units each sleep 50 ms, 200 units; the cancel flag is set after 100 ms. The run returns `HcError::Interrupted` within 5 s, and every thread has joined.
- [ ] **Step 2: Failing test in `tests/threads.rs`.** `every_case_matches_its_golden_when_every_region_is_split` runs every VCF and GVCF golden case at 2, 3 and 8 threads with `tuning.split = LikelihoodSplit { min_work: 0, unit_work: 1 }`. The bytes equal the goldens.
- [ ] **Step 3: Implement.**
  - `help.rs` holds the queue (jobs, help tasks, closed flag, running-region count, one `Condvar`), `Helpers` and `run_chunks`.
  - `par.rs` replaces the job channel with that queue and keeps `enter_pool`/`leave_pool` as the bound on regions with the workers.
  - Then the wiring above. Every existing test passes unchanged.
- [ ] **Step 4:** Commit `perf(hc): idle workers help compute heavy regions' read likelihoods`.

### Task 3: The window bounded by the waiting results' memory

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{par.rs,run.rs,call_region.rs,gvcf/region.rs}`;
  - `crates/rgatk-hc/tests/threads.rs`.

**Interfaces:**
- Consumes: Task 2's `run_ordered` and `Tuning`.
- Produces:
  - `par::ResultBytes` trait: `fn result_bytes(&self) -> usize`. It is an estimate of the heap and inline bytes a waiting result holds, implemented for:
    - `call_region::RegionCalls`: `size_of::<Self>()` + `records.capacity() · size_of::<PendingRecord>()` + per record:
      - for `Finished`, `size_of::<FinishedCall>()` + its alleles' and genotype's heap bytes;
      - for `Deferred`, the likelihood matrix's `8 · alleles · reads` + `16 · reads`.
    - `gvcf::region::GvcfRegionOutput`: `items.capacity() · size_of::<GvcfPending>()` + the boxed parts, estimated the same way.
    - The exact formulas are the builder's; the tests below bound them.
  - `par::Window { pub result_bytes: usize, pub max_regions: u64 }`, with `Default` = `{ result_bytes: 512 << 20, max_regions: 1 << 22 }`. `run_ordered` takes `window: Window` and requires `R: ResultBytes`. `total_window` is removed; the module and function docs are updated.
  - `RunState.waiting_bytes`:
    - It grows by a result's `result_bytes()` when a worker or the reader produces it (before sending), and shrinks when the ordered stage takes it.
    - Before handing out region `index`, the reader waits while the run is not stopped and either:
      - `index − finished ≥ window.max_regions`; or
      - `waiting_bytes > window.result_bytes && index > finished`.
    - So the budget is a soft cap: a result is never refused, and the reader waits only while something is waiting to be taken.
  - `Tuning.window: Window`. `run.rs` passes it to both modes.

- [ ] **Step 1: Failing tests.**
  - `par.rs` unit tests:
    - `a_tiny_budget_keeps_the_order`: 300 regions with `Window { result_bytes: 1, max_regions: 1 << 22 }` give every result in order.
    - `an_oversized_result_is_admitted`: one result of 1 MiB with a budget of 1 KiB; the run completes under a watchdog.
    - `the_reader_waits_on_waiting_bytes`: an ordered stage held back by the test until 200 results of 1 KiB each are produced, with a budget of 16 KiB. While it is held, the reader's handed-out count never exceeds `finished + pool_window + 17`.
  - `result_bytes` bounds:
    - `RegionCalls::default().result_bytes() ≤ 128`;
    - a GVCF output of 300 sites is between `300 · size_of::<GvcfPending>()` and twice that.
  - `tests/threads.rs`: `every_case_matches_its_golden_with_a_one_byte_window` runs every VCF and GVCF golden case at 3 threads with `tuning.window.result_bytes = 1`. The bytes equal the goldens.
- [ ] **Step 2: Implement.** Every existing test passes unchanged.
- [ ] **Step 3:** Commit `perf(hc): bound the regions in flight by their results' memory`.

### Task 4: The BGZF writer pipeline

**Files:**
- Create:
  - `crates/rgatk-hc/src/bgzf_pipeline.rs`;
  - `crates/rgatk-hc/tests/bgzf_pipeline.rs`.
- Modify:
  - `crates/rgatk-hc/src/{lib.rs,vcf_out.rs,call_region.rs,gvcf/output.rs,run.rs}`;
  - `crates/rgatk-hc/tests/{output_files.rs,threads.rs}`.

**Interfaces:**
- Produces:
  - `bgzf_pipeline::BGZF_BLOCK_DATA: usize = 65_495`. This is noodles' `MAX_BUF_SIZE`: 65,536 − 18 − 8 − 15 uncompressed bytes per block.
  - `bgzf_pipeline::compress_block(data: &[u8]) -> io::Result<Vec<u8>>`: one BGZF frame for `data` (at most `BGZF_BLOCK_DATA` bytes). It is produced by `noodles::bgzf::io::Writer::new(Vec::new())` + `write_all` + `flush` + `into_inner`, so it is byte-identical to the frame the streaming writer emits for the same bytes.
  - `bgzf_pipeline::Pipeline<I, K>`, started with `Pipeline::start(out: W, compressors: NonZeroUsize, encode: E, chunks: C)`, where:
    - `W: Write + Send + 'static`;
    - `E: FnMut(I) -> Result<(Vec<u8>, Option<K>), HcError> + Send + 'static` runs on the encoder thread;
    - `C: FnMut(K, VirtualPosition, VirtualPosition) -> io::Result<()> + Send + 'static` runs on the writer thread, in item order, with each keyed item's start and end virtual positions.

    It has these methods:
    - `push(&mut self, item: I) -> Result<(), HcError>`: blocks while the bounded queue is full. It returns the pipeline's first error if one has happened.
    - `push_bytes(&mut self, bytes: Vec<u8>) -> Result<(), HcError>`: for the header.
    - `finish(self) -> Result<(W, C), HcError>`: writes the last block and the BGZF EOF block, and joins the threads.
    - `abort(self) -> Option<HcError>`: stops and joins the threads, returning the first error if any.

    `Drop` aborts.
  - **Exact positions.**
    - Blocks are cut every `BGZF_BLOCK_DATA` uncompressed bytes of the concatenated stream (header and records alike), and once at `finish`. The header is written without a flush, as today.
    - An item covering uncompressed bytes `[u0, u1)` gets `VP(u) = (C[u / B] << 16) | (u % B)`, where `C[k]` is the compressed offset of block k. That equals noodles' `virtual_position()` before and after `write_all`, including an item ending exactly on a block boundary (its end is the next block's start, offset 0) and an item longer than a block.
  - `VcfWriter`:
    - New constructor `VcfWriter::create_with_threads(path, header, create_index, writer_threads: usize)`. With 0 it keeps today's synchronous `Sink::Bgzf`; with `n ≥ 1` on BGZF output it uses a `Pipeline` with `n` compressors. Plain `.vcf` output always stays synchronous.
    - New method `write_owned(&mut self, vc: VariantContext)`. It runs today's checks (contig name, FILTER/INFO keys, indexable positions) on the caller, then pushes the record, for the encoder thread to encode with `encode_record`.
    - `write(&vc)` stays; in pipeline mode it clones the record.
    - `finish` finishes the pipeline, writes the `.tbi` from the indexer the writer thread fed, then moves the files into place as today.
    - New method `VcfWriter::abort(self) -> Option<HcError>`.
  - `RecordOutput::create`, `VcfCaller::create` and `GvcfCaller::create` gain `writer_threads: usize`. `RecordOutput::write` uses `write_owned`, and `RecordOutput`, `VcfCaller` and `GvcfCaller` gain `abort(self) -> Option<HcError>`.
  - `run.rs` passes `writer_threads = if threads == 1 { 0 } else { clamp(threads / 4, 1, 4) }`.
    - When the ordered stage or `run_ordered` ends with an error, run.rs returns the output's `abort()` error if there is one, else its own. A pipeline error concerns an earlier record, so the first error in region order still wins.
    - When a run ends in a panic, dropping the output joins the pipeline; the panic is raised.

- [ ] **Step 1: Failing tests in `tests/bgzf_pipeline.rs`.**
  - `the_block_size_is_noodles`: 3 × 65,495 + 10 bytes through noodles' `Writer` give frames whose ISIZE fields read 65,495, 65,495, 65,495 and 10.
  - `pipeline_bytes_and_positions_equal_noodles`: item streams with 1, 2 and 4 compressors. Each stream gives file bytes equal to noodles' streaming `Writer`, and every keyed item's (start, end) equals `virtual_position()` before and after its `write_all`. The streams:
    - 100,000 lines of 1 to 300 bytes;
    - lines summing exactly to 65,495, then more;
    - one line of 200,000 bytes between short ones;
    - a header only;
    - nothing at all.
  - `a_failing_writer_reports_its_error`: a `W` that errors after 100 KB. `push` or `finish` returns `HcError::Io`, no thread is left running (watchdog), and `Drop` after the error does not hang.
- [ ] **Step 2: Failing tests in `tests/threads.rs` and `tests/output_files.rs`.**
  - `bgzf_bytes_are_the_same_at_every_thread_count`: every VCF and GVCF golden case run to `.vcf.gz` / `.g.vcf.gz` at threads 1, 3 and 8, with `add_output_vcf_command_line: false`, gives byte-identical `.gz` and `.tbi` files.
  - `pipeline_failure_leaves_no_files`: through `run_with_region_stage` at 3 threads:
    - Region 2 returns a `Finished` record whose genotype names allele index 9 of a two-allele record, so `encode_record` fails on the encoder thread. Region 5 returns `Err(HcError::Internal("later"))`.
    - The run's error is the encode error (the same as at 1 thread), and the output directory is empty.
  - `a_non_regular_bgzf_output_is_written_directly` (unix only): `-O` is a symlink named `out.vcf.gz` pointing to `/dev/null` (a character device, so written directly as BGZF), at 3 threads. The run succeeds, and `out.vcf.gz.tbi` is written beside it. The existing `/dev/null` test covers plain text only, which stays synchronous.
- [ ] **Step 3: Implement.** Every existing test passes unchanged.
- [ ] **Step 4:** Commit `perf(hc): BGZF output encoded and compressed off the ordered thread`.

### Task 5: Real-data check, the targets, the results

**Files:**
- Create: `docs/superpowers/results/2026-12-hc-performance.md`.
- Modify: `README.md` (only the Benchmarks rows measured here).

**Interfaces:**
- Consumes: everything above, on the Mac and, through the controller, on the Linux machine.

- [ ] **Step 1: Mac gates.** These run with `scripts/gate/hc-gate-all.sh` and `scripts/gate/hc-gvcf-gate-all.sh` and their cases. Each prints `GATE PASS`, and the records are identical across thread counts.
  - VCF: `ug10mb` at 1 and 10 threads, `myh.chr20` at 1 and 10, `ug.chr20` at 10, `myh.wg` at 10.
  - GVCF: `myh.chr20` at 1 and 10, `myh.xnonpar` at 10, `myh.wg` at 10.
  - The two whole-genome runs report peak footprint against 974 MiB (VCF) and 2,535 MiB (GVCF). Each must be within 10%.
- [ ] **Step 2: Byte check.** `myh.chr20` in GVCF mode at 1 and 10 threads, run with `--add-output-vcf-command-line false`, gives `cmp`-identical `.g.vcf.gz` and `.tbi`.
- [ ] **Step 3: Linux targets.** The controller asks the Linux session to run, at 32 threads with `RGATK_HC_STATS=1`:
  - `ug.chr20` in VCF mode. The target is under 600 s, before any vectorised PairHMM.
  - `myh.xnonpar` in GVCF mode. The target is the ordered stage busy under 25%.

  Each run reports wall time, peak memory and its record md5. The controller sends the Mac GATK outputs' record md5s to compare against; the Linux machine has no GVCF oracle of its own. A missed target is reported to the user with its numbers and does not block the merge.
- [ ] **Step 4: Results doc and README.**
  - The doc covers: cases and PASS lines, the helper statistics line, wall times against the plan 5 and 6 results docs, memory, and the two targets met or missed.
  - Use aggregate numbers only, and mark timings from a shared machine as such.
  - Commit `docs(hc): performance results (helpers, window, writer pipeline)`.
