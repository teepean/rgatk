# HaplotypeCaller reader step 2: pileups and activity on the workers — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** With `--RGATK_THREADS` above 1, HaplotypeCaller's per-position work (pileups and `is_active`) runs on the worker threads in chunks of positions. The output (records, header, BGZF and `.tbi` bytes) stays identical to main 90ec3f1 at every thread count, in VCF and GVCF mode, and the reader stops being the bound at high thread counts.

**Architecture:**
- **Reader** (one thread, as today). It decodes, filters, applies the IUPAC transform and downsamples, in BAM order. Each read is stored once as an `Arc<HcRead>`. The reader cuts the shard's interval positions into chunks and pushes each chunk to the workers as a *side job*. It consumes the chunk results in position order to drive the existing profile, cutter and region loader (the `Cutter`, shared with the one-thread path).
- **Pull points.** A `ReadFront` computes, from the reads alone, the iteration (and phase within it) at which today's sequential reader would submit each read to the downsampler, or collect a malformed read. That point decides three things:
  - when the cutter may run an iteration (the gate);
  - where read-stream errors are reported;
  - in VCF mode, which regions are emitted before a downsampler draw. That is the `(G, pos_G, N_G)` rule.
- **Workers.** They take side jobs (chunks) before help units and region jobs. A chunk is `pileup_elements_over_span` plus `is_active` per position, returning `(prob, soft_clips)` per position. `--RGATK_THREADS 1` keeps today's sequential `find_regions`, which is the oracle.

**Tech Stack:** Rust; rgatk-hc's `regions.rs`, `pileup.rs`, `activity.rs`, `profile.rs`, `downsample.rs`, `par.rs`, `help.rs` and `run.rs`; the `rgatk-hc-regions` developer binary; the gate scripts under `scripts/gate/`.

**Spec:** `docs/superpowers/specs/2026-12-11-hc-reader-chunks-design.md` (approved, binding). Its recon is `/private/tmp/claude-501/s/591292232259/scratchpad/reader-recon.md` ("recon §n"). The recon's line numbers are from 6b4393d, before #15 and #16. This plan cites the tree at 90ec3f1:
- `regions.rs`: `ReadPipeline` 202-272, `RegionLoader` 284-342, `run_shard` 393-527;
- `par.rs`: module documentation 1-82, `Jobs` 457, `run_ordered` 747-956;
- `help.rs`: `WorkQueue` 285-476;
- `pileup.rs`: `pileups_over_span` 338-363, `LocusIterator` 367-591;
- `activity.rs`: `is_active` 218-258.

Every implementer reads the design and the recon sections named in their task before coding.

## Global Constraints

- **Output identity.** Records, header and BGZF/`.tbi` bytes are identical to main 90ec3f1 at every thread count, in VCF and GVCF mode.
  - Which error is reported for bad input is unchanged too, including where it falls in region order (design anti-goal).
  - Any difference is debugged to its cause. None is accepted without the user.
- **One thread is the oracle.** `--RGATK_THREADS 1` runs today's sequential `find_regions` (LIBS, `ReadPipeline`, one pull at a time). It changes only where sharing code requires: `Arc` reads, the generic `LocusIterator`/`is_active`, the extracted `Cutter`, and the test-only trace hook. Every threaded behaviour is tested against it.
- **Existing tests stay unchanged and green in every task.** These are `vcf_golden`, `gvcf_golden`, `threads`, `stages`, `region_golden`, `assembly_golden`, `help`, `regions`, `activity`, `output_files`, `ggvcf_*`, and `crates/rgatk` `hc_cli` with its spellings. Tasks 4 and 5 only *add* test functions, some of them inside existing test files. They run the same goldens through the chunked reader at 1, 2, 3 and 8 workers.
- **No deadlock** (par.rs's module-doc rule, extended in Task 3).
  - The reader waits only for chunk results, for draws, or for room, never for anything that needs the reader.
  - A chunk job needs nothing from the reader once pushed.
  - When the gate stops the cutter, the reader never waits for chunk results: it reads on.
- **Memory.** The reader's run-ahead is bounded by chunks in flight, by positions and by cached reads (`Chunking`, Task 4). No bound depends on the input size.
  - The position and read bounds are soft only while the gate holds the cutter. The cached reads are then those the sequential reader holds at the same iteration.
- **Port header.** A new Rust file that follows GATK code starts with `// Ported from GATK 4.6.2.0 <File>.java … (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.` It lists every Java file it follows. The licence is GPL-3.0-or-later.
- **Never read OpenJDK or jgrapht source.** Nothing here needs Java library behaviour.
- **Tests on three OSes.** CI runs macOS, ubuntu and windows, and every test passes on all three.
  - No test depends on timing except through a watchdog (60 s, as `par.rs`'s tests do).
  - Doubles are compared by bits (`common::java_bits`).
- **Private data.**
  - `~/Downloads/MyHeritage_full_sequencing.cram` and everything under `data/` stay local.
  - Committed docs hold aggregate numbers only: counts, timings and md5s, with no coordinates, alleles or records from the user's data. The CRAM's file name may appear.
- **Shell safety.**
  - No `rm` of any kind on a path built from a variable unless guarded as `"${S:?}"/…`. Prefer `mktemp -d` and overwriting with `>`.
  - Remove git worktrees with `git worktree remove`.
  - Never retry a blocked command as written.
  - No `pgrep -f` or `sleep` wait loops. Long runs go in the background with a completion notification.
  - Never edit a script under `scripts/gate/` while a background job runs it.
  - Do not commit `resuumi.sh` or the file named `claude --dangerously-skip-permissions --resume …`.
- **Every task ends with:**
  - `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo fmt --check`;
  - a commit whose message ends with:
    ```
    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
    Claude-Session: https://claude.ai/code/session_01Pv2N6GR8vWjrCyHy5qTc72
    ```
- **Machines.**
  - The Mac has 10 cores and 32 GB.
  - The Linux 9950X (32 threads) belongs to the "Linux version port" session. Its runs are a handoff (Task 7), and GATK truth stays the Mac's.
- **Speed bar.**
  - Mac: no run slower than main 90ec3f1. The mean of two runs is at most 1.03× main's, with runs interleaved before/after.
  - Linux: the gain is reported, not gated.
  - If a Mac run regresses, tune `Chunking` first.

## Review Focus

1. **Coverage gaps before a deep start.** With no context positions between iteration q and a deep start G, today's reader draws for G at q, which can be far before G. The gate must hold the cutter at q−1 until G's draws are done. Expected: the same `(G, pos_G, N_G)` and generator states as one thread (Task 2 `read_front_predicts_sequential_submits`, Task 5 `draw_points_match_one_thread`; readergen case `gap_then_deep`).
2. **Reads whose context is not `[start, end]`.** Cases: a read wholly inside its adaptor (no pileup element anywhere), and a reverse read whose adaptor half-line cuts its start. They change the pull points and must still never appear in a pileup. Expected: identical regions and points (Tasks 2, 3 and 4; readergen `adaptor_only`, `reverse_adaptor`).
3. **Malformed reads LIBS never reaches.** A `1P2D…` read collected only after the last locus's context, and an unsorted read next to it. Today's reader reports no error for the first. Expected: the same outcome, error or none, and the same point in region order, at every worker count and chunk size (Task 4 `reader_errors_match_one_thread`; readergen `malformed_unreached`, `malformed`, `unsorted`).
4. **Deep starts under tiny bounds.** Thousands of reads at one start, with one-position chunks, one chunk in flight and a one-read bound. Expected: no deadlock (60 s watchdog), identical regions, and an in-flight maximum within the cap (Task 4 `bounds_hold_without_deadlock`, fixture `deep_qd`).
5. **Shard edges.** Cases: a one-locus shard (first locus = last locus); a shard with no reads; a multi-contig run whose second shard's first group draws in `Setup`; an `-L` gap inside a chunk's span. Expected: identical regions and draws (readergen `single_locus`, `empty_shard`, `two_contigs`, `gappy`, Tasks 2, 4 and 5).

---

### Task 1: Reads as shared Arcs; the cutter shared by both paths (no output change)

**Files:**
- Modify:
  - `crates/rgatk-hc/src/pileup.rs` (`LocusIterator`);
  - `crates/rgatk-hc/src/activity.rs` (`is_active`);
  - `crates/rgatk-hc/src/regions.rs` (`ReadPipeline::feed`, `run_shard` 393-527, the new `Cutter`).
- Test: `crates/rgatk-hc/tests/activity.rs` (one added test).

**Interfaces:**
- Produces:
  - `pileup::LocusIterator<R: Borrow<HcRead> = HcRead>`, with `push(&mut self, read: R)` and `reads(&self) -> &[R]`. Behaviour is unchanged. Existing callers infer `R = HcRead` and compile unchanged.
  - `activity::is_active<R: Borrow<HcRead>>(pos: i32, pileup: &[PileupElement], reads: &[R], ref_base: u8, sample_ploidy: usize, mbq: u8) -> ActivityState`.
  - `regions::ref_base_at(ref_bases: &[u8], name: &str, pos: i32) -> Result<u8, HcError>`: today's check at `regions.rs:452-456`, same message.
  - `regions::Cutter<'s>` (crate-private), owning the shard's `BandPassActivityProfile`, its pending spans and its `RegionLoader<'s>`:
    - `Cutter::new(contig: usize, contig_len: i32, last_locus: i32, contig_ref: Arc<[u8]>, sink: &'s mut RegionSink<'s>, stats: &'s mut RegionRunStats) -> Cutter<'s>`;
    - `cache(&mut self) -> &mut VecDeque<Arc<HcRead>>`: the loader's read cache;
    - `regions_emitted(&self) -> usize`;
    - `step(&mut self, state: ActivityState) -> Result<(), HcError>`. This is `run_shard`'s body after the look-ahead: pop before add (forced at a gap), add, at most one load, and at `last_locus` the forced pop and every pending load. It needs every read of the loads in `cache()`; at the last locus that is every read of the shard;
    - `finish(self) -> Result<(), HcError>`: `loader.finish()`.

- [ ] **Step 1: Failing test.** Add `is_active_takes_shared_reads` to `tests/activity.rs`. For every locus of the existing pileup fixture run, `is_active` over `&[Arc<HcRead>]` gives the same `prob` bits and kind as over `&[HcRead]`. Run `cargo test -p rgatk-hc --test activity is_active_takes_shared_reads`. Expected: FAIL (type error).
- [ ] **Step 2: Implement.**
  - `LocusIterator` stores `R`, and `regions.rs` uses `LocusIterator<Arc<HcRead>>`.
  - `feed` wraps the read once: `let read = Arc::new(read); cache.push_back(Arc::clone(&read)); libs.push(read)`. The `read.clone()` at line 256 goes.
  - `run_shard` keeps LIBS, `ReadPipeline` and its pull order. Its loop becomes:
    1. `next_locus`;
    2. `ref_base_at`;
    3. `is_active`;
    4. look-ahead pulls;
    5. at `last_locus`, drain the read stream into `cutter.cache()`. This moves before the pending-front check, which reads no reads, so the result is the same;
    6. `cutter.step(state)`.
- [ ] **Step 3: Verify.** `cargo test --workspace` passes with every golden unchanged.
- [ ] **Step 4: Commit** `refactor(hc): reads shared as Arcs; profile and cutter shared by both reader paths`.

### Task 2: The read front — pull points from the reads alone, checked against the sequential reader

Read recon §1, §2 and §5 first. This task builds the component the threaded reader drives. It proves the component on every fixture before any thread exists.

**Files:**
- Create:
  - `crates/rgatk-hc/src/read_front.rs` (port header: PushToPullIterator.java, LocusIteratorByState.java, IntervalAlignmentContextIterator.java, ReadsDownsamplingIterator.java);
  - `crates/rgatk-hc/tests/common/readergen.rs`;
  - `crates/rgatk-hc/tests/read_front.rs`.
- Modify:
  - `crates/rgatk-hc/src/pileup.rs` (`context_span`, `first_step_error`);
  - `crates/rgatk-hc/src/downsample.rs` (`would_draw`);
  - `crates/rgatk-hc/src/regions.rs` (trace hook);
  - `crates/rgatk-hc/src/lib.rs` (`#[doc(hidden)] pub mod read_front`; export `find_regions_traced`, `ReaderHooks`, `TraceEvent`).

**Interfaces:**
- Consumes: Task 1's `run_shard` shape.
- Produces:
  - `pileup::context_span(read: &HcRead) -> Option<(i32, i32)>`: the positions where the read has a pileup element, `[start, end]` minus `is_base_inside_adaptor`'s half-line (forward: `pos ≥ boundary`; reverse: `pos ≤ boundary`). `None` when that is empty. The filters guarantee no `N`, so the span is contiguous (recon §0); `debug_assert!` it.
  - `pileup::first_step_error(read: &HcRead) -> Option<HcError>`: what `collect_pending`'s first `ReadState::step` raises for this read (the P-then-D case, `pileup.rs:182-184`).
  - `PositionalDownsampler::would_draw(&self, read: &HcRead) -> bool`: true exactly when `submit(read)` calls the generator. That is: same `(contig, start)` as the reservoir, `start != 0`, and `total_reads_seen ≥ target`. It has no side effects.
  - **Points.** `read_front::Phase::{Setup, Pre, Post}` (in that `Ord`) and `read_front::Point { at: i32, phase: Phase, pull: u64, collect: bool }`, ordered by its fields in that order.
    - `at` is an interval locus.
    - `Setup` is `ReadPipeline::new`.
    - `Pre` is the first locus's `next_locus` pull, before `ref_base_at`.
    - `Post` is the look-ahead or last-locus drain, after `is_active` and before `cutter.step`.
    - `pull` is the arrival index of the read whose pull triggers the point.
    - `collect: false` puts a fill before a collection at the same pull: the fill happens inside the pull, and LIBS collects after it.
  - `read_front::ContextSpans`: the union of the arrived reads' `context_span`s, kept as merged disjoint spans in a `BTreeMap<i32, i32>`.
    - `add(lo, hi)`.
    - `max_below(x) -> Option<i32>`: the greatest context position `< x`.
    - `prune_before(x)`: drops spans ending before `x`, keeping the greatest of them.
  - `read_front::ReadFront`, for one shard (its merged unpadded intervals):
    - `ReadFront::new(intervals: &[Interval]) -> ReadFront`;
    - `next_submit(&self) -> Point`: where today's reader submits the next input read, or raises the next input item's error;
    - `would_draw(&self, read: &HcRead) -> bool`;
    - `submit(&mut self, read: HcRead, rng: &mut dyn RunRandom) -> Result<(), HcError>`;
    - `finish(&mut self) -> Result<(), HcError>`;
    - `take_arrived(&mut self) -> Vec<Arrived>`: the reads the downsampler finalized, in output order;
    - `final_before(&self) -> i32`: every read starting before it has arrived. That is the open group's start, or `i32::MAX` after `finish`;
    - `events(&self) -> &[DownsampleEvent]`;
    - `Arrived { read: Arc<HcRead>, malformed: Option<(Point, HcError)> }`. A malformed read never enters `ContextSpans`.
  - **The point rules** (recon §5; derived there from LIBS's pull demand). For a shard with first and last interval locus `f` and `l`:
    ```text
    point(x):  e = spans.max_below(x)
               if e is None or e < f:  (f, Pre)
               q = greatest interval locus ≤ e
    fill(x)    = point(x) with at = min(q, l), phase Post        (when e ≥ f)
    collect(s) = point(s) when e < f; (q, Post) when q < l; None when q ≥ l (never collected)
    ```
    - Until the shard's first group has been finalized, `next_submit` is `Setup` (`at = f`, `pull = 0`). That covers the first group's reads and the next group's first read.
    - After a submit that finalizes a group: `next_submit = fill(X)`. `X` is the start of the second-to-last read arrived, or −∞ if fewer than two have arrived. `pull` is the last arrived read's index.
    - A malformed read at start `s`: `collect(s)`, with `pull` = the index of the last read of its group + 1 (`u64::MAX` for the shard's last group).
  - **Trace seam.** `regions::TraceEvent::{Submit { start: i32, at: i32, phase: Phase }, Draw { start: i32, at: i32, regions: usize }, Error { at: i32, phase: Phase }}`.
    - `Draw` is emitted at a group's first drawing submit, with the regions emitted so far.
    - `Error` is emitted once, when `run_shard` returns an error, with the loop's current point.
    - `regions::ReaderHooks<'a> { pub trace: Option<&'a mut dyn FnMut(TraceEvent)>, pub contig_len_cap: Option<usize> }`, `#[doc(hidden)]`, with `Default`. `contig_len_cap` truncates each shard's reference bases, so that tests can reach the past-the-end error.
    - `regions::find_regions_traced(source, reference, intervals, sample_ploidy, rng, sink, hooks: &mut ReaderHooks<'_>) -> Result<RegionRunStats, HcError>`. `find_regions` calls it with default hooks.
    - In `run_shard`, `ReadPipeline` carries the current `(at, phase)` and the emitted-region count, both set by the loop.
  - **`tests/common/readergen.rs`.** `reader_cases() -> Vec<ReaderCase { name: &'static str, sam: String, intervals: Vec<String> }>`. These are SAM texts over `tests/fixtures/hc/ref_asm.fa`, built by code:
    - `gap_then_deep`: reads to chrA:600, then none to chrA:3000, where 70 reads share one start;
    - `adaptor_only`: pairs with `|tlen| ≤ 100`, some wholly inside the adaptor;
    - `reverse_adaptor`;
    - `malformed`: one `1P2D50M` read mid-contig, after several active regions;
    - `malformed_unreached`: the same read placed after the last locus's context;
    - `unsorted`: one read out of order, mid-contig;
    - `single_locus` (`-L chrA:1500`);
    - `empty_shard` (`-L chrA:100-200 -L chrB:1-1000`, with no reads on chrB);
    - `two_contigs`: 60 reads at chrB's first start;
    - `gappy`: `-L` intervals 1, 2 and 10 bases apart.

    Plus `bam_for(case, dir) -> PathBuf`, as `regions.rs`'s `bam_from_sam_text`.

- [ ] **Step 1: Failing tests in `tests/read_front.rs`.**
  - `context_span_matches_the_adaptor_rule`: for every read of the `clipgen` corpus and of `adaptor.sam`, `pairs.sam` and the readergen adaptor cases, `context_span` contains exactly the `pos ∈ [start, end]` with `!is_base_inside_adaptor(read, pos)`.
  - `would_draw_is_true_exactly_when_submit_draws`: on `downsample.sam` and `deep_qd.sam` through a counting `RunRandom`.
  - `read_front_predicts_sequential_submits`, the core check. Inputs are every input of `vcf_cases.tsv` and `gvcf_cases.tsv` (their `-L` args), the region-golden cases, `handoff.sam`, `lookahead.sam` and every readergen case except `unsorted` and `malformed*`.
    - Run `find_regions_traced` with a recording trace.
    - Separately, for each shard, drive a `ReadFront` over the same filtered stream (`query` over `padded` intervals, `iupac_transform`, `passes_hc_filters`) with `JavaRandom::new(GATK_RANDOM_SEED)`, recording `next_submit()` before each `submit`.
    - The two `(start, at, phase)` sequences are equal. So are the `Draw` points without `regions`, and the downsample events.
  - `malformed_collect_point`: on `malformed` and `malformed_unreached`, `Arrived::malformed`'s `(at, phase)` equals the trace's `Error` event. It is `None` exactly when `find_regions_traced` returns `Ok`.

  Run `cargo test -p rgatk-hc --test read_front`. Expected: FAIL (no `read_front`).
- [ ] **Step 2: Implement until they pass.** Where the prediction differs from the trace, the sequential reader is right. Fix the rule and record the case in the module documentation.
- [ ] **Step 3: Commit** `feat(hc): read front predicting the sequential reader's pull points`.

### Task 3: Side jobs on the worker pool; activity chunks

**Files:**
- Create:
  - `crates/rgatk-hc/src/activity_chunk.rs` (port header: HaplotypeCallerEngine.java (isActive), LocusIteratorByState.java);
  - `crates/rgatk-hc/tests/activity_chunk.rs`.
- Modify:
  - `crates/rgatk-hc/src/par.rs` (module documentation, `Jobs`, the worker loop, `run_ordered_with_side`; tests);
  - `crates/rgatk-hc/src/help.rs` (`WorkQueue`'s urgent lane);
  - `crates/rgatk-hc/src/pileup.rs` (`pileup_elements_over_span`);
  - `crates/rgatk-hc/src/lib.rs`.

**Interfaces:**
- Produces:
  - **Side jobs.** `par::SideJob = Box<dyn FnOnce() + Send + 'static>` and `par::SideJobs<'a>` (`Copy`), with:
    - `push(&self, job: SideJob) -> bool`: queued ahead of every help unit and region job. It returns false, and the job is dropped unrun, once the run has stopped;
    - `workers(&self) -> usize`;
    - `is_stopped(&self) -> bool`.
  - `par::run_ordered_with_side(...)`: the same parameters and return as `run_ordered`, except `Read: FnOnce(&mut dyn RunRandom, &mut Sink<'_, J>, SideJobs<'_>) -> Result<S, HcError> + Send`. `run_ordered` keeps its signature and delegates, so `tests/help.rs`, GenotypeGVCFs and `par.rs`'s tests are untouched.
  - **Queue.** The queue item becomes `enum Queued<J> { Region(u64, J), Side(SideJob) }`.
    - `help::WorkQueue::push_urgent(&self, job: J) -> bool` adds a second deque.
    - `next` gives urgent jobs first, then help units, then jobs. `wake_for_jobs` counts both deques. `stop` drops both.
    - A side job counts in `running` while it runs, as a region job does.
    - The worker runs a side job as `job()`; the job catches its own panic.
  - **par.rs module documentation.** Side jobs go in the no-deadlock argument: a side job is a computation that waits for nothing, and the reader may wait for one. A side job dropped at stop reports that it was dropped, so a waiting reader wakes.
  - `pileup::pileup_elements_over_span<R: Borrow<HcRead>>(reads: &[R], start: i32, end: i32, out: &mut Vec<Vec<PileupElement>>) -> Result<(), HcError>`. It gives the same elements as `pileups_over_span`, without the cigar positions. Both share one stepping loop, and `out` is cleared and reused.
  - **Activity.** `activity_chunk::PositionActivity { prob: f64, soft_clips: u8 }`, with:
    - `of(state: &ActivityState) -> Self`: `soft_clips = min(v as i32, 100)` for `HighQualitySoftClips(v)`, 0 for `Normal` (recon §3);
    - `state(self, pos: i32) -> ActivityState`: `HighQualitySoftClips(n as f64)` when `n > 0`, else `Normal`.
  - `activity_chunk::ActivityChunk { start: i32, end: i32, reads: Vec<Arc<HcRead>>, contig_ref: Arc<[u8]>, ploidy: usize }`. `[start, end]` lies inside one interval and inside the reference. `reads` are those with `start ≤ end_chunk ∧ end ≥ start_chunk`, in arrival order, with no malformed read.
  - `activity_chunk::chunk_activity(chunk: &ActivityChunk) -> Result<Vec<PositionActivity>, HcError>`. It runs `pileup_elements_over_span` into a thread-local scratch, then `is_active(pos, &elements, &chunk.reads, contig_ref[pos-1], ploidy, MIN_BASE_QUALITY_SCORE)` per position. An empty pileup gives `(0.0, 0)`.
  - **Slots.** `activity_chunk::ChunkSlot` is a one-shot slot (`Mutex<Option<ChunkOutcome>>` + `Condvar`), with `wait(&self) -> ChunkOutcome` and `try_take(&self) -> Option<ChunkOutcome>`. `ChunkOutcome::{Done(Result<Vec<PositionActivity>, HcError>), Panicked(Caught), Dropped}`.
  - `activity_chunk::chunk_job(chunk: ActivityChunk) -> (SideJob, Arc<ChunkSlot>)`. The job fills the slot with its result or its caught panic. A guard inside it fills `Dropped` if the box is dropped unrun.

- [ ] **Step 1: Failing tests.**
  - **In `par.rs` `mod tests`:**
    - `side_jobs_come_before_help_and_regions`: one worker, a region job blocking on a barrier, then three region jobs and one side job queued. The side job runs before every queued region.
    - `a_side_job_dropped_at_stop_says_so`: stop with a side job queued, and its slot gives `Dropped` (watchdog).
    - `run_ordered_with_side_runs_side_jobs`: the reader pushes 100 side jobs and waits for each slot. They all complete at 1, 2 and 8 workers.
  - **In `tests/activity_chunk.rs`:**
    - `chunks_give_the_locus_iterators_activity`. Inputs are every input of `vcf_cases.tsv` and `gvcf_cases.tsv`, plus the readergen cases without `malformed*`/`unsorted`. Per shard:
      - the reference states come from a `LocusIterator` fed every engine read (arrival order, then `finish`) with `is_active` at each locus;
      - the chunked states come from `chunk_activity` over chunks of 1, 2, 7 and 1000 interval positions;
      - `PositionActivity::of(reference)` equals the chunked value, `prob` by bits.
    - `position_activity_keeps_the_profile`: two `BandPassActivityProfile`s fed 2,000 seeded states (`HighQualitySoftClips` of 6.01, 7.9, 100.0 and 250.0, `Normal`, zero and positive probs, an `-L` gap), one as is and one through `of`/`state`. `probabilities()` and every `pop_ready` are equal.
  - Run `cargo test -p rgatk-hc --lib par:: --test activity_chunk`. Expected: FAIL.
- [ ] **Step 2: Implement until they pass.** `tests/help.rs` and `tests/threads.rs` pass unchanged.
- [ ] **Step 3: Commit** `feat(hc): side jobs ahead of regions on the worker pool; activity chunks`.

### Task 4: The chunked reader (GVCF mode on), with gate, errors and bounds

Read the design's "The reader loop with threads", "Run-ahead and memory" and "Calls I made" first.

**Files:**
- Create:
  - `crates/rgatk-hc/src/chunked.rs` (port header: AssemblyRegionIterator.java, IntervalAlignmentContextIterator.java, LocusIteratorByState.java, PushToPullIterator.java);
  - `crates/rgatk-hc/tests/common/chunked.rs`;
  - `crates/rgatk-hc/tests/reader_chunks.rs`.
- Modify:
  - `crates/rgatk-hc/src/run.rs` (`Tuning.chunking`; `run_gvcf`'s threaded branch; `report_chunks`);
  - `crates/rgatk-hc/src/lib.rs`;
  - `crates/rgatk-hc/tests/region_golden.rs` and `assembly_golden.rs` (one added test each, plus `mod common;`).

**Interfaces:**
- Consumes: `Cutter`, `ref_base_at` (Task 1); `ReadFront`, `Point`, `ReaderHooks` (Task 2); `SideJobs`, `chunk_job`, `ChunkSlot` (Task 3).
- Produces:
  - **Tuning.** `chunked::Chunking { positions: usize, chunks_in_flight: usize, ahead_positions: usize, ahead_reads: usize }` (`Copy`, `Eq`, `Default`), with `run::Tuning.chunking: Chunking`.
    - 0 means the default. The starting defaults are 1024 positions, 4 × workers chunks, 65,536 positions and 262,144 reads. Task 7 settles them.
    - A test value of 1 is valid for every field.
    - Tuning never changes the output.
  - `chunked::FrontEnd<'a> { side: SideJobs<'a>, chunking: Chunking, mode: RngMode }`.
  - `chunked::ChunkStats { chunks: u64, positions: u64, waits: u64, wait_time: Duration, catch_ups: u64, max_in_flight: usize, max_cached_reads: usize }`.
  - `chunked::find_regions_chunked(source: &mut ReadSource, reference: &Reference, intervals: &[Interval], sample_ploidy: usize, rng: &mut dyn RunRandom, sink: &mut RegionSink<'_>, front: &FrontEnd<'_>, hooks: &mut ReaderHooks<'_>) -> Result<(RegionRunStats, ChunkStats), HcError>`. It has `find_regions`' contract: the same regions with their reads, indices, downsample events and errors.
  - `run::report_chunks(stats: &ChunkStats)` under `RGATK_HC_STATS=1` prints `RGATK_HC_STATS reader: <c> chunks, <p> positions; waited <w> times, <s>s for chunk results; <k> draw catch-ups; at most <f> chunks in flight, <r> reads cached`.
  - `tests/common/chunked.rs`:
    - `struct Held<T>(pub T)` implementing `ResultBytes`;
    - `CHUNKINGS: [(&str, Chunking); 3]`: `tiny` (every field 1), `two` (positions 2), `default`;
    - `regions_on_threads<R: Send + ResultBytes>(source, reference, intervals, ploidy, workers: usize, chunking: Chunking, mode: RngMode, hooks: &mut ReaderHooks<'_>, work: impl Fn(&AssemblyRegion) -> Result<R, HcError> + Sync, ordered: impl FnMut(R, RngTurn<'_>) -> Result<(), HcError>) -> Result<(RegionRunStats, ChunkStats, JavaRandom), HcError>`. It runs `par::run_ordered_with_side` with `find_regions_chunked` as the reader and no bypass.

- **The shard loop** (`run_shard_chunked`). Setup is done in `run_shard`'s order: contig check, `contig_len`, `padded`, reference bases (capped by the hook), query. State:
  - a `ReadFront`;
  - a `Cutter`;
  - `live: VecDeque<Arc<HcRead>>`: arrived, non-malformed reads that may reach future chunks;
  - `inflight: VecDeque<(start, end, Arc<ChunkSlot>)>`;
  - `next_chunk`: the first interval locus not in a chunk;
  - `next_iter`: the cutter's next locus;
  - `errors`: the sorted `(Point, HcError)`s.

  The algorithm, which the signatures do not determine:
  ```text
  loop:
    if input not done and (errors empty or front.next_submit() <= errors.first.point):
        item = input.next()
        None      -> front.finish() (error -> errors at next_submit); input done
        Some(Err) -> errors += (front.next_submit(), e); input done
        Some(read)-> [Task 5: VCF draw catch-up here]
                     front.submit(read) (error -> errors at next_submit; input done)
        for a in front.take_arrived(): cutter.cache() += a.read;
             malformed -> errors += it, else live += a.read
    close chunks [next_chunk, b) while b ≤ min(front.final_before(), ref_len + 1):
        `positions` long, cut at interval ends; a partial chunk is closed when
        input is done, or when a run-ahead bound is reached
    run the cutter while next_iter is gated open: next_iter < front.next_submit().at,
        or input done, or errors.first.point.at == next_iter and errors.first.point <
        front.next_submit() (that iteration reaches the error and returns):
        Pre errors at next_iter -> return; ref_base_at -> error;
        take the front slot's result (try_take; wait only if a bound is reached or input done);
        Post errors at next_iter -> return; cutter.step(state)
    stop when the cutter has run the last locus: cutter.finish()
  ```
  - Shards run one after another. A shard ends with `cutter.finish()` before the next shard's query, so the cutter drains at every shard end.
  - A `Setup` error returns before any iteration.
  - `Panicked` from a slot resumes the panic. `Dropped` is `HcError::Interrupted`.
  - A chunk's own `Err`, unreachable after the filters, is returned at its first position.
  - In GVCF mode (`RngMode::ReaderOnly`) draws never wait.

- [ ] **Step 1: Failing tests in `tests/reader_chunks.rs`.** Every test runs at workers `[1, 2, 3, 8]` × `CHUNKINGS` × modes `[Barrier, ReaderOnly]`, against `find_regions_traced` (one thread) as the oracle. `Barrier` is the mode as Task 4 leaves it: no catch-up yet, so these tests use a sink that draws nothing.
  - `regions_match_one_thread`. Inputs are every fixture input named in Task 2's `read_front_predicts_sequential_submits`. The regions handed out (span, padded span, read names in order, index) and `downsample_events` are equal.
  - `reader_errors_match_one_thread` (Review Focus 3), for each of `malformed`, `unsorted`, `malformed_unreached`, and `gvcf_allref.bam` with `contig_len_cap` set inside an interval (the past-the-end case):
    1. From the oracle, take the error text (or `Ok`) and `N`, the regions handed out before it.
    2. Threaded, with `work` failing as `HcError::Internal("injected at j")` for region `j`:
       - `j = N − 1` (when `N > 0`) gives the injected error;
       - `j = N` and no injection both give the oracle's error text, or `Ok`.
  - `bounds_hold_without_deadlock` (Review Focus 4): `deep_qd`, `gvcf_allref` and readergen `gap_then_deep` with `tiny`. Within a 60 s watchdog, the regions equal the oracle's, and `max_in_flight ≤ 1`.
  - `gvcf_goldens_with_tiny_chunks`: `check_cases(gvcf_cases, threads)` at `[2, 3, 8]` with `tuning.chunking` set to `tiny` and then `two`. Expected: every golden matches.
  - **Added to `region_golden.rs`:** `regions_match_gatk_goldens_on_threads`. Each case runs through `regions_on_threads` at workers `[1, 2, 3, 8]` × `CHUNKINGS` in `ReaderOnly`. IGV and rows equal the goldens.
  - **Added to `assembly_golden.rs`:** `assembly_matches_gatk_goldens_on_threads`, the same way (`AssemblyWriter` in `ordered`).

  Run `cargo test -p rgatk-hc --test reader_chunks --test region_golden --test assembly_golden`. Expected: the new tests FAIL.
- [ ] **Step 2: Implement until they pass.** `run_gvcf`'s threaded branch calls `run_ordered_with_side` with `|rng, sink, side| find_regions_chunked(…, &FrontEnd { side, chunking: config.tuning.chunking, mode: RngMode::ReaderOnly }, &mut ReaderHooks::default())`, and reports `ChunkStats`. VCF mode keeps today's threaded reader until Task 5.
- [ ] **Step 3: Verify.** `cargo test --workspace`: `gvcf_golden` (1, 2, 3, 8), `threads` (its GVCF tests) and the rest pass unchanged.
- [ ] **Step 4: Commit** `feat(hc): pileups and activity on the workers in GVCF mode`.

### Task 5: The VCF draw rule; VCF mode on

**Files:**
- Modify:
  - `crates/rgatk-hc/src/chunked.rs` (catch-up);
  - `crates/rgatk-hc/src/run.rs` (`run`'s threaded branch);
  - `crates/rgatk-hc/tests/reader_chunks.rs`;
  - `crates/rgatk-hc/tests/stages.rs` (one added test, plus `mod common;`).

**Interfaces:**
- Consumes: Task 4.
- Produces: in `RngMode::Barrier`, before `front.submit(read)` when `front.would_draw(&read)`:
  1. Let `p = front.next_submit()`.
  2. Close the open chunk at `front.final_before()`.
  3. Run the cutter through every interval locus before `p.at`, waiting for slots. For a `Setup` or `Pre` point, nothing in this shard.
  4. Count one catch-up, then submit. The `ReaderRandom` draw then waits for `finished ≥ handed_out`, as today.

  The gate holds the cutter below `p.at` until the group's last read is submitted, so every draw of the group falls under one `N_G`. Threaded `Draw` trace events carry `cutter.regions_emitted()`.

- [ ] **Step 1: Failing tests.**
  - **`draw_points_match_one_thread`** in `reader_chunks.rs`, in `Barrier` mode at workers `[1, 2, 3, 8]` × `CHUNKINGS`. Inputs are `handoff.sam`, `lookahead.sam`, `downsample.sam`, `deep_qd.sam`, `gvcf_allref.sam`, and readergen `gap_then_deep`, `two_contigs` and `single_locus`.
    - The `Draw { start, at, regions }` events, that is `(G, pos_G, N_G)`, equal the oracle's.
    - The generator states are equal too. `ordered` records `turn.draw(|rng| { let s = rng.clone(); if active { rng.next_gaussian(); } s })` per region. The oracle does the same in a `CellRandom` sink. The per-region states and the final generator are equal.
  - **`vcf_goldens_with_tiny_chunks`**: `check_cases(cases, threads)` at `[2, 3, 8]` with `tiny`, `two` and `default`. Every golden matches, QD fix-ups included.
  - **Added to `stages.rs`:** `stages_on_threads_match_one_thread`. Each case runs through `regions_on_threads` (Barrier) at workers `[1, 2, 3, 8]` × `CHUNKINGS`, with `work = call_region` and `ordered = turn.draw(|rng| stage.emit_region(…, rng))`. The record lines and the final generator equal `run_case`'s.
  - Run `cargo test -p rgatk-hc --test reader_chunks --test stages`. Expected: the new tests FAIL.
- [ ] **Step 2: Implement until they pass.** `run`'s threaded branch uses `run_ordered_with_side` + `find_regions_chunked` with `RngMode::Barrier`.
- [ ] **Step 3: Verify.** `cargo test --workspace`. `vcf_golden` (1, 4), `threads` (2, 3, 8: delays, first error, panic, cancel, one-byte window, BGZF bytes) and `hc_cli` pass unchanged.
- [ ] **Step 4: Commit** `feat(hc): pileups and activity on the workers in VCF mode, with GATK's draw order`.

### Task 6: Threaded front end in `rgatk-hc-regions`; the timing script

**Files:**
- Modify: `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs`; `crates/rgatk-hc/src/par.rs` (`impl ResultBytes for ()`).
- Create: `scripts/gate/hc-reader-bench.sh`.

**Interfaces:**
- Produces:
  - **`rgatk-hc-regions --threads N`** without `-O`. With N > 1 it runs `find_regions_chunked` under `run_ordered_with_side`, with every region bypassed (`Some(())`) and `RngMode::Barrier`: the front end alone, catch-ups included. N = 1 stays today's sequential `find_regions`. `--downsample-events-out` works at any N. The usage text and doc comment say so. Under `RGATK_HC_STATS=1` it prints `report_chunks`'s line.
  - **`scripts/gate/hc-reader-bench.sh BEFORE_BIN_DIR AFTER_BIN_DIR [CASE]...`**, with environment `THREADS` (default `1,10`) and `RUNS` (default 2).
    - **Cases:**

      | Case | What runs |
      |---|---|
      | `fe.ug10mb`, `fe.myh.chr20` | `rgatk-hc-regions`, front end; `BEFORE` at 1 thread only (main has no threaded front end) |
      | `vcf.ug10mb`, `vcf.myh.chr20`, `vcf.ug.chr20` | `rgatk HaplotypeCaller` |
      | `gvcf.ug10mb`, `gvcf.myh.xnonpar`, `gvcf.myh.wg` | `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60` |

      Inputs, references, ploidy and `-L` are those of `hc-gate-all.sh`/`hc-gvcf-gate-all.sh`. The CRAM is `${MYH_CRAM:-$HOME/Downloads/MyHeritage_full_sequencing.cram}`.
    - **Runs.** Before and after are interleaved per run (before, after, before, after), each under `scripts/lib/time-l` with `RGATK_HC_STATS=1`. Outputs go to a `mktemp -d` directory, overwritten with `>`. The script prints the directory and contains no `rm`.
    - **Output.**
      - It prints one row per (case, threads, binary): mean real time, the two runs, and peak footprint (max RSS on Linux).
      - For every full run, `md5` of `gzip -dc out | grep -v '^#'` (`md5sum` on Linux).
      - For each (case, threads) present in both: `ratio <after/before>`, `PASS` when ≤ 1.03, else `SLOWER`.
      - `ALL NOT SLOWER` at the end when no row is `SLOWER`.

- [ ] **Step 1:** Add `threaded_front_end_matches_one_thread` to `reader_chunks.rs`. It runs the built binary (`env!("CARGO_BIN_EXE_rgatk-hc-regions")`) on `tests/golden/hc/inputs/downsample.bam` with `-R tests/fixtures/hc/ref_asm.fa`, with `--threads 1` and `--threads 3`, each with `--downsample-events-out`. The events files are equal, and so are the stderr summary lines. Expected: FAIL.
- [ ] **Step 2: Implement.** `bash -n scripts/gate/hc-reader-bench.sh` passes. The test passes.
- [ ] **Step 3: Commit** `feat(hc): threaded front end in rgatk-hc-regions; reader benchmark script`.

### Task 7: Mac gates, timings and defaults; results; Linux handoff

**Files:**
- Create: `docs/superpowers/results/2026-12-hc-reader-chunks.md`.
- Modify:
  - `crates/rgatk-hc/src/chunked.rs` (defaults, only if tuning changes them);
  - `README.md` (HaplotypeCaller benchmark rows, only where a Mac number moved beyond noise).

**Interfaces:**
- Consumes: everything above.

- [ ] **Step 1: Build main's binaries.**
  ```bash
  B=$(mktemp -d)
  git worktree add --detach "$B/main" 90ec3f1
  (cd "$B/main" && cargo build --release -p rgatk -p rgatk-hc)
  cargo build --release -p rgatk -p rgatk-hc
  echo "$B"
  ```
  Expected: both builds succeed, with `$B/main/target/release/{rgatk,rgatk-hc-regions}`.
- [ ] **Step 2: VCF gates,** in the background on an idle Mac: `scripts/gate/hc-gate-all.sh myh.chr20 ug10mb`. Wait for its completion notification. Expected:
  - myh.chr20 `GATE PASS` at 1, 2, 3 and 10 threads, and ug10mb at 1 and 10;
  - records identical across thread counts;
  - exit 0.
- [ ] **Step 3: GVCF gates,** in the background: `scripts/gate/hc-gvcf-gate-all.sh myh.chr20 ug10mb myh.mt myh.xnonpar`, then `scripts/gate/hc-gvcf-gate-all.sh myh.wg` (`WG_THREADS` defaults to 10). Expected: `GATE PASS` for every case and thread count, and exit 0 for both. The whole genome's records have md5 `0240f5da58dd80b361eac7f95eb9cff8` (58,749,130 records, as Mac GATK's).
- [ ] **Step 4: Timings,** in the background, with the gates finished and no other JVM or build running: `scripts/gate/hc-reader-bench.sh "$B/main/target/release" target/release fe.ug10mb fe.myh.chr20 vcf.ug10mb vcf.myh.chr20 gvcf.ug10mb gvcf.myh.xnonpar`. Expected:
  - every full-run md5 equals main's;
  - `ALL NOT SLOWER`;
  - the `fe.*` rows show the 10-thread front end's gain over main's 1-thread front end.
- [ ] **Step 5: Tune if needed.** If any row is `SLOWER`, or the 10-thread front end gains less than 1.5×:
  - vary `Chunking` through a temporary `RGATK_HC_CHUNKING=positions,chunks,ahead_positions,ahead_reads` environment override, read in `run.rs` and removed before the commit;
  - try positions 256 to 4096, chunks 2× to 8× workers, and halved or doubled bounds;
  - set the defaults to the best setting with no `SLOWER` row;
  - rerun Step 4 and the Task 4/5 tests.

  If no setting clears `SLOWER`, stop and report the table to the user.
- [ ] **Step 6: GVCF no-read output** (design "Calls I made"). From the `RGATK_HC_STATS` reader and ordered-stage lines of `gvcf.myh.xnonpar` at 10 threads, record the reader's busy share. Moving `no_read_output` to the workers is left to the user's decision, with the number in the results doc. It is not implemented here.
- [ ] **Step 7: Results doc.** `docs/superpowers/results/2026-12-hc-reader-chunks.md` holds:
  - the PASS lines (cases and thread counts);
  - the record counts and md5s;
  - the timing table, before and after, front end and full runs;
  - the `RGATK_HC_STATS` reader lines (chunks, waits, catch-ups, in-flight maximum, reads cached);
  - the chosen defaults;
  - a "Linux" section marked pending.

  Remove the worktree: `git worktree remove "$B/main"`. Commit `test(hc): reader chunks real-data gates and timings` with the doc, the README rows and any default change.
- [ ] **Step 8: Linux handoff.** Push the branch, then send the "Linux version port" session the following (SendMessage). Merging waits only for CI green on all three OSes plus Steps 2–4, not for this.
  ```bash
  git fetch && git checkout <branch>
  cargo build --release -p rgatk -p rgatk-hc
  B=$(mktemp -d); git worktree add --detach "$B/main" 90ec3f1
  (cd "$B/main" && cargo build --release -p rgatk -p rgatk-hc)
  # md5 and timing, before (main 90ec3f1) against after, 2 runs each, at 32 threads
  # (front-end before: 1 thread)
  THREADS=32 MYH_CRAM=<the CRAM> scripts/gate/hc-reader-bench.sh "$B/main/target/release" target/release \
    fe.ug10mb vcf.ug10mb vcf.ug.chr20 gvcf.myh.xnonpar gvcf.myh.wg
  git worktree remove "$B/main"
  ```
  Expected record md5s (every run, before and after; Mac GATK's records without GKL):

  | Case | md5 | Records |
  |---|---|---|
  | `vcf.ug10mb` | `a3474b1844c06e97f7d3f81c07d524bb` | 23,586 |
  | `vcf.ug.chr20` | `01aecab5833825f5513ae218fb23f753` | 162,958 |
  | `gvcf.myh.xnonpar` | `1aa06b48cf031b2925424260901e60ff` | 9,463,757 |
  | `gvcf.myh.wg` | `0240f5da58dd80b361eac7f95eb9cff8` | 58,749,130 |

  Report back:
  - the bench table (real time and max RSS);
  - the `RGATK_HC_STATS reader:` lines and the ordered-stage lines;
  - any md5 mismatch, which blocks the merge and is debugged first.

  When the numbers arrive, fill the results doc's Linux section and commit `docs(hc): reader chunks Linux timings`.
