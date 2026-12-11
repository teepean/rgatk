# HaplotypeCaller reader, step 2: pileups and the activity check on the workers — design

Date: 2026-12-11. This is step 2 of the reader work. The user chose option 2: the quick fixes first
(merged as #15, 912698b), then the per-position work moves to the worker threads. Main is
912698b.

## Why

HaplotypeCaller has one reader thread. It decodes and filters the reads, runs the positional
downsampler, builds a pileup at every position, computes the activity probability (`is_active`),
runs the band-pass activity profile, cuts assembly regions and loads their reads. Workers then
call the regions.

At high thread counts the reader is the bound:
- ug10mb at 32 threads on the Linux 9950X;
- X non-PAR GVCF past 8 threads;
- whole-genome runs on the Linux box.

After #15, the Linux front end takes 11.5 s (ug10mb) and 75 s (ug.chr20). The profiles taken
before #15 put the shares at:

| Part of the front end | Share |
|---|---|
| `is_active` | 26–40% |
| building pileups | 10–22% |
| decoding and inflate | 9–16% |
| profile and cutting | 1–9% |

The reader recon (read-only, 2026-12-11; findings below with code references) settles how the
work can move:
- **The pileup at a position needs only the reads that cover it.** These are the reads, after the
  downsampler, with `start ≤ pos ≤ end`, in the downsampler's output order, minus any read whose
  adaptor covers `pos`. LIBS's look-ahead and its `held` context only change *when* reads are
  pulled, never what a pileup contains. `pileup::pileups_over_span` already computes the same
  elements from reads in arrival order.
- **The profile needs two numbers per position.** For each interval position it needs `prob`
  (f64) and `n = min(hq_soft_clip_mean as i32, 100)`, where `Normal` is `n = 0`. Nothing after
  `is_active` reads the reader's pileups.
- **The VCF-mode draw rule is exact and computable on the reader.** Downsampler draws for start
  group G must come after the QD draws of regions `0..N_G−1` and before region `N_G`'s. Here
  `N_G` is the number of regions emitted before iteration `pos_G`, the position where today's
  LIBS pulls the read that finalises G's predecessor.
  - Because of the read filters, each read covers one contiguous interval, minus its adaptor
    half-line. So `pos_G` follows from the reads alone.
  - A draw can be seen coming: it is the 51st or later read at one start.
  - Working out `N_G` needs activity only through `pos_G − 2`, which needs only reads that start
    before G. Those are final before G is drawn.

## Goals

1. **Per-position work moves to the workers.** Pileups and `is_active` run on the worker threads
   in chunks of positions. The reader keeps decoding, filters, the IUPAC transform, the
   downsampler, the profile, region cutting and region loading.
2. **Output stays identical.** Records, header and BGZF/`.tbi` bytes are identical to main at
   every thread count, VCF and GVCF.
3. **Faster where the reader is the bound.**
   - Linux 32 threads: ug10mb and ug.chr20 VCF, X non-PAR GVCF and whole-genome GVCF get clearly
     faster.
   - Mac 10 threads: no run gets slower.
4. **Memory stays bounded.** How far the reader may run ahead of the cutter is limited in
   positions and in reads, and the limit is independent of the input size.

## Non-goals

- **Parallel decoding** of BGZF and BAM/CRAM records: a later step, measured after this one.
- **Worker park/unpark churn at t32** (Ruling I6): only if it turns out to be the next bound.
- **The GVCF reference model** on the workers is unchanged: it builds its own pileups with other
  settings.

## Anti-goals

- **Any output difference at any thread count**, including which error is reported when the
  input is bad, unless the user accepts the change.
- **Deadlocks or unbounded memory** on deep or heavily downsampled input.
- **Changes to the single-thread path** beyond what sharing code requires. `--RGATK_THREADS 1`
  stays the sequential pipeline.

## Approaches considered

- **Chunk jobs on the existing worker pool (chosen).**
  - The reader turns the read stream into position chunks and pushes them to the same work queue
    as the regions. `WorkQueue<J>` is already generic over the job type.
  - It consumes the chunk results in order to drive the profile, the cutter and the loader.
  - Workers balance between regions and chunks with no new threads.
- **Dedicated activity threads.** Rejected: they compete with the pool for cores and idle when
  the reader is not the bound.
- **Only `is_active` on the workers, pileups kept on the reader.** Rejected: the pileup is 10–22%
  and would stay serial. Shipping compact pileups costs about as much as building them.

## Design

### The reader loop with threads

1. **Reads.** Query, filters, IUPAC transform and the downsampler run as today, in BAM order.
   Each read is stored once as an `Arc<HcRead>`. Today `feed` clones every read for LIBS and keeps
   an Arc for the loader; that clone goes. Arrival order is kept.
2. **Chunks.** Positions are cut into chunks `[a, b)` of the shard's interval positions.
   - A chunk is closed at the chunk size (a tuning value), at an interval gap, at the end of the
     shard, and in VCF mode at each draw point (point 4).
   - A chunk's job is its positions, the Arcs of the reads with `start < b ∧ end ≥ a` in arrival
     order, its reference bases, the ploidy, and `mbq` = 10.
   - A worker computes `pileups_over_span` and `is_active` per position and returns `(prob, n)` per
     position. Empty positions give `(0.0, 0)`, as today.
3. **Cutter.** On the reader thread, in position order, it consumes chunk results once they are
   ready: profile `add` and `pop_ready`, pending spans, one load per position, emitting to the
   sink, exactly as `run_shard` does today. The reader blocks on the front chunk's result only
   when the run-ahead bound is reached or a draw needs it.
4. **Draws in VCF mode** (`RngMode::Barrier`). When the downsampler is about to draw for group G
   (the 51st or later read at one start), the reader:
   - computes `pos_G` from the reads already pulled;
   - closes the chunk at G;
   - lets the cutter finish iteration `pos_G − 1`, consuming every chunk result up to there;
   - waits, as today, until the ordered stage has finished every region handed out (`N_G`);
   - draws;
   - continues.

   The cutter does not run iteration `pos_G` or later until the draws for G are done, so region
   `N_G` cannot be emitted early. All of G's draws happen under one `N_G`, as today.
5. **Draws in GVCF mode** (`RngMode::ReaderOnly`). The draws never wait. Chunks are closed only
   by size, gaps and shard ends.
6. **Shards.** A shard's first group draws only after every region of the previous shard is
   emitted. The cutter drains at each shard end (see Calls I made).
7. **Errors.** A pileup error (the "read starts with deletion" case that passes the filters) and
   the past-the-reference-end error must be reported as today: same message, and the same "first
   in order" rule relative to the regions. A chunk's error is reported at its position in the
   cutter's order, not when the worker hits it.

### Run-ahead and memory

- **Bounds.**
  - Chunks in flight are limited by a count, from `--RGATK_THREADS`.
  - The positions between the cutter and the reader's frontier are limited by a position bound
    and a read-count bound.
  - The loader's read cache spans exactly that run-ahead plus the cutter's existing lag (about
    500 positions).
  - Reads are Arcs shared between the chunk jobs and the loader cache.
- **Deadlock rule.** When a bound is reached, the reader waits only for chunk results, never for
  anything that needs the reader to produce more. That is `par.rs`'s existing no-deadlock rule,
  extended to chunks. Chunk jobs need nothing from the reader once pushed.

### Workers

- Chunk jobs and region jobs share `WorkQueue`. Chunks go first, because the reader is waiting on
  them. The idle-helper machinery (`help.rs`) stays as it is.
- A worker's pileup scratch is reused across chunks.

## Verification

- **Exactness.**
  - Every existing golden (region, assembly, VCF, GVCF, threads, stages) runs unchanged at 1, 2,
    3 and 8 threads.
  - Tests with tiny chunk sizes (1 and 2 positions) and tiny run-ahead bounds force chunk edges
    at every position and at every draw. Every golden must still match.
  - A test with a downsampled start next to a region boundary, at several thread counts, checks
    the draw rule. The existing downsample fixtures cover the draws.
- **Errors.** The malformed-read case and the past-the-reference-end case report the same error at
  1 and 8 threads.
- **Real data (Mac).**
  - VCF gates: myh.chr20 and ug10mb at 1 and 10 threads.
  - GVCF gates: myh.chr20, ug10mb, myh.mt and myh.xnonpar.
  - The whole-genome GVCF at 10 threads.
- **Real data (Linux).** ug.chr20 VCF and X non-PAR GVCF at 32 threads, and the whole genome at
  32. Records must equal the Mac's or GATK's md5s.
- **Timing.** Mac: ug10mb and myh.chr20 at 1 and 10 threads. Linux: ug10mb, ug.chr20, X non-PAR
  GVCF and whole-genome GVCF at 32 threads, against main 912698b, with the front end's share
  from `RGATK_HC_STATS`.

## Calls I made

- **Single thread.** `--RGATK_THREADS 1` keeps today's sequential code: one path is the oracle for
  the other.
- **The cutter stays on the reader thread.** It is 1–9% of the reader. A separate cutter thread
  would add a handoff and gain little.
- **Draw timing is computed on the reader from the reads,** not reported back by the workers.
  That keeps workers stateless. The recon's per-read interval rule holds because the filters
  remove `N` operators and leading or trailing deletions.
- **The GVCF no-read output** (`no_read_output`, built on the reader for regions without reads)
  moves to the workers if the profile shows it matters after this change. Measure first.

- **Errors from the read stream stay where they are today.**
  - Decode errors, the unsorted-input error raised at `submit`, and query errors are carried in
    band, as a marker at their place in the read stream.
  - They are reported when the cutter reaches the iteration at which today's sequential reader
    would pull that read. Regions emitted before that point are handed out first, as today.
  - The rule is: the same error, at the same point in region order, as the single-thread path.
- **No early draws.** Before submitting a read to the downsampler, the reader checks whether the
  submit will draw (the 51st or later read at one start). In VCF mode it then closes the chunk and
  runs the draw rule first.
  - A side-effect-free "would this draw?" query on the downsampler is allowed. The draws
    themselves and their order are unchanged.
  - Closing a chunk at a size boundary never needs a read past the boundary to be submitted. A
    chunk needs only the reads that start before its end, and those are final once the first
    read at or after the end has arrived.
- **`pos_G` is an independent tracker, checked against the sequential reader.**
  - A test mode records each draw group's `(G, pos_G, N_G)` on the single-thread path, which is
    the oracle, and on the threaded path. The two must agree on every fixture with draws, at tiny
    and default chunk sizes.
  - The downsample fixtures, and ug10mb on the Mac, provide the draws.
- **Speed thresholds.**
  - "No run gets slower" on the Mac means within noise: two runs each, at most 3%.
  - On Linux the gain is reported, not gated.
  - If a Mac run regresses, tune the chunk size and bounds first.
- **Who runs the Linux checks.** The Linux runs (32-thread timings and md5s) go to the Linux
  session as a handoff, with the expected md5s supplied. The merge needs CI green on all three
  OSes plus the Mac gates. The Linux numbers go into the results doc when they arrive.
- **Threads.** `--RGATK_THREADS N` keeps its meaning (N workers, plus the reader and the ordered
  stage).
  - With one worker, chunk jobs still make progress: chunks are taken before regions, and a
    worker never waits on the ordered stage.
  - Tests at 2 and 3 threads cover the smallest pools.
- **Shards.** The cutter drains at each shard end, in both modes. Cross-shard run-ahead is a later
  optimisation if measurements call for it.

## Left to the builder

- The chunk size and the run-ahead bounds. Defaults are chosen by measurement and are
  test knobs in HaplotypeCaller's existing `Tuning` that never change the output.
- How chunk results are matched to positions (one result vector per chunk, consumed in order).
- Whether the `pos_G` computation lives in `ReadPipeline` or in a small tracker beside it.
- The task order. A natural one:
  1. reads as shared Arcs, with no output change;
  2. chunk jobs and the cutter consuming results, GVCF and no-draw VCF;
  3. the draw rule;
  4. bounds and tests;
  5. gates and timings.
