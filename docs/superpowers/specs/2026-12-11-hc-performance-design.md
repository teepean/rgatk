# HaplotypeCaller performance: heavy regions, the region window, the output writer — design

Date: 2026-12-11. It follows plans 5 and 6 (`rgatk HaplotypeCaller` in VCF and GVCF mode, merged to
`main` at 87a369e). This is the Mac session's half of the performance work. The Linux session's
half is a vectorised PairHMM and Smith-Waterman (`pairhmm.rs`, `sw.rs`), designed separately.

## Intent and why

rgatk's output is exact, but on deep data it does not use its threads well. The user wants
wgsextract-cli's HaplotypeCaller runs to be clearly faster than GATK with GKL on a many-core
machine, without changing one output byte.

What was measured (2026-12-10 and 11; `docs/superpowers/results/2026-12-linux.md` and the plan 5
and 6 results docs):

- **Deep data, VCF mode.** Public Ultima chr20 on 32 threads took 1,245 s, against 1,039 s for GATK
  with GKL and 7,834 s for rgatk on one thread.
  - For 13 of the 21 minutes only 1 to 3 cores were busy.
  - The cause is known. In VCF mode the reader waits, before every downsampler draw, until every
    region already handed out is finished. That keeps GATK's random-number order.
  - 33 of the 38 downsampled starts sit in one cluster of regions with 1,000 to 5,900 reads each.
    Each wait lasts as long as the slowest of those regions, and such a region runs on one thread.
- **Where the time goes.** 73.5% is PairHMM and 12.1% is Smith-Waterman. The allocator and locks
  are negligible.
- **GVCF mode.** It has no such wait. Its limit is the ordered stage's writer: on X non-PAR at 10
  threads the ordered stage was busy 42% of the run, 15 s of it encoding and compressing records
  against 6 s building blocks.
- **The window.** At most 65,536 regions may be handed out and not yet written. On deep data that
  is about 40 s of work, so one slow region at the head stops the reader.

wgsextract-cli runs plain VCF by default. GVCF is opt-in (`--reference-evidence gvcf`) and is not
available with Ultima's `--scatter`. So both modes matter.

## Decided by the user

- Go ahead with the performance work, split by file ownership between the two sessions.
- Measure before designing the barrier fix. That was done, and it ruled speculation out (below).
- Look for a better solution than speculation. That is the within-region parallelism below.
- No more broad benchmark campaigns. This work is checked with a few targeted runs only.
- The standing goals hold (memory `rgatk-goals`):
  - records byte-identical to GATK 4.6.2.0 on macOS arm64, at any thread count;
  - pure Rust;
  - GATK-compatible flags;
  - GPL-3.0-or-later;
  - no OpenJDK or jgrapht source;
  - private data stays local.

## Goals

1. A region with many reads no longer holds one thread while others idle. Idle workers help
   compute its read likelihoods.
2. The reader is limited by the memory of waiting results, not by a region count.
3. In BGZF output, record encoding and compression leave the ordered thread.
4. Every output byte stays what it is today: VCF and GVCF records, headers, and also the BGZF
   bytes and the `.tbi`, at every thread count.
5. Targets, each checked with one run on the Linux machine (16 cores, 32 threads):
   - Ultima chr20 in VCF mode at 32 threads takes under 600 s, before any vectorised PairHMM.
     Today it takes 1,245 s.
   - X non-PAR in GVCF mode at 32 threads has the ordered stage busy under 25% of the run.

## Non-goals

- Vectorised PairHMM and Smith-Waterman (the Linux session).
- Removing the random-number wait in VCF mode. It stays, and it gets shorter.
- Parallelism inside assembly, Smith-Waterman or genotyping. Taken up only if a later
  measurement asks for it.
- A faster hash function (about 3% of the time).
- Any change to plain-text (`.vcf`) output or to MarkDuplicates.

## Anti-goals

- Any change in output bytes, or output that depends on thread count or timing.
- A new dependency that is not pure Rust.
- Deadlock or starvation: a worker waiting for helpers that never come.
- Memory growth: the whole genome must stay under the peak footprints measured in plans 5 and 6
  (974 MiB in VCF mode, 2,535 MiB in GVCF mode, at 10 threads), within 10%.

## Approaches considered (for the wait in VCF mode)

- **Speculative reader draws with rollback. Rejected by measurement.** The reader would draw
  without waiting, assuming unfinished regions make no QD draws, and roll back when one does.
  - QD draws are frequent: one region in 12 on Ultima chr20, one in 57 on the user's whole genome.
  - At 18 of 30 downsampled starts on Ultima chr20, and at 71 of 84 on the whole genome, a pending
    region did draw.
  - So it would roll back most of the time, and it needs a reader that can save and restore its
    whole state.
- **Separate generators for the downsampler and QD, as Parabricks does. Rejected.** It changes the
  output, and Parabricks accepts differences from GATK for this reason.
- **Jumping the generator ahead. Rejected.** `java.util.Random` can be advanced n steps cheaply, but
  n is the number of earlier QD draws, which is known only when those regions have finished.
- **Within-region parallelism. Chosen.** The wait stays but shrinks, because a heavy region is
  computed by all idle workers. It also helps GVCF mode and the tail of every run, and it works
  together with a vectorised PairHMM.

## Design

### 1. Helping with heavy regions (`read_likelihood_engine.rs`, `par.rs`)

`compute_read_likelihoods` fills a matrix of reads × haplotypes. Each cell is one independent
PairHMM computation, and it is where the time goes.

- **Split.** When a region has at least a threshold of cells, the matrix is cut into chunks of
  whole reads. Each chunk is computed on its own and written to its own cells. The threshold is the
  builder's to tune; it starts at about 20,000 cells, which is a few milliseconds of work.
- **Who computes.** The worker that owns the region publishes the chunks to a shared helper queue
  and starts on them itself.
  - A worker that would otherwise block waiting for a region job takes chunks first.
  - The owner never waits for a helper to start. It takes the next unclaimed chunk until none is
    left, then waits only for chunks that helpers have already claimed.
  - So with no idle worker the region costs what it costs today.
- **Exactness.** A cell's value does not depend on which thread computes it. Everything after the
  matrix (normalisation, filtering, realignment, genotyping) runs on the owner as today.
- **Errors and panics.** The first error in read order is the region's error, as today. A panic in
  a helper is caught and re-raised on the owner, which re-raises it in region order as `par.rs`
  already does.
- **Each thread keeps its own PairHMM scratch memory.**
- **Interface to the Linux session's work.** The Mac side defines one entry point in `pairhmm.rs`
  and the Linux side adapts to it:
  `compute_likelihoods(scratch: &mut PairHmm, haplotypes: &[&[u8]], reads: &[HmmRead], out: &mut [f64]) -> Result<(), HcError>`.
  - `out` holds one row per read, with one value per haplotype, in haplotype order.
  - Today its body is the scalar loop. The vectorised version replaces the body and may batch pairs
    inside one call.
  - Whichever branch lands second rebases onto the first.
- **How the helpers are reached.** `compute_read_likelihoods` gains a parameter for the helper
  context; a run with one thread and the tests pass "no helpers". Call sites in tests may be edited
  for this; their assertions and expected values may not.
- **One thread.** With `--RGATK_THREADS 1` nothing changes: there is no queue and no split.

### 2. The region window (`par.rs`, `run.rs`)

- Each region result reports an estimate of its size in bytes. The reader stops handing out
  regions while the waiting results exceed a budget, or a much larger count cap is reached.
- The budget starts at 512 MiB. Today's worst case in GVCF mode is about 1.2 GB.
- The budget is a soft cap: when nothing is waiting, the next result is always admitted, whatever
  its size.
- The writer pipeline's queue (part 3) has its own bound and does not count against this budget.
- The limit on regions with the workers (`pool_window`, which bounds reads in memory) is unchanged.
- The output cannot depend on the budget, because results are still consumed in region order.

### 3. The BGZF writer (`vcf_out.rs`)

Today the ordered thread encodes each record to text, compresses it and adds it to the index.

- The ordered thread hands batches of records to a writer pipeline and returns to its own work.
- The pipeline:
  1. One thread encodes records to text and cuts BGZF blocks where today's writer cuts them.
  2. Blocks are compressed on a small pool.
  3. Compressed blocks are written in order.
  4. Each record's index entry is made when its blocks' file offsets are known.
- The file and the `.tbi` are byte-identical to today's, for any number of threads.
  - Today's writer is noodles' single-threaded `bgzf::io::Writer`. The pipeline must cut blocks at
    the same sizes, compress with the same library and level, and give each record the same start
    and end virtual positions, including a record that ends exactly on a block boundary.
  - A test compares file and index bytes with that writer's on the existing goldens and on
    generated record streams that hit the boundary cases.
  - If noodles' own multithreaded writer or MarkDuplicates' gives these bytes, use it. Otherwise
    the builder writes the block cutter and offset tracker.
- Errors:
  - The check that a record's FILTER, INFO and FORMAT keys are declared in the header stays on the
    ordered thread, at the record, as today.
  - A failure inside the pipeline (encoding, compression, I/O) surfaces on the ordered thread at
    its next write or at `finish`.
  - When a run ends with an error, the pipeline is asked for its error first. It concerns an
    earlier record than anything the ordered thread is doing, so "the first error in region order
    wins" still holds.
  - The rule "no output file after a failed run" stays.
- MarkDuplicates already compresses BAM blocks on several threads. The builder reuses that code
  where it fits; it is not a requirement.

## Verification

- Every existing test and golden passes unchanged at 1, 2, 3 and 8 threads, and under the injected
  worker delays.
- New tests:
  - a heavy synthetic region gives the same matrix with 0, 1 and many helpers, and with a helper
    that fails or panics;
  - the owner finishes with no helpers available;
  - a run with a tiny window budget gives the same output;
  - BGZF and `.tbi` bytes equal the present writer's.
- Real data, record checksums against the Mac GATK outputs: UG 10 Mb, the user's chr20 and Ultima
  chr20 in VCF mode; chr20 and X non-PAR in GVCF mode. Each at 1 thread and at all threads.
- Two timing runs on the Linux machine for the targets in Goals, and one whole-genome run per mode
  on the Mac for the memory limit. The Linux runs also report peak memory at 32 threads; that
  figure is reported, not gated.
- A missed timing target does not block the merge of exact, tested code. It is reported to the
  user with the measurement, and the user decides what follows.

## Calls I made (correct me if wrong)

- The random-number wait in VCF mode stays. The measurement shows no exact way to remove it that
  pays.
- No rayon. The helper queue is built on the existing pool in `par.rs`, so one place owns every
  thread, and a worker is never both idle and unavailable.
- Only the PairHMM matrix is split. Smith-Waterman and assembly inside a region stay on one
  thread until a measurement says otherwise.
- The targets are for the Linux machine, because that is where the problem was measured.

## Left to the builder

- The chunk size, the cell threshold, and how idle workers are woken.
- The size estimate of a result and the exact budget.
- The number of compression threads and the batch size.
- The task order. The three parts are independent, so they can be three small plans or one.
