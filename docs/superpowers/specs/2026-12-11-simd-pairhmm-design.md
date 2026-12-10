# Vectorised PairHMM — design

Date: 2026-12-11. Part of the HaplotypeCaller performance plan. The Linux session builds this.
The Mac session builds the other half: idle workers share a heavy region's read × haplotype
matrix, a memory-bounded window, and a BGZF writer pipeline.

## Intent and why

`rgatk HaplotypeCaller` gives the same records as GATK. On the whole of chr20 it is slower than
GATK on x86 Linux (results doc `docs/superpowers/results/2026-12-linux.md`). One reason is
the PairHMM. On ug10mb at 32 threads, `perf` puts 73.5 % of the CPU time in
`PairHmm::final_sum_probabilities`. Its inner loop is limited by latency, not throughput. Each
deletion cell `d_cur[j]` needs `d_cur[j-1]` from the step before, so the core does one cell at a
time and most of each vector register sits empty. GATK on x86 avoids this with Intel GKL's
AVX-512 PairHMM. That kernel flushes subnormals to zero, and it is the likely source of the few
records where Linux GATK differs from the oracle.

The user wants HaplotypeCaller faster than GATK on macOS, Linux and Windows. The records must
stay bit-identical to the oracle.

## Goals

- Most of the PairHMM time goes away on x86-64 (Linux and Windows) and on arm64 (macOS).
- Every likelihood is bit-identical to today's scalar port, which is GATK's Java
  `LoglessPairHMM` in `double`.
- One binary per platform. On x86-64 the instruction set is picked at run time, so one
  Windows or Linux build runs on any x86-64 CPU.

## Non-goals

- Faster Smith-Waterman (`sw.rs`). That is the next step and gets its own short design.
- Matching GKL's output. GKL's flush-to-zero gives different numbers, and the oracle is Java.
- Single-precision (float) PairHMM.

## Anti-goals (a failure even if it is fast)

- Any likelihood that differs by even one bit from the scalar kernel, on any CPU.
- Output that depends on the CPU's instruction set, the thread count, or how reads are
  grouped into calls.
- A build that fails, or a binary that crashes with an illegal instruction, on a CPU without
  AVX2 or AVX-512.

## Constraints

- **Same operations, same order.** The arithmetic for each cell is exactly what the scalar
  loop does: the same multiplies and adds, grouped the same way. No FMA, no reassociation, no
  sums across the lanes of one pair. Subnormals are kept: no FTZ or DAZ, and the MXCSR/FPCR
  defaults are left alone. Rust never contracts `a*b+c` into an FMA, and LLVM does not
  reassociate float math without fast-math flags. The tests below check the result anyway.
- `clippy.toml` keeps its float bans. The final `log10` still goes through `rgatk_java::jmath`,
  once per pair, outside the kernel.
- The licence header of `pairhmm.rs` (the GATK files it ports) covers the new code. Any new
  file gets the same header.
- CI on ubuntu, macOS and Windows is blocking. Runtime detection has to compile and pass on
  all three.
- `unsafe` stays as small as possible. It appears only where a `#[target_feature]` function is
  called after `is_x86_feature_detected!` has said yes.

## Approaches

1. **Lanes are haplotypes for the same read (picked).** One read is run against L
   haplotypes at once, one per lane of a vector register. Each lane is its own independent
   matrix, so the per-cell arithmetic is unchanged. The `d_cur[j-1]` latency chain is now
   shared by L independent chains, which fills the pipeline. The read's per-row values (base,
   quality priors, transitions) are the same for every lane and are broadcast. Only the
   haplotype base differs per lane, which costs one compare and blend per cell. HaplotypeCaller
   already computes every read against every haplotype of the region, so there is plenty of
   batching.
2. **Anti-diagonal wavefront inside one matrix (GKL's approach).** The cells on one
   anti-diagonal don't depend on each other, so they can share a vector. This works for a
   single pair, but it needs skewed storage, special cases at the start and end of every
   diagonal, and shuffles to load the read and haplotype bases diagonally. It is much more code
   for about the same gain, because batching is never short here. Rejected.
3. **Lanes are reads for the same haplotype.** This is the mirror image of option 1. Reads in a
   region vary more in length than haplotypes do, and each lane would need its own transitions
   and priors per row, so these must be gathered instead of broadcast. More shuffling and more
   padding waste. Rejected.

## Design

### Entry point, agreed with the Mac session

```rust
pub fn compute_likelihoods(
    scratch: &mut PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead],
    out: &mut [f64],
) -> Result<(), HcError>
```

- `out` is row-major: `out[r * H + h]`, where `H = haplotypes.len()`. It must hold
  `reads.len() * H` values, otherwise the function panics.
- `HmmRead` is today's processed-read struct (bases, quals, ins_gop, del_gop, gcp). It moves
  into `pairhmm.rs` or is re-exported from it.
- `read_likelihood_engine.rs::compute_read_likelihoods` calls it once per region. The Mac's
  chunk code calls it once per chunk of whole reads. One call may cover anything from one read
  to a whole region.
- **Errors:** pairs are validated, and their results checked for NaN or > 0, in (read,
  haplotype) order. The first error returned is the one today's scalar loop would return.
  Whatever was written to `out` before an error is unspecified.
- Whoever lands first adds the function with the scalar body and moves the call site. The
  other session rebases.

### Kernel

- One generic kernel over fixed-size lane arrays, `[f64; L]`, written so LLVM autovectorises it.
  It is instantiated inside `#[target_feature]` wrappers:
  - x86-64: AVX-512F (L = 8), AVX2 (L = 4) and the SSE2 baseline (L = 2). The level is
    detected once and cached.
  - aarch64: NEON is the baseline, so there is no runtime check.
  - Other targets: the scalar loop.

  The builder may pick a larger L than the register width (for example 2 × register width) if
  that measures faster. It doesn't change the numbers.
- Storage is interleaved, `[column][lane]`, for the two rolling rows of M, I and D, held in
  `scratch`. The haplotype bases of a group are interleaved the same way, once per call.
- Per row: the transitions and the match/mismatch priors of read position `i` are broadcast.
  Per cell, `prior` is chosen per lane from `x == y || x == N || y == N`, the same rule as now.
- **Lengths differ inside a group.** The group runs to the longest haplotype, `w = max h + 1`
  columns. A shorter lane's extra columns hold padding bases. They never feed back into its
  own cells `j ≤ h_k`, because every cell depends only on columns `≤ j`. Row 0 of D starts
  per lane at `INITIAL_CONDITION / h_k`. The final sum adds `m + i` for `j = 1..=h_k`, in
  ascending `j` per lane, the same order as the scalar sum. How the sum stops at `h_k` per
  lane (a mask, adding exact zeros, or per-lane extraction) is the builder's call. Adding
  `+0.0` to a non-negative sum is exact, so it is allowed.
- **Grouping.** Haplotypes may be sorted by length before grouping, to cut padding. Results
  are written back to their original index, so `out` doesn't depend on the grouping. A last
  group with fewer than L haplotypes is padded with copies of a real haplotype, whose results
  are thrown away.
- The scalar kernel stays. It is the reference for tests and the path on other targets.

### Proof

1. The existing PairHMM tests (`crates/rgatk-hc/tests/pairhmm.rs`) still pass: constants,
   tables, the 400 Java probe cases, the 50,000-case digests, hand vectors and underflow
   cases. They are routed through `compute_likelihoods` as well as the single-pair API.
2. A new scalar-vs-vector test forces each available level (AVX-512 / AVX2 / SSE2 / NEON /
   scalar) and compares bits on generated cases. It covers lengths 1 to about 400, mixed
   haplotype lengths per group, group remainders, N bases, qualities 0 to 93 including the
   extremes, and cases that go subnormal and then underflow to zero. A short run goes in CI.
   A long run of millions of cases is run once locally, with `#[ignore]`. A level the CPU
   lacks is skipped and named in the test output.
3. Real data: the HaplotypeCaller record md5s on ug10mb, myh.chr20 and ug.chr20 still equal
   the Mac oracle's (`a3474b18…`, `890e7b68…`, `01aecab5…`) at t1 and t32.
4. Timing: ug10mb and ug.chr20 before and after, on Linux. The Mac session times arm64.

## Left to the builder

- The lane count per level, unrolling, and whether to sort haplotypes by length.
- How the forced-level test hook is exposed (for example a `#[doc(hidden)]` function).
- Whether to write the AVX-512 path with explicit intrinsics, if autovectorisation falls
  short. The arithmetic order rules above still apply.

## Order of work

1. This design (a docs PR).
2. The implementation plan.
3. The implementation PR. It adds `compute_likelihoods` if the Mac hasn't landed it yet, then the
   kernel, the dispatch and the tests.
4. The timing numbers go in a follow-up to the Linux results doc.
