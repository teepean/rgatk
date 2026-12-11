# Vectorised Smith-Waterman — design

Date: 2026-12-11. The second half of the Linux session's part of the HaplotypeCaller performance
plan, after the vectorised PairHMM (`2026-12-11-simd-pairhmm-design.md`, PR #9).

## Intent and why

With the vectorised PairHMM, `perf` on the Ultima 10 Mb at 32 threads puts 32.9 % of the CPU in
the PairHMM kernel and **27.9 % in `sw::align`**. GATK's Java Smith-Waterman (the oracle; GKL's
AVX-512 aligner is not used) is now the second-largest cost.

An instrumented run on the same data counted the cells per caller (ref length + 1 times alt
length + 1, full alignments only):

| Caller (parameters, overhang) | Calls | Cells | Mean cells |
|---|---:|---:|---:|
| haplotype to reference (`NEW_SW_PARAMETERS`, soft-clip) | 130,300 | 18.1 G | 139,068 |
| read to best haplotype (`ALIGNMENT_TO_BEST_HAPLOTYPE`, soft-clip) | 99,068 | 2.5 G | 25,167 |
| dangling ends (`STANDARD_NGS`, leading indel) | 9,726 | 0.03 G | 2,735 |

The read-to-haplotype caller also returned 841,415 times through the exact-match shortcut. So
one alignment of a few hundred by a few hundred cells is the common case. The work is in the
cell loop, not in the call overhead.

## Goals, non-goals, anti-goals

- **Goal:** most of the Smith-Waterman time goes away, on x86-64 (Linux and Windows) and arm64.
  Every CIGAR and offset stays identical to `SmithWatermanJavaAligner`.
- **Non-goals:**
  - changes to the callers (assembler, realigner, dangling-end recovery, which are the Mac
    session's files);
  - GKL's aligner, which gives different alignments.
- **Anti-goals:**
  - any alignment that differs from the scalar code, on any CPU;
  - output that depends on the instruction set or on threads;
  - a binary that needs AVX2 or AVX-512 to start.

## Constraints

- `i32` arithmetic with Java's wrapping `int` semantics, as now.
- The tie order stays: diagonal, then right (insertion), then down (deletion).
- `max(MATRIX_MIN_CUTOFF, step)`, the gap-length counters, and the edge initialisation for the
  `Indel` / `LeadingIndel` overhangs all stay exactly as they are.
- `unsafe` only at calls into `#[target_feature]` kernels, after run-time detection (as in
  `pairhmm/lanes.rs`).
- The licence header of `sw.rs` covers the new code. Windows CI is blocking.

## Approaches

1. **Anti-diagonals inside one alignment (picked).** Cell `(i, j)` needs:
   - `(i-1, j-1)`, the diagonal;
   - `(i-1, j)`, the vertical gap state of column `j`;
   - `(i, j-1)`, the horizontal gap state of row `i`.

   All of these lie on the two previous anti-diagonals. So every cell of one anti-diagonal is
   independent of the others, and a vector of them computes exactly what the scalar loop
   computes, cell by cell. Scores are integers, so there is no rounding to keep in order.
   Everything stays inside `sw.rs`, and every caller benefits.
2. **Lanes are haplotypes against the same reference**, like the PairHMM. This only pays if the
   assembler hands over a batch. Today `find_best_paths` aligns one path at a time, inside a loop
   that skips duplicates and retries with the indel strategy. Batching would mean restructuring a
   Mac-owned file and aligning some paths speculatively. Rejected for now. It could follow if
   approach 1 falls short.
3. **Farrar's striped layout.** The fastest known SW layout, but its lazy-F correction pass
   recomputes horizontal gaps after the fact. Keeping GATK's per-cell gap lengths and
   tie-breaking exact through that pass is fragile. Rejected.

## Design

- **Storage.**
  - Three rolling anti-diagonals of scores, plus the vertical and horizontal gap scores and gap
    lengths of the last diagonal, indexed by row `i`, so the neighbours are at offsets `i` and
    `i - 1`.
  - The alternate's bases are stored reversed, so that `alt[j-1] = alt[d-i-1]` is contiguous in
    `i`.
  - `btrack` is kept for the traceback. Its layout (row-major by scatter, or diagonal-major with
    an index function used by `calculate_cigar`) is the builder's call.
  - Scores are only read later on the last row and the last column, so the full score matrix
    need not be stored. Those two lines are recorded as they are computed.
- **Edges.** Row 0 and column 0 hold today's values: zero, or the gap-penalty ramps for
  `Indel` / `LeadingIndel`. The gap states start at `i32::MIN / 2` with length 0, as now.
- **Kernel.**
  - One generic kernel over `[i32; L]` chunks of a diagonal, autovectorised inside
    `#[target_feature]` wrappers: AVX-512F (L = 16) and AVX2 (L = 8) on x86-64, NEON (L = 4) on
    aarch64, and the scalar loop elsewhere.
  - *As built:* the SSE2 level keeps the row-major loop. SSE2 has no 32-bit signed max or blend
    (SSE4.1), and the diagonal kernel measured slower there. AVX-512 needs only `avx512f`, not
    `avx512bw` (Knights Landing has F without BW).
  - The cell function is the scalar loop's body, written branch-free: compares and selects.
  - The diagonal's ragged ends are handled by padding, or by a scalar head and tail.
- **Dispatch.** Detected once, as for the PairHMM. A hidden `align_at(level, ...)` lets tests force
  a level. The level enum and the detection can be shared with `pairhmm`, or copied; the builder
  decides.
- **Unchanged:** the exact-match shortcut, `calculate_cigar`'s logic, the error for an empty
  sequence, and the public `align` signature.

## Proof

1. The existing `tests/sw.rs` passes at every level: the GATK unit cases, the explicit values in
   `sw_values.tsv`, and the GATK digests over generated inputs (`sw_digests.tsv`,
   `calculate_cigar` and left-align digests).
2. A new test compares every level against the scalar `align`, field for field (CIGAR and
   offset):
   - generated pairs of 1 to 1,200 bases (near-identical, with indels, and unrelated);
   - all four parameter sets and all four overhangs;
   - lengths around the vector widths.

   300 pairs run in CI; a long `#[ignore]` run covers 100,000.
3. Real data: the records MD5 on Ultima 10 Mb, user CRAM chr20 and Ultima chr20 still equal the
   macOS oracle (`a3474b18…`, `890e7b68…`, `01aecab5…`) at 1 and 32 threads.
4. Timing: the same runs, before and after, added to the Linux results doc.

## Left to the builder

The `btrack` layout, the ragged-end handling, the lane counts after measuring, and whether the
level detection is shared with `pairhmm`.
