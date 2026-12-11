# Vectorised PairHMM Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Make `pairhmm::compute_likelihoods` run several haplotypes of one read at once in
vector lanes, bit-identical to the scalar `LoglessPairHMM` port, with run-time instruction-set
dispatch on x86-64 and NEON on arm64.

**Architecture:** Each read is prepared once (validation, transitions, priors per row). Then its
haplotypes, sorted by length and grouped L at a time, go through one generic kernel over
`[f64; L]` lanes. LLVM autovectorises the kernel inside `#[target_feature]` wrappers. Each lane is
an independent matrix with the scalar per-cell arithmetic, so the results don't change.

**Tech Stack:** Rust 1.99+ (Mac) / 1.100 (Linux), `std::arch` feature detection, no new crates.

**Spec:** `docs/superpowers/specs/2026-12-11-simd-pairhmm-design.md`

## Global Constraints

- The per-cell arithmetic is the scalar loop's exactly: `prior * ((m*MM + i*IM) + d*IM)`,
  `m*MI + i*II`, `m*MD + d*DD`. No FMA, no reassociation, no sums across the lanes of one pair.
- Subnormals are kept. Never touch MXCSR or FPCR. Never add `"fma"` to a `target_feature` list.
- No `f64::mul_add`, `ln`, `log10` and so on (the `clippy.toml` bans). The final `log10` stays on
  `rgatk_java::jmath::log10`, once per pair, outside the kernel.
- New files carry the same licence header as `crates/rgatk-hc/src/pairhmm.rs` line 1.
- `unsafe` appears only at the calls into `#[target_feature]` functions, each with a
  `// SAFETY:` line naming the feature check that guards it.
- CI (ubuntu, macOS, Windows) runs `cargo fmt --all --check`,
  `cargo clippy --workspace --all-targets -- -D warnings` and `cargo test --workspace`. All
  three must pass.
- Files in this session's area: `crates/rgatk-hc/src/pairhmm.rs`, the new
  `crates/rgatk-hc/src/pairhmm/` directory, `read_likelihood_engine.rs`, and
  `crates/rgatk-hc/tests/pairhmm*.rs`. Don't edit other `crates/rgatk-hc/src/**` files. They
  belong to the Mac session.
- Private data stays local. Committed docs hold aggregate numbers and md5s only.

## Review Focus

1. **A padding lane that overflows.** A zero-length haplotype gets row-0 D = `+Inf`, and its
   padding columns go Inf/NaN. The real result is still `-Infinity`, and the other lanes are
   untouched. Pinned by `padding_lane_inf_nan_does_not_leak` (Task 2). An implementation that
   multiplies the final sum by a 0/1 mask fails it.
2. **The first error when a later read or pair fails.** The error string must equal the one
   the pairwise loop gives, including a "> 0" result error after earlier valid pairs. Pinned by
   `first_error_matches_pairwise_loop` (Task 1).
3. **No haplotypes, or no reads.** Returns `Ok(())` without validating reads, like today's
   loop, which never touches a read when H = 0. Pinned by `no_haplotypes_validates_nothing`
   (Task 1).
4. **H not a multiple of L, and H = 1.** Leftover groups are padded with copies of a real
   haplotype. Pinned by the generator in `every_level_matches_pairwise_loop` (H from 0 to 19)
   and by the H = 1 probe and digest runs (Task 2).
5. **A CPU without AVX-512 or AVX2 (most Windows laptops, older CI hosts).** The dispatcher must
   never pick a level the CPU lacks. Pinned by `best_level_is_available` (Task 3). Levels the CPU
   lacks are skipped and named in the test output.

---

### Task 0: Start from `main` with the entry point

The Mac session lands `compute_likelihoods` with the scalar body on `main`. In the same commit,
`HmmRead` is re-exported from `pairhmm.rs` (the struct stays in `read_likelihood_engine.rs`), the
call site is switched to one call per region, and a test checks that a chunked call equals a
whole call. The Mac will say which commit it is.

- [ ] **Step 1:** In `/home/teemu/sorsa/rgatk-wt`: `git fetch origin && git checkout -b simd-pairhmm origin/main`.
  Check that `grep -n "pub fn compute_likelihoods" crates/rgatk-hc/src/pairhmm.rs` matches.
- [ ] **Step 2:** If it isn't on `main` yet, add it yourself first, with the signature below,
  the scalar body, and the chunked-equals-whole test. Then tell the Mac session
  (`bridge:session_01Pv2N6GR8vWjrCyHy5qTc72`) that it is on your branch, so they rebase.

```rust
pub fn compute_likelihoods(
    scratch: &mut PairHmm,
    haplotypes: &[&[u8]],
    reads: &[HmmRead],
    out: &mut [f64], // out[r * haplotypes.len() + h]
) -> Result<(), HcError>
```

### Task 1: Prepare each read once; scalar body on top of it

**Files:**
- Modify: `crates/rgatk-hc/src/pairhmm.rs` (split `final_sum_probabilities`; rewrite the `compute_likelihoods` body)
- Create: `crates/rgatk-hc/tests/pairhmm_lanes.rs`

**Interfaces:**
- Consumes: `compute_likelihoods` and `HmmRead` from Task 0.
- Produces, all private to `pairhmm.rs` and its child module:
  - `#[derive(Clone, Copy)] struct Row { tr: [f64; 6], base: u8, match_prior: f64, mismatch_prior: f64 }`
  - `fn prepare_read(read: &[u8], quals: &[u8], ins_gop: &[u8], del_gop: &[u8], gcp: &[u8], rows: &mut Vec<Row>) -> Result<(), HcError>`.
    It has today's validation: the four length checks in today's order and message, then per
    position the ins/del/gcp sign checks. Then the transitions and the priors
    (`match_prior = prob[q]`, `mismatch_prior = err[q] / TRISTATE_CORRECTION`).
  - `fn scalar_sum(rows: &[Row], hap: &[u8], bufs: &mut ScalarBufs) -> f64`. This is today's
    matrix pass and final sum, unchanged. `ScalarBufs` holds the six rolling rows that are now
    fields of `PairHmm`.
  - `fn finish(sum: f64, hap: &[u8], read: &[u8]) -> Result<f64, HcError>`. This is today's
    `log10 − INITIAL_CONDITION_LOG10` and the NaN / `> 0` check with today's message.
  - `PairHmm` holds `rows: Vec<Row>` and `ScalarBufs` (plus the lane buffers in Task 2).
  - `final_sum_probabilities` = `prepare_read` + `scalar_sum`, and
    `compute_read_likelihood_given_haplotype_log10` = that + `finish`. Their public signatures
    don't change.
- The `compute_likelihoods` body: if `haplotypes` is empty, return `Ok(())`. Otherwise, per read,
  call `prepare_read` once, then for each `h` in order `out[r*H + h] = finish(scalar_sum(..), hap, read)?`.
  It keeps `assert_eq!(out.len(), reads.len() * haplotypes.len())`.

- [ ] **Step 1: Write the tests in `crates/rgatk-hc/tests/pairhmm_lanes.rs`** (`mod common;` as in `tests/pairhmm.rs`)

```rust
/// The pairwise loop, read-major: the reference every test compares against.
fn pairwise(haps: &[&[u8]], reads: &[HmmRead]) -> Result<Vec<f64>, String> {
    let mut hmm = PairHmm::new();
    let mut v = Vec::new();
    for r in reads { for h in haps {
        v.push(hmm.compute_read_likelihood_given_haplotype_log10(h, &r.bases, &r.quals, &r.ins_gop, &r.del_gop, &r.gcp)
            .map_err(|e| e.to_string())?);
    } }
    Ok(v)
}
/// Bits equal (f64::to_bits), or both Err with the same string.
fn assert_same(got: Result<Vec<f64>, String>, want: Result<Vec<f64>, String>, ctx: &str);
```

  - `first_error_matches_pairwise_loop`. Case (a): reads `[ok, ok-but-quals-one-short]` with
    3 haplotypes. Case (b): reads `[ok, overflow]` with haplotypes `[50 random bases, b"AAAAAAAAAA"]`,
    where overflow = 10 × `A`, quals 40, ins_gop = del_gop = 0, gcp 40. Today this gives
    "PairHMM Log Probability cannot be greater than 0" (checked, sum 8.53e307). Case (c): a read
    with a negative (≥ 128) `del_gop` byte at position 3. Each case:
    `assert_same(call(compute_likelihoods), pairwise(..))`.
  - `no_haplotypes_validates_nothing`: an invalid read (quals one short) with `haplotypes = &[]`
    gives `Ok(())`, and `out` is empty.
  - `zero_length_haplotype_and_read`: haplotypes `[b"", b"ACGT"]` with reads of length 0 and
    length 5. Must match `pairwise` (`-Infinity` where the sum is 0).
  - `#[should_panic] wrong_out_length_panics`: 2 reads × 2 haplotypes with `out.len() == 3`.

- [ ] **Step 2: Run** `cargo test -p rgatk-hc --test pairhmm_lanes`. Expected: these pass
  against the Task 0 body too, except anything the Task 0 body gets wrong. Record which, if
  any, fail.
- [ ] **Step 3: Do the split described in Interfaces.** It is a pure move of code. The
  arithmetic lines don't change.
- [ ] **Step 4: Run** `cargo test -p rgatk-hc --test pairhmm --test pairhmm_lanes --test read_likelihoods`.
  Expected: all pass. The 400 probe cases and the 50,000-case digest must be unchanged.
- [ ] **Step 5: Commit** `refactor(hc): prepare each PairHMM read once per call`.

### Task 2: The lane kernel at the baseline level

**Files:**
- Create: `crates/rgatk-hc/src/pairhmm/lanes.rs` (`mod lanes;` in `pairhmm.rs`)
- Modify: `crates/rgatk-hc/src/pairhmm.rs` (`Level`, the hook, dispatch)
- Modify: `crates/rgatk-hc/tests/pairhmm_lanes.rs`, `crates/rgatk-hc/tests/pairhmm.rs`

**Interfaces:**
- Consumes: `Row`, `prepare_read`, `finish` from Task 1.
- Produces:
  - `pub enum Level { Scalar, Sse2, Avx2, Avx512, Neon }` (`Debug, Clone, Copy, PartialEq, Eq`).
  - `#[doc(hidden)] pub fn available_levels() -> &'static [Level]` (detected once, worst first). `Scalar` is always in it, plus
    `Sse2` on `x86_64` and `Neon` on `aarch64` (Task 3 adds `Avx2`/`Avx512`).
  - `#[doc(hidden)] pub fn compute_likelihoods_at(level: Level, scratch: &mut PairHmm, haplotypes: &[&[u8]], reads: &[HmmRead], out: &mut [f64]) -> Result<(), HcError>`.
    It panics if `level` isn't in `available_levels()`. `Scalar` is the Task 1 body.
  - `compute_likelihoods` calls `compute_likelihoods_at(best_level(), ..)`, where
    `fn best_level() -> Level` is `Sse2` / `Neon` / `Scalar` for now.
  - In `lanes.rs`: `#[inline(always)] pub(super) fn lane_sums<const L: usize>(rows: &[Row], haps: &[[u8; L]], lens: [usize; L], bufs: &mut LaneBufs) -> [f64; L]`.
    `haps[j-1][k]` is lane k's base at column j. `haps.len()` = the longest length in the group.
  - `LaneBufs` holds six `Vec<f64>` of `w * L` values, viewed as `[[f64; L]]` (for example with
    `as_chunks_mut::<L>()`). It is owned by `PairHmm`.
  - Lane counts: `Sse2` and `Neon` use L = 2 (Task 4 may change this).

- **Kernel rules:**
  - Row 0 of D in lane k is `INITIAL_CONDITION / lens[k] as f64` in every column, as in the
    scalar code (Inf when `lens[k] == 0`).
  - Column 0 of every row is 0.
  - The prior is chosen per lane with today's rule `x == y || x == b'N' || y == b'N'`.
  - The final sum per lane adds `m[j][k] + i[j][k]` for `j = 1..=lens[k]` in ascending `j`. Do
    it by selecting (or adding an exact `0.0`) for `j > lens[k]`, never by multiplying by a mask.
- **Grouping (per call, in `compute_likelihoods_at`):**
  - Stable-sort the haplotype indexes by length, then chunk them into L.
  - Pad a short last chunk with copies of its last real index. Padding results are discarded.
  - Interleave each chunk's bases once per call, padding the shorter lanes with `b'A'`.
  - Per read: `prepare_read` once, run every group, put each real lane's sum into
    `out[r*H + h]`, then for `h` in `0..H` in order replace it with `finish(sum, hap_h, read)?`.
  - If H = 0, return `Ok(())` before preparing anything.

- [ ] **Step 1: Write the tests** in `tests/pairhmm_lanes.rs`:
  - A generator `gen_batch(g: &mut XorShift64) -> (Vec<Vec<u8>>, Vec<HmmRead>)`:
    - 1 to 4 reads, of length 1 to 300;
    - H from 0 to 19 haplotypes, each of length 0 to 400 (half the batches with lengths within
      ±3 of each other, half spread widely);
    - 1 % N bases;
    - quals drawn from {0, 1, 6..60, 93}, ins/del GOP 6 to 45, gcp 10 (sometimes 25 to 45);
    - in 1 batch out of 20, one read from the overflow recipe in Task 1.
  - `every_level_matches_pairwise_loop`: 300 batches from `SEED`. For each level in
    `available_levels()`, `assert_same(compute_likelihoods_at(level, ..), pairwise(..))`. Print
    the levels that were tested.
  - `#[ignore] every_level_matches_pairwise_loop_long`: the same with 100,000 batches.
  - `padding_lane_inf_nan_does_not_leak`: haplotypes `[b"", 60 random bases, 3 random bases]`
    and 3 reads of 40 bases each, every level. Equals `pairwise`. Add an assert that the
    zero-length haplotype's result is `-Infinity`.
  - `results_do_not_depend_on_grouping`: every level. One batch with 9 haplotypes and 4 reads,
    computed (a) whole, (b) one read per call, and (c) with the haplotypes reversed (then `out`
    un-permuted). All three are bit-identical.
  - In `tests/pairhmm.rs`: `probe_and_digest_at_every_level`. For each level, run the 400 probe
    cases (H = 1, one read per call) and check them against the probe's Java results, then the
    50,000-case digest with H = 1 per case against `pairhmm_digests.tsv`.
- [ ] **Step 2: Run** `cargo test -p rgatk-hc --test pairhmm_lanes --test pairhmm`. Expected:
  they fail to compile (`Level` and `compute_likelihoods_at` don't exist yet).
- [ ] **Step 3: Implement** `lanes.rs`, the grouping, `Level`, `available_levels`,
  `compute_likelihoods_at` and `best_level`, as specified above.
- [ ] **Step 4: Run** `cargo test -p rgatk-hc --test pairhmm_lanes --test pairhmm --test read_likelihoods`
  and `cargo clippy --workspace --all-targets -- -D warnings`. Expected: all pass.
- [ ] **Step 5: Run the long test once:** `cargo test --release -p rgatk-hc --test pairhmm_lanes -- --ignored`.
  Expected: pass. Note the time in the commit message.
- [ ] **Step 6: Commit** `feat(hc): PairHMM lanes kernel (haplotypes of one read per vector)`.

### Task 3: AVX2 and AVX-512 with run-time detection

**Files:**
- Modify: `crates/rgatk-hc/src/pairhmm/lanes.rs`, `crates/rgatk-hc/src/pairhmm.rs`
- Modify: `crates/rgatk-hc/tests/pairhmm_lanes.rs`

**Interfaces:**
- Consumes: `lane_sums::<L>` from Task 2.
- Produces:
  - In `lanes.rs`, under `#[cfg(target_arch = "x86_64")]`:
    - `#[target_feature(enable = "avx2")] pub(super) unsafe fn lane_sums_avx2(..) -> [f64; 4]`
    - `#[target_feature(enable = "avx512f")] pub(super) unsafe fn lane_sums_avx512(..) -> [f64; 8]`

    Each one only calls `lane_sums::<L>`. The `#[inline(always)]` on `lane_sums` makes it
    compile under the wrapper's features.
  - `available_levels()` adds `Avx2` when `is_x86_feature_detected!("avx2")`, and `Avx512` when
    `is_x86_feature_detected!("avx512f")`.
  - `best_level()` picks `Avx512` > `Avx2` > `Sse2` on x86-64, `Neon` on aarch64, else `Scalar`.
    It is cached in a `OnceLock<Level>`.

- [ ] **Step 1: Write the test** `best_level_is_available`: `available_levels()` contains the
  level `compute_likelihoods` uses (expose it as `#[doc(hidden)] pub fn default_level() -> Level`).
  On x86-64, `Avx2` is listed only when `is_x86_feature_detected!("avx2")`, and likewise for
  `avx512f`.
- [ ] **Step 2: Run** `cargo test -p rgatk-hc --test pairhmm_lanes best_level`. Expected: it
  fails to compile (`default_level` doesn't exist).
- [ ] **Step 3: Implement** the wrappers, detection and dispatch. Every call has
  `// SAFETY: Level::AvxN is only in available_levels() when is_x86_feature_detected!(..) said yes`.
- [ ] **Step 4: Run** `cargo test -p rgatk-hc --test pairhmm_lanes --test pairhmm`. Expected: all
  pass, and the printed tested levels on this Zen 5 include `Avx2` and `Avx512`.
- [ ] **Step 5: Check the generated code:** `cargo build --release -p rgatk && objdump -d --demangle --no-show-raw-insn target/release/rgatk | awk '/lane_sums_avx512/{p=1} p&&/^$/{p=0} p' | grep -cE 'zmm'`
  should be > 0; the same command with `lane_sums_avx2` and `ymm` should also be > 0. Also
  `grep -cE 'vfmadd|vfmsub'` on both should be 0. If a count is 0, the kernel didn't
  vectorise. Restructure the loop (lane-wise loops over `0..L` on `[f64; L]` values) until it
  does. Don't use intrinsics unless the restructuring fails, and say so in the commit message.
- [ ] **Step 6: Run the long test:** `cargo test --release -p rgatk-hc --test pairhmm_lanes -- --ignored`. Expected: pass.
- [ ] **Step 7: Commit** `feat(hc): AVX2/AVX-512 PairHMM lanes with run-time detection`.

### Task 4: Lane counts, real-data gates, timing, PR

**Files:**
- Modify: `crates/rgatk-hc/src/pairhmm.rs` and `pairhmm/lanes.rs` (lane counts only)
- Modify: `docs/superpowers/results/2026-12-linux.md` (a short "Vectorised PairHMM" subsection)

- [ ] **Step 1: Try lane counts.** For AVX-512, try 8 and 16; for AVX2, 4 and 8; for SSE2, 2
  and 4 (force them by temporarily changing `best_level`). Build in release each time and run
  ug10mb at t32 from the main tree:

```bash
cd /home/teemu/sorsa/rgatk
/usr/bin/time -f "%e %U %S %M" -o /tmp/claude-1000/s/494988074462/scratchpad/lane.time \
  /home/teemu/sorsa/rgatk-wt/target/release/rgatk HaplotypeCaller \
  -R data/ref/Homo_sapiens_assembly38.fasta -I data/ug_chr20_10mb.sorted.bam \
  -L data/hc/regions/ug10mb/regions.bed --sample-ploidy 2 \
  -O /tmp/claude-1000/s/494988074462/scratchpad/lane.vcf.gz --RGATK_THREADS 32
gzip -dc /tmp/claude-1000/s/494988074462/scratchpad/lane.vcf.gz | grep -v '^#' | md5sum
```

  Expected: the md5 starts with `a3474b18` every time. Keep the fastest count per level, and put
  the timings in the commit message. Before this change, the time was 40.72 s (glibc, t32).
- [ ] **Step 2: Run the gates** (record md5s) at t1 and t32, with the same command shape:
  - ug10mb: `data/ug_chr20_10mb.sorted.bam`, GRCh38, `-L data/hc/regions/ug10mb/regions.bed`,
    ploidy 2. Want `a3474b1844c06e97f7d3f81c07d524bb`.
  - myh.chr20: `/home/teemu/Downloads/MyHeritage_full_sequencing.cram`,
    `data/hc/ref37/hs37d5.fa`, `-L 20`, ploidy 2. Want `890e7b687b92c2879d87088e28b632fe`.
  - ug.chr20: `data/ug_chr20.sorted.bam`, GRCh38, `-L chr20`, ploidy 2. Want
    `01aecab5833825f5513ae218fb23f753`. The t1 run took 7,834 s before this change, so run it
    in the background.

  Expected: all six md5s match. Any mismatch stops the PR. Debug it with
  superpowers:systematic-debugging against `compute_likelihoods_at(Level::Scalar, ..)`.
- [ ] **Step 3: Write it up.** Add the before/after wall and CPU times to the results doc (the
  earlier numbers are in its HaplotypeCaller table), plus the md5 match lines and the
  per-level lane counts. Aggregate numbers only.
- [ ] **Step 4: Run** `cargo fmt --all --check && cargo clippy --workspace --all-targets -- -D warnings && cargo test --workspace`.
  Expected: all pass.
- [ ] **Step 5: Commit, push, open the PR, and tell the Mac session.** Commit the results doc.
  Push `simd-pairhmm`. Open the PR against `main` and include this plan file in it. Send the Mac
  session the PR number and ask for arm64 timing (NEON level) on their side. Wait for CI to be
  green on all three OSes.
