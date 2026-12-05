> **Superseded in part by plan 1b (docs/superpowers/plans/2026-12-05-hc-plan1b-licence-clean.md): the OpenJDK-derived implementations this plan describes were replaced by clean ones; do not follow its 'port from OpenJDK/JDK source' instructions.**

# HaplotypeCaller Plan 1: Java compatibility layer — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Extend `crates/rgatk-java` with bit-exact Rust ports of every Java, Apache Commons Math 3.5 and htsjdk numeric/ordering/printing behaviour that GATK 4.6.2.0 HaplotypeCaller (normal mode, VCF output) lets reach its output on macOS arm64.

**Architecture:** Five new modules in the existing `rgatk-java` crate (no HaplotypeCaller knowledge): `jmath` (fdlibm `StrictMath` functions and `java.lang.Math` semantics), `random` (`java.util.Random`), `commons_math` (the reached Commons Math 3.5 routines), `hash_order` (generic `java.util.HashMap` iteration order), `jformat` (`Double.toString`, `String.format` `%.Nf`/`%.Ne`, htsjdk VCF number formatting). Each is tested against values produced by the oracle JVM through one jshell fixture script; large input sets are compared by digest so the repo stays small.

**Tech Stack:** Rust (workspace edition 2021, no new dependencies), JDK 17 `jshell` (`/opt/homebrew/opt/openjdk@17/bin/jshell`) with the GATK 4.6.2.0 jar on the class path as the oracle.

**Spec:** `docs/superpowers/specs/2026-12-05-haplotypecaller-design.md` (section "Java compatibility layer"). Recon: `docs/superpowers/research/2026-12-05-haplotypecaller/` (`normal-mode-pairhmm.md` §5 for fdlibm, `likelihood-genotyping.md` §4–5 for formatting and Commons Math).

## Global Constraints

- Truth is the oracle JVM on this Mac: JDK 17.0.21 arm64 (`/opt/homebrew/opt/openjdk@17`), GATK jar `oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar` (bundles Commons Math **3.5** and htsjdk **4.2.0**). jshell is always run with `-J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US`, as `scripts/oracle/java-fixtures.jsh` is.
- Bit-exact: every `f64` result equals the JVM's raw bits (NaN compared as "both NaN"); every string equals byte for byte.
- Pure Rust, no C/FFI, no new crate dependencies. Rust's `f64` transcendental methods (`ln`, `log10`, `log2`, `exp`, `exp_m1`, `ln_1p`, `powf`, `powi`, `sin`…, `mul_add`) are forbidden in `rgatk-java` outside tests; `+ - * /`, `sqrt`, `abs`, `floor`, `ceil`, `to_bits`/`from_bits`, `as` casts are allowed (IEEE-exact, same as Java). No FMA, no `-ffast-math`-style shortcuts.
- Sources to port from (read, transliterate, cite the source file and line in a comment on each function):
  - fdlibm: OpenJDK 17 `src/java.base/share/native/libfdlibm/` (`e_log.c`, `e_log10.c`, `e_exp.c`, `e_pow.c`, `s_log1p.c`) and `src/java.base/share/classes/java/lang/FdLibm.java`, fetched from `https://github.com/openjdk/jdk17u` (tag `jdk-17.0.13+11` or later) into git-ignored `reference/openjdk17/`. JDK classes (`java/util/Random.java`, `java/util/HashMap.java`, `jdk/internal/math/FloatingDecimal.java`, `jdk/internal/math/FormattedFloatingDecimal.java`, `java/util/Formatter.java`, `java/lang/Math.java`): `/opt/homebrew/opt/openjdk@17/libexec/openjdk.jdk/Contents/Home/lib/src.zip`.
  - Commons Math 3.5: `reference/commons-math3/src/` (already unpacked).
  - htsjdk 4.2.0: `reference/htsjdk/` (`htsjdk/variant/vcf/VCFEncoder.java`).
- Fixture generation: one script, `scripts/oracle/java-fixtures-hc.jsh`, writes everything under `crates/rgatk-java/tests/data/hc/`; each task adds its own section. Committed fixtures total ≤ 6 MB for this plan.
- Bulk comparisons use the shared input generator and digest (defined in Task 1) on both sides.
- Existing public API of `rgatk-java` (`format_metric_double`, `format_metric_long`, `string_hash_code`, `java_utf16_cmp`, `hash_set_iteration_order`, `positive_four_digit_base36`) keeps its behaviour; its tests keep passing.
- Shell safety: never `rm -rf` an unguarded variable path. Use fresh `mktemp -d` directories (no rm), or the guarded `"${S:?}/${x:?}"` form. Never retry a blocked command as written.
- Every task ends with `cargo test -p rgatk-java` and `cargo clippy -p rgatk-java --all-targets -- -D warnings` clean, and a commit ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **Special inputs to math functions** (±0, subnormals, ±∞, NaN, 1.0, exact powers of 10, `pow` with negative base and integral/non-integral exponent, `pow(x, ±0.5)`, huge exponents) — Java's results, not IEEE folklore. Pinned by Task 1's specials table.
2. **`Random.nextInt(bound)` for non-power-of-two bounds** (the rejection loop) and **`nextGaussian`'s cached second value** across interleaved calls of other methods. Pinned by Task 2's interleaved-sequence test.
3. **HashMap growth and removal**: items inserted after one or more resizes, removals followed by inserts, re-inserting an existing key, bins that reach 8 entries in a table below 64 (Java resizes instead of treeifying). Pinned by Task 4's crafted-collision fixtures.
4. **Rounding at the printed digit**: `%.2f`/`%.3f`/`%.3e` at x.xx5-style ties where `FloatingDecimal`'s digits are not the shortest, negatives, `-0.0`, values that round up to the next power of ten (`9.995` → `10.00`, `9.9995e-5` → `1.000e-04`), and `Double.toString` switching to E-notation below 1e-3 and at or above 1e7. Pinned by Task 5's targeted cases.
5. **Commons Math distributions at their edges**: `HypergeometricDistribution.logProbability` outside the support and at its ends, `NormalDistribution` CDF far in the tails (|x| > 40 sd) and inverse CDF at p = 0, 1 and near them, `Gamma.digamma` for small and large arguments (the 1e-5 and 49 branches), `logGamma` across its branches. Pinned by Task 3's grids.

---

### Task 1: `jmath` — fdlibm `StrictMath` functions and `java.lang.Math` semantics, plus the fixture harness

**Files:**
- Create: `crates/rgatk-java/src/jmath.rs`, `crates/rgatk-java/clippy.toml`, `crates/rgatk-java/tests/common/mod.rs`, `crates/rgatk-java/tests/jmath.rs`, `scripts/oracle/java-fixtures-hc.jsh`, `crates/rgatk-java/tests/data/hc/jmath_specials.tsv`, `crates/rgatk-java/tests/data/hc/jmath_digests.tsv`
- Modify: `crates/rgatk-java/src/lib.rs`

**Interfaces:**
- Produces (module `rgatk_java::jmath`, all `pub fn`, each bit-identical to the named Java method on the oracle JVM):
  - `log(x: f64) -> f64` (`StrictMath.log`), `log10(x: f64) -> f64`, `exp(x: f64) -> f64`, `pow(x: f64, y: f64) -> f64`, `log1p(x: f64) -> f64`
  - `round(x: f64) -> i64` (`Math.round(double)`), `max(a: f64, b: f64) -> f64` and `min(a: f64, b: f64) -> f64` (`Math.max/min(double,double)`: NaN if either is NaN; `max(-0.0, 0.0) == 0.0`, `min(-0.0, 0.0) == -0.0`)
- Produces (test support, `tests/common/mod.rs`, used by every later task's tests):
  - `struct XorShift64(u64)` with `fn new(seed: u64) -> Self` and `fn next_u64(&mut self) -> u64`: state `s`; `s ^= s << 13; s ^= s >> 7; s ^= s << 17;` return `s` (logical shifts; Java uses `<<`, `>>>`, `<<` on `long`). Seed `0x9E3779B97F4A7C15` unless a section says otherwise.
  - `struct Fnv64(u64)` with `fn new() -> Self` (offset basis `0xcbf29ce484222325`), `fn bytes(&mut self, b: &[u8])` (prime `0x100000001b3`), `fn f64(&mut self, v: f64)` (canonical NaN `0x7ff8000000000000` if NaN, else raw bits, 8 bytes little-endian), `fn i64(&mut self, v: i64)` (8 bytes LE), `fn str(&mut self, s: &str)` (UTF-8 bytes then a `0x0A`), `fn finish(&self) -> u64`.
  - `fn fixture(name: &str) -> String` reading `tests/data/hc/<name>`.

- [ ] **Step 1: Fetch fdlibm sources.** Download the five C files and `FdLibm.java` listed in Global Constraints from `openjdk/jdk17u` into `reference/openjdk17/` (git-ignored by `/reference/`). Unzip the JDK classes needed by later tasks from `src.zip` into `reference/openjdk17/classes/`.

- [ ] **Step 2: Write the fixture script section.** Create `scripts/oracle/java-fixtures-hc.jsh` (header comment with the run command, like `java-fixtures.jsh`) with Java versions of `XorShift64` and `Fnv64` exactly as specified above, then a `jmath` section writing:
  - `jmath_specials.tsv`: one line per (function, input) — `fn\tin1_hex\t[in2_hex]\tout_hex` — for: ±0, ±min subnormal, ±max subnormal, ±`Double.MIN_NORMAL`, ±1, ±`Double.MAX_VALUE`, ±∞, NaN, every `10^k` for k in −330..=310, `1 ± ulp`, and for `pow`: bases {−8, −2, −1, −0.5, 0.5, 2, 10, ∞, −∞, NaN, ±0} × exponents {−3, −2.5, −1, −0.5, 0, 0.5, 1, 2, 3, 1e10, −1e10, ±∞, NaN, 2^53, 2^53+2}. `round` and `max`/`min` also get NaN, ±0, ±0.5, ±1.5, ±2.5, `0.49999999999999994`, ±2^52 + 0.5-style values, ±2^63, ±∞.
  - `jmath_digests.tsv`: `fn\tdomain\tcount\tdigest_hex` for 1,000,000 inputs per (function, domain): `log`/`log10` on `raw` (u64 bits with the sign bit cleared, i.e. any non-negative double incl. subnormals/∞/NaN) and `near1` (`1 + (u/2^64 − 0.5)·2^−20`); `exp` on `[-745, 710]` (`−745 + (u/2^64)·1455`); `log1p` on `[-1, 1]`; `pow` on `pow10` (base 10, exponent `−400 + (u/2^64)·800`) and `general` (x = raw-bits non-negative, y = `−50 + (u2/2^64)·100` with a second draw); `round` on `raw-signed` (all 64-bit patterns). `u/2^64` means `(u >>> 11) * 0x1.0p-53`. Each output is folded with `Fnv64.f64` (`round` with `Fnv64.i64`).
  Run it, check the files are written, sizes small (specials < 200 KB).

- [ ] **Step 3: Write the failing tests** in `tests/jmath.rs`:
  - `specials_match_java`: every line of `jmath_specials.tsv` → `assert_eq!` on bits (NaN = both NaN), message naming fn and input hex.
  - `digests_match_java`: for every line of `jmath_digests.tsv`, regenerate the inputs with `XorShift64`, fold with `Fnv64`, `assert_eq!` digest. On mismatch the message names fn, domain and the index of the first input whose output differs **from a second run with the debug-dump env var** — simplest: when `RGATK_DUMP_MISMATCH=1` is set, the test writes the first 1000 inputs and Rust outputs to a scratch file so the jsh can be run on them; document this in the test's doc comment.
  - Run: `cargo test -p rgatk-java --test jmath` → fails to compile (module missing).

- [ ] **Step 4: Implement `jmath.rs`.** Transliterate `__ieee754_log`, `__ieee754_log10`, `__ieee754_exp`, `__ieee754_pow` (or `FdLibm.Pow`/`FdLibm.Exp` where JDK 17 uses the Java port — use whichever `StrictMath` actually calls in JDK 17, read `StrictMath.java` to decide), `log1p`. Use `f64::from_bits`/`to_bits` for the `__HI`/`__LO` word access. `round` follows JDK 17 `Math.round(double)` (the bit-manipulation version, not `floor(x + 0.5)`). Add `clippy.toml` with `disallowed-methods` listing `f64::ln`, `f64::log10`, `f64::log2`, `f64::log`, `f64::exp`, `f64::exp2`, `f64::exp_m1`, `f64::ln_1p`, `f64::powf`, `f64::powi`, `f64::mul_add` (tests may `#[allow]`).

- [ ] **Step 5: Run tests** — `cargo test -p rgatk-java` all pass (release mode allowed for the digest test if debug takes > 60 s: then mark it `#[cfg_attr(debug_assertions, ignore)]` and state the release command in its doc comment; the gate runs `cargo test -p rgatk-java --release`). `cargo clippy -p rgatk-java --all-targets -- -D warnings` clean.

- [ ] **Step 6: Commit** `feat(java): fdlibm log/log10/exp/pow/log1p and Math.round/max/min, bit-exact with JDK 17`.

### Task 2: `random` — `java.util.Random`

**Files:**
- Create: `crates/rgatk-java/src/random.rs`, `crates/rgatk-java/tests/random.rs`, `crates/rgatk-java/tests/data/hc/random_sequences.tsv`
- Modify: `crates/rgatk-java/src/lib.rs`, `scripts/oracle/java-fixtures-hc.jsh`

**Interfaces:**
- Consumes: `jmath::log` (fdlibm; `nextGaussian` uses `StrictMath.log` and `StrictMath.sqrt`).
- Produces: `pub struct JavaRandom` (`Clone`, `Debug`) with `pub fn new(seed: i64) -> Self` (scrambles with `0x5DEECE66D` as `Random(long)` does; `haveNextNextGaussian = false`), `pub fn next_int(&mut self) -> i32`, `pub fn next_int_bounded(&mut self, bound: i32) -> i32` (panics on `bound <= 0` like Java's `IllegalArgumentException`), `pub fn next_long(&mut self) -> i64`, `pub fn next_double(&mut self) -> f64`, `pub fn next_boolean(&mut self) -> bool`, `pub fn next_gaussian(&mut self) -> f64`. Also `pub const GATK_RANDOM_SEED: i64 = 47382911;`.

- [ ] **Step 1: Fixture section.** For seeds {47382911, 0, 1, −1, 42, `Long.MIN_VALUE`, `Long.MAX_VALUE`}: one line per call, `seed\tstep\top\targ\tresult` where `op` follows a fixed script per seed of 20,000 calls drawn by `XorShift64(seed as u64 ^ 0xD1B54A32D192ED03)` choosing among `nextInt`, `nextInt(b)` with `b` from {1, 2, 3, 5, 7, 10, 16, 50, 51, 100, 2^30, 2^30+1, `Integer.MAX_VALUE`}, `nextLong`, `nextDouble`, `nextBoolean`, `nextGaussian` (doubles as hex bits). The op choice depends only on the xorshift, so Rust replays the same script.
- [ ] **Step 2: Failing tests** in `tests/random.rs`: `sequences_match_java` (replay every seed's script, compare each result), `gatk_seed_first_values` (first 5 `nextInt(51)` and first 4 `nextGaussian` from `GATK_RANDOM_SEED`, literal expected values copied from the fixture into the test), `gaussian_cache_survives_other_calls` (nextGaussian, nextInt, nextGaussian equals Java's three values from the fixture). Run → compile failure.
- [ ] **Step 3: Implement `random.rs`** from JDK 17 `java/util/Random.java` (48-bit LCG, `next(bits)`, the `nextInt(bound)` power-of-two fast path and rejection loop `bits - val + (bound-1) < 0` in `i32` wrapping arithmetic, `nextDouble = ((next(26) << 27) + next(27)) * 0x1.0p-53`, polar `nextGaussian` with `StrictMath.sqrt(-2 * StrictMath.log(s) / s)` — `sqrt` is `f64::sqrt`, `log` is `jmath::log`).
- [ ] **Step 4: Run tests**, clippy clean.
- [ ] **Step 5: Commit** `feat(java): java.util.Random port (nextInt/bound, nextLong, nextDouble, nextGaussian)`.

### Task 3: `commons_math` — the Commons Math 3.5 routines GATK reaches

**Files:**
- Create: `crates/rgatk-java/src/commons_math/mod.rs`, `fast_math.rs`, `gamma.rs`, `erf.rs`, `combinatorics.rs`, `distribution.rs` (all under `crates/rgatk-java/src/commons_math/`), `crates/rgatk-java/tests/commons_math.rs`, fixtures `crates/rgatk-java/tests/data/hc/commons_math_*.tsv`
- Modify: `crates/rgatk-java/src/lib.rs`, `scripts/oracle/java-fixtures-hc.jsh`

**Interfaces:**
- Consumes: `jmath::{log, exp, pow, log1p, round, max, min}` wherever the Commons Math source calls `Math`/`StrictMath`.
- Produces (module `rgatk_java::commons_math`, each bit-identical to the named 3.5 method):
  - `fast_math::{log(x: f64) -> f64, exp(x: f64) -> f64, round(x: f64) -> i64}` and any other `FastMath` method the routines below call (ported with its tables; the tables are generated by the same code FastMath uses — port `FastMathCalc`/`FastMathLiteralArrays` as needed, compare table contents in a test).
  - `gamma::{log_gamma(x: f64) -> f64, digamma(x: f64) -> f64, log_gamma1p, gamma, regularized_gamma_p(a: f64, x: f64) -> f64, regularized_gamma_q(a: f64, x: f64) -> f64}` (with the default epsilon `1e-14` and max iterations `i32::MAX` that the 2-argument Java overloads use).
  - `erf::{erf(x: f64) -> f64, erfc(x: f64) -> f64, erf_inv(x: f64) -> f64}`.
  - `combinatorics::{factorial_log(n: i32) -> f64, binomial_coefficient(n: i32, k: i32) -> i64, binomial_coefficient_log(n: i32, k: i32) -> f64}`.
  - `distribution::HypergeometricDistribution::new(population_size: i32, number_of_successes: i32, sample_size: i32) -> Self` with `log_probability(&self, x: i32) -> f64` (via `SaddlePointExpansion` and `getDomain`, exactly as 3.5); `distribution::NormalDistribution::new(mean: f64, sd: f64) -> Self` with `cumulative_probability(&self, x: f64) -> f64` and `inverse_cumulative_probability(&self, p: f64) -> f64` (3.5's own overrides, which do not use a random generator).
- Call sites these serve (do not port the GATK callers here): `FisherExactTest` (hypergeometric `logProbability`), `MannWhitneyU` (normal CDF/inverse CDF, `binomialCoefficient`, `FastMath.round`), `GenotypeAlleleCounts` (`factorialLog`), `AlleleFrequencyCalculator` (`binomialCoefficientLog`, `logGamma`), `Dirichlet` (`digamma`).

- [ ] **Step 1: Fixture section.** Write `commons_math_values.tsv` (`fn\targs…\tresult_hex`) on grids chosen from the callers' domains: `fast_math.log/exp` on the jmath specials plus the digest domains (digests into `commons_math_digests.tsv`, 1,000,000 inputs each); `log_gamma`, `digamma` for x in {k/64 : k = 1..=6400} ∪ {1e-6, 1e-5, 1.0000001e-5, 48.99, 49, 49.01, 1e3, 1e6, 1e15} ∪ specials; `regularized_gamma_p/q` on a 60×60 grid of a, x in (0, 200]; `erf/erfc` on [−7, 7] step 1/256 and specials; `erf_inv` on (−1, 1) step 1/4096 plus ±1, ±(1−2^−53), 0, NaN; `factorial_log` n = 0..=1000; `binomial_coefficient` and `_log` for 0 ≤ k ≤ n ≤ 66 (and `_log` for n up to 2000 step 7, all k step 13); hypergeometric `logProbability` for population ≤ 200 (all successes and sample sizes step 5, every x from −1 to sample+1); normal(0, 1) CDF on [−45, 45] step 1/128 and inverse CDF on p = k/8192 plus {0, 1, 1e-300, 1−1e-16, 2^−1074}. Keep the file ≤ 4 MB (use digests for anything larger).
- [ ] **Step 2: Failing tests** `tests/commons_math.rs`: one test per function family (`fast_math_matches`, `gamma_matches`, `erf_matches`, `combinatorics_matches`, `hypergeometric_matches`, `normal_matches`), plus `fast_math_tables_match` if tables are generated at runtime (compare a digest of every table entry against Java's, read via reflection in the jsh: `FastMath` table fields are private — use `setAccessible` in jshell). Run → compile failure.
- [ ] **Step 3: Implement** by transliterating the 3.5 sources (`util/FastMath.java`, `util/FastMathCalc.java`, `util/FastMathLiteralArrays.java`, `special/Gamma.java`, `special/Erf.java`, `util/ContinuedFraction.java`, `util/CombinatoricsUtils.java`, `util/ArithmeticUtils.java`, `distribution/HypergeometricDistribution.java`, `distribution/SaddlePointExpansion.java`, `distribution/NormalDistribution.java`, `distribution/AbstractIntegerDistribution.java` where it is reached). Exceptions Java throws become `panic!` with the Java message (GATK never hits them on valid input).
- [ ] **Step 4: Run tests**, clippy clean.
- [ ] **Step 5: Commit** `feat(java): Commons Math 3.5 FastMath, Gamma, Erf, Combinatorics, hypergeometric and normal distributions`.

### Task 4: `hash_order` — `java.util.HashMap`/`HashSet` iteration order

**Files:**
- Create: `crates/rgatk-java/src/hash_order.rs`, `crates/rgatk-java/tests/hash_order.rs`, `crates/rgatk-java/tests/data/hc/hash_order.tsv`
- Modify: `crates/rgatk-java/src/hash.rs`, `crates/rgatk-java/src/hash_set_order.rs` (re-expressed on top of `JavaHashOrder`, same results), `crates/rgatk-java/src/lib.rs`, `scripts/oracle/java-fixtures-hc.jsh`

**Interfaces:**
- Produces:
  - `hash::arrays_hash_code_bytes(a: &[u8]) -> i32` (`java.util.Arrays.hashCode(byte[])`, bytes as signed `i8`), `hash::double_hash_code(v: f64) -> i32` (`Double.hashCode`, canonical NaN), `hash::int_hash_code`, `hash::long_hash_code`.
  - `pub struct JavaHashOrder<K: Eq>` modelling a JDK 17 `HashMap` with default capacity 16 and load factor 0.75 (plus `with_initial_capacity(n: usize)` modelling `new HashMap<>(n)`, i.e. `tableSizeFor`, table allocated lazily on first put): `pub fn insert(&mut self, java_hash: i32, key: K) -> Result<bool, TreeBin>` (`Ok(true)` if new, `Ok(false)` if an equal key existed — position unchanged), `pub fn remove(&mut self, java_hash: i32, key: &K) -> bool`, `pub fn iter(&self) -> impl Iterator<Item = &K>` (Java iteration order), `pub fn len(&self) -> usize`, `pub fn is_empty(&self) -> bool`. `java_hash` is the key's Java `hashCode()`; the spreader `h ^ (h >>> 16)` is applied inside.
  - `pub struct TreeBin;` (error: a bin would be treeified, i.e. reached `TREEIFY_THRESHOLD` with table length ≥ 64; Java's tree-bin order is not modelled). Bins that reach the threshold in a table < 64 trigger `resize()` exactly as Java does — that **is** modelled.

- [ ] **Step 1: Fixture section.** `hash_order.tsv`: for 3,000 cases, a sequence of operations on a `HashMap<Integer-keyed wrapper>` whose `hashCode` is a chosen int (a Java record `K(int id, int hash)`, equality on `id`) — `+id:hash` inserts, `-id:hash` removes — and the resulting `keySet()` iteration order of ids. Cases: random hashes (1–200 inserts), insert-after-resize, remove-then-insert, re-insert existing, crafted collisions (8–12 keys with the same low bits in tables of 16 and 32, which force resize, and in a table ≥ 64, which treeifies — mark those lines `TREE` so the test expects `Err(TreeBin)`), `new HashMap<>(n)` initial capacities {0, 1, 3, 16, 17, 100}. Also `arrays_hash_code.tsv` lines: 2,000 random byte arrays (lengths 0–400, bytes 0–255) with their `Arrays.hashCode`, and `Double.hashCode` for the jmath specials.
- [ ] **Step 2: Failing tests**: `order_matches_java`, `treeify_is_reported`, `arrays_hash_code_matches_java`, `double_hash_code_matches_java`, and the existing `hash_set_order_matches_java` unchanged. Run → compile failure.
- [ ] **Step 3: Implement** from JDK 17 `java/util/HashMap.java` (`hash`, `tableSizeFor`, `putVal` incl. the `binCount >= TREEIFY_THRESHOLD - 1` → `treeifyBin` → `resize()` when `tab.length < MIN_TREEIFY_CAPACITY`, `resize` lo/hi split preserving order, `removeNode`). Re-implement `hash_set_iteration_order` with it (it currently notes treeify as unmodelled; keep its signature, panic with a clear message on `TreeBin`).
- [ ] **Step 4: Run tests**, clippy clean.
- [ ] **Step 5: Commit** `feat(java): generic java.util.HashMap iteration-order model with resize-on-small-table treeify`.

### Task 5: `jformat` — `Double.toString`, `String.format` and htsjdk VCF number formatting

**Files:**
- Create: `crates/rgatk-java/src/jformat.rs` (or `jformat/` with `floating_decimal.rs`, `formatter.rs`, `vcf.rs`), `crates/rgatk-java/tests/jformat.rs`, fixtures `crates/rgatk-java/tests/data/hc/jformat_*.tsv`
- Modify: `crates/rgatk-java/src/lib.rs`, `scripts/oracle/java-fixtures-hc.jsh`

**Interfaces:**
- Produces (module `rgatk_java::jformat`):
  - `double_to_string(v: f64) -> String` — `Double.toString(double)` on JDK 17 (port `jdk.internal.math.FloatingDecimal`'s `BinaryToASCIIBuffer.dtoa` and `toJavaFormatString`, **not** a shortest-digits algorithm).
  - `format_fixed(v: f64, precision: usize) -> String` — `String.format(Locale.US, "%.<precision>f", v)` (JDK 17 `Formatter` → `FormattedFloatingDecimal` `DECIMAL_FLOAT` with its half-up `applyPrecision` on FloatingDecimal's digits; NaN → `NaN`, ±∞ → `Infinity`/`-Infinity`).
  - `format_sci(v: f64, precision: usize) -> String` — `String.format(Locale.US, "%.<precision>e", v)` (`SCIENTIFIC`; exponent at least two digits, sign always shown: `1.000e-05`).
  - `vcf_format_double(v: f64) -> String` — htsjdk 4.2.0 `VCFEncoder.formatVCFDouble` (`< 1` and `< 0.01`: `|d| >= 1e-20` → `%.3e` else `"0.00"`; `< 1` → `%.3f`; else `%.2f`).
  - `vcf_format_qual(v: f64) -> String` — `VCFEncoder.formatQualValue` (`%.2f`, then strip a trailing `.00`).

- [ ] **Step 1: Fixture section.** `jformat_values.tsv` (`v_hex\tDouble.toString\t%.2f\t%.3f\t%.3e\tformatVCFDouble\tformatQualValue`, the last two called via reflection on `htsjdk.variant.vcf.VCFEncoder` — `formatVCFDouble` is public static, `formatQualValue` is private static: `setAccessible`) for: the jmath specials; k/1000 ± 5e-4 style ties for k in 0..=100,000 (values `k/1000 + 0.0005`, `k/100 + 0.005`, and their `nextUp`/`nextDown`); 9.995, 99.995, 0.9995, 9.9995e-5, 0.0099999, 0.01, 1 − 2^−53, 1e-20, 1e-20 − ulp, −1e-20; powers of ten 1e-25..1e25 and their neighbours; 50,000 random doubles from `XorShift64` raw bits; 50,000 from typical annotation ranges (QUAL 0–100,000, QD 0–40, FS 0–300, SOR 0–20, MQ 0–70, AF 0–1, rank sums −20–20, ExcessHet 0–200), each from the generator. Plus `jformat_digests.tsv`: digest of all seven strings for 2,000,000 generated values (raw bits and annotation ranges). Keep the TSV ≤ 3 MB.
- [ ] **Step 2: Failing tests**: `double_to_string_matches_java`, `format_fixed_matches_java`, `format_sci_matches_java`, `vcf_double_matches_htsjdk`, `vcf_qual_matches_htsjdk`, `digests_match_java`, plus literal cases in the test source: `format_fixed(1.005, 2) == "1.01"`, `format_fixed(-0.0, 2) == "-0.00"`, `vcf_format_double(9.9995e-5)` and `vcf_format_qual(30.0) == "30"` with their Java values from the fixture. Run → compile failure.
- [ ] **Step 3: Implement** from JDK 17 `FloatingDecimal.java`, `FormattedFloatingDecimal.java`, `Formatter.java` (`print(double, Locale)` for `DECIMAL_FLOAT`/`SCIENTIFIC`, the trailing-zero padding and the `-0.0` sign handling), and htsjdk `VCFEncoder.java:204-210, 261-279`. The existing `decimal_format.rs` (`DecimalFormat`, HALF_DOWN) is a different Java path and stays as is.
- [ ] **Step 4: Run tests**, clippy clean.
- [ ] **Step 5: Commit** `feat(java): Double.toString, %.Nf/%.Ne and htsjdk VCF number formatting, JDK 17 exact`.
