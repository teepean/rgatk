# HaplotypeCaller Plan 1b: GPLv3 relicence and clean replacements — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Relicense rgatk to GPL-3.0-or-later and replace every piece of `rgatk-java` that was derived from OpenJDK source (GPLv2-only + Classpath Exception, incompatible with GPLv3 and with the Apache-2.0 GATK code later plans port) with code written from permissively licensed sources or from written behaviour specifications, keeping every existing test and fixture passing unchanged.

**Architecture:** Same modules and public APIs as Plan 1 (`jmath`, `random`, `hash_order`/`hash_set_order`, `jformat`); only their implementations change. Clean-room split for the two pieces with no permissive source: one agent (allowed to read OpenJDK) writes prose behaviour specifications; different agents implement from those specs and the existing black-box fixtures, never reading OpenJDK source or the replaced Rust code. The branch is squash-merged so OpenJDK-derived code never enters `main`.

**Tech Stack:** Rust (no new dependencies). Oracle fixtures already committed (`crates/rgatk-java/tests/data/hc/`).

**Spec:** `docs/superpowers/specs/2026-12-05-haplotypecaller-design.md`; user decisions 2026-12-05: "go with option 1 and change to GPL 3. Figure out replacements for the programs with incompatible licenses".

## Global Constraints

- New project licence: **GPL-3.0-or-later** (SPDX), full GPLv3 text in `LICENSE`.
- **Forbidden inputs for implementers of Tasks 3–6:** anything under `reference/openjdk17/`, the JDK `src.zip`, OpenJDK on GitHub, and the replaced implementations (`git show`/`git log -p` of `crates/rgatk-java/src/{jmath.rs,random.rs,hash_order.rs,hash_set_order.rs,jformat/}` at any commit before this plan). Allowed: the task's named permissive source or spec document, the published Java SE 17 API documentation (docs.oracle.com), the existing tests, fixtures and `scripts/oracle/java-fixtures-hc.jsh`, and running the oracle JVM as a black box.
- Public API of every module stays exactly as in Plan 1 (names, signatures, panics), so all existing tests compile and pass unchanged: `cargo test -p rgatk-java`, `cargo test -p rgatk-java --release`, `cargo test --workspace`.
- Pure Rust, no new crate dependencies. The `clippy.toml` ban on Rust's transcendental `f64` methods stays (moved to the workspace in Task 1).
- Each rewritten file starts with a comment naming its source (e.g. "Written from netlib fdlibm 5.3 e_log.c" or "Written from docs/superpowers/research/2026-12-05-java-behaviour-specs/hashmap-order.md and the Java SE 17 API documentation; no OpenJDK source consulted").
- Shell safety: never `rm -rf` an unguarded variable path; use `mktemp -d` dirs or the guarded `"${S:?}/${x:?}"` form; never retry a blocked command as written.
- Every task ends with `cargo test -p rgatk-java`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo fmt --check`, and a commit ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **Contamination**: a rewritten file whose structure, names, comments or constant layout mirror OpenJDK beyond what the permissive source or the spec dictates. Reviewers compare against the forbidden source on purpose (reviewers may read it).
2. **fdlibm drift**: netlib fdlibm 5.3 and JDK 17's StrictMath may differ in a corner; the jmath specials and digests decide, and any deliberate deviation from netlib is documented as "matches Java's observed behaviour" with the fixture line that shows it.
3. **Spec completeness**: a behaviour spec that leaves a rule out, so the implementer guesses and the digests catch it late — the spec writer checks each rule against the fixtures.
4. **Licence text**: NOTICE keeps every required third-party notice (Picard/htsjdk MIT, W3C, Commons Math 3.5 Apache-2.0 + its NOTICE, fdlibm/Sun, GATK Apache-2.0).
5. **Public history**: Phase 1's OpenJDK-derived `hash_set_order.rs` is in `main`'s published history; this plan replaces it going forward and records the fact in the results doc (history is not rewritten).

---

### Task 1: Relicense to GPLv3, notices, workspace lint, docs

**Files:** `LICENSE` (replace with GPLv3 text from https://www.gnu.org/licenses/gpl-3.0.txt), `Cargo.toml` (`[workspace.package] license = "GPL-3.0-or-later"`), `NOTICE`, `README.md`, `crates/rgatk-java/clippy.toml` → `clippy.toml` (workspace root), `crates/rgatk-java/src/lib.rs` (crate doc), `crates/rgatk-java/src/hash.rs` (citations only).

- [ ] **Step 1:** Replace `LICENSE` with the verbatim GPLv3 text; set the workspace licence; check no crate overrides it (`grep -n license crates/*/Cargo.toml`).
- [ ] **Step 2:** Rewrite `NOTICE`: rgatk is GPL-3.0-or-later; then each third-party block with its required text: Picard 3.4.0 and htsjdk 4.2.0 (MIT text, as now), W3C DateParser (as now), Apache Commons Math 3.5 (Apache-2.0, plus its NOTICE file text from `reference/commons-math3/` — fetch `NOTICE.txt` from the 3.5 source release if not unpacked), fdlibm 5.3 (Sun Microsystems notice: "Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved. Developed at SunSoft, a Sun Microsystems, Inc. business. Permission to use, copy, modify, and distribute this software is freely granted, provided that this notice is preserved."), GATK 4.6.2.0 (Apache-2.0; behaviour matched and, from Phase 3 on, code ported). State that Java (OpenJDK) behaviour is reproduced from the Java SE API specification, black-box testing and clean-room behaviour specifications, not from OpenJDK source.
- [ ] **Step 3:** `README.md`: licence section → GPL-3.0-or-later; Tests section adds `cargo test -p rgatk-java --release` (runs the release-gated digest) and how to regenerate fixtures (`scripts/oracle/java-fixtures-hc.jsh` header command).
- [ ] **Step 4:** Move `crates/rgatk-java/clippy.toml` to the workspace root and extend `disallowed-methods` with Java-divergent methods: `f64::round` (Java rounds half up toward +∞: use `jmath::round`), `f64::max`, `f64::min`, `f64::clamp`, `f64::signum`, `f64::hypot`, `f64::cbrt`, `f64::sin`, `f64::cos`, `f64::tan`, `f64::asin`, `f64::acos`, `f64::atan`, `f64::atan2`, `f64::sinh`, `f64::cosh`, `f64::tanh`, and the same names for `f32`, each with a `reason`. Fix any existing workspace use (`cargo clippy --workspace --all-targets -- -D warnings` must pass; Phase 1 crates were checked to have none — if a use exists and is correct, `#[allow]` it locally with a comment).
- [ ] **Step 5:** `lib.rs` crate doc: a table mapping each Java method to its Rust function (`Math.log` → `jmath::log`, `FastMath.log` → `commons_math::fast_math::log`, `String.format("%.2f")` → `jformat::format_fixed(v, 2)`, …) so same-named functions are not confused. `hash.rs`: re-cite each hash formula to the Java SE 17 API documentation (the formulas are specified there), not to JDK source files.
- [ ] **Step 6:** Commit `chore: relicense rgatk to GPL-3.0-or-later; notices; workspace-wide Java-divergence lint`.

### Task 2: Clean-room behaviour specifications (spec writer may read OpenJDK)

**Files:** Create `docs/superpowers/research/2026-12-05-java-behaviour-specs/hashmap-order.md`, `double-to-string.md`, `formatter.md`.

- [ ] **Step 1:** Write each spec in prose and mathematics — what the JDK 17 behaviour is, as rules, with worked examples from the committed fixtures — sufficient for an implementer who never sees OpenJDK to reproduce every fixture line. **No source code, no pseudo-code that mirrors the Java statement structure, no Java identifiers beyond public API names, no copied comments.** Describe algorithms at the level of mathematics (e.g. "digits are generated by repeatedly multiplying the remainder by ten and comparing it with the error bound; generation stops when …; the last digit is rounded up when …").
  - `hashmap-order.md`: table capacity rule for the default and sized constructors, the hash spreading function, bucket index, when the table grows and how entries are redistributed (order within new buckets), removal, re-insertion of an existing key, the 8-per-bucket rule (grow instead below 64 buckets; tree bin otherwise — rgatk reports it as unsupported), iteration order.
  - `double-to-string.md`: `Double.toString(double)` output for every class of input (zero, subnormal, the plain/E-notation thresholds, digit count rules, the cases where JDK 17 prints more digits than the shortest — with the rule that produces them, including the big-integer path's stopping test and the `bigties` fixture category).
  - `formatter.md`: `String.format(Locale.US, "%.Nf"/"%.Ne")` — which digits it starts from, how precision is applied (half-up on those digits, carry into a new leading digit), zero padding, exponent form, sign of `-0.0`, NaN/Infinity; and htsjdk `formatVCFDouble`/`formatQualValue` (MIT, may be quoted).
- [ ] **Step 2:** Self-check: for 50 fixture lines per spec chosen across categories, work the rules by hand (or with a throwaway script the writer does not commit) and confirm the spec predicts the output.
- [ ] **Step 3:** Commit `docs(java): clean-room behaviour specifications for HashMap order and Java number printing`.

### Task 3: `jmath` from netlib fdlibm 5.3

**Files:** Rewrite `crates/rgatk-java/src/jmath.rs`; extend `scripts/oracle/java-fixtures-hc.jsh` and `tests/jmath.rs` with `Math.*` digests.

- [ ] **Step 1:** Fetch netlib fdlibm 5.3 (`http://www.netlib.org/fdlibm/` : `e_log.c`, `e_log10.c`, `s_log1p.c`, `e_exp.c`, `e_pow.c`, `fdlibm.h`, `readme`) into git-ignored `reference/fdlibm53/`.
- [ ] **Step 2:** Add `Math.log/log10/exp/pow/log1p` digest lines to the jsh (same domains as the StrictMath digests, a column or lines marked `Math`) and the test comparing them (pins the "Math == StrictMath on this JVM" assumption GATK relies on). Regenerate with the full jsh; earlier fixture files must be byte-identical.
- [ ] **Step 3:** Rewrite `jmath.rs` from the netlib sources (log, log10, log1p, exp, pow; scalbn as fdlibm does it), and `round`/`max`/`min` from the Java SE 17 API documentation of `Math.round(double)`, `Math.max(double,double)`, `Math.min(double,double)`. Keep the public API.
- [ ] **Step 4:** Run `cargo test -p rgatk-java --test jmath` and the full crate tests; any mismatch is resolved by black-box testing against the JVM and documented as a deliberate deviation from netlib.
- [ ] **Step 5:** Commit `refactor(java): jmath rewritten from netlib fdlibm 5.3 and the Java SE API spec; pin Math == StrictMath`.

### Task 4: `random` from the Java SE 17 API documentation

**Files:** Rewrite `crates/rgatk-java/src/random.rs`; `tests/random.rs` (one new test).

- [ ] **Step 1:** Rewrite from the published `java.util.Random` API documentation (docs.oracle.com/en/java/javase/17/docs/api/java.base/java/util/Random.html), which specifies the generator and each method's algorithm. Add `#[derive(PartialEq)]` and `pub fn seed(&self) -> i64` (the 48-bit state) for the later RNG-replay check; test `clone_and_compare_state`.
- [ ] **Step 2:** All random tests pass; commit `refactor(java): java.util.Random rewritten from the Java SE API specification`.

### Task 5: `hash_order` and `hash_set_order` from the spec

**Files:** Rewrite `crates/rgatk-java/src/hash_order.rs`, `crates/rgatk-java/src/hash_set_order.rs`.

- [ ] **Step 1:** Rewrite from `hashmap-order.md` only. Add `pub fn contains(&self, java_hash: i32, key: &K) -> bool`; document that after `Err(TreeBin)` the map must be discarded, and that `hash_set_iteration_order` ignores duplicates.
- [ ] **Step 2:** `hash_order` tests, `java_fixtures` tests and `cargo test -p rgatk-markdup` pass; commit `refactor(java): HashMap order model rewritten from a clean-room specification`.

### Task 6: `jformat` from the specs

**Files:** Rewrite `crates/rgatk-java/src/jformat/` (file split is the implementer's choice); extend the jsh and `tests/jformat.rs` with a `%.4f` digest (ExcessHet prints `%.4f`) and `%.0f`/`%.1f`/`%.6f` digests over the annotation-range and tie categories.

- [ ] **Step 1:** Add the new precision digests to the jsh; regenerate with the full jsh (earlier fixtures byte-identical); add the tests (they pass against the current code before the rewrite — record that run).
- [ ] **Step 2:** Rewrite from `double-to-string.md` and `formatter.md` only.
- [ ] **Step 3:** All jformat tests pass, debug and `--release`; commit `refactor(java): Java number printing rewritten from clean-room specifications; pin %.0f/%.1f/%.4f/%.6f`.

### Finish

Squash-merge the branch into `main` (one commit, or a short curated series none of which contains OpenJDK-derived code), so `main`'s history never contains the Plan 1 OpenJDK-derived files; delete the local branch `hc-java-compat` afterwards. Record in `docs/superpowers/results/` that Phase 1's `hash_set_order.rs` (published earlier under Apache-2.0) was OpenJDK-derived and has been replaced.
