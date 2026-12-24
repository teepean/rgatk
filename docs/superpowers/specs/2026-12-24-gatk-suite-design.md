# GATK's own test suite for rgatk: design

Approved 2026-12-24.

## Intent

Run the tests GATK 4.6.2.0 and Picard 3.4.0 ship for rgatk's three tools against rgatk, fix what
differs, and keep the applicable part as rgatk's own regression suite.

## Goals

- Every test in `HaplotypeCallerIntegrationTest`, `GenotypeGVCFsIntegrationTest` and
  `MarkDuplicatesForFlowHelperTest` has a recorded result for GATK on this machine and for rgatk.
- Each rgatk result is one of: pass; refused by design; difference. No unexplained difference is
  left open.
- The in-scope cases run from `cargo test` without Java.
- An audit lists which relevant unit test classes are ported, and which are not and why.

## Non-goals

- New features. A test that needs an option rgatk refuses is recorded as refused.
- Tools outside rgatk's scope, and the cloud, Spark, Python and R tests.

## Approaches considered

1. **Redirect GATK's test helper to the rgatk binary, then derive a manifest (chosen).** Keeps
   GATK's inputs and assertions.
2. Translate each integration test to Rust by hand. Slow, and errors in translation hide bugs.
3. Compare only with the expected files in GATK's tree. Weaker: some come from GATK 3.x or from
   Intel's float PairHMM.

## Design

- **Checkout:** a separate GATK clone under `data/gatk-suite/` (git-ignored). `reference/` is not
  modified. `scripts/gatk-suite/fetch-lfs.py` fetches the listed LFS files (552 MB) and checks
  their SHA-256. The two whole-genome references are built from local FASTAs and checked against
  the `M5` values of GATK's own `.dict` files.
- **Redirect:** `CommandLineProgramTest.runCommandLine` runs the tool in the mode chosen by an
  environment variable: GATK in process, or the rgatk executable. Every call is logged with its
  test, arguments and exit code. A nonzero rgatk exit becomes an exception, so tests that expect
  a failure still work; the log tells a refusal (exit 2) from a runtime error (exit 1).
- **PairHMM:** `AVX_LOGLESS_CACHING` needs an Intel CPU. In both modes it is rewritten: to
  `LOGLESS_CACHING` for GATK, and dropped for rgatk, whose PairHMM equals `LOGLESS_CACHING`.
- **Order:** GATK first (baseline), then rgatk. A test GATK itself fails here is not evidence
  against rgatk; its command is compared with GATK's output directly.
- **Differences:** root cause first, then a failing test, then the fix.
- **rgatk's suite:** a manifest of commands with GATK 4.6.2.0's output, run by a Rust test.
  Small inputs are committed with their Apache-2.0 origin noted. Cases with large inputs run only
  when the fetched data is present. Refused cases are listed and checked to be refused.

## Constraints

- One oracle JVM at a time. No private data. DNA records must equal GATK's at any thread count.
