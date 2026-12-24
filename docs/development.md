# Development

## Layout

| Path | What |
|---|---|
| `crates/rgatk` | the `rgatk` executable: command lines (`cli_compat.rs`, the `*_options.rs` tables) and the three tools' commands |
| `crates/rgatk-markdup` | MarkDuplicates (flow mode), BAM and CRAM I/O |
| `crates/rgatk-hc` | HaplotypeCaller and GenotypeGVCFs; also the developer tool `rgatk-hc-regions` |
| `crates/rgatk-java` | Java behaviour GATK depends on (`StrictMath`, `java.util.Random`, `HashMap` order, number formatting, Apache Commons Math) |
| `crates/rgatk-common` | shared pieces: threads, cancellation, CRAM helpers |
| `crates/rgatk-compare` | `bamdiff` and `metricsdiff`, the comparison tools of the gates |
| `vendor/noodles-cram` | noodles-cram 0.104.0, patched ([`RGATK-PATCHES.md`](../vendor/noodles-cram/RGATK-PATCHES.md)) |
| `tests/fixtures`, `tests/golden` | test inputs, and GATK's outputs for them |
| `scripts/oracle` | installs GATK and regenerates the goldens and Java fixtures |
| `scripts/gate` | real-data gates and benchmarks against GATK |
| `docs/superpowers` | design specs, plans, research notes and [results](superpowers/results/) |

## Build and test

The Rust toolchain comes from `rust-toolchain.toml` (stable). No Java or C library is needed to
build or to run the tests.

    cargo build --release -p rgatk       # target/release/rgatk
    cargo test --workspace
    cargo test -p rgatk-java --release   # also runs the release-gated digest tests

CI runs `cargo fmt --all --check`, `cargo clippy --workspace --all-targets -- -D warnings` and
`cargo test --workspace` on Linux, macOS and Windows (`.github/workflows/ci.yml`).

## Oracle (real GATK, for goldens and gates)

    scripts/oracle/install.sh            # JDK 17 (macOS: Homebrew openjdk@17; Linux: Temurin 17
                                         # into oracle/jdk-17) and GATK 4.7.0.0 into oracle/
    scripts/oracle/gatk --version
    scripts/fetch-reference-sources.sh   # shallow clones of Picard 3.4.0 and htsjdk 4.2.0 into reference/

- `ORACLE_JAVA_HOME` points the oracle at another JDK 17; `scripts/oracle/java-home` prints the one
  in use (the `*.jsh` fixture generators run its `jshell`).
- `GATK_VERSION=4.6.2.0` in the environment makes `install.sh`, `gatk` and `picard` use that version
  instead. Results up to rgatk 0.2.1 were made with it
  ([the move to 4.7](superpowers/results/2026-12-gatk-4.7.md)).
- `oracle/` and `reference/` are git-ignored. File and line references in the code are to Picard 3.4.0
  and htsjdk 4.2.0 unless a comment says otherwise.
- The truth for exact HaplotypeCaller matching is GATK without Intel GKL (macOS arm64, or Linux
  GATK in Java mode). On Linux the flow-mode oracle runs with
  `-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic`, and `scripts/oracle/jmath-math-check.sh`
  checks the JVM's `Math` against `StrictMath`.

## Fixtures and goldens

- The Java-behaviour fixtures under `crates/rgatk-java/tests/data/hc/` are regenerated against the
  oracle JVM with the `jshell` command in the header of `scripts/oracle/java-fixtures-hc.jsh` (run
  from the repo root, after `scripts/oracle/install.sh`).
- The HaplotypeCaller fixtures follow the same pattern: each `scripts/oracle/hc-*.jsh` drives
  GATK's own classes from the oracle jar on generated inputs, and its header gives the command.
- `scripts/oracle/make-*-cases.sh` rebuild the GATK goldens under `tests/golden/` (for example
  `make-hc-region-cases.sh`, `make-hc-assembly-cases.sh`, `make-hc-vcf-cases.sh`,
  `make-hc-gvcf-cases.sh`, `make-hc-flow-cases.sh`, `make-ggvcf-cases.sh`,
  `make-markdup-cases.sh`).
- `scripts/oracle/hts-corpus.sh` runs the differential corpus against the htslib, samtools and
  bcftools test files ([results](superpowers/results/2026-12-hts-corpus.md#reproducing)).

## GATK's own test suite

`cargo test -p rgatk --test gatk_suite` runs the commands of GATK's HaplotypeCaller and
GenotypeGVCFs integration tests and of Picard's flow-mode MarkDuplicates tests, with GATK's outputs
as goldens ([results](superpowers/results/2026-12-gatk-suite.md)). It needs no Java. Cases whose
inputs are too large for the repo run only when the prepared checkout below exists
(`RGATK_GATK_SUITE`, default `data/gatk-suite/gatk`). An option rgatk starts to support makes its
`refused` cases fail: regenerate the list then.

To run GATK's Java tests themselves, and to regenerate the cases (JDK 17, samtools, bgzip; downloads
552 MB):

    S=scripts/gatk-suite; D=data/gatk-suite; L=$D/log
    git clone reference/gatk $D/gatk; git clone reference/picard $D/picard   # 4.6.2.0, 3.4.0
    $S/fetch-lfs.py $D/gatk $S/lfs-files.txt
    bash $S/make-refs.sh $D/gatk hg38.fa hs37d5.fa       # local FASTAs, checked against GATK's M5
    bash $S/patch.sh $D/gatk; bash $S/patch-picard.sh $D/picard
    # in each checkout: ./gradlew testClasses, then
    #   ./gradlew -I classpath.init.gradle -q suiteClasspath | sed -n 's/^CLASSPATH=//p' >suite.classpath
    P=org.broadinstitute.hellbender.tools.walkers
    T=$P.GenotypeGVCFsIntegrationTest,$P.haplotypecaller.HaplotypeCallerIntegrationTest
    bash $S/run-tests.sh $D/gatk $L/gatk-java -- -testclass $T                          # GATK
    bash $S/run-tests.sh $D/gatk $L/gatk-rgatk -r $PWD/target/release/rgatk -- -testclass $T
    python3 $S/results.py $L/gatk-rgatk                  # refused commands are skipped tests
    python3 $S/make-cases.py $D/gatk target/release/rgatk tests/golden/gatk-suite $L/gatk-java $L/gg-derived

`derive-ggvcf.py` makes `gg-derived`, `make-markdup-cases.sh` the Picard cases and
`make-ci-inputs.sh` the cropped inputs in `tests/fixtures/gatk-suite`.

## Real-data gates and benchmarks

The scripts in `scripts/gate/` run GATK and rgatk on the same input and compare the outputs; each
result document in [`superpowers/results/`](superpowers/results/) lists the commands it used.
Examples: `markdup-real.sh` and `markdup-bench.sh` (MarkDuplicates), `hc-gate-all.sh`,
`hc-gvcf-gate-all.sh` and `hc-flow.sh` (HaplotypeCaller), `ggvcf.sh` (GenotypeGVCFs). Runs are
timed with `scripts/lib/time-l`: BSD `time -l` on macOS, GNU time (`/usr/bin/time`, package `time`)
on Linux, reported in the same layout. Gate data and outputs go under the git-ignored `data/`.

`rgatk-hc-regions` is a developer tool for the HaplotypeCaller gates (not the user CLI):

    rgatk-hc-regions -R ref.fa -I in.cram -L x [--sample-ploidy N] [-O out.vcf.gz] \
      [-AX QualByDepth] [--assembly-region-out regions.igv] \
      [--debug-assembly-region-state state.txt] [--haplotypes-out haplotypes.tsv]

## Clean-room rule

rgatk is Apache-2.0. It ports GATK, Picard, htsjdk and Barclay code under their licences
(see [NOTICE](../NOTICE)), but no OpenJDK source: Java behaviour is implemented from the Java SE
API specification, black-box tests against a JVM, and clean-room behaviour specifications.
