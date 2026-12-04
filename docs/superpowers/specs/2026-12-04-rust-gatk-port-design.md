# Rust port of the GATK/Picard tools used by wgsextract-cli — design

Date: 2026-12-04
Status: draft, awaiting approval

## Intent and why

wgsextract-cli (https://github.com/WGSExtract/wgsextract-cli) shells out to
GATK 4.6.2.0 (a Java program, with Intel GKL native kernels). Shipping and
running Java is the problem: it needs its own pixi environment (GATK's
Bioconda package pins Python 3.10 / Java 17), and on Arm64 and Windows the
project carries large workarounds (GKL sidecar jars, NEON/CUDA PairHMM
overlays). **The first goal is to get rid of Java** by replacing every GATK
and Picard tool wgsextract-cli calls with a Rust implementation.

**Accuracy requirement ("1:1"), as defined by the user:** the DNA-related
results must be as accurate as GATK's — i.e. identical to what GATK 4.6.2.0
produces on the same input. File bytes (compression, header timestamps,
command-line lines) do not need to match.

## What wgsextract-cli actually uses

A search of the whole wgsextract-cli source finds exactly three tools:

| Tool | Where | Arguments used |
|---|---|---|
| `MarkDuplicates` (Picard 3.4.0, via `gatk`) | `commands/alignment/backends.py` `_sort_and_mark_ultima` — Ultima reads only | `-I sorted.bam -O out.bam -M metrics.txt --TMP_DIR dir --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0` |
| `GenotypeGVCFs` | `commands/vcf/callers.py` `_run_gatk` | `-R ref -V in.g.vcf.gz -O out.vcf.gz --tmp-dir dir` (single sample) |
| `HaplotypeCaller` | `commands/vcf/callers.py`, `commands/vcf/gatk_scatter.py` | `-R -I [--read-index] -O --tmp-dir --sample-ploidy N [-L region/interval-file] [--flow-mode ADVANCED] [-ERC GVCF -GQB band...] [--native-pair-hmm-threads N] [--native-pair-hmm-use-double-precision true]`, plus `--java-options` in scatter mode |

Nothing else (sequence dictionaries are made with `samtools dict`).
Reference versions: GATK 4.6.2.0, Picard 3.4.0, htsjdk 4.2.0, GKL 0.8.11.

## Goals

1. A single Rust binary (working name `rgatk`) whose subcommands accept the
   same arguments wgsextract-cli passes today, so integration is a change
   of the command name in `callers.py`, `gatk_scatter.py` and `backends.py`.
2. Results identical to GATK 4.6.2.0 for the argument sets in the table above.
3. Pure Rust: builds and runs on Linux, macOS and Windows, x86-64 and Arm64,
   with no Java and no C library dependency.
4. Delivered smallest-first, each phase independently usable:
   - **Phase 1: MarkDuplicates, flow mode** (this design is detailed for it)
   - Phase 2: GenotypeGVCFs, single sample
   - Phase 3: HaplotypeCaller (normal mode, then `-ERC GVCF`, then flow mode ADVANCED)

## Non-goals

- Tools or arguments wgsextract-cli doesn't use (other Picard tools,
  non-flow MarkDuplicates defaults beyond what flow mode exercises, joint
  multi-sample genotyping, Mutect2, BQSR, Spark, etc.).
- Byte-identical BAM/VCF/BGZF output.
- Matching GATK's logging, progress output, or error-message text.
- Making wgsextract-cli changes beyond swapping the command (done as a
  separate follow-up once a phase passes its accuracy gate).

## Anti-goals (a failure even if it "works")

- Any difference in a DNA result versus GATK on the test corpus that isn't
  understood and accepted: a different read flagged duplicate, a different
  metrics number, a missing/extra/different variant, genotype, GQ, PL or
  annotation value.
- "Close enough" numeric results reached by approximating GATK's algorithm
  instead of porting it.
- A port that only matches on the happy path because tie-breaks, iteration
  order or edge cases (unmapped mates, supplementary/secondary reads,
  missing tags) were reimplemented by intuition.
- *Accepted difference (phase 1, user decision):* when GATK's read-end sort
  spills to disk (whole genomes at the JVM's default heap), Picard's codec
  drops every fragment's end coordinate, so `--FLOW_USE_END_IN_UNPAIRED_READS
  true` is silently ignored and the duplicates depend on the heap size.
  rgatk always uses the end coordinate (deterministic, equal to non-spilling
  GATK and to wgsextract-cli's intent); see
  `docs/superpowers/results/2026-12-phase1-markdup.md`, "Known difference:
  GATK spilling".

## Approaches considered

**Library for BAM/CRAM/VCF/BGZF I/O**

- **A. noodles (pure Rust) — chosen by the user.** No native build
  dependency, so cross-platform builds (incl. Windows Arm64) are trivial,
  which directly serves the "get rid of Java and its platform workarounds"
  goal. Risk: less battle-tested than htslib on unusual CRAMs; covered by the
  differential tests.
- B. rust-htslib (C htslib bindings). Same decoder as samtools, very mature,
  but reintroduces a painful native build on Windows/Windows Arm64.

**How to write the port**

- **Faithful class-by-class port (chosen).** Each Rust module maps to the
  Java class(es) it ports and cites them; control flow, comparison order,
  tie-breaks, integer/float arithmetic and iteration order follow the Java.
  Accuracy is auditable line by line.
- Re-design from the algorithm description: rejected, because GATK's
  results depend on incidental details (comparator order, `HashMap`
  iteration, float accumulation order) that a clean-room design would lose.

## Shared design

- **Workspace layout:** a Cargo workspace in this directory:
  `rgatk` (CLI binary, GATK/Picard-style argument parsing for both
  `--LONG_NAME value` / `-I` forms), and library crates per area
  (e.g. `rgatk-markdup`, later `rgatk-vcf`, `rgatk-hc`), plus a shared
  crate for htsjdk-equivalent behaviour that GATK results depend on.
- **Java semantics that must be reproduced exactly**, wherever the ported
  code relies on them: Java integer overflow/wrapping and `int`/`long`
  widths, `String.hashCode`, `Collections.sort`/`Arrays.sort` stability,
  comparator chains, `HashMap`/`HashSet` iteration order where it affects
  output, `Math`/`StrictMath` functions, and Java's double→string
  formatting where it reaches an output file (metrics, VCF numbers).
- **Oracle:** GATK 4.6.2.0 (JDK 17) installed only in the test environment.
  Not required to build or run `rgatk`.
- **Differential test harness:** runs GATK and `rgatk` on the same inputs
  and compares normalized results:
  - BAM: per-record comparison keyed by (QNAME, FLAG-without-0x400, position)
    of the duplicate bit and every field/tag; header compared minus `@PG`
    command-line/version text.
  - Metrics: every data row and histogram value, ignoring the `#` header lines
    that carry command line and date.
  - VCF (phases 2–3): records compared field by field after decompression,
    header compared minus command-line/date lines.
- **Test corpus:** small synthetic BAMs built to hit each code path and edge
  case, plus real data subsets (for phase 1, Ultima flow-based reads with
  `tp`/`t0`/`tm` tags; the wgsextract-cli fixture
  `tests/fixtures/ultima-tp-rans.cram.b64` and public Ultima HG002 data).
- **Performance:** at least not slower than GATK on the same machine; speed
  work never changes results.

## Phase 1: MarkDuplicates in flow mode

**Source to port** (Picard 3.4.0, htsjdk 4.2.0), restricted to the paths
reached with the arguments above:

- `picard.sam.markduplicates.MarkDuplicates` (two-pass algorithm: build
  read-end collections, sort, find duplicate sets, then rewrite the BAM
  setting 0x400)
- `MarkDuplicatesForFlowHelper`, `MarkDuplicatesForFlowArgumentCollection`
  (flow-specific read-end keys: unpaired end positions, clipped end, end
  uncertainty, `tm`-tag known end, `FLOW_QUALITY_SUM_STRATEGY` scoring with
  `FLOW_EFFECTIVE_QUALITY_THRESHOLD` 15)
- `util/AbstractMarkDuplicatesCommandLineProgram`, `ReadEndsForMarkDuplicates`
  (+ codec/with-barcodes variants as reached), `LibraryIdGenerator`,
  `OpticalDuplicateFinder` (default `READ_NAME_REGEX`, pixel distance 100),
  `ReadNameParser`, `PhysicalLocation*`, `RepresentativeReadIndexer` as reached
- `picard.sam.DuplicationMetrics`, `DuplicationMetricsFactory`,
  `MathUtil` and `htsjdk Histogram` as used for library-size estimation
  and the ROI histogram
- `picard.flow.FlowBasedKeyCodec` / `FlowReadGroupInfo` if reached
- htsjdk behaviour it depends on: `DuplicateScoringStrategy`, `SAMUtils`
  unclipped start/end, `SortingCollection` ordering, `@PG` header record
  and the `PG:Z` tag added to reads (default `ADD_PG_TAG_TO_READS=true`,
  `PROGRAM_RECORD_ID=MarkDuplicates` with non-colliding ID)

**Behaviour:** same defaults as Picard for every argument wgsextract-cli
doesn't pass. Input is the coordinate-sorted BAM from `samtools sort`.
`--VALIDATION_STRINGENCY SILENT` means: don't reject malformed records.
`--TMP_DIR` is honoured for spill files; memory use must be bounded for
whole-genome inputs (≈1 billion reads), as Picard's `SortingCollection`
is.

**Output:** BAM with duplicates flagged, identical per-record to Picard's;
metrics file with the same `METRICS CLASS` and `HISTOGRAM` sections, same
columns and same values (including `ESTIMATED_LIBRARY_SIZE`, `PERCENT_DUPLICATION`
formatting).

**Accuracy gate for phase 1:** zero differences on the whole test corpus,
including at least one whole real Ultima sample subset (≥ a few million reads).

## Phases 2 and 3 (outline; each gets its own design pass before work starts)

- **GenotypeGVCFs:** single-sample gVCF in, VCF out. Ports the genotyping
  engine, allele-frequency calculator, standard annotations and gVCF block
  handling as reached by the default arguments. Accuracy gate: identical
  records on gVCFs produced by GATK HaplotypeCaller.
- **HaplotypeCaller:** active-region detection, read filters and
  downsampling, local assembly (read-threading graph), Smith-Waterman,
  PairHMM, genotyping, annotations, `-ERC GVCF` with GQ bands, then flow
  mode ADVANCED. The reference is GKL's AVX PairHMM output (float with
  double fallback) on x86-64 — the same baseline as wgsextract-cli's
  `tests/fixtures/gatk-linux-avx2/` — and `--native-pair-hmm-use-double-precision true`.
  Accuracy gate: identical records against that baseline.
  **Open for the phase 3 design pass:** which PairHMM output is the reference
  on every platform. GKL AVX (float, with double fallback) is what Linux x86
  GATK produces by default; Arm64/macOS GATK uses the Java double-precision
  `LoglessPairHMM`, and wgsextract-cli sometimes passes
  `--native-pair-hmm-use-double-precision true`. Reproducing the AVX float
  operation order exactly in Rust is possible but is the hardest part of
  phase 3; matching double precision only is much simpler.

## Decided (by the user)

- Purpose: remove the Java dependency first.
- Accuracy: DNA results identical to GATK's; file bytes needn't match.
- Start with the smallest functionality (MarkDuplicates), then grow.
- I/O library: noodles (pure Rust).
- Tooling on this machine: Rust (rustup), JDK 17 (Homebrew `openjdk@17`) and
  the official GATK 4.6.2.0 release may be installed, user-local. Java/GATK
  are used only as the test oracle.

## My calls (correct me if wrong)

- Pin to GATK 4.6.2.0 / Picard 3.4.0 / htsjdk 4.2.0 — what wgsextract-cli
  pins today.
- One binary, `rgatk`, CLI-compatible with the arguments wgsextract-cli uses.
- Project lives in `/Users/teemu/sorsa/gatkinvestigation` as a new git repo.
- Licensing: rgatk is Apache-2.0, like GATK; ported Picard/htsjdk code keeps their MIT notices in NOTICE.
- Version drift: wgsextract-cli pins `gatk4 ==4.6.2.0` only on Windows
  (`>=4.6.2.0,<5` elsewhere). The port targets 4.6.2.0; a later GATK
  upgrade in wgsextract-cli needs a re-check against the new version.
- Where the accuracy gate runs (phase 1): on this machine. MarkDuplicates is
  pure Java (no GKL kernels), so its results don't depend on the platform.
  The other targets get build-and-smoke checks. A CI matrix is set up when
  phase 3 starts, where platform-dependent numerics matter.
- Scale proof (phase 1): bounded memory is tested by forcing tiny in-memory
  buffers (so spilling to `--TMP_DIR` is exercised) on small inputs, plus one
  real Ultima subset of several million reads, timed against GATK. A
  whole-genome run is a nice-to-have, not part of the gate.

## Left to the builder

- Crate boundaries beyond the above, internal data structures, spill-file
  format, parallelism.
- Exact synthetic test cases, as long as every flow-mode branch in
  `MarkDuplicatesForFlowHelper` and every comparator in the read-end sort is
  exercised.
- How to obtain the public Ultima data subset.
