# rgatk

A pure Rust port of GATK 4.6.2.0 / Picard 3.4.0 `MarkDuplicates` in flow mode. It aims to produce the same duplicate flags, record fields and metrics values as GATK, without any Java or C library dependency.

## Usage

Build (Rust toolchain from `rust-toolchain.toml`; no C or Java toolchain needed):

    export PATH="$HOME/.cargo/bin:$PATH"
    cargo build --release -p rgatk      # binary: target/release/rgatk

The command line wgsextract-cli uses for GATK works unchanged with `rgatk` in place of `gatk`:

    rgatk MarkDuplicates -I sorted.bam -O out.bam -M metrics.txt --TMP_DIR tmpdir \
      --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true \
      --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0

`rgatk MarkDuplicates --help` lists the supported options. Options outside that list, or listed
ones at values rgatk does not implement (e.g. `--REMOVE_DUPLICATES true`), are rejected.

Memory: the hidden option `--RGATK_READ_ENDS_IN_RAM N` (default 16,000,000) caps how many read ends
(one per primary mapped read) and duplicate indexes are held in memory before they are spilled to
`--TMP_DIR` (system temp directory if not given). A read end takes about 56 bytes in memory, so the
default is about 0.9 GB; spill files take about 51 bytes per read end. The result does not depend on
this value.

Output files are written to hidden temporary files beside `-O` / `-M` (`.<name>.XXXXXX.tmp`) and
renamed into place only when everything succeeded; on any error, or on Ctrl-C / SIGTERM / SIGHUP,
rgatk stops, removes them and its spill directory (`rgatk-sort-*` in TMP_DIR), and leaves no output.
A second signal exits at once without cleaning up. SIGKILL (`kill -9`) cannot be handled and
leaves those temporary files behind.

Exit codes:

| Code | Meaning |
|---|---|
| 0 | success |
| 1 | runtime error (unreadable or invalid input, I/O error, ...); no output written |
| 2 | usage error (unknown, missing or out-of-scope option or value) |
| 130 | interrupted by SIGINT, SIGTERM or SIGHUP (the handler cannot tell them apart, so all give 130) |

## Known differences from GATK

The duplicate flags, records and metrics equal GATK 4.6.2.0's on the test corpus and on real Ultima
data (see `docs/superpowers/results/2026-12-phase1-markdup.md`), with these known differences:

- **GATK spilling.** When GATK's read-end sort spills to disk (whole genomes at the JVM's default
  heap), Picard's spill codec drops every read's end coordinate, so GATK silently ignores
  `--FLOW_USE_END_IN_UNPAIRED_READS true` and flags more duplicates, depending on its heap size.
  rgatk always uses the end coordinate (deterministic; equal to non-spilling GATK and to what
  wgsextract-cli intends). To make GATK match, give it enough heap not to spill: it keeps up to
  floor(maxHeap x `SORTING_COLLECTION_SIZE_RATIO` (default 0.25) / 69) read ends in memory, so
  `--java-options -Xmx<N>g` (and/or a higher `--SORTING_COLLECTION_SIZE_RATIO`) raises the limit.
  At `-Xmx8g` that is ~31M read ends (enough for chr20, 9.7M); a ~450M-read whole genome would need
  roughly 124 GB of heap at the default ratio, so on typical machines GATK still spills on WGS. A
  higher ratio risks running out of memory, as the in-heap objects are larger than the 69 bytes the
  limit assumes. rgatk needs no such tuning. Details and measurements:
  [results, "Known difference: GATK spilling"](docs/superpowers/results/2026-12-phase1-markdup.md#known-difference-gatk-spilling).
- **Input must be a coordinate-sorted BAM.** SAM and CRAM input, and BAMs whose `@HD SO` is not
  `coordinate` (e.g. queryname-sorted) or whose records are out of order, are rejected (exit 1).
- **Non-ISO `@RG DT` values that contain digits are rejected.** GATK re-parses `DT` with htsjdk's
  ISO 8601 parser and then Java's `DateFormat` / `Date` parsers; rgatk ports only the first. Values
  without any digit are kept verbatim, as GATK does.
- **Headers with duplicate `@SQ` / `@RG` / `@PG` IDs are rejected** by noodles, rgatk's BAM library.
- **`@RG DT` is rewritten in the local time zone, like GATK** (`TZ`, else the system zone): output
  equals GATK's only when both run in the same zone.
- **Out-of-scope options exit 2** instead of being honoured (see `rgatk MarkDuplicates --help`).
- **Compression level differs** (rgatk: 6, GATK: 2), so file sizes and bytes differ; the
  decompressed records are identical. Log and error messages differ too.

## Tests

    export PATH="$HOME/.cargo/bin:$PATH"
    cargo test --workspace

## Oracle (real GATK, for golden tests)

    scripts/oracle/install.sh            # installs openjdk@17 via Homebrew, downloads GATK 4.6.2.0 into oracle/
    scripts/oracle/gatk --version
    scripts/fetch-reference-sources.sh   # shallow clones Picard 3.4.0 and htsjdk 4.2.0 into reference/

`oracle/` and `reference/` are git-ignored.

## Licence

Apache License 2.0, like GATK (see `LICENSE`; ported Picard/htsjdk notices are in `NOTICE`).
