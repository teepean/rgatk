# Phase 1 results: MarkDuplicates (flow mode) on real Ultima data

Date: 2026-12-04. rgatk at the commit that adds this file; GATK 4.6.2.0 (Picard 3.4.0, htsjdk 4.2.0).

## Verdict

- **Accuracy gate: PASS**, for GATK runs whose read-end sort fits in memory (chr20 at `-Xmx8g`:
  9.7M read ends vs a limit of ~31M). On chr20 of an Ultima HG002 genome (10,093,550 records),
  rgatk's output BAM equals GATK's with zero differences: `bamdiff --strict` (header, every field,
  ordered typed tags), `bamdiff --bytes` (every record's raw decompressed bytes) and `metricsdiff`
  all exit 0, for both the default run and an rgatk forced-spill run. Same on a 10 Mb subset
  (1,425,579 records).
- **Known, accepted difference:** when GATK's own read-end sort spills to disk (whole genomes at
  the JVM's default heap), GATK ignores the end coordinate of every read and flags different (more)
  duplicates; rgatk does not follow it there. See "Known difference: GATK spilling" below.
- **Speed gate: PASS.** Full chr20: rgatk median 37.3 s wall vs GATK 118.3 s
  (3.2x faster), peak RSS 533 MiB vs 3651 MiB (71 MiB with forced spilling). Table below.
- One real difference was found on the way (the `@RG DT` header field) and fixed; see below.

## Data

- Source: Ultima Genomics February 2024 GIAB release, HG002 / NA24385, run Z0027:
  <https://ultimagen-feb-2024-giab.s3.amazonaws.com/Crams/NA24385-Z0027.cram> (+ `.crai`), ~44 GB
  CRAM, aligned and already duplicate-marked by Ultima's pipeline. `@RG ID:Z0027 LB:L5073 PL:ULTIMA
  FO:TGCA…`, reads carry `tp`/`t0` (and `tm` where trimmed); single-end, read names without `:`
  fields (no tile/x/y).
- Reference (to decode the CRAM): Broad GRCh38 `Homo_sapiens_assembly38.fasta` (+ `.fai`) from
  <https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/>.
- Extraction (streamed from the URL, 2 min 43 s), sorted with `samtools sort` as wgsextract does:

      samtools view -@4 -h -T Homo_sapiens_assembly38.fasta -o - <cram-url> chr20 \
        | samtools sort -@4 -o data/ug_chr20.sorted.bam -
      samtools view -@4 -h data/ug_chr20.sorted.bam chr20:1-10000000 \
        | samtools sort -@4 -o data/ug_chr20_10mb.sorted.bam -

  samtools 1.23.1. Files stay in the git-ignored `data/`.

| Input | Size | Records | Primary | Supplementary | Secondary / unmapped | GATK-flagged duplicates |
|---|---:|---:|---:|---:|---:|---:|
| `ug_chr20.sorted.bam` (chr20) | 2.13 GB | 10,093,550 | 9,660,446 | 433,104 | 0 / 0 | 328,459 |
| `ug_chr20_10mb.sorted.bam` (chr20:1-10,000,000) | 285 MB | 1,425,579 | 1,398,471 | 27,108 | 0 / 0 | 26,831 |

(The input carries Ultima's own 0x400 marks, 842,911 on chr20; MarkDuplicates clears and recomputes
them. Metrics for chr20, both tools: UNPAIRED_READS_EXAMINED 9,660,446, SECONDARY_OR_SUPPLEMENTARY_RDS
433,104, UNPAIRED_READ_DUPLICATES 328,459, PERCENT_DUPLICATION 0.034.)

## Commands

Both tools get the wgsextract-cli argument list verbatim:

    MarkDuplicates -I <in> -O <out.bam> -M <metrics> --TMP_DIR <dir> --VALIDATION_STRINGENCY SILENT \
      --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true \
      --FLOW_UNPAIRED_END_UNCERTAINTY 0

GATK runs through `scripts/oracle/gatk` (`java -Duser.language=en -Duser.country=US -Xmx8g -jar
gatk-package-4.6.2.0-local.jar`; GATK's own defaults then give `COMPRESSION_LEVEL 2`, JDK
deflater/inflater since the Intel GKL library is x86-only). The forced-spill rgatk run adds
`--RGATK_READ_ENDS_IN_RAM 1000000` (chr20 has ~9.7M read ends, so they are sorted in ~10 runs on disk).

- Gate: `scripts/gate/markdup-real.sh <input.bam>` — runs the three, times each with
  `/usr/bin/time -l`, then `bamdiff --strict`, `bamdiff --bytes` and `metricsdiff` against GATK.
- Benchmark: `scripts/gate/markdup-bench.sh <input.bam>...` — each configuration 3 times,
  interleaved (GATK, rgatk, rgatk spill per round); raw `/usr/bin/time -l` outputs in
  `data/bench/<input>/<config>.<n>.time`.

## Accuracy results (final build)

| Input | Comparison | rgatk | rgatk forced spill |
|---|---|---|---|
| chr20 | `bamdiff --strict` | 10,093,550 records, 0 record diffs, 0 header diffs | same |
| chr20 | `bamdiff --bytes` | 10,093,550 records byte-identical | same |
| chr20 | `metricsdiff` | identical | identical |
| chr20 1-10 Mb | `bamdiff --strict` | 1,425,579 records, 0 record diffs, 0 header diffs | same |
| chr20 1-10 Mb | `bamdiff --bytes` | 1,425,579 records byte-identical | same |
| chr20 1-10 Mb | `metricsdiff` | identical | identical |

The benchmark's own outputs (last of the 3 repetitions, final build) were checked the same way:
all 12 comparisons (2 inputs x 2 rgatk configurations x `--strict` / `--bytes` / `metricsdiff`)
exit 0.

Golden suite (`cargo test --workspace`, 15 fixtures x 4 argument sets, normal and with spills): pass.

### Difference found: `@RG DT` is rewritten by htsjdk

The first gate run (before any change) had every record and the metrics identical but one header
difference: GATK wrote `DT:2024-01-12T00:03:56+0200` where the input (and rgatk) had
`DT:2024-01-11T14:03:56-0800`. htsjdk's `SAMTextHeaderCodec.parseRGLine` parses every `@RG DT` with
`DateParser` (and, if that fails, `java.text.DateFormat` and `new Date(String)`) and stores it back
via `Iso8601Date.toString()`: `yyyy-MM-dd'T'HH:mm:ssZ`, milliseconds truncated, **in the JVM's
default time zone** (the machine here is in EET). rgatk now ports `DateParser` and the formatting
(`crates/rgatk-markdup/src/run_date.rs`; zone from `TZ` or the system zone, as Java picks it). DT
values `DateParser` rejects are kept verbatim when they contain no number (Java's fallbacks cannot
parse them either) and are a clear error otherwise (the `java.text`/`java.util` fallback parsers
are not ported). New fixture `run_dates` (13 DT forms incl. DST, half-hour offsets, lenient
overflow, pre-epoch truncation); its golden output is generated with `TZ=America/St_Johns`.

## Known difference: GATK spilling

**Facts** (Picard 3.4.0 / htsjdk 4.2.0 source, GATK 4.6.2.0 runs):

- `MarkDuplicates` keeps read ends in an htsjdk `SortingCollection`, which spills to TMP_DIR above
  `(int)(maxMemory * SORTING_COLLECTION_SIZE_RATIO / 69)` read ends (`MarkDuplicates.java:483`;
  default ratio 0.25; 69 bytes is `ReadEndsForMarkDuplicates.SIZE_OF`).
- Once it spills, every read end is written and read back through
  `ReadEndsForMarkDuplicatesCodec`, which stores `read2Coordinate` only when
  `orientation > ReadEnds.R` (`ReadEndsForMarkDuplicatesCodec.java:57-64, 89-98`), i.e. only for
  pairs. In flow mode `read2Coordinate` holds a fragment's end coordinate (`ReadEnds.java:38`), so
  every fragment comes back with `read2Coordinate = -1`: `--FLOW_USE_END_IN_UNPAIRED_READS true` is
  effectively ignored, and tie-breaks also depend on where the spill files were cut (i.e. on the
  JVM heap size).
- wgsextract-cli passes no `-Xmx`, so the JVM default heap (1/4 of RAM) applies and whole genomes
  spill (a 32 GB machine gives an 8 GB heap, ~31M read ends).
- wgsextract-cli's own comment (`src/wgsextract_cli/commands/alignment/backends.py:98-100`):
  "single-end reads are duplicates only when both ends match", i.e. the non-spilling behaviour is
  the intended one.

**Measurement** (`data/ug_chr20_10mb.sorted.bam`, wgsextract arguments as in "Commands"):

| Run | Command | Read ends kept in memory | Duplicates | PERCENT_DUPLICATION |
|---|---|---:|---:|---:|
| GATK 4.6.2.0, no spill | `scripts/oracle/gatk MarkDuplicates <wgsextract args>` (`-Xmx8g`) | ~31M (all 1.4M fit) | 26,831 | 0.019186 |
| GATK 4.6.2.0, forced spill | same + `--SORTING_COLLECTION_SIZE_RATIO 0.001` | 124,491 ("Will retain up to 124491 data points") | 98,334 | 0.070315 |
| rgatk, any `--RGATK_READ_ENDS_IN_RAM` | `rgatk MarkDuplicates <wgsextract args>` | any | 26,831 | 0.019186 |

rgatk's spill format keeps every field, so its result does not depend on memory.

**Decision (user):** rgatk keeps always using the end coordinate: it is deterministic, equals
non-spilling GATK (verified above, zero differences) and matches what wgsextract-cli intends. On
inputs where GATK spills, rgatk's duplicates differ from GATK's by design.

**GATK-side mitigation** (to make GATK match rgatk, e.g. for a comparison): give GATK enough heap
that it does not spill. It keeps up to floor(maxHeap x `SORTING_COLLECTION_SIZE_RATIO` / 69) read
ends in memory, so `--java-options -Xmx<N>g` (and/or a higher `--SORTING_COLLECTION_SIZE_RATIO`)
raises the limit. At `-Xmx8g` that is ~31M read ends, which covers chr20 (9.7M). A ~450M-read whole
genome would need roughly 124 GB of heap at the default ratio, so on typical machines GATK will
still spill on WGS. Caution (not measured): a higher ratio risks running out of memory, because the
in-heap read-end objects are larger than the 69-byte codec size the limit is computed from. rgatk
needs no such tuning. (`scripts/oracle/gatk` keeps `-Xmx8g`; chr20 did not spill.)

## Performance

Machine: Apple M5 (10 cores: 4 performance + 6 efficiency), 32 GB RAM, internal SSD, macOS 27.0.1;
OpenJDK 17.0.21.1 (Homebrew); rustc 1.99.1. Other work on the machine was idle during the runs.

### Benchmark (final build, 3 runs each)

| Input | Reads | Config | Wall s, median (min–max) | User+sys CPU s, median (min–max) | Peak RSS MiB, median (min–max) | Output MB |
|---|---:|---|---:|---:|---:|---:|
| chr20:1-10 Mb | 1,425,579 | GATK 4.6.2.0 (n=3) | 18.4 (18.3–18.5) | 26.8 (25.5–27.4) | 3577 (3288–3981) | 342.4 |
| chr20:1-10 Mb | 1,425,579 | rgatk (n=3) | 5.2 (5.2–5.4) | 26.9 (26.2–26.9) | 90 (89–90) | 289.2 |
| chr20:1-10 Mb | 1,425,579 | rgatk forced spill (n=3) | 5.4 (5.3–5.4) | 26.8 (26.8–27.0) | 68 (68–68) | 289.2 |
| chr20 | 10,093,550 | GATK 4.6.2.0 (n=3) | 118.3 (116.8–121.9) | 151.8 (151.3–157.5) | 3651 (3462–3791) | 2556.1 |
| chr20 | 10,093,550 | rgatk (n=3) | 37.3 (36.6–37.5) | 195.2 (193.3–195.6) | 533 (533–533) | 2163.8 |
| chr20 | 10,093,550 | rgatk forced spill (n=3) | 37.4 (36.8–39.6) | 194.2 (193.7–195.1) | 71 (71–71) | 2163.8 |

Reads = all records in the input. rgatk is 3.2x (chr20) / 3.5x (10 Mb) faster in wall time at
1/7 (default) or 1/50 (forced spill) of GATK's peak RSS. rgatk uses more total CPU on chr20 (195 s vs
152 s) because it compresses at level 6 on up to 8 threads where GATK uses level 2 on one; by default
it keeps up to 16,000,000 read ends in RAM (all 9.7M here, 533 MiB peak); the forced-spill run shows
the bounded-memory mode costs no measurable wall time.

Wall = elapsed; CPU = user + sys; peak RSS = `/usr/bin/time -l` "maximum resident set size"
(MiB). Output sizes differ only through compression: GATK writes level 2 (JDK deflater), rgatk
noodles' default level 6; the records are byte-identical.

### Before / after optimisation (chr20, single gate runs)

| Build | GATK wall | rgatk wall | rgatk CPU | rgatk peak RSS | rgatk spill wall | rgatk spill peak RSS |
|---|---:|---:|---:|---:|---:|---:|
| Before (single-threaded BGZF) | 120.7 s | 141.0 s | 138.9 s | 787 MiB | 140.8 s | 93 MiB |
| After (final) | 118.9 s | 36.7 s | 195.9 s | 533 MiB | 36.9 s | 71 MiB |

Profiling (`sample`) showed the single-threaded run bound by BGZF inflate/deflate. Changes:
BGZF decompression (both passes, up to 4 workers) and compression (up to 8 workers) moved to noodles'
`MultithreadedReader`/`MultithreadedWriter` (pure Rust, zlib-rs; compression level unchanged), the
external sorter uses `sort_unstable_by` (the comparators are total orders), and read ends are
spill-encoded into a stack array. The main thread is now the limit (pass 1 record decoding: tag
lookups, sequence iteration, flow scoring); the other deferred hot spots (double RG decoding,
per-record library `String`, linear PG dedupe) did not show up as significant and were left alone.

## Platform check

`rustup target add` + `cargo check --release -p rgatk --target <t>` (rustc 1.99.1, after adding the
`jiff` dependency): all succeed — x86_64-unknown-linux-gnu, aarch64-unknown-linux-gnu,
x86_64-pc-windows-msvc, aarch64-pc-windows-msvc, x86_64-apple-darwin (host aarch64-apple-darwin is
built and tested natively). No C toolchain was needed. Re-checked for the same 5 targets after the
final review added the `ctrlc` dependency (signal handling; pure Rust over the OS APIs via `nix`,
`windows-sys`, `dispatch2`): all succeed.
