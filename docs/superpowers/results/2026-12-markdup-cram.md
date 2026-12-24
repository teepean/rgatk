# CRAM I/O, GATK/Picard command-line compatibility and multithreading: results

GATK 4.6.2.0 (Picard 3.4.0, htsjdk 4.2.0). Paths below are relative to `reference/picard/src/main/java/picard/sam/markduplicates/`
unless they name another repository.

## Verdict

Date: 2026-12-05. rgatk at the commit that adds this section; GATK 4.6.2.0 (Picard 3.4.0, htsjdk
4.2.0). Real-data gate of the CRAM / command-line / multithreading phase (Task 12).

- **Accuracy gate: PASS.** Six workloads (the user's whole-genome CRAM to BAM and to CRAM, chr20 of
  the public Ultima HG002 CRAM to BAM and to CRAM, and Phase 1's chr20 and chr20:1-10 Mb BAMs to
  BAM), each with rgatk at default settings and with forced read-end spilling: all 32 comparisons
  against GATK (`bamdiff --strict`, `bamdiff --bytes` for BAM output, `metricsdiff`) report zero
  differences. BAM output from CRAM input is byte-identical to GATK's record for record, 32.7M
  records on the user's genome. No code change was needed.
- **Determinism:** every benchmark run (rgatk at 1, 4 and default threads, 3 repetitions, 4
  workloads) gave the same output as the first: BAM files identical by MD5, CRAM records identical
  (`bamdiff --strict -R`, first repetition) and metrics identical (every repetition).
- **Speed gate: PASS on every target but one.** rgatk at default threads beats GATK on every
  workload: 6.0x on the user CRAM to BAM (66.7 s vs 397.5 s), 8.2x to CRAM (74.6 s vs 608.7 s),
  5.1x on chr20 BAM to BAM (21.9 s vs 112.7 s; target ≤ 41 s); the 10 Mb gate passes with zero
  `--bytes` diffs at 2.9 s (target ≤ 5.7 s). **Not met:** the brief's 10 Mb target of ≤ 5.7 s at
  `--RGATK_THREADS 1` (measured 17.4 s, GATK 16.9 s). It cannot be met without changing the output:
  with one thread, level-6 BGZF compression of the 1.7 GB of output records alone takes ~10.5 s,
  and even uncompressed output (level 0) takes 6.8 s. Phase 1's 5.2 s was measured with 4 + 8 BGZF
  worker threads; "1 thread" now means no worker threads at all (Task 9). See "Thread scaling".
- **Platform check: PASS** (5 cross targets, `cargo check`).

## Data

| Input | Format | Reference | Records | Primary mapped | Secondary / supplementary | Unmapped | Duplicates, GATK (PERCENT_DUPLICATION) |
|---|---|---|---:|---:|---:|---:|---:|
| User CRAM, whole genome | CRAM 3.0 | hs37d5 | 32,659,945 | 30,928,422 | 1,430,856 | 300,667 | 1,123,938 (0.03634) |
| chr20 CRAM (`ug_chr20.cram`) | CRAM 3.0 | GRCh38 | 10,093,550 | 9,660,446 | 433,104 | 0 | 328,459 (0.034) |
| chr20 BAM (`ug_chr20.sorted.bam`) | BAM | – | 10,093,550 | 9,660,446 | 433,104 | 0 | 328,459 (0.034) |
| chr20:1-10 Mb BAM (`ug_chr20_10mb.sorted.bam`) | BAM | – | 1,425,579 | 1,398,471 | 27,108 | 0 | 26,831 (0.019186) |

- **User CRAM** (`~/Downloads/MyHeritage_full_sequencing.cram`, 2.0 GB): Ultima single-end whole
  genome, CRAM 3.0 (samtools-written), `@HD SO:coordinate`, one `@RG`, 85 `@SQ` (GRCh37 names,
  each with `M5`, no `UR`). Reference `hs37d5.fa` (+ `.fai`), checked against every `M5` by rgatk.
  Private: it and every output stay in the git-ignored `data/gate/myheritage*`; this document holds
  aggregate numbers only.
- **chr20 CRAM** (`data/ug_chr20.cram`, 1.09 GB): chr20 of the public Ultima HG002 CRAM used in
  Phase 1 (<https://ultimagen-feb-2024-giab.s3.amazonaws.com/Crams/NA24385-Z0027.cram>, CRAM 3.0,
  3,366 `@SQ` with `M5` and `UR`), copied byte for byte by `scripts/gate/cram-region-copy.sh`: the
  file definition and header container, the 1,010 containers holding chr20 (ranged `curl`
  with offsets from the `.crai`; none of them holds another reference) and the remote file's EOF
  container. `samtools quickcheck` ok, `samtools view -c` = 10,093,550, the record count of
  Phase 1's `ug_chr20.sorted.bam` (extracted from the same file). The samtools re-encoding fallback
  was not needed. Reference: Broad GRCh38 `Homo_sapiens_assembly38.fasta` (+ `.fai`).
- **chr20 BAM** and **chr20 1-10 Mb BAM**: Phase 1's `ug_chr20.sorted.bam` and
  `ug_chr20_10mb.sorted.bam` (see `2026-12-phase1-markdup.md`).

## Commands

Both tools get wgsextract-cli's argument list verbatim, plus `-R` for CRAM:

    MarkDuplicates -I <in> -O <out.bam|out.cram> -M <metrics> --TMP_DIR <dir> \
      --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true \
      --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0 [-R <ref.fa>]

GATK runs through `scripts/oracle/gatk` with `GATK_XMX=16g` (`java -Duser.language=en
-Duser.country=US -Xmx16g -jar gatk-package-4.6.2.0-local.jar`; JDK deflater/inflater, as the Intel
GKL library is x86-only).

- Data: `scripts/gate/cram-region-copy.sh <url> chr20 data/ug_chr20.cram`.
- Gate: `scripts/gate/markdup-real.sh INPUT [-R ref.fa] [--out-format bam|cram] [OUTDIR]` runs GATK,
  rgatk (default threads) and rgatk with `--RGATK_READ_ENDS_IN_RAM 1000000` (forced read-end
  spilling), each timed with `/usr/bin/time -l`; fails unless GATK's "Will retain up to N data
  points" is at least the input's primary mapped count (`samtools view -c -F 0x904`), i.e. GATK did
  not spill; then compares each rgatk output with GATK's: `bamdiff --strict [-R]` (header, every
  field, typed tags; CRAM decoded with the same reader on both sides), `metricsdiff`, and for BAM
  output `bamdiff --bytes` (every record's raw bytes).
- Benchmark: `scripts/gate/markdup-bench.sh [-R ref.fa] [--out-format bam|cram] INPUT...` runs GATK
  and rgatk at each `RGATK_THREADS_LIST` entry (default `1 4 0`, 0 = default), `REPS` (3) times
  interleaved, `GATK_REPS` of them with GATK; it also checks that every rgatk run's output and
  metrics equal the first rgatk run's (BAM: MD5 of the whole file, with a fixed
  `--PROGRAM_GROUP_COMMAND_LINE`: when the bench ran, rgatk still recorded `--RGATK_THREADS` in
  `@PG CL`; it no longer does, so the fixed command line is now redundant; CRAM:
  `bamdiff --strict -R`, first repetition).
- Every gate in sequence: `scripts/gate/markdup-gate-all.sh [--genome CRAM REF] [--chr20-ref
  GRCh38.fa]` (the six workloads below, deleting the large outputs of each passing gate, sampling
  disk use every 30 s). The results here: `GENOME_NAME=myheritage LOG_PREFIX=task12
  scripts/gate/markdup-gate-all.sh --genome <user CRAM> <hs37d5.fa> --chr20-ref
  data/ref/Homo_sapiens_assembly38.fasta` (logs `data/gate/task12-*.log`).
- Every benchmark in sequence, after the gates: `scripts/gate/markdup-bench-all.sh [--genome CRAM
  REF]` (the whole genome to BAM and to CRAM with GATK's gate-run timing copied in, per ruling R1
  below; chr20 BAM and 10 Mb BAM with 3 GATK runs each). The results here:
  `GENOME_NAME=myheritage LOG_PREFIX=task12-bench scripts/gate/markdup-bench-all.sh --genome
  <user CRAM> <hs37d5.fa>`.
- Single-thread time by compression level (diagnosis; a non-default level changes the output
  bytes): `scripts/gate/markdup-level-probe.sh data/ug_chr20_10mb.sorted.bam` runs
  `--RGATK_THREADS 1 --COMPRESSION_LEVEL 6`, `1` and `0`.

## Accuracy results

`scripts/gate/markdup-real.sh` per workload; "rgatk" is the default run, "spill" the run with
`--RGATK_READ_ENDS_IN_RAM 1000000`. GATK kept up to 62,245,902 read ends in memory ("Will retain
up to N data points" at `-Xmx16g`), above every input's primary mapped count, so it did not spill.

| Workload | Records | `bamdiff --strict` (rgatk / spill) | `bamdiff --bytes` (rgatk / spill) | `metricsdiff` (rgatk / spill) |
|---|---:|---|---|---|
| User CRAM → BAM (`-R hs37d5.fa`) | 32,659,945 | 0 record, 0 header diffs / same | 0 record diffs / same | identical / identical |
| User CRAM → CRAM (`-R hs37d5.fa`) | 32,659,945 | 0 record, 0 header diffs / same | – (CRAM) | identical / identical |
| chr20 CRAM → BAM (`-R` GRCh38) | 10,093,550 | 0 record, 0 header diffs / same | 0 record diffs / same | identical / identical |
| chr20 CRAM → CRAM (`-R` GRCh38) | 10,093,550 | 0 record, 0 header diffs / same | – (CRAM) | identical / identical |
| chr20 BAM → BAM (Phase 1 regression) | 10,093,550 | 0 record, 0 header diffs / same | 0 record diffs / same | identical / identical |
| chr20:1-10 Mb BAM → BAM (Phase 1 regression) | 1,425,579 | 0 record, 0 header diffs / same | 0 record diffs / same | identical / identical |

Every gate printed `GATE PASS: zero differences`. CRAM outputs are compared after decoding both
with the same reader and the same reference (`bamdiff -R`); CRAM file bytes are not a goal.
`cargo test --workspace` (no Java needed): 304 tests pass.

## Thread scaling and speed

Machine: Apple M5 (10 cores: 4 performance + 6 efficiency), 32 GB RAM, internal SSD, macOS 27.0.1;
OpenJDK 17.0.21.1 (Homebrew), GATK at `-Xmx16g`; rustc 1.99.1. Nothing else ran during the timings.

Runs (controller ruling R1, to fit the time budget): GATK on the user's whole genome runs **once
per output format** (its gate run is its benchmark timing); every other configuration runs 3 times
(`markdup-bench.sh`), interleaved per repetition, and the table gives median (min–max). chr20 and
10 Mb have 3 fresh GATK runs each at `-Xmx16g` (Phase 1's 8 GB runs: chr20 118.3 s, 10 Mb 18.4 s).
"default" = no `--RGATK_THREADS` (10 threads here). Wall = elapsed; CPU = user + sys; RSS =
`/usr/bin/time -l` maximum resident set size.

| Workload | Config | Wall s | CPU s | Peak RSS MiB | Output MB |
|---|---|---:|---:|---:|---:|
| User CRAM → BAM (32.7M records) | GATK 4.6.2.0 (n=1) | 397.5 | 500.9 | 5455 | 5392.8 |
| | rgatk `--RGATK_THREADS 1` (n=3) | 369.1 (368.4–369.9) | 368.3 | 1402 (1279–1417) | 4709.0 |
| | rgatk `--RGATK_THREADS 4` (n=3) | 82.4 (82.2–82.7) | 526.2 | 2493 (2122–2600) | 4709.0 |
| | rgatk default (n=3) | **66.7** (66.4–68.8) | 575.7 | 2532 (2403–2782) | 4709.0 |
| User CRAM → CRAM | GATK 4.6.2.0 (n=1) | 608.7 | 646.0 | 5171 | 1974.5 |
| | rgatk `--RGATK_THREADS 1` (n=3) | 391.8 (388.3–395.4) | 390.5 | 1651 (1645–1661) | 2283.0 |
| | rgatk `--RGATK_THREADS 4` (n=3) | 93.1 (88.8–93.4) | 559.0 | 2835 (2781–2837) | 2283.0 |
| | rgatk default (n=3) | **74.6** (72.0–79.3) | 623.6 | 2809 (2789–3017) | 2283.0 |
| chr20 BAM → BAM (10.1M records) | GATK 4.6.2.0 (n=3) | 112.7 (112.4–112.8) | 145.2 | 4638 (4378–5241) | 2556.1 |
| | rgatk `--RGATK_THREADS 1` (n=3) | 129.5 (129.1–129.9) | 129.2 | 539 (539–540) | 2163.8 |
| | rgatk `--RGATK_THREADS 4` (n=3) | 26.8 (26.6–26.9) | 170.3 | 585 (584–585) | 2163.8 |
| | rgatk default (n=3) | **21.9** (21.9–22.6) | 193.9 | 661 (661–662) | 2163.8 |
| chr20:1-10 Mb BAM → BAM (1.4M records) | GATK 4.6.2.0 (n=3) | 16.9 (16.6–17.1) | 25.3 | 5722 (5559–6000) | 342.4 |
| | rgatk `--RGATK_THREADS 1` (n=3) | 17.4 (17.3–17.4) | 17.3 | 96 (96–96) | 289.2 |
| | rgatk `--RGATK_THREADS 4` (n=3) | 3.5 (3.5–3.6) | 22.8 | 139 (139–140) | 289.2 |
| | rgatk default (n=3) | **2.9** (2.9–3.0) | 25.5 | 186 (159–206) | 289.2 |

Single gate runs (default threads; not repeated) of the other workloads:

| Workload | GATK wall / RSS | rgatk wall / RSS | rgatk forced spill wall / RSS |
|---|---:|---:|---:|
| chr20 CRAM → BAM | 202.1 s / 5599 MiB | 37.2 s / 1369 MiB | 38.5 s / 1067 MiB |
| chr20 CRAM → CRAM | 345.9 s / 5033 MiB | 40.5 s / 2062 MiB | 40.7 s / 1824 MiB |
| User CRAM → BAM | 397.5 s / 5455 MiB | 68.8 s / 2624 MiB | 68.9 s / 1049 MiB |
| User CRAM → CRAM | 608.7 s / 5171 MiB | 74.0 s / 2698 MiB | 72.6 s / 2006 MiB |
| chr20 BAM → BAM | 111.7 s / 5515 MiB | 22.2 s / 664 MiB | 22.0 s / 251 MiB |

Gate targets: rgatk default wall ≤ GATK wall on each workload (6.0x, 8.2x, 5.1x, 5.8x faster:
met); chr20 BAM → BAM default ≤ 41 s (21.9 s: met; Phase 1 37.3 s); 10 Mb `markdup-real.sh` →
`GATE PASS` with zero `--bytes` diffs (met) and rgatk ≤ 5.7 s at the default (2.9 s: met). The
plan also asked for ≤ 5.7 s at `--RGATK_THREADS 1`; the controller ruled that target a plan defect
and replaced it with parity with GATK's wall time (below): 17.4 s vs GATK's 16.9 s on 10 Mb (3%
slower), and 129.5 s vs 112.7 s on chr20 (15% slower).

Observations:

- **Scaling.** From 1 to 4 threads rgatk gets 4.5x (user CRAM → BAM), 4.2x (→ CRAM) and 4.8x
  (chr20 BAM); from 1 to 10 (4 performance + 6 efficiency cores) 5.5x, 5.3x and 5.9x. Total CPU
  grows with threads (368 s → 576 s on the user CRAM → BAM): coordination, and the slower efficiency
  cores.
- **Single thread vs GATK.** On CRAM input rgatk with one thread is faster than GATK (369 s vs
  398 s to BAM, 392 s vs 609 s to CRAM); on BAM input it is slower, 15% on chr20 (129.5 s vs
  112.7 s) and 3% on 10 Mb, because it compresses its BAM output at level 6 where GATK uses level 2
  (and GATK's JVM uses more than one core: 145 s CPU in 113 s).
- **`--RGATK_THREADS 1` on 10 Mb: the plan's ≤ 5.7 s is unreachable by design** (controller
  ruling, Task 12). The spec defines `--RGATK_THREADS 1` as no worker threads at all (Task 9), and
  BAM bytes must be identical for every thread count, so the compression level cannot drop at one
  thread; the 5.7 s target came from Phase 1's 5.2 s, which used up to 4 inflate and 8 deflate BGZF
  worker threads. The ruling replaced the target with parity with GATK: measured 17.4 s vs GATK's
  16.9 s on 10 Mb, 129.5 s vs 112.7 s on chr20 (previous bullet). Profile by compression level
  (single runs of `scripts/gate/markdup-level-probe.sh`; a non-default level changes the output
  bytes, so diagnosis only): level 6 17.3 s, level 1 8.9 s, level 0 (stored, 1.75 GB) 6.8 s.
  Deflating the output alone takes ~10.5 s on one core, and the remaining 6.8 s (two passes of
  BGZF inflate, record work, store-only BGZF output) already exceeds 5.7 s.
- **Memory.** rgatk's peak RSS is below GATK's on every run (GATK at `-Xmx16g`: 4.6–5.7 GB). CRAM
  input runs peak higher than BAM, as expected: at default threads 2.5 GB (→ BAM) and 2.8 GB
  (→ CRAM) on the whole genome vs 0.66 GB for chr20 BAM → BAM. Containers in flight grow with the
  thread count (`--RGATK_THREADS 1`: 1.4 / 1.65 GB), and the decoder holds the current contig's
  upper-cased sequence (hs37d5 chr1: 249 Mb). The default `--RGATK_READ_ENDS_IN_RAM`
  (16M; the user CRAM has 30.9M read ends) also counts: the forced-spill run peaks at 1.05 GB to BAM.
- **CRAM output size.** rgatk's CRAM (noodles' default codecs) is 16% larger than GATK's (2,283 MB
  vs 1,975 MB on the user's genome); records are identical. BAM output is smaller (level 6 vs 2).

Disk: peak extra use during the gate and benchmark was 14.7 GB (67.2 GB free at the start); each
run's large outputs were deleted once its comparisons were logged.

## Platform check

`rustup target add` + `cargo check --release -p rgatk --target <t>` (rustc 1.99.1): all succeed —
x86_64-unknown-linux-gnu, aarch64-unknown-linux-gnu, x86_64-pc-windows-msvc,
aarch64-pc-windows-msvc, x86_64-apple-darwin (host aarch64-apple-darwin built and tested natively).
No C toolchain was needed.

## Command-line compatibility (summary)

Every option of `gatk MarkDuplicates --help --showHidden` (4.6.2.0) and Picard 3.4.0 is in
`crates/rgatk/src/markdup_options.rs` with one class; enforcement is driven by the class (Task 1).
Syntax: GATK/Barclay (`--NAME value`, `--NAME=value`, GATK short names incl. multi-letter ones,
`--arguments_file`), Picard legacy (`NAME=value`, chosen by Picard's own rule), and invocation as
`rgatk MarkDuplicates`, or as `gatk MarkDuplicates` / `picard MarkDuplicates` through a symlink or
copy named `gatk` / `picard` (`--java-options` accepted and ignored). Oracle goldens:
`tests/golden/cli/spellings.{exit,resolved}.tsv` and the case goldens in
`tests/golden/markdup/cases/`.

| Class | Options | Behaviour |
|---|---|---|
| Implemented (same effect as GATK, GATK goldens) | `INPUT`, `OUTPUT`, `METRICS_FILE`, `REFERENCE_SEQUENCE`, `TMP_DIR`, `arguments_file`, all nine `FLOW_*`, `VALIDATION_STRINGENCY` (`SILENT`, `LENIENT`), `ASSUME_SORTED`, `ASSUME_SORT_ORDER` (`coordinate`), `PROGRAM_RECORD_ID`, `PROGRAM_GROUP_NAME` / `_VERSION` / `_COMMAND_LINE`, `COMMENT`, `CLEAR_DT`, `ADD_PG_TAG_TO_READS`, `TAGGING_POLICY`, `REMOVE_DUPLICATES`, `CREATE_INDEX`, `CREATE_MD5_FILE`, `COMPRESSION_LEVEL`, `help`, `version` | Output equals GATK's (records, metrics); values outside what rgatk implements (`FLOW_MODE false`, `VALIDATION_STRINGENCY STRICT`, another sort order, more than one `INPUT`) exit 2 naming the option. |
| No effect in flow mode (accepted at any value) | `DUPLICATE_SCORING_STRATEGY` (null refused), `OPTICAL_DUPLICATE_PIXEL_DISTANCE`, `MAX_OPTICAL_DUPLICATE_SET_SIZE`, `REMOVE_SEQUENCING_DUPLICATES`, `showHidden` | Cited from the Java source ("Options with no effect in flow mode" below). |
| Performance (checked, ignored) | `MAX_RECORDS_IN_RAM`, `SORTING_COLLECTION_SIZE_RATIO`, `MAX_FILE_HANDLES_FOR_READ_ENDS_MAP`, `MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP`, `USE_JDK_DEFLATER`, `USE_JDK_INFLATER`, `VERBOSITY`, `QUIET` | Memory/logging knobs of the JVM implementation; rgatk's output does not depend on them. |
| Refused unless at the default | `READ_NAME_REGEX`, `TAG_DUPLICATE_SET_MEMBERS`, `DUPLEX_UMI`, `BARCODE_TAG`, `READ_ONE_BARCODE_TAG`, `READ_TWO_BARCODE_TAG`, `MOLECULAR_IDENTIFIER_TAG` | Exit 2 with a message naming the option. |
| rgatk extensions | `RGATK_THREADS` (default: available parallelism; 1 = no worker threads), `RGATK_READ_ENDS_IN_RAM` | GATK and Picard MarkDuplicates have no thread option (`--help --showHidden` lists none). Neither changes the output. |

## Known differences (all, this phase)

Apart from GATK spilling (a deliberate choice: rgatk equals non-spilling GATK), each is outside the
accuracy bar (file bytes, exit codes, sidecar names, inputs GATK cannot read) or a refusal with a
clear error; none changes a record or metric that rgatk writes.

- **GATK spilling** (Phase 1, unchanged): when GATK's read-end sort spills, it drops every read's
  end coordinate and flags different duplicates; rgatk keeps the non-spilling result at any memory
  setting (user decision). The gate runs GATK with `GATK_XMX=16g` and fails if GATK's "Will retain
  up to N data points" is below the input's primary mapped count. Here: 62,245,902 ≥ 30,928,422 for
  the user CRAM.
- **Reference index:** GATK fails CRAM input when the FASTA has no `.fai`; rgatk indexes the FASTA
  in memory (stderr note) and goes on.
- **`@SQ LN`:** with CRAM input or output, rgatk refuses (exit 1, naming the contig, before any
  output) an `@SQ` whose `LN` differs from the FASTA's length, even with no `M5` and no reads on
  that contig; GATK completes such a run (checked with the oracle in Task 6). An `M5` that differs
  from the FASTA, or an `M5` on a contig the FASTA lacks, is refused the same way.
- **`COMPRESSION_LEVEL` out of range** (e.g. 10): rgatk exits 2 (usage), GATK exits 3.
- **CRAM index name:** `CREATE_INDEX true` with CRAM output writes a CRAM index `<out>.cram.crai`;
  htsjdk writes a BAI over the CRAM named `<out>.cram.bai`, which only htsjdk reads.
- **CRAM 3.1 input** is accepted (noodles reads it); GATK (htsjdk 4.2.0) reads only 2.1/3.0.
- **CRAM output bytes** are not deterministic from run to run (noodles' tag-encoding order comes
  from a `HashMap`), and not equal to GATK's; the records are (compared with `bamdiff --strict -R`,
  above). BAM output is byte-identical for any thread count, `--RGATK_THREADS` given or not: the
  option (any spelling) is left out of the command line recorded in `@PG CL` and the metrics
  header (test `bam_bytes_do_not_depend_on_thread_option`).
- **CRAM encode refusals:** rgatk stops with an error naming the read (and suggests BAM output)
  for a placed read with SEQ `*` and a read-consuming CIGAR, a CIGAR over 65,535 operations, a
  CIGAR/SEQ length mismatch, or a read past its contig's end; GATK writes all but the third. None
  occurs in the real-data inputs.
- The CRAM-specific decode/encode differences (read named `*`, htsjdk-written CRAM inputs, `M5` on
  BAM→CRAM output) are listed under "Known differences (CRAM)" below.

## Options with no effect in flow mode

rgatk accepts these options at any value GATK parses and ignores them (`NoEffect` in
`crates/rgatk/src/markdup_options.rs`, which carries the same citations). The evidence is the
Java source: flow mode rejects pairs and the fixtures are single-end, so no golden can show an
optical or scoring effect. The golden cases `scoring_total`, `scoring_random` and
`remove_seq_dups` (every fixture), `optical` (`read_names`) and `tag_optical` (`basic`) in
`tests/fixtures/markdup/cases.tsv` only guard against regressions: GATK's output and metrics for
them equal its `wgse` run on the same input record for record (checked when the goldens were made;
45 runs).

Why optical duplicates never exist in flow mode: `MarkDuplicatesForFlowHelper.generateDuplicateIndexes`
(`MarkDuplicatesForFlowHelper.java:84`) replaces `MarkDuplicates.generateDuplicateIndexes`
(`MarkDuplicates.java:739`, whose `handleChunk` calls `markDuplicatePairs`, `:751-757`, `:801`).
It throws if any pair was collected (`MarkDuplicatesForFlowHelper.java:87-88`; `buildReadEnds`
already throws on a paired read with a mapped mate, `:172-173`) and marks only fragments
(`markDuplicateFragments`, `:134`, `:150`; `MarkDuplicates.java:954`, which has no optical code).
Optical detection (`AbstractMarkDuplicatesCommandLineProgram.trackOpticalDuplicates`, called only
at `MarkDuplicates.java:892`) and the optical duplicate indexes (filled only at
`MarkDuplicates.java:905-912`) both live in `markDuplicatePairs`.

| Option | Java lines | Why no effect in flow mode |
|---|---|---|
| `DUPLICATE_SCORING_STRATEGY` (`-DS`) | `MarkDuplicates.java:247`, `:665`, `:615`, `:647`; `MarkDuplicatesForFlowHelper.java:183`, `:346-366`; htsjdk `DuplicateScoringStrategy.java:73-116` | `MarkDuplicates.buildReadEnds` stores the strategy's score (`:665`), then `MarkDuplicatesForFlowHelper.buildReadEnds` overwrites `ends.score` with the flow score (`:183`), cached under its own transient attribute (`:55`, `:351`), so the two never mix. The other use, the second end of a pair (`:615` via `getReadDuplicateScore`, `:647`), is unreachable without pairs. Computing the strategy's score has no side effect besides its own cache. Exception: `null` makes GATK fail with a NullPointerException at the first read end (`switch` on null, `DuplicateScoringStrategy.java:78`), so rgatk refuses null (exit 2). |
| `OPTICAL_DUPLICATE_PIXEL_DISTANCE` | `util/AbstractOpticalDuplicateFinderCommandLineProgram.java:61`, `:74`; `util/OpticalDuplicateFinder.java:169`, `:191`, `:240` | Read only by `OpticalDuplicateFinder.findOpticalDuplicates`, called only from `trackOpticalDuplicates` (`util/AbstractMarkDuplicatesCommandLineProgram.java:346`), reached only from `markDuplicatePairs` (`MarkDuplicates.java:892`), which flow mode never calls (above). `READ_PAIR_OPTICAL_DUPLICATES` therefore stays 0 (`util/AbstractMarkDuplicatesCommandLineProgram.java:172-188`). Building the finder (`:74`) only stores the value. |
| `MAX_OPTICAL_DUPLICATE_SET_SIZE` | `util/AbstractOpticalDuplicateFinderCommandLineProgram.java:67`, `:74`; `util/OpticalDuplicateFinder.java:102-105`, `:128` | Read only by `findOpticalDuplicates` (`:128`), unreachable as above. |
| `REMOVE_SEQUENCING_DUPLICATES` | `MarkDuplicates.java:272`, `:314`, `:358-363`, `:420`, `:724-727`, `:905-912` | Skips records whose `isOpticalDuplicate` is true (`:420`), i.e. whose index is in `opticalDuplicateIndexes` (`:314`, `:358-363`), which only `markDuplicatePairs` fills (`:905-912`): always empty in flow mode. Its other effect, creating that collection (`indexOpticalDuplicates`, `:272`, `:724-727`), halves how many duplicate indexes GATK keeps in memory; a spilled `SortingLongCollection` still yields the same ascending indexes, so the output is unchanged. |
| `TAGGING_POLICY OpticalOnly` (and `null`) | `MarkDuplicates.java:116`, `:272`, `:369-375` | Not a no-effect option (`All` is implemented: `DT:Z:LB` on duplicates), but its `OpticalOnly` value tags only `isOpticalDuplicate` records (`:370-371`), never true in flow mode (row above). Java's `null` takes the same branches (`!= DontTag`, `!= All`), and GATK accepts it, so rgatk treats null as `OpticalOnly`. Its `indexOpticalDuplicates` argument (`:272`) only sizes memory, as for `REMOVE_SEQUENCING_DUPLICATES`. |

## CRAM decode/encode facts

What htsjdk 4.2.0 (GATK's reader and writer) and noodles 0.121 (noodles-cram 0.104, rgatk's) do
with each CRAM field, and what rgatk does about the difference. Tasks 6 (CRAM input) and 7 (CRAM
output) implement the "rgatk action" column, each action with its `// Port of` citation.
`crates/rgatk-markdup/tests/cram_facts.rs` pins the noodles column (a noodles upgrade that changes
a row fails a test named after the row); the GATK column is checked by the goldens in
`tests/golden/markdup/cases/` (`cram_in*`, `cram_out*`, `cram_both`), made from the fixtures
`cram_edges`, `cram_multiref`, `cram_noqual` (and every other fixture) with the test reference
`tests/fixtures/markdup/ref.fa`. The CRAM inputs are samtools 1.23.1 (htslib) output.

Paths: htsjdk under `reference/htsjdk/src/main/java/htsjdk/samtools/`; noodles under
`noodles-cram-0.104.0/src/`, abbreviated `r/slice.rs` = `io/reader/container/slice.rs`,
`r/reader.rs` = `io/reader/container/slice/reader.rs`, `w/convert.rs` =
`io/writer/record/convert.rs`, `w/slice.rs` = `io/writer/container/slice.rs`, `w/writer.rs` =
`io/writer/container/slice/writer.rs`. `CCR` = `cram/structure/CRAMCompressionRecord.java`,
`CRR` = `cram/encoding/reader/CramRecordReader.java`.

The htsjdk columns describe 4.2.0 (GATK 4.6.2.0). What GATK 4.7.0.0 changed is in
[2026-12-gatk-4.7.md](2026-12-gatk-4.7.md).

### Decoding (CRAM input)

| Field | htsjdk 4.2.0 | noodles 0.121 | rgatk action |
|---|---|---|---|
| Missing read name | Name not stored (`RN` false, attached mate): `Long.toString(sequentialIndex)` (slice record counter + index, `cram/structure/Slice.java:420-422`), copied to the linked mates (`CCR:351-361`, called after mate linking, `Slice.java:486-490`). A stored name is used verbatim, `*` included (`CRR:175-178`, `:199-201`). | Not stored: the record counter (`r/slice.rs:213-219`), copied to mates (`:251-253`, `:275-277`) — same as htsjdk (`lossy_names_are_record_counters`). A stored `*` also becomes the counter (`r/reader.rs:270-279`), where htsjdk keeps `*` (`star_read_name_becomes_record_counter`, on a noodles-written CRAM). | None: known difference. A read named `*` comes out named with its record number, where GATK keeps `*`. Telling a stored `*` from an unstored name needs `RN` and the per-record CRAM flags, both crate-private in noodles (`container/compression_header.rs:37`, `record.rs:47`), and a heuristic could misfire on lossy-name CRAMs and on real read names. Aligners always name reads, so no fixture carries a `*` name. |
| Unplaced MAPQ/POS | Reference −1 → POS 0, MAPQ 0 (`CCR:303-311`). CRAM has no MAPQ for unmapped reads: `mappingQuality` stays 0 (`CRR:225`, `:230-312`), placed or not. | Unmapped → no MAPQ (`r/reader.rs:114-118`), which BAM-encodes as 255; unplaced → no position (POS 0) (`unmapped_reads_have_no_mapq`). | Unmapped (FLAG 0x4) → MAPQ 0 (port `CRR:225`). Golden: `unmapped_noqual` MAPQ 7 in BAM, 0 after CRAM. |
| Mate fields, FLAG, TLEN (unpaired) | Not paired → mate reference −1, mate POS 0, TLEN as stored (`CCR:319-331`). FLAG: a fresh `SAMRecord` gets `copyFlags` (`CCR:799-810`), which copies 0x2/0x40/0x80 as stored but never 0x8/0x20; those are set only in the paired branch (`CCR:319-325`), so an unpaired record loses 0x8/0x20. | Detached record: stored mate reference, position and TLEN (`r/reader.rs:289-313`); FLAG = the stored `BF` (`r/reader.rs:158-166`) with 0x8/0x20 OR'd from `MF` (`:289-298`), so pair-only bits stay (`unpaired_mate_fields_as_stored`). | Not paired (no 0x1) → mate reference −1, mate POS 0; keep TLEN (port `CCR:326-331`); clear 0x8 and 0x20, keep 0x2/0x40/0x80 (port `CCR:319-325`, `:799-810`). Golden `cram_edges.cram_in`: `mate_fields` FLAG 104 (0x40\|0x20\|0x8) → 64, RNEXT `chr2`/500 → `*`/0, TLEN 77 kept; `pair_bits` FLAG 130 (0x2\|0x80) → 130. |
| Mate fields, TLEN (attached mates) | Mate linked by `NF` (`Slice.java:466-484`); mate fields from the next segment, mate POS 0 when its reference is −1 (`CCR:508-516`); TLEN = htsjdk's 5'-to-5' `computeInsertSize` (0 if either segment unmapped or on another reference) on the first and last segment only (`CCR:443-455`, `:483-500`). Mate-strand/unmapped flags also OR'd from detached `MF` (`CRR:187-196`). | Mate fields from the mate (`r/slice.rs:302-331`, flags only OR'd); TLEN = SAM-spec leftmost-start to rightmost-end span on every segment, 0 if any segment unmapped (`:239-262`, `:264-300`, `:343-424`) (`attached_mates_are_resolved`). | None. The formulas can differ only when both segments are mapped, and flow-mode MarkDuplicates fails on any read whose mate is mapped (`MarkDuplicatesForFlowHelper.java:172-173`; `paired_error` exits 3), so every pair that reaches the output has an unmapped segment: TLEN 0 in both. Golden: `pair_mu` (`cram_edges`), `m_pair_mu` (`mixed`). |
| Missing / partial QUAL | Stored array (`CRR:299-301`, `:308-310`): 0xFF entries → 30, all 0xFF → `*` (`CCR:418-430`). No array: 30 everywhere except bases with a quality feature; no quality feature at all → `*` (`CCR:386-417`). | Stored array: all 0xFF → no QUAL (`r/reader.rs:672-673`; `missing_qual_decodes_empty`, htslib's all-0xFF arrays); partial 0xFF kept as 0xFF (`:674-676`; `partial_missing_quals_kept`, on a noodles-written array). No array: features over a zero-filled array (`record/quality_scores.rs:10`, `:25-54`), all zero when there is no feature (not pinned: needs an htsjdk-written CRAM). | Stored array with some 0xFF → those bases 30 (port `CCR:419-426`). htslib always stores the array (the fixtures' QUAL `*` reads decode as all-0xFF), so the no-array case (htsjdk-written CRAM: a mapped read with QUAL `*` that matches the reference exactly) cannot be told from Q0 qualities through noodles' public API (CRAM flags are crate-private): known difference, documented, not ported. |
| Missing SEQ | CRAM 3 "unknown bases" flag → SEQ `*` (`CCR:464-466`); unmapped: bases not read (`CRR:303-311`). CIGAR from `readLength` and the features (`cram/structure/CRAMRecordReadFeatures.java:251-357`). | `sequence_is_missing` → no SEQ (`record.rs:163-166`). htslib stores the query length, so its SEQ `*` records decode with their CIGAR (`missing_seq_from_htslib`, `sec_noseq` 40M). htsjdk writes SEQ `*` with read length 0 and one `N` substitution per CIGAR base (`CRAMRecordReadFeatures.java:74-79`). noodles has two CIGAR paths that differ exactly there: `Cigar::try_clone_into_vec` (`record/cigar.rs:28-66`, used by the `RecordBuf` conversion) skips substitution features and gives no CIGAR (`gatk_cram_seq_star_has_no_cigar_in_noodles`), while `Cigar::iter` (`record/cigar/iter.rs:37-80`, used by noodles' BAM writer) counts each substitution as a 1-base match and gives htsjdk's 40M (`gatk_cram_seq_star_keeps_cigar_through_bam_encoding`). | None. rgatk BAM-encodes the `cram::Record` itself (`cram_decode::encode_as_htsjdk_bam`), so the CIGAR comes through `Cigar::iter` and matches GATK for htslib- and htsjdk-written input alike. Golden `cram_edges.cram_in_gatk` (input: a CRAM written by GATK PrintReads): equal to GATK, `sec_noseq` 40M. A noodles upgrade that changed `Cigar::iter` would fail both. |
| `RG` decode (order, unknown id) | Stored tags first, then `RG` = `header.getReadGroups().get(id)` (header order) (`CCR:335-344`). htslib keeps an `RG` naming no header read group as an ordinary stored tag (samtools warns "Missing @RG header"), so it decodes as written. | `RG` from the id indexes the header's read groups in header order (`record/data.rs:101-107`); an id past the end is an error (`:106`). Placement: `iter()` yields the stored tags, then the series `RG` (`record/data/iter.rs:39-54`), so a stored `RG` and a series `RG` both appear; `try_clone_into_vec` instead overwrites a stored `RG` in place and appends only when there is none (`record/data.rs:43-52`). htsjdk: one `RG`, the series value (its later `setAttribute` replaces the stored tag, `SAMBinaryTagAndValue.java:215-219`). Stored `RG` decodes as a tag (`rg_not_in_header_is_a_stored_tag`). | Tag order: next row. A stored `RG` together with a series `RG` (htslib writes only one of them) → keep one `RG`, the series value. An out-of-range id is a decode error in both (htsjdk: `IndexOutOfBoundsException`). |
| Decoded tag order | `setAttribute` keeps attributes sorted by binary tag code (`SAMRecord.java:1582-1602`, `SAMBinaryTagAndValue.java:206-230`, `SAMTag.java:123-128`), `RG` included. | Stored order, `RG` last (`decoded_rg_comes_last`). | Re-encode the decoded tags with `tags.rs` (`Tags::insert`, port of `SAMBinaryTagAndValue.insert`), as Phase 1 does for GATK's BAM output. |
| Integer / array / `H` tag types | `ReadTag.readSingleValue` returns Java values (`cram/structure/ReadTag.java:351-395`); arrays lose their unsigned flag (`readArray`, `:404-449`, value only; `CCR:337` `setAttribute`); `H` → `byte[]`. GATK's BAM writer then narrows integers signed-first (`BinaryTagCodec.java:152`) and writes every array signed and `H` as `B:c` (`BinaryTagCodec.java:186-261`). | Stored BAM types kept (`r/reader.rs:371-390`; `io/reader/container/slice/reader/data.rs:157-200`): `C`/`S`/`I`, unsigned arrays, `H` (`stored_integer_types_are_kept`). | `tags.rs` narrowing (as for BAM), plus: `B:C/S/I` → `B:c/s/i` (same bytes, signed), `H` → `B:c` of the hex string's bytes. Golden `tags_all`: `Bb:B:C,1,255` → `B:c,1,-1`, `XN:H:1AE3` → `B:c,26,-29`, `XJ:C:100` → `c`. |
| MD/NM | Never regenerated or dropped (no MD/NM code under `cram/`). htslib elides an `MD`/`NM` equal to what it would generate and regenerates them only in its own reader. | Only stored tags (`r/reader.rs:371-390`) (`htslib_elided_md_nm`). | Up to 0.2.1 none: both lack `md_ok`'s elided MD/NM and keep `md_wrong`'s. Since the move to GATK 4.7.0.0 (htsjdk 5.0.0): a mapped read's missing MD/NM are computed (`Record::md_and_nm` in the vendored noodles-cram; port of htsjdk 5 `CRAMCompressionRecord.java:541-603`). |
| Lowercase / IUPAC bases | Reference upper-cased on load (`cram/ref/ReferenceSource.java:128-138`); decoded bases through `SequenceUtil.toBamReadBasesInPlace` (`util/SequenceUtil.java:62`, `:69-76`, `:220-224`: upper-case, anything outside `=ABCDGHKMNRSTVWY` → `N`; `CRAMRecordReadFeatures.java:412`, `:494`). IUPAC read bases are `ReadBase` features, decoded as written. | Reference bases copied verbatim: a lowercase stretch (and a substitution in it) decodes lowercase (`record/sequence.rs:56-61`, `:87-91`) (`reference_case_is_copied`). IUPAC and `N` decode as written. | Upper-case the reference sequences handed to noodles (port `ReferenceSource.java:130-135`) and map decoded bases through `toBamReadBasesInPlace`'s table. Golden: `lc_read` uppercase. |
| Multi-ref slices | Reference id per record (`CRR:156-161`), reference fetched per record (`Slice.java:493-511`). | Per-record reference lookup (`r/slice.rs:125-126`, `:171-183`) (`multiref_fixture_has_multi_ref_container`). | None. `fasta::Repository` caches every contig until `clear()`: Task 6 clears it when the container's reference changes. |
| CRAM version | Reads and writes 2.1 and 3.0 only (`cram/common/CramVersions.java:7-27`); htsjdk 5.0.0 also reads 3.1 and writes it by default. | Reads 3.0 and 3.1 (`v31_decodes_like_v30`). | 3.1 input accepted (`cram_in_v31` = `cram_in`). |

### Encoding (CRAM output)

| Field | htsjdk 4.2.0 | noodles 0.121 | rgatk action |
|---|---|---|---|
| `RG` not in header | `getReadGroup()` null → no read-group id, and `RG` is never a stored tag: the `RG` is lost (`CCR:198-210`; `SAMRecord.java:871-878`). | `get_read_group_id` fails: the write errors, "invalid read group name" (`w/convert.rs:81-86`, `:117-122`) (`writer_rejects_rg_not_in_header`). | Drop an `RG` naming no header read group before noodles (port `CCR:198-210`). Golden `cram_edges.cram_out`: `rg_missing` has no `RG`. |
| Tag order | Stored tags sorted by name+type (`keyType3BytesAsInt`, `cram/build/CompressionHeaderFactory.java:175-179`, `:207`); `RG` as the read-group series (noodles decodes it last). | Order given, `RG` moved to the read-group series (`w/convert.rs:345-371`) (`writer_keeps_tag_types_and_order`; `gatk_cram_header_and_tags`). | Sort tags by (name byte 0, byte 1, type) before noodles (port `CompressionHeaderFactory.java:175-179`). |
| Integer / array / `H` types | Type from the Java value: integers narrowed signed-first (`ReadTag.java:175-233`), arrays signed (`:164-166`, `:316-349`), `H` (a `byte[]`) → `B:c` (`:192-194`). | Types as given (`w/convert.rs:366`). | Same conversions as on decode (narrow, arrays signed, `H` → `B:c`). |
| Missing QUAL | QUAL present → stored array (`CCR:184-186`); `*` with read features → all-0xFF array (`:187-196`); `*` without features → nothing stored (decoders give `*`). | Always flags "stored array" but writes nothing for a missing QUAL (`w/convert.rs:28`, `:40-50`; `w/writer.rs:369-371`, `:582-588`): the CRAM cannot be read back (`writer_missing_qual_is_unreadable`). | Hand noodles 0xFF × read length for a missing QUAL (both readers decode `*`). noodles' own `bam::RecordRef` reports all-0xFF qualities as none (noodles-bam `record_ref.rs:186-204`), so rgatk hands its CRAM writer a record wrapper with the raw bytes (`cram_encode::CramRecord`). |
| Missing SEQ | Read length 0 (`SAMRecord.getReadLength`), `N` × CIGAR length compared with the reference (`CRAMRecordReadFeatures.java:74-79`), unknown-bases flag (`CCR:180-182`); htsjdk decodes the CIGAR back, and so does rgatk (noodles' `Cigar::iter`, decode row above). | Mapped record with SEQ `*` and a read-consuming CIGAR: panics slicing the empty sequence (`w/convert.rs:181-199`) (`writer_panics_on_mapped_seq_star`). Unmapped SEQ `*` is fine. | rgatk stops with a runtime error that names the read and suggests BAM output (no patched noodles, no N-padding): no public noodles API writes htsjdk's encoding. Fixture: `cram_edges.sec_noseq`. |
| Unplaced MAPQ, unpaired FLAG and mate fields | MAPQ not stored for unmapped; unpaired → mate reference −1, mate POS 0 stored, TLEN as is (`CCR:167-178`). FLAG: 0x2/0x40/0x80 set only for paired reads (`setProperPair(paired && proper)`, `setFirstSegment`/`setLastSegment(paired && …)`, `CCR:135-139`), mate flags 0x8/0x20 only `if (getReadPairedFlag())` (`CCR:170-174`, setters `:750-771`): an unpaired read is stored with none of 0x2/0x8/0x20/0x40/0x80 (`gatk_cram_unpaired_flags_cleared`). All records detached (`CCR:126-127`). | Unmapped: no MAPQ (`w/writer.rs:356-374` only for mapped). FLAG written as given (`w/writer.rs:111-119`; `MF` empty, `w/convert.rs:105`). Mate fields as given (`w/convert.rs:105-108`); mates attached when consistent with the SAM-spec TLEN (`w/slice.rs:105-190`) (`writer_round_trip_of_unmapped_and_unpaired`). | Unpaired → clear 0x2, 0x8, 0x20, 0x40, 0x80 and the mate reference/POS before noodles (port `CCR:135-139`, `:170-178`). Golden `cram_edges.cram_out`/`cram_both`: `mate_fields` and `pair_bits` FLAG 0. Attachment: none (only unmapped-mate pairs reach the output, TLEN 0 either way). |
| MD/NM | Written as present (`CCR:203-210` copies every attribute but `RG`). | Written as present. | Up to 0.2.1 none. Since the move to GATK 4.7.0.0: values that readers compute are not stored (`cram_encode::strip_md_and_nm`; port of htsjdk 5 `CRAMCompressionRecord.java:203-239`), except for a read ending with an insertion. |
| Lowercase / IUPAC bases | Read bases upper-cased and non-BAM bases → `N` (`CCR:155-158`), compared with the upper-cased reference; mismatches that are not both upper ACGTN become `ReadBase` features (`CRAMRecordReadFeatures.java:181-214`). `M5`: not computed (header as given). | Bases compared case-insensitively (`w/convert.rs:158-159`, `:205-206`); a base outside ACGTN on either side becomes a `ReadBase` (`:161-176`, `:212-229`). `M5` from the normalised (upper-cased) digest (`io/writer/header.rs:76`, `lib.rs:22-60`). | None (rgatk hands noodles the upper-cased reference anyway, decode row). |
| Header (`M5`, `UR`, `@HD`) | Header written as given (`CRAMContainerStreamWriter.java:109-113`, `cram/structure/Container.java:280-298`): no `M5` added, `UR` and `@HD` untouched; CRAM 3.0 (`CramVersions.java:18`). Golden `*.cram_out`: no `M5`; `*.cram_both`: the input's `M5` kept. | Adds `M5` to every `@SQ` lacking it, keeps the rest (`io/writer/header.rs:49-56`, `:59-83`); CRAM 3.0 (`file_definition/version.rs:50-53`) (`writer_adds_m5_and_writes_cram_3_0`). | CRAM→CRAM: none (input `M5` kept by both). BAM→CRAM: accepted, documented difference (Known differences below): rgatk's `@SQ` lines carry the `M5` noodles adds, GATK's none. Header metadata with correct checksums, not a DNA result; Task 5's `bamdiff` compares `@SQ M5` only when both sides have it. |
| Container layout | — | One slice of 10,240 records per container, 38-byte EOF container (`io/writer/context.rs:5`, `io/writer/builder.rs:138-139`, `io/writer/container.rs:198-208`) (`writer_container_layout`). | Task 9's parallel encoder relies on it. |

Reading a CRAM back with GATK (Task 7's readback): `gatk PrintReads -R ref.fa` refuses without a
`ref.dict` (MarkDuplicates does not need one); Task 7 creates it with `samtools dict` in a temporary
copy of the reference, not committed.

### Known differences (CRAM)

- BAM→CRAM output: every `@SQ` carries `M5` (noodles adds it, `io/writer/header.rs:59-83`); GATK
  writes the input header without it. Header metadata with correct checksums, not a DNA result.
- CRAM input with a read named `*`: rgatk names it with its record number (noodles,
  `r/reader.rs:270-279`), GATK keeps `*`.
- CRAM input written by htsjdk (not samtools): a mapped read stored without a quality array gets
  Q0 where GATK gives 30 or `*` (noodles keeps the state needed to match crate-private). A mapped
  read with SEQ `*` in such a CRAM is not a difference: it keeps its CIGAR, as in GATK (decode
  table, "Missing SEQ"; golden `cram_edges.cram_in_gatk`).
- CRAM output of a mapped read with SEQ `*`: rgatk stops with an error naming the read and suggests
  BAM output (GATK writes it).
- CRAM output of a read whose CIGAR has more than 65,535 operations (held in a `CG` tag in BAM):
  rgatk stops with an error naming the read and suggests BAM output (GATK writes the long CIGAR;
  a BAM record block, which rgatk hands to noodles, cannot hold it).
- CRAM output of a placed read whose CIGAR and SEQ lengths differ: rgatk stops with an error naming
  the read (noodles' writer would panic). It is not valid SAM.
- CRAM output of a read that runs past the end of its reference sequence: rgatk stops with an error
  naming the read and suggests BAM output (noodles' writer would panic; GATK writes it, golden
  `past_end.cram_out`). CRAM input of such reads is read as htsjdk reads it, the missing reference
  bases as `N` (vendored noodles-cram, `vendor/noodles-cram/RGATK-PATCHES.md`).
- CRAM input, multi-reference slice, read starting past its contig's end (K9): GATK fails with
  `Requested start … is beyond the sequence length` (`Slice.java:493-505` →
  `CRAMReferenceRegion.java:166-170`); rgatk (vendored noodles-cram) decodes it with `N` bases and
  exits 0. No corpus file and no known writer produces it.
- CRAM input with an all-zero slice MD5 (K10, pre-existing): noodles skips the MD5 check, htsjdk
  always checks it (`Slice.java:678-692`); with a wrong reference GATK fails and rgatk does not.
- `CREATE_INDEX` with CRAM output: rgatk writes a CRAM index, `<out>.cram.crai`; GATK writes a BAI
  over the CRAM named `<out>.cram.bai` (`SAMFileWriterFactory.java:650-660`), which only htsjdk
  reads. samtools and noodles need the `.crai` (golden `basic.index_cram`).
