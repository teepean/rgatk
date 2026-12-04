# MarkDuplicates: CRAM input and output — design

Date: 2026-12-04. Extends Phase 1 (`2026-12-04-rust-gatk-port-design.md`, merged to `main` at 2ebb6c6).

## Why

The user wants to re-mark duplicates directly on CRAM files they already have — concretely
their own MyHeritage whole genome (`~/Downloads/MyHeritage_full_sequencing.cram`, 2.0 GB, Ultima
single-end, 32.6M reads, GRCh37 `1..22,X,Y,MT,GL…` contig names) — without converting to BAM and
without Java. wgsextract-cli itself only passes BAM; this is for direct use.

## Goals

- `-I` accepts CRAM (coordinate-sorted) as well as BAM, detected by file magic, not extension.
- `-R/--REFERENCE_SEQUENCE <fasta>` (GATK's option) supplies the reference to decode CRAM and to
  write CRAM. Required for CRAM input or CRAM output; a clear error otherwise.
- Output format follows `-O`'s extension, like GATK: `.cram` → CRAM (with `-R`), otherwise BAM.
- Accuracy bar unchanged: every record's DNA-relevant content (name, FLAG incl. 0x400, position,
  MAPQ, CIGAR, mate fields, TLEN, SEQ, QUAL, every tag and its value/type) and every metrics value
  equal to GATK 4.6.2.0 run with the same arguments and the same `-R`.
- Pure Rust: noodles `cram` + `fasta` (checked: its codecs — zlib-rs, libbz2-rs-sys, lzma-rust2,
  rANS — are all Rust; no C).

## Non-goals

- Byte-identical CRAM files (container layout, codecs, compression differ legitimately).
- Downloading references automatically (GATK does not; it is a network side effect).
- SAM input/output; unsorted or queryname-sorted CRAM.

## Reference checking (user's point: the CRAM header identifies the reference)

The CRAM header's `@SQ` lines carry `M5` (MD5 of each contig's sequence); the user's file has no
`UR`. rgatk uses them: before pass 1 it checks every `@SQ` that has `M5` against the FASTA
(contig present, same length, same MD5 of the uppercased sequence) and stops with an error naming
the first mismatching contig. Extra FASTA contigs (e.g. `hs37d5` decoy) are allowed. This turns
"wrong reference → silently wrong bases" into an immediate error. It costs one read of the FASTA
(seconds for a 3 GB genome). (Verified by hand: `/Users/teemu/adna_to_dataset/reference/hs37d5.fa` matches the
user's CRAM — names/lengths identical, MD5 equal for 20 and MT — so no download is needed.)

## Approaches considered

1. **noodles CRAM reader/writer, records re-encoded (chosen).** Pass 1 reads CRAM records
   (noodles `cram::io::indexed_reader` / `Reader` with a `fasta::Repository`), pass 2 decodes each
   record, applies the same FLAG/PG/DT edits, and writes it through the BAM writer (re-encoded the
   way htsjdk encodes: existing `tags.rs` order/type rules, `bin`, SEQ/QUAL rules) or the CRAM
   writer. The BAM raw-copy fast path stays for BAM→BAM, so Phase 1 results and speed don't move.
2. *Shell out to samtools to convert CRAM↔BAM around the existing code.* Rejected: brings back an
   external native tool, double disk I/O.
3. *Decode CRAM to a temporary BAM, then run the Phase 1 pipeline.* Simple, but needs ~3x the
   CRAM's size in temp space (6+ GB here) and an extra full write+read; kept as a fallback if (1)
   hits a noodles limitation.

## Where GATK and noodles could disagree (what the gate must catch)

CRAM decoding reconstructs fields: mate fields/TLEN for "attached" mates, `RG` from the read
group id, `MD`/`NM` (htsjdk does **not** regenerate MD/NM unless stored; noodles behaviour must be
checked), quality scores when absent, read names when not stored, tag order. Each found difference
is fixed toward htsjdk's behaviour with a minimal fixture, as in Phase 1.

## Verification

- Oracle: GATK 4.6.2.0 `MarkDuplicates` with the wgsextract arguments plus `-R`, run with
  `--java-options -Xmx16g` (the user's 32.6M-read CRAM would exceed GATK's ~31M in-memory read-end
  limit at 8 GB and trigger the known spill difference; 16 GB → ~62M).
- Inputs: (a) the user's CRAM, whole file (stays local in git-ignored `data/`, never committed or
  uploaded); (b) chr20 of the public Ultima HG002 CRAM (GRCh38) for a second reference/codec mix;
  (c) small CRAM golden fixtures made from the existing SAM fixtures with a tiny test reference.
- Compare: decode both outputs with the same reader and diff records with `bamdiff --strict`
  (extended to read CRAM via `-R`), `metricsdiff`; for BAM output from CRAM input also report
  `--bytes`. Zero differences required. Also time and peak RSS vs GATK, as in Phase 1.

## Command-line compatibility with GATK and Picard (user request)

Goal: any MarkDuplicates command line that works with `gatk MarkDuplicates …` (4.6.2.0) or
`java -jar picard.jar MarkDuplicates …` (3.4.0) either works unchanged with rgatk and gives the
same result, or is rejected with a message naming the unsupported option. Never silently ignored
if it would change the output.

Syntax (one shared argument normaliser in the `rgatk` crate, reused by later tools):
- GATK/Barclay style: `--INPUT x`, `--INPUT=x`, and GATK's short names with one dash, including
  multi-letter ones: `-I -O -M -R -AS -ASO -DS -CO -PG -PG_NAME -PG_VERSION -PG_COMMAND
  -MAX_FILE_HANDLES -MAX_SEQS -use_jdk_deflater -use_jdk_inflater -h`.
- Picard legacy style: `NAME=value` with long or short names (`I=in.bam O=out.bam M=m.txt
  R=ref.fa TMP_DIR=/tmp`), as Picard 3.4.0's default parser accepts.
- `--arguments_file <file>` (GATK), repeated options for list arguments (`-I`, `TMP_DIR`,
  `COMMENT`), boolean spellings exactly as each parser accepts them (builder checks the parsers'
  source: Barclay and Picard `LegacyCommandLineArgumentParser`).
- Invocation: `rgatk MarkDuplicates …`; and when the binary is run under the name `gatk` or
  `picard` (symlink/copy), it accepts that tool's command line directly. `gatk --java-options "…"`
  is accepted and ignored. Tools not yet ported → clear error.

Options, by the full list from `gatk MarkDuplicates --help`:
- **Implemented (affect output):** INPUT, OUTPUT, METRICS_FILE, REFERENCE_SEQUENCE, TMP_DIR, all
  FLOW_* options, VALIDATION_STRINGENCY (SILENT, LENIENT; STRICT rejected because rgatk doesn't
  reproduce htsjdk's record validation), CLEAR_DT, ADD_PG_TAG_TO_READS, PROGRAM_RECORD_ID,
  PROGRAM_GROUP_NAME/VERSION/COMMAND_LINE, COMMENT, ASSUME_SORTED / ASSUME_SORT_ORDER=coordinate,
  REMOVE_DUPLICATES, TAGGING_POLICY, CREATE_INDEX (.bai/.crai), CREATE_MD5_FILE,
  COMPRESSION_LEVEL. Each one gets GATK-generated golden cases.
- **Accepted, no effect on output in flow mode (builder confirms each from source + a golden):**
  DUPLICATE_SCORING_STRATEGY, OPTICAL_DUPLICATE_PIXEL_DISTANCE, MAX_OPTICAL_DUPLICATE_SET_SIZE,
  REMOVE_SEQUENCING_DUPLICATES. If the source shows an effect, it moves to Implemented or Rejected.
- **Accepted, performance knobs only:** MAX_RECORDS_IN_RAM, SORTING_COLLECTION_SIZE_RATIO,
  MAX_FILE_HANDLES_FOR_READ_ENDS_MAP, MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP, USE_JDK_DEFLATER/INFLATER,
  VERBOSITY, QUIET. (SORTING_COLLECTION_SIZE_RATIO does not reproduce GATK's spill difference —
  the accepted Phase 1 decision.)
- **Still rejected (would change results, not implemented):** FLOW_MODE false, more than one
  INPUT, non-default READ_NAME_REGEX, TAG_DUPLICATE_SET_MEMBERS true, DUPLEX_UMI, BARCODE_TAG,
  READ_ONE/TWO_BARCODE_TAG, MOLECULAR_IDENTIFIER_TAG, SAM output, ASSUME_SORT_ORDER other than
  coordinate.
- `--help`, `--version` print rgatk's own text; exit codes stay 0/1/2/130.

## Left to the builder

Module layout (likely an `input.rs`/`output.rs` record source/sink enum), how pass 2 iterates CRAM
(noodles record API), thread counts for CRAM codecs, fixture generation details.

## Multithreading (user request)

GATK and Picard MarkDuplicates do almost all their work on one thread; rgatk should use every
core where that helps.

- **Option:** `--RGATK_THREADS <n>`, an rgatk extension in the `RGATK_` namespace like
  `--RGATK_READ_ENDS_IN_RAM`. Neither GATK nor Picard has a thread option for MarkDuplicates
  (`gatk MarkDuplicates --help --showHidden` lists none, and GATK has no engine-wide thread
  argument for Picard tools), so there is no GATK spelling to accept. Default: the available
  parallelism. `1` = fully single-threaded (no worker threads at all). Every place that already
  uses threads (BGZF reading and writing, today up to 4 and 8 workers) takes its count from this
  one setting.
- **Deterministic:** the output is identical for any thread count: BAM byte-identical, CRAM
  record-identical, metrics identical, and the same error for a bad input. A test compares
  threads=1 with threads=N for BAM and CRAM. Parallelism never changes a comparator, a tie-break,
  a record's index-in-file, the first-seen order of libraries or `PG` ids, or which error is
  reported.
- **Where, by expected payoff:** (1) CRAM container decoding and encoding on worker threads,
  reassembled in order (noodles works on one container at a time on the calling thread);
  (2) pass-1 per-record work (record decoding, flow score, read-end building) in ordered parallel
  chunks; (3) external-sort runs sorted and spilled while reading continues; (4) pass-2 record
  rewriting and encoding in ordered parallel chunks.
- **Profile-driven:** the real-data gate reports wall time at 1, 4 and all cores, next to GATK.
- **Order of work:** built after CRAM correctness is established, in separate tasks, so accuracy
  and speed are reviewed separately.
