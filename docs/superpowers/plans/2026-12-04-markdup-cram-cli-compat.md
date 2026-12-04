# MarkDuplicates: CRAM I/O, GATK/Picard CLI compatibility and multithreading — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk MarkDuplicates` reads and writes CRAM with `-R`, accepts any GATK 4.6.2.0 / Picard 3.4.0 MarkDuplicates command line (or rejects it, naming the option), and uses all cores, with results equal to GATK's.

**Architecture:** Every input becomes a stream of BAM record blocks (`RecordBlocks`): BAM blocks are the file's own bytes (the Phase 1 raw-copy path, unchanged), CRAM records are decoded with noodles and BAM-encoded with htsjdk's CRAM decoding semantics applied. Pass 1 and pass 2 keep working on BAM blocks; pass 2 writes them to a `RecordSink` (raw BAM, or noodles CRAM writer). One argument normaliser in the `rgatk` crate turns GATK/Barclay, Picard-legacy and arguments-file syntax into canonical `--LONG value` pairs for clap. Threads come last: ordered parallel stages built on `std::thread::scope` + `std::sync::mpsc`, deterministic by construction.

**Tech Stack:** Rust (stable, `~/.cargo/bin`), noodles 0.121.0 (`bam`, `sam`, `bgzf`, `core`, + `cram`, `fasta`), `md-5` 0.11 (already in noodles-cram's tree), clap, thiserror/anyhow. Oracle: `scripts/oracle/gatk` (GATK 4.6.2.0, JDK 17), new `scripts/oracle/picard` (same jar, `picard.cmdline.PicardCommandLine`), samtools 1.23.1 (fixtures only).

**Spec:** `docs/superpowers/specs/2026-12-04-markdup-cram-design.md` (binding, incl. its "Multithreading" section); still binding: `docs/superpowers/specs/2026-12-04-rust-gatk-port-design.md`. Context: `docs/superpowers/results/2026-12-phase1-markdup.md`.

## Global Constraints

- Reference versions: GATK 4.6.2.0, Picard 3.4.0, htsjdk 4.2.0, Barclay as bundled in GATK 4.6.2.0 (5.0.0; Task 1 verifies). Every ported behaviour cites its source as `// Port of <repo>/…/File.java:LINE`.
- Pure Rust, no C: noodles `cram` + `fasta` (codecs zlib-rs, libbz2-rs-sys, lzma-rust2, rANS are Rust). New direct dependencies only `md-5`; no rayon/crossbeam as direct dependencies.
- Accuracy bar (spec, verbatim): "every record's DNA-relevant content (name, FLAG incl. 0x400, position, MAPQ, CIGAR, mate fields, TLEN, SEQ, QUAL, every tag and its value/type) and every metrics value equal to GATK 4.6.2.0 run with the same arguments and the same `-R`." Byte-identical CRAM files are not a goal; `@PG` VN/CL text and metrics `#` lines need not match.
- `-I` format by file magic, not extension; `-O` format by extension: `.cram` → CRAM, otherwise BAM (`.sam` rejected). `-R/--REFERENCE_SEQUENCE` required for CRAM input or output, clear error otherwise. Never download references.
- Every GATK/Picard MarkDuplicates command line either works unchanged with the same result or is rejected with a message naming the unsupported option; never silently ignored if it would change the output. `--help`/`--version` print rgatk's own text; exit codes 0 (ok), 1 (runtime error), 2 (usage), 130 (interrupted).
- Still rejected: `FLOW_MODE false`, more than one `INPUT`, non-default `READ_NAME_REGEX`, `TAG_DUPLICATE_SET_MEMBERS true`, `DUPLEX_UMI true`, `BARCODE_TAG`, `READ_ONE/TWO_BARCODE_TAG`, `MOLECULAR_IDENTIFIER_TAG`, SAM output, `ASSUME_SORT_ORDER` other than `coordinate`, `VALIDATION_STRINGENCY STRICT` (the default, so it must be given). SAM input and unsorted/queryname-sorted input stay rejected.
- BAM→BAM keeps the Phase 1 raw-copy fast path: the Phase 1 argset golden cases (60 today; 72 after Task 4 adds three fixtures × 4 argsets) stay byte-identical per record (`golden_matches_gatk`, `golden_with_spills`), and the chr20 10 Mb gate keeps `bamdiff --bytes` at zero diffs with wall time within 10% of Phase 1's 5.2 s median.
- Phase 1's accepted GATK-spill difference stands; GATK oracle runs on real data use a 16 GB heap (`GATK_XMX=16g`) so GATK does not spill.
- Threads: `--RGATK_THREADS <n>`, default available parallelism, `1` = no worker threads. Output identical for any thread count (BAM bytes, CRAM records, metrics, error message). Parallelism must not change any comparator, tie-break, record index-in-file numbering, library-id or `PG` first-seen order, or which error is reported.
- `cargo test --workspace` needs no Java, GATK or samtools: oracles run only in scripts that regenerate committed goldens. Goldens are never hand-edited.
- Real user data (`~/Downloads/MyHeritage_full_sequencing.cram`) stays local: outputs under git-ignored `data/`, never committed or uploaded; the results doc holds only aggregate numbers (counts, timings), no read names or sequences.
- Oracle runs use `-Duser.language=en -Duser.country=US`; golden runs use `TZ=America/St_Johns` (as Phase 1).
- Licence: if Barclay parser code is ported (not just its behaviour), add its BSD-3-Clause notice to `NOTICE`.
- Shell setup for every command: `export PATH="$HOME/.cargo/bin:$PATH"`.

## Facts established while planning (Tasks rely on them; Task 4 completes the table)

- htsjdk CRAM→SAMRecord (`htsjdk/…/cram/structure/CRAMCompressionRecord.java:296-346`): unplaced (ref −1) → POS 0 and MAPQ 0; unmapped → CIGAR `*`; unpaired → mate ref −1, mate POS 0; TLEN as stored/reconstructed; `RG` set from the read-group id after the stored tags (htsjdk's attribute list is kept in binary-tag-code order, so after `tags.rs` re-encoding the order is tag-code order).
- Missing read name → `Long.toString(sequentialIndex)`, copied to linked mates (`:349-360`).
- Qualities (`resolveQualityScores`, `:390-430`): without a stored quality array, positions without a quality-carrying feature get 30 (`'?'-'!'`) and a read with none at all gets `*`; with a stored array, 0xFF entries become 30 and all-0xFF becomes `*`.
- MD/NM: htsjdk neither regenerates them on read nor drops them on write (no MD/NM code under `cram/`; the writer copies every attribute except `RG`, `:203-212`). htslib (samtools) *elides* correct MD/NM on write and regenerates them on read, so a samtools-made CRAM read by GATK lacks MD/NM.
- htsjdk CRAM write: every record detached (mate fields stored verbatim, `:126-135`); `RG` stored as read-group id; an `RG` naming a read group absent from the header is silently lost (`getReadGroup()` null → `NO_READGROUP_ID`, `:199-209`); integer tags typed narrowest (`ReadTag.getIntegerType`, same rule as `BinaryTagCodec`). htsjdk 4.2.0 reads and writes CRAM 2.1/3.0 only (`CramVersions.java:7-18`); samtools 1.23.1 writes 3.1 by default.
- `CREATE_INDEX`: BAM → `<out without .bam>.bai` (`BAMFileWriter.java:111-115`); CRAM → `<out>.bai` (a BAI over CRAM, `SAMFileWriterFactory.java:650-660`). `CREATE_MD5_FILE`: `<out>.md5`, 32 lowercase hex digits, no newline, for BAM and CRAM (`Md5CalculatingOutputStream.java:99-122`). Output format: `.cram` extension → CRAM (`SAMFileWriterFactory.java:493`).
- Picard syntax choice (`picard/…/cmdline/CommandLineSyntaxTranslater.java:isLegacyPicardStyle`, `CommandLineProgram.java:392-400`): legacy parser iff some argument does not start with `-` and contains `=`, and no argument starts with `-`; mixed → Barclay. GATK runs Picard tools through the same `instanceMain`, so `gatk MarkDuplicates I=x …` is legacy syntax too.
- MarkDuplicates options (`picard/…/markduplicates/`): `MAX_RECORDS_IN_RAM` is overwritten (`MarkDuplicates.java:482`); `DUPLICATE_SCORING_STRATEGY` default forced to `SUM_OF_BASE_QUALITIES` (`:247`) and the base score is overwritten by the flow score (`:665`); optical indexes only come from pairs (`:905`), which flow mode rejects; `PROGRAM_RECORD_ID null` → no `@PG`, `PG` tags untouched, no `pgIdsSeen` (`:423`, `:529`, `AbstractMarkDuplicatesCommandLineProgram.java:135`); new `@PG` gets `PN=PROGRAM_GROUP_NAME` (default `MarkDuplicates`), `VN`/`CL` from `PROGRAM_GROUP_VERSION`/`_COMMAND_LINE` or auto (`:135-157`); `COMMENT` → `outputHeader.addComment` (`MarkDuplicates.java:305`); `CLEAR_DT` then `TAGGING_POLICY` (`All` → `DT:Z:LB` on duplicates, `:365-375`); `REMOVE_DUPLICATES` skips the record after the index and metrics update (`:416-419`); `ASSUME_SORTED` ≡ `ASSUME_SORT_ORDER=coordinate`, which overwrites the header SO (`AbstractMarkDuplicatesCommandLineProgram.java:251-258`).
- `gatk MarkDuplicates --help --showHidden` lists no thread option (checked).
- noodles 0.121: container decode is public and per-container (`cram::io::Reader::read_container(&mut Container)`, `Container::compression_header()`, `Container::slices()`, `Slice::decode_blocks()`, `Slice::records(fasta::Repository, &header, &ch, &core, &external)` → records implementing `sam::alignment::Record`); `cram::io::Writer`'s container writer is crate-private (`io/writer.rs:5`), one slice of 10,240 records per container, EOF container 38 bytes; the writer adds `M5` to `@SQ` (`io/writer/header.rs:69`); decoded `RG` is appended after the stored fields (`record/data.rs:47-50`); unnamed records get the decimal record counter (`slice/records/record/name.rs`). `fasta::Repository` caches every contig forever unless `clear()` is called. `bam::io::Writer::from(Vec<u8>)` + `sam::alignment::io::Write::write_alignment_record` BAM-encodes any `sam::alignment::Record`. Index builders: `bam::fs::index` + `bam::bai::fs::write`, `cram::fs::index` + `cram::crai::fs::write`.
- User CRAM: version 3.0, `@HD SO:coordinate`, one `@RG` with `FO`, 85 `@SQ` (many small `GL…` contigs) all with `M5`, no `UR`.

## Planning decisions

- **Order:** CLI normaliser (Task 1, tested on the existing BAM goldens) → option goldens (2–3) → CRAM test infrastructure (4–5) → CRAM input with reference checking (6) → CRAM output (7) → index/MD5/compression (8) → threads (9–11) → real-data gate (12). The `@SQ M5` check lives in Task 6 with the `Reference` type it needs; Task 7 reuses it for BAM→CRAM.
- **Option goldens:** a second table `tests/fixtures/markdup/cases.tsv` (Task 2) beside the unchanged `argsets.tsv`. Columns: `case`, `fixture` (`*` = every `tests/fixtures/markdup/*.sam`), `input` (`bam|cram|cram-lossy|cram31`), `output` (`bam|cram`), `invocation` (`gatk|picard`: oracle wrapper and the name rgatk is run under; `picard` rows use legacy `NAME=value` syntax for every argument), `expect` (`oracle` | `reject` (no oracle run; rgatk exits 2 naming the option) | `same:<case>` (compare with that case's golden)), `args` (everything except I/O). The harness prepends `@wgse` (= `--VALIDATION_STRINGENCY SILENT --FLOW_MODE true` + the three wgsextract flow args, legacy-spelled in `picard` rows) to every row unless its args start with `@raw`; token `@noref` suppresses the harness's `-R`; `{IN}` expands to the input path. A `reject` row's stderr must name the first option of the row's own args. Extras the harness appends itself (`RGATK_READ_ENDS_IN_RAM`, `RGATK_THREADS`) are spelled `--NAME v` in `gatk` rows and `NAME=v` in `picard` rows, so a legacy line stays pure legacy. The harness supplies `-I -O -M --TMP_DIR` and, when input or output is CRAM, `-R tests/fixtures/markdup/ref.fa`. Goldens: `tests/golden/markdup/cases/<fixture>.<case>.{bam|cram,metrics.txt,exit}` plus GATK's sidecars; inputs: `tests/golden/markdup/inputs/<fixture>.<ext>` when present, else `<fixture>.sorted.bam`.
- **CRAM fixtures:** a committed test reference `tests/fixtures/markdup/ref.fa` (+ `.fai`); CRAM inputs made from the sorted fixture BAMs with `samtools view -C -T ref.fa --output-fmt-option version=3.0` (3.1 is samtools' default and unreadable by htsjdk), `UR` stripped (`samtools reheader`) so only `M5` remains, like the user's file; goldens from GATK with `-R`.
- **CRAM 3.1 input:** accepted (noodles decodes it); no oracle, so each `cram31` case must equal the same fixture's 3.0 golden (`same:`). CRAM output is always 3.0.
- **CRAM index name:** `<out>.cram.crai`, not htsjdk's `<out>.cram.bai` (BAI-over-CRAM is htsjdk-only; samtools and noodles need `.crai`, which the spec names). Documented as a known difference.
- **Compare tools:** `bamdiff` reads BAM or CRAM by magic (`-R` for CRAM), strict tags compare types and values, in order when both files have the same format, as a tag-sorted set when formats differ (CRAM decoding places `RG` last). `--bytes` stays BAM-only. `metricsdiff` needs no change (metrics are text).
- **Facts first:** Task 4 step 1 reads htsjdk and noodles and fills the facts table in the results doc; Task 6/7 implement only its "rgatk action" column, and `cram_facts.rs` pins noodles' side so a noodles upgrade that changes it fails.
- **`.fai` missing:** GATK works without it, so rgatk indexes the FASTA in memory (`noodles::fasta::fs::index`) and says so on stderr.
- **M5 check scope:** only when the reference is used (CRAM in or out); `-R` with BAM→BAM is accepted and ignored, as GATK does.
- **`COMPRESSION_LEVEL` absent:** keep rgatk's Phase 1 default (noodles level 6), so Phase 1 speed does not move.
- **Parallel CRAM encoding:** noodles has no public per-container encoder, so each worker encodes a batch of exactly 10,240 records with a private `cram::io::Writer` over `Vec<u8>`, the trailing EOF container is stripped, and the writer thread patches each container's and slice's record counter (re-encoding LTF8 fields, lengths and CRC32s). Batching is identical at threads=1, so container boundaries never depend on the thread count; a test requires the result to be byte-identical to one sequential noodles writer.
- **Thread plumbing:** std only (`thread::scope`, `mpsc::sync_channel`); rayon and crossbeam-channel are already in the tree via noodles-bgzf but are not used directly: the stages need ordered, bounded streaming, not work-stealing.

## Review Focus

1. **Multi-reference CRAM slices** (the user's 85-contig GRCh37 file has many tiny `GL…` contigs; htslib packs their reads into multi-ref slices): every record's reference, position and bases must decode as htsjdk's. Test: fixture `cram_multiref` (Task 4 `multiref_fixture_has_multi_ref_container`; Task 6 `cram_in` case).
2. **htslib-written CRAM with elided MD/NM**: GATK does not regenerate them, so rgatk must not either. Test: `cram_edges` read `md_ok` (Task 4 `htslib_elided_md_nm`; Task 6 `cram_in` case).
3. **CRAM without stored read names** (`lossy_names`): generated names must equal htsjdk's (they also feed read-name parsing). Test: Task 6 case `cram_in_lossy`.
4. **`RG` naming a read group missing from the header, CRAM output**: htsjdk drops the tag silently; rgatk must drop it, not keep it or fail. Test: Task 7 `rg_not_in_header_dropped` (+ `cram_out` on `libraries`).
5. **Missing or partial qualities in CRAM** (`*` on unmapped/secondary records; a primary mapped read with `*`, where GATK fails): htsjdk's 30-fill and `*` rules must hold and the failure must match. Test: fixtures `cram_edges`, `cram_noqual` (Task 6 `cram_in` cases).

## File map

- `crates/rgatk/src/cli_compat.rs` (new): invocation detection, syntax normaliser, arguments files. `crates/rgatk/src/markdup_options.rs` (new): the MarkDuplicates option table. `main.rs`, `markdup_cmd.rs`: wiring, typed options, validation.
- `crates/rgatk-markdup/src/`: `input.rs` (format detection, `RecordBlocks`, BAM/CRAM sources), `cram_decode.rs` (htsjdk decode semantics), `reference.rs` (FASTA, repository, M5 check), `output.rs` (`RecordSink`, BAM/CRAM sinks), `cram_encode.rs` (htsjdk encode semantics), `cram_container.rs` (record-counter patching), `companions.rs` (index, MD5), `threads.rs`, `par.rs` (ordered parallel map); `args.rs`, `lib.rs`, `pass1.rs`, `pass2.rs`, `sorting.rs`, `bam_io.rs`, `error.rs` modified.
- `crates/rgatk-compare/src/alignment.rs` (new): BAM/CRAM reader; `bam.rs`, `bin/bamdiff.rs` modified.
- Tests: `crates/rgatk/tests/{cli_compat.rs,cases.rs,common/mod.rs}`, `crates/rgatk-markdup/tests/{cram_facts.rs,cram_input.rs,cram_output.rs,companions.rs,determinism.rs,common/mod.rs}`.
- Scripts: `scripts/oracle/{picard,make-cli-spellings.sh,make-markdup-cases.sh,cram-readback.sh}`, `scripts/gate/cram-region-copy.sh`; `scripts/oracle/{gatk,make-markdup-golden.sh}`, `scripts/fetch-reference-sources.sh`, `scripts/gen-markdup-fixtures.py`, `scripts/gate/{markdup-real.sh,markdup-bench.sh}` modified.
- Data: `tests/fixtures/markdup/{cases.tsv,ref.fa,ref.fa.fai,cram_edges.sam,cram_multiref.sam,cram_noqual.sam,nosort/*.sam}`, `tests/fixtures/cli/{spellings.tsv,markdup-help.txt}`, `tests/golden/cli/spellings.exit.tsv`, `tests/golden/markdup/{cases,inputs}/`.
- Docs: `docs/superpowers/results/2026-12-markdup-cram.md` (facts table from Task 4, results from Task 12), `README.md` usage (Task 12).

---

### Task 1: CLI compatibility normaliser (gatk/picard invocation, Barclay and legacy syntax)

**Files:**
- Modify: `scripts/fetch-reference-sources.sh` (add `clone barclay broadinstitute/barclay 5.0.0`), `scripts/oracle/gatk` (`-Xmx${GATK_XMX:-8g}`)
- Create: `scripts/oracle/picard` (same java flags, `-cp <gatk local jar> picard.cmdline.PicardCommandLine "$@"`), `scripts/oracle/make-cli-spellings.sh`
- Create: `tests/fixtures/cli/markdup-help.txt` (`gatk MarkDuplicates --help` output), `tests/fixtures/cli/spellings.tsv`, generated `tests/golden/cli/spellings.exit.tsv`
- Create: `crates/rgatk/src/cli_compat.rs`, `crates/rgatk/src/markdup_options.rs`
- Modify: `crates/rgatk/src/main.rs`, `crates/rgatk/src/markdup_cmd.rs`
- Test: unit tests in `cli_compat.rs`; `crates/rgatk/tests/cli_compat.rs`

**Interfaces:**
- Produces (`cli_compat.rs`, reused by later tools):
  - `pub enum Invocation { Rgatk, Gatk, Picard }`; `pub fn invocation(argv0: &OsStr) -> Invocation` (file stem, `.exe` dropped, ASCII case-insensitive).
  - `pub struct ToolCall { pub invocation: Invocation, pub tool: String, pub args: Vec<OsString> }`; `pub fn split_tool(argv: Vec<OsString>) -> Result<ToolCall, CliError>` — for `Gatk`, skips `--java-options <v>` / `--java-options=<v>` before the tool name; any other wrapper option before the tool is a usage error naming it.
  - `pub enum OptionKind { Flag, Value, List }`; `pub enum OptionClass { Implemented, NoEffect, Performance, RejectedUnlessDefault, Rgatk }`; `pub struct OptionSpec { pub long: &'static str, pub short: &'static [&'static str], pub kind: OptionKind, pub class: OptionClass }`.
  - `pub fn normalize(args: &[OsString], table: &[OptionSpec]) -> Result<Vec<OsString>, CliError>` — canonical `--LONG value` pairs in input order (`Flag` always with an explicit `true`/`false`; `List` repeated), arguments files expanded in place, legacy syntax chosen by Picard's rule.
  - `pub enum CliError { Usage(String), Help, Version }`.
- Produces (`markdup_options.rs`): `pub const MARKDUP_OPTIONS: &[OptionSpec]` — every option of `markdup-help.txt` with its GATK short names (`-I -O -M -R -AS -ASO -DS -CO -PG -PG_NAME -PG_VERSION -PG_COMMAND -MAX_FILE_HANDLES -MAX_SEQS -use_jdk_deflater -use_jdk_inflater -h`), classed per the spec, plus `RGATK_READ_ENDS_IN_RAM` (`Rgatk`).

- [ ] **Step 1: Barclay source.** Add `clone barclay broadinstitute/barclay 5.0.0` to `scripts/fetch-reference-sources.sh` (confirm 5.0.0 is the version in GATK 4.6.2.0's `build.gradle`; adjust the tag if not), then run it. Expected: `reference/barclay/src/main/java/org/broadinstitute/barclay/argparser/CommandLineArgumentParser.java` exists.
- [ ] **Step 2: Help listing.** `scripts/oracle/gatk MarkDuplicates --help > tests/fixtures/cli/markdup-help.txt 2>&1`. Expected: 52 lines starting with `--` (the full option list).
- [ ] **Step 3: Oracle wrappers.** In `scripts/oracle/gatk` replace `-Xmx8g` with `-Xmx${GATK_XMX:-8g}`; create `scripts/oracle/picard` (same java flags, `-cp oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar picard.cmdline.PicardCommandLine "$@"`). Expected: `scripts/oracle/picard MarkDuplicates --version` prints `3.4.0`.
- [ ] **Step 4: Read the parsers.** From Barclay `CommandLineArgumentParser` and `LegacyCommandLineArgumentParser` and Picard `CommandLineSyntaxTranslater`, write the rule list into the `cli_compat.rs` module doc with citations: `-`/`--` with long and short names, `--X=v` and `-X=v`, boolean spellings and value-less booleans, `null` (scalar → null, list → cleared), a scalar given twice, name case sensitivity, `--arguments_file` format (comments, quoting, nesting) and the legacy `OPTIONS_FILE`.
- [ ] **Step 5: Oracle spellings.** `spellings.tsv` columns: `case`, `invocation`, then one argv token per tab field with placeholders `{IN}` (`tests/golden/markdup/basic.sorted.bam`), `{OUT}`, `{M}`, `{TMP}`, `{ARGS_FILE}`; every case expresses the `basic.wgse` arguments. Cover: each long/short/`=`/`--short`/`-LONG` form, every legacy form incl. short names (`I=`), mixed legacy+dash, every boolean spelling from step 1 and value-less flags, repeated `TMP_DIR`, a scalar twice, wrong-case names, arguments files (plain, commented, nested, legacy `OPTIONS_FILE`), both invocations. `make-cli-spellings.sh` runs each through `scripts/oracle/gatk` or `scripts/oracle/picard` and writes `case\texit\tmatches_golden` (output vs `basic.wgse` golden via `bamdiff --strict` + `metricsdiff`). Run it; commit-ready output.
- [ ] **Step 6: Failing tests.** Unit: `legacy_detection_matches_picard` (all legacy → legacy; any dash arg → Barclay; `--X date=1/1` → Barclay), `multi_letter_short_names` (`-PG_NAME x` → `--PROGRAM_GROUP_NAME x`, `-MAX_SEQS 5`, `-use_jdk_deflater true`), `equals_forms`, `arguments_file_expanded_in_place`, `unknown_option_named_in_error`, `table_covers_gatk_help` (long names and short names of `markdup-help.txt` equal `MARKDUP_OPTIONS` minus `Rgatk` entries). `tests/cli_compat.rs` (rgatk run through a symlink named `gatk`/`picard` in a tempdir, a copy on Windows): `spellings_match_gatk` (exit 0 iff the oracle's was 0; when 0 the output equals the `basic.wgse` golden), `golden_via_picard_legacy_syntax` (every Phase 1 argset golden case through `picard` with `NAME=value` args, including the spill variant as `RGATK_READ_ENDS_IN_RAM=3`: zero diffs), `rgatk_options_in_legacy_syntax` (`RGATK_READ_ENDS_IN_RAM=3` on a pure legacy line normalises to `--RGATK_READ_ENDS_IN_RAM 3`), `gatk_java_options_ignored`, `unported_tool_is_clear_error` (`gatk HaplotypeCaller …` → exit 2, stderr names `HaplotypeCaller`), `help_and_version_exit_zero` (`-h`, `--help`, `--version` under all three names).
- [ ] **Step 7:** `cargo test -p rgatk` → FAIL.
- [ ] **Step 8: Implement.** `main.rs`: `split_tool` → `normalize(args, MARKDUP_OPTIONS)` → clap `try_parse_from(["rgatk", "MarkDuplicates", …])`; `CliError::Usage` → exit 2. clap keeps the typed options; add a field for every table entry not yet present. Classes in this task: options already wired in Phase 1 (`INPUT OUTPUT METRICS_FILE TMP_DIR FLOW_*`, `VALIDATION_STRINGENCY` = `SILENT`) `Implemented`; `Performance` options parsed, validated (numbers, enum values) and ignored; **every other option, including those the spec lists as Implemented or NoEffect (`REFERENCE_SEQUENCE`, `PROGRAM_*`, `COMMENT`, `ASSUME_*`, `CLEAR_DT`, `ADD_PG_TAG_TO_READS`, `TAGGING_POLICY`, `REMOVE_*`, `DUPLICATE_SCORING_STRATEGY`, `OPTICAL_*`, `MAX_OPTICAL_DUPLICATE_SET_SIZE`, `CREATE_*`, `COMPRESSION_LEVEL`, `VALIDATION_STRINGENCY LENIENT`), is `RejectedUnlessDefault`**: its default value is accepted, anything else exits 2 naming it. Tasks 2, 3, 6 and 8 flip their options to `Implemented`/`NoEffect`, so no commit ever ignores an output-changing option.
- [ ] **Step 9:** `cargo test --workspace` → PASS (Phase 1 goldens unchanged).
- [ ] **Step 10:** Commit: `feat(cli): GATK/Picard command-line compatibility`.

---

### Task 2: Case harness and header-level options

**Files:**
- Create: `tests/fixtures/markdup/cases.tsv`, `scripts/oracle/make-markdup-cases.sh`, `crates/rgatk/tests/cases.rs`, generated `tests/golden/markdup/{cases,inputs}/`
- Create: `crates/rgatk/tests/common/mod.rs` (`first_block_difference`, `raw_blocks` moved from `golden.rs`); Modify: `crates/rgatk/tests/golden.rs`
- Modify: `scripts/gen-markdup-fixtures.py` (+ `tests/fixtures/markdup/nosort/unsorted_header.sam` with `@HD VN:1.6 SO:unsorted`, `nosort/no_hd.sam` without `@HD`, records in coordinate order; converted with `samtools view -b`, not sorted)
- Modify: `crates/rgatk-markdup/src/{args.rs,lib.rs,pass1.rs,pass2.rs}`, `crates/rgatk-markdup/tests/run.rs`, `crates/rgatk/src/{markdup_cmd.rs,markdup_options.rs}` (flip `PROGRAM_RECORD_ID`, `PROGRAM_GROUP_*`, `COMMENT`, `ASSUME_SORTED`, `ASSUME_SORT_ORDER`, `VALIDATION_STRINGENCY` LENIENT to `Implemented`)
- Modify: `scripts/oracle/make-markdup-golden.sh`: the no-argument wipe becomes `find "$GOLD" -maxdepth 1 -type f ! -name README.md -delete`, so `tests/golden/markdup/{cases,inputs}/` survive a Phase 1 regeneration

**Interfaces:**
- Produces:
  - `args.rs`: `pub struct ProgramRecordArgs { pub record_id: Option<String>, pub group_name: String, pub group_version: Option<String>, pub group_command_line: Option<String> }`, `Default` = `Some("MarkDuplicates")`, `"MarkDuplicates"`, `None`, `None`.
  - `MarkDupArgs::new(input: PathBuf, output: PathBuf, metrics: PathBuf) -> MarkDupArgs` (Picard defaults everywhere; tests use `MarkDupArgs { …, ..MarkDupArgs::new(i, o, m) }`); new fields `program: ProgramRecordArgs`, `comments: Vec<String>`, `assume_coordinate_sorted: bool`.
  - `pass1::build_read_ends(args: &MarkDupArgs) -> Result<Pass1, MarkDupError>` (header SO check skipped when `assume_coordinate_sorted`; record-order checks stay).
  - `pass2::ProgramInfo { record_id: Option<&str>, name: &str, version: &str, command_line: &str }`; `HeaderChanges` gains `comments: &[String]`, `sort_order: Option<&str>` (`Some("coordinate")` when assumed). `record_id: None` → no `@PG`, `PG` tags untouched.
  - The case harness format and macros from "Planning decisions".

- [ ] **Step 1: Cases.** Rows (fixture; args, after the harness's implicit `@wgse` unless marked `@raw`): `pg_custom` (mixed; `--PROGRAM_RECORD_ID MD2 --PROGRAM_GROUP_NAME MyMD --PROGRAM_GROUP_VERSION 9.9 --PROGRAM_GROUP_COMMAND_LINE custom`), `pg_short` (existing_pg; `-PG MD2 -PG_NAME MyMD`), `pg_null` (mixed; `--PROGRAM_RECORD_ID null`), `comments` (basic; `--COMMENT first -CO second`), `assume_sorted` (unsorted_header; `--ASSUME_SORTED true`), `assume_order` (unsorted_header; `-ASO coordinate`), `assume_no_hd` (no_hd; `--ASSUME_SORT_ORDER coordinate`), `unsorted_header` (unsorted_header; no assumption → oracle fails, rgatk must fail), `lenient` (mixed; `@raw --VALIDATION_STRINGENCY LENIENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0`), `legacy_header` (mixed, picard; `PROGRAM_RECORD_ID=MD2 COMMENT=a COMMENT=b`), rejects: `aso_queryname` (`-ASO queryname`; stderr names `ASSUME_SORT_ORDER`), `strict` (`@raw --VALIDATION_STRINGENCY STRICT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0`; stderr names `VALIDATION_STRINGENCY`).
- [ ] **Step 2:** Write `make-markdup-cases.sh [case…]` (expands `*`, builds `inputs/`, runs the oracle per row's invocation with `TZ=America/St_Johns`, writes `.exit`; `reject`/`same:` rows get no oracle run; logs to `data/golden-logs/cases/`). Run it. Expected: `unsorted_header` exit ≠ 0, all others 0.
- [ ] **Step 3: Failing tests.** `cases.rs`: `cases_match_oracle` (every row; for `oracle`/`same:` rows: `diff_bams_with` strict + `diff_metrics` empty and, for BAM output, no raw block difference — reuse `golden.rs`'s `first_block_difference` by moving it to `crates/rgatk/tests/common/mod.rs`; for `reject` rows: exit 2, stderr names the first option of the row's args, no output files), `cases_with_spills` (same with `--RGATK_READ_ENDS_IN_RAM 3`, spelled `RGATK_READ_ENDS_IN_RAM=3` in `picard` rows). `pass2.rs` units (goldens ignore `VN`/`CL`): `pg_record_uses_custom_name_version_cl`, `pg_null_adds_no_program_and_keeps_pg_tags`, `comments_appended_after_existing`.
- [ ] **Step 4:** `cargo test --workspace` → FAIL.
- [ ] **Step 5: Implement** (`markdup_cmd.rs` maps the options; `PROGRAM_RECORD_ID null` per Barclay's `null` rule from Task 1).
- [ ] **Step 6:** `cargo test --workspace` → PASS.
- [ ] **Step 7:** Commit: `feat(markdup): PG, COMMENT and ASSUME_SORT options with GATK goldens`.

---

### Task 3: Record-level options and no-effect confirmations

**Files:**
- Modify: `tests/fixtures/markdup/cases.tsv`, regenerated goldens, `crates/rgatk-markdup/src/{args.rs,lib.rs,pass2.rs}`, `crates/rgatk/src/{markdup_cmd.rs,markdup_options.rs}` (flip `CLEAR_DT`, `ADD_PG_TAG_TO_READS`, `TAGGING_POLICY`, `REMOVE_DUPLICATES` to `Implemented`; the four step-1 options to `NoEffect` or as step 1 decides)
- Create: `docs/superpowers/results/2026-12-markdup-cram.md` with a section "Options with no effect in flow mode" (Task 4 adds the facts section)

**Interfaces:**
- Consumes: case harness (Task 2).
- Produces: `args.rs`: `pub enum TaggingPolicy { DontTag, OpticalOnly, All }`; `pub struct RecordEdits { pub clear_dt: bool, pub add_pg_tag_to_reads: bool, pub tagging_policy: TaggingPolicy, pub remove_duplicates: bool }` (`Default` true, true, `DontTag`, false); `MarkDupArgs.records: RecordEdits`; `pass2::write_marked(…, edits: &RecordEdits, …)`; `Pass2Summary`/`RunSummary` gain `records_removed: u64`.

- [ ] **Step 1: Source check.** For `DUPLICATE_SCORING_STRATEGY`, `OPTICAL_DUPLICATE_PIXEL_DISTANCE`, `MAX_OPTICAL_DUPLICATE_SET_SIZE`, `REMOVE_SEQUENCING_DUPLICATES` (and `TAGGING_POLICY`'s `indexOpticalDuplicates` argument, `MarkDuplicates.java:272`) cite the lines showing whether they can reach flow-mode output; record each as a comment on its `MARKDUP_OPTIONS` entry and as a row (option, Java lines, why no effect) in the results doc. These citations are the evidence: flow mode rejects pairs and the fixtures are single-end, so no golden can show an optical or scoring effect. If one can reach the output, move it to Implemented (port it) or keep it RejectedUnlessDefault, per the spec.
- [ ] **Step 2: Cases** (implicit `@wgse`). `keep_dt` (mixed; `--CLEAR_DT false`), `no_pg_tags` (mixed; `--ADD_PG_TAG_TO_READS false`), `tag_all` (mixed; `--TAGGING_POLICY All`), `tag_all_keep_dt` (mixed; `--TAGGING_POLICY All --CLEAR_DT false`), `tag_optical` (basic; `--TAGGING_POLICY OpticalOnly`), `remove_dups` (`*`; `--REMOVE_DUPLICATES true`), `remove_seq_dups` (`*`; `--REMOVE_SEQUENCING_DUPLICATES true`), `scoring_total` and `scoring_random` (`*`; `-DS TOTAL_MAPPED_REFERENCE_LENGTH` / `RANDOM`), `optical` (read_names; `--OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 --MAX_OPTICAL_DUPLICATE_SET_SIZE 10`), `perf` (basic; `--MAX_RECORDS_IN_RAM 10 --SORTING_COLLECTION_SIZE_RATIO 0.5 -MAX_FILE_HANDLES 10 -MAX_SEQS 10 -use_jdk_deflater true -use_jdk_inflater true --VERBOSITY ERROR --QUIET true`), `legacy_records` (mixed, picard; `REMOVE_DUPLICATES=true TAGGING_POLICY=All CLEAR_DT=false`); rejects `tag_set_members` (`--TAG_DUPLICATE_SET_MEMBERS true`), `barcode` (`--BARCODE_TAG BC`), `regex_null` (`--READ_NAME_REGEX null`), `duplex` (`--DUPLEX_UMI true`), `flow_false` (`@raw --VALIDATION_STRINGENCY SILENT --FLOW_MODE false`), `two_inputs` (`-I {IN}`). Regenerate; expected all oracle rows exit 0. `tag_optical`, `optical`, `scoring_*` and `remove_seq_dups` are regression guards only (the run succeeds and equals GATK's on these inputs); they do not by themselves show the options have no effect.
- [ ] **Step 3: Failing tests.** `pass2.rs` units: `tagging_all_sets_dt_lb_after_clear`, `remove_duplicates_skips_record_but_counts_metrics`. `cases_match_oracle` picks up the new rows.
- [ ] **Step 4:** `cargo test --workspace` → FAIL.
- [ ] **Step 5:** Implement (pass 2 order as Java: `CLEAR_DT`, tagging, index++, removal, `PG`).
- [ ] **Step 6:** `cargo test --workspace` → PASS.
- [ ] **Step 7:** Commit: `feat(markdup): record-level MarkDuplicates options with GATK goldens`.

---

### Task 4: CRAM facts, test reference, CRAM fixtures and goldens

**Files:**
- Modify: `Cargo.toml` (`noodles` features += `cram`, `fasta`)
- Modify: `docs/superpowers/results/2026-12-markdup-cram.md` (add section "CRAM decode/encode facts")
- Modify: `scripts/gen-markdup-fixtures.py` → `tests/fixtures/markdup/ref.fa` (+ `.fai`), `cram_edges.sam`, `cram_multiref.sam`, `cram_noqual.sam`
- Modify: `scripts/oracle/make-markdup-cases.sh`, `tests/fixtures/markdup/cases.tsv`, `crates/rgatk/tests/cases.rs` (`const SKIP_CRAM_INPUT: bool = true`, `const SKIP_CRAM_OUTPUT: bool = true`: such rows are skipped and counted in the test output until Tasks 6 and 7 set them false)
- Modify: `scripts/oracle/make-markdup-golden.sh` (expected-failure fixtures `paired_error cram_noqual`); the three new fixtures also get Phase 1 argset goldens (`make-markdup-golden.sh cram_edges cram_multiref cram_noqual`), so the Phase 1 argset set grows from 60 to 72 cases (the 4 `cram_noqual` ones expect failure); `golden.rs`'s `>= 56` floor still holds
- Create: `crates/rgatk-markdup/tests/cram_facts.rs`

**Interfaces:**
- Produces: `ref.fa`: every `@SQ` used by any fixture (`chr1`, `chr2`, 100,000 bp) plus `ctg01`…`ctg30` (2,000 bp), from `random.Random(20261204)`, with a 50 bp lowercase stretch and a 20 bp `N` run in `chr1` (the generator asserts every fixture `@SQ` matches). Inputs `tests/golden/markdup/inputs/<fixture>.cram` (all fixtures), `cram_edges.lossy.cram` (`lossy_names=1`), `cram_edges.v31.cram` (`version=3.1`), `cram_multiref.cram` (`multi_seq_per_slice=1` if samtools accepts it, else htslib's automatic multi-ref switching), all `UR`-stripped. The facts table (field | htsjdk 4.2.0 file:line | noodles 0.121 file:line | rgatk action) that Tasks 6–7 implement.

- [ ] **Step 1: Facts.** Starting from "Facts established while planning", read htsjdk (`CRAMCompressionRecord`, `Slice.normalizeCRAMRecords`, mate restoration, `CRAMFileWriter`/`ContainerFactory` header handling, `SequenceUtil.toBamReadBasesInPlace`) and noodles-cram (`record.rs`, `record/data.rs`, `io/reader/container/slice*.rs`, `io/writer/record/convert.rs`, `io/writer/header.rs`) and fill one row each for: missing read name, unplaced MAPQ/POS, mate fields and TLEN for unpaired and attached mates, missing/partial QUAL, missing SEQ, `RG` decode (order, unknown id), `RG` not in header on write, MD/NM, decoded tag order, integer tag types, header changes on write (`M5`/`UR`/`@HD`), lowercase/IUPAC reference and read bases, multi-ref slices.
- [ ] **Step 2: Fixtures.** `cram_edges`: `md_ok` (SEQ = ref with one mismatch, correct `MD`/`NM`), `md_wrong` (wrong `MD`/`NM`), reads over the lowercase stretch and the `N` run, IUPAC bases, unmapped-placed read with QUAL `*`, secondary with SEQ and QUAL `*`, a mapped read with its unmapped mate placed beside it, every tag type (`A c C s S i I f Z H B:cCsSiIf`), no `RG`, `RG:Z:missing`, supplementary with `SA`, unplaced unmapped tail, and a duplicate pair. `cram_multiref`: two reads on each `ctg01..30`, a duplicate pair on `ctg05`. `cram_noqual`: one primary mapped read with QUAL `*` (GATK must fail).
- [ ] **Step 3: Cases and goldens.** Rows: `cram_in` (`*`, cram→bam), `cram_in_endq` (`*`, cram→bam, `endquality` flow args), `cram_in_lossy` (cram_edges, cram-lossy→bam), `cram_in_v31` (cram_edges, cram31→bam, `same:cram_in`), `cram_out` (`*`, bam→cram), `cram_both` (`*`, cram→cram), `cram_out_tag_all` (mixed, bam→cram, `--TAGGING_POLICY All`), `cram_no_ref` (basic, cram, `@noref`, reject), `cram_out_no_ref` (basic, bam→cram, `@noref`, reject). Regenerate. Expected: `cram_noqual.*` and `paired_error.*` exit ≠ 0, all other oracle rows 0.
- [ ] **Step 4: Characterisation tests** (`cram_facts.rs`, decoding the inputs with noodles; they pass at once — they pin noodles' column of the table): `multiref_fixture_has_multi_ref_container` (some container's `reference_sequence_context().is_many()`), `htslib_elided_md_nm` (`md_ok` has no `MD`/`NM` in the CRAM, `md_wrong` has both), `lossy_names_are_record_counters`, `decoded_rg_comes_last`, plus one test per other noodles fact the table relies on.
- [ ] **Step 5:** `cargo test --workspace` → PASS (CRAM rows skipped via the two constants; the new fixtures' Phase 1 BAM goldens pass).
- [ ] **Step 6:** Commit: `test: CRAM facts, test reference and GATK CRAM goldens`.

---

### Task 5: `bamdiff` reads CRAM

**Files:**
- Create: `crates/rgatk-compare/src/alignment.rs`
- Modify: `crates/rgatk-compare/src/{lib.rs,bam.rs}`, `src/bin/bamdiff.rs`
- Test: `crates/rgatk-compare/tests/compare.rs`

**Interfaces:**
- Produces: `pub enum AlignmentFormat { Bam, Cram }`; `pub fn detect_format(path: &Path) -> anyhow::Result<AlignmentFormat>`; `pub struct AlignmentReader` with `pub fn open(path: &Path, reference: Option<&Path>) -> anyhow::Result<Self>` (CRAM without reference → error naming `-R`), `pub fn header(&self) -> &sam::Header`, `pub fn format(&self) -> AlignmentFormat`, `pub fn next_record(&mut self) -> anyhow::Result<Option<RecordBuf>>`. `BamDiffOptions { strict_tags: bool, reference: Option<PathBuf>, records_only: bool }`; `diff_bams_with` accepts any mix of formats; strict tags generalised to `&dyn sam::alignment::Record` (ordered for same format, tag-sorted for mixed). CLI: `bamdiff [--strict] [--bytes] [--records-only] [-R ref.fa] EXPECTED ACTUAL`; `--bytes` with a CRAM → exit 2.

- [ ] **Step 1: Failing tests** (CRAMs written in a tempdir with noodles and a tiny reference): `cram_and_bam_with_same_records_have_no_diff` (lenient and strict), `cram_flag_change_reported`, `cram_without_reference_is_error`, `strict_same_format_compares_tag_order`, `bytes_mode_rejects_cram`, `records_only_ignores_header`; existing tests unchanged.
- [ ] **Step 2:** `cargo test -p rgatk-compare` → FAIL.
- [ ] **Step 3:** Implement (BAM–BAM path keeps today's reader and output text).
- [ ] **Step 4:** `cargo test -p rgatk-compare` → PASS; harness `cases.rs` passes `reference` for CRAM rows.
- [ ] **Step 5:** Commit: `feat(compare): bamdiff reads CRAM`.

---

### Task 6: CRAM input, reference and `@SQ M5` check

**Files:**
- Create: `crates/rgatk-markdup/src/{input.rs,reference.rs,cram_decode.rs}`
- Modify: `crates/rgatk-markdup/src/{lib.rs,pass1.rs,pass2.rs,error.rs}`, `Cargo.toml` of rgatk-markdup (`md-5 = "0.11"`), `crates/rgatk/src/{markdup_cmd.rs,markdup_options.rs}` (flip `REFERENCE_SEQUENCE` to `Implemented`)
- Modify: `crates/rgatk-markdup/tests/run.rs` (its `MarkDupError::NotBam` match becomes `UnsupportedInput { .. }`)
- Test: `crates/rgatk-markdup/tests/cram_input.rs`; CRAM-input rows of `cases.rs` enabled

**Interfaces:**
- Consumes: facts table (Task 4), `AlignmentReader` (Task 5, tests only).
- Produces:
  - `reference.rs`: `pub struct Reference`; `pub fn open(path: &Path) -> Result<Reference, MarkDupError>` (`<path>.fai`, else in-memory index + stderr note); `pub fn repository(&self) -> noodles::fasta::Repository`; `pub fn verify_header_md5s(&self, header: &sam::Header) -> Result<(), MarkDupError>` — every `@SQ` with `M5`: contig in the FASTA, same length, MD5 of the sequence with bytes outside `!`..`~` removed and letters uppercased equals `M5` (hex, any case); stops at the first mismatch; extra FASTA contigs allowed; one contig in memory at a time.
  - `input.rs`: `pub enum InputFormat { Bam, Cram }`; `pub fn detect_input_format(path: &Path) -> Result<InputFormat, MarkDupError>` (BAM magic as Phase 1's `read_bam_header`; `CRAM` + major 3 → Cram; else `UnsupportedInput`); `pub trait RecordBlocks: Send { fn next_block(&mut self, buf: &mut Vec<u8>) -> Result<bool, MarkDupError>; }` (one BAM record without `block_size`); `pub struct OpenedInput { pub header: sam::Header, pub blocks: Box<dyn RecordBlocks> }`; `pub fn open_input(path: &Path, format: InputFormat, reference: Option<&Reference>) -> Result<OpenedInput, MarkDupError>`. The BAM source is Phase 1's reader + `read_block` (moved from `pass2.rs`): the blocks are the file's bytes. The CRAM source walks containers with the Slice API (single-threaded here; Task 9 parallelises the same function) and calls `repository().clear()` when the container reference changes.
  - `cram_decode.rs`: `pub fn encode_as_htsjdk_bam(header: &sam::Header, record: &noodles::cram::Record<'_>, dst: &mut Vec<u8>) -> Result<(), MarkDupError>` — BAM-encode via `bam::io::Writer::from(Vec<u8>)`, strip `block_size`, then apply every decode-side "rgatk action" of the facts table, each with its `// Port of htsjdk/…:LINE`.
  - `pass1::build_read_ends(source: OpenedInput, args: &MarkDupArgs)`; `pass2::write_marked(source: OpenedInput, …)` (records as `bam::RecordRef::new(&block)`); `run` opens the input once per pass and, when the input is CRAM, opens the reference and verifies M5 before pass 1.
  - `MarkDupArgs.reference: Option<PathBuf>`. Errors: `NotBam` → `UnsupportedInput { path: PathBuf, detected: &'static str }` (`"SAM"`, `"gzip"`, `"CRAM 2.x"`, `"unknown"`); `ReferenceRequired { what: String }` (CLI exit 2); `ReferenceMismatch { contig: String, detail: String }`; `Cram(String)`.

- [ ] **Step 1: Failing tests** (`cram_input.rs`, references copied to a tempdir and edited): `m5_mismatch_names_contig` (one base changed in `chr2` → error contains `chr2`, no outputs), `m5_length_mismatch`, `missing_contig_for_m5_sq`, `extra_fasta_contig_allowed` (`>decoy` appended), `lowercase_reference_md5_matches`, `missing_fai_is_indexed_in_memory`, `cram_input_without_reference_fails`, `sam_input_rejected_names_sam`, `unplaced_tail_and_mates_match_golden` (`mixed.cram` record-for-record vs `mixed.cram_in` golden). Set `SKIP_CRAM_INPUT = false` (`cram_in*`, `cram_no_ref` rows).
- [ ] **Step 2:** `cargo test --workspace` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test --workspace` → PASS (Phase 1 goldens still byte-identical).
- [ ] **Step 5: Fast-path regression.** `scripts/gate/markdup-real.sh data/ug_chr20_10mb.sorted.bam` → `GATE PASS` (`--bytes` zero diffs); rgatk wall ≤ 5.7 s.
- [ ] **Step 6:** Commit: `feat(markdup): CRAM input with -R and @SQ M5 check`.

---

### Task 7: CRAM output

**Files:**
- Create: `crates/rgatk-markdup/src/{output.rs,cram_encode.rs}`, `scripts/oracle/cram-readback.sh`
- Modify: `crates/rgatk-markdup/src/{lib.rs,pass2.rs}`, `crates/rgatk/src/markdup_cmd.rs`
- Test: `crates/rgatk-markdup/tests/cram_output.rs`; CRAM-output rows of `cases.rs` enabled; `crates/rgatk/tests/cli.rs` (`rejects_non_bam_output` rewritten)

**Interfaces:**
- Consumes: `Reference` (Task 6), facts table (Task 4).
- Produces:
  - `pub enum OutputFormat { Bam, Cram }`; `pub fn output_format(path: &Path) -> Result<OutputFormat, MarkDupError>` (port of `SAMFileWriterFactory.java:493`: `.cram` → Cram, `.sam` → `Unsupported`, else Bam).
  - `pub trait RecordSink: Send { fn write_header(&mut self, header: &sam::Header) -> Result<(), MarkDupError>; fn write_block(&mut self, block: &[u8]) -> Result<(), MarkDupError>; fn write_blocks(&mut self, prefixed: &[u8]) -> Result<(), MarkDupError>; fn finish(self: Box<Self>) -> Result<(), MarkDupError>; }` (`write_block`: one record without `block_size`; `write_blocks`: a buffer of `block_size`-prefixed records — `BamSink` writes it through unchanged, `CramSink` splits it and handles each record as `write_block`); `pub fn create_sink(file: File, format: OutputFormat, reference: Option<&Reference>) -> Result<Box<dyn RecordSink>, MarkDupError>`. `BamSink` = Phase 1's raw block writer. `CramSink` = `noodles::cram::io::writer::Builder::default().set_reference_sequence_repository(…).preserve_read_names(true).build_from_writer(BufWriter<File>)`; `write_block` applies `cram_encode::prepare` then writes `bam::RecordRef::new(block)` with `write_alignment_record`; `finish` = `try_finish`.
  - `cram_encode.rs`: `pub fn prepare(block: &mut Vec<u8>, header: &sam::Header) -> Result<(), MarkDupError>` — the encode-side actions of the facts table (at least: drop an `RG` naming a read group absent from the header, `CRAMCompressionRecord.java:199-209`). Output header changes follow the table's "header changes on write" row.
  - BAM input + CRAM output verifies M5 like Task 6.

- [ ] **Step 1: Failing tests.** `cram_output.rs`: `rg_not_in_header_dropped` (`libraries` → rgatk CRAM's record has no `RG`, as the golden), `cram_output_header_matches_golden` (header diff empty for `mixed.cram_out`). `cli.rs`: rewrite `rejects_non_bam_output` (it asserts `out.cram` is a usage error, now wrong) into `odd_output_extension_writes_bam` (`-O out.txt` → BAM) and `sam_output_rejected` (`-O out.sam` → exit 2); no duplicate of its `.sam` half remains. Set `SKIP_CRAM_OUTPUT = false`.
- [ ] **Step 2:** `cargo test --workspace` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test --workspace` → PASS.
- [ ] **Step 5: Readback.** `cram-readback.sh` decodes every rgatk CRAM from the `cram_out`/`cram_both` cases and the matching golden CRAM with `scripts/oracle/gatk PrintReads -R ref.fa` and compares with `bamdiff --strict --records-only`; also `samtools quickcheck` and equal `samtools view -c`. Expected: `all <N> CRAMs read back identically`.
- [ ] **Step 6: Fast-path regression.** `scripts/gate/markdup-real.sh data/ug_chr20_10mb.sorted.bam` → `GATE PASS` (`--bytes` zero diffs); rgatk wall ≤ 5.7 s.
- [ ] **Step 7:** Commit: `feat(markdup): CRAM output`.

---

### Task 8: `CREATE_INDEX`, `CREATE_MD5_FILE`, `COMPRESSION_LEVEL`

**Files:**
- Create: `crates/rgatk-markdup/src/companions.rs`
- Modify: `crates/rgatk-markdup/src/{lib.rs,output.rs,bam_io.rs}`, `crates/rgatk/src/{markdup_cmd.rs,markdup_options.rs}` (flip `CREATE_INDEX`, `CREATE_MD5_FILE`, `COMPRESSION_LEVEL` to `Implemented`), `crates/rgatk/tests/cases.rs`, `cases.tsv`
- Test: `crates/rgatk-markdup/tests/companions.rs`

**Interfaces:**
- Consumes: `OutputFormat`, `create_sink` (Task 7).
- Produces: `MarkDupArgs { create_index: bool, create_md5_file: bool, compression_level: Option<u8> }` (`None` = noodles default 6; CLI accepts what GATK accepts, per golden); `create_sink(file, format, reference, compression_level)`; `pub fn index_path(output: &Path, format: OutputFormat) -> PathBuf` (BAM: `.bam` stripped then `.bai`; CRAM: `<output>.crai`); `pub fn md5_path(output: &Path) -> PathBuf` (`<output>.md5`); `pub fn write_index(output: &Path, format: OutputFormat, dst: &Path) -> Result<(), MarkDupError>` (noodles `bam::fs::index`/`bam::bai::fs::write`, `cram::fs::index`/`cram::crai::fs::write`); `pub struct Md5Writer<W: Write>` (hashes bytes as they are written; `finish() -> (W, String)`, 32 lowercase hex). Index and MD5 go to temps beside their targets and are persisted with the output and metrics; a failed run leaves none of them.

- [ ] **Step 1: Cases.** `index_bam` (basic; `--CREATE_INDEX true`), `index_cram` (basic, bam→cram), `md5_bam`, `md5_cram` (`--CREATE_MD5_FILE true`), `level0`, `level9` (`--COMPRESSION_LEVEL 0`/`9`), `level_bad` (`--COMPRESSION_LEVEL 10`; GATK decides), `legacy_companions` (picard; `CREATE_INDEX=true CREATE_MD5_FILE=true`). Regenerate.
- [ ] **Step 2: Failing tests.** Harness: when the golden has an index/MD5 sidecar, rgatk's must exist at `index_path`/`md5_path`; `index_answers_queries` (noodles indexed reader: per `@SQ`, the query returns exactly a full scan's records for it; unmapped count equal); MD5 file equals the MD5 of rgatk's output bytes and matches `^[0-9a-f]{32}$`. Units: `bam_index_path_strips_bam`, `cram_index_path_appends_crai`, `failed_run_leaves_no_companions`, `level0_output_larger_than_level9_same_records`.
- [ ] **Step 3:** `cargo test --workspace` → FAIL.
- [ ] **Step 4:** Implement.
- [ ] **Step 5:** `cargo test --workspace` → PASS.
- [ ] **Step 6:** Commit: `feat(markdup): index, MD5 and compression level outputs`.

---

### Task 9: `--RGATK_THREADS`, BGZF workers, parallel CRAM decode and encode

**Files:**
- Create: `crates/rgatk-markdup/src/{threads.rs,par.rs,cram_container.rs}`, `crates/rgatk-markdup/tests/{determinism.rs,common/mod.rs}` (`write_large_bam` copied from `crates/rgatk/tests/cli.rs`, which keeps its own)
- Modify: `crates/rgatk/tests/golden.rs` (`golden_single_thread`), `crates/rgatk/tests/cases.rs` (`cases_single_thread`; `RGATK_THREADS=1` in `picard` rows), `crates/rgatk/tests/cli.rs` (`rgatk_threads_zero_is_usage_error`)
- Modify: `crates/rgatk-markdup/src/{bam_io.rs,input.rs,output.rs,lib.rs}`, `crates/rgatk/src/{markdup_cmd.rs,markdup_options.rs}`

**Interfaces:**
- Consumes: `RecordBlocks` (Task 6), `RecordSink` (Tasks 7–8).
- Produces:
  - `pub struct Threads(NonZeroUsize)`: `available()`, `new(n: usize) -> Option<Self>`, `get() -> usize`; `MarkDupArgs.threads: Threads`; option `RGATK_THREADS` (`Rgatk` class; `0` or non-number → exit 2).
  - `pub fn ordered_map<T: Send, R: Send>(threads: Threads, cancel: &CancelFlag, input: impl Iterator<Item = Result<T, MarkDupError>> + Send, work: impl Fn(T) -> R + Sync, sink: impl FnMut(R) -> Result<(), MarkDupError>) -> Result<(), MarkDupError>` — one producer thread, `threads` workers, reorder buffer on the calling thread, `sync_channel(2 × threads)` bounds memory; results reach `sink` in input order; the first error in input order wins; `threads = 1` → plain loop on the calling thread, no threads spawned.
  - `bam_io::reader(file, threads)`, `bam_io::writer(file, threads, level)`: `threads = 1` → `bgzf::io::Reader`/`Writer`; else multithreaded with `threads` workers (the Phase 1 caps 4/8 go away; the gate re-measures).
  - CRAM decode: the Task 6 container loop runs inside `ordered_map` on a background thread (producer = `read_container` into fresh `Container`s, work = decode a container to `block_size`-prefixed BAM records, bounded hand-off to `next_block`).
  - CRAM encode: `CramSink` batches `pub const RECORDS_PER_CONTAINER: usize = 10_240` blocks; work = encode a batch with a private `cram::io::Writer` over `Vec<u8>` (same builder settings), `try_finish`, strip the EOF container (bytes taken once from finishing an empty writer); writer thread calls `cram_container::set_record_counters(buf: &mut Vec<u8>, first: u64) -> io::Result<u64>` (rewrites every container's and slice header's record counter, container length, landmarks, CRC32s; returns the next counter). Same batching at `threads = 1`.

- [ ] **Step 1: Failing tests.** `chunked_cram_equals_sequential_writer` (50,000 records fed to `CramSink::write_blocks` in uneven buffers at threads 4 vs one noodles `cram::io::Writer` → identical bytes), `record_counter_patch_roundtrip` (patched stream decodes; counters 0, 10240, …), `ordered_map_keeps_order_and_first_error` (units, incl. threads 1 spawning nothing: run on a thread with a thread-local marker), `bam_output_identical_across_threads` (all golden fixtures + a 200,000-record synthetic BAM at threads 1, 2, 7: output bytes, metrics equal), `cram_output_identical_across_threads` (records equal; bytes equal expected), `cram_input_identical_across_threads`, `errors_identical_across_threads` (`cram_noqual`, `paired_error` at 1 and 4: same message); in `cli.rs`: `rgatk_threads_zero_is_usage_error`.
- [ ] **Step 2:** `cargo test --workspace` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test --workspace` → PASS; the whole golden and case suites also pass with `--RGATK_THREADS 1` (`golden_single_thread`, `cases_single_thread`).
- [ ] **Step 5: Fast-path regression.** `scripts/gate/markdup-real.sh data/ug_chr20_10mb.sorted.bam` → `GATE PASS` (`--bytes` zero diffs); rgatk wall ≤ 5.7 s at the default thread count.
- [ ] **Step 6:** Commit: `feat(markdup): --RGATK_THREADS and parallel CRAM decode/encode`.

---

### Task 10: Parallel pass 1 and sorter

**Files:**
- Modify: `crates/rgatk-markdup/src/{pass1.rs,sorting.rs}`
- Test: units in both; `crates/rgatk-markdup/tests/determinism.rs`

**Interfaces:**
- Consumes: `ordered_map`, `Threads` (Task 9).
- Produces: pass 1 in chunks of `PASS1_CHUNK = 4096` blocks (`pub(crate) fn build_read_ends_chunked(…, chunk: usize)` for tests). Workers compute per record only pure values: classification (skip / unplaced-unmapped / read ends without `library_id`), `RG` and `PG` bytes, location parse (own `ReadNameParser`), flow coordinates and score, or that record's error. The collector replays Phase 1's sequential loop over them in file order: `PG` first-seen, `libraries.library_id(rg)`, unmapped-tail rule, and the error the sequential loop would raise first. `ExternalSorter::with_threads(self, threads: Threads) -> Self`: a full buffer is sorted and spilled on one background thread (at most one in flight; memory ≤ 2 × `max_in_ram` items); `finish` sorts the last buffer as `threads` chunks in parallel and merges them (total-order comparator ⇒ same order).

- [ ] **Step 1: Failing tests.** `pass1_identical_across_threads` (all golden fixtures + synthetic, threads 1/3/8, chunk 3 and default: equal fragments, `pg_ids_seen`, library ids, `records_seen`), `pg_and_library_order_across_chunk_boundary`, `error_parity_after_unmapped_tail` (mapped read with QUAL `*` after the tail: `NotCoordinateSorted` at any thread count), `background_spill_sort_identical`, `parallel_final_sort_identical`.
- [ ] **Step 2:** `cargo test -p rgatk-markdup` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test --workspace` → PASS.
- [ ] **Step 5: Fast-path regression.** `scripts/gate/markdup-real.sh data/ug_chr20_10mb.sorted.bam` → `GATE PASS` (`--bytes` zero diffs); rgatk wall ≤ 5.7 s at the default thread count; record its wall at `--RGATK_THREADS 1` and default in the commit message.
- [ ] **Step 6:** Commit: `perf(markdup): parallel pass 1 and background sort spills`.

---

### Task 11: Parallel pass 2

**Files:**
- Modify: `crates/rgatk-markdup/src/{pass2.rs,metrics.rs,library.rs}`
- Test: units in `pass2.rs`; `crates/rgatk-markdup/tests/determinism.rs`

**Interfaces:**
- Consumes: `ordered_map` (Task 9), `RecordEdits` (Task 3), `RecordSink` (Tasks 7–9).
- Produces: `pub(crate) struct Pass2Chunk { first_index: i64, blocks: Vec<u8> /* block_size-prefixed */, duplicate_indexes: Vec<i64> /* sorted, within the chunk */ }`; `fn rewrite_chunk(chunk: Pass2Chunk, ctx: &RewriteContext) -> Result<RewrittenChunk, MarkDupError>`; `RewrittenChunk { out: Vec<u8>, metrics: Vec<FlowDuplicationMetrics>, duplicates: u64, written: u64, removed: u64 }`; `FlowDuplicationMetrics::merge(&mut self, other: &FlowDuplicationMetrics)`. The producer slices the sorted duplicate-index stream per chunk; the collector does the coordinate-order check, merges metrics by library, and passes each chunk's `out` to `RecordSink::write_blocks` (Task 7) in order.

- [ ] **Step 1: Failing tests.** `rewrite_chunk_equals_sequential` (every golden fixture split into chunks of 1, 3, 4096), `pass2_identical_across_threads` (all case outputs at threads 1 and 4: BAM bytes, CRAM records, metrics).
- [ ] **Step 2:** `cargo test -p rgatk-markdup` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test --workspace` → PASS (including `golden_single_thread`, `cases_single_thread`).
- [ ] **Step 5: Fast-path regression.** `scripts/gate/markdup-real.sh data/ug_chr20_10mb.sorted.bam` → `GATE PASS` (`--bytes` zero diffs); rgatk wall ≤ 5.7 s at the default thread count; record its wall at `--RGATK_THREADS 1` and default in the commit message.
- [ ] **Step 6:** Commit: `perf(markdup): parallel pass 2`.

---

### Task 12: Real-data gate, scaling and results

**Files:**
- Create: `scripts/gate/cram-region-copy.sh`
- Modify: `scripts/gate/markdup-real.sh`, `scripts/gate/markdup-bench.sh`, `docs/superpowers/results/2026-12-markdup-cram.md`, `README.md` (CRAM, `-R`, `gatk`/`picard` symlinks, `--RGATK_THREADS`)

**Interfaces:**
- Consumes: everything above.
- Produces: `markdup-real.sh INPUT [-R ref] [--out-format bam|cram] [OUTDIR]` (GATK with `GATK_XMX=16g`; fails if GATK's log line "Will retain up to N data points" has N below the input's primary mapped count, `samtools view -c -F 0x904`; comparisons `bamdiff --strict [-R]`, `metricsdiff`, and `bamdiff --bytes` for BAM outputs); `markdup-bench.sh` takes `RGATK_THREADS_LIST` (default `"1 4 0"`, 0 = default).

- [ ] **Step 1: Data.** (a) User CRAM and `hs37d5.fa` in place; outputs in `data/gate/myheritage*`. (b) `cram-region-copy.sh <url> chr20 data/ug_chr20.cram`: fetches `<url>.crai` to `data/NA24385-Z0027.cram.crai` unless already there; checks the remote file's version (`curl -r 0-5`) is 3.0; copies the file header and every chr20 container verbatim with ranged `curl` (offsets from the `.crai`); appends the EOF container. Expected: `samtools quickcheck` ok and `samtools view -c` = 10,093,550. If the version is 3.1 or the count differs, use `samtools view -C -T data/ref/Homo_sapiens_assembly38.fasta --output-fmt-option version=3.0 data/ug_chr20.sorted.bam` instead and say so in the results doc.
- [ ] **Step 2: Accuracy gate** (wgsextract arguments + `-R`): user CRAM→BAM, user CRAM→CRAM, chr20 CRAM→BAM, chr20 CRAM→CRAM; Phase 1 regression on `ug_chr20.sorted.bam` and `ug_chr20_10mb.sorted.bam` (BAM→BAM). Expected: every comparison exits 0 (`GATE PASS`). Any difference: superpowers:systematic-debugging, a minimal reproduction added to `cram_edges` (or a new fixture), goldens regenerated, fix, rerun.
- [ ] **Step 3: Benchmark.** 3 runs each, interleaved: GATK vs rgatk at threads 1, 4, default for user CRAM→BAM, user CRAM→CRAM and chr20 BAM→BAM (wall, CPU, peak RSS). Gate: rgatk default wall ≤ GATK wall on each; chr20 BAM→BAM default ≤ 41 s (Phase 1 37.3 s + 10%); recheck `scripts/gate/markdup-real.sh data/ug_chr20_10mb.sorted.bam` → `GATE PASS` (`--bytes` zero diffs); rgatk wall ≤ 5.7 s at the default and at `--RGATK_THREADS 1`. If not, profile and optimise without changing output, then rerun Step 2.
- [ ] **Step 4: Platform check.** `rustup target add` and `cargo check --release -p rgatk --target <t>` for `x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`, `x86_64-pc-windows-msvc`, `aarch64-pc-windows-msvc`, `x86_64-apple-darwin` (Phase 1's list; host `aarch64-apple-darwin` is built and tested natively) → all succeed.
- [ ] **Step 5: Results doc.** Verdict, data provenance (aggregate counts only for the user's file), commands, accuracy table, thread-scaling table vs GATK, CLI compatibility summary (option classes), known differences (`.crai` vs htsjdk `.cram.bai`, CRAM 3.1 input accepted, GATK spill), the facts table from Task 4.
- [ ] **Step 6:** Commit: `docs: CRAM and multithreading gate results`.
