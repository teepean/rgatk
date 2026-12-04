# Phase 1: MarkDuplicates (flow mode) in Rust — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk MarkDuplicates` — a pure-Rust port of Picard 3.4.0 MarkDuplicates in flow mode that marks exactly the same reads as duplicates and writes the same metrics values as GATK 4.6.2.0.

**Architecture:** Cargo workspace. `rgatk-java` reproduces the Java/htsjdk behaviours that reach output (HashSet iteration order, DecimalFormat, base36 IDs). `rgatk-markdup` is a class-by-class port of the Picard flow path (two passes over the BAM: build and sort read ends, find duplicate sets, then rewrite with flags). `rgatk` is the CLI. `rgatk-compare` holds the `bamdiff`/`metricsdiff` tools used by golden tests and the real-data gate. GATK runs only in scripts that produce committed golden outputs.

**Tech Stack:** Rust (stable, `~/.cargo/bin` — already installed, not on PATH), noodles (bam, sam, bgzf), clap, thiserror/anyhow. Oracle: Homebrew `openjdk@17`, GATK 4.6.2.0 release zip, samtools (installed via Homebrew).

**Spec:** `docs/superpowers/specs/2026-12-04-rust-gatk-port-design.md`

## Global Constraints

- Reference versions: GATK 4.6.2.0, Picard 3.4.0, htsjdk 4.2.0. Every ported function cites its Java source as `// Port of picard/.../File.java:LINE`.
- Pure Rust: no C/Java library dependency in `rgatk` (noodles for BAM I/O).
- DNA results identical to GATK: every record's FLAG (incl. 0x400) and all fields/tags equal; every metrics value equal. File bytes, compression, `@PG` VN/CL text, metrics `#` header lines, and log text need not match.
- CLI must accept exactly what wgsextract-cli passes: `MarkDuplicates -I sorted.bam -O out.bam -M metrics.txt --TMP_DIR dir --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0`.
- Out of scope, rejected with a clear error: `FLOW_MODE false`, multiple `-I`, barcodes/UMI options, `TAGGING_POLICY` ≠ `DontTag`, `REMOVE_DUPLICATES`/`REMOVE_SEQUENCING_DUPLICATES` true, `TAG_DUPLICATE_SET_MEMBERS` true, `READ_NAME_REGEX` other than default, `VALIDATION_STRINGENCY` ≠ `SILENT`, CRAM/SAM output, input sort order ≠ coordinate.
- Java integer semantics: `int`/`short`/`long` widths with wrapping arithmetic where Java would wrap; comparator differences computed as Java `int` subtraction.
- Oracle runs use `-Duser.language=en -Duser.country=US`; rgatk always writes `.` as the decimal separator.
- Licence: keep Picard (MIT) and htsjdk (MIT) notices in `NOTICE`.
- Shell setup for every command below: `export PATH="$HOME/.cargo/bin:$PATH"`.

## Facts established from the Java source (the port must preserve them)

- Flow mode throws `FLOW_MODE does not support paired reads` for any primary mapped read with the paired flag set and mate mapped (`MarkDuplicatesForFlowHelper.java:168`). So the pair path, optical-duplicate tracking and all three set-size histograms are never populated; `READ_PAIRS_EXAMINED` is always 0, `ESTIMATED_LIBRARY_SIZE` is always null (empty cell) and the metrics file has **no histogram section**.
- Pass 1 stops at the first unmapped record with reference index −1 (`MarkDuplicates.java:475` loop). Pass 2 walks every record.
- Read-end sort order is total (ties end on `read1IndexInFile`), so any correct sort algorithm gives Picard's order **while Picard's `SortingCollection` does not spill**; only the comparator must match (`MarkDuplicates.java:982`). *(Corrected in the final review.)* Once htsjdk's `SortingCollection` spills, every read end goes through `ReadEndsForMarkDuplicatesCodec`, which writes and reads `read2Coordinate` only when `orientation > ReadEnds.R` (`ReadEndsForMarkDuplicatesCodec.java:57-64, 89-98`). In flow mode `read2Coordinate` is the read's end coordinate (`ReadEnds.java:38`), so every fragment comes back with `read2Coordinate = -1`: `--FLOW_USE_END_IN_UNPAIRED_READS true` is effectively ignored and tie-breaks depend on where the spill files were cut (JVM heap). GATK spills above `(int)(maxMemory * SORTING_COLLECTION_SIZE_RATIO (0.25) / 69)` read ends (`MarkDuplicates.java:483`); wgsextract-cli passes no `-Xmx` (JVM default: 1/4 of RAM), so whole genomes spill. Measured on `data/ug_chr20_10mb.sorted.bam` with the wgsextract arguments: GATK 26,831 duplicates normally, 98,334 with `--SORTING_COLLECTION_SIZE_RATIO 0.001` (forced spill); rgatk 26,831 at any `--RGATK_READ_ENDS_IN_RAM`. **User decision:** rgatk always uses the end coordinate (deterministic, equal to non-spilling GATK and to wgsextract-cli's intent, `backends.py:98-100` "single-end reads are duplicates only when both ends match"); the difference from spilling GATK is accepted and documented in `docs/superpowers/results/2026-12-phase1-markdup.md`.
- Within a duplicate set the kept read is the **first** in sort order with the strictly highest `score` (`markDuplicateFragments`, `MarkDuplicates.java:954`).
- Tile/x/y parsed from read names take part in the sort, hence in tie-breaks. x and y are truncated to `short` (`PhysicalLocationShort`). Defaults are −1.
- Pass 2 clears 0x400 on every non-duplicate, removes `DT` (`CLEAR_DT=true`), and sets `PG` to `chainedPgIds.get(oldPG)`; a missing mapping removes `PG`.
- Metrics bean class is `picard.sam.FlowBasedDuplicationMetrics`; libraries come from a `TreeMap` (Java `String.compareTo` order), pre-populated from every `@RG` library (missing `LB` → `Unknown Library`).
- `FormatUtil`: doubles printed with `DecimalFormat`, max 6 fraction digits, `HALF_DOWN`, no grouping, NaN/∞ → `?`; null → empty string; longs as plain integers.

## Review Focus

1. **Input not really coordinate sorted** (a mapped record after the unmapped tail, or `@HD SO` not `coordinate`): rgatk must exit non-zero with a clear message, never write plausible-looking output. (Task 9 test `rejects_mapped_record_after_unmapped_tail`, Task 10 test `rejects_non_coordinate_header`.)
2. **Primary mapped read with missing qualities (`*`) or `SEQ *`**: GATK fails; rgatk must fail with a message naming the read, not panic or score it. (Task 6 test `missing_qualities_is_error`.)
3. **Record whose `RG` tag names a read group absent from the header**: library is `Unknown Library`, counted in metrics, no crash. (Golden fixture `libraries`.)
4. **Deep pileups** (hundreds of thousands of reads at one start/end): one kept read, bounded memory, finishes. (Task 9 test `deep_pileup_keeps_one`.)
5. **Failure mid-run** (unwritable `--TMP_DIR`, disk full, killed): non-zero exit, spill files removed, no output left that looks complete. (Task 7 test `spill_files_removed_on_drop`, Task 10 test `unwritable_tmp_dir_fails`.)

---

### Task 1: Workspace, oracle install, reference sources

**Files:**
- Create: `Cargo.toml` (workspace: `crates/*`), `rust-toolchain.toml` (stable), `.gitignore` (`target/`, `reference/`, `oracle/`, `data/`), `NOTICE`, `README.md` (one paragraph + how to run tests)
- Create: `crates/rgatk/` (bin, `src/main.rs` printing usage), `crates/rgatk-java/`, `crates/rgatk-markdup/`, `crates/rgatk-compare/` (lib skeletons)
- Create: `scripts/oracle/install.sh`, `scripts/oracle/gatk`, `scripts/fetch-reference-sources.sh`

**Interfaces:**
- Produces: `scripts/oracle/gatk <Tool> <args…>` — runs `$(brew --prefix openjdk@17)/bin/java -Duser.language=en -Duser.country=US -Xmx8g -jar oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar "$@"`.
- Produces: `reference/picard` (tag `3.4.0`) and `reference/htsjdk` (tag `4.2.0`) shallow clones; all `// Port of` citations are relative to these.

- [ ] **Step 1:** `git init`; write the workspace files and empty crates; `cargo build --workspace` succeeds.
- [ ] **Step 2:** Write `scripts/oracle/install.sh`: `brew install openjdk@17` (if missing), download `https://github.com/broadinstitute/gatk/releases/download/4.6.2.0/gatk-4.6.2.0.zip` into `oracle/`, unzip, verify the jar exists. Idempotent.
- [ ] **Step 3:** Run it, then `scripts/oracle/gatk --version`. Expected output contains `The Genome Analysis Toolkit (GATK) v4.6.2.0` and `HTSJDK Version: 4.2.0` and `Picard Version: 3.4.0`.
- [ ] **Step 4:** Write and run `scripts/fetch-reference-sources.sh`; expected: `reference/picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java` exists.
- [ ] **Step 5:** Commit: `chore: workspace, oracle install and reference sources`.

---

### Task 2: `rgatk-java` — Java behaviours that reach output

**Files:**
- Create: `crates/rgatk-java/src/{lib.rs,hash.rs,hash_set_order.rs,decimal_format.rs,base36.rs}`
- Create: `scripts/oracle/java-fixtures.jsh` (run with `jshell`) → writes `crates/rgatk-java/tests/data/decimal_format.tsv` and `hash_set_order.tsv` (committed)
- Test: `crates/rgatk-java/tests/java_fixtures.rs`

**Interfaces:**
- Produces:
  - `pub fn string_hash_code(s: &str) -> i32` — `String.hashCode` over UTF-16 code units, wrapping.
  - `pub fn hash_set_iteration_order(insertion_order: &[Option<String>]) -> Vec<Option<String>>` — iteration order of a default `java.util.HashSet` (initial capacity 16, load factor 0.75, `h ^ (h >>> 16)` spreading, `null` hashes to 0, resize split preserving relative order). Inputs are unique.
  - `pub fn format_metric_double(v: f64) -> String` — htsjdk `FormatUtil.format(double)`.
  - `pub fn format_metric_long(v: i64) -> String`.
  - `pub fn positive_four_digit_base36(n: i32) -> String` — `SamFileHeaderMerger.positiveFourDigitBase36Str` (htsjdk `SamFileHeaderMerger.java:498`), digits `0-9A-Z` as in `INT_TO_BASE36`.
  - `pub fn java_utf16_cmp(a: &str, b: &str) -> std::cmp::Ordering` — `String.compareTo`.

- [ ] **Step 1: Generate fixtures with Java.** `java-fixtures.jsh` writes:
  - `decimal_format.tsv`: `<f64 bits as 16 hex>\t<FormatUtil output>` for: 0.0, 1.0, NaN, +∞, 0.5, 1e-7, 5e-7, 1.5e-6, 2.5e-7, 0.1234565, 0.9999995, 0.99999949; every `n/d` with 0 ≤ n ≤ d ≤ 400; and 20,000 values from `new java.util.Random(42).nextDouble()`. Uses `new htsjdk.samtools.util.FormatUtil().format(Object)` with the GATK jar on the class path.
  - `hash_set_order.tsv`: for 300 cases from `new Random(7)`: 1–40 unique strings (random length 1–20 over `[A-Za-z0-9._-]`, ~10% of cases also include `null` at a random insertion point), columns `insertion order` and `iteration order`, items joined by `\u0001`, `null` written as `\u0000`.
- [ ] **Step 2: Write failing tests** `decimal_format_matches_java` (every row equal) and `hash_set_order_matches_java` (every row equal), plus unit tests: `string_hash_code("MarkDuplicates")` equals the Java value printed by the fixture script, `positive_four_digit_base36(0) == "0"`, `positive_four_digit_base36(36) == "10"`, `java_utf16_cmp("a\u{FFFF}", "a\u{10000}") == Greater`.
- [ ] **Step 3:** Run `cargo test -p rgatk-java`; expected FAIL (unimplemented).
- [ ] **Step 4: Implement.** `format_metric_double`: round the **exact** binary value (Rust `format!("{:.1074}", v)` is exact) to 6 fraction digits with HALF_DOWN, strip trailing zeros and a trailing `.`, minimum one integer digit; NaN/∞ → `?`; `-0.0` → `-0` (as Java). This equals JDK ≥ 8 DecimalFormat behaviour; the fixture is the authority.
- [ ] **Step 5:** `cargo test -p rgatk-java`; expected PASS.
- [ ] **Step 6:** Commit: `feat(java): HashSet order, FormatUtil doubles, base36 ids`.

---

### Task 3: `rgatk-compare` — `bamdiff` and `metricsdiff`

**Files:**
- Create: `crates/rgatk-compare/src/{lib.rs,bam.rs,metrics.rs}`, `src/bin/bamdiff.rs`, `src/bin/metricsdiff.rs`
- Test: `crates/rgatk-compare/tests/compare.rs` (builds tiny BAMs in a tempdir with noodles)

**Interfaces:**
- Produces:
  - `pub struct BamDiff { pub records_compared: u64, pub header_diffs: Vec<String>, pub record_diffs: Vec<String>, pub record_diff_count: u64 }` with `pub fn is_empty(&self) -> bool`. `record_diffs` keeps the first 50.
  - `pub fn diff_bams(expected: &Path, actual: &Path) -> anyhow::Result<BamDiff>` — records compared **in file order**; a count mismatch is a diff. Per record: QNAME, FLAG, reference, POS, MAPQ, CIGAR, mate reference, mate POS, TLEN, SEQ, QUAL, and tags as a map tag→value with integer types normalised to i64 and arrays compared element-wise (tag order ignored). Header: `@HD`, `@SQ`, `@RG`, `@CO` compared as parsed records in order; `@PG` compared by (ID, PN, PP) in order, VN/CL ignored.
  - `pub fn diff_metrics(expected: &Path, actual: &Path) -> anyhow::Result<Vec<String>>` — ignores lines starting with `# ` and `## htsjdk.samtools.metrics.StringHeader`; compares all other lines (including `## METRICS CLASS…`, column header, rows, blank-line structure) exactly.
  - Binaries: `bamdiff EXPECTED ACTUAL`, `metricsdiff EXPECTED ACTUAL` → print diffs, exit 0 if none else 1.

- [ ] **Step 1: Write failing tests:** `identical_bams_have_no_diff`; `flipped_duplicate_flag_is_reported` (diff text contains the QNAME and `FLAG`); `tag_order_and_int_width_ignored` (`XA:i:5` as `c` vs `i`, different order → no diff); `pg_cl_ignored_but_pp_compared`; `record_count_mismatch_is_reported`; `metrics_header_comments_ignored`; `metrics_value_change_reported`.
- [ ] **Step 2:** `cargo test -p rgatk-compare` → FAIL.
- [ ] **Step 3:** Implement with noodles readers.
- [ ] **Step 4:** `cargo test -p rgatk-compare` → PASS.
- [ ] **Step 5:** Commit: `feat(compare): bamdiff and metricsdiff`.

---

### Task 4: Golden fixtures produced by GATK

**Files:**
- Create: `tests/fixtures/markdup/*.sam` (hand-written inputs, listed below)
- Create: `tests/fixtures/markdup/argsets.tsv` (name → extra args)
- Create: `scripts/oracle/make-markdup-golden.sh`
- Create (generated, committed): `tests/golden/markdup/<fixture>.<argset>.{bam,metrics.txt,exit}` and `tests/golden/markdup/<fixture>.sorted.bam` (the input actually fed to GATK)

**Interfaces:**
- Produces: the golden set consumed by Task 10's `golden_matches_gatk` test. `<…>.exit` holds GATK's exit code; when non-zero there is no `.bam`/`.metrics.txt`.

Argument sets (all also pass `--VALIDATION_STRINGENCY SILENT --FLOW_MODE true`):

| name | extra args |
|---|---|
| `wgse` | `--FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0` |
| `flowdefault` | (none) |
| `variants` | `--FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_UNPAIRED_END_UNCERTAINTY 2 --FLOW_UNPAIRED_START_UNCERTAINTY 1 --FLOW_Q_IS_KNOWN_END true --FLOW_SKIP_FIRST_N_FLOWS 2` |
| `endquality` | `--FLOW_DUP_STRATEGY FLOW_END_QUALITY_STRATEGY --FLOW_USE_END_IN_UNPAIRED_READS true` |

Fixtures (each a SAM with `@HD SO:coordinate`, `@SQ chr1 LN:100000`, `chr2 LN:100000`, and `@RG` lines with `FO:TGCA` unless stated; reads 30–80 bp):

| fixture | what it must contain |
|---|---|
| `basic` | 3 forward reads, same start and end, different quality sums → highest kept; 2 more with equal scores → earlier one kept |
| `strands` | reverse reads sharing alignment end but different starts (dups); forward + reverse at same start (not dups) |
| `ends` | same start, ends differing by 0, 1, 2, 3 bp (exercises uncertainty 0 vs 2) |
| `clipping` | leading/trailing soft and hard clips that make unclipped vs aligned starts/ends differ in both strands |
| `no_flow_order` | `@RG` without `FO` (all read groups) |
| `tm_tags` | reads with `tm:Z:A`, `tm:Z:Q`, `tm:Z:Z`, `tm:Z:AQ`, no `tm`; forward and reverse; some with clipping so `isSingleEndReadKnownFragment` is true via clip only |
| `qcfail` | QC-fail (0x200) read with the highest qualities in its set |
| `quals` | homopolymer runs where qualities differ inside a run; quals 14 and 15 at the threshold; both strands |
| `mixed` | secondary, supplementary, unmapped-placed, paired-with-mate-unmapped, pre-existing 0x400 on a read that is not a duplicate, pre-existing `DT:Z:LB`, `PG:Z:` tags with two distinct values plus reads without `PG`, unplaced unmapped reads at the end (some with a third `PG` value) |
| `libraries` | 3 `@RG`s: two sharing `LB:libA`, one with `LB:libB`, one `@RG` without `LB`; a read with `RG:Z:missing`; identical positions across libraries |
| `read_names` | Illumina-style names `A:1:FC:1:1101:200:300` (7 fields) and `M:1101:5:6:7`-style (5 fields), names whose last fields are not numeric, and names whose x/y overflow `short`; equal-score duplicate sets where tile/x/y order differs from file order |
| `existing_pg` | header already has `@PG ID:MarkDuplicates` and `ID:MarkDuplicates.1` |
| `paired_error` | one primary read pair with both mates mapped (GATK must fail) |
| `empty` | header with one `@RG`, no reads |

- [ ] **Step 1:** Write the fixtures and `argsets.tsv`.
- [ ] **Step 2:** Write `make-markdup-golden.sh`: for each fixture, `samtools sort -o <fixture>.sorted.bam` (as wgsextract does), then for each argset run `scripts/oracle/gatk MarkDuplicates -I … -O … -M … --TMP_DIR $(mktemp -d) <args>`; record exit code.
- [ ] **Step 3:** Run it. Expected: `paired_error.*.exit` = non-zero, all others 0. Check by eye that each `wgse` output has at least one 0x400 except `empty`, `no_flow_order` matches expectation, and `metrics.txt` has no `## HISTOGRAM` section (confirms the facts above; if one appears, stop and update the plan).
- [ ] **Step 4:** Record the metrics column order seen in the golden files at the top of `crates/rgatk-markdup/src/metrics.rs` as a comment (expected: the five `FlowBasedDuplicationMetrics` fields first, then `LIBRARY … ESTIMATED_LIBRARY_SIZE`; the golden file wins).
- [ ] **Step 5:** Commit: `test: GATK 4.6.2.0 golden outputs for MarkDuplicates flow mode`.

---

### Task 5: Read ends, comparator, read-name parser, record geometry

**Files:**
- Create: `crates/rgatk-markdup/src/{lib.rs,read_ends.rs,read_name.rs,geometry.rs,error.rs}`
- Test: unit tests in each file

**Interfaces:**
- Produces:
  - `#[derive(Clone, Copy, Debug, PartialEq, Eq)] pub struct ReadEnds { pub library_id: i16, pub orientation: i8, pub read1_reference_index: i32, pub read1_coordinate: i32, pub read2_reference_index: i32, pub read2_coordinate: i32, pub read_group: i16, pub tile: i16, pub x: i32, pub y: i32, pub score: i16, pub read1_index_in_file: i64, pub read2_index_in_file: i64 }`; `Default` = Java field defaults (library_id 0, orientation 0, score 0, every other field −1). `pub fn is_paired(&self) -> bool` (`read2_reference_index != -1`). Constants `F=0, R=1`.
  - `pub fn compare_md(a: &ReadEnds, b: &ReadEnds) -> Ordering` — port of `ReadEndsMDComparator` with `useBarcodes=false` (`MarkDuplicates.java:982`); each `int` step uses `wrapping_sub` and its sign.
  - `pub struct ReadNameParser` with `pub fn new() -> Self` and `pub fn add_location_information(&mut self, name: &[u8], ends: &mut ReadEnds) -> bool` — port of `ReadNameParser` default-regex path including the last-name cache; `pub fn get_last_three_fields(name: &[u8], tokens: &mut [i32; 3]) -> Result<i32, NumberFormatError>`; `pub fn rapid_parse_int(s: &[u8]) -> Result<i32, NumberFormatError>` (wrapping `*10 +`, ASCII digits only — htsjdk maps name bytes to chars 0–255, none of which beyond ASCII are `Character.isDigit`). x/y stored as `(v as i16) as i32`, tile as `v as i16`.
  - `geometry.rs`: `pub fn reference_length(cigar: &[(CigarOp, u32)]) -> i32` (M, D, N, =, X), `pub fn alignment_end(alignment_start: i32, cigar) -> i32` (`start + ref_len - 1`), `pub fn unclipped_start(alignment_start: i32, cigar) -> i32`, `pub fn unclipped_end(alignment_end: i32, cigar) -> i32` (S and H, htsjdk `SAMUtils.java:775/799`). Positions 1-based like htsjdk. `CigarOp` is the noodles op kind.
  - `error.rs`: `pub enum MarkDupError` (thiserror) — variants added by later tasks; this task adds `Io`, `Bam(String)`.

- [ ] **Step 1: Failing tests:** `default_read_ends_match_java`; `comparator_orders_by_library_then_ref_then_coord_then_orientation_then_read2_then_tile_xy_then_index` (one assertion per key); `comparator_uses_int_subtraction` (`read1_coordinate` `i32::MIN` vs `1` compares Greater, as Java's overflowed subtraction does); `seven_field_name_sets_tile_x_y` (`"A:1:FC:1:1101:200:300"` → tile 1101, x 200, y 300); `five_field_name` ; `three_field_name_is_not_location` (returns false, ends untouched); `non_numeric_field_is_not_location`; `x_overflowing_short_is_truncated` (`…:1:70000:5` → x = 4464); `repeat_name_uses_cache`; `unclipped_start_end_with_soft_and_hard_clips` (`2H3S10M4S1H` at 100 → start 95, end 114).
- [ ] **Step 2:** `cargo test -p rgatk-markdup` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test -p rgatk-markdup` → PASS.
- [ ] **Step 5:** Commit: `feat(markdup): read ends, comparator, read-name parser`.

---

### Task 6: Flow helper — end coordinates, scores, clipping tags

**Files:**
- Create: `crates/rgatk-markdup/src/{args.rs,flow.rs}`
- Test: unit tests in `flow.rs`

**Interfaces:**
- Consumes: `geometry.rs` (Task 5).
- Produces:
  - `args.rs`: `pub enum FlowDupStrategy { FlowQualitySum, FlowEndQuality }`; `pub struct FlowArgs { pub dup_strategy: FlowDupStrategy, pub use_end_in_unpaired_reads: bool, pub use_unpaired_clipped_end: bool, pub unpaired_end_uncertainty: i32, pub unpaired_start_uncertainty: i32, pub skip_first_n_flows: i32, pub q_is_known_end: bool, pub effective_quality_threshold: i32 }` with `Default` = Picard defaults (`FlowQualitySum`, false, false, 0, 0, 0, false, 15) and `pub fn validate(&self) -> Result<(), MarkDupError>` (`UNPAIRED_END_UNCERTAINTY` ≠ 0 without `USE_END_IN_UNPAIRED_READS` → error, same text as Picard).
  - `flow.rs`: `pub const END_INSIGNIFICANT_VALUE: i32 = 0;` `pub struct FlowRead<'a> { pub name: &'a [u8], pub reverse: bool, pub qc_fail: bool, pub unmapped: bool, pub paired: bool, pub bases: &'a [u8], pub quals: &'a [u8], pub alignment_start: i32, pub alignment_end: i32, pub unclipped_start: i32, pub unclipped_end: i32, pub tm: Option<&'a [u8]>, pub flow_order: Option<&'a [u8]> }`
  - `pub fn read_end_coordinate(r: &FlowRead, start_end: bool, certain: bool, a: &FlowArgs) -> Result<i32, MarkDupError>` — port of `getReadEndCoordinate` (`MarkDuplicatesForFlowHelper.java:371`), incl. the skip-N-flows loop.
  - `pub fn flow_duplicate_score(r: &FlowRead, end: i32, a: &FlowArgs) -> Result<i16, MarkDupError>` — port of `computeFlowDuplicateScore` (`:346`) with `getFlowSumOfBaseQualities` (`:268`) and `getFlowSumOfBaseQualitiesNearEnds` (`:307`); Java `short +=` narrowing preserved.
  - `pub fn is_adapter_clipped(tm) -> bool` (`A`), `is_adapter_clipped_with_q` (`A`,`Q`), `is_quality_clipped` (`Q`,`Z`), `pub fn is_single_end_read_known_fragment(r: &FlowRead) -> bool` (`ReadEndsForMarkDuplicates.isSingleEndReadKnownFragment`).
  - Flow order for a record: its read group's `FO`, else the first `@RG` in the header with `FO`, else `None` (the caller resolves it; `FlowOrder` class `:465`).
  - New error variants: `MissingQualities { read: String }`, `FlowOrderLoop { read: String }`, `InvalidFlowArgs(String)`.
- Divergences from Java (documented in code): where Java would throw `ArrayIndexOutOfBoundsException` (missing qualities; end-quality scan past the read) return `MissingQualities`/`Bam` error; where the skip-N-flows loop would spin forever (base not in flow order, e.g. `N`), return `FlowOrderLoop`. GATK fails or hangs in these cases; rgatk fails cleanly.

- [ ] **Step 1: Failing tests** (values worked out from the Java, one test each):
  - `forward_read_wgse_args_uses_alignment_start_and_end` (flow order present, `use_unpaired_clipped_end` → read1 = alignment start, read2 = alignment end).
  - `reverse_read_wgse_args_uses_alignment_end_then_start`.
  - `no_flow_order_falls_back_to_unclipped`.
  - `known_end_via_tm_a_or_q` and `quality_clipped_end_is_insignificant` (`tm:Z:Z`, `certain=false` → 0) with default args.
  - `q_is_known_end_switches_to_a_only`.
  - `skip_first_two_flows` (`use_unpaired_clipped_end = false`, `skip_first_n_flows = 2`, bases `TTGCCA`, flow order `TGCA`, forward, `start_end = certain = true` → `unclipped_start + 3`).
  - `quality_sum_uses_homopolymer_start_quality` (bases `AAAC`, quals `30,10,10,20` → 30+30+30+20 = 110) and `reverse_strand_sums_from_end` (same bases reversed direction → 20+10+10+10, only those ≥ 15 count → 20).
  - `threshold_boundary` (qual 14 excluded, 15 included).
  - `qc_fail_adds_min_short_half` (sum 100 → 100 − 16384 = −16284).
  - `insignificant_end_scores_minus_one`.
  - `score_capped_at_short_max_half` (sum 40,000 → 16383).
  - `missing_qualities_is_error` (bases present, quals empty → `MissingQualities`).
  - `known_fragment_rules` (unmapped → false, paired → false, `tm` A → true, forward with trailing clip → true, reverse with leading clip → true).
  - `end_uncertainty_without_use_end_is_rejected`.
- [ ] **Step 2:** `cargo test -p rgatk-markdup flow` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test -p rgatk-markdup flow` → PASS.
- [ ] **Step 5:** Commit: `feat(markdup): flow-mode coordinates and duplicate scores`.

---

### Task 7: External sorter (bounded memory, spills to TMP_DIR)

**Files:**
- Create: `crates/rgatk-markdup/src/sorting.rs`
- Test: unit tests in `sorting.rs`

**Interfaces:**
- Produces:
  - `pub trait SpillCodec: Sized { fn encode(&self, w: &mut impl std::io::Write) -> std::io::Result<()>; fn decode(r: &mut impl std::io::Read) -> std::io::Result<Option<Self>>; }` implemented for `ReadEnds` (fixed-width little-endian) and `i64`.
  - `pub struct ExternalSorter<T: SpillCodec, C: Fn(&T, &T) -> Ordering>`; `pub fn new(max_in_ram: usize, tmp_dirs: &[PathBuf], cmp: C) -> Self`; `pub fn add(&mut self, item: T) -> Result<(), MarkDupError>`; `pub fn finish(self) -> Result<SortedIter<T, C>, MarkDupError>`; `SortedIter: Iterator<Item = Result<T, MarkDupError>>`. Spill files are created under the first writable `tmp_dirs` entry (system temp if empty) and deleted when the iterator (or the sorter) is dropped, including on error.

- [ ] **Step 1: Failing tests:** `sorts_in_memory`; `sorts_with_spills_equals_in_memory` (100,000 random `ReadEnds`, `max_in_ram = 1,000`, output equals `Vec::sort_by(compare_md)`); `i64_indexes_sorted`; `spill_files_removed_on_drop` (tmp dir empty after drop mid-iteration and after an injected encode error); `unwritable_tmp_dir_errors`.
- [ ] **Step 2:** `cargo test -p rgatk-markdup sorting` → FAIL.
- [ ] **Step 3:** Implement (sorted runs + k-way merge with a binary heap; builder's choice of run size and buffering).
- [ ] **Step 4:** `cargo test -p rgatk-markdup sorting` → PASS.
- [ ] **Step 5:** Commit: `feat(markdup): external sorter`.

---

### Task 8: Libraries, metrics, `@PG` chaining

**Files:**
- Create: `crates/rgatk-markdup/src/{library.rs,metrics.rs,pg.rs}`
- Test: unit tests in each file

**Interfaces:**
- Consumes: `rgatk-java` (Task 2), `FlowRead`/`is_single_end_read_known_fragment` (Task 6).
- Produces:
  - `library.rs`: `pub struct LibraryIdGenerator`; `pub fn new(read_groups: &[(String /*ID*/, Option<String> /*LB*/)]) -> Self` (pre-creates metrics for every RG library; missing `LB` → `"Unknown Library"`); `pub fn library_name(&self, rg: Option<&[u8]>) -> String` (`getLibraryName`: unknown or missing RG, or RG without LB → `Unknown Library`); `pub fn library_id(&mut self, rg: Option<&[u8]>) -> i16` (1, 2, … in first-seen order); `pub fn metrics_for(&mut self, library: &str) -> &mut FlowDuplicationMetrics` (creates if absent); `pub fn into_metrics(self) -> Vec<FlowDuplicationMetrics>` in `java_utf16_cmp` order.
  - `metrics.rs`: `pub struct FlowDuplicationMetrics { pub library: String, pub unpaired_reads_examined: i64, pub read_pairs_examined: i64, pub secondary_or_supplementary_rds: i64, pub unmapped_reads: i64, pub unpaired_read_duplicates: i64, pub read_pair_duplicates: i64, pub read_pair_optical_duplicates: i64, pub unpaired_with_tlen: i64, pub unpaired_dups_without_tlen: i64, pub unpaired_dups_with_tlen: i64 }`; `pub fn add_read(&mut self, unmapped: bool, secondary_or_supplementary: bool, paired: bool, mate_unmapped: bool, known_fragment: bool)` and `pub fn add_duplicate(&mut self, …same…)` (ports of `DuplicationMetrics`/`FlowBasedDuplicationMetrics` `addReadToLibraryMetrics`/`addDuplicateReadToMetrics`); `pub fn write_metrics_file(path: &Path, command_line: &str, started_on: &str, metrics: Vec<FlowDuplicationMetrics>) -> Result<(), MarkDupError>` — applies `finalizeAndWriteMetrics` (pairs/2, `PERCENT_DUPLICATION`, `UNPAIRED_DUP_RATE_*` via `MathUtil.divide` — 0.0 when |denominator| ≤ 1e-6), `ESTIMATED_LIBRARY_SIZE` empty; writes the same layout as htsjdk `MetricsFile.write` with column order from Task 4; no histogram section. If `read_pairs_examined > 0` (unreachable per the facts above) return an error rather than writing a wrong file.
  - `pg.rs`: `pub struct NewPg { pub id: String, pub previous: Option<String> }`; `pub fn chain_pg_ids(existing_header_pg_ids: &[String], pg_ids_seen_insertion_order: &[Option<String>], program_record_id: &str) -> Vec<NewPg>` — port of `getChainedPgIds` + `PgIdGenerator` (`AbstractMarkDuplicatesCommandLineProgram.java:132`, htsjdk `SAMFileHeader.PgIdGenerator`): iterate seen IDs in `hash_set_iteration_order`, first free ID is `MarkDuplicates`, then `MarkDuplicates.<base36(counter)>` with the counter starting at the number of existing `@PG` records (+1 after each use, as Java does).

- [ ] **Step 1: Failing tests:** `rg_without_lb_is_unknown_library`; `missing_rg_is_unknown_library`; `library_ids_in_first_seen_order`; `metrics_sorted_by_java_string_order`; `known_fragment_counts` (add_read/add_duplicate on each flag combination); `percent_duplication_formatting` (3 dups of 7 unpaired → `0.428571`); `rate_with_zero_denominator_is_zero` (prints `0`); `metrics_file_matches_golden_layout` (feed counts read from `tests/golden/markdup/basic.wgse.metrics.txt`'s row, write, `diff_metrics` empty); `pg_single_null_seen` (no existing `MarkDuplicates` → one `NewPg{id:"MarkDuplicates", previous: None}`); `pg_collides_with_existing` (existing `["bwa","MarkDuplicates"]`, seen `[None]` → id `MarkDuplicates.2`); `pg_multiple_seen_follow_hashset_order`.
- [ ] **Step 2:** `cargo test -p rgatk-markdup` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test -p rgatk-markdup` → PASS.
- [ ] **Step 5:** Commit: `feat(markdup): library ids, flow duplication metrics, PG chaining`.

---

### Task 9: Duplicate detection (pass 1 + duplicate sets)

**Files:**
- Create: `crates/rgatk-markdup/src/{record.rs,pass1.rs,dupsets.rs}`
- Test: unit tests in `dupsets.rs`; `crates/rgatk-markdup/tests/pass1.rs`

**Interfaces:**
- Consumes: Tasks 5–8.
- Produces:
  - `record.rs`: helpers turning a noodles `bam::Record` + header into a `FlowRead` (resolving flow order and `tm`), plus `pg_tag(&Record) -> Option<String>` and `rg_tag(&Record) -> Option<&[u8]>`.
  - `pass1.rs`: `pub struct Pass1 { pub fragments: SortedIter<ReadEnds, …>, pub pg_ids_seen: Vec<Option<String>> /* unique, insertion order */, pub libraries: LibraryIdGenerator, pub records_seen: u64 }`; `pub fn build_read_ends(input: &Path, flow: &FlowArgs, max_in_ram: usize, tmp_dirs: &[PathBuf]) -> Result<Pass1, MarkDupError>` — port of `buildSortedReadEndLists` + flow `buildReadEnds` (`MarkDuplicates.java:475`, `:653`; `MarkDuplicatesForFlowHelper.java:168`): stop at the first unmapped record with no reference; skip unmapped-placed and secondary/supplementary; error `PairedReadInFlowMode{read}` for paired with mate mapped (message as Picard); read ends get library id, read-name location (and `read_group` = index of its RG in the header when the location parse succeeds), flow coordinates and flow score. Pass 1 also scans the remainder of the file without building ends and errors `NotCoordinateSorted` if any mapped record follows the unmapped tail.
  - `dupsets.rs`: `pub fn generate_duplicate_indexes(sorted: impl Iterator<Item = Result<ReadEnds, MarkDupError>>, flow: &FlowArgs, out: &mut ExternalSorter<i64, …>) -> Result<u64 /* duplicates */, MarkDupError>` — exact port of `MarkDuplicatesForFlowHelper.generateDuplicateIndexes` (`:84`), including: chunk min/max tracking of `read1_coordinate` and (significant) `read2_coordinate`; replacing `firstOfNextChunk` when it had an insignificant end and the new member's end is significant; `markDuplicateFragments` only when `chunk.len() > 1 && containsFrags`, but always for the final chunk; keeper = first with strictly greatest score.

- [ ] **Step 1: Failing tests:**
  - `dupsets.rs`: `keeps_first_of_highest_score`; `equal_scores_keep_first_in_sort_order`; `different_library_not_duplicates`; `end_uncertainty_window` (ends 100, 101, 103 with uncertainty 2 → one set of 3: window grows with max); `insignificant_end_joins_any`; `first_of_chunk_replaced_by_significant_end` (chunk starts with end 0, then 100, then 103 with uncertainty 2 → 103 is not joined; then same with first having end 100 → identical result, pinning the replacement quirk); `deep_pileup_keeps_one` (300,000 identical ends through an `ExternalSorter` with `max_in_ram = 10,000` → 299,999 duplicates).
  - `tests/pass1.rs` (inputs: golden `*.sorted.bam`): `paired_read_is_rejected` (`paired_error`); `stops_at_unmapped_tail` (`mixed`: `records_seen` equals index of first unplaced record); `pg_ids_seen_in_first_seen_order` (`mixed`); `rejects_mapped_record_after_unmapped_tail` (builds a BAM in a tempdir whose header says coordinate but has a mapped read after an unplaced one).
- [ ] **Step 2:** `cargo test -p rgatk-markdup` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test -p rgatk-markdup` → PASS.
- [ ] **Step 5:** Commit: `feat(markdup): pass 1 and flow duplicate sets`.

---

### Task 10: Pass 2, `run`, and the `rgatk MarkDuplicates` CLI

**Files:**
- Create: `crates/rgatk-markdup/src/pass2.rs`; extend `lib.rs`
- Create: `crates/rgatk/src/{main.rs,markdup_cmd.rs}`
- Test: `crates/rgatk/tests/golden.rs`, `crates/rgatk/tests/cli.rs`

**Interfaces:**
- Consumes: Tasks 3–9.
- Produces:
  - `pub struct MarkDupArgs { pub input: PathBuf, pub output: PathBuf, pub metrics: PathBuf, pub tmp_dirs: Vec<PathBuf>, pub flow: FlowArgs, pub max_read_ends_in_ram: usize, pub command_line: String }`
  - `pub fn run(args: &MarkDupArgs) -> Result<RunSummary, MarkDupError>`; `pub struct RunSummary { pub records_written: u64, pub duplicates: u64 }`.
  - `pass2.rs`: port of the `doWork` write loop (`MarkDuplicates.java:256`) for coordinate order: per record in order — metrics `add_read` for its library; set/clear 0x400 from the sorted duplicate indexes (and `add_duplicate`); remove `DT`; set `PG` from the chain (replace in place, append if absent, remove if no mapping); write. Output header = input header + one `@PG` per `NewPg` appended (ID, `PN:MarkDuplicates`, `VN:rgatk <version>`, `CL:<command line>`, `PP` when `previous` is Some). Output written to `<output>.tmp` then renamed; on any error the temp output is removed.
  - CLI (clap): subcommand `MarkDuplicates` with `-I/--INPUT`, `-O/--OUTPUT`, `-M/--METRICS_FILE`, `--TMP_DIR` (repeatable), `--VALIDATION_STRINGENCY`, `--FLOW_MODE`, `--FLOW_DUP_STRATEGY`, `--FLOW_USE_END_IN_UNPAIRED_READS`, `--FLOW_USE_UNPAIRED_CLIPPED_END`, `--FLOW_UNPAIRED_END_UNCERTAINTY`, `--FLOW_UNPAIRED_START_UNCERTAINTY`, `--FLOW_SKIP_FIRST_N_FLOWS`, `--FLOW_Q_IS_KNOWN_END`, `--FLOW_EFFECTIVE_QUALITY_THRESHOLD`; booleans take `true`/`false`. Hidden `--RGATK_READ_ENDS_IN_RAM` (default 16,000,000). Any option listed as out of scope in Global Constraints → exit 2 with `rgatk MarkDuplicates supports only …`. Errors → exit 1 with the message.

- [ ] **Step 1: Failing tests:**
  - `golden_matches_gatk`: for every `tests/golden/markdup/<fixture>.<argset>.exit`, run the CLI on `<fixture>.sorted.bam` with that argset (temp output dir). If `.exit` is non-zero, assert rgatk exits non-zero; else assert `diff_bams` and `diff_metrics` are empty. Each failure prints fixture, argset and the first diffs.
  - `golden_with_spills`: same as above for `wgse` with `--RGATK_READ_ENDS_IN_RAM 3`.
  - `cli.rs`: `accepts_wgsextract_argument_list` (the exact list from Global Constraints); `rejects_flow_mode_false`; `rejects_non_silent_stringency`; `rejects_two_inputs`; `rejects_non_coordinate_header` (queryname-sorted input → exit 1, no output file); `unwritable_tmp_dir_fails` (exit 1, no output file, no `.tmp` left).
- [ ] **Step 2:** `cargo test -p rgatk` → FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** `cargo test --workspace` → PASS (all golden cases, zero diffs).
- [ ] **Step 5:** Commit: `feat: rgatk MarkDuplicates (flow mode)`.

---

### Task 11: Real-data accuracy gate and benchmark

**Files:**
- Create: `scripts/gate/markdup-real.sh`
- Create: `docs/superpowers/results/2026-12-phase1-markdup.md`

**Interfaces:**
- Consumes: `rgatk` binary (Task 10), `bamdiff`/`metricsdiff` (Task 3), `scripts/oracle/gatk` (Task 1).

- [ ] **Step 1: Get real Ultima data.** Find a public, aligned Ultima Genomics HG002 BAM/CRAM with flow-order `FO` in `@RG` and `tp`/`t0`/`tm` tags (e.g. GIAB's Ultima data for HG002 on the NCBI GIAB FTP, or Ultima's public data release). Extract chr20 (or ≥ 5 million primary reads) with `samtools view -h -T <ref if CRAM> <url> chr20 | samtools sort -o data/ug_chr20.sorted.bam`. If no public source with flow tags can be found, stop and ask the user for a file.
- [ ] **Step 2:** Write `markdup-real.sh INPUT`: runs GATK and rgatk with the wgsextract argument list (and once more with `--RGATK_READ_ENDS_IN_RAM 1000000` to force spilling), timing each with `/usr/bin/time -l`, then `bamdiff` and `metricsdiff`.
- [ ] **Step 3:** Run it. Expected: `bamdiff` and `metricsdiff` exit 0 for both rgatk runs. Any diff: debug with superpowers:systematic-debugging, add a minimal reproduction to Task 4's fixtures and regenerate golden, fix, rerun.
- [ ] **Step 4: Platform build check.** `rustup target add x86_64-unknown-linux-gnu aarch64-unknown-linux-gnu x86_64-pc-windows-msvc aarch64-pc-windows-msvc x86_64-apple-darwin`, then `cargo check --release -p rgatk --target <each>`; expected: all succeed (proves no native dependency; running on those platforms is deferred to the CI set up in phase 3, per the spec).
- [ ] **Step 5:** Write the results doc: data source and read counts, zero-diff result, wall time and peak RSS for GATK vs rgatk. Gate: rgatk wall time ≤ GATK's (if slower, profile and optimise I/O — multithreaded BGZF read/write — without changing results, rerun the gate).
- [ ] **Step 6:** Commit: `docs: phase 1 accuracy gate results`.
