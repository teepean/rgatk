# GenotypeGVCFs (plan 7) — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk GenotypeGVCFs -R ref -V raw.g.vcf.gz -O out.vcf.gz --tmp-dir d`, and `gatk GenotypeGVCFs` through the symlink, writes GATK 4.6.2.0's records and header on single-sample HaplotypeCaller gVCFs. The only line that may differ is its own `##GATKCommandLine`. The output is identical at every thread count, and it is gated on the plan-6 real-data gVCFs, the whole genome included.

**Starts after:** the HaplotypeCaller reader quick fixes (`docs/superpowers/specs/2026-12-11-hc-reader-quick-fixes-design.md`) have merged to main. Plan 7 consumes their `.fai`/`.dict` rule and dictionary validator. It does not build them.

**Architecture:**
- A `ggvcf` module in `rgatk-hc` reuses the calling, annotation, deletion-queue and writer code.
- **Reader thread.** It decompresses the gVCF (noodles' multithreaded BGZF reader), splits it into lines and checks each record's contig. It skips block records, whose ALT is exactly `<NON_REF>`: they always drop at gate 1, recon §4 step 2. It hands out chunks of variant lines.
- **Workers.** They decode lines by htsjdk's rules, then merge, apply gate 1, genotype, annotate (all but the QD draw) and clean up. A record whose merged alleles hold `*` is deferred.
- **Ordered stage** (the calling thread). It replays the upstream-deletion queue in file order, finishes deferred `*` records against the live queue, draws the QD fix-ups from the run's one `JavaRandom(47382911)` and writes through `VcfWriter` and its BGZF pipeline.
- `par::run_ordered` is made generic over its job type, so GenotypeGVCFs reuses its ordering, window and error rules unchanged.

**Tech Stack:**
- Rust, with rgatk-hc's `calling.rs`, `annotate/`, `output_stage.rs`, `vcf_out.rs`, `par.rs` and `bgzf_pipeline.rs`, and `rgatk-java` (`random`, `jformat`, `jmath`).
- The GATK 4.6.2.0 jar through `scripts/oracle/gatk` as the oracle.
- htslib `bgzip`/`tabix` (Homebrew) to build the committed gVCF inputs.

**Spec:** `docs/superpowers/specs/2026-12-11-genotypegvcfs-design.md` (main 4b453f1; §2 as revised for the `.dict` ruling). GATK's behaviour, with file:line citations, is in `docs/superpowers/research/2026-12-11-genotypegvcfs/genotypegvcfs.md` ("recon §n"). The recon's `R/…` citations predate plan 6. The current names are the ones used below. Every implementer reads the recon sections named in their task before coding.

**Prerequisite interface, from the quick fixes (names as merged; adapt if they differ, the behaviour is binding):**
- `rgatk_common::reference::open(path)` refuses a missing `.fai` or `.dict` with GATK's `MissingReferenceFaiFile` / `MissingReferenceDictFile` messages. `Reference::dictionary() -> Vec<(String, u64)>` comes from the `.dict`. Nothing is hashed.
- `rgatk_common::dictionary::validate_dictionaries(name1: &str, dict1: &[(String, u64)], name2: &str, dict2: &[(String, u64)], require_superset: bool, check_contig_ordering: bool) -> Result<(), RefError>` ports `SequenceDictionaryUtils.validateDictionaries` with GATK's messages. A length of 0 means unknown.

## Global Constraints

- **Truth** is GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, `-Duser.language=en -Duser.country=US`). The heap is `GATK_XMX` (16g; 12g while another JVM runs). One oracle JVM runs at a time, and oracle jobs under `data/ggvcf/` are never killed.
- **Port header.** Every Rust file that ports GATK or htsjdk code starts with `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.` It lists every Java file it follows, and htsjdk ports name htsjdk 4.2.0 (MIT). The licence is GPL-3.0-or-later.
- **Never read OpenJDK or jgrapht source** (`reference/openjdk17` stays closed). Java behaviour comes only from `rgatk-java`, the Java SE API docs, black-box oracle runs, or a clean-room spec.
- **Numbers.** Numeric code goes only through `rgatk_java::jmath`/`jformat`. Java's `%.Nf`, `formatVCFDouble` and `parseDouble` are never reimplemented ad hoc (design anti-goal).
- **HaplotypeCaller output is unchanged.** Every existing test passes unchanged in every task: `vcf_golden`, `gvcf_golden`, `threads`, `stages`, `output_files`, `help`, `calling`, `genotyping`, `annotate`, and `crates/rgatk` `hc_cli` with its spellings.
- **Thread invariance.** GenotypeGVCFs records are byte-identical at every `--RGATK_THREADS`, and so are rgatk's own `.vcf.gz`/`.tbi` bytes. GATK's BGZF/`.tbi` bytes are never compared.
- **Random generator.** One `JavaRandom::new(GATK_RANDOM_SEED)` per run. Only `QualByDepth.fixTooHighQD` draws from it: once per written record with QD ≥ 35 or NaN, in file order, in the ordered stage.
- **Errors.** GATK's failures become `HcError` values whose text contains GATK's message, never panics. A failed, cancelled or panicking run leaves no `-O` file and no `.tbi`. Exit status follows `rgatk HaplotypeCaller`: usage 2, runtime 1, interrupted 130.
- **Options.** Implemented: `-R`, `-V`, `-O`, `-OVI`, `--add-output-vcf-command-line`, and Barclay's `--arguments_file`/`--help`/`--version`. NoEffect: the general GATK options HaplotypeCaller already marks NoEffect in `hc_options.rs`, wherever GenotypeGVCFs' `--help` also lists them (`--QUIET`, `--read-validation-stringency`, `--seconds-between-progress-updates`, `--showHidden`, `--tmp-dir`, `--use-jdk-deflater`, `--use-jdk-inflater`, `--verbosity`), with the same value checks. Rgatk: `--RGATK_THREADS`. Every other option is RejectedUnlessDefault (design Goal 1: "following hc_options.rs"; controller ruling 2026-12-11).
- **Tests on three OSes.** CI runs macOS, ubuntu and windows, and every test passes on all three. Doubles in tests are compared with the NaN folding of `common::java_bits` (`crates/rgatk-hc/tests/common/mod.rs`). `.gitattributes` is `* -text`, so goldens are byte-exact everywhere.
- **Private data.**
  - Nothing from `~/Downloads` or `data/` is committed.
  - Committed docs and tests hold aggregate numbers only: no coordinates, alleles or records from the user's data. The CRAM's file name may appear.
- **Shell safety.**
  - No `rm` of any kind on a path built from a variable unless guarded as `"${S:?}"/…`. Prefer `mktemp -d` and overwriting with `>`.
  - Never retry a blocked command as written.
  - No wait loops with `pgrep -f` or `sleep`. Long runs go in the background with a completion notification.
  - Never edit a script under `scripts/gate/` while a background job runs it.
  - Do not commit `resuumi.sh` or the file named `claude --dangerously-skip-permissions --resume …`.
- **Every task ends with:**
  - `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings` and `cargo fmt --check`;
  - a commit whose message ends with:
    ```
    Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
    Claude-Session: https://claude.ai/code/session_01Pv2N6GR8vWjrCyHy5qTc72
    ```
- **Machine.** 10 cores, 32 GB.

## Review Focus

1. **`*` records across chunks and threads.** Cases: a deletion in chunk i covering a `*` in chunk i+1; a deletion dropped at gate 2 that is still queued; the queue changing contig between the deletion and the `*`. The output must equal the golden at threads 1, 2, 3 and 8 with one-record chunks (Task 6).
2. **QD draw order.** Only written records with QD ≥ 35 or NaN draw, in file order. The second draw comes from Java's cached Gaussian. A deferred `*` record's draw falls between its neighbours' draws (Tasks 5, 6).
3. **Failed runs.** Cases: a worker error at record k while later chunks are in flight; a reader error (a contig absent from the reference) after it; a panic; Ctrl-C. In every case the first error in file order wins, and there is no `-O` file, no `.tbi` and no temporary file (Tasks 5, 6, 7).
4. **Header text.**
   - The input's HaplotypeCaller `##GATKCommandLine` and `##source` lines are kept verbatim.
   - `##GVCFBlock*` lines are removed.
   - A duplicated ID with different text is written twice.
   - With `--add-output-vcf-command-line false`, only the GenotypeGVCFs pair is absent (Task 2).
5. **Inputs outside the tested shapes fail loudly instead of differing silently.** These are: a multi-sample or sites-only gVCF, a FORMAT key HaplotypeCaller never writes, `gendb://`, a `.g.vcf.gz` without `.tbi`, and a record on a contig the reference lacks (Tasks 2, 7).

## Recon §13: where each answer is recorded and who depends on it

Task 1 runs every question through the oracle. `goldens_answer_recon_questions` (in `crates/rgatk-hc/tests/ggvcf_golden.rs`) asserts each answer on GATK's own goldens, with the question named in the assertion message. Later tasks compare rgatk with the same goldens.

| Q | Oracle case (Task 1) | Tests that depend on the answer |
|---|---|---|
| 1 QD draw order | `qd_draws` | T4 `records_match_goldens`; T5; T6 |
| 2 phasing after PREFER_PLS | `phasing` | T3 `prefer_pls_assignment`, `regenotype_matches_goldens`; T4 `cleanup` |
| 3 rank-sum formatting | `ranksum_format` | T3 `merger_follows_recon_5`; T4 |
| 4 allele dropping | `allele_drop` | T3; T4 `strand_bias_from_sb` (SB not re-subset) |
| 5 GQ recomputed | `gq_recompute` | T3 `subset_alleles_carries_phasing_and_sb` |
| 6 QUAL boundary | `qual_boundary` | T3 `regenotype_matches_goldens` |
| 7 `*` across records (a–d) | `spandel` | T3 `spanning_deletion_queue`; T5; T6 |
| 8 re-call to 0/0 with QUAL ≥ 30 | `qd_draws` (record 4) | T3 (gate 2); T4 (no draw) |
| 9 merger GT rules | `merger_gq0` | T3 `merger_gt_rules` |
| 10 reverse trim | `reverse_trim` | T3 |
| 11 SB thresholds | `sb_thresholds` | T4 `strand_bias_from_sb` |
| 12 haploid | `haploid` | T3, T4 |
| 13 `RAW_MQandDP=0,0` / `x,0` | `mq_zero_depth` | T4 `raw_mq_finalized` |
| 14 missing INFO DP; all-zero AD | `info_dp` | T3 `merger_follows_recon_5` (DP); T4 `qd_without_likelihoods` |
| 15 header | every golden, plus `header_bare` and `header_no_cmdline` | T2 `output_header_matches_goldens` |
| 16 errors, partial output | the `err_*` cases and `plain_unindexed` | T2 startup tests; T5 `fail:` rows |
| 17 more than 6 real alts | every `hc.*` input (asserted in T1) | T3 relies on the reduction being dead |
| 18 `--only-output-calls-starting-in-intervals` without `-L` | T7 spelling row `only_output_calls_starting` (verdict in `ggvcf-spellings.exit.tsv`) | T7 `spellings_match_gatk` |
| 19 MLEAC parse warning | `allele_drop` (it has a list MLEAC) | T3 (stale keys removed, no error) |
| 20 default Locale | answered by the oracle's set-up (en_US), as for HaplotypeCaller; no case | — |

The recon's §4 step 2 and §13 Q14 predict that a variant record without INFO `DP` drops at gate 1. Its §5.2, and `calculateVCDepth`/`mergeAttributes` (`ReferenceConfidenceVariantContextMerger.java:353-383`), say otherwise: the merger fills `DP` from FORMAT `DP`, so the record passes. The oracle decides. Tests follow the `info_dp` golden.

---

### Task 1: Oracle goldens and the real-data gate script

**Files:**
- Create:
  - `tests/fixtures/ggvcf/cases.tsv` and `tests/fixtures/ggvcf/<fixture>.g.vcf` (hand-made);
  - `scripts/oracle/make-ggvcf-cases.sh`;
  - `tests/golden/ggvcf/inputs/<fixture>.g.vcf.gz` and `.tbi`;
  - `tests/golden/ggvcf/<case>.{exit,vcf,error}`;
  - `crates/rgatk-hc/tests/common/ggvcfcases.rs`;
  - `crates/rgatk-hc/tests/ggvcf_golden.rs`;
  - `scripts/gate/ggvcf.sh`.

**Interfaces:**
- Produces:
  - **`cases.tsv`.** Columns are `case  input  ref  expect  args`.
    - `input` is one of:
      - `bgzf:<fixture>`: the script bgzips `tests/fixtures/ggvcf/<fixture>.g.vcf` and runs `tabix -p vcf` into `inputs/`, only when the files are missing;
      - `bgzf-noindex:<fixture>`: `inputs/<fixture>.noindex.g.vcf.gz`, with no `.tbi`;
      - `plain:<repo path>`: read as is, unindexed.
    - `ref` is relative to `tests/fixtures/`, or `nodict:<ref>` / `nofai:<ref>`: a copy in a `mktemp -d` directory missing that one file.
    - `expect` is `ok` or `fail:<text from GATK's message>`.
    - `args` is `-` or extra GATK arguments; only `--add-output-vcf-command-line false` is used.
  - **The plan-6 cases** are derived, not listed: every `ok` row of `tests/fixtures/hc/gvcf_cases.tsv`, as `hc.<case>`, with input `plain:tests/golden/hc/gvcf/<case>.g.vcf`, ref `hc/<that row's ref>` and expect `ok`.
  - **The oracle run, per case,** from the repository root:
    ```
    tmp=$(mktemp -d)
    scripts/oracle/gatk GenotypeGVCFs -R <ref> -V <input> -O "$tmp/out.vcf" --tmp-dir "$tmp/tmp" <args>
    ```
    It writes:
    - `<case>.exit`;
    - `<case>.vcf`, GATK's output minus its one `##GATKCommandLine=<ID=GenotypeGVCFs,` line, whenever GATK left an output file. That includes failures, which records Q16's partial-output answer;
    - `<case>.error`, the message block, extracted as `make-hc-gvcf-cases.sh` does.

    The script checks that an `ok` output has exactly one GenotypeGVCFs command line. Logs go to `data/ggvcf/golden-logs/`. Clean-up is `rm -rf "${tmp:?}"`.
  - **`ggvcfcases.rs`:**
    - `GgvcfCase { name: String, input: PathBuf, reference: String, expect: String, args: Vec<String> }`;
    - `ggvcf_cases() -> Vec<GgvcfCase>` (both sections);
    - `ggvcf_golden(name: &str, ext: &str) -> Vec<u8>`;
    - `reference_for(case: &GgvcfCase, dir: &Path) -> PathBuf`, which builds the `nodict:`/`nofai:` copies;
    - `records(vcf: &[u8]) -> Vec<&str>`.
  - **`scripts/gate/ggvcf.sh [CASE]...`** runs every case by default. Its table:

    | Case | `-V` | `-R` | Threads |
    |---|---|---|---|
    | `myh.mt`, `myh.xnonpar`, `myh.chr20` | `data/hc/gvcf/<case>/gatk.g.vcf.gz` | `data/hc/ref37/hs37d5.fa` | 1, 10 |
    | `ug10mb`, `ug10mb.default` | the same | `data/hc/regions/ref38/ref.fasta` | 1, 10 |
    | `myh.wg` | the same | hs37d5 | `${WG_THREADS:-10}` |

    - **GATK side.** `scripts/lib/time-l scripts/oracle/gatk GenotypeGVCFs -R … -V … -O data/ggvcf/<case>/gatk.vcf.gz --tmp-dir data/ggvcf/<case>/tmp`, with `gatk.log` ending `exit=<rc>` and `gatk.cmd`. It is reused, `SKIP_GATK` and `GATK_ONLY` work, and `GATK_XMX` behaves as in `hc-gvcf.sh`.
    - **rgatk side.** `target/release/rgatk GenotypeGVCFs` with the same arguments, `--RGATK_THREADS <t>` and `RGATK_HC_STATS=1`, writing `rgatk.t<t>.{vcf.gz,log,records,header,cmd}`.
    - **Comparison.** The header without `^##GATKCommandLine=<ID=GenotypeGVCFs,` (the input's HaplotypeCaller line is compared), the records with `cmp`, and every thread count against the first passing one.
    - **Output.** It prints aggregate counts only: records, multi-allelic records, records with `*`, the first differing record's index and columns, and timings with peak footprint. Then `GATE PASS`/`GATE FAIL` per run, `NOT READY` when a GATK run has not finished, and `ALL GATES PASS` at the end.
    - Every file is overwritten with `>`. The scripts contain no `rm`.

- [ ] **Step 1: Hand-made fixtures.**
  - Headers are `tests/golden/hc/gvcf/header.p{1,2}.wgse.txt`, plus one literal `##GATKCommandLine=<ID=HaplotypeCaller,…>` line after the last `##FORMAT` line (repository-relative paths only).
  - The reference is `hc/ref_asm.fa` (chrA 4000, chrB 1500, str1, edge1, edge2, nref).
  - Block records (`<NON_REF>` with `END`) separate the variant records, as HaplotypeCaller writes them.

  | Fixture (case) | Content |
  |---|---|
  | `qd_draws` | p2. Hom-var `A G,<NON_REF>` with PL `2000,150,0,2000,150,2000`, AD `0,40,0`, DP 40, SB `0,0,20,20` at chrA:100, 300 and 500. A het with QD < 35 at 200. Q8's `PL=0,20,3000` record at 400. |
  | `phasing` | Q2: `0\|1` and `1\|0` hets 10 bp apart, with PID and PS; a phased hom-var with `PGT=0\|1`. |
  | `ranksum_format` | Q3: the six rank-sum spellings of recon §11. |
  | `allele_drop` | Q4 and Q19: `A C,G,<NON_REF>` with G implausible and `MLEAC=1,0`. |
  | `gq_recompute` | Q5: `PL=40,0,300,10,310,320` with GQ 10. |
  | `qual_boundary` | Q6: `PL=n,0,400` for n = 30 … 35. |
  | `spandel` | Q7 a–d at chrA:100, 1100, 2100 and 3100. A multi-allelic `A G,*` that keeps `*`. A `*` on chrB whose only deletion was on chrA. |
  | `merger_gq0` | Q9 a–c. |
  | `reverse_trim` | Q10. |
  | `sb_thresholds` | Q11. |
  | `haploid` | p1, Q12, including the triallelic haploid record. |
  | `mq_zero_depth` | Q13. |
  | `info_dp` | Q14. |
  | `mixed_ploidy` | p2 header, ploidy-1 and ploidy-2 records (design call). |
  | `header_bare` | `##fileformat`, `##FORMAT GT`, one `##contig`, `#CHROM` with one sample, no records. Its golden lists every line GATK adds. |
  | `contig_missing`, `contig_length`, `no_common` | The `qd_draws` records with headers that declare `chrZ` (one block record on it, after chrA); chrA at length 4001; only `chrZ`. |

  `cases.tsv` rows:
  - each fixture as `bgzf:` with `ok`;
  - `header_no_cmdline` (`bgzf:qd_draws`, `--add-output-vcf-command-line false`);
  - `plain_unindexed` (`plain:tests/fixtures/ggvcf/qd_draws.g.vcf`);
  - `err_unindexed_gz` (`bgzf-noindex:qd_draws`, `fail:Support for unindexed block-compressed files`);
  - `err_missing_contig` (`fail:does not have data at the requested contig(chrZ)`);
  - `err_contig_length` (`fail:Found contigs with the same name but different lengths`);
  - `err_no_common_contigs` (`fail:No overlapping contigs found`);
  - `err_nodict` and `err_nofai` (`nodict:`/`nofai:hc/ref_asm.fa`, failing with the texts GATK prints).

  Adjust each `fail:` text to GATK's actual message.
- [ ] **Step 2: Run the oracle.** Run `scripts/oracle/make-ggvcf-cases.sh` in the background (about 100 JVM runs) and wait for its completion notification. Expected: every row prints `<case> exit=<rc>`, and the script exits 0, with no row disagreeing with its `expect`.
- [ ] **Step 3: `goldens_answer_recon_questions`.** One assertion block per row of the §13 table above, on GATK's files only, with the observed values written in. For example:
  - Q1: the QD of the three hom-vars equals `format_fixed(30.0 + 3.0 * g_k, 2)` for the first three `next_gaussian()` of `JavaRandom::new(47382911)`.
  - Q2: the `1|0` het reads `0|1` with `PGT` `1|0`, and the hom-var has `PGT=1|1`.
  - Q16: which failures left an `out.vcf`.
  - Q17: no `hc.*` input record has more than 6 ALTs besides `<NON_REF>`.

  Where an answer contradicts the recon, the assertion message says so, and the commit message lists it. Run `cargo test -p rgatk-hc --test ggvcf_golden`. Expected: PASS.
- [ ] **Step 4: Start the gate's GATK runs.** Write `scripts/gate/ggvcf.sh`. Run `GATK_ONLY=1 scripts/gate/ggvcf.sh` in the background, cases in table order with the whole genome last, and leave it running. Expected, when it ends: `data/ggvcf/<case>/gatk.log` ends `exit=0` for all six cases.
- [ ] **Step 5: Commit** `test(ggvcf): GATK GenotypeGVCFs oracle goldens; real-data gate script`.

### Task 2: The gVCF reader, input and output headers, startup checks

**Files:**
- Create: `crates/rgatk-hc/src/ggvcf/{mod.rs,header.rs,reader.rs}`; `crates/rgatk-hc/tests/ggvcf_reader.rs`.
- Modify:
  - `crates/rgatk-hc/src/{lib.rs,error.rs}`;
  - `crates/rgatk-hc/src/vcf_out.rs`: the tool parameter, `VcfHeader::from_lines`, and the existing callers of `gatk_command_line_header_now`.

**Interfaces:**
- Consumes: the prerequisite `reference::open` and `dictionary::validate_dictionaries`; Task 1's goldens and inputs.
- Produces:
  - `vcf_out::gatk_command_line_header(tool: &str, command_line: &str, date: &str) -> String` and `gatk_command_line_header_now(tool: &str, command_line: &str) -> String`. HaplotypeCaller passes `"HaplotypeCaller"`, and its bytes are unchanged.
  - `vcf_out::VcfHeader::from_lines(lines: Vec<String>, contigs: Vec<String>) -> VcfHeader`. `lines` is the whole header, `##fileformat` first and `#CHROM` last. The declared-ID sets are derived as `finish` derives them.
  - **Input header.** `ggvcf::header::InputHeader { meta: Vec<String>, contigs: Vec<(String, u64)>, info_types: HashMap<String, InfoType>, sample: String }`.
    - `meta` holds every `##` line that has an `=`, except `##fileformat`, verbatim and in input order.
    - A contig without `length` has length 0.
    - `InfoType::{Integer, Float, Flag, Character, String}`.
  - **Output header.** `ggvcf::header::output_header(input: &InputHeader, tool_lines: bool, command_line_line: &str) -> VcfHeader` follows recon §10:
    - `input.meta` minus `##GVCFBlock*`;
    - with `tool_lines`, also `##source=GenotypeGVCFs` and `command_line_line` when it is non-empty;
    - `GGVCF_ADDED_LINES`;
    - deduplicated by identical text and sorted by the text after `##`, as Java's `String.compareTo` orders it, except that `##contig` lines keep input order among themselves at the place `contig=` sorts;
    - then `##fileformat=VCFv4.2` first and `#CHROM…<sample>` last.
  - `ggvcf::header::GGVCF_ADDED_LINES: &[&str]`. These are the exact texts GATK adds (`setupVCFWriter`, `GenotypeGVCFsEngine.java:394-421`), taken from the `header_bare` golden.
  - **Reader.** `ggvcf::reader::GvcfReader::open(path: &Path, reference: &[(String, u64)], decompress_threads: usize) -> Result<GvcfReader, HcError>`. It works in GATK's order:
    1. a block-compressed name (the `vcf_out::output_kind` suffixes) without `<path>.tbi` is `HcError::MissingFeatureIndex`;
    2. the header is parsed;
    3. any sample count other than one is `HcError::GvcfSamples`;
    4. the dictionaries are checked with `validate_dictionaries("reference", reference, "features", &gvcf_contigs, false, false)`.

    With `decompress_threads` 0 it uses `bgzf::io::Reader`, otherwise `bgzf::io::MultithreadedReader` (as `rgatk-markdup/src/bam_io.rs` does). Plain text is read as is.
  - `GvcfReader::header(&self) -> &InputHeader`; `blocks_skipped(&self) -> u64`.
  - `GvcfReader::next_line(&mut self) -> Result<Option<RawRecord>, HcError>`, where `RawRecord { contig: usize, start: i32, line_number: u64, line: String }`. It checks every record, blocks included:
    - a contig the reference lacks is `HcError::ReferenceLacksContig`, at that record;
    - a contig the header does not declare is `HcError::VcfInput`, naming it.

    It then skips records whose ALT is exactly `<NON_REF>` and returns the rest.
  - **Decoding.** `ggvcf::reader::decode_record(raw: &RawRecord, header: &InputHeader) -> Result<GvcfRecord, HcError>`, with `GvcfRecord { contig: usize, start: i32, alleles: Vec<Allele>, info: Vec<(String, InfoText)>, genotype: Genotype }` and `InfoText::{Value(String), List(Vec<String>), Flag}`. It follows htsjdk's `AbstractVCFCodec` (recon §5.1–5.2):
    - **INFO.** Split on `;`. `k=v` is `Value`, and a comma list is `List`. `k=` is `Value(".")`. A bare key is `Flag` when its header type is Flag and `Value(".")` otherwise. `k=0` for a Flag is skipped.
    - **GT.** Allele indexes, with `.` as `None`. `phased` is true when GT contains `|`.
    - **Other FORMAT keys.** AD and PL are int lists; DP, GQ, MIN_DP and PS are ints; SB is 4 ints; PGT and PID are strings. `.` and trailing missing fields are absent.
    - Any other FORMAT key is `HcError::VcfInput` naming it.
    - ID, QUAL and FILTER are ignored.
  - **New `HcError` variants:**
    - `MissingFeatureIndex { path: String }`: `An index is required but was not found for file {path}. Support for unindexed block-compressed files has been temporarily disabled. Try running IndexFeatureFile on the input.`
    - `ReferenceLacksContig { contig: String }`: `Given reference file does not have data at the requested contig({contig})!`
    - `GvcfSamples { samples: Vec<String> }`: a clear rgatk message ("…supports single-sample gVCFs").
    - `VcfInput { path: PathBuf, line: u64, message: String }`.
    - Dictionary errors come through the existing `HcError::Reference(RefError)`.

- [ ] **Step 1: Failing tests in `ggvcf_reader.rs`.**
  - `output_header_matches_goldens`: for every Task 1 golden with exit 0, the synthetic and `hc.*` alike, `output_header(&input, !no_cmdline, "").text()` equals the golden's `#` lines byte for byte.
  - `added_lines_are_gatks`: `GGVCF_ADDED_LINES` equals the `header_bare` golden minus its input's lines, `##fileformat`, `##source=GenotypeGVCFs` and `#CHROM`.
  - `decoding_follows_htsjdk`, on `phasing`, `ranksum_format` and `allele_drop`: `MQRankSum` is kept as the text `-0.000`, `MLEAC` is `List(["1","0"])`, `1|0` is phased with indexes `[1,0]`, a block's END is not needed, and an unknown FORMAT key fails naming it.
  - `startup_checks`: each `err_*` row fails with an error containing its `fail:` text, `plain_unindexed` opens, and a two-sample header fails.
  - `blocks_are_skipped_but_checked`: `contig_missing` fails at its chrZ block. Lines are returned in file order, with `blocks_skipped` equal to the block count.
  - Run `cargo test -p rgatk-hc --test ggvcf_reader`. Expected: FAIL (no `ggvcf` module).
- [ ] **Step 2: Implement until they pass.** The parser is the builder's choice (design): rgatk's own, or noodles `vcf` if its typed parsing can keep these texts.
- [ ] **Step 3: Commit** `feat(ggvcf): gVCF reader, headers and startup checks`.

### Task 3: Merger, assignment methods, genotyping

**Files:**
- Create: `crates/rgatk-hc/src/ggvcf/{merge.rs,genotype.rs}`; `crates/rgatk-java/src/jparse.rs`; `crates/rgatk-hc/tests/ggvcf_genotype.rs`.
- Modify:
  - `crates/rgatk-hc/src/calling.rs`;
  - `crates/rgatk-hc/src/annotate/mapping_quality.rs` (`parse_raw_mq`);
  - `crates/rgatk-java/src/lib.rs`;
  - `crates/rgatk/src/hc_cmd.rs` (`java_double` moves out).

**Interfaces:**
- Consumes: Task 2's `GvcfRecord`, `InputHeader` and `decode_record`.
- Produces:
  - `rgatk_java::jparse::{parse_double(s: &str) -> Option<f64>, parse_int(s: &str) -> Option<i32>, parse_long(s: &str) -> Option<i64>}`. These accept exactly what Java's `Double.parseDouble`, `Integer.parseInt` and `Long.parseLong` accept, except hexadecimal floats. `parse_double` is `hc_cmd::java_double` moved, with its tests. `" 0.00"` parses; `" 0"` does not.
  - `mapping_quality::parse_raw_mq(raw: &str) -> Result<(i64, i64), HcError>` follows `parseRawDataString` (`RMSMappingQuality.java:304-316`). A malformed value is GATK's `malformed RAW_MQandDP annotation: <raw>`.
  - **`calling.rs`:**
    - `GenotypeAssignmentMethod::{PreferPls, SetToNoCall}`.
    - `CallingMode::GenotypeGvcfs`: threshold 30, `annotate_all_sites_with_pls` false, `force_keep_allele` only for `<NON_REF>`.
    - `CallingMode::assignment_method(self) -> GenotypeAssignmentMethod`: `PreferPls` for GenotypeGvcfs, `UsePlsToAssign` otherwise. `calculate_genotypes_vc` subsets with it.
    - `make_genotype_call` follows `GATKVariantContextUtils.java:310-370`: its GQ-0 pre-step is skipped for `SetToNoCall`, and the DP-0 strip also clears `sb`, `pgt`, `pid`, `ps` and `min_dp` (`noAttributes`).
    - `PreferPls` with non-informative GLs keeps the original alleles (`best_match_to_original_gt`). `SetToNoCall` makes a no-call and keeps every field.
    - `subset_alleles` copies `phased`, `pgt`, `pid`, `ps`, `sb` and `min_dp` from the original genotype (`AlleleSubsettingUtils.java:108-127`). In HaplotypeCaller they are always empty there, so its bytes are unchanged.
  - **Merger.** `ggvcf::merge::merge_record(record: GvcfRecord, header: &InputHeader) -> Result<VariantContext, HcError>` follows recon §5.1–5.2:
    - **Alleles.** The target alleles are the record's minus `<NON_REF>`, in order. A record without `<NON_REF>` gets GATK's `getIndexesOfRelevantAllelesForGVCF` message.
    - `end` is `start + len(REF) − 1`.
    - **PL** through `genotype_counts::new_to_old_genotype_map`. **AD** remapped by the same index map.
    - **GT** is `BestMatchToOriginal` when `!isNonInformative || GQ > 0`, else `SetToNoCall`, through `make_genotype_call` against the original genotype.
    - QUAL and filters are `None`.
    - **INFO re-typing.**
      - `RAW_MQandDP` becomes `Str(format!("{ssq},{dp}"))`.
      - Each other key is typed by its header: Integer becomes `Int` (`parse_int`) and Float becomes `Double` (`parse_double`). A key with no header line is Double if its text has a `.`, else Integer.
      - Lists are split as `:491-503` does. A parse failure drops the key from that element on, and a list of two or more values takes `Utils.getMedianValue`.
      - Other types are dropped.
    - **INFO DP.** `DP` becomes `Str(depth)` when the depth is > 0. The depth is INFO `DP` when present, else FORMAT `MIN_DP` or `DP`.
    - **Stale keys** are removed: AC, AF, AN, MLEAC, MLEAF, END, ECNT, ECNTH.
    - The somatic and Mutect2 key lists (`:463-466`) are not ported (non-goal).
  - **Genotyping.** `ggvcf::genotype::regenotype(merged: &VariantContext, deletions: &UpstreamDeletions) -> Result<Genotyped, HcError>` follows recon §4 steps 2–8 and §5.3–5.4. The queue is only read. The returned value is:
    ```rust
    pub enum Genotyped {
        /// Gate 1 or calculateGenotypes dropped it: recordDeletions never ran.
        Skipped,
        /// recordDeletions ran with these sizes (deletion_sizes(merged, call.alleles));
        /// the record is None when isProperlyPolymorphic or gate 2 dropped it.
        Called { deletion_sizes: Vec<i32>, record: Option<VariantContext> },
    }
    ```
    The record carries the merged INFO plus the genotyper's `MLEAC`/`MLEAF`, and is reverse-trimmed (`calling::reverse_trim_alleles`). The ploidy is the genotype's own.
  - `ggvcf::genotype::has_span_del(merged: &VariantContext) -> bool`: some allele `is_span_del`.

- [ ] **Step 1: Failing tests in `ggvcf_genotype.rs`.**
  - `merger_follows_recon_5`, on hand-built records:
    - `A G,<NON_REF>` p2 gives PL 3 of 6 and AD `[14,16]` from `[14,16,0]`;
    - triallelic p2 gives 6 of 10; haploid gives 2 of 3 and 3 of 4;
    - `BaseQRankSum=-0.552` becomes `Double(-0.552)`;
    - `RAW_MQandDP=0108000,030` becomes `Str("108000,30")`;
    - `DP` is a `Str`, and comes from FORMAT DP when INFO has none (Q14, as the golden says);
    - MLEAC, MLEAF and END are gone.
  - `merger_gt_rules` (Q9): (a) gives a no-call; (b) gives `./.` with no PL, AD, DP, GQ or SB; (c) gives `./.` with its fields kept.
  - `prefer_pls_assignment`: informative PLs of a phased `1|0` give `[0,1]`, still phased; all-zero PLs keep `[1,0]`.
  - `subset_alleles_carries_phasing_and_sb` (Q5): GQ 40; PGT, PID, PS and SB copied.
  - `spanning_deletion_queue` (Q7), with hand-built queues:
    - a covered `*` is kept;
    - an uncovered one is dropped and the site written without it;
    - `deletion_sizes` come from the untrimmed merged record;
    - a `Called { record: None }` still carries its sizes.
  - `regenotype_matches_goldens`: every Task 1 `ok` case runs through `next_line → decode_record → merge_record → regenotype` with a live queue, calling `record(contig, start, &deletion_sizes)` for each `Called` in file order. The kept records are exactly the golden's, with the same CHROM, POS, REF, ALT and QUAL. The FORMAT `GT`, `AD`, `DP`, `GQ` (capped at 99), `PL`, `PID` and `PS` match, and so does `PGT` except on hom-vars.
  - Run `cargo test -p rgatk-hc --test ggvcf_genotype`. Expected: FAIL.
- [ ] **Step 2: Implement until every test passes,** and `cargo test --workspace` too, every HaplotypeCaller golden unchanged.
- [ ] **Step 3: Commit** `feat(ggvcf): merger and re-genotyping with PREFER_PLS`.

### Task 4: Annotations and genotype cleanup

**Files:**
- Create: `crates/rgatk-hc/src/ggvcf/annotate.rs`; `crates/rgatk-hc/tests/ggvcf_annotate.rs`.
- Modify: `crates/rgatk-hc/src/annotate/{mapping_quality.rs,strand_bias.rs,qual_by_depth.rs}`.

**Interfaces:**
- Consumes: Task 3's `Genotyped::Called { record: Some(vc), .. }`.
- Produces:
  - `mapping_quality::finalize_raw_mq(raw: &str) -> Result<InfoValue, HcError>`: `Str(format_fixed(sqrt(ssq / (double) dp), 2))`, with no depth guard (recon §7.2). It uses `parse_raw_mq`.
  - `strand_bias::table_from_sb(sb: &[i32], min_count: i32) -> Table`: the sample counts only when its sum is > `min_count` (`StrandBiasTest.java:62-104`).
  - `strand_bias::fisher_strand_from_sb(vc: &VariantContext) -> Result<Option<InfoValue>, HcError>` (minCount 2) and `strand_odds_ratio_from_sb(vc: &VariantContext) -> Option<InfoValue>` (minCount 0). Both are absent without a variant or without SB, and both reuse `p_value_for_contingency_table`, `fisher_strand_value`, `calculate_sor` and `sor_value`.
  - `qual_by_depth::qd_value_without_likelihoods(vc: &VariantContext) -> QdValue`: `depth` with FORMAT DP as the fallback when AD is absent or sums to 0 (`QualByDepth.java:113-145`, the null-likelihoods branch). The existing `qd_value` is unchanged.
  - `ggvcf::annotate::annotate_and_clean(vc: VariantContext) -> Result<(VariantContext, QdValue), HcError>`, following recon §7 and §6.6:
    - `RAW_MQandDP` becomes `MQ`, and the raw key is removed.
    - INFO is put on top of the existing keys: AC/AN/AF (`counts::chromosome_counts`), `ExcessHet` (`excess_het::excess_het`), FS and SOR from SB. BaseQRankSum, MQRankSum, ReadPosRankSum, DP and MQ stay as merged.
    - The QD is returned unresolved.
    - Cleanup (`cleanupGenotypeAnnotations`, `createRefGTs=false`, `keepSB=false`): `MIN_DP` moves to `DP`; `sb` is removed; a hom-var with `pgt` gets `"1|1"`; a missing AD on a variant with depth > 0 becomes `[depth, 0, …]`.

- [ ] **Step 1: Failing tests in `ggvcf_annotate.rs`.**
  - `raw_mq_finalized` (Q13): `108000,30` gives `60.00`; `0,0` and `3600,0` give the golden's texts.
  - `strand_bias_from_sb` (Q4, Q11):
    - `[1,0,1,0]` gives FS `0.000` and the golden's SOR;
    - `[0,0,0,0]` gives SOR `0.693`;
    - `allele_drop`'s FS and SOR use its SB over all of the GVCF's alts.
  - `qd_without_likelihoods` (Q14): a het with AD `0,0` takes QUAL over FORMAT DP.
  - `cleanup` (Q2): SB is gone, the hom-var's PGT is `1|1`, and the het's PGT is kept.
  - `records_match_goldens` (Q1, Q8): every `ok` case runs through Task 3's serial pass, then `annotate_and_clean`, then `QdValue::resolve` with one `JavaRandom::new(GATK_RANDOM_SEED)` in file order. `encode_record(vc, contig_name)` equals the golden's record lines byte for byte.
  - Run `cargo test -p rgatk-hc --test ggvcf_annotate`. Expected: FAIL.
- [ ] **Step 2: Implement until they pass.** The HaplotypeCaller annotation goldens are unchanged.
- [ ] **Step 3: Commit** `feat(ggvcf): GenotypeGVCFs annotations and cleanup`.

### Task 5: The run on one thread

**Files:**
- Create: `crates/rgatk-hc/src/ggvcf/{stage.rs,run.rs}`; `crates/rgatk-hc/tests/ggvcf_output.rs`.
- Modify: `crates/rgatk-hc/src/ggvcf/mod.rs`, `crates/rgatk-hc/src/lib.rs` (`pub use`), `crates/rgatk-hc/tests/ggvcf_golden.rs`.

**Interfaces:**
- Consumes: Tasks 2–4.
- Produces:
  - `ggvcf::GgvcfRunConfig { reference: PathBuf, variant: PathBuf, output: PathBuf, create_index: bool, command_line: String, add_output_vcf_command_line: bool, threads: Threads, cancel: CancelFlag, tuning: GgvcfTuning }`.
  - `ggvcf::GgvcfTuning { chunk_records: usize, window: par::Window }`. The default chunk size is the builder's choice, and 0 counts as 1. Tuning never changes the output.
  - `ggvcf::GgvcfRunSummary { records_read: u64, blocks_skipped: u64, deferred: u64, records_written: usize }`.
  - `ggvcf::run_genotype_gvcfs(config: &GgvcfRunConfig) -> Result<GgvcfRunSummary, HcError>`. It works in this order:
    1. `output_kind` (`.bcf` is `HcError::Usage`);
    2. `reference::open`;
    3. `GvcfReader::open`;
    4. `VcfWriter::create_with_threads(output, output_header(…, add_output_vcf_command_line, &gatk_command_line_header_now("GenotypeGVCFs", &command_line)), create_index, writer_threads)`.

    On error it calls `writer.abort()`, and the pipeline's error wins, as in `run.rs`. With one thread everything runs on the calling thread, and `writer_threads` is 0.
  - **Per-record outcome.**
    ```rust
    pub enum RecordOutcome {
        Called { contig: usize, start: i32, deletion_sizes: Vec<i32>, record: Option<(VariantContext, QdValue)> },
        Deferred(Box<VariantContext>),   // merged record with `*` that passed gate 1
        Failed(HcError),
    }
    ```
  - `ggvcf::stage::process_line(raw: &RawRecord, header: &InputHeader) -> Option<RecordOutcome>`. It decodes, merges and regenotypes the line against an empty queue. It returns `Deferred` when `has_span_del` holds and the record passes gate 1, and annotates a `Called` record. `None` means `Skipped`.
  - **Ordered stage.** `ggvcf::stage::OrderedStage { deletions: UpstreamDeletions, pending: Vec<(VariantContext, QdValue)> }`, with:
    - `take(&mut self, outcome: RecordOutcome) -> Result<(), HcError>`. `Called` records its sizes with `deletions.record(contig, start, …)`. `Deferred` runs `regenotype` against the live queue, records the sizes and annotates. `Failed` returns its error.
    - `draw(&mut self, rng: &mut JavaRandom) -> Vec<VariantContext>`. It resolves the QDs in order, then drops `isSpanningDeletionOnly` records (exactly one alt, `*`), after the draw, as `GenotypeGVCFs.apply` orders it.

- [ ] **Step 1: Failing tests.**
  - **`ggvcf_matches_gatk_goldens`** in `ggvcf_golden.rs` (threads `[1]` for now), using `check_ggvcf_cases`, added to `ggvcfcases.rs`. Each case runs with `command_line: String::new()`, so no command line is written.
    - An `ok` case's output equals `<case>.vcf` byte for byte.
    - A `fail:` case's error contains its text, and the directory holds no `-O`, `.tbi` or `.tmp` file.
    - The sum of golden records is asserted as a constant.
  - **`ggvcf_output.rs`:**
    - `bgzf_output_and_index`: `qd_draws` to `.vcf.gz` decompresses to the golden, and a tabix query at a golden record's position returns it. With `create_index: false` there is no `.tbi`.
    - `command_line_line`: a run with `command_line: "GenotypeGVCFs -V x"` has exactly one `##GATKCommandLine=<ID=GenotypeGVCFs,CommandLine="GenotypeGVCFs -V x",Version="rgatk …"` line, placed where GATK's sorts.
    - `bcf_is_refused`.
  - Run `cargo test -p rgatk-hc --test ggvcf_golden --test ggvcf_output`. Expected: FAIL.
- [ ] **Step 2: Implement until they pass.**
- [ ] **Step 3: Commit** `feat(ggvcf): GenotypeGVCFs run on one thread`.

### Task 6: Threads: chunks on workers, the ordered stage, thread-count invariance

**Files:**
- Modify:
  - `crates/rgatk-hc/src/par.rs`;
  - `crates/rgatk-hc/src/regions.rs` (`RegionSink` alias);
  - `crates/rgatk-hc/src/ggvcf/{run.rs,stage.rs}`;
  - `crates/rgatk-hc/tests/ggvcf_golden.rs`.
- Create: `crates/rgatk-hc/tests/ggvcf_threads.rs`.

**Interfaces:**
- Consumes: Task 5.
- Produces:
  - **`par.rs` made generic.** `par::Sink<'a, J> = dyn FnMut(J, u64) -> Result<(), HcError> + 'a`, and `regions::RegionSink<'a> = par::Sink<'a, AssemblyRegion>`. The new signature:
    ```rust
    pub fn run_ordered<J: Send, S: Send, R: Send + ResultBytes, Read, Bypass, Work, Ordered>(
        threads, cancel, rng, mode, window, read, bypass, work, ordered,
    ) -> Result<(S, JavaRandom, PoolStats), HcError>
    // Read: FnOnce(&mut dyn RunRandom, &mut Sink<'_, J>) -> Result<S, HcError> + Send
    // Bypass: Fn(&J) -> Option<R> + Send;  Work: Fn(&J, &Helpers<'_>) -> Result<R, HcError> + Sync
    ```
    Everything else is unchanged, and HaplotypeCaller's call sites, `tests/help.rs` and `par.rs`'s unit tests are unchanged.
  - **Chunks.** `ggvcf::stage::RecordChunk { lines: Vec<RawRecord> }` (the job) and `ggvcf::stage::ChunkOutcomes { outcomes: Vec<RecordOutcome> }` (the result, `impl ResultBytes` as an estimate).
  - **Threaded path** (threads > 1):
    - the reader hands out chunks of `chunk_records` lines, and before returning an error it hands out the chunk read so far;
    - there is no bypass;
    - the work is `process_line` per line;
    - the ordered closure calls `stage.take` for each outcome, then `turn.draw(|rng| stage.draw(rng))`, then writes. The generator's lock is held only for the draws.
    - It uses `RngMode::Barrier` (the reader never draws).
    - Decompression gets `(threads / 4).clamp(1, 4)` workers, and `writer_threads` is the same, as in `run.rs`.
  - **Test seam.** `ggvcf::run_genotype_gvcfs_with_hook(config: &GgvcfRunConfig, hook: &(dyn Fn(u64) -> Result<(), HcError> + Sync)) -> Result<GgvcfRunSummary, HcError>`. The hook runs on the worker before chunk k: tests sleep in it, return an error from it, or panic.
  - **Stats.** Under `RGATK_HC_STATS=1` the run prints `RGATK_HC_STATS ggvcf ordered stage busy <s>s of <s>s run (<pct>%; deferred <n> records, <s>s)`, plus `report_pool`'s two lines.

- [ ] **Step 1: Failing tests.**
  - **Goldens at every thread count.** `ggvcf_matches_gatk_goldens` loops threads `[1, 2, 3, 8]` × `chunk_records` `[1, 2, default]` (Review Focus 1, 2).
  - **`ggvcf_threads.rs`:**
    - `bgzf_bytes_identical_across_threads`: the `.vcf.gz` and `.tbi` bytes of `spandel` are the same at 1, 2, 3 and 8 threads.
    - `delays_change_nothing`: the hook sleeps 5 ms on chunks 0, 3, 6 …, at 8 threads with one-record chunks, and the output equals the golden.
    - `first_error_in_file_order` (Review Focus 3): the hook errors at chunk 3 of `contig_missing`, whose reader error comes later. The error returned is chunk 3's, and no output file is left.
    - `panic_is_raised`: a hook panic at chunk 2 is re-raised (`catch_unwind`), and no output file is left.
    - `cancel_interrupts`: `HcError::Interrupted`, and no output file.
    - `small_window_same_output`: `Window { result_bytes: 1, max_regions: 1 }` changes nothing.
  - Run `cargo test -p rgatk-hc --test ggvcf_golden --test ggvcf_threads --test help --test threads`. Expected: the new tests FAIL; `help` and `threads` PASS.
- [ ] **Step 2: Implement until they pass.**
- [ ] **Step 3: Commit** `feat(ggvcf): GenotypeGVCFs on worker threads; identical at any thread count`.

### Task 7: `rgatk GenotypeGVCFs` command line

**Files:**
- Create:
  - `crates/rgatk/src/{ggvcf_cmd.rs,ggvcf_options.rs,gatk_args.rs}`;
  - `tests/fixtures/cli/{ggvcf-help.txt,ggvcf-spellings.tsv}` and `tests/fixtures/cli/argfiles/ggvcf/*.txt`;
  - `tests/golden/cli/ggvcf-spellings.exit.tsv`;
  - `crates/rgatk/tests/ggvcf_cli.rs`.
- Modify: `crates/rgatk/src/{main.rs,lib.rs,hc_cmd.rs}`, `scripts/oracle/make-cli-spellings.sh` (a `ggvcf` mode), `README.md` (usage).

**Interfaces:**
- Consumes: Task 6's `run_genotype_gvcfs`.
- Produces:
  - `ggvcf_options::{GGVCF_OPTIONS, GGVCF_MUTEX, GGVCF_NO_FILE_EXPANSION, GGVCF_PLUGIN_ARGUMENTS, GGVCF_DEFAULT_PLUGINS}`, built from `ggvcf-help.txt` with the classes of Global Constraints. `GGVCF_NO_FILE_EXPANSION` is `intervals`, `exclude-intervals` and `force-output-intervals`, as `suppressFileExpansion` marks them. `variant`/`V` is a single `Value`, so a second `-V` gets Barclay's error.
  - `gatk_args::{parse_bool, parse_threads, check_tmp_dir(dir: &Path) -> Result<(), String>}`, moved out of `hc_cmd.rs` and shared by both commands.
  - `ggvcf_cmd::GenotypeGvcfsArgs` (clap) and `ggvcf_cmd::main(args: GenotypeGvcfsArgs, command_line: String) -> ExitCode`. Exit codes are 2, 1 and 130 as for HaplotypeCaller. These are usage errors:
    - `-V`, `-R` or `-O` given as `null`;
    - a `-V` starting `gendb://` ("supports only a gVCF file");
    - a bad `--tmp-dir`.
  - **`main.rs`:**
    - `TOOLS` gains `GenotypeGVCFs`, and so does `NOT_IN_PICARD`;
    - `tool_rules` gets the GenotypeGVCFs arm, with `gatk: Some(GatkToolRules{…})`;
    - `Command::GenotypeGVCFs(Box<ggvcf_cmd::GenotypeGvcfsArgs>)` is added;
    - the about text names GenotypeGVCFs;
    - `--RGATK_THREADS` is left out of `##GATKCommandLine`, as it is today.
  - **Spellings.** `make-cli-spellings.sh ggvcf [case…]` runs each row of `ggvcf-spellings.tsv` as `gatk GenotypeGVCFs <args>`. It records `case<TAB>exit<TAB>md5`, the md5 being of the VCF minus its GenotypeGVCFs `##GATKCommandLine` line, into `ggvcf-spellings.exit.tsv`. The placeholders are:
    - `{REF}`: `tests/fixtures/hc/ref_asm.fa`;
    - `{GVCF}`: `tests/golden/ggvcf/inputs/qd_draws.g.vcf.gz`;
    - `{GVCF_PLAIN}`;
    - `{OUT}`, `{OUTGZ}`, `{TMP}`, `{DIR}` and `{ARGS_FILE}`.

- [ ] **Step 1: Capture and tabulate.**
  - Capture `scripts/oracle/gatk GenotypeGVCFs --help` (stderr) into `ggvcf-help.txt`; it starts `USAGE: GenotypeGVCFs [arguments]`.
  - Unit tests in `ggvcf_options.rs`, on the `hc_options.rs` model:
    - `table_covers_gatk_help`, asserting the option count as captured;
    - `classes_follow_the_spec`: Implemented is exactly `[add-output-vcf-command-line, create-output-variant-index, output, reference, variant]` plus Barclay specials, NoEffect is exactly the HaplotypeCaller NoEffect options that GenotypeGVCFs' `--help` lists (the eight named in Global Constraints), and Rgatk is `[RGATK_THREADS]`;
    - `plugin_tables_follow_the_help`.
  - `ggvcf_cmd`'s `clap_arguments_follow_option_classes`.
- [ ] **Step 2: Spelling rows and their oracle verdicts.**
  - `ggvcf-spellings.tsv`, with expect `ok`/`usage`/`fail`/`ext:<case>` as in `hc-spellings.tsv`:
    - `base`, `long`, `single_dash_long`, `double_dash_short`, `long_equals`, `short_equals`, `rgatk_threads`;
    - `legacy_syntax`, `wrong_case_long`, `unknown_option`, `positional`, `scalar_twice` (two `-V`), `missing_output`, `missing_reference`;
    - `ovi_false` (`{OUTGZ}`), `no_cmdline`, `tmp_dir`, `tmp_dir_missing`, `args_file`, `plain_input` (`{GVCF_PLAIN}`), `default_given` (`-stand-call-conf 30.0`);
    - usage rows: `all_sites`, `intervals`, `stand_call_conf`, `sample_ploidy`, `dbsnp`, `annotation`, and `only_output_calls_starting` (Q18; GATK's verdict is recorded).
  - Run `scripts/oracle/make-cli-spellings.sh ggvcf` in the background. Expected: one row per case in `ggvcf-spellings.exit.tsv`.
- [ ] **Step 3: Failing tests in `ggvcf_cli.rs`.**
  - `qd_draws` through `rgatk GenotypeGVCFs` and `gatk GenotypeGVCFs` (symlink, a copy on Windows) equals the golden, with one `##GATKCommandLine` line recording the command line.
  - The wgsextract-cli command (`gatk GenotypeGVCFs --java-options -Xmx4g -R … -V x.g.vcf.gz -O y.vcf.gz --tmp-dir d`) writes `.vcf.gz` and `.tbi`.
  - `--arguments_file`.
  - `spellings_match_gatk`, over every row against its verdict.
  - `gendb_is_refused`, and `tmp_dir_must_exist`.
  - `picard GenotypeGVCFs` is refused.
  - `--RGATK_THREADS 3` gives the same bytes as 1 and is absent from `##GATKCommandLine`.
  - `runtime_errors_exit_one_without_output` (`err_unindexed_gz`).
  - `--help` and `--version`.
- [ ] **Step 4: Implement until all pass.** Update the README usage section with the wgsextract-cli command.
- [ ] **Step 5: Commit** `feat(ggvcf): rgatk GenotypeGVCFs command line`.

### Task 8: Real-data gate, timings, results

**Files:**
- Create: `docs/superpowers/results/2026-12-ggvcf-gate.md`.
- Modify: `README.md` (Status, Benchmarks).

**Interfaces:**
- Consumes: everything above, and Task 1's GATK outputs in `data/ggvcf/<case>/`.

- [ ] **Step 1: chr20 first, with the deferred-record measure.** Run `SKIP_GATK=1 scripts/gate/ggvcf.sh myh.chr20` in the background. Expected: `GATE PASS` at threads 1 and 10, with records identical across them.
  - Read the `RGATK_HC_STATS ggvcf` line. The design's both-outcomes variant is a conditional follow-up, gated on two numbers at 10 threads:
    - **Trigger:** the ordered stage is busy more than half the run, and deferred records take most of that time.
    - **Variant:** workers return `regenotype` with the `*` kept and with it dropped, and `OrderedStage::take` picks one by `is_vc_covered_by_deletion`.
    - **Test:** the Task 6 tests unchanged, plus `spandel` at one-record chunks.
    - Commit it separately as `perf(ggvcf): workers compute both * outcomes`. Otherwise record the numbers and go on.
- [ ] **Step 2: Every gate.** Run `SKIP_GATK=1 scripts/gate/ggvcf.sh` in the background. Expected: `ALL GATES PASS`, covering MT and X non-PAR (ploidy 1), chr20, ug10mb, ug10mb.default and the whole genome at 10 threads. Any difference is debugged to its cause and fixed. None is accepted without the user. Optionally, the Linux session adds `WG_THREADS=32`, using the Mac's `data/ggvcf/myh.wg/gatk.*` as truth.
- [ ] **Step 3: Idle-machine timings.** Run with no other JVM or build. Record real time and peak footprint from the gate logs (`scripts/lib/time-l`):
  - GATK on chr20 and on the whole genome;
  - rgatk at 1 and 10 threads on both, with `WG_THREADS=1,10` for the whole genome.

  A whole-genome peak footprint more than 1.5× chr20's at 10 threads is investigated before Step 4 (design: memory independent of input size).
- [ ] **Step 4: Docs and commit.**
  - The results doc holds the cases, the PASS lines, aggregate counts (records, multi-allelic, `*`), timings, memory, the ordered-stage share and the Task 1 §13 answers that differed from the recon. Known differences: none.
  - The README gets Status and Benchmarks.
  - Commit `test(ggvcf): GenotypeGVCFs real-data gate, whole genome`.
