# HaplotypeCaller reader quick fixes Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** HaplotypeCaller handles the reference's `.fai`/`.dict` exactly as GATK does (no startup
hashing), and the activity math computes its repeated exact values once, with no output change.

**Architecture:** A `.dict` reader, the `.fai`/`.dict` requirement and a port of
`SequenceDictionaryUtils.validateDictionaries` go into `rgatk-common` (GenotypeGVCFs reuses them).
HaplotypeCaller opens its reference through them, and `ReadSource::open` validates dictionaries
instead of calling `verify_header_md5s`. `activity.rs`/`gatk_math.rs` take per-ploidy caches of
values that come from the same `jmath` calls.

**Tech Stack:** Rust, noodles (sam header parsing for the `.dict`), the GATK 4.6.2.0 oracle on the Mac.

**Spec:** `docs/superpowers/specs/2026-12-11-hc-reader-quick-fixes-design.md`

## Global Constraints

- **No output change:** records, header and BGZF/`.tbi` bytes stay identical to main 4b453f1 at
  every thread count.
- **Accept and refuse exactly as GATK 4.6.2.0 does**, for every reads/reference pair. Exit codes and
  messages come from Mac oracle runs (`scripts/oracle/gatk`), never by intuition.
- **The `.dict` path** follows htsjdk: the FASTA name with its `FileExtensions.FASTA` extension
  replaced by `.dict` (`ReferenceSequenceFileFactory.java:221-225`).
- **Dictionary validation:**
  - BAM: `validateDictionaries("reference", ref, "reads", reads)`, with `requireSuperset = false`
    and `checkContigOrdering = false`;
  - CRAM: `validateCRAMDictionaryAgainstReference`, with `requireSuperset = true`
    (`SequenceDictionaryUtils.java:91-125`, `GATKTool.java` `validateSequenceDictionaries`).
- **No `M5` comparison and no hashing in HaplotypeCaller.** MarkDuplicates keeps
  `verify_header_md5s` unchanged.
- **Licence:** GPL-3.0-or-later. Never read OpenJDK or jgrapht source. Ported GATK/htsjdk code
  carries the file-header attribution used in `gatk_math.rs`.
- **Every test passes on macOS, ubuntu and windows.** Fold NaN with `common::java_bits` where bits
  are compared.
- **Shell:** no `rm` on variable paths unless guarded `"${S:?}"/…`; use `mktemp -d`; no
  `pgrep`/`sleep` wait loops.
- **Commits** end with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>` and
  `Claude-Session: https://claude.ai/code/session_01Pv2N6GR8vWjrCyHy5qTc72`.

## Review Focus

1. **A reference path with no recognised FASTA extension** (e.g. `ref.txt`, `ref`). Follow GATK
   exactly, as the oracle records it. Task 1 has a case; Task 3 tests it.
2. **A `.dict` with the same contigs in a different order from the `.fai`.** Do what htsjdk's
   dictionary-against-index check does (Task 1 case; Task 2 test).
3. **A gzipped FASTA (`ref.fa.gz`).** The `.dict` must be `ref.dict`, not `ref.fa.dict` (Task 2
   unit test).
4. **A BAM whose header names a contig that is absent from the reference, with `-L` elsewhere.**
   Accepted or refused as GATK does (Task 1 case; Task 3 test).
5. **`rgatk-hc-regions`** (the debug binary) must open references the same way as
   `rgatk HaplotypeCaller`, or the profiling tools stop reflecting the product (Task 3).

---

### Task 1: Oracle cases for reference and dictionary errors

**Files:**
- Create: `scripts/oracle/make-hc-dict-cases.sh`
- Create: `tests/golden/hc/dict/<case>.{exit,error}` (and `<case>.vcf` where GATK succeeds)
- Create: the small fixture inputs it needs, under `tests/fixtures/hc/dict/`

**Interfaces:**
- Produces: one golden per case, in the layout of `tests/golden/hc/gvcf/` (`.exit` = exit code; `.error` = GATK's message lines, as the `allref.gqb_*` cases store them).

- [ ] **Step 1: Write the script.** It runs GATK HaplotypeCaller on small inputs derived from
  `tests/fixtures/hc/ref.fa` and an existing `tests/fixtures/hc` BAM aligned to it. Build the
  inputs the way `scripts/oracle/make-hc-vcf-cases.sh` builds its fixtures. Cases, one directory
  of inputs each:
  - `no_dict`: the reference without a `.dict`;
  - `no_fai`: without a `.fai`;
  - `dict_len`: one `.dict` `LN` differs from the `.fai`;
  - `dict_order`: same contigs, different order;
  - `no_fasta_ext`: the reference renamed `ref.txt`, with its `.fai`/`.dict` alongside;
  - `bam_no_common`: no contig name in common;
  - `bam_len`: a common contig with a different `LN`;
  - `bam_extra`: the reads' header has an extra contig absent from the reference;
  - `bam_extra_L`: as `bam_extra`, with `-L` on a reference contig;
  - `bam_m5`: same names and lengths, a wrong `M5`;
  - `cram_extra`: a CRAM whose header has an extra contig;
  - `ok`: the unmodified pair.
- [ ] **Step 2: Run it** on the Mac:
  `scripts/oracle/make-hc-dict-cases.sh`
  Expected: one `.exit` per case. `ok` and `bam_m5` exit 0, per the design. Record any surprise in
  the task report and follow GATK.
- [ ] **Step 3: Commit** the script, fixtures and goldens: `test(hc): GATK oracle cases for reference .fai/.dict and dictionary validation`.

### Task 2: `.dict` reader, GATK reference opening and the dictionary validator in rgatk-common

**Files:**
- Create: `crates/rgatk-common/src/dictionary.rs` (export it from `lib.rs`)
- Modify: `crates/rgatk-common/src/reference.rs` (`open_gatk`)
- Modify: `crates/rgatk-common/src/error.rs` (new `RefError` variants)
- Test: `crates/rgatk-common/tests/dictionary.rs`

**Interfaces:**
- Produces:
  - `pub struct SequenceDictionary { pub contigs: Vec<DictContig> }` with
    `pub struct DictContig { pub name: String, pub length: u64 }`, plus
    `fn get(&self, name: &str) -> Option<(usize, &DictContig)>`
  - `pub fn dict_path(fasta: &Path) -> Result<PathBuf, RefError>` (htsjdk's rule; a name with no
    FASTA extension behaves as the oracle's `no_fasta_ext` case shows)
  - `pub fn read_dict(path: &Path) -> Result<SequenceDictionary, RefError>`
  - `pub fn dictionary_from_sam_header(h: &sam::Header) -> SequenceDictionary`
  - `pub fn validate_dictionaries(name1: &str, d1: &SequenceDictionary, name2: &str, d2: &SequenceDictionary, require_superset: bool, check_contig_ordering: bool) -> Result<(), RefError>`
    (the `compareDictionaries` outcomes, with GATK's message text)
  - `reference::open_gatk(path: &Path) -> Result<Reference, RefError>`: requires the `.fai` and
    `.dict` (GATK's messages) and runs htsjdk's dictionary-against-index check;
    `Reference::dictionary()` then returns the `.dict`'s contigs.
  - New `RefError` variants: `MissingFai`, `MissingDict`, `DictIndexMismatch`,
    `IncompatibleDictionaries { message: String }`.

- [ ] **Step 1: Write failing tests.**
  - `dict_path`: `ref.fa`, `ref.fasta`, `ref.fa.gz` and `ref.fna` all map to `ref.dict`.
  - `read_dict` on `tests/fixtures/hc/ref.dict` gives the `.fai`'s names and lengths.
  - `validate_dictionaries`: one test per outcome (identical, no common contigs, unequal common
    contig, superset required and missing, common subset). The messages are those in Task 1's
    `.error` goldens.
  - `open_gatk`: each of Task 1's `no_dict`, `no_fai`, `dict_len` and `dict_order` inputs gives the
    variant whose message equals the golden's message line.
- [ ] **Step 2: Run them:** `cargo test -p rgatk-common --test dictionary`. Expected: FAIL (items
  not defined).
- [ ] **Step 3: Implement.** Port the logic from `SequenceDictionaryUtils.java` and htsjdk; parse
  the `.dict` with noodles' SAM header reader.
- [ ] **Step 4: Run them.** Expected: PASS. Also `cargo test -p rgatk-markdup`: unchanged and green.
- [ ] **Step 5: Commit:** `feat(common): .dict reader, GATK reference opening and dictionary validation`.

### Task 3: HaplotypeCaller opens references the GATK way

**Files:**
- Modify: `crates/rgatk-hc/src/run.rs:342-343`, `crates/rgatk-hc/src/reads.rs:150-219`,
  `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs:149`
- Test: `crates/rgatk/tests/hc_cli.rs` (or the file that runs the `tests/golden/hc/gvcf` error
  cases, following its pattern)

**Interfaces:**
- Consumes: `reference::open_gatk`, `dictionary_from_sam_header`, `validate_dictionaries` (Task 2).
- Produces: `ReadSource::open` validates the reads' dictionary against
  `reference.dictionary()`:
  - BAM: `validate_dictionaries("reference", …, "reads", …, false, false)`;
  - CRAM: the same with `require_superset = true`;
  - no `verify_header_md5s` call.

- [ ] **Step 1: Write failing tests.** One test per Task 1 case runs `rgatk HaplotypeCaller` with
  the case's arguments and asserts the golden's exit code and message. For `ok` and `bam_m5`, the
  records equal the golden `.vcf`. Add a test that `rgatk-hc-regions` refuses `no_dict` with the
  same message.
- [ ] **Step 2: Run them:** `cargo test -p rgatk --test hc_cli dict`. Expected: FAIL for
  `no_dict`, `no_fai` and `bam_m5` (today's behaviour differs).
- [ ] **Step 3: Implement** the three call sites.
- [ ] **Step 4: Run the whole workspace:** `cargo test --workspace --release`. Expected: PASS. Any
  test that built a reference without a `.dict` gains one; never weaken an assertion.
- [ ] **Step 5: Commit:** `feat(hc): reference .fai/.dict and dictionary checks exactly as GATK; no startup hashing`.

### Task 4: Exact values computed once in the activity math; gates and timing

**Files:**
- Modify: `crates/rgatk-hc/src/activity.rs:133-212`, `crates/rgatk-hc/src/gatk_math.rs:54-62, 195-244`
- Test: `crates/rgatk-hc/tests/gatk_math.rs`

**Interfaces:**
- Produces: no new public API. `calc_genotype_likelihoods_of_ref_vs_any` and
  `biallelic_non_ref_posterior` keep their signatures.

- [ ] **Step 1: Write the test.** `cached_constants_match_fresh_computation` checks, for ploidy
  1..=12, that every cached value is bitwise equal (`to_bits`) to the uncached expression:
  - `jmath::log10(k as f64)` for `k` in 0..=ploidy;
  - `-jmath::log10(3.0)`;
  - `log_to_log10(binomial_coefficient_log(p, n) + log_gamma(n + snp) + log_gamma(p - n + ref))`
    for each `n`.

  The existing `gatk_math.rs` and activity tests run unchanged.
- [ ] **Step 2: Implement the caches.**
  - Per-ploidy `log10(k)` tables.
  - `log10_one_third`, `log10_e` and `default_pseudocounts` computed once.
  - The per-`n` posterior term cached per ploidy, keeping the addition `gls[n] + term[n]` as one
    operation, in that order.
  - Hoist the `OnceLock` table lookups out of the element loop.
- [ ] **Step 3: Run:** `cargo test --workspace --release`. Expected: PASS, every golden unchanged.
- [ ] **Step 4: Gates on the Mac,** on an idle machine:
  - `scripts/gate/hc-gate-all.sh myh.chr20 ug10mb`, at its thread counts;
  - `scripts/gate/hc-gvcf-gate-all.sh` for its `myh.chr20` and `ug10mb` cases.

  Expected: every gate PASS (records identical to GATK).
- [ ] **Step 5: Timing.** Front end only, before (main 4b453f1) and after, two runs each:
  - ug10mb: `target/release/rgatk-hc-regions -R data/hc/regions/ref38/ref.fasta -I data/ug_chr20_10mb.sorted.bam --sample-ploidy 2 -L data/hc/regions/ug10mb/regions.bed`;
  - myh.chr20: `-R data/hc/ref37/hs37d5.fa -I ~/Downloads/MyHeritage_full_sequencing.cram --sample-ploidy 2 -L 20`.

  Record wall/user in the task report. Expected: at least 5 s less wall time on each.
- [ ] **Step 6: Commit:** `perf(hc): compute the activity math's exact constants once per ploidy`.
