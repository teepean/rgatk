# HaplotypeCaller Plan 5: threads with exact RNG order, `rgatk HaplotypeCaller`, whole-genome gate — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Ship `rgatk HaplotypeCaller` (also `gatk HaplotypeCaller` through the symlink) in normal mode: GATK-compatible flags, BGZF VCF + `.tbi`, any number of threads with records identical to one thread and to GATK 4.6.2.0, gated on the user's whole genome.

**Architecture:** Plan 4 runs everything on one thread. This plan (1) removes the per-event read copies that make the region stage heavy, (2) moves all work that does not read the upstream-deletion queue into the region stage, so the ordered stage only keeps the queue, finishes `*` events and draws the QD fix-ups, (3) pins GATK's one-locus read lookahead, (4) runs the region stage on a worker pool behind one sequential read/region thread, with the run's single `JavaRandom` shared through a barrier — the reader waits, before any downsampler draw, until the ordered stage has finished every region already handed out — so draws happen in GATK's exact order by construction (no speculation, no redo), (5) adds the output-file rules and the command line, and (6) runs the real-data gate at 1 and all threads, including the whole genome.

**Tech Stack:** Rust, `std::thread::scope` + `std::sync::{mpsc, Mutex, Condvar}`, clap (existing `cli_compat`), noodles 0.121 (BGZF, tabix), `rgatk-java`; GATK 4.6.2.0 jar through `scripts/oracle/gatk` as oracle.

**Spec:** `docs/superpowers/specs/2026-12-05-haplotypecaller-design.md` (Goals 1–6, "Random generator and parallelism", "The other cross-region state", "Verification and the accuracy gate"). Carry-forward from the plan-3/4 final reviews: memory note `rgatk-hc-carry-forward` (its items are restated in the tasks below; nothing else needs it).

## Global Constraints

- Truth: GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, GKL not loaded), normal mode, `GATK_XMX=16g` (12g while another JVM runs). GATK source: `reference/gatk` (Apache-2.0); htsjdk: `reference/htsjdk` (MIT); Picard: `reference/picard` (MIT) if present.
- **Every Rust file that ports GATK code starts with:** `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.` (every Java file it follows listed). htsjdk ports name htsjdk (MIT). Licence is GPL-3.0-or-later.
- **Never read OpenJDK source or jgrapht source.** Java behaviour comes only from `rgatk-java`, the Java SE API docs, black-box jshell tests against the oracle jar, or a clean-room spec written by a separate agent.
- Numeric code only through `rgatk_java::jmath`/`jformat` (Rust std float transcendentals are banned by `clippy.toml`); no FMA, no reassociation.
- **Records are identical for every thread count** (`--RGATK_THREADS`, default all cores), and identical to the plan-4 single-thread output: every existing golden (`region_golden`, `assembly_golden`, `vcf_golden`, `tests/regions.rs` handoff test) passes unchanged in every task.
- The run has exactly one `JavaRandom(GATK_RANDOM_SEED = 47382911)`; its draws (downsampler `nextInt`, QD fix-up `nextGaussian`) happen in GATK's order: a region's QD draws after region i+1 is loaded and before any later downsampler draw.
- GATK's hard failures become `HcError` variants, never panics; a panic on a worker is re-raised on the calling thread when its region's turn comes (as `rgatk-markdup`'s `par.rs` does).
- Private data: never commit anything from `~/Downloads` or `data/`; committed docs hold aggregate numbers only (no coordinates, read names, alleles or records from the user's data). The CRAM file name may appear.
- Shell safety: never `rm -rf` an unguarded variable path; `mktemp -d` dirs or the guarded `"${S:?}/${x:?}"` form; never retry a blocked command as written. Do not commit the untracked `resuumi.sh` or the file named `claude --dangerously-skip-permissions --resume …` in the repo root.
- Every task ends with `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo fmt --check`, and a commit ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- Machine: 10 cores, 32 GB. A GATK oracle job may be running in the background (whole genome, then UG chr20, under `data/hc/vcf/`); never kill it.

## Review Focus

1. **Thread-count dependence through the RNG:** a downsampled alignment start right after a region whose call has QD ≥ 35 (the `handoff` and `deep_qd` fixtures), many regions in flight, workers finishing out of order — every `vcf_golden` case at threads 1, 2, 3 and 8 and under injected worker delays (Task 4).
2. **Interrupted or failed runs:** an error in region k with regions k+1… already being worked on, Ctrl-C mid-run, an unwritable output directory — no partial `-O` file left behind, the earlier error wins, exit status as GATK/rgatk MarkDuplicates (Tasks 4–6).
3. **`*` events across a region boundary under threads:** the deferred path keeps the queue exact while the finished path runs ahead (`spandel` fixture at 8 threads; Task 2 unit tests).
4. **Command-line edge cases wgsextract-cli produces:** `-L` given several times and as BED / `.intervals` / `.list`, `--read-index` for a CRAM, `-O x.vcf.gz` vs `x.vcf` vs `x.bcf`, `--java-options`, `--native-pair-hmm-*` (accepted, ignored), `--tmp-dir`, non-default values of options rgatk does not reproduce (clear error naming the option) (Task 6).
5. **Memory on a whole genome:** the reorder buffer holding finished records only, reads shared by `Arc`, the reader bounded to `2 × threads` regions in flight — max RSS reported at 1 and 10 threads (Task 7).

---

### Task 1: Shared reads in the likelihood containers (no per-event deep copies)

**Files:** Modify `crates/rgatk-hc/src/{likelihoods.rs,read_likelihood_engine.rs,realign.rs,genotyping.rs,region_assembly.rs,assembler.rs,regions.rs,annotate/*.rs}` and their tests.

**Interfaces:**
- Produces: `AlleleLikelihoods<A>` holds `evidence: Vec<Arc<HcRead>>` and `filtered_evidence` of `Arc<HcRead>` (cloning a container never deep-copies a read); `marginalize` takes the evidence it should carry (`marginalize_with_evidence(&self, mapping, evidence: &[Arc<HcRead>])` or equivalent) so `genotype_region_events` no longer marginalizes and then `change_evidence(realigned.to_vec())`; `realign_reads_to_best_haplotype` returns `Vec<Arc<HcRead>>`; `add_evidence` dedups with a `HashSet` of evidence identity, keeping GATK's order (no quadratic scan); `EventCall.annotation_likelihoods` built only for events that become calls — expose it as a lazily built value or move its construction to where a call exists (Task 2 needs it in the region stage); `Reference::contig_bases` result moved into the contig's `Arc<[u8]>` without a second full copy; `TrimmedAssembly`/`RegionAssembly` drop `untrimmed.region_reads` once trimming has used them.

- [ ] **Step 1:** Before changing code, time `target/release/rgatk-hc-regions -R data/hc/ref37/hs37d5.fa -I ~/Downloads/MyHeritage_full_sequencing.cram -L 20 -O <mktemp dir>/a.vcf.gz` under `/usr/bin/time -l` (real, max RSS) and keep the VCF records as the reference output.
- [ ] **Step 2:** Add a test in `tests/read_likelihoods.rs`: `add_evidence` of 20,000 reads, half already present, finishes and keeps GATK's order (first occurrence order, existing reads not duplicated), and a test that a cloned `AlleleLikelihoods` shares its reads (`Arc::ptr_eq`).
- [ ] **Step 3:** Refactor. Every existing test and golden passes unchanged.
- [ ] **Step 4:** Re-run Step 1: records identical (`zcat | grep -v '^#' | cmp`), report real time and max RSS before/after in the task report. Commit `perf(hc): share reads across likelihood containers, no per-event copies`.

### Task 2: Region stage finishes every event that does not need the deletion queue

**Files:** Modify `crates/rgatk-hc/src/{call_region.rs,output_stage.rs,calling.rs,annotate/mod.rs,annotate/qual_by_depth.rs}`, `crates/rgatk-java/src/priority_queue.rs`; tests in `crates/rgatk-hc/tests/{calling.rs,annotate.rs}` and a new `crates/rgatk-hc/tests/stages.rs`.

**Interfaces:**
- Consumes: Task 1's containers.
- Produces:
  - `call_region::RegionCalls { records: Vec<PendingRecord> }` (event order) returned by `call_region(region, header, ploidy, options: AnnotationOptions) -> Result<RegionCalls, HcError>`.
  - `call_region::PendingRecord::{Finished(FinishedCall), Deferred(EventCall)}`. An event goes `Deferred` iff its merged alleles contain the span-deletion allele `*` (the only path where `calculateGenotypes` reads `upstreamDeletionsLoc`); otherwise the region stage runs `calculate_genotypes` with an empty queue, `annotate` and `reverse_trim_alleles`, and events that produce no call are dropped there.
  - `FinishedCall { vc: VariantContext /*annotated, trimmed; QD absent*/, deletion_sizes: Vec<i32> /*from the untrimmed call, as record_deletions computes*/, call_contig: usize, call_start: i32, qd: QdValue }` with `QdValue::{None /*-AX QualByDepth or QD not written*/, Fixed(f64) /*< 35, written as is*/, NeedsFixup /*≥ 35 or NaN: draw*/}`.
  - `UpstreamDeletions::record(contig: usize, start: i32, deletion_sizes: &[i32])` (the queue update of `record_deletions`, which becomes a wrapper over it).
  - `OutputStage { deletions: UpstreamDeletions }` (no `rng` field) with `emit_region(&mut self, calls: RegionCalls, ploidy, options, rng: &mut JavaRandom) -> Result<Vec<VariantContext>, HcError>`: in event order, a `Finished` record → `record(...)` then the QD value (drawing `fix_too_high_qd` for `NeedsFixup`) formatted and inserted as `annotate` does; a `Deferred` event → plan 4's path unchanged (`calculate_genotypes` with the live queue, `record_deletions`, `annotate` with `rng`, reverse trim).
  - `-AX QualByDepth`: no QD key, no draw, no scratch generator.
  - `JavaPriorityQueue<T>`'s comparator is `Box<dyn Fn(&T, &T) -> Ordering + Send + Sync>` so `OutputStage` is `Send`.

- [ ] **Step 1:** Failing tests in `tests/stages.rs`: for every `vcf_golden` case, `call_region` + `emit_region` give the plan-4 records (compare with `vcf_golden`'s expected files) and the same number of `next_gaussian` draws as plan 4 (count by comparing the generator state after the run: clone the plan-4 path's `JavaRandom` result from a fixed-seed run); a `Deferred` event in `spandel`; a hand case where a `Finished` deletion precedes a `Deferred` `*` event in the next region (kept) and one where the deletion call is dropped by QUAL (the `*` record vanishes); a `Finished` call with QD exactly 35.0 draws, 34.99 does not, NaN draws.
- [ ] **Step 2:** Implement; all goldens pass unchanged. Commit `refactor(hc): finish non-spanning events in the region stage; ordered stage keeps deletions and QD draws`.

### Task 3: GATK's one-locus read lookahead (`IntervalAlignmentContextIterator`)

**Files:** Modify `crates/rgatk-hc/src/{regions.rs,pileup.rs}`; extend `scripts/oracle/make-hc-region-fixtures.py` (existing fixtures byte-identical), `tests/fixtures/hc/vcf_cases.tsv`, `tests/golden/hc/vcf/`, `crates/rgatk-hc/tests/{regions.rs,vcf_golden.rs}`.

**Interfaces:**
- Consumes: plan 2's `LocusIterator`/`ReadPipeline`, plan 4's handoff test.
- Produces: `run_shard` pulls reads exactly when GATK's `AssemblyRegionIterator` → `IntervalAlignmentContextIterator` → `LocusIteratorByState` chain does, including any one-locus lookahead, so that every downsampler draw happens before or after a region's QD draws as in GATK. If the source shows GATK pulls no earlier than rgatk does now, the task delivers only the fixture and the test, and the report says so with the GATK file:line evidence.

- [ ] **Step 1:** Read `reference/gatk` `IntervalAlignmentContextIterator`, `IntervalOverlappingIterator`/`ShardBoundary` as `AssemblyRegionIterator` uses them, and `LocusIteratorByState.hasNext/next` (Apache-2.0 sources). Write in the report, with file:line, at which locus GATK has pulled which reads when `AssemblyRegionIterator.next()` returns region i (region i+1 loaded).
- [ ] **Step 2:** Fixture `lookahead` (synthetic, committed): a QD ≥ 35 call in region i and a start with ≥ 52 reads placed at the locus where GATK's and rgatk's pull points differ (use `rgatk-hc-regions --region-reads-out` and `--downsample-events-out` to place it), plus a second QD ≥ 35 call in region i+1 so the draw order shows in two QD values. Golden from `make-hc-vcf-cases.sh` (GATK). A GATK-free test in `tests/regions.rs` records the sequence of (draw kind, region index) and asserts the order the Step-1 analysis predicts.
- [ ] **Step 3:** Port the pull timing if it differs; the new golden and every existing one pass. Commit `fix(hc): pull reads with GATK's locus lookahead` (or `test(hc): pin GATK's read pull point` when nothing changed).

### Task 4: Parallel region stage with the shared random generator

**Files:** Create `crates/rgatk-hc/src/{run.rs,par.rs}`; Modify `crates/rgatk-hc/src/{regions.rs,downsample.rs,lib.rs,error.rs,bin/rgatk-hc-regions.rs}`, `crates/rgatk-hc/tests/vcf_golden.rs`; Create `crates/rgatk-hc/tests/threads.rs`. Move `Threads` (`crates/rgatk-markdup/src/threads.rs`) and the cancel flag (`crates/rgatk-markdup/src/cancel.rs`, without its `MarkDupError` methods) to `crates/rgatk-common`; `rgatk-markdup` re-exports them (`pub use`) so its code and tests are unchanged.

**Interfaces:**
- Consumes: Task 2's `call_region`/`RegionCalls`/`OutputStage::emit_region`; Task 3's `find_regions`.
- Produces:
  - `regions::RunRandom` — what the downsampler draws through: `trait RunRandom { fn next_int_bounded(&mut self, bound: i32) -> i32; }`, implemented by `JavaRandom` (serial path) and by `par::SharedRandom`'s reader handle. `find_regions`/`PositionalDownsampler::submit` take `&mut dyn RunRandom`; the `RegionSink` receives a region index (`u64`, traversal order) instead of `&mut JavaRandom`.
  - `par::SharedRandom { state: Mutex<(JavaRandom, u64 /*regions finished by the ordered stage*/)>, cv: Condvar }`: the reader handle's draw waits until `finished == regions_handed_out` (count kept by the handle as the sink is called), then draws under the lock; the ordered stage, for region k, locks, runs `emit_region` with the generator, sets `finished = k + 1`, notifies. Waits also wake on cancel/error so no thread blocks forever.
  - `run::HcRunConfig { reference: PathBuf, input: PathBuf, read_index: Option<PathBuf>, intervals: Vec<String>, ploidy: usize, output: PathBuf, annotations: AnnotationOptions, command_line: String, threads: Threads, cancel: CancelFlag }` and `run::run_haplotype_caller(config: &HcRunConfig) -> Result<HcRunSummary { regions, active, records, downsampled_starts }, HcError>`: one reader thread (`find_regions`), `threads` workers (`call_region`), the calling thread reordering by region index and running `OutputStage::emit_region` + `VcfWriter::write`; at most `2 × threads` regions read but not yet emitted; `threads = 1` runs everything on the calling thread with a plain `JavaRandom` (no threads started). First error in region order wins; threads stopped and joined before returning.
  - `rgatk-hc-regions -O` and `vcf_golden` call `run_haplotype_caller`; `rgatk-hc-regions` gains `--threads N` (default 1); its debug outputs (`--debug-assembly-region-state`, `--haplotypes-out`, `--assembly-region-out`, `--region-reads-out`) run only at 1 thread (error otherwise), which keeps `HC_<n>` numbering ordered.
  - A test-only hook to delay workers: `run::run_with_region_stage(config, stage: impl Fn(&AssemblyRegion) -> Result<RegionCalls, HcError> + Sync)` used by `tests/threads.rs`.

- [ ] **Step 1:** Failing tests in `tests/threads.rs`: every `vcf_golden` case at threads 2, 3 and 8 equals its golden; the `handoff`, `deep_qd`, `spandel` and `lookahead` cases at 8 threads with a region stage that sleeps a pseudo-random 0–3 ms per region (XorShift64 seeded per run, 20 seeds) equal the golden; an error injected in region 5 of a case with ≥ 20 regions returns that error (not a later one) at 8 threads, with no thread left running; a panic injected in a worker is re-raised with its message.
- [ ] **Step 2:** Implement; `vcf_golden` runs each case at threads 1 and 4. Commit `feat(hc): parallel region stage with the shared random generator in GATK order`.
- [ ] **Step 3:** Time chr20 (Task 1 Step 1 command plus `--threads 10`, release build): records identical to 1 thread; report real time, user time and max RSS at 1, 2, 4 and 10 threads in the task report.

### Task 5: Output files as GATK writes them

**Files:** Modify `crates/rgatk-hc/src/{vcf_out.rs,run.rs,error.rs}`, `crates/rgatk-hc/tests/vcf_out.rs`, `tests/fixtures/hc/vcf_cases.tsv`, `crates/rgatk-hc/tests/vcf_golden.rs`, `scripts/oracle/make-hc-vcf-cases.sh`.

**Interfaces:**
- Produces:
  - Output type from the `-O` name as htsjdk's `VariantContextWriterBuilder` decides it (check `reference/htsjdk` `VariantContextWriterBuilder.determineOutputTypeFromFile` and `FileExtensions`): a block-compressed extension (`.gz`, `.gzip`, `.bgz`, `.bgzf`) → BGZF VCF with `.tbi` (`<output>.tbi`); `.bcf` → `HcError::Usage("BCF output is not supported by rgatk; use .vcf or .vcf.gz")`; anything else → plain VCF text.
  - `--create-output-variant-index` (default true): BGZF → `.tbi`; plain VCF → no index file. Ruling recorded in the README: GATK writes a Tribble `.idx` for plain `.vcf`; rgatk does not (wgsextract-cli writes `.vcf.gz`).
  - Temp file then rename: the VCF and its index are written to hidden temp files beside the output (`.<name>.XXXXXX.tmp`) and renamed into place only after the run succeeded (index renamed first, VCF last); on error, cancel or panic they are removed. An existing output is replaced only on success.
  - `##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="<command_line>",Version="rgatk <version>",Date="<date>">` written where plan 4 placed it (after the last `##FORMAT`, before the first `##INFO`), the date in GATK's format (`java.util.Date.toString()`, e.g. `Tue Dec 10 12:34:56 EET 2026`, local zone abbreviation); omitted when `command_line` is empty (goldens).
  - `vcf_cases.tsv` `expect` column value `fail:<substring>`: the run must return an error whose message contains `<substring>` and leave no output file; GATK must fail on the same input (`make-hc-vcf-cases.sh` checks GATK's non-zero exit). Cases: two samples in the read groups; `-L` on a contig missing from the reads; a reads contig missing from the reference.

- [ ] **Step 1:** Failing tests: each extension's file type (BGZF readable by noodles with a `.tbi`; plain text); `.bcf` error; output left untouched and no temp files left when the run fails after records were written (inject an error via `run_with_region_stage`); the three `fail:` cases; `##GATKCommandLine` position and format (date regex).
- [ ] **Step 2:** Implement. Commit `feat(hc): output types, temp-then-rename and failure goldens`.

### Task 6: `rgatk HaplotypeCaller` command line

**Files:** Create `crates/rgatk/src/{hc_cmd.rs,hc_options.rs}`, `tests/fixtures/cli/hc-help.txt`; Modify `crates/rgatk/src/{main.rs,cli_compat.rs}`, `crates/rgatk/Cargo.toml`, `scripts/oracle/make-cli-spellings.sh`, `tests/fixtures/cli/spellings.tsv`, `crates/rgatk/tests/` (new `hc_cli.rs`), `README.md` (usage section).

**Interfaces:**
- Consumes: Task 4/5 `run_haplotype_caller`, `HcRunConfig`; `cli_compat` (`split_tool`, `normalize`, `reject_non_defaults`, `option_tokens`, `OptionSpec`/classes as in `markdup_options.rs`).
- Produces: `TOOLS = ["MarkDuplicates", "HaplotypeCaller"]`; `hc_options::HC_OPTIONS: &[OptionSpec]` covering every option of `gatk HaplotypeCaller --help` (captured into `tests/fixtures/cli/hc-help.txt` from the oracle; a test checks the table against it as `table_covers_gatk_help` does for MarkDuplicates) with classes:
  - `Implemented`: `--reference/-R`, `--input/-I` (exactly one), `--read-index` (one), `--output/-O`, `--intervals/-L` (repeatable; BED, `.intervals`, `.list`/`.interval_list` lines, `contig[:start-end]`, as `parse_intervals` supports — extend it for `.list` if missing), `--sample-ploidy/-ploidy`, `--annotations-to-exclude/-AX` (only `QualByDepth`; any other value a usage error), `--create-output-variant-index`.
  - `NoEffect`: `--tmp-dir`, `--native-pair-hmm-threads`, `--native-pair-hmm-use-double-precision`, `--verbosity`, `--QUIET`, `--use-jdk-deflater`, `--use-jdk-inflater`, `--read-validation-stringency` (accepted values only), `--seconds-between-progress-updates`. `--add-output-vcf-command-line` is `Implemented` (false omits the `##GATKCommandLine` line).
  - `RejectedUnlessDefault`: everything else (including `-ERC`, `--flow-mode`, `-bamout`, `--dbsnp`, `--alleles`, the `--smith-waterman-*` options, `--max-reads-per-alignment-start`, `--min-base-quality-score`, `-A`).
  - `Rgatk`: `--RGATK_THREADS` (default all cores; not in the recorded command line).
  `hc_cmd::main(args, command_line) -> ExitCode`: builds `HcRunConfig`, installs the Ctrl-C handler as `markdup_cmd` does (exit 130, temp files removed), prints errors as `rgatk HaplotypeCaller: <error>` with exit status 1 (usage errors 2), and a one-line summary on stderr.

- [ ] **Step 1:** Capture `scripts/oracle/gatk HaplotypeCaller --help` into `hc-help.txt`. Failing tests in `crates/rgatk/tests/hc_cli.rs` running the built binary: the `vcf_golden` `synthetic` case through `rgatk HaplotypeCaller -R … -I … -O x.vcf` and through a `gatk` symlink equals the golden (header compared without `##GATKCommandLine`); the full wgsextract-cli argument set from the spec ("What wgsextract-cli passes") with `--java-options '-Xmx4g'`, `--tmp-dir`, both `--native-pair-hmm-*` flags, two `-L` files and `--read-index` on the committed CRAM fixture; `--arguments_file`; `-ERC GVCF` → exit 2 naming `--emit-ref-confidence`; `-AX FisherStrand` → exit 2; unknown option → exit 2; `--RGATK_THREADS 3` gives the same bytes as `--RGATK_THREADS 1` and is absent from `##GATKCommandLine`; `--version`/`--help`.
- [ ] **Step 2:** Implement; extend `make-cli-spellings.sh`/`spellings.tsv` with HaplotypeCaller rows (long/short/`=` forms as GATK accepts them, verified against the oracle) and their test. Commit `feat(rgatk): HaplotypeCaller command (normal mode)`.

### Task 7: Real-data gate at 1 and all threads, whole genome, timings, results

**Files:** Modify `scripts/gate/hc-vcf.sh` (rgatk side runs `target/release/rgatk HaplotypeCaller` with `RGATK_THREADS` from the environment, default 1, and output files named `rgatk.t<N>.vcf.gz`); Create `scripts/gate/hc-gate-all.sh`, `docs/superpowers/results/2026-12-hc-threads-gate.md`; Modify `README.md` (Status, Benchmarks, usage, the `.idx` and BCF rulings).

**Interfaces:**
- Consumes: everything above; GATK outputs already in `data/hc/vcf/{myh.chr20,myh.xnonpar,myh.xpar,ug10mb}` (reused, `gatk.cmd` must match) and the background oracle runs `data/hc/vcf/myh.wg` (user CRAM, whole genome, ploidy 2, no `-L`) and `data/hc/vcf/ug.chr20` (`data/ug_chr20.sorted.bam`, GRCh38, `-L chr20`).

- [ ] **Step 1:** `hc-gate-all.sh` runs the gate for: user chr20 at threads 1, 2, 3, 10; X non-PAR ploidy 1 and X PAR ploidy 2 at 10; UG 10 Mb at 1 and 10; UG chr20 full at 1, 2, 3, 10; whole genome at 1 and 10. Each prints `GATE PASS`; records at every thread count are byte-identical to threads 1 (`cmp` on the record lines). Any difference is debugged to its cause and fixed before the task completes; none is accepted without the user.
- [ ] **Step 2:** Timings on an idle machine (no other JVM or build running): GATK chr20 alone (one JVM, `GATK_XMX=16g`) and rgatk chr20 at 1 and 10 threads, each under `/usr/bin/time -l` (real, max RSS); for the whole genome and UG chr20, GATK's time from its gate run (note whether another job was running) and rgatk at 1 and 10 threads.
- [ ] **Step 3:** Results doc (cases, PASS lines, record counts — aggregate only — timings, memory, the downsampled-start count, known differences: none) and README Status/Benchmarks/usage. Commit `test(hc): real-data gate at all thread counts and the whole genome`.
