# HaplotypeCaller Plan 2: reads, pileups, activity and assembly regions — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Reproduce, record for record, the assembly regions GATK 4.6.2.0 HaplotypeCaller (normal mode, macOS arm64) cuts from a BAM/CRAM — each region's span, active flag and read count — gated against GATK's own `--assembly-region-out` and its DEBUG "Processing assembly region" log lines.

**Architecture:** New crate `crates/rgatk-hc` (the HaplotypeCaller engine; later plans add assembly, PairHMM, genotyping, VCF). This plan builds its sequential front end: `-L` intervals → per-contig indexed read query → IUPAC transformer → read filters → positional downsampler (shared `JavaRandom`) → locus pileups → `isActive` (ref-vs-any model) → band-pass activity profile → assembly regions with their reads. A developer binary `rgatk-hc-regions` writes GATK's region file and a per-region read-count TSV for the gate. The FASTA/`M5` code moves from `rgatk-markdup` into a new shared crate `rgatk-common`. The real `HaplotypeCaller` CLI and multithreading come in plan 5.

**Tech Stack:** Rust, noodles 0.121 (BAM/CRAM/FASTA/BAI/CRAI), `rgatk-java` (jmath, random, commons_math, jformat), GATK 4.6.2.0 jar as oracle.

**Spec:** `docs/superpowers/specs/2026-12-05-haplotypecaller-design.md` ("Read pipeline (sequential)"). Recon (leads, verify against source): `docs/superpowers/research/2026-12-05-haplotypecaller/walker-and-determinism.md` §1–2 (written for flow mode; normal-mode deltas in `normal-mode-pairhmm.md` §3–4).

## Global Constraints

- Truth: GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, GKL not loaded), normal mode (no `--flow-mode`), `GATK_XMX=16g`.
- GATK source to port: `reference/gatk` (tag 4.6.2.0, Apache-2.0); htsjdk 4.2.0 (`reference/htsjdk`, MIT). **Every Rust file that ports GATK code starts with:** `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.` (list each Java source file). Files porting htsjdk name htsjdk (MIT). **Never read OpenJDK source**; Java behaviour comes only from `rgatk-java` (jmath for `Math.*`, `JavaRandom`, `commons_math`, `jformat`, `hash_order`), or a new clean-room spec written by a separate agent.
- The workspace `clippy.toml` bans Rust float methods that differ from Java; numeric code uses `rgatk_java::jmath` (`log10`, `pow`, `exp`, `round`, `max`, `min`), no FMA, same operation order as the Java source.
- Normal-mode values: MQ filter ≥ 20; `--mbq` (min base quality) 10; activity ploidy `max(2, --sample-ploidy)`; region min 50, max 300, padding 100; active-probability threshold 0.002; band-pass sigma 17.0, max filter size 50; positional downsampler 50 reads per alignment start; `GATK_RANDOM_SEED` 47382911 (one `JavaRandom` for the whole run, passed in by the caller — plan 5 interleaves it with QD draws).
- An index is required (`.bai`/`.csi` beside a BAM, `.crai` beside a CRAM, or `--read-index`), as GATK requires; a clear error otherwise.
- Private data: never commit anything from `~/Downloads` or `data/`; results docs hold aggregate numbers only.
- Shell safety: never `rm -rf` an unguarded variable path; `mktemp -d` dirs or the guarded `"${S:?}/${x:?}"` form; never retry a blocked command as written.
- Every task ends with `cargo test --workspace`, `cargo clippy --workspace --all-targets -- -D warnings`, `cargo fmt --check`, and a commit ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.

## Review Focus

1. **Contig ends**: kernel spreading beyond `[1, contigLen]`, padded spans clipped at contig ends, a region ending exactly at the contig end, contigs with no reads (still every locus evaluated, regions emitted inactive). Fixture contigs end inside an active run.
2. **`-L` edge cases**: abutting and overlapping intervals merge (GATK `ALL` rule), a gap between intervals forces region conversion, intervals on several contigs in dictionary order, an interval past the contig end is an error as in GATK, BED (0-based) vs `.intervals` (1-based) off-by-one.
3. **Malformed reads**: SEQ `*`, QUAL `*`, `N` CIGAR, read length ≠ CIGAR length, lowercase and IUPAC bases (become `N`), an invalid base byte (GATK exits with an error — rgatk must fail too, not skip).
4. **Index problems**: missing index, CRAM without `.crai`, `--read-index` pointing at a stale/wrong index → clear error, never silent wrong output.
5. **Dense start groups**: more than 50 reads at one start in a fixture placed before any variant call (so no QD draw precedes it) — exact reservoir order; every downsampling event recorded for plan 5.

---

### Task 1: `rgatk-common` crate with the shared FASTA/`M5` code

**Files:** Create `crates/rgatk-common/{Cargo.toml,src/lib.rs,src/reference.rs,src/error.rs}`; Modify `crates/rgatk-markdup/src/{reference.rs,error.rs,lib.rs}` and its callers, `Cargo.toml` (workspace member is automatic via `crates/*`).

**Interfaces:**
- Produces: `rgatk_common::reference::{Reference, open(path: &Path) -> Result<Reference, RefError>, check_path(path: &Path) -> Result<(), RefError>}` with the same methods markdup uses today (`new_repository`, `verify_header_md5s`, `add_missing_md5s`), plus `Reference::contig_bases(&self, name: &str) -> Result<Vec<u8>, RefError>` returning the contig as GATK's default `CachingIndexedFastaSequenceFile` presents it (upper-cased, IUPAC codes other than ACGTN turned into `N` — verify in `reference/gatk/src/main/java/org/broadinstitute/hellbender/utils/fasta/CachingIndexedFastaSequenceFile.java`), and `Reference::contig_len(&self, name: &str) -> Option<u64>`. `RefError` is a `thiserror` enum; markdup converts it with `From<RefError> for MarkDupError` keeping every existing message text.

- [ ] **Step 1:** Unit tests for `contig_bases` (lowercase and IUPAC in a temp FASTA → upper-case and `N`), `contig_len`.
- [ ] **Step 2:** Move the code (history-preserving `git mv` of `reference.rs` then edit), make markdup use it. All markdup/rgatk tests pass unchanged (messages identical).
- [ ] **Step 3:** Commit `refactor: move FASTA and M5 checks into rgatk-common`.

### Task 2: `rgatk-hc` crate and `-L` intervals

**Files:** Create `crates/rgatk-hc/{Cargo.toml,src/lib.rs,src/intervals.rs}`, `crates/rgatk-hc/tests/intervals.rs`.

**Interfaces:**
- Produces: `pub struct Interval { pub contig: usize, pub start: i32, pub end: i32 }` (1-based closed, `contig` = index in the reference sequence dictionary); `pub fn parse_intervals(args: &[String], dict: &[(String, u64)]) -> Result<Vec<Interval>, HcError>` — each arg is a file (`.bed` 0-based half-open; `.list`/`.intervals`/other text = one `contig`, `contig:start`, `contig:start-end` per line, `@` header lines of Picard `.interval_list` with its 1-based `contig start end strand name` rows) or a literal interval string; result sorted in dictionary order, overlapping **and abutting** intervals merged (GATK `UNION` + `IntervalMergingRule.ALL`), validated against contig lengths with GATK's error behaviour (`reference/gatk/.../utils/IntervalUtils.java`, `GenomeLocParser`). `pub fn whole_contigs(dict) -> Vec<Interval>` for no `-L`. `pub fn padded(intervals_on_contig: &[Interval], pad: i32, contig_len: i32) -> Vec<Interval>` (padded, merged, clipped). `pub enum HcError` (thiserror).

- [ ] **Step 1:** Tests: BED vs `.intervals` same region give equal `Interval`s; abutting `1-100`,`101-200` merge; overlap merge; two contigs sorted by dictionary not input order; `contig` alone = whole contig; end past contig length → `Err` naming the interval; empty file → `Err` as GATK (check GATK's behaviour for an empty interval file and match it); `padded` clips at 1 and contig end.
- [ ] **Step 2:** Implement, porting the parsing rules from GATK's `IntervalUtils`/`IntervalArgumentCollection` defaults; commit `feat(hc): -L interval parsing and merging as GATK`.

### Task 3: GATK numeric helpers for activity, with JVM fixtures

**Files:** Create `crates/rgatk-hc/src/gatk_math.rs`, `scripts/oracle/hc-fixtures.jsh`, `crates/rgatk-hc/tests/gatk_math.rs`, `crates/rgatk-hc/tests/data/gatk_math*.tsv`.

**Interfaces:**
- Produces (each bit-identical to the named GATK 4.6.2.0 static method):
  - `qual_to_prob_log10(q: u8) -> f64`, `qual_to_error_prob_log10(q: u8) -> f64` (`QualityUtils` caches), `approximate_log10_sum_log10(a: f64, b: f64) -> f64` (`MathUtils`, Jacobian table `cache[k] = log10(1 + 10^(-k·1e-4))`, k ≤ 80000, `fastRound`, `diff < 8.0` rule, `-inf` handling), `normal_distribution(mean: f64, sd: f64, x: f64) -> f64` (`MathUtils.normalDistribution`), `log10_one_third` constant as GATK computes it;
  - `struct RunningAverage` (`MathUtils.RunningAverage`: `add`, `mean`, Welford order);
  - `biallelic_non_ref_posterior(gls: &[f64], ploidy: usize) -> f64` = `AlleleFrequencyCalculator.calculateSingleSampleBiallelicNonRefPosterior(gls, true)` with the default calculator pseudocounts (heterozygosity 0.001, sd 0.01 → ref 10, snp 0.01; check `makeCalculator`);
  - `pls_from_log10(gls: &[f64]) -> Vec<i32>` and back `gls_from_pls(&[i32]) -> Vec<f64>` (htsjdk `GenotypeLikelihoods.fromLog10Likelihoods(..).getAsPLs()` / `getAsVector()`).
- Consumes: `rgatk_java::{jmath, commons_math::{combinatorics::binomial_coefficient_log, gamma::log_gamma}}`.

- [ ] **Step 1:** `hc-fixtures.jsh` (header with run command, class path = GATK jar, US locale) calls the real GATK/htsjdk static methods on grids: all q 0–255; `approximateLog10SumLog10` on 200,000 generated pairs incl. `-inf`, equal values, diffs around 8.0 and table edges; `normalDistribution(50,17,i)` i 0–100 plus random; RunningAverage sequences; biallelic posterior for ploidy 1–4 over generated PL vectors; PL round trip. Writes `crates/rgatk-hc/tests/data/gatk_math*.tsv` (≤ 1 MB; digests beyond, using the `rgatk-java` test harness approach).
- [ ] **Step 2:** Failing tests, then implement; commit `feat(hc): GATK quality, log-sum, normal and AF-posterior helpers, JVM-exact`.

### Task 4: Read pipeline — query, transformer, filters, downsampler

**Files:** Create `crates/rgatk-hc/src/{reads.rs,filters.rs,downsample.rs}`, `crates/rgatk-hc/tests/reads.rs`, small fixtures under `tests/fixtures/hc/` (SAM + `ref.fa`; BAM/CRAM and indexes made by the test or the Task 7 script — decide and document).

**Interfaces:**
- Produces: `pub struct HcRead { pub name: Vec<u8>, pub flags: u16, pub contig: usize, pub start: i32, pub end: i32, pub cigar: Vec<(CigarOp, u32)>, pub bases: Vec<u8>, pub quals: Vec<u8>, pub mapq: u8, pub mate_contig: Option<usize>, pub mate_start: Option<i32>, pub template_len: i32, pub data: noodles::sam::alignment::record_buf::Data }` (1-based closed alignment span; `CigarOp` re-exported from noodles); `pub struct ReadSource` opened with `ReadSource::open(input: &Path, read_index: Option<&Path>, reference: &Reference) -> Result<ReadSource, HcError>` (BAM/CRAM by magic; index required; `@SQ` `M5` checked with `verify_header_md5s`), `pub fn header(&self) -> &sam::Header`, `pub fn query(&mut self, contig: usize, padded: &[Interval]) -> Result<impl Iterator<Item = Result<HcRead, HcError>> + '_, HcError>` (each read once, coordinate order, overlap by alignment span, as htsjdk `queryOverlapping` with optimised intervals);
  `pub fn iupac_transform(read: &mut HcRead) -> Result<(), HcError>` (GATK `IUPACReadTransformer(strict)`; error on invalid bytes);
  `pub fn passes_hc_filters(read: &HcRead, header: &sam::Header) -> bool` (the 9 HC default filters with normal-mode MQ 20, in GATK order: `HaplotypeCallerEngine.makeStandardHCReadFilters`, `WellformedReadFilter`);
  `pub struct PositionalDownsampler` with `new(max_per_start: usize)`, `submit(&mut self, read: HcRead, rng: &mut JavaRandom)`, `drain_ready(&mut self) -> impl Iterator<Item = HcRead>`, `finish(&mut self)`, and `events(&self) -> &[DownsampleEvent]` where `DownsampleEvent { contig: usize, start: i32, reads_seen: usize, draws: usize }` (GATK `PositionalDownsampler` + `ReservoirDownsampler`: slot order output, one `nextInt(t)` per read beyond 50).

- [ ] **Step 1:** Fixture SAMs + tests: each filter rejects its case (MQ 19 vs 20, MQ 255, unmapped, secondary, dup, QC-fail, zero ref length, bad CIGAR, no RG, SEQ/QUAL `*`, length mismatch, `N` op) and supplementary passes; IUPAC → `N`, lowercase → upper (check GATK), invalid byte → `Err`; query returns overlapping reads once across two padded intervals; 60 reads at one start → 50 kept in Java reservoir order with a seeded `JavaRandom` (expected order computed in the test from `JavaRandom` exactly as GATK's algorithm, plus confirmed by the Task 7 GATK golden).
- [ ] **Step 2:** Implement; commit `feat(hc): read query, IUPAC transform, HC read filters, positional downsampler`.

### Task 5: Pileups and `isActive`

**Files:** Create `crates/rgatk-hc/src/{pileup.rs,activity.rs}`, `crates/rgatk-hc/tests/activity.rs`.

**Interfaces:**
- Produces: `pub struct PileupElement { pub read: usize, pub offset: usize, pub base: u8, pub qual: u8, pub is_deletion: bool, pub before_deletion: bool, pub after_deletion: bool, pub before_insertion: bool, pub after_insertion: bool, pub next_to_soft_clip: bool }`; `pub struct LocusIterator` over reads in arrival order producing, for every locus of the given unpadded intervals (empty pileups included), `(pos: i32, elements: Vec<PileupElement>)` with GATK `LocusIteratorByState` semantics (deletions included, soft clips excluded, `isBaseInsideAdaptor` drop for reads with a defined fragment); `pub enum ActivityKind { Normal, HighQualitySoftClips(f64) }`, `pub struct ActivityState { pub pos: i32, pub prob: f64, pub kind: ActivityKind }`; `pub fn is_active(pileup: &[PileupElement], reads: &[HcRead], ref_base: u8, sample_ploidy: usize, mbq: u8) -> ActivityState` (`HaplotypeCallerEngine.isActive` + `ReferenceConfidenceModel.calcGenotypeLikelihoodsOfRefVsAny`: normal-mode skip rule `qual <= mbq && !deletion`, deletion qual 30, alt-before-assembly test, per-element sums in pileup order, `- readCount·log10(ploidy)`, PL quantisation, `biallelic_non_ref_posterior`, HQ soft-clip running average with `countHighQualitySoftClips(read, 28)` and the > 6.0 rule).

- [ ] **Step 1:** Tests: hand-built pileups (all-ref → 0; one alt at high qual; deletion; insertion neighbour; soft-clip neighbour; ploidy 1 behaves as 2; ploidy 3 differs; empty → 0), with expected values from a jsh section calling GATK's `ReferenceConfidenceModel`/`AlleleFrequencyCalculator` where constructible, otherwise from the Task 7 region gate (state which in the test).
- [ ] **Step 2:** Implement; commit `feat(hc): locus pileups and isActive ref-vs-any model`.

### Task 6: Activity profile, region cutting, region reads, region outputs

**Files:** Create `crates/rgatk-hc/src/{profile.rs,regions.rs,region_out.rs}`, `crates/rgatk-hc/src/bin/rgatk-hc-regions.rs`, `crates/rgatk-hc/tests/regions.rs`.

**Interfaces:**
- Produces: `pub struct BandPassActivityProfile` (GATK `BandPassActivityProfile` + `ActivityProfile`: kernel from `normal_distribution(50, 17, i)` normalised, filter size from the ≥ 1e-5 rule, propagation 100, HQ-soft-clip expansion and its re-centring quirk, contributions summed in arrival order, `pop_ready(force: bool, max_region: i32, min_region: i32) -> Vec<RegionSpan>`, cut at the lowest strict local minimum scanning 299 → 49); `pub struct RegionSpan { pub contig: usize, pub start: i32, pub end: i32, pub active: bool }`; `pub struct AssemblyRegion { pub span: RegionSpan, pub padded_start: i32, pub padded_end: i32, pub reads: Vec<std::sync::Arc<HcRead>> }`; `pub fn find_regions(source: &mut ReadSource, reference: &Reference, intervals: &[Interval], sample_ploidy: usize, rng: &mut JavaRandom, sink: &mut dyn FnMut(AssemblyRegion) -> Result<(), HcError>) -> Result<RegionRunStats, HcError>` — the `AssemblyRegionIterator` driver (one shard per contig with all its intervals, `forceConversion` at interval gaps and contig end, region ready only after the locus passes its padded end, region reads = previous region's overlapping reads then cached reads up to the padded end, in arrival order); `RegionRunStats { regions: usize, active: usize, downsample_events: Vec<DownsampleEvent> }`; `region_out::write_igv_header(w)`, `region_out::write_igv_rows(w, &AssemblyRegion)` (exactly `AssemblyRegionWalker.writeAssemblyRegion` + `IGVUtils`: `#track graphType=line`, header `Chromosome\tStart\tEnd\tFeature\tAssemblyRegions`, an `end-marker` row then a `size=N` row with `%.5f` of 0.0 / 1.0 / -1.0 via `rgatk_java::jformat::format_fixed`); `region_out::write_reads_row(w, &AssemblyRegion)` → `contig:start-end\tisActive\tnumReads` (GATK's DEBUG line fields).
- Dev binary `rgatk-hc-regions -R ref -I in [--read-index idx] [-L x]... [--sample-ploidy N] --assembly-region-out regions.igv --region-reads-out regions.tsv` (no VCF; rgatk-only developer tool for the gates; plan 5 builds the real CLI).

- [ ] **Step 1:** Tests: profile with a single spike (kernel spread, contig-end clipping), region > 300 cut at the minimum, no minimum → cut at 300, `-L` gap forces conversion, inactive/active alternation, HQ soft-clip quirk, IGV text for a known region list byte-exact.
- [ ] **Step 2:** Implement; commit `feat(hc): band-pass activity profile, assembly regions and region outputs`.

### Task 7: Oracle cases, the region gate and results

**Files:** Create `tests/fixtures/hc/` (ref.fa + SAM fixtures from Tasks 4–6, `cases.tsv`), `scripts/oracle/make-hc-region-cases.sh`, `tests/golden/hc/regions/` (GATK outputs), `crates/rgatk-hc/tests/region_golden.rs`, `scripts/gate/hc-regions.sh`, `docs/superpowers/results/2026-12-hc-regions.md`.

- [ ] **Step 1:** `make-hc-region-cases.sh` runs `scripts/oracle/gatk HaplotypeCaller -R ref -I in -O <tmp>.vcf.gz --sample-ploidy N [-L …] --assembly-region-out <case>.igv --verbosity DEBUG` per case and stores `<case>.igv` and `<case>.regions.tsv` (parsed from `Processing assembly region at <contig>:<s>-<e> isActive: <b> numReads: <n>`). Cases: every fixture × ploidy {1,2,3}; BED and `.intervals` `-L` with a gap, abutting intervals and two contigs; a dense start group (> 50 at one start, before any variant); paired reads with short fragments (adaptor rule); IUPAC/lowercase reads and reference; an invalid-base read (expected non-zero exit, both); CRAM input with `.crai`; missing index (GATK's exit code and rgatk's error).
- [ ] **Step 2:** `region_golden.rs` runs `find_regions` on every case and requires byte-identical `.igv` and identical `.regions.tsv` (and matching failure for error cases).
- [ ] **Step 3:** `scripts/gate/hc-regions.sh INPUT REF [ploidy] [-L …] [OUTDIR]` runs GATK and `rgatk-hc-regions` on real data (GATK `GATK_XMX=16g`), compares both files, prints `GATE PASS`/`GATE FAIL` with the first differing region, and reports downsampling events. Run it on: the user CRAM chr20 ploidy 2 (`-L 20`, hs37d5 via `data/hc/ref37/`); the user CRAM X with wgsextract-style BED partitions (non-PAR X ploidy 1, rest ploidy 2 — make the BED from GRCh37 PAR coordinates); `data/ug_chr20_10mb.sorted.bam` (index it into `data/`) on GRCh38 chr20:1-10,000,000. All must pass; any difference downstream of a downsampling event whose RNG state could have been moved by an earlier QD draw is listed (not fixed) for plan 5.
- [ ] **Step 4:** Results doc: cases, gate results, timings (rgatk single-threaded vs the GATK run), downsampling-event counts, known differences. Commit `test(hc): GATK region goldens and real-data region gate`.
