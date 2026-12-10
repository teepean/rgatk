# HaplotypeCaller Plan 6: `-ERC GVCF` with GQ bands — Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `rgatk HaplotypeCaller … -ERC GVCF [-GQB n]… [--floor-blocks]` writes the same GVCF records and header as GATK 4.6.2.0, at ploidy 1 and 2, for any thread count. It is gated on wgsextract-cli's exact command shape, on real data up to the whole genome.

**Architecture:**
- Workers produce every region's GVCF items in genomic order: per-position reference-confidence sites, and finished calls with `<NON_REF>`, raw annotations and phasing.
- The ordered stage keeps the upstream-deletion queue (now also fed by NON_REF pseudo-deletions) and runs GATK's block-combiner state machine site by site. This is approach A of the spec.
- In GVCF mode the downsampler is the generator's only consumer, so the reader owns the generator without the barrier.
- Inactive regions go to the workers, except regions with no reads, which take a fast path.
- `-ERC NONE` stays byte-identical.

**Tech Stack:**
- Rust, with the existing `rgatk-hc` pipeline: `par.rs` ordered pool, `vcf_out.rs` writer, `rgatk-java` math and formatting.
- The GATK 4.6.2.0 jar through `scripts/oracle/gatk` and jshell (`scripts/oracle/*.jsh`) as the oracle.

**Spec:** `docs/superpowers/specs/2026-12-10-hc-gvcf-design.md`. GATK's behaviour, with file:line citations, is in `docs/superpowers/research/2026-12-10-haplotypecaller-gvcf/gvcf-mode.md` ("recon §n" below). Every task's implementer reads the recon sections named in its task before coding.

## Global Constraints

- **Truth** is GATK 4.6.2.0 on this Mac (`scripts/oracle/gatk`, Java 17, GKL not loaded), with `GATK_XMX=16g` (12g while another JVM runs). Sources:
  - GATK: `reference/gatk` (Apache-2.0);
  - htsjdk: `reference/htsjdk` (MIT);
  - commons-math3 3.5: `reference/commons-math3` (Apache-2.0).
- **Every Rust file that ports GATK code starts with:** `// Ported from GATK 4.6.2.0 <File>.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.`
  - List every Java file the Rust file follows.
  - htsjdk ports name htsjdk (MIT); commons-math ports name Apache Commons Math 3.5 (Apache-2.0, added to NOTICE).
  - The licence is GPL-3.0-or-later.
- **Never read OpenJDK source or jgrapht source** (`reference/openjdk17` must not be opened). Java behaviour comes only from:
  - `rgatk-java`;
  - the Java SE API docs;
  - black-box jshell tests against the oracle jar;
  - a clean-room spec written by a separate agent.
- **Numeric code** goes only through `rgatk_java::jmath`/`jformat`. Rust std float transcendentals are banned by `clippy.toml`. No FMA, no reassociation.
- **`-ERC NONE` output is unchanged.** Every existing golden passes unchanged in every task: `region_golden`, `assembly_golden`, `vcf_golden`, `stages`, `threads`, `tests/regions.rs`, `output_files`, and the CLI spellings.
- **GVCF records are identical for every thread count** (`--RGATK_THREADS`).
- **Random generator:** the run has exactly one `JavaRandom(47382911)`. In GVCF mode only the downsampler draws from it, in read order.
- **Errors:** GATK's hard failures become `HcError` variants, never panics. A worker panic is re-raised on the calling thread when its region's turn comes.
- **Private data:** never commit anything from `~/Downloads` or `data/`. Committed docs hold aggregate numbers only: no coordinates, read names, alleles or records from the user's data. The CRAM file name may appear.
- **Shell safety:**
  - never `rm -rf` an unguarded variable path; use `mktemp -d` dirs or the guarded `"${S:?}/${x:?}"` form;
  - never retry a blocked command as written;
  - do not commit the untracked `resuumi.sh`, or the file named `claude --dangerously-skip-permissions --resume …`, in the repo root;
  - never edit a script under `scripts/gate/` while a background job is running it (bash reads scripts lazily).
- **Every task ends with:**
  - `cargo test --workspace`;
  - `cargo clippy --workspace --all-targets -- -D warnings`;
  - `cargo fmt --check`;
  - a commit ending with `Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>`.
- **Machine:** 10 cores, 32 GB. GATK oracle jobs may run in the background under `data/hc/gvcf/`; never kill them.
- **Default GQ bands:** `1..=60, 70, 80, 90, 99` (64 bounds, 65 partitions). wgsextract-cli's bands: `10 20 30 60` (5 partitions, ending `[60,100)`).

## Review Focus

1. **Block state at region and thread boundaries:**
   - a block running across many inactive regions;
   - a deletion called at the end of region i dropping region i+1's leading sites;
   - a SNP inside a deletion resetting the marker.

   The output must be identical at threads 1, 2, 3 and 8, and with injected worker delays (Task 8).
2. **Stretches with no reads:** decoy contigs, N runs, an `-L` interval over an uncovered contig, and an interval ending at the contig end. The no-read fast path must give exactly GATK's block, with REF `N` where the reference is `N` (Task 3).
3. **Haploid runs (MT, male X):**
   - 2-value PLs;
   - the ploidy-1 indel PL cache, with `log10(0)` through `approximateLog10SumLog10`;
   - no `PGT`/`PID`/`PS` header lines and no phasing (Tasks 1, 2, 3, 7).
4. **Failed or interrupted GVCF runs:** a band error, an error in region k while later regions are being worked on, Ctrl-C. No `-O` file is left behind, and GATK's message and exit status are kept (Tasks 1, 3).
5. **Memory on long all-ref stretches:** a block of tens of megabases keeps an exact DP median without one value per site, and region items are freed once the combiner has consumed them. Tested in Task 1 (10⁷-site block); peak footprint measured on the whole genome in Task 9.

---

### Task 1: GQ bands, the GVCF header, the block combiner, END-aware index, gate script

**Files:**
- Create:
  - `crates/rgatk-hc/src/gvcf/{mod.rs,bands.rs,combiner.rs}`;
  - `scripts/oracle/hc-gvcf-combiner-fixtures.jsh`;
  - `scripts/oracle/make-hc-gvcf-cases.sh` (the `--headers` mode here; cases in Task 3);
  - `tests/fixtures/hc/gvcf_combiner_cases.txt`;
  - `tests/golden/hc/gvcf/combiner/<case>.vcf`;
  - `crates/rgatk-hc/tests/gvcf_combiner.rs`;
  - `scripts/gate/hc-gvcf.sh`.
- Modify:
  - `crates/rgatk-hc/src/{lib.rs,vcf_out.rs,error.rs}`;
  - `crates/rgatk-hc/src/gatk_math.rs` (commons median);
  - `NOTICE`.

**Interfaces:**
- Produces:
  - **Bands.**
    - `gvcf::DEFAULT_GQ_BANDS: [i32; 64]`.
    - `gvcf::GvcfOptions { bands: Vec<i32>, floor_blocks: bool }`, with `Default` giving the default bands and `false`.
    - `gvcf::parse_partitions(bands: &[i32]) -> Result<Vec<(i32, i32)>, HcError>`. It gives GATK's `[lo, hi)` partitions, with `[last, 100)` added when the last bound is ≤ 99. Errors carry GATK's message text exactly: `HcError::BadArgument { name: "GQBands", message }`, rendered as GATK renders `CommandLineException.BadArgumentValue` (recon §1.1).
  - **Header.** `VcfHeader::haplotype_caller_gvcf(dict, sample, command_line, ploidy: usize, bands: &[i32]) -> VcfHeader`, with GATK's line set and order (recon §1.6):
    - `PGT`/`PID`/`PS` only at ploidy 2;
    - `##GVCFBlock` lines in string order;
    - `##GATKCommandLine` at the same place as in VCF mode.
  - **Sites and items.**
    - `gvcf::RefSite { contig: usize, pos: i32, ref_base: u8, ploidy: u8, pl: PlVec, gq: i32 /*uncapped*/, dp: i32 }`.
      - `PlVec` is a no-heap small vector of up to 3 `i32` (ploidy ≤ 2).
      - The model's GQ is kept uncapped; the cap at 99 happens when the record is written.
    - `gvcf::GvcfItem::{Site(RefSite), Record(VariantContext)}`.
  - **Combiner.**
    - `gvcf::GvcfBlockCombiner::new(partitions: Vec<(i32,i32)>, floor_blocks: bool)`.
    - `.submit(&mut self, item: GvcfItem, out: &mut Vec<VariantContext>) -> Result<(), HcError>`.
    - `.finish(&mut self, out: &mut Vec<VariantContext>)`.

    A `Record` that passes GATK's ref-site test (hom-ref, or a no-call with `PL[0]==0`; has `<NON_REF>`; biallelic) is treated as a site and keeps its own REF allele, which may span several bases. The combiner implements all of recon §1.8:
    - contiguity;
    - the `nextAvailableStart` drop/reset;
    - the band from `min(GQ,99)`;
    - equal ploidy and PL length;
    - the block GQ from the min-PL vector;
    - `MIN_DP`;
    - the block DP as the commons LEGACY median rounded half up, kept as a DP histogram;
    - `--floor-blocks` output.

    Block records carry `end = END` and INFO `END` only.
  - **Median.** `gatk_math::commons_median(sorted: &[f64]) -> f64` (commons-math3 `Percentile(50)` LEGACY: NaN for n=0, interpolation `lower + (pos-floor(pos))*(upper-lower)`).
  - **Index.** `VcfWriter` indexes each record by `vc.end`, which is unchanged for VCF records.
  - **Gate script.** `scripts/gate/hc-gvcf.sh INPUT REF PLOIDY [-L x]… [--default-bands] OUTDIR` mirrors `hc-vcf.sh`:
    - GATK `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60` (or no `-GQB` with `--default-bands`) into `OUTDIR/gatk.g.vcf.gz`;
    - `GATK_ONLY=1` and `SKIP_GATK` work as in `hc-vcf.sh`;
    - the rgatk side runs `target/release/rgatk HaplotypeCaller` with the same arguments and `--RGATK_THREADS ${RGATK_THREADS:-1}` into `rgatk.t<N>.g.vcf.gz`;
    - header compare drops only `##GATKCommandLine`;
    - it prints `GATE PASS`/`GATE FAIL` with aggregate detail only.

- [ ] **Step 1: Failing band tests in `tests/gvcf_combiner.rs`.**
  - `parse_partitions(&[10,20,30,60])` equals `[(0,10),(10,20),(20,30),(30,60),(60,100)]`.
  - The default list gives 65 partitions, the last `(99,100)`.
  - `&[10,100]` gives no added partition.
  - Each of these is an error, with GATK's message checked by the oracle in Step 3:
    - `&[]`;
    - `&[0]` (duplicate);
    - `&[20,10]` (order);
    - `&[10,10]`;
    - `&[101]`;
    - `&[-1]`.
- [ ] **Step 2: Failing combiner unit tests.** Hand-built `GvcfItem` streams cover:
  - a band change at 9/10, 19/20, 59/60;
  - GQ 120 (written 99, banded as 99);
  - a block GQ from min-PLs below the band floor;
  - DP `[10, 11]` giving 11 (half up), and DP `[3, 4, 5, 6]` giving 5;
  - a gap of one position (merged) against a gap of two (break);
  - a contig change;
  - a deletion record followed by sites inside it (dropped) and after it (a new block);
  - a SNP inside a deletion (the marker reset);
  - a `0/0` `[REF,<NON_REF>]` record with a 3-base REF opening a block;
  - `--floor-blocks`;
  - a 10,000,000-site block whose DP median is exact.
- [ ] **Step 3: The oracle.** `hc-gvcf-combiner-fixtures.jsh` reads `gvcf_combiner_cases.txt`, one case per block of lines: the bands, the floor flag, then items as `site contig pos refBase ploidy PLs GQ DP` or `vcf <a VCF line>`. It drives GATK's `GVCFWriter` over an in-memory `VariantContextWriter` that encodes with htsjdk's `VCFEncoder`, and writes `tests/golden/hc/gvcf/combiner/<case>.vcf`. It also records each band error's message.
  - Every Step 1 and Step 2 case is in the file. The Rust test encodes the combiner's output with `vcf_out::encode_record` and compares it byte for byte.
- [ ] **Step 4: Header test.** For ploidy 1 and 2, with default bands and wgsextract-cli's bands, the header from `haplotype_caller_gvcf` equals the header of a GATK `-ERC GVCF` run on the existing `snv` fixture, except `##GATKCommandLine`.
  - The run is `scripts/oracle/make-hc-vcf-cases.sh`-style; the golden goes in `tests/golden/hc/gvcf/header.p{1,2}.{default,wgse}.txt`, written by a `--headers` mode of `scripts/oracle/make-hc-gvcf-cases.sh`, created here and extended in Task 3.
- [ ] **Step 5: Implement until every test passes.** Every existing test is unchanged.
- [ ] **Step 6: Gate script.** `scripts/gate/hc-gvcf.sh` runs `GATK_ONLY=1` to the end on `data/ug_chr20_10mb.sorted.bam` (ploidy 2, BED `data/hc/regions/ug10mb/regions.bed`) and leaves a finished `gatk.g.vcf.gz`, `gatk.log` (ending `exit=0`) and `gatk.cmd` in `data/hc/gvcf/ug10mb`.
- [ ] **Step 7: Commit** `feat(hc): GVCF bands, header and block combiner`.

### Task 2: The reference-confidence model at one position and over one section

**Files:**
- Create:
  - `crates/rgatk-hc/src/refmodel/{mod.rs,indel_informative.rs}`;
  - `scripts/oracle/hc-refmodel-fixtures.jsh`;
  - `tests/golden/hc/refmodel/<case>.tsv`;
  - `crates/rgatk-hc/tests/refmodel.rs`.
- Modify:
  - `crates/rgatk-hc/src/activity.rs`;
  - `crates/rgatk-hc/src/pileup.rs`;
  - `scripts/gen-hc-pileup-fixtures.py` (new synthetic inputs; existing ones byte-identical).

**Interfaces:**
- Consumes: Task 1's `RefSite` and `GvcfItem`.
- Produces:
  - `activity::calc_genotype_likelihoods_of_ref_vs_any` gains `reads_were_realigned: bool` and `hq_soft_clips: Option<&mut RunningAverage>`. The isActive call is unchanged: `false`, `Some`, mbq 10. The reference model uses `true`, `None`, mbq 6, and the "alt after assembly" test (recon §1.4.3). It also returns the `AD = [refDepth, nonRefDepth]` counts.
  - `refmodel::RefSection<'a> { contig: usize, span: (i32,i32), padded_span: (i32,i32), ref_bases: &'a [u8] /*padded span*/, reads: &'a [Arc<HcRead>] }`.
  - `refmodel::calculate_ref_confidence(section: &RefSection, calls: &[VariantContext], ploidy: usize) -> Result<Vec<GvcfItem>, HcError>` implements `calculateRefConfidence` (recon §1.4.2–§1.4.4):
    - pileups from a fresh no-downsampling locus pass over `reads` re-sorted by `ReadCoordinateComparator`, with deletions included and adaptor bases dropped;
    - per position, either the overlapping call that starts there (`getOverlappingVariantContext`) or a `RefSite`;
    - SNP GLs capped by hom-ref;
    - the indel-informative count capped at 40, with GATK's per-read cache computed once at the first query in the section, the empty-cache cases, and the soft-clip/indel offset quirk;
    - the static indel PL cache per ploidy;
    - `getGLwithWorstGQ`, where ties go to SNP;
    - PL and GQ through `GenotypeLikelihoods.getAsPLs` and `calculateGQFromPLs`.

- [ ] **Step 1: Synthetic cases.** Recon §6.1 cases 5–10 and 12, as SAM plus FASTA from `gen-hc-pileup-fixtures.py`:
  - `refm_empty`;
  - `refm_depth_steps`;
  - `refm_bq6_7`, with quals 6, 7 and ≥128;
  - `refm_deletion_in_pileup`;
  - `refm_ins_softclip_adjacent`;
  - `refm_overlap_mates`;
  - `refm_indel_inform`, covering a read end within 10, an STR shift, more than 40 informative reads, a D in the CIGAR, an I/D read with a leading soft clip, and a first query within 10 of the padded end;
  - `refm_gq_over_99`;
  - `refm_haploid`, at ploidy 1.
- [ ] **Step 2: The oracle.** `hc-refmodel-fixtures.jsh` builds GATK's `ReferenceConfidenceModel` exactly as `HaplotypeCallerEngine.java:312-317` does, and calls `calculateRefConfidence` on each case's reads with no calls and with one given call. It writes per position `pos ref GT AD DP GQ PL`, plus whether the position was a call, to `tests/golden/hc/refmodel/<case>.tsv`.
  - The Rust test compares field by field. GQ is compared uncapped.
- [ ] **Step 3: Implement until every case passes.** Every existing `activity` and `region_golden` test passes unchanged.
- [ ] **Step 4: Commit** `feat(hc): reference confidence model`.

### Task 3: GVCF runs for regions without calls; the traversal, the CLI and the run path

**Files:**
- Create:
  - `crates/rgatk-hc/src/gvcf/region.rs`, `gvcf/output.rs`;
  - `tests/fixtures/hc/gvcf_cases.tsv`;
  - `tests/golden/hc/gvcf/<case>.{exit,g.vcf}` (and `.error` for failures);
  - `crates/rgatk-hc/tests/gvcf_golden.rs`.
- Modify:
  - `crates/rgatk-hc/src/{run.rs,par.rs,call_region.rs,region_assembly.rs}`;
  - `crates/rgatk/src/{hc_cmd.rs,hc_options.rs}`;
  - `tests/fixtures/cli/{hc-help.txt,hc-spellings.tsv}`;
  - `scripts/oracle/make-hc-gvcf-cases.sh`;
  - `README.md` (usage).

**Interfaces:**
- Consumes: Tasks 1 and 2.
- Produces:
  - `HcRunConfig.gvcf: Option<GvcfOptions>`, where `None` is `-ERC NONE`.
  - `gvcf::region::GvcfRegionOutput { items: Vec<GvcfPending> }`, where `GvcfPending::{Site(RefSite), Finished(FinishedCall), Failed(HcError)}`. `FinishedCall` is reused with `qd: QdValue::None`. Task 8 adds a deferred variant.
  - `gvcf::region::call_region_gvcf(region, header, ploidy, options: AnnotationOptions) -> Result<GvcfRegionOutput, HcError>` implements recon §1.4.1's no-call cases:
    - inactive regions and regions with no reads;
    - trimming finding no variation;
    - no reads after the MQ filter.

    Each case runs `referenceModelForNoVariation`: `finalizeRegion` when asked, `filterNonPassingReads`, then `calculate_ref_confidence` over the region's padded span. An active region that reaches genotyping returns `HcError::Internal("GVCF calls arrive in Task 6")` until Task 6.
  - **No-read fast path.** A region with no reads gives one constant `RefSite` per position: PL all 0, GQ 0, DP 0, `ref_base` from `contig_ref`. A unit test asserts it equals the result of the full path on the same region.
  - `gvcf::output::GvcfOutputStage { deletions: UpstreamDeletions, combiner: GvcfBlockCombiner }` with:
    - `emit_region(&mut self, out: GvcfRegionOutput) -> Result<Vec<VariantContext>, HcError>`;
    - `finish(self) -> Vec<VariantContext>`.
  - `par::RngMode::{Barrier, ReaderOnly}`, a new `run_ordered` parameter. With `ReaderOnly` the reader draws without waiting on the ordered stage. `RngTurn` panics if asked to draw.
  - `run.rs` chooses `ReaderOnly`, sends inactive regions to the workers, keeps the no-read bypass and writes the GVCF header when `config.gvcf.is_some()`. VCF-mode behaviour is unchanged.
  - **CLI.** `hc_options.rs` accepts:
    - `-ERC`/`--emit-ref-confidence` `NONE|GVCF` (`BP_RESOLUTION` refused with a clear message naming it);
    - `-GQB`/`--gvcf-gq-bands`, repeatable, where the user's list replaces the default and is validated by `parse_partitions` before any output is created;
    - `--floor-blocks`;
    - `--indel-size-to-eliminate-in-ref-model` and `--reference-model-deletion-quality`, at their defaults only.

    `--floor-blocks` without `-ERC` gives GATK's error. `##GATKCommandLine` shows `--emit-ref-confidence GVCF` and one `--gvcf-gq-bands v` per value, in Barclay's definition order (recon §1.1). GVCF with `--flow-mode` or `--dont-genotype` is refused.

- [ ] **Step 1: Case rows in `gvcf_cases.tsv`** (columns as `vcf_cases.tsv`; the args include `-ERC GVCF` and the bands). All use fixtures with no calls, at threads 1:
  - `refm_*` at ploidy 1 and 2;
  - an all-ref stretch over many inactive regions (one block across region boundaries);
  - two contigs with one uncovered;
  - `-L` with a gap, abutting intervals, an interval to the contig end, and a BED file;
  - an `N` stretch;
  - default bands against wgsextract-cli's bands;
  - `--floor-blocks`;
  - the band error cases (`fail:` rows, with message and no output file);
  - `.g.vcf` (plain) and `.g.vcf.gz` (BGZF + `.tbi`, the index checked by `tests/output_files.rs` by querying a position inside a long block).

  `make-hc-gvcf-cases.sh` writes the goldens.
- [ ] **Step 2: Failing tests.**
  - `gvcf_golden.rs` runs each case through `run_haplotype_caller`.
  - `crates/rgatk/tests/hc_cli.rs` gains the flag spellings, the `##GATKCommandLine` display, the refusals, and no output on a band error.
  - The spellings are oracle-verified rows added to `hc-spellings.tsv`, as plan 5 did.
- [ ] **Step 3: Implement until all pass.** Every existing test is unchanged.
- [ ] **Step 4: Commit** `feat(hc): GVCF reference blocks for regions without calls`.

### Task 4: Genotyping with `<NON_REF>`

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{likelihoods.rs,genotyping.rs,calling.rs,af_calculator.rs,output_stage.rs,call_region.rs}`;
  - `scripts/oracle/hc-genotyping-fixtures.jsh`;
  - `tests/golden/hc/genotyping/`;
  - `crates/rgatk-hc/tests/{genotyping.rs,calling.rs}`.

**Interfaces:**
- Consumes: plan 4's genotyping path.
- Produces:
  - `calling::CallingMode::{Normal, Gvcf}`, passed to `genotype_region_events_in_order`, `calculate_genotypes_vc` and `make_genotype_call`. `Normal` is today's behaviour, byte for byte.
  - `AlleleLikelihoods::add_non_reference_allele(&mut self, allele: A)` and `update_non_ref_allele_likelihoods(&mut self, alleles_to_consider: Option<&[A]>)` follow recon §1.3 step 2:
    - the NON_REF value is the strict-below-best median, using `commons_median`;
    - when no value is below the best, NON_REF takes the best value;
    - NaNs are skipped.
  - In `Gvcf` mode (recon §1.3 steps 1–6):
    - `<NON_REF>` is appended after the read filtering and the contamination step;
    - the symbolic allele gets the indel pseudocount in the AF calculator;
    - the confidence is `log10ProbOnlyRefAlleleExists` at every site;
    - the threshold is -0.0;
    - `forceKeepAllele` is true for every allele;
    - emission includes the "first output alt is NON_REF" case and `[REF,*,<NON_REF>]` sites;
    - there is no `LowQual`;
    - the most likely genotype containing NON_REF gives hom-ref, an all-zero PL and GQ 0;
    - `MLEAC`/`MLEAF` cover NON_REF;
    - `deletion_sizes` includes the NON_REF pseudo-deletion (`refLength`);
    - the annotation likelihoods rerun `update_non_ref_allele_likelihoods` when the call lost alleles;
    - reverse trimming happens only when the allele count changed.

- [ ] **Step 1: Oracle and fixture.** Extend `hc-genotyping-fixtures.jsh` with a GVCF section. It runs `HaplotypeCallerGenotypingEngine` built with `-ERC GVCF` arguments on the existing genotyping fixture inputs plus these new cases (recon §6.1 14–18, 22, 23):
  - a NON_REF median with an even count;
  - the median NaN fallback;
  - a third-allele read set where the best genotype contains NON_REF;
  - a low-quality het;
  - an implausible allele that is kept;
  - six real alts;
  - `[REF,*,<NON_REF>]`;
  - a spurious `*` leaving REF+`<NON_REF>`.

  It writes the calls (alleles, GT, AD, PL, GQ, QUAL, MLEAC/MLEAF) and the recorded deletion sizes.
- [ ] **Step 2: Failing tests** in `tests/genotyping.rs` and `tests/calling.rs` compare against the oracle. A `Normal`-mode test asserts every existing golden is unchanged.
- [ ] **Step 3: Implement. Commit** `feat(hc): genotyping with <NON_REF> in GVCF mode`.

### Task 5: The GVCF annotation set

**Files:**
- Modify:
  - `crates/rgatk-hc/src/annotate/{mod.rs,mapping_quality.rs,strand_bias.rs}`;
  - `crates/rgatk-hc/src/call_region.rs` (`AnnotationOptions`);
  - `scripts/oracle/hc-annotation-fixtures.jsh`;
  - `crates/rgatk-hc/tests/annotate.rs`.

**Interfaces:**
- Produces:
  - `AnnotationOptions { exclude_qual_by_depth: bool, gvcf: bool }`.
  - With `gvcf`, the annotation set follows recon §1.2:
    - `StrandBiasBySample` (`SB`, 4 ints from the FS contingency table, only on called genotypes) is added;
    - `ChromosomeCounts`, `FisherStrand`, `StrandOddsRatio` and `QualByDepth` are removed, so there are no QD draws;
    - `RAW_MQandDP=<sum MQ²>,<n>` (`"%d,%d"`) is written instead of `MQ`;
    - FORMAT keys are written in htsjdk order.
  - `run.rs` sets `gvcf: true` in the options whenever `config.gvcf` is `Some`.

- [ ] **Step 1: Oracle.** Extend `hc-annotation-fixtures.jsh` with the GVCF engine (`useRaw=true`, `filterReferenceConfidenceAnnotations`) over the existing annotation fixtures plus Task 4's GVCF calls. It writes the INFO and FORMAT strings.
- [ ] **Step 2: Implement until they match.** VCF-mode annotation goldens are unchanged.
- [ ] **Step 3: Commit** `feat(hc): GVCF annotations (SB, RAW_MQandDP)`.

### Task 6: Active regions with calls: flanks, variant span, fallback

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{gvcf/region.rs,region_assembly.rs,trimmer.rs,call_region.rs}`;
  - `tests/fixtures/hc/gvcf_cases.tsv`;
  - goldens;
  - `scripts/gen-hc-pileup-fixtures.py` (new inputs).

**Interfaces:**
- Consumes: Tasks 2–5.
- Produces:
  - `trimmer::TrimResult` gains `left_flank` and `right_flank: Option<(i32,i32)>`, each with its padded span (`flank ± 100` within the contig, intersected with the original padded span), as `AssemblyRegionTrimmer.Result` defines them (recon §1.4.1).
  - In GVCF mode `RegionAssembly` keeps the finalized original-region reads that flanks are clipped from. VCF mode still drops them.
  - `call_region_gvcf` handles an active region with calls, in this order:
    - the left flank's `referenceModelForNoVariation`, with reads hard-clipped to the flank's padded span, dropped if empty, re-sorted, then MQ/length-filtered;
    - `calculate_ref_confidence` over the variant span, using the realigned reads of the genotyping likelihoods minus the poorly modelled ones, with the finished calls inserted;
    - the right flank.

    Output is in position order. When no call has a called GT, the whole region's reference model is the output and the calls vanish (`containsCalls`).
  - The `HcError::Internal` placeholder from Task 3 is gone.

- [ ] **Step 1: Case rows at ploidy 1 and 2** (recon §6.1 14–21):
  - the existing calling fixtures with `-ERC GVCF` (`snv`, `deep_qd`, `adaptor`, `spandel`, `handoff`, `lookahead`, …), restricted to those whose regions hold at most one phasable call, so that phasing (Task 7) cannot change them;
  - new `gvcf_flanks`, with a poorly modelled read, a realigned read near an adaptor end, and flank reads clipped to the padding;
  - `gvcf_nocall_region`, whose only calls are `./.`;
  - `gvcf_deletion_cross_region`.

  `make-hc-gvcf-cases.sh` writes the goldens.
- [ ] **Step 2: Implement until every `gvcf_golden` case passes**, along with every VCF golden.
- [ ] **Step 3: Commit** `feat(hc): GVCF reference model around calls`.

### Task 7: Physical phasing

**Files:**
- Create:
  - `crates/rgatk-hc/src/phasing.rs`;
  - `scripts/oracle/hc-phasing-fixtures.jsh` (or a section of the calling fixtures);
  - `crates/rgatk-hc/tests/phasing.rs`.
- Modify:
  - `crates/rgatk-hc/src/gvcf/region.rs`;
  - `tests/fixtures/hc/gvcf_cases.tsv`;
  - goldens.

**Interfaces:**
- Produces: `phasing::phase_calls(calls: Vec<VariantContext>, called_haplotypes: &[…], haplotype_events: …) -> Result<Vec<VariantContext>, HcError>`. It implements `AssemblyBasedCallerUtils.phaseCalls` and the helpers it calls (recon §1.3 step 7):
  - the haplotype mapping counts only calls with exactly one site-specific alt, matched by event start and alt allele;
  - the phase-set mapping includes the abandon-all `clear()`;
  - phase groups of 2 or more calls get `PID = "<start>_<REF>_<ALT0>"`, `PS`, `PGT` and `phased=true` on every genotype;
  - het GTs are reversed as GATK reverses them.

  It runs at ploidy 2 only, before the variant-span reference model. Exact haplotype-set types are left to the builder, matching how `genotyping.rs` keeps called haplotypes.

- [ ] **Step 1: Cases** (recon §6.1 24): two hets in phase; two hets in opposite phase; a hom-var with a het; an unphasable triple; a call whose extended alleles match no event; a group whose ALT0 is `*`.
  - Oracle fixtures cover `phaseCalls` directly.
  - Golden rows cover the same cases plus every Task 6 fixture that was held back.
- [ ] **Step 2: Implement until all pass. Commit** `feat(hc): physical phasing in GVCF mode`.

### Task 8: Deferred `*` regions in order, thread-count invariance

**Files:**
- Modify:
  - `crates/rgatk-hc/src/{gvcf/region.rs,gvcf/output.rs,par.rs,run.rs}`;
  - `crates/rgatk-hc/tests/threads.rs`;
  - goldens.

**Interfaces:**
- Produces: `GvcfPending::Deferred(Box<DeferredGvcfRegion>)`. When a region holds an event with `*`, the worker returns, for the whole tail:
  - the genotyped events;
  - the finished flank items;
  - the realigned variant-span reads;
  - the phasing inputs.

  `GvcfOutputStage::emit_region` then runs the tail in order against the live deletion queue: calls, `containsCalls`, phasing, variant-span reference model, then the combiner (recon §3).

- [ ] **Step 1: Failing tests.**
  - Every `gvcf_golden` case at threads 1, 2, 3 and 8, and with injected worker delays (`threads.rs`'s existing hook), gives identical bytes.
  - New cases:
    - a `*` made non-spurious only by the previous call's NON_REF pseudo-deletion;
    - a deletion at the end of region i reaching into region i+1;
    - downsampling (more than 50 reads at one start), checked against VCF mode's downsampled-start sequence on the same input.
- [ ] **Step 2: Implement. Commit** `feat(hc): GVCF deferred regions in order; identical at any thread count`.

### Task 9: Real-data gate, timings, docs

**Files:**
- Create:
  - `scripts/gate/hc-gvcf-gate-all.sh`;
  - `docs/superpowers/results/2026-12-hc-gvcf-gate.md`.
- Modify: `README.md` (Status, Benchmarks, usage).

**Interfaces:**
- Consumes: everything above.
- GATK outputs: under `data/hc/gvcf/<case>/`, started in the background with `GATK_ONLY=1` once Task 1 is in. The WG run takes most of a day, so it starts first.

- [ ] **Step 1: `hc-gvcf-gate-all.sh`.** It reports `NOT READY` for a case whose GATK output is unfinished, and requires records `cmp`-identical across thread counts. The cases:

  | Case | Input | Ploidy | Intervals / bands | Threads |
  |---|---|---|---|---|
  | `myh.chr20` | user CRAM, hs37d5 | 2 | BED of 20 | 1, 2, 10 |
  | `myh.xnonpar` | user CRAM | 1 | X non-PAR BED | 10 |
  | `myh.mt` | user CRAM | 1 | `-L MT` | 1, 10 |
  | `ug10mb` | UG 10 Mb slice | 2 | its BED | 1, 10 |
  | `ug10mb.default` | UG 10 Mb slice | 2 | its BED, default bands | 10 |
  | `myh.wg` | user CRAM | 2 | none | 1, 10 |

  Any difference is debugged to its cause and fixed. None is accepted without the user.
- [ ] **Step 2: Idle-machine timings** (no other JVM or build), under `/usr/bin/time -l`: real time and peak footprint.
  - GATK chr20 GVCF.
  - rgatk chr20 and the whole genome at 1 and 10 threads.
  - The ordered stage's busy time as a share of the run, taken from a counter in `run.rs` printed under `RGATK_HC_STATS=1`. The A/B decision rests on this number.
- [ ] **Step 3: Docs and commit.**
  - The results doc holds cases, PASS lines, aggregate record and block counts, timings, memory and the ordered-stage share. Known differences: none.
  - README Status, Benchmarks and usage get the wgsextract-cli GVCF command.
  - Commit `test(hc): GVCF real-data gate, whole genome`.
