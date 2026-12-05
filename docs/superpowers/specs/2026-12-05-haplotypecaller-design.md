# HaplotypeCaller, normal mode, VCF output — design

Date: 2026-12-05. Phase 3a of `2026-12-04-rust-gatk-port-design.md` (Phases 1 and 1b,
MarkDuplicates with BAM/CRAM, are merged to `main` at f147f0f).

## Intent and why

wgsextract-cli calls `gatk HaplotypeCaller` to call SNPs and indels. The user wants that call to
run without Java, inside the one `rgatk` executable (also reachable as `gatk` through a
symlink), with the same variants GATK 4.6.2.0 gives, and much faster: GATK's HaplotypeCaller is
single-threaded, and multithreading is one of the user's main goals.

The user's own data is a MyHeritage Ultima whole genome (`~/Downloads/MyHeritage_full_sequencing.cram`,
hs37d5, about 2.5x). Its reads carry no `tp`/`t0` flow tags, so wgsextract-cli warns and calls it
in **normal mode** (no `--flow-mode`). Normal mode is therefore the first target; `-ERC GVCF`
(Phase 3b) and `--flow-mode ADVANCED` (Phase 3c) follow as their own design passes.

## Decided by the user

- Normal mode first, then `-ERC GVCF`, then flow mode ADVANCED.
- **Truth is GATK 4.6.2.0 on macOS arm64.** There GKL does not load (checked: the oracle log says
  "AVX accelerated SmithWaterman implementation is not supported, falling back to the Java
  implementation" and "Falling back to the MUCH slower LOGLESS_CACHING implementation"), so
  Smith-Waterman is GATK's Java aligner and PairHMM is Java `LoglessPairHMM` in `double`.
- No emulation of GKL's AVX float PairHMM now: "first we aim for all of functions are included and
  then platform specific optimizations." The user will test on Linux and Windows later; on Linux
  x86, GATK's own float PairHMM can give rare different calls, which is expected and not a
  failure of rgatk.
- Standing goals (memory `rgatk-goals`): DNA results equal to GATK's (file bytes need not be);
  pure Rust, no Java, no C; multithreading with output identical for every thread count;
  GATK-compatible flags; code in https://github.com/teepean/rgatk only; merge to `main` when the
  gate is green.

## What wgsextract-cli passes (normal mode)

From `commands/vcf/callers.py` `_run_gatk` and `caller_ploidy.py` `call_partitioned`:

```
gatk HaplotypeCaller -R ref.fa -I in.{bam,cram} [--read-index in.crai] -O out.vcf.gz
     --tmp-dir DIR --sample-ploidy {1,2} [-L regions.bed | -L x.intervals]
     [--native-pair-hmm-threads N] [--native-pair-hmm-use-double-precision true]
```

- `--sample-ploidy 2` for the whole genome, or per partition: ploidy 1 (male X/Y outside the PARs)
  and ploidy 2 runs, each with `-L` a BED file (`regions.bed`, 0-based half-open), whose VCFs
  wgsextract-cli gathers with bcftools.
- `-L` can also be a `.intervals` file of `contig:start-end` lines (1-based inclusive), or a
  user-supplied region file.
- `--read-index` is an htsjdk-made `.crai` for a CRAM read in place.
- The input may be a BAM that samtools cut to a region first.
- The two native-PairHMM flags are passed only with wgsextract-cli's CUDA/NEON options; on the
  Mac, GATK ignores them (they reach only the native class), so rgatk accepts and ignores them too.
- `--java-options …` may appear (scatter mode); ignored, as in Phase 1b.

## Goals

1. `rgatk HaplotypeCaller` (and `gatk HaplotypeCaller` through the symlink) accepts the argument
   set above with GATK's spellings (long/short names, `--arguments_file`, rejected-unless-default
   for every GATK option not wired yet, as in Phase 1b's `cli_compat`).
2. Output `out.vcf.gz` (BGZF) plus its `.tbi` (GATK's `--create-output-variant-index` default), or
   plain `.vcf` when `-O` ends in `.vcf`. Every record equal to Mac GATK's: CHROM, POS, ID, REF,
   ALT (in GATK's order), QUAL, FILTER, INFO (every key, value and its printed form), FORMAT and the
   sample column. Header equal except lines that carry run details (`##GATKCommandLine`, `##source`
   if it carries a version or date); the `##contig`, `##INFO`, `##FORMAT`, `##FILTER` and
   `##ALT` lines must match.
3. Any number of threads (`--RGATK_THREADS`, default all cores, kept out of the recorded command
   line as in Phase 1b) gives byte-identical VCF records.
4. BAM and CRAM input, reusing Phase 1/1b's readers, the `-R` handling and the `@SQ M5` check.
5. Bounded memory on a whole genome, comparable to or below GATK's.
6. Pure Rust on all five targets of Phase 1b (`cargo check` cross-builds).

## Non-goals (this phase)

- `-ERC GVCF`/`-GQB` (Phase 3b), `--flow-mode` (3c), `-bamout`, `--dbsnp`, `--alleles`,
  multi-sample input, `--emit-ref-confidence BP_RESOLUTION`, DRAGEN modes, Mutect2.
- Matching Linux x86 GATK's AVX float PairHMM, AVX Smith-Waterman or any GKL behaviour.
- GATK's log/progress text.

## Anti-goals

- Any record difference against Mac GATK on the gate corpus that is not understood and accepted
  by the user.
- "Close enough" numbers: approximating `Math.log10`, `pow`, `exp`, `log1p`, GATK's table-based
  log-sum, or Java's number printing instead of reproducing them bit for bit.
- Output that changes with the thread count, or with timing.
- Tie-breaks, hash iteration orders or sort orders re-invented by intuition instead of copied.

## Approaches considered

1. **Sequential read-and-cut pass, parallel per-region work, ordered output (chosen).** One pass
   reads the input in order, applies GATK's read transformer and filters, the positional
   downsampler, builds pileups and the activity profile, and cuts assembly regions exactly as
   GATK does. Each region (trim, assembly, Smith-Waterman, PairHMM, genotyping, annotation) is an
   independent work item run by `par.rs`'s ordered parallel map; results are written in region
   order. The one shared state, GATK's random generator, is replayed in order (below).
2. *Split the genome into chunks and run them independently, like wgsextract-cli's scatter.*
   Rejected: GATK's region boundaries depend on the activity profile across the whole contig and
   on `-L`; chunk edges change calls.
3. *Port single-threaded first, add threads later.* Rejected: Phase 1 showed retrofitting
   parallelism costs more than designing for it; GATK's shared random generator must be
   designed around from the start.

## Design

### Where GATK's behaviour is documented

Four recon reports, written from GATK 4.6.2.0 source with file:line citations, are in
`docs/superpowers/research/2026-12-05-haplotypecaller/`:

- `walker-and-determinism.md` — shards, `-L`, read transformer and filters, downsampler, activity
  profile and region cutting, random generator, cross-region state, VCF header.
- `assembly.md` — region trimming, read-threading assembly, pruning, dangling ends, k-best
  haplotypes, Smith-Waterman parameters and tie-breaks, event extraction, hash/float hazards.
- `likelihood-genotyping.md` — likelihood matrix, marginalisation, genotyping for any ploidy,
  QUAL, annotations, number formatting, Java math hazards.
- `normal-mode-pairhmm.md` — PairHMM selection on arm64, `LoglessPairHMM` math, read
  preparation (BQ capping, PCR indel model CONSERVATIVE, GOP/GCP), what differs from flow mode,
  the fdlibm finding. Its probe (`data/hc/hmm-probe/`, git-ignored: a Java probe, a Rust
  PairHMM that matched Java bit for bit on 3,000/3,000 cases, and `dump.txt` with those cases and
  the lookup tables) seeds the PairHMM golden tests.

These reports were written for flow mode ADVANCED except `normal-mode-pairhmm.md`, which lists
what changes in normal mode (minimum base quality 10 for assembly and tail clipping, soft clips
hard-clipped, `--min-pruning 2` instead of adaptive pruning, MQ filter and genotyping MQ
threshold 20, no allele filtering, no FRD, no homopolymer collapse). They are leads, not truth:
every behaviour is pinned by an oracle test before it is relied on.

### Java compatibility layer (new crate)

A crate with no HaplotypeCaller knowledge, so later phases reuse it. Licence rule (Plan 1b): Java
behaviour is reproduced from permissively licensed sources (netlib fdlibm 5.3, Apache Commons
Math, htsjdk/Picard MIT), the Java SE API specification, black-box testing against the JVM, and
clean-room behaviour specs written by someone else. Implementers never read OpenJDK source
(GPLv2-only, incompatible with rgatk's GPL-3.0-or-later).

- **fdlibm** — `log10`, `pow`, `exp`, `log`, `log1p` written from netlib fdlibm 5.3 and the Java
  SE `StrictMath` specification, which requires fdlibm results (the recon measured Java on this JVM bit-identical to fdlibm in every JIT
  mode, and Rust's std versions on macOS off by 1–2 ulp on 0.2–10% of inputs). Rust's std float
  functions are not used anywhere in numeric paths that reach output.
- **Apache Commons Math** pieces that are reached (`FastMath` calls, gamma/digamma, the
  Fisher-test/binomial distributions, `erfInv`), ported exactly.
- **`java.util.Random`** (48-bit LCG, `nextInt(bound)`, `nextDouble`, `nextGaussian` with its
  cached second value).
- **`java.util.HashMap`/`HashSet` iteration order** for the key types whose order reaches output
  (haplotypes hashed by `Arrays.hashCode(bases)`, etc.): same `hashCode`, same spread function,
  same table growth, same bucket order including treeification thresholds if they can be hit.
- **Java number printing** — `Double.toString` and `String.format("%.2f"/"%.3f")` (half-up on
  the digits JDK 17 produces, which on JDK ≤ 18 are occasionally not the shortest: implement
  that digit generation from a clean-room behaviour spec, not a shortest-digits algorithm), and htsjdk's VCF
  encoder rules for INFO/FORMAT values.
- Java `Math.max`/`min` NaN semantics.

Each item is tested against values dumped from the real JVM (`/opt/homebrew/opt/openjdk@17`),
millions of inputs for the math functions, including subnormals, ±0, infinities and NaN.

### Read pipeline (sequential)

Per contig (GATK uses one shard per contig holding all its `-L` intervals, padded by 100):
CRAM/BAM records → IUPAC transformer (on every read, before filters) → GATK's HC default filters
in GATK's order (`walker-and-determinism.md` §2; normal-mode MQ threshold 20) → positional
downsampler (max 50 reads per alignment start, reservoir from the shared random generator, kept
reads in slot order) → pileups → activity score per locus (ref-vs-any model, ploidy max(2, N),
integer PLs) → band-pass activity profile (101-tap kernel, high-quality soft-clip quirk) →
assembly regions (50–300 bp, padding 100, `-L` gaps end regions). Cutting must reproduce GATK's
boundaries exactly; GATK's `--assembly-region-out` gives an intermediate oracle.

The activity score per locus is itself parallelisable (independent per position given the
pileup); the smoothing and cutting stay sequential and cheap.

### Per-region work (parallel)

For each region, in a worker: GATK's region trimming and read finalisation → read-threading
assembly (kmers 10 and 25, then larger on failure; `--min-pruning 2`; dangling-end recovery;
k-best haplotypes; reference haplotype added) → Smith-Waterman (Java aligner parameters and
tie-breaks) → event extraction → read-to-haplotype PairHMM (`LoglessPairHMM` in `double`, no
FMA, IEEE subnormals) → likelihood post-processing (floor at best − 4.5, poorly modelled reads
removed, max-marginalisation) → genotyping for ploidy 1 and 2 (QUAL from integer PLs, emit at
QUAL ≥ 30, GQ capped at 99) → default annotations → finished VCF records, minus the random
QD jitter.

GATK's `-bamout` (haplotypes and realigned reads) and `--debug-assembly`/`--graph-output` are
intermediate oracles for assembly and SW.

### Random generator and parallelism

GATK uses one `java.util.Random(47382911)` for the whole run (`Utils.java:52-53`). Two consumers
reach output in normal mode:

1. the positional downsampler, which draws only for reads beyond 50 at one alignment start (rare
   at normal depth; duplicates are filtered first);
2. the QD annotation, which replaces QD ≥ 35 with `30 + nextGaussian()*3`, drawing while a region
   is being called.

Because GATK reads ahead of the region being called, the two kinds of draws interleave in an
order fixed by GATK's lazy iteration. rgatk:

- records, per region, the RNG work it needs (number of Gaussian draws for QD) and, per
  downsampling event, the stream position it happened at;
- in the ordered output stage, replays the generator in GATK's exact interleaving (a model of
  when GATK pulls reads relative to calling a region, ported from the walker code) and fills in
  the QD values;
- runs the downsampler speculatively assuming the generator state its model predicts; if the
  replay shows a downsampling decision was made from a wrong state, the affected stretch is
  redone. With no start above 50 reads, nothing is ever redone; the ordered stage then does only
  the QD replay and the upstream-deletion step below.

Output therefore does not depend on thread count. A test fixture with more than 50 reads at
one start, downstream of a QD ≥ 35 call, pins the interleaving against GATK.

### The other cross-region state: upstream deletions (`*` alleles)

GATK's genotyping engine lives for the whole run and keeps `upstreamDeletionsLoc`, a queue of
every deletion already emitted (`GenotypingEngine.java:52`, `recordDeletions` 343-371; entries
drop only when they end before the current site or the contig changes). A `*` allele in a region
is kept only if an earlier emitted deletion covers the site (`calculateOutputAlleleSubset`,
`isVcCoveredByDeletion`). Whether it is kept changes ALT, AC/AF/MLEAC, the subset PLs, GT, AD and
QD, can drop a record whose only alt is `*`, and so changes how many QD draws the generator sees.
(`walker-and-determinism.md` §3 misses this; `likelihood-genotyping.md` §3.3 has it.)

Rgatk splits each region's genotyping (my call): workers do everything up to the output-allele
subset and hand over, per event, the state the rest needs (genotype likelihoods for all candidate
alleles, the marginalised allele likelihoods for annotations). The ordered output stage keeps the
upstream-deletion queue and does, in region order, the allele subset, the dependent genotype and
annotation values, the QD draw and the record's emission. This stage is cheap next to assembly
and PairHMM. A fixture with a deletion at the end of one region spanning a `*` site in the next
(and one where the covering deletion is not emitted) pins it.

### Crate layout (left to the builder within these lines)

- New crate for the Java compatibility layer.
- New crate for HaplotypeCaller (`rgatk-hc`), with modules per stage (reads/filters, activity,
  assembly, SW, PairHMM, genotyping, annotations, VCF).
- BAM/CRAM reading, the reference repository, the `M5` check, `par.rs` and thread handling move
  from `rgatk-markdup` to a shared crate if `rgatk-hc` needs them, without changing Phase 1
  results (the existing tests guard that).
- `rgatk` gains `hc_cmd.rs`/`hc_options.rs` beside the MarkDuplicates ones; `cli_compat` routes
  the tool name.

### VCF output

VCF 4.2 text as htsjdk writes it (header lines sorted as GATK writes them, INFO keys sorted,
GATK's number formatting), BGZF-compressed with a `.tbi` index when `-O` ends in `.gz`. noodles'
VCF writer may be used only if its text output equals htsjdk's; otherwise rgatk writes the text
itself and uses noodles only for BGZF and tabix.

## Verification and the accuracy gate

Oracle: `scripts/oracle/gatk HaplotypeCaller …` (Java 17, GATK 4.6.2.0 jar) on this Mac.

- **Unit goldens** for every Java-compat function, the PairHMM (the 3,000 probe cases), SW,
  assembly graphs on small synthetic regions, genotype likelihoods for ploidy 1 and 2, and each
  annotation.
- **Stage oracles**: active regions vs `--assembly-region-out`; haplotypes vs `-bamout`.
- **Synthetic cases** (committed, small): SNPs, indels, MNP-like neighbours, multi-allelic sites,
  spanning deletions, soft clips, low MQ, N bases, ploidy 1, `-L` with BED and `.intervals`
  files and gaps, >50 reads at one start, QD ≥ 35 calls, empty regions, CRAM and BAM.
- **Real data gate** (all must be zero record differences, run at threads 1 and at all cores):
  1. User CRAM, chr20, ploidy 2 (GATK about 5 s per Mb, measured).
  2. User CRAM, X non-PAR with ploidy 1 and the rest of X with ploidy 2, through BED `-L` as
     wgsextract-cli's partition does.
  3. Public Ultima HG002 chr20 (`data/ug_chr20.cram`, GRCh38, about 30–40x), normal mode —
     the deep-coverage case (downsampling, high QD).
  4. User CRAM, whole genome, ploidy 2 (GATK estimated at about 4 hours on this Mac).
- **Speed and memory**, reported like Phase 1b: GATK vs rgatk at 1 thread and all cores on cases
  1, 3 and 4.
- **Determinism**: case 1 and 3 at 1, 2, 3 and all threads give identical records.
- Private data stays in git-ignored `data/`; committed results hold aggregate numbers only.

## Calls I made (correct me if wrong)

- Phase 3a is VCF output only; gVCF waits for 3b even though `-ERC GVCF` reuses most of this.
- The whole-genome run of the user's CRAM is part of the gate, not a nice-to-have, since GATK
  takes hours, not days.
- The public HG002 chr20 is run in normal mode too, as the high-depth test, although
  wgsextract-cli would call it in flow mode.
- `--native-pair-hmm-*` flags accepted and ignored, as Mac GATK does.
- rgatk never chooses between Java and GKL behaviour by platform: it always gives the Mac
  answer, on every OS.
- Spanning deletions are settled in the ordered output stage (workers hand over per-event state),
  not by speculation and redo.
- The work is planned as several plans run one after another, each ending green and merged:
  (1) Java-compat crate; (2) read pipeline and region cutting, gated on `--assembly-region-out`;
  (3) assembly and SW, gated on `-bamout`; (4) PairHMM, genotyping, annotations, VCF, gated on
  records; (5) parallelism, RNG replay, CLI, real-data gate and timings.

## Left to the builder

- Internal data structures, module boundaries inside `rgatk-hc`, memory layout.
- How the read-ahead model for RNG interleaving is expressed, as long as the fixture above passes.
- Which synthetic cases beyond the list above, as long as every branch the recon reports name in
  normal mode is exercised.
