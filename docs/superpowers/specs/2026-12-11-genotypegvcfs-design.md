# GenotypeGVCFs — design

Date: 2026-12-11. Plan 7 of the GATK/Picard port. It follows plan 6 (`2026-12-10-hc-gvcf-design.md`,
HaplotypeCaller `-ERC GVCF`) and the performance work (`2026-12-11-hc-performance-design.md`). Main
is at aa72fa3.

## Intent and why

When wgsextract-cli writes reference evidence, it runs `gatk GenotypeGVCFs` right after each
HaplotypeCaller `-ERC GVCF` run. That turns the gVCF into the variant VCF that every later step
reads. rgatk already writes the gVCF. This is the last step on that path, besides flow mode, that
still needs Java. The output must be the same as GATK 4.6.2.0's, and, as for the other tools, faster
and multithreaded.

GATK's behaviour, with file:line citations, is in
`docs/superpowers/research/2026-12-11-genotypegvcfs/genotypegvcfs.md` (written "the recon", §n
below; written by the Linux session, merged as PR #3). This design says what to build; the recon
says how GATK behaves.

## Decided by the user

- Scope stays GATK and Picard only, and only what wgsextract-cli calls.
- The approach (approved 2026-12-11):
  - a reader parses the gVCF;
  - workers re-genotype records in chunks;
  - one ordered stage keeps the upstream-deletion queue, the QD random draws and the writing,
    reusing the BGZF writer pipeline;
  - records carrying a `*` allele are finished in the ordered stage;
  - output is identical at any thread count.
- Truth is GATK 4.6.2.0 on macOS arm64. The standing goals hold (memory `rgatk-goals`):
  - output equal to GATK's, at every thread count;
  - pure Rust, GATK-compatible flags, GPL-3.0-or-later;
  - no OpenJDK or jgrapht source read;
  - code reaches `main` only through a PR with CI green on all three OSes.
- Private data stays local. Committed docs hold aggregate numbers only.

## What wgsextract-cli passes (commit 709de61; recon §0)

```
gatk GenotypeGVCFs -R <ref> -V <work>/raw.g.vcf.gz -O <staged gatk.vcf.gz> --tmp-dir <tmp>
```

- It runs once per ploidy partition: ploidy 1 for chrM and male X/Y outside the PARs, ploidy 2 for
  the rest.
- The input is always HaplotypeCaller's single-sample `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60`
  output with its `.tbi`.
- There is no `-L`, no `--sample-ploidy`, no `-all-sites` and no annotation argument.

## Goals

1. `rgatk GenotypeGVCFs`, and `gatk GenotypeGVCFs` through the symlink, accepts GATK's spellings of:
   - `-R`, `-V`, `-O`, `--tmp-dir`;
   - `--create-output-variant-index`, `--add-output-vcf-command-line`;
   - `--arguments_file`.

   Every other GATK option is accepted at its default and refused with a clear error otherwise,
   following `hc_options.rs`. The option table is checked against a captured `gatk GenotypeGVCFs
   --help`.
2. **Output.** Records and header lines equal Mac GATK's, except the new
   `##GATKCommandLine=<ID=GenotypeGVCFs,…>` line. That includes the input's HaplotypeCaller
   `##GATKCommandLine` and `##source` lines kept verbatim (recon §10).
   - `.vcf.gz` gives BGZF and `.tbi`; `.vcf` gives plain text.
   - BGZF and `.tbi` bytes are not compared with GATK's, as for HaplotypeCaller. rgatk's own
     `.gz` and `.tbi` bytes are the same at every thread count (the plan-6 pipeline rule).
3. **Threads.** Records are byte-identical at every `--RGATK_THREADS`. The run's one
   `JavaRandom(47382911)` draws QD fix-ups in file order (recon §8).
4. **Speed and memory.** On the whole-genome gVCF (about 59 M records), rgatk at 10 threads is
   clearly faster than GATK, and memory stays bounded and independent of the input size.

## Non-goals

- Multi-sample gVCFs, `gendb://` inputs.
- `-all-sites`, `--force-output-intervals`, `-L` and the other interval arguments, `--dbsnp`.
- Somatic mode, `-keep-combined`, and annotation changes (`-A`/`-AX`/`-G`).
- gVCFs from callers other than HaplotypeCaller. They are not refused by name, but nothing beyond
  HaplotypeCaller's record shapes is tested.

## Anti-goals

- Any record or header difference against Mac GATK on the gate corpus that is not understood and
  accepted by the user.
- Output that depends on the thread count.
- Re-implementing htsjdk's value decoding or Java's number printing by intuition: the recon's §5.2
  and §11 rules are ported exactly.

## Approaches considered

- **Threaded, chosen.**
  - A reader decompresses and parses.
  - Workers do the merge, gate 1, genotyping, annotations except the QD draw, and cleanup, for
    records without `*`.
  - One ordered stage replays the deletion queue, finishes `*` records, draws QD fix-ups and writes.
- *Single-threaded, like GATK.* Rejected: multithreading is a standing goal, and parsing 59 M lines
  alone justifies threads.
- *Per-contig parallel runs.* Rejected: the QD draws are one stream across the whole file, so an
  ordered stage is needed anyway, and contigs vary too much in size to balance.

## Design

### Parts, mapped to the recon

1. **CLI** (recon §1): `crates/rgatk/src/ggvcf_cmd.rs` and `ggvcf_options.rs`, on the
   `hc_cmd.rs`/`hc_options.rs` pattern. It also needs:
   - the tool in `main.rs`'s tool list and the symlink dispatch;
   - a `--help` fixture;
   - oracle-verified spelling rows;
   - `--tmp-dir` checked as HaplotypeCaller does.
2. **Startup checks** (recon §2):
   - the reference opens as in rgatk HaplotypeCaller (`rgatk_common::reference::open`: the
     `.fai`, or an in-memory index when there is none). GATK also requires a `.dict`; rgatk does
     not (see Calls I made);
   - an unindexed block-compressed gVCF is refused with GATK's message;
   - a plain `.g.vcf` without an index runs;
   - the sequence-dictionary validation compares names and lengths, as GATK does;
   - a gVCF contig missing from the reference fails at its first record, with GATK's message.
3. **The gVCF reader.** It decodes each record the way htsjdk's `AbstractVCFCodec` does for the
   fields used (recon §5.1–5.2):
   - INFO values kept as text, then re-typed through the input header's types;
   - FORMAT values as strings;
   - the phased flag from `|`;
   - the record end from `END`.

   Decompression may be parallel. The parser is the builder's choice, noodles `vcf` or rgatk's own,
   as long as these decoding rules hold.
4. **The merger for one record** (recon §5.1–5.2):
   - drop `<NON_REF>`;
   - keep the PL prefix and drop AD's last entry;
   - apply the merger's GT rules (`BEST_MATCH_TO_ORIGINAL` / `SET_TO_NO_CALL` and the GQ-0
     pre-steps);
   - clear QUAL and FILTER;
   - re-type INFO, set `DP` as a string, drop the stale keys.
5. **Genotyping** (recon §5.3–5.4, §6, §9):
   - `calculate_genotypes_vc` with the `PreferPls` assignment;
   - the same AF calculator and priors as HaplotypeCaller;
   - QUAL ≥ 30 emission, no `LowQual`;
   - subsetting that re-normalises PL and recomputes GQ, and carries the phased flag and PGT, PID,
     PS and SB unchanged;
   - GT re-derived in ascending allele order, so a `1|0` comes out `0|1` with PGT kept;
   - `reverse_trim_alleles`;
   - gates 1 and 2.
6. **Spanning deletions** (recon §6): one `UpstreamDeletions` queue for the whole run.
   - It records every record that passes the emit checks, even if gate 2 drops it later.
   - A `*` survives only if an earlier record's deletion covers it.
   - Workers return each record's deletion sizes. The ordered stage records them in file order, and
     genotypes a record with `*` itself, against the live queue.
7. **Annotations and cleanup** (recon §7, §6.6):
   - MQ from `RAW_MQandDP` (`%.2f`, no depth guard);
   - AC/AN/AF and ExcessHet recomputed;
   - FS and SOR from FORMAT `SB`, with the `> minCount` rules;
   - QD from the re-subset AD, else FORMAT DP;
   - rank sums and DP kept as merged, printed through `formatVCFDouble`;
   - SB removed, and `PGT=1|1` for hom-var.

   The QD fix-up is drawn in the ordered stage, once per written record with QD ≥ 35 (or NaN), in
   file order. The existing `QdValue` already splits it that way.
8. **Header** (recon §10):
   - a generic builder: the input's lines kept as text;
   - added the tool's `##source` and `##GATKCommandLine` (the tool name becomes a parameter of the
     existing helper), the non-raw annotation lines, `MLEAC`/`MLEAF`, FORMAT `RGQ`, INFO `DP` and
     FILTER `LowQual`;
   - `##GVCFBlock*` removed;
   - sorted and deduped as htsjdk does; a duplicated ID with different text is written twice.
9. **Threads** (recon §8): `par::run_ordered`-style ordering over chunks of records, not regions.
   - The reader hands out chunks.
   - Workers return per-record results: finished, deferred (`*`), dropped (only its deletion sizes
     matter), or failed.
   - The ordered stage replays them and writes through the BGZF pipeline.
   - The first error in file order wins.
   - The window is bounded by memory, as in HaplotypeCaller.
   - No downsampler, so the generator belongs to the ordered stage alone.

### Memory

Chunks are a bounded number of records. Results waiting for the ordered stage count against a byte
budget, as in `par.rs`'s `Window`. Nothing grows with the input size apart from the
upstream-deletion queue, which pops entries as the position moves on.

## Verification

- **Synthetic oracle goldens.**
  - Hand-made gVCFs (with `.tbi`) for each of recon §13's cases, run through
    `scripts/oracle/gatk GenotypeGVCFs`, under `tests/golden/ggvcf/`. They answer §13's open
    questions first; each answer becomes a test expectation.
  - The plan-6 synthetic gVCF goldens (`tests/golden/hc/gvcf/*.g.vcf`) also run through GATK
    GenotypeGVCFs as further goldens. They come with real HaplotypeCaller record shapes, `*` and
    phasing.
  - Every golden runs at 1, 2, 3 and 8 threads.
- **Real-data gate**: `scripts/gate/ggvcf.sh` runs GATK and rgatk GenotypeGVCFs on the plan-6 Mac
  GATK gVCF outputs (`data/hc/gvcf/<case>/gatk.g.vcf.gz`):
  - MT (ploidy 1);
  - X non-PAR (ploidy 1);
  - chr20;
  - ug10mb;
  - ug10mb with default bands;
  - the whole genome.

  It compares records and header, excluding the new `##GATKCommandLine` line, at 1 and 10 threads.
  The whole genome runs at 10 threads on the Mac; the Linux machine can add 32 threads.
- **Timings**: GATK against rgatk at 1 and 10 threads on chr20 and the whole genome.

## Calls I made (correct me if wrong)

- Single-sample HaplotypeCaller gVCFs are the tested scope. Multi-sample input is refused with a
  clear error, as for HaplotypeCaller.
- `-L` and other interval arguments are refused at non-defaults; wgsextract-cli never passes them.
- The reader's parser is left to the builder, under the decoding rules above. noodles `vcf`'s typed
  parsing may not match htsjdk's string-first decoding, so the builder decides after a quick check.
- The input index is required exactly where GATK requires it.
- The thread flag works as for HaplotypeCaller: N workers plus the reader and the ordered stage,
  plus the BGZF pipeline's threads.
- A reference without a `.dict` is accepted, as rgatk HaplotypeCaller already does; GATK refuses
  it. The output is unaffected, and wgsextract-cli always has a `.dict`.
- A gVCF that mixes ploidies is handled per genotype, as GATK does (recon §5.3). wgsextract-cli
  writes one ploidy per file, so one small golden covers it.

## Left to the builder

- Crate layout. Suggested: a `ggvcf` module in `rgatk-hc`, reusing its calling and annotation code
  and `vcf_out.rs`; or a new crate if that reads better.
- The parser and the chunk size.
- Whether `*` records limit throughput when finished in the ordered stage. Measure on chr20 first.
  If they do, workers can compute both outcomes (the `*` kept and the `*` dropped) and the
  ordered stage picks one.
- How the existing `calculate_genotypes_vc` takes the `PreferPls` and assignment variants.
- The task order. The recon's §14 order is a reasonable default: oracle goldens first.
