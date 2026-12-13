# Differential corpus: htslib, samtools and bcftools test files

Date: 2026-12-12 (first run); rerun 2026-12-13 after the B1–B8 fixes. Harness:
`scripts/oracle/hts-corpus.sh`. GATK 4.6.2.0 (Picard 3.4.0, htsjdk 4.2.0, Java 17, `GATK_XMX=4g`)
against rgatk built with `cargo build --release`, macOS arm64: at `3a04d99` for the first run, at
`d3de238` (all eight fixes) for the rerun. `TZ=America/St_Johns` for both tools. Scratch output in
`data/hc/corpus/` (git-ignored).

**Status after the fixes:** all eight rgatk bugs found here (B1–B8) are fixed. Every row that was
SAME is still SAME, and every remaining DIFF row is an accepted divergence (K1–K8; K9 and K10 have no corpus row). The tables
below give the rerun's figures; the first run's are kept where they explain the change.

## Inputs

| Repo | Commit | Commit date |
|---|---|---|
| htslib | `c01ee6b5986eba4de29a620b15decfccf2fb4d42` | 2026-12-11 |
| samtools | `9683f68b47f6b733dd98b0379ce56d04d6cc370b` | 2026-11-26 |
| bcftools | `a7a5daf7048ce15c23bb1f06c719b17df16e1c26` | 2026-12-12 |

The repos hold 524 alignment files (`*.sam`, `*.sam.gz`, `*.bam`, `*.cram`). The harness derives
these variants with samtools 1.25:

- `[bam]`: each SAM as BAM, record order kept (421);
- `[cram2.1]`, `[cram3.0]` and `[cram3.1]`: the 40 `htslib/test/**/<ref>#*.sam` files as CRAM
  against `<ref>.fa`, which is what htslib's `test.pl` does (120). This samtools build cannot write
  CRAM 4.0;
- `[refhdr]`: HaplotypeCaller only. A sorted BAM or CRAM whose reference matches by contig name
  but not by length gets the FASTA's `@SQ` lines. The mpileup tests use a 4.2 kb piece of chr17
  as contig `17` with hg19 lengths in the header;
- `[+rg]`: HaplotypeCaller only. A sorted, referenced variant with no `@RG SM` gets
  `addreplacerg -r ID:corpus -r SM:corpus`, keeping the format and the CRAM version.

That makes 1332 input variants. Every `*.fa`/`*.fasta` in the repos (171 usable) is copied to the
scratch directory with a samtools `.fai` and `.dict`. Each input gets the one FASTA that holds all
its `@SQ` names and lengths (and M5 when both have one). Preference goes to a FASTA in the same
directory, then to one whose name prefixes the input's (htslib `<ref>#x.sam`), then to the one
with the fewest extra contigs. When nothing matches exactly, a FASTA in the same directory that
shares contig names is used (`[refhdr]` above). Inputs are copied to sanitised names, because
`#` is not safe in GATK paths.

**What a row means.** One row of `summary.tsv` is one (case, input variant) pair, run once
under each tool. A source file therefore counts once per variant it yields: the md case's 1065
rows are 524 source files plus 421 `[bam]` and 120 `[cram*]` conversions. No variant appears
twice, and each gets at most one reference. Each HaplotypeCaller case has 1332 rows, one per
variant, including SKIP rows.

**Expectation tags.** Some inputs are tagged `expect_fail`, following the test drivers:

- samtools `test.pl` `test_quickcheck`: `want_fail` unless the name contains `.ok.`;
- `test_markdup` lines 3878-3881 and `test_fixmate` line 3690: `expect_fail`. Here samtools
  refuses the order or a missing MC/MS tag, which is tool-specific;
- `test_stats` lines 3493-3495: barcode files;
- htslib `test/base_mods/base-mods.tst` lines 58-63: `N`, meaning a non-zero exit is expected.

Variants inherit the tag of their source file. That is 15 source files and 29 rows per case.
`quickcheck/10.quickcheck.notargets.bam` stays `valid`: it fails plain quickcheck only for lack
of targets and passes `quickcheck -u`. `want_fail` tests that fail because of an option (index or
sort argument errors, `addreplacerg -R` of a missing ID) leave their file `valid`. bcftools
`test.pl` marks no alignment input as failing.

## Cases

Both tools get the same argument list. Each tool's outputs go to its own directory.

| Case | Command |
|---|---|
| md | `MarkDuplicates -I in -O out.bam -M metrics.txt [-R ref]` (`-R` for CRAM) |
| mdflow | md plus wgsextract-cli's flags: `--VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0` |
| hc | `HaplotypeCaller -R ref -I in -O out.vcf.gz --sample-ploidy 2` |
| hcgvcf | hc with `-ERC GVCF -O out.g.vcf.gz` |
| ggvcf | `GenotypeGVCFs -R ref -V <that tool's own out.g.vcf.gz> -O out.vcf.gz` |
| hcflow | hc with `--flow-mode ADVANCED`, only for reads with Ultima `tp` tags: none found, so no rows |

mdflow was added because rgatk implements MarkDuplicates in flow mode only, so md alone could not
compare outputs. The HaplotypeCaller cases run on every BAM or CRAM variant that `samtools index`
accepts and that has a reference. SAM files are covered through their `[bam]` variant. Indexes
are created where the repo ships none.

Comparison, in this order:

1. Records: `samtools view --no-PG`, or the VCF body.
2. Header: BAM without each tool's own MarkDuplicates `@PG`, whose `VN` and `CL` differ by
   design; VCF without `##GATKCommandLine`.
3. Metrics without `#` lines.

## Totals

After the B1–B8 fixes (rgatk `d3de238`):

| Case | SAME | DIFF_OUTPUT | DIFF_EXIT | BOTH_FAIL | SKIP | rows |
|---|---:|---:|---:|---:|---:|---:|
| md | 0 | 0 | 121 | 944 | 0 | 1065 |
| mdflow | 32 | 2 | 38 | 993 | 0 | 1065 |
| hc | 260 | 0 | 45 | 291 | 736 | 1332 |
| hcgvcf | 257 | 0 | 37 | 302 | 736 | 1332 |
| ggvcf | 257 | 0 | 0 | 0 | 1075 | 1332 |
| **all** | **806** | **2** | **241** | **2530** | **2547** | 6126 |

First run (rgatk `3a04d99`, before the fixes):

| Case | SAME | DIFF_OUTPUT | DIFF_EXIT | BOTH_FAIL | SKIP | rows |
|---|---:|---:|---:|---:|---:|---:|
| md | 0 | 0 | 121 | 944 | 0 | 1065 |
| mdflow | 16 | 18 | 39 | 992 | 0 | 1065 |
| hc | 200 | 15 | 86 | 295 | 736 | 1332 |
| hcgvcf | 200 | 12 | 78 | 306 | 736 | 1332 |
| ggvcf | 200 | 12 | 0 | 0 | 1120 | 1332 |
| **all** | **616** | **57** | **324** | **2537** | **2592** | 6126 |

What changed, row by row (no other verdict changed):

- mdflow: the 16 B1 rows became SAME; the B8 row became BOTH_FAIL, both tools giving GATK's
  `Unrecognized CigarOperator: 9`;
- hc and hcgvcf: 45 DIFF_EXIT rows each became SAME (B3 38, B4 3, B5 1, B6 1, B7 1, B8 1), and
  so did the B2 DIFF_OUTPUT rows (hc 15, hcgvcf 12). Four BOTH_FAIL rows per case became DIFF_EXIT:
  the `[cram3.1]` variants of the files B4, B5 and B6 hit. GATK refuses CRAM 3.1, and rgatk used
  to fail on them as well; now it reads them, so they join K4;
- ggvcf: the 12 B2 rows became SAME, and 45 rows that were SKIP (no gVCF from rgatk) now run, all
  SAME. Only those 45 needed new GATK runs; every other GATK result was reused.

By expectation: all 29 `expect_fail` rows of md and of mdflow are BOTH_FAIL, which is the desired
outcome. In the HaplotypeCaller cases every `expect_fail` row is a SKIP: 17 have no reference
and 12 are SAM. So no tool accepted a bad file, but HaplotypeCaller saw none of the 15 bad files.
The `valid` rows hold every divergence. These rows are unchanged by the fixes.

What the SAME rows cover:

- mdflow compared 1942 records, 1360 of them flagged duplicate. (The first run's 1958 and 1366
  counted every row both tools completed, including the DIFF_OUTPUT rows; K7's 2 rows hold the
  other 16 records.);
- hc compared 225 variant records from 40 inputs that call anything (first run: 114 from 25);
- hcgvcf compared 19,183 gVCF records (first run: 9,184);
- ggvcf matched on all 257 pairs.

HaplotypeCaller SKIP reasons, per case:

- 423 are SAM files, covered by their `[bam]` row;
- 297 have no reference that holds their `@SQ` lines (markdup, fixmate, sort, tlen, fastq and
  others have no FASTA);
- 16 are not coordinate-sorted.

ggvcf skips those 736 too, and 339 more inputs where at least one tool wrote no gVCF (first run:
384).

## Divergences

Every DIFF_OUTPUT and DIFF_EXIT row is classified below. Row counts are given as
mdflow / hc / hcgvcf / ggvcf where they apply.

### Real rgatk bugs (8, all fixed)

Rows are the first run's. Commits are on the `hts-corpus` branch. After the fixes each row is
SAME, or both tools fail with GATK's message (see "What changed" under Totals).

| # | Rows (first run) | Input files (examples) | Tool | Symptom | Cause | Fixed |
|---|---|---|---|---|---|---|
| B1 | mdflow 16 DIFF_OUTPUT | `htslib/test/xx#rg.sam [bam]`, `samtools/test/dat/view.002.sam [bam]`, `samtools/test/reheader/hdr.sam [bam]`, ... (every input with `@HD VN:1.4`/`1.5`) | MarkDuplicates | `@HD VN:1.4` (or 1.5) kept; GATK writes `VN:1.6` | Picard `MarkDuplicates.java:287` `header.clone()` round-trips the header through `SAMTextHeaderCodec.encode(writer, header)`, which writes `CURRENT_VERSION` 1.6 (`SAMFileHeader.java:396-406`, `SAMTextHeaderCodec.java:494-505`); rgatk kept the input's VN | `64026cb`: rgatk always writes `@HD VN:1.6`, then the input's other `@HD` fields in order. All 16 rows SAME |
| B2 | hc 15, hcgvcf 12, ggvcf 12 (inherited) DIFF_OUTPUT | `bcftools/test/mpileup/mpileup.{1,2,3}.{bam,cram,sam [bam]}`, `samtools/test/dat/mpileup.{1,2,3}.sam [bam]`, `samtools/test/mpileup/xx#depth{1,2,3}.sam [bam] [+rg]` (every input with `@SQ AS`) | HaplotypeCaller | `##contig=<ID=17,length=4200>` where GATK writes `...,assembly=NCBI37>` | HC's VCF contig lines come from the reads' dictionary (`HaplotypeCaller.java:269`) via `VCFHeader.setSequenceDictionary`, which adds `assembly=` from `@SQ AS` (`VCFHeader.java:296-297`, `VCFContigHeaderLine.java:64-71`); rgatk's `vcf_out.rs` wrote ID and length only. GenotypeGVCFs is not at fault: rgatk's GenotypeGVCFs on GATK's gVCF gives GATK's output exactly | `332b212` (test counts `7363378`): `assembly=`, quoted and escaped as htsjdk does. All 39 rows SAME |
| B3 | hc 39, hcgvcf 38 DIFF_EXIT | `bcftools/test/mpileup/mpileup.4.cram` (CRAM 2.1), every `htslib/test/*#*.sam [cram2.1]` | HaplotypeCaller | `container header checksum mismatch`; GATK reads the file | HC's reader (`rgatk-hc/src/reads.rs`) passed any CRAM to noodles, which parses 3.x containers only. CRAM 2.1 containers have no CRC32, so this is not a checksum error | `d3de238` (helpers moved in `091c2b2`): an rgatk-common adapter rewrites a CRAM 2.1 stream as 3.0 (CRC32s added, container lengths and landmarks fixed, the EOF container mapped), and noodles reads the result. Versions other than 2.1, 3.0 and 3.1 fail with GATK's `CRAM version X.Y is not supported` (the CRAM 2.0 rows below now carry that message from both tools). hc 38 and hcgvcf 38 rows SAME; `xx#rg.sam [cram2.1]` in hc is now K6 (two samples) |
| B4 | hc 3, hcgvcf 3 DIFF_EXIT; also exit 101 in 5 BOTH_FAIL rows | `bcftools/test/mpileup/indel-AD.1.cram`, `htslib/test/c1#bounds.sam [cram3.0] [+rg]`, `htslib/test/xx#repeated2.sam [cram3.0] [+rg]`; MarkDuplicates also panicked on `indel-AD.1.cram` (masked by GATK's flow-mode paired-read refusal) | HaplotypeCaller, MarkDuplicates | panic, exit 101: `noodles-cram-0.104.0/src/record/sequence/iter.rs:30: range start index 687 out of range for slice of length 686` | a CRAM read whose alignment runs past the end of its contig (a read at 532 spanning 157 reference bases on a 686 bp contig; reads past `c1`'s 10 bp). noodles indexed the reference past its end. htsjdk reads each missing reference base as `N` (`CRAMRecordReadFeatures.restoreReadBases`) | `a6d4e63` (noodles-cram 0.104.0 vendored unmodified), `0301151` (patch), `b1cccef` (test): the vendored, patched noodles-cram under `vendor/noodles-cram/` (changes listed in its `RGATK-PATCHES.md`) reads missing bases as `N` and checks the slice MD5 over the span clipped to the contig end, as htsjdk does. All 6 rows SAME; no rgatk panic remains in the corpus |
| B5 | hc 1, hcgvcf 1 DIFF_EXIT | `htslib/test/auxf#values.sam [cram3.0]` | HaplotypeCaller | `invalid hex`; GATK and the BAM variant succeed | a `H`-type tag in lower case (`H1:H:dead00beef`) decoded from CRAM. The CRAM decoder keeps it; noodles-bam's encoder, used to turn the CRAM record into a BAM record, accepts only upper-case hex. htsjdk decodes `H` with `Character.digit(c, 16)`, so either case works | `37dd1bf`: an rgatk-common helper upper-cases the hex and encodes again when the encoder refuses it; hex that is not hex at all is still an error. Both rows SAME |
| B6 | hc 1, hcgvcf 1 DIFF_EXIT | `htslib/test/xx#minimal.sam [cram3.0] [+rg]` | HaplotypeCaller | `number would be zero for non-zero type`; GATK and the `[bam] [+rg]` variant succeed | **Corrected:** not zero-length CIGAR operations (the first version of this document said so). samtools writes the container and slice holding the `yy` reads with alignment start 4 and **alignment span 0**, because those reads consume no reference (slice MD5 `d41d8cd9…`, the MD5 of nothing). noodles required a non-zero span in the container and slice headers' reference context. htsjdk accepts span 0 and checks the MD5 over `min(span, refLen)` bases (`Slice.java:694-703`) | `0301151`: the vendored noodles-cram patch accepts span-0 containers and slices, and lets a slice without a `QS` block yield the 0 quality scores its zero-length reads need. Both rows SAME |
| B7 | hc 1, hcgvcf 1 DIFF_EXIT | `bcftools/test/mpileup/mpileup-SCR.bam` | HaplotypeCaller | `number too small to fit in target type`; GATK calls it | records with PNEXT `-155264056` and RNEXT `*`; noodles rejects a mate position below -1, htsjdk keeps `PNEXT + 1` | `38d39ee`: HC reads raw BAM blocks and takes PNEXT raw, as htsjdk does. Both rows SAME |
| B8 | mdflow 1, hc 1, hcgvcf 1 DIFF_EXIT | `samtools/test/dat/view.003.expected.sam [bam]` | MarkDuplicates, HaplotypeCaller | a BAM CIGAR op code 9 (`B`) on an unmapped read. MarkDuplicates: rgatk exited 0 where GATK fails (`Unrecognized CigarOperator: 9`, `BinaryCigarCodec.java:87`). HaplotypeCaller: rgatk failed (`invalid kind`) where GATK calls the file | htsjdk decodes a BAM CIGAR lazily. **HaplotypeCaller path (traced):** the interval filter on the reads query computes `getAlignmentEnd` only for reads without the unmapped flag (`BAMQueryMultipleIntervalsIteratorFilter.java:42-49`, `SAMRecord.java:610-619`), and `MappedReadFilter` rejects unmapped reads before any filter that reads the CIGAR. So GATK's HaplotypeCaller never decodes an unmapped read's CIGAR, but fails (`Unrecognized CigarOperator: 9`, exit 3) on a mapped one. Picard MarkDuplicates decodes the CIGAR of every record it writes (`BAMRecordCodec.encode` → `getCigar()`). rgatk HC decoded every CIGAR with noodles; rgatk MarkDuplicates copied unmapped records raw and never checked | HC `38d39ee`: CIGAR op codes decoded as htsjdk does, skipped for unmapped reads, `Unrecognized CigarOperator: N` on a mapped read (exit 1). MarkDuplicates `ad46980`, `5acfd12`: a written record with an op code above 8 fails with that message. hc and hcgvcf rows SAME; the mdflow row is BOTH_FAIL with GATK's message |

### Known or accepted divergences (10 kinds, 243 rows; K9 and K10 have no row)

| # | Rows | Inputs | Tool | Divergence | Why accepted |
|---|---|---|---|---|---|
| K1 | md 121 DIFF_EXIT | every input GATK's non-flow MarkDuplicates completes | MarkDuplicates | rgatk: `supports only --FLOW_MODE true` | documented scope (README) |
| K2 | mdflow 31 DIFF_EXIT | SAM inputs GATK accepts (e.g. `htslib/test/index.sam`) | MarkDuplicates | rgatk: `SAM is not supported` | documented (README, "Input must be a coordinate-sorted BAM or CRAM"); their `[bam]` variants are compared |
| K3 | mdflow 3 DIFF_EXIT | `htslib/test/*#*.sam [cram2.1]` | MarkDuplicates | rgatk: `CRAM 2.x is not supported` | documented (`--INPUT` help: "CRAM 3.x"). Left out of the B1–B8 fixes on purpose: wgsextract-cli runs MarkDuplicates only on BAMs it has just sorted. HaplotypeCaller's CRAM 2.1 adapter (B3, in rgatk-common) could serve MarkDuplicates later. It is still a gap against GATK, which reads 2.1 |
| K4 | mdflow 3, hc 37, hcgvcf 37 DIFF_EXIT | `[cram3.1]` variants | all | GATK: `CRAM version 3.1 is not supported`; rgatk reads them | documented (README: CRAM 3.1 input accepted, GATK reads only 2.1/3.0). hc and hcgvcf have 4 more rows than in the first run: the `[cram3.1]` variants of `auxf#values` (B5), `c1#bounds` and `xx#repeated2` (B4) and `xx#minimal` (B6) were BOTH_FAIL while rgatk also failed on them |
| K5 | mdflow 1 DIFF_EXIT | `samtools/test/sort/name3.sort.expected.sam [bam]` | MarkDuplicates | rgatk refuses queryname order; GATK flags duplicates in queryname mode | documented (README) |
| K6 | hc 8 DIFF_EXIT | `htslib/test/xx#rg.sam [bam]` / `[cram2.1]` / `[cram3.0]` (x1, x2), `samtools/test/stat/11_target.{bam,sam [bam]}` (and `[refhdr]`), `samtools/test/mpileup/indels.sam [bam] [refhdr]` | HaplotypeCaller | rgatk refuses a header with 2 samples; GATK calls them jointly | documented (README: one sample). The `[cram2.1]` row was hidden by B3 in the first run. In GVCF mode GATK refuses them too (`-ERC` needs a single sample), so hcgvcf has no K6 row |
| K7 | mdflow 2 DIFF_OUTPUT | `htslib/test/ce#tag_padded.sam [cram3.0]`, `ce#tag_depadded.sam [cram3.0]` | MarkDuplicates | CRAM reads stored with QNAME `*` come out named `5`, `6`, `7` (their record numbers); GATK keeps `*`. The headers now match (B1 is fixed); the records differ | documented (`2026-12-markdup-cram.md`, "Missing read name") |
| K8 | none (the corpus writes BAM only) | a read that runs past the end of its contig, as in `indel-AD.1.cram` | MarkDuplicates | with CRAM output (`-O x.cram`), rgatk stops with an error naming the read and suggests BAM output; GATK writes it. CRAM input of such reads, and BAM output, work since B4 | documented (README, "CRAM"; `2026-12-markdup-cram.md`, "Known differences (CRAM)") |
| K9 | none (no corpus row, no known writer) | a multi-reference CRAM slice holding a read that starts past its contig's end | HaplotypeCaller, MarkDuplicates | GATK fails with `Requested start … is beyond the sequence length`: htsjdk fetches the reference per record in a multi-ref slice (`Slice.java:493-505` → `CRAMReferenceRegion.java:166-170`). rgatk, through the vendored noodles-cram, checks only the slice start and decodes the read with `N` bases, exit 0 | documented here, in `vendor/noodles-cram/RGATK-PATCHES.md` and in `2026-12-markdup-cram.md`; a code fix is deferred (Follow-ups) |
| K10 | none (pre-existing; no corpus row) | a CRAM slice whose stored MD5 is all zeros, read with a wrong reference | HaplotypeCaller, MarkDuplicates | htsjdk always checks the slice MD5 (`Slice.java:678-692`) and fails on a mismatch. noodles skips the check when the stored MD5 is all zeros (`vendor/noodles-cram/src/io/reader/container/slice.rs:521-530`), so rgatk decodes against the wrong reference without an error | documented here, in `vendor/noodles-cram/RGATK-PATCHES.md` and in `2026-12-markdup-cram.md`; predates the branch |

The `expect_fail` rows are accepted as they are: all of them are BOTH_FAIL (md, mdflow) or SKIP
(the HaplotypeCaller cases); see "By expectation" under Totals.

### GATK nondeterminism: none observed

Every GATK run happened once, so run-to-run variation was not measured. The rerun reused every
GATK result except the 45 new GenotypeGVCFs rows, which ran once.

### Harness errors: 0 remaining

The first pass reported 16 extra mdflow header DIFF_OUTPUTs. They came from the `@PG` line that
`samtools view -H` appends with its own command line, plus the two tools' MarkDuplicates `@PG` VN.
Both are now excluded (`--no-PG`, and the tools' own MarkDuplicates `@PG`). GATK's message
extraction also mis-read one binary log (`Binary file matches`); it now uses `grep -a`. The rerun
reused every GATK result.

## BOTH_FAIL on `valid` inputs, by GATK's first error

Each row below says why GATK refuses the input (rerun figures). rgatk also refuses all of them, but
often first for a different reason: its scope (SAM, non-flow MarkDuplicates, sort order, CRAM 2.x
in MarkDuplicates) is narrower than GATK's input rules. So BOTH_FAIL does not show that rgatk
enforces the same rule.

| GATK first error | md | mdflow | hc | hcgvcf |
|---|---:|---:|---:|---:|
| Picard: `@HD SO` neither coordinate nor queryname | 281 | 254 | | |
| Picard NPE: paired read without `@RG` (`MarkDuplicates.java:558`) | 241 | | | |
| htsjdk STRICT/parse: invalid SAM record or header (md runs at the default STRICT) | 179 | | | |
| htsjdk STRICT: `@RG` without `SM` | 114 | | | |
| Picard flow mode: paired reads | | 520 | | |
| Picard flow mode: AIOOBE in `getFlowSumOfBaseQualities`, read with QUAL `*` | | 103 | | |
| htsjdk: CRAM 3.1 unsupported | 42 | 39 | 35 | 35 |
| htsjdk: `@SQ LN` > 2^31-1 (`htslib/test/longrefs`, `samtools/test/large_pos`) | 40 | 40 | 7 | 7 |
| htsjdk: records out of coordinate order | 14 | | | |
| CRAM without a resolvable reference (`samtools/test/quickcheck/6,7.*.ok.cram`) | 2 | 2 | | |
| htsjdk: CRAM 2.0 unsupported | 1 | 1 | 2 | 2 |
| htsjdk: CIGAR op `B` (`samtools/test/dat/view.003*.sam`) | | 4 | 1 | 1 |
| htsjdk: illegal `@SQ` name `chr1,chr3` (`htslib/test/colons.bam`) | 1 | 1 | | |
| HC: no `@RG SM`, by design: each such input also runs as `[+rg]` (hcgvcf: see below) | | | 155 | 163 |
| HC: reads and reference lengths differ, by design: each such input also runs as `[refhdr]` | | | 70 | 70 |
| HC: reads without an RG tag under an `@RG` header (SamplePartitioner) | | | 12 | 12 |
| HC: `=` in SEQ (non-IUPAC base `61`) | | | 6 | 6 |
| HC: `Graph must have ref source and sink vertices` (`samtools/test/mpileup/Issue2363.sam`) | | | 3 | 3 |
| HC GVCF: contig `xp` missing from the reference (`samtools/test/mpileup/xx#depth*.sam`) | | | | 3 |
| **valid BOTH_FAIL** | 915 | 964 | 291 | 302 |

Changes from the first run: hc and hcgvcf CRAM 3.1 lost the 4 rows each that moved to K4, and
mdflow CIGAR op `B` gained the B8 row (`view.003.expected.sam [bam]`). In hcgvcf the 163 rows of
the `@RG SM` line are those 155 inputs plus the 8 two-sample inputs of K6: for all of them GATK's
first error is `-ERC` "Can only be used in single sample mode".

In the HaplotypeCaller cases rgatk usually gives GATK's own message (sample partitioner,
non-IUPAC base, assembly graph, missing contig, and since the fixes CRAM version 2.0 and CIGAR op
`B` on a mapped read). The exceptions are the sample checks (no sample, two samples) and the CRAM
3.1 rows, which rgatk reads and then refuses for another reason, mostly a missing `@RG SM`.
In MarkDuplicates the CRAM 2.0 row still gets rgatk's own `CRAM 2.x is not supported` (K3).

None of these rows is a harness fault. The md command runs at GATK's default STRICT validation,
as the case defines it; mdflow's `SILENT` is what removes the STRICT families.

## Reproducing

    cargo build --release
    scripts/oracle/hts-corpus.sh                  # about 1 h the first time (one GATK JVM at a time)
    ONLY='htslib/test/ce#5.sam' scripts/oracle/hts-corpus.sh   # one family; GATK runs are reused

Per-run logs, commands, exits and diffs are in `data/hc/corpus/runs/<case>/<id>/{gatk,rgatk}/`.
The summary is `data/hc/corpus/summary.tsv`.

## Follow-ups (deferred)

Copied from the git-ignored review ledger so they survive the merge. None changes a result in the
corpus; K9 and K10 above are the divergences they relate to.

- T1: GO/SS header-line order is pinned only by a unit test; the golden covers VN/SO only.
- T2: no unit case for a backslash-quote or a quote-only `@SQ AS` value (`vcf_out.rs`; the code handles it).
- T3: golden `mate_neg.p2` does not pin the negative PNEXT value (needs a forward read with RNEXT = PNEXT < 0 and small TLEN); the unit test `pnext_below_minus_one_is_htsjdk_mate_start` does.
- T3: first assert of `read_block_splits_on_block_size` is vacuous (`crates/rgatk-hc/src/reads.rs:1233`; the next two cover truncation).
- T3: `scripts/oracle/sam-raw-pnext-bam.py:62` can leave `out.bam.part` in `tests/golden/hc/inputs/`; the file has a shebang but mode 644.
- T3: raw POS below -1 is now accepted (`wrapping_add`), GATK behaviour unverified, no fixture; `-VS STRICT` is ignored (pre-existing).
- T4: no test for a mapped secondary or supplementary read with CIGAR op 9 (same code path as the primary read).
- T5: replace the 2 vendored visibility changes (`RGATK-PATCHES.md`, "Test access") with `cram::fs::index` in `cram_decode.rs`, at the next re-vendor.
- T5: code fix for K9 (check the reference range per record in a multi-ref slice).
- T5: "Requested start" uses the FASTA length, htsjdk uses `@SQ LN`; moot for HC (`validate_dictionaries` requires equal lengths), MarkDuplicates only.
- T6: no direct test of `write_as_bam`'s fallback branches with an invalid `H` tag (`XZ:H:zz`) on a `cram::Record`.
- T6: no golden for a non-hex CRAM `H` tag (GATK exit 3 claimed from htsjdk's `NumberFormatException`; needs an oracle run).
- T7: `crates/rgatk-common/src/cram21.rs:8-9` gives the wrong reason; noodles keeps a 2.1 slice header's tail bytes as opaque `optional_tags` (`vendor/noodles-cram/.../slice/header.rs:40,85`) and never reads them.
- T7: golden `synthetic.cram21.L` does not catch a seek that ignores its target (unit test `seek_to_any_container_offset` does); optionally add a real htsjdk issue-1452 file.
- T7: `README.md:284`, the HC Input bullet, is not rewrapped.
- Review M4: the "op code > 8 is `Unrecognized CigarOperator`" rule exists twice (`reads.rs:852-890`, `rgatk-markdup/src/record.rs:324`) and `read_up_to` three times (`reads.rs:476`, `cram21.rs:256`, `rgatk-hc/src/ggvcf/reader.rs:364`); move into rgatk-common.
- Review M5: `CramInput::open` (`cram21.rs:225`) makes the caller detect the version; MarkDuplicates does not use `check_cram_version` (`rgatk-markdup/src/error.rs:17`) and prints `CRAM 2.x is not supported` instead of GATK's `CRAM version X.Y is not supported` (K3).
- Review M6: `with_contig_assemblies` re-parses the length from the formatted `##contig` line (`crates/rgatk-hc/src/vcf_out.rs:318-336`); pass the assemblies into `finish` instead.
- Review M7: the vendored crate's own unit tests never run in CI (`clone_into_vec` feature branches, `decode_take` 0-byte checks); run them in CI or re-check by hand at the next re-vendor.
- Review M8: `NOTICE:186`, the noodles-cram entry lacks the `____` separator the other entries use.
- Review M9: `scripts/oracle/hts-corpus.sh:57,59` default `HTS_REPOS` and `HTS_BIN` to `/Users/teemu/...`; make them required or relative.
- Review M10: `scripts/oracle/hts-corpus.sh:380` reuses a GATK run when only the paths in the command line are unchanged (put a `cksum` of the input in `cmd`), and `park` (`:348`) overwrites an earlier `*.stale` with `mv -f`.
