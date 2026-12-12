# Differential corpus: htslib, samtools and bcftools test files

Date: 2026-12-12. Harness: `scripts/oracle/hts-corpus.sh`. GATK 4.6.2.0 (Picard 3.4.0, htsjdk 4.2.0,
Java 17, `GATK_XMX=4g`) against rgatk built at `3a04d99` (`cargo build --release`), macOS arm64.
`TZ=America/St_Johns` for both tools. Scratch output in `data/hc/corpus/` (git-ignored).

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

| Case | SAME | DIFF_OUTPUT | DIFF_EXIT | BOTH_FAIL | SKIP | rows |
|---|---:|---:|---:|---:|---:|---:|
| md | 0 | 0 | 121 | 944 | 0 | 1065 |
| mdflow | 16 | 18 | 39 | 992 | 0 | 1065 |
| hc | 200 | 15 | 86 | 295 | 736 | 1332 |
| hcgvcf | 200 | 12 | 78 | 306 | 736 | 1332 |
| ggvcf | 200 | 12 | 0 | 0 | 1120 | 1332 |
| **all** | **616** | **57** | **324** | **2537** | **2592** | 6126 |

By expectation: all 29 `expect_fail` rows of md and of mdflow are BOTH_FAIL, which is the desired
outcome. In the HaplotypeCaller cases every `expect_fail` row is a SKIP: 17 have no reference
and 12 are SAM. So no tool accepted a bad file, but HaplotypeCaller saw none of the 15 bad files.
The `valid` rows hold every divergence.

What the SAME rows cover:

- mdflow compared 1958 records, 1366 of them flagged duplicate;
- hc compared 114 variant records from 25 inputs that call anything;
- hcgvcf compared 9184 gVCF records;
- ggvcf matched on all 200 pairs.

HaplotypeCaller SKIP reasons, per case:

- 423 are SAM files, covered by their `[bam]` row;
- 297 have no reference that holds their `@SQ` lines (markdup, fixmate, sort, tlen, fastq and
  others have no FASTA);
- 16 are not coordinate-sorted.

## Divergences

Every DIFF_OUTPUT and DIFF_EXIT row is classified below. Row counts are given as
mdflow / hc / hcgvcf / ggvcf where they apply.

### Real rgatk bugs (8)

| # | Rows | Input files (examples) | Tool | Symptom | Cause |
|---|---|---|---|---|---|
| B1 | mdflow 16 DIFF_OUTPUT | `htslib/test/xx#rg.sam [bam]`, `samtools/test/dat/view.002.sam [bam]`, `samtools/test/reheader/hdr.sam [bam]`, ... (every input with `@HD VN:1.4`/`1.5`) | MarkDuplicates | `@HD VN:1.4` (or 1.5) kept; GATK writes `VN:1.6` | Picard `MarkDuplicates.java:287` `header.clone()` round-trips the header through `SAMTextHeaderCodec.encode(writer, header)`, which writes `CURRENT_VERSION` 1.6 (`SAMFileHeader.java:396-406`, `SAMTextHeaderCodec.java:494-505`); rgatk keeps the input's VN |
| B2 | hc 15, hcgvcf 12, ggvcf 12 (inherited) DIFF_OUTPUT | `bcftools/test/mpileup/mpileup.{1,2,3}.{bam,cram,sam [bam]}`, `samtools/test/dat/mpileup.{1,2,3}.sam [bam]`, `samtools/test/mpileup/xx#depth{1,2,3}.sam [bam] [+rg]` (every input with `@SQ AS`) | HaplotypeCaller | `##contig=<ID=17,length=4200>` where GATK writes `...,assembly=NCBI37>` | HC's VCF contig lines come from the reads' dictionary (`HaplotypeCaller.java:269`) via `VCFHeader.setSequenceDictionary`, which adds `assembly=` from `@SQ AS` (`VCFHeader.java:296-297`, `VCFContigHeaderLine.java:64-71`); rgatk's `vcf_out.rs:257` writes ID and length only. GenotypeGVCFs is not at fault: rgatk's GenotypeGVCFs on GATK's gVCF gives GATK's output exactly |
| B3 | hc 39, hcgvcf 38 DIFF_EXIT | `bcftools/test/mpileup/mpileup.4.cram` (CRAM 2.1), every `htslib/test/*#*.sam [cram2.1]` | HaplotypeCaller | `container header checksum mismatch`; GATK reads the file | HC's reader (`rgatk-hc/src/reads.rs:235`) passes any CRAM to noodles, which parses 3.x containers only. CRAM 2.1 containers have no CRC32, so this is not a checksum error. MarkDuplicates names it (`CRAM 2.x is not supported`, documented); HC has neither the check nor the documentation |
| B4 | hc 3, hcgvcf 3 DIFF_EXIT; also exit 101 in 5 BOTH_FAIL rows | `bcftools/test/mpileup/indel-AD.1.cram`, `htslib/test/c1#bounds.sam [cram3.0] [+rg]`, `htslib/test/xx#repeated2.sam [cram3.0] [+rg]`; MarkDuplicates also panics on `indel-AD.1.cram` (masked by GATK's flow-mode paired-read refusal) | HaplotypeCaller, MarkDuplicates | panic, exit 101: `noodles-cram-0.104.0/src/record/sequence/iter.rs:30: range start index 687 out of range for slice of length 686` | a CRAM read whose alignment runs past the end of its contig (a read at 532 spanning 157 reference bases on a 686 bp contig; reads past `c1`'s 10 bp). noodles slices the reference past its end. htsjdk decodes it, and the BAM variants of the same files work |
| B5 | hc 1, hcgvcf 1 DIFF_EXIT | `htslib/test/auxf#values.sam [cram3.0]` | HaplotypeCaller | `invalid hex`; GATK and the BAM variant succeed | a `H`-type tag in lower case (`H1:H:dead00beef`) decoded from CRAM. noodles' CRAM decoder rejects lower-case hex (narrowed by a 1-record test: the upper-case and empty values pass) |
| B6 | hc 1, hcgvcf 1 DIFF_EXIT | `htslib/test/xx#minimal.sam [cram3.0] [+rg]` | HaplotypeCaller | `number would be zero for non-zero type`; GATK and the `[bam] [+rg]` variant succeed | zero-length CIGAR operations (`0M`, `5H0M5H`, `0I`, `0D`) decoded from CRAM; noodles' CRAM record decoder refuses a 0 length |
| B7 | hc 1, hcgvcf 1 DIFF_EXIT | `bcftools/test/mpileup/mpileup-SCR.bam` | HaplotypeCaller | `number too small to fit in target type`; GATK calls it | records with PNEXT `-155264056` and RNEXT `*`; noodles rejects a mate position below -1, htsjdk accepts it |
| B8 | mdflow 1, hc 1, hcgvcf 1 DIFF_EXIT | `samtools/test/dat/view.003.expected.sam [bam]` | MarkDuplicates, HaplotypeCaller | a BAM CIGAR op code 9 (`B`) on an unmapped read. MarkDuplicates: rgatk exits 0 where GATK fails (`Unrecognized CigarOperator: 9`, `BinaryCigarCodec.java:87`). HaplotypeCaller: rgatk fails (`invalid kind`) where GATK calls the file | rgatk's MarkDuplicates copies raw record blocks without decoding an unmapped read's CIGAR, but htsjdk decodes it when it writes the record. HaplotypeCaller's noodles decode rejects op 9 for every record; GATK's HaplotypeCaller completes (its read path evidently never decodes that unmapped read's CIGAR; not traced further) |

### Known or accepted divergences (7 kinds, 234 rows)

| # | Rows | Inputs | Tool | Divergence | Why accepted |
|---|---|---|---|---|---|
| K1 | md 121 DIFF_EXIT | every input GATK's non-flow MarkDuplicates completes | MarkDuplicates | rgatk: `supports only --FLOW_MODE true` | documented scope (README) |
| K2 | mdflow 31 DIFF_EXIT | SAM inputs GATK accepts (e.g. `htslib/test/index.sam`) | MarkDuplicates | rgatk: `SAM is not supported` | documented (README, "Input must be a coordinate-sorted BAM or CRAM"); their `[bam]` variants are compared |
| K3 | mdflow 3 DIFF_EXIT | `htslib/test/*#*.sam [cram2.1]` | MarkDuplicates | rgatk: `CRAM 2.x is not supported` | documented (`--INPUT` help: "CRAM 3.x"). It is still a gap against GATK, which reads 2.1 |
| K4 | mdflow 3, hc 33, hcgvcf 33 DIFF_EXIT | `[cram3.1]` variants | all | GATK: `CRAM version 3.1 is not supported`; rgatk reads them | documented (README: CRAM 3.1 input accepted, GATK reads only 2.1/3.0) |
| K5 | mdflow 1 DIFF_EXIT | `samtools/test/markdup/1_name_sort.sam [bam]` | MarkDuplicates | rgatk refuses queryname order; GATK flags duplicates in queryname mode | documented (README) |
| K6 | hc 7 DIFF_EXIT | `htslib/test/xx#rg.sam [bam]` / `[cram3.0]` (x1, x2), `samtools/test/stat/11_target.{bam,sam [bam]}` (and `[refhdr]`), `samtools/test/mpileup/indels.sam [bam] [refhdr]` | HaplotypeCaller | rgatk refuses a header with 2 samples; GATK calls them jointly | documented (README: one sample) |
| K7 | mdflow 2 DIFF_OUTPUT | `htslib/test/ce#tag_padded.sam [cram3.0]`, `ce#tag_depadded.sam [cram3.0]` | MarkDuplicates | CRAM reads stored with QNAME `*` come out named `5`, `6`, `7` (their record numbers); GATK keeps `*`. These rows also show B1 in the header | documented (`2026-12-markdup-cram.md`, "Missing read name") |

### GATK nondeterminism: none observed

Every GATK run happened once, so run-to-run variation was not measured.

### Harness errors: 0 remaining

The first pass reported 16 extra mdflow header DIFF_OUTPUTs. They came from the `@PG` line that
`samtools view -H` appends with its own command line, plus the two tools' MarkDuplicates `@PG` VN.
Both are now excluded (`--no-PG`, and the tools' own MarkDuplicates `@PG`). GATK's message
extraction also mis-read one binary log (`Binary file matches`); it now uses `grep -a`. The rerun
reused every GATK result.

## BOTH_FAIL on `valid` inputs, by GATK's first error

Each row below says why GATK refuses the input. rgatk also refuses all of them, but often first
for a different reason: its scope (SAM, non-flow MarkDuplicates, sort order, CRAM 2.x) is
narrower than GATK's input rules. So BOTH_FAIL does not show that rgatk enforces the same rule.

| GATK first error | md | mdflow | hc | hcgvcf |
|---|---:|---:|---:|---:|
| Picard: `@HD SO` neither coordinate nor queryname | 281 | 254 | | |
| Picard NPE: paired read without `@RG` (`MarkDuplicates.java:558`) | 241 | | | |
| htsjdk STRICT/parse: invalid SAM record or header (md runs at the default STRICT) | 179 | | | |
| htsjdk STRICT: `@RG` without `SM` | 114 | | | |
| Picard flow mode: paired reads | | 520 | | |
| Picard flow mode: AIOOBE in `getFlowSumOfBaseQualities`, read with QUAL `*` | | 103 | | |
| htsjdk: CRAM 3.1 unsupported | 42 | 39 | 39 | 39 |
| htsjdk: `@SQ LN` > 2^31-1 (`htslib/test/longrefs`, `samtools/test/large_pos`) | 40 | 40 | 7 | 7 |
| htsjdk: records out of coordinate order | 14 | | | |
| CRAM without a resolvable reference (`samtools/test/quickcheck/6,7.*.ok.cram`) | 2 | 2 | | |
| htsjdk: CRAM 2.0 unsupported | 1 | 1 | 2 | 2 |
| htsjdk: CIGAR op `B` (`samtools/test/dat/view.003*.sam`) | | 3 | 1 | 1 |
| htsjdk: illegal `@SQ` name `chr1,chr3` (`htslib/test/colons.bam`) | 1 | 1 | | |
| HC: no `@RG SM`, by design: each such input also runs as `[+rg]` | | | 155 | 163 |
| HC: reads and reference lengths differ, by design: each such input also runs as `[refhdr]` | | | 70 | 70 |
| HC: reads without an RG tag under an `@RG` header (SamplePartitioner) | | | 12 | 12 |
| HC: `=` in SEQ (non-IUPAC base `61`) | | | 6 | 6 |
| HC: `Graph must have ref source and sink vertices` (`samtools/test/mpileup/Issue2363.sam`) | | | 3 | 3 |
| HC GVCF: contig `xp` missing from the reference (`samtools/test/mpileup/xx#depth*.sam`) | | | | 3 |
| **valid BOTH_FAIL** | 915 | 963 | 295 | 306 |

In the HaplotypeCaller cases rgatk usually gives GATK's own message (sample partitioner,
non-IUPAC base, assembly graph, missing contig). The exceptions are the multi-sample and CRAM
version scope checks.

None of these rows is a harness fault. The md command runs at GATK's default STRICT validation,
as the case defines it; mdflow's `SILENT` is what removes the STRICT families.

## Reproducing

    cargo build --release
    scripts/oracle/hts-corpus.sh                  # about 1 h the first time (one GATK JVM at a time)
    ONLY='htslib/test/ce#5.sam' scripts/oracle/hts-corpus.sh   # one family; GATK runs are reused

Per-run logs, commands, exits and diffs are in `data/hc/corpus/runs/<case>/<id>/{gatk,rgatk}/`.
The summary is `data/hc/corpus/summary.tsv`.
