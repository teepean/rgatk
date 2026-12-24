# rgatk usage

The full reference for the three tools. The [README](../README.md) has the short version.
`rgatk <Tool> --help` lists every option with what it does.

- [Invocation and command-line syntax](#invocation-and-command-line-syntax)
- [Threads](#threads)
- [MarkDuplicates](#markduplicates)
- [HaplotypeCaller](#haplotypecaller)
- [GenotypeGVCFs](#genotypegvcfs)
- [Output files, errors and exit codes](#output-files-errors-and-exit-codes)

## Invocation and command-line syntax

rgatk is one executable. It picks its command-line rules from the name it is run under
(`crates/rgatk/src/cli_compat.rs`, `invocation`):

| Run as | Takes | Tools |
|---|---|---|
| `rgatk` | GATK syntax, and Picard syntax for MarkDuplicates | MarkDuplicates, HaplotypeCaller, GenotypeGVCFs |
| `gatk` (symlink, or `gatk.exe` copy on Windows) | the `gatk` launcher's command line; `--java-options "..."` is accepted and ignored | MarkDuplicates, HaplotypeCaller, GenotypeGVCFs |
| `picard` (symlink, or `picard.exe` copy) | Picard's command line | MarkDuplicates only (Picard has no HaplotypeCaller or GenotypeGVCFs) |

`--java-options` is the `gatk` launcher's option, so it is accepted only when rgatk runs as
`gatk`; `rgatk ... --java-options` is a usage error.

- **GATK syntax**: `--name value`, `--name=value`, short names such as `-I`, `-O`, `-L`,
  `-ploidy`, `-ERC`, `-GQB`, `-AX`, `-PG_NAME`, and `--arguments_file FILE`.
- **Picard syntax** (MarkDuplicates only): `NAME=value`, e.g. `I=in.bam O=out.bam M=metrics.txt`.
  GATK tools have no Picard syntax.
- **Version**: `rgatk --version` (also `gatk --version`, `picard --version`) prints
  `rgatk 0.3.0`.

Every option that GATK 4.7.0.0 / Picard 3.5.0 lists in `--help` for the three tools is known to
rgatk (options GATK hides, such as the pileup-calling details, are refused as unrecognized). Each
option either has the same effect as in GATK, has no effect on the output and is accepted, or is refused
by name unless it is at its default value. Nothing that would change the output is silently
ignored.

## Threads

`--RGATK_THREADS N` is an rgatk extension (GATK and Picard have no such option for these tools).
It works the same in every syntax (`--RGATK_THREADS N`, `--RGATK_THREADS=N`, `RGATK_THREADS=N`).

- Default: all available cores. `1` runs everything on one thread, with no worker threads.
- The output does not depend on it. MarkDuplicates BAM output is byte-identical at any count, and
  CRAM output has the same records. VCF and gVCF records are identical at any count.
- The option is left out of the command line that rgatk records in `@PG CL`, the metrics header
  and `##GATKCommandLine`, so giving it or not does not change the output.

## MarkDuplicates

Flow mode only (`--FLOW_MODE true`), as wgsextract-cli runs it. wgsextract-cli's command line
works unchanged:

    gatk MarkDuplicates -I sorted.bam -O out.bam -M metrics.txt --TMP_DIR tmpdir \
      --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true \
      --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0

The same in Picard syntax:

    picard MarkDuplicates I=sorted.bam O=out.bam M=metrics.txt TMP_DIR=tmpdir \
      VALIDATION_STRINGENCY=SILENT FLOW_MODE=true FLOW_USE_END_IN_UNPAIRED_READS=true \
      FLOW_USE_UNPAIRED_CLIPPED_END=true FLOW_UNPAIRED_END_UNCERTAINTY=0

**Input and output.** The input is one coordinate-sorted BAM, or CRAM 3.0 or 3.1 (detected by
content). The output is CRAM 3.0 when `-O` ends in `.cram`, otherwise BAM; SAM output is
refused. With CRAM input, `MD` and `NM` tags that the file does not store are computed, as in GATK
4.7.0.0. CRAM input or output needs the reference with `-R` / `--REFERENCE_SEQUENCE`, as in GATK:

    rgatk MarkDuplicates -I sample.cram -R hs37d5.fa -O out.cram -M metrics.txt \
      --VALIDATION_STRINGENCY SILENT --FLOW_MODE true ...

rgatk never downloads a reference. With CRAM, an `@SQ` whose `LN` or `M5` disagrees with the
FASTA, or that has an `M5` but is not in the FASTA, stops rgatk before it writes anything. A
`.fai` beside the FASTA is used; without one rgatk indexes the FASTA in memory (GATK needs the
`.fai` for CRAM).

**Options.** The option classes (details in
[2026-12-markdup-cram.md, "Command-line compatibility"](superpowers/results/2026-12-markdup-cram.md#command-line-compatibility-summary)):

- Same effect as GATK: `INPUT`, `OUTPUT`, `METRICS_FILE`, `REFERENCE_SEQUENCE`, `TMP_DIR`,
  `arguments_file`, all nine `FLOW_*` options, `VALIDATION_STRINGENCY` (`SILENT`, `LENIENT`),
  `ASSUME_SORTED`, `ASSUME_SORT_ORDER` (`coordinate`), `PROGRAM_RECORD_ID`,
  `PROGRAM_GROUP_NAME` / `_VERSION` / `_COMMAND_LINE`, `COMMENT`, `CLEAR_DT`,
  `ADD_PG_TAG_TO_READS`, `TAGGING_POLICY`, `REMOVE_DUPLICATES`, `CREATE_INDEX`,
  `CREATE_MD5_FILE`, `COMPRESSION_LEVEL`.
- No effect in flow mode (accepted): `DUPLICATE_SCORING_STRATEGY`,
  `OPTICAL_DUPLICATE_PIXEL_DISTANCE`, `MAX_OPTICAL_DUPLICATE_SET_SIZE`,
  `REMOVE_SEQUENCING_DUPLICATES`.
- Performance and logging knobs of the JVM version (accepted, ignored): `MAX_RECORDS_IN_RAM`,
  `SORTING_COLLECTION_SIZE_RATIO`, `MAX_FILE_HANDLES_FOR_READ_ENDS_MAP`,
  `MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP`, `USE_JDK_DEFLATER`, `USE_JDK_INFLATER`, `VERBOSITY`,
  `QUIET`.
- Refused: `FLOW_MODE false`, more than one input, UMI and barcode options (`BARCODE_TAG`,
  `DUPLEX_UMI`, ...), a non-default `READ_NAME_REGEX`, `TAG_DUPLICATE_SET_MEMBERS true`,
  `ASSUME_SORT_ORDER` other than `coordinate`, and `VALIDATION_STRINGENCY STRICT`. STRICT is
  Picard's default, so `SILENT` (as wgsextract-cli gives) or `LENIENT` must be given.

**Memory.** The hidden option `--RGATK_READ_ENDS_IN_RAM N` (default 16,000,000) caps how many
read ends (one per primary mapped read) and duplicate indexes are held in memory before they are
spilled to `--TMP_DIR` (the system temporary directory if not given). A read end takes about 56
bytes in memory, so the default is about 0.9 GB; spill files take about 51 bytes per read end.
The result does not depend on this value (unlike GATK 4.6.2.0's, see
[known differences](known-differences.md#markduplicates)).

## HaplotypeCaller

One sample per run. wgsextract-cli's command lines work unchanged with rgatk run as `gatk`.

**Normal mode, VCF:**

    gatk --java-options -Xmx4g HaplotypeCaller -R hs37d5.fa -I sample.cram \
      --read-index sample.cram.crai -O out.vcf.gz --tmp-dir tmpdir --sample-ploidy 2 \
      -L regions.bed --native-pair-hmm-threads 4 --native-pair-hmm-use-double-precision true

**GVCF mode** (`-ERC GVCF`), the command wgsextract-cli builds for `--reference-evidence gvcf`:

    gatk HaplotypeCaller -R hs37d5.fa -I sample.cram --read-index sample.cram.crai \
      -O raw.g.vcf.gz --tmp-dir tmpdir --sample-ploidy 2 -L regions.bed \
      -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60

**Flow mode** (`--flow-mode ADVANCED`, Ultima reads with flow tags), VCF and GVCF.
wgsextract-cli adds the flag for flow-aware input:

    gatk HaplotypeCaller -R hs38.fa -I ultima.cram --read-index ultima.cram.crai \
      -O out.vcf.gz --tmp-dir tmpdir --flow-mode ADVANCED --sample-ploidy 2 -L regions.bed

    gatk HaplotypeCaller -R hs38.fa -I ultima.cram --read-index ultima.cram.crai \
      -O raw.g.vcf.gz --tmp-dir tmpdir --flow-mode ADVANCED --sample-ploidy 2 -L regions.bed \
      -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60

**Input.** One coordinate-sorted, indexed BAM, or CRAM 2.1, 3.0 or 3.1 (as GATK
4.7.0.0; 4.6.2.0 reads 2.1 and 3.0). A CRAM's index is a `.crai`, or the `.cram.bai` GATK writes. Give `--read-index` when
the index is not beside the file. The reads must hold one
sample; a header with several samples is refused (GATK calls them jointly).

**Output.** `-O` ending in `.gz`, `.gzip`, `.bgz` or `.bgzf` gives BGZF-compressed VCF with a
`.tbi` index (`--create-output-variant-index false`: no index). Any other name gives plain VCF
text without an index (GATK writes a Tribble `.idx` there). `.bcf` is refused. The header and
records equal GATK's apart from the `##GATKCommandLine` line; `--add-output-vcf-command-line
false` drops it and `##source`, as in GATK.

**Options.**

- Implemented: `-R`, `-I`, `--read-index`, `-O`, `-L` / `--intervals` (repeatable: `contig`,
  `contig:start-end`, or a `.bed`, `.intervals`, `.list` or `.interval_list` file; default: every
  contig of the reads), `--sample-ploidy` / `-ploidy`, `-AX QualByDepth`,
  `--create-output-variant-index`, `--add-output-vcf-command-line`, `-ERC NONE|GVCF`, `-GQB` /
  `--gvcf-gq-bands`, `--floor-blocks`, `--flow-mode NONE|ADVANCED` and the options the mode sets.
- Accepted with no effect on the output: `--tmp-dir` (must exist, as in GATK), both
  `--native-pair-hmm-*` options, `--verbosity`, `--QUIET`, `--use-jdk-deflater`,
  `--use-jdk-inflater`, `--read-validation-stringency`, `--seconds-between-progress-updates`.
- Every other GATK HaplotypeCaller option is accepted at its default value and refused by name
  otherwise (`-ERC BP_RESOLUTION`, `--flow-mode STANDARD`, `-bamout`, `--dbsnp`, `--alleles`,
  `-A`, `-RF`, the Smith-Waterman penalties, ...). A read-filter or annotation argument whose
  filter or annotation is not one of HaplotypeCaller's defaults is refused, as GATK refuses it.

**GVCF details.** `-GQB` (repeatable) replaces GATK's default bands (1..60, 70, 80, 90, 99) and is
checked with GATK's messages before any output is created. `--floor-blocks` writes each block's
band floor as its GQ (GATK's error without `-ERC GVCF`). GVCF mode supports ploidy 1 and 2 only.

**Flow-mode details.**

- The mode sets GATK's 15 option values. A visible one given at GATK's default (for example
  `-mbq 10`, `--apply-frd false`, `--flow-filter-alleles false`) wins over the mode's value, as in
  GATK; the hidden ones are accepted only at the mode's values.
  `--likelihood-calculation-engine PairHMM` with the mode is refused.
- The header has the mode's INFO lines (`XC`, and with allele filtering `ASSEMBLED_HAPS`,
  `FILTERED_HAPS`, `SUSP_NOISY_ADJACENT_TP_VARIANT`).
- Reads with the legacy `kr` or `ti` flow tags instead of `tp` are read as GATK reads them. Bad
  flow input (no flow tags, a non-Ultima read group, no or a short `FO`, a malformed `tp`/`t0`, a
  read group missing from the header) fails with GATK's message.
- **Ploidy 1 with allele filtering.** GATK stops with an exception at `--sample-ploidy 1`
  with allele filtering (the mode's default). rgatk runs allele filtering at ploidy 2 and
  everything else at ploidy 1, writes `##rgatkNote=<ID=FlowModePloidy1,...>` into the header and
  prints a warning. With `--flow-filter-alleles false` GATK completes the haploid run, and rgatk
  gives its output.

**Threads.** `--RGATK_THREADS N` runs N region workers besides a reader thread and the writing
thread. Workers that have no region of their own help with a heavy region's read likelihoods. With
BGZF output and N > 1 the records are encoded, compressed and written on threads of their own.
The records are the same for any count, and so are the `.gz` and `.tbi` bytes apart from the date
in `##GATKCommandLine`.

**Statistics.** `RGATK_HC_STATS=1` in the environment prints run statistics on stderr at the end:
the ordered stage's busy time in GVCF mode; helper, reader and worker wait figures with N > 1;
and in flow mode the regions where the adaptive pruner stopped at its variant cap with tied
chains (`RGATK_HC_STATS flow pruner tie cut-off regions <n>`, then one line per region), the only
places GATK's own assembly order depends on the JVM's identity hashes.

## GenotypeGVCFs

Genotyping of one single-sample HaplotypeCaller gVCF (`-ERC GVCF`, normal or flow mode), as
wgsextract-cli runs it after HaplotypeCaller:

    gatk GenotypeGVCFs -R hs37d5.fa -V raw.g.vcf.gz -O out.vcf.gz --tmp-dir tmpdir

- **Input**: the gVCF in `-V` (one value; a block-compressed file needs its `.tbi`, as in GATK) and
  the reference with its `.fai` and `.dict`. A `gendb://` workspace, a multi-sample or a
  sites-only gVCF is refused.
- **Output**: as for HaplotypeCaller (`.gz` and friends: BGZF with `.tbi`; otherwise plain VCF;
  `.bcf` refused). The header is GATK's (the input's HaplotypeCaller lines kept, the
  `##GVCFBlock` lines dropped), and the records equal GATK's apart from the `##GATKCommandLine`
  line (`--add-output-vcf-command-line false` drops it and `##source=GenotypeGVCFs`, as in GATK).
- **Options**: GATK syntax. Implemented: `-R`, `-V`, `-O`, `--create-output-variant-index`,
  `--add-output-vcf-command-line`, `--arguments_file`. Accepted with no effect: `--tmp-dir` (must
  exist, as in GATK), `--verbosity`, `--QUIET`, `--use-jdk-deflater`, `--use-jdk-inflater`,
  `--read-validation-stringency`, `--seconds-between-progress-updates`. Every other GATK
  GenotypeGVCFs option is accepted at its default value and refused by name otherwise (`-L`,
  `-all-sites`, `-stand-call-conf`, `-ploidy`, `--dbsnp`, `-A`, ...).
- Tested at ploidy 1 and 2.

## Output files, errors and exit codes

Outputs are written to hidden temporary files beside `-O` (and `-M`), named `.<name>.XXXXXX.tmp`,
and moved into place only when the run succeeded. On an error, or on Ctrl-C / SIGTERM / SIGHUP,
rgatk stops, removes them (and MarkDuplicates' spill directory, `rgatk-sort-*` in `TMP_DIR`) and
leaves no output; an existing output file stays as it was.

- A second signal exits at once without cleaning up. SIGKILL (`kill -9`) cannot be handled and
  leaves the temporary files behind.
- An `-O` that exists and is not a regular file (`/dev/stdout`, a pipe) is written directly. A
  failed run with BGZF output to such a target and N > 1 threads ends that output without its last
  block and the BGZF end-of-file block.
- VCF output with an index: the `.tbi` is moved into place first. Only if the final move of the
  VCF itself then fails is the new `.tbi` removed, and an earlier one is then gone too. With the
  index off, a `.tbi` left by an earlier run is not touched.

| Exit code | Meaning |
|---|---|
| 0 | success |
| 1 | runtime error (unreadable or invalid input, I/O error, ...); no output written |
| 2 | usage error (unknown, missing or out-of-scope option or value) |
| 130 | interrupted by SIGINT, SIGTERM or SIGHUP |

GATK uses other codes (for example 3 for a bad option value such as `--COMPRESSION_LEVEL 10`,
where rgatk exits 2), and its log and error messages differ from rgatk's.
