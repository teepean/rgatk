# rgatk

rgatk is a Rust port of the GATK 4.7.0.0 / Picard 3.5.0 tools that
[wgsextract-cli](https://github.com/WGSExtract/wgsextract-cli) uses: MarkDuplicates,
HaplotypeCaller (including GVCF and Ultima flow mode) and GenotypeGVCFs. It is one executable
with no Java and no C libraries. It uses every core and writes the same records as GATK 4.7.0.0,
whatever the thread count. On a 10-core Mac a whole-genome HaplotypeCaller run took 1,426 s
against GATK's 18,962 s.

Status: version 0.3.0, not released yet, matches GATK 4.7.0.0. The latest release, 0.2.1, matches
GATK 4.6.2.0
([what changed](docs/superpowers/results/2026-12-gatk-4.7.md)). The real-data checks against GATK are listed under
[Accuracy and performance](#accuracy-and-performance).

- [Supported tools](#supported-tools)
- [Install](#install)
- [Usage](#usage)
- [Using rgatk with wgsextract-cli](#using-rgatk-with-wgsextract-cli)
- [Accuracy and performance](#accuracy-and-performance)
- [Known differences from GATK](#known-differences-from-gatk)
- [Development](#development)
- [Licence](#licence)

## Supported tools

| Tool | Modes | Input | Output |
|---|---|---|---|
| MarkDuplicates | flow mode (`--FLOW_MODE true`), as wgsextract-cli runs it | one coordinate-sorted BAM, or CRAM 3.0 / 3.1 | BAM, or CRAM 3.0 when `-O` ends in `.cram`; metrics file |
| HaplotypeCaller | normal mode; `-ERC GVCF`; `--flow-mode ADVANCED` (Ultima reads), VCF and GVCF | one coordinate-sorted, indexed BAM, or CRAM 2.1 / 3.0 / 3.1; one sample | VCF, or `.vcf.gz` with `.tbi` |
| GenotypeGVCFs | single-sample gVCF from HaplotypeCaller (normal or flow mode) | `.g.vcf` or `.g.vcf.gz` with `.tbi` | VCF, or `.vcf.gz` with `.tbi` |

Command lines are GATK's and Picard's: rgatk run under the name `gatk` takes the `gatk`
launcher's command line, and under the name `picard` takes Picard's (`I=in.bam O=out.bam ...`).
Every option of the three tools is either implemented, accepted where it has no effect on the
output, or refused by name. rgatk never ignores an option that would change the output.

HaplotypeCaller also accepts files without a read group, as some companies deliver them (GATK
refuses these). It prints a warning and calls the sample `sample`
([details](docs/known-differences.md#accepted-by-rgatk-refused-by-gatk)).

**Not supported (refused with an error):**

- other GATK and Picard tools;
- MarkDuplicates without flow mode (`--FLOW_MODE false`), SAM input or output, CRAM 2.x input,
  queryname-sorted or unsorted input, more than one input, UMI/barcode options, and
  `VALIDATION_STRINGENCY STRICT` (Picard's default, so give `SILENT` or `LENIENT`);
- HaplotypeCaller on reads with more than one sample, `-ERC BP_RESOLUTION`, GVCF at ploidy above 2,
  `--flow-mode STANDARD`, BCF output, `-bamout`, `--dbsnp`, `--alleles`, and the other options
  that would change the output when given a non-default value;
- GenotypeGVCFs on multi-sample gVCFs or `gendb://`, and with `-L` or `-all-sites`.

The full list, with GATK's behaviour for each, is in
[docs/known-differences.md](docs/known-differences.md#scope-what-rgatk-refuses).

## Install

### Prebuilt binaries

Download a release from [GitHub Releases](https://github.com/teepean/rgatk/releases). The assets
are:

| Platform | Asset |
|---|---|
| macOS, Apple Silicon | `rgatk-v<version>-aarch64-apple-darwin.tar.gz` |
| macOS, Intel | `rgatk-v<version>-x86_64-apple-darwin.tar.gz` |
| Linux x86-64 (glibc 2.28 or newer) | `rgatk-v<version>-x86_64-unknown-linux-gnu.tar.gz` |
| Linux ARM64 (glibc 2.28 or newer) | `rgatk-v<version>-aarch64-unknown-linux-gnu.tar.gz` |
| Windows x86-64 | `rgatk-v<version>-x86_64-pc-windows-msvc.zip` |
| Windows ARM64 | `rgatk-v<version>-aarch64-pc-windows-msvc.zip` |
| checksums | `SHA256SUMS` |

Each archive holds one directory, `rgatk-v<version>-<target>/`, with the `rgatk` executable, the
`gatk` and `picard` symlinks to it (on Windows `rgatk.exe` and its copies `gatk.exe` and
`picard.exe`), this README, `LICENSE` and `NOTICE`.

The Windows builds pass the test suite in CI; the real-data comparisons with GATK were run on
macOS and Linux.

macOS and Linux:

```sh
VERSION=0.2.1
TARGET=aarch64-apple-darwin      # or one of the other targets above
NAME=rgatk-v$VERSION-$TARGET
BASE=https://github.com/teepean/rgatk/releases/download/v$VERSION
curl -LO "$BASE/$NAME.tar.gz"
curl -LO "$BASE/SHA256SUMS"
grep "$NAME.tar.gz" SHA256SUMS | shasum -a 256 -c -     # Linux: ... | sha256sum -c -
mkdir -p "$HOME/opt"
tar -xzf "$NAME.tar.gz" -C "$HOME/opt"
export PATH="$HOME/opt/$NAME:$PATH"     # add this line to your shell profile to keep it
rgatk --version
```

Windows (PowerShell):

```powershell
$Version = "0.2.1"
$Target  = "x86_64-pc-windows-msvc"     # or aarch64-pc-windows-msvc
$Name    = "rgatk-v$Version-$Target"
$Base    = "https://github.com/teepean/rgatk/releases/download/v$Version"
Invoke-WebRequest "$Base/$Name.zip" -OutFile "$Name.zip"
Invoke-WebRequest "$Base/SHA256SUMS" -OutFile SHA256SUMS
(Get-FileHash "$Name.zip" -Algorithm SHA256).Hash.ToLower()   # compare with the line below
Select-String -SimpleMatch "$Name.zip" SHA256SUMS
Expand-Archive "$Name.zip" -DestinationPath "$env:LOCALAPPDATA\rgatk"
$env:Path = "$env:LOCALAPPDATA\rgatk\$Name;$env:Path"
rgatk --version
```

To keep it on `Path` in new sessions, add `%LOCALAPPDATA%\rgatk\rgatk-v<version>-<target>` to the
user `Path` (Settings, "Edit environment variables for your account").

**macOS and unsigned binaries.** The binaries are not signed. Files downloaded with a browser get
a quarantine flag, and macOS then refuses to run them. Remove it after unpacking:

```sh
xattr -dr com.apple.quarantine "$HOME/opt/$NAME"
```

Downloads made with `curl` are not flagged.

### Build from source

Needs a stable Rust toolchain ([rustup](https://rustup.rs)); no Java and no C libraries.

```sh
git clone https://github.com/teepean/rgatk.git
cd rgatk
cargo build --release -p rgatk          # target/release/rgatk
ln -s rgatk target/release/gatk          # optional: the gatk and picard names
ln -s rgatk target/release/picard
```

On Windows, copy `target\release\rgatk.exe` to `gatk.exe` and `picard.exe` instead of linking.

## Usage

Short examples; [docs/usage.md](docs/usage.md) has every option, the output rules, and the exit
codes. `rgatk <Tool> --help` lists the options.

**MarkDuplicates**, as wgsextract-cli runs it (GATK syntax):

```sh
gatk MarkDuplicates -I sorted.bam -O marked.bam -M metrics.txt --TMP_DIR tmp \
  --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true \
  --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0
```

The same in Picard syntax, and with CRAM in and out (CRAM needs the reference):

```sh
picard MarkDuplicates I=sorted.bam O=marked.bam M=metrics.txt VALIDATION_STRINGENCY=SILENT \
  FLOW_MODE=true FLOW_USE_END_IN_UNPAIRED_READS=true FLOW_USE_UNPAIRED_CLIPPED_END=true \
  FLOW_UNPAIRED_END_UNCERTAINTY=0

rgatk MarkDuplicates -I sample.cram -R ref.fa -O marked.cram -M metrics.txt \
  --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true
```

**HaplotypeCaller**, VCF. `-L` is repeatable and takes `chr20`, `chr20:1-10000000`, or a `.bed`,
`.intervals`, `.list` or `.interval_list` file; without it every contig is called:

```sh
gatk HaplotypeCaller -R ref.fa -I sample.cram -O calls.vcf.gz --sample-ploidy 2 -L chr20
```

**HaplotypeCaller GVCF, then GenotypeGVCFs** (wgsextract-cli's `--reference-evidence gvcf`):

```sh
gatk HaplotypeCaller -R ref.fa -I sample.cram -O sample.g.vcf.gz -L regions.bed \
  -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60
gatk GenotypeGVCFs -R ref.fa -V sample.g.vcf.gz -O sample.vcf.gz
```

**Flow mode** for Ultima reads (VCF, or add `-ERC GVCF` for a gVCF):

```sh
gatk HaplotypeCaller -R Homo_sapiens_assembly38.fasta -I ultima.cram -O calls.vcf.gz \
  --flow-mode ADVANCED -L chr20
```

**Threads.** `--RGATK_THREADS N` sets the number of threads for any tool; the default is all
cores. The output is the same at any count, and the option is left out of the command line that
rgatk records in the output. GATK's own thread and JVM options (`--java-options`,
`--native-pair-hmm-threads`) are accepted and have no effect.

## Using rgatk with wgsextract-cli

wgsextract-cli runs `gatk` for MarkDuplicates (when it aligns Ultima reads), HaplotypeCaller
(`call small --caller gatk`) and GenotypeGVCFs (`--reference-evidence gvcf`). Its own command
`wgsextract tools get rgatk` installs the rgatk release it is pinned to. It also looks for `gatk`
on `PATH` before it uses its own pixi GATK environment, so putting rgatk's directory first on
`PATH` is enough:

```sh
export PATH="$HOME/opt/rgatk-v0.2.1-aarch64-apple-darwin:$PATH"
gatk --version                  # rgatk 0.2.1
wgsextract call small --caller gatk -r 20 ...
```

The command lines wgsextract-cli builds work unchanged, including `--native-pair-hmm-threads`,
`--native-pair-hmm-use-double-precision`, `-L` interval files, flow mode for Ultima input, GVCF
bands, and its scatter mode (one HaplotypeCaller per interval shard). wgsextract-cli's
`--pair-hmm-neon` and `--gpu` options do not go through the `gatk` command (they start GATK's jar
with Java, or run Parabricks), so they do not use rgatk.

**The version check.** wgsextract-cli recognises rgatk by the `rgatk 0.2.1` that `gatk --version`
prints. It then lets rgatk read an indexed CRAM directly, CRAM 3.1 included.

**End-to-end results.** Run through wgsextract-cli (last checked at its commit 48d715a,
December 2026), rgatk's final outputs have the same records as real GATK's:

- On the Mac, variant calling: chr20 of a private whole genome, 38,092 VCF records (31 s against
  GATK's 363 s) and 1,341,415 gVCF records (38 s against 411 s); the Ultima HG002 chr20:1-10 Mb,
  18,081 VCF records (46 s against 381 s), 199,645 gVCF records (52 s against 436 s), and scatter
  mode. wgsextract-cli's own chrM end-to-end test passes.
- On the Mac, Ultima alignment (`reads realign --platform ultima`: bwa, then MarkDuplicates in flow
  mode) of a public 97,671-read HG002 slice against chr11 of GRCh38: identical records, duplicate
  flags (1,505 duplicates) and metrics.
- On Linux (32 threads): the same Ultima alignment against all of GRCh38, 101,950 identical
  records with 1,476 duplicates; scatter mode with 15 shards on the Ultima HG002 chr20, 127,044
  identical VCF records (105.7 s against GATK's 401.5 s).
- On Linux, every flow-mode run on the full Ultima HG002 chr20 BAM and CRAM matched Linux GATK
  exactly.
- On Linux x86, GATK uses Intel's GKL PairHMM, which changes a few records. On chr20 of the
  private genome, 2 of 38,092 VCF records and 4 of 1,341,415 gVCF records differ between
  wgsextract with GKL GATK and wgsextract with rgatk; rgatk's records equal macOS GATK's. See
  [docs/known-differences.md](docs/known-differences.md#haplotypecaller).

## Accuracy and performance

**Accuracy.** The figures below are against GATK 4.6.2.0. GATK 4.7.0.0 gives the same variant
records wherever it was compared, on smaller regions ([details](docs/superpowers/results/2026-12-gatk-4.7.md)).
Each tool was compared on synthetic test cases and on real data:
a private Ultima whole genome (CRAM, GRCh37, 32.7M records) and the public Ultima HG002 chr20
(GRCh38, about 30-40x). Aggregate results:

- MarkDuplicates: zero differences in records, header and metrics on six real-data workloads on
  macOS and four on Linux, whole genome included.
- HaplotypeCaller, whole genome: 1,777,261 identical VCF records and 58,749,130 identical gVCF
  records.
- Flow mode, Ultima HG002 chr20: 127,067 identical VCF records and 1,408,835 identical gVCF
  records (BAM input; CRAM input also identical).
- HaplotypeCaller gVCFs from files delivered by DNA testing companies, on Linux, with GATK's Java
  PairHMM: every record compared is identical.

  | Company | Sequencer | Compared with GATK | Identical gVCF records |
  |---|---|---|---:|
  | tellmeGen | MGI DNBSEQ-T7 | chr20, X, Y, M | 10,376,845 |
  | tellmeGen, second file | MGI DNBSEQ-T7 | small regions | 49,238 |
  | MyHeritage | Ultima | chr1, 6, 20, X | 24,814,324 |
  | Nebula Genomics | MGI DNBSEQ-T7 | small regions | 59,377 |
  | Nebula Genomics, 0.4x | Illumina HiSeq X | chr20, X, Y, M | 80,171 |
  | Dante Labs | Illumina NovaSeq 6000 | small regions | 126,449 |
  | YSEQ | MGI DNBSEQ-G400 | small regions | 259,833 |
  | Sequencing.com | MGI DNBSEQ-G400 or T7+ | small regions | 41,479 |

  "Small regions" are about 1.7 Mb from six chromosomes. These are private files, one or two per
  company, so other files from the same company can differ. GATK's default (Intel GKL) PairHMM
  differs in a few records, none in genotype. The YSEQ file and the 0.4x Nebula file have no read
  group: GATK and rgatk 0.2.0 need one added, rgatk 0.2.1 and later do not. Regions, complete-file
  runs and limits:
  [company files](docs/superpowers/results/2026-12-company-files.md).
- GenotypeGVCFs, whole genome: 1,777,249 identical records.
- Against known answers: the public HG002 sample, chr20 (GRCh38), unfiltered calls scored with RTG
  Tools 3.13 vcfeval in the Genome in a Bottle v4.2.1 benchmark regions; the genotype must match.
  "Found" is the share of known variants found (recall), "right" the share of calls that are right
  (precision). All calls are from rgatk 0.2.1.

  | Reads and mode | SNPs found | SNPs right | Indels found | Indels right |
  |---|---:|---:|---:|---:|
  | Illumina NovaSeq, 35x | 99.38% | 99.08% | 98.77% | 99.15% |
  | Ultima, 41x, `--flow-mode ADVANCED` | 99.36% | 99.06% | 84.56% | 70.58% |
  | Ultima, 41x, normal mode | 98.74% | 98.78% | 75.91% | 16.56% |

  Indels from Ultima reads are much less reliable, above all in normal mode, so use flow mode when
  the file has the flow tags it needs. In flow mode, all 127,067 records are identical to GATK's.
  On the Illumina file, all 98,701 VCF records compared are identical to GATK's (Java PairHMM);
  28.5-31.7 Mb, around the centromere, was not compared.
- Records are identical at every thread count tested (1, 2, 3, 8, 10 and 32).
- The htslib, samtools and bcftools test files (1,332 input variants): every difference is a
  documented scope limit or known difference.

**Performance.** GATK 4.6.2.0 against rgatk at its default thread count (all cores). Mac: Apple
M5, 10 cores (the HaplotypeCaller timings were taken while other jobs ran, so they are
conservative). Linux: Ryzen 9 9950X, 16 cores / 32 threads.

| Workload | Machine | GATK | rgatk |
|---|---|---:|---:|
| MarkDuplicates, whole-genome CRAM to BAM (32.7M records) | Mac | 397.5 s | 66.7 s (6.0x) |
| MarkDuplicates, whole-genome CRAM to BAM | Linux | 489.0 s | 41.0 s (11.9x) |
| HaplotypeCaller VCF, whole genome | Mac | 18,962 s, 4,078 MiB | 1,426 s (13.3x), 1,051 MiB |
| HaplotypeCaller GVCF, whole genome | Mac | 22,580 s, 5,581 MiB | 1,701 s (13.3x), 1,729 MiB |
| HaplotypeCaller VCF, Ultima HG002 chr20 | Linux | 1,039 s (with GKL) | 179.2 s |
| HaplotypeCaller flow mode VCF, Ultima HG002 chr20 BAM | Linux | 1,523.8 s | 111.1 s (13.7x) |
| HaplotypeCaller flow mode GVCF, Ultima HG002 chr20 BAM | Linux | 1,877.65 s | 120.52 s (15.6x) |
| GenotypeGVCFs, whole genome | Mac | 130.1 s, 1,297 MiB | 5.49 s (23.7x), 55 MiB |

Thread scaling, MarkDuplicates on the whole genome on Linux: 413.8 s at 1 thread, 77.0 s at 4,
41.7 s at 16 and 41.0 s at 32; it levels off at the core count. At one thread rgatk is faster
than GATK on the whole-genome CRAM but slower on the BAM inputs.

All tables, machines and methods: [docs/benchmarks.md](docs/benchmarks.md) and the result documents
in [docs/superpowers/results/](docs/superpowers/results/):
[MarkDuplicates](docs/superpowers/results/2026-12-markdup-cram.md),
[Linux](docs/superpowers/results/2026-12-linux.md),
[HaplotypeCaller performance](docs/superpowers/results/2026-12-hc-performance.md),
[GVCF](docs/superpowers/results/2026-12-hc-gvcf-gate.md),
[flow mode VCF](docs/superpowers/results/2026-12-hc-flow-vcf.md),
[flow mode GVCF](docs/superpowers/results/2026-12-hc-flow-gvcf.md),
[GenotypeGVCFs](docs/superpowers/results/2026-12-ggvcf-gate.md),
[company files](docs/superpowers/results/2026-12-company-files.md),
[differential corpus](docs/superpowers/results/2026-12-hts-corpus.md).

## Known differences from GATK

The main ones; the full list is in [docs/known-differences.md](docs/known-differences.md).

- **MarkDuplicates and GATK's read-end spilling.** When GATK's read-end sort spills to disk
  (whole genomes at the JVM's default heap), GATK 4.6.2.0 drops every read's end coordinate and
  flags more duplicates. GATK 4.7.0.0 fixed this; rgatk always gave the right result
  ([details](docs/superpowers/results/2026-12-phase1-markdup.md#known-difference-gatk-spilling)).
- **GATK with Intel GKL on x86** differs in a few HaplotypeCaller records from GATK's Java code;
  rgatk equals the Java code on macOS and Linux alike.
- **CRAM.** rgatk writes CRAM 3.0, GATK 4.7.0.0 writes 3.1. CRAM output has the same records
  as GATK's but not the same bytes. A few rare reads cannot be written as CRAM (rgatk stops and
  suggests BAM output), and a read stored with the name `*` gets its record number as its name
  ([details](docs/superpowers/results/2026-12-markdup-cram.md#known-differences-cram)).
- **Output bytes.** Compressed files (BAM, `.vcf.gz`, `.tbi`) differ in bytes from GATK's; the
  records do not. A plain `.vcf` gets no Tribble `.idx`. `##GATKCommandLine` records rgatk's own
  command line.
- **Flow mode at ploidy 1 with allele filtering** stops GATK with an exception. rgatk
  completes the run and marks the header with `##rgatkNote=<ID=FlowModePloidy1,...>`.
- **Exit codes and messages.** rgatk exits 1 on runtime errors and 2 on usage errors; GATK's codes
  and messages differ. A failed or interrupted run leaves no partial output.

## Development

```sh
cargo build --release -p rgatk
cargo test --workspace
```

Repository layout, the GATK oracle used for the test goldens, and the real-data gate scripts:
[docs/development.md](docs/development.md).

## Licence

rgatk is licensed under the Apache License, Version 2.0; see [LICENSE](LICENSE). Release 0.1.0
was published under GPL-3.0-or-later.

It ports code from GATK and Apache Commons Math (Apache License 2.0, text in
[LICENSE](LICENSE)), Picard and htsjdk (MIT), Barclay (BSD 3-Clause),
fdlibm, and W3C Jigsaw's date parser. It vendors a modified noodles-cram 0.104.0 (MIT,
[vendor/noodles-cram/](vendor/noodles-cram/); changes in
[RGATK-PATCHES.md](vendor/noodles-cram/RGATK-PATCHES.md)). Java behaviour is implemented from the
Java SE API specification and black-box testing, without OpenJDK source. The notices and licence
terms are in [NOTICE](NOTICE).

rgatk is an independent project. It is not affiliated with or endorsed by the Broad Institute.
