# Files from DNA testing companies

Date: 2026-12-24. HaplotypeCaller and GenotypeGVCFs on BAM and CRAM files as companies deliver them,
rgatk against GATK 4.6.2.0 on Linux x86-64.

The files belong to private people. This page gives only company, sequencer and totals; the files
and the per-file results stay on the test machine. Most companies are named by the files' owners,
MyHeritage by the file name. The sequencer comes from the read names.

## Verdict

- **Every gVCF and VCF record compared is identical** to GATK with its Java PairHMM, in ten files:
  eight from six companies, and two whose company is not identified.
- **Against GATK's default PairHMM** (Intel GKL) a few records differ, none in genotype.
- **Two files have no read group** (YSEQ, Nebula Genomics 0.4x). GATK refuses them, and so does rgatk
  0.2.0; rgatk 0.2.1 and later take the reads as one sample
  ([known differences](../../known-differences.md#accepted-by-rgatk-refused-by-gatk)).

## Whole chromosomes

rgatk and GATK each ran on the same `-L` intervals: tellmeGen chrX in four parts, MyHeritage chr1
and chr6 in parts of about 32 Mb, the rest one chromosome at a time. "Default GATK" counts the
records that differ from GATK with GKL.

| Company | Sequencer | Input | Compared | Identical gVCF records | Default GATK |
|---|---|---|---|---:|---|
| tellmeGen | MGI DNBSEQ-T7 | CRAM, GRCh37 | chr20, X, Y, M | 10,376,845 | chr20: 208, and 3 only in GATK (others not run) |
| MyHeritage | Ultima | CRAM, GRCh37 | chr1, 6, 20, X | 24,814,324 | 50 |
| Nebula Genomics, 0.4x | Illumina HiSeq X | BAM, GRCh37 | chr20, X, Y, M | 80,171 | chr20: 0 (others not run) |

## Small regions, ten files

The same regions in every file, about 1.7 Mb: parts of chromosomes 3, 6 (HLA), 20, X (the end of
PAR1) and Y, and the first 600 bases of the mitochondrial DNA. The 0.4x file has all of chromosome
20 instead of 1 Mb. GenotypeGVCFs ran on GATK's gVCF.

| Company | Sequencer | Reads | gVCF records | GenotypeGVCFs records | Default GATK, gVCF |
|---|---|---|---:|---:|---|
| tellmeGen | MGI DNBSEQ-T7 | 150 bp paired | 86,727 | 9,071 | 29, and 1 only in each |
| tellmeGen | MGI DNBSEQ-T7 | 150 bp paired | 49,238 | 7,140 | 31, and 1 only in rgatk |
| MyHeritage | Ultima | single-end | 73,121 | 2,559 | 1 |
| Nebula Genomics | MGI DNBSEQ-T7 | 150 bp paired | 59,377 | 8,952 | 44 |
| Nebula Genomics, 0.4x | Illumina HiSeq X | 151 bp paired | 34,337 | 6,300 | 0 |
| Dante Labs | Illumina NovaSeq 6000 | 150 bp paired | 126,449 | 7,134 | 17 |
| YSEQ | MGI DNBSEQ-G400 | 400 bp single-end | 259,833 | 1,758 | 2 |
| Sequencing.com | MGI DNBSEQ-G400 or T7+ | 150 bp paired | 41,479 | 6,190 | 13 |
| not identified | Illumina NovaSeq X | 150 bp paired | 113,229 | 8,119 | 9 |
| not identified | probably GeneMind SURFSeq | 150 bp paired | 116,320 | 6,689 | 23 |
| **Total** | | | **960,110** | **63,912** | **169, and 3 only in one** |

All records in the two middle columns are identical to GATK's. The first file of tellmeGen,
MyHeritage and the 0.4x Nebula file are the ones in the table above, so the two tables overlap.

## Complete files, rgatk only

| Company | gVCF records | Time | Threads |
|---|---:|---:|---:|
| tellmeGen | 132,124,090 | 4,450 s | 14 |
| MyHeritage | 136,529,275 | not timed (paused part-way) | 16 |
| Nebula Genomics, 0.4x | 1,435,845 | 170 s | 12 |

All three finished without errors. Other jobs ran at the same time, so the times are not
benchmarks. **This output was not compared with a whole-genome GATK run.**

It does differ from GATK run on one chromosome at a time. For tellmeGen the difference includes 45
genotypes on chr20, all in one place, and 84 on Y, in 11 places. GATK behaves the same way: it draws
from one random sequence per run when it thins very deep places, so what ran earlier affects what
comes later. Two checks, with the same intervals in both tools:

- **tellmeGen:** each of those 12 places alone, and again after a 200-base region of chr1. GATK's own
  records changed at all 12 places, and its genotypes at 10 of them. rgatk's records were identical
  to GATK's in all 24 runs.
- **MyHeritage:** one chrX region alone, and again after a chr20 region, with the same result.

## Method

- **rgatk:** the released 0.2.0 Linux binary, except for tellmeGen chrX and the MyHeritage
  complete file (a build of `ab22383`, the same code). The two files without a read group got one
  with `samtools addreplacerg`.
- **Arguments, both tools:** `--sample-ploidy 2 -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60`.
- **GATK:** `--pair-hmm-implementation LOGLESS_CACHING` for the comparison, and once more without it
  for the default. Java ran with `-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic`.
- **Compared:** all record lines, byte for byte. Headers were not compared.
- **Small regions:** cut from the original files with samtools; both tools read the same cut.

## Limits

- One or two files per company. Another file from the same company can use another sequencer,
  reference or pipeline.
- Most files were compared on about 0.05% of the genome.
- Only normal mode was tested here. MarkDuplicates was not: rgatk supports it in flow mode only.
