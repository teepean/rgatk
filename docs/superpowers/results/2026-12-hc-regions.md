# HaplotypeCaller plan 2 results: reads, activity and assembly regions

Date: 2026-12-06. rgatk at the commit that adds this file; GATK 4.6.2.0 (htsjdk 4.2.0, Java 17,
GKL not loaded), normal mode, `GATK_XMX=16g`.

## Verdict

- **Golden gate: PASS.** 38 GATK oracle cases (35 successful runs, 3 expected failures) in
  `tests/fixtures/hc/cases.tsv`; `crates/rgatk-hc/tests/region_golden.rs` gives a byte-identical
  `--assembly-region-out` file and identical region read rows for every successful case, and an
  error of the same kind for every failing one.
- **Real-data region gate: PASS on 3 of 4 runs; the 4th differs only by the listed plan-5 RNG
  interleaving.** chr20, X PAR and the Ultima 10 Mb run give byte-identical IGV files and
  identical region rows (span, isActive, numReads). X non-PAR (965,306 regions) differs in 2
  adjacent regions right after the only downsampled read start on X, after GATK's calls had
  made thousands of QD fix-up draws on the same random generator; GATK with
  `-AX QualByDepth` (no fix-up draws) over the same range is byte-identical to rgatk.
  No region-engine fix was needed.
- **Speed:** rgatk's region front end runs chr20 of a private whole-genome CRAM in 16 s single-threaded.
  GATK's times are for the full HaplotypeCaller run (assembly, Java PairHMM, DEBUG logging), so
  they are an upper bound for GATK's region work, not a like-for-like comparison.

## Golden cases (`tests/golden/hc/`)

Inputs are built with samtools 1.23.1 from the SAM fixtures by
`scripts/oracle/make-hc-region-cases.sh` and committed (`tests/golden/hc/inputs/`, 25 files,
91 KB); GATK's outputs per case are `regions/<case>.{exit,igv,regions.tsv}` or
`regions/<case>.error` (111 files, 51 KB). Synthetic fixtures are written by
`scripts/oracle/make-hc-region-fixtures.py` (deterministic).

| Group | Cases | What they cover |
|---|---|---|
| every fixture x ploidy 1, 2, 3 | 21 | `reads` (filters, MAPQ 255, placed unmapped, `SEQ *`, `QUAL *`, N ops, lowercase and IUPAC bases), `pileup` (base-quality and MAPQ rules), `downsample` (60 reads at one start), `synthetic` (both contigs, het SNPs, a dense SNP run cut at a minimum, a 2-base deletion, an insertion, 15-base HQ soft clips at a SNP: 12 `HIGH_QUALITY_SOFT_CLIPS` loci, 70 reads at one start), `dense` (80 and 55 reads at two starts before any variant), `adaptor` (60-base fragments reading into the adaptor; TLEN 0 and same-strand pairs), `iupac` (lowercase / IUPAC / N reference and reads, IUPAC first base of chr2) |
| ploidy 4 | 1 | `synthetic` |
| reads-header order | 2 | `synthetic_rev` (chr2 before chr1), whole contigs and `-L` |
| `-L` | 7 | BED and `.intervals` with a gap, abutting intervals, two contigs, unsorted lines; BED + literal intervals; empty BED (header only); literal lists on `pileup` and `iupac` |
| CRAM 3.0 + `.crai` | 4 | `reads` (SEQ `*`, QUAL `*`, placed unmapped reads, one multi-reference slice holding chr1, chr2 and unplaced reads), `synthetic` (whole and BED), `adaptor` |
| failures | 3 | invalid base `=` (GATK exit 2, `non-standard non-IUPAC base`); BAM without index, with and without `-L` (GATK exit 2, `Traversal by intervals was requested but some input files are not indexed`; rgatk `no index found`) |

Downsampling is exercised (and checked in the test) at downsample chr1:1001, dense chr1:500 and
chr1:800, synthetic chr1:200; all before any variant, so GATK's draws there cannot have been
moved by a QD draw.

## Real-data gate (`scripts/gate/hc-regions.sh`)

Inputs stay in the git-ignored `data/`. Three runs use a private whole-genome Ultima CRAM
(GRCh37); only aggregate numbers from it are reported here. GATK ran HaplotypeCaller with `--assembly-region-out`
and `--verbosity DEBUG` (the four runs concurrently, on a 10-core Apple M5); rgatk ran
`rgatk-hc-regions` (release build, one thread) afterwards on the idle machine.

| Run | Reference, input | Ploidy, `-L` | Regions | Active | Downsampled starts | IGV / rows | GATK (full HC) | rgatk regions |
|---|---|---|---:|---:|---:|---|---|---|
| wgs.chr20 | GRCh37, private WGS CRAM | 2, `-L 20` | 474,146 | 215,814 | 1 | identical | 1155 s, 968 MiB | 16.2 s, 253 MiB |
| wgs.xnonpar | GRCh37, private WGS CRAM | 1, X outside the PARs | 965,306 | 373,358 | 1 | 2 regions differ (listed below) | 1978 s, 1062 MiB | 21.6 s, 522 MiB |
| wgs.xpar | GRCh37, private WGS CRAM | 2, X PARs to the contig ends | 21,224 | 9,283 | 0 | identical | 62.6 s, 980 MiB | 6.9 s, 489 MiB |
| ug10mb | GRCh38, Ultima HG002 BAM | 2, chr20:1-10,000,000 | 63,187 | 24,185 | 0 | identical | 554 s, 595 MiB | 16.9 s, 73 MiB |

The X partitions follow wgsextract: the non-PAR body of X at ploidy 1, the rest (GRCh37 PAR1
X:60,001-2,699,520 and PAR2 X:154,931,044-155,260,560, extended to the contig ends) at ploidy 2.

Timings are wall clock (`/usr/bin/time -l`), peak RSS is the maximum resident set size. GATK's
figures include variant calling, the Java fallback PairHMM and tens of GB of DEBUG log output;
they are not a measure of GATK's region front end alone.

### Downsampling events and the plan-5 RNG interleaving

GATK's `PositionalDownsampler` (`ReservoirDownsampler.java:122`) and `QualByDepth.fixTooHighQD`
(`QualByDepth.java:107`, a `nextGaussian` for every call with QD > 35) draw from the same
`Utils.getRandomGenerator()`. rgatk's region front end makes no calls, so its generator is at the
seed state at every downsampled start, while GATK's has moved by every earlier fix-up.

- **chr20:** one downsampled read start, after many calls. The kept reads may differ, but both
  keep 50 and the regions came out identical.
- **X non-PAR (listed for plan 5):** one downsampled read start. The region holding it is
  identical; the next active stretch is cut differently, giving 2 adjacent regions with
  different spans and read counts. Every other region of the run is identical and the outputs
  re-synchronise right after. Evidence that this is the generator state and not the region
  engine:
  1. GATK on a short window ending just past the event (no QD > 35 call before the event inside
     it), with and without `-AX QualByDepth`: both byte-identical to rgatk on the same window,
     including these regions.
  2. Thousands of GATK's calls before the event have QD > 35, each a fix-up draw.
  3. GATK over the whole non-PAR range again, with `-AX QualByDepth` (no QD, so no fix-up draws):
     its IGV file and region rows are byte-identical to rgatk's over all 965,306 regions, while
     the default run differs from both at exactly these 2 regions.

## Known differences

Only the X non-PAR RNG interleaving above (plan 5). Carried over from Task 6: the read-pull
watermark does not emulate `IntervalAlignmentContextIterator`'s lookahead (matters only for plan 5's RNG interleaving), and a
malformed read lying only past the last interval locus is not reported (GATK throws).

## Reproduce

    scripts/oracle/make-hc-region-cases.sh            # goldens (GATK, ~5 min)
    cargo test -p rgatk-hc --test region_golden
    scripts/gate/hc-regions.sh INPUT REF [PLOIDY] [-L x]... [OUTDIR]   # SKIP_GATK=1 reuses GATK
