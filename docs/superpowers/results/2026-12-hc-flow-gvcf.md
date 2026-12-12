# HaplotypeCaller flow mode GVCF results (plan 3c-2)

Date: 2026-12-12. GATK 4.6.2.0 on the Mac (Java 17, `GATK_XMX` 8g for the synthetic goldens and
16g for real data). Real data: the deep Ultima 10 Mb BAM and its CRAM copy (GRCh38, the 10 Mb
bed), and a 1 Mb spot of the Ultima chr20 BAM. Aggregate numbers only.

## Where GATK contradicted R4 (Task 1)

R4 is `docs/superpowers/research/2026-12-11-flow-mode/4-gvcf-flow.md`. The synthetic fixtures
of §4.8 were run through GATK; `flow_gvcf_goldens_answer_recon` (`crates/rgatk-hc/tests/
flow_golden.rs`) asserts GATK's answers. Three of them refine or differ from R4 or the plan:

- **T4 / hazard 2 (§4.6): the input-CIGAR form is unreachable; the hazard is live through
  realignment.**
  - R4 asked that a deletion next to an insertion index its next base as Java does. GATK's
    default `GoodCigarReadFilter` (`CigarUtils.isGood`: no consecutive indels) drops *input* reads
    whose CIGAR has one: the 4 `1D2I`/`2I1D` reads of `fg_delqual`. Both loci equal normal mode's.
  - Reads in a variant span reach the reference model realigned to their best haplotype
    (`AlignmentUtils.createReadAlignedToRef`). CigarBuilder writes a deletion before an adjacent
    insertion, so realigned reads can carry `D` directly followed by `I`.
  - `fg_delins` covers this. Its haplotype's 6-base replacement aligns as 6D6I; GATK's `-bamout`
    holds 13 reads realigned `76M6D6I…`. The first inserted base equals the third deleted base.
  - In flow mode its deletion quality there is that base's (Q40), not 30. The D3-D5 block's
    hom-var PL is 0 in flow mode and 120 in normal mode, and every other block is identical.
    Hazard 2 is live in GATK and covered.
- **T14 (§4.3, surprise 7): the GVCF REF/ALT PLs at the FRD site equal VCF mode's.** R4
  predicted that FRD with `<NON_REF>` as a foreign allele makes them differ. At the biallelic
  FRD site the gVCF's first three PLs are the VCF's, and differ only from `--apply-frd false`.
  `<NON_REF>`'s per-read likelihood is the worse concrete allele's, so as the foreign allele it
  lifts no homozygous genotype. No `fg_calls` site shows a difference.
- **T5 (plan Step 4): the flow DP equals normal mode's at single-end soft clips.** The plan
  expected it below. R4 predicted equal, and GATK agrees: normal mode hard-clips single-end
  reads' clips (no well-defined fragment), and flow mode reverts them and skips them by
  `os`/`oe`. Both leave them out of DP. The records still differ (GQ 75 against 69), since
  the reverted bases count in flow mode's indel-informativeness test. T6 (paired reads, reverted
  in both modes) gives the lower flow DP.

Every other T case answered as R4 predicted. T12 (ploidy 1 with allele filtering) crashes as in
VCF mode.

## Pinned GATK record md5s (Task 1 Step 3)

`gzip -dc gatk.g.vcf.gz | grep -v '^#' | md5`, pinned in `scripts/gate/hc-flow.sh`:

| case | record md5 | records | blocks | GATK time |
|---|---|---|---|---|
| `ug10mb.gvcf` | `d314c96ec9089f5a43e1e9f4efc03d24` | 199,645 | 175,668 | 423 s |
| `ug10mb.gvcf.default` | `15feb3e9c45d03a1367dfd61ffa0dd4d` | 1,118,454 | 1,094,477 | 395 s |
| `ug10mb.cram.gvcf` | `d314c96ec9089f5a43e1e9f4efc03d24` | 199,645 | 175,668 | 358 s |
| `ug10mb.cram.gvcf.default` | `15feb3e9c45d03a1367dfd61ffa0dd4d` | 1,118,454 | 1,094,477 | 358 s |
| `ploidy1-nofilter.gvcf` | `ddb33319f2926ea5cde15f4cddb628fc` | 2,651 | 1,405 | 19 s |
| `ug.chr20.spot.gvcf` | `60868e589437c3850a14f4d735e511e3` | 40,182 | 31,528 | 98 s |

- The CRAM gVCFs equal the BAM gVCFs record for record.
- The ploidy-2 10 Mb gVCFs carry 8,791 SUSP records, 465 XC=1 records and 14,927 with
  FILTERED_HAPS>0, in both band settings. The ploidy-1 run has no filtering keys; 42 records carry
  XC=1.
- `ug.chr20.gvcf` and `ug.chr20.cram.gvcf` are unpinned: their truth is the Linux task's.
- GenotypeGVCFs (`GATK_ONLY=1 scripts/gate/ggvcf.sh`) on the first five exits 0. The four 10 Mb
  cases give 18,081 records each, and `flow.ploidy1-nofilter.gvcf` gives 200.

## Synthetic goldens (Task 1)

- **Fixtures** (`scripts/oracle/make-hc-flow-fixtures.py`, reference `ref_flow_gvcf.fa`, loci
  in `tests/fixtures/hc/flow/gvcf_loci.tsv`):
  - `fg_delqual`: T1-T4, 9 loci;
  - `fg_softclip`: T5, T6;
  - `fg_lowmq_tails`: T7, T8;
  - `fg_disq`: T9;
  - `fg_calls`: T10, T11, T14, a `*` region and phasing;
  - `fg_delins`: hazard 2 through realignment.

  The existing fixture files are byte-identical.
- **Rows:** `flow_cases.tsv` has 36 GVCF rows and one new VCF row (`fg_calls`).
  - 34 GVCF rows exit 0. That includes the three `fg_*.g.p1` rows: no region reaches allele
    filtering, so their expect is `ok+note`.
  - The two `.g.p1` rows on `flow_basic` and `flow_weak` exit 3 with
    `Index 2 out of bounds for length 2`.
- **GenotypeGVCFs:** all 34 derived `flow.*` cases (`make-ggvcf-cases.sh`) exit 0.
- **Spelling:** `flow_gvcf_dont_use_soft_clips` (`--dont-use-soft-clipped-bases true` with
  flow GVCF) exits 3 in GATK. rgatk keeps refusing it with exit 2.
- **Fixture notes:**
  - The inactive fixtures have no active region in any of their rows.
  - A Q200 base cannot be written in SAM text. `fg_delqual`'s BAM is built by
    `scripts/oracle/sam-raw-qual-bam.py`.
  - GATK also stops ("Base quality score -56 is invalid", in every mode) when a region
    hard-clips a read holding such a base. So the Q200 reads lie inside both padded inactive
    regions they meet.
  - T11's 0/0 needs FRD: 6 alt reads at MQ 5, at a site deepened by 25 reference reads. Weak
    flow alleles that survive allele filtering stay 0/1, with hom-ref PL 1-3.
