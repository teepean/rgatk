# HaplotypeCaller 4.6.2.0 recon: `--flow-mode ADVANCED` (Ultima reads), VCF and GVCF

Scope:
- the command wgsextract-cli runs for flow-aware Ultima input: `gatk HaplotypeCaller -R ref.fa -I in.{bam,cram} -O out[.g].vcf.gz --flow-mode ADVANCED --sample-ploidy {1,2} [-L file] [-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60]`;
- one sample, with everything else at its default;
- compared with what rgatk implements today: normal mode, VCF and GVCF, at `main` = aa72fa3.

This recon gives leads, not truth. Every claim cites the GATK line it was read at. Before any claim becomes a test expectation, it should be confirmed against the oracle, either with a jsh fixture or a real run.

The report is split into five files:

| File | Covers |
|---|---|
| this file | what wgsextract-cli passes, the test data, oracle runs on both platforms, the ploidy-1 crash, the size of the work, and the open decisions |
| [`1-reads-frontend.md`](1-reads-frontend.md) | the mode table and how it is applied, read filters, clipping and flow tags, read-group fields, `isActive`, regions and the downsampler |
| [`2-assembly.md`](2-assembly.md) | `finalizeRegion`, `AdaptiveChainPruner`, the homopolymer collapse/uncollapse engine, allele filtering, and the trimmer |
| [`3-likelihood-genotyping.md`](3-likelihood-genotyping.md) | `FlowBasedAlignmentLikelihoodEngine` and the flow-space read model, the 2-thread fill, read disqualification, FRD and the DRAGEN genotypes model, annotations and header lines |
| [`4-gvcf-flow.md`](4-gvcf-flow.md) | the reference-confidence model with the flow flags, `<NON_REF>` genotyping, GVCF header and records, and proposed synthetic tests |

Abbreviations, used in every file:
- `H/` = `reference/gatk/src/main/java/org/broadinstitute/hellbender/` (tag 4.6.2.0).
- `R/` = `crates/rgatk-hc/src/` at aa72fa3.
- `W/` = wgsextract-cli at commit `709de610dc847be885190320aaa1c9f5f8c673e2` (HEAD of `WGSExtract/wgsextract-cli`, 2026-12-11).

Only GATK, htsjdk and barclay sources were read; no OpenJDK or jgrapht source.

Earlier recon this builds on:
- `2026-12-05-haplotypecaller/`, written with flow ADVANCED in mind;
- `2026-12-10-haplotypecaller-gvcf/gvcf-mode.md` (normal-mode GVCF).

Each section lists the corrections it makes to them.

---

## 0.1 What wgsextract-cli passes

Flow mode is switched on by `W/src/wgsextract_cli/core/ultima.py:138-151` (`alignment_flow_data`). A file counts as flow-aware when all three of these hold:
- a read group has `PL:ULTIMA`;
- that read group has an `FO`;
- the first 200 reads (`samtools head -n 200`) contain `\ttp:B:`.

An Ultima file that fails one of the tests is called as ordinary short reads, with a warning.

`W/src/wgsextract_cli/commands/vcf/callers.py:446-462` then adds `--flow-mode ADVANCED` to the HaplotypeCaller command. Nothing else changes: no flow-specific arguments, no `-A`/`-AX`, and the same `--sample-ploidy`, `-L` and `-ERC GVCF -GQB …` handling as the GVCF recon §0 describes.

| Combination | Allowed? | Source |
|---|---|---|
| flow mode + `-ERC GVCF` | yes, on the one-process-per-ploidy-partition path | `callers.py:326-341, 446-462` |
| `--scatter` | only with flow-aware input; otherwise "GATK --scatter requires flow-aware Ultima input" | `callers.py:461-462` |
| `--scatter` + `-ERC GVCF` | no | `callers.py:328-334` |
| `--scatter` + sex/PAR ploidy partitions | no | `caller_ploidy.py:378-380` |
| flow mode + `--pair-hmm-cuda` / `--pair-hmm-neon` | no ("does not accelerate Ultima's flow likelihood model") | `callers.py:316-319, 449-457` |

Under `--scatter`, the interval shards each run as a separate GATK process with the same arguments (`W/.../commands/vcf/gatk_scatter.py`). Each shard is one ordinary HaplotypeCaller run, so rgatk matches it if it matches a single run on that shard's `-L`.

## 0.2 The test data (`data/ug_chr20.sorted.bam`, `data/ug_chr20_10mb.sorted.bam`)

Both files are flow-aware by wgsextract's test. Their `@RG` lines are identical.
- **Read group:** `PL:ULTIMA`, with a 440-character `FO` made of `TGCA` repeated. It also has `mc:20`, `tp:reference`, `tf:1`, `tq:1`, `SF:100` and `PM:V135`.
- **Flow tags:** all of the first 200 reads carry `tp:B:c` and `t0:Z`. In a 20,000-read sample, every read also carries `rq`, `bi`, `pr`, `pt`, `px`, `py`, `si`, `X1`, `MD`, `NM`, `AS` and `RG`.

What the read-group fields mean for GATK:
- `mc:20` sets both the flow-matrix size and the homopolymer collapse threshold (sections 1.4 and 2.3). The default would be 12.
- Only the first 4 characters of `FO` are used.
- **GATK ignores `tp:reference`.** It uses `tp` and `t0` as stored, aligned to SEQ, with the forward flow cycle for both strands (sections 1.4 and 3.2). A port must not "correct" the orientation.

## 0.3 Oracle runs: Linux x86-64 against macOS arm64

The command was run on ug10mb, with GATK 4.6.2.0, `GATK_XMX=16g`, from the repo root:

```
scripts/oracle/gatk HaplotypeCaller -R data/hc/regions/ref38/ref.fasta -I data/ug_chr20_10mb.sorted.bam \
  -O <out>.vcf.gz --sample-ploidy 2 -L data/hc/regions/ug10mb/regions.bed --flow-mode ADVANCED
```

| Run | JVM | Smith-Waterman | Records | Record md5 |
|---|---|---|---|---|
| macOS arm64 | Homebrew OpenJDK 17.0.21.1 | Java (GKL not loaded) | 18,081 | `e894f2d1ace52f2df999121e1afbf170` |
| Linux x86-64, default | Temurin 17.0.21.1+2 | GKL AVX-512 (native) | 18,081 | `895197cec6fed4693b018072dea5518f` |
| Linux, `--smith-waterman JAVA --pair-hmm-implementation LOGLESS_CACHING` | Temurin 17.0.21.1+2 | Java | 18,081 | `895197ce…` (same as the default) |
| Linux, JVM flags `-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic` | Temurin 17.0.21.1+2 | GKL AVX-512 | 18,081 | **`e894f2d1…` (same as the Mac)** |

The record md5 is `gzip -dc | grep -v '^#' | md5sum`.

What the runs show:
- **GKL's native Smith-Waterman makes no difference** in flow mode. The flow likelihood engine builds no PairHMM, so the PairHMM implementation is irrelevant.
- **HotSpot's x86-64 libm intrinsics do make a difference.**
  - In the default Linux run, `Math.log10`/`pow`/`exp` are intrinsified and differ from `StrictMath` in the last ulp. The flow model calls them per flow and per base (section 3, §7).
  - The records still agree on sites, QUAL, FILTER, the FORMAT keys, GT, GQ, PL, AC/AF/AN, MLEAC/MLEAF, DP, MQ, MQRankSum, ExcessHet, `SUSP_NOISY_ADJACENT_TP_VARIANT` and `XC`.
  - They differ in `ASSEMBLED_HAPS`, `FILTERED_HAPS`, BaseQRankSum, ReadPosRankSum, FS, SOR, QD and FORMAT AD/DP. That pattern fits likelihoods landing on the other side of the informativeness and disqualification thresholds, which changes allele filtering's haplotype counts.
- **Turning the intrinsics off makes Linux match the Mac exactly.**
  - `rgatk_java::jmath` already pins `Math == StrictMath` (fixture-checked on arm64).
  - So the target for rgatk is the macOS oracle, or the Linux oracle run with `-XX:-UseLibmIntrinsic`.
  - **Linux flow-mode oracle runs must pass that flag.** `scripts/oracle/gatk` has no hook for JVM flags yet; the run above used its java line with the two flags added.
- **Non-flow GATK is unaffected.** Linux ug10mb VCF output without the flag has 23,586 records with md5 `a3474b1844c06e97f7d3f81c07d524bb`, which is the gate md5 from the Mac.

Timings (Linux, Ryzen 9950X):
- the default run and the Java-SW run were run side by side, taking 202.5 s and 379.3 s wall;
- the run without intrinsics took 188.3 s wall, with peak RSS of about 1.7 GiB;
- the Mac took 328 s wall.

## 0.4 GATK crashes in flow mode at ploidy 1

`--flow-mode ADVANCED --sample-ploidy 1` crashes GATK 4.6.2.0. This was confirmed on Linux on `chr20:5,000,000-5,500,000` of the ug10mb BAM:
- the exit code was 3, with no records written;
- the error was `java.lang.ArrayIndexOutOfBoundsException: Index 2 out of bounds for length 2`;
- it was thrown at `AlleleFilteringHC.getAlleleLikelihoodVsInverse` (`H/tools/walkers/haplotypecaller/AlleleFilteringHC.java:67`), called from `AlleleFiltering.subsetHaplotypesByAlleles` (`AlleleFiltering.java:187`).

The cause is that allele filtering always reads `pls[2]`, but a ploidy-1, two-allele PL array has two entries (sections 2.4 and 3, §5.8). It happens in the first region where allele filtering sees an event.

wgsextract-cli partitions a genome by ploidy: chrM is always haploid, and a male's X/Y non-PAR are too. So a whole-genome flow-mode run through wgsextract fails in GATK on those partitions, in both VCF and GVCF mode. What rgatk should do there is an open decision (§0.6).

## 0.5 Size of the work

| Area | What is new | Rough Java lines to port |
|---|---|---|
| Front end (section 1) | mode plumbing that respects options the user set; MQ 1 and mbq 0 passed through; soft clips always reverted with `os`/`oe` tags; flow-tag hard clipping; read-group `PL`/`FO`/`mc` parsing; GATK's error behaviour on bad flow input | ~200, mostly small items |
| Assembly (section 2) | `AdaptiveChainPruner` with its log-odds math (`Math.expm1` is new to `jmath`); prune factor 0 for dangling ends; homopolymer uncollapse after likelihoods; allele filtering (clusters, RPL/SOR removal, suspicious locations); the HashMap-ordered haplotype list it hands on; `XC`, `ASSEMBLED_HAPS`, `FILTERED_HAPS` | ~1,150 |
| Likelihoods and genotyping (section 3) | `FlowBasedAlignmentLikelihoodEngine`, `FlowBasedRead` matrix, flow key codec, `FlowBasedHaplotype`, read/haplotype score; flow disqualification threshold; FRD and the DRAGEN genotypes model; new header lines | ~1,400 (about 1,500–2,000 lines of Rust) |
| GVCF (section 4) | the flow branches of the reference-confidence model (deletion quality, the qual ≤ 6 deletion skip, the `os`/`oe` span); `<NON_REF>` through FRD; header and INFO keys | about six small or medium items; the large parts are shared with sections 2 and 3 |

In total that is about 2,700–3,000 lines of GATK logic, roughly the size of plan 3 (assembly) and plan 4 (likelihoods and genotyping) together. Most of it is new code paths, not changes to existing ones. Normal mode is untouched apart from the plumbing.

Determinism, summarised across sections:
- **The 2-thread likelihood fill is order-independent and bit-identical.** Each cell is a pure function, and there is no reduction.
- **Allele filtering hands genotyping a haplotype list in Java `HashMap` order.** It is deterministic, since the hash is `Arrays.hashCode` of the bases, but it must be emulated. It decides which haplotype supplies an event's attributes.
- **`AdaptiveChainPruner` keys a multimap by vertex identity hash.** This changes nothing while a graph has at most 100 variants. Beyond that, the cut-off among chains that are tied on every key depends on the JVM run, so GATK is itself nondeterministic there; treat it as a known divergence.
- **`Math.*` must match `StrictMath`** (§0.3). That covers `Math.expm1`, new here, and `Math.round(+Inf)` saturating to qual 93.

## 0.6 Open decisions (for the user, before a design)

1. **Ploidy 1.** GATK crashes (§0.4). The options:
   - rgatk fails the same way at the same point;
   - it refuses flow mode with ploidy 1 up front, with a clear message;
   - it computes something GATK cannot, which then has no oracle.
2. **Hidden mode arguments.** GATK accepts five hidden arguments that ADVANCED sets explicitly (section 1.1). rgatk rejects them as unknown today. Does rgatk accept them with the same values only, or reject them?
3. **Scope of the first flow plan.** VCF first and GVCF after (the GVCF part is small once section 3 exists), or both at once?
4. **Oracle split.** Linux can produce flow-mode truth with `-XX:-UseLibmIntrinsic` (§0.3). Large flow-mode oracle runs could move to Linux, as was done for normal mode.

## 0.7 Suggested order of work (for the design to confirm)

1. **Plumbing and front end** (section 1): mode options, MQ/mbq, soft-clip revert with `os`/`oe`, flow-tag clipping, read-group parsing.
   - Gate: `rgatk-hc-regions` active regions against GATK `--assembly-region-out` in flow mode. The regions depend only on the front end.
2. **Flow likelihood engine** (section 3, rows 1–7), with jsh fixtures on the flow matrix and the score.
3. **Adaptive pruning** (section 2.2).
4. **Allele filtering and uncollapse** (sections 2.3–2.4), with the HashMap order.
5. **FRD and the DRAGEN genotypes model**, then annotations and header lines (section 3, rows 9–15).
   - Gate: the ug10mb VCF against `e894f2d1…`.
6. **GVCF** (section 4), using its synthetic fixtures, then a ug10mb `-ERC GVCF` gate.
