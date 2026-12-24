#!/usr/bin/env bash
# Crop the suite's chr20 inputs to what its cases read: make-ci-inputs.sh GATK_CHECKOUT OUT_DIR
# OUT_DIR mirrors src/test/resources. The reference is N outside the windows below, and the
# cropped reads keep only their RG tag; the suite's goldens show that this changes no output.
set -euo pipefail
X="${1:?GATK checkout}/src/test/resources"; O="${2:?output directory}"
T=org/broadinstitute/hellbender/tools
mkdir -p "$O/large" "$O/$T/walkers/GenotypeGVCFs" "$O/$T/GenomicsDBImport" \
  "$O/$T/mutect" "$O/$T/haplotypecaller"
R=human_g1k_v37.20.21.fasta
python3 -I - "$X/large/$R" <<'PY' | bgzip -c >"$O/large/$R.gz"
import sys
keep = {"20": [(9_990_000, 10_110_000), (5_620_000, 5_630_000)]}
name, pos = None, 0
for line in open(sys.argv[1]):
    if line[0] == ">":
        name, pos = line[1:].split()[0], 0
        sys.stdout.write(line)
        continue
    n = len(line) - 1
    kept = any(a <= pos and pos + n <= b for a, b in keep.get(name, []))
    sys.stdout.write(line if kept else "N" * n + "\n")
    pos += n
PY
samtools faidx "$O/large/$R.gz"
cp "$X/large/human_g1k_v37.20.21.dict" "$O/large/"
crop() { # path, region
  samtools view -b --no-PG --keep-tag RG --output-fmt-option level=9 -o "$O/$1" "$X/$1" "$2"
  samtools index "$O/$1"
}
crop large/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam 20:9999000-10101000
crop large/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.mmp2.bam 20:9999000-10101000
for f in $T/mnp.bam $T/mutect/na12878-chr20-consumes-zero-reference-bases.bam \
  $T/haplotypecaller/issue3466_gatk_cigar_error/{culprit.bam,culprit.bam.bai,GRCh37_MTonly.fa,GRCh37_MTonly.fa.fai,GRCh37_MTonly.dict} \
  $T/haplotypecaller/issue3845_revertSoftClip_bug/{issue3845_bug.bam,issue3845_bug.bam.bai} \
  Homo_sapiens_assembly38_chrM_only.fasta Homo_sapiens_assembly38_chrM_only.fasta.fai Homo_sapiens_assembly38_chrM_only.dict \
  $T/GenomicsDBImport/expected.testGVCFMode.gatk4.g.vcf \
  $T/walkers/GenotypeGVCFs/gvcf.basepairResolution.gvcf $T/walkers/GenotypeGVCFs/testUpdatePGT.gvcf \
  $T/walkers/GenotypeGVCFs/gvcfExample1.vcf $T/walkers/GenotypeGVCFs/ad-bug-input.vcf \
  $T/walkers/GenotypeGVCFs/twoReblocked.g.vcf; do
  mkdir -p "$O/$(dirname "$f")"
  cp "$X/$f" "$O/$f"
done
for b in $T/mnp.bam $T/mutect/na12878-chr20-consumes-zero-reference-bases.bam; do samtools index "$O/$b"; done
du -sh "$O"
