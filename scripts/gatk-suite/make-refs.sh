#!/usr/bin/env bash
# Build the suite's two whole-genome references from local FASTAs instead of downloading them
# (1.8 GB of Git LFS): make-refs.sh GATK_CHECKOUT hg38.fa hs37d5.fa
# Contigs, order and M5 are checked against GATK's own .dict files; the index files are rebuilt.
set -euo pipefail
G="${1:?GATK checkout}"; HG38="${2:?hg38 FASTA}"; B37="${3:?hs37d5 or b37 FASTA}"
L="$G/src/test/resources/large"
make_ref() { # local FASTA, name
  local dict="$L/$2.dict" out="$L/$2.fasta.gz" names
  names="$(mktemp)"
  tr '\t' '\n' <"$dict" | sed -n 's/^SN://p' >"$names"
  samtools faidx -r "$names" "$1" | bgzip -@ 8 -c >"$out"
  samtools faidx "$out"
  local got want
  got="$(samtools dict "$out" | tr '\t' '\n' | grep -E '^(SN|LN|M5):' | shasum)"
  want="$(tr '\t' '\n' <"$dict" | grep -E '^(SN|LN|M5):' | shasum)"
  if [ "$got" != "$want" ]; then echo "$2: differs from GATK's dictionary" >&2; exit 1; fi
  echo "$2: every contig matches GATK's M5"
}
make_ref "$HG38" Homo_sapiens_assembly38
make_ref "$B37" Homo_sapiens_assembly19
