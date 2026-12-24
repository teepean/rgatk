#!/usr/bin/env bash
# rgatk's cases from Picard's MarkDuplicatesForFlowHelperTest: make-markdup-cases.sh PICARD_LOG OUT_DIR
# PICARD_LOG is run-tests.sh's log of a Picard run. Per case: NNN.bam (the input), and in
# cases.tsv its number, the read count, Picard's duplicate reads (their positions in the file,
# "-" for none) and the options.
set -euo pipefail
L="${1:?log}"; O="${2:?output directory}"; mkdir -p "$O"
printf '# case\treads\tduplicates\toptions\n' >"$O/cases.tsv"
for d in "$L"/MarkDuplicates.*; do
  n="${d##*.}"
  # Neither the records nor their order change, only the duplicate flag and the PG tag.
  cmp <(samtools view -F 0 "$d/input.bam" | cut -f 1,3-11) <(samtools view "$d/output.bam" | cut -f 1,3-11)
  cp "$d/input.bam" "$O/$n.bam"
  reads="$(samtools view -c "$d/input.bam")"
  dups="$(samtools view "$d/output.bam" | awk 'int($2/1024)%2{printf "%s%d",s,NR;s=","}')"
  opts="$(grep -vE '^(MarkDuplicates$|INPUT=|OUTPUT=|METRICS_FILE=)' "$d/args" | tr '\n' '\t' | sed 's/\t$//')"
  printf '%s\t%s\t%s\t%s\n' "$n" "$reads" "${dups:--}" "$opts" >>"$O/cases.tsv"
done
