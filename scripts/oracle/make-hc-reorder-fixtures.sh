#!/usr/bin/env bash
# Write the HaplotypeCaller fixtures whose reads header orders or subsets its @SQ lines unlike the
# reference dictionary (GATK matches contigs by name: SequenceDictionaryUtils.java:110-112). Each
# is derived from a committed fixture through SAM, where every read names its contig, so no read
# changes contig: `samtools view -h`, the @SQ lines rewritten, then a stable re-sort into the new
# header's coordinate order (each contig's reads moved as one block, in their original order;
# unplaced reads last). Not `samtools sort`: it reorders reads that share a start (forward strand
# first), which changes GATK's downsampling and read order, so the output would no longer be
# comparable with the original's. Never `samtools reheader` alone: it keeps each read's contig
# *index*, so reads silently move to other contigs.
# Usage: scripts/oracle/make-hc-reorder-fixtures.sh
#
# Writes (tests/fixtures/hc/):
#   pairs_rev.sam        pairs.sam, @SQ order reversed (nref edge2 edge1 str1 chrB chrA); 80
#                        reads have their mate on the other of chrA/chrB
#   synthetic_extra.sam  synthetic.sam with `@SQ SN:chr0 LN:100` first, a contig the reference
#                        lacks and no read uses (every reads-header index is one more than the
#                        reference's)
#   synthetic_chr2.sam   synthetic.sam without chr1: its @SQ line and its reads (chr2 is reads
#                        index 0, reference index 1)
#   flow/flow_basic_rev.sam  flow/flow_basic.sam, @SQ order reversed (flowB flowA)
# synthetic_rev.sam (synthetic.sam, chr2 before chr1) predates this script; the script checks
# that its recipe reproduces it byte for byte.
# The goldens made from these are in vcf_cases.tsv, gvcf_cases.tsv and flow_cases.tsv.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
FIX=tests/fixtures/hc

# in.sam out.sam order... : out.sam is in.sam with its @SQ lines in `order`, each entry a
# contig name of in.sam (its @SQ line is kept as is) or name:length (a new @SQ line); a contig
# of in.sam missing from `order` is dropped with every read placed on it. out.sam is written
# only on success (a temporary file moved into place), so a bad contig name leaves it untouched.
derive() {
  local in="$1" out="$2" tmp
  shift 2
  tmp="$(mktemp "$out.XXXXXX")"
  samtools view -h --no-PG "$in" | awk -F'\t' -v OFS='\t' -v order="$*" '
    BEGIN { n = split(order, want, " ") }
    /^@SQ/ { name = substr($2, 4); sq[name] = $0; next }
    /^@/ {
      if (!done && /^@(RG|PG|CO)/) { emit(); done = 1 }
      print; next
    }
    {
      if (!done) { emit(); done = 1 }
      if ($3 == "*") { unplaced[++nu] = $0 }
      else if ($3 in keep) { reads[$3, ++count[$3]] = $0 }
    }
    END {
      if (bad) exit 1
      for (i = 1; i <= n; i++)
        for (j = 1; j <= count[name_of[i]]; j++) print reads[name_of[i], j]
      for (j = 1; j <= nu; j++) print unplaced[j]
    }
    function emit(   i, p) {
      for (i = 1; i <= n; i++) {
        if (want[i] ~ /:/) {
          split(want[i], p, ":"); print "@SQ", "SN:" p[1], "LN:" p[2]; name_of[i] = p[1]
        } else {
          if (!(want[i] in sq)) { print "unknown contig " want[i] > "/dev/stderr"; bad = 1; exit 1 }
          print sq[want[i]]; keep[want[i]] = 1; name_of[i] = want[i]
        }
      }
    }' >"$tmp" || { rm -f "${tmp:?}"; return 1; }
  mv "$tmp" "$out"
}

check="$(mktemp)"
trap 'rm -f "${check:?}"' EXIT
derive "$FIX/synthetic.sam" "$check" chr2 chr1
cmp -s "$check" "$FIX/synthetic_rev.sam" ||
  { echo "the recipe does not reproduce synthetic_rev.sam" >&2; exit 1; }

derive "$FIX/pairs.sam" "$FIX/pairs_rev.sam" nref edge2 edge1 str1 chrB chrA
derive "$FIX/synthetic.sam" "$FIX/synthetic_extra.sam" chr0:100 chr1 chr2
derive "$FIX/synthetic.sam" "$FIX/synthetic_chr2.sam" chr2
derive "$FIX/flow/flow_basic.sam" "$FIX/flow/flow_basic_rev.sam" flowB flowA
