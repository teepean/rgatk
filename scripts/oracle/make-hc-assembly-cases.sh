#!/usr/bin/env bash
# Regenerate tests/golden/hc/assembly/ from tests/fixtures/hc/assembly_cases.tsv with the GATK
# oracle (HaplotypeCaller 4.6.2.0, normal mode).
# Usage: scripts/oracle/make-hc-assembly-cases.sh [case ...]   (default: every case)
#
# assembly_cases.tsv has the columns of cases.tsv (case, fixture, ref, input, ploidy, expect,
# args). Inputs live in tests/golden/hc/inputs/ and are built exactly as
# scripts/oracle/make-hc-region-cases.sh builds them (BAM: `samtools view -b --no-PG` + `samtools
# index`; CRAM: CRAM 3.0, `multi_seq_per_slice=1`, `UR` removed from every @SQ, + .crai). An input
# of a fixture that cases.tsv also uses belongs to the region goldens and is only built if
# missing; the inputs of the other (assembly-only) fixtures are rebuilt on a full run.
# Per case, GATK runs from the repository root:
#   scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/<ref> -I <input> -O <tmp>.vcf.gz
#     --sample-ploidy <ploidy> [args] --debug-assembly-region-state assembly/<case>.state
#     -bamout <tmp>.bam --bam-writer-type ALL_POSSIBLE_HAPLOTYPES
# and writes assembly/<case>.exit (GATK's exit code); on exit 0 assembly/<case>.state (GATK's file,
# verbatim) and assembly/<case>.haplotypes.tsv; otherwise assembly/<case>.error (GATK's error
# message) and no .state. The VCF and the bamout are not kept.
#
# <case>.haplotypes.tsv: the bamout records of read group ArtificialHaplotypeRG
# (`samtools view -r ArtificialHaplotypeRG`), one tab-separated row each, no header:
#   QNAME  RNAME  POS  CIGAR  MAPQ  HC  CR  SEQ
# HC is the integer value of the record's HC:i tag, CR the value of its CR:Z tag. Rows are sorted
# by the counter N of QNAME `HC_<N>_<i>` (numeric), then by i (numeric). The bamout itself is
# coordinate-sorted, so its record order is not this order.
#
# A case whose outcome disagrees with its expect column (ok / fail:...) is reported and makes the
# script exit 1. Oracle logs: data/golden-logs/hc-assembly/<case>.log (git-ignored).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/hc
GOLD=tests/golden/hc
INPUTS="$GOLD/inputs"
OUT="$GOLD/assembly"
LOGS=data/golden-logs/hc-assembly
mkdir -p "$INPUTS" "$OUT" "$LOGS"
export GATK_XMX="${GATK_XMX:-16g}"

if ! scripts/oracle/gatk --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

# Fixtures whose inputs belong to the region goldens (cases.tsv).
REGION_FIXTURES=" $(grep -v '^#' "$FIX/cases.tsv" | cut -f2 | sort -u | tr '\n' ' ') "

WANT=("$@")
selected() { # case -> 0 if it is to be regenerated
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}
if [ "${#WANT[@]}" -eq 0 ]; then
  find "$OUT" -type f -delete
  for fx in $(grep -v '^#' "$FIX/assembly_cases.tsv" | cut -f2 | sort -u); do
    case "$REGION_FIXTURES" in *" $fx "*) continue ;; esac
    rm -f "${INPUTS:?}/${fx:?}".bam "${INPUTS:?}/${fx:?}".bam.bai "${INPUTS:?}/${fx:?}".cram \
      "${INPUTS:?}/${fx:?}".cram.crai
  done
else
  for c in "${WANT[@]}"; do
    rm -f "${OUT:?}/${c:?}".state "${OUT:?}/${c:?}".haplotypes.tsv "${OUT:?}/${c:?}".exit \
      "${OUT:?}/${c:?}".error
  done
fi

input_for() { # fixture kind ref -> input path (built if missing)
  local fx="$1" kind="$2" ref="$3"
  case "$kind" in
    bam)
      if [ ! -f "$INPUTS/$fx.bam" ]; then
        samtools view -b --no-PG -o "$INPUTS/$fx.bam" "$FIX/$fx.sam" &&
          samtools index "$INPUTS/$fx.bam" ||
          { echo "BAM build failed: $fx" >&2; return 1; }
      fi
      echo "$INPUTS/$fx.bam"
      ;;
    cram)
      local out="$INPUTS/$fx.cram"
      if [ ! -f "$out" ]; then
        samtools view -C -T "$FIX/$ref" --no-PG --output-fmt-option version=3.0 \
          --output-fmt-option multi_seq_per_slice=1 -o "$out.tmp" "$FIX/$fx.sam" &&
          samtools view -H --no-PG "$out.tmp" | sed $'s/\tUR:[^\t]*//' >"$out.hdr" &&
          samtools reheader --no-PG "$out.hdr" "$out.tmp" >"$out" &&
          samtools index "$out" ||
          { echo "CRAM build failed: $fx" >&2; rm -f "${out:?}" "${out:?}.tmp" "${out:?}.hdr"; return 1; }
        rm -f "${out:?}.tmp" "${out:?}.hdr"
      fi
      echo "$out"
      ;;
    *) echo "unknown input kind '$kind'" >&2; return 1 ;;
  esac
}

# bamout -> haplotypes.tsv rows (see the header); exit 1 if a record lacks HC:i or CR:Z.
haplotype_rows() {
  samtools view -r ArtificialHaplotypeRG "$1" |
    awk -F'\t' 'BEGIN { OFS = "\t" }
      {
        hc = ""; cr = ""; hasHc = 0; hasCr = 0
        for (i = 12; i <= NF; i++) {
          if (substr($i, 1, 5) == "HC:i:") { hc = substr($i, 6); hasHc = 1 }
          else if (substr($i, 1, 5) == "CR:Z:") { cr = substr($i, 6); hasCr = 1 }
        }
        if (!hasHc || !hasCr || $1 !~ /^HC_[0-9]+_[0-9]+$/) { bad = 1; print "bad haplotype record: " $1 > "/dev/stderr"; next }
        split($1, n, "_")
        print n[2], n[3], $1, $3, $4, $6, $5, hc, cr, $10
      }
      END { exit bad }' |
    LC_ALL=C sort -t $'\t' -s -k1,1n -k2,2n | cut -f3-
}

bad=0
found=0
while IFS=$'\t' read -r name fixture ref input ploidy expect args; do
  [ -z "$name" ] && continue
  case "$name" in '#'*) continue ;; esac
  selected "$name" || continue
  found=1
  in="$(input_for "$fixture" "$input" "$ref")" || { bad=1; continue; }
  extra=()
  # shellcheck disable=SC2206
  [ "$args" = - ] || extra=($args)
  tmp="$(mktemp -d)"
  scripts/oracle/gatk HaplotypeCaller -R "$FIX/$ref" -I "$in" -O "$tmp/out.vcf.gz" \
    --sample-ploidy "$ploidy" "${extra[@]+"${extra[@]}"}" \
    --debug-assembly-region-state "$OUT/$name.state" -bamout "$tmp/out.bam" \
    --bam-writer-type ALL_POSSIBLE_HAPLOTYPES >"$LOGS/$name.log" 2>&1 </dev/null
  rc=$?
  echo "$rc" >"$OUT/$name.exit"
  if [ "$rc" -eq 0 ]; then
    haplotype_rows "$tmp/out.bam" >"$OUT/$name.haplotypes.tsv" ||
      { echo "$name: bamout haplotype records not as expected" >&2; bad=1; }
  else
    rm -f "${OUT:?}/${name:?}.state"
    # The message block of GATK's error report, with the repository path made relative.
    sed -n '/^A USER ERROR has occurred/,/^\*\*\*\*\*/p' "$LOGS/$name.log" | grep -v '^\*\*\*\*\*' |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
    [ -s "$OUT/$name.error" ] || grep -m1 -E 'Exception|ERROR' "$LOGS/$name.log" |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
  fi
  rm -rf "${tmp:?}"
  case "$expect" in
    ok) [ "$rc" -eq 0 ] || { echo "$name: expected ok, GATK exit $rc" >&2; bad=1; } ;;
    fail:*) [ "$rc" -ne 0 ] || { echo "$name: expected a failure, GATK exit 0" >&2; bad=1; } ;;
    *) echo "$name: unknown expect '$expect'" >&2; bad=1 ;;
  esac
  if [ "$rc" -eq 0 ]; then
    echo "$name exit=0 assembled=$(grep -c '^Number of reads in region: ' "$OUT/$name.state") haplotype_records=$(wc -l <"$OUT/$name.haplotypes.tsv" | tr -d ' ')"
  else
    echo "$name exit=$rc"
  fi
done <"$FIX/assembly_cases.tsv"
if [ "$found" -eq 0 ]; then
  echo "no case of assembly_cases.tsv selected" >&2
  exit 1
fi
exit $bad
