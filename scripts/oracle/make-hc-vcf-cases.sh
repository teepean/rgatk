#!/usr/bin/env bash
# Regenerate the case goldens of tests/golden/hc/vcf/ from tests/fixtures/hc/vcf_cases.tsv with
# the GATK oracle (HaplotypeCaller 4.6.2.0, normal mode, default annotations).
# Usage: scripts/oracle/make-hc-vcf-cases.sh [case ...]   (default: every case)
#
# vcf_cases.tsv has the columns of cases.tsv (case, fixture, ref, input, ploidy, expect, args).
# Inputs live in tests/golden/hc/inputs/ and are built exactly as
# scripts/oracle/make-hc-assembly-cases.sh builds them (BAM: `samtools view -b --no-PG` +
# `samtools index`; CRAM: CRAM 3.0, `multi_seq_per_slice=1`, `UR` removed from every @SQ, +
# .crai). Input kind cram30: <fixture>.cram30.cram, CRAM 3.0 with samtools' default slicing (no
# `multi_seq_per_slice`, so each contig gets its own containers and slices), `UR` removed, +
# .crai. Input kind cram21: <fixture>.cram21.cram, the same as cram30 but CRAM 2.1
# (`version=2.1`). Input kind bam-raw: <fixture>.raw.bam, built by scripts/oracle/sam-raw-pnext-bam.py
# (PNEXT values below 0, which SAM text cannot carry) + `samtools index`. An input of a fixture
# that cases.tsv or assembly_cases.tsv also uses belongs to those goldens and is only built if
# missing; the inputs of the VCF-only fixtures are rebuilt on a full run. Per case, GATK runs
# from the repository root:
#   scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/<ref> -I <input> -O <tmp>/out.vcf
#     --sample-ploidy <ploidy> [args]
# and writes vcf/<case>.exit (GATK's exit code); on exit 0 vcf/<case>.vcf, GATK's plain-text VCF
# without its `##GATKCommandLine` line (it holds the date and local paths); otherwise
# vcf/<case>.error (GATK's error message). The position of `##GATKCommandLine` in GATK's header
# is checked on every case: after the last ##FORMAT line, before the first ##INFO line (where
# rgatk_hc::vcf_out puts a command line); a case where it is elsewhere fails.
# The two goldens of the VCF writer's own test (hc_synthetic.vcf, hc_snv_indel.vcf) are not
# touched.
#
# A case whose outcome disagrees with its expect column (ok / fail:...) is reported and makes the
# script exit 1. Oracle logs: data/golden-logs/hc-vcf/<case>.log (git-ignored).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/hc
GOLD=tests/golden/hc
INPUTS="$GOLD/inputs"
OUT="$GOLD/vcf"
LOGS=data/golden-logs/hc-vcf
mkdir -p "$INPUTS" "$OUT" "$LOGS"
export GATK_XMX="${GATK_XMX:-16g}"

if ! scripts/oracle/gatk --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

# Fixtures whose inputs belong to the region or assembly goldens.
OTHER_FIXTURES=" $(grep -hv '^#' "$FIX/cases.tsv" "$FIX/assembly_cases.tsv" | cut -f2 | sort -u | tr '\n' ' ') "

WANT=("$@")
selected() { # case -> 0 if it is to be regenerated
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}
case_names() { grep -v '^#' "$FIX/vcf_cases.tsv" | cut -f1; }
if [ "${#WANT[@]}" -eq 0 ]; then
  for c in $(case_names); do
    rm -f "${OUT:?}/${c:?}".vcf "${OUT:?}/${c:?}".exit "${OUT:?}/${c:?}".error
  done
  for fx in $(grep -v '^#' "$FIX/vcf_cases.tsv" | cut -f2 | sort -u); do
    case "$OTHER_FIXTURES" in *" $fx "*) continue ;; esac
    rm -f "${INPUTS:?}/${fx:?}".bam "${INPUTS:?}/${fx:?}".bam.bai "${INPUTS:?}/${fx:?}".cram \
      "${INPUTS:?}/${fx:?}".cram.crai "${INPUTS:?}/${fx:?}".raw.bam "${INPUTS:?}/${fx:?}".raw.bam.bai \
      "${INPUTS:?}/${fx:?}".cram30.cram "${INPUTS:?}/${fx:?}".cram30.cram.crai \
      "${INPUTS:?}/${fx:?}".cram21.cram "${INPUTS:?}/${fx:?}".cram21.cram.crai
  done
else
  for c in "${WANT[@]}"; do
    rm -f "${OUT:?}/${c:?}".vcf "${OUT:?}/${c:?}".exit "${OUT:?}/${c:?}".error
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
    bam-raw)
      if [ ! -f "$INPUTS/$fx.raw.bam" ]; then
        python3 -I scripts/oracle/sam-raw-pnext-bam.py "$FIX/$fx.sam" "$INPUTS/$fx.raw.bam" &&
          samtools index "$INPUTS/$fx.raw.bam" ||
          { echo "raw BAM build failed: $fx" >&2; return 1; }
      fi
      echo "$INPUTS/$fx.raw.bam"
      ;;
    cram | cram30 | cram21)
      local out="$INPUTS/$fx.cram" opts=(--output-fmt-option multi_seq_per_slice=1) version=3.0
      [ "$kind" = cram30 ] && out="$INPUTS/$fx.cram30.cram" opts=()
      [ "$kind" = cram21 ] && out="$INPUTS/$fx.cram21.cram" opts=() version=2.1
      if [ ! -f "$out" ]; then
        samtools view -C -T "$FIX/$ref" --no-PG --output-fmt-option version="$version" \
          "${opts[@]+"${opts[@]}"}" -o "$out.tmp" "$FIX/$fx.sam" &&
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

# 0 if the header's ##GATKCommandLine directly follows the last ##FORMAT line and directly
# precedes the first ##INFO line.
command_line_in_place() {
  awk '/^##GATKCommandLine/ { c = NR } /^##FORMAT/ { f = NR } /^##INFO/ && !i { i = NR }
    END { exit !(c && c == f + 1 && i == c + 1) }' "$1"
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
  scripts/oracle/gatk HaplotypeCaller -R "$FIX/$ref" -I "$in" -O "$tmp/out.vcf" \
    --sample-ploidy "$ploidy" "${extra[@]+"${extra[@]}"}" >"$LOGS/$name.log" 2>&1 </dev/null
  rc=$?
  echo "$rc" >"$OUT/$name.exit"
  if [ "$rc" -eq 0 ]; then
    command_line_in_place "$tmp/out.vcf" ||
      { echo "$name: ##GATKCommandLine is not between the FORMAT and INFO lines" >&2; bad=1; }
    grep -v '^##GATKCommandLine' "$tmp/out.vcf" >"$OUT/$name.vcf"
  else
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
    echo "$name exit=0 records=$(grep -vc '^#' "$OUT/$name.vcf")"
  else
    echo "$name exit=$rc"
  fi
done <"$FIX/vcf_cases.tsv"
if [ "$found" -eq 0 ]; then
  echo "no case of vcf_cases.tsv selected" >&2
  exit 1
fi
exit $bad
