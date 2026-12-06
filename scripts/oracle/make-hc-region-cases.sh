#!/usr/bin/env bash
# Regenerate tests/golden/hc/regions/ and the inputs of its fixtures in tests/golden/hc/inputs/
# from tests/fixtures/hc/cases.tsv with the GATK oracle (HaplotypeCaller 4.6.2.0, normal mode).
# Usage: scripts/oracle/make-hc-region-cases.sh [case ...]   (default: every case)
#
# cases.tsv (tab-separated, `#` lines are comments): case, fixture, ref, input, ploidy, expect,
# args. Inputs are built here with samtools from tests/fixtures/hc/<fixture>.sam (already in
# coordinate order, so not sorted) and committed; region_golden.rs reads exactly these files:
# - bam: inputs/<fixture>.bam (`samtools view -b --no-PG`) + .bai (`samtools index`).
# - cram: inputs/<fixture>.cram, CRAM 3.0 with `multi_seq_per_slice=1` (`samtools view -C -T
#   <ref> --no-PG`), `UR` removed from every @SQ (`samtools reheader`, so no local path is
#   committed), then indexed (.crai).
# - bam-noindex: inputs/<fixture>.noindex.bam, the same BAM bytes, no index.
# Per case, GATK runs from the repository root:
#   scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/<ref> -I <input> -O <tmp>.vcf.gz
#     --sample-ploidy <ploidy> [args] --assembly-region-out regions/<case>.igv --verbosity DEBUG
# and writes regions/<case>.exit (GATK's exit code); on exit 0 regions/<case>.igv and
# regions/<case>.regions.tsv (the DEBUG lines `Processing assembly region at <span> isActive: <b>
# numReads: <n>` as `span \t b \t n`); otherwise regions/<case>.error (GATK's error message).
# A case whose outcome disagrees with its expect column (ok / fail:...) is reported and makes
# the script exit 1. Oracle logs: data/golden-logs/hc-regions/<case>.log (git-ignored).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/hc
GOLD=tests/golden/hc
INPUTS="$GOLD/inputs"
OUT="$GOLD/regions"
LOGS=data/golden-logs/hc-regions
mkdir -p "$INPUTS" "$OUT" "$LOGS"
export GATK_XMX="${GATK_XMX:-16g}"

if ! scripts/oracle/gatk --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

WANT=("$@")
selected() { # case -> 0 if it is to be regenerated
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}
if [ "${#WANT[@]}" -eq 0 ]; then
  find "$OUT" -type f -delete
  # Only this script's inputs (the fixtures of cases.tsv): inputs/ also holds the assembly-only
  # fixtures' inputs, which scripts/oracle/make-hc-assembly-cases.sh builds.
  for fx in $(grep -v '^#' "$FIX/cases.tsv" | cut -f2 | sort -u); do
    rm -f "${INPUTS:?}/${fx:?}".bam "${INPUTS:?}/${fx:?}".bam.bai "${INPUTS:?}/${fx:?}".cram \
      "${INPUTS:?}/${fx:?}".cram.crai "${INPUTS:?}/${fx:?}".noindex.bam
  done
else
  for c in "${WANT[@]}"; do rm -f "${OUT:?}/${c:?}".igv "${OUT:?}/${c:?}".regions.tsv "${OUT:?}/${c:?}".exit "${OUT:?}/${c:?}".error; done
fi

input_for() { # fixture kind ref -> input path (built if needed)
  local fx="$1" kind="$2" ref="$3"
  case "$kind" in
    bam | bam-noindex)
      if [ ! -f "$INPUTS/$fx.bam" ]; then
        samtools view -b --no-PG -o "$INPUTS/$fx.bam" "$FIX/$fx.sam" &&
          samtools index "$INPUTS/$fx.bam" ||
          { echo "BAM build failed: $fx" >&2; return 1; }
      fi
      if [ "$kind" = bam ]; then
        echo "$INPUTS/$fx.bam"
      else
        [ -f "$INPUTS/$fx.noindex.bam" ] || cp "$INPUTS/$fx.bam" "$INPUTS/$fx.noindex.bam" || return 1
        echo "$INPUTS/$fx.noindex.bam"
      fi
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
    --assembly-region-out "$OUT/$name.igv" --verbosity DEBUG >"$LOGS/$name.log" 2>&1 </dev/null
  rc=$?
  rm -rf "${tmp:?}"
  echo "$rc" >"$OUT/$name.exit"
  if [ "$rc" -eq 0 ]; then
    grep -F 'Processing assembly region at ' "$LOGS/$name.log" |
      sed -E 's/.*Processing assembly region at ([^ ]+) isActive: ([a-z]+) numReads: ([0-9]+)$/\1	\2	\3/' \
        >"$OUT/$name.regions.tsv"
  else
    rm -f "${OUT:?}/${name:?}.igv"
    # The message block of GATK's error report, with the repository path made relative.
    sed -n '/^A USER ERROR has occurred/,/^\*\*\*\*\*/p' "$LOGS/$name.log" | grep -v '^\*\*\*\*\*' |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
    [ -s "$OUT/$name.error" ] || grep -m1 -E 'Exception|ERROR' "$LOGS/$name.log" |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
  fi
  case "$expect" in
    ok) [ "$rc" -eq 0 ] || { echo "$name: expected ok, GATK exit $rc" >&2; bad=1; } ;;
    fail:*) [ "$rc" -ne 0 ] || { echo "$name: expected a failure, GATK exit 0" >&2; bad=1; } ;;
    *) echo "$name: unknown expect '$expect'" >&2; bad=1 ;;
  esac
  if [ "$rc" -eq 0 ]; then
    echo "$name exit=0 regions=$(wc -l <"$OUT/$name.regions.tsv" | tr -d ' ') active=$(grep -c $'\ttrue\t' "$OUT/$name.regions.tsv")"
  else
    echo "$name exit=$rc"
  fi
done <"$FIX/cases.tsv"
if [ "$found" -eq 0 ]; then
  echo "no case of cases.tsv selected" >&2
  exit 1
fi
exit $bad
