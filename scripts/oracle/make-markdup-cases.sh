#!/usr/bin/env bash
# Regenerate tests/golden/markdup/{cases,inputs}/ from tests/fixtures/markdup/cases.tsv with the
# GATK / Picard oracle.
# Usage: scripts/oracle/make-markdup-cases.sh [case ...]   (default: every case)
#
# cases.tsv (tab-separated, `#` lines are comments): case, fixture, input, output, invocation,
# expect, args. Per row and fixture (`*` = every tests/fixtures/markdup/*.sam):
# - input `bam`: tests/golden/markdup/inputs/<fixture>.bam when the fixture is
#   tests/fixtures/markdup/nosort/<fixture>.sam (made here with `samtools view -b`, not sorted),
#   else the Phase 1 golden input tests/golden/markdup/<fixture>.sorted.bam.
# - expect `oracle`: runs scripts/oracle/<invocation> MarkDuplicates with the harness's I/O
#   (`-I -O -M --TMP_DIR`, `-R tests/fixtures/markdup/ref.fa` when input or output is not BAM
#   and args lack @noref; legacy `NAME=value` in `picard` rows), then @wgse (unless args start
#   with @raw), then args ({IN} = input path). Writes cases/<fixture>.<case>.exit and, on exit
#   0, cases/<fixture>.<case>.{<output>,metrics.txt} plus any sidecar GATK writes beside them.
# - expect `reject` / `same:<case>`: no oracle run, nothing written.
# Oracle logs: data/golden-logs/cases/<fixture>.<case>.log (git-ignored).
# With no arguments cases/ and inputs/ are emptied first; with arguments the named cases' old
# outputs are removed before regeneration.
set -uo pipefail
# htsjdk rewrites @RG DT in the JVM's default time zone (as make-markdup-golden.sh).
export TZ=America/St_Johns
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
FIX="$ROOT/tests/fixtures/markdup"
GOLD="$ROOT/tests/golden/markdup"
CASES="$GOLD/cases"
INPUTS="$GOLD/inputs"
LOGS="$ROOT/data/golden-logs/cases"
REF="$FIX/ref.fa"
mkdir -p "$CASES" "$INPUTS" "$LOGS"

if ! "$ROOT/scripts/oracle/gatk" --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

WGSE=(VALIDATION_STRINGENCY SILENT FLOW_MODE true FLOW_USE_END_IN_UNPAIRED_READS true
  FLOW_USE_UNPAIRED_CLIPPED_END true FLOW_UNPAIRED_END_UNCERTAINTY 0)

selected() { # case -> 0 if it is to be regenerated
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}

WANT=("$@")
if [ "${#WANT[@]}" -eq 0 ]; then
  find "$CASES" "$INPUTS" -type f -delete
else
  for c in "${WANT[@]}"; do rm -f "$CASES"/*."$c".*; done
fi

input_for() { # fixture input-kind -> input path (built if needed), or empty with a message
  local fx="$1" kind="$2"
  case "$kind" in
    bam)
      if [ -f "$FIX/nosort/$fx.sam" ]; then
        if [ ! -f "$INPUTS/$fx.bam" ]; then
          (cd "$INPUTS" && samtools view -b -o "$fx.bam" "../../../fixtures/markdup/nosort/$fx.sam") ||
            { echo "samtools view failed: $fx" >&2; return 1; }
        fi
        echo "$INPUTS/$fx.bam"
      else
        echo "$GOLD/$fx.sorted.bam"
      fi
      ;;
    *) echo "input kind '$kind' is not supported by this harness yet" >&2; return 1 ;;
  esac
}

bad=0
found=0
while IFS=$'\t' read -r name fixture input output inv expect args; do
  [ -z "$name" ] && continue
  case "$name" in '#'*) continue ;; esac
  selected "$name" || continue
  found=1
  case "$expect" in
    oracle) ;;
    reject | same:*) echo "$name: $expect (no oracle run)"; continue ;;
    *) echo "$name: unknown expect '$expect'" >&2; bad=1; continue ;;
  esac
  if [ "$fixture" = '*' ]; then
    fixtures=()
    for f in "$FIX"/*.sam; do fixtures+=("$(basename "$f" .sam)"); done
  else
    fixtures=("$fixture")
  fi
  # shellcheck disable=SC2206
  toks=($args)
  wgse=1 ref=1 rest=()
  for t in "${toks[@]+"${toks[@]}"}"; do
    case "$t" in
      @raw) wgse=0 ;;
      @noref) ref=0 ;;
      *) rest+=("$t") ;;
    esac
  done
  [ "$input" = bam ] && [ "$output" = bam ] && ref=0
  for fx in "${fixtures[@]}"; do
    in="$(input_for "$fx" "$input")" || { bad=1; continue; }
    stem="$CASES/$fx.$name"
    tmp="$(mktemp -d)"
    # name value pairs in this row's syntax
    if [ "$inv" = picard ]; then
      cmd=("$ROOT/scripts/oracle/picard" MarkDuplicates "I=$in" "O=$stem.$output" "M=$stem.metrics.txt" "TMP_DIR=$tmp")
      [ "$ref" -eq 1 ] && cmd+=("R=$REF")
      if [ "$wgse" -eq 1 ]; then
        for ((i = 0; i < ${#WGSE[@]}; i += 2)); do cmd+=("${WGSE[i]}=${WGSE[i + 1]}"); done
      fi
    else
      cmd=("$ROOT/scripts/oracle/gatk" MarkDuplicates -I "$in" -O "$stem.$output" -M "$stem.metrics.txt" --TMP_DIR "$tmp")
      [ "$ref" -eq 1 ] && cmd+=(-R "$REF")
      if [ "$wgse" -eq 1 ]; then
        for ((i = 0; i < ${#WGSE[@]}; i += 2)); do cmd+=("--${WGSE[i]}" "${WGSE[i + 1]}"); done
      fi
    fi
    for t in "${rest[@]+"${rest[@]}"}"; do cmd+=("${t//\{IN\}/$in}"); done
    "${cmd[@]}" >"$LOGS/$fx.$name.log" 2>&1 </dev/null
    rc=$?
    rm -rf "$tmp"
    if [ "$rc" -ne 0 ]; then rm -f "$stem".*; fi
    echo "$rc" >"$stem.exit"
    echo "$fx.$name exit=$rc"
  done
done <"$FIX/cases.tsv"
if [ "$found" -eq 0 ]; then
  echo "no case of cases.tsv selected" >&2
  exit 1
fi
exit $bad
