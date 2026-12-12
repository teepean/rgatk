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
# - input `cram` / `cram-lossy` / `cram31`: inputs/<fixture>.cram / .lossy.cram / .v31.cram, made
#   here from <fixture>.sorted.bam with `samtools view -C -T ref.fa --no-PG` (CRAM 3.0; 3.0 with
#   `lossy_names=1`; CRAM 3.1; cram_multiref also `multi_seq_per_slice=1`), then `UR` removed from
#   every @SQ (`samtools reheader`) so only `M5` names the reference, as in the user's file. Built
#   for every row that names them, `reject` and `same:` rows included (rgatk's test reads them).
# - input `cram-gatk`: inputs/<fixture>.gatk.cram, a CRAM written by GATK (htsjdk) from
#   <fixture>.sorted.bam: `gatk PrintReads -R ref.fa --disable-tool-default-read-filters true
#   --add-output-sam-program-record false` (every record, header unchanged). PrintReads needs
#   ref.dict, made with `samtools dict` in a temporary copy of the reference (not committed).
# - expect `oracle`: runs scripts/oracle/<invocation> MarkDuplicates with the harness's I/O
#   (`-I -O -M --TMP_DIR`, `-R tests/fixtures/markdup/ref.fa` when input or output is not BAM
#   and args lack @noref; legacy `NAME=value` in `picard` rows), then @wgse (unless args start
#   with @raw), then args ({IN} = input path). Writes cases/<fixture>.<case>.exit and, on exit
#   0, cases/<fixture>.<case>.{<output>,metrics.txt} plus any sidecar GATK writes beside them.
# - expect `reject` / `same:<case>`: no oracle run, nothing written.
# Oracle logs: data/golden-logs/cases/<fixture>.<case>.log (git-ignored).
# With no arguments cases/ and inputs/ are emptied first; with arguments the named cases' old
# outputs are removed before regeneration.
# FIXTURES="<fixture> ..." (environment) restricts the run to those fixtures: `*` rows run for
# them only, rows naming another fixture are skipped, and only their files are removed first
# (inputs/<fixture>.*, so the CRAM inputs are rebuilt from the current sorted BAM, and
# cases/<fixture>.<case>.* of the selected cases) instead of the whole of cases/ and inputs/.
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
# shellcheck disable=SC2206
ONLY=(${FIXTURES:-})
only_fixture() { # fixture -> 0 if FIXTURES is unset or names it
  [ "${#ONLY[@]}" -eq 0 ] && return 0
  local f
  for f in "${ONLY[@]}"; do [ "$f" = "$1" ] && return 0; done
  return 1
}
if [ "${#ONLY[@]}" -gt 0 ]; then
  for fx in "${ONLY[@]}"; do
    [ -f "$FIX/$fx.sam" ] || { echo "FIXTURES: no fixture $FIX/$fx.sam" >&2; exit 1; }
    rm -f "${INPUTS:?}/${fx:?}".*
    if [ "${#WANT[@]}" -eq 0 ]; then
      rm -f "${CASES:?}/${fx:?}".*
    else
      for c in "${WANT[@]}"; do rm -f "${CASES:?}/${fx:?}.${c:?}".*; done
    fi
  done
elif [ "${#WANT[@]}" -eq 0 ]; then
  find "$CASES" "$INPUTS" -type f -delete
else
  for c in "${WANT[@]}"; do rm -f "${CASES:?}"/*."${c:?}".*; done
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
    cram | cram-lossy | cram31)
      local ext=cram opts=(--output-fmt-option version=3.0)
      case "$kind" in
        cram-lossy) ext=lossy.cram opts+=(--output-fmt-option lossy_names=1) ;;
        cram31) ext=v31.cram opts=(--output-fmt-option version=3.1) ;;
      esac
      [ "$fx" = cram_multiref ] && opts+=(--output-fmt-option multi_seq_per_slice=1)
      local out="$INPUTS/$fx.$ext"
      if [ ! -f "$out" ]; then
        samtools view -C -T "$REF" --no-PG "${opts[@]}" -o "$out.tmp" "$GOLD/$fx.sorted.bam" &&
          samtools view -H --no-PG "$out.tmp" | sed $'s/\tUR:[^\t]*//' >"$out.hdr" &&
          samtools reheader --no-PG "$out.hdr" "$out.tmp" >"$out" ||
          { echo "CRAM conversion failed: $fx $kind" >&2; rm -f "${out:?}" "${out:?}.tmp" "${out:?}.hdr"; return 1; }
        rm -f "${out:?}.tmp" "${out:?}.hdr"
      fi
      echo "$out"
      ;;
    cram-gatk)
      local out="$INPUTS/$fx.gatk.cram"
      if [ ! -f "$out" ]; then
        local rd
        rd="$(mktemp -d)"
        cp "$REF" "$REF.fai" "$rd/" &&
          samtools dict -o "$rd/ref.dict" "$rd/ref.fa" &&
          "$ROOT/scripts/oracle/gatk" PrintReads -R "$rd/ref.fa" -I "$GOLD/$fx.sorted.bam" \
            -O "$out" --disable-tool-default-read-filters true \
            --add-output-sam-program-record false >"$LOGS/$fx.gatk-cram.log" 2>&1 </dev/null ||
          { echo "GATK CRAM conversion failed: $fx" >&2; rm -f "${out:?}"; rm -rf "${rd:?}"; return 1; }
        rm -rf "${rd:?}"
        # GATK writes no index we want to commit.
        rm -f "${out:?}.crai" "${out:?}.bai"
      fi
      echo "$out"
      ;;
    *) echo "unknown input kind '$kind'" >&2; return 1 ;;
  esac
}

bad=0
found=0
while IFS=$'\t' read -r name fixture input output inv expect args; do
  [ -z "$name" ] && continue
  case "$name" in '#'*) continue ;; esac
  selected "$name" || continue
  found=1
  fixtures=()
  if [ "$fixture" = '*' ]; then
    for f in "$FIX"/*.sam; do
      f="$(basename "$f" .sam)"
      only_fixture "$f" && fixtures+=("$f")
    done
  elif only_fixture "$fixture"; then
    fixtures=("$fixture")
  fi
  [ "${#fixtures[@]}" -eq 0 ] && continue
  case "$expect" in
    oracle) ;;
    reject | same:*)
      if [ "$input" != bam ]; then
        for fx in "${fixtures[@]}"; do input_for "$fx" "$input" >/dev/null || bad=1; done
      fi
      echo "$name: $expect (no oracle run)"
      continue
      ;;
    *) echo "$name: unknown expect '$expect'" >&2; bad=1; continue ;;
  esac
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
    rm -rf "${tmp:?}"
    if [ "$rc" -ne 0 ]; then rm -f "${stem:?}".*; fi
    echo "$rc" >"$stem.exit"
    echo "$fx.$name exit=$rc"
  done
done <"$FIX/cases.tsv"
if [ "$found" -eq 0 ]; then
  echo "no case of cases.tsv selected" >&2
  exit 1
fi
exit $bad
