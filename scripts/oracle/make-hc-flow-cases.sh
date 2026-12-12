#!/usr/bin/env bash
# Regenerate the flow-mode goldens of tests/golden/hc/flow/ from tests/fixtures/hc/flow_cases.tsv
# with the GATK oracle (HaplotypeCaller 4.6.2.0, --flow-mode ADVANCED, given in each row's args).
# Usage: scripts/oracle/make-hc-flow-cases.sh [case ...]   (default: every case)
#
# flow_cases.tsv has the columns of vcf_cases.tsv (case, fixture, ref, input, ploidy, expect,
# args); the fixtures are tests/fixtures/hc/flow/<fixture>.sam, written by
# scripts/oracle/make-hc-flow-fixtures.py. Inputs live in tests/golden/hc/inputs/ and are built as
# scripts/oracle/make-hc-vcf-cases.sh builds them (BAM: `samtools view -b --no-PG` + `samtools
# index`; CRAM: CRAM 3.0, `multi_seq_per_slice=1`, `UR` removed from every @SQ, + .crai). A SAM
# holding a quality above 93 (a QUAL byte above `~`, which SAM text cannot carry: fg_delqual's Q200)
# is built by scripts/oracle/sam-raw-qual-bam.py instead of `samtools view -b`. The flow
# fixtures belong to these goldens only, so a full run rebuilds their inputs; a run of named cases
# rebuilds a BAM that is missing or no longer decodes (`samtools view -h --no-PG`) to its SAM, and
# always rebuilds a CRAM. Per case, GATK runs from the repository root:
#   scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/<ref> -I <input> -O <tmp>/out.vcf
#     --sample-ploidy <ploidy> <args> --assembly-region-out <tmp>/out.igv
#     --debug-assembly-region-state <tmp>/out.state
# and writes flow/<case>.exit (GATK's exit code); on exit 0 flow/<case>.vcf (GATK's plain-text VCF
# without its `##GATKCommandLine` line, which holds the date and local paths), flow/<case>.igv and
# flow/<case>.state (GATK's files, verbatim); otherwise flow/<case>.error (GATK's error message,
# extracted as make-hc-vcf-cases.sh does, with the repository path made relative). The position
# of `##GATKCommandLine` is checked as make-hc-vcf-cases.sh checks it.
# A row whose args hold `-ERC GVCF` runs with -O <tmp>/out.g.vcf and --assembly-region-out only
# (no --debug-assembly-region-state), and on exit 0 writes flow/<case>.g.vcf (without
# `##GATKCommandLine`, checked to sit directly after the last ##FORMAT line and before the first
# ##GVCFBlock line, as make-hc-gvcf-cases.sh checks it) and flow/<case>.igv.
#
# expect: ok (exit 0); ok+note (exit 0: a ploidy-1 GVCF row where GATK runs and rgatk adds its
# ploidy-1 note); fail:<text> or gatk-crash:<text> (a non-zero exit with <text> in .error).
# A case whose outcome disagrees with its expect column is reported and makes the script exit 1.
# Oracle logs: data/golden-logs/hc-flow/<case>.log (git-ignored).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/hc
SAMS="$FIX/flow"
GOLD=tests/golden/hc
INPUTS="$GOLD/inputs"
OUT="$GOLD/flow"
LOGS=data/golden-logs/hc-flow
mkdir -p "$INPUTS" "$OUT" "$LOGS"
export GATK_XMX="${GATK_XMX:-8g}"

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
clear_case() { # case -> its goldens removed (explicit extensions: `flow_basic.*` would also
  # match the goldens of flow_basic.cram, flow_basic.L, ...)
  rm -f "${OUT:?}/${1:?}".exit "${OUT:?}/${1:?}".vcf "${OUT:?}/${1:?}".error \
    "${OUT:?}/${1:?}".igv "${OUT:?}/${1:?}".state "${OUT:?}/${1:?}".g.vcf
}
case_names() { grep -v '^#' "$FIX/flow_cases.tsv" | cut -f1; }
if [ "${#WANT[@]}" -eq 0 ]; then
  for c in $(case_names); do clear_case "$c"; done
  for fx in $(grep -v '^#' "$FIX/flow_cases.tsv" | cut -f2 | sort -u); do
    rm -f "${INPUTS:?}/${fx:?}".bam "${INPUTS:?}/${fx:?}".bam.bai "${INPUTS:?}/${fx:?}".cram \
      "${INPUTS:?}/${fx:?}".cram.crai
  done
else
  for c in "${WANT[@]}"; do clear_case "$c"; done
fi

input_for() { # fixture kind ref -> input path (a BAM built if missing or stale, a CRAM always)
  local fx="$1" kind="$2" ref="$3"
  case "$kind" in
    bam)
      # rebuilt unless it decodes to its SAM exactly (a rerun of the fixture generator makes an
      # existing BAM stale; mtimes are not trusted)
      if [ ! -f "$INPUTS/$fx.bam" ] || [ ! -f "$INPUTS/$fx.bam.bai" ] ||
        ! cmp -s <(samtools view -h --no-PG "$INPUTS/$fx.bam" 2>/dev/null) "$SAMS/$fx.sam"; then
        echo "building $INPUTS/$fx.bam" >&2
        if LC_ALL=C grep -q $'[\x7f-\xff]' "$SAMS/$fx.sam"; then
          python3 -I scripts/oracle/sam-raw-qual-bam.py "$SAMS/$fx.sam" "$INPUTS/$fx.bam"
        else
          samtools view -b --no-PG -o "$INPUTS/$fx.bam" "$SAMS/$fx.sam"
        fi &&
          samtools index "$INPUTS/$fx.bam" ||
          { echo "BAM build failed: $fx" >&2; return 1; }
      fi
      echo "$INPUTS/$fx.bam"
      ;;
    cram)
      # always rebuilt (cheap at these sizes; the build is deterministic)
      local out="$INPUTS/$fx.cram"
      echo "building $out" >&2
      samtools view -C -T "$FIX/$ref" --no-PG --output-fmt-option version=3.0 \
        --output-fmt-option multi_seq_per_slice=1 -o "$out.tmp" "$SAMS/$fx.sam" &&
        samtools view -H --no-PG "$out.tmp" | sed $'s/\tUR:[^\t]*//' >"$out.hdr" &&
        samtools reheader --no-PG "$out.hdr" "$out.tmp" >"$out" &&
        samtools index "$out" ||
        { echo "CRAM build failed: $fx" >&2; rm -f "${out:?}" "${out:?}.tmp" "${out:?}.hdr"; return 1; }
      rm -f "${out:?}.tmp" "${out:?}.hdr"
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
# The same for a gVCF: directly after the last ##FORMAT line, directly before the first ##GVCFBlock.
gvcf_command_line_in_place() {
  awk '/^##GATKCommandLine/ { c = NR } /^##FORMAT/ { f = NR } /^##GVCFBlock/ && !b { b = NR }
    END { exit !(c && c == f + 1 && b == c + 1) }' "$1"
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
  gvcf=0
  case " $args " in *" -ERC GVCF "*) gvcf=1 ;; esac
  tmp="$(mktemp -d)"
  if [ "$gvcf" = 1 ]; then
    scripts/oracle/gatk HaplotypeCaller -R "$FIX/$ref" -I "$in" -O "$tmp/out.g.vcf" \
      --sample-ploidy "$ploidy" "${extra[@]+"${extra[@]}"}" --assembly-region-out "$tmp/out.igv" \
      >"$LOGS/$name.log" 2>&1 </dev/null
  else
    scripts/oracle/gatk HaplotypeCaller -R "$FIX/$ref" -I "$in" -O "$tmp/out.vcf" \
      --sample-ploidy "$ploidy" "${extra[@]+"${extra[@]}"}" --assembly-region-out "$tmp/out.igv" \
      --debug-assembly-region-state "$tmp/out.state" >"$LOGS/$name.log" 2>&1 </dev/null
  fi
  rc=$?
  echo "$rc" >"$OUT/$name.exit"
  if [ "$rc" -eq 0 ] && [ "$gvcf" = 1 ]; then
    gvcf_command_line_in_place "$tmp/out.g.vcf" ||
      { echo "$name: ##GATKCommandLine is not between the FORMAT and GVCFBlock lines" >&2; bad=1; }
    grep -v '^##GATKCommandLine' "$tmp/out.g.vcf" >"$OUT/$name.g.vcf"
    cat "$tmp/out.igv" >"$OUT/$name.igv"
  elif [ "$rc" -eq 0 ]; then
    command_line_in_place "$tmp/out.vcf" ||
      { echo "$name: ##GATKCommandLine is not between the FORMAT and INFO lines" >&2; bad=1; }
    grep -v '^##GATKCommandLine' "$tmp/out.vcf" >"$OUT/$name.vcf"
    cat "$tmp/out.igv" >"$OUT/$name.igv"
    cat "$tmp/out.state" >"$OUT/$name.state"
  else
    # The message block of GATK's error report, with the repository path made relative.
    sed -n '/^A USER ERROR has occurred/,/^\*\*\*\*\*/p' "$LOGS/$name.log" | grep -v '^\*\*\*\*\*' |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
    [ -s "$OUT/$name.error" ] || grep -m1 -E 'Exception|ERROR' "$LOGS/$name.log" |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
  fi
  rm -rf "${tmp:?}"
  case "$expect" in
    ok | ok+note) [ "$rc" -eq 0 ] || { echo "$name: expected $expect, GATK exit $rc" >&2; bad=1; } ;;
    fail:* | gatk-crash:*)
      text="${expect#*:}"
      if [ "$rc" -eq 0 ]; then
        echo "$name: expected a failure, GATK exit 0" >&2
        bad=1
      elif ! grep -q -F -- "$text" "$OUT/$name.error"; then
        echo "$name: GATK's error does not contain '$text': $(head -c 300 "$OUT/$name.error")" >&2
        bad=1
      fi
      ;;
    *) echo "$name: unknown expect '$expect'" >&2; bad=1 ;;
  esac
  if [ "$rc" -eq 0 ] && [ "$gvcf" = 1 ]; then
    echo "$name exit=0 records=$(grep -vc '^#' "$OUT/$name.g.vcf") blocks=$(grep -v '^#' "$OUT/$name.g.vcf" | grep -c 'END=')"
  elif [ "$rc" -eq 0 ]; then
    echo "$name exit=0 records=$(grep -vc '^#' "$OUT/$name.vcf")"
  else
    echo "$name exit=$rc"
  fi
done <"$FIX/flow_cases.tsv"
if [ "$found" -eq 0 ]; then
  echo "no case of flow_cases.tsv selected" >&2
  exit 1
fi
exit $bad
