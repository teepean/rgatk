#!/usr/bin/env bash
# Regenerate the GVCF-mode goldens of tests/golden/hc/gvcf/ with the GATK oracle
# (HaplotypeCaller 4.6.2.0, `-ERC GVCF`).
# Usage: scripts/oracle/make-hc-gvcf-cases.sh --headers
#        scripts/oracle/make-hc-gvcf-cases.sh [case ...]   (default: every case of gvcf_cases.tsv)
#
# --headers: the header goldens tests/golden/hc/gvcf/header.p<P>.<B>.txt for ploidy P in {1, 2}
#   and bands B in {default (no -GQB), wgse (-GQB 10 -GQB 20 -GQB 30 -GQB 60, wgsextract-cli's
#   bands)}. Per golden, GATK runs from the repository root on the snv_indel fixture:
#     scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/ref_asm.fa
#       -I tests/golden/hc/inputs/snv_indel.bam -O <tmp>/out.g.vcf -ERC GVCF --sample-ploidy P
#       [-GQB ...]
#   and the golden is GATK's header (every `#` line) without its `##GATKCommandLine` line (it
#   holds the date and local paths).
#
# Cases: every row of tests/fixtures/hc/gvcf_cases.tsv (columns as vcf_cases.tsv: case, fixture,
#   ref, input, ploidy, expect, args; the fixture's SAM is tests/fixtures/hc/<fixture>.sam or
#   tests/fixtures/hc/refmodel/<fixture>.sam). Per case, GATK runs from the repository root:
#     scripts/oracle/gatk HaplotypeCaller -R tests/fixtures/hc/<ref> -I <input>
#       -O <tmp>/out.g.vcf --sample-ploidy <ploidy> <args>
#   and writes gvcf/<case>.exit (GATK's exit code); on exit 0 gvcf/<case>.g.vcf, GATK's
#   plain-text GVCF without its `##GATKCommandLine` line; otherwise gvcf/<case>.error (GATK's
#   error message). A case whose outcome disagrees with its expect column is reported.
#   Inputs (tests/golden/hc/inputs/<fixture>.bam + .bai, or .cram + .crai: CRAM 3.0,
#   multi_seq_per_slice=1, UR removed) are built as scripts/oracle/make-hc-vcf-cases.sh builds
#   them, only when missing.
#
# The position of `##GATKCommandLine` is checked on every run: directly after the last ##FORMAT
# line and directly before the first ##GVCFBlock line (where rgatk_hc::vcf_out puts a command
# line); a run where it is elsewhere fails.
#
# Oracle logs: data/hc/gvcf/golden-logs/<golden>.log (data/ is git-ignored). Runs one GATK JVM at
# a time. Exits 1 when a run fails or disagrees with its expect column.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/hc
GOLD=tests/golden/hc
INPUTS="$GOLD/inputs"
OUT="$GOLD/gvcf"
LOGS=data/hc/gvcf/golden-logs
mkdir -p "$INPUTS" "$OUT" "$LOGS" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"

MODE=cases
if [ "${1:-}" = --headers ]; then
  [ $# -eq 1 ] || { echo "usage: $0 --headers | [case ...]" >&2; exit 2; }
  MODE=headers
fi

if ! scripts/oracle/gatk --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

sam_for() { # fixture -> its SAM
  if [ -f "$FIX/$1.sam" ]; then echo "$FIX/$1.sam"; else echo "$FIX/refmodel/$1.sam"; fi
}

bam_for() { # fixture -> input BAM (built if missing)
  local fx="$1"
  if [ ! -f "$INPUTS/$fx.bam" ]; then
    samtools view -b --no-PG -o "$INPUTS/$fx.bam" "$(sam_for "$fx")" &&
      samtools index "$INPUTS/$fx.bam" ||
      { echo "BAM build failed: $fx" >&2; return 1; }
  fi
  echo "$INPUTS/$fx.bam"
}

cram_for() { # fixture ref -> input CRAM (built if missing)
  local fx="$1" ref="$2" out="$INPUTS/$1.cram"
  if [ ! -f "$out" ]; then
    samtools view -C -T "$FIX/$ref" --no-PG --output-fmt-option version=3.0 \
      --output-fmt-option multi_seq_per_slice=1 -o "$out.tmp" "$(sam_for "$fx")" &&
      samtools view -H --no-PG "$out.tmp" | sed $'s/\tUR:[^\t]*//' >"$out.hdr" &&
      samtools reheader --no-PG "$out.hdr" "$out.tmp" >"$out" &&
      samtools index "$out" ||
      { echo "CRAM build failed: $fx" >&2; rm -f "${out:?}" "${out:?}.tmp" "${out:?}.hdr"; return 1; }
    rm -f "${out:?}.tmp" "${out:?}.hdr"
  fi
  echo "$out"
}

# 0 if the header's ##GATKCommandLine directly follows the last ##FORMAT line and directly
# precedes the first ##GVCFBlock line.
command_line_in_place() {
  awk '/^##GATKCommandLine/ { c = NR } /^##FORMAT/ { f = NR } /^##GVCFBlock/ && !b { b = NR }
    END { exit !(c && c == f + 1 && b == c + 1) }' "$1"
}

run_headers() {
  local in ploidy bands name tmp rc
  in="$(bam_for snv_indel)" || return 1
  for ploidy in 1 2; do
    for bands in default wgse; do
      name="header.p$ploidy.$bands"
      gqb=()
      [ "$bands" = wgse ] && gqb=(-GQB 10 -GQB 20 -GQB 30 -GQB 60)
      tmp="$(mktemp -d)" || return 1
      scripts/oracle/gatk HaplotypeCaller -R "$FIX/ref_asm.fa" -I "$in" -O "$tmp/out.g.vcf" \
        -ERC GVCF --sample-ploidy "$ploidy" "${gqb[@]+"${gqb[@]}"}" \
        >"$LOGS/$name.log" 2>&1 </dev/null
      rc=$?
      if [ "$rc" -ne 0 ]; then
        echo "$name: GATK exit $rc, see $LOGS/$name.log" >&2
        bad=1
      else
        command_line_in_place "$tmp/out.g.vcf" ||
          { echo "$name: ##GATKCommandLine is not between the FORMAT and GVCFBlock lines" >&2; bad=1; }
        grep '^#' "$tmp/out.g.vcf" | grep -v '^##GATKCommandLine' >"$OUT/$name.txt"
        echo "$name exit=0 header lines=$(wc -l <"$OUT/$name.txt" | tr -d ' ')"
      fi
      rm -rf "${tmp:?}"
    done
  done
}

WANT=("$@")
selected() { # case -> 0 if it is to be regenerated
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}

run_cases() {
  local found=0 name fixture ref input ploidy expect args in tmp rc
  while IFS=$'\t' read -r name fixture ref input ploidy expect args; do
    [ -z "$name" ] && continue
    case "$name" in '#'*) continue ;; esac
    selected "$name" || continue
    found=1
    rm -f "${OUT:?}/${name:?}".g.vcf "${OUT:?}/${name:?}".exit "${OUT:?}/${name:?}".error
    case "$input" in
      bam) in="$(bam_for "$fixture")" || { bad=1; continue; } ;;
      cram) in="$(cram_for "$fixture" "$ref")" || { bad=1; continue; } ;;
      *) echo "$name: unknown input kind '$input'" >&2; bad=1; continue ;;
    esac
    extra=()
    # shellcheck disable=SC2206
    [ "$args" = - ] || extra=($args)
    tmp="$(mktemp -d)" || return 1
    scripts/oracle/gatk HaplotypeCaller -R "$FIX/$ref" -I "$in" -O "$tmp/out.g.vcf" \
      --sample-ploidy "$ploidy" "${extra[@]+"${extra[@]}"}" >"$LOGS/$name.log" 2>&1 </dev/null
    rc=$?
    echo "$rc" >"$OUT/$name.exit"
    if [ "$rc" -eq 0 ]; then
      command_line_in_place "$tmp/out.g.vcf" ||
        { echo "$name: ##GATKCommandLine is not between the FORMAT and GVCFBlock lines" >&2; bad=1; }
      grep -v '^##GATKCommandLine' "$tmp/out.g.vcf" >"$OUT/$name.g.vcf"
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
      fail:*)
        [ "$rc" -ne 0 ] || { echo "$name: expected a failure, GATK exit 0" >&2; bad=1; }
        grep -qF "${expect#fail:}" "$OUT/$name.error" ||
          { echo "$name: GATK's message does not contain the expected text" >&2; bad=1; }
        ;;
      *) echo "$name: unknown expect '$expect'" >&2; bad=1 ;;
    esac
    if [ "$rc" -eq 0 ]; then
      echo "$name exit=0 records=$(grep -vc '^#' "$OUT/$name.g.vcf")"
    else
      echo "$name exit=$rc"
    fi
  done <"$FIX/gvcf_cases.tsv"
  if [ "$found" -eq 0 ]; then
    echo "no case of gvcf_cases.tsv selected" >&2
    bad=1
  fi
}

bad=0
if [ "$MODE" = headers ]; then run_headers || bad=1; else run_cases; fi
exit $bad
