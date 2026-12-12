#!/usr/bin/env bash
# Regenerate the command-line spelling verdicts of the GATK/Picard oracles.
# Usage: scripts/oracle/make-cli-spellings.sh [all|markdup|hc|ggvcf]   (default all)
#        scripts/oracle/make-cli-spellings.sh hc <case> ...  (only those HaplotypeCaller cases;
#        their rows of hc-spellings.exit.tsv are replaced or appended, the others kept)
#        scripts/oracle/make-cli-spellings.sh ggvcf [case ...]  (likewise for GenotypeGVCFs)
#
# markdup: tests/golden/cli/spellings.exit.tsv: run every command line of
# tests/fixtures/cli/spellings.tsv through the GATK or Picard oracle and record its exit status and
# whether its output equals the basic.wgse golden (bamdiff --strict + metricsdiff).
#
# spellings.tsv: `case<TAB>invocation<TAB>arg<TAB>arg...` (one argv token per field, after the tool
# name MarkDuplicates, which is prepended). invocation `gatk` runs scripts/oracle/gatk, `picard`
# runs scripts/oracle/picard. Placeholders, expanded per case in a fresh directory:
#   {IN}        tests/golden/markdup/basic.sorted.bam (absolute)
#   {OUT} {M}   <dir>/out.bam, <dir>/out.metrics.txt
#   {TMP}       <dir>/tmp
#   {ARGS_FILE} <dir>/args1.txt, made from tests/fixtures/cli/argfiles/<case>.txt (or, when that
#               does not exist, <case without a _gatk/_picard suffix>.txt) with these placeholders
#               expanded; {ARGS_FILE2} likewise from <name>.2.txt (nested files)
#   {IN_LIST}   <dir>/in.list, a Barclay collection list file holding {IN}
# Output `case<TAB>exit<TAB>matches_golden` (matches_golden: true/false; false when exit != 0) in
# tests/golden/cli/spellings.exit.tsv, and `case<TAB>resolved` in spellings.resolved.tsv: the
# command line with every option's parsed value that Picard prints at startup
# (`[date] MarkDuplicates --NAME value ...` for Barclay syntax, `NAME=value ... LIST=[a, b]` for
# legacy syntax; picard/.../cmdline/CommandLineProgram.java:252-253), without the date and tool
# name, the case directory written {DIR} and tests/golden/markdup written {GOLD}. Cases whose run
# prints no such line (a parse error, or QUIET=true) have no row.
# Oracle logs go to data/cli-spellings-logs/<case>.log (git-ignored).
#
# hc: tests/golden/cli/hc-spellings.exit.tsv: run every command line of
# tests/fixtures/cli/hc-spellings.tsv as `gatk HaplotypeCaller <args>` (GATK_XMX default 4g) and
# record `case<TAB>exit<TAB>md5`, md5 being that of the VCF it wrote (<dir>/out.vcf, out.g.vcf or,
# gunzipped, <dir>/out.vcf.gz, out.g.vcf.gz) without its `##GATKCommandLine` line (`-` when there
# is none). The VCF of case
# `wgse`, so normalised, is kept as tests/golden/cli/hc-wgse.vcf. Placeholders, expanded per case
# in a fresh directory <dir>:
#   {REF}        tests/fixtures/hc/ref.fa       {BAM} {CRAM} {CRAI}  tests/golden/hc/inputs/synthetic.*
#   {OUT} {OUTGZ} <dir>/out.vcf, <dir>/out.vcf.gz   {TMP} <dir>/tmp   {DIR} <dir>
#   {BED} {INTERVALS} {LIST} {ILIST}  tests/fixtures/cli/hc/wgse.{bed,intervals,list,interval_list}
#   {OUTG} {OUTGGZ} <dir>/out.g.vcf, <dir>/out.g.vcf.gz
#   {GVCF_REF}   tests/fixtures/hc/ref_asm.fa   {GVCF_BAM} {GVCF_CRAM} {GVCF_CRAI}
#                tests/golden/hc/inputs/gvcf_allref.* (a fixture without calls, for -ERC GVCF;
#                built by scripts/oracle/make-hc-gvcf-cases.sh)   {GVCF_BED} tests/fixtures/hc/gvcf_allref.bed
#   {IN_LIST}    <dir>/in.list, a Barclay collection list file holding {BAM}
#   {ARGS_FILE}  <dir>/args1.txt, made from tests/fixtures/cli/argfiles/hc/<case>.txt
#   {FLOW_REF}   tests/fixtures/hc/flow/ref_flow.fa   {FLOW_BAM}  tests/golden/hc/inputs/flow_basic.bam
#                (the synthetic Ultima fixture of the --flow-mode ADVANCED goldens)
# Oracle logs go to data/cli-spellings-logs/hc.<case>.log (git-ignored).
#
# ggvcf: tests/golden/cli/ggvcf-spellings.exit.tsv: run every command line of
# tests/fixtures/cli/ggvcf-spellings.tsv as `gatk GenotypeGVCFs <args>` (GATK_XMX default 8g) and
# record `case<TAB>exit<TAB>md5`, md5 being that of the VCF it wrote (<dir>/out.vcf or, gunzipped,
# <dir>/out.vcf.gz) without its GenotypeGVCFs `##GATKCommandLine` line (the input's HaplotypeCaller
# line is kept; `-` when there is no VCF). Placeholders, expanded per case in a fresh directory <dir>:
#   {REF}        tests/fixtures/hc/ref_asm.fa
#   {GVCF}       tests/golden/ggvcf/inputs/qd_draws.g.vcf.gz (with its .tbi)
#   {GVCF_PLAIN} tests/fixtures/ggvcf/qd_draws.g.vcf (the same gVCF, plain)
#   {OUT} {OUTGZ} <dir>/out.vcf, <dir>/out.vcf.gz   {TMP} <dir>/tmp   {DIR} <dir>
#   {ARGS_FILE}  <dir>/args1.txt, made from tests/fixtures/cli/argfiles/ggvcf/<case>.txt
# Oracle logs go to data/cli-spellings-logs/ggvcf.<case>.log (git-ignored).
set -uo pipefail
MODE="${1:-all}"
case "$MODE" in all|markdup|hc|ggvcf) ;; *) echo "usage: $0 [all|markdup|hc|ggvcf [case ...]]" >&2; exit 2 ;; esac
[ $# -gt 0 ] && shift
HC_WANT=("$@")
if [ "${#HC_WANT[@]}" -gt 0 ] && [ "$MODE" != hc ] && [ "$MODE" != ggvcf ]; then
  echo "usage: $0 [all|markdup|hc|ggvcf [case ...]]" >&2
  exit 2
fi
export TZ=America/St_Johns
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
FIX="$ROOT/tests/fixtures/cli"
GOLD="$ROOT/tests/golden/markdup"
OUT_TSV="$ROOT/tests/golden/cli/spellings.exit.tsv"
RESOLVED_TSV="$ROOT/tests/golden/cli/spellings.resolved.tsv"
LOGS="$ROOT/data/cli-spellings-logs"
mkdir -p "$(dirname "$OUT_TSV")" "$LOGS"

run_markdup() {
# Picard's --version exits 1, so only GATK's is checked; both run the same jar.
if ! "$ROOT/scripts/oracle/gatk" --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi
(cd "$ROOT" && cargo build -q --release -p rgatk-compare) || exit 1
BAMDIFF="$ROOT/target/release/bamdiff"
METRICSDIFF="$ROOT/target/release/metricsdiff"

template() { # case suffix -> path of the argfile template, or empty
  local c="$1" s="$2" base
  base="${c%_gatk}"; base="${base%_picard}"
  for n in "$c" "$base"; do
    [ -f "$FIX/argfiles/$n$s.txt" ] && { echo "$FIX/argfiles/$n$s.txt"; return; }
  done
}

expand() { # text dir -> text with placeholders expanded
  local t="$1" d="$2"
  t="${t//\{IN_LIST\}/$d/in.list}"
  t="${t//\{IN\}/$GOLD/basic.sorted.bam}"
  t="${t//\{OUT\}/$d/out.bam}"
  t="${t//\{M\}/$d/out.metrics.txt}"
  t="${t//\{TMP\}/$d/tmp}"
  t="${t//\{ARGS_FILE2\}/$d/args2.txt}"
  t="${t//\{ARGS_FILE\}/$d/args1.txt}"
  printf '%s' "$t"
}

: >"$OUT_TSV.new"
: >"$RESOLVED_TSV.new"
DIR_PH='{DIR}'
GOLD_PH='{GOLD}'
while IFS=$'\t' read -r -a fields; do
  [ "${#fields[@]}" -eq 0 ] && continue
  case "${fields[0]}" in '#'*) continue ;; esac
  name="${fields[0]}"; inv="${fields[1]}"
  dir="$(mktemp -d)"
  mkdir "$dir/tmp"
  printf '%s\n' "$GOLD/basic.sorted.bam" >"$dir/in.list"
  for pair in ":args1" ".2:args2"; do
    t="$(template "$name" "${pair%%:*}")"
    [ -n "$t" ] && { expand "$(cat "$t")" "$dir"; echo; } >"$dir/${pair#*:}.txt"
  done
  args=()
  for tok in "${fields[@]:2}"; do args+=("$(expand "$tok" "$dir")"); done
  # Relative paths in a command line (none today) resolve against the case directory.
  (cd "$dir" && "$ROOT/scripts/oracle/$inv" MarkDuplicates "${args[@]}") >"$LOGS/$name.log" 2>&1 </dev/null
  rc=$?
  match=false
  if [ "$rc" -eq 0 ] &&
     "$BAMDIFF" --strict "$GOLD/basic.wgse.bam" "$dir/out.bam" >/dev/null 2>&1 &&
     "$METRICSDIFF" "$GOLD/basic.wgse.metrics.txt" "$dir/out.metrics.txt" >/dev/null 2>&1; then
    match=true
  fi
  printf '%s\t%s\t%s\n' "$name" "$rc" "$match" | tee -a "$OUT_TSV.new"
  line="$(grep -m1 -E '^\[[^]]*\] MarkDuplicates ' "$LOGS/$name.log" | sed -E 's/^\[[^]]*\] MarkDuplicates //')"
  if [ -n "$line" ]; then
    line="${line//"$dir"/$DIR_PH}"
    line="${line//"$GOLD"/$GOLD_PH}"
    printf '%s\t%s\n' "$name" "$line" >>"$RESOLVED_TSV.new"
  fi
  rm -rf "${dir:?}"
done <"$FIX/spellings.tsv"
mv "$OUT_TSV.new" "$OUT_TSV"
mv "$RESOLVED_TSV.new" "$RESOLVED_TSV"
}

HC_IN="$ROOT/tests/golden/hc/inputs"
HC_REF="$ROOT/tests/fixtures/hc/ref.fa"
HC_TSV="$ROOT/tests/golden/cli/hc-spellings.exit.tsv"
HC_WGSE="$ROOT/tests/golden/cli/hc-wgse.vcf"

hc_expand() { # text dir -> text with the HaplotypeCaller placeholders expanded
  local t="$1" d="$2"
  t="${t//\{FLOW_REF\}/$ROOT/tests/fixtures/hc/flow/ref_flow.fa}"
  t="${t//\{FLOW_BAM\}/$HC_IN/flow_basic.bam}"
  t="${t//\{REF\}/$HC_REF}"
  t="${t//\{BAM\}/$HC_IN/synthetic.bam}"
  t="${t//\{CRAM\}/$HC_IN/synthetic.cram}"
  t="${t//\{CRAI\}/$HC_IN/synthetic.cram.crai}"
  t="${t//\{OUTGZ\}/$d/out.vcf.gz}"
  t="${t//\{OUTGGZ\}/$d/out.g.vcf.gz}"
  t="${t//\{OUTG\}/$d/out.g.vcf}"
  t="${t//\{OUT\}/$d/out.vcf}"
  t="${t//\{GVCF_REF\}/$ROOT/tests/fixtures/hc/ref_asm.fa}"
  t="${t//\{GVCF_BAM\}/$HC_IN/gvcf_allref.bam}"
  t="${t//\{GVCF_CRAM\}/$HC_IN/gvcf_allref.cram}"
  t="${t//\{GVCF_CRAI\}/$HC_IN/gvcf_allref.cram.crai}"
  t="${t//\{GVCF_BED\}/$ROOT/tests/fixtures/hc/gvcf_allref.bed}"
  t="${t//\{TMP\}/$d/tmp}"
  t="${t//\{BED\}/$FIX/hc/wgse.bed}"
  t="${t//\{INTERVALS\}/$FIX/hc/wgse.intervals}"
  t="${t//\{ILIST\}/$FIX/hc/wgse.interval_list}"
  t="${t//\{LIST\}/$FIX/hc/wgse.list}"
  t="${t//\{IN_LIST\}/$d/in.list}"
  t="${t//\{ARGS_FILE\}/$d/args1.txt}"
  t="${t//\{DIR\}/$d}"
  printf '%s' "$t"
}

hc_vcf_text() { # dir -> the case's VCF without ##GATKCommandLine on stdout; fails without one
  local d="$1" n
  for n in out.vcf.gz out.g.vcf.gz; do
    [ -f "$d/$n" ] && { gzip -dc "$d/$n" | grep -v '^##GATKCommandLine'; return; }
  done
  for n in out.vcf out.g.vcf; do
    [ -f "$d/$n" ] && { grep -v '^##GATKCommandLine' "$d/$n"; return; }
  done
  return 1
}

hc_selected() { # case -> 0 if it is to be run
  [ "${#HC_WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${HC_WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}

md5_of() { # stdin -> hex md5
  if command -v md5 >/dev/null 2>&1; then md5 -q; else md5sum | cut -d' ' -f1; fi
}

run_hc() {
export GATK_XMX="${GATK_XMX:-4g}"
: >"$HC_TSV.new"
while IFS=$'\t' read -r -a fields; do
  [ "${#fields[@]}" -eq 0 ] && continue
  case "${fields[0]}" in '#'*) continue ;; esac
  name="${fields[0]}"
  hc_selected "$name" || continue
  dir="$(mktemp -d)"
  mkdir "$dir/tmp"
  printf '%s\n' "$HC_IN/synthetic.bam" >"$dir/in.list"
  t="$FIX/argfiles/hc/$name.txt"
  [ -f "$t" ] && { hc_expand "$(cat "$t")" "$dir"; echo; } >"$dir/args1.txt"
  args=()
  for tok in "${fields[@]:2}"; do args+=("$(hc_expand "$tok" "$dir")"); done
  (cd "$dir" && "$ROOT/scripts/oracle/gatk" HaplotypeCaller "${args[@]}") >"$LOGS/hc.$name.log" 2>&1 </dev/null
  rc=$?
  md5=-
  if [ "$rc" -eq 0 ] && hc_vcf_text "$dir" >"$dir/normalised.vcf"; then
    md5="$(md5_of <"$dir/normalised.vcf")"
    [ "$name" = wgse ] && cp "$dir/normalised.vcf" "$HC_WGSE"
  fi
  printf '%s\t%s\t%s\n' "$name" "$rc" "$md5" | tee -a "$HC_TSV.new"
  rm -rf "${dir:?}"
done <"$FIX/hc-spellings.tsv"
if [ "${#HC_WANT[@]}" -gt 0 ]; then
  # Keep the rows of the cases not run, in the order of hc-spellings.tsv.
  local merged="$HC_TSV.merged" c row
  : >"$merged"
  while IFS=$'\t' read -r -a fields; do
    [ "${#fields[@]}" -eq 0 ] && continue
    c="${fields[0]}"
    case "$c" in '#'*) continue ;; esac
    row="$(awk -F'\t' -v c="$c" '$1 == c' "$HC_TSV.new")"
    [ -n "$row" ] || row="$(awk -F'\t' -v c="$c" '$1 == c' "$HC_TSV")"
    [ -n "$row" ] && printf '%s\n' "$row" >>"$merged"
  done <"$FIX/hc-spellings.tsv"
  mv "$merged" "$HC_TSV.new"
fi
mv "$HC_TSV.new" "$HC_TSV"
}

GG_TSV="$ROOT/tests/golden/cli/ggvcf-spellings.exit.tsv"

ggvcf_expand() { # text dir -> text with the GenotypeGVCFs placeholders expanded
  local t="$1" d="$2"
  t="${t//\{REF\}/$ROOT/tests/fixtures/hc/ref_asm.fa}"
  t="${t//\{GVCF_PLAIN\}/$ROOT/tests/fixtures/ggvcf/qd_draws.g.vcf}"
  t="${t//\{GVCF\}/$ROOT/tests/golden/ggvcf/inputs/qd_draws.g.vcf.gz}"
  t="${t//\{OUTGZ\}/$d/out.vcf.gz}"
  t="${t//\{OUT\}/$d/out.vcf}"
  t="${t//\{TMP\}/$d/tmp}"
  t="${t//\{ARGS_FILE\}/$d/args1.txt}"
  t="${t//\{DIR\}/$d}"
  printf '%s' "$t"
}

ggvcf_vcf_text() { # dir -> the case's VCF without the GenotypeGVCFs ##GATKCommandLine; fails without one
  local d="$1"
  [ -f "$d/out.vcf.gz" ] && { gzip -dc "$d/out.vcf.gz" | grep -v '^##GATKCommandLine=<ID=GenotypeGVCFs,'; return; }
  [ -f "$d/out.vcf" ] && { grep -v '^##GATKCommandLine=<ID=GenotypeGVCFs,' "$d/out.vcf"; return; }
  return 1
}

run_ggvcf() {
export GATK_XMX="${GATK_XMX:-8g}"
: >"$GG_TSV.new"
while IFS=$'\t' read -r -a fields; do
  [ "${#fields[@]}" -eq 0 ] && continue
  case "${fields[0]}" in '#'*) continue ;; esac
  name="${fields[0]}"
  hc_selected "$name" || continue
  dir="$(mktemp -d)"
  mkdir "$dir/tmp"
  t="$FIX/argfiles/ggvcf/$name.txt"
  [ -f "$t" ] && { ggvcf_expand "$(cat "$t")" "$dir"; echo; } >"$dir/args1.txt"
  args=()
  for tok in "${fields[@]:2}"; do args+=("$(ggvcf_expand "$tok" "$dir")"); done
  (cd "$dir" && "$ROOT/scripts/oracle/gatk" GenotypeGVCFs "${args[@]}") >"$LOGS/ggvcf.$name.log" 2>&1 </dev/null
  rc=$?
  md5=-
  if [ "$rc" -eq 0 ] && ggvcf_vcf_text "$dir" >"$dir/normalised.vcf"; then
    md5="$(md5_of <"$dir/normalised.vcf")"
  fi
  printf '%s\t%s\t%s\n' "$name" "$rc" "$md5" | tee -a "$GG_TSV.new"
  rm -rf "${dir:?}"
done <"$FIX/ggvcf-spellings.tsv"
if [ "${#HC_WANT[@]}" -gt 0 ]; then
  # Keep the rows of the cases not run, in the order of ggvcf-spellings.tsv.
  local merged="$GG_TSV.merged" c row
  : >"$merged"
  while IFS=$'\t' read -r -a fields; do
    [ "${#fields[@]}" -eq 0 ] && continue
    c="${fields[0]}"
    case "$c" in '#'*) continue ;; esac
    row="$(awk -F'\t' -v c="$c" '$1 == c' "$GG_TSV.new")"
    [ -n "$row" ] || row="$(awk -F'\t' -v c="$c" '$1 == c' "$GG_TSV")"
    [ -n "$row" ] && printf '%s\n' "$row" >>"$merged"
  done <"$FIX/ggvcf-spellings.tsv"
  mv "$merged" "$GG_TSV.new"
fi
mv "$GG_TSV.new" "$GG_TSV"
}

if [ "$MODE" = all ] || [ "$MODE" = markdup ]; then run_markdup; fi
if [ "$MODE" = all ] || [ "$MODE" = hc ]; then run_hc; fi
if [ "$MODE" = all ] || [ "$MODE" = ggvcf ]; then run_ggvcf; fi
