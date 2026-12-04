#!/usr/bin/env bash
# Regenerate tests/golden/cli/spellings.exit.tsv: run every command line of
# tests/fixtures/cli/spellings.tsv through the GATK or Picard oracle and record its exit status and
# whether its output equals the basic.wgse golden (bamdiff --strict + metricsdiff).
# Usage: scripts/oracle/make-cli-spellings.sh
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
set -uo pipefail
export TZ=America/St_Johns
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
FIX="$ROOT/tests/fixtures/cli"
GOLD="$ROOT/tests/golden/markdup"
OUT_TSV="$ROOT/tests/golden/cli/spellings.exit.tsv"
RESOLVED_TSV="$ROOT/tests/golden/cli/spellings.resolved.tsv"
LOGS="$ROOT/data/cli-spellings-logs"
mkdir -p "$(dirname "$OUT_TSV")" "$LOGS"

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
  rm -rf "$dir"
done <"$FIX/spellings.tsv"
mv "$OUT_TSV.new" "$OUT_TSV"
mv "$RESOLVED_TSV.new" "$RESOLVED_TSV"
