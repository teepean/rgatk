#!/usr/bin/env bash
# Phase-1 accuracy gate on real data: scripts/gate/markdup-real.sh INPUT.sorted.bam [OUTDIR]
#
# Runs GATK 4.6.2.0 and rgatk MarkDuplicates with the wgsextract argument list, plus rgatk once
# more with --RGATK_READ_ENDS_IN_RAM 1000000 to force read-end spilling. Each run is timed with
# /usr/bin/time -l (raw output in OUTDIR/<run>.time). Then every rgatk output is compared with
# GATK's three ways: bamdiff --strict (parsed fields + ordered typed tags + header),
# bamdiff --bytes (raw record bytes) and metricsdiff. Exit 0 only if all comparisons are clean.
#
# Env: SKIP_GATK=1 reuses an existing OUTDIR/gatk.bam (e.g. when re-checking a new rgatk build).
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
IN="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
OUT="${2:-$ROOT/data/gate/$(basename "$IN" .bam)}"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"

(cd "$ROOT" && cargo build --release -q -p rgatk -p rgatk-compare)
RGATK="$ROOT/target/release/rgatk"
BAMDIFF="$ROOT/target/release/bamdiff"
METRICSDIFF="$ROOT/target/release/metricsdiff"

# wgsextract-cli's argument list, verbatim apart from the file names.
wgs_args() { # name -> sets ARGS
  ARGS=(MarkDuplicates -I "$IN" -O "$OUT/$1.bam" -M "$OUT/$1.metrics.txt" --TMP_DIR "$OUT/$1.tmp"
    --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true
    --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0)
}

run() { # name cmd... 
  local name="$1"; shift
  rm -rf "$OUT/$name.tmp"; mkdir -p "$OUT/$name.tmp"
  echo "== $name: $*" | tee "$OUT/$name.cmd"
  /usr/bin/time -l -o "$OUT/$name.time" "$@" >"$OUT/$name.log" 2>&1 || {
    echo "$name FAILED (see $OUT/$name.log)"; tail -20 "$OUT/$name.log"; exit 1; }
  rmdir "$OUT/$name.tmp" 2>/dev/null || echo "warning: $name left files in TMP_DIR"
  awk -v n="$name" '/ real /{w=$1; u=$3; s=$5} /maximum resident set size/{r=$1}
    END{printf "%-12s wall %8.2f s  user+sys %8.2f s  peak RSS %8.1f MB\n", n, w, u+s, r/1048576}' \
    "$OUT/$name.time" | tee "$OUT/$name.summary"
}

if [[ "${SKIP_GATK:-0}" != 1 || ! -f "$OUT/gatk.bam" ]]; then
  wgs_args gatk
  run gatk "$ROOT/scripts/oracle/gatk" "${ARGS[@]}"
fi
wgs_args rgatk
run rgatk "$RGATK" "${ARGS[@]}"
wgs_args rgatk_spill
run rgatk_spill "$RGATK" "${ARGS[@]}" --RGATK_READ_ENDS_IN_RAM 1000000

status=0
for r in rgatk rgatk_spill; do
  for mode in --strict --bytes; do
    echo "== bamdiff $mode gatk.bam $r.bam"
    "$BAMDIFF" "$mode" "$OUT/gatk.bam" "$OUT/$r.bam" | tail -n 60 || status=1
  done
  echo "== metricsdiff gatk $r"
  "$METRICSDIFF" "$OUT/gatk.metrics.txt" "$OUT/$r.metrics.txt" && echo "metrics identical" || status=1
done
echo "== duplicates flagged (0x400) in gatk.bam: $(samtools view -c -f 0x400 "$OUT/gatk.bam" 2>/dev/null || echo n/a)"
if [[ $status == 0 ]]; then echo "GATE PASS: zero differences"; else echo "GATE FAIL"; fi
exit $status
