#!/usr/bin/env bash
# Accuracy gate on real data:
#   scripts/gate/markdup-real.sh INPUT [-R ref.fa] [--out-format bam|cram] [OUTDIR]
#
# INPUT is a coordinate-sorted BAM or CRAM (CRAM and CRAM output need -R). Runs GATK 4.6.2.0
# (GATK_XMX, default 16g, so GATK's read-end sort does not spill) and rgatk MarkDuplicates with the
# wgsextract argument list (plus -R), and rgatk once more with --RGATK_READ_ENDS_IN_RAM 1000000 to
# force read-end spilling. Each run is timed with scripts/lib/time-l, BSD `time -l` output (raw output in
# OUTDIR/<run>.time). Fails unless GATK's "Will retain up to N data points" is at least the input's
# primary mapped count (samtools view -c -F 0x904), i.e. GATK did not spill. Then every rgatk output
# is compared with GATK's: bamdiff --strict [-R] (header, every field, typed tags), metricsdiff, and
# for BAM output bamdiff --bytes (raw record bytes). Exit 0 only if all comparisons are clean.
#
# Env: SKIP_GATK=1 reuses an existing OUTDIR/gatk.<fmt> (e.g. when re-checking a new rgatk build).
#      SKIP_SPILL=1 skips the forced-spill rgatk run. RGATK_EXTRA="..." adds rgatk arguments.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
export GATK_XMX="${GATK_XMX:-16g}"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
usage() { echo "usage: $0 INPUT [-R ref.fa] [--out-format bam|cram] [OUTDIR]" >&2; exit 2; }
[[ $# -ge 1 ]] || usage
IN="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; shift
REF=""; FMT=bam; OUT=""
while [[ $# -gt 0 ]]; do
  case "$1" in
    -R) [[ $# -ge 2 ]] || usage; REF="$(cd "$(dirname "$2")" && pwd)/$(basename "$2")"; shift 2 ;;
    --out-format) [[ $# -ge 2 && ( "$2" == bam || "$2" == cram ) ]] || usage; FMT="$2"; shift 2 ;;
    -*) usage ;;
    *) [[ -z "$OUT" ]] || usage; OUT="$1"; shift ;;
  esac
done
base="$(basename "$IN")"; base="${base%.bam}"; base="${base%.cram}"
[[ -n "$OUT" ]] || OUT="$ROOT/data/gate/$base$([[ $FMT == cram ]] && echo .to-cram || true)"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
REF_ARGS=(); [[ -n "$REF" ]] && REF_ARGS=(-R "$REF")
SAMTOOLS_REF=(); [[ -n "$REF" ]] && SAMTOOLS_REF=(-T "$REF")

(cd "$ROOT" && cargo build --release -q -p rgatk -p rgatk-compare)
RGATK="$ROOT/target/release/rgatk"
BAMDIFF="$ROOT/target/release/bamdiff"
METRICSDIFF="$ROOT/target/release/metricsdiff"

# wgsextract-cli's argument list, verbatim apart from the file names, plus -R when given.
wgs_args() { # name -> sets ARGS
  ARGS=(MarkDuplicates -I "$IN" -O "$OUT/$1.$FMT" -M "$OUT/$1.metrics.txt" --TMP_DIR "$OUT/$1.tmp"
    --VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true
    --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0 ${REF_ARGS[@]+"${REF_ARGS[@]}"})
}

run() { # name cmd...
  local name="$1"; shift
  rm -rf "${OUT:?}/${name:?}.tmp"; mkdir -p "$OUT/$name.tmp"
  echo "== $name: $*" | tee "$OUT/$name.cmd"
  "$ROOT/scripts/lib/time-l" -o "$OUT/$name.time" "$@" >"$OUT/$name.log" 2>&1 || {
    echo "$name FAILED (see $OUT/$name.log)"; tail -20 "$OUT/$name.log"; exit 1; }
  rmdir "$OUT/$name.tmp" 2>/dev/null || echo "warning: $name left files in TMP_DIR"
  awk -v n="$name" '/ real /{w=$1; u=$3; s=$5} /maximum resident set size/{r=$1}
    END{printf "%-12s wall %8.2f s  user+sys %8.2f s  peak RSS %8.1f MB\n", n, w, u+s, r/1048576}' \
    "$OUT/$name.time" | tee "$OUT/$name.summary"
}

[[ -s "$OUT/input.primary_mapped" ]] ||
  samtools view -@4 -c -F 0x904 ${SAMTOOLS_REF[@]+"${SAMTOOLS_REF[@]}"} "$IN" >"$OUT/input.primary_mapped"
[[ -s "$OUT/input.records" ]] ||
  samtools view -@4 -c ${SAMTOOLS_REF[@]+"${SAMTOOLS_REF[@]}"} "$IN" >"$OUT/input.records"
primary="$(cat "$OUT/input.primary_mapped")"
echo "== input: $(cat "$OUT/input.records") records, $primary primary mapped"

if [[ "${SKIP_GATK:-0}" != 1 || ! -f "$OUT/gatk.$FMT" ]]; then
  wgs_args gatk
  run gatk "$ROOT/scripts/oracle/gatk" "${ARGS[@]}"
fi
retain="$(sed -n 's/.*Will retain up to \([0-9]*\) data points.*/\1/p' "$OUT/gatk.log" | head -1)"
echo "== GATK keeps up to ${retain:-?} read ends in memory; input has $primary primary mapped reads"
if [[ -z "$retain" || "$retain" -lt "$primary" ]]; then
  echo "GATE FAIL: GATK's read-end sort can spill (raise GATK_XMX)"; exit 1
fi

wgs_args rgatk
run rgatk "$RGATK" "${ARGS[@]}" ${RGATK_EXTRA:-}
runs=(rgatk)
if [[ "${SKIP_SPILL:-0}" != 1 ]]; then
  wgs_args rgatk_spill
  run rgatk_spill "$RGATK" "${ARGS[@]}" ${RGATK_EXTRA:-} --RGATK_READ_ENDS_IN_RAM 1000000
  runs+=(rgatk_spill)
fi

modes=(--strict); [[ $FMT == bam ]] && modes+=(--bytes)
status=0
for r in "${runs[@]}"; do
  for mode in "${modes[@]}"; do
    extra=(); [[ $mode == --strict ]] && extra=(${REF_ARGS[@]+"${REF_ARGS[@]}"})
    echo "== bamdiff $mode ${extra[*]:-} gatk.$FMT $r.$FMT"
    "$BAMDIFF" "$mode" ${extra[@]+"${extra[@]}"} "$OUT/gatk.$FMT" "$OUT/$r.$FMT" | tail -n 60 || status=1
  done
  echo "== metricsdiff gatk $r"
  "$METRICSDIFF" "$OUT/gatk.metrics.txt" "$OUT/$r.metrics.txt" && echo "metrics identical" || status=1
done
echo "== duplicates flagged (0x400) in gatk.$FMT: $(samtools view -@4 -c -f 0x400 ${SAMTOOLS_REF[@]+"${SAMTOOLS_REF[@]}"} "$OUT/gatk.$FMT" 2>/dev/null || echo n/a)"
if [[ $status == 0 ]]; then echo "GATE PASS: zero differences"; else echo "GATE FAIL"; fi
exit $status
