#!/usr/bin/env bash
# Single-thread time by BGZF compression level (the Task 12 `--RGATK_THREADS 1` diagnosis):
#   scripts/gate/markdup-level-probe.sh INPUT.bam [OUTDIR]
#
# Runs rgatk MarkDuplicates once per level in LEVELS (default "6 1 0"; 6 is the default level)
# with the wgsextract argument list, `--RGATK_THREADS 1 --COMPRESSION_LEVEL <level>`, each timed
# with scripts/lib/time-l (BSD time -l output) into OUTDIR/l<level>.time (OUTDIR default data/gate/level-probe/<input>),
# and prints wall, user+sys CPU, peak RSS and output size per level. Diagnosis only: a level other
# than the default changes the output bytes. Each run's output BAM is deleted after it is measured
# (level 0 is stored, about 6x the level-6 size); its metrics are kept as OUTDIR/m<level>.txt.
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
LEVELS="${LEVELS:-6 1 0}"
usage() { echo "usage: $0 INPUT.bam [OUTDIR]" >&2; exit 2; }
[[ $# -ge 1 && $# -le 2 ]] || usage
IN="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
base="$(basename "$IN")"; base="${base%.bam}"
OUT="${2:-$ROOT/data/gate/level-probe/$base}"
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
(cd "$ROOT" && cargo build --release -q -p rgatk)
RGATK="$ROOT/target/release/rgatk"

for level in $LEVELS; do
  mkdir -p "$OUT/tmp"
  "$ROOT/scripts/lib/time-l" -o "$OUT/l$level.time" "$RGATK" MarkDuplicates -I "$IN" -O "$OUT/l$level.bam" \
    -M "$OUT/m$level.txt" --TMP_DIR "$OUT/tmp" --VALIDATION_STRINGENCY SILENT --FLOW_MODE true \
    --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true \
    --FLOW_UNPAIRED_END_UNCERTAINTY 0 --RGATK_THREADS 1 --COMPRESSION_LEVEL "$level" \
    >"$OUT/l$level.log" 2>&1 || { echo "level $level FAILED (see $OUT/l$level.log)"; exit 1; }
  size="$(wc -c <"$OUT/l$level.bam" | tr -d " ")"
  rm -f "${OUT:?}/l$level.bam"
  rmdir "$OUT/tmp"
  awk -v l="$level" -v s="$size" '/ real /{w=$1; u=$3; y=$5} /maximum resident set size/{r=$1}
    END{printf "level %s  wall %7.2f s  user+sys %7.2f s  peak RSS %7.1f MB  output %8.1f MB\n",
        l, w, u+y, r/1048576, s/1e6}' "$OUT/l$level.time"
done
