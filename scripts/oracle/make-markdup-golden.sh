#!/usr/bin/env bash
# Regenerate tests/golden/markdup from tests/fixtures/markdup/*.sam using the GATK oracle.
# Usage: scripts/oracle/make-markdup-golden.sh [fixture ...]   (default: all fixtures)
# Per fixture: <f>.sorted.bam (samtools sort of the SAM, the actual GATK input) and, per argset
# in argsets.tsv: <f>.<argset>.{bam,metrics.txt,exit}.  On non-zero exit only .exit is kept.
# GATK stderr goes to data/golden-logs/<f>.<argset>.log (git-ignored).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
FIX="$ROOT/tests/fixtures/markdup"
GOLD="$ROOT/tests/golden/markdup"
LOGS="$ROOT/data/golden-logs"
mkdir -p "$GOLD" "$LOGS"

if [ $# -gt 0 ]; then fixtures=("$@"); else
  fixtures=(); for f in "$FIX"/*.sam; do fixtures+=("$(basename "$f" .sam)"); done
fi

for fx in "${fixtures[@]}"; do
  (cd "$GOLD" && samtools sort -o "$fx.sorted.bam" "../../fixtures/markdup/$fx.sam") || { echo "sort failed: $fx" >&2; exit 1; }
  while IFS=$'\t' read -r name args; do
    [ -z "$name" ] && continue
    out="$GOLD/$fx.$name"
    rm -f "$out.bam" "$out.metrics.txt" "$out.exit"
    tmp="$(mktemp -d)"
    # shellcheck disable=SC2086
    "$ROOT/scripts/oracle/gatk" MarkDuplicates -I "$GOLD/$fx.sorted.bam" -O "$out.bam" \
      -M "$out.metrics.txt" --TMP_DIR "$tmp" --VALIDATION_STRINGENCY SILENT \
      --FLOW_MODE true $args >"$LOGS/$fx.$name.log" 2>&1
    rc=$?
    rm -rf "$tmp"
    echo "$rc" >"$out.exit"
    if [ "$rc" -ne 0 ]; then rm -f "$out.bam" "$out.metrics.txt"; fi
    echo "$fx.$name exit=$rc"
  done <"$FIX/argsets.tsv"
done
