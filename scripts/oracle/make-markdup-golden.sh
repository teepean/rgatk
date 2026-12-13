#!/usr/bin/env bash
# Regenerate tests/golden/markdup from tests/fixtures/markdup/*.sam using the GATK oracle.
# Usage: scripts/oracle/make-markdup-golden.sh [fixture ...]   (default: all fixtures)
# Per fixture: <f>.sorted.bam (samtools sort of the SAM, the actual GATK input) and, per argset
# in argsets.tsv: <f>.<argset>.{bam,metrics.txt,exit}.  On non-zero exit only .exit is kept.
# GATK stderr goes to data/golden-logs/<f>.<argset>.log (git-ignored).
# With no arguments every stale file directly in tests/golden/markdup (except README.md) is removed
# first (cases/ and inputs/ belong to make-markdup-cases.sh and are kept);
# with arguments the named fixtures' old outputs are removed before regeneration.
# Exits non-zero if GATK is unusable, any fixture other than the expected failures fails, or an
# expected failure succeeds. Expected failures: paired_error (pairs in flow mode) and cram_noqual (a
# primary mapped read without QUAL).
# Shared fixtures (SHARED below) live outside tests/fixtures/markdup and run only their listed
# argsets: jukebox is tests/fixtures/hc/flow/jukebox.sam (real Ultima reads from GATK's own test
# BAM, scripts/oracle/make-hc-jukebox-fixture.sh), kept out of tests/fixtures/markdup so that the
# `*` rows of cases.tsv and companions.rs do not take it.
set -uo pipefail
# htsjdk rewrites @RG DT in the JVM's default time zone (Java reads TZ); the golden test runs
# rgatk with the same TZ (crates/rgatk/tests/golden.rs GOLDEN_TZ).
export TZ=America/St_Johns
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
FIX="$ROOT/tests/fixtures/markdup"
GOLD="$ROOT/tests/golden/markdup"
LOGS="$ROOT/data/golden-logs"
mkdir -p "$GOLD" "$LOGS"
EXPECTED_FAILURES=" paired_error cram_noqual "
# name -> "SAM path relative to the repository root|argsets (space-separated)"
declare -A SHARED=([jukebox]="tests/fixtures/hc/flow/jukebox.sam|flowdefault wgse")

if ! "$ROOT/scripts/oracle/gatk" --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi

if [ $# -gt 0 ]; then
  fixtures=("$@")
  for fx in "${fixtures[@]}"; do rm -f "${GOLD:?}/${fx:?}".*; done
else
  fixtures=()
  for f in "$FIX"/*.sam; do fixtures+=("$(basename "$f" .sam)"); done
  fixtures+=("${!SHARED[@]}")
  find "$GOLD" -maxdepth 1 -type f ! -name README.md -delete
fi

bad=0
for fx in "${fixtures[@]}"; do
  # relative to tests/golden/markdup (the path is in the sorted BAM's @PG line)
  sam="../../fixtures/markdup/$fx.sam"
  only=""
  if [ -n "${SHARED[$fx]:-}" ]; then
    sam="../../../${SHARED[$fx]%%|*}"
    only=" ${SHARED[$fx]#*|} "
  fi
  (cd "$GOLD" && samtools sort -o "$fx.sorted.bam" "$sam") || { echo "sort failed: $fx" >&2; exit 1; }
  while IFS=$'\t' read -r name args; do
    [ -z "$name" ] && continue
    [ -n "$only" ] && [[ "$only" != *" $name "* ]] && continue
    out="$GOLD/$fx.$name"
    tmp="$(mktemp -d)"
    # shellcheck disable=SC2086
    "$ROOT/scripts/oracle/gatk" MarkDuplicates -I "$GOLD/$fx.sorted.bam" -O "$out.bam" \
      -M "$out.metrics.txt" --TMP_DIR "$tmp" --VALIDATION_STRINGENCY SILENT \
      --FLOW_MODE true $args >"$LOGS/$fx.$name.log" 2>&1 </dev/null
    rc=$?
    rm -rf "$tmp"
    echo "$rc" >"$out.exit"
    if [ "$rc" -ne 0 ]; then rm -f "$out.bam" "$out.metrics.txt"; fi
    echo "$fx.$name exit=$rc"
    if [[ "$EXPECTED_FAILURES" == *" $fx "* ]]; then
      [ "$rc" -eq 0 ] && { echo "UNEXPECTED: $fx.$name succeeded" >&2; bad=1; }
    else
      [ "$rc" -ne 0 ] && { echo "UNEXPECTED: $fx.$name failed (see $LOGS/$fx.$name.log)" >&2; bad=1; }
    fi
  done <"$FIX/argsets.tsv"
done
exit $bad
