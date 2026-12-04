#!/usr/bin/env bash
# Can GATK read rgatk's CRAM output, and does it read the same records as from GATK's own?
# Usage: scripts/oracle/cram-readback.sh
#
# For every row of tests/fixtures/markdup/cases.tsv with CRAM output and `oracle` expectation
# (cram_out, cram_both, cram_out_tag_all) and every fixture whose golden exit is 0, rgatk is run
# as crates/rgatk/tests/cases.rs runs it (same arguments, under the row's invocation name). Then
# rgatk's CRAM must pass `samtools quickcheck`, hold as many records as the golden CRAM
# (`samtools view -c`), and `gatk PrintReads -R` of it must equal `gatk PrintReads -R` of the
# golden CRAM (`bamdiff --strict --records-only`).
#
# Runs where rgatk refuses the input by design (docs/superpowers/results/2026-12-markdup-cram.md,
# "Known differences (CRAM)": a mapped read with SEQ `*`) are checked without that read: it is
# removed from the input (a CRAM input is rebuilt from the sorted BAM as
# make-markdup-cases.sh builds it) and from the golden's readback (`samtools view -e`).
#
# PrintReads needs a sequence dictionary beside the reference; it is made with `samtools dict`
# in a temporary copy of tests/fixtures/markdup/ref.fa, never committed.
set -uo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
export TZ=America/St_Johns
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
FIX="$ROOT/tests/fixtures/markdup"
GOLD="$ROOT/tests/golden/markdup"
CASES="$GOLD/cases"
LOGS="$ROOT/data/golden-logs/readback"
mkdir -p "$LOGS"

# fixture.case -> read rgatk refuses to write to CRAM (cases.rs KNOWN_FAILURES).
known_failure() {
  case "$1" in
    cram_edges.cram_out | cram_edges.cram_both) echo sec_noseq ;;
    *) echo "" ;;
  esac
}

(cd "$ROOT" && cargo build --release -q -p rgatk -p rgatk-compare) || exit 1
BAMDIFF="$ROOT/target/release/bamdiff"
WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/ref" "$WORK/bin"
cp "$FIX/ref.fa" "$FIX/ref.fa.fai" "$WORK/ref/"
REF="$WORK/ref/ref.fa"
samtools dict -o "$WORK/ref/ref.dict" "$REF" || exit 1
ln -s "$ROOT/target/release/rgatk" "$WORK/bin/gatk"
ln -s "$ROOT/target/release/rgatk" "$WORK/bin/picard"

WGSE=(VALIDATION_STRINGENCY SILENT FLOW_MODE true FLOW_USE_END_IN_UNPAIRED_READS true
  FLOW_USE_UNPAIRED_CLIPPED_END true FLOW_UNPAIRED_END_UNCERTAINTY 0)

input_for() { # fixture input-kind -> input path (as cases.rs input_path)
  case "$2" in
    bam) if [ -f "$GOLD/inputs/$1.bam" ]; then echo "$GOLD/inputs/$1.bam"; else echo "$GOLD/$1.sorted.bam"; fi ;;
    cram) echo "$GOLD/inputs/$1.cram" ;;
    *) echo "unsupported input kind $2" >&2; return 1 ;;
  esac
}

print_reads() { # in.cram out.bam log
  "$ROOT/scripts/oracle/gatk" PrintReads -R "$REF" -I "$1" -O "$2" \
    --disable-tool-default-read-filters true >"$3" 2>&1 </dev/null
}

n=0
bad=0
while IFS=$'\t' read -r name fixture input output inv expect args; do
  [ -z "$name" ] && continue
  case "$name" in '#'*) continue ;; esac
  [ "$output" = cram ] && [ "$expect" = oracle ] || continue
  if [ "$fixture" = '*' ]; then
    fixtures=()
    for f in "$FIX"/*.sam; do fixtures+=("$(basename "$f" .sam)"); done
  else
    fixtures=("$fixture")
  fi
  # shellcheck disable=SC2206
  toks=($args)
  wgse=1 rest=()
  for t in "${toks[@]+"${toks[@]}"}"; do
    case "$t" in
      @raw) wgse=0 ;;
      *) rest+=("$t") ;;
    esac
  done
  for fx in "${fixtures[@]}"; do
    id="$fx.$name"
    [ "$(cat "$CASES/$id.exit")" = 0 ] || continue
    in="$(input_for "$fx" "$input")" || { bad=1; continue; }
    golden="$CASES/$id.cram"
    drop="$(known_failure "$id")"
    d="$WORK/$id"
    mkdir -p "$d/tmp"
    filter=()
    if [ -n "$drop" ]; then
      filter=(-e "qname != \"$drop\"")
      if [ "$input" = cram ]; then
        # As make-markdup-cases.sh makes the CRAM inputs (from the sorted BAM, UR removed), so
        # the other records are encoded as in the golden's input.
        samtools view -C -T "$REF" --no-PG --output-fmt-option version=3.0 "${filter[@]}" \
          -o "$d/in.tmp.cram" "$GOLD/$fx.sorted.bam" &&
          samtools view -H --no-PG "$d/in.tmp.cram" | sed $'s/\tUR:[^\t]*//' >"$d/in.hdr" &&
          samtools reheader --no-PG "$d/in.hdr" "$d/in.tmp.cram" >"$d/in.cram" || { bad=1; continue; }
        in="$d/in.cram"
      else
        samtools view -b --no-PG "${filter[@]}" -o "$d/in.bam" "$in" || { bad=1; continue; }
        in="$d/in.bam"
      fi
    fi
    out="$d/rgatk.cram"
    if [ "$inv" = picard ]; then
      cmd=("$WORK/bin/picard" MarkDuplicates "I=$in" "O=$out" "M=$d/m.txt" "TMP_DIR=$d/tmp" "R=$FIX/ref.fa")
      if [ "$wgse" -eq 1 ]; then
        for ((i = 0; i < ${#WGSE[@]}; i += 2)); do cmd+=("${WGSE[i]}=${WGSE[i + 1]}"); done
      fi
    else
      cmd=("$WORK/bin/gatk" MarkDuplicates -I "$in" -O "$out" -M "$d/m.txt" --TMP_DIR "$d/tmp" -R "$FIX/ref.fa")
      if [ "$wgse" -eq 1 ]; then
        for ((i = 0; i < ${#WGSE[@]}; i += 2)); do cmd+=("--${WGSE[i]}" "${WGSE[i + 1]}"); done
      fi
    fi
    for t in "${rest[@]+"${rest[@]}"}"; do cmd+=("${t//\{IN\}/$in}"); done
    if ! "${cmd[@]}" >"$LOGS/$id.rgatk.log" 2>&1 </dev/null; then
      echo "$id: rgatk failed (see $LOGS/$id.rgatk.log)"
      bad=1
      continue
    fi
    n=$((n + 1))
    problems=()
    samtools quickcheck "$out" || problems+=("samtools quickcheck failed")
    want_count="$(samtools view -c -T "$REF" "${filter[@]}" "$golden")"
    got_count="$(samtools view -c -T "$REF" "$out")"
    [ "$want_count" = "$got_count" ] || problems+=("samtools view -c: golden $want_count, rgatk $got_count")
    if print_reads "$golden" "$d/golden.bam" "$LOGS/$id.golden.log" &&
      print_reads "$out" "$d/rgatk.bam" "$LOGS/$id.rgatk-readback.log"; then
      expected="$d/golden.bam"
      if [ -n "$drop" ]; then
        samtools view -b --no-PG "${filter[@]}" -o "$d/golden.f.bam" "$d/golden.bam"
        expected="$d/golden.f.bam"
      fi
      if ! "$BAMDIFF" --strict --records-only "$expected" "$d/rgatk.bam" >"$d/diff.txt" 2>&1; then
        problems+=("PrintReads output differs: $(head -c 400 "$d/diff.txt")")
      fi
    else
      problems+=("gatk PrintReads failed (logs in $LOGS)")
    fi
    if [ "${#problems[@]}" -gt 0 ]; then
      bad=1
      printf '%s: %s\n' "$id" "${problems[*]}"
    else
      echo "$id: ok${drop:+ (without $drop)}"
    fi
  done
done <"$FIX/cases.tsv"

if [ "$bad" -ne 0 ]; then
  echo "CRAM readback FAILED"
  exit 1
fi
echo "all $n CRAMs read back identically"
