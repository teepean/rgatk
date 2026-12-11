#!/usr/bin/env bash
# HaplotypeCaller region gate on real data: GATK 4.6.2.0 against rgatk-hc-regions.
#   scripts/gate/hc-regions.sh INPUT REF [PLOIDY] [-L interval]... [OUTDIR]
#
# PLOIDY (default 2) is --sample-ploidy; each `-L x` is passed to both tools; OUTDIR defaults to
# data/hc/regions/gate-<input basename> (git-ignored: real data stays in data/). GATK_EXTRA
# (word-split) is appended to GATK's arguments and RGATK_EXTRA to rgatk-hc-regions', e.g.
# GATK_EXTRA='--flow-mode ADVANCED -AX QualByDepth' for a flow-mode region gate.
#
# GATK: scripts/oracle/gatk HaplotypeCaller -R REF -I INPUT -O OUTDIR/gatk.vcf.gz
#   --sample-ploidy PLOIDY [-L ..] --assembly-region-out OUTDIR/gatk.igv --verbosity DEBUG
#   [GATK_EXTRA]
# under scripts/lib/time-l (BSD time -l output) with GATK_XMX (default 16g). Its log is
# OUTDIR/gatk.log with only the lines that are not DEBUG log lines, and the DEBUG lines
# `Processing assembly region at` (the per-locus DEBUG lines are tens of GB on a chromosome, and
# flow mode's FlowBasedRead logs every read at DEBUG), ending with `exit=<code>`. GATK's outputs
# are reused instead of rerun when OUTDIR/gatk.igv exists, gatk.log ends with `exit=0` and
# OUTDIR/gatk.cmd (the GATK argument list) is absent or equal to this run's; SKIP_GATK=1 requires
# reuse (fails if there is nothing to reuse), SKIP_GATK=0 always reruns. GATK_ONLY=1 stops after
# the GATK run.
#
# rgatk: target/release/rgatk-hc-regions (built here with `cargo build --release -p rgatk-hc`),
# single-threaded, under scripts/lib/time-l, writing OUTDIR/rgatk.{igv,regions.tsv,events.tsv,log},
# with RGATK_EXTRA (word-split) appended to its arguments.
#
# Compares OUTDIR/gatk.igv with rgatk.igv byte for byte and OUTDIR/gatk.regions.tsv (the DEBUG
# lines `Processing assembly region at <span> isActive: <b> numReads: <n>` as `span \t b \t n`)
# with rgatk.regions.tsv, prints the region counts, timings, downsampling events and `GATE PASS`,
# or `GATE FAIL` with the first differing region, the number of differing rows and the last
# downsampling event before it (GATK's QD fix-ups draw from the downsampler's generator, which
# rgatk's region front end does not model: a difference right after an event is plan 5's).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
usage() { echo "usage: $0 INPUT REF [PLOIDY] [-L interval]... [OUTDIR]" >&2; exit 2; }
[ $# -ge 2 ] || usage
INPUT="$1"
REF="$2"
shift 2
PLOIDY=2
if [ $# -gt 0 ] && [[ "$1" =~ ^[0-9]+$ ]]; then PLOIDY="$1"; shift; fi
LARGS=()
OUTDIR=""
while [ $# -gt 0 ]; do
  case "$1" in
    -L | --intervals)
      [ $# -ge 2 ] || usage
      LARGS+=(-L "$2")
      shift 2
      ;;
    *)
      [ -z "$OUTDIR" ] && [ $# -eq 1 ] || usage
      OUTDIR="$1"
      shift
      ;;
  esac
done
[ -n "$OUTDIR" ] || OUTDIR="$ROOT/data/hc/regions/gate-$(basename "$INPUT")"
mkdir -p "$OUTDIR" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"
EXTRA=()
# shellcheck disable=SC2206
[ -z "${GATK_EXTRA:-}" ] || EXTRA=(${GATK_EXTRA})
REXTRA=()
# shellcheck disable=SC2206
[ -z "${RGATK_EXTRA:-}" ] || REXTRA=(${RGATK_EXTRA})

GATK_ARGS=(HaplotypeCaller -R "$REF" -I "$INPUT" -O "$OUTDIR/gatk.vcf.gz" --sample-ploidy "$PLOIDY"
  "${LARGS[@]+"${LARGS[@]}"}" --assembly-region-out "$OUTDIR/gatk.igv" --verbosity DEBUG
  "${EXTRA[@]+"${EXTRA[@]}"}")
CMD_LINE="$(printf '%s\n' "${GATK_ARGS[@]}")"

gatk_done() { # 0 if OUTDIR holds a finished GATK run of this command
  [ -f "$OUTDIR/gatk.igv" ] && [ -f "$OUTDIR/gatk.log" ] &&
    [ "$(tail -n 1 "$OUTDIR/gatk.log")" = "exit=0" ] || return 1
  [ ! -f "$OUTDIR/gatk.cmd" ] || [ "$(cat "$OUTDIR/gatk.cmd")" = "$CMD_LINE" ]
}

if [ "${SKIP_GATK:-}" = 1 ]; then
  gatk_done || { echo "SKIP_GATK=1 but $OUTDIR holds no finished GATK run of this command" >&2; exit 1; }
  echo "GATK: reusing $OUTDIR/gatk.{igv,log}"
elif [ "${SKIP_GATK:-}" != 0 ] && gatk_done; then
  echo "GATK: reusing $OUTDIR/gatk.{igv,log}"
else
  echo "GATK: running (GATK_XMX=$GATK_XMX${GATK_EXTRA:+, extra: $GATK_EXTRA})"
  printf '%s\n' "$CMD_LINE" >"$OUTDIR/gatk.cmd"
  # every line except DEBUG log lines, and the DEBUG `Processing assembly region at` lines
  "$ROOT/scripts/lib/time-l" "$ROOT/scripts/oracle/gatk" "${GATK_ARGS[@]}" </dev/null 2>&1 |
    LC_ALL=C sed -e '/ Processing assembly region at /b' -e '/^[0-9:.]* DEBUG /d' >"$OUTDIR/gatk.log"
  rc=${PIPESTATUS[0]}
  echo "exit=$rc" >>"$OUTDIR/gatk.log"
  [ "$rc" -eq 0 ] || { echo "GATK failed (exit $rc), see $OUTDIR/gatk.log" >&2; echo "GATE FAIL"; exit 1; }
fi
LC_ALL=C grep -F 'Processing assembly region at ' "$OUTDIR/gatk.log" |
  sed -E 's/.*Processing assembly region at ([^ ]+) isActive: ([a-z]+) numReads: ([0-9]+)$/\1	\2	\3/' \
    >"$OUTDIR/gatk.regions.tsv"

if [ "${GATK_ONLY:-}" = 1 ]; then echo "GATK_ONLY=1: done"; exit 0; fi
command -v cargo >/dev/null || PATH="$HOME/.cargo/bin:$PATH"
(cd "$ROOT" && cargo build --release -q -p rgatk-hc) || { echo "cargo build failed" >&2; exit 1; }
echo "rgatk: running${RGATK_EXTRA:+ (extra: $RGATK_EXTRA)}"
"$ROOT/scripts/lib/time-l" "$ROOT/target/release/rgatk-hc-regions" -R "$REF" -I "$INPUT" \
  --sample-ploidy "$PLOIDY" "${LARGS[@]+"${LARGS[@]}"}" \
  --assembly-region-out "$OUTDIR/rgatk.igv" --region-reads-out "$OUTDIR/rgatk.regions.tsv" \
  --downsample-events-out "$OUTDIR/rgatk.events.tsv" "${REXTRA[@]+"${REXTRA[@]}"}" \
  </dev/null >"$OUTDIR/rgatk.log" 2>&1
rc=$?
echo "exit=$rc" >>"$OUTDIR/rgatk.log"
[ "$rc" -eq 0 ] || { echo "rgatk failed (exit $rc), see $OUTDIR/rgatk.log" >&2; echo "GATE FAIL"; exit 1; }

timing() { # log -> "<real>s, peak RSS <MiB> MiB"
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 }
    END { printf "%ss, peak RSS %d MiB", r, m / 1048576 }' "$1"
}
counts() { # regions.tsv -> "<n> regions (<a> active)"
  awk -F'\t' '{ n++ } $2 == "true" { a++ } END { printf "%d regions (%d active)", n, a }' "$1"
}
echo "GATK : $(counts "$OUTDIR/gatk.regions.tsv"); $(timing "$OUTDIR/gatk.log") (full HaplotypeCaller)"
echo "rgatk: $(counts "$OUTDIR/rgatk.regions.tsv"); $(timing "$OUTDIR/rgatk.log")"
events="$(wc -l <"$OUTDIR/rgatk.events.tsv" | tr -d ' ')"
echo "downsampling events (alignment starts with > 50 reads): $events, $(awk -F'\t' '{ d += $4 } END { print d + 0 }' "$OUTDIR/rgatk.events.tsv") draws; list: $OUTDIR/rgatk.events.tsv"

first_diff() { # a b -> first differing line number, empty if identical
  cmp "$1" "$2" 2>&1 | sed -nE 's/.* line ([0-9]+)$/\1/p; s/.*EOF on ([^ ]+).*/eof \1/p'
}
fail=0
for kind in igv regions.tsv; do
  a="$OUTDIR/gatk.$kind" b="$OUTDIR/rgatk.$kind"
  if cmp -s "$a" "$b"; then
    echo "$kind: identical ($(wc -l <"$a" | tr -d ' ') lines)"
    continue
  fi
  fail=1
  d="$(first_diff "$a" "$b")"
  echo "$kind: DIFFER at line $d"
  case "$d" in
    eof*) echo "  one file is a prefix of the other ($d)" ;;
    *)
      echo "  GATK : $(sed -n "${d}p" "$a")"
      echo "  rgatk: $(sed -n "${d}p" "$b")"
      ;;
  esac
done
if [ "$fail" -eq 0 ]; then
  echo "GATE PASS"
  exit 0
fi
d="$(first_diff "$OUTDIR/gatk.regions.tsv" "$OUTDIR/rgatk.regions.tsv")"
case "$d" in eof*) d="$(wc -l <"$OUTDIR/gatk.regions.tsv" | tr -d ' ')" ;; esac
if [ -n "$d" ]; then
  span="$(sed -n "${d}p" "$OUTDIR/gatk.regions.tsv" | cut -f1)"
  contig="${span%:*}" end="${span##*-}"
  echo "first differing region: $span; differing region rows: $(diff "$OUTDIR/gatk.regions.tsv" "$OUTDIR/rgatk.regions.tsv" | grep -c '^<') of GATK's"
  # Reads kept at a downsampled start depend on the generator's state, which GATK also draws
  # from for QD fix-ups (QualByDepth, QD > 35): a difference just after a downsampling event in
  # a run with earlier calls is the plan-5 RNG interleaving, not a region-engine bug.
  last="$(awk -F'\t' -v c="$contig" -v e="$end" '$1 == c && $2 <= e + 100' "$OUTDIR/rgatk.events.tsv" | tail -n 1)"
  if [ -n "$last" ]; then
    echo "last downsampling event before it: $(echo "$last" | awk -F'\t' '{ printf "%s:%s, %s reads, %s draws", $1, $2, $3, $4 }')"
  else
    echo "no downsampling event before it on $contig"
  fi
fi
echo "GATE FAIL"
exit 1
