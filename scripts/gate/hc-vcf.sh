#!/usr/bin/env bash
# HaplotypeCaller VCF record gate on real data: GATK 4.6.2.0 against rgatk-hc-regions -O.
#   scripts/gate/hc-vcf.sh INPUT REF [PLOIDY] [-L interval]... [OUTDIR]
#
# PLOIDY (default 2) is --sample-ploidy; each `-L x` is passed to both tools; OUTDIR defaults to
# data/hc/vcf/gate-<input basename> (git-ignored: real data stays in data/). GATK runs with its
# default annotations (no -AX). GATK_EXTRA (word-split) is appended to GATK's arguments only and
# RGATK_EXTRA to rgatk's, e.g. GATK_EXTRA='-AX QualByDepth' RGATK_EXTRA='-AX QualByDepth' to
# run both without QD (no fix-up draws on the downsampler's random generator).
#
# GATK: scripts/oracle/gatk HaplotypeCaller -R REF -I INPUT -O OUTDIR/gatk.vcf.gz
#   --sample-ploidy PLOIDY [-L ..] [GATK_EXTRA]
# under scripts/lib/time-l (BSD time -l output) with GATK_XMX (default 16g); its log is OUTDIR/gatk.log, ending with
# `exit=<code>`. GATK's output is reused instead of rerun when OUTDIR/gatk.vcf.gz exists,
# gatk.log ends with `exit=0` and OUTDIR/gatk.cmd (the GATK argument list) equals this run's;
# SKIP_GATK=1 requires reuse, SKIP_GATK=0 always reruns. GATK_ONLY=1 stops after the GATK run (to
# run several GATK runs concurrently and time rgatk later on an idle machine).
#
# rgatk: target/release/rgatk HaplotypeCaller (built here with `cargo build --release -p rgatk`)
# with --RGATK_THREADS ${RGATK_THREADS:-1}, under scripts/lib/time-l, writing OUTDIR/rgatk.t<N>.vcf.gz
# (+ .tbi) and OUTDIR/rgatk.t<N>.log (N = the thread count). The records of every thread count
# are kept in OUTDIR/rgatk.t<N>.records. If OUTDIR/rgatk.events.tsv exists (the downsampled
# alignment starts, from `rgatk-hc-regions --downsample-events-out`) a failure is classified by it.
#
# Compares the header lines except `##GATKCommandLine` and every record line, prints the record
# counts, timings and `GATE PASS`, or `GATE FAIL` with the number of differing records and the
# first differing record's class only: its index, contig, the columns that differ, and whether
# it lies after a downsampled alignment start (the plan-5 RNG interleaving class). Coordinates,
# alleles and values stay in OUTDIR.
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
[ -n "$OUTDIR" ] || OUTDIR="$ROOT/data/hc/vcf/gate-$(basename "$INPUT")"
mkdir -p "$OUTDIR" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"
EXTRA=()
# shellcheck disable=SC2206
[ -z "${GATK_EXTRA:-}" ] || EXTRA=(${GATK_EXTRA})
REXTRA=()
# shellcheck disable=SC2206
[ -z "${RGATK_EXTRA:-}" ] || REXTRA=(${RGATK_EXTRA})

GATK_ARGS=(HaplotypeCaller -R "$REF" -I "$INPUT" -O "$OUTDIR/gatk.vcf.gz" --sample-ploidy "$PLOIDY"
  "${LARGS[@]+"${LARGS[@]}"}" "${EXTRA[@]+"${EXTRA[@]}"}")
CMD_LINE="$(printf '%s\n' "${GATK_ARGS[@]}")"

gatk_done() { # 0 if OUTDIR holds a finished GATK run of this command
  [ -f "$OUTDIR/gatk.vcf.gz" ] && [ -f "$OUTDIR/gatk.log" ] && [ -f "$OUTDIR/gatk.cmd" ] &&
    [ "$(tail -n 1 "$OUTDIR/gatk.log")" = "exit=0" ] && [ "$(cat "$OUTDIR/gatk.cmd")" = "$CMD_LINE" ]
}

if [ "${SKIP_GATK:-}" = 1 ]; then
  gatk_done || { echo "SKIP_GATK=1 but $OUTDIR holds no finished GATK run of this command" >&2; exit 1; }
  echo "GATK: reusing $OUTDIR/gatk.{vcf.gz,log}"
elif [ "${SKIP_GATK:-}" != 0 ] && gatk_done; then
  echo "GATK: reusing $OUTDIR/gatk.{vcf.gz,log}"
else
  echo "GATK: running (GATK_XMX=$GATK_XMX${GATK_EXTRA:+, extra: $GATK_EXTRA})"
  rm -f "$OUTDIR/gatk.vcf.gz" "$OUTDIR/gatk.vcf.gz.tbi"
  printf '%s\n' "$CMD_LINE" >"$OUTDIR/gatk.cmd"
  "$ROOT/scripts/lib/time-l" "$ROOT/scripts/oracle/gatk" "${GATK_ARGS[@]}" </dev/null >"$OUTDIR/gatk.log" 2>&1
  rc=$?
  echo "exit=$rc" >>"$OUTDIR/gatk.log"
  [ "$rc" -eq 0 ] || { echo "GATK failed (exit $rc), see $OUTDIR/gatk.log" >&2; echo "GATE FAIL"; exit 1; }
fi

if [ "${GATK_ONLY:-}" = 1 ]; then echo "GATK_ONLY=1: done"; exit 0; fi
command -v cargo >/dev/null || PATH="$HOME/.cargo/bin:$PATH"
(cd "$ROOT" && cargo build --release -q -p rgatk) || { echo "cargo build failed" >&2; exit 1; }
THREADS="${RGATK_THREADS:-1}"
TAG="rgatk.t$THREADS"
echo "rgatk: running HaplotypeCaller, --RGATK_THREADS $THREADS${RGATK_EXTRA:+ (extra: $RGATK_EXTRA)}"
rm -f "$OUTDIR/$TAG.vcf.gz" "$OUTDIR/$TAG.vcf.gz.tbi"
"$ROOT/scripts/lib/time-l" "$ROOT/target/release/rgatk" HaplotypeCaller -R "$REF" -I "$INPUT" \
  --sample-ploidy "$PLOIDY" "${LARGS[@]+"${LARGS[@]}"}" -O "$OUTDIR/$TAG.vcf.gz" \
  --RGATK_THREADS "$THREADS" "${REXTRA[@]+"${REXTRA[@]}"}" \
  </dev/null >"$OUTDIR/$TAG.log" 2>&1
rc=$?
echo "exit=$rc" >>"$OUTDIR/$TAG.log"
[ "$rc" -eq 0 ] || { echo "rgatk failed (exit $rc), see $OUTDIR/$TAG.log" >&2; echo "GATE FAIL"; exit 1; }

timing() { # log -> "<real>s, max RSS <MiB> MiB, peak footprint <MiB> MiB"
  # macOS: max RSS counts freed allocator memory; peak memory footprint is the better figure
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 } /peak memory footprint/ { f = $1 }
    END { printf "%ss, max RSS %d MiB, peak footprint %d MiB", r, m / 1048576, f / 1048576 }' "$1"
}
# ##source=HaplotypeCaller is in both headers and is compared; only ##GATKCommandLine is dropped
for t in gatk "$TAG"; do
  gzip -dc "$OUTDIR/$t.vcf.gz" | grep -v '^##GATKCommandLine' | grep '^#' >"$OUTDIR/$t.header" || true
  gzip -dc "$OUTDIR/$t.vcf.gz" | grep -v '^#' >"$OUTDIR/$t.records" || true
done
RH="$OUTDIR/$TAG.header"
RR="$OUTDIR/$TAG.records"
ng="$(wc -l <"$OUTDIR/gatk.records" | tr -d ' ')"
nr="$(wc -l <"$RR" | tr -d ' ')"
echo "GATK : $ng records; $(timing "$OUTDIR/gatk.log") (GATK_XMX=$GATK_XMX)"
echo "rgatk: $nr records (threads $THREADS); $(timing "$OUTDIR/$TAG.log")"
echo "  GATK ##GATKCommandLine at header line $(gzip -dc "$OUTDIR/gatk.vcf.gz" | grep -n -m1 '^##GATKCommandLine' | cut -d: -f1), after: $(gzip -dc "$OUTDIR/gatk.vcf.gz" | grep -B1 -m1 '^##GATKCommandLine' | head -n 1 | cut -c1-20)"

fail=0
if cmp -s "$OUTDIR/gatk.header" "$RH"; then
  echo "header: identical ($(wc -l <"$OUTDIR/gatk.header" | tr -d ' ') lines without ##GATKCommandLine)"
else
  fail=1
  echo "header: DIFFER ($(diff "$OUTDIR/gatk.header" "$RH" | grep -c '^[<>]') lines either side)"
fi
if cmp -s "$OUTDIR/gatk.records" "$RR"; then
  echo "records: identical ($ng records)"
else
  fail=1
  nd="$(diff "$OUTDIR/gatk.records" "$RR" | grep -c '^<')"
  na="$(diff "$OUTDIR/gatk.records" "$RR" | grep -c '^>')"
  # first differing record line, GATK's and rgatk's
  d="$(cmp "$OUTDIR/gatk.records" "$RR" 2>&1 | sed -nE 's/.* line ([0-9]+)$/\1/p; s/.*EOF on .*/eof/p')"
  if [ "$d" = eof ]; then
    d="$(($(wc -l <"$OUTDIR/gatk.records" | tr -d ' ') < $(wc -l <"$RR" | tr -d ' ') ? $(wc -l <"$OUTDIR/gatk.records" | tr -d ' ') + 1 : $(wc -l <"$RR" | tr -d ' ') + 1))"
  fi
  g="$(sed -n "${d}p" "$OUTDIR/gatk.records")"
  r="$(sed -n "${d}p" "$RR")"
  # columns that differ (INFO by key)
  cols="$(awk -F'\t' -v g="$g" -v r="$r" 'BEGIN {
      ng = split(g, a, "\t"); nr = split(r, b, "\t")
      split("CHROM POS ID REF ALT QUAL FILTER INFO FORMAT SAMPLE", name, " ")
      out = ""
      for (i = 1; i <= 10; i++) {
        if (a[i] == b[i]) continue
        if (i == 8) {
          delete ka; delete kb
          n1 = split(a[8], x, ";"); n2 = split(b[8], y, ";")
          for (j = 1; j <= n1; j++) { split(x[j], kv, "="); ka[kv[1]] = x[j] }
          for (j = 1; j <= n2; j++) { split(y[j], kv, "="); kb[kv[1]] = y[j] }
          for (k in ka) if (ka[k] != kb[k]) out = out " INFO:" k
          for (k in kb) if (!(k in ka)) out = out " INFO:" k
        } else out = out " " name[i]
      }
      print out }')"
  contig="$(printf '%s\n%s\n' "$g" "$r" | awk -F'\t' 'NF { print $1; exit }')"
  pos="$(printf '%s\n%s\n' "$g" "$r" | awk -F'\t' 'NF { print $2; exit }')"
  # downsampled alignment starts on this contig before the record (rgatk's events, which the
  # downsampler records at the same starts as GATK's)
  ds="(no rgatk.events.tsv)"
  if [ -f "$OUTDIR/rgatk.events.tsv" ]; then
    before="$(awk -F'\t' -v c="$contig" -v p="$pos" '$1 == c && $2 <= p { n++ } END { print n + 0 }' "$OUTDIR/rgatk.events.tsv")"
    total="$(wc -l <"$OUTDIR/rgatk.events.tsv" | tr -d ' ')"
    ds="$before (of $total in the run)"
  fi
  echo "records: DIFFER; first differing record #$d on contig $contig, columns:${cols:- (missing record)}; downsampled alignment starts before it on its contig: $ds; records only in GATK: $nd, only in rgatk: $na"
fi
if [ "$fail" -eq 0 ]; then
  echo "GATE PASS"
  exit 0
fi
echo "GATE FAIL"
exit 1
