#!/usr/bin/env bash
# HaplotypeCaller -ERC GVCF gate on real data: GATK 4.6.2.0 against rgatk HaplotypeCaller.
#   scripts/gate/hc-gvcf.sh INPUT REF PLOIDY [-L interval]... [--default-bands] OUTDIR
#
# PLOIDY is --sample-ploidy; each `-L x` is passed to both tools. Both run wgsextract-cli's band
# list, -GQB 10 -GQB 20 -GQB 30 -GQB 60, unless --default-bands is given (no -GQB: GATK's
# default bands). OUTDIR is required; real data belongs under data/hc/gvcf/ (git-ignored).
# GATK_EXTRA (word-split) is appended to GATK's arguments only and RGATK_EXTRA to rgatk's.
#
# GATK: scripts/oracle/gatk HaplotypeCaller -R REF -I INPUT -O OUTDIR/gatk.g.vcf.gz
#   --sample-ploidy PLOIDY [-L ..] -ERC GVCF [-GQB ..] [GATK_EXTRA]
# under scripts/lib/time-l (BSD `time -l` on macOS) with GATK_XMX (default 16g; use 12g while
# another JVM runs); its log is OUTDIR/gatk.log, ending with `exit=<code>`, and OUTDIR/gatk.cmd
# holds the argument list.
# GATK's output is reused instead of rerun when OUTDIR/gatk.g.vcf.gz exists, gatk.log ends with
# `exit=0` and gatk.cmd equals this run's; SKIP_GATK=1 requires reuse, SKIP_GATK=0 always reruns.
# GATK_ONLY=1 stops after the GATK run (to run GATK in the background and time rgatk later on an
# idle machine).
#
# rgatk: target/release/rgatk HaplotypeCaller (built here with `cargo build --release -p rgatk`)
# with the same arguments and --RGATK_THREADS ${RGATK_THREADS:-1}, under scripts/lib/time-l,
# writing OUTDIR/rgatk.t<N>.g.vcf.gz (+ .tbi) and OUTDIR/rgatk.t<N>.log (N = the thread count).
# The records of every thread count are kept in OUTDIR/rgatk.t<N>.records (with the command they
# come from in rgatk.t<N>.cmd), and this run's are compared with every other thread count's run
# of the same command found there (GVCF records must not depend on the thread count). With
# RGATK_HC_STATS=1 in the environment, rgatk's ordered-stage busy-time line is printed too.
#
# Compares the header lines except `##GATKCommandLine` and every record line, and prints the
# record counts (blocks and variant records), timings and `GATE PASS`, or `GATE FAIL` with the
# number of differing records and the first differing record's class only: its index, contig,
# whether it is a block, and the columns that differ. Coordinates, alleles and values stay in
# OUTDIR.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
usage() { echo "usage: $0 INPUT REF PLOIDY [-L interval]... [--default-bands] OUTDIR" >&2; exit 2; }
[ $# -ge 4 ] || usage
INPUT="$1"
REF="$2"
PLOIDY="$3"
shift 3
[[ "$PLOIDY" =~ ^[0-9]+$ ]] || usage
LARGS=()
GQB=(-GQB 10 -GQB 20 -GQB 30 -GQB 60)
OUTDIR=""
while [ $# -gt 0 ]; do
  case "$1" in
    -L | --intervals)
      [ $# -ge 2 ] || usage
      LARGS+=(-L "$2")
      shift 2
      ;;
    --default-bands)
      GQB=()
      shift
      ;;
    *)
      [ -z "$OUTDIR" ] && [ $# -eq 1 ] || usage
      OUTDIR="$1"
      shift
      ;;
  esac
done
[ -n "$OUTDIR" ] || usage
mkdir -p "$OUTDIR" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"
EXTRA=()
# shellcheck disable=SC2206
[ -z "${GATK_EXTRA:-}" ] || EXTRA=(${GATK_EXTRA})
REXTRA=()
# shellcheck disable=SC2206
[ -z "${RGATK_EXTRA:-}" ] || REXTRA=(${RGATK_EXTRA})

GATK_ARGS=(HaplotypeCaller -R "$REF" -I "$INPUT" -O "$OUTDIR/gatk.g.vcf.gz" --sample-ploidy "$PLOIDY"
  "${LARGS[@]+"${LARGS[@]}"}" -ERC GVCF "${GQB[@]+"${GQB[@]}"}" "${EXTRA[@]+"${EXTRA[@]}"}")
CMD_LINE="$(printf '%s\n' "${GATK_ARGS[@]}")"

gatk_done() { # 0 if OUTDIR holds a finished GATK run of this command
  [ -f "$OUTDIR/gatk.g.vcf.gz" ] && [ -f "$OUTDIR/gatk.log" ] && [ -f "$OUTDIR/gatk.cmd" ] &&
    [ "$(tail -n 1 "$OUTDIR/gatk.log")" = "exit=0" ] && [ "$(cat "$OUTDIR/gatk.cmd")" = "$CMD_LINE" ]
}

if [ "${SKIP_GATK:-}" = 1 ]; then
  gatk_done || { echo "SKIP_GATK=1 but $OUTDIR holds no finished GATK run of this command" >&2; exit 1; }
  echo "GATK: reusing $OUTDIR/gatk.{g.vcf.gz,log}"
  XMX_NOTE="reused run"
elif [ "${SKIP_GATK:-}" != 0 ] && gatk_done; then
  echo "GATK: reusing $OUTDIR/gatk.{g.vcf.gz,log}"
  XMX_NOTE="reused run"
else
  XMX_NOTE="GATK_XMX=$GATK_XMX"
  echo "GATK: running -ERC GVCF (GATK_XMX=$GATK_XMX${GATK_EXTRA:+, extra: $GATK_EXTRA})"
  rm -f "$OUTDIR/gatk.g.vcf.gz" "$OUTDIR/gatk.g.vcf.gz.tbi"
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
echo "rgatk: running HaplotypeCaller -ERC GVCF, --RGATK_THREADS $THREADS${RGATK_EXTRA:+ (extra: $RGATK_EXTRA)}"
rm -f "$OUTDIR/$TAG.g.vcf.gz" "$OUTDIR/$TAG.g.vcf.gz.tbi" "$OUTDIR/$TAG.records" "$OUTDIR/$TAG.header" \
  "$OUTDIR/$TAG.cmd"
"$ROOT/scripts/lib/time-l" "$ROOT/target/release/rgatk" HaplotypeCaller -R "$REF" -I "$INPUT" \
  --sample-ploidy "$PLOIDY" "${LARGS[@]+"${LARGS[@]}"}" -O "$OUTDIR/$TAG.g.vcf.gz" \
  -ERC GVCF "${GQB[@]+"${GQB[@]}"}" --RGATK_THREADS "$THREADS" "${REXTRA[@]+"${REXTRA[@]}"}" \
  </dev/null >"$OUTDIR/$TAG.log" 2>&1
rc=$?
echo "exit=$rc" >>"$OUTDIR/$TAG.log"
# what this run's records are a run of (compared across thread counts only when equal)
RCMD="$(printf '%s\n' "$CMD_LINE" "rgatk extra: ${RGATK_EXTRA:-}")"
if [ "$rc" -ne 0 ]; then
  echo "rgatk failed (exit $rc), see $OUTDIR/$TAG.log" >&2
  echo "GATE FAIL"
  exit 1
fi

timing() { # log -> "<real>s, max RSS <MiB> MiB, peak footprint <MiB> MiB"
  # macOS: max RSS counts freed allocator memory; peak memory footprint is the better figure
  # (Linux has none: the footprint is then left out)
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 } /peak memory footprint/ { f = $1 }
    END { printf "%ss, max RSS %d MiB", r, m / 1048576; if (f != "") printf ", peak footprint %d MiB", f / 1048576 }' "$1"
}
# ##source=HaplotypeCaller is in both headers and is compared; only ##GATKCommandLine is dropped
printf '%s\n' "$RCMD" >"$OUTDIR/$TAG.cmd"
for t in gatk "$TAG"; do
  gzip -dc "$OUTDIR/$t.g.vcf.gz" | grep -v '^##GATKCommandLine' | grep '^#' >"$OUTDIR/$t.header" || true
  gzip -dc "$OUTDIR/$t.g.vcf.gz" | grep -v '^#' >"$OUTDIR/$t.records" || true
done
RH="$OUTDIR/$TAG.header"
RR="$OUTDIR/$TAG.records"
counts() { # records -> "<n> records (<b> blocks, <v> variant records)"
  awk -F'\t' '{ n++; if ($5 == "<NON_REF>" && $8 ~ /^END=/) b++ }
    END { printf "%d records (%d blocks, %d variant records)", n, b, n - b }' "$1"
}
ng="$(wc -l <"$OUTDIR/gatk.records" | tr -d ' ')"
echo "GATK : $(counts "$OUTDIR/gatk.records"); $(timing "$OUTDIR/gatk.log") ($XMX_NOTE)"
echo "rgatk: $(counts "$RR") (threads $THREADS); $(timing "$OUTDIR/$TAG.log")"
grep '^RGATK_HC_STATS ' "$OUTDIR/$TAG.log" || true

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
    lg="$(wc -l <"$OUTDIR/gatk.records" | tr -d ' ')"
    lr="$(wc -l <"$RR" | tr -d ' ')"
    d=$(((lg < lr ? lg : lr) + 1))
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
  kind="$(printf '%s\n' "$g" | awk -F'\t' 'NF == 0 { print "missing in GATK"; exit }
    { print ($5 == "<NON_REF>" && $8 ~ /^END=/) ? "block" : "variant record" }')"
  echo "records: DIFFER; first differing record #$d on contig $contig (GATK: $kind), columns:${cols:- (missing record)}; records only in GATK: $nd, only in rgatk: $na"
fi
# GVCF records must not depend on the thread count (other thread counts' runs of this command).
for other in "$OUTDIR"/rgatk.t*.records; do
  [ -f "$other" ] && [ "$other" != "$RR" ] || continue
  [ "$(cat "${other%.records}.cmd" 2>/dev/null)" = "$RCMD" ] || continue
  if cmp -s "$other" "$RR"; then
    echo "threads: identical to $(basename "$other" .records)"
  else
    fail=1
    echo "threads: DIFFER from $(basename "$other" .records)"
  fi
done
if [ "$fail" -eq 0 ]; then
  echo "GATE PASS"
  exit 0
fi
echo "GATE FAIL"
exit 1
