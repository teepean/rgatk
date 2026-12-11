#!/usr/bin/env bash
# HaplotypeCaller assembly gate on real data: GATK 4.6.2.0 against rgatk-hc-regions.
#   scripts/gate/hc-assembly.sh INPUT REF [PLOIDY] [-L interval]... [OUTDIR]
#
# PLOIDY (default 2) is --sample-ploidy; each `-L x` is passed to both tools; OUTDIR defaults to
# data/hc/assembly/gate-<input basename> (git-ignored: real data stays in data/). GATK_EXTRA
# (word-split) is appended to GATK's arguments only, e.g. GATK_EXTRA='-AX QualByDepth' (no QD
# fix-up draws on the downsampler's random generator; GATK's output changes only through that
# random-number interleaving, which makes its downsampling choices match rgatk's; assembly code
# paths are unaffected). RGATK_EXTRA (word-split) is appended to rgatk-hc-regions' arguments.
# STATE_ONLY=1 drops -bamout and --bam-writer-type from GATK's arguments and compares only the
# .state files (in flow mode the bamout holds the haplotypes left after allele filtering, not the
# assembled ones).
# ASSEMBLY_PART_ONLY=1 (default off) compares only the part of GATK's state that assembly writes:
# flow mode's GATK also writes, after each region's likelihoods, allele filtering's block (an
# empty line, `There were N haplotypes found after subsetting by alleles. Here they are:` and the
# N haplotype lines; AlleleFiltering.filterAlleles), which rgatk-hc-regions does not. Those
# blocks are stripped from a mktemp copy of gatk.state (gatk.state itself is never modified; the
# transform is crates/rgatk-hc/tests/common/flowcases.rs `assembly_state`), the number stripped is
# printed, and the gate fails if rgatk.state contains such a header.
#
# GATK: scripts/oracle/gatk HaplotypeCaller -R REF -I INPUT -O OUTDIR/gatk.vcf.gz
#   --sample-ploidy PLOIDY [-L ..] --debug-assembly-region-state OUTDIR/gatk.state
#   -bamout OUTDIR/gatk.bam --bam-writer-type ALL_POSSIBLE_HAPLOTYPES [GATK_EXTRA]
# under scripts/lib/time-l (BSD time -l output) with GATK_XMX (default 16g); its log is OUTDIR/gatk.log, ending with
# `exit=<code>`. The bamout's ArtificialHaplotypeRG records become OUTDIR/gatk.haplotypes.tsv
# (the rows of tests/golden/hc/assembly/<case>.haplotypes.tsv, sorted by the name's counter);
# the bamout is then deleted unless KEEP_BAMOUT=1. GATK's outputs are reused instead of rerun
# when OUTDIR/gatk.state and gatk.haplotypes.tsv exist, gatk.log ends with `exit=0` and
# OUTDIR/gatk.cmd (the GATK argument list) is absent or equal to this run's; SKIP_GATK=1 requires
# reuse, SKIP_GATK=0 always reruns. GATK_ONLY=1 stops after the GATK run (to run several GATK
# runs concurrently and time rgatk later on an idle machine).
#
# rgatk: target/release/rgatk-hc-regions (built here with `cargo build --release -p rgatk-hc`),
# single-threaded, under scripts/lib/time-l, writing OUTDIR/rgatk.{state,haplotypes.tsv,log}
# (no haplotypes.tsv with STATE_ONLY=1).
#
# Compares gatk.state with rgatk.state byte for byte and the haplotype rows, prints the counts
# (regions assembled, haplotypes, haplotype records), timings and `GATE PASS`, or `GATE FAIL`
# with the first differing region (its span only) and the number of differing regions / rows.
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
[ -n "$OUTDIR" ] || OUTDIR="$ROOT/data/hc/assembly/gate-$(basename "$INPUT")"
mkdir -p "$OUTDIR" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"
EXTRA=()
# shellcheck disable=SC2206
[ -z "${GATK_EXTRA:-}" ] || EXTRA=(${GATK_EXTRA})
REXTRA=()
# shellcheck disable=SC2206
[ -z "${RGATK_EXTRA:-}" ] || REXTRA=(${RGATK_EXTRA})
STATE_ONLY="${STATE_ONLY:-}"
BAMOUT=(-bamout "$OUTDIR/gatk.bam" --bam-writer-type ALL_POSSIBLE_HAPLOTYPES)
[ "$STATE_ONLY" = 1 ] && BAMOUT=()

GATK_ARGS=(HaplotypeCaller -R "$REF" -I "$INPUT" -O "$OUTDIR/gatk.vcf.gz" --sample-ploidy "$PLOIDY"
  "${LARGS[@]+"${LARGS[@]}"}" --debug-assembly-region-state "$OUTDIR/gatk.state"
  "${BAMOUT[@]+"${BAMOUT[@]}"}" "${EXTRA[@]+"${EXTRA[@]}"}")
CMD_LINE="$(printf '%s\n' "${GATK_ARGS[@]}")"

# bamout -> haplotype rows (see tests/golden/hc/assembly); exit 1 on an unexpected record.
haplotype_rows() {
  samtools view -r ArtificialHaplotypeRG "$1" |
    awk -F'\t' 'BEGIN { OFS = "\t" }
      {
        hc = ""; cr = ""; hasHc = 0; hasCr = 0
        for (i = 12; i <= NF; i++) {
          if (substr($i, 1, 5) == "HC:i:") { hc = substr($i, 6); hasHc = 1 }
          else if (substr($i, 1, 5) == "CR:Z:") { cr = substr($i, 6); hasCr = 1 }
        }
        if (!hasHc || !hasCr || $1 !~ /^HC_[0-9]+_[0-9]+$/) { bad = 1; print "bad haplotype record: " $1 > "/dev/stderr"; next }
        split($1, n, "_")
        print n[2], n[3], $1, $3, $4, $6, $5, hc, cr, $10
      }
      END { exit bad }' |
    LC_ALL=C sort -t $'\t' -s -k1,1n -k2,2n | cut -f3-
}

gatk_done() { # 0 if OUTDIR holds a finished GATK run of this command
  [ -f "$OUTDIR/gatk.state" ] && [ -f "$OUTDIR/gatk.log" ] &&
    [ "$(tail -n 1 "$OUTDIR/gatk.log")" = "exit=0" ] || return 1
  [ "$STATE_ONLY" = 1 ] || [ -f "$OUTDIR/gatk.haplotypes.tsv" ] || return 1
  [ ! -f "$OUTDIR/gatk.cmd" ] || [ "$(cat "$OUTDIR/gatk.cmd")" = "$CMD_LINE" ]
}

if [ "${SKIP_GATK:-}" = 1 ]; then
  gatk_done || { echo "SKIP_GATK=1 but $OUTDIR holds no finished GATK run of this command" >&2; exit 1; }
  echo "GATK: reusing $OUTDIR/gatk.{state,haplotypes.tsv,log}"
elif [ "${SKIP_GATK:-}" != 0 ] && gatk_done; then
  echo "GATK: reusing $OUTDIR/gatk.{state,haplotypes.tsv,log}"
else
  echo "GATK: running (GATK_XMX=$GATK_XMX${GATK_EXTRA:+, extra: $GATK_EXTRA})"
  rm -f "${OUTDIR:?}/gatk.haplotypes.tsv"
  printf '%s\n' "$CMD_LINE" >"$OUTDIR/gatk.cmd"
  "$ROOT/scripts/lib/time-l" "$ROOT/scripts/oracle/gatk" "${GATK_ARGS[@]}" </dev/null >"$OUTDIR/gatk.log" 2>&1
  rc=$?
  if [ "$rc" -eq 0 ] && [ "$STATE_ONLY" != 1 ]; then
    haplotype_rows "$OUTDIR/gatk.bam" >"$OUTDIR/gatk.haplotypes.tsv.tmp" &&
      mv "$OUTDIR/gatk.haplotypes.tsv.tmp" "$OUTDIR/gatk.haplotypes.tsv" ||
      { echo "bamout haplotype records not as expected" >&2; rc=3; }
  fi
  echo "exit=$rc" >>"$OUTDIR/gatk.log"
  [ "$rc" -eq 0 ] || { echo "GATK failed (exit $rc), see $OUTDIR/gatk.log" >&2; echo "GATE FAIL"; exit 1; }
  if [ "${KEEP_BAMOUT:-}" != 1 ] && [ "$STATE_ONLY" != 1 ]; then
    rm -f "${OUTDIR:?}/gatk.bam" "${OUTDIR:?}/gatk.bai" "${OUTDIR:?}/gatk.bam.bai"
  fi
fi

if [ "${GATK_ONLY:-}" = 1 ]; then echo "GATK_ONLY=1: done"; exit 0; fi
command -v cargo >/dev/null || PATH="$HOME/.cargo/bin:$PATH"
(cd "$ROOT" && cargo build --release -q -p rgatk-hc) || { echo "cargo build failed" >&2; exit 1; }
echo "rgatk: running${RGATK_EXTRA:+ (extra: $RGATK_EXTRA)}"
HAPOUT=(--haplotypes-out "$OUTDIR/rgatk.haplotypes.tsv")
[ "$STATE_ONLY" = 1 ] && HAPOUT=()
"$ROOT/scripts/lib/time-l" "$ROOT/target/release/rgatk-hc-regions" -R "$REF" -I "$INPUT" \
  --sample-ploidy "$PLOIDY" "${LARGS[@]+"${LARGS[@]}"}" \
  --debug-assembly-region-state "$OUTDIR/rgatk.state" \
  "${HAPOUT[@]+"${HAPOUT[@]}"}" "${REXTRA[@]+"${REXTRA[@]}"}" </dev/null >"$OUTDIR/rgatk.log" 2>&1
rc=$?
echo "exit=$rc" >>"$OUTDIR/rgatk.log"
[ "$rc" -eq 0 ] || { echo "rgatk failed (exit $rc), see $OUTDIR/rgatk.log" >&2; echo "GATE FAIL"; exit 1; }

timing() { # log -> "<real>s, peak RSS <MiB> MiB"
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 }
    END { printf "%ss, peak RSS %d MiB", r, m / 1048576 }' "$1"
}
counts() { # state haplotypes.tsv -> "<n> regions assembled, <h> haplotypes, <r> haplotype records"
  # (h: the assembled haplotypes; flow mode's `found after subsetting by alleles` lines not counted)
  awk '/^Number of reads in region: / { n++ } /^There were [0-9]+ haplotypes found\. / { h += $3 }
    END { printf "%d regions assembled, %d haplotypes", n, h }' "$1"
  [ "$STATE_ONLY" = 1 ] || printf ', %s haplotype records' "$(wc -l <"$2" | tr -d ' ')"
}
echo "GATK : $(counts "$OUTDIR/gatk.state" "$OUTDIR/gatk.haplotypes.tsv"); $(timing "$OUTDIR/gatk.log") (full HaplotypeCaller)"
echo "rgatk: $(counts "$OUTDIR/rgatk.state" "$OUTDIR/rgatk.haplotypes.tsv"); $(timing "$OUTDIR/rgatk.log")"
grep '^rgatk-hc-regions: ' "$OUTDIR/rgatk.log" | sed 's/^/  /'

first_diff() { # a b -> first differing line number, `eof <file>` for a prefix (the name is ignored: the shorter file is used), empty if identical
  cmp "$1" "$2" 2>&1 | sed -nE 's/.* line ([0-9]+)$/\1/p; s/.*EOF on ([^ ]+).*/eof \1/p'
}
# state -> one line per region: span \t the block's lines joined by `|`
flatten() {
  awk 'BEGIN { ORS = "" }
    /^Number of reads in region: / { if (span != "") print span "\t" block "\n"; span = prev; block = "" }
    { block = block $0 "|"; prev = $0 }
    END { if (span != "") print span "\t" block "\n" }' "$1"
}
fail=0
a="$OUTDIR/gatk.state" b="$OUTDIR/rgatk.state"
if [ "${ASSEMBLY_PART_ONLY:-}" = 1 ]; then
  ASM_TMP="$(mktemp -d)" || exit 1
  trap 'rm -rf "${ASM_TMP:?}"' EXIT
  FILTER_HEADER='^There were [0-9]+ haplotypes found after subsetting by alleles[.] Here they are:$'
  # an empty line followed by the header: drop both and the header's N lines
  awk -v hdr="$FILTER_HEADER" -v count="$ASM_TMP/blocks" '
    skip > 0 { skip--; next }
    pend {
      pend = 0
      if ($0 ~ hdr) { skip = $3 + 0; blocks++; next }
      print ""
    }
    $0 == "" { pend = 1; next }
    { print }
    END { if (pend) print ""; if (skip > 0) bad = 1; print blocks + 0 > count; exit bad }' "$a" >"$ASM_TMP/gatk.assembly.state" ||
    { echo "state: a filtering block in $a is cut short" >&2; echo "GATE FAIL"; exit 1; }
  echo "state: assembly part only (ASSEMBLY_PART_ONLY=1): $(cat "$ASM_TMP/blocks") allele-filtering blocks stripped from GATK's state"
  if grep -Eq "$FILTER_HEADER" "$b"; then
    echo "state: rgatk.state contains an allele-filtering block header"
    fail=1
  fi
  a="$ASM_TMP/gatk.assembly.state"
fi
if cmp -s "$a" "$b"; then
  echo "state: identical ($(wc -l <"$a" | tr -d ' ') lines)"
else
  fail=1
  d="$(first_diff "$a" "$b")"
  ended=""
  case "$d" in eof*) f="$a"; [ "$(wc -c <"$b")" -lt "$(wc -c <"$a")" ] && f="$b"; d="$(($(wc -l <"$f" | tr -d ' ') + 1))"; ended=" ($(basename "$f") ends early)" ;; esac
  # the span is the line before `Number of reads in region`; it may itself be line d
  span="$(awk -v d="$d" 'NR - 1 > d { exit } /^Number of reads in region: / { s = prev } { prev = $0 } END { print s }' "$a")"
  flatten "$a" >"$OUTDIR/gatk.state.flat"
  flatten "$b" >"$OUTDIR/rgatk.state.flat"
  nd="$(diff "$OUTDIR/gatk.state.flat" "$OUTDIR/rgatk.state.flat" | grep -c '^<')"
  rm -f "${OUTDIR:?}/gatk.state.flat" "${OUTDIR:?}/rgatk.state.flat"
  echo "state: DIFFER at line $d$ended; first differing region: $span; differing regions: $nd of GATK's"
fi
a="$OUTDIR/gatk.haplotypes.tsv" b="$OUTDIR/rgatk.haplotypes.tsv"
if [ "$STATE_ONLY" = 1 ]; then
  echo "haplotypes: not compared (STATE_ONLY=1)"
elif cmp -s "$a" "$b"; then
  echo "haplotypes: identical ($(wc -l <"$a" | tr -d ' ') rows)"
else
  fail=1
  d="$(first_diff "$a" "$b")"
  ended=""
  case "$d" in eof*) f="$a"; [ "$(wc -c <"$b")" -lt "$(wc -c <"$a")" ] && f="$b"; d="$(($(wc -l <"$f" | tr -d ' ') + 1))"; ended=" ($(basename "$f") ends early)" ;; esac
  # rows without the name (its counter shifts after a difference)
  nd="$(diff <(cut -f2- "$a") <(cut -f2- "$b") | grep -c '^[<>]')"
  echo "haplotypes: DIFFER at row $d$ended; first differing region (trimmed span): $( (sed -n "${d}p" "$a"; sed -n "${d}p" "$b") | cut -f7 | head -n 1); differing rows (either side, names ignored): $nd"
fi
if [ "$fail" -eq 0 ]; then
  echo "GATE PASS"
  exit 0
fi
echo "GATE FAIL"
exit 1
