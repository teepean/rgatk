#!/usr/bin/env bash
# Timing of the HaplotypeCaller reader, before against after, interleaved:
#   scripts/gate/hc-reader-bench.sh BEFORE AFTER [CASE]...
# BEFORE and AFTER are each a directory holding `rgatk` and `rgatk-hc-regions` (a cargo
# target/release), or `@REV`: a git revision, built here in a temporary git worktree of its own
# (never in this checkout) and removed afterwards. E.g. before = main 7a6ebf1:
#   scripts/gate/hc-reader-bench.sh @7a6ebf1 target/release
# Cases (default: all, in this order; inputs, references, ploidy and -L as in hc-gate-all.sh and
# hc-gvcf-gate-all.sh):
#   fe.ug10mb  fe.myh.chr20                       rgatk-hc-regions without -O: the front end alone
#                                                 (BEFORE at 1 thread only: main has no threaded one)
#   vcf.ug10mb vcf.myh.chr20 vcf.ug.chr20         rgatk HaplotypeCaller
#   gvcf.ug10mb gvcf.myh.xnonpar gvcf.myh.wg      -ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60
#   fe.fixture vcf.fixture gvcf.fixture           the small repository fixture (a smoke test)
# Environment: THREADS (default 1,10), RUNS (default 2), MYH_CRAM (default
# ~/Downloads/MyHeritage_full_sequencing.cram).
# Each run is `scripts/lib/time-l` with RGATK_HC_STATS=1; before and after alternate within a case
# and thread count (before, after, before, after ...). Outputs go to a mktemp -d directory
# (printed), overwritten run to run. Prints per (case, threads, binary): mean real seconds, the
# runs, peak footprint (max RSS on Linux), and the md5 of every run's records (`gzip -dc | grep -v
# '^#'`; the downsample events for fe cases); then per (case, threads) in both: `ratio
# <after/before>`, PASS when <= 1.03, else SLOWER; and `ALL NOT SLOWER` if no row is SLOWER.
# Aggregate numbers only are printed.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
[ $# -ge 2 ] || { sed -n '2,3p' "$0" >&2; exit 2; }
BEFORE_ARG="$1" AFTER_ARG="$2"
shift 2
THREADS="${THREADS:-1,10}"
RUNS="${RUNS:-2}"
CRAM="${MYH_CRAM:-$HOME/Downloads/MyHeritage_full_sequencing.cram}"
REF37="$ROOT/data/hc/ref37/hs37d5.fa"
REF38="$ROOT/data/hc/regions/ref38/ref.fasta"
UGBAM_10MB="$ROOT/data/ug_chr20_10mb.sorted.bam"
UGBAM="$ROOT/data/ug_chr20.sorted.bam"
UGBED="$ROOT/data/hc/regions/ug10mb/regions.bed"
XNONPAR="$ROOT/data/hc/regions/myh.xnonpar/regions.bed"
FIXBAM="$ROOT/tests/golden/hc/inputs/downsample.bam"
FIXREF="$ROOT/tests/fixtures/hc/ref.fa"

# case -> "input ref ploidy [-L x]..."
spec() {
  case "$1" in
    fe.ug10mb | vcf.ug10mb | gvcf.ug10mb) echo "$UGBAM_10MB $REF38 2 -L $UGBED" ;;
    fe.myh.chr20 | vcf.myh.chr20) echo "$CRAM $REF37 2 -L 20" ;;
    vcf.ug.chr20) echo "$UGBAM $REF38 2 -L chr20" ;;
    gvcf.myh.xnonpar) echo "$CRAM $REF37 1 -L $XNONPAR" ;;
    gvcf.myh.wg) echo "$CRAM $REF37 2" ;;
    fe.fixture | vcf.fixture | gvcf.fixture) echo "$FIXBAM $FIXREF 2" ;;
    *) return 1 ;;
  esac
}

CASES=("$@")
[ ${#CASES[@]} -gt 0 ] || CASES=(fe.ug10mb fe.myh.chr20 vcf.ug10mb vcf.myh.chr20 vcf.ug.chr20
  gvcf.ug10mb gvcf.myh.xnonpar gvcf.myh.wg)
for c in "${CASES[@]}"; do
  spec "$c" >/dev/null || { echo "unknown case $c" >&2; exit 2; }
done

OUT="$(mktemp -d)" || exit 1
echo "outputs in $OUT"
BUILDS=()
cleanup() {
  local b
  for b in ${BUILDS[@]+"${BUILDS[@]}"}; do
    git -C "$ROOT" worktree remove --force "${b:?}/src" >/dev/null 2>&1
    rm -rf "${b:?}/target" # the cargo target dir of the build, in our own mktemp -d directory
    rmdir "${b:?}" 2>/dev/null
  done
}
trap cleanup EXIT

# resolve ARG -> the variable RESOLVED (not a subshell: BUILDS must reach the cleanup); `@REV`
# builds REV in a temporary worktree
resolve() {
  case "$1" in
    @*)
      local b
      b="$(mktemp -d)" || return 1
      BUILDS+=("$b")
      git -C "$ROOT" worktree add --detach "${b:?}/src" "${1#@}" >&2 || return 1
      (cd "${b:?}/src" && CARGO_TARGET_DIR="${b:?}/target" cargo build --release -q -p rgatk \
        -p rgatk-hc) >&2 || return 1
      RESOLVED="$b/target/release"
      ;;
    *) RESOLVED="$(cd "$1" && pwd)" ;;
  esac
}
resolve "$BEFORE_ARG" || { echo "cannot build or find BEFORE" >&2; exit 1; }
BEFORE="$RESOLVED"
resolve "$AFTER_ARG" || { echo "cannot build or find AFTER" >&2; exit 1; }
AFTER="$RESOLVED"
for d in "$BEFORE" "$AFTER"; do
  [ -x "$d/rgatk" ] && [ -x "$d/rgatk-hc-regions" ] || { echo "$d lacks rgatk or rgatk-hc-regions" >&2; exit 1; }
done
echo "before: $BEFORE"
echo "after:  $AFTER"

md5_of() { if command -v md5sum >/dev/null 2>&1; then md5sum | cut -d' ' -f1; else md5 -q; fi; }

# one run: run_one CASE THREADS BIN(before|after) RUN -> files $OUT/<key>.time, .md5, .err
run_one() {
  local c="$1" t="$2" which="$3" r="$4" dir key s kind
  if [ "$which" = before ]; then dir="$BEFORE"; else dir="$AFTER"; fi
  key="$OUT/$c.t$t.$which.r$r"
  s="$(spec "$c")"
  # shellcheck disable=SC2086
  set -- $s
  local input="$1" ref="$2" ploidy="$3"
  shift 3
  kind="${c%%.*}"
  local rc=0
  case "$kind" in
    fe)
      RGATK_HC_STATS=1 "$ROOT/scripts/lib/time-l" -o "$key.time" "$dir/rgatk-hc-regions" -R "$ref" -I "$input" \
        --sample-ploidy "$ploidy" "$@" --threads "$t" --downsample-events-out "$key.out" \
        </dev/null >/dev/null 2>"$key.err" || rc=$?
      [ "$rc" -ne 0 ] || md5_of <"$key.out" >"$key.md5"
      ;;
    vcf | gvcf)
      local extra=()
      [ "$kind" = vcf ] || extra=(-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60)
      RGATK_HC_STATS=1 "$ROOT/scripts/lib/time-l" -o "$key.time" "$dir/rgatk" HaplotypeCaller -R "$ref" -I "$input" \
        --sample-ploidy "$ploidy" "$@" ${extra[@]+"${extra[@]}"} -O "$key.out.vcf.gz" --RGATK_THREADS "$t" \
        </dev/null >/dev/null 2>"$key.err" || rc=$?
      [ "$rc" -ne 0 ] || { gzip -dc "$key.out.vcf.gz" | grep -v '^#' | md5_of >"$key.md5"; }
      ;;
  esac
  if [ "$rc" -ne 0 ]; then
    echo "FAILED ($c, threads $t, $which, run $r, exit $rc); see $key.err" >&2
    echo failed >"$key.md5"
  fi
}

# real seconds of a time-l file, and its peak footprint in MB (max RSS where there is none)
real_of() { awk '$2 == "real" { print $1; exit }' "$1" 2>/dev/null; }
mem_of() {
  awk '/peak memory footprint/ { f = $1 } /maximum resident set size/ { r = $1 }
       END { v = f ? f : r; printf "%.0f", v / 1048576 }' "$1" 2>/dev/null
}

bad=0 # a SLOWER row, a failed run, an md5 difference or uneven failures: no ALL NOT SLOWER
for c in "${CASES[@]}"; do
  s="$(spec "$c")"
  # shellcheck disable=SC2086
  set -- $s
  if [ ! -e "$1" ] || [ ! -e "$2" ]; then
    echo "=== $c: SKIPPED, input or reference missing"
    continue
  fi
  echo "=== $c"
  for t in ${THREADS//,/ }; do
    # before only where main can run: the front end alone has no threaded main
    runs_before=0
    [ "${c%%.*}" != fe ] || [ "$t" != 1 ] || runs_before=1
    [ "${c%%.*}" = fe ] || runs_before=1
    r=1
    while [ "$r" -le "$RUNS" ]; do
      if [ "$runs_before" = 1 ]; then run_one "$c" "$t" before "$r"; fi
      run_one "$c" "$t" after "$r"
      r=$((r + 1))
    done
    allmd5=""
    for which in before after; do
      times="" total=0 n=0 nfail=0 mem=0 md5s="" r=1
      [ "$which" = after ] || [ "$runs_before" = 1 ] || continue
      while [ "$r" -le "$RUNS" ]; do
        key="$OUT/$c.t$t.$which.r$r"
        if [ -f "$key.time" ] && [ "$(cat "$key.md5" 2>/dev/null)" != failed ]; then
          v="$(real_of "$key.time")"
          times="$times $v"
          total="$(awk -v a="$total" -v b="$v" 'BEGIN { print a + b }')"
          n=$((n + 1))
          m="$(mem_of "$key.time")"
          [ "$m" -le "$mem" ] || mem="$m"
          md5s="$md5s $(cat "$key.md5")"
        else
          nfail=$((nfail + 1))
        fi
        r=$((r + 1))
      done
      eval "n_$which=$n nfail_$which=$nfail"
      if [ "$nfail" -gt 0 ]; then
        echo "$c t=$t $which: $nfail of $RUNS runs FAILED"
        bad=1
      fi
      [ "$n" -gt 0 ] || continue
      allmd5="$allmd5$md5s"
      mean="$(awk -v a="$total" -v n="$n" 'BEGIN { printf "%.2f", a / n }')"
      printf '%-18s t=%-3s %-6s mean %8ss  runs:%s  peak %s MB\n' "$c" "$t" "$which" "$mean" "$times" "$mem"
      printf '%-18s t=%-3s %-6s md5:%s\n' "$c" "$t" "$which" "$md5s"
      eval "mean_$which=$mean"
      stats="$(grep 'RGATK_HC_STATS reader' "$OUT/$c.t$t.$which.r1.err" 2>/dev/null | head -n 1)"
      [ -z "$stats" ] || printf '%-18s t=%-3s %-6s %s\n' "$c" "$t" "$which" "$stats"
    done
    # every run of both sides must give the same records
    if [ "$(printf '%s\n' $allmd5 | sort -u | wc -l | tr -d ' ')" -gt 1 ]; then
      echo "$c t=$t md5 DIFFER between runs or binaries"
      bad=1
    fi
    # ratio, when both sides ran and failed equally often (none, or the case is already flagged)
    if [ "$runs_before" = 1 ] && [ -n "${mean_before:-}" ] && [ -n "${mean_after:-}" ]; then
      if [ "$nfail_before" -ne "$nfail_after" ]; then
        echo "$c t=$t no ratio: $nfail_before before and $nfail_after after runs failed"
      else
        verdict="$(awk -v b="$mean_before" -v a="$mean_after" 'BEGIN {
          r = (b > 0 ? a / b : 1); printf "ratio %.3f %s", r, (r <= 1.03 ? "PASS" : "SLOWER") }')"
        echo "$c t=$t $verdict"
        case "$verdict" in *SLOWER) bad=1 ;; esac
      fi
    fi
    unset mean_before mean_after
  done
done
if [ "$bad" -eq 0 ]; then echo "ALL NOT SLOWER"; else echo "NOT CLEAN: a SLOWER row, a failed run, or an md5 difference"; fi
echo "outputs in $OUT"
exit "$bad"
