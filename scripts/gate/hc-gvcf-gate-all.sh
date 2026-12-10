#!/usr/bin/env bash
# Every real-data HaplotypeCaller -ERC GVCF gate (scripts/gate/hc-gvcf.sh, rgatk HaplotypeCaller
# -ERC GVCF against the GATK 4.6.2.0 outputs under data/hc/gvcf/), at several thread counts:
#   scripts/gate/hc-gvcf-gate-all.sh [CASE]...
# Cases (default: all, in this order; bands are wgsextract-cli's -GQB 10 20 30 60 unless noted):
#   myh.chr20       user CRAM, hs37d5, chromosome 20 bed, ploidy 2     threads 1 2 10
#   myh.xnonpar     user CRAM, X non-PAR bed, ploidy 1                 threads 1 10
#   myh.mt          user CRAM, -L MT, ploidy 1                         threads 1 10
#   ug10mb          data/ug_chr20_10mb.sorted.bam, GRCh38, 10 Mb bed   threads 1 10
#   ug10mb.default  the same with GATK's default bands (no -GQB)       threads 10
#   myh.wg          user CRAM, whole genome, ploidy 2, no -L           threads 10
# (On the Mac the whole genome runs at 10 threads only; its 1- and 32-thread runs are done on
# Linux, e.g. `scripts/gate/hc-gvcf-gate-all.sh myh.wg` with WG_THREADS=1,32.)
# GATK is never run here (SKIP_GATK=1): a case whose GATK output (data/hc/gvcf/<case>/
# gatk.g.vcf.gz, gatk.log ending `exit=0`, gatk.cmd matching) is not finished is reported as
# NOT READY and counted as a failure. Besides the GATK comparison, the records of every thread
# count must be `cmp`-identical to the records of the case's first passing thread count (a failed
# gate is not compared). rgatk runs with
# RGATK_HC_STATS=1, so each gate prints the ordered stage's busy time and share of the run.
# Per-gate output goes to data/hc/gvcf/<case>/gate.t<N>.out. Prints the case's summary lines and
# exits 0 only if every case passed. The paths in gatk.cmd are relative, so everything runs from
# the repository root.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"
export RGATK_HC_STATS=1
CRAM="${MYH_CRAM:-$HOME/Downloads/MyHeritage_full_sequencing.cram}"
REF37=data/hc/ref37/hs37d5.fa
REF38=data/hc/regions/ref38/ref.fasta
UGBAM_10MB=data/ug_chr20_10mb.sorted.bam
UGBED=data/hc/regions/ug10mb/regions.bed

# case -> "input ref ploidy threads [-L x]... [--default-bands]"
spec() {
  case "$1" in
    myh.chr20) echo "$CRAM $REF37 2 1,2,10 -L data/hc/regions/myh.chr20/regions.bed" ;;
    myh.xnonpar) echo "$CRAM $REF37 1 1,10 -L data/hc/regions/myh.xnonpar/regions.bed" ;;
    myh.mt) echo "$CRAM $REF37 1 1,10 -L MT" ;;
    ug10mb) echo "$UGBAM_10MB $REF38 2 1,10 -L $UGBED" ;;
    ug10mb.default) echo "$UGBAM_10MB $REF38 2 10 -L $UGBED --default-bands" ;;
    myh.wg) echo "$CRAM $REF37 2 ${WG_THREADS:-10}" ;;
    *) return 1 ;;
  esac
}

CASES=("$@")
[ ${#CASES[@]} -gt 0 ] || CASES=(myh.chr20 myh.xnonpar myh.mt ug10mb ug10mb.default myh.wg)
bad=0
for c in "${CASES[@]}"; do
  s="$(spec "$c")" || { echo "unknown case $c" >&2; exit 2; }
  # shellcheck disable=SC2086
  set -- $s
  input="$1" ref="$2" ploidy="$3" threads="$4"
  shift 4
  out="data/hc/gvcf/$c"
  echo "=== $c (ploidy $ploidy, threads $threads)"
  if [ ! -f "$out/gatk.g.vcf.gz" ] || [ "$(tail -n 1 "$out/gatk.log" 2>/dev/null)" != "exit=0" ]; then
    echo "NOT READY: the GATK run in $out has not finished (no gatk.g.vcf.gz or gatk.log not ending exit=0); rerun when it has"
    bad=1
    continue
  fi
  first=""
  for t in ${threads//,/ }; do
    echo "--- $c, threads $t"
    SKIP_GATK=1 RGATK_THREADS="$t" scripts/gate/hc-gvcf.sh "$input" "$ref" "$ploidy" "$@" "$out" 2>&1 | tee "$out/gate.t$t.out"
    if [ "${PIPESTATUS[0]}" -ne 0 ] || [ ! -f "$out/rgatk.t$t.records" ]; then
      # a failed gate: its records are not compared across thread counts
      echo "GATE FAIL ($c, threads $t)"
      bad=1
      continue
    fi
    if [ -z "$first" ]; then
      first="$t"
    elif cmp -s "$out/rgatk.t$first.records" "$out/rgatk.t$t.records"; then
      echo "threads $t records byte-identical to threads $first ($(wc -l <"$out/rgatk.t$t.records" | tr -d ' ') records)"
    else
      echo "THREAD DIFFERENCE ($c): records at threads $t differ from threads $first"
      bad=1
    fi
  done
done
if [ "$bad" -eq 0 ]; then echo "ALL GATES PASS"; else echo "SOME GATES FAILED OR NOT READY"; fi
exit "$bad"
