#!/usr/bin/env bash
# GenotypeGVCFs gate on real data: GATK 4.6.2.0 against rgatk GenotypeGVCFs, on the plan-6 Mac
# GATK HaplotypeCaller gVCFs (data/hc/gvcf/<case>/gatk.g.vcf.gz).
#   scripts/gate/ggvcf.sh [CASE]...
# Cases (default: all, in this order):
#   myh.mt, myh.xnonpar, myh.chr20   -R data/hc/ref37/hs37d5.fa            threads 1, 10
#   ug10mb, ug10mb.default           -R data/hc/regions/ref38/ref.fasta    threads 1, 10
#   myh.wg                           -R data/hc/ref37/hs37d5.fa            threads ${WG_THREADS:-10}
# (WG_THREADS is a comma list, e.g. WG_THREADS=1,32 on the Linux machine.)
# Flow-mode cases (plan 3c-2; not in the default list), each on a scripts/gate/hc-flow.sh GVCF
# case's gVCF, -R data/hc/regions/ref38/ref.fasta:
#   flow.ug10mb.gvcf, flow.ug10mb.gvcf.default, flow.ug10mb.cram.gvcf,
#   flow.ug10mb.cram.gvcf.default, flow.ploidy1-nofilter.gvcf, flow.ug.chr20.spot.gvcf
#                                    input data/hc/flow/<hc case>/gatk.g.vcf.gz, threads 1, 10
#   flow.ug.chr20.gvcf, flow.ug.chr20.cram.gvcf
#                                    the same, threads ${FLOW_CHR20_THREADS:-1,32}
#   flow.ploidy1.gvcf                input data/hc/flow/ploidy1.gvcf/rgatk.t1.g.vcf.gz (rgatk's
#                                    ploidy-1 flow gVCF, scripts/gate/hc-flow-ploidy1.sh), threads 1, 10
# A case whose input rgatk made records the input's md5 in gatk.cmd, so a changed input reruns
# GATK.
#
# GATK, per case, from the repository root (OUT = data/ggvcf/<case>, git-ignored):
#   scripts/lib/time-l scripts/oracle/gatk GenotypeGVCFs -R REF -V data/hc/gvcf/<case>/gatk.g.vcf.gz
#     -O OUT/gatk.vcf.gz --tmp-dir OUT/tmp       (-V the case's own input for a flow case)
# with GATK_XMX (default 16g; use 12g while another JVM runs). Its log is OUT/gatk.log, ending
# with `exit=<code>`; OUT/gatk.cmd holds the argument list. GATK's output is reused instead of
# rerun when OUT/gatk.vcf.gz exists, gatk.log ends with `exit=0` and gatk.cmd equals this run's;
# SKIP_GATK=1 requires reuse, SKIP_GATK=0 always reruns. A gatk.log without its `exit=` line is a
# GATK run still going (or killed): the case is NOT READY and GATK is not started again (rerun
# with SKIP_GATK=0 after a killed run). GATK_ONLY=1 stops after the GATK runs.
#
# rgatk, per thread count t: target/release/rgatk GenotypeGVCFs with the same arguments,
# -O OUT/rgatk.t<t>.vcf.gz and --RGATK_THREADS t, RGATK_HC_STATS=1, under scripts/lib/time-l,
# writing OUT/rgatk.t<t>.{vcf.gz,log,records,header,cmd}.
#
# Compares the header lines except `##GATKCommandLine=<ID=GenotypeGVCFs,` (the input's
# HaplotypeCaller command line is compared) and the record lines with cmp, and the records of
# every thread count with the case's first passing thread count. Prints aggregate counts only
# (records, multi-allelic records, records with `*`), the first differing record's index and the
# columns that differ, timings with peak footprint, then `GATE PASS` or `GATE FAIL` per run,
# `NOT READY` for a case whose GATK run has not finished, and `ALL GATES PASS` at the end.
# Coordinates, alleles and values stay in OUT. Every file is overwritten, never deleted.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
export GATK_XMX="${GATK_XMX:-16g}"
export RGATK_HC_STATS=1
REF37=data/hc/ref37/hs37d5.fa
REF38=data/hc/regions/ref38/ref.fasta

spec() { # case -> "ref threads input" (input data/hc/gvcf/<case>/gatk.g.vcf.gz unless named)
  local c="$1"
  case "$c" in
    myh.mt | myh.xnonpar | myh.chr20) echo "$REF37 1,10 data/hc/gvcf/$c/gatk.g.vcf.gz" ;;
    ug10mb | ug10mb.default) echo "$REF38 1,10 data/hc/gvcf/$c/gatk.g.vcf.gz" ;;
    myh.wg) echo "$REF37 ${WG_THREADS:-10} data/hc/gvcf/$c/gatk.g.vcf.gz" ;;
    flow.ug10mb.gvcf | flow.ug10mb.gvcf.default | flow.ug10mb.cram.gvcf | \
      flow.ug10mb.cram.gvcf.default | flow.ploidy1-nofilter.gvcf | flow.ug.chr20.spot.gvcf)
      echo "$REF38 1,10 data/hc/flow/${c#flow.}/gatk.g.vcf.gz"
      ;;
    flow.ug.chr20.gvcf | flow.ug.chr20.cram.gvcf)
      echo "$REF38 ${FLOW_CHR20_THREADS:-1,32} data/hc/flow/${c#flow.}/gatk.g.vcf.gz"
      ;;
    flow.ploidy1.gvcf) echo "$REF38 1,10 data/hc/flow/ploidy1.gvcf/rgatk.t1.g.vcf.gz" ;;
    *) return 1 ;;
  esac
}

md5_of() { # file -> its md5
  if command -v md5 >/dev/null; then md5 -q "$1"; else md5sum "$1" | cut -d' ' -f1; fi
}

timing() { # log -> "<real>s, max RSS <MiB> MiB, peak footprint <MiB> MiB"
  # macOS: max RSS counts freed allocator memory; peak memory footprint is the better figure
  # (Linux has none: the footprint is then left out)
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 } /peak memory footprint/ { f = $1 }
    END { printf "%ss, max RSS %d MiB", r, m / 1048576; if (f != "") printf ", peak footprint %d MiB", f / 1048576 }' "$1"
}

counts() { # records -> "<n> records (<m> multi-allelic, <s> with *)"
  awk -F'\t' '{ n++; if ($5 ~ /,/) m++; if ($5 ~ /(^|,)\*(,|$)/) s++ }
    END { printf "%d records (%d multi-allelic, %d with *)", n, m, s }' "$1"
}

split_vcf() { # vcf.gz header records: the header without the GenotypeGVCFs command line; records
  gzip -dc "$1" | grep '^#' | grep -v '^##GATKCommandLine=<ID=GenotypeGVCFs,' >"$2" || true
  gzip -dc "$1" | grep -v '^#' >"$3" || true
}

first_difference() { # gatk.records rgatk.records -> "#<index>, columns: ..."
  local d g r lg lr cols
  d="$(cmp "$1" "$2" 2>&1 | sed -nE 's/.* line ([0-9]+)$/\1/p; s/.*EOF on .*/eof/p')"
  if [ "$d" = eof ]; then
    lg="$(wc -l <"$1" | tr -d ' ')"
    lr="$(wc -l <"$2" | tr -d ' ')"
    d=$(((lg < lr ? lg : lr) + 1))
  fi
  g="$(sed -n "${d}p" "$1")"
  r="$(sed -n "${d}p" "$2")"
  # columns that differ (INFO by key)
  cols="$(awk -F'\t' -v g="$g" -v r="$r" 'BEGIN {
      split(g, a, "\t"); split(r, b, "\t")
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
  echo "#$d, columns:${cols:- (missing record)}"
}

# Runs (or reuses) GATK for case $1 into $2; 0 when a finished run is there, 1 on failure, 2 when
# a run is still going.
gatk_side() {
  local c="$1" out="$2" cmd rc
  cmd="$(printf '%s\n' "${GATK_ARGS[@]}")"
  # an input rgatk made can change: its md5 is part of the command GATK's output is reused for
  case "$in" in */rgatk.*) cmd="$(printf '%s\ninput md5 %s' "$cmd" "$(md5_of "$in")")" ;; esac
  if [ -f "$out/gatk.log" ] && ! tail -n 1 "$out/gatk.log" | grep -q '^exit=' && [ "${SKIP_GATK:-}" != 0 ]; then
    return 2
  fi
  if [ -f "$out/gatk.vcf.gz" ] && [ -f "$out/gatk.cmd" ] && [ "$(tail -n 1 "$out/gatk.log" 2>/dev/null)" = exit=0 ] &&
    [ "$(cat "$out/gatk.cmd")" = "$cmd" ] && [ "${SKIP_GATK:-}" != 0 ]; then
    echo "GATK: reusing $out/gatk.{vcf.gz,log}"
    return 0
  fi
  if [ "${SKIP_GATK:-}" = 1 ]; then
    return 2
  fi
  echo "GATK: running GenotypeGVCFs (GATK_XMX=$GATK_XMX)"
  mkdir -p "$out/tmp" || return 1
  printf '%s\n' "$cmd" >"$out/gatk.cmd"
  scripts/lib/time-l scripts/oracle/gatk "${GATK_ARGS[@]}" </dev/null >"$out/gatk.log" 2>&1
  rc=$?
  echo "exit=$rc" >>"$out/gatk.log"
  [ "$rc" -eq 0 ] || { echo "GATK failed (exit $rc), see $out/gatk.log" >&2; return 1; }
  return 0
}

CASES=("$@")
[ ${#CASES[@]} -gt 0 ] || CASES=(myh.mt myh.xnonpar myh.chr20 ug10mb ug10mb.default myh.wg)
for c in "${CASES[@]}"; do spec "$c" >/dev/null || { echo "unknown case $c" >&2; exit 2; }; done
if [ "${GATK_ONLY:-}" != 1 ]; then
  command -v cargo >/dev/null || PATH="$HOME/.cargo/bin:$PATH"
  cargo build --release -q -p rgatk || { echo "cargo build failed" >&2; exit 1; }
fi

bad=0
for c in "${CASES[@]}"; do
  read -r ref threads in <<<"$(spec "$c")"
  out="data/ggvcf/$c"
  mkdir -p "$out/tmp" || exit 1
  echo "=== $c (threads $threads)"
  if [ ! -f "$in" ]; then
    case "$c" in
      flow.ploidy1.gvcf) echo "NOT READY: no input $in (run scripts/gate/hc-flow-ploidy1.sh MODE=gvcf first)" ;;
      flow.*) echo "NOT READY: no input $in (run scripts/gate/hc-flow.sh ${c#flow.} first)" ;;
      *) echo "NOT READY: no input $in (run scripts/gate/hc-gvcf-gate-all.sh's GATK side first)" ;;
    esac
    bad=1
    continue
  fi
  GATK_ARGS=(GenotypeGVCFs -R "$ref" -V "$in" -O "$out/gatk.vcf.gz" --tmp-dir "$out/tmp")
  gatk_side "$c" "$out"
  case $? in
    0) ;;
    2)
      echo "NOT READY: the GATK run in $out has not finished (gatk.log does not end with exit=)"
      bad=1
      continue
      ;;
    *)
      echo "GATE FAIL ($c, GATK)"
      bad=1
      continue
      ;;
  esac
  if [ "${GATK_ONLY:-}" = 1 ]; then
    echo "GATK_ONLY=1: done ($(tail -n 1 "$out/gatk.log"))"
    continue
  fi
  split_vcf "$out/gatk.vcf.gz" "$out/gatk.header" "$out/gatk.records"
  echo "GATK : $(counts "$out/gatk.records"); $(timing "$out/gatk.log")"
  first=""
  for t in ${threads//,/ }; do
    tag="rgatk.t$t"
    echo "--- $c, threads $t"
    RARGS=(GenotypeGVCFs -R "$ref" -V "$in" -O "$out/$tag.vcf.gz" --tmp-dir "$out/tmp" --RGATK_THREADS "$t")
    printf '%s\n' "${RARGS[@]}" >"$out/$tag.cmd"
    scripts/lib/time-l target/release/rgatk "${RARGS[@]}" </dev/null >"$out/$tag.log" 2>&1
    rc=$?
    echo "exit=$rc" >>"$out/$tag.log"
    if [ "$rc" -ne 0 ]; then
      echo "rgatk failed (exit $rc), see $out/$tag.log"
      echo "GATE FAIL ($c, threads $t)"
      bad=1
      continue
    fi
    split_vcf "$out/$tag.vcf.gz" "$out/$tag.header" "$out/$tag.records"
    echo "rgatk: $(counts "$out/$tag.records"); $(timing "$out/$tag.log")"
    grep '^RGATK_HC_STATS ' "$out/$tag.log" || true
    fail=0
    if cmp -s "$out/gatk.header" "$out/$tag.header"; then
      echo "header: identical ($(wc -l <"$out/gatk.header" | tr -d ' ') lines without the GenotypeGVCFs command line)"
    else
      fail=1
      echo "header: DIFFER ($(diff "$out/gatk.header" "$out/$tag.header" | grep -c '^[<>]') lines either side)"
    fi
    if cmp -s "$out/gatk.records" "$out/$tag.records"; then
      echo "records: identical ($(wc -l <"$out/gatk.records" | tr -d ' ') records)"
    else
      fail=1
      nd="$(diff "$out/gatk.records" "$out/$tag.records" | grep -c '^<')"
      na="$(diff "$out/gatk.records" "$out/$tag.records" | grep -c '^>')"
      echo "records: DIFFER; first differing record $(first_difference "$out/gatk.records" "$out/$tag.records"); only in GATK: $nd, only in rgatk: $na"
    fi
    if [ "$fail" -ne 0 ]; then
      echo "GATE FAIL ($c, threads $t)"
      bad=1
      continue
    fi
    echo "GATE PASS ($c, threads $t)"
    if [ -z "$first" ]; then
      first="$t"
    elif cmp -s "$out/rgatk.t$first.records" "$out/$tag.records"; then
      echo "threads $t records byte-identical to threads $first"
    else
      echo "THREAD DIFFERENCE ($c): records at threads $t differ from threads $first"
      bad=1
    fi
  done
done
if [ "${GATK_ONLY:-}" = 1 ]; then
  if [ "$bad" -eq 0 ]; then echo "GATK_ONLY=1: every GATK run finished"; else echo "GATK_ONLY=1: SOME GATK RUNS FAILED OR NOT READY"; fi
elif [ "$bad" -eq 0 ]; then
  echo "ALL GATES PASS"
else
  echo "SOME GATES FAILED OR NOT READY"
fi
exit "$bad"
