#!/usr/bin/env bash
# HaplotypeCaller --flow-mode ADVANCED record gate on real data: GATK 4.6.2.0 against
# rgatk HaplotypeCaller.
#   scripts/gate/hc-flow.sh [CASE]...   (default: ug10mb ug10mb.cram ploidy1-nofilter ug10mb.gvcf
#                                        ug10mb.gvcf.default ug10mb.cram.gvcf
#                                        ug10mb.cram.gvcf.default ploidy1-nofilter.gvcf)
#
# Runs from the repository root with repository-relative paths (so the gatk.cmd files already on
# disk match). The reference is data/hc/regions/ref38/ref.fasta; each case writes to
# data/hc/flow/<case>/ (git-ignored: real data stays in data/).
#
#   case              -I                                     -L                                   ploidy  extra                         pinned GATK record md5
#   ug10mb            data/ug_chr20_10mb.sorted.bam          data/hc/regions/ug10mb/regions.bed   2       -                             e894f2d1ace52f2df999121e1afbf170
#   ug10mb.cram       data/hc/flow/ug10mb.cram/input.cram    data/hc/regions/ug10mb/regions.bed   2       -                             -
#   ploidy1-nofilter  data/ug_chr20_10mb.sorted.bam          chr20:5000000-5500000                1       --flow-filter-alleles false   074f820067407c111a1260b2e32c8bae
#   ug.chr20.spot     data/ug_chr20.sorted.bam               chr20:30000000-31000000              2       -                             940cdc84fef76e4462fa640c6504695f
#   ug.chr20          data/ug_chr20.sorted.bam               chr20                                2       -                             d060eb16c8a1215ca3f4907372dd34d1
#   ug.chr20.cram     data/ug_chr20.cram                     chr20                                2       -                             467cabab44d59995f8cc2d6ab0f21305
#
# The GVCF cases (plan 3c-2): `wgse` is wgsextract-cli's `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60`,
# `default` is `-ERC GVCF`; -L and ploidy as above.
#   case                      -I                                     -L                                   p  extra                               pinned GATK record md5
#   ug10mb.gvcf               data/ug_chr20_10mb.sorted.bam          data/hc/regions/ug10mb/regions.bed   2  wgse                                d314c96ec9089f5a43e1e9f4efc03d24
#   ug10mb.gvcf.default       data/ug_chr20_10mb.sorted.bam          data/hc/regions/ug10mb/regions.bed   2  default                             15feb3e9c45d03a1367dfd61ffa0dd4d
#   ug10mb.cram.gvcf          data/hc/flow/ug10mb.cram/input.cram    data/hc/regions/ug10mb/regions.bed   2  wgse                                d314c96ec9089f5a43e1e9f4efc03d24
#   ug10mb.cram.gvcf.default  data/hc/flow/ug10mb.cram/input.cram    data/hc/regions/ug10mb/regions.bed   2  default                             15feb3e9c45d03a1367dfd61ffa0dd4d
#   ploidy1-nofilter.gvcf     data/ug_chr20_10mb.sorted.bam          chr20:5000000-5500000                1  --flow-filter-alleles false wgse    ddb33319f2926ea5cde15f4cddb628fc
#   ug.chr20.spot.gvcf        data/ug_chr20.sorted.bam               chr20:30000000-31000000              2  wgse                                60868e589437c3850a14f4d735e511e3
#   ug.chr20.gvcf             data/ug_chr20.sorted.bam               chr20                                2  wgse                                c4dc2456823826a7f4ff015467753985
#   ug.chr20.cram.gvcf        data/ug_chr20.cram                     chr20                                2  wgse                                600328095cf1908ba295e8676781569d
# A GVCF case writes gatk.g.vcf.gz and rgatk.t<N>.g.vcf.gz instead of gatk.vcf.gz and
# rgatk.t<N>.vcf.gz, and its counts line adds `blocks <b>` (records with END=). The CRAM pins equal
# the BAM pins (the CRAM is a copy of the BAM in the same record order).
#
# The ug.chr20, ug.chr20.cram, ug.chr20.gvcf and ug.chr20.cram.gvcf pins are Linux GATK truth (run with the libm flags below and
# checked against the Mac pins). They differ although the reads are the same: GATK flow mode
# depends on the input order among reads with equal starts, and the BAM and the CRAM order those
# reads differently.
#
# ug10mb.cram's input (also ug10mb.cram.gvcf's and ug10mb.cram.gvcf.default's) is built if missing: `samtools view -C -T REF --output-fmt-option
# version=3.0` of the ug10mb BAM. Any CRAM input without a `.crai` beside it is indexed with
# `samtools index`, and is refused unless all of its first 200 records carry `tp:B:c` (the signed
# flow tag survives the CRAM round trip).
#
# GATK: scripts/oracle/gatk HaplotypeCaller -R REF -I <in> -O data/hc/flow/<case>/gatk.vcf.gz
#   --sample-ploidy <p> -L <L> --flow-mode ADVANCED [extra]   (gatk.g.vcf.gz for a GVCF case)
# under scripts/lib/time-l with GATK_XMX (default 16g); its log is gatk.log, ending with
# `exit=<code>`, gatk.cmd holds the argument list and gatk.jvm the GATK_JAVA_OPTS and GATK_XMX
# it ran with (gatk.cmd's format is fixed: runs made before gatk.jvm existed stay reusable).
# GATK's output is reused instead of rerun when gatk.vcf.gz exists, gatk.cmd equals this run's,
# and either gatk.log ends with `exit=0` or the record md5 equals the case's pinned one (the two
# oracle runs made before this script have no `exit=` line). SKIP_GATK=1 requires reuse,
# SKIP_GATK=0 always reruns; GATK_ONLY=1 stops after the GATK runs. On a system other than
# macOS, GATK is not run unless GATK_JAVA_OPTS contains -XX:-UseLibmIntrinsic (with
# -XX:+UnlockDiagnosticVMOptions; scripts/oracle/gatk): without it Linux GATK flow mode is not
# truth.
#
# rgatk: target/release/rgatk HaplotypeCaller (built here with `cargo build --release -p rgatk`)
# with the same arguments, -O data/hc/flow/<case>/rgatk.t<N>.vcf.gz and --RGATK_THREADS N for each
# N of THREADS (default "1 10"), with RGATK_HC_STATS=1, under scripts/lib/time-l; its log is
# rgatk.t<N>.log.
#
# Compares the header lines except `##GATKCommandLine` and the record lines with cmp, GATK
# against each thread count and every thread count against the first. Prints aggregate lines
# only: GATK's record md5, the counts of records (and of blocks, for a GVCF case),
# SUSP_NOISY_ADJACENT_TP_VARIANT records, XC=1 records and FILTERED_HAPS>0 records, rgatk's `RGATK_HC_STATS flow` lines, timings and peak
# footprint, then `GATE PASS` or `GATE FAIL` per run, `NOT READY` for a case that cannot run
# (no GATK truth here, or rgatk exits 2: flow mode not available in this build), `NOT TRUTH` for
# a case whose GATK record md5 is not its pinned one (a failure; rgatk is then not compared), and
# `ALL GATES PASS` when every run passed. Exit 0 only then. Coordinates, alleles and values stay
# in data/hc/flow/<case>/.
#
# The script removes no file: every file it writes is overwritten.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
REF=data/hc/regions/ref38/ref.fasta
UG10MB=data/ug_chr20_10mb.sorted.bam
UG10MB_L=data/hc/regions/ug10mb/regions.bed
export GATK_XMX="${GATK_XMX:-16g}"
THREADS="${THREADS:-1 10}"

usage() {
  echo "usage: $0 [ug10mb|ug10mb.cram|ploidy1-nofilter|ug.chr20.spot|ug.chr20|ug.chr20.cram|ug10mb.gvcf|ug10mb.gvcf.default|ug10mb.cram.gvcf|ug10mb.cram.gvcf.default|ploidy1-nofilter.gvcf|ug.chr20.spot.gvcf|ug.chr20.gvcf|ug.chr20.cram.gvcf]..." >&2
  exit 2
}
WGSE="-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60"

# case -> "input<TAB>interval<TAB>ploidy<TAB>extra<TAB>pinned md5" ("-" for none)
case_row() {
  case "$1" in
    ug10mb) printf '%s\t%s\t2\t-\te894f2d1ace52f2df999121e1afbf170\n' "$UG10MB" "$UG10MB_L" ;;
    ug10mb.cram) printf '%s\t%s\t2\t-\t-\n' data/hc/flow/ug10mb.cram/input.cram "$UG10MB_L" ;;
    ploidy1-nofilter)
      printf '%s\t%s\t1\t--flow-filter-alleles false\t074f820067407c111a1260b2e32c8bae\n' "$UG10MB" \
        chr20:5000000-5500000
      ;;
    ug.chr20.spot)
      printf '%s\t%s\t2\t-\t940cdc84fef76e4462fa640c6504695f\n' data/ug_chr20.sorted.bam \
        chr20:30000000-31000000
      ;;
    ug.chr20) printf '%s\t%s\t2\t-\td060eb16c8a1215ca3f4907372dd34d1\n' data/ug_chr20.sorted.bam chr20 ;;
    ug.chr20.cram) printf '%s\t%s\t2\t-\t467cabab44d59995f8cc2d6ab0f21305\n' data/ug_chr20.cram chr20 ;;
    ug10mb.gvcf)
      printf '%s\t%s\t2\t%s\td314c96ec9089f5a43e1e9f4efc03d24\n' "$UG10MB" "$UG10MB_L" "$WGSE"
      ;;
    ug10mb.gvcf.default)
      printf '%s\t%s\t2\t-ERC GVCF\t15feb3e9c45d03a1367dfd61ffa0dd4d\n' "$UG10MB" "$UG10MB_L"
      ;;
    ug10mb.cram.gvcf)
      printf '%s\t%s\t2\t%s\td314c96ec9089f5a43e1e9f4efc03d24\n' data/hc/flow/ug10mb.cram/input.cram \
        "$UG10MB_L" "$WGSE"
      ;;
    ug10mb.cram.gvcf.default)
      printf '%s\t%s\t2\t-ERC GVCF\t15feb3e9c45d03a1367dfd61ffa0dd4d\n' \
        data/hc/flow/ug10mb.cram/input.cram "$UG10MB_L"
      ;;
    ploidy1-nofilter.gvcf)
      printf '%s\t%s\t1\t--flow-filter-alleles false %s\tddb33319f2926ea5cde15f4cddb628fc\n' "$UG10MB" \
        chr20:5000000-5500000 "$WGSE"
      ;;
    ug.chr20.spot.gvcf)
      printf '%s\t%s\t2\t%s\t60868e589437c3850a14f4d735e511e3\n' data/ug_chr20.sorted.bam \
        chr20:30000000-31000000 "$WGSE"
      ;;
    ug.chr20.gvcf) printf '%s\t%s\t2\t%s\tc4dc2456823826a7f4ff015467753985\n' data/ug_chr20.sorted.bam chr20 "$WGSE" ;;
    ug.chr20.cram.gvcf) printf '%s\t%s\t2\t%s\t600328095cf1908ba295e8676781569d\n' data/ug_chr20.cram chr20 "$WGSE" ;;
    *) return 1 ;;
  esac
}

CASES=("$@")
[ "${#CASES[@]}" -gt 0 ] || CASES=(ug10mb ug10mb.cram ploidy1-nofilter ug10mb.gvcf ug10mb.gvcf.default
  ug10mb.cram.gvcf ug10mb.cram.gvcf.default ploidy1-nofilter.gvcf)
for c in "${CASES[@]}"; do case_row "$c" >/dev/null || usage; done

md5_of() { # [file] -> the md5 of the file, or of stdin
  if command -v md5 >/dev/null; then md5 -q "$@"; else md5sum "$@" | cut -d' ' -f1; fi
}
timing() { # log -> "<real>s, max RSS <MiB> MiB[, peak footprint <MiB> MiB]"
  # macOS: max RSS counts freed allocator memory; peak memory footprint is the better figure
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 } /peak memory footprint/ { f = $1 }
    END { printf "%ss, max RSS %d MiB", r, m / 1048576; if (f) printf ", peak footprint %d MiB", f / 1048576 }' "$1"
}
counts() { # records [gvcf] -> "<n> records[, blocks <b>], SUSP <s>, XC=1 <x>, FILTERED_HAPS>0 <f>"
  awk -F'\t' -v gvcf="${2:-0}" '{ n++; k = split($8, kv, ";"); s0 = x0 = f0 = b0 = 0
      for (i = 1; i <= k; i++) {
        if (kv[i] == "SUSP_NOISY_ADJACENT_TP_VARIANT") s0 = 1
        else if (kv[i] == "XC=1") x0 = 1
        else if (substr(kv[i], 1, 14) == "FILTERED_HAPS=" && substr(kv[i], 15) + 0 > 0) f0 = 1
        else if (substr(kv[i], 1, 4) == "END=") b0 = 1
      }
      s += s0; x += x0; f += f0; b += b0 }
    END { printf "%d records", n; if (gvcf == 1) printf ", blocks %d", b
      printf ", SUSP %d, XC=1 %d, FILTERED_HAPS>0 %d", s, x, f }' "$1"
}
split_vcf() { # vcf.gz prefix -> prefix.header (without ##GATKCommandLine), prefix.records;
  # 1 (with a message) if the file cannot be read whole or has no header
  local st
  gzip -dc "$1" | grep '^#' | grep -v '^##GATKCommandLine' >"$2.header"
  st="${PIPESTATUS[*]}"
  [ "$st" = "0 0 0" ] || { echo "split_vcf $1: header pipeline status $st" >&2; return 1; }
  gzip -dc "$1" | grep -v '^#' >"$2.records"
  st="${PIPESTATUS[*]}"
  # grep exits 1 when no line is selected: a VCF without records is still a VCF
  case "$st" in "0 0" | "0 1") ;; *) echo "split_vcf $1: record pipeline status $st" >&2; return 1 ;; esac
}
cram_ok() { # cram -> 0 if each of its first 200 records carries tp:B:c
  # head closes the pipe after 200 lines; samtools' complaints about that (where SIGPIPE is
  # ignored) are dropped, any other message (a decode error) still reaches stderr
  [ "$(samtools view -T "$REF" "$1" 2> >(LC_ALL=C grep -v -e '^samtools view: .*Broken pipe$' \
    -e '^samtools view: error closing standard output' >&2) |
    head -n 200 | LC_ALL=C grep -c $'\ttp:B:c,')" = 200 ]
}
build_cram() { # -> data/hc/flow/ug10mb.cram/input.cram if missing
  local d=data/hc/flow/ug10mb.cram
  mkdir -p "$d" || return 1
  if [ ! -f "$d/input.cram" ]; then
    echo "building $d/input.cram (CRAM 3.0 copy of the ug10mb BAM)"
    samtools view -C -T "$REF" --output-fmt-option version=3.0 -o "$d/input.cram.part" "$UG10MB" &&
      mv "$d/input.cram.part" "$d/input.cram" || { echo "CRAM build failed" >&2; return 1; }
  fi
}
cram_ready() { # cram -> 0 once it has a .crai and its flow tags survived (cram_ok)
  if [ ! -f "$1.crai" ]; then
    echo "indexing $1 (samtools index)"
    samtools index "$1" || { echo "samtools index $1 failed" >&2; return 1; }
  fi
  [ -f "$1.crai" ] || { echo "$1.crai: missing after samtools index" >&2; return 1; }
  cram_ok "$1" || { echo "$1: not every one of its first 200 records carries tp:B:c; refused" >&2; return 1; }
}

failed=0
notready=0
for c in "${CASES[@]}"; do
  IFS=$'\t' read -r IN L P X PIN <<<"$(case_row "$c")"
  OUT="data/hc/flow/$c"
  mkdir -p "$OUT" || exit 1
  EXTRA=()
  # shellcheck disable=SC2206
  [ "$X" = - ] || EXTRA=($X)
  # a GVCF case writes <name>.g.vcf.gz
  G=0
  SUF=vcf.gz
  case " $X " in *" -ERC GVCF "*) G=1; SUF=g.vcf.gz ;; esac
  echo "== $c"
  if [ "$IN" = data/hc/flow/ug10mb.cram/input.cram ]; then
    build_cram || { echo "NOT READY $c (no usable CRAM input)"; notready=1; continue; }
  fi
  case "$IN" in
    *.cram) cram_ready "$IN" || { echo "NOT READY $c (no usable CRAM input)"; notready=1; continue; } ;;
  esac
  ARGS=(-R "$REF" -I "$IN" --sample-ploidy "$P" -L "$L" --flow-mode ADVANCED
    "${EXTRA[@]+"${EXTRA[@]}"}")
  GATK_ARGS=(HaplotypeCaller -R "$REF" -I "$IN" -O "$OUT/gatk.$SUF" --sample-ploidy "$P" -L "$L"
    --flow-mode ADVANCED "${EXTRA[@]+"${EXTRA[@]}"}")
  CMD_LINE="$(printf '%s\n' "${GATK_ARGS[@]}")"

  gatk_done() { # 0 if OUT holds a finished GATK run of this command
    [ -f "$OUT/gatk.$SUF" ] && [ -f "$OUT/gatk.cmd" ] && [ "$(cat "$OUT/gatk.cmd")" = "$CMD_LINE" ] ||
      return 1
    [ -f "$OUT/gatk.log" ] && [ "$(tail -n 1 "$OUT/gatk.log")" = "exit=0" ] && return 0
    [ "$PIN" != - ] && [ "$(gzip -dc "$OUT/gatk.$SUF" | grep -v '^#' | md5_of)" = "$PIN" ]
  }
  GATK_JVM_NOTE=""
  [ -f "$OUT/gatk.jvm" ] && GATK_JVM_NOTE=" (ran with $(tr '\n' ' ' <"$OUT/gatk.jvm" | sed 's/ $//'))"
  if [ "${SKIP_GATK:-}" != 0 ] && gatk_done; then
    echo "GATK: reusing $OUT/gatk.$SUF$GATK_JVM_NOTE"
  elif [ "${SKIP_GATK:-}" = 1 ]; then
    echo "SKIP_GATK=1 but $OUT holds no finished GATK run of this command"
    echo "NOT READY $c"
    notready=1
    continue
  elif [ "$(uname -s)" != Darwin ] && case "${GATK_JAVA_OPTS:-}" in *-XX:-UseLibmIntrinsic*) false ;; *) true ;; esac; then
    echo "GATK: not run: on $(uname -s), flow-mode truth needs GATK_JAVA_OPTS='-XX:+UnlockDiagnosticVMOptions -XX:-UseLibmIntrinsic'"
    echo "NOT READY $c"
    notready=1
    continue
  else
    echo "GATK: running (GATK_XMX=$GATK_XMX${GATK_JAVA_OPTS:+, GATK_JAVA_OPTS: $GATK_JAVA_OPTS})"
    printf '%s\n' "$CMD_LINE" >"$OUT/gatk.cmd"
    printf 'GATK_JAVA_OPTS=%s\nGATK_XMX=%s\n' "${GATK_JAVA_OPTS:-}" "$GATK_XMX" >"$OUT/gatk.jvm"
    scripts/lib/time-l scripts/oracle/gatk "${GATK_ARGS[@]}" </dev/null >"$OUT/gatk.log" 2>&1
    rc=$?
    echo "exit=$rc" >>"$OUT/gatk.log"
    if [ "$rc" -ne 0 ]; then
      echo "GATK failed (exit $rc), see $OUT/gatk.log"
      echo "GATE FAIL $c"
      failed=1
      continue
    fi
  fi
  split_vcf "$OUT/gatk.$SUF" "$OUT/gatk" || { echo "GATE FAIL $c (cannot read $OUT/gatk.$SUF)"; failed=1; continue; }
  echo "GATK : record md5 $(md5_of "$OUT/gatk.records"); $(counts "$OUT/gatk.records" "$G"); $(timing "$OUT/gatk.log")"
  # A case with a pinned md5 has known truth: GATK output that does not reproduce it (for example a
  # Linux run without -XX:-UseLibmIntrinsic) is not truth, and rgatk is not compared with it.
  if [ "$PIN" != - ] && [ "$(md5_of "$OUT/gatk.records")" != "$PIN" ]; then
    echo "NOT TRUTH $c: GATK's record md5 is not the pinned $PIN"
    failed=1
    continue
  fi
  [ "${GATK_ONLY:-}" = 1 ] && continue

  if [ -z "${BUILT:-}" ]; then
    command -v cargo >/dev/null || PATH="$HOME/.cargo/bin:$PATH"
    cargo build --release -q -p rgatk || { echo "cargo build failed" >&2; exit 1; }
    BUILT=1
  fi
  first=""
  for t in $THREADS; do
    tag="rgatk.t$t"
    RGATK_HC_STATS=1 scripts/lib/time-l target/release/rgatk HaplotypeCaller "${ARGS[@]}" \
      -O "$OUT/$tag.$SUF" --RGATK_THREADS "$t" </dev/null >"$OUT/$tag.log" 2>&1
    rc=$?
    echo "exit=$rc" >>"$OUT/$tag.log"
    if [ "$rc" -eq 2 ]; then
      echo "rgatk t$t: exit 2 (usage: flow mode not available in this build?), see $OUT/$tag.log"
      echo "NOT READY $c"
      notready=1
      break
    elif [ "$rc" -ne 0 ]; then
      echo "rgatk t$t: failed (exit $rc), see $OUT/$tag.log"
      echo "GATE FAIL $c t$t"
      failed=1
      continue
    fi
    split_vcf "$OUT/$tag.$SUF" "$OUT/$tag" || { echo "GATE FAIL $c t$t (cannot read $OUT/$tag.$SUF)"; failed=1; continue; }
    echo "rgatk t$t: $(counts "$OUT/$tag.records" "$G"); $(timing "$OUT/$tag.log")"
    LC_ALL=C grep 'RGATK_HC_STATS flow' "$OUT/$tag.log" | sed 's/^/  /'
    ok=1
    for kind in header records; do
      if cmp -s "$OUT/gatk.$kind" "$OUT/$tag.$kind"; then
        echo "  $kind: identical to GATK's ($(wc -l <"$OUT/gatk.$kind" | tr -d ' ') lines)"
      else
        ok=0
        echo "  $kind: DIFFER from GATK's ($(diff "$OUT/gatk.$kind" "$OUT/$tag.$kind" | grep -c '^<') lines only in GATK's, $(diff "$OUT/gatk.$kind" "$OUT/$tag.$kind" | grep -c '^>') only in rgatk's)"
      fi
      if [ -n "$first" ]; then
        if cmp -s "$OUT/$first.$kind" "$OUT/$tag.$kind"; then
          echo "  $kind: identical to $first's"
        else
          ok=0
          echo "  $kind: DIFFER from $first's"
        fi
      fi
    done
    [ -n "$first" ] || first="$tag"
    if [ "$ok" = 1 ]; then
      echo "GATE PASS $c t$t"
    else
      echo "GATE FAIL $c t$t"
      failed=1
    fi
  done
done
if [ "${GATK_ONLY:-}" = 1 ]; then
  echo "GATK_ONLY=1: done"
  [ "$failed" = 0 ] && [ "$notready" = 0 ]
  exit
fi
if [ "$failed" = 0 ] && [ "$notready" = 0 ]; then
  echo "ALL GATES PASS"
  exit 0
fi
exit 1
