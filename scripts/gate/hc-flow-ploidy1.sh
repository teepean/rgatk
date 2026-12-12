#!/usr/bin/env bash
# HaplotypeCaller --flow-mode ADVANCED at --sample-ploidy 1 with allele filtering on real data.
#   scripts/gate/hc-flow-ploidy1.sh
#
# GATK 4.6.2.0 stops there (AlleleFilteringHC reads PL[2]); rgatk runs the filtering's RPL
# genotyping at ploidy 2 and everything else at ploidy 1, and writes its
# ##rgatkNote=<ID=FlowModePloidy1,...> header line. With no GATK truth, this gate checks it
# indirectly on ug10mb (the inputs of scripts/gate/hc-flow.sh's ug10mb case:
# data/ug_chr20_10mb.sorted.bam, -L data/hc/regions/ug10mb/regions.bed, reference
# data/hc/regions/ref38/ref.fasta). Runs from the repository root; everything is written to
# OUTDIR, data/hc/flow/ploidy1/ (git-ignored: real data stays in data/). No GATK run.
#
#   1. target/release/rgatk HaplotypeCaller --sample-ploidy 1 --flow-mode ADVANCED at
#      --RGATK_THREADS 1, 2, 3, 8 and 10 (THREADS), -O OUTDIR/rgatk.t<N>.vcf.gz, log
#      rgatk.t<N>.log: the record lines (and the header lines without ##GATKCommandLine) are
#      cmp-identical across thread counts, each VCF has at least one record, each header has
#      exactly one ##rgatkNote line (the note, verbatim), and each log has the note's warning once.
#   2. target/release/rgatk-hc-regions -O OUTDIR/digest.p<P>.vcf --flow-filter-digest-out
#      OUTDIR/digest.p<P>.tsv --threads 1 at --sample-ploidy 1 and 2 (the digest is computed in the
#      run's observer, before each region's stage; the tool needs one thread for it). The p1 run's
#      records must equal step 1's, and the p2 run's record md5 must be GATK's pinned ug10mb one
#      (e894f2d1ace52f2df999121e1afbf170): the observer changes no output.
#   3. The digests joined on regions (contig, start, end) with equal `reads`: every such row must
#      agree on `haplotypes`, `suspicious` and `filtered`. Prints the share of ploidy-1 regions
#      compared.
#   4. cargo test --release -p rgatk-hc --test flow_ploidy1 -- --ignored with FLOW_P1_VCF,
#      FLOW_P2_VCF (the step 2 VCFs) and FLOW_P1_DIGEST, FLOW_P2_DIGEST: the haploid record checks
#      (`haploid_record_checks`). Its output goes to OUTDIR/checks.log; its summary line is printed,
#      and a missing summary line is a failure.
#   5. Reported, not gated: the share of the ploidy-2 hom-alt sites that are alt at ploidy 1, and
#      the records (CHROM, POS, REF, ALT) GATK's ploidy1-nofilter run
#      (data/hc/flow/ploidy1-nofilter/gatk.vcf.gz, chr20:5000000-5500000, pinned record md5
#      074f820067407c111a1260b2e32c8bae) has and the ploidy-1 run lacks within that slice.
#
# Prints aggregate lines only (counts, shares, timings), then `GATE PASS` or `GATE FAIL`; exit 0
# only on GATE PASS. Coordinates, alleles and values stay in OUTDIR.
#
# The script removes no file: every file it writes is overwritten.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
REF=data/hc/regions/ref38/ref.fasta
IN=data/ug_chr20_10mb.sorted.bam
L=data/hc/regions/ug10mb/regions.bed
OUTDIR=data/hc/flow/ploidy1
P2_PIN=e894f2d1ace52f2df999121e1afbf170
NOFILTER=data/hc/flow/ploidy1-nofilter/gatk.vcf.gz
NOFILTER_PIN=074f820067407c111a1260b2e32c8bae
SLICE_CHROM=chr20
SLICE_START=5000000
SLICE_END=5500000
THREADS="${THREADS:-1 2 3 8 10}"
NOTE='##rgatkNote=<ID=FlowModePloidy1,Description="--flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent (GATK stops in AlleleFilteringHC). rgatk runs allele filtering at ploidy 2 and everything else at ploidy 1.">'
WARNING='rgatk HaplotypeCaller: warning: --flow-mode ADVANCED at --sample-ploidy 1 has no GATK 4.6.2.0 equivalent'

for f in "$REF" "$IN" "$L"; do
  [ -e "$f" ] || { echo "missing input $f"; echo "GATE FAIL"; exit 1; }
done
mkdir -p "$OUTDIR" || exit 1

md5_of() { # [file] -> the md5 of the file, or of stdin
  if command -v md5 >/dev/null; then md5 -q "$@"; else md5sum "$@" | cut -d' ' -f1; fi
}
timing() { # log -> "<real>s, max RSS <MiB> MiB[, peak footprint <MiB> MiB]"
  awk '$2 == "real" { r = $1 } /maximum resident set size/ { m = $1 } /peak memory footprint/ { f = $1 }
    END { printf "%ss, max RSS %d MiB", r, m / 1048576; if (f) printf ", peak footprint %d MiB", f / 1048576 }' "$1"
}
split_vcf() { # vcf[.gz] prefix -> prefix.header (without ##GATKCommandLine), prefix.records
  local st
  gzip -dcf "$1" | grep '^#' | grep -v '^##GATKCommandLine' >"$2.header"
  st="${PIPESTATUS[*]}"
  [ "$st" = "0 0 0" ] || { echo "split_vcf $1: header pipeline status $st" >&2; return 1; }
  gzip -dcf "$1" | grep -v '^#' >"$2.records"
  st="${PIPESTATUS[*]}"
  case "$st" in "0 0" | "0 1") ;; *) echo "split_vcf $1: record pipeline status $st" >&2; return 1 ;; esac
}
pct() { # n d -> "n of d (x%)"
  awk -v n="$1" -v d="$2" 'BEGIN { printf "%d of %d (%s)", n, d, d ? sprintf("%.2f%%", 100 * n / d) : "n/a" }'
}

command -v cargo >/dev/null || PATH="$HOME/.cargo/bin:$PATH"
cargo build --release -q -p rgatk -p rgatk-hc || { echo "cargo build failed" >&2; exit 1; }

failed=0
fail() { echo "  FAIL: $*"; failed=1; }

echo "== 1. rgatk HaplotypeCaller --sample-ploidy 1, threads: $THREADS"
first=""
for t in $THREADS; do
  tag="rgatk.t$t"
  scripts/lib/time-l target/release/rgatk HaplotypeCaller -R "$REF" -I "$IN" --sample-ploidy 1 -L "$L" \
    --flow-mode ADVANCED -O "$OUTDIR/$tag.vcf.gz" --RGATK_THREADS "$t" </dev/null >"$OUTDIR/$tag.log" 2>&1
  rc=$?
  echo "exit=$rc" >>"$OUTDIR/$tag.log"
  if [ "$rc" -ne 0 ]; then
    fail "t$t: rgatk exit $rc, see $OUTDIR/$tag.log"
    continue
  fi
  split_vcf "$OUTDIR/$tag.vcf.gz" "$OUTDIR/$tag" || { fail "t$t: cannot read its VCF"; continue; }
  notes=$(grep -c '^##rgatkNote=' "$OUTDIR/$tag.header")
  verbatim=$(grep -cxF -- "$NOTE" "$OUTDIR/$tag.header")
  warnings=$(grep -cF -- "$WARNING" "$OUTDIR/$tag.log")
  nrec=$(wc -l <"$OUTDIR/$tag.records" | tr -d ' ')
  echo "t$t: $nrec records, $notes note line(s) ($verbatim verbatim), $warnings warning(s); $(timing "$OUTDIR/$tag.log")"
  [ "$nrec" -gt 0 ] || fail "t$t: the ploidy-1 VCF has no records"
  [ "$notes" = 1 ] && [ "$verbatim" = 1 ] || fail "t$t: not exactly one note line, verbatim"
  [ "$warnings" = 1 ] || fail "t$t: not exactly one warning on stderr"
  if [ -n "$first" ]; then
    for kind in header records; do
      cmp -s "$OUTDIR/$first.$kind" "$OUTDIR/$tag.$kind" || fail "t$t: $kind differ from $first's"
    done
  else
    first="$tag"
  fi
done
[ -n "$first" ] || { echo "no ploidy-1 run succeeded"; echo "GATE FAIL"; exit 1; }

echo "== 2. rgatk-hc-regions -O with --flow-filter-digest-out (one thread), ploidy 1 and 2"
for p in 1 2; do
  tag="digest.p$p"
  scripts/lib/time-l target/release/rgatk-hc-regions -R "$REF" -I "$IN" -L "$L" --sample-ploidy "$p" \
    --flow-mode ADVANCED -O "$OUTDIR/$tag.vcf" --flow-filter-digest-out "$OUTDIR/$tag.tsv" --threads 1 \
    </dev/null >"$OUTDIR/$tag.log" 2>&1
  rc=$?
  echo "exit=$rc" >>"$OUTDIR/$tag.log"
  if [ "$rc" -ne 0 ]; then
    fail "p$p digest run: exit $rc, see $OUTDIR/$tag.log"
    continue
  fi
  split_vcf "$OUTDIR/$tag.vcf" "$OUTDIR/$tag" || { fail "p$p digest run: cannot read its VCF"; continue; }
  echo "p$p: $(wc -l <"$OUTDIR/$tag.tsv" | tr -d ' ') digest rows, $(wc -l <"$OUTDIR/$tag.records" | tr -d ' ') records; $(timing "$OUTDIR/$tag.log")"
done
if [ -f "$OUTDIR/digest.p1.records" ]; then
  if cmp -s "$OUTDIR/digest.p1.records" "$OUTDIR/$first.records"; then
    echo "p1 digest run: records identical to $first's"
  else
    fail "p1 digest run: records differ from $first's"
  fi
fi
if [ -f "$OUTDIR/digest.p2.records" ]; then
  if [ "$(md5_of "$OUTDIR/digest.p2.records")" = "$P2_PIN" ]; then
    echo "p2 digest run: record md5 is GATK's pinned ug10mb one"
  else
    fail "p2 digest run: record md5 is not GATK's pinned $P2_PIN"
  fi
fi

echo "== 3. filter equivalence on regions with equal reads"
if [ -f "$OUTDIR/digest.p1.tsv" ] && [ -f "$OUTDIR/digest.p2.tsv" ]; then
  join_out=$(awk -F'\t' '
    NR == FNR { k = $1 FS $2 FS $3; r[k] = $4; o[k] = $5 FS $6 FS $7; n2++; next }
    { n1++; k = $1 FS $2 FS $3
      if ((k in r) && r[k] == $4) { c++; if (o[k] != $5 FS $6 FS $7) bad++ } }
    END { printf "%d %d %d %d\n", n1, n2, c, bad }' "$OUTDIR/digest.p2.tsv" "$OUTDIR/digest.p1.tsv")
  read -r n1 n2 compared differ <<<"$join_out"
  echo "digest regions: p1 $n1, p2 $n2; compared (same span and reads) $(pct "$compared" "$n1") of p1's; filter outcomes differ: $differ"
  [ "$compared" -gt 0 ] || fail "no region compared"
  [ "$differ" = 0 ] || fail "$differ compared regions differ in haplotypes, suspicious or filtered"
else
  fail "no digests"
fi

echo "== 4. haploid record checks (cargo test --ignored)"
FLOW_P1_VCF="$ROOT/$OUTDIR/digest.p1.vcf" FLOW_P2_VCF="$ROOT/$OUTDIR/digest.p2.vcf" \
  FLOW_P1_DIGEST="$ROOT/$OUTDIR/digest.p1.tsv" FLOW_P2_DIGEST="$ROOT/$OUTDIR/digest.p2.tsv" \
  cargo test --release -q -p rgatk-hc --test flow_ploidy1 -- --ignored --nocapture \
  flow_ploidy1_real_data_checks >"$OUTDIR/checks.log" 2>&1
rc=$?
grep '^flow_ploidy1: ' "$OUTDIR/checks.log" || fail "no summary line from the haploid record checks, see $OUTDIR/checks.log"
[ "$rc" = 0 ] || fail "haploid record checks failed (exit $rc), see $OUTDIR/checks.log"

echo "== 5. reported, not gated"
# p2 hom-alt sites (GT a/a, a > 0) and whether ploidy 1 has an alt GT at the same CHROM and POS
awk -F'\t' '
  NR == FNR { split($10, s, ":"); g = s[1]; gsub(/\|/, "/", g); n = split(g, a, "/")
    if (n == 2 && a[1] == a[2] && a[1] != "0" && a[1] != ".") hom[$1 FS $2] = 1; next }
  { split($10, s, ":"); if (s[1] != "0" && s[1] != ".") alt[$1 FS $2] = 1 }
  END { for (k in hom) { h++; if (k in alt) m++ }
    printf "p2 hom-alt sites alt at p1: %d of %d (%s)\n", m, h, h ? sprintf("%.2f%%", 100 * m / h) : "n/a" }' \
  "$OUTDIR/digest.p2.records" "$OUTDIR/$first.records"
if [ -f "$NOFILTER" ]; then
  split_vcf "$NOFILTER" "$OUTDIR/nofilter" || true
  if [ "$(md5_of "$OUTDIR/nofilter.records")" = "$NOFILTER_PIN" ]; then
    awk -F'\t' -v c="$SLICE_CHROM" -v s="$SLICE_START" -v e="$SLICE_END" '
      NR == FNR { if ($1 == c && $2 >= s && $2 <= e) have[$1 FS $2 FS $4 FS $5] = 1; next }
      { n++; if (!(($1 FS $2 FS $4 FS $5) in have)) miss++ }
      END { printf "ploidy1-nofilter records the ploidy-1 run lacks within its slice: %d of %d\n", miss, n }' \
      "$OUTDIR/$first.records" "$OUTDIR/nofilter.records"
  else
    echo "ploidy1-nofilter: GATK's record md5 is not the pinned $NOFILTER_PIN; not reported"
  fi
else
  echo "ploidy1-nofilter: $NOFILTER missing; not reported"
fi

if [ "$failed" = 0 ]; then
  echo "GATE PASS"
  exit 0
fi
echo "GATE FAIL"
exit 1
