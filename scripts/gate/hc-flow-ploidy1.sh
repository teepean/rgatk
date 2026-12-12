#!/usr/bin/env bash
# HaplotypeCaller --flow-mode ADVANCED at --sample-ploidy 1 with allele filtering on real data.
#   scripts/gate/hc-flow-ploidy1.sh             (VCF, the default)
#   MODE=gvcf scripts/gate/hc-flow-ploidy1.sh   (-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60, the
#                                                wgsextract-cli bands; plan 3c-2)
#
# GATK 4.6.2.0 stops there (AlleleFilteringHC reads PL[2]); rgatk runs the filtering's RPL
# genotyping at ploidy 2 and everything else at ploidy 1, and writes its
# ##rgatkNote=<ID=FlowModePloidy1,...> header line. With no GATK truth, this gate checks it
# indirectly on ug10mb (the inputs of scripts/gate/hc-flow.sh's ug10mb case:
# data/ug_chr20_10mb.sorted.bam, -L data/hc/regions/ug10mb/regions.bed, reference
# data/hc/regions/ref38/ref.fasta). Runs from the repository root; everything is written to
# OUTDIR (git-ignored: real data stays in data/): data/hc/flow/ploidy1/ for VCF,
# data/hc/flow/ploidy1.gvcf/ for MODE=gvcf. Below, EXT is vcf (VCF) or g.vcf (MODE=gvcf), and
# MODE=gvcf adds `-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60` after --sample-ploidy in steps 1-2.
# No GATK HaplotypeCaller run; MODE=gvcf runs GATK GenotypeGVCFs in step 5 (through ggvcf.sh).
#
#   1. target/release/rgatk HaplotypeCaller --sample-ploidy 1 --flow-mode ADVANCED at
#      --RGATK_THREADS 1, 2, 3, 8 and 10 (THREADS), -O OUTDIR/rgatk.t<N>.EXT.gz, log
#      rgatk.t<N>.log: the record lines (and the header lines without ##GATKCommandLine) are
#      cmp-identical across thread counts, each output has at least one record, each header has
#      exactly one ##rgatkNote line (the note, verbatim), and each log has the note's warning once.
#   2. target/release/rgatk-hc-regions -O OUTDIR/digest.p<P>.EXT --flow-filter-digest-out
#      OUTDIR/digest.p<P>.tsv --threads 1 at --sample-ploidy 1 and 2 (the digest is computed in the
#      run's observer, before each region's stage; the tool needs one thread for it). The p1 run's
#      records must equal step 1's, and the p2 run's record md5 must be GATK's pinned one
#      (VCF: ug10mb's e894f2d1ace52f2df999121e1afbf170; MODE=gvcf: ug10mb.gvcf's
#      d314c96ec9089f5a43e1e9f4efc03d24, both from scripts/gate/hc-flow.sh): the observer changes
#      no output.
#   3. The digests joined on regions (contig, start, end) with equal `reads`: every such row must
#      agree on `haplotypes`, `suspicious` and `filtered`. Prints the share of ploidy-1 regions
#      compared. MODE=gvcf: a GVCF run draws random numbers only for the downsampler, so the read
#      sets are the same at both ploidies and the share must be 100.00% (VCF: QD's fix-up draws
#      share the generator, so it is reported only).
#   4. cargo test --release -p rgatk-hc --test flow_ploidy1 -- --ignored with the step 2 outputs:
#      VCF: flow_ploidy1_real_data_checks with FLOW_P1_VCF, FLOW_P2_VCF, FLOW_P1_DIGEST,
#      FLOW_P2_DIGEST (`haploid_record_checks`); MODE=gvcf: flow_ploidy1_gvcf_real_data_checks
#      with FLOW_P1_GVCF, FLOW_P2_GVCF, FLOW_P1_GVCF_DIGEST, FLOW_P2_GVCF_DIGEST
#      (`haploid_gvcf_record_checks`). Its output goes to OUTDIR/checks.log; its summary line is
#      printed, and a missing summary line is a failure.
#   5. MODE=gvcf only: scripts/gate/ggvcf.sh flow.ploidy1.gvcf (GATK and rgatk GenotypeGVCFs on
#      OUTDIR/rgatk.t1.g.vcf.gz, threads 1 and 10; log OUTDIR/ggvcf.log): every run GATE PASS,
#      and the note exactly once in GATK's output and in each of rgatk's.
#   6. Reported, not gated: the share of the ploidy-2 hom-alt sites that are alt at ploidy 1, and
#      the records (CHROM, POS, REF, ALT; in a gVCF its variant records) GATK's ploidy1-nofilter
#      run has and the ploidy-1 run lacks within its slice, chr20:5000000-5500000 (VCF:
#      data/hc/flow/ploidy1-nofilter/gatk.vcf.gz, pinned record md5
#      074f820067407c111a1260b2e32c8bae; MODE=gvcf: data/hc/flow/ploidy1-nofilter.gvcf/gatk.g.vcf.gz,
#      ddb33319f2926ea5cde15f4cddb628fc).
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
MODE="${MODE:-vcf}"
case "$MODE" in
  vcf)
    OUTDIR=data/hc/flow/ploidy1
    EXT=vcf
    ERC=()
    P2_PIN=e894f2d1ace52f2df999121e1afbf170
    NOFILTER=data/hc/flow/ploidy1-nofilter/gatk.vcf.gz
    NOFILTER_PIN=074f820067407c111a1260b2e32c8bae
    CHECKS=flow_ploidy1_real_data_checks
    SUMMARY='^flow_ploidy1: '
    ;;
  gvcf)
    OUTDIR=data/hc/flow/ploidy1.gvcf
    EXT=g.vcf
    ERC=(-ERC GVCF -GQB 10 -GQB 20 -GQB 30 -GQB 60)
    P2_PIN=d314c96ec9089f5a43e1e9f4efc03d24
    NOFILTER=data/hc/flow/ploidy1-nofilter.gvcf/gatk.g.vcf.gz
    NOFILTER_PIN=ddb33319f2926ea5cde15f4cddb628fc
    CHECKS=flow_ploidy1_gvcf_real_data_checks
    SUMMARY='^flow_ploidy1_gvcf: '
    ;;
  *)
    echo "MODE must be vcf or gvcf, not $MODE" >&2
    exit 2
    ;;
esac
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

echo "== 1. rgatk HaplotypeCaller --sample-ploidy 1 ($MODE), threads: $THREADS"
first=""
for t in $THREADS; do
  tag="rgatk.t$t"
  scripts/lib/time-l target/release/rgatk HaplotypeCaller -R "$REF" -I "$IN" --sample-ploidy 1 \
    "${ERC[@]+"${ERC[@]}"}" -L "$L" --flow-mode ADVANCED -O "$OUTDIR/$tag.$EXT.gz" --RGATK_THREADS "$t" \
    </dev/null >"$OUTDIR/$tag.log" 2>&1
  rc=$?
  echo "exit=$rc" >>"$OUTDIR/$tag.log"
  if [ "$rc" -ne 0 ]; then
    fail "t$t: rgatk exit $rc, see $OUTDIR/$tag.log"
    continue
  fi
  split_vcf "$OUTDIR/$tag.$EXT.gz" "$OUTDIR/$tag" || { fail "t$t: cannot read its output"; continue; }
  notes=$(grep -c '^##rgatkNote=' "$OUTDIR/$tag.header")
  verbatim=$(grep -cxF -- "$NOTE" "$OUTDIR/$tag.header")
  warnings=$(grep -cF -- "$WARNING" "$OUTDIR/$tag.log")
  nrec=$(wc -l <"$OUTDIR/$tag.records" | tr -d ' ')
  echo "t$t: $nrec records, $notes note line(s) ($verbatim verbatim), $warnings warning(s); $(timing "$OUTDIR/$tag.log")"
  [ "$nrec" -gt 0 ] || fail "t$t: the ploidy-1 output has no records"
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
    "${ERC[@]+"${ERC[@]}"}" --flow-mode ADVANCED -O "$OUTDIR/$tag.$EXT" \
    --flow-filter-digest-out "$OUTDIR/$tag.tsv" --threads 1 </dev/null >"$OUTDIR/$tag.log" 2>&1
  rc=$?
  echo "exit=$rc" >>"$OUTDIR/$tag.log"
  if [ "$rc" -ne 0 ]; then
    fail "p$p digest run: exit $rc, see $OUTDIR/$tag.log"
    continue
  fi
  split_vcf "$OUTDIR/$tag.$EXT" "$OUTDIR/$tag" || { fail "p$p digest run: cannot read its output"; continue; }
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
    echo "p2 digest run: record md5 is GATK's pinned one ($P2_PIN)"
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
  # GVCF mode: only the downsampler draws, so every ploidy-1 region has its ploidy-2 twin
  [ "$MODE" = vcf ] || [ "$compared" = "$n1" ] || fail "MODE=$MODE: not every ploidy-1 region compared"
  [ "$differ" = 0 ] || fail "$differ compared regions differ in haplotypes, suspicious or filtered"
else
  fail "no digests"
fi

echo "== 4. haploid record checks (cargo test --ignored $CHECKS)"
P1_OUT="$ROOT/$OUTDIR/digest.p1.$EXT" P2_OUT="$ROOT/$OUTDIR/digest.p2.$EXT"
P1_TSV="$ROOT/$OUTDIR/digest.p1.tsv" P2_TSV="$ROOT/$OUTDIR/digest.p2.tsv"
FLOW_P1_VCF="$P1_OUT" FLOW_P2_VCF="$P2_OUT" FLOW_P1_DIGEST="$P1_TSV" FLOW_P2_DIGEST="$P2_TSV" \
  FLOW_P1_GVCF="$P1_OUT" FLOW_P2_GVCF="$P2_OUT" FLOW_P1_GVCF_DIGEST="$P1_TSV" FLOW_P2_GVCF_DIGEST="$P2_TSV" \
  cargo test --release -q -p rgatk-hc --test flow_ploidy1 -- --ignored --nocapture --exact \
  "$CHECKS" >"$OUTDIR/checks.log" 2>&1
rc=$?
grep "$SUMMARY" "$OUTDIR/checks.log" || fail "no summary line from the haploid record checks, see $OUTDIR/checks.log"
[ "$rc" = 0 ] || fail "haploid record checks failed (exit $rc), see $OUTDIR/checks.log"

if [ "$MODE" = gvcf ]; then
  echo "== 5. GenotypeGVCFs on rgatk's ploidy-1 gVCF (scripts/gate/ggvcf.sh flow.ploidy1.gvcf)"
  if [ -f "$OUTDIR/$first.$EXT.gz" ] && [ "$first" = rgatk.t1 ]; then
    scripts/gate/ggvcf.sh flow.ploidy1.gvcf >"$OUTDIR/ggvcf.log" 2>&1
    rc=$?
    grep -E '^(GATK *:|rgatk:|header:|records:|GATE |THREAD |NOT READY|ALL GATES|SOME GATES)' "$OUTDIR/ggvcf.log"
    [ "$rc" = 0 ] || fail "ggvcf.sh flow.ploidy1.gvcf: exit $rc, see $OUTDIR/ggvcf.log"
    passes=$(grep -c '^GATE PASS (flow.ploidy1.gvcf, ' "$OUTDIR/ggvcf.log")
    [ "$passes" = 2 ] || fail "ggvcf.sh flow.ploidy1.gvcf: $passes GATE PASS lines, not 2"
    G=data/ggvcf/flow.ploidy1.gvcf
    for f in "$G/gatk.vcf.gz" "$G/rgatk.t1.vcf.gz" "$G/rgatk.t10.vcf.gz"; do
      if [ -f "$f" ]; then
        n=$(gzip -dc "$f" | grep -cxF -- "$NOTE")
        echo "$f: the note $n time(s)"
        [ "$n" = 1 ] || fail "$f: the note $n times, not once"
      else
        fail "$f: missing"
      fi
    done
  else
    fail "no rgatk.t1 gVCF for GenotypeGVCFs (THREADS must start with 1)"
  fi
fi

echo "== $([ "$MODE" = gvcf ] && echo 6 || echo 5). reported, not gated"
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
    awk -F'\t' -v c="$SLICE_CHROM" -v s="$SLICE_START" -v e="$SLICE_END" -v g="$([ "$MODE" = gvcf ] && echo 1 || echo 0)" '
      NR == FNR { if ($1 == c && $2 >= s && $2 <= e) have[$1 FS $2 FS $4 FS $5] = 1; next }
      $8 ~ /^END=/ { next }
      { n++; if (!(($1 FS $2 FS $4 FS $5) in have)) miss++ }
      END { printf "ploidy1-nofilter %s the ploidy-1 run lacks within its slice: %d of %d\n", g ? "variant records" : "records", miss, n }' \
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
