#!/usr/bin/env bash
# Differential corpus: every SAM/BAM/CRAM in the htslib, samtools and bcftools test suites, run
# under GATK 4.6.2.0 (scripts/oracle/gatk) and rgatk (target/release/rgatk) with the same
# command line, outputs compared.
#
#   scripts/oracle/hts-corpus.sh
#
# Environment:
#   HTS_REPOS    clones of htslib, samtools, bcftools (default /Users/teemu/sorsa/hts-test-repos)
#   CORPUS_DIR   scratch directory (default data/hc/corpus, git-ignored)
#   HTS_BIN      directory holding samtools and htsfile
#                (default /Users/teemu/sorsa/wgsextract-cli/.pixi/envs/default/bin)
#   CASES        cases to run (default "md mdflow hc hcgvcf ggvcf hcflow")
#   ONLY         run only inputs whose label contains this string (summary keeps older verdicts)
#   PREPARE_ONLY 1: build references, input variants and the manifest, run nothing
#   GATK_XMX     GATK heap (default 4g)
#
# Inputs. Each source file is copied to CORPUS_DIR/inputs/<id>/in.<ext> ('#' in the test file
# names is not safe in GATK paths), with any index the repo ships beside it. Extra variants:
#   [bam]        each SAM converted to BAM with `samtools view -b` (record order kept);
#   [cramX]      each htslib/test/<ref>#*.sam as CRAM 2.1, 3.0 and 3.1 against <ref>.fa (what
#                htslib's test.pl does; this samtools cannot write CRAM 4.0);
#   [+rg]        HaplotypeCaller only: a sorted, referenced BAM/CRAM variant with no @RG SM gets a
#                copy with `samtools addreplacerg -r ID:corpus -r SM:corpus -m overwrite_all`
#                (same format and CRAM version).
# References: every *.fa / *.fasta in the repos is copied to CORPUS_DIR/refs/<id>/ref.fa with a
# samtools .fai and .dict. An input's reference is the FASTA holding all its @SQ names with equal
# LN (and M5 when both have one), preferring one in the input's directory, then one whose name
# prefixes the input's (htslib's "<ref>#name.sam"), then the one with fewest extra contigs.
#
# Cases (the same arguments for both tools; outputs in runs/<case>/<id>/{gatk,rgatk}/):
#   md       MarkDuplicates -I in -O out.bam -M metrics.txt [-R ref for CRAM]   (every input)
#   mdflow   md plus wgsextract-cli's flags: --VALIDATION_STRINGENCY SILENT --FLOW_MODE true
#            --FLOW_USE_END_IN_UNPAIRED_READS true --FLOW_USE_UNPAIRED_CLIPPED_END true
#            --FLOW_UNPAIRED_END_UNCERTAINTY 0 (rgatk implements MarkDuplicates in flow mode only)
#   hc       HaplotypeCaller -R ref -I in -O out.vcf.gz --sample-ploidy 2   (BAM/CRAM that
#            `samtools index` accepts, i.e. coordinate sorted, with a reference)
#   hcgvcf   hc with -ERC GVCF, -O out.g.vcf.gz
#   ggvcf    GenotypeGVCFs -R ref -V <that tool's own out.g.vcf.gz> -O out.vcf.gz
#   hcflow   hc with --flow-mode ADVANCED, only for inputs whose reads carry Ultima tp tags
#
# Expectation (column `expect`): `expect_fail` for the inputs the test drivers run with an
# expected failure (samtools test.pl want_fail / expect_fail, htslib .tst `N`/`F` lines), see
# expect_of; derived variants inherit their source file's tag; every other input is `valid`.
#
# Verdicts: SAME, DIFF_OUTPUT (records, then headers, then metrics), DIFF_EXIT (one tool exits 0,
# the other not), BOTH_FAIL (the first error line of each in the detail), SKIP (reason).
# Compared: BAM records (`samtools view --no-PG`), the BAM header without MarkDuplicates' own
# @PG line, metrics without '#' lines; VCF records, the VCF header without ##GATKCommandLine.
# Summary: CORPUS_DIR/summary.tsv (case, tool, input, expect, gatk_exit, rgatk_exit, verdict,
# detail), one row per (case, input variant): a source file counts once per variant it yields.
# Totals on stdout, by case and verdict and by expectation. Rerunning reuses every finished GATK run whose command line is unchanged
# (runs/<case>/<id>/gatk/{cmd,exit}); rgatk always reruns. Nothing is deleted: superseded
# outputs are renamed to *.stale before a rerun. Run only one instance at a time (one GATK JVM).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
REPOS="${HTS_REPOS:-/Users/teemu/sorsa/hts-test-repos}"
SCR="${CORPUS_DIR:-$ROOT/data/hc/corpus}"
HTS_BIN="${HTS_BIN:-/Users/teemu/sorsa/wgsextract-cli/.pixi/envs/default/bin}"
SAMTOOLS="$HTS_BIN/samtools"
HTSFILE="$HTS_BIN/htsfile"
RGATK="${RGATK:-$ROOT/target/release/rgatk}"
GATK="$ROOT/scripts/oracle/gatk"
CASES="${CASES:-md mdflow hc hcgvcf ggvcf hcflow}"
ONLY="${ONLY:-}"
export GATK_XMX="${GATK_XMX:-4g}"
# @RG DT is rewritten in the local zone by both tools; any fixed zone will do.
export TZ=America/St_Johns
# Never let htslib fetch a CRAM reference from the network.
mkdir -p "$SCR/refs" "$SCR/inputs" "$SCR/runs" "$SCR/no-ref-download" || exit 1
export REF_PATH="$SCR/no-ref-download/%2s/%2s/%s"
export REF_CACHE="$REF_PATH"
CAT="$SCR/refs/catalog.tsv"
MANIFEST="$SCR/inputs/manifest.tsv"
SUMMARY="$SCR/summary.tsv"
FLOW_ARGS=(--VALIDATION_STRINGENCY SILENT --FLOW_MODE true --FLOW_USE_END_IN_UNPAIRED_READS true
  --FLOW_USE_UNPAIRED_CLIPPED_END true --FLOW_UNPAIRED_END_UNCERTAINTY 0)

for t in "$SAMTOOLS" "$HTSFILE" "$RGATK" "$GATK"; do
  [ -x "$t" ] || { echo "missing executable: $t" >&2; exit 1; }
done

# expect_of LABEL: expect_fail or valid, from the label's source file (the part before " [").
# Sources: samtools test/test.pl test_quickcheck (want_fail unless the name has ".ok.";
# 10.quickcheck.notargets.bam only fails for lack of targets and passes `quickcheck -u`, so it
# is valid); test_markdup lines 3878-3881 and test_fixmate line 3690 (expect_fail: samtools
# markdup refuses name order, bad order, missing MC/MS; fixmate refuses coordinate order);
# test_stats lines 3493-3495 (expect_fail: malformed barcodes); htslib
# test/base_mods/base-mods.tst lines 58-63 (`N`: non-zero exit expected). bcftools test.pl
# marks no alignment input as failing. want_fail tests whose failure comes from the options
# (samtools index/sort argument errors, addreplacerg -R of a missing ID) leave the file valid.
expect_of() {
  case "${1%% \[*}" in
    samtools/test/quickcheck/1.quickcheck.badeof.bam | \
      samtools/test/quickcheck/2.quickcheck.badheader.bam | \
      samtools/test/quickcheck/5.quickcheck.scramble30.truncated.cram | \
      samtools/test/quickcheck/8.quickcheck.cram21.truncated.cram | \
      samtools/test/quickcheck/9.quickcheck.cram30.truncated.cram | \
      samtools/test/markdup/1_name_sort.sam | samtools/test/markdup/2_bad_order.sam | \
      samtools/test/markdup/3_missing_mc.sam | samtools/test/markdup/4_missing_ms.sam | \
      samtools/test/fixmate/1_coord_sort.sam | \
      samtools/test/stat/13_barcodes_fail_bc_length.sam | \
      samtools/test/stat/13_barcodes_fail_hyphen.sam | \
      samtools/test/stat/13_barcodes_fail_qt_length.sam | \
      htslib/test/base_mods/MM-MNf1.sam | htslib/test/base_mods/MM-MNf2.sam | \
      htslib/test/base_mods/MM-bounds+.sam | htslib/test/base_mods/MM-bounds-.sam)
      echo expect_fail ;;
    *) echo valid ;;
  esac
}

san() { printf '%s' "$1" | sed -e 's#/#__#g' -e 's/#/-H-/g'; }
# fresh OUT SRC: OUT exists and is newer than SRC
fresh() { [ -s "$1" ] && [ "$1" -nt "$2" ]; }
oneline() { tr '\t\r' '  ' | cut -c1-220; }

# ---------------------------------------------------------------- references
build_refs() {
  : >"$CAT.tmp"
  find "$REPOS" -type f \( -name '*.fa' -o -name '*.fasta' \) | LC_ALL=C sort >"$SCR/refs/list.txt"
  while IFS= read -r fa; do
    local rel="${fa#"$REPOS"/}" rid d
    rid="$(san "$rel")"
    d="$SCR/refs/$rid"
    mkdir -p "$d"
    cmp -s "$fa" "$d/ref.fa" || cp "$fa" "$d/ref.fa"
    if ! fresh "$d/ref.fa.fai" "$d/ref.fa" || ! fresh "$d/ref.dict" "$d/ref.fa"; then
      if "$SAMTOOLS" faidx "$d/ref.fa" >"$d/prep.log" 2>&1 &&
        "$SAMTOOLS" dict -o "$d/ref.dict" "$d/ref.fa" >>"$d/prep.log" 2>&1; then
        echo ok >"$d/state"
      else
        echo bad >"$d/state"
      fi
    fi
    [ "$(cat "$d/state" 2>/dev/null)" = ok ] || continue
    awk -F'\t' -v rid="$rid" -v rel="$rel" '/^@SQ/ { sn = ""; ln = ""; m5 = ""
        for (i = 2; i <= NF; i++) {
          if ($i ~ /^SN:/) sn = substr($i, 4); else if ($i ~ /^LN:/) ln = substr($i, 4)
          else if ($i ~ /^M5:/) m5 = substr($i, 4) }
        print rid "\t" rel "\t" sn "\t" ln "\t" m5 }' "$d/ref.dict" >>"$CAT.tmp"
  done <"$SCR/refs/list.txt"
  mv -f "$CAT.tmp" "$CAT"
}

# ref_match HEADER REL: the best reference id for a header's @SQ lines, or nothing
ref_match() {
  awk -F'\t' -v inrel="$2" '
    FNR == NR { k = $1 SUBSEP $3; LN[k] = $4; M5[k] = tolower($5); NC[$1]++; RREL[$1] = $2; next }
    /^@SQ/ { sn = ""; ln = ""; m5 = ""
      for (i = 2; i <= NF; i++) {
        if ($i ~ /^SN:/) sn = substr($i, 4); else if ($i ~ /^LN:/) ln = substr($i, 4)
        else if ($i ~ /^M5:/) m5 = tolower(substr($i, 4)) }
      n++; S[n] = sn; L[n] = ln; M[n] = m5 }
    END {
      if (n == 0) exit
      indir = inrel; sub(/[^\/]*$/, "", indir); inbase = inrel; sub(/.*\//, "", inbase)
      best = ""; bs = -1
      for (r in NC) {
        ok = 1
        for (i = 1; i <= n; i++) {
          k = r SUBSEP S[i]
          if (!(k in LN) || LN[k] != L[i] || (M[i] != "" && M5[k] != "" && M5[k] != M[i])) { ok = 0; break }
        }
        if (!ok) continue
        rd = RREL[r]; sub(/[^\/]*$/, "", rd); rb = RREL[r]; sub(/.*\//, "", rb); sub(/\.(fa|fasta)$/, "", rb)
        s = 0
        if (rd == indir) s += 100000
        if (index(inbase, rb "#") == 1 || index(inbase, rb ".") == 1) s += 10000
        extra = NC[r] - n; if (extra > 9999) extra = 9999
        s += 9999 - extra
        if (s > bs || (s == bs && r < best)) { bs = s; best = r }
      }
      if (best != "") { print best "\texact"; exit }
      # no exact match: a FASTA in the same directory as the input (or named as its prefix) sharing the most
      # @SQ names (the bcftools/samtools mpileup tests use a 4.2 kb piece of chr17 as "17")
      for (r in NC) {
        rd = RREL[r]; sub(/[^\/]*$/, "", rd); rb = RREL[r]; sub(/.*\//, "", rb); sub(/\.(fa|fasta)$/, "", rb)
        pre = (index(inbase, rb "#") == 1 || index(inbase, rb ".") == 1)
        if (rd != indir && !pre) continue
        common = 0
        for (i = 1; i <= n; i++) if ((r SUBSEP S[i]) in LN) common++
        if (common == 0) continue
        s = common * 100 + pre * 10
        if (s > bs || (s == bs && r < best)) { bs = s; best = r }
      }
      if (best != "") print best "\tnames"
    }' "$CAT" "$1"
}

# ---------------------------------------------------------------- inputs
# prep_variant VID LABEL FMT FILE SRCREL KIND: header, reference, sortedness, index; appends to
# the manifest: vid label fmt file ref sorted sm ultima kind cramver refmode.
# KIND: both (MarkDuplicates and HaplotypeCaller), hc (HaplotypeCaller; may get a [+rg] copy),
# hcfinal (HaplotypeCaller, no further copies).
prep_variant() {
  local vid="$1" label="$2" fmt="$3" f="$4" srcrel="$5" kind="$6"
  local d ref=- refmode=- m sorted=no sm=no ultima=no ix cramver=-
  d="$(dirname "$f")"
  if ! "$SAMTOOLS" view -H "$f" >"$d/header.sam" 2>"$d/header.err"; then
    case "$f" in
      *.sam) grep '^@' "$f" >"$d/header.sam" 2>/dev/null ;;
      *.gz) gzip -dc "$f" 2>/dev/null | grep '^@' >"$d/header.sam" ;;
      *) : >"$d/header.sam" ;;
    esac
  fi
  m="$(ref_match "$d/header.sam" "$srcrel")"
  if [ -n "$m" ]; then
    ref="${m%%	*}"
    refmode="${m##*	}"
  fi
  grep -q '^@RG.*	SM:' "$d/header.sam" && sm=yes
  if [ "$fmt" = cram ]; then
    cramver="$("$HTSFILE" "$f" 2>/dev/null | sed -n 's/.*CRAM version \([0-9.]*\).*/\1/p')"
    [ -n "$cramver" ] || cramver=-
  fi
  if [ "$fmt" = bam ] || [ "$fmt" = cram ]; then
    ix=bai
    [ "$fmt" = cram ] && ix=crai
    if "$SAMTOOLS" index -o "$d/sortcheck.$ix" "$f" >"$d/index.log" 2>&1; then
      sorted=yes
    elif [ "$fmt" = bam ] && "$SAMTOOLS" index -c -o "$d/sortcheck.csi" "$f" >>"$d/index.log" 2>&1; then
      sorted=yes
      ix=csi
    fi
    if [ "$sorted" = yes ] && [ ! -e "$f.bai" ] && [ ! -e "$f.csi" ] && [ ! -e "$f.crai" ] &&
      [ ! -e "${f%.*}.bai" ]; then
      cp "$d/sortcheck.$ix" "$f.$ix"
    fi
    if [ "$ref" != - ]; then
      if "$SAMTOOLS" view -T "$SCR/refs/$ref/ref.fa" "$f" 2>/dev/null |
        awk -F'\t' '{ for (i = 12; i <= NF; i++) if ($i ~ /^tp:B:/) { found = 1; exit } }
          END { exit !found }'; then
        ultima=yes
      fi
    fi
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$vid" "$label" "$fmt" "$f" "$ref" "$sorted" \
    "$sm" "$ultima" "$kind" "$cramver" "$refmode" >>"$MANIFEST.tmp"
  # [refhdr] copy for HaplotypeCaller: the @SQ lines replaced by the reference's, when the
  # reference matches by name only and every read lies on one of its contigs
  if [ "$kind" = both ] && [ "$refmode" = names ] && [ "$sorted" = yes ] &&
    { [ "$fmt" = bam ] || [ "$fmt" = cram ]; }; then
    local hd="$SCR/inputs/$vid.refhdr" dict="$SCR/refs/$ref/ref.dict"
    mkdir -p "$hd"
    if fresh "$hd/in.bam" "$f" || {
      "$SAMTOOLS" view -T "$SCR/refs/$ref/ref.fa" "$f" 2>"$hd/prep.log" | awk -F'\t' -v dict="$dict" '
        BEGIN { while ((getline l < dict) > 0) if (l ~ /^@SQ/) { split(l, a, "\t")
            for (i in a) { if (a[i] ~ /^SN:/) sn = substr(a[i], 4); if (a[i] ~ /^LN:/) ln = substr(a[i], 4) }
            LN[sn] = ln } }
        { if ($3 != "*" && (!($3 in LN) || $4 + 0 > LN[$3] + 0)) bad = 1
          if ($7 != "*" && $7 != "=" && !($7 in LN)) bad = 1 }
        END { exit bad }' &&
        "$SAMTOOLS" view -h -T "$SCR/refs/$ref/ref.fa" "$f" 2>>"$hd/prep.log" | awk -v dict="$dict" '
          BEGIN { while ((getline l < dict) > 0) if (l ~ /^@SQ/) sq = sq l "\n" }
          /^@SQ/ { next }
          /^@/ { print; next }
          !done { printf "%s", sq; done = 1 }
          { print }
          END { if (!done) printf "%s", sq }' |
        "$SAMTOOLS" view -b -o "$hd/in.bam" - >>"$hd/prep.log" 2>&1
    }; then
      prep_variant "$vid.refhdr" "$label [refhdr]" bam "$hd/in.bam" "$srcrel" hc
    fi
  fi
  # +rg copy for HaplotypeCaller
  if [ "$kind" != hcfinal ] && [ "$sm" = no ] && [ "$sorted" = yes ] && [ "$ref" != - ]; then
    local rd="$SCR/inputs/$vid.rg" out ofmt
    mkdir -p "$rd"
    if [ "$fmt" = cram ] && [ "$cramver" != - ]; then
      out="$rd/in.cram"
      ofmt="cram,version=$cramver"
    else
      out="$rd/in.bam"
      ofmt=bam
    fi
    if fresh "$out" "$f" || "$SAMTOOLS" addreplacerg -r ID:corpus -r SM:corpus -m overwrite_all \
      --reference "$SCR/refs/$ref/ref.fa" -O "$ofmt" -o "$out" "$f" >"$rd/prep.log" 2>&1; then
      local of=bam
      [ "$ofmt" = bam ] || of=cram
      prep_variant "$vid.rg" "$label [+rg]" "$of" "$out" "$srcrel" hcfinal
    fi
  fi
}

build_inputs() {
  : >"$MANIFEST.tmp"
  find "$REPOS" -type f \( -name '*.sam' -o -name '*.bam' -o -name '*.cram' -o -name '*.sam.gz' \) |
    LC_ALL=C sort >"$SCR/inputs/list.txt"
  while IFS= read -r src; do
    local rel="${src#"$REPOS"/}" vid ext fmt d f
    vid="$(san "$rel")"
    case "$rel" in
      *.sam.gz) ext=sam.gz fmt=sam ;;
      *.sam) ext=sam fmt=sam ;;
      *.bam) ext=bam fmt=bam ;;
      *.cram) ext=cram fmt=cram ;;
      *) continue ;;
    esac
    d="$SCR/inputs/$vid"
    mkdir -p "$d"
    f="$d/in.$ext"
    cmp -s "$src" "$f" || cp "$src" "$f"
    local i
    for i in bai csi crai; do
      [ -e "$src.$i" ] && { cmp -s "$src.$i" "$f.$i" || cp "$src.$i" "$f.$i"; }
    done
    [ -e "${src%.*}.bai" ] && { cmp -s "${src%.*}.bai" "$f.bai" || cp "${src%.*}.bai" "$f.bai"; }
    prep_variant "$vid" "$rel" "$fmt" "$f" "$rel" both
    if [ "$fmt" = sam ]; then
      local bd="$SCR/inputs/$vid.v_bam"
      mkdir -p "$bd"
      if fresh "$bd/in.bam" "$f" || "$SAMTOOLS" view -b -o "$bd/in.bam" "$f" >"$bd/prep.log" 2>&1; then
        prep_variant "$vid.v_bam" "$rel [bam]" bam "$bd/in.bam" "$rel" both
      fi
    fi
    case "$rel" in
      htslib/test/*'#'*.sam)
        local base="${rel##*/}" r rid v cd
        r="${base%%#*}"
        rid="$(san "htslib/test/$r.fa")"
        if [ "$(cat "$SCR/refs/$rid/state" 2>/dev/null)" = ok ]; then
          for v in 2.1 3.0 3.1; do
            cd="$SCR/inputs/$vid.v_cram$v"
            mkdir -p "$cd"
            if fresh "$cd/in.cram" "$f" || "$SAMTOOLS" view -C -T "$SCR/refs/$rid/ref.fa" \
              -O "cram,version=$v" -o "$cd/in.cram" "$f" >"$cd/prep.log" 2>&1; then
              prep_variant "$vid.v_cram$v" "$rel [cram$v]" cram "$cd/in.cram" "$rel" both
            fi
          done
        fi
        ;;
    esac
  done <"$SCR/inputs/list.txt"
  mv -f "$MANIFEST.tmp" "$MANIFEST"
}

# ---------------------------------------------------------------- running
ARGS=()
subst_args() { # DIR ARG...: ARGS = ARG... with @OUT@ replaced by DIR, @SIDE@ by its last part
  local dir="$1" side="${1##*/}" a
  shift
  ARGS=()
  for a in "$@"; do
    a="${a//@OUT@/$dir}"
    ARGS+=("${a//@SIDE@/$side}")
  done
}
park() { # rename existing outputs before a rerun (no deletion)
  local p
  for p in "$@"; do [ -e "$p" ] && mv -f "$p" "$p.stale"; done
  return 0
}
gatk_msg() {
  local m
  # the user error, else the first exception line, else the first ERROR log line, else the last line
  m="$(grep -a -m1 'A USER ERROR has occurred' "$1" 2>/dev/null)"
  [ -n "$m" ] || m="$(grep -a -m1 -E '^[A-Za-z_$.]+(Exception|Error)(:|$)|Exception in thread|^Caused by' "$1" 2>/dev/null)"
  [ -n "$m" ] || m="$(grep -a -m1 -E '^[0-9:.]+ ERROR|^ERROR' "$1" 2>/dev/null)"
  [ -n "$m" ] || m="$(grep -a -v '^[[:space:]]*$' "$1" 2>/dev/null | tail -n 1)"
  printf '%s' "$m" | oneline
}
rgatk_msg() {
  local m
  # a panic: "panicked at <file>:<line>:<col>:" and its message on the next line
  m="$(grep -a -A1 -m1 'panicked at' "$1" 2>/dev/null | sed 's#at /[^ ]*/\(noodles[^/]*\)/#at \1/#' | tr '\n' ' ')"
  [ -n "$m" ] || m="$(grep -a -m1 -i 'error' "$1" 2>/dev/null)"
  [ -n "$m" ] || m="$(grep -a -v '^[[:space:]]*$' "$1" 2>/dev/null | head -n 1)"
  printf '%s' "$m" | oneline
}

# run_case CASE VID OUTPUTS -- ARG...  (ARG may contain @OUT@); sets GRC RRC
run_case() {
  local c="$1" vid="$2" outs="$3" o
  shift 4
  local rd="$SCR/runs/$c/$vid"
  mkdir -p "$rd/gatk" "$rd/rgatk"
  subst_args "$rd/gatk" "$@"
  local cmdline
  cmdline="$(printf '%s\n' "${ARGS[@]}")"
  if [ -f "$rd/gatk/exit" ] && [ -f "$rd/gatk/cmd" ] && [ "$(cat "$rd/gatk/cmd")" = "$cmdline" ]; then
    :
  else
    for o in $outs; do park "$rd/gatk/$o"; done
    "$GATK" "${ARGS[@]}" </dev/null >"$rd/gatk/log" 2>&1
    echo $? >"$rd/gatk/exit"
    printf '%s\n' "$cmdline" >"$rd/gatk/cmd"
  fi
  GRC="$(cat "$rd/gatk/exit")"
  subst_args "$rd/rgatk" "$@"
  for o in $outs; do park "$rd/rgatk/$o"; done
  "$RGATK" "${ARGS[@]}" </dev/null >"$rd/rgatk/log" 2>&1
  RRC=$?
  echo "$RRC" >"$rd/rgatk/exit"
  printf '%s\n' "${ARGS[@]}" >"$rd/rgatk/cmd"
}

# first_diff A B: "N vs M lines, first difference at line K"
first_diff() {
  local n1 n2 k
  n1="$(wc -l <"$1" | tr -d ' ')"
  n2="$(wc -l <"$2" | tr -d ' ')"
  k="$(cmp "$1" "$2" 2>&1 | sed -n -e 's/.*line \([0-9]*\).*/\1/p' -e 's/.*EOF on .* after .*line \([0-9]*\).*/\1/p' | head -n 1)"
  printf 'gatk %s vs rgatk %s lines, first difference at line %s' "$n1" "$n2" "${k:-?}"
}

bam_views() { # DIR: records, header (without the tool's own MarkDuplicates @PG line), metrics
  "$SAMTOOLS" view --no-PG "$1/out.bam" >"$1/records.txt" 2>"$1/view.err" || echo "samtools view failed" >>"$1/records.txt"
  # The tool's @PG differs by design (GATK: VN:Version:4.6.2.0 and its CL; rgatk: VN:rgatk ...);
  # @PG lines chained to it (PP:MarkDuplicates) are compared.
  "$SAMTOOLS" view --no-PG -H "$1/out.bam" 2>/dev/null |
    awk -F'\t' '!(/^@PG/ && /\tID:MarkDuplicates/ && /\tVN:(Version:4\.6\.2\.0|rgatk )/)' >"$1/header.txt"
  grep -v '^#' "$1/metrics.txt" >"$1/metrics.cmp" 2>/dev/null || true
}
vcf_views() { # DIR FILE
  gzip -dc "$1/$2" 2>/dev/null | grep -v '^#' >"$1/records.txt"
  gzip -dc "$1/$2" 2>/dev/null | grep '^#' | grep -v '^##GATKCommandLine' >"$1/header.txt"
  : >"$1/metrics.cmp"
}

# verdict CASE TOOL VID LABEL KIND(bam|vcf:<file>) [NOTE]
verdict() {
  local c="$1" tool="$2" vid="$3" label="$4" kind="$5" note="${6:-}" v det
  local rd="$SCR/runs/$c/$vid" g r
  g="$rd/gatk"
  r="$rd/rgatk"
  if [ "$GRC" = 0 ] && [ "$RRC" = 0 ]; then
    case "$kind" in
      bam) bam_views "$g"; bam_views "$r" ;;
      vcf:*) vcf_views "$g" "${kind#vcf:}"; vcf_views "$r" "${kind#vcf:}" ;;
    esac
    v=SAME
    det=""
    local part
    for part in records header metrics; do
      local fg="$g/$part.txt" fr="$r/$part.txt"
      [ "$part" = metrics ] && { fg="$g/metrics.cmp"; fr="$r/metrics.cmp"; }
      if ! cmp -s "$fg" "$fr"; then
        v=DIFF_OUTPUT
        det="$part: $(first_diff "$fg" "$fr")"
        diff "$fg" "$fr" | head -n 400 >"$rd/diff.$part.txt"
        break
      fi
    done
  elif [ "$GRC" != 0 ] && [ "$RRC" != 0 ]; then
    v=BOTH_FAIL
    det="gatk: $(gatk_msg "$g/log") | rgatk: $(rgatk_msg "$r/log")"
  elif [ "$GRC" != 0 ]; then
    v=DIFF_EXIT
    det="gatk fails: $(gatk_msg "$g/log")"
  else
    v=DIFF_EXIT
    det="rgatk fails: $(rgatk_msg "$r/log")"
  fi
  [ -n "$note" ] && det="$det ($note)"
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$c" "$tool" "$label" "$(expect_of "$label")" "$GRC" "$RRC" \
    "$v" "$det" >"$rd/verdict.tsv"
  echo "[$c] $label: $v${det:+ - $det}" | cut -c1-300
}
skip() { # CASE TOOL VID LABEL REASON
  local rd="$SCR/runs/$1/$3"
  mkdir -p "$rd"
  printf '%s\t%s\t%s\t%s\t-\t-\tSKIP\t%s\n' "$1" "$2" "$4" "$(expect_of "$4")" "$5" >"$rd/verdict.tsv"
}

hc_skip_reason() { # fmt sorted ref -> reason or empty
  if [ "$1" = sam ]; then echo "SAM input (HaplotypeCaller runs on its [bam] variant)"
  elif [ "$3" = - ]; then echo "no reference holds its @SQ lines"
  elif [ "$2" != yes ]; then echo "not coordinate-sorted (samtools index refuses it)"
  fi
}

run_all() {
  local c
  for c in $CASES; do
    echo "=== case $c"
    while IFS=$'\t' read -r vid label fmt f ref sorted sm ultima kind cramver refmode; do
      [ -n "$ONLY" ] && [[ "$label" != *"$ONLY"* ]] && continue
      local R="" why
      [ "$ref" != - ] && R="$SCR/refs/$ref/ref.fa"
      case "$c" in
        md | mdflow)
          [ "$kind" = both ] || continue
          local extra=()
          [ "$c" = mdflow ] && extra=("${FLOW_ARGS[@]}")
          if [ "$fmt" = cram ] && [ -n "$R" ]; then
            run_case "$c" "$vid" "out.bam metrics.txt" -- MarkDuplicates -I "$f" -R "$R" \
              -O @OUT@/out.bam -M @OUT@/metrics.txt "${extra[@]+"${extra[@]}"}"
          else
            run_case "$c" "$vid" "out.bam metrics.txt" -- MarkDuplicates -I "$f" \
              -O @OUT@/out.bam -M @OUT@/metrics.txt "${extra[@]+"${extra[@]}"}"
          fi
          verdict "$c" MarkDuplicates "$vid" "$label" bam
          ;;
        hc | hcgvcf | hcflow)
          why="$(hc_skip_reason "$fmt" "$sorted" "$ref")"
          if [ "$c" = hcflow ] && [ "$ultima" != yes ]; then continue; fi
          if [ -n "$why" ]; then skip "$c" HaplotypeCaller "$vid" "$label" "$why"; continue; fi
          case "$c" in
            hc)
              run_case hc "$vid" "out.vcf.gz out.vcf.gz.tbi" -- HaplotypeCaller -R "$R" -I "$f" \
                -O @OUT@/out.vcf.gz --sample-ploidy 2
              verdict hc HaplotypeCaller "$vid" "$label" vcf:out.vcf.gz
              ;;
            hcgvcf)
              run_case hcgvcf "$vid" "out.g.vcf.gz out.g.vcf.gz.tbi" -- HaplotypeCaller -R "$R" \
                -I "$f" -O @OUT@/out.g.vcf.gz --sample-ploidy 2 -ERC GVCF
              verdict hcgvcf HaplotypeCaller "$vid" "$label" vcf:out.g.vcf.gz
              ;;
            hcflow)
              run_case hcflow "$vid" "out.vcf.gz out.vcf.gz.tbi" -- HaplotypeCaller -R "$R" \
                -I "$f" -O @OUT@/out.vcf.gz --sample-ploidy 2 --flow-mode ADVANCED
              verdict hcflow HaplotypeCaller "$vid" "$label" vcf:out.vcf.gz
              ;;
          esac
          ;;
        ggvcf)
          why="$(hc_skip_reason "$fmt" "$sorted" "$ref")"
          if [ -n "$why" ]; then skip ggvcf GenotypeGVCFs "$vid" "$label" "$why"; continue; fi
          local gv="$SCR/runs/hcgvcf/$vid" ge re note=""
          ge="$(cat "$gv/gatk/exit" 2>/dev/null)"
          re="$(cat "$gv/rgatk/exit" 2>/dev/null)"
          if [ "$ge" != 0 ] || [ "$re" != 0 ]; then
            skip ggvcf GenotypeGVCFs "$vid" "$label" "no gVCF from both tools (hcgvcf exits gatk ${ge:-?}, rgatk ${re:-?})"
            continue
          fi
          grep -q '	SAME	' "$gv/verdict.tsv" 2>/dev/null || note="the input gVCFs differ"
          # each tool genotypes its own gVCF (@SIDE@: gatk or rgatk)
          run_case ggvcf "$vid" "out.vcf.gz out.vcf.gz.tbi" -- GenotypeGVCFs -R "$R" \
            -V "$SCR/runs/hcgvcf/$vid/@SIDE@/out.g.vcf.gz" -O @OUT@/out.vcf.gz
          verdict ggvcf GenotypeGVCFs "$vid" "$label" vcf:out.vcf.gz "$note"
          ;;
      esac
    done <"$MANIFEST"
    assemble
  done
}

assemble() {
  : >"$SUMMARY.tmp"
  printf 'case\ttool\tinput\texpect\tgatk_exit\trgatk_exit\tverdict\tdetail\n' >>"$SUMMARY.tmp"
  local c
  for c in md mdflow hc hcgvcf ggvcf hcflow; do
    while IFS=$'\t' read -r vid _rest; do
      [ -f "$SCR/runs/$c/$vid/verdict.tsv" ] && cat "$SCR/runs/$c/$vid/verdict.tsv" >>"$SUMMARY.tmp"
    done <"$MANIFEST"
  done
  mv -f "$SUMMARY.tmp" "$SUMMARY"
}

totals() {
  echo "=== totals (case, verdict, rows) from $SUMMARY; a row is one (case, input variant)"
  awk -F'\t' 'NR > 1 { n[$1 "\t" $7]++; t[$7]++ } END {
      for (k in n) print k "\t" n[k] | "sort"; close("sort")
      for (k in t) print "all\t" k "\t" t[k] | "sort" }' "$SUMMARY"
  echo "=== by expectation (case, expect, verdict, rows)"
  awk -F'\t' 'NR > 1 { n[$1 "\t" $4 "\t" $7]++ } END { for (k in n) print k "\t" n[k] | "sort" }' "$SUMMARY"
  echo "=== rows and distinct source files per case"
  awk -F'\t' 'NR > 1 { r[$1]++; src = $3; sub(/ \[.*/, "", src); if (!(($1, src) in seen)) { seen[$1, src] = 1; f[$1]++ } }
    END { for (c in r) print c "\t" r[c] " rows\t" f[c] " source files" | "sort" }' "$SUMMARY"
}

echo "references..."
build_refs
echo "inputs..."
build_inputs
echo "manifest: $(wc -l <"$MANIFEST" | tr -d ' ') input variants; catalog: $(cut -f1 "$CAT" | sort -u | wc -l | tr -d ' ') references"
[ "${PREPARE_ONLY:-}" = 1 ] && exit 0
run_all
assemble
totals
