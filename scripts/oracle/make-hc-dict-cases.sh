#!/usr/bin/env bash
# Regenerate the reference/dictionary goldens of tests/golden/hc/dict/ with the GATK oracle
# (HaplotypeCaller 4.6.2.0): which reads/reference pairs GATK accepts, and its exact messages.
# Usage: scripts/oracle/make-hc-dict-cases.sh [case ...]   (default: every case)
#
# Inputs are rebuilt on every run under tests/fixtures/hc/dict/ from tests/fixtures/hc/ref.fa
# (+ .fai, .dict) and tests/fixtures/hc/reads.sam (27 reads on chr1/chr2):
#   std/        ref.fa + .fai + .dict; reads.bam (+ .bai); reads.cram (+ .crai, CRAM 3.0, no UR)
#   nodict/     ref.fa + .fai               nofai/      ref.fa + .dict
#   dictlen/    .dict says chr2 LN:1501     dictorder/  .dict lists chr2 before chr1
#   seqext/     ref.seq + ref.seq.fai + ref.dict (no FASTA extension htsjdk knows)
#   nocommon/   reads.bam with chr1/chr2 renamed cX1/cX2
#   len/        reads.bam whose header says chr2 LN:1600
#   extra/      reads.bam whose header adds @SQ chr3 LN:100
#   m5/         reads.bam whose chr1 M5 is wrong (same names and lengths)
#   extrareads/ as extra/, plus one read on chr3
#   extramq0/   as extrareads/, the chr3 read with MAPQ 0 (filtered by HaplotypeCaller)
#   cramextra/  reads.cram whose header adds @SQ chr3 LN:100 (built against ref.fa + chr3)
# Per case GATK runs from the repository root:
#   scripts/oracle/gatk HaplotypeCaller -R <ref> -I <input> -O <tmp>/out.vcf [args]
# and writes dict/<case>.exit; on exit 0 dict/<case>.vcf (without ##GATKCommandLine), otherwise
# dict/<case>.error (the message block of GATK's error report, repository paths made relative).
# Oracle logs: data/golden-logs/hc-dict/<case>.log (git-ignored).
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT" || exit 1
FIX=tests/fixtures/hc
D=$FIX/dict
OUT=tests/golden/hc/dict
LOGS=data/golden-logs/hc-dict
mkdir -p "$OUT" "$LOGS"
export GATK_XMX="${GATK_XMX:-8g}"

# --- inputs ---------------------------------------------------------------------------------
build() {
  local d
  for d in std nodict nofai dictlen dictorder seqext nocommon len extra extrareads extramq0 m5 cramextra; do
    mkdir -p "$D/$d"
  done
  cp "$FIX/ref.fa" "$D/std/ref.fa" && cp "$FIX/ref.fa.fai" "$D/std/ref.fa.fai" &&
    cp "$FIX/ref.dict" "$D/std/ref.dict" || return 1
  cp "$FIX/ref.fa" "$D/nodict/ref.fa" && cp "$FIX/ref.fa.fai" "$D/nodict/ref.fa.fai" || return 1
  cp "$FIX/ref.fa" "$D/nofai/ref.fa" && cp "$FIX/ref.dict" "$D/nofai/ref.dict" || return 1
  cp "$FIX/ref.fa" "$D/dictlen/ref.fa" && cp "$FIX/ref.fa.fai" "$D/dictlen/ref.fa.fai" &&
    sed $'s/^\\(@SQ\tSN:chr2\tLN:\\)1500/\\11501/' "$FIX/ref.dict" >"$D/dictlen/ref.dict" || return 1
  cp "$FIX/ref.fa" "$D/dictorder/ref.fa" && cp "$FIX/ref.fa.fai" "$D/dictorder/ref.fa.fai" &&
    { grep '^@HD' "$FIX/ref.dict"; grep $'^@SQ\tSN:chr2\t' "$FIX/ref.dict";
      grep $'^@SQ\tSN:chr1\t' "$FIX/ref.dict"; } >"$D/dictorder/ref.dict" || return 1
  cp "$FIX/ref.fa" "$D/seqext/ref.seq" && cp "$FIX/ref.fa.fai" "$D/seqext/ref.seq.fai" &&
    cp "$FIX/ref.dict" "$D/seqext/ref.dict" || return 1

  samtools view -b --no-PG -o "$D/std/reads.bam" "$FIX/reads.sam" &&
    samtools index "$D/std/reads.bam" || return 1
  samtools view -C -T "$D/std/ref.fa" --no-PG --output-fmt-option version=3.0 \
    --output-fmt-option multi_seq_per_slice=1 -o "$D/std/reads.tmp.cram" "$FIX/reads.sam" &&
    samtools view -H --no-PG "$D/std/reads.tmp.cram" | sed $'s/\tUR:[^\t]*//' >"$D/std/reads.hdr" &&
    samtools reheader --no-PG "$D/std/reads.hdr" "$D/std/reads.tmp.cram" >"$D/std/reads.cram" &&
    samtools index "$D/std/reads.cram" || return 1
  rm -f "${D:?}/std/reads.tmp.cram" "${D:?}/std/reads.hdr"

  sed 's/chr1/cX1/g; s/chr2/cX2/g' "$FIX/reads.sam" | samtools view -b --no-PG -o "$D/nocommon/reads.bam" - &&
    samtools index "$D/nocommon/reads.bam" || return 1
  sed $'s/^\\(@SQ\tSN:chr2\tLN:\\)1500/\\11600/' "$FIX/reads.sam" |
    samtools view -b --no-PG -o "$D/len/reads.bam" - && samtools index "$D/len/reads.bam" || return 1
  awk -v OFS='\t' '{ print } /^@SQ\tSN:chr2\t/ { print "@SQ", "SN:chr3", "LN:100" }' "$FIX/reads.sam" |
    samtools view -b --no-PG -o "$D/extra/reads.bam" - && samtools index "$D/extra/reads.bam" || return 1
  { awk -v OFS='\t' '/^@/ { print } /^@SQ\tSN:chr2\t/ { print "@SQ", "SN:chr3", "LN:100" }' "$FIX/reads.sam";
    awk -F'\t' '!/^@/ && $3 != "*"' "$FIX/reads.sam";
    grep -v '^@' "$FIX/reads.sam" | head -1 | awk -F'\t' -v OFS='\t' '{ $1 = $1 "_chr3"; $3 = "chr3"; $4 = 20; $7 = "*"; $8 = 0; $9 = 0; print }';
    awk -F'\t' '!/^@/ && $3 == "*"' "$FIX/reads.sam"; } |
    samtools view -b --no-PG -o "$D/extrareads/reads.bam" - && samtools index "$D/extrareads/reads.bam" || return 1
  { awk -v OFS='\t' '/^@/ { print } /^@SQ\tSN:chr2\t/ { print "@SQ", "SN:chr3", "LN:100" }' "$FIX/reads.sam";
    awk -F'\t' '!/^@/ && $3 != "*"' "$FIX/reads.sam";
    grep -v '^@' "$FIX/reads.sam" | head -1 | awk -F'\t' -v OFS='\t' '{ $1 = $1 "_chr3"; $3 = "chr3"; $4 = 20; $7 = "*"; $8 = 0; $9 = 0; $5 = 0; print }';
    awk -F'\t' '!/^@/ && $3 == "*"' "$FIX/reads.sam"; } |
    samtools view -b --no-PG -o "$D/extramq0/reads.bam" - && samtools index "$D/extramq0/reads.bam" || return 1
  sed 's/M5:fe99a62981ea7dcf87522ff6de76a9af/M5:fe99a62981ea7dcf87522ff6de76a9ae/' "$FIX/reads.sam" |
    samtools view -b --no-PG -o "$D/m5/reads.bam" - && samtools index "$D/m5/reads.bam" || return 1

  # The CRAM with an extra header contig is encoded against ref.fa plus that contig.
  { cat "$FIX/ref.fa"; printf '>chr3\n%s\n' "$(printf 'A%.0s' $(seq 1 100))"; } >"$D/cramextra/ref3.fa" &&
    samtools faidx "$D/cramextra/ref3.fa" || return 1
  awk -v OFS='\t' '{ print } /^@SQ\tSN:chr2\t/ { print "@SQ", "SN:chr3", "LN:100" }' "$FIX/reads.sam" |
    samtools view -C -T "$D/cramextra/ref3.fa" --no-PG --output-fmt-option version=3.0 \
      --output-fmt-option multi_seq_per_slice=1 -o "$D/cramextra/reads.tmp.cram" - &&
    samtools view -H --no-PG "$D/cramextra/reads.tmp.cram" | sed $'s/\tUR:[^\t]*//' >"$D/cramextra/reads.hdr" &&
    samtools reheader --no-PG "$D/cramextra/reads.hdr" "$D/cramextra/reads.tmp.cram" >"$D/cramextra/reads.cram" &&
    samtools index "$D/cramextra/reads.cram" || return 1
  rm -f "${D:?}/cramextra/reads.tmp.cram" "${D:?}/cramextra/reads.hdr" "${D:?}/cramextra/ref3.fa" "${D:?}/cramextra/ref3.fa.fai"
}

# case|ref|input|extra args
CASES='ok|std/ref.fa|std/reads.bam|
cram_ok|std/ref.fa|std/reads.cram|
no_dict|nodict/ref.fa|std/reads.bam|
no_fai|nofai/ref.fa|std/reads.bam|
dict_len|dictlen/ref.fa|std/reads.bam|
dict_order|dictorder/ref.fa|std/reads.bam|
no_fasta_ext|seqext/ref.seq|std/reads.bam|
bam_no_common|std/ref.fa|nocommon/reads.bam|
bam_len|std/ref.fa|len/reads.bam|
bam_extra|std/ref.fa|extra/reads.bam|
bam_extra_L|std/ref.fa|extra/reads.bam|-L chr1
bam_extra_reads|std/ref.fa|extrareads/reads.bam|
bam_extra_reads_L|std/ref.fa|extrareads/reads.bam|-L chr1
bam_extra_mq0|std/ref.fa|extramq0/reads.bam|
bam_m5|std/ref.fa|m5/reads.bam|
cram_extra|std/ref.fa|cramextra/reads.cram|
gvcf_bam_extra|std/ref.fa|extra/reads.bam|-ERC GVCF
gvcf_bam_extra_L|std/ref.fa|extra/reads.bam|-ERC GVCF -L chr1
gvcf_bam_extra_reads|std/ref.fa|extrareads/reads.bam|-ERC GVCF
gvcf_bam_extra_mq0|std/ref.fa|extramq0/reads.bam|-ERC GVCF
gvcf_bam_extra_gqb|std/ref.fa|extra/reads.bam|-ERC GVCF -GQB 0
gvcf_bam_extra_reads_gqb|std/ref.fa|extrareads/reads.bam|-ERC GVCF -GQB 0'

if ! scripts/oracle/gatk --version </dev/null >/dev/null 2>&1; then
  echo "GATK oracle is not usable (scripts/oracle/gatk --version failed)" >&2
  exit 1
fi
build || { echo "building the inputs failed" >&2; exit 1; }

WANT=("$@")
selected() {
  [ "${#WANT[@]}" -eq 0 ] && return 0
  local w
  for w in "${WANT[@]}"; do [ "$w" = "$1" ] && return 0; done
  return 1
}

bad=0
while IFS='|' read -r name ref input args; do
  [ -z "$name" ] && continue
  selected "$name" || continue
  extra=()
  # shellcheck disable=SC2206
  [ -z "$args" ] || extra=($args)
  tmp="$(mktemp -d)"
  scripts/oracle/gatk HaplotypeCaller -R "$D/$ref" -I "$D/$input" -O "$tmp/out.vcf" \
    "${extra[@]+"${extra[@]}"}" >"$LOGS/$name.log" 2>&1 </dev/null
  rc=$?
  echo "$rc" >"$OUT/$name.exit"
  if [ "$rc" -eq 0 ]; then
    grep -v '^##GATKCommandLine' "$tmp/out.vcf" >"$OUT/$name.vcf"
    rm -f "${OUT:?}/${name:?}.error"
    echo "$name exit=0 records=$(grep -vc '^#' "$OUT/$name.vcf")"
  else
    sed -n '/^A USER ERROR has occurred/,/^\*\*\*\*\*/p' "$LOGS/$name.log" | grep -v '^\*\*\*\*\*' |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
    [ -s "$OUT/$name.error" ] || grep -m1 -E 'Exception|ERROR' "$LOGS/$name.log" |
      sed "s#file://$ROOT/##g; s#$ROOT/##g" >"$OUT/$name.error"
    rm -f "${OUT:?}/${name:?}.vcf"
    echo "$name exit=$rc: $(head -1 "$OUT/$name.error")"
  fi
  rm -rf "${tmp:?}"
done <<<"$CASES"
exit "$bad"
