#!/usr/bin/env bash
# Rebuild the jukebox fixture: real Ultima flow reads from GATK 4.6.2.0's own test resources on a
# tiny GRCh38 window.
# Usage: scripts/oracle/make-hc-jukebox-fixture.sh GRCh38.fa [input_jukebox_for_test.bam]
#
# Source: GATK 4.6.2.0, src/test/resources/large/input_jukebox_for_test.bam (Git LFS, Apache-2.0;
# see NOTICE): 4,543 Ultima reads (6 read groups, PL:LS454, mc:12, tags tp/tm/bi/rq/AS/SA)
# on chr9:81,148,694-81,177,862 of hg38, single-end, which GATK's HaplotypeCaller flow tests
# (-L chr9:81149486-81177047) and MarkDuplicatesSpark --flowbased test use. Without the second
# argument the BAM is fetched from GitHub's LFS media URL; either way its SHA-256 must be the LFS
# pointer's.
#
# Writes (and modifies the reads only as listed):
# - tests/fixtures/hc/flow/ref_jukebox.fa (+ .fai, .dict via `samtools dict -u`): GRCh38
#   chr9:81,140,001-81,190,000 (50,000 bases, upper-cased) as the contig chr9_81140000; its MD5 is
#   checked, so any GRCh38 FASTA whose chr9 matches the Broad/GRC sequence works.
# - tests/fixtures/hc/flow/jukebox.sam: the reads with RNAME chr9 -> chr9_81140000, POS shifted by
#   -81,140,000, the @SQ lines replaced by the window's one @SQ (SN, LN, M5), and the chr9 entries
#   of SA tags inside the window renamed and shifted the same way (SA entries on other contigs are
#   kept as they are). Every other field, tag, @HD, @RG and @PG line is GATK's. RNEXT/PNEXT are
#   `*`/0 in every read, so they need no shift.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
[ $# -ge 1 ] && [ $# -le 2 ] || { echo "usage: $0 GRCh38.fa [input_jukebox_for_test.bam]" >&2; exit 2; }
REF38="$1"
OUT="$ROOT/tests/fixtures/hc/flow"
URL=https://media.githubusercontent.com/media/broadinstitute/gatk/4.6.2.0/src/test/resources/large/input_jukebox_for_test.bam
SHA=16441de3e534127c1e790d072a7ea193c869715a53b343df3023d22e10fc7d78
CHR=chr9
START=81140001
END=81190000
OFF=$((START - 1))
CONTIG="${CHR}_${OFF}"
WINDOW_MD5=9d4558d8dedafa544c640f67fcc1564a

tmp="$(mktemp -d)"
trap 'rm -rf "${tmp:?}"' EXIT
if [ $# -eq 2 ]; then
  BAM="$2"
else
  BAM="$tmp/input_jukebox_for_test.bam"
  curl -fsSL -o "$BAM" "$URL"
fi
got="$(sha256sum "$BAM" | cut -d' ' -f1)"
[ "$got" = "$SHA" ] || { echo "$BAM: SHA-256 $got, want $SHA" >&2; exit 1; }

# The reference window, upper-cased, 60 bases a line.
{
  echo ">$CONTIG"
  samtools faidx "$REF38" "$CHR:$START-$END" | grep -v '^>' | tr -d '\n' | tr 'acgtn' 'ACGTN' | fold -w 60
  echo
} | sed '/^$/d' >"$OUT/ref_jukebox.fa"
md5="$(grep -v '^>' "$OUT/ref_jukebox.fa" | tr -d '\n' | md5sum | cut -d' ' -f1)"
[ "$md5" = "$WINDOW_MD5" ] || { echo "$REF38: $CHR:$START-$END MD5 $md5, want $WINDOW_MD5" >&2; exit 1; }
samtools faidx "$OUT/ref_jukebox.fa"
(cd "$OUT" && samtools dict -u ref_jukebox.fa -o ref_jukebox.dict ref_jukebox.fa)

samtools view -h --no-PG "$BAM" | awk -F'\t' -v OFS='\t' -v chr="$CHR" -v contig="$CONTIG" \
  -v off="$OFF" -v len=$((END - START + 1)) -v md5="$md5" '
  /^@SQ/ { if (!sq++) print "@SQ", "SN:" contig, "LN:" len, "M5:" md5; next }
  /^@/ { print; next }
  {
    if ($3 != chr) { print "read off chr9: " $1 > "/dev/stderr"; exit 1 }
    $3 = contig
    $4 -= off
    if ($4 < 1) { print "read before the window: " $1 > "/dev/stderr"; exit 1 }
    for (i = 12; i <= NF; i++) {
      if (substr($i, 1, 5) != "SA:Z:") continue
      n = split(substr($i, 6), e, ";")
      s = "SA:Z:"
      for (j = 1; j <= n; j++) {
        if (e[j] == "") continue
        split(e[j], f, ",")
        if (f[1] == chr && f[2] - off >= 1 && f[2] - off <= len) {
          f[1] = contig
          f[2] -= off
          e[j] = f[1] "," f[2] "," f[3] "," f[4] "," f[5] "," f[6]
        }
        s = s e[j] ";"
      }
      $i = s
    }
    print
  }' >"$OUT/jukebox.sam"
echo "wrote $OUT/ref_jukebox.fa ($CONTIG, $((END - START + 1)) bases) and $OUT/jukebox.sam ($(grep -vc '^@' "$OUT/jukebox.sam") reads)"
