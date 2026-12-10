#!/usr/bin/env bash
# Copy one reference sequence of a remote CRAM verbatim:
#   scripts/gate/cram-region-copy.sh <url> <contig> <out.cram>
#
# Fetches <url>.crai to <out dir>/<basename url>.crai unless it is already there, checks that the
# remote file is CRAM 3.0 (bytes 0-5), then writes <out.cram> as: the file definition and header
# container (bytes before the first data container), every container holding <contig> (byte ranges
# from the .crai, fetched with ranged curl, not re-encoded) and the remote file's own EOF container
# (its last 38 bytes). Fails if any container holding <contig> also holds another reference, so the
# copy contains exactly the contig's records. Prints `samtools quickcheck` and `samtools view -c`.
set -euo pipefail
[[ $# == 3 ]] || { echo "usage: $0 <url> <contig> <out.cram>" >&2; exit 2; }
URL="$1"; CONTIG="$2"; OUT="$3"
DIR="$(cd "$(dirname "$OUT")" && pwd)"
CRAI="$DIR/$(basename "$URL").crai"
[[ -s "$CRAI" ]] || curl -fsS -o "$CRAI" "$URL.crai"

magic="$(curl -fsS -r 0-5 "$URL" | xxd -p)"
[[ "$magic" == "4352414d0300" ]] || { echo "remote file is not CRAM 3.0 (bytes 0-5: $magic)" >&2; exit 1; }
size="$(curl -fsSI "$URL" | awk 'tolower($1)=="content-length:"{gsub("\r",""); print $2}')"

# Container byte offsets (column 4 of the .crai), sorted and unique.
offsets="$(mktemp "$DIR/.offsets.XXXXXX")"; part="$(mktemp "$DIR/.part.XXXXXX")"
trap 'rm -f "$offsets" "$part"' EXIT
gzip -dc "$CRAI" | awk '{print $4}' | sort -n -u >"$offsets"
first="$(head -1 "$offsets")"

# File definition + header container; find the contig's reference id from the header.
curl -fsS -r "0-$((first - 1))" -o "$part" "$URL"
refid="$( (samtools view -H "$part" 2>/dev/null || true) | awk -v c="$CONTIG" '
  /^@SQ/ { for (i = 2; i <= NF; i++) if ($i == "SN:" c) { print n + 0; exit } n++ }')"
[[ -n "$refid" ]] || { echo "contig $CONTIG not in the header" >&2; exit 1; }

# Containers holding the contig; each must hold only that reference.
read -r lo hi < <(gzip -dc "$CRAI" | awk -v r="$refid" '$1 == r { print $4 }' | sort -n -u |
  awk 'NR == 1 { lo = $1 } { hi = $1 } END { print lo, hi }')
[[ -n "${lo:-}" ]] || { echo "no container for $CONTIG in $CRAI" >&2; exit 1; }
mixed="$(gzip -dc "$CRAI" | awk -v r="$refid" -v lo="$lo" -v hi="$hi" '$4 >= lo && $4 <= hi && $1 != r' | wc -l)"
[[ "$mixed" -eq 0 ]] || { echo "$mixed index entries of other references share $CONTIG's containers" >&2; exit 1; }
end="$(awk -v hi="$hi" '$1 > hi { print $1; exit }' "$offsets")"
[[ -n "$end" ]] || end=$((size - 38))

echo "header 0-$((first - 1)), $CONTIG (ref id $refid) containers $lo-$((end - 1)) ($(( (end - lo) / 1048576 )) MiB), EOF $((size - 38))-$((size - 1))"
cp "$part" "$OUT.tmp"
curl -fsS -r "$lo-$((end - 1))" "$URL" >>"$OUT.tmp"
curl -fsS -r "$((size - 38))-$((size - 1))" -o "$part" "$URL"
eof="$(xxd -p "$part" | tr -d '\n')"
[[ "$eof" == "0f000000ffffffff0fe0454f4600000000010005bdd94f0001000606010001000100ee63014b" ]] ||
  { echo "remote file does not end with the CRAM 3.0 EOF container" >&2; exit 1; }
cat "$part" >>"$OUT.tmp"
expected=$(( first + (end - lo) + 38 ))
[[ "$(wc -c <"$OUT.tmp" | tr -d " ")" == "$expected" ]] || { echo "size mismatch (expected $expected)" >&2; exit 1; }
mv "$OUT.tmp" "$OUT"
samtools quickcheck "$OUT" && echo "quickcheck ok"
echo "records: $(samtools view -c "$OUT")"
