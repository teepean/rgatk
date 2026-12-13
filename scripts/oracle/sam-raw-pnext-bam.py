#!/usr/bin/env python3
"""Build a BAM from a SAM whose PNEXT fields hold values below 0 (a mate position BAM stores as a
raw value below -1).

    python3 -I scripts/oracle/sam-raw-pnext-bam.py in.sam out.bam

htslib refuses such a PNEXT in SAM text, but BAM stores PNEXT as a raw 0-based int32, and
`samtools view` prints it back as the raw value + 1 (htsjdk reads it as raw + 1 too:
BAMRecordCodec.java:279). The SAM is read as bytes. Each PNEXT below 0 is replaced by `1` in a copy
of the SAM text piped to `samtools view -u --no-PG` (not by `0`: htslib turns RNEXT `=` with PNEXT 0
into `*`, "mapped mate cannot have zero coordinate"); the uncompressed BAM's records (in the SAM's
order) then get their raw PNEXT (offset 24 of the record block) set to PNEXT - 1, and `bgzip`
compresses it into `out.bam.part`. It becomes out.bam only once `samtools view -h --no-PG` of it
reproduces in.sam byte for byte, so a failed build leaves no out.bam. Index it with
`samtools index`.

Used by scripts/oracle/make-hc-vcf-cases.sh for the input kind `bam-raw` (fixture mate_neg, from
bcftools' mpileup-SCR.bam: RNEXT `*` with PNEXT -155264056).
"""
import os
import struct
import subprocess
import sys


def main():
    src, dst = sys.argv[1], sys.argv[2]
    with open(src, "rb") as f:
        lines = f.read().split(b"\n")
    want = []  # per record, its raw PNEXT to patch in, or None
    out = []
    for line in lines:
        if not line or line.startswith(b"@"):
            out.append(line)
            continue
        fields = line.split(b"\t")
        pnext = int(fields[7])
        if pnext < 0:
            want.append(pnext - 1)
            fields[7] = b"1"
        else:
            want.append(None)
        out.append(b"\t".join(fields))
    ubam = subprocess.run(["samtools", "view", "-u", "--no-PG", "-"], input=b"\n".join(out),
                          stdout=subprocess.PIPE, check=True).stdout
    raw = bytearray(subprocess.run(["bgzip", "-dc"], input=ubam, stdout=subprocess.PIPE,
                                   check=True).stdout)
    assert raw[:4] == b"BAM\x01"
    p = 8 + struct.unpack_from("<i", raw, 4)[0]
    n_ref = struct.unpack_from("<i", raw, p)[0]
    p += 4
    for _ in range(n_ref):
        p += 4 + struct.unpack_from("<i", raw, p)[0] + 4
    for pnext in want:
        block = struct.unpack_from("<i", raw, p)[0]
        r = p + 4
        if pnext is not None:
            assert struct.unpack_from("<i", raw, r + 24)[0] == 0, "PNEXT 1 is not raw 0"
            struct.pack_into("<i", raw, r + 24, pnext)
        p += 4 + block
    assert p == len(raw), "records left over"
    part = dst + ".part"
    with open(part, "wb") as f:
        f.write(subprocess.run(["bgzip", "-c"], input=bytes(raw), stdout=subprocess.PIPE,
                               check=True).stdout)
    back = subprocess.run(["samtools", "view", "-h", "--no-PG", part], stdout=subprocess.PIPE,
                          check=True).stdout
    with open(src, "rb") as f:
        if back != f.read():
            raise SystemExit(f"{part} does not decode to {src}")
    os.replace(part, dst)


if __name__ == "__main__":
    main()
