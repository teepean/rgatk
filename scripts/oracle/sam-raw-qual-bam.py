#!/usr/bin/env python3
"""Build a BAM from a SAM whose QUAL fields hold bytes above `~` (base qualities above 93).

    python3 -I scripts/oracle/sam-raw-qual-bam.py in.sam out.bam

SAM text cannot carry such a quality (htslib refuses the character), but BAM stores raw quality
bytes, and `samtools view` prints them back as the byte quality + 33. The SAM is read as bytes.
Each QUAL byte above `~` is replaced by `~` in a copy of the SAM text piped to `samtools view -u
--no-PG`; the uncompressed BAM's records (in the SAM's order) then get their original quality bytes
back, and `bgzip` compresses it into `out.bam.part`. It becomes out.bam only once `samtools view -h
--no-PG` of it reproduces in.sam byte for byte, so a failed build leaves no out.bam. Index it with
`samtools index`.

Used by scripts/oracle/make-hc-flow-cases.sh for the flow GVCF fixture fg_delqual (a deletion whose
next base has quality 200, a negative Java byte).
"""
import os
import struct
import subprocess
import sys


def main():
    src, dst = sys.argv[1], sys.argv[2]
    with open(src, "rb") as f:
        lines = f.read().split(b"\n")
    want = []  # per record, its raw QUAL bytes
    out = []
    for line in lines:
        if not line or line.startswith(b"@"):
            out.append(line)
            continue
        fields = line.split(b"\t")
        want.append(fields[10])
        fields[10] = bytes(min(b, 0x7E) for b in fields[10])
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
    for qual in want:
        block = struct.unpack_from("<i", raw, p)[0]
        r = p + 4
        l_name = raw[r + 8]
        n_cigar = struct.unpack_from("<H", raw, r + 12)[0]
        l_seq = struct.unpack_from("<i", raw, r + 16)[0]
        q = r + 32 + l_name + 4 * n_cigar + (l_seq + 1) // 2
        assert l_seq == len(qual), "a record's length differs from its SAM line"
        raw[q:q + l_seq] = bytes(b - 33 for b in qual)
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
