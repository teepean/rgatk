#!/usr/bin/env python3
"""Write the synthetic HaplotypeCaller region fixtures of tests/fixtures/hc/.

    python3 -I scripts/oracle/make-hc-region-fixtures.py

Deterministic (fixed seeds). The committed files are the truth: the GATK goldens of
tests/golden/hc/regions/ were made from them (scripts/oracle/make-hc-region-cases.sh), so rerun
this only together with that script. Writes:

- synthetic.sam: both contigs of ref.fa at ~20x (100-base reads, both strands); 70 reads at one
  start (chr1:200) before any variant; het SNPs (single, and a dense run over chr1:1000-1450 so
  an active run is cut at a minimum); a 2-base deletion; an insertion; reads with 15-base
  high-quality soft clips; low base qualities on alt bases; MAPQ 0 and 15 reads.
- synthetic_rev.sam: the same records with the header's contigs in the order chr2, chr1.
- dense.sam: 80 reads at chr1:500 and 55 at chr1:800 over background coverage, het SNPs only
  later (chr1:1500, 1510): downsampler draws before any variant.
- adaptor.sam: paired reads from 60-base fragments that read into the adaptor (high-quality
  mismatching adaptor bases, which GATK's adaptor rule leaves out of the pileup), plus pairs
  whose fragment size is not well defined (TLEN 0; same strand), whose tails do count.
- ref_iupac.fa (+ .fai via samtools) and iupac.sam: ref.fa with a lowercase stretch, IUPAC codes
  and an N run in chr1 and an IUPAC first base of chr2; reads with lowercase and IUPAC bases.
"""
import os
import random
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIX = os.path.join(ROOT, "tests", "fixtures", "hc")
RG = "@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


REF = read_fasta(os.path.join(FIX, "ref.fa"))
M5 = {"chr1": "fe99a62981ea7dcf87522ff6de76a9af", "chr2": "00b79bab52b11f9115dcd3c3f464ca55"}


def header(order=("chr1", "chr2"), m5=True):
    lines = ["@HD\tVN:1.6\tSO:coordinate"]
    for c in order:
        sq = f"@SQ\tSN:{c}\tLN:{len(REF[c])}"
        if m5:
            sq += f"\tM5:{M5[c]}"
        lines.append(sq)
    lines.append(RG)
    return lines


def alt_of(b):
    return {"A": "G", "C": "T", "G": "A", "T": "C"}[b.upper()]


class Rec:
    def __init__(self, name, flag, contig, pos, mapq, cigar, seq, qual, rnext="*", pnext=0, tlen=0):
        self.f = (name, flag, contig, pos, mapq, cigar, rnext, pnext, tlen, seq, qual)

    def line(self):
        return "\t".join(str(x) for x in self.f) + "\tRG:Z:rg1"


def write_sam(name, hdr, recs, order=("chr1", "chr2")):
    rank = {c: i for i, c in enumerate(order)}
    recs = sorted(recs, key=lambda r: (rank[r.f[2]], r.f[3]))  # stable: generation order on ties
    with open(os.path.join(FIX, name), "w") as out:
        for h in hdr:
            out.write(h + "\n")
        for r in recs:
            out.write(r.line() + "\n")


def make_read(ref, pos, length, variants, carry, low_alt_qual=False):
    """A read at 1-based pos; variants: {pos: ('snp',) | ('del', n) | ('ins', seq)}; carry(pos)
    decides whether this read carries the variant at pos. Returns (cigar, seq, qual) with
    `length` read bases."""
    seq, qual, cigar = [], [], []
    r = pos
    def push(op, n):
        if cigar and cigar[-1][0] == op:
            cigar[-1][1] += n
        else:
            cigar.append([op, n])
    while len(seq) < length:
        v = variants.get(r)
        if v is not None and carry(r) and r != pos:
            if v[0] == "del" and r + v[1] < len(ref):
                push("D", v[1])
                r += v[1]
                continue
            if v[0] == "ins" and len(seq) + len(v[1]) < length:
                push("I", len(v[1]))
                seq.extend(v[1])
                qual.extend("I" * len(v[1]))
                v = None
        if r > len(ref):
            break
        b = ref[r - 1]
        q = "I"
        if v is not None and v[0] == "snp" and carry(r):
            b = alt_of(b)
            if low_alt_qual:
                q = "%"  # Q4, under --mbq 10
        seq.append(b)
        qual.append(q)
        push("M", 1)
        r += 1
    return "".join(f"{n}{op}" for op, n in cigar), "".join(seq), "".join(qual)


def synthetic():
    rng = random.Random(20261205)
    recs = []
    var = {
        "chr1": {700: ("snp",), 1800: ("snp",), 2100: ("del", 2), 2420: ("snp",)},
        "chr2": {300: ("snp",), 310: ("snp",), 900: ("snp",), 1200: ("ins", "TT")},
    }
    for p in range(1000, 1451, 25):
        var["chr1"][p] = ("snp",)
    n = 0
    for contig in ("chr1", "chr2"):
        ref = REF[contig]
        for start in range(1, len(ref) - 99, 5):
            n += 1
            carry = lambda p, c=n % 2: c == 1
            low = n % 7 == 0
            cigar, seq, qual = make_read(ref, start, 100, var[contig], carry, low)
            mapq = 60
            if n % 23 == 0:
                mapq = 0
            elif n % 29 == 0:
                mapq = 15
            flag = 16 if n % 3 == 0 else 0
            recs.append(Rec(f"s{n:05d}", flag, contig, start, mapq, cigar, seq, qual))
    # 70 reads at chr1:200 (before any variant), mixed lengths and strands.
    ref = REF["chr1"]
    for i in range(70):
        ln = 60 + (i * 7) % 41
        recs.append(Rec(f"dense{i:02d}", 16 if i % 2 else 0, "chr1", 200, 60, f"{ln}M",
                        ref[199:199 + ln], "I" * ln))
    # 15-base high-quality soft clips around chr1:2400.
    for i in range(12):
        start = 2380 + i * 4
        clip = "".join(rng.choice("ACGT") for _ in range(15))
        body = ref[start - 1:start - 1 + 85]
        if i % 2:
            recs.append(Rec(f"sclip{i:02d}", 0, "chr1", start, 60, "15S85M", clip + body, "I" * 100))
        else:
            recs.append(Rec(f"sclip{i:02d}", 16, "chr1", start, 60, "85M15S", body + clip, "I" * 100))
    order = ("chr1", "chr2")
    write_sam("synthetic.sam", header(order), recs, order)
    rev = ("chr2", "chr1")
    write_sam("synthetic_rev.sam", header(rev), recs, rev)


def dense():
    ref = REF["chr1"]
    recs = []
    var = {1500: ("snp",), 1510: ("snp",)}
    n = 0
    for start in range(300, 2000, 10):
        n += 1
        carry = lambda p, c=n % 2: c == 1
        cigar, seq, qual = make_read(ref, start, 100, var, carry)
        recs.append(Rec(f"bg{n:04d}", 16 if n % 2 else 0, "chr1", start, 60, cigar, seq, qual))
    for i in range(80):
        ln = 50 + (i * 13) % 51
        recs.append(Rec(f"g500_{i:02d}", 16 if i % 3 == 0 else 0, "chr1", 500, 60, f"{ln}M",
                        ref[499:499 + ln], "I" * ln))
    for i in range(55):
        recs.append(Rec(f"g800_{i:02d}", 0 if i % 2 else 16, "chr1", 800, 60, "76M",
                        ref[799:875], "I" * 76))
    write_sam("dense.sam", header(), recs)


ADAPTOR = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACG"  # 40 bases


def adaptor():
    ref = REF["chr1"]
    recs = []
    n = 0
    for start in range(900, 1600, 10):
        n += 1
        recs.append(Rec(f"bg{n:04d}", 16 if n % 2 else 0, "chr1", start, 60, "100M",
                        ref[start - 1:start + 99], "I" * 100))
    # 60-base fragments starting at F: forward read F..F+99 (last 40 bases adaptor), reverse
    # read F-40..F+59 (first 40 bases adaptor).
    for k in range(30):
        f = 1100 + k * 3
        frag = ref[f - 1:f + 59]
        name = f"frag{k:02d}"
        recs.append(Rec(name, 99, "chr1", f, 60, "100M", frag + ADAPTOR, "I" * 100,
                        "=", f - 40, 60))
        recs.append(Rec(name, 147, "chr1", f - 40, 60, "100M", ADAPTOR[::-1] + frag, "I" * 100,
                        "=", f, -60))
    # Fragment size not defined: TLEN 0, and a same-strand pair; their mismatching tails count.
    for k in range(12):
        f = 1350 + k * 2
        body = ref[f - 1:f + 59]
        recs.append(Rec(f"tlen0_{k:02d}", 99, "chr1", f, 60, "100M", body + ADAPTOR, "I" * 100,
                        "=", f - 40, 0))
        recs.append(Rec(f"tlen0_{k:02d}", 147, "chr1", f - 40, 60, "100M", ADAPTOR[::-1] + body,
                        "I" * 100, "=", f, 0))
    for k in range(6):
        f = 1450 + k * 2
        body = ref[f - 1:f + 59]
        recs.append(Rec(f"same{k:02d}", 65, "chr1", f, 60, "100M", body + ADAPTOR, "I" * 100,
                        "=", f - 40, 60))
        recs.append(Rec(f"same{k:02d}", 129, "chr1", f - 40, 60, "100M", ADAPTOR[::-1] + body,
                        "I" * 100, "=", f, -60))
    write_sam("adaptor.sam", header(), recs)


def iupac():
    chr1 = list(REF["chr1"])
    for i in range(300, 400):  # lowercase stretch chr1:301-400
        chr1[i] = chr1[i].lower()
    for pos, code in ((450, "R"), (455, "Y"), (470, "k"), (480, "W"), (490, "B"), (495, "m")):
        chr1[pos - 1] = code
    for pos in range(460, 465):
        chr1[pos - 1] = "N"
    chr2 = list(REF["chr2"])
    chr2[0] = "R"
    seqs = {"chr1": "".join(chr1), "chr2": "".join(chr2)}
    with open(os.path.join(FIX, "ref_iupac.fa"), "w") as out:
        for c in ("chr1", "chr2"):
            out.write(f">{c}\n")
            s = seqs[c]
            for i in range(0, len(s), 60):
                out.write(s[i:i + 60] + "\n")
    recs = []
    n = 0
    real = {"chr1": REF["chr1"], "chr2": REF["chr2"]}
    var = {"chr1": {350: ("snp",), 466: ("snp",)}, "chr2": {40: ("snp",)}}
    for contig, lo, hi in (("chr1", 200, 700), ("chr2", 1, 200)):
        for start in range(lo, hi, 5):
            n += 1
            carry = lambda p, c=n % 2: c == 1
            cigar, seq, qual = make_read(real[contig], start, 80, var[contig], carry)
            seq = list(seq)
            if n % 5 == 0:
                seq = [b.lower() for b in seq]
            if n % 7 == 0:
                seq[10] = "R"
                seq[20] = "N"
            if n % 11 == 0:
                seq[30] = "y"
            recs.append(Rec(f"iu{n:04d}", 16 if n % 2 else 0, contig, start, 60, cigar,
                            "".join(seq), qual))
    write_sam("iupac.sam", header(m5=False), recs)


def main():
    synthetic()
    dense()
    adaptor()
    iupac()


if __name__ == "__main__":
    sys.exit(main())
