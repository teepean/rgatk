#!/usr/bin/env python3
"""Deterministically emit tests/fixtures/hc/pileup.sam, the locus-pileup and isActive fixture of
crates/rgatk-hc (committed; this script is only a convenience for editing it).

chr1 holds hand-built reads, one block per case (all-ref depth, alt bases at and around --mbq,
deletions, insertions, soft and hard clips, adaptor boundaries of paired reads, =/X/P operators,
N bases, reads sharing a start). chr2 holds seeded random reads (random clips, indels,
mismatches, qualities, pairing). Every read passes HaplotypeCaller's default read filters and no
alignment start holds more than 50 reads, so neither the filters nor the positional downsampler
change the stream. The expected pileups and isActive values come from GATK itself:
scripts/oracle/hc-fixtures.jsh (section "pileup activity").

Usage: scripts/gen-hc-pileup-fixtures.py [repo-root]
"""
import os
import random
import sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..")
FIX = os.path.join(ROOT, "tests", "fixtures", "hc")


def load_ref(path):
    seqs, name = {}, None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                seqs[name].append(line.upper())
    return {k: "".join(v) for k, v in seqs.items()}


REF = load_ref(os.path.join(FIX, "ref.fa"))
OTHER = {"A": "C", "C": "G", "G": "T", "T": "A", "N": "A"}


def parse_cigar(cigar):
    ops, n = [], ""
    for ch in cigar:
        if ch.isdigit():
            n += ch
        else:
            ops.append((int(n), ch))
            n = ""
    return ops


def build(contig, pos, cigar, mism=(), ins_base="G", clip_base="T"):
    """Read bases for `cigar` at 1-based `pos`: the reference over M/=, a different base over X and
    at the read offsets in `mism`, `ins_base` in insertions and `clip_base` in soft clips."""
    ref = REF[contig]
    bases, rpos = [], pos - 1
    for n, op in parse_cigar(cigar):
        if op in "M=":
            bases.extend(ref[rpos:rpos + n])
            rpos += n
        elif op == "X":
            bases.extend(OTHER[b] for b in ref[rpos:rpos + n])
            rpos += n
        elif op in "DN":
            rpos += n
        elif op == "I":
            bases.extend(ins_base * n)
        elif op == "S":
            bases.extend(clip_base * n)
    for i in mism:
        bases[i] = OTHER[bases[i]]
    return "".join(bases)


def qstr(quals):
    return "".join(chr(33 + q) for q in quals)


def line(name, flag, contig, pos, cigar, bases, quals, rnext="*", pnext=0, tlen=0, mapq=60):
    return "\t".join([name, str(flag), contig, str(pos), str(mapq), cigar, rnext, str(pnext),
                      str(tlen), bases, qstr(quals), "RG:Z:rg1"])


def flat(n, q=40):
    return [q] * n


def chr1_reads():
    out = []

    def add(name, pos, cigar, flag=0, mism=(), quals=None, overrides=None, **mate):
        bases = build("chr1", pos, cigar, mism)
        q = quals if quals is not None else flat(len(bases))
        q = list(q)
        for i, v in (overrides or {}).items():
            q[i] = v
        assert len(q) == len(bases), name
        out.append((pos, line(name, flag, "chr1", pos, cigar, bases, q, **mate)))

    # All-ref depth and alt bases at, just above and far above --mbq (10).
    add("ref_a1", 200, "40M")
    add("ref_a2", 205, "40M", flag=16, quals=[(i * 7) % 42 for i in range(40)])
    add("ref_a3", 205, "40M", quals=[30 + i % 11 for i in range(40)])
    add("alt_hq", 210, "30M", mism=(10,))
    add("alt_q10", 212, "30M", mism=(8,), overrides={8: 10})
    add("alt_q11", 214, "30M", mism=(8,), overrides={8: 11})
    add("q_low", 215, "20M", overrides={0: 0, 1: 1, 2: 2, 5: 10, 6: 11, 7: 0})
    add("alt_q2", 216, "20M", mism=(4, 6), overrides={4: 2, 6: 35})
    # Deletions.
    add("ref_b1", 295, "60M")
    add("ref_b2", 298, "60M", flag=16)
    add("del1", 300, "20M3D20M")
    add("del2", 302, "18M1D20M", overrides={17: 5, 18: 5})
    add("del_lq", 304, "16M2D10M", quals=flat(26, 8))
    # Insertions (in the middle, at the end, at the start).
    add("ref_c1", 398, "60M")
    add("ins1", 400, "20M2I20M")
    add("ins_end", 410, "30M3I")
    add("ins_start", 415, "3I30M")
    add("ins_del", 420, "10M2I5M1D10M")
    # Soft and hard clips.
    add("ref_d1", 495, "60M")
    add("sc_end", 500, "30M5S", flag=16)
    add("hc", 505, "5H30M")
    add("sc_hq", 510, "10S30M")
    add("sc_lq", 512, "4S30M", quals=flat(4, 20) + flat(30))
    add("sc_both", 520, "3S20M3S", quals=[29, 28, 40] + flat(20) + [41, 2, 30])
    add("sc_a", 540, "8S20M")
    add("sc_b", 540, "3S20M", mism=(5,))
    add("sc_hc", 545, "2H6S10M")
    # Adaptor boundaries (ReadUtils.isBaseInsideAdaptor).
    add("ref_e1", 590, "60M")
    add("ad_fwd", 600, "40M", flag=99, rnext="=", pnext=610, tlen=30)
    add("ad_rev_cut", 595, "40M", flag=147, rnext="=", pnext=600, tlen=-35)
    add("ad_rev", 610, "40M", flag=147, rnext="=", pnext=600, tlen=-50)
    add("ad_same_strand", 640, "30M", flag=65, rnext="=", pnext=645, tlen=20)
    add("ad_mate_unmapped", 645, "30M", flag=73, rnext="=", pnext=645, tlen=10)
    add("ad_big", 650, "30M", flag=99, rnext="=", pnext=800, tlen=180)
    add("ad_tlen0", 655, "30M", flag=99, rnext="=", pnext=700, tlen=0)
    add("ad_unpaired", 657, "30M", flag=0, rnext="=", pnext=660, tlen=10)
    add("ad_mate_left", 660, "30M", flag=99, rnext="=", pnext=600, tlen=20)
    add("ad_rev_short", 670, "20M", flag=83, rnext="=", pnext=700, tlen=-40)
    add("ad_fwd_neg", 680, "30M", flag=99, rnext="=", pnext=690, tlen=-5)
    add("ad_other_contig", 685, "20M", flag=97, rnext="chr2", pnext=100, tlen=10)
    # A coverage gap (no reads over 715-819), then =/X/P operators and N bases.
    add("eqx", 820, "10=1X10=")
    add("nbase", 825, "20M")
    add("pad", 830, "5M1P2I5M")
    add("pad_del", 832, "6M1P1D6M")
    # Reads sharing a start, mixing ref and alt.
    for k in range(6):
        add("same%d" % k, 850, "25M", flag=16 if k % 2 else 0,
            mism=(5,) if k % 3 == 0 else (), quals=[15 + (k * 5 + i) % 30 for i in range(25)])
    add("tail", 870, "20M")
    out.sort(key=lambda t: t[0])
    lines = [l for _, l in out]
    # N bases cannot come from build(); patch nbase.
    lines = [patch_n(l) if l.startswith("nbase\t") else l for l in lines]
    return lines


def patch_n(l):
    f = l.split("\t")
    b = list(f[9])
    b[5] = "N"
    f[9] = "".join(b)
    return "\t".join(f)


def random_cigar(rng):
    ops = []
    if rng.random() < 0.15:
        ops.append((rng.randint(1, 3), "H"))
    if rng.random() < 0.3:
        ops.append((rng.randint(1, 12), "S"))
    ops.append((rng.randint(3, 40), "M"))
    for _ in range(rng.choice([0, 0, 1, 1, 2])):
        ops.append((rng.randint(1, 4), rng.choice("ID")))
        ops.append((rng.randint(2, 30), "M"))
    if rng.random() < 0.08:
        ops.append((rng.randint(1, 3), "I"))
    if rng.random() < 0.3:
        ops.append((rng.randint(1, 12), "S"))
    return "".join("%d%s" % (n, op) for n, op in ops)


def chr2_reads(n=320, seed=20261205):
    rng = random.Random(seed)
    out = []
    for i in range(n):
        cigar = random_cigar(rng)
        reflen = sum(k for k, op in parse_cigar(cigar) if op in "MDN=X")
        pos = rng.randint(1, len(REF["chr2"]) - reflen + 1)
        bases = build("chr2", pos, cigar, clip_base=rng.choice("ACGT"), ins_base=rng.choice("ACGT"))
        bases = list(bases)
        for j in range(len(bases)):
            if rng.random() < 0.03:
                bases[j] = OTHER[bases[j]]
        quals = [rng.choice([0, 2, 5, 10, 11, 12, 20, 28, 29, 30, 35, 40, 41, 50, 60])
                 if rng.random() < 0.35 else rng.randint(25, 41) for _ in bases]
        flag, rnext, pnext, tlen = 0, "*", 0, 0
        if rng.random() < 0.5:
            rev = rng.random() < 0.5
            mate_rev = (rng.random() < 0.8) if not rev else (rng.random() < 0.2)
            flag = 1 | (16 if rev else 0) | (32 if mate_rev else 0) | rng.choice([64, 128])
            if rng.random() < 0.1:
                flag |= 8
            rnext = "="
            pnext = max(1, min(len(REF["chr2"]), pos + rng.randint(-60, 60)))
            tlen = rng.choice([0, rng.randint(-150, 150), rng.randint(-60, 60)])
        elif rng.random() < 0.3:
            flag = 16
        out.append((pos, i, line("r%03d" % i, flag, "chr2", pos, cigar, "".join(bases), quals,
                                 rnext=rnext, pnext=pnext, tlen=tlen)))
    out.sort(key=lambda t: (t[0], t[1]))
    return [l for _, _, l in out]


def main():
    header = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chr1\tLN:%d\tM5:fe99a62981ea7dcf87522ff6de76a9af" % len(REF["chr1"]),
        "@SQ\tSN:chr2\tLN:%d\tM5:00b79bab52b11f9115dcd3c3f464ca55" % len(REF["chr2"]),
        "@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA",
    ]
    with open(os.path.join(FIX, "pileup.sam"), "w") as f:
        f.write("\n".join(header + chr1_reads() + chr2_reads()) + "\n")


if __name__ == "__main__":
    main()
