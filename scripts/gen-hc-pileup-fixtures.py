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


# ---------------------------------------------------------------------------------------------
# Reference-confidence model cases (tests/fixtures/hc/refmodel/<case>.sam and <case>.fa).
#
# Each case is one contig "chrR" with its own FASTA. The SAM's "@CO refmodel" line holds the
# section the oracle (scripts/oracle/hc-refmodel-fixtures.jsh) and the Rust test
# (crates/rgatk-hc/tests/refmodel.rs) build: span=<start>-<end> padded=<start>-<end>
# ploidy=<p> call=<pos>:<REF>:<ALT> (a deletion handed in as the one given call). Qualities above
# 93 (not writable in SAM text) are written as 40 and listed in a "ZQ:Z:<offset>:<qual>,..." tag
# that both sides apply after loading. Reads are in coordinate order and all overlap the padded
# span (GATK's AssemblyRegion.add requires both).
# ---------------------------------------------------------------------------------------------

RM_DIR = os.path.join(FIX, "refmodel")


def rm_ref(seed, n, features=()):
    rng = random.Random(seed)
    s = [rng.choice("ACGT") for _ in range(n)]
    for pos, motif in features:
        s[pos - 1:pos - 1 + len(motif)] = list(motif)
    return "".join(s)


def build_on(ref, pos, cigar, mism=(), ins_base="G", clip_base="T"):
    """build() over an explicit reference string."""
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


def ref_len_of(cigar):
    return sum(n for n, op in parse_cigar(cigar) if op in "MDN=X")


class RmCase:
    def __init__(self, name, ref, span, padded, ploidy, call):
        self.name, self.ref, self.span, self.padded, self.ploidy = name, ref, span, padded, ploidy
        cpos, clen = call
        self.call = "%d:%s:%s" % (cpos, ref[cpos - 1:cpos - 1 + clen], ref[cpos - 1])
        self.reads = []

    def add(self, name, pos, cigar, flag=0, mism=(), quals=None, overrides=None, ins_base="G",
            clip_base="T", patch=None, rnext="*", pnext=0, tlen=0, mapq=60):
        bases = list(build_on(self.ref, pos, cigar, mism, ins_base, clip_base))
        for i, b in (patch or {}).items():
            bases[i] = b
        q = list(quals) if quals is not None else flat(len(bases))
        for i, v in (overrides or {}).items():
            q[i] = v
        assert len(q) == len(bases), name
        big = [(i, v) for i, v in enumerate(q) if v > 93]
        q = [40 if v > 93 else v for v in q]
        end = pos + ref_len_of(cigar) - 1
        assert end >= self.padded[0] and pos <= self.padded[1], name
        l = line(name, flag, "chrR", pos, cigar, "".join(bases), q, rnext=rnext, pnext=pnext,
                 tlen=tlen, mapq=mapq)
        if big:
            l += "\tZQ:Z:" + ",".join("%d:%d" % (i, v) for i, v in big)
        self.reads.append((pos, len(self.reads), l))

    def write(self):
        os.makedirs(RM_DIR, exist_ok=True)
        with open(os.path.join(RM_DIR, self.name + ".fa"), "w") as f:
            f.write(">chrR\n")
            for i in range(0, len(self.ref), 60):
                f.write(self.ref[i:i + 60] + "\n")
        header = [
            "@HD\tVN:1.6\tSO:coordinate",
            "@SQ\tSN:chrR\tLN:%d" % len(self.ref),
            "@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA",
            "@CO\trefmodel span=%d-%d padded=%d-%d ploidy=%d call=%s" % (
                self.span + self.padded + (self.ploidy, self.call)),
        ]
        reads = [l for _, _, l in sorted(self.reads, key=lambda t: (t[0], t[1]))]
        with open(os.path.join(RM_DIR, self.name + ".sam"), "w") as f:
            f.write("\n".join(header + reads) + "\n")


def varied_quals(n, k, lo=25, hi=41):
    return [lo + (k * 7 + i * 3) % (hi - lo + 1) for i in range(n)]


def rm_empty():
    ref = rm_ref(101, 300, [(125, "N"), (126, "NN")])
    c = RmCase("refm_empty", ref, (101, 150), (51, 200), 2, (110, 3))
    c.add("pad_left", 30, "30M")
    c.add("pad_left2", 40, "40M", flag=16)
    c.add("pad_right", 160, "35M")
    return c


def rm_depth_steps():
    ref = rm_ref(102, 400)
    c = RmCase("refm_depth_steps", ref, (101, 300), (51, 350), 2, (200, 2))
    for i in range(100):
        mism = tuple(o for o in range(50) if (i * 7 + o) % 53 == 0)
        c.add("ramp%03d" % i, 101 + i, "50M", flag=16 if i % 3 == 0 else 0, mism=mism,
              quals=varied_quals(50, i))
    for i in range(60):
        c.add("block%02d" % i, 200, "50M", flag=16 if i % 2 else 0, quals=varied_quals(50, i, 30, 40))
    for i in range(30):
        mism = (5,) if i % 10 == 0 else ()
        c.add("tail%02d" % i, 230, "45M", mism=mism, quals=varied_quals(45, i, 20, 41))
    return c


def rm_bq6_7():
    ref = rm_ref(103, 200)
    c = RmCase("refm_bq6_7", ref, (51, 120), (1, 170), 2, (80, 2))
    qs = [0, 2, 5, 6, 7, 8, 10, 11, 127, 128, 129, 200, 254, 255]
    for k in range(24):
        start = 40 + (k * 3) % 30
        n = 50
        mism = tuple(o for o in range(n) if (k + o) % 4 == 0)
        over = {o: qs[(k + o) % len(qs)] for o in range(n) if (k * 5 + o) % 3 != 2}
        c.add("bq%02d" % k, start, "%dM" % n, flag=16 if k % 2 else 0, mism=mism, overrides=over)
    # Pure quality-6 and quality-7 alt stacks at one site each.
    for k in range(6):
        c.add("q6alt%d" % k, 60, "40M", mism=(10,), overrides={10: 6})
        c.add("q7alt%d" % k, 61, "40M", mism=(10,), overrides={10: 7})
    return c


def rm_deletion_in_pileup():
    ref = rm_ref(104, 250)
    c = RmCase("refm_deletion_in_pileup", ref, (81, 170), (31, 220), 2, (120, 4))
    for k in range(12):
        c.add("ref%02d" % k, 60 + k * 6, "60M", flag=16 if k % 2 else 0, quals=varied_quals(60, k))
    c.add("del3", 90, "20M3D30M")
    c.add("del3b", 92, "18M3D30M", overrides={17: 5})
    c.add("del_two", 95, "10M1D10M2D20M")
    c.add("del10", 100, "25M10D20M")
    c.add("del_end", 130, "30M1D5M")
    c.add("del_lq", 104, "16M2D10M", quals=flat(26, 8))
    c.add("del_at_call", 110, "10M4D20M")
    c.add("del_after_call", 112, "9M1D20M")
    c.add("del_mism", 140, "10M2D10M", mism=(9, 10))
    return c


def rm_ins_softclip_adjacent():
    ref = rm_ref(105, 250)
    c = RmCase("refm_ins_softclip_adjacent", ref, (81, 170), (31, 220), 2, (130, 2))
    for k in range(8):
        c.add("ref%02d" % k, 70 + k * 10, "50M", quals=varied_quals(50, k))
    c.add("ins2", 90, "20M2I30M")
    c.add("ins_end", 100, "30M3I")
    c.add("ins_start", 105, "3I30M")
    c.add("sc_start", 110, "5S40M")
    c.add("sc_end", 112, "40M6S", flag=16)
    c.add("sc_ins", 115, "3S20M2I20M")
    c.add("ins_del", 118, "10M1I10M1D20M")
    c.add("hc_sc", 120, "2H5S30M")
    c.add("sc_ref", 125, "4S30M", clip_base="A")
    c.add("sc_both", 132, "3S20M3S", quals=[29, 28, 40] + flat(20) + [41, 2, 30])
    c.add("ins_lq", 140, "15M1I15M", overrides={14: 6, 15: 3, 16: 7})
    return c


def rm_overlap_mates():
    ref = rm_ref(106, 300)
    c = RmCase("refm_overlap_mates", ref, (101, 200), (51, 250), 2, (150, 3))
    for k in range(6):
        c.add("ref%02d" % k, 90 + k * 15, "50M", quals=varied_quals(50, k))
    # Overlapping mates (same name), fragment 70.
    c.add("pairA", 110, "50M", flag=99, rnext="=", pnext=130, tlen=70)
    c.add("pairA", 130, "50M", flag=147, rnext="=", pnext=110, tlen=-70, mism=(15,))
    # Short fragment: the forward mate's bases at >= 160 and the reverse mate's at <= 119 are
    # inside the adaptor.
    c.add("pairB", 120, "50M", flag=99, rnext="=", pnext=125, tlen=40, mism=(45,))
    c.add("pairB", 125, "50M", flag=147, rnext="=", pnext=120, tlen=-40)
    # Mates with soft clips (as finalizeRegion would leave them unreverted here).
    c.add("pairC", 140, "5S45M", flag=99, rnext="=", pnext=150, tlen=60)
    c.add("pairC", 150, "45M5S", flag=147, rnext="=", pnext=140, tlen=-60)
    # Reverse mate whose adaptor boundary cuts its start.
    c.add("pairD", 160, "40M", flag=163, rnext="=", pnext=170, tlen=30)
    c.add("pairD", 170, "30M", flag=83, rnext="=", pnext=160, tlen=-30)
    return c


def rm_indel_inform():
    ref = rm_ref(107, 400, [(150, "AAAAAAAAAA"), (200, "CACACACACACACA"), (230, "TGATGATGATGA"),
                            (252, "GGGG")])
    c = RmCase("refm_indel_inform", ref, (101, 280), (51, 286), 2, (150, 3))
    # More than 40 informative reads over 120-190.
    for k in range(50):
        mism = (k % 40 + 5,) if k % 4 == 0 else ()
        c.add("deep%02d" % k, 118 + (k % 5), "70M", flag=16 if k % 2 else 0, mism=mism,
              quals=varied_quals(70, k))
    # Reads starting at the call (first query one past it).
    for k in range(3):
        c.add("atcall%d" % k, 150, "40M")
    # Reads starting before the span (first query at the span start).
    c.add("early", 90, "40M")
    c.add("early_mm", 95, "40M", mism=(8, 9, 30), overrides={8: 35, 9: 12, 30: 41})
    # Reads ending within 10 bases of later positions; a read shorter than 10.
    c.add("short16", 170, "16M")
    c.add("short8", 175, "8M")
    c.add("end_mm", 160, "25M", mism=(20,), overrides={20: 20})
    # STR shifts.
    c.add("str_ca", 190, "40M")
    c.add("str_ca_mm", 192, "40M", mism=(35,), overrides={35: 2})
    c.add("str_tga", 222, "30M")
    c.add("homo", 140, "30M", mism=(25,), overrides={25: 15})
    # Deletions and insertions in the CIGAR.
    c.add("cig_d", 185, "30M2D30M")
    c.add("cig_d1", 195, "20M1D20M", mism=(30,))
    c.add("cig_i", 205, "15M2I25M")
    # An indel with a leading soft clip (the offset quirk).
    c.add("sc_d", 210, "4S20M2D20M", clip_base="C")
    c.add("sc_i", 200, "6S15M1I25M", clip_base="G")
    c.add("sc_only", 215, "5S30M", clip_base="A")
    # IUPAC bases in the read.
    c.add("iupac", 225, "30M", patch={3: "N", 7: "R", 12: "N"})
    # Near the padded end (286).
    c.add("near_end1", 262, "25M")
    c.add("near_end2", 270, "17M")
    c.add("near_end3", 278, "9M")
    c.add("near_end4", 280, "7M", mism=(0,))
    # Past the padded end: the first query finds the reference shorter than the read.
    c.add("past_end1", 262, "39M")
    c.add("past_end2", 266, "30M", mism=(4, 12), overrides={4: 30, 12: 25})
    c.add("past_end3", 268, "30M")
    return c


def rm_gq_over_99():
    ref = rm_ref(108, 200)
    c = RmCase("refm_gq_over_99", ref, (51, 150), (1, 200), 2, (100, 2))
    for k in range(70):
        c.add("hq%02d" % k, 30 + k, "60M", flag=16 if k % 2 else 0)
    return c


def rm_haploid():
    ref = rm_ref(109, 250, [(140, "TTTTTTTT")])
    c = RmCase("refm_haploid", ref, (81, 170), (31, 220), 1, (120, 3))
    for k in range(14):
        mism = (k + 3,) if k % 3 == 0 else ()
        c.add("ref%02d" % k, 60 + k * 6, "60M", flag=16 if k % 2 else 0, mism=mism,
              quals=varied_quals(60, k))
    c.add("del", 95, "20M2D30M")
    c.add("ins", 100, "25M1I25M")
    c.add("lowq", 110, "40M", mism=(5, 6), overrides={5: 6, 6: 7})
    c.add("sc", 130, "3S30M")
    return c


def rm_random():
    rng = random.Random(20261210)
    features = []
    for p in range(150, 1450, 97):
        unit = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 3)))
        features.append((p, (unit * 12)[:rng.randint(6, 14)]))
    ref = rm_ref(110, 1500, features)
    c = RmCase("refm_random", ref, (201, 1300), (101, 1400), 2, (700, 5))
    i = 0
    while i < 420:
        cigar = random_cigar(rng)
        reflen = ref_len_of(cigar)
        pos = rng.randint(80, 1420 - reflen)
        if pos + reflen - 1 < 101 or pos > 1400:
            continue
        nread = sum(n for n, op in parse_cigar(cigar) if op in "MIS=X")
        mism = tuple(j for j in range(nread) if rng.random() < 0.03)
        quals = [rng.choice([0, 2, 5, 6, 7, 10, 12, 20, 28, 30, 40, 41, 60, 127, 128, 200, 255])
                 if rng.random() < 0.3 else rng.randint(25, 41) for _ in range(nread)]
        flag, rnext, pnext, tlen = 0, "*", 0, 0
        if rng.random() < 0.5:
            rev = rng.random() < 0.5
            mate_rev = (rng.random() < 0.8) if not rev else (rng.random() < 0.2)
            flag = 1 | (16 if rev else 0) | (32 if mate_rev else 0) | rng.choice([64, 128])
            if rng.random() < 0.1:
                flag |= 8
            rnext = "="
            pnext = max(1, min(1500, pos + rng.randint(-60, 60)))
            tlen = rng.choice([0, rng.randint(-150, 150), rng.randint(-60, 60)])
        elif rng.random() < 0.3:
            flag = 16
        patch = {j: "N" for j in range(nread) if rng.random() < 0.005}
        c.add("r%03d" % i, pos, cigar, flag=flag, mism=mism, quals=quals,
              ins_base=rng.choice("ACGT"), clip_base=rng.choice("ACGT"), patch=patch,
              rnext=rnext, pnext=pnext, tlen=tlen)
        i += 1
    return c


def write_refmodel_cases():
    for make in (rm_empty, rm_depth_steps, rm_bq6_7, rm_deletion_in_pileup,
                 rm_ins_softclip_adjacent, rm_overlap_mates, rm_indel_inform, rm_gq_over_99,
                 rm_haploid, rm_random):
        make().write()


def main():
    header = [
        "@HD\tVN:1.6\tSO:coordinate",
        "@SQ\tSN:chr1\tLN:%d\tM5:fe99a62981ea7dcf87522ff6de76a9af" % len(REF["chr1"]),
        "@SQ\tSN:chr2\tLN:%d\tM5:00b79bab52b11f9115dcd3c3f464ca55" % len(REF["chr2"]),
        "@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA",
    ]
    with open(os.path.join(FIX, "pileup.sam"), "w") as f:
        f.write("\n".join(header + chr1_reads() + chr2_reads()) + "\n")
    write_refmodel_cases()


if __name__ == "__main__":
    main()
