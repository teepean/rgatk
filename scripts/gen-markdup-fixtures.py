#!/usr/bin/env python3
"""Deterministically emit tests/fixtures/markdup/*.sam and the CRAM test reference
tests/fixtures/markdup/ref.fa (+ .fai) (committed; this script is only a convenience for editing
them).  Usage: scripts/gen-markdup-fixtures.py [outdir]
"""
import os
import random
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "tests", "fixtures", "markdup")


def seq(n, k=0):
    """ACGT cycle: contains no homopolymer, so every base is its own run."""
    return "".join("ACGT"[(i + k) % 4] for i in range(n))


def mk(prefix, n, suffix=""):
    """prefix + ACGT cycle (no homopolymer joins) + suffix, total length n."""
    mid = n - len(prefix) - len(suffix)
    assert mid >= 0
    k = 0
    while "ACGT"[k % 4] == (prefix[-1] if prefix else "") or \
            (suffix and "ACGT"[(k + mid - 1) % 4] == suffix[0]):
        k += 1
    return prefix + "".join("ACGT"[(i + k) % 4] for i in range(mid)) + suffix


def qlen(c):
    n, num = 0, ""
    for ch in c:
        if ch.isdigit():
            num += ch
        else:
            if ch in "MIS=X":
                n += int(num)
            num = ""
    return n


def qual_str(q, n):
    if isinstance(q, int):
        return chr(q + 33) * n
    if isinstance(q, str):
        assert len(q) == n, (q, n)
        return q
    assert len(q) == n
    return "".join(chr(x + 33) for x in q)


def read(name, flag, ref, pos, cigar, q=30, s=None, rg="rg1", tags=(), mapq=60,
         rnext="*", pnext=0, tlen=0, n=None, norg=False):
    """q=None writes QUAL `*`; s="*" writes SEQ `*` (and needs q=None)."""
    if cigar == "*":
        assert n
    else:
        n = qlen(cigar)
    assert 30 <= n <= 80, (name, n)
    s = s if s is not None else seq(n)
    assert len(s) == n or (s == "*" and q is None)
    t = list(tags)
    if not norg and rg is not None:
        t.insert(0, "RG:Z:" + rg)
    f = [name, str(flag), ref, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen),
         s, "*" if q is None else qual_str(q, n)] + t
    return "\t".join(f)


def header(rgs, pgs=(), extra=()):
    h = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:100000", "@SQ\tSN:chr2\tLN:100000"]
    h += list(rgs) + list(pgs) + list(extra)
    return h


RG1 = "@RG\tID:rg1\tSM:s1\tLB:lib1\tPL:ULTIMA\tFO:TGCA"
RGNOFO = "@RG\tID:rg1\tSM:s1\tLB:lib1\tPL:ULTIMA"


# ---------------------------------------------------------------- ref.fa (CRAM test reference)
# Every @SQ of every fixture (checked in write()). chr1 has a lowercase stretch and an N run, which
# CRAM decoders treat differently (htsjdk upper-cases the reference; noodles copies it verbatim).
REF_RNG = random.Random(20261204)
REF = {}
for _name, _len in [("chr1", 100000), ("chr2", 100000)] + [("ctg%02d" % i, 2000) for i in range(1, 31)]:
    REF[_name] = "".join(REF_RNG.choice("ACGT") for _ in range(_len))
REF_LOWER = (20000, 20050)   # 0-based half-open: chr1:20001-20050 lowercase
REF_NRUN = (21000, 21020)    # chr1:21001-21020 N
_c = REF["chr1"]
REF["chr1"] = (_c[:REF_LOWER[0]] + _c[REF_LOWER[0]:REF_LOWER[1]].lower() + _c[REF_LOWER[1]:REF_NRUN[0]]
               + "N" * (REF_NRUN[1] - REF_NRUN[0]) + _c[REF_NRUN[1]:])
assert len(REF["chr1"]) == 100000


def write_ref():
    """ref.fa with 60-base lines and its samtools-style .fai."""
    width = 60
    fa, fai, off = [], [], 0
    for name, s in REF.items():
        head = ">" + name + "\n"
        off += len(head)
        fai.append("%s\t%d\t%d\t%d\t%d" % (name, len(s), off, width, width + 1))
        body = "".join(s[i:i + width] + "\n" for i in range(0, len(s), width))
        off += len(body)
        fa.append(head + body)
    with open(os.path.join(OUT, "ref.fa"), "w") as fh:
        fh.write("".join(fa))
    with open(os.path.join(OUT, "ref.fa.fai"), "w") as fh:
        fh.write("\n".join(fai) + "\n")


def ref_bases(contig, pos, n):
    """n reference bases from 1-based pos, upper-cased (what a read matching the reference holds)."""
    return REF[contig][pos - 1:pos - 1 + n].upper()


def write(name, hdr, reads):
    for line in hdr:
        if line.startswith("@SQ\t"):
            f = dict(x.split(":", 1) for x in line.split("\t")[1:])
            assert f["SN"] in REF and len(REF[f["SN"]]) == int(f["LN"]), (name, line)
    path = os.path.join(OUT, name + ".sam")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write("\n".join(hdr + list(reads)) + "\n")


def runq(s, first, inner, rev=False):
    """Per-base quals: the first base of each homopolymer in the *synthesis*
    direction (left for forward, right for reverse) gets `first`, others `inner`."""
    idx = range(len(s) - 1, -1, -1) if rev else range(len(s))
    q = [0] * len(s)
    last = None
    for i in idx:
        q[i] = first if s[i] != last else inner
        last = s[i]
    return q


os.makedirs(OUT, exist_ok=True)
write_ref()

# ---------------------------------------------------------------- basic
BASIC = [
    read("b_s1", 0, "chr1", 1000, "40M", 30),   # 1200
    read("b_s2", 0, "chr1", 1000, "40M", 35),   # 1400  keeper
    read("b_s3", 0, "chr1", 1000, "40M", 20),   # 800
    read("b_t1", 0, "chr1", 2000, "40M", 30),   # tie: earlier kept
    read("b_t2", 0, "chr1", 2000, "40M", 30),
    read("b_u1", 0, "chr1", 3000, "40M", 30),   # unique
]
write("basic", header([RG1]), BASIC)

# ---------------------------------------------------------------- strands
write("strands", header([RG1]), [
    # reverse, identical start and end: dups under every arg set
    read("s_a1", 16, "chr1", 1000, "40M", 30),
    read("s_a2", 16, "chr1", 1000, "40M", 35),
    # reverse, same alignment end 2039, starts 5 apart: dups only when the start end is ignored
    read("s_b1", 16, "chr1", 2000, "40M", 30),
    read("s_b2", 16, "chr1", 2005, "35M", 35),
    # forward + reverse over the same start: different orientation, never dups
    read("s_c_fwd", 0, "chr1", 3000, "40M", 30),
    read("s_c_rev", 16, "chr1", 3000, "40M", 35),
    # reverse, same end 4039, starts 2 apart: dups when end uncertainty >= 2
    read("s_d1", 16, "chr1", 4000, "40M", 30),
    read("s_d2", 16, "chr1", 4002, "38M", 35),
    # forward, same start, ends 5 apart (forward counterpart of s_b)
    read("s_e1", 0, "chr1", 5000, "40M", 30),
    read("s_e2", 0, "chr1", 5000, "45M", 35),
    # orientation only: reverse alignment END (6000) == forward alignment START (6000).
    # Never dups; under flowdefault (read1 only) nothing but orientation separates them.
    read("s_f_fwd", 0, "chr1", 6000, "40M", 30),
    read("s_f_rev", 16, "chr1", 5961, "40M", 35),
    # same with clips: unclipped reverse end == unclipped forward start (7000);
    # aligned coordinates differ (7005 vs 6995)
    read("s_g_fwd", 0, "chr1", 7005, "5S35M", 30),
    read("s_g_rev", 16, "chr1", 6961, "35M5S", 35),
])

# ---------------------------------------------------------------- ends
write("ends", header([RG1]), [
    read("e_0a", 0, "chr1", 1000, "40M", 30),   # end 1039
    read("e_0b", 0, "chr1", 1000, "40M", 31),   # end 1039 (diff 0)
    read("e_1", 0, "chr1", 1000, "41M", 32),    # 1040 (diff 1)
    read("e_2", 0, "chr1", 1000, "42M", 33),    # 1041 (diff 2)
    read("e_3", 0, "chr1", 1000, "43M", 34),    # 1042 (diff 3)
    read("e_6", 0, "chr1", 1000, "46M", 35),    # 1045 (diff 6)
    # starts differ by 1, same end 5039 (start uncertainty 1)
    read("e_s0", 0, "chr1", 5000, "40M", 30),
    read("e_s1", 0, "chr1", 5001, "39M", 35),
    # starts differ by 2, same end 6039
    read("e_t0", 0, "chr1", 6000, "40M", 30),
    read("e_t2", 0, "chr1", 6002, "38M", 35),
    # FLOW_SKIP_FIRST_N_FLOWS 2 (variants): same start 8000 and end, different first homopolymers.
    # Skipping 2 flows moves the (certain) start by the length of the first hmers: 8006, 8002, 8004, 8008
    # -> separate groups under variants (start uncertainty 1), one dup set otherwise.
    read("k_t5g", 0, "chr1", 8000, "40M", 30, s=mk("TTTTTG", 40)),   # T5 G1 -> +6
    read("k_tg", 0, "chr1", 8000, "40M", 31, s=mk("TGC", 40)),       # T1 G1 -> +2
    read("k_a4", 0, "chr1", 8000, "40M", 32, s=mk("AAAAC", 40)),     # leading A (3 flows past T): +4
    read("k_g8", 0, "chr1", 8000, "40M", 33, s=mk("GGGGGGGGT", 40)), # leading G (1 flow past T): +8
    # different starts, equal skipped start (8503): dups only under variants
    read("k_w1", 0, "chr1", 8500, "40M", 30, s=mk("TTG", 40)),       # +3
    read("k_w2", 0, "chr1", 8501, "39M", 35, s=mk("TG", 39)),        # +2
    # reverse: skipping runs from the 3' end of the alignment. same start, ends 9039 vs 9038, skipped end 9036
    read("k_r1", 16, "chr1", 9000, "40M", 30, s=mk("", 40, "CGTT")),  # T2 G1 -> -3
    read("k_r2", 16, "chr1", 9000, "39M", 35, s=mk("", 39, "CGT")),   # T1 G1 -> -2
])

# ---------------------------------------------------------------- clipping
write("clipping", header([RG1]), [
    # forward, leading soft clip: aligned start equal, unclipped start differs
    read("c_f1", 0, "chr1", 1000, "5S35M", 30),
    read("c_f2", 0, "chr1", 1000, "35M", 35),
    # forward, trailing soft vs hard clip vs none: aligned end equal, unclipped end differs
    read("c_g1", 0, "chr1", 2000, "35M5S", 30),
    read("c_g2", 0, "chr1", 2000, "35M5H", 31),
    read("c_g3", 0, "chr1", 2000, "35M", 35),
    # reverse, trailing soft clip: aligned end equal, unclipped end differs
    read("c_r1", 16, "chr1", 3000, "35M5S", 30),
    read("c_r2", 16, "chr1", 3000, "35M", 35),
    # reverse, leading hard clip
    read("c_s1", 16, "chr1", 4000, "5H35M", 30),
    read("c_s2", 16, "chr1", 4000, "35M", 35),
    # forward, both ends, hard + soft combined
    read("c_h1", 0, "chr1", 6000, "2H3S30M4S2H", 30),
    read("c_h2", 0, "chr1", 6000, "30M", 35),
    # reverse, both ends clipped, vs plain
    read("c_i1", 16, "chr1", 7000, "3S30M4S2H", 30),
    read("c_i2", 16, "chr1", 7000, "30M", 35),
])

# ---------------------------------------------------------------- no_flow_order
write("no_flow_order", header([RGNOFO]), [
    read("n_a1", 0, "chr1", 1000, "40M", 30),
    read("n_a2", 0, "chr1", 1000, "40M", 35),
    # unclipped coordinates are identical (1995..2034) though aligned starts differ
    read("n_b1", 0, "chr1", 2000, "5S35M", 30),
    read("n_b2", 0, "chr1", 1995, "40M", 35),
    # reverse: unclipped 3000..3039 for both, aligned ends differ
    read("n_c1", 16, "chr1", 3000, "35M5S", 30),
    read("n_c2", 16, "chr1", 3000, "40M", 35),
    # orientation only: unclipped reverse end == unclipped forward start (7000)
    read("n_d_fwd", 0, "chr1", 7005, "5S35M", 30),
    read("n_d_rev", 16, "chr1", 6961, "35M5S", 35),
])

# ---------------------------------------------------------------- tm_tags
def tmread(name, flag, pos, cigar, q, tm):
    return read(name, flag, "chr1", pos, cigar, q, tags=([] if tm is None else ["tm:Z:" + tm]))

tm = []
# same start/end set; Z has the HIGHEST quality so it loses only through the insignificant-end score of -1
for fl, base, p in ((0, 1000, "f"), (16, 2000, "r")):
    tm += [
        tmread("t_%s_A" % p, fl, base, "40M", 30, "A"),
        tmread("t_%s_Q" % p, fl, base, "40M", 31, "Q"),
        tmread("t_%s_AQ" % p, fl, base, "40M", 33, "AQ"),
        tmread("t_%s_none" % p, fl, base, "40M", 34, None),
        tmread("t_%s_Z" % p, fl, base, "40M", 40, "Z"),
        tmread("t_%s_none44" % p, fl, base + (0 if fl == 0 else -4), "44M", 36, None),
    ]
# uncertain end differs from the set's (fwd end / rev start): joins the set only if the end is insignificant
tm += [
    tmread("t_f_Zend", 0, 1000, "36M", 40, "Z"),     # end 1035, tm Z -> insignificant under end-quality/variants
    tmread("t_f_Qend", 0, 1000, "37M", 40, "Q"),     # end 1036: known end (endquality) vs insignificant (variants)
    tmread("t_r_Zend", 16, 2004, "36M", 40, "Z"),    # start 2004 (end 2039)
    tmread("t_r_Qend", 16, 2003, "37M", 40, "Q"),    # start 2003 (end 2039)
]
# clipped reads: tm decides whether the unclipped end is used; aligned coords differ
tm += [
    tmread("t_f_clipA", 0, 3000, "35M5S", 30, "A"),    # aligned end 3034, unclipped 3039
    tmread("t_f_clipZ", 0, 3000, "35M5S", 40, "Z"),    # end insignificant under end-quality args
    tmread("t_f_plain", 0, 3000, "40M", 35, None),     # end 3039
    tmread("t_r_clipA", 16, 4005, "5S35M", 30, "A"),   # aligned start 4005, unclipped 4000
    tmread("t_r_clipZ", 16, 4005, "5S35M", 40, "Z"),
    tmread("t_r_plain", 16, 4000, "40M", 35, None),
    # Q + clipping: endquality (Q known end -> unclipped 5039) keeps clipQ; variants (Q insignificant) keeps plain2
    tmread("t_f_clipQ", 0, 5000, "35M5S", 40, "Q"),
    tmread("t_f_plain2", 0, 5000, "40M", 35, None),
    tmread("t_r_clipQ", 16, 4505, "5S35M", 40, "Q"),   # unclipped start 4500
    tmread("t_r_plain2", 16, 4500, "40M", 35, None),
]
write("tm_tags", header([RG1]), tm)

# ---------------------------------------------------------------- qcfail
write("qcfail", header([RG1]), [
    read("q_bad", 512, "chr1", 1000, "40M", 40),    # highest quals, QC-fail
    read("q_ok1", 0, "chr1", 1000, "40M", 20),
    read("q_ok2", 0, "chr1", 1000, "40M", 25),      # keeper
    read("q_rbad1", 16 + 512, "chr1", 3000, "40M", 40),
    read("q_rbad2", 16 + 512, "chr1", 3000, "40M", 30),   # both fail: this one has the higher score
    read("q_rok", 16, "chr1", 3000, "40M", 12),           # quals < 15 -> score 0, still beats the QC-fail reads
])

# ---------------------------------------------------------------- quals
S = "AAAATTTGGCCCCAAATTGGGCCAATTGGCCAAGGTTCCA"  # 40 bp, homopolymer runs
assert len(S) == 40
quals = []
# forward set at 1000
quals += [
    read("u_f_all14", 0, "chr1", 1000, "40M", 14, s=S),                       # score 0
    read("u_f_all15", 0, "chr1", 1000, "40M", 15, s=S),                       # 600
    read("u_f_start14", 0, "chr1", 1000, "40M", runq(S, 14, 40), s=S),        # 0 despite inner 40s
    read("u_f_start16", 0, "chr1", 1000, "40M", runq(S, 16, 2), s=S),         # 640 keeper
    read("u_f_rightHi", 0, "chr1", 1000, "40M", runq(S, 2, 40), s=S),         # run starts 2: 0
]
# forward direction check: leftmost of run high wins over rightmost of run high
quals += [
    read("u_g_rightHi", 0, "chr1", 2000, "40M", runq(S, 2, 40, rev=True), s=S),  # forward: starts=left=2 -> 0
    read("u_g_leftHi", 0, "chr1", 2000, "40M", runq(S, 40, 2), s=S),             # keeper
]
# reverse: effective qual is taken at the RIGHT end of each run
quals += [
    read("u_r_leftHi", 16, "chr1", 3000, "40M", runq(S, 40, 2), s=S),            # reverse: right end of runs low -> few
    read("u_r_rightHi", 16, "chr1", 3000, "40M", runq(S, 40, 2, rev=True), s=S), # keeper
]
# threshold 14 vs 15, reverse
quals += [
    read("u_r_all15", 16, "chr1", 4000, "40M", 15, s=S),   # 600 keeper
    read("u_r_all14", 16, "chr1", 4000, "40M", 14, s=S),   # 0
]
# mixed above/below threshold inside a run start pattern, forward
mixq = [15 if i % 2 == 0 else 14 for i in range(40)]
quals += [
    read("u_h_mix", 0, "chr1", 5000, "40M", mixq, s=seq(40)),       # no homopolymers: 20 * 15 = 300
    read("u_h_all14", 0, "chr1", 5000, "40M", 14, s=seq(40)),    # 0
    read("u_h_17", 0, "chr1", 5000, "40M", 17, s=seq(40, 1)),       # 680 keeper
]
# forward threshold: 14 (score 0) vs 15 (600), decisive
quals += [
    read("u_k_14", 0, "chr1", 6000, "40M", 14, s=seq(40, 2)),
    read("u_k_15", 0, "chr1", 6000, "40M", 15, s=seq(40, 2)),   # keeper
]
# threshold too low (counting qual-14 bases): P would score 560 > Q's 200; correct scores 0 vs 200
quals += [
    read("u_m_all14", 0, "chr1", 7000, "40M", 14, s=seq(40, 3)),
    read("u_m_ten20", 0, "chr1", 7000, "40M", [20] * 10 + [2] * 30, s=seq(40, 3)),   # keeper: 200
]
# threshold too high (> 15): all-15 read scores 600, other 200; wrong threshold gives 0 vs 200
quals += [
    read("u_n_all15", 0, "chr1", 7500, "40M", 15, s=seq(40, 1)),                      # keeper: 600
    read("u_n_ten20", 0, "chr1", 7500, "40M", [20] * 10 + [2] * 30, s=seq(40, 1)),    # 200
]
# FLOW_END_QUALITY_STRATEGY: a homopolymer crossing the 10-base window pulls in the quality beyond it.
# Head: G-run at idx 7..12 with qual 5 at idx 11. e_hp (first in file) scores min=5; e_nohp has the same
# quals but no run, so the low base is outside the window: min=40 and it must win.
hq = [40] * 40
hq[11] = 5
hs = seq(40)[:7] + "GGGGGG" + seq(40)[13:]
hs = hs[:13] + ("T" if hs[13] == "G" else hs[13]) + hs[14:]
quals += [
    read("u_e_hphead", 0, "chr1", 9000, "40M", hq, s=hs),
    read("u_e_nohphead", 0, "chr1", 9000, "40M", hq, s=seq(40)),                # keeper under endquality
]
# Tail: run at idx 27..32 (window is idx 30..39), low qual at idx 28
tq = [40] * 40
tq[28] = 5
ts = seq(40)[:27] + "CCCCCC" + seq(40)[33:]
ts = ts[:26] + ("A" if ts[26] == "C" else ts[26]) + ts[27:]
ts = ts[:33] + ("T" if ts[33] == "C" else ts[33]) + ts[34:]
quals += [
    read("u_e_hptail", 0, "chr1", 9500, "40M", tq, s=ts),
    read("u_e_nohptail", 0, "chr1", 9500, "40M", tq, s=seq(40)),                # keeper under endquality
]
write("quals", header([RG1]), quals)

# ---------------------------------------------------------------- mixed
PGS = ["@PG\tID:pgA\tPN:aligner\tVN:1.0", "@PG\tID:pgB\tPN:other\tVN:2.0\tPP:pgA",
       "@PG\tID:pgC\tPN:third\tVN:3.0\tPP:pgB"]
mx = [
    read("m_dup1", 0, "chr1", 1000, "40M", 30, tags=["PG:Z:pgA", "DT:Z:LB"]),
    read("m_keep", 0, "chr1", 1000, "40M", 35, tags=["PG:Z:pgB", "DT:Z:LB"]),
    read("m_nopg", 0, "chr1", 1000, "40M", 20),
    read("m_sec", 256 + 1024, "chr1", 1000, "40M", 30, tags=["PG:Z:pgA"]),
    read("m_supp", 2048 + 16, "chr1", 1000, "40M", 30, tags=["PG:Z:pgB"]),
    read("m_suppf", 2048, "chr1", 1000, "40M", 30),
    read("m_unmapped_placed", 4, "chr1", 1000, "*", 30, n=40, mapq=0, tags=["PG:Z:pgA"]),
    read("m_unmapped_placed_dup", 4 + 1024, "chr1", 1000, "*", 30, n=40, mapq=0, tags=["DT:Z:LB"]),
    read("m_pair_mu", 1 + 8 + 64, "chr1", 1000, "40M", 25, rnext="=", pnext=1000, tags=["PG:Z:pgB"]),
    read("m_pair_mu", 1 + 4 + 128, "chr1", 1000, "*", 30, n=40, mapq=0, rnext="=", pnext=1000),
    read("m_preflag", 1024, "chr1", 3000, "40M", 30, tags=["PG:Z:pgA"]),
    # reverse dup set
    read("m_rdup", 16, "chr1", 5000, "40M", 20, tags=["PG:Z:pgB"]),
    read("m_rkeep", 16, "chr1", 5000, "40M", 30),
    # chr2: pre-existing 0x400 on the keeper, none on the dup
    read("m_c2_keep", 1024, "chr2", 100, "40M", 35, tags=["PG:Z:pgA", "DT:Z:SQ"]),
    read("m_c2_dup", 0, "chr2", 100, "40M", 30, tags=["PG:Z:pgB"]),
    # unplaced unmapped at the end
    read("m_u1", 4, "*", 0, "*", 30, n=40, mapq=0),
    read("m_u2", 4, "*", 0, "*", 30, n=40, mapq=0, tags=["PG:Z:pgC"]),
    read("m_u3", 4 + 1024, "*", 0, "*", 30, n=40, mapq=0, tags=["PG:Z:pgA"]),
    read("m_u4", 4, "*", 0, "*", 30, n=40, mapq=0, tags=["PG:Z:pgC", "DT:Z:LB"]),
]
# every read, including the unmapped ones, carries RG:Z:rg1
write("mixed", header([RG1], PGS), mx)

# ---------------------------------------------------------------- libraries
RGS = ["@RG\tID:rg1\tSM:s1\tLB:libA\tPL:ULTIMA\tFO:TGCA",
       "@RG\tID:rg2\tSM:s1\tLB:libA\tPL:ULTIMA\tFO:TGCA",
       "@RG\tID:rg3\tSM:s1\tLB:libB\tPL:ULTIMA\tFO:TGCA",
       "@RG\tID:rg4\tSM:s1\tPL:ULTIMA\tFO:TGCA"]
lb = [
    read("l_a1", 0, "chr1", 1000, "40M", 30, rg="rg1"),
    read("l_a2", 0, "chr1", 1000, "40M", 35, rg="rg2"),      # keeper of libA
    read("l_b", 0, "chr1", 1000, "40M", 40, rg="rg3"),       # libB alone
    read("l_n1", 0, "chr1", 1000, "40M", 30, rg="rg4"),
    read("l_n2", 0, "chr1", 1000, "40M", 32, rg="missing"),  # same Unknown Library as rg4
    read("l_c1", 0, "chr1", 5000, "40M", 30, rg="rg1"),      # singletons per library
    read("l_c2", 0, "chr1", 5000, "40M", 30, rg="rg3"),
    read("l_c3", 0, "chr1", 5000, "40M", 30, rg="rg4"),
    read("l_d1", 16, "chr1", 7000, "40M", 30, rg="rg1"),
    read("l_d2", 16, "chr1", 7000, "40M", 31, rg="rg2"),
    read("l_d3", 16, "chr1", 7000, "40M", 32, rg="rg3"),
]
write("libraries", header(RGS), lb)

# ---------------------------------------------------------------- read_names
def nm(name, pos, q, flag=0):
    return read(name, flag, "chr1", pos, "40M", q)

rn = [
    # equal-score sets; sort order is by (tile, x, y), not file order
    nm("A:1:FC:1:1101:200:300", 1000, 30),   # 7 fields
    nm("B:1:FC:1:1101:100:300", 1000, 30),
    nm("C:1:FC:1:1101:100:200", 1000, 30),   # smallest -> keeper
    # 5-field name M (tile 2000) is first in the file; 7-field D (tile 1101) is last and must win by tile.
    # A parser that rejects 5-field names would give M tile -1 and keep M.
    nm("M:1:2000:6:7", 2000, 30),
    nm("D:1:FC:1:1101:1:1", 2000, 30),
    # the brief's 5-field style name; 5-field parse gives tile 5, x 6, y 7
    nm("E:1:FC:1:6:1:1", 2500, 30),
    nm("M:1101:5:6:7", 2500, 30),            # keeper (tile 5 < 6)
    # field counts other than 5 and 7 mean "no location" (-1,-1,-1): the odd-named read comes second in
    # the file and wins only if it is NOT parsed (a parsed tile 1 would lose to tile 0)
    nm("V:1:FC:1:0:0:0", 9000, 30),
    nm("1:2:3", 9000, 30),                   # 3 fields
    nm("V:1:FC:1:0:0:0x", 9100, 30),
    nm("n:1:2:3", 9100, 30),                 # 4 fields
    nm("V:1:FC:1:0:0:0y", 9200, 30),
    nm("n:m:1:2:3:4", 9200, 30),             # 6 fields
    # tile overflow: 65537 -> short 1 sorts before tile 2
    nm("T:1:FC:1:2:5:5", 3000, 30),
    nm("T:1:FC:1:65537:5:5", 3000, 30),
    # x overflow: 40000 -> -25536 sorts before 100
    nm("X:1:FC:1:7:100:5", 4000, 30),
    nm("X:1:FC:1:7:40000:5", 4000, 30),
    # y overflow: 70000 -> 4464 vs 5000; 4464 smaller; and 40000 -> -25536
    nm("Y:1:FC:1:7:9:5000", 5000, 30),
    nm("Y:1:FC:1:7:9:70000", 5000, 30),
    nm("Y:1:FC:1:7:9:40000", 5000, 30),
    # unparsable names default to tile/x/y = -1 and sort before parsed ones
    nm("P:1:FC:1:3:3:3", 6000, 30),
    nm("read_abc:def:ghi:jkl", 6000, 30),
    nm("plainname", 6000, 30),
    nm("12345", 6500, 30),                   # numeric but < 3 fields
    nm("Z:1:FC:1:-3:5:5", 6500, 30),         # negative tile -3 < -1: wins
    # name whose last field has trailing junk: rapidParseInt takes leading digits
    nm("J:1:FC:1:8:9:10abc", 7000, 30),
    nm("J:1:FC:1:8:9:5", 7000, 30),
    # score differences still beat location order
    nm("S:1:FC:1:9:9:9", 8000, 20),
    nm("S:1:FC:1:1:1:1", 8000, 10),
]
write("read_names", header([RG1]), rn)

# ---------------------------------------------------------------- existing_pg
EPG = ["@PG\tID:MarkDuplicates\tPN:MarkDuplicates\tVN:old\tCL:MarkDuplicates",
       "@PG\tID:MarkDuplicates.1\tPN:MarkDuplicates\tVN:old\tCL:MarkDuplicates\tPP:MarkDuplicates"]
write("existing_pg", header([RG1], EPG), [
    read("p_a", 0, "chr1", 1000, "40M", 30, tags=["PG:Z:MarkDuplicates"]),
    read("p_b", 0, "chr1", 1000, "40M", 35, tags=["PG:Z:MarkDuplicates.1"]),
    read("p_c", 0, "chr1", 1000, "40M", 20),
    read("p_d", 0, "chr1", 2000, "40M", 30, tags=["PG:Z:MarkDuplicates"]),
])

# ---------------------------------------------------------------- run_dates
# htsjdk re-parses every @RG DT (SAMTextHeaderCodec.parseRGLine, htsjdk DateParser, lenient UTC
# GregorianCalendar) and writes it back as yyyy-MM-dd'T'HH:mm:ssZ in the JVM's default time zone
# (golden is generated with TZ=America/St_Johns: -0330 / -0230 DST). Found on real Ultima data:
# DT:2024-01-11T14:03:56-0800 came out as 2024-01-12T00:03:56+0200 on a machine in EET.
DTS = [
    "2024-01-11T14:03:56-0800",        # Ultima form: offset without colon
    "2024-07-01T12:00:00Z",            # summer: DST offset
    "2019-03-14",                      # date only: midnight UTC
    "2024-01-11T14:03:56.789+05:30",   # fraction (dropped), offset with colon
    "2024-01-11T14:03",                # no seconds, no zone: UTC
    "2024-01-11T14:03:56+08",          # offset hours only
    "2024-13-40T25:61:61Z",            # lenient overflow of every field
    "2024",                            # year only
    "2024-01-11T14:03:56.5-1",         # one-digit fraction and offset
    "2024-01-11T14:03Z",               # minutes then Z
    "1969-12-31T23:59:59.999Z",        # before the epoch: millisecond truncation toward zero
    "2024-03-10T05:30:00Zjunk",        # anything after Z is ignored
    "Unknown run date",                # unparseable (no digits): kept verbatim
]
RGDT = ["@RG\tID:dt%d\tSM:s1\tLB:lib1\tPL:ULTIMA\tFO:TGCA\tDT:%s" % (i, d)
        for i, d in enumerate(DTS)]
write("run_dates", header(RGDT), [
    read("dt_a", 0, "chr1", 1000, "40M", 30, rg="dt0"),
    read("dt_b", 0, "chr1", 1000, "40M", 20, rg="dt1"),
    read("dt_c", 16, "chr1", 3000, "40M", 30, rg="dt2"),
])

# ---------------------------------------------------------------- paired_error
write("paired_error", header([RG1]), [
    read("pe_1", 99, "chr1", 1000, "40M", 30, rnext="=", pnext=1100, tlen=140),
    read("pe_1", 147, "chr1", 1100, "40M", 30, rnext="=", pnext=1000, tlen=-140),
])

# ---------------------------------------------------------------- empty
write("empty", header([RG1]), [])

# ---------------------------------------------------------------- cram_edges
# Records whose CRAM round trip is not trivial (docs/superpowers/results/2026-12-markdup-cram.md,
# "CRAM decode/encode facts"); also a Phase 1 BAM fixture.
def sub(s, i, base=None):
    """s with position i replaced by `base` (default: a different ACGT base)."""
    if base is None:
        base = "ACGT"[("ACGT".index(s[i].upper()) + 1) % 4] if s[i].upper() in "ACGT" else "A"
    return s[:i] + base + s[i + 1:]


MD_OK_POS = 10001
md_ok_ref = ref_bases("chr1", MD_OK_POS, 40)
LC_POS = REF_LOWER[0] + 11       # 40 bases inside the lowercase stretch
NRUN_POS = REF_NRUN[0] - 9       # bases 10..29 of the read face the N run
n_read = ref_bases("chr1", NRUN_POS, 40)
n_read = n_read[:20] + "ACGTACGTAC" + n_read[30:]   # read N over the first half of the run, ACGT over the rest
iupac = ref_bases("chr1", 30001, 40)
for _i, _b in ((3, "R"), (10, "Y"), (20, "K"), (30, "M"), (35, "N")):
    iupac = sub(iupac, _i, _b)
ALL_TAGS = [  # SAM `i` values chosen so samtools stores each BAM integer type
    "XM:Z:hello world", "XA:A:x", "Bg:B:f,1.5,-2", "XC:i:-5", "XD:i:200", "XE:i:-300",
    "XF:i:300", "XG:i:-70000", "XH:i:3000000000", "XJ:i:100", "XK:i:70000", "XL:f:1.5",
    "XN:H:1AE3", "Ba:B:c,-1,2", "Bb:B:C,1,255", "Bc:B:s,-300,2", "Bd:B:S,1,60000",
    "Be:B:i,-70000,1", "Bf:B:I,1,3000000000",
]
write("cram_edges", header([RG1]), [
    # htslib elides MD/NM equal to what it would compute (and regenerates them on decode)
    read("md_ok", 0, "chr1", MD_OK_POS, "40M", 30, s=sub(md_ok_ref, 10),
         tags=["MD:Z:10%s29" % md_ok_ref[10], "NM:i:1"]),
    read("md_wrong", 0, "chr1", 11001, "40M", 30, s=ref_bases("chr1", 11001, 40),
         tags=["MD:Z:20A19", "NM:i:3"]),
    # lowercase reference: matching bases and one substitution
    read("lc_read", 0, "chr1", LC_POS, "40M", 30, s=sub(ref_bases("chr1", LC_POS, 40), 5)),
    read("n_read", 0, "chr1", NRUN_POS, "40M", 30, s=n_read),
    read("iupac", 0, "chr1", 30001, "40M", 30, s=iupac),
    # unmapped but placed, no QUAL, MAPQ != 0 (CRAM stores no MAPQ for unmapped reads)
    read("unmapped_noqual", 4, "chr1", 40001, "*", None, n=40, mapq=7),
    read("sec_noseq", 256, "chr1", 40001, "40M", None, s="*"),
    # mapped read and its unmapped mate placed beside it (htslib attaches them)
    read("pair_mu", 1 + 8 + 64, "chr1", 50001, "40M", 25, rnext="=", pnext=50001),
    read("pair_mu", 1 + 4 + 128, "chr1", 50001, "*", 30, n=40, mapq=0, rnext="=", pnext=50001),
    # unpaired reads with mate fields and pair-only FLAG bits set: 0x40|0x20|0x8, and 0x2|0x80
    read("mate_fields", 64 + 32 + 8, "chr1", 55001, "40M", 30, rnext="chr2", pnext=500, tlen=77),
    read("pair_bits", 2 + 128, "chr1", 56001, "40M", 30),
    read("tags_all", 0, "chr1", 61001, "40M", 30, tags=ALL_TAGS),
    read("no_rg", 0, "chr1", 62001, "40M", 30, norg=True),
    read("rg_missing", 0, "chr1", 63001, "40M", 30, rg="missing"),
    read("supp_sa", 2048, "chr1", 64001, "20M20S", 30, tags=["SA:Z:chr2,501,+,20S20M,60,0;"]),
    read("dup_a", 0, "chr1", 80001, "40M", 30),
    read("dup_b", 0, "chr1", 80001, "40M", 35),
    # unplaced unmapped tail
    read("tail_u", 4, "*", 0, "*", 30, n=40, mapq=0),
])

# ---------------------------------------------------------------- cram_multiref
# Two reads on each of 30 short contigs: htslib puts several references in one slice.
CTGS = ["ctg%02d" % i for i in range(1, 31)]
mr = []
for c in CTGS:
    if c == "ctg05":
        mr += [read("mr_%s_dup" % c, 0, c, 501, "40M", 30), read("mr_%s_keep" % c, 0, c, 501, "40M", 35)]
    else:
        mr += [read("mr_%s_a" % c, 0, c, 101, "40M", 30), read("mr_%s_b" % c, 16, c, 1001, "40M", 30)]
write("cram_multiref", ["@HD\tVN:1.6\tSO:coordinate"] + ["@SQ\tSN:%s\tLN:2000" % c for c in CTGS] + [RG1], mr)

# ---------------------------------------------------------------- cram_noqual
# A primary mapped read without QUAL: GATK fails (expected failure, like paired_error).
write("cram_noqual", header([RG1]), [
    read("nq_1", 0, "chr1", 1000, "40M", None),
])

# ---------------------------------------------------------------- nosort (case harness only)
# basic's reads, in coordinate order, under a header that does not say so: `SO:unsorted`, and no
# @HD at all. GATK refuses both unless ASSUME_SORTED / ASSUME_SORT_ORDER=coordinate is given.
# Not part of the Phase 1 golden set (make-markdup-golden.sh takes only the top-level *.sam);
# scripts/oracle/make-markdup-cases.sh converts them with `samtools view -b` (not sorted).
write("nosort/unsorted_header", ["@HD\tVN:1.6\tSO:unsorted"] + header([RG1])[1:], BASIC)
write("nosort/no_hd", header([RG1])[1:], BASIC)
