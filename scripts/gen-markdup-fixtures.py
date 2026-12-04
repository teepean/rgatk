#!/usr/bin/env python3
"""Deterministically emit tests/fixtures/markdup/*.sam (committed; this script is
only a convenience for editing them).  Usage: scripts/gen-markdup-fixtures.py [outdir]
"""
import os
import sys

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "tests", "fixtures", "markdup")


def seq(n, k=0):
    """ACGT cycle: contains no homopolymer, so every base is its own run."""
    return "".join("ACGT"[(i + k) % 4] for i in range(n))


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
    if cigar == "*":
        assert n
    else:
        n = qlen(cigar)
    assert 30 <= n <= 80, (name, n)
    s = s if s is not None else seq(n)
    assert len(s) == n
    t = list(tags)
    if not norg and rg is not None:
        t.insert(0, "RG:Z:" + rg)
    f = [name, str(flag), ref, str(pos), str(mapq), cigar, rnext, str(pnext), str(tlen),
         s, qual_str(q, n)] + t
    return "\t".join(f)


def header(rgs, pgs=(), extra=()):
    h = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:100000", "@SQ\tSN:chr2\tLN:100000"]
    h += list(rgs) + list(pgs) + list(extra)
    return h


RG1 = "@RG\tID:rg1\tSM:s1\tLB:lib1\tPL:ULTIMA\tFO:TGCA"
RGNOFO = "@RG\tID:rg1\tSM:s1\tLB:lib1\tPL:ULTIMA"


def write(name, hdr, reads):
    with open(os.path.join(OUT, name + ".sam"), "w") as fh:
        fh.write("\n".join(hdr + list(reads)) + "\n")


def runq(s, first, inner, rev=False):
    """Per-base quals: the first base of each homopolymer in the *synthesis*
    direction (left for forward, right for reverse) gets `first`, others `inner`."""
    out = []
    idx = range(len(s) - 1, -1, -1) if rev else range(len(s))
    q = [0] * len(s)
    last = None
    for i in idx:
        q[i] = first if s[i] != last else inner
        last = s[i]
    return q


os.makedirs(OUT, exist_ok=True)

# ---------------------------------------------------------------- basic
write("basic", header([RG1]), [
    read("b_s1", 0, "chr1", 1000, "40M", 30),   # 1200
    read("b_s2", 0, "chr1", 1000, "40M", 35),   # 1400  keeper
    read("b_s3", 0, "chr1", 1000, "40M", 20),   # 800
    read("b_t1", 0, "chr1", 2000, "40M", 30),   # tie: earlier kept
    read("b_t2", 0, "chr1", 2000, "40M", 30),
    read("b_u1", 0, "chr1", 3000, "40M", 30),   # unique
])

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
])

# ---------------------------------------------------------------- tm_tags
def tmread(name, flag, pos, cigar, q, tm):
    return read(name, flag, "chr1", pos, cigar, q, tags=([] if tm is None else ["tm:Z:" + tm]))

tm = []
for fl, base in ((0, 1000), (16, 2000)):
    p = "f" if fl == 0 else "r"
    tm += [
        tmread("t_%s_A" % p, fl, base, "40M", 30, "A"),
        tmread("t_%s_Q" % p, fl, base, "40M", 31, "Q"),
        tmread("t_%s_Z" % p, fl, base, "40M", 32, "Z"),
        tmread("t_%s_AQ" % p, fl, base, "40M", 33, "AQ"),
        tmread("t_%s_none" % p, fl, base, "40M", 34, None),
        tmread("t_%s_none44" % p, fl, base + (0 if fl == 0 else -4), "44M", 36, None),
    ]
# clipped reads: tm decides whether the unclipped end is used; aligned coords differ
tm += [
    tmread("t_f_clipA", 0, 3000, "35M5S", 30, "A"),    # aligned end 3034, unclipped 3039
    tmread("t_f_clipZ", 0, 3000, "35M5S", 31, "Z"),    # end insignificant under end-quality args
    tmread("t_f_plain", 0, 3000, "40M", 35, None),     # end 3039
    tmread("t_r_clipA", 16, 4005, "5S35M", 30, "A"),   # aligned start 4005, unclipped 4000
    tmread("t_r_clipZ", 16, 4005, "5S35M", 31, "Z"),
    tmread("t_r_plain", 16, 4000, "40M", 35, None),
    tmread("t_f_clipQ", 0, 5000, "35M5S", 30, "Q"),
    tmread("t_f_plain2", 0, 5000, "40M", 35, None),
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
# unmapped reads carry no RG so keep them realistic: give rg to the placed ones only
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
    # 5-field name, tile 5, versus 7-field tile 1101
    nm("M:1101:5:6:7", 2000, 30),            # tile 5, x 6, y 7 -> keeper
    nm("D:1:FC:1:1101:1:1", 2000, 30),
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

# ---------------------------------------------------------------- paired_error
write("paired_error", header([RG1]), [
    read("pe_1", 99, "chr1", 1000, "40M", 30, rnext="=", pnext=1100, tlen=140),
    read("pe_1", 147, "chr1", 1100, "40M", 30, rnext="=", pnext=1000, tlen=-140),
])

# ---------------------------------------------------------------- empty
write("empty", header([RG1]), [])
