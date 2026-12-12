#!/usr/bin/env python3
"""Write the synthetic HaplotypeCaller --flow-mode ADVANCED fixtures of tests/fixtures/hc/flow/.

    python3 -I scripts/oracle/make-hc-flow-fixtures.py

Deterministic (fixed seeds; each read's flow tags come from a generator seeded by its name). The
committed files are the truth: the GATK goldens of tests/golden/hc/flow/ were made from them by
scripts/oracle/make-hc-flow-cases.sh, so rerun this only together with that script.

Every read is single-end, 150 bases, with Ultima flow tags on SEQ as stored (reference
orientation, as GATK reads them for both strands):
- tp:B:c, one signed byte per base: 0, except that an hmer (a run of one base) given an error
  carries -1 or +1 on its first and last base;
- t0:Z, one FASTQ character (`!`-`I`) per base;
- base qualities 40, dropping to 2-24 at the tp != 0 bases (some below the normal-mode mbq of
  10, so that `-mbq 10` under the mode changes activity and assembly).
The read group is `@RG ID:rg1 SM:s1 PL:ULTIMA FO:<TGCA x 110>`, with `mc:20` only where noted.

Writes:
- ref_flow.fa (+ .fai, .dict via samtools): flowA 3000 and flowB 1200 random bases in which no
  10-mer occurs twice, except a 24-base poly-A at flowA:1500 and a 12-base poly-C at
  flowA:2400.
- flow_basic.sam: ~30x over both contigs, both strands, no mc. Het SNPs at flowA:300 and 900, a
  het 1-base deletion in the poly-C, a het 3-base insertion at flowA:1100. Reads with 20-base
  soft clips, and reads at flowA:1-40 whose soft clip reaches before position 1. A hom-alt SNP
  at flowB:600, so that the ploidy-1 cases (a het site is no haploid call) have a record.
- flow_mc20.sam: flow_basic's reads, mc:20.
- flow_collapse.sam: mc:20; flowA reads over the poly-A, half of them with a 1-base deletion in
  it and a SNP 30 bases after it (flowA:1553), on the same haplotype.
- flow_lowmq.sam: flow_basic's reads; a quarter with MAPQ 0, 1, 5 or 19, another quarter with
  qualities 0-5 on their last 5 bases.
- flow_weak.sam: flowA reads, a het SNP at flowA:700, and an alt at flowA:702 carried by 2
  forward-strand reads only; a hom-alt SNP at flowA:2000 (a record at ploidy 1).
- flow_hardclip.sam: flowA reads with one het SNP (flowA:1000, the only active region). Reads
  near it carry input hard clips (10H140M / 140M10H) with tp/t0 still 150 long (the pre-clip
  length). One read stored with tp:B:C crosses the active region's padded edge.
- flow_noisy.sam: flow_basic's reads with low-quality mismatches and noise alleles (see
  noisy_reads), for the mode options that flow_basic cannot tell apart.
- flow_legacy_kr.sam, flow_legacy_ti.sam, flow_legacy_mixed.sam (plan 3c-1b Task 10): flowA
  reads in the legacy formats GATK still reads (FlowBasedRead.java:999-1106) over a het SNP
  (flowA:900) and a het 2-base insertion (flowA:1150); reads near them carry input hard clips
  (10H140M / 140M10H), as in flow_hardclip. See LegacyRead. kr: every read has kr/kh/kf/kd and
  no tp/t0; ti: every read has ti and no tp/t0; mixed: by read, tp, kr, ti, or tp and kr
  together, in the same regions.
- err_<x>.sam: a few of flow_basic's reads (see ERR_*_READS), with one change each:
  no_tp_first, no_tp_later, pl_illumina, no_fo, fo_short, tp_unsigned, t0_type, rg_missing,
  mc_text.
"""
import hashlib
import os
import random
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIX = os.path.join(ROOT, "tests", "fixtures", "hc", "flow")
ORDER = ("flowA", "flowB")
LEN = {"flowA": 3000, "flowB": 1200}
FO = "TGCA" * 110
READ_LEN = 150
POLY_A = (1500, 24)  # start, length
POLY_C = (2400, 12)

# The reads the error fixtures change (flow_basic's read names), chosen from flow_basic's GATK
# goldens (tests/golden/hc/flow/flow_basic.{igv,state}). flowA:250-350 is the first region that
# reaches the likelihoods (flowA:1-56 assembles only the reference); its trimmed span is 280-320.
# - b00028 (flowA:141-290) is that region's first likelihood read: in flow_basic the reads before
#   it in the region's order end before 289, so fewer than 10 bases are left after trimming.
# - b00052 (flowA:261-410) is a later read of the same region.
# - b00467 (flowA:2336-2486, 69M1D81M) lies inside both the padded span of flowA:2360-2450
#   (2260-2550) and its trimmed span (2312-2487: the poly-C deletion padded by 75 + 12), so no
#   clip touches it.
ERR_NO_TP_FIRST = "b00028"
ERR_NO_TP_LATER = "b00052"
ERR_TP_UNSIGNED = "b00467"
ERR_T0_TYPE = "b00052"
ERR_RG_MISSING = "b00052"
# The reads the error fixtures keep (see main()), the fewest found that give GATK the same error
# as the whole of flow_basic did: b00028 and b00052 as above, with b00039 and b00041, two reads of
# the SNP's haplotype (one alt read gives no active region); b00467 alone for tp_unsigned.
ERR_SNP300_READS = ("b00028", "b00039", "b00041", "b00052")
ERR_POLYC_READS = ("b00467",)
# flow_hardclip's tp:B:C read, flowA:851-1000: it crosses the padded start (862) of the only
# active region (flowA:962-1037) and keeps 21 bases after trimming to 980-1020.
HARDCLIP_UNSIGNED = "h00170"


# ----------------------------------------------------------------------------------------------
# Reference


def unique_kmer_seq(rng, n, seen, k=10):
    """n random bases in which no k-mer occurs twice, also against `seen` (greedy; a dead end
    accepts a repeat, which check_reference then reports)."""
    seq = []
    while len(seq) < n:
        first = rng.choice("ACGT")
        chosen = first
        for b in [first] + [c for c in "ACGT" if c != first]:
            if len(seq) < k - 1 or "".join(seq[-(k - 1):]) + b not in seen:
                chosen = b
                break
        seq.append(chosen)
        if len(seq) >= k:
            seen.add("".join(seq[-k:]))
    return "".join(seq)


def put_run(seq, start, length, base, rng):
    """Write a run of `length` bases at 1-based `start`; the flanking bases differ from it."""
    s = list(seq)
    s[start - 1:start - 1 + length] = [base] * length
    for p in (start - 2, start - 1 + length):
        if s[p] == base:
            s[p] = rng.choice([c for c in "ACGT" if c != base and c != s[p - 1] and c != s[p + 1]])
    return "".join(s)


def check_reference(ref, k=10):
    seen = {}
    for c in ORDER:
        s = ref[c]
        for i in range(len(s) - k + 1):
            kmer = s[i:i + k]
            if kmer in seen and kmer != kmer[0] * k:
                raise SystemExit(f"10-mer {kmer} at {c}:{i + 1} also at {seen[kmer]}")
            seen.setdefault(kmer, f"{c}:{i + 1}")
    for c, (start, length), base in (("flowA", POLY_A, "A"), ("flowA", POLY_C, "C")):
        s = ref[c]
        assert s[start - 1:start - 1 + length] == base * length
        assert s[start - 2] != base and s[start - 1 + length] != base


def reference():
    rng = random.Random(20261211)
    seen = set()
    ref = {c: unique_kmer_seq(rng, LEN[c], seen) for c in ORDER}
    ref["flowA"] = put_run(ref["flowA"], POLY_A[0], POLY_A[1], "A", rng)
    ref["flowA"] = put_run(ref["flowA"], POLY_C[0], POLY_C[1], "C", rng)
    check_reference(ref)
    with open(os.path.join(FIX, "ref_flow.fa"), "w") as out:
        for c in ORDER:
            out.write(f">{c}\n")
            for i in range(0, len(ref[c]), 60):
                out.write(ref[c][i:i + 60] + "\n")
    subprocess.run(["samtools", "faidx", "ref_flow.fa"], cwd=FIX, check=True)
    subprocess.run(["samtools", "dict", "-u", "ref_flow.fa", "-o", "ref_flow.dict", "ref_flow.fa"],
                   cwd=FIX, check=True)
    m5 = {c: hashlib.md5(ref[c].encode()).hexdigest() for c in ORDER}
    return ref, m5


# ----------------------------------------------------------------------------------------------
# Haplotypes and reads


def alt_of(b):
    return {"A": "G", "C": "T", "G": "A", "T": "C"}[b]


class Hap:
    """A haplotype of one contig: the reference with edits {pos: ('X', base) | ('D', n) |
    ('I', seq)} ('I' inserts seq before pos, 'D' deletes pos..pos+n-1), as alignment tokens
    (op, refpos, base) with op M, I or D."""

    def __init__(self, ref, edits):
        self.toks = []
        p = 1
        while p <= len(ref):
            e = edits.get(p)
            if e is not None and e[0] == "I":
                self.toks.extend(("I", None, b) for b in e[1])
            if e is not None and e[0] == "D":
                self.toks.extend(("D", q, None) for q in range(p, p + e[1]))
                p += e[1]
                continue
            self.toks.append(("M", p, e[1] if e is not None and e[0] == "X" else ref[p - 1]))
            p += 1
        self.index = {t[1]: i for i, t in enumerate(self.toks) if t[0] == "M"}

    def take(self, start, n):
        """Tokens from the M at `start`, n read bases; None if the contig ends first."""
        i, out, k = self.index[start], [], 0
        while k < n:
            if i >= len(self.toks):
                return None
            t = self.toks[i]
            out.append(t)
            k += t[0] != "D"
            i += 1
        return out


class Read:
    def __init__(self, name, flag, contig, pos, cigar, seq, mapq=60):
        self.name, self.flag, self.contig, self.pos = name, flag, contig, pos
        self.cigar, self.seq, self.mapq = cigar, seq, mapq
        self.qual = None
        self.tp = None
        self.t0 = None
        self.rg = "rg1"
        self.tp_type = "c"  # B:c (signed) or B:C (unsigned)
        self.drop_tp = False
        self.t0_override = None

    def tags(self):
        """Flow tags and base qualities from a generator seeded by the read's name."""
        if self.tp is not None:
            return
        rng = random.Random(f"flow-tags:{self.name}")
        seq = self.seq
        tp = [0] * len(seq)
        i = 0
        while i < len(seq):
            j = i
            while j < len(seq) and seq[j] == seq[i]:
                j += 1
            if rng.random() < 0.2:
                d = rng.choice((-1, 1))
                tp[i] = d
                tp[j - 1] = d
            i = j
        qual = [rng.randint(2, 24) if v != 0 else 40 for v in tp]
        t0 = [rng.randint(14, 24) if v != 0 else rng.randint(30, 40) for v in tp]
        self.tp = tp
        self.qual = "".join(chr(33 + q) for q in qual)
        self.t0 = "".join(chr(33 + q) for q in t0)

    def line(self):
        self.tags()
        f = [self.name, self.flag, self.contig, self.pos, self.mapq, self.cigar, "*", 0, 0,
             self.seq, self.qual, f"RG:Z:{self.rg}"]
        if not self.drop_tp:
            vals = self.tp if self.tp_type == "c" else [v & 0xFF for v in self.tp]
            f.append(f"tp:B:{self.tp_type}," + ",".join(str(v) for v in vals))
        f.append(self.t0_override if self.t0_override is not None else f"t0:Z:{self.t0}")
        return "\t".join(str(x) for x in f)


def cigar_of(ops):
    cig = []
    for op in ops:
        if cig and cig[-1][0] == op:
            cig[-1][1] += 1
        else:
            cig.append([op, 1])
    return "".join(f"{n}{op}" for op, n in cig)


def render(toks):
    """(pos, ops, seq): trailing insertion bases become soft clips."""
    ops = [t[0] for t in toks]
    k = len(ops)
    while ops[k - 1] == "I":
        ops[k - 1] = "S"
        k -= 1
    seq = "".join(t[2] for t in toks if t[0] != "D")
    return toks[0][1], ops, seq


def soft_clip(pos, ops, n, side, toks):
    """Soft-clip the first ('L') or last ('R') n bases if they are all aligned (M); returns
    (pos, ops) or None."""
    if side == "L":
        if any(op != "M" for op in ops[:n]):
            return None
        return toks[n][1], ["S"] * n + ops[n:]
    if any(op != "M" for op in ops[-n:]):
        return None
    return pos, ops[:-n] + ["S"] * n


def tiled(contig, haps, prefix, lo=1, hi=None, step=5, clips=True, first=0):
    """Single-end 150-base reads at lo, lo+step, ...; read n is drawn from haps[n % 2] and is
    reverse-strand when (n // 2) % 2 (strand independent of haplotype). With clips, every 9th
    read (n % 9 == 4) has a leading 20-base soft clip and n % 9 == 7 a trailing one."""
    hi = hi or len(haps[0].index)
    reads = []
    n = first
    for start in range(lo, hi - READ_LEN + 2, step):
        hap = haps[n % 2]
        toks = hap.take(start, READ_LEN)
        if toks is None:
            break
        pos, ops, seq = render(toks)
        if clips and n % 9 in (4, 7):
            c = soft_clip(pos, ops, 20, "L" if n % 9 == 4 else "R", toks)
            if c is not None:
                pos, ops = c
        flag = 16 if (n // 2) % 2 else 0
        reads.append(Read(f"{prefix}{n:05d}", flag, contig, pos, cigar_of(ops), seq))
        n += 1
    return reads


def edge_reads(ref, prefix):
    """Reads at flowA:1-40 whose leading soft clip reaches before position 1 (junk bases there,
    reference bases from position 1 on)."""
    rng = random.Random(20261212)
    reads = []
    for k, (pos, clip) in enumerate(((1, 20), (6, 20), (12, 20), (18, 20), (25, 45), (33, 45),
                                     (40, 45))):
        before = []
        for q in range(pos - clip, pos):
            before.append(ref[q - 1] if q >= 1 else rng.choice("ACGT"))
        seq = "".join(before) + ref[pos - 1:pos - 1 + READ_LEN - clip]
        reads.append(Read(f"{prefix}{k:02d}", 16 if k % 2 else 0, "flowA", pos,
                          f"{clip}S{READ_LEN - clip}M", seq))
    return reads


def sort_reads(reads):
    rank = {c: i for i, c in enumerate(ORDER)}
    return sorted(reads, key=lambda r: (rank[r.contig], r.pos))  # stable: generation order on ties


def header(m5, pl="ULTIMA", fo=FO, mc=None):
    lines = ["@HD\tVN:1.6\tSO:coordinate"]
    lines += [f"@SQ\tSN:{c}\tLN:{LEN[c]}\tM5:{m5[c]}" for c in ORDER]
    rg = f"@RG\tID:rg1\tSM:s1\tPL:{pl}"
    if fo is not None:
        rg += f"\tFO:{fo}"
    if mc is not None:
        rg += f"\tmc:{mc}"
    lines.append(rg)
    return lines


def write_sam(name, hdr, reads):
    with open(os.path.join(FIX, name), "w") as out:
        for h in hdr:
            out.write(h + "\n")
        for r in sort_reads(reads):
            out.write(r.line() + "\n")


def by_name(reads, name):
    hits = [r for r in reads if r.name == name]
    assert len(hits) == 1, name
    return hits[0]


# ----------------------------------------------------------------------------------------------
# Fixtures


def basic_reads(ref):
    a = ref["flowA"]
    ins_at = 1100
    ins = "".join(c for c in "TGCA" if c not in (a[ins_at - 2], a[ins_at - 1]))[:3]
    while len(ins) < 3:
        ins += alt_of(ins[-1])
    edits = {300: ("X", alt_of(a[299])), 900: ("X", alt_of(a[899])), ins_at: ("I", ins),
             POLY_C[0] + 5: ("D", 1)}
    haps_a = (Hap(a, {}), Hap(a, edits))
    b = ref["flowB"]
    hom_b = {600: ("X", alt_of(b[599]))}
    haps_b = (Hap(b, hom_b), Hap(b, hom_b))
    reads = tiled("flowA", haps_a, "b")
    reads += tiled("flowB", haps_b, "b", first=len(reads))
    reads += edge_reads(a, "edge")
    return reads


def fresh(reads):
    """Copies of reads (so a fixture's change does not reach another fixture)."""
    out = []
    for r in reads:
        c = Read(r.name, r.flag, r.contig, r.pos, r.cigar, r.seq, r.mapq)
        r.tags()
        c.tp, c.qual, c.t0 = list(r.tp), r.qual, r.t0
        out.append(c)
    return out


def lowmq(reads):
    reads = fresh(reads)
    rng = random.Random(20261213)
    for i, r in enumerate(sort_reads(reads)):
        if i % 4 == 1:
            r.mapq = (0, 1, 5, 19)[(i // 4) % 4]
        elif i % 4 == 3:
            q = list(r.qual)
            for k in range(len(q) - 5, len(q)):
                q[k] = chr(33 + rng.randint(0, 5))
            r.qual = "".join(q)
    return reads


def weak_reads(ref):
    a = ref["flowA"]
    hom = {2000: ("X", alt_of(a[1999]))}
    haps = (Hap(a, hom), Hap(a, {**hom, 700: ("X", alt_of(a[699]))}))
    reads = tiled("flowA", haps, "w", clips=False)
    weak_alt = alt_of(a[701])
    carriers = [r for r in reads if 600 <= r.pos <= 640 and r.flag == 0
                and r.seq[700 - r.pos] == a[699]][:2]
    assert len(carriers) == 2
    for r in carriers:
        s = list(r.seq)
        s[702 - r.pos] = weak_alt
        r.seq = "".join(s)
    return reads


def collapse_reads(ref):
    a = ref["flowA"]
    snp = POLY_A[0] + POLY_A[1] - 1 + 30  # 30 bases after the run's last base
    edits = {POLY_A[0] + 10: ("D", 1), snp: ("X", alt_of(a[snp - 1]))}
    return tiled("flowA", (Hap(a, {}), Hap(a, edits)), "c", lo=1100, hi=1950, clips=False)


def hardclip_reads(ref):
    a = ref["flowA"]
    reads = tiled("flowA", (Hap(a, {}), Hap(a, {1000: ("X", alt_of(a[999]))})), "h",
                  clips=False)
    k = 0
    for r in reads:
        if 860 <= r.pos <= 1000 and int(r.name[1:]) % 3 == 0:
            r.tags()
            assert r.cigar == f"{READ_LEN}M"
            # input hard clip of 10 bases; tp/t0 keep the pre-clip length of 150
            if k % 2 == 0:
                r.cigar = f"10H{READ_LEN - 10}M"
                r.pos += 10
                r.seq, r.qual = r.seq[10:], r.qual[10:]
            else:
                r.cigar = f"{READ_LEN - 10}M10H"
                r.seq, r.qual = r.seq[:-10], r.qual[:-10]
            k += 1
    by_name(reads, HARDCLIP_UNSIGNED).tp_type = "C"
    return reads


def other_base(rng, b):
    return rng.choice([c for c in "ACGT" if c != b])


def noisy_reads(ref):
    """flow_basic's reads with noise (flowA only; every read keeps its alignment), so that the
    mode options flow_basic cannot tell apart change GATK's output:
    - low-quality alt bases: at flowA:650 (Q3-9, every other read covering it) and at 1800 (Q9,
      every read covering it), and 1-2 random Q2-9 mismatches in 30% of the reads. At mbq 0
      flowA:1800 becomes an active region and a call; -mbq 10 skips these bases in the activity
      profile and in assembly;
    - high-quality (Q30) noise alleles near the called variants, carried by 1-4 reads, some on
      the alt haplotype's reads only (branch multiplicities of half the coverage), and one random
      Q25 error in 20% of the reads: low-multiplicity graph branches for the adaptive pruner and
      its LOD threshold;
    - 8 reads with 10 random Q30 mismatches each, over the variants at 900 and 1100: badly
      fitting reads for the read-disqualification thresholds."""
    reads = basic_reads(ref)
    a = ref["flowA"]
    rng = random.Random(20261214)
    pure = [r for r in reads if r.contig == "flowA" and r.cigar == f"{READ_LEN}M"]
    edits = {}  # read name -> {offset: (base, qual)}

    def put(r, off, base, qual):
        edits.setdefault(r.name, {})[off] = (base, qual)

    def covering(pos, margin=10):
        return [r for r in pure if r.pos + margin <= pos <= r.pos + READ_LEN - 1 - margin]

    for pos, step, lo in ((650, 2, 3), (1800, 1, 9)):
        alt = alt_of(a[pos - 1])
        for r in covering(pos)[::step]:
            put(r, pos - r.pos, alt, rng.randint(lo, 9))
    for pos, n in ((310, 1), (322, 2), (285, 3), (912, 2), (885, 3), (1120, 3), (1085, 2),
                   (2380, 4), (2432, 2), (2372, 3)):
        alt = other_base(rng, a[pos - 1])
        for r in covering(pos)[1::3][:n]:
            put(r, pos - r.pos, alt, 30)
    # noise alleles on the alt haplotype's reads only, a few bases from its SNP: the branch's
    # multiplicities are then the haplotype's (about half the coverage)
    for snp, pos, n in ((300, 303, 2), (300, 296, 3), (900, 903, 3), (900, 897, 2)):
        alt = other_base(rng, a[pos - 1])
        carriers = [r for r in covering(pos) if r.seq[snp - r.pos] != a[snp - 1]]
        for r in carriers[1::2][:n]:
            put(r, pos - r.pos, alt, 30)
    heavy = covering(900, 20)[2::7][:4] + covering(1100, 20)[3::7][:4]
    for r in heavy:
        for off in rng.sample(range(5, READ_LEN - 5), 10):
            put(r, off, other_base(rng, r.seq[off]), 30)
    for r in reads:
        if r.contig != "flowA" or r.name.startswith("edge"):
            continue
        if rng.random() < 0.3:
            for off in rng.sample(range(READ_LEN), rng.randint(1, 2)):
                put(r, off, other_base(rng, r.seq[off]), rng.randint(2, 9))
        if rng.random() < 0.2:
            off = rng.randrange(READ_LEN)
            put(r, off, other_base(rng, r.seq[off]), 25)
    for r in reads:
        e = edits.get(r.name)
        if not e:
            continue
        s = list(r.seq)
        for off, (base, _) in e.items():
            s[off] = base
        r.seq = "".join(s)
        r.tags()  # flow tags of the changed bases
        q = list(r.qual)
        for off, (_, qual) in e.items():
            q[off] = chr(33 + qual)
        r.qual = "".join(q)
    return reads


# ----------------------------------------------------------------------------------------------
# Legacy formats (plan 3c-1b Task 10)

FLOW_ORDER = "TGCA"


def flow_key(seq):
    """FlowBasedKeyCodec.baseArrayToKey(seq, "TGCA") for A/C/G/T: per flow, the length of the run
    of the flow's base (0 when the next base is another)."""
    key, i, f = [], 0, 0
    while i < len(seq):
        b, n = FLOW_ORDER[f % 4], 0
        while i < len(seq) and seq[i] == b:
            i, n = i + 1, n + 1
        key.append(n)
        f += 1
    return key


def revcomp(seq):
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


class LegacyRead(Read):
    """A read in a legacy Ultima format, as FlowBasedRead reads it when tp is absent:
    - "kr": kr:B:c, the flow key in the SYNTHESIS direction (of the reverse complement for a
      reverse-strand read) of the read before its input hard clips; with the sparse matrix kh:B:c
      (an hmer length other than the call), kf:B:S (its flow) and kd:B:c (its phred, probability
      10^(-kd/10)), for 15% of the flows. GATK flips a reverse read's key and matrix and then
      clips the flows of the CIGAR's hard clips (applyAlignment).
    - "ti": ti:B:c per base of SEQ, read at the first base of each hmer whose quality is not 40:
      0 for a one-shorter hmer, 1 for a one-longer one (from the tp sign Read.tags draws).
    - "tp": a production read (tp, t0), as Read writes it;
    - "tp+kr": a production read that also carries kr/kh/kf/kd (GATK reads tp).
    Base qualities are Read.tags' (40, lower at the hmers with an error)."""

    def __init__(self, r, fmt, full):
        super().__init__(r.name, r.flag, r.contig, r.pos, r.cigar, r.seq, r.mapq)
        self.fmt = fmt
        self.full = full  # the read's bases before its input hard clips (reference direction)
        self.qual, self.tp, self.t0 = r.qual, r.tp, r.t0

    def line(self):
        f = [self.name, self.flag, self.contig, self.pos, self.mapq, self.cigar, "*", 0, 0,
             self.seq, self.qual, f"RG:Z:{self.rg}"]
        if self.fmt in ("tp", "tp+kr"):
            f.append("tp:B:c," + ",".join(str(v) for v in self.tp))
            f.append(f"t0:Z:{self.t0}")
        if self.fmt in ("kr", "tp+kr"):
            rng = random.Random(f"legacy-tags:{self.name}")
            key = flow_key(revcomp(self.full) if self.flag & 16 else self.full)
            kh, kf, kd = [], [], []
            for fl, k in enumerate(key):
                if rng.random() < 0.15:
                    kh.append(rng.choice([k + 1] + ([k - 1] if k > 0 else [])))
                    kf.append(fl)
                    kd.append(rng.randint(8, 30))
            for tag, typ, vals in (("kr", "c", key), ("kh", "c", kh), ("kf", "S", kf),
                                   ("kd", "c", kd)):
                f.append(f"{tag}:B:{typ}," + ",".join(str(v) for v in vals))
        if self.fmt == "ti":
            f.append("ti:B:c," + ",".join("1" if v > 0 else "0" for v in self.tp))
        return "\t".join(str(x) for x in f)


def legacy_reads(ref, prefix, formats):
    """flowA reads over flowA:650-1450 with a het SNP at 900 and a het 2-base insertion at 1150;
    read n has formats[n % len(formats)]. Every third read starting within 860-1150 has an input
    hard clip of 10 bases, alternately left (10H140M) and right (140M10H); its tags are those of
    SEQ (tp, t0, ti and the qualities clipped with it), but kr covers the bases before the
    clip."""
    a = ref["flowA"]
    ins = "".join(c for c in "TGCA" if c not in (a[1148], a[1149]))[:2]
    edits = {900: ("X", alt_of(a[899])), 1150: ("I", ins)}
    reads = tiled("flowA", (Hap(a, {}), Hap(a, edits)), prefix, lo=650, hi=1450, clips=False)
    out = []
    k = 0
    for n, r in enumerate(reads):
        r.tags()
        full = r.seq
        if 860 <= r.pos <= 1150 and n % 3 == 0 and r.cigar == f"{READ_LEN}M":
            if k % 2 == 0:
                r.cigar = f"10H{READ_LEN - 10}M"
                r.pos += 10
                cut = slice(10, None)
            else:
                r.cigar = f"{READ_LEN - 10}M10H"
                cut = slice(None, -10)
            r.seq, r.qual, r.t0, r.tp = r.seq[cut], r.qual[cut], r.t0[cut], r.tp[cut]
            k += 1
        out.append(LegacyRead(r, formats[n % len(formats)], full))
    return out


def main():
    os.makedirs(FIX, exist_ok=True)
    ref, m5 = reference()
    basic = basic_reads(ref)
    write_sam("flow_basic.sam", header(m5), basic)
    write_sam("flow_mc20.sam", header(m5, mc=20), fresh(basic))
    write_sam("flow_collapse.sam", header(m5, mc=20), collapse_reads(ref))
    write_sam("flow_lowmq.sam", header(m5), lowmq(basic))
    write_sam("flow_weak.sam", header(m5), weak_reads(ref))
    write_sam("flow_hardclip.sam", header(m5), hardclip_reads(ref))
    write_sam("flow_noisy.sam", header(m5), noisy_reads(ref))
    write_sam("flow_legacy_kr.sam", header(m5), legacy_reads(ref, "k", ("kr",)))
    write_sam("flow_legacy_ti.sam", header(m5), legacy_reads(ref, "t", ("ti",)))
    write_sam("flow_legacy_mixed.sam", header(m5),
              legacy_reads(ref, "m", ("tp", "kr", "ti", "tp+kr")))

    # The error fixtures hold only the reads GATK needs to give the same error as on the whole of
    # flow_basic: a few reads over the SNP at flowA:300 (the first region with likelihoods), over
    # the poly-C deletion (tp_unsigned), or the changed read alone (rg_missing fails on reading
    # it).
    snp300 = set(ERR_SNP300_READS)
    poly_c = set(ERR_POLYC_READS)

    def err(name, names, hdr=None, change=None):
        reads = [r for r in fresh(basic) if r.name in names]
        if change is not None:
            change(reads)
        write_sam(f"err_{name}.sam", hdr or header(m5), reads)

    def set_attr(read_name, attr, value):
        return lambda reads: setattr(by_name(reads, read_name), attr, value)

    err("no_tp_first", snp300, change=set_attr(ERR_NO_TP_FIRST, "drop_tp", True))
    err("no_tp_later", snp300, change=set_attr(ERR_NO_TP_LATER, "drop_tp", True))
    err("pl_illumina", snp300, hdr=header(m5, pl="ILLUMINA"))
    err("no_fo", snp300, hdr=header(m5, fo=None))
    err("fo_short", snp300, hdr=header(m5, fo="TGC"))
    err("tp_unsigned", poly_c, change=set_attr(ERR_TP_UNSIGNED, "tp_type", "C"))
    err("t0_type", snp300, change=set_attr(ERR_T0_TYPE, "t0_override", "t0:i:5"))
    err("rg_missing", {ERR_RG_MISSING}, change=set_attr(ERR_RG_MISSING, "rg", "rg9"))
    err("mc_text", snp300, hdr=header(m5, mc="x"))

if __name__ == "__main__":
    sys.exit(main())
