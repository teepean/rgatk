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

The flow GVCF fixtures (plan 3c-2; R4 docs/superpowers/research/2026-12-11-flow-mode/
4-gvcf-flow.md §4.8), written after the above with their own seeds (see GV_* and the functions
after it). Their loci are listed in gvcf_loci.tsv (fixture, T key, contig, pos, note):
- ref_flow_gvcf.fa (+ .fai, .dict): gvA 4000, gvB 3000 and gvE 600 random bases, no 10-mer twice
  except at the motifs of GV_MOTIFS. No read touches gvE (fg_empty.g, T15).
- fg_delqual.sam, fg_softclip.sam, fg_lowmq_tails.sam (gvA): a base layer of clean reads (tp 0,
  quality 40) every 6 bases (25 over each base), and the loci of T1-T8, each in no active region.
  Some loci sit between "barriers" (one Q40 mismatch in a base-layer read, GQ 30-59 in both
  modes), so that the GVCF block over the locus spans exactly the positions between them.
  fg_delqual holds a Q200 base, which SAM text cannot carry: it is written as latin-1 and built
  into a BAM by scripts/oracle/sam-raw-qual-bam.py. Its 1D2I and 2I1D input reads (T4.di, T4.id)
  never reach GATK's model: GoodCigarReadFilter drops an input CIGAR with consecutive indels. R4's
  hazard 2 stays reachable through realigned reads in variant spans: fg_delins.
- fg_disq.sam (gvB): a het SNP and a het 1-base hmer deletion 30 bases apart (Read.tags' flow
  tags), and one read that dynamic read disqualification drops (T9).
- fg_calls.sam (gvB, Read.tags' flow tags, tiled()'s soft clips): phased hets (e), a 3-base
  deletion with a SNP under it (d, a `*` allele), a 0/0 site with a real alt (a, T11), an FRD
  site (b, T14) and a lone very weak allele that allele filtering removes (c, T10).
- fg_delins.sam (gvA, clean reads, an active region): a 6-base replacement whose reads GATK
  realigns as 6D6I, the first inserted base equal to the third deleted one (hazard 2 through
  realignment; see DELINS_FROM).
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
        self.rnext, self.pnext, self.tlen = "*", 0, 0  # mate fields (GVCF fixtures' pairs only)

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
        f = [self.name, self.flag, self.contig, self.pos, self.mapq, self.cigar, self.rnext,
             self.pnext, self.tlen, self.seq, self.qual, f"RG:Z:{self.rg}"]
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


# ----------------------------------------------------------------------------------------------
# GVCF fixtures (plan 3c-2 Task 1): ref_flow_gvcf.fa, fg_*.sam, gvcf_loci.tsv

GV_ORDER = ("gvA", "gvB", "gvE")
GV_LEN = {"gvA": 4000, "gvB": 3000, "gvE": 600}
GV_STEP = 6  # the base layer: a read every 6 bases, so 25 reads over every base 150 from the ends
HMER = "GCAAAAAGT"

# fg_delqual's loci on gvA: key -> (L, motif start, motif, [(events, next-base quality)] per read).
# L is the deleted reference position the reference model compares (T3.nonhmer: the first of two).
# Events are gv_toks'; the next base is the read base after the deletion's offset (LIBS: the last
# base before the D, so the first inserted base for D-then-I). Each locus has 2 reads starting at
# L - 70. GATK's inactive regions here are [300k+1, 300k+300], padded by 100: the Q200 reads
# (3220-3370) lie inside both padded spans they meet, so no region hard-clips them (a clip copies
# the qualities through setBaseQualities, which rejects a negative Java byte: "Base quality score
# -56 is invalid", in every mode). GATK's GoodCigarReadFilter drops the T4.di and T4.id input reads
# (consecutive indels) before any pileup; that input form of R4's hazard 2 is unreachable, but
# realigned reads in variant spans still carry D next to I (fg_delins).
DELQUAL = {
    "T1": (400, 398, HMER, [({400: [("D", 1)]}, 25)] * 2),
    "T2.q6": (800, 798, HMER, [({800: [("D", 1)]}, 6), ({800: [("D", 1)]}, 30)]),
    "T2.q7": (1200, 1198, HMER, [({1200: [("D", 1)]}, 7), ({1200: [("D", 1)]}, 30)]),
    "T3.nonhmer": (1600, 1599, "CAGT", [({1600: [("D", 2)]}, 30)] * 2),
    "T3.right": (2000, 1994, HMER, [({2000: [("D", 1)]}, 30)] * 2),
    "T4.di": (2400, 2399, "CAGT", [({2400: [("D", 1)], 2401: [("I", "AC")]}, 15)] * 2),
    "T4.id": (2800, 2799, "CAAG", [({2800: [("I", "TG"), ("D", 1)]}, 15)] * 2),
    "T4.q200": (3290, 3288, HMER, [({3290: [("D", 1)]}, 200), ({3290: [("D", 1)]}, 30)]),
    "T4.N": (3700, 3698, HMER, [({3700: [("D", 1)], 3701: [("X", "N")]}, 30)] * 2),
}
# gvB: fg_calls (d) (a deletion of AGC at 1000 followed by A, a SNP at 1001 under it), fg_calls
# (c) (an A-run at 2500-2503) and fg_disq's hmer (the deletion of the first A at 1730).
CALLS_DEL = (1000, 3)
CALLS_DEL_SNP = 1001
CALLS_WEAK = 2500
DISQ_SNP, DISQ_DEL = 1700, 1730
GV_MOTIFS = [("gvA", start, motif) for _, start, motif, _ in DELQUAL.values()] + [
    ("gvB", 999, "TAGCAT"), ("gvB", 2499, "CAAAAG"), ("gvB", 1728, HMER)]


def gv_check_reference(ref, k=10):
    """No k-mer twice except where it overlaps a motif (or a motif's adjusted flank)."""
    near = {c: set() for c in GV_ORDER}
    for contig, start, motif in GV_MOTIFS:
        near[contig].update(range(start - k, start + len(motif) + 1))
    seen = {}
    for c in GV_ORDER:
        s = ref[c]
        for i in range(len(s) - k + 1):
            if i + 1 in near[c]:
                continue
            kmer = s[i:i + k]
            if kmer in seen:
                raise SystemExit(f"10-mer {kmer} at {c}:{i + 1} also at {seen[kmer]}")
            seen[kmer] = f"{c}:{i + 1}"
    for contig, start, motif in GV_MOTIFS:
        s = ref[contig]
        assert s[start - 1:start - 1 + len(motif)] == motif
        assert s[start - 2] != motif[0] and s[start - 1 + len(motif)] != motif[-1]


def gv_reference():
    rng = random.Random(20261215)
    seen = set()
    ref = {c: unique_kmer_seq(rng, GV_LEN[c], seen) for c in GV_ORDER}
    for contig, start, motif in GV_MOTIFS:
        s = list(ref[contig])
        s[start - 1:start - 1 + len(motif)] = motif
        # the bases next to the motif differ from its end bases (no run reaches into it)
        for p, b in ((start - 2, motif[0]), (start - 1 + len(motif), motif[-1])):
            if s[p] == b:
                s[p] = rng.choice([c for c in "ACGT" if c not in (b, s[p - 1], s[p + 1])])
        ref[contig] = "".join(s)
    gv_check_reference(ref)
    with open(os.path.join(FIX, "ref_flow_gvcf.fa"), "w") as out:
        for c in GV_ORDER:
            out.write(f">{c}\n")
            for i in range(0, len(ref[c]), 60):
                out.write(ref[c][i:i + 60] + "\n")
    subprocess.run(["samtools", "faidx", "ref_flow_gvcf.fa"], cwd=FIX, check=True)
    subprocess.run(["samtools", "dict", "-u", "ref_flow_gvcf.fa", "-o", "ref_flow_gvcf.dict",
                    "ref_flow_gvcf.fa"], cwd=FIX, check=True)
    return ref, {c: hashlib.md5(ref[c].encode()).hexdigest() for c in GV_ORDER}


def gv_clean(r):
    """Clean flow tags: tp 0 and quality 40 at every base, t0 30-40 (seeded by the name)."""
    rng = random.Random(f"gvcf-tags:{r.name}")
    n = len(r.seq)
    r.tp = [0] * n
    r.qual = chr(33 + 40) * n
    r.t0 = "".join(chr(33 + rng.randint(30, 40)) for _ in range(n))
    return r


def set_qual(r, off, q):
    r.qual = r.qual[:off] + chr(33 + q) + r.qual[off + 1:]


def gv_layer(ref, contig, prefix, edits=({}, {}), clean=True, clips=False):
    """tiled()'s reads over the whole contig, a read every GV_STEP bases (haplotypes edits[0] and
    edits[1] alternately); clean tags unless `clean` is false (Read.tags' then)."""
    s = ref[contig]
    reads = tiled(contig, (Hap(s, edits[0]), Hap(s, edits[1])), prefix, step=GV_STEP, clips=clips)
    for r in reads:
        r.layer = True
        if clean:
            gv_clean(r)
        else:
            r.tags()
    return reads


def gv_barrier(reads, contig, pos):
    """A Q40 mismatch at `pos` in the clean 150M base-layer read with `pos` nearest its middle (one
    per read): one alt read among ~25 gives GQ 30-59 in both modes and no activity, so the GVCF
    block of a locus between two barriers spans exactly the positions between them."""
    cands = [r for r in reads if getattr(r, "layer", False) and r.contig == contig
             and r.cigar == f"{READ_LEN}M" and r.pos <= pos < r.pos + READ_LEN
             and not getattr(r, "barrier", False)]
    r = min(cands, key=lambda c: (abs(pos - (c.pos + READ_LEN // 2)), c.pos))
    off = pos - r.pos
    r.seq = r.seq[:off] + alt_of(r.seq[off]) + r.seq[off + 1:]
    r.barrier = True


def gv_toks(seq, start, n, events):
    """Alignment tokens (op, refpos, base) from the M at `start`, n read bases, with `events`
    {pos: [('X', base) | ('D', k) | ('I', bases)], applied in list order} at reference
    positions ('I' inserts before pos, 'D' deletes pos..pos+k-1)."""
    toks, p, k = [], start, 0
    while k < n:
        sub = None
        deleted = False
        for e in events.get(p, []):
            if e[0] == "I":
                toks.extend(("I", None, b) for b in e[1])
                k += len(e[1])
            elif e[0] == "D":
                toks.extend(("D", q, None) for q in range(p, p + e[1]))
                p += e[1]
                deleted = True
                break
            else:
                sub = e[1]
        if deleted:
            continue
        toks.append(("M", p, sub or seq[p - 1]))
        k += 1
        p += 1
    return toks


def gv_event_read(ref, contig, name, flag, start, events, next_q):
    """A clean read with `events`; the read bases next to the events (the last base before, the
    inserted ones, the first after) have quality 30, the deletion's next base `next_q`."""
    toks = gv_toks(ref[contig], start, READ_LEN, events)
    ops = [t[0] for t in toks]
    seq = "".join(t[2] for t in toks if t[0] != "D")
    r = gv_clean(Read(name, flag, contig, start, cigar_of(ops), seq))
    offs, o = [], 0
    for t in toks:
        offs.append(o if t[0] != "D" else None)
        o += t[0] != "D"
    ev = [i for i, t in enumerate(toks) if t[0] != "M"]
    lo, hi = ev[0], ev[-1]
    set_qual(r, offs[lo - 1], 30)
    for i in range(lo, hi + 2):
        if offs[i] is not None:
            set_qual(r, offs[i], 30)
    d0 = next(i for i, t in enumerate(toks) if t[0] == "D")
    before_d = max(offs[i] for i in range(d0) if offs[i] is not None)
    set_qual(r, before_d + 1, next_q)
    return r


def delqual_reads(ref):
    reads = gv_layer(ref, "gvA", "dq")
    for key, (loc, _, _, specs) in DELQUAL.items():
        for i, (events, q) in enumerate(specs):
            reads.append(gv_event_read(ref, "gvA", f"dq{key}{'ab'[i]}", 16 * i, loc - 70, events,
                                       q))
    return reads


SOFTCLIP_T5 = 1000  # the clipped reads' aligned start: clips over 980-999
SOFTCLIP_T6 = 2400  # clips over 2392-2399


def softclip_reads(ref):
    a = ref["gvA"]
    reads = gv_layer(ref, "gvA", "sc")
    c = SOFTCLIP_T5
    for i, (flag, match) in enumerate(((0, True), (16, True), (0, False), (16, False))):
        clip = a[c - 21:c - 1]
        if not match:
            clip = "".join(alt_of(b) for b in clip)
        r = gv_clean(Read(f"scT5{'abcd'[i]}", flag, "gvA", c, f"20S{READ_LEN - 20}M",
                          clip + a[c - 1:c - 1 + READ_LEN - 20]))
        set_qual(r, 20, 10)  # the first aligned base: no activity from the clip edge
        reads.append(r)
    c = SOFTCLIP_T6
    for i, (flag, mate_pos) in enumerate(((99, c + 250), (99, c + 256), (147, c - 300),
                                          (147, c - 306))):
        r = gv_clean(Read(f"scT6{'abcd'[i]}", flag, "gvA", c, f"8S{READ_LEN - 8}M",
                          a[c - 9:c - 9 + READ_LEN]))
        set_qual(r, 8, 10)
        mate = gv_clean(Read(r.name, 147 if flag == 99 else 99, "gvA", mate_pos,
                             f"{READ_LEN}M", a[mate_pos - 1:mate_pos - 1 + READ_LEN]))
        end = c + READ_LEN - 8 - 1
        if flag == 99:
            tlen = mate_pos + READ_LEN - 1 - c + 1
        else:
            tlen = -(end - mate_pos + 1)
        r.rnext, r.pnext, r.tlen = "=", mate_pos, tlen
        mate.rnext, mate.pnext, mate.tlen = "=", c, -tlen
        reads += [r, mate]
    for pos in (c - 9, c + 1, SOFTCLIP_T5 - 21, SOFTCLIP_T5 + 1):
        gv_barrier(reads, "gvA", pos)
    return reads


LOWMQ_T7 = 950  # the MQ 1/19/20 reads' start
TAIL_T8 = 2400  # the tail reads' last base
TAIL_QUALS = (2, 4, 6, 5, 7, 8, 9, 7)  # their last 8 bases (2393-2400)


def lowmq_tails_reads(ref):
    a = ref["gvA"]
    reads = gv_layer(ref, "gvA", "lt")
    s = LOWMQ_T7
    for i, mq in enumerate((1, 19, 20)):
        reads.append(gv_clean(Read(f"ltT7mq{mq}", 16 * (i % 2), "gvA", s, f"{READ_LEN}M",
                                   a[s - 1:s - 1 + READ_LEN], mapq=mq)))
    start = TAIL_T8 - READ_LEN + 1
    for i in range(4):
        r = gv_clean(Read(f"ltT8{'abcd'[i]}", 16 * (i % 2), "gvA", start, f"{READ_LEN}M",
                          a[start - 1:start - 1 + READ_LEN]))
        for k, q in enumerate(TAIL_QUALS):
            set_qual(r, READ_LEN - len(TAIL_QUALS) + k, q)
        reads.append(r)
    for pos in (LOWMQ_T7 + 29, LOWMQ_T7 + 71, TAIL_T8 - 8, TAIL_T8 - 4, TAIL_T8 + 1):
        gv_barrier(reads, "gvA", pos)
    return reads


# fg_disq's disqualified read: a clean (tp 0, quality 40) reference read over the SNP and the
# deletion whose base at offset DISQ_MISMATCH mismatches every haplotype: its tags claim with
# certainty what no haplotype has. Its best flow likelihood falls between the dynamic threshold
# and the static one, so it is dropped with dynamic disqualification on and kept with it off
# (checked against rgatk's flow VCF, which equals GATK's; other offsets give no such split).
DISQ_START = 1640
DISQ_MISMATCH = 20


def disq_reads(ref):
    b = ref["gvB"]
    edits = {DISQ_SNP: ("X", alt_of(b[DISQ_SNP - 1])), DISQ_DEL: ("D", 1)}
    reads = gv_layer(ref, "gvB", "dz", edits=({}, edits), clean=False)
    seq = b[DISQ_START - 1:DISQ_START - 1 + READ_LEN]
    seq = seq[:DISQ_MISMATCH] + alt_of(seq[DISQ_MISMATCH]) + seq[DISQ_MISMATCH + 1:]
    reads.append(gv_clean(Read("dzBAD", 0, "gvB", DISQ_START, f"{READ_LEN}M", seq)))
    return reads


CALLS_PHASE = (400, 410)  # (e)
# (a): a SNP on CALLS_ZERO[2] reads at mapping quality CALLS_ZERO[3], starting at CALLS_ZERO[1] + 3i.
# DRAGEN FRD's foreign-allele prior is log10 P(F) = -MQ/10 - 3.477 per read
# (GenotypeLikelihoodCalculatorDRAGEN.computeCriticalValues), so low-MQ alt reads make the
# foreign-read hom-ref beat the het; allele filtering (no FRD) keeps the allele. CALLS_ZERO_REF more
# reference reads (starting 1400 + 6i) deepen the site, which favours FRD's hom-ref (its
# foreign fraction is the alt reads' share).
CALLS_ZERO = (1500, 1430, 6, 5)
CALLS_ZERO_REF = 25
CALLS_FRD = (2000, 1930, 8)  # (b): SNP, the alt reads' one start, their number
CALLS_WEAK_READS = 4  # (c)


def weak_hmer_reads(b, pos, n, prefix, step, q=5):
    """n reads with a 1-base insertion in the A-run at `pos` (AAAA -> AAAAA), the read run's ends
    carrying tp -1 at quality q: their flows say the run may well be one shorter (the reference),
    so the allele's flow likelihood is weak while the bases next to the insertion are Q40 (active).
    Read i starts at pos - 70 + i * step."""
    reads = []
    for i in range(n):
        start = pos - 70 + i * step
        toks = gv_toks(b, start, READ_LEN, {pos: [("I", "A")]})
        seq = "".join(t[2] for t in toks if t[0] != "D")
        r = Read(f"{prefix}{i:02d}", 16 * (i % 2), "gvB", start,
                 cigar_of([t[0] for t in toks]), seq)
        r.tags()
        first = next(k for k, t in enumerate(toks) if t[0] == "I")
        for off in (first, first + 4):
            r.tp[off] = -1
            set_qual(r, off, q)
        for off in range(first + 1, first + 4):
            r.tp[off] = 0
        reads.append(r)
    return reads


def calls_reads(ref):
    b = ref["gvB"]
    hap0 = {CALLS_DEL_SNP: ("X", alt_of(b[CALLS_DEL_SNP - 1]))}
    hap1 = {p: ("X", alt_of(b[p - 1])) for p in CALLS_PHASE}
    hap1[CALLS_DEL[0]] = ("D", CALLS_DEL[1])
    reads = gv_layer(ref, "gvB", "ca", edits=(hap0, hap1), clean=False, clips=True)
    snp, start, n = CALLS_FRD
    for i in range(n):
        r = Read(f"cab{i:02d}", 16 * (i % 2), "gvB", start, f"{READ_LEN}M",
                 b[start - 1:snp - 1] + alt_of(b[snp - 1]) + b[snp:start - 1 + READ_LEN])
        r.tags()
        reads.append(r)
    snp, start, n, mq = CALLS_ZERO
    for i in range(n):
        s0 = start + 3 * i
        r = Read(f"caa{i:02d}", 16 * (i % 2), "gvB", s0, f"{READ_LEN}M",
                 b[s0 - 1:snp - 1] + alt_of(b[snp - 1]) + b[snp:s0 - 1 + READ_LEN], mapq=mq)
        r.tags()
        reads.append(r)
    for i in range(CALLS_ZERO_REF):
        s0 = 1400 + 6 * i
        r = Read(f"car{i:02d}", 16 * (i % 2), "gvB", s0, f"{READ_LEN}M",
                 b[s0 - 1:s0 - 1 + READ_LEN])
        r.tags()
        reads.append(r)
    reads += weak_hmer_reads(b, CALLS_WEAK, CALLS_WEAK_READS, "cac", 0)
    return reads


# fg_delins (gvA, an active region): R4 hazard 2 through realignment. Haplotype 1 replaces 6 reference
# bases D1-D6 (see delins_site) with 6 unlike bases I1-I6, written as substitutions (input
# 150M). GATK's haplotype-to-reference Smith-Waterman prefers a 6D6I to six mismatches, and
# CigarBuilder writes the deletion before the insertion, so reads realigned to that haplotype
# (AlignmentUtils.createReadAlignedToRef) carry "D directly followed by I". The first
# inserted base equals D3: in flow mode the reference model reads the deletion's quality at D3
# from it (offset + 1 is the first inserted base: Q40, the clean reads' quality), and 30 at the
# other deleted bases and in normal mode. Neither the base after the insertion nor the last
# inserted base equals D3, so another offset gives 30 too. Haplotype 0 has a SNP at D2: its call
# ends the event's span in the gVCF, so D3-D5 get reference sites (a site inside a called event is
# not written). They form one GQ-0 block whose PLs are the element-wise minimum over its sites:
# with 30 at every site the hom-var PL is 120; Q40 at D3 brings it to about 0.
DELINS_FROM = 2850
DELINS_LEN = 6


def delins_site(a):
    """(pos, inserted bases): the first position from DELINS_FROM whose D3 is unique among D1-D6
    and unlike the bases before and after them, D1 unlike the base before and D6 unlike both (no
    shifted or left-aligned alignment), with a letter w in none of these. The inserted bases are D3 then
    w five times: apart from I1 = D3, no inserted base matches a deleted or flanking one, so the
    6D6I costs less than any alignment with matches (aligning I1 to D3 instead costs 27 more under
    GATK's haplotype Smith-Waterman scores 200/-150/-260/-11)."""
    p = DELINS_FROM
    while True:
        d = a[p - 1:p - 1 + DELINS_LEN]
        before, after = a[p - 2], a[p - 1 + DELINS_LEN]
        w = [c for c in "ACGT" if c not in d and c not in (before, after)]
        if (d.count(d[2]) == 1 and d[2] not in (before, after) and d[0] != before
                and d[-1] not in (before, after) and w):
            return p, d[2] + w[0] * (DELINS_LEN - 1)
        p += 1


def delins_reads(ref):
    a = ref["gvA"]
    pos, ins = delins_site(a)
    hap0 = {pos + 1: ("X", alt_of(a[pos]))}
    # as input, six substitutions (150M: GoodCigarReadFilter drops an input D next to an I)
    hap1 = {pos + k: ("X", ins[k]) for k in range(DELINS_LEN)}
    haps = (Hap(a, hap0), Hap(a, hap1))
    # tiled()'s layer, except that a read whose start falls in the deletion starts after it
    reads = []
    for n, start in enumerate(range(1, GV_LEN["gvA"] - READ_LEN + 2, GV_STEP)):
        hap = haps[n % 2]
        while start not in hap.index:
            start += 1
        toks = hap.take(start, READ_LEN)
        if toks is None:
            break
        p0, ops, seq = render(toks)
        r = gv_clean(Read(f"di{n:05d}", 16 if (n // 2) % 2 else 0, "gvA", p0, cigar_of(ops), seq))
        reads.append(r)
    return reads


def gv_write_sam(name, m5, reads):
    """latin-1, so that a quality above 93 is one byte (SAM text cannot hold it: see
    scripts/oracle/sam-raw-qual-bam.py)."""
    rank = {c: i for i, c in enumerate(GV_ORDER)}
    hdr = ["@HD\tVN:1.6\tSO:coordinate"]
    hdr += [f"@SQ\tSN:{c}\tLN:{GV_LEN[c]}\tM5:{m5[c]}" for c in GV_ORDER]
    hdr.append(f"@RG\tID:rg1\tSM:s1\tPL:ULTIMA\tFO:{FO}")
    with open(os.path.join(FIX, name), "w", encoding="latin-1", newline="\n") as out:
        for h in hdr:
            out.write(h + "\n")
        for r in sorted(reads, key=lambda r: (rank[r.contig], r.pos)):
            out.write(r.line() + "\n")


def gvcf_loci(ref):
    """gvcf_loci.tsv: fixture, T (key), contig, pos, note."""
    rows = []
    dpos, dins = delins_site(ref["gvA"])
    notes = {
        "T1": "1D left-aligned in GCAAAAAGT, next base Q25 (2 reads)",
        "T2.q6": "1D left-aligned in GCAAAAAGT, next base Q6 (1 read) and Q30 (1 read)",
        "T2.q7": "1D left-aligned in GCAAAAAGT, next base Q7 (1 read) and Q30 (1 read)",
        "T3.nonhmer": "1M2D1M of AG in CAGT, next base T (2 reads); the second deleted base is pos+1",
        "T3.right": "1D right-aligned (last A of GCAAAAAGT), next base G (2 reads)",
        "T4.di": "1D then 2I (AC), the first inserted base equal to the deleted A, Q15 (2 reads)",
        "T4.id": "2I (TG) then 1D, the base after the D equal to the deleted A, Q15 (2 reads)",
        "T4.q200": "1D left-aligned in GCAAAAAGT, next base Q200 (1 read) and Q30 (1 read)",
        "T4.N": "1D left-aligned in GCAAAAAGT, next base N (2 reads; BAM stores n as N)",
    }
    for key, (loc, _, _, _) in DELQUAL.items():
        rows.append(("fg_delqual", key, "gvA", loc, notes[key]))
    rows += [
        ("fg_delqual", "T15", "gvE", 1, "gvE (600 bases): no read"),
        ("fg_softclip", "T5", "gvA", SOFTCLIP_T5 - 10,
         "single-end 20S130M at 1000, clips over 980-999 (2 matching, 2 mismatching); "
         "barriers 979 and 1001"),
        ("fg_softclip", "T6", "gvA", SOFTCLIP_T6 - 4,
         "paired 8S142M at 2400 (2 forward, 2 reverse), clips over 2392-2399 matching; "
         "barriers 2391 and 2401"),
        ("fg_lowmq_tails", "T7", "gvA", LOWMQ_T7 + 50,
         "reads at MQ 1, 19 and 20 over 950-1099; barriers 979 and 1021"),
        ("fg_lowmq_tails", "T8.low", "gvA", TAIL_T8 - 6,
         "4 reads ending at 2400, tail qualities 2,4,6 over 2393-2395; barriers 2392 and 2396"),
        ("fg_lowmq_tails", "T8.high", "gvA", TAIL_T8 - 2,
         "the same reads, tail qualities 7,8,9,7 over 2397-2400; barriers 2396 and 2401"),
        ("fg_disq", "T9", "gvB", DISQ_SNP,
         f"het SNP; het 1D at {DISQ_DEL}; read dzBAD ({DISQ_START}-{DISQ_START + READ_LEN - 1}) "
         "disqualified"),
        ("fg_calls", "e", "gvB", CALLS_PHASE[0], f"het SNPs at {CALLS_PHASE[0]} and "
         f"{CALLS_PHASE[1]} on one haplotype (phasing)"),
        ("fg_calls", "d", "gvB", CALLS_DEL[0] - 1,
         f"het deletion of {CALLS_DEL[1]} bases at {CALLS_DEL[0]} (anchor {CALLS_DEL[0] - 1}, "
         f"next base equal to the first deleted), het SNP at {CALLS_DEL_SNP} under it"),
        ("fg_calls", "T11", "gvB", CALLS_ZERO[0],
         f"SNP on {CALLS_ZERO[2]} reads at MQ {CALLS_ZERO[3]}: the allele survives filtering, FRD "
         "makes the genotype 0/0"),
        ("fg_calls", "T14", "gvB", CALLS_FRD[0],
         f"SNP on {CALLS_FRD[2]} reads all starting at {CALLS_FRD[1]}, both strands (FRD)"),
        ("fg_calls", "T10", "gvB", CALLS_WEAK - 1,
         f"1I in AAAA on {CALLS_WEAK_READS} reads (anchor {CALLS_WEAK - 1}), run ends tp -1 at Q5: "
         "a lone very weak allele that filtering removes"),
    ]
    rows += [
        ("fg_delins", "T4.realigned", "gvA", dpos + 2,
         f"D3 of the {DELINS_LEN}-base replacement at {dpos} by {dins} (reads realigned "
         f"{DELINS_LEN}D{DELINS_LEN}I; I1 = D3, Q40); SNP at {dpos + 1} on the other haplotype; "
         f"D3-D5 one block"),
    ]
    with open(os.path.join(FIX, "gvcf_loci.tsv"), "w") as out:
        out.write("# The loci of the GVCF fixtures (scripts/oracle/make-hc-flow-fixtures.py):\n")
        out.write("# fixture\tT\tcontig\tpos\tnote\n")
        for row in rows:
            out.write("\t".join(str(x) for x in row) + "\n")


def gvcf_fixtures():
    ref, m5 = gv_reference()
    gv_write_sam("fg_delqual.sam", m5, delqual_reads(ref))
    gv_write_sam("fg_softclip.sam", m5, softclip_reads(ref))
    gv_write_sam("fg_lowmq_tails.sam", m5, lowmq_tails_reads(ref))
    gv_write_sam("fg_disq.sam", m5, disq_reads(ref))
    gv_write_sam("fg_calls.sam", m5, calls_reads(ref))
    gv_write_sam("fg_delins.sam", m5, delins_reads(ref))
    gvcf_loci(ref)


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

    gvcf_fixtures()

if __name__ == "__main__":
    sys.exit(main())
