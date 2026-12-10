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

Assembly fixtures (goldens: tests/golden/hc/assembly/, scripts/oracle/make-hc-assembly-cases.sh;
the files above are written again unchanged):

- ref_asm.fa (+ .fai, .dict via samtools): contigs chrA 4000, chrB 1500, str1 4000, edge1 700,
  edge2 260, nref 1500; random bases in which no 10-mer occurs twice per contig, except the
  designed repeats of str1 and the N run of nref.
- snv_indel.sam (+ assembly_snv.bed): two haplotypes (~25x, 100-base reads): het and hom SNPs,
  adjacent SNPs (chrA:800-805), 1-20 base insertions and deletions, a multi-allelic SNP
  (chrA:3400) and a deletion/insertion multi-allelic site (chrB:400), a SNP next to a deletion.
- str.sam: indels in str1's (CA)x8 at 600 (k=10 reference k-mers repeat), (AGGC)x9 at 1300 (k=10
  and 25 repeat: k=35), (TG)x46 at 2100 (repeats up to k=85, the last attempt); insertions
  copying reference bases from 115 upstream at 2750 (15 bases: a k=10 graph cycle) and 3500
  (30 bases: cycles at k=10 and 25).
- softclip.sam: chrA high-quality soft clips (junk and reference bases) at 600, low-quality tails
  and heads (Q2, Q9, Q10) at 1600, reads entirely Q2/Q9 carrying another allele at 2600, a
  deletion shown as a soft clip near read ends at 3400.
- pairs.sam: 300-base background fragments; overlapping mates over chrA:700 (some disagreeing);
  60-80-base fragments reading into the adaptor at chrA:1600 (adaptor soft-clipped or aligned);
  mates on chrB and unmapped mates at chrA:2600.
- edge.sam: variants within 100 bases of both ends of edge1 and of edge2 (shorter than a region).
- ns.sam: nref has a 20-N run (700-719) and an N at 900; reads carry real bases there, and N
  bases of quality 2 or 40; SNPs nearby.
- dense_haps.sam: reads with random alleles at 10 SNPs 26 bases apart (chrA:1000-1234, 1024
  paths, over the 128-haplotype cap) and 7 SNPs (chrB:600-756, exactly 128 paths).
"""
import hashlib
import os
import random
import subprocess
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


# ----------------------------------------------------------------------------------------------
# Assembly fixtures (tests/golden/hc/assembly/, scripts/oracle/make-hc-assembly-cases.sh). They use
# their own reference, ref_asm.fa, so that every repeat in it is put there on purpose: outside the
# designed features no 10-mer occurs twice in a contig.

ASM_ORDER = ("chrA", "chrB", "str1", "edge1", "edge2", "nref")
ASM_LEN = {"chrA": 4000, "chrB": 1500, "str1": 4000, "edge1": 700, "edge2": 260, "nref": 1500}
ADAPTOR_RC = "".join(COMP[b] for b in reversed(ADAPTOR))


def unique_kmer_seq(rng, n, k=10):
    """n random bases in which no k-mer occurs twice (greedy; a dead end accepts a repeat)."""
    seq, seen = [], set()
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


def asm_reference():
    """ref_asm.fa (+ .fai, .dict via samtools). Returns (reference, truth): truth is the
    reference with real bases where the reference has N (nref)."""
    rng = random.Random(20261206)
    truth = {c: unique_kmer_seq(rng, ASM_LEN[c]) for c in ASM_ORDER}
    s = list(truth["str1"])

    def put(pos, motif):
        s[pos - 1:pos - 1 + len(motif)] = list(motif)
    put(600, "CA" * 8)  # 16 bases: repeated 10-mers, unique 25-mers
    put(1300, "AGGC" * 9)  # 36 bases: repeated 10- and 25-mers, unique 35-mers
    put(2100, "TG" * 46)  # 92 bases: repeated k-mers up to k = 85
    truth["str1"] = "".join(s)
    ref = dict(truth)
    n = list(ref["nref"])
    for p in list(range(700, 720)) + [900]:
        n[p - 1] = "N"
    ref["nref"] = "".join(n)
    with open(os.path.join(FIX, "ref_asm.fa"), "w") as out:
        for c in ASM_ORDER:
            out.write(f">{c}\n")
            for i in range(0, len(ref[c]), 60):
                out.write(ref[c][i:i + 60] + "\n")
    subprocess.run(["samtools", "faidx", "ref_asm.fa"], cwd=FIX, check=True)
    subprocess.run(["samtools", "dict", "-u", "ref_asm.fa", "-o", "ref_asm.dict", "ref_asm.fa"],
                   cwd=FIX, check=True)
    m5 = {c: hashlib.md5(ref[c].encode()).hexdigest() for c in ASM_ORDER}
    return ref, truth, m5


class Hap:
    """A haplotype of one contig: the reference with edits {pos: ('X', base) | ('D', n) |
    ('I', seq)} ('I' inserts seq before pos, 'D' deletes pos..pos+n-1), as alignment tokens
    [op, refpos, base] with op M, I or D."""

    def __init__(self, ref, edits):
        self.toks = []
        p = 1
        while p <= len(ref):
            e = edits.get(p)
            if e is not None and e[0] == "I":
                self.toks.extend(("I", None, b) for b in e[1])
            if e is not None and e[0] == "D":
                self.toks.extend(("D", q, None) for q in range(p, min(p + e[1], len(ref) + 1)))
                p += e[1]
                continue
            self.toks.append(("M", p, e[1] if e is not None and e[0] == "X" else ref[p - 1]))
            p += 1
        self.index = {}
        for i, t in enumerate(self.toks):
            if t[0] == "M" and t[1] not in self.index:
                self.index[t[1]] = i
        self.last = max(self.index)

    def take(self, start, nbases, qual="I"):
        """Tokens [op, refpos, base, qual] from the first M at or after start, nbases bases."""
        while start not in self.index:
            start += 1
        i, out, n = self.index[start], [], 0
        while i < len(self.toks) and n < nbases:
            op, rp, b = self.toks[i]
            out.append([op, rp, b, None if op == "D" else qual])
            n += op != "D"
            i += 1
        return out


def nbases(toks):
    return sum(t[0] != "D" for t in toks)


def first_bases(toks, n):
    out = []
    for t in toks:
        if nbases(out) == n:
            break
        out.append(t)
    return out


def last_bases(toks, n):
    return first_bases(toks[::-1], n)[::-1]


def soft_clip(toks, n, side):
    """Soft-clip the first (side 'L') or last ('R') n bases of a read's tokens."""
    seq = toks if side == "L" else toks[::-1]
    out, k = [], 0
    for t in seq:
        if k < n and t[0] != "D":
            out.append(["S", None, t[2], t[3]])
            k += 1
        elif k < n:
            continue
        else:
            out.append(t)
    return out if side == "L" else out[::-1]


def render(toks):
    """(pos, cigar, seq, qual): I or S before the first / after the last M become S, D there
    is dropped."""
    m = [i for i, t in enumerate(toks) if t[0] == "M"]
    lo, hi = m[0], m[-1]
    ops = []
    for i, t in enumerate(toks):
        op = t[0]
        if i < lo or i > hi:
            if op == "D":
                continue
            op = "S"
        ops.append((op, t[2], t[3]))
    cig = []
    for op, _, _ in ops:
        if cig and cig[-1][0] == op:
            cig[-1][1] += 1
        else:
            cig.append([op, 1])
    seq = "".join(b for op, b, _ in ops if op != "D")
    qual = "".join(q for op, _, q in ops if op != "D")
    return toks[lo][1], "".join(f"{n}{op}" for op, n in cig), seq, qual


def ref_end(toks):
    """The reference position of the last aligned (M) base."""
    return [t for t in toks if t[0] == "M"][-1][1]


def single(name, contig, toks, reverse, mapq=60):
    pos, cigar, seq, qual = render(toks)
    return Rec(name, 16 if reverse else 0, contig, pos, mapq, cigar, seq, qual)


def fr_pair(name, contig, t1, t2, fwd_first=True):
    """A proper FR pair: t1 the forward read's tokens, t2 the reverse read's; read 1 is the
    forward read when fwd_first. TLEN from the forward read's start to the reverse read's
    end."""
    p1, c1, s1, q1 = render(t1)
    p2, c2, s2, q2 = render(t2)
    tlen = ref_end(t2) - p1 + 1
    f1, f2 = (99, 147) if fwd_first else (163, 83)
    return [Rec(name, f1, contig, p1, 60, c1, s1, q1, "=", p2, tlen),
            Rec(name, f2, contig, p2, 60, c2, s2, q2, "=", p1, -tlen)]


def asm_header(m5):
    lines = ["@HD\tVN:1.6\tSO:coordinate"]
    lines += [f"@SQ\tSN:{c}\tLN:{ASM_LEN[c]}\tM5:{m5[c]}" for c in ASM_ORDER]
    lines.append(RG)
    return lines


def tiled(contig, haps, lo, hi, step, length, prefix, rev_every=2):
    """Single-end reads at lo, lo+step, ... (and one ending at hi), drawn from haps in turn."""
    starts = list(range(lo, hi - length + 2, step))
    if starts[-1] != hi - length + 1:
        starts.append(hi - length + 1)
    recs = []
    for i, s in enumerate(starts):
        toks = haps[i % len(haps)].take(s, length)
        recs.append(single(f"{prefix}{i:04d}", contig, toks, i % rev_every == 1))
    return recs


def snv_indel(ref, m5):
    rng = random.Random(9001)
    ins20 = "".join(rng.choice("ACGT") for _ in range(20))
    a = ref["chrA"]
    alt2 = {"A": "T", "C": "A", "G": "T", "T": "G"}
    h1 = {300: ("X", alt_of(a[299])), 330: ("X", alt_of(a[329])),
          800: ("X", alt_of(a[799])), 801: ("X", alt_of(a[800])), 803: ("X", alt_of(a[802])),
          1340: ("D", 1), 1800: ("D", 5), 2400: ("D", 20),
          3400: ("X", alt_of(a[3399])), 3600: ("D", 2)}
    h2 = {330: ("X", alt_of(a[329])), 805: ("X", alt_of(a[804])), 1300: ("I", "T"),
          1830: ("I", "GATTACAG"), 2900: ("I", ins20), 3400: ("X", alt2[a[3399]]),
          3600: ("D", 2)}
    b = ref["chrB"]
    g1 = {400: ("D", 3), 899: ("X", alt_of(b[898])), 900: ("D", 2), 1200: ("I", "C")}
    g2 = {400: ("I", "AC"), 1200: ("I", "C"), 1210: ("X", alt_of(b[1209]))}
    recs = tiled("chrA", [Hap(a, h1), Hap(a, h2)], 1, len(a), 4, 100, "sv")
    recs += tiled("chrB", [Hap(b, g1), Hap(b, g2)], 1, len(b), 4, 100, "svb")
    write_sam("snv_indel.sam", asm_header(m5), recs, ASM_ORDER)
    with open(os.path.join(FIX, "assembly_snv.bed"), "w") as out:
        out.write("chrA\t249\t850\nchrA\t1819\t2410\nchrB\t0\t1000\n")


def str_fixture(ref, m5):
    s = ref["str1"]
    # Reads are 150 bases up to str1:2450 and 100 bases after it. Inserted at 2750: the 15
    # bases 115 upstream (2635-2649), at 3500: the 30 bases 115 upstream (3385-3414). No read
    # holds both copies, so their k-mers are unique in the reference and in every read, but the
    # inserted copy threads back onto the reference path: a cycle at k=10 (2750), at k=10 and
    # k=25 (3500).
    h1 = {600: ("D", 2), 1300: ("D", 4), 2100: ("I", "TGTG"),
          2750: ("I", s[2750 - 116:2750 - 101]), 3500: ("I", s[3500 - 116:3500 - 86])}
    haps = [Hap(s, h1), Hap(s, {})]
    recs = tiled("str1", haps, 1, 2450, 5, 150, "st")
    recs += tiled("str1", haps, 2401, len(s), 4, 100, "su")
    write_sam("str.sam", asm_header(m5), recs, ASM_ORDER)


def softclip(ref, m5):
    rng = random.Random(4242)
    a = ref["chrA"]
    h1 = Hap(a, {600: ("X", alt_of(a[599])), 1600: ("X", alt_of(a[1599])),
                 2600: ("X", alt_of(a[2599])), 3400: ("D", 4)})
    h0 = Hap(a, {})
    recs = []
    # chrA:600: high-quality soft clips at either or both ends; junk or reference bases.
    for i, s in enumerate(range(450, 700, 3)):
        toks = [h1, h0][i % 2].take(s, 100)
        c = 10 + i % 16
        if i % 3 in (1, 0) and i % 7 != 3:
            toks = soft_clip(toks, c, "L" if i % 3 == 1 else "R")
        if i % 7 == 0:
            toks = soft_clip(toks, 12, "L")
        if i % 4 >= 2:
            for t in toks:
                if t[0] == "S":
                    t[2] = rng.choice("ACGT")
        recs.append(single(f"sc{i:04d}", "chrA", toks, i % 2 == 1))
    # chrA:1600: low-quality tails (Q2, Q9 clipped; Q10 kept) and heads.
    for i, s in enumerate(range(1450, 1700, 3)):
        toks = [h1, h0][i % 2].take(s, 100)
        t = 5 + i % 26
        if i % 4 == 1:
            for x in [u for u in toks if u[0] != "D"][-t:]:
                x[3] = "#"
        elif i % 4 == 2:
            for x in [u for u in toks if u[0] != "D"][-t:]:
                x[3] = "*"
        elif i % 4 == 3:
            bases = [u for u in toks if u[0] != "D"]
            for x in bases[:t]:
                x[3] = "+"
            for x in bases[-3:]:
                x[3] = "#"
        recs.append(single(f"lq{i:04d}", "chrA", toks, i % 2 == 0))
    # chrA:2600: reads entirely Q2 or Q9 that carry another allele at 2620.
    for i, s in enumerate(range(2450, 2700, 3)):
        recs.append(single(f"aq{i:04d}", "chrA", [h1, h0][i % 2].take(s, 100), i % 2 == 1))
    hx = Hap(a, {2620: ("X", alt_of(a[2619]))})
    for i in range(20):
        toks = hx.take(2540 + i * 3, 100, "#" if i % 2 else "*")
        recs.append(single(f"allq{i:02d}", "chrA", toks, i % 3 == 0))
    # chrA:3400: a 4-base deletion; reads where it falls within 12 bases of an end show it as a
    # soft clip, as an aligner would.
    for i, s in enumerate(range(3250, 3500, 3)):
        toks = [h1, h0][i % 2].take(s, 100)
        bases = [u for u in toks if u[0] != "D"]
        d = [k for k, u in enumerate(toks) if u[0] == "D"]
        if d:
            before = nbases(toks[:d[0]])
            if before < 12:
                toks = soft_clip(toks, before, "L")
            elif len(bases) - before < 12:
                toks = soft_clip(toks, len(bases) - before, "R")
        recs.append(single(f"dc{i:04d}", "chrA", toks, i % 2 == 0))
    write_sam("softclip.sam", asm_header(m5), recs, ASM_ORDER)


def pairs(ref, m5):
    a, b = ref["chrA"], ref["chrB"]
    ha1 = Hap(a, {700: ("X", alt_of(a[699])), 2600: ("X", alt_of(a[2599]))})
    ha2 = Hap(a, {1600: ("X", alt_of(a[1599]))})
    hb1 = Hap(b, {1050: ("X", alt_of(b[1049]))})
    hb0 = Hap(b, {})
    recs = []
    # Background: 300-base fragments, 100-base reads, both orientations.
    for contig, haps, lo, hi in (("chrA", (ha1, ha2), 300, 3700), ("chrB", (hb1, hb0), 50, 1400)):
        for i, s in enumerate(range(lo, hi - 300, 8)):
            frag = haps[i % 2].take(s, 300)
            recs += fr_pair(f"bg{contig}{i:04d}", contig, first_bases(frag, 100),
                            last_bases(frag, 100), i % 4 < 2)
    # chrA:700: 150-base fragments, mates overlap by 50 bases over the SNP; some mates disagree
    # at 700, some with a lower quality there.
    for i, s in enumerate(range(600, 652, 2)):
        frag = (ha1 if i % 3 else Hap(a, {})).take(s, 150)
        t1 = [list(t) for t in first_bases(frag, 100)]
        t2 = [list(t) for t in last_bases(frag, 100)]
        if i % 3 == 1:
            for t in t2:
                if t[1] == 700:
                    t[2] = a[699]
        if i % 5 == 0:
            for t in t2:
                if t[1] == 700:
                    t[3] = "5"
        recs += fr_pair(f"ov{i:03d}", "chrA", t1, t2, i % 2 == 0)
    # chrA:1600: 60-80-base fragments read into the adaptor; the adaptor is soft-clipped or
    # aligned (mismatching).
    for i, s in enumerate(range(1550, 1600, 2)):
        flen = 60 + (i * 7) % 21
        frag = (ha2 if i % 2 else Hap(a, {})).take(s, flen)
        if i % 3:
            t1 = frag + [["S", None, x, "I"] for x in ADAPTOR[:100 - flen]]
            t2 = [["S", None, x, "I"] for x in ADAPTOR_RC[-(100 - flen):]] + frag
        else:
            end = ref_end(frag)
            t1 = frag + [["M", q, x, "I"] for q, x in zip(range(end + 1, end + 101), ADAPTOR)][:100 - flen]
            pre = list(range(s - (100 - flen), s))
            t2 = [["M", q, x, "I"] for q, x in zip(pre, ADAPTOR_RC[-(100 - flen):])] + frag
        recs += fr_pair(f"ad{i:03d}", "chrA", [list(t) for t in t1], [list(t) for t in t2],
                        i % 4 < 2)
    # chrA:2600: mates on chrB (around the chrB:1050 SNP) and unmapped mates.
    for i, s in enumerate(range(2520, 2600, 2)):
        p1, c1, s1, q1 = render(ha1.take(s, 100) if i % 2 else Hap(a, {}).take(s, 100))
        bs = 960 + i * 2
        p2, c2, s2, q2 = render(hb1.take(bs, 100) if i % 2 else hb0.take(bs, 100))
        recs.append(Rec(f"xc{i:03d}", 97, "chrA", p1, 60, c1, s1, q1, "chrB", p2, 0))
        recs.append(Rec(f"xc{i:03d}", 145, "chrB", p2, 60, c2, s2, q2, "chrA", p1, 0))
    for i, s in enumerate(range(2550, 2610, 3)):
        p1, c1, s1, q1 = render(ha1.take(s, 100) if i % 2 else Hap(a, {}).take(s, 100))
        mate = "".join(random.Random(i).choice("ACGT") for _ in range(100))
        recs.append(Rec(f"um{i:03d}", 73, "chrA", p1, 60, c1, s1, q1, "=", p1, 0))
        recs.append(Rec(f"um{i:03d}", 133, "chrA", p1, 0, "*", mate, "I" * 100, "=", p1, 0))
    write_sam("pairs.sam", asm_header(m5), recs, ASM_ORDER)


def edge(ref, m5):
    e1, e2 = ref["edge1"], ref["edge2"]
    h1 = Hap(e1, {20: ("X", alt_of(e1[19])), 50: ("D", 3), 650: ("I", "GA"),
                  680: ("X", alt_of(e1[679]))})
    g1 = Hap(e2, {30: ("X", alt_of(e2[29])), 235: ("X", alt_of(e2[234]))})
    recs = tiled("edge1", [h1, Hap(e1, {})], 1, len(e1), 3, 100, "ea")
    recs += tiled("edge2", [g1, Hap(e2, {})], 1, len(e2), 2, 100, "eb")
    write_sam("edge.sam", asm_header(m5), recs, ASM_ORDER)


def ns(truth, m5):
    t = truth["nref"]
    h1 = Hap(t, {680: ("X", alt_of(t[679])), 745: ("X", alt_of(t[744])),
                 905: ("X", alt_of(t[904])), 1200: ("X", alt_of(t[1199]))})
    recs = []
    for i, r in enumerate(tiled("nref", [h1, Hap(t, {})], 450, 1450, 3, 100, "nn")):
        seq, qual = list(r.f[9]), list(r.f[10])
        if i % 5 == 0:
            for k in (20, 47):
                seq[k], qual[k] = "N", "#"
        elif i % 5 == 1:
            seq[60] = "N"
        if i % 11 == 0:
            for k in (30, 31, 32):
                seq[k], qual[k] = "N", "#"
        f = list(r.f)
        f[9], f[10] = "".join(seq), "".join(qual)
        r.f = tuple(f)
        recs.append(r)
    write_sam("ns.sam", asm_header(m5), recs, ASM_ORDER)


def dense_haps(ref, m5):
    """Het SNPs 26 bases apart (bubbles apart at k=25 too), each read with random alleles:
    2^10 paths at chrA:1000-1234, 2^7 = 128 at chrB:600-756."""
    rng = random.Random(128)
    recs = []
    for contig, first, nsnp, lo, hi in (("chrA", 1000, 10, 880, 1360), ("chrB", 600, 7, 480, 880)):
        s = ref[contig]
        snps = [first + 26 * k for k in range(nsnp)]
        for i, st in enumerate(range(lo, hi - 99, 2)):
            edits = {p: ("X", alt_of(s[p - 1])) for p in snps if rng.random() < 0.5}
            recs.append(single(f"dh{contig}{i:04d}", contig, Hap(s, edits).take(st, 100),
                               i % 2 == 1))
    write_sam("dense_haps.sam", asm_header(m5), recs, ASM_ORDER)


def assembly_fixtures():
    ref, truth, m5 = asm_reference()
    snv_indel(ref, m5)
    str_fixture(ref, m5)
    softclip(ref, m5)
    pairs(ref, m5)
    edge(ref, m5)
    ns(truth, m5)
    dense_haps(ref, m5)
    vcf_fixtures(ref, m5)


# ----------------------------------------------------------------------------------------------
# VCF fixtures (tests/golden/hc/vcf/, scripts/oracle/make-hc-vcf-cases.sh), on ref_asm.fa.


def deep_qd(ref, m5):
    """~50x (100-base reads every 2 bases): hom SNPs in separate regions (QD >= 35, so the QD
    fix-up draws from the run's random generator in two or more regions), a het SNP, then 70
    reads at one start (downsampled to 50: draws after the QD draws) over a het SNP and a hom
    SNP after it."""
    a, b = ref["chrA"], ref["chrB"]
    hom = {p: ("X", alt_of(a[p - 1])) for p in (400, 1400, 2400, 3150)}
    h1 = Hap(a, {**hom, 1420: ("X", alt_of(a[1419])), 3050: ("X", alt_of(a[3049]))})
    h2 = Hap(a, hom)
    recs = tiled("chrA", [h1, h2], 250, 2600, 2, 100, "dq")
    recs += tiled("chrA", [h1, h2], 2850, 3350, 2, 100, "dr")
    for i in range(70):
        recs.append(single(f"ds{i:03d}", "chrA", [h1, h2][i % 3 == 0].take(3000, 100), i % 2 == 1))
    g = Hap(b, {700: ("X", alt_of(b[699]))})
    recs += tiled("chrB", [g], 550, 850, 2, 100, "dt")
    write_sam("deep_qd.sam", asm_header(m5), recs, ASM_ORDER)


def spandel(ref, m5):
    """250-base reads (~40x). chrA: a het 120-base deletion at 1000 (one haplotype) and a het SNP
    at 1100 under it (the other haplotype): the deletion's region ends inside it, the SNP's
    region sees it as a spanning event (`*`), and the emitted deletion keeps `*`. chrB: the same
    with a 100-base deletion at 500 carried by only 3 reads (QUAL < 30, not emitted) and a SNP
    at 580 under it."""
    a, b = ref["chrA"], ref["chrB"]
    h1 = Hap(a, {1000: ("D", 120)})
    h2 = Hap(a, {1100: ("X", alt_of(a[1099]))})
    recs = tiled("chrA", [h1, h2], 600, 1600, 6, 250, "sp")
    g1 = Hap(b, {500: ("D", 100)})
    g2 = Hap(b, {580: ("X", alt_of(b[579]))})
    g0 = Hap(b, {})
    starts = list(range(150, 1000, 6))
    for i, s in enumerate(starts):
        hap = g1 if i in (30, 33, 36) else (g2 if i % 2 else g0)
        recs.append(single(f"sq{i:04d}", "chrB", hap.take(s, 250), i % 2 == 1))
    write_sam("spandel.sam", asm_header(m5), recs, ASM_ORDER)


def multiallelic(ref, m5):
    """chrA:800: two alternate SNP alleles, one per haplotype (GT 1/2). chrA near 2000: 8
    alternate alleles at one site (3 SNPs, 3 one-base insertions, 1- and 2-base deletions, at
    the first position from 2000 where none of them can be left-shifted), two SNP alleles on 3 of
    every 12 reads each, the others on 1 (more than --max-alternate-alleles 6). chrB:600: a SNP
    and a deletion starting at the same base (a multi-allelic site with a longer reference)."""
    a, b = ref["chrA"], ref["chrB"]
    others = [c for c in "ACGT" if c != a[799]]
    recs = tiled("chrA", [Hap(a, {800: ("X", others[0])}), Hap(a, {800: ("X", others[1])})],
                 600, 1000, 3, 100, "ma")
    p = 2000
    while a[p - 1] in (a[p], a[p + 1]):
        p += 1
    s = [c for c in "ACGT" if c != a[p - 1]]
    alts = [{p: ("X", s[0])}] * 3 + [{p: ("X", s[1])}] * 3 + [{p: ("X", s[2])}]
    alts += [{p + 1: ("I", c)} for c in s] + [{p + 1: ("D", 1)}, {p + 1: ("D", 2)}]
    recs += tiled("chrA", [Hap(a, e) for e in alts], p - 200, p + 200, 1, 100, "mb")
    recs += tiled("chrB", [Hap(b, {600: ("X", alt_of(b[599]))}), Hap(b, {601: ("D", 3)})],
                  400, 800, 3, 100, "mc")
    write_sam("multiallelic.sam", asm_header(m5), recs, ASM_ORDER)


def haploid(ref, m5):
    """For ploidy 1: one haplotype with SNPs, an insertion and a deletion, and a site where a
    third of the reads disagree (a mixed site, as contamination looks at ploidy 1)."""
    a = ref["chrA"]
    h = Hap(a, {500: ("X", alt_of(a[499])), 900: ("I", "TTG"), 1300: ("D", 3),
                1700: ("X", alt_of(a[1699]))})
    h0 = Hap(a, {500: ("X", alt_of(a[499])), 900: ("I", "TTG"), 1300: ("D", 3)})
    recs = tiled("chrA", [h, h, h0], 300, 1900, 3, 100, "hp")
    write_sam("haploid.sam", asm_header(m5), recs, ASM_ORDER)


def mq(ref, m5):
    """Reads at MAPQ 20-60 over het SNPs (RMS MQ, MQRankSum) and, at chrA:2600, pairs whose
    mates map to chrB (removed before genotyping by MATE_ON_SAME_CONTIG_OR_NO_MAPPED_MATE but
    counted in INFO DP and MQ)."""
    rng = random.Random(2060)
    a, b = ref["chrA"], ref["chrB"]
    h1 = Hap(a, {600: ("X", alt_of(a[599])), 1500: ("X", alt_of(a[1499])),
                 2600: ("X", alt_of(a[2599]))})
    h0 = Hap(a, {})
    recs = []
    for lo, hi in ((450, 750), (1350, 1650)):
        for i, s in enumerate(range(lo, hi - 99, 3)):
            mapq = 60 if i % 3 == 0 else rng.randint(20, 59)
            # MAPQ correlates with the allele at 1500 (an MQRankSum), not at 600
            if lo == 1350 and i % 2:
                mapq = rng.randint(20, 40)
            recs.append(single(f"mq{lo}{i:03d}", "chrA", [h0, h1][i % 2].take(s, 100),
                               i % 4 >= 2, mapq))
    for i, s in enumerate(range(2450, 2650, 3)):
        hap = [h0, h1][i % 2]
        if i % 4 == 3:
            p1, c1, s1, q1 = render(hap.take(s, 100))
            bs = 300 + i * 5
            p2, c2, s2, q2 = render(Hap(b, {}).take(bs, 100))
            recs.append(Rec(f"mx{i:03d}", 97, "chrA", p1, 40, c1, s1, q1, "chrB", p2, 0))
            recs.append(Rec(f"mx{i:03d}", 145, "chrB", p2, 40, c2, s2, q2, "chrA", p1, 0))
        else:
            recs.append(single(f"mz{i:03d}", "chrA", hap.take(s, 100), i % 2 == 1,
                               rng.randint(20, 60)))
    write_sam("mq.sam", asm_header(m5), recs, ASM_ORDER)


def ties(ref, m5):
    """Reads that support two haplotypes equally: h1 has SNPs at 700 and 760, h2 only the SNP at
    700, and the reads ending before 760 fit both (likelihood ties between the alternate
    haplotypes); reads covering neither SNP fit all three."""
    a = ref["chrA"]
    h1 = Hap(a, {700: ("X", alt_of(a[699])), 760: ("X", alt_of(a[759]))})
    h2 = Hap(a, {700: ("X", alt_of(a[699]))})
    h0 = Hap(a, {})
    recs = tiled("chrA", [h1, h2, h0, h0], 560, 900, 2, 100, "ti")
    write_sam("ties.sam", asm_header(m5), recs, ASM_ORDER)


def handoff(ref, m5):
    """Where the walker applies a region: GATK applies region i once region i+1 has been
    loaded (ready vs next region loaded). chrA: a hom SNP at 1000 (~50x, QD >= 35: a fix-up
    draw), a het SNP at 1450, and 70 reads at 1400 (downsampled to 50). The region after the
    SNP's region is loaded before the 1000 region is applied, so GATK's downsampler draws at
    1400 before the QD fix-up of the 1000 region. Applying a region as soon as it is ready
    would draw the fix-up first, and both the QD at 1000 and the reads kept at 1400 would
    differ."""
    a = ref["chrA"]
    h1 = Hap(a, {1000: ("X", alt_of(a[999])), 1450: ("X", alt_of(a[1449]))})
    h2 = Hap(a, {1000: ("X", alt_of(a[999]))})
    recs = tiled("chrA", [h1, h2], 850, 1650, 2, 100, "ho")
    for i in range(70):
        recs.append(single(f"hd{i:03d}", "chrA", [h2, h1][i % 3 == 0].take(1400, 100),
                           i % 2 == 1))
    write_sam("handoff.sam", asm_header(m5), recs, ASM_ORDER)


def lookahead(ref, m5):
    """GATK's one-locus read look-ahead (IntervalAlignmentContextIterator): when the walker
    applies region i, the locus iterator has taken in the reads starting at the locus after the
    one that loaded region i+1, and no further. chrA (~50x, reads every 2 bases): hom SNPs at
    1000 and 1010 (region 961-1049) and 1700 (region 1663-1737), QD >= 35, so a fix-up draw each
    (two in the first region: the third draw is a fresh nextGaussian pair, not the cached one).
    - 961-1049 is applied once 1050-1349 (padded to 1449) is loaded, at locus 1450. Two reads
      start at 1451 and 71 at 1452 (downsampled to 50); taking in the second read at 1451 pulls
      the 1452 start through the downsampler. GATK takes in the reads at 1451 first, so the
      downsampler draws before the 1000 fix-up (pulling only through locus 1450 would draw it
      after: all three QD values would differ).
    - 1663-1737 is applied once 1738-2037 (padded to 2137) is loaded, at locus 2138. Three reads
      start at 2140 and 70 at 2141; taking in the last read at 2140 pulls the 2141 start. GATK
      has taken in the reads at 2139 only (and peeked at the first one at 2140), so these draws
      come after the 1700 fix-up (pulling through locus 2140 would draw them first: the 1700 QD
      would differ)."""
    a = ref["chrA"]
    h = Hap(a, {p: ("X", alt_of(a[p - 1])) for p in (1000, 1010, 1700)})
    recs = tiled("chrA", [h], 850, 2400, 2, 100, "la")
    for i in range(2):
        recs.append(single(f"lr{i}", "chrA", h.take(1451, 100), i % 2 == 1))
    for i in range(70):
        recs.append(single(f"ld{i:03d}", "chrA", h.take(1452, 100), i % 2 == 1))
    for i in range(2):
        recs.append(single(f"lt{i}", "chrA", h.take(2140, 100), i % 2 == 1))
    for i in range(70):
        recs.append(single(f"le{i:03d}", "chrA", h.take(2141, 100), i % 2 == 1))
    write_sam("lookahead.sam", asm_header(m5), recs, ASM_ORDER)


def vcf_fixtures(ref, m5):
    deep_qd(ref, m5)
    spandel(ref, m5)
    multiallelic(ref, m5)
    haploid(ref, m5)
    mq(ref, m5)
    ties(ref, m5)
    handoff(ref, m5)
    lookahead(ref, m5)
    failure_fixtures(ref, m5)


def failure_fixtures(ref, m5):
    """Inputs both GATK and rgatk reject (the `fail:` rows of vcf_cases.tsv), 30 reads each.
    two_samples.sam: read groups rg1 (sample1) and rg2 (sample2), reads from both. partial.sam:
    the header has no @SQ line for chrB. ghost.sam: an extra @SQ line (ghost, 500) that the
    reference does not have, with a read on it."""
    a = ref["chrA"]
    h = Hap(a, {})
    recs = tiled("chrA", [h], 300, 600, 10, 100, "fl")
    hdr = asm_header(m5)
    two = hdr[:-1] + [RG, "@RG\tID:rg2\tSM:sample2\tPL:ILLUMINA"]
    rank = {c: i for i, c in enumerate(ASM_ORDER)}
    recs.sort(key=lambda r: (rank[r.f[2]], r.f[3]))
    with open(os.path.join(FIX, "two_samples.sam"), "w") as out:
        out.write("\n".join(two) + "\n")
        for i, r in enumerate(recs):
            out.write(r.line().replace("RG:Z:rg1", "RG:Z:rg2" if i % 2 else "RG:Z:rg1") + "\n")
    partial = [l for l in hdr if not l.startswith("@SQ\tSN:chrB\t")]
    write_sam("partial.sam", partial, recs, ASM_ORDER)
    ghost = hdr[:-1] + ["@SQ\tSN:ghost\tLN:500", RG]
    gread = Rec("ghost0", 0, "ghost", 100, 60, "50M", "A" * 50, "I" * 50)
    write_sam("ghost.sam", ghost, recs + [gread], ASM_ORDER + ("ghost",))


def main():
    synthetic()
    dense()
    adaptor()
    iupac()
    assembly_fixtures()


if __name__ == "__main__":
    sys.exit(main())
