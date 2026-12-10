#!/usr/bin/env python3
"""Deterministically emit the HaplotypeCaller GVCF fixtures over tests/fixtures/hc/ref_asm.fa
(committed; this script is only a convenience for editing them): gvcf_allref.sam (no calls),
gvcf_flanks.sam, gvcf_adaptor_realign.sam, gvcf_nocall_region.sam,
gvcf_deletion_cross_region.sam, gvcf_phasing.sam and gvcf_spandel_queue.sam (active regions with
calls), and
gvcf_flank_trim.sam (the flank oracle's reads); described at their functions below.

gvcf_allref.sam:

Every read is a 100-base exact match of tests/fixtures/hc/ref_asm.fa, so no locus is active and
every region is reference only. The depth steps down along chrA (a start every 2 bases up to
700, every 3 up to 1100, every 5 up to 1800, every 15 up to 2300, then nothing to the contig
end), which moves the GQ through many bands and leaves one long GQ-99 stretch over several
assembly regions. On nref the reads stop at 699 and start again at 720 and at 901, leaving the N stretch 700-719 and the
N at 900 uncovered. edge1 has 60 reads starting at 101 and 55 at 301, so the positional
downsampler (50 reads per start) draws from the run's random generator there. chrB, str1 and
edge2 have no reads. Base qualities are seeded random (mostly 20-40, a few below 10), mapping
qualities mostly 60 (some 21-59).

Usage: scripts/gen-hc-gvcf-fixtures.py [repo-root]
"""
import os
import random
import sys

ROOT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(__file__), "..")
FIX = os.path.join(ROOT, "tests", "fixtures", "hc")
READ_LEN = 100

HEADER = """@HD\tVN:1.6\tSO:coordinate
@SQ\tSN:chrA\tLN:4000\tM5:57f6732a66626ce14598451c1d90b6b1
@SQ\tSN:chrB\tLN:1500\tM5:9588946abbbd0016eaead00a643c81bf
@SQ\tSN:str1\tLN:4000\tM5:17afa2c164378a02a7eb8fc5af496f06
@SQ\tSN:edge1\tLN:700\tM5:9e24d36614874656442efdeac57da16b
@SQ\tSN:edge2\tLN:260\tM5:7b4fe10b46205f93e1999b71c5529331
@SQ\tSN:nref\tLN:1500\tM5:43f16e9d28912dd95345c2b397a9f08e
@RG\tID:rg1\tSM:sample1\tPL:ILLUMINA
"""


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


def starts(first, last, step):
    return list(range(first, last + 1, step))


OTHER = {"A": "C", "C": "G", "G": "T", "T": "A"}


def qstr(quals):
    return "".join(chr(33 + q) for q in quals)


def sam_line(name, flag, contig, pos, cigar, bases, quals, rnext="*", pnext=0, tlen=0, mapq=60):
    return "\t".join([name, str(flag), contig, str(pos), str(mapq), cigar, rnext, str(pnext),
                      str(tlen), bases, qstr(quals), "RG:Z:rg1"])


def write_sam(name, lines):
    """Writes tests/fixtures/hc/<name>.sam; `lines` are (pos, sam line), sorted by pos (stable)."""
    with open(os.path.join(FIX, name + ".sam"), "w") as f:
        f.write(HEADER)
        for _, line in sorted(lines, key=lambda t: t[0]):
            f.write(line + "\n")


def flanks(ref):
    """gvcf_flanks: one active region on chrA with calls in its middle, so that its left flank,
    variant span and right flank each read their own read set. 150-base reads start every 5
    bases over 450-1250 (30x). A het SNP at 800 (every other read) and a multi-allelic SNP at 830
    (two alternate bases, no reference read: not phasable, so at ploidy 2 the region holds one
    phasable call) make the variant span 800-830, whose reference sites come from the realigned
    reads. Extra reads: a poorly modelled read (four Q40 mismatches inside the trimmed padding,
    dropped from the variant span's pileup), a short-fragment pair around the variant span
    (adaptor clipping, then the realigned mate in the pileup), two reads whose mates map to chrB
    (used by assembly, removed by the read filters), and a soft-clipped read (reverted by
    finalizeRegion). Reads reaching past a flank's padding (flank +- 100) are hard-clipped there."""
    seq = ref["chrA"]
    rng = random.Random(61)
    lines = []

    def add(name, pos, length, flag=0, alts=None, quals=None, cigar=None, clip=0, **mate):
        # `clip` leading soft-clipped T bases, then the reference from `pos`
        bases = ["T"] * clip + list(seq[pos - 1:pos - 1 + length - clip])
        for p, b in (alts or {}).items():
            if pos <= p < pos + length - clip:
                bases[clip + p - pos] = b
        q = quals or [rng.randint(25, 40) for _ in bases]
        lines.append((pos, sam_line(name, flag, "chrA", pos, cigar or "%dM" % length,
                                    "".join(bases), q, **mate)))

    k = 0
    for pos in range(450, 1251, 5):
        alts = {}
        if pos <= 800 < pos + 150 and k % 2 == 0:
            alts[800] = OTHER[seq[799]]
        if pos <= 830 < pos + 150:
            alts[830] = "C" if (k // 2) % 2 == 0 else "G"
        if seq[829] in "CG":
            raise SystemExit("pick another multi-allelic site")
        add("fl%04d" % k, pos, 150, flag=16 if k % 2 else 0, alts=alts)
        k += 1
    pm = {p: OTHER[seq[p - 1]] for p in (805, 812, 818, 825)}
    pm_quals = [30] * 150
    for p in pm:
        pm_quals[p - 700] = 40
    add("poorly_modelled", 700, 150, alts=pm, quals=pm_quals)
    add("adaptor_fwd", 760, 150, flag=99, rnext="=", pnext=780, tlen=70)
    add("adaptor_rev", 780, 50, flag=147, rnext="=", pnext=760, tlen=-70)
    add("mate_elsewhere1", 720, 150, flag=65, rnext="chrB", pnext=100)
    add("mate_elsewhere2", 860, 150, flag=129, rnext="chrB", pnext=200)
    add("soft_clipped", 742, 150, cigar="8S142M", clip=8)
    write_sam("gvcf_flanks", lines)


def nocall_region(ref):
    """gvcf_nocall_region: an active region on chrA whose only event (a het SNP at 1500) has no
    read left to genotype it: every read over 1496-1504 has its mate on chrB (assembled, then
    removed by the read filters), while 100-base reads that stop short of the site (every 4
    bases over 1300-1700) keep the trimmed region from being empty. The event's genotype
    likelihoods are all equal, so its call is no-call (`./.`) and the whole region falls back to
    the reference model."""
    seq = ref["chrA"]
    rng = random.Random(62)
    lines = []
    k = 0
    for pos in range(1300, 1701, 4):
        if pos <= 1504 and pos + 99 >= 1496:
            continue
        q = [rng.randint(25, 40) for _ in range(100)]
        lines.append((pos, sam_line("nc%04d" % k, 16 if k % 2 else 0, "chrA", pos, "100M",
                                    seq[pos - 1:pos + 99], q)))
        k += 1
    for j, pos in enumerate(range(1420, 1476, 5)):
        bases = list(seq[pos - 1:pos + 99])
        if j % 2 == 0:
            bases[1500 - pos] = OTHER[seq[1499]]
        q = [rng.randint(25, 40) for _ in range(100)]
        lines.append((pos, sam_line("xc%02d" % j, 65 if j % 2 else 129, "chrA", pos, "100M",
                                    "".join(bases), q, rnext="chrB", pnext=300 + j)))
    write_sam("gvcf_nocall_region", lines)


def deletion_cross_region(ref):
    """gvcf_deletion_cross_region: a het 12-base deletion on chrA after 1999 (deleting
    2000-2011) in 100-base reads every 4 bases over 1700-2400 (every other read carries it). Run
    whole, and with -L chrA:1700-2005 -L chrA:2009-2400, which ends one region inside the
    deletion: the next region starts inside it, and the reference sites the deletion covers there
    are dropped by the block writer."""
    seq = ref["chrA"]
    rng = random.Random(63)
    lines = []
    k = 0
    for pos in range(1700, 2401, 4):
        carries = k % 2 == 0 and pos < 1999 - 10 and pos + 99 > 2011 + 10
        if carries:
            left = 1999 - pos + 1
            bases = seq[pos - 1:1999] + seq[2011:2011 + 100 - left]
            cigar = "%dM12D%dM" % (left, 100 - left)
        else:
            bases = seq[pos - 1:pos + 99]
            cigar = "100M"
        q = [rng.randint(25, 40) for _ in range(100)]
        lines.append((pos, sam_line("dc%04d" % k, 16 if k % 2 else 0, "chrA", pos, cigar, bases,
                                    q)))
        k += 1
    write_sam("gvcf_deletion_cross_region", lines)


def adaptor_realign(ref):
    """gvcf_adaptor_realign: an active region on chrA whose variant span (a SNP at 2650, a
    5-base deletion of 2700-2704, a SNP at 2740, all on one haplotype carried by two reads in
    three of a 100-base background every 4 bases over 2450-2950) holds realigned short-fragment
    reads whose adaptor bases LocusIteratorByState drops. Each such read carries the deletion but
    is aligned without it (all M, shifted mismatches after the deletion):
    - forward reads at 2660/2662/2664 with TLEN 60: finalizeRegion clips them at start + 60; once
      realigned with the deletion they cover 5 more reference bases, which lie at or past
      start + |TLEN| and are dropped;
    - reverse reads at 2680/2682/2684 whose mate starts at the same position, aligned at their
      right end: realigned with the deletion they start 5 bases earlier, at or before
      mateStart - 1, and those bases are dropped."""
    seq = ref["chrA"]
    rng = random.Random(64)
    del_start, del_len, snp1, snp2 = 2700, 5, 2650, 2740
    assert seq[del_start - 2] != seq[del_start + del_len - 2], "deletion not left-aligned"
    assert seq[del_start - 1] != seq[del_start + del_len - 1], "deletion not right-aligned"
    alt = dict((p, OTHER[seq[p - 1]]) for p in (snp1, snp2))

    def hap(first, last):
        """The alternate haplotype's bases over reference positions first..last (inclusive),
        skipping the deleted ones."""
        return "".join(alt.get(p, seq[p - 1]) for p in range(first, last + 1)
                       if not del_start <= p < del_start + del_len)

    lines = []
    k = 0
    for pos in range(2450, 2951, 4):
        q = [rng.randint(25, 40) for _ in range(100)]
        if k % 3 != 0 and not del_start <= pos < del_start + del_len:
            if pos < del_start and pos + 99 >= del_start:
                left = del_start - pos
                bases = hap(pos, pos + 99 + del_len)
                cigar = "%dM%dD%dM" % (left, del_len, 100 - left)
            else:
                bases = hap(pos, pos + 99)
                cigar = "100M"
        else:
            bases = seq[pos - 1:pos + 99]
            cigar = "100M"
        assert len(bases) == 100, pos
        lines.append((pos, sam_line("ar%04d" % k, 16 if k % 2 else 0, "chrA", pos, cigar, bases,
                                    q)))
        k += 1
    for j, s in enumerate((2660, 2662, 2664)):
        bases = hap(s, s + 99 + del_len)
        q = [rng.randint(25, 40) for _ in range(100)]
        lines.append((s, sam_line("adaptor_fwd%d" % j, 99, "chrA", s, "100M", bases, q,
                                  rnext="=", pnext=s + 10, tlen=60)))
    for j, s in enumerate((2680, 2682, 2684)):
        bases = hap(s - del_len, s + 59)
        assert len(bases) == 60
        q = [rng.randint(25, 40) for _ in range(60)]
        lines.append((s, sam_line("adaptor_rev%d" % j, 147, "chrA", s, "60M", bases, q,
                                  rnext="=", pnext=s, tlen=-60)))
    write_sam("gvcf_adaptor_realign", lines)


def phasing(ref):
    """gvcf_phasing: three active regions on chrA, each a cluster of SNPs (reference base to
    OTHER) where no stretch of 10 reference bases lies between two SNPs of one haplotype, so that
    a haplotype's path never rejoins the reference inside the cluster and the assembled
    haplotypes are exactly the reads' haplotypes. 150-base reads start every 2 bases over
    [last SNP - 140, first SNP], so each covers its cluster, taking the haplotypes in turn. At
    ploidy 2 GATK's physical phasing (AssemblyBasedCallerUtils.phaseCalls) sees:
    - 500 (A: 500, 505; B: 500, 509): a hom-var on every alternate haplotype first, then a het in
      phase with it (500's haplotypes narrowed to A), then a het on B: one group, 1|1, 0|1, 1|0;
    - 1500 (A: 1500, 1509; B: 1504, 1509; C: 1509): 1500 and 1504 are each in phase with 1509
      (on every alternate haplotype) but unrelated to each other: no call is phased;
    - 2500 (A: 2500, 2506; B: 2503, 2509; C: 2512): two groups in one region, PID 2500_.. for
      2500/2506 and 2503_.. for 2503/2509, and 2512 in neither."""
    seq = ref["chrA"]
    rng = random.Random(65)
    clusters = [
        [[500, 505], [500, 509]],
        [[1500, 1509], [1504, 1509], [1509]],
        [[2500, 2506], [2503, 2509], [2512]],
    ]
    lines = []
    k = 0
    for haps in clusters:
        first = min(min(h) for h in haps)
        last = max(max(h) for h in haps)
        for j, pos in enumerate(range(last - 140, first + 1, 2)):
            alts = haps[j % len(haps)]
            bases = list(seq[pos - 1:pos + 149])
            for p in alts:
                assert 0 <= p - pos < 150, (p, pos)
                bases[p - pos] = OTHER[seq[p - 1]]
            q = [rng.randint(25, 40) for _ in range(150)]
            lines.append((pos, sam_line("ph%04d" % k, 16 if k % 2 else 0, "chrA", pos, "150M",
                                        "".join(bases), q)))
            k += 1
    write_sam("gvcf_phasing", lines)


def hap_read(seq, pos, length, deletion=None, snps=None):
    """A read of `length` bases of a haplotype of `seq` from reference position `pos`: the
    reference with `snps` ({position: base}) and, when given, `deletion` = (first deleted
    position, length) removed. (cigar, bases), or None when the deletion's breakpoint lies within
    10 bases of the read's ends (or the read starts inside it)."""
    snps = snps or {}
    if deletion:
        ds, dl = deletion
        if ds <= pos < ds + dl:
            return None
    bases, cigar, p, m = [], [], pos, 0
    while len(bases) < length:
        if deletion and p == deletion[0] and p > pos:
            if m < 10:
                return None
            cigar.append("%dM%dD" % (m, deletion[1]))
            m = 0
            p += deletion[1]
            continue
        bases.append(snps.get(p, seq[p - 1]))
        m += 1
        p += 1
    if cigar and m < 10:
        return None
    return "".join(cigar) + "%dM" % m, "".join(bases)


def spandel_queue(ref):
    """gvcf_spandel_queue: three het loci on chrA of 250-base reads every 6 bases, one haplotype
    with a long deletion and the other with SNPs under (and after) it, for `*` alleles decided by
    the run-wide upstream-deletion queue. Run whole, and with
    -L chrA:900-1050 -L chrA:1052-1400 -L chrA:2050-2400 -L chrA:2900-3005 -L chrA:3010-3500:
    - 1000 (deleting 1001-1120; SNPs at 1100 and 1101): split, the deletion is called in the
      first interval's region and reaches into the next interval's region, whose reference
      sites it covers and whose `*` alleles at 1100 and 1101 it keeps (non-spurious); the two
      calls (ALT0 `*`) are phased with PID 1100_G_*;
    - 2000 (deleting 2001-2120; SNPs at 2100 and 2101): split, the deletion starts before its
      interval and is never genotyped, so the `*` at 2100 is spurious; the 2100 call's
      `<NON_REF>` pseudo-deletion [2100, 2101] alone keeps the `*` at 2101;
    - 3000 (deleting 3001-3150; a SNP at 3130): the reads over the deletion that start up to
      3105 have their mates on chrB (assembled, then removed by the read filters), and short
      reference reads end before it. Whole, the deletion is called from the few reads left and
      keeps the `*` at 3130; split, the first interval's region (padded to 3105) sees no
      variation (its reads are clipped before the deletion ends), so the `*` is spurious."""
    seq = ref["chrA"]
    rng = random.Random(66)
    lines = []
    k = 0

    def add(pos, length, deletion=None, snps=None, mate_elsewhere=False):
        nonlocal k
        r = hap_read(seq, pos, length, deletion, snps)
        if r is None:
            return
        cigar, bases = r
        q = [rng.randint(25, 40) for _ in bases]
        mate = {}
        flag = 16 if k % 2 else 0
        if mate_elsewhere:
            flag = 65 if k % 2 else 129
            mate = {"rnext": "chrB", "pnext": 100 + k}
        lines.append((pos, sam_line("sq%04d" % k, flag, "chrA", pos, cigar, bases, q, **mate)))
        k += 1

    loci = [
        ((1001, 120), {1100: OTHER[seq[1099]], 1101: OTHER[seq[1100]]}, 600, 1500),
        ((2001, 120), {2100: OTHER[seq[2099]], 2101: OTHER[seq[2100]]}, 1600, 2500),
    ]
    for deletion, snps, first, last in loci:
        for j, pos in enumerate(range(first, last + 1, 6)):
            if j % 2 == 0:
                add(pos, 250, deletion=deletion)
            else:
                add(pos, 250, snps=snps)
    deletion, snps = (3001, 150), {3130: OTHER[seq[3129]]}
    for j, pos in enumerate(range(2600, 3500, 6)):
        # reads the first interval's region (padded to 3105) holds over the deletion: mate elsewhere
        elsewhere = pos <= 3105 and pos + 250 + 150 > 2998
        if j % 2 == 0:
            add(pos, 250, deletion=deletion, mate_elsewhere=elsewhere)
        else:
            add(pos, 250, snps=snps, mate_elsewhere=elsewhere)
    for pos in range(2800, 2947, 3):
        add(pos, 50)
    write_sam("gvcf_spandel_queue", lines)


# The flank-trim reads of flank_trim(): (name, flag, start, cigar), in coordinate order.
FLANK_TRIM_READS = [
    ("early_only", 0, 900, "40M"),
    ("z_fwd_905", 0, 905, "100M"),
    ("m_rev_930", 16, 930, "100M"),
    ("a_fwd_950", 0, 950, "100M"),
    ("b_rev_955", 16, 955, "60M"),
    ("del_955", 0, 955, "4M3D30M"),
    ("ins_958", 0, 958, "5M4I30M"),
    ("sc_left_970", 16, 970, "15S50M"),
    ("mid", 0, 1000, "100M"),
    ("sc_right_1060", 0, 1060, "80M20S"),
    ("cross_1100", 16, 1100, "100M"),
    ("del_1130", 0, 1130, "6M4D20M"),
    ("ins_1133", 16, 1133, "5M2I20M"),
    ("late_only", 0, 1145, "50M"),
]


def flank_trim(ref):
    """gvcf_flank_trim: hand-built reads of the assembly region chrA:1000-1100 (padded 900-1200)
    for the flank oracle (scripts/oracle/hc-gvcf-flank-fixtures.jsh): with events at 1040 and
    1060, the left flank 1000-1039 (padded 900-1139) and the right flank 1061-1100 (padded
    961-1200) clip reads that cross their padded ends (some to the same start, so the re-sort
    falls back on the comparator's tie-breakers), drop reads left empty, and cut through
    deletions, insertions and soft clips at the clip points."""
    seq = ref["chrA"]
    lines = []
    for name, flag, pos, cigar in FLANK_TRIM_READS:
        bases, rpos = [], pos - 1
        n = ""
        for ch in cigar:
            if ch.isdigit():
                n += ch
                continue
            k, n = int(n), ""
            if ch == "M":
                bases.extend(seq[rpos:rpos + k])
                rpos += k
            elif ch == "D":
                rpos += k
            elif ch == "I":
                bases.extend("G" * k)
            elif ch == "S":
                bases.extend("T" * k)
        q = [30] * len(bases)
        lines.append((pos, sam_line(name, flag, "chrA", pos, cigar, "".join(bases), q)))
    write_sam("gvcf_flank_trim", lines)


def main():
    ref = load_ref(os.path.join(FIX, "ref_asm.fa"))
    flank_trim(ref)
    flanks(ref)
    adaptor_realign(ref)
    nocall_region(ref)
    deletion_cross_region(ref)
    phasing(ref)
    spandel_queue(ref)
    rng = random.Random(2026)
    plan = [
        (
            "chrA",
            starts(1, 700, 2) + starts(701, 1100, 3) + starts(1101, 1800, 5) + starts(1801, 2300, 15),
        ),
        # more than 50 reads at two starts: the positional downsampler draws
        ("edge1", [101] * 60 + [301] * 55),
        ("nref", starts(300, 600, 4) + starts(720, 800, 4) + starts(901, 1300, 6)),
    ]
    lines = []
    n = 0
    for contig, positions in plan:
        seq = ref[contig]
        for pos in positions:
            bases = seq[pos - 1 : pos - 1 + READ_LEN]
            assert len(bases) == READ_LEN and "N" not in bases, (contig, pos)
            quals = "".join(
                chr(33 + (rng.randint(2, 9) if rng.random() < 0.03 else rng.randint(20, 40)))
                for _ in bases
            )
            mapq = 60 if rng.random() < 0.85 else rng.randint(21, 59)
            flag = 16 if n % 2 else 0
            lines.append(
                f"ga{n:04d}\t{flag}\t{contig}\t{pos}\t{mapq}\t{READ_LEN}M\t*\t0\t0\t{bases}\t{quals}\tRG:Z:rg1"
            )
            n += 1
    with open(os.path.join(FIX, "gvcf_allref.sam"), "w") as f:
        f.write(HEADER)
        for line in lines:
            f.write(line + "\n")


if __name__ == "__main__":
    main()
