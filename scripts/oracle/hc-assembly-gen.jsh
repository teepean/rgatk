// The generated assembly regions shared by scripts/oracle/hc-assembly-fixtures.jsh (Task 7) and
// scripts/oracle/hc-region-trim-fixtures.jsh (Task 8): `/open` it from the repo root after the
// imports. It generates N_CASES cases from SEED, writes their contigs ("t<case>") to a temporary
// FASTA (TMP, FASTA; with .fai and .dict), and defines HEADER (sample "S", read group "rg1") and
// build(Rd, contig) (a GATKRead with MAPQ 60). The caller deletes TMP.
//
// Rust twin: crates/rgatk-hc/tests/common/asmgen.rs (draws in the same order).
//
// GENERATOR (one XorShift64 stream from SEED over all cases, in case order; rnd(n) =
// (int)((nextLong() >>> 1) % n); ACGT = "ACGT", IUPAC = "RYKMSWBDHV"):
//   contig     fl = rnd(20); L = fl == 0 ? 6 + rnd(36) : fl < 5 ? 150 + rnd(451) : 1200 + rnd(801);
//              raw[i] = ACGT[rnd(4)] for i < L.
//   repeats    if rnd(3) == 0: n = 1 + rnd(3) tandem repeats, each unit = 1 + rnd(6), total =
//              10 + rnd(51), unit bases ACGT[rnd(4)], p = rnd(L); raw[p + j] = u[j % unit] for
//              j < total while p + j < L.
//   segdup     if rnd(6) == 0: len = 12 + rnd(80), src = rnd(L), dst = src + len + rnd(120);
//              raw[dst + j] = raw[src + j] for j < len while src + j < L and dst + j < L.
//   Ns         if rnd(8) == 0: len = 1 + rnd(15), p = rnd(L); raw[p + j] = 'N' (j < len, p + j < L).
//   IUPAC      if rnd(15) == 0: raw[rnd(L)] = IUPAC[rnd(10)]   (p drawn first).
//   lowercase  if rnd(10) == 0: p = rnd(L), len = 1 + rnd(50); upper-case letters at p + j
//              (j < len, p + j < L) get + 32.
//   truth      t[i] = upper(raw[i]) if it is one of ACGT, else ACGT[rnd(4)] (a draw only there).
//              The contig is written to the FASTA as raw (contig "t<case>").
//   span       spanLen = 30 + rnd(171); w = rnd(4); s = w == 0 ? 1 + rnd(60) : w == 1 ?
//              L - spanLen + 1 - rnd(60) : 1 + rnd(L); s = max(1, min(s, L));
//              e = min(L, s + spanLen - 1); ps = max(1, s - 100); pe = min(L, e + 100).
//   haplotypes dense = rnd(12) == 0.
//              dense: nSnp = 5 + rnd(5), spacing = 12 + rnd(20); site j at s + j * spacing while
//                it is <= L, alt base ACGT[(idx(t[pos - 1]) + 1 + rnd(3)) % 4] (one draw per kept
//                site, sites in order).
//              else: nAlt = 1 + rnd(3); per alt nEv = 1 + rnd(3) events, each:
//                p = s - 20 + rnd(e - s + 41), p = max(1, min(p, L)); ty = rnd(10):
//                ty < 5  SNP at p: alt ACGT[(idx(t[p - 1]) + 1 + rnd(3)) % 4]
//                ty < 7  deletion of min(1 + rnd(20), L - p + 1) bases at p
//                ty == 7 insertion before p of 1 + rnd(20) bases ACGT[rnd(4)]
//                ty == 8 duplication: len = 11 + rnd(30), src = max(1, p - len - rnd(100));
//                        insertion before p of t[src - 1 .. min(src - 1 + len, L))
//                else    unit = 1 + rnd(4); insertion before p of t[max(0, p - 1 - unit) .. p - 1)
//                then, if rnd(12) == 0, a long deletion leaving `keep` bases of the padded span at
//                one end: keep = 10 + rnd(25), other = 20 + rnd(60), atEnd = rnd(2) == 0; deleted
//                from = atEnd ? ps + other : ps + keep through to = atEnd ? pe - keep : pe - other,
//                added (after the other events) if to - from + 1 >= 30 (these make the
//                soft-clip alignment miss reference bases: findBestPaths' indel retry);
//                then stable-sort by p and keep an event only if p > the last kept event's end
//                (p + max(refLen, 1) - 1). Haplotype = t with the events applied in order.
//   reads      nReads = 5 + rnd(76); read r (name "r<r>"):
//                dense: per site rnd(2) == 1 takes the alt; haplotype built per read.
//                else: h = rnd(nAlt + 1) (0 = reference).
//                len = 50 + rnd(101); refStart = ps - len + 15 + rnd(pe - ps + len - 29),
//                clamped to [1, L]; hs = refStart - 1 + sum(alt.length - refLen) over events with
//                pos + refLen <= refStart, clamped to [0, hap.length - 1]; n = min(len,
//                hap.length - hs); the read is dropped (no more draws) if n <= 0 (an empty
//                haplotype); bases = hap[hs .. hs + n).
//                per base i: qual = 20 + rnd(21); x = rnd(100); x == 0: base = ACGT[rnd(4)];
//                  x == 1: base = 'N'.
//                lq = rnd(6): 0: k = 1 + rnd(20), quals[max(0, n - k) ..] = 2 + rnd(8) each;
//                  1: k = 1 + rnd(20), quals[0 .. min(k, n)) = 2 + rnd(8) each;
//                  2: p = rnd(n), k = 1 + rnd(10), quals[p .. min(n, p + k)) = 2 + rnd(8) each.
//                if rnd(40) == 0: every qual = 2 + rnd(8).
//                if rnd(10) == 0: quals[rnd(n)] = 9 + rnd(2)   (index drawn first).
//                sc = rnd(6): sc == 0 && n > 1: lclip = 1 + rnd(min(15, n - 1)), and if rnd(2) == 0
//                  the clipped bases become ACGT[rnd(4)]; sc == 1 && n > 1: rclip likewise at the end.
//                CIGAR [lclip S] (n - lclip - rclip) M [rclip S]; start = refStart + lclip.
//                pr = rnd(3), then rev = rnd(2) == 1;
//                  pr == 0: flags = rev ? 16 : 0.
//                  else flags = 1 | 2 | (rev ? 16 : 32) | (rnd(2) == 0 ? 64 : 128);
//                    forward: mateStart = start + rnd(200), tlen = mateStart + 100 - start;
//                    reverse: mateStart = max(1, start - rnd(200)), tlen = -(end - mateStart + 1).
//                kept if start <= pe && end >= ps (end = start + M - 1); MAPQ 60, RG rg1 (sample S).
//              junk       if rnd(25) == 0: nj = 2 + rnd(4) reads "j<j>", each X + X with X =
//                half = 25 + rnd(40) bases ACGT[rnd(4)], quals 30, CIGAR (2 * half)M, flags 0,
//                start = ps + rnd(pe - ps + 1) (non-unique read kmers: isLowQualityGraph).
//              Reads are stable-sorted by start.
//
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;

long SEED = 0x9E3779B97F4A7C15L ^ 0xA55EL;
int N_CASES = 3000;

class XorShift64 {
    long s;
    XorShift64(long seed) { s = seed; }
    long nextLong() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
}

class Fnv64 {
    long h = 0xcbf29ce484222325L;
    void bytes(byte[] b) { for (byte x : b) { h ^= (x & 0xffL); h *= 0x100000001b3L; } }
    long finish() { return h; }
}

int rnd(XorShift64 g, int n) { return (int) ((g.nextLong() >>> 1) % n); }

byte[] ACGT = "ACGT".getBytes();
byte[] IUPAC = "RYKMSWBDHV".getBytes();
int idx(byte b) { return b == 'A' ? 0 : b == 'C' ? 1 : b == 'G' ? 2 : 3; }

class Ev { int pos; int refLen; byte[] alt; Ev(int p, int r, byte[] a) { pos = p; refLen = r; alt = a; } }
class Rd { String name; int flags, start, end, mateStart, tlen; String cigar; byte[] bases, quals; }
class Case { int L; byte[] raw; int s, e, ps, pe; List<Rd> reads = new ArrayList<>(); }

List<Ev> normalize(List<Ev> evs) {
    List<Ev> sorted = new ArrayList<>(evs);
    sorted.sort(Comparator.comparingInt(x -> x.pos));
    List<Ev> kept = new ArrayList<>();
    int lastEnd = 0;
    for (Ev ev : sorted) {
        if (ev.pos > lastEnd) { kept.add(ev); lastEnd = ev.pos + Math.max(ev.refLen, 1) - 1; }
    }
    return kept;
}

byte[] apply(byte[] t, List<Ev> evs) {
    var out = new java.io.ByteArrayOutputStream();
    int i = 1, k = 0;
    while (i <= t.length) {
        if (k < evs.size() && evs.get(k).pos == i) {
            Ev ev = evs.get(k++);
            out.write(ev.alt, 0, ev.alt.length);
            i += ev.refLen;
            continue;
        }
        out.write(t[i - 1]);
        i++;
    }
    return out.toByteArray();
}

int hapIndex(List<Ev> evs, int refPos) {
    int h = refPos - 1;
    for (Ev ev : evs) if (ev.pos + ev.refLen <= refPos) h += ev.alt.length - ev.refLen;
    return h;
}

Ev genEvent(XorShift64 g, byte[] t, int s, int e) {
    int L = t.length;
    int p = s - 20 + rnd(g, e - s + 41);
    p = Math.max(1, Math.min(p, L));
    int ty = rnd(g, 10);
    if (ty < 5) return new Ev(p, 1, new byte[] { ACGT[(idx(t[p - 1]) + 1 + rnd(g, 3)) % 4] });
    if (ty < 7) return new Ev(p, Math.min(1 + rnd(g, 20), L - p + 1), new byte[0]);
    if (ty == 7) { int n = 1 + rnd(g, 20); byte[] a = new byte[n]; for (int j = 0; j < n; j++) a[j] = ACGT[rnd(g, 4)]; return new Ev(p, 0, a); }
    if (ty == 8) {
        int len = 11 + rnd(g, 30);
        int src = Math.max(1, p - len - rnd(g, 100));
        return new Ev(p, 0, Arrays.copyOfRange(t, src - 1, Math.min(src - 1 + len, L)));
    }
    int unit = 1 + rnd(g, 4);
    return new Ev(p, 0, Arrays.copyOfRange(t, Math.max(0, p - 1 - unit), p - 1));
}

Case genCase(XorShift64 g) {
    Case c = new Case();
    int fl = rnd(g, 20);
    int L = fl == 0 ? 6 + rnd(g, 36) : fl < 5 ? 150 + rnd(g, 451) : 1200 + rnd(g, 801);
    c.L = L;
    byte[] raw = new byte[L];
    for (int i = 0; i < L; i++) raw[i] = ACGT[rnd(g, 4)];
    if (rnd(g, 3) == 0) {
        int n = 1 + rnd(g, 3);
        for (int r = 0; r < n; r++) {
            int unit = 1 + rnd(g, 6);
            int total = 10 + rnd(g, 51);
            byte[] u = new byte[unit];
            for (int j = 0; j < unit; j++) u[j] = ACGT[rnd(g, 4)];
            int p = rnd(g, L);
            for (int j = 0; j < total && p + j < L; j++) raw[p + j] = u[j % unit];
        }
    }
    if (rnd(g, 6) == 0) {
        int len = 12 + rnd(g, 80);
        int src = rnd(g, L);
        int dst = src + len + rnd(g, 120);
        for (int j = 0; j < len && src + j < L && dst + j < L; j++) raw[dst + j] = raw[src + j];
    }
    if (rnd(g, 8) == 0) {
        int len = 1 + rnd(g, 15);
        int p = rnd(g, L);
        for (int j = 0; j < len && p + j < L; j++) raw[p + j] = 'N';
    }
    if (rnd(g, 15) == 0) { int p = rnd(g, L); raw[p] = IUPAC[rnd(g, 10)]; }
    if (rnd(g, 10) == 0) {
        int p = rnd(g, L);
        int len = 1 + rnd(g, 50);
        for (int j = 0; j < len && p + j < L; j++) if (raw[p + j] >= 'A' && raw[p + j] <= 'Z') raw[p + j] += 32;
    }
    c.raw = raw;
    byte[] t = new byte[L];
    for (int i = 0; i < L; i++) {
        byte u = (raw[i] >= 'a' && raw[i] <= 'z') ? (byte) (raw[i] - 32) : raw[i];
        t[i] = (u == 'A' || u == 'C' || u == 'G' || u == 'T') ? u : ACGT[rnd(g, 4)];
    }

    int spanLen = 30 + rnd(g, 171);
    int w = rnd(g, 4);
    int s = w == 0 ? 1 + rnd(g, 60) : w == 1 ? L - spanLen + 1 - rnd(g, 60) : 1 + rnd(g, L);
    s = Math.max(1, Math.min(s, L));
    int e = Math.min(L, s + spanLen - 1);
    c.s = s; c.e = e;
    c.ps = Math.max(1, s - 100);
    c.pe = Math.min(L, e + 100);

    boolean dense = rnd(g, 12) == 0;
    List<Ev> sites = new ArrayList<>();
    List<List<Ev>> alts = new ArrayList<>();
    List<byte[]> haps = new ArrayList<>();
    haps.add(t);
    alts.add(new ArrayList<>());
    int nAlt = 0;
    if (dense) {
        int nSnp = 5 + rnd(g, 5);
        int spacing = 12 + rnd(g, 20);
        for (int j = 0; j < nSnp; j++) {
            int pos = s + j * spacing;
            if (pos > L) break;
            sites.add(new Ev(pos, 1, new byte[] { ACGT[(idx(t[pos - 1]) + 1 + rnd(g, 3)) % 4] }));
        }
    } else {
        nAlt = 1 + rnd(g, 3);
        for (int a = 0; a < nAlt; a++) {
            int nEv = 1 + rnd(g, 3);
            List<Ev> evs = new ArrayList<>();
            for (int j = 0; j < nEv; j++) evs.add(genEvent(g, t, s, e));
            if (rnd(g, 12) == 0) {
                int keep = 10 + rnd(g, 25);
                int other = 20 + rnd(g, 60);
                boolean atEnd = rnd(g, 2) == 0;
                int from = atEnd ? c.ps + other : c.ps + keep;
                int to = atEnd ? c.pe - keep : c.pe - other;
                if (to - from + 1 >= 30) evs.add(new Ev(from, to - from + 1, new byte[0]));
            }
            List<Ev> kept = normalize(evs);
            alts.add(kept);
            haps.add(apply(t, kept));
        }
    }

    int nReads = 5 + rnd(g, 76);
    List<Rd> reads = new ArrayList<>();
    for (int r = 0; r < nReads; r++) {
        List<Ev> evs;
        byte[] hap;
        if (dense) {
            evs = new ArrayList<>();
            for (Ev site : sites) if (rnd(g, 2) == 1) evs.add(site);
            hap = apply(t, evs);
        } else {
            int h = rnd(g, nAlt + 1);
            evs = alts.get(h);
            hap = haps.get(h);
        }
        int len = 50 + rnd(g, 101);
        int refStart = c.ps - len + 15 + rnd(g, c.pe - c.ps + len - 29);
        refStart = Math.max(1, Math.min(refStart, L));
        int hs = hapIndex(evs, refStart);
        hs = Math.max(0, Math.min(hs, hap.length - 1));
        int n = Math.min(len, hap.length - hs);
        if (n <= 0) continue;
        byte[] bases = Arrays.copyOfRange(hap, hs, hs + n);
        byte[] quals = new byte[n];
        for (int i = 0; i < n; i++) {
            quals[i] = (byte) (20 + rnd(g, 21));
            int x = rnd(g, 100);
            if (x == 0) bases[i] = ACGT[rnd(g, 4)];
            else if (x == 1) bases[i] = 'N';
        }
        int lq = rnd(g, 6);
        if (lq == 0) { int k = 1 + rnd(g, 20); for (int i = Math.max(0, n - k); i < n; i++) quals[i] = (byte) (2 + rnd(g, 8)); }
        else if (lq == 1) { int k = 1 + rnd(g, 20); for (int i = 0; i < Math.min(k, n); i++) quals[i] = (byte) (2 + rnd(g, 8)); }
        else if (lq == 2) { int p = rnd(g, n); int k = 1 + rnd(g, 10); for (int i = p; i < Math.min(n, p + k); i++) quals[i] = (byte) (2 + rnd(g, 8)); }
        if (rnd(g, 40) == 0) for (int i = 0; i < n; i++) quals[i] = (byte) (2 + rnd(g, 8));
        if (rnd(g, 10) == 0) { int i = rnd(g, n); quals[i] = (byte) (9 + rnd(g, 2)); }
        int sc = rnd(g, 6);
        int lclip = 0, rclip = 0;
        if (sc == 0 && n > 1) {
            lclip = 1 + rnd(g, Math.min(15, n - 1));
            if (rnd(g, 2) == 0) for (int i = 0; i < lclip; i++) bases[i] = ACGT[rnd(g, 4)];
        } else if (sc == 1 && n > 1) {
            rclip = 1 + rnd(g, Math.min(15, n - 1));
            if (rnd(g, 2) == 0) for (int i = n - rclip; i < n; i++) bases[i] = ACGT[rnd(g, 4)];
        }
        int m = n - lclip - rclip;
        Rd rd = new Rd();
        rd.name = "r" + r;
        rd.cigar = (lclip > 0 ? lclip + "S" : "") + m + "M" + (rclip > 0 ? rclip + "S" : "");
        rd.start = refStart + lclip;
        rd.end = rd.start + m - 1;
        rd.bases = bases;
        rd.quals = quals;
        int pr = rnd(g, 3);
        boolean rev = rnd(g, 2) == 1;
        if (pr == 0) {
            rd.flags = rev ? 16 : 0;
        } else {
            rd.flags = 1 | 2 | (rev ? 16 : 32) | (rnd(g, 2) == 0 ? 64 : 128);
            if (!rev) { rd.mateStart = rd.start + rnd(g, 200); rd.tlen = rd.mateStart + 100 - rd.start; }
            else { rd.mateStart = Math.max(1, rd.start - rnd(g, 200)); rd.tlen = -(rd.end - rd.mateStart + 1); }
        }
        if (rd.start <= c.pe && rd.end >= c.ps) reads.add(rd);
    }
    if (rnd(g, 25) == 0) {
        int nj = 2 + rnd(g, 4);
        for (int j = 0; j < nj; j++) {
            int half = 25 + rnd(g, 40);
            byte[] bases = new byte[2 * half];
            for (int i = 0; i < half; i++) bases[i] = bases[half + i] = ACGT[rnd(g, 4)];
            byte[] quals = new byte[2 * half];
            Arrays.fill(quals, (byte) 30);
            Rd rd = new Rd();
            rd.name = "j" + j;
            rd.cigar = (2 * half) + "M";
            rd.start = c.ps + rnd(g, c.pe - c.ps + 1);
            rd.end = rd.start + 2 * half - 1;
            rd.bases = bases;
            rd.quals = quals;
            reads.add(rd);
        }
    }
    reads.sort(Comparator.comparingInt(x -> x.start));
    c.reads = reads;
    return c;
}

// ---- generate every case, then the reference FASTA (+ .fai, .dict) --------------------------
XorShift64 rng = new XorShift64(SEED);
List<Case> CASES = new ArrayList<>();
for (int i = 0; i < N_CASES; i++) CASES.add(genCase(rng));

java.nio.file.Path TMP = Files.createTempDirectory("hc-assembly-fixtures");
java.nio.file.Path FASTA = TMP.resolve("asm.fa");
{
    var fa = new StringBuilder();
    var fai = new StringBuilder();
    var dict = new StringBuilder("@HD\tVN:1.6\n");
    long offset = 0;
    for (int i = 0; i < N_CASES; i++) {
        Case c = CASES.get(i);
        String name = "t" + i;
        String head = ">" + name + "\n";
        fa.append(head);
        offset += head.length();
        fai.append(name).append('\t').append(c.L).append('\t').append(offset).append("\t60\t61\n");
        for (int j = 0; j < c.L; j += 60) {
            String line = new String(c.raw, j, Math.min(60, c.L - j));
            fa.append(line).append('\n');
            offset += line.length() + 1;
        }
        dict.append("@SQ\tSN:").append(name).append("\tLN:").append(c.L).append('\n');
    }
    Files.writeString(FASTA, fa.toString());
    Files.writeString(TMP.resolve("asm.fa.fai"), fai.toString());
    Files.writeString(TMP.resolve("asm.dict"), dict.toString());
}

SAMFileHeader HEADER = new SAMFileHeader();
{
    var seqs = new ArrayList<SAMSequenceRecord>();
    for (int i = 0; i < N_CASES; i++) seqs.add(new SAMSequenceRecord("t" + i, CASES.get(i).L));
    HEADER.setSequenceDictionary(new SAMSequenceDictionary(seqs));
    SAMReadGroupRecord rg = new SAMReadGroupRecord("rg1");
    rg.setSample("S");
    HEADER.addReadGroup(rg);
}

GATKRead build(Rd s, int contig) {
    GATKRead r = ArtificialReadUtils.createArtificialRead(HEADER, s.name, contig, s.start, s.bases.clone(), s.quals.clone(), s.cigar);
    r.setMappingQuality(60);
    if ((s.flags & 1) != 0) {
        r.setIsPaired(true);
        r.setIsProperlyPaired((s.flags & 2) != 0);
        r.setMatePosition("t" + contig, s.mateStart);
        r.setMateIsReverseStrand((s.flags & 0x20) != 0);
        if ((s.flags & 0x40) != 0) r.setIsFirstOfPair(); else r.setIsSecondOfPair();
    }
    r.setIsReverseStrand((s.flags & 0x10) != 0);
    r.setFragmentLength(s.tlen);
    r.setReadGroup("rg1");
    return r;
}

