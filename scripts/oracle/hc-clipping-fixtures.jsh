// Generates the ReadClipper / AssemblyBasedCallerUtils.finalizeRegion fixtures for crates/rgatk-hc
// (tests/data/clipping_values.tsv, clipping_digests.tsv, finalize_values.tsv) by calling the real
// GATK 4.6.2.0 classes from the GATK local jar. Run from the repo root:
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-clipping-fixtures.jsh
//
// Outputs (Rust side: crates/rgatk-hc/tests/{clipping,finalize}.rs):
//   clipping_values.tsv  300 explicit single-read cases, tab separated:
//       case <flags> <start> <cigar> <bases> <quals hex> <mapq> <mateStart> <tlen> <BI hex|-> <BD hex|->
//            <lowQual> <regionStart> <regionEnd> <out x 5>
//     out (ops: hardClipLowQualEnds, hardClipSoftClippedBases, revertSoftClippedBases,
//          hardClipToRegion, hardClipAdaptorSequence) is EXC, EMPTY or start|cigar|bases|quals hex|BI|BD.
//     Quality bytes are hex of the Java signed byte & 0xff; BI/BD are hex of the phred values.
//   clipping_digests.tsv  <section> <count> <FNV-1a 64 hex> over generated reads (Rust twin in tests/clipping.rs)
//   finalize_values.tsv   200 generated regions, `finalize <idx> <out...>`, out = name|start|cigar|bases|quals hex|BI|BD
//                         in finalizeRegion's output order, or EXC; plus digests for 5000 more.
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.AssemblyBasedCallerUtils;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.clipping.ReadClipper;
import org.broadinstitute.hellbender.utils.genotyper.IndexedSampleList;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L;
long EXC_BITS = 0x4558430000000000L;

class XorShift64 {
    long s;
    XorShift64(long seed) { s = seed; }
    long nextLong() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
}

class Fnv64 {
    long h = 0xcbf29ce484222325L;
    void bytes(byte[] b) { for (byte x : b) { h ^= (x & 0xffL); h *= 0x100000001b3L; } }
    void i64(long v) { for (int i = 0; i < 8; i++) { h ^= (v >>> (8 * i)) & 0xff; h *= 0x100000001b3L; } }
    long finish() { return h; }
}

int rnd(XorShift64 g, int n) { return (int) ((g.nextLong() >>> 1) % n); }

SAMFileHeader HEADER = ArtificialReadUtils.createArtificialSamHeader();
{
    SAMReadGroupRecord rg = new SAMReadGroupRecord("rg1");
    rg.setSample("S");
    HEADER.addReadGroup(rg);
}
String ACGT = "ACGT";

class Spec {
    String name = "r";
    int flags, start, mapq, mateStart, tlen;
    ArrayList<Character> ops = new ArrayList<>();
    ArrayList<Integer> lens = new ArrayList<>();
    byte[] bases, quals, bi, bd;
    void add(char op, int len) { ops.add(op); lens.add(len); }
    String cigar() { StringBuilder b = new StringBuilder(); for (int i = 0; i < ops.size(); i++) b.append(lens.get(i)).append(ops.get(i)); return b.toString(); }
    int readLen() { int n = 0; for (int i = 0; i < ops.size(); i++) { char c = ops.get(i); if (c == 'M' || c == 'I' || c == 'S') n += lens.get(i); } return n; }
    int refLen() { int n = 0; for (int i = 0; i < ops.size(); i++) { char c = ops.get(i); if (c == 'M' || c == 'D') n += lens.get(i); } return n; }
}

void genCigar(XorShift64 g, Spec s, int maxM) {
    if (rnd(g, 5) == 0) s.add('H', 1 + rnd(g, 5));
    if (rnd(g, 3) == 0) s.add('S', 1 + rnd(g, 8));
    int nb = 1 + rnd(g, 5);
    for (int k = 0; k < nb; k++) {
        int t = rnd(g, 10);
        char op = t < 6 ? 'M' : t < 8 ? 'I' : 'D';
        int len = op == 'M' ? 1 + rnd(g, maxM) : 1 + rnd(g, 4);
        s.add(op, len);
    }
    if (rnd(g, 3) == 0) s.add('S', 1 + rnd(g, 8));
    if (rnd(g, 5) == 0) s.add('H', 1 + rnd(g, 5));
}

byte[] genQuals(XorShift64 g, int n, boolean allowHigh) {
    int mode = rnd(g, allowHigh ? 6 : 5);
    byte[] q = new byte[n];
    switch (mode) {
        case 0: for (int i = 0; i < n; i++) q[i] = (byte) rnd(g, 42); break;
        case 1: Arrays.fill(q, (byte) 30); break;
        case 2: case 5: {
            int l = rnd(g, 7), r = rnd(g, 7);
            for (int i = 0; i < n; i++) {
                boolean low = i < l || i >= n - r;
                q[i] = (byte) (low ? rnd(g, 10) : 10 + rnd(g, 32));
            }
            if (mode == 5) for (int i = 0; i < n; i++) if (rnd(g, 30) == 0) q[i] = (byte) (128 + rnd(g, 128));
            break;
        }
        case 3: for (int i = 0; i < n; i++) q[i] = (byte) rnd(g, 10); break;
        default: for (int i = 0; i < n; i++) q[i] = (byte) rnd(g, 61);
    }
    return q;
}

void genIndelQuals(XorShift64 g, Spec s, int n) {
    int a = rnd(g, 4), b = rnd(g, 8);
    if (a == 0) { s.bi = new byte[n]; for (int i = 0; i < n; i++) s.bi[i] = (byte) rnd(g, 60); }
    if (b == 0) { s.bd = new byte[n]; for (int i = 0; i < n; i++) s.bd[i] = (byte) rnd(g, 60); }
}

void genPairing(XorShift64 g, Spec s) {
    int rev = rnd(g, 2);
    if (rnd(g, 2) == 0) { s.flags = rev == 1 ? 0x10 : 0; s.mateStart = 0; s.tlen = 0; return; }
    int fl = 1;
    if (rev == 1) fl |= 0x10;
    if (rnd(g, 12) == 0) {
        fl |= 8;
    } else {
        if (rnd(g, 2) == 0) fl |= 0x20;
        s.mateStart = Math.max(1, s.start + rnd(g, 120) - 60);
    }
    fl |= rnd(g, 2) == 0 ? 0x40 : 0x80;
    s.flags = fl;
    s.tlen = rnd(g, 8) == 0 ? 0 : (rnd(g, 2) == 0 ? rnd(g, 121) - 60 : rnd(g, 801) - 400);
}

Spec genSingle(XorShift64 g) {
    Spec s = new Spec();
    genCigar(g, s, 30);
    s.start = rnd(g, 8) == 0 ? 1 + rnd(g, 12) : 1 + rnd(g, 200);
    int n = s.readLen();
    s.bases = new byte[n];
    for (int i = 0; i < n; i++) { int t = rnd(g, 24); s.bases[i] = (byte) (t == 0 ? 'N' : ACGT.charAt(t % 4)); }
    s.quals = genQuals(g, n, true);
    s.mapq = rnd(g, 20) == 0 ? 255 : rnd(g, 61);
    genPairing(g, s);
    genIndelQuals(g, s, n);
    return s;
}

int refBase(int pos) { return (int) ((((long) pos * 0x9E3779B1L) >>> 11) & 3); }

void fillRegionRead(XorShift64 g, Spec s, boolean hi) {
    genCigar(g, s, 20);
    int n = s.readLen();
    s.bases = new byte[n];
    int leadS = 0;
    for (int k = 0; k < s.ops.size(); k++) {
        char c = s.ops.get(k);
        if (c == 'H') continue;
        if (c == 'S') leadS += s.lens.get(k); else break;
    }
    int pos = s.start - leadS, idx = 0;
    for (int k = 0; k < s.ops.size(); k++) {
        char c = s.ops.get(k);
        int len = s.lens.get(k);
        if (c == 'M' || c == 'S') {
            for (int i = 0; i < len; i++) {
                int b = refBase(pos);
                if (rnd(g, 25) == 0) b = rnd(g, 4);
                s.bases[idx++] = (byte) ACGT.charAt(b);
                pos++;
            }
        } else if (c == 'I') {
            for (int i = 0; i < len; i++) s.bases[idx++] = (byte) ACGT.charAt(rnd(g, 4));
        } else if (c == 'D') {
            pos += len;
        }
    }
    s.quals = genQuals(g, n, hi);
    s.mapq = rnd(g, 4) == 0 ? rnd(g, 61) : 60;
    genIndelQuals(g, s, n);
}

// returns {spanStart, spanEnd, specs (stably sorted by start, overlapping the padded span)}
Object[] genRegion(XorShift64 g) {
    int spanStart = 1 + rnd(g, 600);
    int spanLen = 50 + rnd(g, 250);
    int spanEnd = spanStart + spanLen - 1;
    int ps = Math.max(1, spanStart - 100), pe = spanEnd + 100;
    int nUnits = 1 + rnd(g, 25);
    ArrayList<Spec> specs = new ArrayList<>();
    for (int u = 0; u < nUnits; u++) {
        if (specs.size() >= 39) break;
        if (rnd(g, 2) == 0) {
            Spec s = new Spec();
            s.name = "u" + u;
            s.start = Math.max(1, ps - 60 + rnd(g, pe - ps + 81));
            fillRegionRead(g, s, rnd(g, 60) == 0);
            int rev = rnd(g, 2);
            s.flags = rev == 1 ? 0x10 : 0;
            specs.add(s);
        } else {
            Spec a = new Spec(), b = new Spec();
            a.name = "p" + u; b.name = a.name;
            a.start = Math.max(1, ps - 60 + rnd(g, pe - ps + 81));
            b.start = Math.max(1, a.start + rnd(g, 100) - 30);
            fillRegionRead(g, a, rnd(g, 60) == 0);
            fillRegionRead(g, b, rnd(g, 60) == 0);
            int aRev = rnd(g, 2);
            int bRev = rnd(g, 10) == 0 ? aRev : 1 - aRev;
            a.flags = 1 | (aRev == 1 ? 0x10 : 0) | 0x40;
            b.flags = 1 | (bRev == 1 ? 0x10 : 0) | 0x80;
            if (bRev == 1) a.flags |= 0x20;
            if (aRev == 1) b.flags |= 0x20;
            a.mateStart = b.start; b.mateStart = a.start;
            int endA = a.start + a.refLen() - 1, endB = b.start + b.refLen() - 1;
            int lo = Math.min(a.start, b.start), hiEnd = Math.max(endA, endB);
            int ins = Math.max(1, hiEnd - lo + 1);
            int t = a.start <= b.start ? ins : -ins;
            int r = rnd(g, 12);
            if (r == 0) t = 0; else if (r == 1) t = rnd(g, 601) - 300;
            a.tlen = t; b.tlen = -t;
            if (rnd(g, 15) == 0) { a.flags &= ~0x20; a.flags |= 8; a.mateStart = 0; }
            if (rnd(g, 2) == 0) { specs.add(a); specs.add(b); } else { specs.add(b); specs.add(a); }
        }
    }
    ArrayList<Spec> kept = new ArrayList<>();
    for (Spec s : specs) {
        int end = s.start + s.refLen() - 1;
        if (s.start <= end && end >= ps && s.start <= pe) kept.add(s);
    }
    kept.sort(Comparator.comparingInt(x -> x.start));   // the walker hands reads over coordinate sorted (stable)
    return new Object[] { spanStart, spanEnd, kept };
}

GATKRead build(Spec s) {
    GATKRead r = ArtificialReadUtils.createArtificialRead(HEADER, s.name, 0, s.start, s.bases.clone(), s.quals.clone(), s.cigar());
    r.setMappingQuality(s.mapq);
    if ((s.flags & 1) != 0) {
        r.setIsPaired(true);
        if ((s.flags & 8) != 0) r.setMateIsUnmapped();
        else {
            r.setMatePosition("1", s.mateStart);
            r.setMateIsReverseStrand((s.flags & 0x20) != 0);
        }
        if ((s.flags & 0x40) != 0) r.setIsFirstOfPair(); else r.setIsSecondOfPair();
    }
    r.setIsReverseStrand((s.flags & 0x10) != 0);
    r.setFragmentLength(s.tlen);
    r.setReadGroup("rg1");
    if (s.bi != null) ReadUtils.setInsertionBaseQualities(r, s.bi);
    if (s.bd != null) ReadUtils.setDeletionBaseQualities(r, s.bd);
    return r;
}

String hex(byte[] b) { if (b == null) return "-"; StringBuilder sb = new StringBuilder(); for (byte x : b) sb.append(String.format("%02x", x & 0xff)); return sb.toString(); }

String describe(GATKRead r, boolean withName) {
    if (r.isEmpty()) return "EMPTY";
    byte[] bi = r.hasAttribute("BI") ? ReadUtils.getExistingBaseInsertionQualities(r) : null;
    byte[] bd = r.hasAttribute("BD") ? ReadUtils.getExistingBaseDeletionQualities(r) : null;
    return (withName ? r.getName() + "|" : "") + r.getStart() + "|" + r.getCigar().toString() + "|" + new String(r.getBases()) + "|" + hex(r.getBaseQualities()) + "|" + hex(bi) + "|" + hex(bd);
}

void foldRead(Fnv64 d, GATKRead r, boolean withName) {
    if (r.isEmpty()) { d.i64(-1); return; }
    if (withName) d.bytes(r.getName().getBytes());
    d.i64(r.getStart());
    var els = r.getCigar().getCigarElements();
    d.i64(els.size());
    for (CigarElement e : els) { d.i64(e.getOperator().toString().charAt(0)); d.i64(e.getLength()); }
    d.i64(r.getLength()); d.bytes(r.getBases());
    d.bytes(r.getBaseQualities());
    byte[] bi = r.hasAttribute("BI") ? ReadUtils.getExistingBaseInsertionQualities(r) : null;
    byte[] bd = r.hasAttribute("BD") ? ReadUtils.getExistingBaseDeletionQualities(r) : null;
    if (bi == null) d.i64(-2); else { d.i64(bi.length); d.bytes(bi); }
    if (bd == null) d.i64(-2); else { d.i64(bd.length); d.bytes(bd); }
}

GATKRead applyOp(int op, Spec s, int lowQual, int rs, int re) {
    GATKRead r = build(s);
    switch (op) {
        case 0: return ReadClipper.hardClipLowQualEnds(r, (byte) lowQual);
        case 1: return ReadClipper.hardClipSoftClippedBases(r);
        case 2: return ReadClipper.revertSoftClippedBases(r);
        case 3: return ReadClipper.hardClipToRegion(r, rs, re);
        default: return ReadClipper.hardClipAdaptorSequence(r);
    }
}

// params drawn after the read: lowQual, regionStart, regionEnd
int[] genParams(XorShift64 g, Spec s) {
    int lq = rnd(g, 12);
    int rs = Math.max(1, s.start + rnd(g, 50) - 25);
    int re = rs + rnd(g, 60);
    return new int[] { lq, rs, re };
}

void writeValues() throws Exception {
    var out = new ArrayList<String>();
    var g = new XorShift64(SEED ^ 0xC11);
    for (int i = 0; i < 300; i++) {
        Spec s = genSingle(g);
        int[] p = genParams(g, s);
        StringBuilder b = new StringBuilder("case\t" + s.flags + "\t" + s.start + "\t" + s.cigar() + "\t" + new String(s.bases) + "\t" + hex(s.quals)
            + "\t" + s.mapq + "\t" + s.mateStart + "\t" + s.tlen + "\t" + hex(s.bi) + "\t" + hex(s.bd) + "\t" + p[0] + "\t" + p[1] + "\t" + p[2]);
        for (int op = 0; op < 5; op++) {
            String o;
            try { o = describe(applyOp(op, s, p[0], p[1], p[2]), false); } catch (RuntimeException e) { o = "EXC"; }
            b.append("\t").append(o);
        }
        out.add(b.toString());
    }
    Files.write(Paths.get(OUT_DIR + "clipping_values.tsv"), out);
    System.out.println("clipping_values.tsv lines: " + out.size());
}

void writeClippingDigests() throws Exception {
    var out = new ArrayList<String>();
    var g = new XorShift64(SEED);
    Fnv64[] d = { new Fnv64(), new Fnv64(), new Fnv64(), new Fnv64(), new Fnv64() };
    String[] names = { "hardClipLowQualEnds", "hardClipSoftClippedBases", "revertSoftClippedBases", "hardClipToRegion", "hardClipAdaptorSequence" };
    int n = 50000;
    for (int i = 0; i < n; i++) {
        Spec s = genSingle(g);
        int[] p = genParams(g, s);
        for (int op = 0; op < 5; op++) {
            try { foldRead(d[op], applyOp(op, s, p[0], p[1], p[2]), false); } catch (RuntimeException e) { d[op].i64(EXC_BITS); }
        }
    }
    for (int op = 0; op < 5; op++) out.add(names[op] + "\t" + n + "\t" + String.format("%016x", d[op].finish()));
    Files.write(Paths.get(OUT_DIR + "clipping_digests.tsv"), out);
    System.out.println(String.join("\n", out));
}

List<GATKRead> finalizeOne(Object[] reg) {
    int ss = (Integer) reg[0], se = (Integer) reg[1];
    ArrayList<Spec> specs = (ArrayList<Spec>) reg[2];
    AssemblyRegion region = new AssemblyRegion(new SimpleInterval("1", ss, se), true, 100, HEADER);
    for (Spec s : specs) region.add(build(s));
    AssemblyBasedCallerUtils.finalizeRegion(region, false, false, (byte) 9, HEADER, new IndexedSampleList("S"), true, false, false, false);
    return region.getReads();
}

void writeFinalize() throws Exception {
    var out = new ArrayList<String>();
    var g = new XorShift64(SEED ^ 0xF1A1);
    for (int i = 0; i < 200; i++) {
        Object[] reg = genRegion(g);
        StringBuilder b = new StringBuilder("finalize\t" + i);
        try {
            for (GATKRead r : finalizeOne(reg)) b.append("\t").append(describe(r, true));
        } catch (RuntimeException e) { b.append("\tEXC"); }
        out.add(b.toString());
    }
    var g2 = new XorShift64(SEED ^ 0xF1A2);
    Fnv64 d = new Fnv64();
    int n = 5000;
    for (int i = 0; i < n; i++) {
        Object[] reg = genRegion(g2);
        try {
            List<GATKRead> rs = finalizeOne(reg);
            d.i64(rs.size());
            for (GATKRead r : rs) foldRead(d, r, true);
        } catch (RuntimeException e) { d.i64(EXC_BITS); }
    }
    out.add("digest\t" + n + "\t" + String.format("%016x", d.finish()));
    Files.write(Paths.get(OUT_DIR + "finalize_values.tsv"), out);
    System.out.println("finalize_values.tsv lines: " + out.size() + " digest " + out.get(out.size() - 1));
}

Files.createDirectories(Paths.get(OUT_DIR));
writeValues();
writeClippingDigests();
writeFinalize();
/exit
