// Generates the Smith-Waterman / CigarUtils.calculateCigar / AlignmentUtils.leftAlignIndels fixtures
// for crates/rgatk-hc (tests/data/sw_values.tsv, tests/data/sw_digests.tsv) by calling the real
// GATK 4.6.2.0 classes (SmithWatermanJavaAligner, CigarUtils, AlignmentUtils) from the GATK local
// jar. Run from the repo root:
//   $(brew --prefix openjdk@17)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-sw-fixtures.jsh
//
// Outputs (Rust side: crates/rgatk-hc/tests/sw.rs):
//   sw_values.tsv   explicit cases, tab separated, "EXC" where GATK throws:
//                     sw <paramSet> <overhang> <ref> <alt> -> <offset> <cigar>
//                     calcCigar <overhang> <ref> <alt> -> <cigar | NULL>
//                     leftAlign <ref> <alt> <cigar> <readStart> -> <cigar> <leadingRemoved> <trailingRemoved>
//   sw_digests.tsv  <section> <count> <FNV-1a 64 hex> over generated inputs; the generators below
//                   have Rust twins in tests/sw.rs (same draw order).
// paramSet: 0 NEW_SW_PARAMETERS, 1 STANDARD_NGS, 2 ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS.
// overhang: 0 SOFTCLIP, 1 INDEL, 2 LEADING_INDEL, 3 IGNORE.
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.nio.file.*;
import java.util.*;
import htsjdk.samtools.*;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy;
import org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters;
import org.broadinstitute.hellbender.utils.read.AlignmentUtils;
import org.broadinstitute.hellbender.utils.read.CigarBuilder;
import org.broadinstitute.hellbender.utils.read.CigarUtils;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignment;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L;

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

SWParameters[] PARAMS = { SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS, SmithWatermanAlignmentConstants.STANDARD_NGS,
                          SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS };
SWOverhangStrategy[] OVERHANGS = { SWOverhangStrategy.SOFTCLIP, SWOverhangStrategy.INDEL, SWOverhangStrategy.LEADING_INDEL, SWOverhangStrategy.IGNORE };
SmithWatermanJavaAligner ALN = SmithWatermanJavaAligner.getInstance();
long EXC_BITS = 0x4558430000000000L;

// ---------------------------------------------------------------------------------------------
// Generators (Rust twins in crates/rgatk-hc/tests/sw.rs). rnd(g, n) = ((draw >>> 1) % n).
// ---------------------------------------------------------------------------------------------
int rnd(XorShift64 g, int n) { return (int) ((g.nextLong() >>> 1) % n); }

byte[] randBases(XorShift64 g, int n) {
    byte[] b = new byte[n];
    for (int i = 0; i < n; i++) b[i] = (byte) "ACGT".charAt(rnd(g, 4));
    return b;
}

byte[] cat(byte[]... parts) {
    int n = 0;
    for (byte[] p : parts) n += p.length;
    byte[] r = new byte[n];
    int k = 0;
    for (byte[] p : parts) { System.arraycopy(p, 0, r, k, p.length); k += p.length; }
    return r;
}

byte[] sub(byte[] a, int from, int to) { return Arrays.copyOfRange(a, from, to); }

// An (insert | delete) edit at a random position; the insertion is random bases or a tandem copy.
byte[] indelEdit(XorShift64 g, byte[] a, boolean repeatAware) {
    int pos = rnd(g, a.length + 1);
    int type = rnd(g, 2);
    int size = 1 + rnd(g, 10);
    if (type == 0) {
        byte[] ins;
        if (repeatAware) {
            int unit = 1 + rnd(g, 6);
            int copies = 1 + rnd(g, 3);
            ins = new byte[unit * copies];
            for (int i = 0; i < ins.length; i++) {
                int src = pos - unit + (i % unit);
                ins[i] = (src >= 0 && src < a.length) ? a[src] : (byte) "ACGT".charAt(rnd(g, 4));
            }
        } else {
            ins = randBases(g, size);
        }
        return cat(sub(a, 0, pos), ins, sub(a, pos, a.length));
    } else {
        int del = Math.min(size, a.length - pos);
        return cat(sub(a, 0, pos), sub(a, pos + del, a.length));
    }
}

// Returns {ref, alt}. Lengths 0..maxLen (before repeat insertion); alt kinds below.
byte[][] genPair(XorShift64 g, int maxLen) {
    int u = rnd(g, maxLen + 1);
    int rl = rnd(g, u + 1);
    byte[] ref = randBases(g, rl);
    if (rl >= 8 && rnd(g, 2) == 0) {            // tandem repeat in the reference
        int unitLen = 1 + rnd(g, 6);
        int copies = 2 + rnd(g, 8);
        int pos = rnd(g, rl + 1);
        byte[] unit = randBases(g, unitLen);
        byte[] rep = new byte[unitLen * copies];
        for (int i = 0; i < rep.length; i++) rep[i] = unit[i % unitLen];
        ref = cat(sub(ref, 0, pos), rep, sub(ref, pos, ref.length));
    }
    int kind = rnd(g, 8);
    byte[] alt;
    switch (kind) {
        case 0: alt = ref.clone(); break;
        case 1: {                                // SNPs
            alt = ref.clone();
            for (int i = 0; i < alt.length; i++) {
                if (rnd(g, 32) == 0) alt[i] = (byte) "ACGT".charAt(rnd(g, 4));
            }
            break;
        }
        case 2: case 3: {                        // 1-4 random indels
            alt = ref.clone();
            int k = 1 + rnd(g, 4);
            for (int e = 0; e < k; e++) alt = indelEdit(g, alt, false);
            break;
        }
        case 4: {                                // 1-3 repeat-aware indels
            alt = ref.clone();
            int k = 1 + rnd(g, 3);
            for (int e = 0; e < k; e++) alt = indelEdit(g, alt, true);
            break;
        }
        case 5: alt = randBases(g, rnd(g, u + 1)); break;   // unrelated
        case 6: {                                // substring of the reference
            int s = rnd(g, ref.length + 1);
            int e = s + rnd(g, ref.length - s + 1);
            alt = sub(ref, s, e);
            break;
        }
        default: {                               // overhanging substring
            int s = rnd(g, ref.length + 1);
            int e = s + rnd(g, ref.length - s + 1);
            byte[] pre = randBases(g, rnd(g, 20));
            byte[] suf = randBases(g, rnd(g, 20));
            alt = cat(pre, sub(ref, s, e), suf);
        }
    }
    return new byte[][] { ref, alt };
}

String str(byte[] b) { return new String(b); }

// ---------------------------------------------------------------------------------------------
// Evaluation
// ---------------------------------------------------------------------------------------------
String swLine(byte[] ref, byte[] alt, int ps, int oh) {
    try {
        SmithWatermanAlignment a = ALN.align(ref, alt, PARAMS[ps], OVERHANGS[oh]);
        return a.getAlignmentOffset() + "\t" + a.getCigar().toString();
    } catch (IllegalArgumentException e) { return "EXC"; }
}

void foldCigar(Fnv64 d, Cigar c) {
    d.i64(c.numCigarElements());
    for (CigarElement e : c.getCigarElements()) { d.i64(e.getOperator().toString().charAt(0)); d.i64(e.getLength()); }
}

String calcLine(byte[] ref, byte[] alt, int oh) {
    try {
        Cigar c = CigarUtils.calculateCigar(ref, alt, ALN, PARAMS[0], OVERHANGS[oh]);
        return c == null ? "NULL" : c.toString();
    } catch (RuntimeException e) { return "EXC"; }
}

int[] leftOh = { 0, 1, 2 };   // SOFTCLIP, INDEL, LEADING_INDEL cigars feed leftAlignIndels

// returns {ref, alt, cigar, readStart} or null when the SW cigar is not usable (exception/empty)
Object[] leftAlignInput(XorShift64 g, int maxLen) {
    byte[][] p = genPair(g, maxLen);
    int oh = leftOh[rnd(g, 3)];
    if (p[0].length == 0 || p[1].length == 0) return null;
    SmithWatermanAlignment a = ALN.align(p[0], p[1], PARAMS[0], OVERHANGS[oh]);
    return new Object[] { p[0], p[1], a.getCigar(), a.getAlignmentOffset() };
}

String leftLine(byte[] ref, byte[] alt, Cigar cigar, int readStart) {
    try {
        CigarBuilder.Result r = AlignmentUtils.leftAlignIndels(cigar, ref, alt, readStart);
        return r.getCigar().toString() + "\t" + r.getLeadingDeletionBasesRemoved() + "\t" + r.getTrailingDeletionBasesRemoved();
    } catch (RuntimeException e) { return "EXC"; }
}

void writeValues() throws Exception {
    var out = new ArrayList<String>();
    var g = new XorShift64(SEED ^ 0x1111);
    for (int i = 0; i < 500; i++) {
        byte[][] p = genPair(g, 150);
        int ps = rnd(g, 3), oh = rnd(g, 4);
        out.add("sw\t" + ps + "\t" + oh + "\t" + str(p[0]) + "\t" + str(p[1]) + "\t" + swLine(p[0], p[1], ps, oh));
    }
    g = new XorShift64(SEED ^ 0x2222);
    for (int i = 0; i < 500; i++) {
        byte[][] p = genPair(g, 150);
        int oh = rnd(g, 8); oh = oh < 4 ? 1 : oh < 6 ? 2 : oh == 6 ? 0 : 3;
        out.add("calcCigar\t" + oh + "\t" + str(p[0]) + "\t" + str(p[1]) + "\t" + calcLine(p[0], p[1], oh));
    }
    g = new XorShift64(SEED ^ 0x3333);
    int made = 0;
    while (made < 500) {
        Object[] in = leftAlignInput(g, 150);
        if (in == null) continue;
        made++;
        out.add("leftAlign\t" + str((byte[]) in[0]) + "\t" + str((byte[]) in[1]) + "\t" + in[2] + "\t" + in[3] + "\t"
                + leftLine((byte[]) in[0], (byte[]) in[1], (Cigar) in[2], (Integer) in[3]));
    }
    Files.write(Paths.get(OUT_DIR + "sw_values.tsv"), out);
    System.out.println("sw_values.tsv lines: " + out.size());
}

void writeDigests() throws Exception {
    var out = new ArrayList<String>();
    {   // sw: 200000 alignments, lengths up to 400; each draws its own parameter set and overhang
        var g = new XorShift64(SEED);
        var d = new Fnv64();
        int n = 200000;
        for (int i = 0; i < n; i++) {
            byte[][] p = genPair(g, 400);
            int ps = rnd(g, 3), oh = rnd(g, 4);
            try {
                SmithWatermanAlignment a = ALN.align(p[0], p[1], PARAMS[ps], OVERHANGS[oh]);
                d.i64(a.getAlignmentOffset());
                foldCigar(d, a.getCigar());
            } catch (IllegalArgumentException e) { d.i64(EXC_BITS); }
        }
        out.add("sw\t" + n + "\t" + String.format("%016x", d.finish()));
    }
    {   // calcCigar: 200000 haplotype-style pairs, lengths up to 300
        var g = new XorShift64(SEED ^ 0xCA1C);
        var d = new Fnv64();
        int n = 200000;
        for (int i = 0; i < n; i++) {
            byte[][] p = genPair(g, 300);
            int oh = rnd(g, 8); oh = oh < 4 ? 1 : oh < 6 ? 2 : oh == 6 ? 0 : 3;
            try {
                Cigar c = CigarUtils.calculateCigar(p[0], p[1], ALN, PARAMS[0], OVERHANGS[oh]);
                if (c == null) d.i64(-1); else foldCigar(d, c);
            } catch (RuntimeException e) { d.i64(EXC_BITS); }
        }
        out.add("calcCigar\t" + n + "\t" + String.format("%016x", d.finish()));
    }
    {   // leftAlign: 200000 SW cigars (lengths up to 300) left-aligned
        var g = new XorShift64(SEED ^ 0x1EF7);
        var d = new Fnv64();
        int n = 200000, made = 0;
        while (made < n) {
            Object[] in = leftAlignInput(g, 300);
            if (in == null) continue;
            made++;
            try {
                CigarBuilder.Result r = AlignmentUtils.leftAlignIndels((Cigar) in[2], (byte[]) in[0], (byte[]) in[1], (Integer) in[3]);
                foldCigar(d, r.getCigar());
                d.i64(r.getLeadingDeletionBasesRemoved());
                d.i64(r.getTrailingDeletionBasesRemoved());
            } catch (RuntimeException e) { d.i64(EXC_BITS); }
        }
        out.add("leftAlign\t" + n + "\t" + String.format("%016x", d.finish()));
    }
    Files.write(Paths.get(OUT_DIR + "sw_digests.tsv"), out);
    System.out.println(String.join("\n", out));
}

Files.createDirectories(Paths.get(OUT_DIR));
writeValues();
writeDigests();
/exit
