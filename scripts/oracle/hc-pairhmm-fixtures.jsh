// Generates the LoglessPairHMM digest fixture for crates/rgatk-hc (tests/data/pairhmm_digests.tsv)
// by running GATK 4.6.2.0's real LoglessPairHMM (PairHMM.Implementation.LOGLESS_CACHING, the class
// FASTEST_AVAILABLE falls back to on macOS arm64) from the GATK local jar. Run from the repo root:
//   $(brew --prefix openjdk@17)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-pairhmm-fixtures.jsh
//
// Output (Rust side: crates/rgatk-hc/tests/pairhmm.rs):
//   pairhmm_digests.tsv  <section> <count> <FNV-1a 64 hex>
//       pairhmm          50,000 generated cases; the digest folds each result's 8 raw bits
//       pairhmm_neginf   <number of results that are -Infinity> 0
// The generator gen() has a Rust twin (gen_case in tests/pairhmm.rs), draw for draw.
// tests/data/pairhmm_probe.tsv (tables and 400 explicit cases with Java's pre-log sums) is a subset
// of the plan-0 probe dump (data/hc/hmm-probe/dump.txt, git-ignored): all `err` rows, the `mm` rows
// with del <= ins, and the first 400 `case` rows, tab separated.
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.lang.reflect.Method;
import java.nio.file.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.pairhmm.PairHMM;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L;
int N_CASES = 50000;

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

byte[] ACGT = { 'A', 'C', 'G', 'T' };

// Returns {hap, read, quals, ins, del, gcp}.
byte[][] gen(XorShift64 g) {
    int hl = 20 + rnd(g, 601);
    int rl = 10 + rnd(g, 381);
    byte[] hap = new byte[hl];
    for (int i = 0; i < hl; i++) hap[i] = ACGT[rnd(g, 4)];
    for (int i = 0; i < hl; i++) { if (rnd(g, 300) == 0) hap[i] = 'N'; }
    int kind = rnd(g, 10);
    ArrayList<Byte> read = new ArrayList<>();
    if (kind == 0) {
        for (int i = 0; i < rl; i++) read.add(ACGT[rnd(g, 4)]);
    } else {
        int len = Math.min(rl, hl);
        int s = rnd(g, hl - len + 1);
        for (int k = s; k < s + len; k++) {
            byte b = hap[k];
            int m = rnd(g, 200);
            if (m < 4) read.add(ACGT[rnd(g, 4)]);
            else if (m == 4) read.add((byte) 'N');
            else if (m == 5) { }
            else if (m == 6) { read.add(b); read.add(ACGT[rnd(g, 4)]); }
            else read.add(b);
        }
        if (read.isEmpty()) read.add((byte) 'A');
    }
    int n = read.size();
    byte[] r = new byte[n];
    for (int i = 0; i < n; i++) r[i] = read.get(i);
    int mode = rnd(g, 3);
    int constQ = 6 + rnd(g, 55);
    byte[] q = new byte[n];
    for (int i = 0; i < n; i++) q[i] = (byte) (mode == 0 ? 6 + rnd(g, 55) : mode == 1 ? constQ : 60);
    byte[] ins = new byte[n];
    for (int i = 0; i < n; i++) ins[i] = (byte) (6 + rnd(g, 40));
    byte[] del = new byte[n];
    for (int i = 0; i < n; i++) del[i] = (byte) (6 + rnd(g, 40));
    int gcpVal = kind == 0 ? 25 + rnd(g, 21) : 10;
    byte[] gcp = new byte[n];
    Arrays.fill(gcp, (byte) gcpVal);
    return new byte[][] { hap, r, q, ins, del, gcp };
}

PairHMM HMM = PairHMM.Implementation.LOGLESS_CACHING.makeNewHMM(null);
Method COMPUTE = PairHMM.class.getDeclaredMethod("computeReadLikelihoodGivenHaplotypeLog10",
    byte[].class, byte[].class, byte[].class, byte[].class, byte[].class, byte[].class, boolean.class, byte[].class);
COMPUTE.setAccessible(true);
HMM.initialize(2000, 2000);

void writeDigests() throws Exception {
    XorShift64 g = new XorShift64(SEED);
    Fnv64 d = new Fnv64();
    int negInf = 0;
    for (int c = 0; c < N_CASES; c++) {
        byte[][] x = gen(g);
        double r = (double) COMPUTE.invoke(HMM, x[0], x[1], x[2], x[3], x[4], x[5], true, null);
        if (r == Double.NEGATIVE_INFINITY) negInf++;
        d.i64(Double.doubleToRawLongBits(r));
    }
    var out = new ArrayList<String>();
    out.add("pairhmm\t" + N_CASES + "\t" + String.format("%016x", d.finish()));
    out.add("pairhmm_neginf\t" + negInf + "\t0000000000000000");
    Files.write(Paths.get(OUT_DIR + "pairhmm_digests.tsv"), out);
}

Files.createDirectories(Paths.get(OUT_DIR));
writeDigests();
/exit
