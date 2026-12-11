// Generates the HaplotypeCaller-plan Java-behaviour fixtures for crates/rgatk-java
// (everything under crates/rgatk-java/tests/data/hc/). Run from the repo root:
//   jshell -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
//     -R--add-opens=java.base/java.util=ALL-UNNAMED \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/java-fixtures-hc.jsh
//
// Check mode (no fixtures written): add -R-Djmath.check=<dump.tsv> to compare a mismatch dump
// written by crates/rgatk-java/tests/jmath.rs (RGATK_DUMP_MISMATCH=1) against this JVM; it prints
// the index of the first line whose Rust output differs from StrictMath/Math.
//
// Math-digest mode (no fixtures written): add -R-Djmath.mathdigests=<out.tsv> to write only the
// java.lang.Math digests (the content of jmath_math_digests.tsv) to <out.tsv>; this is what
// scripts/oracle/jmath-math-check.sh runs to check Math == StrictMath on a JVM.
//
// Shared helpers for every section (Tasks 1..5, Plan 1b Task 6): XorShift64, Fnv64, u01, hex, specialDoubles().
// Each section is a method; the bottom of the file calls them in order.
import java.nio.file.*;
import java.util.*;

String OUT_DIR = "crates/rgatk-java/tests/data/hc/";
long SEED = 0x9E3779B97F4A7C15L;
int DIGEST_N = 1_000_000;

// xorshift64 (Marsaglia 13/7/17), the shared input generator. Rust twin: tests/common/mod.rs.
class XorShift64 {
    long s;
    XorShift64(long seed) { s = seed; }
    long nextLong() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
}

// FNV-1a 64, the shared output digest. Rust twin: tests/common/mod.rs.
class Fnv64 {
    long h = 0xcbf29ce484222325L;
    void bytes(byte[] b) { for (byte x : b) { h ^= (x & 0xff); h *= 0x100000001b3L; } }
    void i64(long v) { for (int i = 0; i < 8; i++) { h ^= (v >>> (8 * i)) & 0xff; h *= 0x100000001b3L; } }
    void f64(double v) { i64(Double.isNaN(v) ? 0x7ff8000000000000L : Double.doubleToRawLongBits(v)); }
    void str(String s) { bytes(s.getBytes(java.nio.charset.StandardCharsets.UTF_8)); bytes(new byte[]{0x0A}); }
    long finish() { return h; }
}

// u / 2^64 in [0, 1): the top 53 bits of u.
double u01(long u) { return (u >>> 11) * 0x1.0p-53; }
String hex(double d) { return String.format("%016x", Double.doubleToRawLongBits(d)); }
String hexL(long v) { return String.format("%016x", v); }

// The shared special-value list (reused by later sections): ±0, ±min subnormal, ±max subnormal,
// ±MIN_NORMAL, ±1, ±MAX_VALUE, ±inf, NaN, 10^k for k in -330..=310 (decimal literal, correctly
// rounded, so 1e-330 is 0 and 1e310 is inf), 1 ± ulp(1) and the neighbours nextUp/nextDown(1);
// duplicates (by raw bits) removed.
double[] specialDoubles() {
    var l = new ArrayList<Double>();
    double maxSub = Double.longBitsToDouble(0x000fffffffffffffL);
    for (double d : new double[]{0.0, Double.MIN_VALUE, maxSub, Double.MIN_NORMAL, 1.0, Double.MAX_VALUE,
                                 Double.POSITIVE_INFINITY}) { l.add(d); l.add(-d); }
    l.add(Double.NaN);
    for (int k = -330; k <= 310; k++) l.add(Double.parseDouble("1e" + k));
    l.add(1.0 + Math.ulp(1.0)); l.add(1.0 - Math.ulp(1.0));
    l.add(Math.nextUp(1.0)); l.add(Math.nextDown(1.0));
    // De-duplicated by raw bits, first occurrence kept (1e-330..1e-324 are all 0, 1e309/1e310 inf).
    var seen = new HashSet<Long>();
    var u = new ArrayList<Double>();
    for (double d : l) if (seen.add(Double.doubleToRawLongBits(d))) u.add(d);
    double[] a = new double[u.size()];
    for (int i = 0; i < a.length; i++) a[i] = u.get(i);
    return a;
}

// ---------------------------------------------------------------------------------------------
// Task 1: jmath (StrictMath log/log10/exp/pow/log1p/expm1, Math.round/max/min)
// ---------------------------------------------------------------------------------------------
double jm1(String fn, double x) {
    switch (fn) {
        case "log": return StrictMath.log(x);
        case "log10": return StrictMath.log10(x);
        case "exp": return StrictMath.exp(x);
        case "log1p": return StrictMath.log1p(x);
        case "expm1": return StrictMath.expm1(x);
        default: throw new IllegalArgumentException(fn);
    }
}
double jm2(String fn, double x, double y) {
    switch (fn) {
        case "pow": return StrictMath.pow(x, y);
        case "max": return Math.max(x, y);
        case "min": return Math.min(x, y);
        default: throw new IllegalArgumentException(fn);
    }
}

// Values for round/max/min on top of the specials: halves, the 0.5-ulp trap, 2^52-ish, 2^63.
double[] roundExtras() {
    double p51 = 0x1.0p51, p52 = 0x1.0p52, p53 = 0x1.0p53, p63 = 0x1.0p63;
    double[] pos = {0.5, 1.5, 2.5, 0.49999999999999994, p51 + 0.5, p52 - 0.5, p52, p52 + 1, p53, p53 + 2,
                    p63, Math.nextDown(p63), Math.nextUp(p63)};
    double[] a = new double[pos.length * 2];
    for (int i = 0; i < pos.length; i++) { a[2 * i] = pos[i]; a[2 * i + 1] = -pos[i]; }
    return a;
}

void writeJmathSpecials() throws Exception {
    var out = new ArrayList<String>();
    double[] sp = specialDoubles();
    for (String fn : new String[]{"log", "log10", "exp", "log1p", "expm1"})
        for (double x : sp) out.add(fn + "\t" + hex(x) + "\t" + hex(jm1(fn, x)));
    // The expm1 branch of GATK's NaturalLogUtils.log1mexp (taken for a >= Math.log(0.5)): its
    // qualToLogProb table calls it at a = q * (-Math.log(10)/10) for q = 1, 2, 3.
    double phredToLogErrorProbFactor = -Math.log(10)/10;
    for (int q = 1; q <= 3; q++) {
        double a = q * phredToLogErrorProbFactor;
        out.add("expm1\t" + hex(a) + "\t" + hex(StrictMath.expm1(a)));
    }
    double[] bases = {-8, -2, -1, -0.5, 0.5, 2, 10, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN, 0.0, -0.0};
    double[] exps = {-3, -2.5, -1, -0.5, 0, 0.5, 1, 2, 3, 1e10, -1e10, Double.POSITIVE_INFINITY,
                     Double.NEGATIVE_INFINITY, Double.NaN, 0x1.0p53, 0x1.0p53 + 2};
    for (double b : bases) for (double e : exps) out.add("pow\t" + hex(b) + "\t" + hex(e) + "\t" + hex(StrictMath.pow(b, e)));
    // Representative integer powers of ten (QualityUtils-style): every 10th k in -330..=310, the
    // subnormal/underflow edge k in -325..=-306 and the overflow edge k in 306..=310.
    for (int k = -330; k <= 310; k++)
        if (k % 10 == 0 || (k >= -325 && k <= -306) || k >= 306)
            out.add("pow\t" + hex(10.0) + "\t" + hex((double) k) + "\t" + hex(StrictMath.pow(10.0, k)));
    double[] re = roundExtras();
    var rv = new ArrayList<Double>();
    for (double x : sp) rv.add(x);
    for (double x : re) rv.add(x);
    for (double x : rv) out.add("round\t" + hex(x) + "\t" + hexL(Math.round(x)));
    // All pairs over the values the plan names for round/max/min (NaN, ±0, ±0.5, ±1.5, ±2.5,
    // ±0.49999999999999994, ±2^52 + 0.5-style values, ±2^63, ±inf) plus ±1.
    double p51 = 0x1.0p51, p52 = 0x1.0p52, p63 = 0x1.0p63;
    double[] mmPos = {0.0, 0.5, 1.0, 1.5, 2.5, 0.49999999999999994, p51 + 0.5, p52 - 0.5, p63, Double.POSITIVE_INFINITY};
    double[] mm = new double[1 + 2 * mmPos.length];
    mm[0] = Double.NaN;
    for (int i = 0; i < mmPos.length; i++) { mm[1 + 2 * i] = mmPos[i]; mm[2 + 2 * i] = -mmPos[i]; }
    for (String fn : new String[]{"max", "min"})
        for (double a : mm) for (double b : mm) out.add(fn + "\t" + hex(a) + "\t" + hex(b) + "\t" + hex(jm2(fn, a, b)));
    Files.write(Paths.get(OUT_DIR + "jmath_specials.tsv"), out);
    System.out.println("jmath_specials.tsv lines: " + out.size());
}

// Digest domains. Each (fn, domain) restarts XorShift64 at SEED and draws DIGEST_N inputs
// (pow/general draws x then y per input). Must match tests/jmath.rs exactly.
double rawNonNeg(XorShift64 g) { return Double.longBitsToDouble(g.nextLong() & 0x7fffffffffffffffL); }
double near1(XorShift64 g) { return 1.0 + (u01(g.nextLong()) - 0.5) * 0x1.0p-20; }

// java.lang.Math twins of jm1/jm2 for jmath_math_digests.tsv (pins Math == StrictMath on this
// JVM: GATK calls Math.log/log10/exp/pow/log1p/expm1, rgatk implements the fdlibm StrictMath
// algorithms).
double jm1Math(String fn, double x) {
    switch (fn) {
        case "log": return Math.log(x);
        case "log10": return Math.log10(x);
        case "exp": return Math.exp(x);
        case "log1p": return Math.log1p(x);
        case "expm1": return Math.expm1(x);
        default: throw new IllegalArgumentException(fn);
    }
}

String digest1(String fn, String domain) { return digest1Of(fn, domain, false); }
String digest1Of(String fn, String domain, boolean math) {
    var g = new XorShift64(SEED);
    var f = new Fnv64();
    for (int i = 0; i < DIGEST_N; i++) {
        double x;
        switch (domain) {
            case "raw": x = rawNonNeg(g); break;
            case "near1": x = near1(g); break;
            case "[-745,710]": x = -745.0 + u01(g.nextLong()) * 1455.0; break;
            case "[-1,1]": x = -1.0 + u01(g.nextLong()) * 2.0; break;
            default: throw new IllegalArgumentException(domain);
        }
        f.f64(math ? jm1Math(fn, x) : jm1(fn, x));
    }
    return (math ? "Math." : "") + fn + "\t" + domain + "\t" + DIGEST_N + "\t" + hexL(f.finish());
}

String digestPow(String domain) { return digestPowOf(domain, false); }
String digestPowOf(String domain, boolean math) {
    var g = new XorShift64(SEED);
    var f = new Fnv64();
    for (int i = 0; i < DIGEST_N; i++) {
        double x, y;
        if (domain.equals("pow10")) { x = 10.0; y = -400.0 + u01(g.nextLong()) * 800.0; }
        else { x = rawNonNeg(g); y = -50.0 + u01(g.nextLong()) * 100.0; }
        f.f64(math ? Math.pow(x, y) : StrictMath.pow(x, y));
    }
    return (math ? "Math." : "") + "pow\t" + domain + "\t" + DIGEST_N + "\t" + hexL(f.finish());
}

String digestRound() {
    var g = new XorShift64(SEED);
    var f = new Fnv64();
    for (int i = 0; i < DIGEST_N; i++) f.i64(Math.round(Double.longBitsToDouble(g.nextLong())));
    return "round\traw-signed\t" + DIGEST_N + "\t" + hexL(f.finish());
}

void writeJmathDigests() throws Exception {
    var out = new ArrayList<String>();
    out.add(digest1("log", "raw"));
    out.add(digest1("log", "near1"));
    out.add(digest1("log10", "raw"));
    out.add(digest1("log10", "near1"));
    out.add(digest1("exp", "[-745,710]"));
    out.add(digest1("log1p", "[-1,1]"));
    out.add(digest1("expm1", "raw"));
    out.add(digest1("expm1", "[-1,1]"));
    out.add(digest1("expm1", "[-745,710]"));
    out.add(digestPow("pow10"));
    out.add(digestPow("general"));
    out.add(digestRound());
    Files.write(Paths.get(OUT_DIR + "jmath_digests.tsv"), out);
    out.forEach(System.out::println);
}

// Same domains and inputs as the StrictMath lines of jmath_digests.tsv, through java.lang.Math;
// fn is prefixed "Math.". tests/jmath.rs requires each digest to equal its StrictMath twin.
void writeJmathMathDigests(Path path) throws Exception {
    var out = new ArrayList<String>();
    out.add(digest1Of("log", "raw", true));
    out.add(digest1Of("log", "near1", true));
    out.add(digest1Of("log10", "raw", true));
    out.add(digest1Of("log10", "near1", true));
    out.add(digest1Of("exp", "[-745,710]", true));
    out.add(digest1Of("log1p", "[-1,1]", true));
    out.add(digest1Of("expm1", "raw", true));
    out.add(digest1Of("expm1", "[-1,1]", true));
    out.add(digest1Of("expm1", "[-745,710]", true));
    out.add(digestPowOf("pow10", true));
    out.add(digestPowOf("general", true));
    Files.write(path, out);
    out.forEach(System.out::println);
}

// ---------------------------------------------------------------------------------------------
// Task 2: random (java.util.Random)
// ---------------------------------------------------------------------------------------------
// Per seed a script of calls: u = XorShift64(seed ^ 0xD1B54A32D192ED03).nextLong() per call,
// op = (u >>> 40) % 6 over [int=nextInt, intB=nextInt(b), long, double, bool, gauss=nextGaussian],
// b = BOUNDS[((u >>> 20) & 0xFFFFF) % 13]. Explicit lines for the first 2000 calls
// (seed, step, op, arg, result: ints/longs decimal, doubles raw-bit hex, booleans 0/1) and an Fnv64
// digest over all DIGEST_N results (ints/longs/booleans via i64, doubles via f64).
long[] RANDOM_SEEDS = {47382911L, 0L, 1L, -1L, 42L, Long.MIN_VALUE, Long.MAX_VALUE};
int[] RANDOM_BOUNDS = {1, 2, 3, 5, 7, 10, 16, 50, 51, 100, 1 << 30, (1 << 30) + 1, Integer.MAX_VALUE};
int RANDOM_EXPLICIT = 2000;

void writeRandom() throws Exception {
    var lines = new ArrayList<String>();
    var digests = new ArrayList<String>();
    for (long seed : RANDOM_SEEDS) {
        var r = new Random(seed);
        var xs = new XorShift64(seed ^ 0xD1B54A32D192ED03L);
        var fnv = new Fnv64();
        for (int step = 0; step < DIGEST_N; step++) {
            long u = xs.nextLong();
            int op = (int) ((u >>> 40) % 6);
            int b = RANDOM_BOUNDS[(int) (((u >>> 20) & 0xFFFFF) % 13)];
            String name, arg = "-", res;
            switch (op) {
                case 0: { int v = r.nextInt(); name = "int"; res = Integer.toString(v); fnv.i64(v); break; }
                case 1: { int v = r.nextInt(b); name = "intB"; arg = Integer.toString(b); res = Integer.toString(v); fnv.i64(v); break; }
                case 2: { long v = r.nextLong(); name = "long"; res = Long.toString(v); fnv.i64(v); break; }
                case 3: { double v = r.nextDouble(); name = "double"; res = hex(v); fnv.f64(v); break; }
                case 4: { boolean v = r.nextBoolean(); name = "bool"; res = v ? "1" : "0"; fnv.i64(v ? 1 : 0); break; }
                default: { double v = r.nextGaussian(); name = "gauss"; res = hex(v); fnv.f64(v); break; }
            }
            if (step < RANDOM_EXPLICIT) lines.add(seed + "\t" + step + "\t" + name + "\t" + arg + "\t" + res);
        }
        digests.add(seed + "\t" + DIGEST_N + "\t" + hexL(fnv.finish()));
    }
    Files.write(Paths.get(OUT_DIR + "random_sequences.tsv"), lines);
    Files.write(Paths.get(OUT_DIR + "random_digests.tsv"), digests);
    digests.forEach(System.out::println);
}

// ---------------------------------------------------------------------------------------------
// Task 3: commons_math (Apache Commons Math 3.5, the version bundled in the GATK jar)
// ---------------------------------------------------------------------------------------------
// commons_math_values.tsv: explicit lines "fn\targs...\tresult". Double args and results are
// raw-bit hex, int args decimal, long results (fast_math.round, binomial_coefficient) decimal; a
// Java exception is "EXC:<SimpleClassName>". normal_cdf/normal_inv lines carry mean and sd as the
// first two args; hyper lines are "hyper\tN\tm\tn\tx\tresult".
// commons_math_digests.tsv: "fn\tdomain\tcount\tdigest": either DIGEST_N XorShift64 inputs from
// SEED (cmRandomDigest) or an exact grid whose enumeration the domain names (cmGrid*); Fnv64 over
// the outputs (f64, or i64 for fast_math.round). "table" lines digest the FastMath tables read by
// reflection (f64 entries, or i64 for the long tables). Rust twin: tests/commons_math.rs.
import org.apache.commons.math3.util.FastMath;
import org.apache.commons.math3.util.CombinatoricsUtils;
import org.apache.commons.math3.special.Gamma;
import org.apache.commons.math3.special.Erf;
import org.apache.commons.math3.distribution.HypergeometricDistribution;
import org.apache.commons.math3.distribution.NormalDistribution;

interface CmD { double get(); }
interface CmL { long get(); }
String cmExc(Throwable t) { return "EXC:" + t.getClass().getSimpleName(); }
String cmD(CmD f) { try { return hex(f.get()); } catch (Throwable t) { return cmExc(t); } }
String cmL(CmL f) { try { return Long.toString(f.get()); } catch (Throwable t) { return cmExc(t); } }

double cm1(String fn, double x) {
    switch (fn) {
        case "fast_math.log": return FastMath.log(x);
        case "fast_math.exp": return FastMath.exp(x);
        case "fast_math.log1p": return FastMath.log1p(x);
        case "fast_math.sin": return FastMath.sin(x);
        case "fast_math.floor": return FastMath.floor(x);
        case "fast_math.ceil": return FastMath.ceil(x);
        case "fast_math.rint": return FastMath.rint(x);
        case "log_gamma": return Gamma.logGamma(x);
        case "digamma": return Gamma.digamma(x);
        case "log_gamma1p": return Gamma.logGamma1p(x);
        case "gamma": return Gamma.gamma(x);
        case "erf": return Erf.erf(x);
        case "erfc": return Erf.erfc(x);
        case "erf_inv": return Erf.erfInv(x);
        default: throw new IllegalArgumentException(fn);
    }
}
double cm2(String fn, double a, double b) {
    switch (fn) {
        case "fast_math.pow": return FastMath.pow(a, b);
        case "regularized_gamma_p": return Gamma.regularizedGammaP(a, b);
        case "regularized_gamma_q": return Gamma.regularizedGammaQ(a, b);
        default: throw new IllegalArgumentException(fn);
    }
}
double cmNormal(String fn, double mean, double sd, double x) {
    var d = new NormalDistribution(mean, sd);
    return fn.equals("normal_cdf") ? d.cumulativeProbability(x) : d.inverseCumulativeProbability(x);
}
double cmHyper(int N, int m, int n, int x) { return new HypergeometricDistribution(N, m, n).logProbability(x); }

double[] cmConcat(double[] a, double[] b) {
    double[] c = Arrays.copyOf(a, a.length + b.length);
    System.arraycopy(b, 0, c, a.length, b.length);
    return c;
}
void cmLine1(List<String> out, String fn, double x) { out.add(fn + "\t" + hex(x) + "\t" + cmD(() -> cm1(fn, x))); }
void cmLine2(List<String> out, String fn, double a, double b) {
    out.add(fn + "\t" + hex(a) + "\t" + hex(b) + "\t" + cmD(() -> cm2(fn, a, b)));
}
void cmLineN(List<String> out, String fn, double mean, double sd, double x) {
    out.add(fn + "\t" + hex(mean) + "\t" + hex(sd) + "\t" + hex(x) + "\t" + cmD(() -> cmNormal(fn, mean, sd, x)));
}
void cmLineH(List<String> out, int N, int m, int n, int x) {
    out.add("hyper\t" + N + "\t" + m + "\t" + n + "\t" + x + "\t" + cmD(() -> cmHyper(N, m, n, x)));
}
void cmLineB(List<String> out, int n, int k) {
    out.add("binomial_coefficient\t" + n + "\t" + k + "\t" + cmL(() -> CombinatoricsUtils.binomialCoefficient(n, k)));
    out.add("binomial_coefficient_log\t" + n + "\t" + k + "\t" + cmD(() -> CombinatoricsUtils.binomialCoefficientLog(n, k)));
}

void writeCommonsMathValues() throws Exception {
    var out = new ArrayList<String>();
    double[] sp = specialDoubles();
    // FastMath: specials plus the round extras for every one-argument method.
    double[] fmx = cmConcat(sp, roundExtras());
    for (String fn : new String[]{"fast_math.log", "fast_math.exp", "fast_math.log1p", "fast_math.sin",
                                  "fast_math.floor", "fast_math.ceil", "fast_math.rint"})
        for (double x : fmx) cmLine1(out, fn, x);
    for (double x : fmx) out.add("fast_math.round\t" + hex(x) + "\t" + cmL(() -> FastMath.round(x)));
    // sin near multiples of pi/2 (Cody-Waite k correction) and the Payne-Hanek switch at 3294198.
    for (int k = 1; k <= 40; k++) {
        double v = k * (Math.PI / 2);
        for (double x : new double[]{v, Math.nextUp(v), Math.nextDown(v), -v}) cmLine1(out, "fast_math.sin", x);
    }
    for (double x : new double[]{3294198.0, Math.nextUp(3294198.0), Math.nextDown(3294198.0), 0x1.0p1023, 0x1.0p1022 * 1.5})
        cmLine1(out, "fast_math.sin", x);
    // log near the [0.99, 1.01] polynomial switch.
    for (double x : new double[]{0.99, Math.nextUp(0.99), 1.01, Math.nextDown(1.01), 0.995, 1.005})
        cmLine1(out, "fast_math.log", x);
    double[] powB = {-8, -2, -1, -0.5, -0.0, 0.0, 0.5, 1, 2, 10, 25.5, Double.POSITIVE_INFINITY,
                     Double.NEGATIVE_INFINITY, Double.NaN, Double.MIN_VALUE, Double.MAX_VALUE};
    double[] powE = {-3, -2.5, -1, -0.5, 0, 0.5, 1, 2, 3, 0.1, 1e10, -1e10, 1e300, -1e300, 0x1.0p53, 0x1.0p53 + 2,
                     Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, Double.NaN};
    for (double b : powB) for (double e : powE) cmLine2(out, "fast_math.pow", b, e);

    // Gamma: specials, the literal values the plan names, and a sample of the digest grids.
    double[] gLit = {1e-6, 1e-5, 1.0000001e-5, 48.99, 49, 49.01, 1e3, 1e6, 1e15};
    for (String fn : new String[]{"log_gamma", "digamma"}) {
        for (double x : cmConcat(sp, gLit)) cmLine1(out, fn, x);
        for (int k = 8; k <= 6400; k += 8) cmLine1(out, fn, k / 64.0);
    }
    for (double x : cmConcat(sp, new double[]{-0.5, Math.nextDown(-0.5), 1.5, Math.nextUp(1.5), 0.5, Math.nextUp(0.5)}))
        cmLine1(out, "log_gamma1p", x);
    for (int k = -512; k <= 1536; k += 8) cmLine1(out, "log_gamma1p", k / 1024.0);
    for (double x : cmConcat(sp, new double[]{-20, -20.5, -19.5, 20, 20.5, 171, 171.5, 172, -170.5, -171.5, -180.5}))
        cmLine1(out, "gamma", x);
    for (int k = -51200; k <= 51200; k += 128) cmLine1(out, "gamma", k / 256.0);
    double[] rgS = {Double.NaN, -1, -0.0, 0.0, Double.MIN_VALUE, 1e-300, 1e-5, 0.5, 1, 2.5, 10, 100, 1e3, 1e5,
                    Double.MAX_VALUE, Double.POSITIVE_INFINITY};
    for (String fn : new String[]{"regularized_gamma_p", "regularized_gamma_q"}) {
        for (double a : rgS) for (double x : rgS) cmLine2(out, fn, a, x);
        for (int i = 5; i <= 60; i += 5) for (int j = 5; j <= 60; j += 5) cmLine2(out, fn, 200.0 * i / 60.0, 200.0 * j / 60.0);
    }

    // Erf.
    double xCrit = 0.4769362762044697;
    for (String fn : new String[]{"erf", "erfc"}) {
        for (double x : cmConcat(sp, new double[]{40, Math.nextUp(40.0), -40, Math.nextDown(-40.0), xCrit, -xCrit}))
            cmLine1(out, fn, x);
        for (int k = -1792; k <= 1792; k += 8) cmLine1(out, fn, k / 256.0);
    }
    double oneMinus = 1.0 - 0x1.0p-53;
    for (double x : cmConcat(sp, new double[]{1, -1, oneMinus, -oneMinus, 0, Double.NaN})) cmLine1(out, "erf_inv", x);
    for (int k = -4095; k <= 4095; k += 16) cmLine1(out, "erf_inv", k / 4096.0);

    // CombinatoricsUtils.
    for (int n : new int[]{Integer.MIN_VALUE, -1}) out.add("factorial_log\t" + n + "\t" + cmD(() -> CombinatoricsUtils.factorialLog(n)));
    for (int n = 0; n <= 1000; n++) { int nn = n; out.add("factorial_log\t" + n + "\t" + cmD(() -> CombinatoricsUtils.factorialLog(nn))); }
    for (int n : new int[]{2000, 10000, 100000}) out.add("factorial_log\t" + n + "\t" + cmD(() -> CombinatoricsUtils.factorialLog(n)));
    for (int n = 0; n <= 70; n++) for (int k = 0; k <= n; k++) cmLineB(out, n, k);
    for (int[] nk : new int[][]{{5, 6}, {-1, 0}, {-1, -2}, {0, -1}, {5, -1}, {66, -3}, {100, -1}, {2000, -1},
                                {100, 50}, {1029, 514}, {1030, 515}, {1030, 1}, {1030, 1029}, {3000, 1500}})
        cmLineB(out, nk[0], nk[1]);
    for (int n = 0; n <= 2000; n += 140)
        for (int k = 0; k <= n; k += 13) {
            int nn = n, kk = k;
            out.add("binomial_coefficient_log\t" + n + "\t" + k + "\t" + cmD(() -> CombinatoricsUtils.binomialCoefficientLog(nn, kk)));
        }

    // HypergeometricDistribution.logProbability: populations 10 and 37 with successes and sample
    // sizes step 7, 200 with step 14, every x in -1..=sample+1; a few large populations; and the
    // constructor's exceptions.
    for (int[] ps : new int[][]{{10, 7}, {37, 7}, {200, 14}}) {
        int N = ps[0];
        for (int m = 0; m <= N; m += ps[1]) for (int n = 0; n <= N; n += ps[1]) for (int x = -1; x <= n + 1; x++) cmLineH(out, N, m, n, x);
    }
    for (int N : new int[]{1000, 12345, 100000})
        for (int m : new int[]{1, N / 3, N / 2})
            for (int n : new int[]{1, N / 4, N / 2}) {
                int lo = Math.max(0, m - (N - n)), hi = Math.min(n, m);
                var xs = new TreeSet<Integer>();
                xs.add(lo - 1); xs.add(hi + 1);
                for (int i = 0; i <= 20; i++) xs.add(lo + (int) ((long) (hi - lo) * i / 20));
                for (int x : xs) cmLineH(out, N, m, n, x);
            }
    for (int[] q : new int[][]{{0, 0, 0}, {-1, 0, 0}, {10, -1, 0}, {10, 0, -1}, {10, 11, 0}, {10, 0, 11}})
        cmLineH(out, q[0], q[1], q[2], 0);
    for (int x : new int[]{Integer.MIN_VALUE, Integer.MAX_VALUE}) cmLineH(out, 10, 5, 5, x);

    // NormalDistribution: N(0, 1) on the specials and a sample of the digest grids, other
    // parameters on a few values, and the constructor/argument exceptions.
    for (double x : sp) cmLineN(out, "normal_cdf", 0, 1, x);
    for (int k = -5760; k <= 5760; k += 16) cmLineN(out, "normal_cdf", 0, 1, k / 128.0);
    for (double p : cmConcat(sp, new double[]{0, 1, 1e-300, 1 - 1e-16, Double.MIN_VALUE})) cmLineN(out, "normal_inv", 0, 1, p);
    for (int k = 0; k <= 8192; k += 16) cmLineN(out, "normal_inv", 0, 1, k / 8192.0);
    for (double[] ms : new double[][]{{1.5, 2.0}, {-3.0, 0.25}, {100.0, 15.0}, {0.0, Double.NaN}}) {
        for (double x : new double[]{-50, -10, -1, 0, 0.5, 1, 2, 10, 50, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
            cmLineN(out, "normal_cdf", ms[0], ms[1], x);
        for (double p : new double[]{0, 1e-10, 0.025, 0.5, 0.975, 1})
            cmLineN(out, "normal_inv", ms[0], ms[1], p);
    }
    for (double sd : new double[]{0.0, -0.0, -1.0}) { cmLineN(out, "normal_cdf", 0, sd, 0); cmLineN(out, "normal_inv", 0, sd, 0.5); }
    Files.write(Paths.get(OUT_DIR + "commons_math_values.tsv"), out);
    System.out.println("commons_math_values.tsv lines: " + out.size());
}

// One XorShift64-drawn input per call; must match tests/commons_math.rs random_input().
double[] cmRandomInput(String fn, String domain, XorShift64 g) {
    switch (domain) {
        case "raw": return new double[]{rawNonNeg(g)};
        case "near1": return new double[]{near1(g)};
        case "raw-signed": return new double[]{Double.longBitsToDouble(g.nextLong())};
        case "[-745,710]": return new double[]{-745.0 + u01(g.nextLong()) * 1455.0};
        case "[-1,1]": return new double[]{-1.0 + u01(g.nextLong()) * 2.0};
        case "[-1000,1000]": return new double[]{-1000.0 + u01(g.nextLong()) * 2000.0};
        case "(0,200]": return new double[]{200.0 - u01(g.nextLong()) * 200.0};
        case "[-200,200]": return new double[]{-200.0 + u01(g.nextLong()) * 400.0};
        case "general": { double x = rawNonNeg(g); return new double[]{x, -50.0 + u01(g.nextLong()) * 100.0}; }
        case "[0,300]^2": { double x = u01(g.nextLong()) * 300.0; return new double[]{x, u01(g.nextLong()) * 300.0}; }
        case "N<=100000": {
            int N = 1 + (int) (u01(g.nextLong()) * 100000);
            int m = (int) (u01(g.nextLong()) * (N + 1));
            int n = (int) (u01(g.nextLong()) * (N + 1));
            int lo = Math.max(0, m - (N - n)), hi = Math.min(n, m);
            int x = lo - 1 + (int) (u01(g.nextLong()) * (hi - lo + 3));
            return new double[]{N, m, n, x};
        }
        default: throw new IllegalArgumentException(domain);
    }
}

String cmRandomDigest(String fn, String domain) {
    var g = new XorShift64(SEED);
    var f = new Fnv64();
    for (int i = 0; i < DIGEST_N; i++) {
        double[] in = cmRandomInput(fn, domain, g);
        if (fn.equals("fast_math.round")) f.i64(FastMath.round(in[0]));
        else if (fn.equals("hyper")) f.f64(cmHyper((int) in[0], (int) in[1], (int) in[2], (int) in[3]));
        else if (in.length == 2) f.f64(cm2(fn, in[0], in[1]));
        else f.f64(cm1(fn, in[0]));
    }
    return fn + "\t" + domain + "\t" + DIGEST_N + "\t" + hexL(f.finish());
}

// Grid "k/<div>:<lo>..<hi>": x = k / div for every k in lo..=hi.
String cmGrid1(String fn, int div, int lo, int hi) {
    var f = new Fnv64();
    int count = 0;
    for (int k = lo; k <= hi; k++) { f.f64(cm1(fn, k / (double) div)); count++; }
    return fn + "\tk/" + div + ":" + lo + ".." + hi + "\t" + count + "\t" + hexL(f.finish());
}

String cmGridNormal(String fn, int div, int lo, int hi) {
    var d = new NormalDistribution(0, 1);
    var f = new Fnv64();
    int count = 0;
    for (int k = lo; k <= hi; k++) {
        double x = k / (double) div;
        f.f64(fn.equals("normal_cdf") ? d.cumulativeProbability(x) : d.inverseCumulativeProbability(x));
        count++;
    }
    return fn + "\tk/" + div + ":" + lo + ".." + hi + "\t" + count + "\t" + hexL(f.finish());
}

void writeCommonsMathDigests() throws Exception {
    var out = new ArrayList<String>();
    // FastMath tables, read by reflection (private fields; the literal arrays FastMath loads).
    ClassLoader cl = FastMath.class.getClassLoader();
    String fm = "org.apache.commons.math3.util.FastMath";
    String[][] tables = {{"$ExpIntTable", "EXP_INT_TABLE_A"}, {"$ExpIntTable", "EXP_INT_TABLE_B"},
                         {"$ExpFracTable", "EXP_FRAC_TABLE_A"}, {"$ExpFracTable", "EXP_FRAC_TABLE_B"},
                         {"$lnMant", "LN_MANT"}, {"", "LN_QUICK_COEF"}, {"", "LN_HI_PREC_COEF"},
                         {"", "SINE_TABLE_A"}, {"", "SINE_TABLE_B"}, {"", "COSINE_TABLE_A"}, {"", "COSINE_TABLE_B"},
                         {"", "EIGHTHS"}, {"", "RECIP_2PI"}, {"", "PI_O_4_BITS"}};
    for (String[] t : tables) {
        var field = Class.forName(fm + t[0], true, cl).getDeclaredField(t[1]);
        field.setAccessible(true);
        Object v = field.get(null);
        var f = new Fnv64();
        int count = 0;
        if (v instanceof double[][]) { for (double[] row : (double[][]) v) for (double d : row) { f.f64(d); count++; } }
        else if (v instanceof double[]) { for (double d : (double[]) v) { f.f64(d); count++; } }
        else { for (long l : (long[]) v) { f.i64(l); count++; } }
        out.add("table\t" + t[1] + "\t" + count + "\t" + hexL(f.finish()));
    }
    String[][] rnd = {{"fast_math.log", "raw"}, {"fast_math.log", "near1"}, {"fast_math.exp", "[-745,710]"},
                      {"fast_math.log1p", "[-1,1]"}, {"fast_math.pow", "general"}, {"fast_math.pow", "[0,300]^2"},
                      {"fast_math.sin", "[-1000,1000]"}, {"fast_math.sin", "raw-signed"},
                      {"fast_math.round", "raw-signed"}, {"fast_math.round", "[-1000,1000]"},
                      {"log_gamma", "(0,200]"}, {"digamma", "(0,200]"}, {"gamma", "[-200,200]"},
                      {"erf_inv", "[-1,1]"}, {"hyper", "N<=100000"}};
    for (String[] r : rnd) { out.add(cmRandomDigest(r[0], r[1])); System.out.println(out.get(out.size() - 1)); }
    out.add(cmGrid1("log_gamma", 64, 1, 6400));
    out.add(cmGrid1("digamma", 64, 1, 6400));
    out.add(cmGrid1("log_gamma1p", 1024, -512, 1536));
    out.add(cmGrid1("gamma", 256, -51200, 51200));
    out.add(cmGrid1("erf", 256, -1792, 1792));
    out.add(cmGrid1("erfc", 256, -1792, 1792));
    out.add(cmGrid1("erf_inv", 4096, -4095, 4095));
    // a = 200 i / 60, x = 200 j / 60 for i, j in 1..=60, a outer.
    for (String fn : new String[]{"regularized_gamma_p", "regularized_gamma_q"}) {
        var f = new Fnv64();
        for (int i = 1; i <= 60; i++) for (int j = 1; j <= 60; j++) f.f64(cm2(fn, 200.0 * i / 60.0, 200.0 * j / 60.0));
        out.add(fn + "\t200i/60,200j/60:1..60\t3600\t" + hexL(f.finish()));
    }
    {
        var f = new Fnv64();
        int count = 0;
        for (int n = 0; n <= 2000; n += 7) for (int k = 0; k <= n; k += 13) { f.f64(CombinatoricsUtils.binomialCoefficientLog(n, k)); count++; }
        out.add("binomial_coefficient_log\tn:0..2000/7,k:0..n/13\t" + count + "\t" + hexL(f.finish()));
    }
    {
        var f = new Fnv64();
        long count = 0;
        for (int N = 1; N <= 200; N++)
            for (int m = 0; m <= N; m++)
                for (int n = 0; n <= N; n += 5) {
                    var d = new HypergeometricDistribution(N, m, n);
                    for (int x = -1; x <= n + 1; x++) { f.f64(d.logProbability(x)); count++; }
                }
        out.add("hyper\tN:1..200,m:0..N,n:0..N/5,x:-1..n+1\t" + count + "\t" + hexL(f.finish()));
    }
    out.add(cmGridNormal("normal_cdf", 128, -5760, 5760));
    out.add(cmGridNormal("normal_inv", 8192, 0, 8192));
    Files.write(Paths.get(OUT_DIR + "commons_math_digests.tsv"), out);
    out.forEach(System.out::println);
}

// Check mode: lines "fn\tin1\t[in2]\trust_out" from the Rust dump; prints the first mismatch.
void checkJmathDump(String path) throws Exception {
    var lines = Files.readAllLines(Paths.get(path));
    for (int i = 0; i < lines.size(); i++) {
        String[] p = lines.get(i).split("\t");
        String fn = p[0];
        double x = Double.longBitsToDouble(Long.parseUnsignedLong(p[1], 16));
        String java;
        if (fn.equals("round")) java = hexL(Math.round(x));
        else if (p.length == 4) java = hex(jm2(fn, x, Double.longBitsToDouble(Long.parseUnsignedLong(p[2], 16))));
        else java = hex(jm1(fn, x));
        String rust = p[p.length - 1];
        boolean same = java.equals(rust) || (!fn.equals("round")
            && Double.isNaN(Double.longBitsToDouble(Long.parseUnsignedLong(java, 16)))
            && Double.isNaN(Double.longBitsToDouble(Long.parseUnsignedLong(rust, 16))));
        if (!same) { System.out.println("first mismatch: index " + i + ": " + lines.get(i) + " java=" + java); return; }
    }
    System.out.println("no mismatch in " + lines.size() + " lines");
}

// ---------------------------------------------------------------------------------------------
// Task 4: hash_order (java.util.HashMap iteration order, Arrays/Double hashCode)
// Needs -R--add-opens=java.base/java.util=ALL-UNNAMED (reflection on HashMap.table to detect
// treeified bins; JDK 17 HashMap$TreeNode).
// ---------------------------------------------------------------------------------------------
record HK(int id, int hash) {
    public boolean equals(Object o) { return o instanceof HK k && k.id == id; }
    public int hashCode() { return hash; }
}

boolean hmHasTree(HashMap<?, ?> m) throws Exception {
    var f = HashMap.class.getDeclaredField("table");
    f.setAccessible(true);
    Object[] t = (Object[]) f.get(m);
    if (t == null) return false;
    for (Object o : t) if (o != null && o.getClass().getName().equals("java.util.HashMap$TreeNode")) return true;
    return false;
}

// ops: comma separated "+id:hash" / "-id:hash"; cap < 0 means new HashMap<>(). Returns "TREE" if a
// bin was ever treeified (checked after every operation), else the keySet ids joined by ",".
String hmRun(int cap, String ops) throws Exception {
    var m = cap < 0 ? new HashMap<HK, Integer>() : new HashMap<HK, Integer>(cap);
    if (!ops.isEmpty()) {
        for (String op : ops.split(",")) {
            String[] p = op.substring(1).split(":");
            var k = new HK(Integer.parseInt(p[0]), Integer.parseInt(p[1]));
            if (op.charAt(0) == '+') m.put(k, 0); else m.remove(k);
            if (hmHasTree(m)) return "TREE";
        }
    }
    var sb = new StringBuilder();
    for (HK k : m.keySet()) { if (sb.length() > 0) sb.append(','); sb.append(k.id()); }
    return sb.toString();
}

int hmRem(XorShift64 g, int bound) { return (int) Long.remainderUnsigned(g.nextLong(), bound); }

// Random case: returns {cap, ops}. Rust twin: tests/hash_order.rs gen_case (same draw order).
Object[] hmGenCase(XorShift64 g, int maxN) {
    int[] caps = {-1, 0, 1, 3, 16, 17, 100};
    int cap = caps[hmRem(g, 7)];
    int n = 1 + hmRem(g, maxN);
    int mode = hmRem(g, 3);
    var ids = new ArrayList<int[]>();
    var ops = new StringBuilder();
    int nextId = 0;
    for (int step = 0; step < n; step++) {
        int op = hmRem(g, 10);
        String o;
        if (op == 6 && !ids.isEmpty()) {
            int[] e = ids.get(hmRem(g, ids.size()));
            o = "+" + e[0] + ":" + e[1];
        } else if ((op == 7 || op == 8) && !ids.isEmpty()) {
            int[] e = ids.get(hmRem(g, ids.size()));
            o = "-" + e[0] + ":" + e[1];
        } else {
            int h = mode == 0 ? (int) g.nextLong() : mode == 1 ? hmRem(g, 64) : hmRem(g, 1000) << 16;
            int id = nextId++;
            ids.add(new int[]{id, h});
            o = "+" + id + ":" + h;
        }
        if (ops.length() > 0) ops.append(',');
        ops.append(o);
    }
    return new Object[]{cap, ops.toString()};
}

String hmLine(int cap, String ops) throws Exception {
    return (cap < 0 ? "-" : String.valueOf(cap)) + "\t" + ops + "\t" + hmRun(cap, ops);
}

void writeHashOrder() throws Exception {
    var out = new ArrayList<String>();
    // Sample of random cases (<= 30 operations), all caps and hash modes.
    var gs = new XorShift64(0x1234_5678_9ABC_DEF1L);
    for (int i = 0; i < 100; i++) { var c = hmGenCase(gs, 30); out.add(hmLine((Integer) c[0], (String) c[1])); }
    // Crafted collisions: k keys sharing the low s bits (hash = (j << s) | 3), after `fill`
    // distinct filler keys that grow the table to 16 (0), 32 (13), 64 (25), 128 (49).
    for (int fill : new int[]{0, 13, 25, 49})
        for (int s : new int[]{4, 5, 6, 7, 8})
            for (int k : new int[]{8, 9, 10, 12}) {
                var ops = new StringBuilder();
                for (int i = 0; i < fill; i++) { if (i > 0) ops.append(','); ops.append("+").append(1000 + i).append(":").append(i * 7 + 1); }
                for (int j = 0; j < k; j++) {
                    if (ops.length() > 0) ops.append(',');
                    ops.append("+").append(j).append(":").append((j << s) | 3);
                }
                out.add(hmLine(-1, ops.toString()));
            }
    // Crafted with explicit initial capacities, plus remove-then-insert and re-insert tails.
    for (int cap : new int[]{0, 1, 3, 16, 17, 64, 100, 128})
        for (int k : new int[]{9, 10}) {
            var ops = new StringBuilder();
            for (int j = 0; j < k; j++) { if (j > 0) ops.append(','); ops.append("+").append(j).append(":").append((j << 7) | 5); }
            out.add(hmLine(cap, ops.toString()));
            out.add(hmLine(cap, ops + ",-2:" + ((2 << 7) | 5) + ",-5:" + ((5 << 7) | 5) + ",+50:" + ((2 << 7) | 5) + ",+3:" + ((3 << 7) | 5)));
        }
    // Spreader (high bits) check.
    for (int h : new int[]{0, 1, 65535, 65536, -1, Integer.MIN_VALUE, Integer.MAX_VALUE, 0x10000, 0x7fff0001, -65536}) {
        out.add(hmLine(-1, "+0:" + h + ",+1:" + (h ^ 0x10000) + ",+2:" + (h >>> 16) + ",+3:" + h));
    }
    Files.write(Paths.get(OUT_DIR + "hash_order.tsv"), out);
    System.out.println("hash_order.tsv lines: " + out.size());

    // Digest over 3000 random cases (<= 200 operations).
    var g = new XorShift64(SEED);
    var f = new Fnv64();
    int trees = 0;
    for (int i = 0; i < 3000; i++) {
        var c = hmGenCase(g, 200);
        String r = hmRun((Integer) c[0], (String) c[1]);
        if (r.equals("TREE")) { trees++; f.i64(-2); }
        else { if (!r.isEmpty()) for (String id : r.split(",")) f.i64(Long.parseLong(id)); f.i64(-1); }
    }
    var d = new ArrayList<String>();
    d.add("hash_order\t3000\t" + trees + "\t" + hexL(f.finish()));
    Files.write(Paths.get(OUT_DIR + "hash_order_digest.tsv"), d);
    System.out.println(d.get(0));

    // arrays_hash_code.tsv: explicit sample, Double.hashCode of the specials, digest of 2000 arrays.
    var a = new ArrayList<String>();
    var ga = new XorShift64(0xABCDEF0123456789L);
    for (int i = 0; i < 100; i++) {
        byte[] b = new byte[i % 41];
        for (int j = 0; j < b.length; j++) b[j] = (byte) ga.nextLong();
        var sb = new StringBuilder();
        for (byte x : b) sb.append(String.format("%02x", x & 0xff));
        a.add("arr\t" + sb + "\t" + Arrays.hashCode(b));
    }
    for (double x : specialDoubles()) a.add("double\t" + hex(x) + "\t" + Double.hashCode(x));
    var g2 = new XorShift64(SEED);
    var f2 = new Fnv64();
    for (int i = 0; i < 2000; i++) {
        byte[] b = new byte[hmRem(g2, 401)];
        for (int j = 0; j < b.length; j++) b[j] = (byte) g2.nextLong();
        f2.i64(Arrays.hashCode(b));
    }
    a.add("digest\t2000\t" + hexL(f2.finish()));
    Files.write(Paths.get(OUT_DIR + "arrays_hash_code.tsv"), a);
    System.out.println("arrays_hash_code.tsv lines: " + a.size());
}

// ---------------------------------------------------------------------------------------------
// Task 5: jformat (Double.toString, String.format %.Nf/%.Ne, htsjdk 4.2.0 VCFEncoder numbers)
// ---------------------------------------------------------------------------------------------
// One row per value, 7 columns: v_hex, Double.toString, %.2f, %.3f, %.3e (all Locale.US),
// VCFEncoder.formatVCFDouble (public static) and VCFEncoder.formatQualValue (private static, by
// reflection). jformat_values.tsv: explicit rows for the categories specials, literals, bigties, pow10
// (1e-25..1e25 and their nextDown/nextUp), a 5000-row stride sample of ties (index i*119), the
// first 4000 of raw and the first 5000 of annot (raw rows of large |v| carry %.2f/%.3f strings of up
// to 312 characters; 5000 raw rows would put the file over the 2.5 MB task budget). jformat_digests.tsv: "category\tcount\tdigest", Fnv64 over all
// seven strings (str) of every value of the category, in order. Rust twin: tests/jformat.rs.
java.lang.reflect.Method JF_QUAL = null;

String[] jfRow(double v) throws Exception {
    if (JF_QUAL == null) {
        JF_QUAL = htsjdk.variant.vcf.VCFEncoder.class.getDeclaredMethod("formatQualValue", double.class);
        JF_QUAL.setAccessible(true);
    }
    return new String[]{hex(v), Double.toString(v), String.format(Locale.US, "%.2f", v),
        String.format(Locale.US, "%.3f", v), String.format(Locale.US, "%.3e", v),
        htsjdk.variant.vcf.VCFEncoder.formatVCFDouble(v), (String) JF_QUAL.invoke(null, v)};
}

double[] jfLiterals() {
    return new double[]{9.995, 99.995, 0.9995, 9.9995e-5, 0.0099999, 0.01, 1.0 - 0x1.0p-53, 1e-20,
        Math.nextDown(1e-20), -1e-20, 1.005, -0.0, 30.0, 0.005, 0.0005, 0.995, -0.005, -9.995, 1e-21,
        -1e-21, 2.675, 0.125, 1e7, 1e-3, 100000.0, 0.1, 0.2, 0.3};
}

// Values on the big-number path (|v| >= ~1e26) where the stopping test meets
// B + M == 10*S exactly (v + ulp/2 is a multiple of 10^e), so "high" depends on the big-number
// path's non-strict test versus the long path's strict one. Found by search; and the negation of
// the first.
double[] jfBigTies() {
    long[] bits = {0x456000000061f086L, 0x4560000006340e40L, 0x4560000031dbed33L, 0x456000010c2347f2L,
        0x45600003e3bbcbc4L, 0x4560001934b3a86bL, 0x45600060429887edL, 0x45600326cd894301L,
        0x4560069efb362cdaL, 0x456017f7df96be17L, 0x47b52d02c7e14af6L, 0x47bda56a4b0835bfL,
        0xc56000000061f086L};
    double[] a = new double[bits.length];
    for (int i = 0; i < bits.length; i++) a[i] = Double.longBitsToDouble(bits[i]);
    return a;
}

double[] jfPow10() {
    double[] a = new double[51 * 3];
    for (int k = -25; k <= 25; k++) {
        double d = Double.parseDouble("1e" + k);
        int i = 3 * (k + 25);
        a[i] = Math.nextDown(d); a[i + 1] = d; a[i + 2] = Math.nextUp(d);
    }
    return a;
}

int JF_TIES = 600_006; // k in 0..=100_000, six values per k
// Tie j: k = j / 6; a = k/1000 + 0.0005, b = k/100 + 0.005; j % 6 picks a, nextUp(a), nextDown(a),
// b, nextUp(b), nextDown(b).
double jfTie(int j) {
    int k = j / 6;
    double a = k / 1000.0 + 0.0005, b = k / 100.0 + 0.005;
    switch (j % 6) {
        case 0: return a;
        case 1: return Math.nextUp(a);
        case 2: return Math.nextDown(a);
        case 3: return b;
        case 4: return Math.nextUp(b);
        default: return Math.nextDown(b);
    }
}

// Annotation ranges (QUAL, QD, FS, SOR, MQ, AF, rank sums, ExcessHet); value i uses range i % 8:
// lo + u01(next) * (hi - lo). Both raw and annot restart XorShift64 at SEED.
double[][] JF_RANGES = {{0, 100000}, {0, 40}, {0, 300}, {0, 20}, {0, 70}, {0, 1}, {-20, 20}, {0, 200}};
double jfAnnot(int i, XorShift64 g) {
    double[] r = JF_RANGES[i % 8];
    return r[0] + u01(g.nextLong()) * (r[1] - r[0]);
}

void jfFold(Fnv64 f, String[] row) { for (String s : row) f.str(s); }
String jfDigestLine(String cat, int n, Fnv64 f) { return cat + "\t" + n + "\t" + hexL(f.finish()); }

void writeJformat() throws Exception {
    var out = new ArrayList<String>();
    var dig = new ArrayList<String>();
    out.add("v_hex\tDouble.toString\t%.2f\t%.3f\t%.3e\tformatVCFDouble\tformatQualValue");
    String[] catNames = {"specials", "literals", "bigties", "pow10"};
    double[][] cats = {specialDoubles(), jfLiterals(), jfBigTies(), jfPow10()};
    for (int c = 0; c < cats.length; c++) {
        var f = new Fnv64();
        for (double v : cats[c]) { String[] row = jfRow(v); out.add(String.join("\t", row)); jfFold(f, row); }
        dig.add(jfDigestLine(catNames[c], cats[c].length, f));
    }
    var ft = new Fnv64();
    for (int j = 0; j < JF_TIES; j++) {
        String[] row = jfRow(jfTie(j));
        if (j % 119 == 0 && j / 119 < 5000) out.add(String.join("\t", row));
        jfFold(ft, row);
    }
    dig.add(jfDigestLine("ties", JF_TIES, ft));
    var gr = new XorShift64(SEED);
    var fr = new Fnv64();
    for (int i = 0; i < DIGEST_N; i++) {
        String[] row = jfRow(Double.longBitsToDouble(gr.nextLong()));
        if (i < 4000) out.add(String.join("\t", row));
        jfFold(fr, row);
        if (i + 1 == 50_000) dig.add(jfDigestLine("raw", 50_000, fr));
    }
    dig.add(jfDigestLine("raw", DIGEST_N, fr));
    var ga = new XorShift64(SEED);
    var fa = new Fnv64();
    for (int i = 0; i < DIGEST_N; i++) {
        String[] row = jfRow(jfAnnot(i, ga));
        if (i < 5000) out.add(String.join("\t", row));
        jfFold(fa, row);
        if (i + 1 == 50_000) dig.add(jfDigestLine("annot", 50_000, fa));
    }
    dig.add(jfDigestLine("annot", DIGEST_N, fa));
    Files.write(Paths.get(OUT_DIR + "jformat_values.tsv"), out);
    Files.write(Paths.get(OUT_DIR + "jformat_digests.tsv"), dig);
    System.out.println("jformat_values.tsv lines: " + out.size());
    dig.forEach(System.out::println);
}

// ---------------------------------------------------------------------------------------------
// Plan 1b Task 6: jformat precision pins (%.0f, %.1f, %.4f, %.6f; ExcessHet prints %.4f)
// ---------------------------------------------------------------------------------------------
// jformat_precision_digests.tsv: "category\tconversion\tcount\tdigest", Fnv64 over the one string
// String.format(Locale.US, conversion, v) (str) of every value of the category, in order. Categories
// and generators are those of the jformat section: specials, literals, bigties, pow10, ties (all
// 600006), annot (first 50000 and all 1000000). Rust twin: tests/jformat.rs.
String[] JF_PRECISIONS = {"%.0f", "%.1f", "%.4f", "%.6f"};

void writeJformatPrecision() throws Exception {
    var dig = new ArrayList<String>();
    String[] catNames = {"specials", "literals", "bigties", "pow10"};
    double[][] cats = {specialDoubles(), jfLiterals(), jfBigTies(), jfPow10()};
    for (String conv : JF_PRECISIONS) {
        for (int c = 0; c < cats.length; c++) {
            var f = new Fnv64();
            for (double v : cats[c]) f.str(String.format(Locale.US, conv, v));
            dig.add(catNames[c] + "\t" + conv + "\t" + cats[c].length + "\t" + hexL(f.finish()));
        }
        var ft = new Fnv64();
        for (int j = 0; j < JF_TIES; j++) ft.str(String.format(Locale.US, conv, jfTie(j)));
        dig.add("ties\t" + conv + "\t" + JF_TIES + "\t" + hexL(ft.finish()));
        var ga = new XorShift64(SEED);
        var fa = new Fnv64();
        for (int i = 0; i < DIGEST_N; i++) {
            fa.str(String.format(Locale.US, conv, jfAnnot(i, ga)));
            if (i + 1 == 50_000) dig.add("annot\t" + conv + "\t50000\t" + hexL(fa.finish()));
        }
        dig.add("annot\t" + conv + "\t" + DIGEST_N + "\t" + hexL(fa.finish()));
    }
    Files.write(Paths.get(OUT_DIR + "jformat_precision_digests.tsv"), dig);
    System.out.println("jformat_precision_digests.tsv lines: " + dig.size());
}

// ---------------------------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------------------------
String JMATH_CHECK = System.getProperty("jmath.check");
String JMATH_MATHDIGESTS = System.getProperty("jmath.mathdigests");
if (JMATH_CHECK != null) {
    checkJmathDump(JMATH_CHECK);
} else if (JMATH_MATHDIGESTS != null) {
    writeJmathMathDigests(Paths.get(JMATH_MATHDIGESTS));
} else {
    Files.createDirectories(Paths.get(OUT_DIR));
    writeJmathSpecials();
    writeJmathDigests();
    writeJmathMathDigests(Paths.get(OUT_DIR + "jmath_math_digests.tsv"));
    writeRandom();
    writeCommonsMathValues();
    writeCommonsMathDigests();
    writeHashOrder();
    writeJformat();
    writeJformatPrecision();
}
/exit
