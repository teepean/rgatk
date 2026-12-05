// Generates the HaplotypeCaller numeric-helper fixtures for crates/rgatk-hc (tests/data/gatk_math*.tsv)
// by calling the real GATK 4.6.2.0 / htsjdk static methods from the GATK local jar, and the locus
// pileup / isActive fixture (tests/data/pileup_activity.tsv, section "pileup activity" below). Run
// from the repo root:
//   jshell -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-fixtures.jsh
//
// Outputs (Rust side: crates/rgatk-hc/tests/gatk_math.rs):
//   gatk_math_values.tsv   explicit cases, one per line: <section>\t<inputs...>\t<output>; doubles are raw
//                          bits as 16 hex digits, vectors comma-separated, "EXC" where GATK throws.
//   gatk_math_digests.tsv  <section>\t<count>\t<FNV-1a 64 hex> over generated inputs; the generators
//                          below have Rust twins in tests/gatk_math.rs (same draw order).
//
// XorShift64, Fnv64, u01 are copies of the helpers in scripts/oracle/java-fixtures-hc.jsh (Rust twins
// in crates/rgatk-hc/tests/common/mod.rs).
import java.nio.file.*;
import java.util.*;
import org.broadinstitute.hellbender.utils.MathUtils;
import org.broadinstitute.hellbender.utils.QualityUtils;
import org.broadinstitute.hellbender.tools.walkers.genotyper.GenotypeCalculationArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.genotyper.afcalc.AlleleFrequencyCalculator;
import htsjdk.variant.variantcontext.GenotypeLikelihoods;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.engine.AlignmentContext;
import org.broadinstitute.hellbender.engine.FeatureContext;
import org.broadinstitute.hellbender.engine.ReferenceContext;
import org.broadinstitute.hellbender.engine.ReferenceDataSource;
import org.broadinstitute.hellbender.engine.spark.AssemblyRegionArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.annotator.VariantAnnotatorEngine;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerArgumentCollection;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.HaplotypeCallerEngine;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;
import org.broadinstitute.hellbender.utils.downsampling.DownsamplingMethod;
import org.broadinstitute.hellbender.utils.fasta.CachingIndexedFastaSequenceFile;
import org.broadinstitute.hellbender.utils.iterators.IntervalLocusIterator;
import org.broadinstitute.hellbender.utils.locusiterator.IntervalAlignmentContextIterator;
import org.broadinstitute.hellbender.utils.locusiterator.LocusIteratorByState;
import org.broadinstitute.hellbender.utils.pileup.PileupElement;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.read.ReadUtils;
import org.broadinstitute.hellbender.utils.read.SAMRecordToGATKReadAdapter;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L;

// xorshift64 (Marsaglia 13/7/17), the shared input generator.
class XorShift64 {
    long s;
    XorShift64(long seed) { s = seed; }
    long nextLong() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
}

// FNV-1a 64, the shared output digest.
class Fnv64 {
    long h = 0xcbf29ce484222325L;
    void i64(long v) { for (int i = 0; i < 8; i++) { h ^= (v >>> (8 * i)) & 0xff; h *= 0x100000001b3L; } }
    void f64(double v) { i64(Double.isNaN(v) ? 0x7ff8000000000000L : Double.doubleToRawLongBits(v)); }
    long finish() { return h; }
}

double u01(long u) { return (u >>> 11) * 0x1.0p-53; }
String hex(double d) { return String.format("%016x", Double.doubleToRawLongBits(d)); }
String hexL(long v) { return String.format("%016x", v); }
String hexV(double[] v) { var sb = new StringBuilder(); for (int i = 0; i < v.length; i++) { if (i > 0) sb.append(','); sb.append(hex(v[i])); } return sb.toString(); }
String intV(int[] v) { var sb = new StringBuilder(); for (int i = 0; i < v.length; i++) { if (i > 0) sb.append(','); sb.append(v[i]); } return sb.toString(); }

// Exceptions fold into digests as this marker (no generated digest input is expected to throw).
long EXC_BITS = 0x4558430000000000L;

AlleleFrequencyCalculator AFC = AlleleFrequencyCalculator.makeCalculator(new GenotypeCalculationArgumentCollection());

String post(double[] gls) {
    try { return hex(AFC.calculateSingleSampleBiallelicNonRefPosterior(gls.clone(), true)); }
    catch (IllegalArgumentException e) { return "EXC"; }
}

// ---------------------------------------------------------------------------------------------
// Generators (Rust twins in crates/rgatk-hc/tests/gatk_math.rs)
// ---------------------------------------------------------------------------------------------

// approximateLog10SumLog10 pair; the category is the top 3 bits of the first draw.
double[] logSumPair(XorShift64 g) {
    int cat = (int) (g.nextLong() >>> 61);
    double a, b;
    switch (cat) {
        case 0: a = -u01(g.nextLong()) * 30.0; b = -u01(g.nextLong()) * 30.0; break;
        case 1: a = -u01(g.nextLong()) * 1000.0; b = -u01(g.nextLong()) * 1000.0; break;
        case 2: a = -u01(g.nextLong()) * 100.0; b = a; break;
        case 3: { // differences around MAX_TOLERANCE = 8.0
            a = -u01(g.nextLong()) * 100.0;
            double d = 8.0 + (u01(g.nextLong()) - 0.5) * 0x1.0p-10;
            b = a - d;
            break;
        }
        case 4: { // differences near table-step rounding boundaries (k + 0.5) * 1e-4, k in 0..=80000, +-2 ulps
            a = -(double) (g.nextLong() >>> 60);
            int k = (int) (u01(g.nextLong()) * 80001.0);
            int j = (int) (g.nextLong() >>> 62) - 2;
            double d = Double.longBitsToDouble(Double.doubleToRawLongBits((k + 0.5) * 1e-4) + j);
            b = a - d;
            break;
        }
        case 5: { // infinities
            int sub = (int) (g.nextLong() >>> 62);
            double r = -u01(g.nextLong()) * 100.0;
            if (sub == 0) { a = Double.NEGATIVE_INFINITY; b = r; }
            else if (sub == 1) { a = r; b = Double.NEGATIVE_INFINITY; }
            else if (sub == 2) { a = Double.NEGATIVE_INFINITY; b = Double.NEGATIVE_INFINITY; }
            else { a = Double.POSITIVE_INFINITY; b = r; }
            break;
        }
        case 6: a = Double.longBitsToDouble(g.nextLong()); b = Double.longBitsToDouble(g.nextLong()); break;
        default: a = -(double) (g.nextLong() >>> 54) / 10.0; b = -(double) (g.nextLong() >>> 54) / 10.0; break;
    }
    return new double[]{a, b};
}

// normalDistribution (mean, sd, x); even i: band-pass-like integer mean/x, odd i: general.
double[] normalTriple(XorShift64 g, int i) {
    if ((i & 1) == 0) {
        int fs = (int) (g.nextLong() >>> 58);              // 0..63
        double sigma = u01(g.nextLong()) * 50.0 + 0.5;
        int x = (int) (g.nextLong() >>> 57);               // 0..127
        return new double[]{fs, sigma, x};
    }
    double mean = (u01(g.nextLong()) - 0.5) * 2000.0;
    double sd = u01(g.nextLong()) * 100.0;
    double x = mean + (u01(g.nextLong()) - 0.5) * sd * 20.0;
    return new double[]{mean, sd, x};
}

// RunningAverage observation sequence: length 1..64; integers 0..31 (soft-clip counts) or doubles.
double[] runningSeq(XorShift64 g) {
    int len = 1 + (int) (g.nextLong() >>> 58);
    boolean ints = (g.nextLong() >>> 63) == 0;
    double[] v = new double[len];
    for (int i = 0; i < len; i++) v[i] = ints ? (double) (g.nextLong() >>> 59) : (u01(g.nextLong()) - 0.5) * 1e6;
    return v;
}

// Genotype log10 likelihoods for ploidy p (p + 1 entries); mode = top 2 bits of the first draw.
double[] glVector(XorShift64 g, int p) {
    int mode = (int) (g.nextLong() >>> 62);
    double[] v = new double[p + 1];
    for (int n = 0; n <= p; n++) {
        switch (mode) {
            case 0: v[n] = -u01(g.nextLong()) * 4.0; break;
            case 1: v[n] = -u01(g.nextLong()) * 1000.0; break;
            case 2: v[n] = (double) (g.nextLong() >>> 56) / -10.0; break;   // from PLs 0..255
            default: {
                long u = g.nextLong();
                v[n] = (u >>> 62) == 0 ? Double.NEGATIVE_INFINITY : -u01(g.nextLong()) * 50.0;
            }
        }
    }
    return v;
}

// GL vector for the PL round trip: length 1..10, entries by a per-entry mode.
double[] plGlVector(XorShift64 g) {
    int len = 1 + (int) Long.remainderUnsigned(g.nextLong() >>> 32, 10);
    double[] v = new double[len];
    for (int i = 0; i < len; i++) {
        int mode = (int) (g.nextLong() >>> 62);
        switch (mode) {
            case 0: v[i] = -u01(g.nextLong()) * 100.0; break;
            case 1: v[i] = -u01(g.nextLong()) * 1e9; break;
            case 2: v[i] = Double.longBitsToDouble(g.nextLong()); break;
            default: v[i] = Double.NEGATIVE_INFINITY;
        }
    }
    return v;
}

// ---------------------------------------------------------------------------------------------
// Explicit values
// ---------------------------------------------------------------------------------------------
double[] LS_SPECIALS() {
    return new double[]{Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, Double.NaN, 0.0, -0.0, -1.0, -8.0,
        Math.nextUp(-8.0), Math.nextDown(-8.0), -7.99995, Math.nextUp(-7.99995), Math.nextDown(-7.99995),
        -0.00005, -0.5, -3.7, -1e300, -Double.MAX_VALUE, Double.MAX_VALUE, Double.MIN_VALUE, -Double.MIN_VALUE, 12.5};
}

void writeValues() throws Exception {
    var out = new ArrayList<String>();
    out.add("LOG10_ONE_THIRD\t" + hex(MathUtils.LOG10_ONE_THIRD));
    var c = Class.forName("org.broadinstitute.hellbender.utils.MathUtils$JacobianLogTable");
    var cf = c.getDeclaredField("cache");
    cf.setAccessible(true);
    double[] cache = (double[]) cf.get(null);
    out.add("jacobianCacheLength\t" + cache.length);
    var cd = new Fnv64();
    for (double v : cache) cd.f64(v);
    out.add("jacobianCacheDigest\t" + hexL(cd.finish()));
    for (int k : new int[]{0, 1, 2, 3, 10, 100, 1000, 12345, 40000, 79998, 79999, 80000})
        out.add("jacobianCache\t" + k + "\t" + hex(cache[k]));

    for (int q = 0; q <= 255; q++) {
        String r;
        try { r = hex(QualityUtils.qualToProbLog10((byte) q)); } catch (ArrayIndexOutOfBoundsException e) { r = "EXC"; }
        out.add("qualToProbLog10\t" + q + "\t" + r);
    }
    for (int q = 0; q <= 255; q++) out.add("qualToErrorProbLog10\t" + q + "\t" + hex(QualityUtils.qualToErrorProbLog10((byte) q)));

    double[] fr = {0.0, -0.0, 0.5, -0.5, 0.49999999999999994, -0.49999999999999994, 1.5, -1.5, 2.5, -2.5,
        79999.5, Math.nextDown(79999.5), 80000.4, 1e10, -1e10, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY,
        2147483646.5, 2147483647.0, -2147483648.5};
    for (double d : fr) out.add("fastRound\t" + hex(d) + "\t" + MathUtils.fastRound(d));

    double[] sp = LS_SPECIALS();
    for (double a : sp) for (double b : sp)
        out.add("approximateLog10SumLog10\t" + hex(a) + "\t" + hex(b) + "\t" + hex(MathUtils.approximateLog10SumLog10(a, b)));
    for (int k : new int[]{0, 1, 2, 3, 4, 9, 10, 99, 999, 12345, 54321, 79997, 79998, 79999, 80000}) {
        double d0 = (k + 0.5) * 1e-4;
        for (double d : new double[]{d0, Math.nextUp(d0), Math.nextDown(d0), k * 1e-4})
            for (double base : new double[]{0.0, -3.7, -250.0}) {
                double a = base - d;
                out.add("approximateLog10SumLog10\t" + hex(a) + "\t" + hex(base) + "\t" + hex(MathUtils.approximateLog10SumLog10(a, base)));
            }
    }
    var g = new XorShift64(SEED);
    for (int i = 0; i < 1000; i++) {
        double[] p = logSumPair(g);
        out.add("approximateLog10SumLog10\t" + hex(p[0]) + "\t" + hex(p[1]) + "\t" + hex(MathUtils.approximateLog10SumLog10(p[0], p[1])));
    }

    for (int i = 0; i <= 100; i++)
        out.add("normalDistribution\t" + hex(50.0) + "\t" + hex(17.0) + "\t" + hex(i) + "\t" + hex(MathUtils.normalDistribution(50, 17.0, i)));
    double[][] nd = {{0, 1, 0}, {0, 1, 1}, {0, 1, -40}, {0, 1, 40}, {0, 0, 0}, {0, 0, 1}, {3, 1e-300, 3}, {-0.0, 2.5, 0.0}, {1e300, 1e300, -1e300}};
    for (double[] t : nd)
        out.add("normalDistribution\t" + hex(t[0]) + "\t" + hex(t[1]) + "\t" + hex(t[2]) + "\t" + hex(MathUtils.normalDistribution(t[0], t[1], t[2])));
    for (double[] t : new double[][]{{0, -1, 0}, {Double.NaN, 1, 0}, {0, Double.POSITIVE_INFINITY, 0}, {0, 1, Double.NEGATIVE_INFINITY}}) {
        String r;
        try { r = hex(MathUtils.normalDistribution(t[0], t[1], t[2])); } catch (IllegalArgumentException e) { r = "EXC"; }
        out.add("normalDistribution\t" + hex(t[0]) + "\t" + hex(t[1]) + "\t" + hex(t[2]) + "\t" + r);
    }

    // RunningAverage: each line is the observation sequence and the mean after each add.
    double[][] seqs = {{0}, {1, 2, 3, 4}, {0, 0, 7, 0, 0, 0, 31}, {0.1, 0.2, 0.3}, {1e308, 1e308, -1e308}, {5, 5, 5, 5, 5, 5, 5, 6}};
    for (double[] s : seqs) {
        var ra = new MathUtils.RunningAverage();
        double[] m = new double[s.length];
        for (int i = 0; i < s.length; i++) { ra.add(s[i]); m[i] = ra.mean(); }
        out.add("RunningAverage\t" + hexV(s) + "\t" + hexV(m));
    }
    out.add("RunningAverage\t\t" + hex(new MathUtils.RunningAverage().mean()));

    double NI = Double.NEGATIVE_INFINITY;
    double[][] bp = {{0, 0}, {-1, 0}, {0, -1}, {-1, 0, -1}, {-1, -1, 0}, {0, 0, 0}, {-0.0, 0.0, -0.0}, {-5, -0.1, -0.2, -9},
        {NI, 0, NI}, {NI, NI, 0}, {NI, NI, NI}, {-300, 0, -300, -300, -300}, {-1, 0, Double.NaN},
        {-1, Double.POSITIVE_INFINITY, Double.POSITIVE_INFINITY}, {-0.001, 0, -0.001}, {-2.5, -0.5, -12.0}};
    for (double[] v : bp) out.add("biallelic\t" + (v.length - 1) + "\t" + hexV(v) + "\t" + post(v));
    for (int p = 1; p <= 4; p++) {
        var gg = new XorShift64(SEED + p);
        for (int i = 0; i < 250; i++) { double[] v = glVector(gg, p); out.add("biallelic\t" + p + "\t" + hexV(v) + "\t" + post(v)); }
    }

    double[][] pl = {{0}, {-0.0}, {-1, 0, -2}, {-0.05, -0.15, -0.25, -0.35}, {0.05, -0.05, 0}, {-1e9, 0}, {-3e8, 0},
        {NI, 0, NI}, {NI, NI}, {Double.NaN, 0}, {Double.POSITIVE_INFINITY, 0}, {-214748364.7, 0}, {-214748364.75, 0},
        {-214748364.8, 0}, {Double.MAX_VALUE, -Double.MAX_VALUE}, {1e-320, 0}};
    for (double[] v : pl) out.add("pls\t" + hexV(v) + "\t" + intV(GenotypeLikelihoods.fromLog10Likelihoods(v.clone()).getAsPLs()));
    int[][] gl = {{0}, {0, 10, 20}, {1, 3, 7}, {-5, 5}, {Integer.MAX_VALUE, Integer.MIN_VALUE}, {123456789, 0, 99}};
    for (int[] v : gl) out.add("gls\t" + intV(v) + "\t" + hexV(GenotypeLikelihoods.fromPLs(v.clone()).getAsVector()));

    Files.write(Paths.get(OUT_DIR + "gatk_math_values.tsv"), out);
    System.out.println("gatk_math_values.tsv lines: " + out.size());
}

// ---------------------------------------------------------------------------------------------
// Digests
// ---------------------------------------------------------------------------------------------
void writeDigests() throws Exception {
    var out = new ArrayList<String>();
    {
        int n = 200_000;
        var g = new XorShift64(SEED);
        var f = new Fnv64();
        for (int i = 0; i < n; i++) { double[] p = logSumPair(g); f.f64(MathUtils.approximateLog10SumLog10(p[0], p[1])); }
        out.add("approximateLog10SumLog10\t" + n + "\t" + hexL(f.finish()));
    }
    {
        int n = 100_000;
        var g = new XorShift64(SEED);
        var f = new Fnv64();
        for (int i = 0; i < n; i++) { double[] t = normalTriple(g, i); f.f64(MathUtils.normalDistribution(t[0], t[1], t[2])); }
        out.add("normalDistribution\t" + n + "\t" + hexL(f.finish()));
    }
    {
        int n = 20_000;
        var g = new XorShift64(SEED);
        var f = new Fnv64();
        for (int i = 0; i < n; i++) {
            double[] s = runningSeq(g);
            var ra = new MathUtils.RunningAverage();
            for (double o : s) { ra.add(o); f.f64(ra.mean()); }
            f.i64(ra.observationCount());
        }
        out.add("RunningAverage\t" + n + "\t" + hexL(f.finish()));
    }
    for (int p = 1; p <= 4; p++) {
        int n = 50_000;
        var g = new XorShift64(SEED + 100 + p);
        var f = new Fnv64();
        for (int i = 0; i < n; i++) {
            double[] v = glVector(g, p);
            try { f.f64(AFC.calculateSingleSampleBiallelicNonRefPosterior(v, true)); }
            catch (IllegalArgumentException e) { f.i64(EXC_BITS); }
        }
        out.add("biallelic" + p + "\t" + n + "\t" + hexL(f.finish()));
    }
    {
        int n = 100_000;
        var g = new XorShift64(SEED);
        var f = new Fnv64();
        for (int i = 0; i < n; i++) {
            double[] v = plGlVector(g);
            int[] pls = GenotypeLikelihoods.fromLog10Likelihoods(v).getAsPLs();
            for (int x : pls) f.i64(x);
            for (double d : GenotypeLikelihoods.fromPLs(pls).getAsVector()) f.f64(d);
        }
        out.add("plRoundTrip\t" + n + "\t" + hexL(f.finish()));
    }
    {
        int n = 100_000;
        var g = new XorShift64(SEED);
        var f = new Fnv64();
        for (int i = 0; i < n; i++) f.f64(GenotypeLikelihoods.fromPLs(new int[]{(int) g.nextLong()}).getAsVector()[0]);
        out.add("glsFromPls\t" + n + "\t" + hexL(f.finish()));
    }
    Files.write(Paths.get(OUT_DIR + "gatk_math_digests.tsv"), out);
    out.forEach(System.out::println);
}


// ---------------------------------------------------------------------------------------------
// Pileup activity (Rust side: crates/rgatk-hc/tests/activity.rs)
//
// The engine path of AssemblyRegionIterator (AssemblyRegionIterator.java:93-97, 130-144):
// LocusIteratorByState(reads, DownsamplingMethod.NONE, samples, header, includeDeletions=true)
// inside IntervalAlignmentContextIterator over the unpadded intervals, then the real
// HaplotypeCallerEngine.isActive(context, ReferenceContext(locus), FeatureContext) of an engine
// built with default HaplotypeCallerArgumentCollection values except --sample-ploidy (1..4) and,
// for the hand-built reads, --min-base-quality-score.
//
// Output lines (tab-separated):
//   locus  <contig> <pos> <refBase> <elements> <state ploidy 1> .. <state ploidy 4>
//          reads: tests/fixtures/hc/pileup.sam (written by scripts/gen-hc-pileup-fixtures.py), mbq 10
//   hread  <case> <name> <flags> <start> <cigar> <bases> <quals,comma ints> <mateStart> <tlen>
//   hlocus <case> <mbq> <contig> <pos> <refBase> <elements> <state ploidy 1> .. <state ploidy 4>
// <elements>: comma-separated name:offset:base:qual:flags in pileup order, flags the 0/1 string of
// isDeletion isBeforeDeletionStart isAfterDeletionEnd isBeforeInsertion isAfterInsertion
// isNextToSoftClip; base and qual are PileupElement.getBase()/getQual() as unsigned ints; "-" for
// an empty pileup. <state>: isActiveProb hex / result state / result value hex ("-" when null).
// ---------------------------------------------------------------------------------------------
Path FIX = Paths.get("tests/fixtures/hc");
SAMFileHeader PILEUP_HEADER;

String elementsStr(AlignmentContext ctx) {
    var sb = new StringBuilder();
    for (PileupElement p : ctx.getBasePileup()) {
        if (sb.length() > 0) sb.append(',');
        sb.append(p.getRead().getName()).append(':').append(p.getOffset()).append(':')
          .append(p.getBase() & 0xff).append(':').append(p.getQual() & 0xff).append(':')
          .append(p.isDeletion() ? '1' : '0').append(p.isBeforeDeletionStart() ? '1' : '0')
          .append(p.isAfterDeletionEnd() ? '1' : '0').append(p.isBeforeInsertion() ? '1' : '0')
          .append(p.isAfterInsertion() ? '1' : '0').append(p.isNextToSoftClip() ? '1' : '0');
    }
    return sb.length() == 0 ? "-" : sb.toString();
}

String stateStr(ActivityProfileState s) {
    Number v = s.getResultValue();
    return hex(s.isActiveProb()) + "/" + s.getResultState() + "/" + (v == null ? "-" : hex(v.doubleValue()));
}

HaplotypeCallerEngine makeEngine(SAMFileHeader header, int ploidy, int mbq) {
    var hc = new HaplotypeCallerArgumentCollection();
    hc.standardArgs.genotypeArgs.samplePloidy = ploidy;
    hc.minBaseQualityScore = (byte) mbq;
    return new HaplotypeCallerEngine(hc, new AssemblyRegionArgumentCollection(), false, false, header,
        new CachingIndexedFastaSequenceFile(FIX.resolve("ref.fa")),
        new VariantAnnotatorEngine(Collections.emptyList(), null, Collections.emptyList(), false, false));
}

// One contig: every locus of `intervals` as AssemblyRegionIterator sees it.
List<String> pileupLines(String prefix, SAMFileHeader header, List<GATKRead> reads, List<SimpleInterval> intervals,
                         int mbq, ReferenceDataSource ref) {
    var engines = new ArrayList<HaplotypeCallerEngine>();
    for (int p = 1; p <= 4; p++) engines.add(makeEngine(header, p, mbq));
    var libs = new LocusIteratorByState(reads.iterator(), DownsamplingMethod.NONE, ReadUtils.getSamplesFromHeader(header), header, true);
    var it = new IntervalAlignmentContextIterator(libs, new IntervalLocusIterator(intervals.iterator()), header.getSequenceDictionary());
    var out = new ArrayList<String>();
    while (it.hasNext()) {
        AlignmentContext ctx = it.next();
        var loc = new SimpleInterval(ctx.getContig(), ctx.getStart(), ctx.getStart());
        var refCtx = new ReferenceContext(ref, loc);
        var sb = new StringBuilder(prefix).append(ctx.getContig()).append('\t').append(ctx.getStart()).append('\t')
            .append((char) refCtx.getBase()).append('\t').append(elementsStr(ctx));
        for (var e : engines) sb.append('\t').append(stateStr(e.isActive(ctx, refCtx, new FeatureContext())));
        out.add(sb.toString());
    }
    return out;
}

// Hand-built reads on chr1, for qualities a SAM cannot hold (> 93) and for other --mbq values.
// Each (in coordinate order): name, flags, start, cigar, quals; bases are the reference with every other aligned base
// changed, so the pileup mixes ref and alt bases at every locus.
Object[][] HAND = {
    {"hq", 0, 1000, "8M", new int[]{0, 10, 11, 93, 127, 128, 200, 255}},
    {"hq_r", 16, 1000, "8M", new int[]{255, 200, 128, 127, 93, 11, 10, 0}},
    {"hq_d", 0, 1001, "2M2D3M", new int[]{128, 200, 20, 20, 20}},
    {"hq_s", 0, 1003, "3S5M", new int[]{200, 255, 128, 40, 40, 40, 40, 40}},
    {"hq_s2", 0, 1004, "4S4M", new int[]{29, 29, 29, 29, 40, 40, 40, 40}},
};

List<String> handBuilt(ReferenceDataSource ref, CachingIndexedFastaSequenceFile fasta) {
    var out = new ArrayList<String>();
    var header = PILEUP_HEADER;
    var reads = new ArrayList<GATKRead>();
    for (Object[] h : HAND) {
        var rec = new SAMRecord(header);
        rec.setReadName((String) h[0]);
        rec.setFlags((Integer) h[1]);
        rec.setReferenceName("chr1");
        rec.setAlignmentStart((Integer) h[2]);
        rec.setMappingQuality(60);
        rec.setCigarString((String) h[3]);
        int[] q = (int[]) h[4];
        byte[] quals = new byte[q.length];
        for (int i = 0; i < q.length; i++) quals[i] = (byte) q[i];
        byte[] refBases = fasta.getSubsequenceAt("chr1", (Integer) h[2], (Integer) h[2] + 20).getBases();
        byte[] bases = new byte[q.length];
        int r = 0, b = 0;
        for (CigarElement ce : rec.getCigar().getCigarElements()) {
            for (int k = 0; k < ce.getLength(); k++) {
                switch (ce.getOperator()) {
                    case M: bases[b] = (b % 2 == 0) ? refBases[r] : (byte) (refBases[r] == 'A' ? 'C' : 'A'); b++; r++; break;
                    case S: case I: bases[b++] = 'G'; break;
                    case D: r++; break;
                    default: throw new IllegalStateException();
                }
            }
        }
        rec.setReadBases(bases);
        rec.setBaseQualities(quals);
        rec.setAttribute("RG", "rg1");
        reads.add(new SAMRecordToGATKReadAdapter(rec));
        var ql = new StringBuilder();
        for (int i = 0; i < q.length; i++) { if (i > 0) ql.append(','); ql.append(q[i]); }
        out.add("hread\thand\t" + h[0] + "\t" + h[1] + "\t" + h[2] + "\t" + h[3] + "\t" + new String(bases) + "\t" + ql + "\t0\t0");
    }
    for (int mbq : new int[]{10, 0, 20})
        out.addAll(pileupLines("hlocus\thand\t" + mbq + "\t", header, reads, List.of(new SimpleInterval("chr1", 998, 1010)), mbq, ref));
    return out;
}

void writePileupActivity() throws Exception {
    var ref = ReferenceDataSource.of(FIX.resolve("ref.fa"));
    var fasta = new CachingIndexedFastaSequenceFile(FIX.resolve("ref.fa"));
    var out = new ArrayList<String>();
    try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(FIX.resolve("pileup.sam"))) {
        PILEUP_HEADER = reader.getFileHeader();
        var byContig = new LinkedHashMap<String, List<GATKRead>>();
        for (SAMRecord rec : reader) byContig.computeIfAbsent(rec.getReferenceName(), k -> new ArrayList<>()).add(new SAMRecordToGATKReadAdapter(rec));
        var intervals = Map.of(
            "chr1", List.of(new SimpleInterval("chr1", 1, 5), new SimpleInterval("chr1", 195, 300), new SimpleInterval("chr1", 305, 470),
                            new SimpleInterval("chr1", 490, 560), new SimpleInterval("chr1", 588, 760), new SimpleInterval("chr1", 815, 880),
                            new SimpleInterval("chr1", 2995, 3000)),
            "chr2", List.of(new SimpleInterval("chr2", 1, 1500)));
        for (String contig : List.of("chr1", "chr2"))
            out.addAll(pileupLines("locus\t", PILEUP_HEADER, byContig.get(contig), intervals.get(contig), 10, ref));
    }
    out.addAll(handBuilt(ref, fasta));
    Files.write(Paths.get(OUT_DIR + "pileup_activity.tsv"), out);
    System.out.println("pileup_activity.tsv lines: " + out.size());
}

Files.createDirectories(Paths.get(OUT_DIR));
writeValues();
writeDigests();
writePileupActivity();
/exit
