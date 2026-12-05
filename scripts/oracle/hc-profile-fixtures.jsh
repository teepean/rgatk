// Generates crates/rgatk-hc/tests/data/activity_profile.tsv by driving the real GATK 4.6.2.0
// BandPassActivityProfile (BandPassActivityProfile(50, 0.002, MAX_FILTER_SIZE, DEFAULT_SIGMA, header),
// as AssemblyRegionIterator.java:90 builds it) over synthetic activity states. Run from the repo root:
//   jshell -J-Duser.language=en -J-Duser.country=US -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-profile-fixtures.jsh
//
// Each case is driven as AssemblyRegionIterator.loadNextAssemblyRegion (AssemblyRegionIterator.java:
// 131-134, 170-173) drives the profile: before each locus is added, if the profile is not empty,
// pop with forceConversion = (locus != profile.getEnd() + 1); after the last locus, pop once more
// with forceConversion = true. Pops use padding 100, min region 50, max region 300.
//
// Output lines (tab-separated; doubles are raw bits as 16 hex digits):
//   kernel  <filterSize> <kernel values, comma-separated>
//   loci    <case> <contigLen> <intervals start-end, comma-separated>
//   state   <case> <pos> <prob> NONE|HQ <resultValue or ->   (loci without a state line add prob 0, NONE)
//   region  <case> <start> <end> <active true|false> <paddedStart> <paddedEnd>   (in pop order)
//   digest  <case> <FNV-1a 64 hex> over, after every add, the state count (i64) then every state
//           probability (f64 raw bits), from getProbabilitiesAsArray
import java.nio.file.*;
import java.util.*;
import java.lang.reflect.Method;
import htsjdk.samtools.*;
import org.broadinstitute.hellbender.engine.AssemblyRegion;
import org.broadinstitute.hellbender.utils.SimpleInterval;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfile;
import org.broadinstitute.hellbender.utils.activityprofile.ActivityProfileState;
import org.broadinstitute.hellbender.utils.activityprofile.BandPassActivityProfile;

String OUT = "crates/rgatk-hc/tests/data/activity_profile.tsv";

class XorShift64 {
    long s;
    XorShift64(long seed) { s = seed; }
    long nextLong() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
}

class Fnv64 {
    long h = 0xcbf29ce484222325L;
    void i64(long v) { for (int i = 0; i < 8; i++) { h ^= (v >>> (8 * i)) & 0xff; h *= 0x100000001b3L; } }
    void f64(double v) { i64(Double.isNaN(v) ? 0x7ff8000000000000L : Double.doubleToRawLongBits(v)); }
}

double u01(long u) { return (u >>> 11) * 0x1.0p-53; }
String hex(double d) { return String.format("%016x", Double.doubleToRawLongBits(d)); }

Method PROBS = ActivityProfile.class.getDeclaredMethod("getProbabilitiesAsArray");
PROBS.setAccessible(true);
Method KERNEL = BandPassActivityProfile.class.getDeclaredMethod("getKernel");
KERNEL.setAccessible(true);

class St {
    final double prob; final boolean hq; final double value;
    St(double prob, boolean hq, double value) { this.prob = prob; this.hq = hq; this.value = value; }
}

SAMFileHeader header(int contigLen) {
    var h = new SAMFileHeader();
    h.setSequenceDictionary(new SAMSequenceDictionary(List.of(new SAMSequenceRecord("c", contigLen))));
    return h;
}

List<String> out = new ArrayList<>();

{
    var p = new BandPassActivityProfile(50, 0.002, BandPassActivityProfile.MAX_FILTER_SIZE,
        BandPassActivityProfile.DEFAULT_SIGMA, header(1000));
    var sb = new StringBuilder();
    for (double d : (double[]) KERNEL.invoke(p)) { if (sb.length() > 0) sb.append(','); sb.append(hex(d)); }
    out.add("kernel\t" + p.getFilteredSize() + "\t" + sb);
}

void runCase(String name, int contigLen, int[][] loci, TreeMap<Integer, St> states) throws Exception {
    var lociStr = new StringBuilder();
    for (int[] iv : loci) { if (lociStr.length() > 0) lociStr.append(','); lociStr.append(iv[0]).append('-').append(iv[1]); }
    out.add("loci\t" + name + "\t" + contigLen + "\t" + lociStr);
    for (var e : states.entrySet()) {
        St s = e.getValue();
        out.add("state\t" + name + "\t" + e.getKey() + "\t" + hex(s.prob) + "\t" + (s.hq ? "HQ\t" + hex(s.value) : "NONE\t-"));
    }
    var p = new BandPassActivityProfile(50, 0.002, BandPassActivityProfile.MAX_FILTER_SIZE,
        BandPassActivityProfile.DEFAULT_SIGMA, header(contigLen));
    var regions = new ArrayList<AssemblyRegion>();
    var f = new Fnv64();
    for (int[] iv : loci) {
        for (int pos = iv[0]; pos <= iv[1]; pos++) {
            if (!p.isEmpty()) {
                boolean force = pos != p.getEnd() + 1;
                regions.addAll(p.popReadyAssemblyRegions(100, 50, 300, force));
            }
            var loc = new SimpleInterval("c", pos, pos);
            St s = states.get(pos);
            ActivityProfileState st = s == null ? new ActivityProfileState(loc, 0.0)
                : s.hq ? new ActivityProfileState(loc, s.prob, ActivityProfileState.Type.HIGH_QUALITY_SOFT_CLIPS, s.value)
                : new ActivityProfileState(loc, s.prob);
            p.add(st);
            double[] probs = (double[]) PROBS.invoke(p);
            f.i64(probs.length);
            for (double d : probs) f.f64(d);
        }
    }
    if (!p.isEmpty()) regions.addAll(p.popReadyAssemblyRegions(100, 50, 300, true));
    for (var r : regions) {
        out.add("region\t" + name + "\t" + r.getStart() + "\t" + r.getEnd() + "\t" + r.isActive() + "\t"
            + r.getPaddedSpan().getStart() + "\t" + r.getPaddedSpan().getEnd());
    }
    out.add("digest\t" + name + "\t" + String.format("%016x", f.h));
}

TreeMap<Integer, St> states(Object... kv) {
    var m = new TreeMap<Integer, St>();
    for (int i = 0; i < kv.length; i += 2) m.put((Integer) kv[i], (St) kv[i + 1]);
    return m;
}
St n(double p) { return new St(p, false, 0.0); }
St hq(double p, double v) { return new St(p, true, v); }

// One spike: the kernel spread around it.
runCase("spike_mid", 1000, new int[][]{{1, 1000}}, states(500, n(1.0)));
// A weak spike: only the centre of the kernel passes the 0.002 threshold.
runCase("spike_weak", 1000, new int[][]{{1, 1000}}, states(500, n(0.1)));
// Spikes next to both contig ends: kernel taps outside [1, contigLen] are dropped.
runCase("spike_edges", 400, new int[][]{{1, 400}}, states(3, n(0.9), 398, n(0.5)));
// Spikes every 10 bp over 700 bp: an active run longer than 300 cut at local minima.
{
    var m = new TreeMap<Integer, St>();
    for (int pos = 500; pos <= 1200; pos += 10) m.put(pos, n(pos % 30 == 0 ? 1.0 : 0.6));
    runCase("long_active", 2000, new int[][]{{1, 2000}}, m);
}
// A rising ramp: no strict local minimum, so the active run is cut at 300.
{
    var m = new TreeMap<Integer, St>();
    for (int pos = 200; pos <= 1400; pos++) m.put(pos, n(pos * 1e-3));
    runCase("ramp", 2000, new int[][]{{1, 2000}}, m);
}
// Spikes on both sides of a gap between intervals: forced conversion at the gap.
runCase("gap", 1000, new int[][]{{1, 200}, {300, 700}, {702, 760}}, states(190, n(1.0), 310, n(1.0), 705, n(0.8)));
// Active and inactive regions alternate.
runCase("alternate", 1000, new int[][]{{1, 1000}}, states(100, n(1.0), 400, n(1.0), 700, n(1.0)));
// High-quality soft clips: 2n+1 copies, all re-centred on the state's locus; n capped at 100; copies off
// the contig dropped; a zero-probability HQ state.
runCase("hq_soft_clips", 1000, new int[][]{{1, 1000}},
    states(20, hq(0.3, 150.0), 500, hq(0.5, 7.9), 800, hq(0.0, 10.0), 990, hq(0.02, 6.5)));
// Random sparse states over several intervals, with gaps.
{
    var rng = new XorShift64(0x9E3779B97F4A7C15L);
    var m = new TreeMap<Integer, St>();
    int[][] loci = {{1, 6000}, {6050, 6060}, {6062, 6062}, {6200, 14000}, {19900, 20000}};
    for (int[] iv : loci) {
        for (int pos = iv[0]; pos <= iv[1]; pos++) {
            long a = rng.nextLong();
            double u = u01(a);
            if (u < 0.02) {
                double prob = u01(rng.nextLong());
                if (u < 0.003) m.put(pos, hq(prob, u01(rng.nextLong()) * 120.0));
                else m.put(pos, n(prob));
            }
        }
    }
    runCase("random", 20000, loci, m);
}

Files.write(Paths.get(OUT), out);
System.out.println("wrote " + OUT + " (" + out.size() + " lines)");
/exit
