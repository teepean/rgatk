// Generates the read-threading-graph fixtures for crates/rgatk-hc (tests/data/rtg_values.tsv,
// tests/data/rtg_digests.tsv) by driving GATK 4.6.2.0's real ReadThreadingGraph from the GATK
// local jar through the steps of ReadThreadingAssembler.createGraph / getAssemblyResult in
// normal mode: add the reference and the reads, buildGraphIfNecessary, LowWeightChainPruner,
// hasCycles, isLowQualityGraph, recoverDanglingTails, recoverDanglingHeads,
// removePathsNotConnectedToRef, toSequenceGraph. Package-private members (the normal-mode
// constructor, addRead, determineNonUniqueKmers, kmerToVertexMap, nonUniqueKmers) are reached by
// reflection. Black-box only: no jgrapht source is consulted.
// Run from the repo root:
//   $(brew --prefix openjdk@17)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-rtg-fixtures.jsh
//
// The Rust twin is crates/rgatk-hc/tests/read_threading.rs (same generator, same draw order, the
// same text per case).
// rtg_values.tsv   rtg <case> <text> for the first N_EXPLICIT cases.
// rtg_digests.tsv  <case> <FNV-1a 64 hex of the case text> for every case, then
//                  total <N_CASES> <FNV-1a 64 hex over every case text + '\n'>.
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMReadGroupRecord;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.Kmer;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.*;
import org.broadinstitute.hellbender.utils.read.ArtificialReadUtils;
import org.broadinstitute.hellbender.utils.read.GATKRead;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanAlignmentConstants;
import org.broadinstitute.hellbender.utils.smithwaterman.SmithWatermanJavaAligner;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L ^ 0x7277;
int N_CASES = 4000;
int N_EXPLICIT = 30;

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

// ---- reflection into GATK's package-private members -----------------------------------------
Constructor<ReadThreadingGraph> RTG_CTOR = ReadThreadingGraph.class.getDeclaredConstructor(int.class, boolean.class, byte.class, int.class, int.class);
RTG_CTOR.setAccessible(true);
Method ADD_READ = AbstractReadThreadingGraph.class.getDeclaredMethod("addRead", GATKRead.class, SAMFileHeader.class);
ADD_READ.setAccessible(true);
Field KMER_MAP = AbstractReadThreadingGraph.class.getDeclaredField("kmerToVertexMap");
KMER_MAP.setAccessible(true);
Field NON_UNIQUE = ReadThreadingGraph.class.getDeclaredField("nonUniqueKmers");
NON_UNIQUE.setAccessible(true);
Class<?> SFK = Class.forName("org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.AbstractReadThreadingGraph$SequenceForKmers");
Constructor<?> SFK_CTOR = SFK.getDeclaredConstructor(String.class, byte[].class, int.class, int.class, int.class, boolean.class);
SFK_CTOR.setAccessible(true);
Method DET_NON_UNIQUE = ReadThreadingGraph.class.getDeclaredMethod("determineNonUniqueKmers", SFK, int.class);
DET_NON_UNIQUE.setAccessible(true);

SAMFileHeader HEADER = ArtificialReadUtils.createArtificialSamHeader();
{
    SAMReadGroupRecord rg1 = new SAMReadGroupRecord("rg1"); rg1.setSample("S1"); HEADER.addReadGroup(rg1);
    SAMReadGroupRecord rg2 = new SAMReadGroupRecord("rg2"); rg2.setSample("S2"); HEADER.addReadGroup(rg2);
}

// ---- generator (twin: tests/read_threading.rs `gen_case`) ------------------------------------
byte[] ACGT = "ACGT".getBytes();
int[] KS = {5, 7, 10, 12, 15, 25};

byte[] randomBases(XorShift64 g, int n) { byte[] b = new byte[n]; for (int i = 0; i < n; i++) b[i] = ACGT[rnd(g, 4)]; return b; }
byte[] cat(byte[] a, byte[] b) { byte[] r = Arrays.copyOf(a, a.length + b.length); System.arraycopy(b, 0, r, a.length, b.length); return r; }

class Rd { byte[] bases; byte[] quals; String rg; Rd(byte[] b, byte[] q, String r) { bases = b; quals = q; rg = r; } }
class Case { int k; byte[] ref; List<Rd> reads = new ArrayList<>(); int prune; int minDangling; }

Case genCase(XorShift64 g) {
    Case c = new Case();
    c.k = KS[rnd(g, KS.length)];
    int refLen = c.k + 20 + rnd(g, 120);
    byte[] ref = new byte[refLen];
    int period = rnd(g, 3) == 0 ? 1 + rnd(g, 6) : 0;
    for (int i = 0; i < refLen; i++) {
        if (period > 0 && i >= period && rnd(g, 10) < 7) ref[i] = ref[i - period];
        else ref[i] = ACGT[rnd(g, 4)];
    }
    c.ref = ref;
    List<byte[]> haps = new ArrayList<>();
    haps.add(ref);
    int nAlt = rnd(g, 4);
    for (int a = 0; a < nAlt; a++) {
        byte[] h = ref.clone();
        int nMut = 1 + rnd(g, 3);
        for (int m = 0; m < nMut; m++) {
            int pos = rnd(g, h.length);
            int type = rnd(g, 3);
            if (type == 0) {
                h[pos] = ACGT[rnd(g, 4)];
            } else if (type == 1) {
                byte[] ins = randomBases(g, 1 + rnd(g, 8));
                h = cat(cat(Arrays.copyOfRange(h, 0, pos), ins), Arrays.copyOfRange(h, pos, h.length));
            } else {
                int end = Math.min(h.length - 1, pos + 1 + rnd(g, 8));
                if (end > pos) h = cat(Arrays.copyOfRange(h, 0, pos), Arrays.copyOfRange(h, end, h.length));
            }
        }
        if (rnd(g, 3) == 0) h = cat(randomBases(g, 1 + rnd(g, 12)), h);
        if (rnd(g, 3) == 0) h = cat(h, randomBases(g, 1 + rnd(g, 12)));
        haps.add(h);
    }
    int nReads = 3 + rnd(g, 50);
    for (int r = 0; r < nReads; r++) {
        byte[] h = haps.get(rnd(g, haps.size()));
        int len = Math.min(10 + rnd(g, 70), h.length);
        int start = rnd(g, h.length - len + 1);
        byte[] bases = Arrays.copyOfRange(h, start, start + len);
        byte[] quals = new byte[len];
        for (int i = 0; i < len; i++) {
            int x = rnd(g, 200);
            if (x == 0) bases[i] = 'N';
            else if (x < 4) bases[i] = ACGT[rnd(g, 4)];
            int q = rnd(g, 40);
            quals[i] = (byte) (q < 2 ? rnd(g, 10) : (q < 4 ? 10 : 30));
        }
        String rg = rnd(g, 4) == 0 ? "rg2" : "rg1";
        int copies = rnd(g, 4) == 0 ? 2 : 1;
        for (int i = 0; i < copies; i++) c.reads.add(new Rd(bases, quals, rg));
    }
    c.prune = rnd(g, 4) == 0 ? 1 + rnd(g, 3) : 2;
    c.minDangling = rnd(g, 4) == 0 ? rnd(g, 6) : 4;
    return c;
}

// ---- state text --------------------------------------------------------------------------------
// Vertices print as a per-case id in first-seen order (identity), with "=<sequence>" the first time
// one is printed, so each kmer is spelt once per case.
Map<Object, Integer> SEEN = new IdentityHashMap<>();
String vid(Object v, String seq) {
    Integer id = SEEN.get(v);
    if (id != null) return Integer.toString(id);
    SEEN.put(v, SEEN.size());
    return (SEEN.size() - 1) + "=" + seq;
}

<V extends BaseVertex, E extends BaseEdge> String graphText(BaseGraph<V, E> g, boolean pruning) {
    StringBuilder sb = new StringBuilder();
    sb.append("V").append(g.vertexSet().size()).append(':');
    sb.append(g.vertexSet().stream().map(v -> vid(v, v.getSequenceString())).collect(Collectors.joining(",")));
    sb.append(" E").append(g.edgeSet().size()).append(':');
    sb.append(g.edgeSet().stream().map(e -> SEEN.get(g.getEdgeSource(e)) + ">" + SEEN.get(g.getEdgeTarget(e)) + ":" + e.getMultiplicity()
            + (pruning ? ":" + e.getPruningMultiplicity() : "") + (e.isRef() ? "r" : "")).collect(Collectors.joining(",")));
    return sb.toString();
}

int[] STATS = new int[8];
int mapSize(ReadThreadingGraph g) throws Exception { return ((Map<?, ?>) KMER_MAP.get(g)).size(); }
int nonUniqueSize(ReadThreadingGraph g) throws Exception { return ((Set<?>) NON_UNIQUE.get(g)).size(); }

String runCase(Case c) throws Exception {
    SEEN.clear();
    StringBuilder out = new StringBuilder();
    out.append("k").append(c.k).append(" p").append(c.prune).append(" m").append(c.minDangling);
    Object refSfk = SFK_CTOR.newInstance("ref", c.ref, 0, c.ref.length, 1, true);
    boolean refNonUnique = !((Collection<?>) DET_NON_UNIQUE.invoke(null, refSfk, c.k)).isEmpty();
    out.append(" nu").append(refNonUnique ? 1 : 0);

    ReadThreadingGraph g = RTG_CTOR.newInstance(c.k, false, (byte) 10, 1, -1);
    g.setThreadingStartOnlyAtExistingVertex(false);
    g.addSequence("ref", c.ref, 1, true);
    for (Rd r : c.reads) {
        GATKRead read = ArtificialReadUtils.createArtificialRead(r.bases, r.quals, r.bases.length + "M");
        read.setReadGroup(r.rg);
        ADD_READ.invoke(g, read, HEADER);
    }
    g.buildGraphIfNecessary();
    out.append(" | B ").append(graphText(g, true)).append(" n").append(nonUniqueSize(g)).append(" map").append(mapSize(g));

    Map<?, ?> mapBefore = new LinkedHashMap<>((Map<?, ?>) KMER_MAP.get(g));
    new LowWeightChainPruner<MultiDeBruijnVertex, MultiSampleEdge>(c.prune).pruneLowWeightChains(g);
    boolean cyc = g.hasCycles();
    // diagnostics: map entries GATK dropped although their vertex survived (a removed duplicate
    // vertex of the same kmer, e.g. the reference-source kmer met again inside a read)
    long survivors = mapBefore.values().stream().filter(v -> g.containsVertex((MultiDeBruijnVertex) v)).count();
    if (survivors != mapSize(g)) STATS[0]++;
    if (g.isLowQualityGraph() != (nonUniqueSize(g) * 4 > survivors)) STATS[1]++;
    out.append(" | P ").append(graphText(g, true)).append(" map").append(mapSize(g))
       .append(" cyc").append(cyc ? 1 : 0).append(" lq").append(g.isLowQualityGraph() ? 1 : 0);
    if (cyc) { STATS[2]++; return out.toString(); }
    if (g.isLowQualityGraph()) STATS[3]++;

    int e0 = g.edgeSet().size();
    g.recoverDanglingTails(c.prune, c.minDangling, false, SmithWatermanJavaAligner.getInstance(), SmithWatermanAlignmentConstants.STANDARD_NGS);
    out.append(" | T ").append(graphText(g, true));
    int e1 = g.edgeSet().size(), v1 = g.vertexSet().size();
    STATS[5] += e1 - e0;
    g.recoverDanglingHeads(c.prune, c.minDangling, false, SmithWatermanJavaAligner.getInstance(), SmithWatermanAlignmentConstants.STANDARD_NGS);
    out.append(" | H ").append(graphText(g, true)).append(" cyc").append(g.hasCycles() ? 1 : 0);
    STATS[6] += g.edgeSet().size() - e1;
    if (g.vertexSet().size() != v1) STATS[7]++;
    try {
        g.removePathsNotConnectedToRef();
        out.append(" | R ").append(graphText(g, true));
    } catch (IllegalStateException e) {
        String msg = e.getMessage();
        STATS[4]++;
        out.append(" | R EXC ").append(msg.startsWith("Graph must have") ? msg : msg.substring(0, msg.indexOf(',')));
        out.append(' ').append(graphText(g, true));
    }
    out.append(" | S ").append(graphText(g.toSequenceGraph(), false));
    return out.toString();
}

XorShift64 rng = new XorShift64(SEED);
Fnv64 total = new Fnv64();
List<String> values = new ArrayList<>();
List<String> digests = new ArrayList<>();
for (int i = 0; i < N_CASES; i++) {
    String s = runCase(genCase(rng));
    if (i < N_EXPLICIT) values.add("rtg\t" + i + "\t" + s);
    Fnv64 one = new Fnv64();
    one.bytes(s.getBytes());
    digests.add(i + "\t" + String.format("%016x", one.finish()));
    total.bytes(s.getBytes());
    total.bytes(new byte[] { '\n' });
}
digests.add("total\t" + N_CASES + "\t" + String.format("%016x", total.finish()));
Files.write(Paths.get(OUT_DIR + "rtg_values.tsv"), values);
Files.write(Paths.get(OUT_DIR + "rtg_digests.tsv"), digests);
System.out.println(digests.get(digests.size() - 1));
System.out.println("map entries dropped with a surviving vertex: " + STATS[0] + " cases (isLowQualityGraph flipped: " + STATS[1]
        + "); cyclic after pruning: " + STATS[2] + "; low quality: " + STATS[3] + "; removePathsNotConnectedToRef threw: " + STATS[4]
        + "; tail merges: " + STATS[5] + "; head merges (edges net): " + STATS[6] + "; cases with dangling-head path extension: " + STATS[7]);
/exit
