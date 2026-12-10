// Generates the sequence-graph simplification fixtures for crates/rgatk-hc
// (tests/data/seqgraph_values.tsv, tests/data/seqgraph_digests.tsv) by running GATK 4.6.2.0's own
// SeqGraph, SeqVertex, BaseEdge, the simplification transformers (MergeDiamonds, MergeTails,
// SplitCommonSuffices, MergeCommonSuffices: package-private, reached by reflection),
// CommonSuffixSplitter and SharedSequenceMerger from the GATK local jar.
// Run from the repo root (the jar path may be absolute):
//   $(scripts/oracle/java-home)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-seqgraph-fixtures.jsh
//
// Sections (Rust twin in crates/rgatk-hc/tests/seq_graph.rs; the generators draw in the same
// order and both sides build the same text per case):
//   random     random SeqGraphs (vertices sharing prefixes / suffixes / a 10+ base common tail,
//              an optional reference chain, random extra edges including back edges, self-loops
//              and refused duplicates) -> simplifyGraph() -> the final state.
//   kmer       a kmer graph threaded from a reference and mutated haplotypes (SNPs, insertions,
//              deletions, partial haplotypes; kmer 3..8, so repeats make cycles), turned into a
//              SeqGraph as BaseGraph.toSequenceGraph does -> simplifyGraph() -> the final state.
// Both generators end with addExit (a fresh sink for the vertices that cannot reach a sink; see
// there why).
//   bubble     chains of diamonds (middles sharing a prefix / suffix, some identical, a direct
//              top -> bottom edge now and then), shared-sequence merges and, last, sink tails
//              sharing 9-11 bases -> simplifyGraph() -> the final state.
//   steps      a random, kmer or bubble SeqGraph and 1-4 single operations (zipLinearChains, one
//              transformUntilComplete of each transformer, CommonSuffixSplitter.split and
//              SharedSequenceMerger.merge on a random vertex, simplifyGraph(1..9 cycles)), each
//              with its return value and the state after it.
// A state is "V:<seq,...> E:<src>><tgt>x<multiplicity>[r],... O:<out edge idx;...> I:<in ...>"
// with vertex / edge indices in vertexSet() / edgeSet() order. A Java exception ends the case
// as "EXC:<simple class name>".
// seqgraph_values.tsv   <section> <case> <text> for the first N_EXPLICIT cases of each section.
// seqgraph_digests.tsv  <section> <count> <FNV-1a 64 hex> over the bytes of every case's text.
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.*;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L;
int N_CASES = Integer.getInteger("cases", 20000);
int N_EXPLICIT = 200;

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

String randBases(XorShift64 r, int n) {
    StringBuilder sb = new StringBuilder();
    for (int i = 0; i < n; i++) sb.append("ACGT".charAt(rnd(r, 4)));
    return sb.toString();
}

List<Integer> shuffled(XorShift64 r, int n) {
    List<Integer> out = new ArrayList<>();
    for (int i = 0; i < n; i++) out.add(rnd(r, i + 1), i);
    return out;
}

String state(SeqGraph g) {
    List<SeqVertex> vs = new ArrayList<>(g.vertexSet());
    List<BaseEdge> es = new ArrayList<>(g.edgeSet());
    Map<SeqVertex, Integer> vi = new IdentityHashMap<>();
    for (int i = 0; i < vs.size(); i++) vi.put(vs.get(i), i);
    Map<BaseEdge, Integer> ei = new IdentityHashMap<>();
    for (int i = 0; i < es.size(); i++) ei.put(es.get(i), i);
    StringBuilder sb = new StringBuilder("V:");
    sb.append(vs.stream().map(v -> v.getSequenceString()).collect(Collectors.joining(",")));
    sb.append(" E:");
    sb.append(es.stream().map(e -> vi.get(g.getEdgeSource(e)) + ">" + vi.get(g.getEdgeTarget(e)) + "x" + e.getMultiplicity() + (e.isRef() ? "r" : "")).collect(Collectors.joining(",")));
    sb.append(" O:");
    sb.append(vs.stream().map(v -> g.outgoingEdgesOf(v).stream().map(e -> Integer.toString(ei.get(e))).collect(Collectors.joining(","))).collect(Collectors.joining(";")));
    sb.append(" I:");
    sb.append(vs.stream().map(v -> g.incomingEdgesOf(v).stream().map(e -> Integer.toString(ei.get(e))).collect(Collectors.joining(","))).collect(Collectors.joining(";")));
    return sb.toString();
}

String exc(Throwable t) {
    while (t instanceof InvocationTargetException && t.getCause() != null) t = t.getCause();
    return "EXC:" + t.getClass().getSimpleName();
}

// Every vertex must reach a sink, as in HaplotypeCaller's graphs: GATK's SharedSequenceMerger
// never terminates on a vertex whose only outgoing edge is a self-loop (it re-merges the vertex
// into itself, doubling its sequence until NegativeArraySizeException), which only a component
// without an exit can produce. A fresh sink vertex gets an edge from every vertex that cannot
// reach a sink.
void addExit(XorShift64 r, SeqGraph g, List<SeqVertex> vs) {
    Set<SeqVertex> reach = new HashSet<>();
    Deque<SeqVertex> todo = new ArrayDeque<>();
    for (SeqVertex v : vs) if (g.outDegreeOf(v) == 0) { reach.add(v); todo.add(v); }
    while (!todo.isEmpty()) {
        SeqVertex v = todo.poll();
        for (SeqVertex u : g.incomingVerticesOf(v)) if (reach.add(u)) todo.add(u);
    }
    if (reach.size() < vs.size()) {
        SeqVertex exit = new SeqVertex(randBases(r, 1 + rnd(r, 3)));
        g.addVertex(exit);
        for (SeqVertex v : vs) if (!reach.contains(v)) g.addEdge(v, exit, new BaseEdge(false, 1));
    }
}

// ---------------------------------------------------------------------------------------------
// random: arbitrary SeqGraphs
// ---------------------------------------------------------------------------------------------
SeqGraph randomGraph(XorShift64 r) {
    SeqGraph g = new SeqGraph(1 + rnd(r, 30));
    int n = 1 + rnd(r, 12);
    String common = randBases(r, 10 + rnd(r, 3));
    List<String> seqs = new ArrayList<>();
    for (int i = 0; i < n; i++) {
        int t = rnd(r, 6);
        String s;
        if (i == 0 || t == 0) s = randBases(r, 1 + rnd(r, 4));
        else if (t == 5) s = randBases(r, rnd(r, 3)) + common;
        else {
            String base = seqs.get(rnd(r, i));
            if (t == 1) s = randBases(r, rnd(r, 3)) + base;
            else if (t == 2) s = base + randBases(r, rnd(r, 3));
            else if (t == 3) { String a = randBases(r, rnd(r, 2)); s = a + base + randBases(r, rnd(r, 2)); }
            else s = base;
        }
        seqs.add(s);
    }
    List<SeqVertex> vs = new ArrayList<>();
    for (String s : seqs) { SeqVertex v = new SeqVertex(s); vs.add(v); g.addVertex(v); }
    List<Integer> perm = shuffled(r, n);
    int[] pos = new int[n];
    for (int i = 0; i < n; i++) pos[perm.get(i)] = i;
    int refLen = rnd(r, n + 1);
    for (int i = 0; i + 1 < refLen; i++) g.addEdge(vs.get(perm.get(i)), vs.get(perm.get(i + 1)), new BaseEdge(true, 1 + rnd(r, 10)));
    int nE = rnd(r, 2 * n + 1);
    for (int j = 0; j < nE; j++) {
        int s = rnd(r, n), t = rnd(r, n);
        int c = rnd(r, 10);
        if (c < 8 && pos[s] > pos[t]) { int x = s; s = t; t = x; }
        boolean isRef = rnd(r, 10) == 0;
        int mult = rnd(r, 12);
        if (s == t && c != 0) continue;
        g.addEdge(vs.get(s), vs.get(t), new BaseEdge(isRef, mult));
    }
    addExit(r, g, vs);
    return g;
}

String simplifyCase(SeqGraph g) {
    try {
        g.simplifyGraph();
        return state(g);
    } catch (Throwable t) {
        return exc(t);
    }
}

// ---------------------------------------------------------------------------------------------
// kmer: kmer graphs threaded from haplotypes, as SeqGraphs
// ---------------------------------------------------------------------------------------------
String mutate(XorShift64 r, String ref) {
    StringBuilder h = new StringBuilder(ref);
    int nMut = 1 + rnd(r, 3);
    for (int m = 0; m < nMut; m++) {
        int type = rnd(r, 3);
        int p = rnd(r, h.length());
        if (type == 0) h.setCharAt(p, "ACGT".charAt(rnd(r, 4)));
        else if (type == 1) h.insert(p, randBases(r, 1 + rnd(r, 4)));
        else { int len = 1 + rnd(r, 4); h.delete(p, Math.min(h.length(), p + len)); }
    }
    return h.toString();
}

SeqGraph kmerGraph(XorShift64 r) {
    int k = 3 + rnd(r, 6);
    String ref = randBases(r, k + 10 + rnd(r, 40));
    List<String> haps = new ArrayList<>();
    List<Integer> mults = new ArrayList<>();
    haps.add(ref); mults.add(1);
    int nAlt = rnd(r, 4);
    for (int a = 0; a < nAlt; a++) {
        String h = mutate(r, ref);
        if (rnd(r, 4) == 0 && h.length() > k + 2) {
            int len = k + 1 + rnd(r, h.length() - k - 1);
            int start = rnd(r, h.length() - len + 1);
            h = h.substring(start, start + len);
        }
        haps.add(h);
        mults.add(1 + rnd(r, 5));
    }
    Map<String, Integer> id = new HashMap<>();
    List<String> kmers = new ArrayList<>();
    Map<List<Integer>, int[]> edges = new LinkedHashMap<>(); // {mult, isRef}
    for (int hi = 0; hi < haps.size(); hi++) {
        String h = haps.get(hi);
        int prev = -1;
        for (int i = 0; i + k <= h.length(); i++) {
            String km = h.substring(i, i + k);
            Integer v = id.get(km);
            if (v == null) { v = kmers.size(); id.put(km, v); kmers.add(km); }
            if (prev >= 0) {
                int[] e = edges.computeIfAbsent(List.of(prev, v), x -> new int[2]);
                e[0] += mults.get(hi);
                if (hi == 0) e[1] = 1;
            }
            prev = v;
        }
    }
    int[] indeg = new int[kmers.size()];
    for (List<Integer> e : edges.keySet()) indeg[e.get(1)]++;
    SeqGraph g = new SeqGraph(k);
    List<SeqVertex> vs = new ArrayList<>();
    for (int i = 0; i < kmers.size(); i++) {
        String km = kmers.get(i);
        SeqVertex v = new SeqVertex(indeg[i] == 0 ? km : km.substring(k - 1));
        vs.add(v);
        g.addVertex(v);
    }
    for (Map.Entry<List<Integer>, int[]> e : edges.entrySet())
        g.addEdge(vs.get(e.getKey().get(0)), vs.get(e.getKey().get(1)), new BaseEdge(e.getValue()[1] == 1, e.getValue()[0]));
    addExit(r, g, vs);
    return g;
}

// ---------------------------------------------------------------------------------------------
// bubble: chains of diamonds, shared-sequence merges and (last) sink tails
// ---------------------------------------------------------------------------------------------
SeqGraph bubbleGraph(XorShift64 r) {
    SeqGraph g = new SeqGraph(1 + rnd(r, 30));
    List<SeqVertex> vs = new ArrayList<>();
    SeqVertex top = new SeqVertex(randBases(r, 1 + rnd(r, 5)));
    g.addVertex(top);
    vs.add(top);
    int nSeg = 1 + rnd(r, 4);
    for (int s = 0; s < nSeg; s++) {
        int kind = rnd(r, 4); // 0, 1 diamond; 2 shared-sequence merge; 3 tails (last only)
        if (kind == 3 && s != nSeg - 1) kind = 0;
        String pre = randBases(r, rnd(r, 3));
        String suf = kind == 3 ? randBases(r, 9 + rnd(r, 3)) : randBases(r, rnd(r, 3));
        int m = 2 + rnd(r, 3);
        List<SeqVertex> mids = new ArrayList<>();
        for (int i = 0; i < m; i++) {
            String seq;
            if (kind == 2) seq = (pre + suf).isEmpty() ? "A" : pre + suf;
            else if (i > 0 && rnd(r, 4) == 0) seq = mids.get(rnd(r, i)).getSequenceString();
            else seq = pre + randBases(r, rnd(r, 3)) + suf;
            SeqVertex v = new SeqVertex(seq);
            g.addVertex(v);
            vs.add(v);
            mids.add(v);
        }
        SeqVertex bottom = null;
        if (kind != 3) { bottom = new SeqVertex(randBases(r, 1 + rnd(r, 4))); g.addVertex(bottom); vs.add(bottom); }
        for (int i = 0; i < m; i++) {
            boolean isRef = i == 0;
            SeqVertex from = top;
            if (kind == 2) {
                SeqVertex x = new SeqVertex(randBases(r, 1 + rnd(r, 2)));
                g.addVertex(x);
                vs.add(x);
                g.addEdge(top, x, new BaseEdge(isRef, 1 + rnd(r, 9)));
                from = x;
            }
            g.addEdge(from, mids.get(i), new BaseEdge(isRef, 1 + rnd(r, 9)));
            if (bottom != null) g.addEdge(mids.get(i), bottom, new BaseEdge(isRef, 1 + rnd(r, 9)));
        }
        if (bottom == null) break;
        if (rnd(r, 5) == 0) g.addEdge(top, bottom, new BaseEdge(false, 1 + rnd(r, 9)));
        top = bottom;
    }
    addExit(r, g, vs);
    return g;
}

// ---------------------------------------------------------------------------------------------
// steps: single operations
// ---------------------------------------------------------------------------------------------
String PKG = "org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.";

boolean transform(String cls, SeqGraph g) throws Exception {
    Constructor<?> c = Class.forName(PKG + cls).getDeclaredConstructor(SeqGraph.class);
    c.setAccessible(true);
    Object t = c.newInstance(g);
    Method m = Class.forName(PKG + "VertexBasedTransformer").getDeclaredMethod("transformUntilComplete");
    m.setAccessible(true);
    return (Boolean) m.invoke(t);
}

void simplifyCycles(SeqGraph g, int maxCycles) throws Exception {
    Method m = SeqGraph.class.getDeclaredMethod("simplifyGraph", int.class);
    m.setAccessible(true);
    m.invoke(g, maxCycles);
}

String b(boolean x) { return x ? "1" : "0"; }

String stepsCase(XorShift64 r) {
    int kind = rnd(r, 3);
    SeqGraph g = kind == 0 ? randomGraph(r) : kind == 1 ? kmerGraph(r) : bubbleGraph(r);
    int nOps = 1 + rnd(r, 4);
    StringBuilder out = new StringBuilder();
    for (int i = 0; i < nOps; i++) {
        int op = rnd(r, 8);
        if (i > 0) out.append(" | ");
        out.append(op).append(':');
        try {
            switch (op) {
                case 0: out.append(b(g.zipLinearChains())); break;
                case 1: out.append(b(transform("MergeDiamonds", g))); break;
                case 2: out.append(b(transform("MergeTails", g))); break;
                case 3: out.append(b(transform("SplitCommonSuffices", g))); break;
                case 4: out.append(b(transform("MergeCommonSuffices", g))); break;
                case 5: case 6: {
                    List<SeqVertex> vs = new ArrayList<>(g.vertexSet());
                    if (vs.isEmpty()) { out.append('n'); break; }
                    SeqVertex v = vs.get(rnd(r, vs.size()));
                    out.append(b(op == 5 ? CommonSuffixSplitter.split(g, v) : SharedSequenceMerger.merge(g, v)));
                    break;
                }
                default: { simplifyCycles(g, 1 + rnd(r, 9)); out.append("s"); }
            }
        } catch (Throwable t) {
            out.append(exc(t));
            return out.toString();
        }
        out.append(' ').append(state(g));
    }
    return out.toString();
}

void runSection(String name, long seed, java.util.function.Function<XorShift64, String> gen, List<String> values, List<String> digests) {
    XorShift64 r = new XorShift64(seed);
    Fnv64 d = new Fnv64();
    int nExc = 0;
    for (int i = 0; i < N_CASES; i++) {
        String s = gen.apply(r);
        if (s.contains("EXC:")) nExc++;
        if (i < N_EXPLICIT) values.add(name + "\t" + i + "\t" + s);
        d.bytes(s.getBytes());
        d.bytes(new byte[] { '\n' });
    }
    digests.add(name + "\t" + N_CASES + "\t" + String.format("%016x", d.finish()));
    System.out.println(name + ": " + nExc + " cases end in a Java exception");
}

List<String> values = new ArrayList<>();
List<String> digests = new ArrayList<>();
runSection("random", SEED ^ 0x6666, r -> simplifyCase(randomGraph(r)), values, digests);
runSection("kmer", SEED ^ 0x7777, r -> simplifyCase(kmerGraph(r)), values, digests);
runSection("bubble", SEED ^ 0x9999, r -> simplifyCase(bubbleGraph(r)), values, digests);
runSection("steps", SEED ^ 0x8888, r -> stepsCase(r), values, digests);
Files.write(Paths.get(OUT_DIR + "seqgraph_values.tsv"), values);
Files.write(Paths.get(OUT_DIR + "seqgraph_digests.tsv"), digests);
digests.forEach(System.out::println);
/exit
