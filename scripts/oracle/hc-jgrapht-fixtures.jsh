// Generates the assembly-graph fixtures for crates/rgatk-hc (tests/data/jgrapht_values.tsv,
// tests/data/jgrapht_digests.tsv) by driving the real jgrapht 1.1.0 DefaultDirectedGraph (as GATK
// 4.6.2.0 subclasses it: SeqGraph, and BaseGraph<MultiDeBruijnVertex, MultiSampleEdge> as the
// read-threading graph) from the GATK local jar. Black-box only: no jgrapht source is consulted.
// Run from the repo root:
//   $(brew --prefix openjdk@17)/bin/jshell -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US \
//     --class-path oracle/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar scripts/oracle/hc-jgrapht-fixtures.jsh
//
// Sections (Rust twins in crates/rgatk-hc/tests/digraph.rs and tests/base_graph.rs; the
// generators draw in the same order and both sides build the same text per case):
//   digraph    random add/remove/re-add/clone sequences on a SeqGraph; per op a trace token with
//              the return value and (vertex count, edge count, CycleDetector.detectCycles()); the
//              final vertexSet / edgeSet / outgoingEdgesOf / incomingEdgesOf / degrees.
//   basegraph  random reference-chain kmer graphs (MultiDeBruijnVertex, MultiSampleEdge): the
//              BaseGraph queries (sources, sinks, ref source/sink, next/prev reference vertex,
//              in/out vertices, Stream.max heaviest edges, additional sequence, getReferenceBytes,
//              toSequenceGraph), one mutating operation, the resulting state, the queries again.
// jgrapht_values.tsv   <section> <case> <text> for the first 200 cases of each section.
// jgrapht_digests.tsv  <section> <count> <FNV-1a 64 hex> over the bytes of every case's text.
//
// XorShift64 and Fnv64 are copies of the helpers in scripts/oracle/hc-fixtures.jsh.
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.graphs.*;
import org.broadinstitute.hellbender.tools.walkers.haplotypecaller.readthreading.MultiDeBruijnVertex;
import org.jgrapht.alg.CycleDetector;

String OUT_DIR = "crates/rgatk-hc/tests/data/";
long SEED = 0x9E3779B97F4A7C15L;
int N_CASES = 20000;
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

// ---------------------------------------------------------------------------------------------
// digraph: SeqGraph vertices labelled by their sequence (decimal label), BaseEdge labelled by
// its multiplicity.
// ---------------------------------------------------------------------------------------------
int vl(SeqVertex v) { return Integer.parseInt(v.getSequenceString()); }
int el(BaseEdge e) { return e.getMultiplicity(); }
String pm(boolean b) { return b ? "+" : "-"; }

String joinE(Collection<BaseEdge> es) { return es.stream().map(e -> Integer.toString(el(e))).collect(Collectors.joining(",")); }

String digraphState(SeqGraph g) {
    StringBuilder sb = new StringBuilder("V:");
    sb.append(g.vertexSet().stream().map(v -> Integer.toString(vl(v))).collect(Collectors.joining(",")));
    sb.append(" E:");
    sb.append(g.edgeSet().stream().map(e -> el(e) + ":" + vl(g.getEdgeSource(e)) + ">" + vl(g.getEdgeTarget(e))).collect(Collectors.joining(",")));
    sb.append(" A:");
    sb.append(g.vertexSet().stream().map(v -> vl(v) + "=" + g.outDegreeOf(v) + "/" + g.inDegreeOf(v) + "o" + joinE(g.outgoingEdgesOf(v)) + "i" + joinE(g.incomingEdgesOf(v))).collect(Collectors.joining(";")));
    sb.append(" C:").append(new CycleDetector<>(g).detectCycles() ? 1 : 0);
    return sb.toString();
}

String digraphCase(XorShift64 r) {
    SeqGraph g = new SeqGraph(1);
    List<SeqVertex> removedV = new ArrayList<>();
    List<BaseEdge> removedE = new ArrayList<>();
    int nextV = 0, nextE = 0;
    int nOps = 1 + rnd(r, 60);
    StringBuilder t = new StringBuilder();
    for (int op = 0; op < nOps; op++) {
        List<SeqVertex> vs = new ArrayList<>(g.vertexSet());
        List<BaseEdge> es = new ArrayList<>(g.edgeSet());
        int n = vs.size();
        int m = es.size();
        int k = rnd(r, 100);
        String tok;
        if (k < 15 || n == 0) {
            SeqVertex v = new SeqVertex(Integer.toString(nextV++));
            tok = "a" + vl(v) + pm(g.addVertex(v));
        } else if (k < 19) {
            if (removedV.isEmpty()) { tok = "r"; }
            else { SeqVertex v = removedV.remove(rnd(r, removedV.size())); tok = "r" + vl(v) + pm(g.addVertex(v)); }
        } else if (k < 21) {
            SeqVertex v = vs.get(rnd(r, n));
            tok = "x" + vl(v) + pm(g.addVertex(v));
        } else if (k < 55) {
            int si = rnd(r, n);
            int ti = rnd(r, 100) < 85 ? si + rnd(r, n - si) : rnd(r, n);
            BaseEdge e = new BaseEdge(false, nextE++);
            tok = "e" + el(e) + ":" + vl(vs.get(si)) + ">" + vl(vs.get(ti)) + pm(g.addEdge(vs.get(si), vs.get(ti), e));
        } else if (k < 60) {
            if (removedE.isEmpty()) { tok = "f"; }
            else {
                int i = rnd(r, removedE.size());
                BaseEdge e = removedE.get(i);
                SeqVertex s = vs.get(rnd(r, n)), d = vs.get(rnd(r, n));
                boolean ok = g.addEdge(s, d, e);
                if (ok) removedE.remove(i);
                tok = "f" + el(e) + ":" + vl(s) + ">" + vl(d) + pm(ok);
            }
        } else if (k < 75) {
            if (m == 0) { tok = "d"; }
            else { BaseEdge e = es.get(rnd(r, m)); boolean ok = g.removeEdge(e); removedE.add(e); tok = "d" + el(e) + pm(ok); }
        } else if (k < 80) {
            SeqVertex s = vs.get(rnd(r, n)), d = vs.get(rnd(r, n));
            BaseEdge e = g.removeEdge(s, d);
            if (e != null) removedE.add(e);
            tok = "u" + vl(s) + ">" + vl(d) + "=" + (e == null ? "-" : Integer.toString(el(e)));
        } else if (k < 88) {
            if (!removedV.isEmpty() && rnd(r, 10) == 0) {
                SeqVertex v = removedV.get(rnd(r, removedV.size()));
                tok = "k" + vl(v) + pm(g.removeVertex(v));
            } else {
                SeqVertex v = vs.get(rnd(r, n));
                boolean ok = g.removeVertex(v);
                removedV.add(v);
                tok = "k" + vl(v) + pm(ok);
            }
        } else if (k < 92) {
            int cnt = rnd(r, Math.min(n, 4) + 1);
            List<SeqVertex> pool = new ArrayList<>(vs), pick = new ArrayList<>();
            for (int i = 0; i < cnt; i++) pick.add(pool.remove(rnd(r, pool.size())));
            boolean ok = g.removeAllVertices(pick);
            removedV.addAll(pick);
            tok = "K" + pick.stream().map(v -> Integer.toString(vl(v))).collect(Collectors.joining(",")) + pm(ok);
        } else if (k < 96) {
            int cnt = rnd(r, Math.min(m, 4) + 1);
            List<BaseEdge> pool = new ArrayList<>(es), pick = new ArrayList<>();
            for (int i = 0; i < cnt; i++) pick.add(pool.remove(rnd(r, pool.size())));
            boolean ok = g.removeAllEdges(pick);
            removedE.addAll(pick);
            tok = "D" + joinE(pick) + pm(ok);
        } else {
            g = g.clone();
            tok = "c";
        }
        t.append(tok).append('/').append(g.vertexSet().size()).append(',').append(g.edgeSet().size()).append(',')
         .append(new CycleDetector<>(g).detectCycles() ? 1 : 0).append(' ');
    }
    return t.toString() + "| " + digraphState(g);
}

// ---------------------------------------------------------------------------------------------
// basegraph: BaseGraph<MultiDeBruijnVertex, MultiSampleEdge> (the read-threading graph's types)
// built from labelled specs; vertices and edges are named by their spec index.
// ---------------------------------------------------------------------------------------------
class KGraph extends BaseGraph<MultiDeBruijnVertex, MultiSampleEdge> {
    KGraph(int k) { super(k, (a, b) -> new MultiSampleEdge(false, 1, 1)); }
    @Override public KGraph clone() { return (KGraph) super.clone(); }
}

IdentityHashMap<Object, Integer> LABEL = new IdentityHashMap<>();
int lab(Object o) { Integer i = LABEL.get(o); return i == null ? -1 : i; }
String labOrDash(Object o) { return o == null ? "-" : Integer.toString(lab(o)); }
String labs(Collection<?> c) { return c.stream().map(o -> Integer.toString(lab(o))).collect(Collectors.joining(",")); }
String bstr(byte[] b) { return b == null ? "null" : new String(b); }

byte[] randBases(XorShift64 g, int n) {
    byte[] b = new byte[n];
    for (int i = 0; i < n; i++) b[i] = (byte) "ACGT".charAt(rnd(g, 4));
    return b;
}

// insertion shuffle: element i goes to position rnd(i + 1)
List<Integer> shuffled(XorShift64 r, int n) {
    List<Integer> out = new ArrayList<>();
    for (int i = 0; i < n; i++) out.add(rnd(r, i + 1), i);
    return out;
}

String kState(KGraph g) {
    StringBuilder sb = new StringBuilder("V:").append(labs(g.vertexSet()));
    sb.append(" E:").append(g.edgeSet().stream().map(e -> lab(e) + ":" + lab(g.getEdgeSource(e)) + ">" + lab(g.getEdgeTarget(e))).collect(Collectors.joining(",")));
    sb.append(" A:").append(g.vertexSet().stream().map(v -> lab(v) + "o" + labs(g.outgoingEdgesOf(v)) + "i" + labs(g.incomingEdgesOf(v))).collect(Collectors.joining(";")));
    return sb.toString();
}

String seqState(SeqGraph sg) {
    List<SeqVertex> sv = new ArrayList<>(sg.vertexSet());
    Map<SeqVertex, Integer> idx = new IdentityHashMap<>();
    for (int i = 0; i < sv.size(); i++) idx.put(sv.get(i), i);
    StringBuilder sb = new StringBuilder("[");
    sb.append(sv.stream().map(v -> v.getSequenceString()).collect(Collectors.joining(",")));
    sb.append("|");
    sb.append(sg.edgeSet().stream().map(e -> idx.get(sg.getEdgeSource(e)) + ">" + idx.get(sg.getEdgeTarget(e)) + "x" + e.getMultiplicity() + (e.isRef() ? "r" : "")).collect(Collectors.joining(",")));
    sb.append("|o");
    sb.append(sv.stream().map(v -> sg.outgoingEdgesOf(v).stream().map(e -> Integer.toString(idx.get(sg.getEdgeTarget(e)))).collect(Collectors.joining("."))).collect(Collectors.joining(",")));
    return sb.append("]").toString();
}

MultiSampleEdge heaviest(Set<MultiSampleEdge> es) {
    return es.size() == 1 ? es.iterator().next() : es.stream().max(Comparator.comparingInt(MultiSampleEdge::getMultiplicity)).get();
}

String kQueries(KGraph g) {
    StringBuilder sb = new StringBuilder("S:").append(labs(g.getSources()));
    sb.append(" K:").append(labs(g.getSinks()));
    MultiDeBruijnVertex rs = g.getReferenceSourceVertex(), rk = g.getReferenceSinkVertex();
    sb.append(" RS:").append(labOrDash(rs)).append(" RK:").append(labOrDash(rk));
    sb.append(" Q:");
    List<String> per = new ArrayList<>();
    for (MultiDeBruijnVertex v : g.vertexSet()) {
        StringBuilder q = new StringBuilder();
        q.append(lab(v)).append('=').append(g.isReferenceNode(v) ? 1 : 0).append(g.isRefSource(v) ? 1 : 0).append(g.isRefSink(v) ? 1 : 0);
        q.append('n').append(labOrDash(g.getNextReferenceVertex(v)));
        q.append('N').append(labOrDash(g.getNextReferenceVertex(v, true, Optional.empty())));
        Set<MultiSampleEdge> out = g.outgoingEdgesOf(v);
        q.append('B').append(out.isEmpty() ? "-" : labOrDash(g.getNextReferenceVertex(v, true, Optional.of(out.iterator().next()))));
        q.append('p').append(labOrDash(g.getPrevReferenceVertex(v)));
        q.append('o').append(labs(g.outgoingVerticesOf(v)));
        q.append('i').append(labs(g.incomingVerticesOf(v)));
        q.append('h').append(g.incomingEdgesOf(v).isEmpty() ? "-" : Integer.toString(lab(heaviest(g.incomingEdgesOf(v)))));
        q.append('H').append(out.isEmpty() ? "-" : Integer.toString(lab(heaviest(out))));
        q.append('a').append(bstr(g.getAdditionalSequence(v)));
        per.add(q.toString());
    }
    sb.append(String.join(";", per));
    sb.append(" C:").append(g.hasCycles() ? 1 : 0);
    if (rs != null && rk != null) {
        sb.append(" RB:");
        sb.append(bstr(g.getReferenceBytes(rs, rk, false, false))).append(',');
        sb.append(bstr(g.getReferenceBytes(rs, rk, false, true))).append(',');
        sb.append(bstr(g.getReferenceBytes(rs, rk, true, false))).append(',');
        sb.append(bstr(g.getReferenceBytes(rs, rk, true, true)));
    }
    sb.append(" SG:").append(seqState(g.toSequenceGraph()));
    return sb.toString();
}

String excKind(IllegalStateException e) {
    String msg = e.getMessage();
    if (msg.startsWith("Graph must have ref source and sink")) return "EXC0";
    if (msg.startsWith("Should have eliminated all but the reference sink")) return "EXC1";
    if (msg.startsWith("Should have eliminated all but the reference source")) return "EXC2";
    return "EXC?" + msg;
}

String removePaths(BaseGraph<?, ?> g) {
    try { g.removePathsNotConnectedToRef(); return "ok"; }
    catch (IllegalStateException e) { return excKind(e); }
}

String basegraphCase(XorShift64 r) {
    LABEL.clear();
    int k = 1 + rnd(r, 4);
    int nRef = 1 + rnd(r, 8);
    int nRef2 = rnd(r, 100) < 15 ? 1 + rnd(r, 4) : 0;
    int nExtra = rnd(r, 10);
    int total = nRef + nRef2 + nExtra;
    List<byte[]> kmers = new ArrayList<>();
    for (int i = 0; i < total; i++) kmers.add(randBases(r, k));
    KGraph g = new KGraph(k);
    List<MultiDeBruijnVertex> vs = new ArrayList<>();
    for (int i = 0; i < total; i++) { MultiDeBruijnVertex v = new MultiDeBruijnVertex(kmers.get(i)); vs.add(v); LABEL.put(v, i); }
    for (int i : shuffled(r, total)) g.addVertex(vs.get(i));
    // edge specs: chain 1, chain 2, random non-reference edges
    List<int[]> specs = new ArrayList<>();   // {src, tgt, isRef, multiplicity}
    for (int i = 0; i + 1 < nRef; i++) specs.add(new int[] { i, i + 1, 1, 1 + rnd(r, 3) });
    for (int i = 0; i + 1 < nRef2; i++) specs.add(new int[] { nRef + i, nRef + i + 1, 1, 1 + rnd(r, 3) });
    int nRand = rnd(r, 16);
    for (int i = 0; i < nRand; i++) specs.add(new int[] { rnd(r, total), rnd(r, total), 0, 1 + rnd(r, 3) });
    StringBuilder added = new StringBuilder();
    for (int i : shuffled(r, specs.size())) {
        int[] s = specs.get(i);
        MultiSampleEdge e = new MultiSampleEdge(s[2] == 1, s[3], 1);
        LABEL.put(e, i);
        added.append(g.addEdge(vs.get(s[0]), vs.get(s[1]), e) ? '+' : '-');
    }
    StringBuilder out = new StringBuilder();
    out.append("k").append(k).append(" add:").append(added).append(" | ").append(kState(g)).append(" | ").append(kQueries(g));
    int op = rnd(r, 6);
    out.append(" | OP").append(op).append(' ');
    switch (op) {
        case 0: g.removeSingletonOrphanVertices(); out.append("ok"); break;
        case 1: g.removeVerticesNotConnectedToRefRegardlessOfEdgeDirection(); out.append("ok"); break;
        case 2: out.append(removePaths(g)); break;
        case 3: g.cleanNonRefPaths(); out.append("ok"); break;
        case 4: {
            KGraph c = g.clone();
            int mod = rnd(r, 4);
            List<MultiDeBruijnVertex> cv = new ArrayList<>(c.vertexSet());
            List<MultiSampleEdge> ce = new ArrayList<>(c.edgeSet());
            if (mod == 1 && !cv.isEmpty()) c.removeVertex(cv.get(rnd(r, cv.size())));
            if (mod == 2) { MultiDeBruijnVertex v = new MultiDeBruijnVertex(randBases(r, k)); LABEL.put(v, 1000); c.addVertex(v); }
            if (mod == 3 && !ce.isEmpty()) c.removeEdge(ce.get(rnd(r, ce.size())));
            out.append("m").append(mod).append(" ge").append(BaseGraph.graphEquals(g, c) ? 1 : 0).append(BaseGraph.graphEquals(c, g) ? 1 : 0);
            out.append(" clone ").append(kState(c));
            break;
        }
        default: {
            SeqGraph sg = g.toSequenceGraph();
            out.append("ge").append(BaseGraph.graphEquals(sg, g.toSequenceGraph()) ? 1 : 0).append(' ');
            sg.cleanNonRefPaths();
            out.append(seqState(sg)).append(' ');
            sg.removeSingletonOrphanVertices();
            out.append(seqState(sg)).append(' ');
            sg.removeVerticesNotConnectedToRefRegardlessOfEdgeDirection();
            out.append(seqState(sg)).append(' ');
            out.append(removePaths(sg)).append(' ').append(seqState(sg));
        }
    }
    out.append(" | ").append(kState(g)).append(" | ").append(kQueries(g));
    return out.toString();
}

void runSection(String name, long seed, java.util.function.Function<XorShift64, String> gen, List<String> values, List<String> digests) {
    XorShift64 r = new XorShift64(seed);
    Fnv64 d = new Fnv64();
    for (int i = 0; i < N_CASES; i++) {
        String s = gen.apply(r);
        if (i < N_EXPLICIT) values.add(name + "\t" + i + "\t" + s);
        d.bytes(s.getBytes());
        d.bytes(new byte[] { '\n' });
    }
    digests.add(name + "\t" + N_CASES + "\t" + String.format("%016x", d.finish()));
}

List<String> values = new ArrayList<>();
List<String> digests = new ArrayList<>();
runSection("digraph", SEED ^ 0x4444, r -> digraphCase(r), values, digests);
runSection("basegraph", SEED ^ 0x5555, r -> basegraphCase(r), values, digests);
Files.write(Paths.get(OUT_DIR + "jgrapht_values.tsv"), values);
Files.write(Paths.get(OUT_DIR + "jgrapht_digests.tsv"), digests);
digests.forEach(System.out::println);
/exit
