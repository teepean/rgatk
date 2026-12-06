// SPDX-License-Identifier: GPL-3.0-or-later
//
// Black-box validation of the clean-room PriorityQueue / max-min tie specification in
// docs/superpowers/research/2026-12-05-java-behaviour-specs/priority-queue.md.
//
// Contains no JDK source. `SpecPQ` below is written from the spec (binary heap rules stated in
// the spec's own words) and is compared against the real java.util.PriorityQueue on random
// operation sequences, checking every return value and the full backing-array order (observed
// through toArray(), i.e. iteration order) after every operation.
//
// Run:  $(brew --prefix openjdk@17)/bin/jshell -q scripts/oracle/java-fixtures-pq.jsh
// Optional: PQ_FIXTURE_OUT=/path/pq_order.tsv writes 2000 generated cases (format in the spec, section 10).
// Optional: PQ_FIXTURE_CASES=N number of explicit cases written by PQ_FIXTURE_OUT (default 2000; committed file uses 300).
// Optional: PQ_DIGEST_OUT=/path/priority_queue_digest.tsv drives the REAL java.util.PriorityQueue with
//   100000 XorShift64-generated sequences and writes the Fnv64 digest (Rust twin: crates/rgatk-java/tests/priority_queue.rs).
// Optional: PQ_SEQUENCES=N overrides the number of random sequences (default 100000).

import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import java.io.*;

// Element: ordered by key only; equals() compares key only (so remove(Object) can hit any of
// several equal elements); the tag records insertion number and identifies the instance.
class E implements Comparable<E> {
    final int k, t;
    E(int k, int t) { this.k = k; this.t = t; }
    public int compareTo(E o) { return Integer.compare(k, o.k); }
    public boolean equals(Object o) { return o instanceof E && ((E) o).k == k; }
    public int hashCode() { return k; }
    public String toString() { return k + "/" + t; }
}

// Model written from the spec.
class SpecPQ {
    final ArrayList<E> a = new ArrayList<>();
    final Comparator<E> c;
    SpecPQ(Comparator<E> c) { this.c = c == null ? Comparator.naturalOrder() : c; }
    void up(int i, E x) {
        while (i > 0) {
            int p = (i - 1) / 2;
            if (c.compare(x, a.get(p)) >= 0) break;
            a.set(i, a.get(p)); i = p;
        }
        a.set(i, x);
    }
    void down(int i, E x) {
        int n = a.size();
        while (true) {
            int l = 2 * i + 1;
            if (l >= n) break;
            int ch = l;
            if (l + 1 < n && c.compare(a.get(l + 1), a.get(l)) < 0) ch = l + 1;
            if (c.compare(x, a.get(ch)) <= 0) break;
            a.set(i, a.get(ch)); i = ch;
        }
        a.set(i, x);
    }
    boolean add(E x) { a.add(x); up(a.size() - 1, x); return true; }
    E peek() { return a.isEmpty() ? null : a.get(0); }
    E poll() {
        if (a.isEmpty()) return null;
        E r = a.get(0);
        E x = a.remove(a.size() - 1);
        if (!a.isEmpty()) down(0, x);
        return r;
    }
    void removeAt(int i) {
        int last = a.size() - 1;
        E x = a.remove(last);
        if (i == last) return;
        down(i, x);
        if (a.get(i) == x) up(i, x);
    }
    boolean remove(Object o) {
        for (int i = 0; i < a.size(); i++) if (o.equals(a.get(i))) { removeAt(i); return true; }
        return false;
    }
    boolean addAll(Collection<E> xs) { boolean ch = false; for (E x : xs) ch |= add(x); return ch; }
}

String arr(Object[] xs) { return Arrays.stream(xs).map(String::valueOf).collect(Collectors.joining(" ")); }
boolean sameArr(PriorityQueue<E> q, SpecPQ m) {
    Object[] r = q.toArray();
    if (r.length != m.a.size()) return false;
    for (int i = 0; i < r.length; i++) if (r[i] != m.a.get(i)) return false;   // identity
    // iterator(), stream() and toString() must agree with toArray()
    Iterator<E> it = q.iterator();
    for (int i = 0; i < r.length; i++) if (it.next() != r[i]) return false;
    if (!q.toString().equals(m.a.toString())) return false;
    return true;
}

final Comparator<E> BYKEY = Comparator.comparingInt(e -> e.k);

// Runs one random sequence; returns null on match, or a description of the first mismatch.
// If fx != null, appends a fixture line.
String runOne(Random rnd, StringBuilder fx) {
    int ctor = rnd.nextInt(4);
    int cap = 1 + rnd.nextInt(20);
    PriorityQueue<E> q;
    SpecPQ m;
    String ctorName;
    switch (ctor) {
        case 0: q = new PriorityQueue<>(); m = new SpecPQ(null); ctorName = "-"; break;
        case 1: q = new PriorityQueue<>(cap); m = new SpecPQ(null); ctorName = "cap=" + cap; break;
        case 2: q = new PriorityQueue<>(BYKEY); m = new SpecPQ(BYKEY); ctorName = "cmp"; break;
        default: q = new PriorityQueue<>(cap, BYKEY); m = new SpecPQ(BYKEY); ctorName = "cap=" + cap + ",cmp"; break;
    }
    int[] ranges = {1, 2, 4, 10, 1000};
    int K = ranges[rnd.nextInt(ranges.length)];
    int nops = 1 + rnd.nextInt(80);
    int addBias = 40 + rnd.nextInt(50);
    int tag = 0;
    List<String> ops = new ArrayList<>(), outs = new ArrayList<>();
    for (int o = 0; o < nops; o++) {
        int r = rnd.nextInt(100);
        if (r < addBias) {
            int k = rnd.nextInt(K); E x = new E(k, tag++);
            q.add(x); m.add(x); ops.add("+" + k);
        } else if (r < addBias + 4) {
            int cnt = rnd.nextInt(5); List<E> xs = new ArrayList<>();
            for (int j = 0; j < cnt; j++) xs.add(new E(rnd.nextInt(K), tag++));
            boolean b1 = q.addAll(xs), b2 = m.addAll(xs);
            if (b1 != b2) return "addAll return";
            ops.add("A" + xs.stream().map(e -> String.valueOf(e.k)).collect(Collectors.joining(";")));
        } else if (r < addBias + 8) {
            E p1 = q.peek(), p2 = m.peek();
            if (p1 != p2) return "peek " + p1 + " vs " + p2;
            ops.add("K"); outs.add(String.valueOf(p1));
        } else if (r < addBias + 16) {
            int k = rnd.nextInt(K);
            boolean b1 = q.remove(new E(k, -1)), b2 = m.remove(new E(k, -1));
            if (b1 != b2) return "remove return";
            ops.add("-" + k); outs.add(String.valueOf(b1));
        } else {
            E p1 = q.poll(), p2 = m.poll();
            if (p1 != p2) return "poll " + p1 + " vs " + p2 + " ops " + ops;
            ops.add("P"); outs.add(String.valueOf(p1));
        }
        if (q.size() != m.a.size() || q.isEmpty() != m.a.isEmpty()) return "size";
        if (!sameArr(q, m)) return "array " + q + " vs " + m.a + " ops " + ops;
    }
    String fin = arr(q.toArray());
    if (fx != null) fx.append(ctorName).append('\t').append(String.join(",", ops)).append('\t')
            .append(outs.isEmpty() ? "-" : String.join(",", outs)).append('\t').append(fin.isEmpty() ? "-" : fin).append('\n');
    // drain
    while (!q.isEmpty()) { if (q.poll() != m.poll()) return "drain"; if (!sameArr(q, m)) return "drain array"; }
    if (m.poll() != null) return "drain size";
    return null;
}

int N = Integer.parseInt(Optional.ofNullable(System.getenv("PQ_SEQUENCES")).orElse("100000"));
Random rnd = new Random(20261206L);
int ok = 0; String firstBad = null;
for (int s = 0; s < N; s++) { String bad = runOne(rnd, null); if (bad == null) ok++; else if (firstBad == null) firstBad = bad; }
System.out.println("PriorityQueue: " + ok + " / " + N + " random sequences matched (every op + full array)" + (firstBad == null ? "" : " first mismatch: " + firstBad));

// ---- Stream.max/min and Collections.max/min ties: spec says the FIRST of the equal extremes in
// encounter (iteration) order is returned, for both max and min.
int mok = 0, MN = N;
String mbad = null;
for (int s = 0; s < MN; s++) {
    int n = 1 + rnd.nextInt(30), K = 1 + rnd.nextInt(4); int kind = rnd.nextInt(3);
    Collection<E> xs;
    if (kind == 0) {            // ArrayList: tag = list position, many key ties
        xs = new ArrayList<>();
        for (int i = 0; i < n; i++) xs.add(new E(rnd.nextInt(K), i));
    } else {                    // LinkedHashSet / HashSet: set-distinct keys k*1000+i, compared on k only
        xs = kind == 1 ? new LinkedHashSet<>() : new HashSet<>();
        for (int i = 0; i < n; i++) xs.add(new E(rnd.nextInt(K) * 1000 + i, i));
    }
    Comparator<E> cmp = kind == 0 ? BYKEY : Comparator.comparingInt(e -> e.k / 1000);
    List<E> order = new ArrayList<>(xs);
    E eMax = null, eMin = null;
    for (E x : order) {
        if (eMax == null || cmp.compare(x, eMax) > 0) eMax = x;
        if (eMin == null || cmp.compare(x, eMin) < 0) eMin = x;
    }
    boolean good = xs.stream().max(cmp).get() == eMax && xs.stream().min(cmp).get() == eMin
            && Collections.max(xs, cmp) == eMax && Collections.min(xs, cmp) == eMin;
    if (kind == 0) good &= Collections.max(xs) == eMax && Collections.min(xs) == eMin; // natural order
    if (good) mok++; else if (mbad == null) mbad = order.toString();
}
System.out.println("max/min ties: " + mok + " / " + MN + " random collections matched (first-in-encounter-order rule)" + (mbad == null ? "" : " first mismatch: " + mbad));

String fxOut = System.getenv("PQ_FIXTURE_OUT");
if (fxOut != null) {
    Random fr = new Random(7L); StringBuilder sb = new StringBuilder();
    sb.append("#ctor\tops\toutputs\tfinal_array\n");
    int fcases = Integer.parseInt(Optional.ofNullable(System.getenv("PQ_FIXTURE_CASES")).orElse("2000"));
    for (int i = 0; i < fcases; i++) if (runOne(fr, sb) != null) throw new IllegalStateException("fixture mismatch");
    try (Writer w = new FileWriter(fxOut)) { w.write(sb.toString()); }
    System.out.println("wrote " + fxOut);
}

// ---- Digest section. XorShift64 / Fnv64 match crates/rgatk-java/tests/common/mod.rs.
class XorShift64 {
    long s;
    XorShift64(long seed) { s = seed; }
    long nextLong() { s ^= s << 13; s ^= s >>> 7; s ^= s << 17; return s; }
}
class Fnv64 {
    long h = 0xcbf29ce484222325L;
    void i64(long v) { for (int i = 0; i < 8; i++) { h ^= (v >>> (8 * i)) & 0xff; h *= 0x100000001b3L; } }
}
void hashE(Fnv64 f, E e) { f.i64(e == null ? -1 : e.k); f.i64(e == null ? -1 : e.t); }

// Per sequence (one generator for the whole run, seed 0x9E3779B97F4A7C15): reversed = draw % 2 == 1
// (comparator key descending, else ascending); n = 1 + draw % 60; per op r = draw % 10:
//   r < 5 add(key = draw % 8, tag = running counter); r 5..7 poll; r == 8 peek;
//   r == 9 addAll of (draw % 4) elements, each key = draw % 8.
// Digest: every poll/peek result (key, tag; -1,-1 for null), then size and the iteration-order array
// (key, tag each), then the drain polls.
String pqDigest(int nseq) {
    var g = new XorShift64(0x9E3779B97F4A7C15L);
    var f = new Fnv64();
    for (int s = 0; s < nseq; s++) {
        boolean rev = Long.remainderUnsigned(g.nextLong(), 2) == 1;
        int n = 1 + (int) Long.remainderUnsigned(g.nextLong(), 60);
        PriorityQueue<E> q = new PriorityQueue<>(rev ? (a, b) -> Integer.compare(b.k, a.k) : (a, b) -> Integer.compare(a.k, b.k));
        int tag = 0;
        for (int o = 0; o < n; o++) {
            int r = (int) Long.remainderUnsigned(g.nextLong(), 10);
            if (r < 5) q.add(new E((int) Long.remainderUnsigned(g.nextLong(), 8), tag++));
            else if (r < 8) hashE(f, q.poll());
            else if (r == 8) hashE(f, q.peek());
            else {
                int c = (int) Long.remainderUnsigned(g.nextLong(), 4);
                var xs = new ArrayList<E>();
                for (int j = 0; j < c; j++) xs.add(new E((int) Long.remainderUnsigned(g.nextLong(), 8), tag++));
                q.addAll(xs);
            }
        }
        f.i64(q.size());
        for (E e : q) hashE(f, e);
        while (!q.isEmpty()) hashE(f, q.poll());
    }
    return Long.toHexString(f.h);
}
String digOut = System.getenv("PQ_DIGEST_OUT");
if (digOut != null) {
    String line = "priority_queue\t100000\t" + String.format("%016x", Long.parseUnsignedLong(pqDigest(100000), 16)) + "\n";
    try (Writer w = new FileWriter(digOut)) { w.write(line); }
    System.out.println("wrote " + digOut + ": " + line.trim());
}
/exit
