// Generates crates/rgatk-java/tests/data/hc/hash_order_tree.tsv: java.util.HashMap / HashSet
// iteration order on the oracle JVM (JDK 17) when bins become tree bins. Clean-room: the results
// are what the JVM's HashMap/HashSet return; the spec is
// docs/superpowers/research/2026-12-05-java-behaviour-specs/hashmap-tree-bins.md. Run from the repo
// root (no GATK classes and no reflection are needed):
//   "$(scripts/oracle/java-home)/bin/jshell" -J-Duser.language=en -J-Duser.country=US \
//     -R-Duser.language=en -R-Duser.country=US scripts/oracle/hash-order-tree-fixtures.jsh
//
// Row format (tab separated):  capacity \t shape \t operations \t result
//   capacity    "-" for new HashMap<>(), else n for new HashMap<>(n) (as in hash_order.tsv).
//   shape       the key class, which only matters for keys with equal hash codes in a tree bin:
//                 P  plain key, not Comparable;
//                 C  `final class CK implements Comparable<CK>`, compareTo = ascending numeric id;
//                 H  Haplotype-shaped: `class HK extends SA`, `class SA implements AL`,
//                    `interface AL extends Comparable<AL>` (as GATK Haplotype extends htsjdk
//                    SimpleAllele implements Allele extends Comparable<Allele>), compareTo on the
//                    allele bytes (htsjdk's compareBases);
//                 B  `class BK extends Base`, `class Base implements Comparable<Base>`.
//               Every shape's equals is "same id" and hashCode is the given hash.
//   operations  comma separated, applied in order to the current container:
//                 +id:hash   put(key) / add(key)
//                 -id:hash   remove(key)
//                 !id:hash   iterator removal: iterate the keys, call Iterator.remove() on the key
//                 /id:hash;id:hash;...   keys.removeAll(List.of(those keys, in that order))
//                 &          container = new HashMap<>(container)            (map only)
//                 P          container = new HashMap<>(); putAll(container)   (map only)
//                 Qn         container = new HashMap<>(n); putAll(container)  (map only)
//                 S          container = new HashSet<>(keys of container)
//                 @          container = new HashMap<>(); put every key in iteration order
//                            (GATK's AlleleLikelihoods.removeAllelesToSubset)
//               A key id always carries the same hash; different ids may share a hash.
//   result      the ids in iteration order (empty for an empty container), or NONDET when the
//               spec's tie rule applies (two unequal keys with equal hash codes had to be ordered
//               inside a tree bin and the key class is not self-comparable): the order then
//               depends on System.identityHashCode and is not reproducible.
//
// Self-checks (the script throws if any fails): every row is also computed by CleanRoomModel, a
// model written from the spec (not from JDK code), fed the real identity hash codes of the key
// objects, and must equal the JVM's order; deterministic rows must give the same order when the
// key objects are created in a shuffled order after extra identity-hash requests (3 variants) and,
// when no two keys share a hash, for all four shapes.
import java.nio.file.*;
import java.util.*;

String OUT = "crates/rgatk-java/tests/data/hc/hash_order_tree.tsv";

interface Key { int id(); int h(); }
final class PK implements Key {
    final int id, hash; PK(int i, int h) { id = i; hash = h; }
    public int id() { return id; } public int h() { return hash; }
    public boolean equals(Object o) { return o instanceof PK k && k.id == id; }
    public int hashCode() { return hash; }
}
final class CK implements Key, Comparable<CK> {
    final int id, hash; CK(int i, int h) { id = i; hash = h; }
    public int id() { return id; } public int h() { return hash; }
    public boolean equals(Object o) { return o instanceof CK k && k.id == id; }
    public int hashCode() { return hash; }
    public int compareTo(CK o) { return Integer.compare(id, o.id); }
}
interface AL extends Comparable<AL> { byte[] bases(); }
class SA implements AL {
    final byte[] bases; SA(byte[] b) { bases = b; }
    public byte[] bases() { return bases; }
    public int compareTo(AL o) {
        byte[] ob = o.bases();
        if (bases == ob) return 0;
        int stop = Math.min(ob.length, bases.length);
        for (int i = 0; i < stop; i++) { int d = bases[i] - ob[i]; if (d != 0) return d < 0 ? -1 : 1; }
        return Integer.compare(bases.length, ob.length);
    }
    public boolean equals(Object o) { return o instanceof AL a && Arrays.equals(bases, a.bases()); }
    public int hashCode() { return Arrays.hashCode(bases); }
}
final class HK extends SA implements Key {
    final int id, hash;
    HK(int i, int h) { super(new byte[]{(byte) (i >>> 24), (byte) (i >>> 16), (byte) (i >>> 8), (byte) i}); id = i; hash = h; }
    public int id() { return id; } public int h() { return hash; }
    public boolean equals(Object o) { return o instanceof HK k && k.id == id; }
    public int hashCode() { return hash; }
}
class Base implements Comparable<Base> {
    final int id; Base(int i) { id = i; }
    public int compareTo(Base o) { return Integer.compare(id, o.id); }
}
final class BK extends Base implements Key {
    final int hash; BK(int i, int h) { super(i); hash = h; }
    public int id() { return id; } public int h() { return hash; }
    public boolean equals(Object o) { return o instanceof BK k && k.id == id; }
    public int hashCode() { return hash; }
}
Key mk(char shape, int id, int h) {
    switch (shape) {
        case 'P': return new PK(id, h);
        case 'C': return new CK(id, h);
        case 'H': return new HK(id, h);
        case 'B': return new BK(id, h);
    }
    throw new IllegalArgumentException("shape " + shape);
}

class Op { char k; int[] ids; int[] hs; int n; }
List<Op> parseOps(String ops) {
    var l = new ArrayList<Op>();
    if (ops.isEmpty()) return l;
    for (String s : ops.split(",")) {
        Op o = new Op(); o.k = s.charAt(0); String r = s.substring(1);
        if (o.k == '+' || o.k == '-' || o.k == '!' || o.k == '/') {
            String[] e = r.split(";");
            o.ids = new int[e.length]; o.hs = new int[e.length];
            for (int i = 0; i < e.length; i++) { String[] p = e[i].split(":"); o.ids[i] = Integer.parseInt(p[0]); o.hs[i] = Integer.parseInt(p[1]); }
        } else if (o.k == 'Q') o.n = Integer.parseInt(r);
        l.add(o);
    }
    return l;
}

// ---------------------------------------------------------------------------------------------
// The oracle: the JVM's own HashMap / HashSet.
// ---------------------------------------------------------------------------------------------
@SuppressWarnings("unchecked") Collection<Key> keysOf(Object c) { return c instanceof HashMap ? ((HashMap<Key, Boolean>) c).keySet() : (HashSet<Key>) c; }
@SuppressWarnings("unchecked") HashMap<Key, Boolean> mapOf(Object c) {
    if (c instanceof HashMap) return (HashMap<Key, Boolean>) c;
    throw new IllegalStateException("map operation on a HashSet");
}

// perturb = 0: key objects created in first-use order. perturb > 0: created in a shuffled order,
// after and between extra identity-hash requests, so their identity hash codes differ.
@SuppressWarnings("unchecked") String oracle(int cap, char shape, String ops, int perturb, Map<Integer, Key> objs) {
    var pl = parseOps(ops);
    var hashOf = new LinkedHashMap<Integer, Integer>();
    for (Op o : pl) if (o.ids != null) for (int i = 0; i < o.ids.length; i++) hashOf.putIfAbsent(o.ids[i], o.hs[i]);
    var idList = new ArrayList<>(hashOf.keySet());
    Random r = new Random(perturb);
    if (perturb > 0) {
        Collections.shuffle(idList, r);
        int noise = 1 + r.nextInt(1000);
        for (int i = 0; i < noise; i++) System.identityHashCode(new Object());
    }
    objs.clear();
    for (int id : idList) {
        Key k = mk(shape, id, hashOf.get(id));
        objs.put(id, k);
        if (perturb > 0 && r.nextBoolean()) System.identityHashCode(new Object());
        System.identityHashCode(k);
    }
    Object c = cap < 0 ? new HashMap<Key, Boolean>() : new HashMap<Key, Boolean>(cap);
    for (Op o : pl) {
        switch (o.k) {
            case '+': { Key k = objs.get(o.ids[0]); if (c instanceof HashMap) mapOf(c).put(k, true); else ((HashSet<Key>) c).add(k); break; }
            case '-': { Key k = objs.get(o.ids[0]); if (c instanceof HashMap) mapOf(c).remove(k); else ((HashSet<Key>) c).remove(k); break; }
            case '!': { Key t = objs.get(o.ids[0]); var it = keysOf(c).iterator(); while (it.hasNext()) if (it.next().equals(t)) { it.remove(); break; } break; }
            case '/': { var l = new ArrayList<Key>(); for (int id : o.ids) l.add(objs.get(id)); keysOf(c).removeAll(l); break; }
            case '&': c = new HashMap<Key, Boolean>(mapOf(c)); break;
            case 'P': { var m = new HashMap<Key, Boolean>(); m.putAll(mapOf(c)); c = m; break; }
            case 'Q': { var m = new HashMap<Key, Boolean>(o.n); m.putAll(mapOf(c)); c = m; break; }
            case 'S': c = new HashSet<Key>(keysOf(c)); break;
            case '@': { var m = new HashMap<Key, Boolean>(); for (Key k : keysOf(c)) m.put(k, true); c = m; break; }
            default: throw new IllegalArgumentException("op " + o.k);
        }
    }
    var sb = new StringBuilder();
    for (Key k : keysOf(c)) { if (sb.length() > 0) sb.append(','); sb.append(k.id()); }
    return sb.toString();
}

// ---------------------------------------------------------------------------------------------
// CleanRoomModel: the rules of hashmap-order.md and hashmap-tree-bins.md, written from the specs
// (no JDK code). Used only to check the specs against the JVM and to label NONDET rows.
// ---------------------------------------------------------------------------------------------
int spreadHash(int h) { return h ^ (h >>> 16); }
int pow2AtLeast(int n) { int c = 1; while (c < n && c < (1 << 30)) c <<= 1; return c; }

class Nd { Key k; int sh; Nd l, r, p; boolean red; }
class Bn { ArrayList<Key> list = new ArrayList<>(); Nd root; ArrayList<Nd> order; boolean tree() { return order != null; } }

class CleanRoomModel {
    final boolean selfComparable; final Map<Key, Integer> ident; boolean tie = false;
    Bn[] tab; final int initCap; int size;
    CleanRoomModel(int initCap, boolean selfComparable, Map<Key, Integer> ident) { this.initCap = initCap; this.selfComparable = selfComparable; this.ident = ident; }
    int threshold() { return (int) ((long) tab.length * 3 / 4); }
    List<Key> keys() {
        var out = new ArrayList<Key>();
        if (tab != null) for (Bn b : tab) if (b != null) { if (b.tree()) for (Nd n : b.order) out.add(n.k); else out.addAll(b.list); }
        return out;
    }
    // tree order: signed spread hash, then compareTo for self-comparable keys, else the tie-break
    int dir(Key k, int sh, Nd p) {
        if (sh != p.sh) return sh < p.sh ? -1 : 1;
        if (selfComparable) { int c = Integer.compare(k.id(), p.k.id()); if (c != 0) return c; }
        tie = true;
        int d = k.getClass().getName().compareTo(p.k.getClass().getName());
        if (d != 0) return d;
        return ident.get(k) <= ident.get(p.k) ? -1 : 1;
    }
    void rotL(Bn b, Nd x) { Nd y = x.r; x.r = y.l; if (y.l != null) y.l.p = x; y.p = x.p;
        if (x.p == null) { b.root = y; y.red = false; } else if (x.p.l == x) x.p.l = y; else x.p.r = y; y.l = x; x.p = y; }
    void rotR(Bn b, Nd x) { Nd y = x.l; x.l = y.r; if (y.r != null) y.r.p = x; y.p = x.p;
        if (x.p == null) { b.root = y; y.red = false; } else if (x.p.r == x) x.p.r = y; else x.p.l = y; y.r = x; x.p = y; }
    void fixInsert(Bn b, Nd x) {
        x.red = true;
        while (true) {
            Nd xp = x.p;
            if (xp == null) { x.red = false; b.root = x; return; }
            Nd g = xp.p;
            if (!xp.red || g == null) return;
            boolean left = xp == g.l; Nd u = left ? g.r : g.l;
            if (u != null && u.red) { u.red = false; xp.red = false; g.red = true; x = g; continue; }
            if (left && x == xp.r) { x = xp; rotL(b, x); xp = x.p; }
            else if (!left && x == xp.l) { x = xp; rotR(b, x); xp = x.p; }
            xp.red = false; g.red = true; if (left) rotR(b, g); else rotL(b, g);
        }
    }
    void fixDelete(Bn b, Nd x) {
        while (true) {
            if (x == b.root) return;
            Nd xp = x.p;
            if (x.red) { x.red = false; return; }
            boolean left = xp.l == x;
            Nd s = left ? xp.r : xp.l;
            if (s != null && s.red) { s.red = false; xp.red = true; if (left) rotL(b, xp); else rotR(b, xp); xp = x.p; s = left ? xp.r : xp.l; }
            if (s == null) { x = xp; continue; }
            Nd near = left ? s.l : s.r, far = left ? s.r : s.l;
            if ((far == null || !far.red) && (near == null || !near.red)) { s.red = true; x = xp; continue; }
            if (far == null || !far.red) {
                near.red = false; s.red = true; if (left) rotR(b, s); else rotL(b, s);
                s = left ? xp.r : xp.l; far = left ? s.r : s.l;
            }
            s.red = xp.red; if (far != null) far.red = false; xp.red = false;
            if (left) rotL(b, xp); else rotR(b, xp);
            return;
        }
    }
    void rootFirst(Bn b) { if (b.order.get(0) != b.root) { b.order.remove(b.root); b.order.add(0, b.root); } }
    Bn treeify(List<Key> keys) {
        Bn b = new Bn(); b.list = null; b.order = new ArrayList<>();
        for (Key k : keys) {
            Nd x = new Nd(); x.k = k; x.sh = spreadHash(k.h()); b.order.add(x);
            if (b.root == null) { b.root = x; continue; }
            Nd p = b.root;
            while (true) { int d = dir(k, x.sh, p); Nd c = d < 0 ? p.l : p.r; if (c == null) { x.p = p; if (d < 0) p.l = x; else p.r = x; break; } p = c; }
            fixInsert(b, x);
        }
        rootFirst(b);
        return b;
    }
    void put(Key k) {
        if (tab == null) tab = new Bn[initCap];
        int sh = spreadHash(k.h()), i = sh & (tab.length - 1);
        if (tab[i] == null) tab[i] = new Bn();
        Bn b = tab[i];
        if (b.tree()) {
            for (Nd n : b.order) if (n.k.equals(k)) return;
            Nd x = new Nd(); x.k = k; x.sh = sh; Nd p = b.root;
            while (true) { int d = dir(k, sh, p); Nd c = d < 0 ? p.l : p.r; if (c == null) { x.p = p; if (d < 0) p.l = x; else p.r = x; break; } p = c; }
            b.order.add(b.order.indexOf(p) + 1, x);
            fixInsert(b, x); rootFirst(b);
        } else {
            for (Key e : b.list) if (e.equals(k)) return;
            int before = b.list.size(); b.list.add(k);
            if (before >= 8) { if (tab.length < 64) grow(); else tab[i] = treeify(b.list); }
        }
        if (++size > threshold()) grow();
    }
    void grow() {
        int c = tab.length; if (c >= (1 << 30)) return;
        Bn[] nt = new Bn[2 * c];
        for (int j = 0; j < c; j++) {
            Bn b = tab[j]; if (b == null) continue;
            var lo = new ArrayList<Key>(); var hi = new ArrayList<Key>();
            if (b.tree()) for (Nd n : b.order) ((n.sh & c) == 0 ? lo : hi).add(n.k);
            else for (Key k : b.list) ((spreadHash(k.h()) & c) == 0 ? lo : hi).add(k);
            nt[j] = half(b, lo, hi); nt[j + c] = half(b, hi, lo);
        }
        tab = nt;
    }
    Bn half(Bn b, List<Key> mine, List<Key> other) {
        if (mine.isEmpty()) return null;
        if (!b.tree() || mine.size() <= 6) { Bn x = new Bn(); x.list = new ArrayList<>(mine); return x; }
        return other.isEmpty() ? b : treeify(mine);
    }
    void remove(Key k, boolean byIterator) {
        if (tab == null) return;
        int i = spreadHash(k.h()) & (tab.length - 1); Bn b = tab[i]; if (b == null) return;
        if (!b.tree()) { if (b.list.remove(k)) { size--; if (b.list.isEmpty()) tab[i] = null; } return; }
        Nd z = null; for (Nd n : b.order) if (n.k.equals(k)) { z = n; break; }
        if (z == null) return;
        size--;
        b.order.remove(z);
        if (b.order.isEmpty()) { tab[i] = null; return; }
        Nd r = b.root;
        if (!byIterator && (r.r == null || r.l == null || r.l.l == null)) {
            Bn x = new Bn(); for (Nd n : b.order) x.list.add(n.k); tab[i] = x; return;
        }
        if (z.l != null && z.r != null) { // the in-order successor's key takes z's tree place
            Nd s = z.r; while (s.l != null) s = s.l;
            int at = b.order.indexOf(s);
            z.k = s.k; z.sh = s.sh; b.order.set(at, z); z = s;
        }
        Nd c = z.l != null ? z.l : z.r;
        if (c != null) {
            c.p = z.p;
            if (z.p == null) { b.root = c; c.red = false; } else if (z.p.l == z) z.p.l = c; else z.p.r = c;
            if (!z.red) fixDelete(b, c);
        } else {
            if (!z.red) fixDelete(b, z);
            if (z.p != null) { if (z.p.l == z) z.p.l = null; else z.p.r = null; }
        }
        if (!byIterator) rootFirst(b);
    }
}

// Model run of one row; tie[0] reports the NONDET rule.
String model(int cap, char shape, String ops, Map<Integer, Key> objs, boolean[] tie) {
    var ident = new HashMap<Key, Integer>();
    for (Key k : objs.values()) ident.put(k, System.identityHashCode(k));
    boolean sc = shape == 'C';
    var m = new CleanRoomModel(cap < 0 ? 16 : pow2AtLeast(cap), sc, ident);
    boolean anyTie = false;
    for (Op o : parseOps(ops)) {
        switch (o.k) {
            case '+': m.put(objs.get(o.ids[0])); break;
            case '-': m.remove(objs.get(o.ids[0]), false); break;
            case '!': m.remove(objs.get(o.ids[0]), true); break;
            case '/': {
                var l = new ArrayList<Key>(); for (int id : o.ids) l.add(objs.get(id));
                if (m.size > l.size()) for (Key k : l) m.remove(k, false);
                else for (Key k : m.keys()) if (l.contains(k)) m.remove(k, true);
                break;
            }
            default: {
                var src = m.keys(); int s = src.size(); int t = (int) (s / 0.75f + 1.0f); int nc;
                switch (o.k) {
                    case '&': case 'P': nc = s > 0 ? pow2AtLeast(t) : 16; break;
                    case 'Q': nc = s > 0 && t > pow2AtLeast(o.n) ? pow2AtLeast(t) : pow2AtLeast(o.n); break;
                    case 'S': nc = pow2AtLeast(Math.max((int) (s / .75f) + 1, 16)); break;
                    case '@': nc = 16; break;
                    default: throw new IllegalArgumentException("op " + o.k);
                }
                anyTie |= m.tie;
                m = new CleanRoomModel(nc, sc, ident);
                for (Key k : src) m.put(k);
            }
        }
    }
    tie[0] = anyTie | m.tie;
    var sb = new StringBuilder();
    for (Key k : m.keys()) { if (sb.length() > 0) sb.append(','); sb.append(k.id()); }
    return sb.toString();
}

// ---------------------------------------------------------------------------------------------
// Rows
// ---------------------------------------------------------------------------------------------
int[] stats = new int[5]; // rows, NONDET rows, NONDET rows whose JVM order varied, deterministic rows with shared hashes, rows checked across shapes
List<String> rows = new ArrayList<>();
boolean hasSharedHash(String ops) {
    var h = new HashMap<Integer, Integer>();
    for (Op o : parseOps(ops)) if (o.ids != null) for (int i = 0; i < o.ids.length; i++) { Integer prev = h.putIfAbsent(o.hs[i], o.ids[i]); if (prev != null && prev != o.ids[i]) return true; }
    return false;
}
void row(int cap, char shape, String ops) {
    var objs = new HashMap<Integer, Key>();
    String got = oracle(cap, shape, ops, 0, objs);
    boolean[] tie = new boolean[1];
    String want = model(cap, shape, ops, objs, tie);
    if (!got.equals(want)) throw new IllegalStateException("spec model differs from the JVM: " + cap + " " + shape + " " + ops + "\n jvm   " + got + "\n model " + want);
    var seen = new TreeSet<String>(); seen.add(got);
    for (int p = 1; p <= 3; p++) {
        var o2 = new HashMap<Integer, Key>();
        String g = oracle(cap, shape, ops, p, o2);
        String w = model(cap, shape, ops, o2, new boolean[1]);
        if (!g.equals(w)) throw new IllegalStateException("spec model differs from the JVM (perturbation " + p + "): " + cap + " " + shape + " " + ops);
        seen.add(g);
    }
    String result;
    if (tie[0]) { result = "NONDET"; stats[1]++; if (seen.size() > 1) stats[2]++; }
    else {
        if (seen.size() > 1) throw new IllegalStateException("deterministic row varied: " + ops);
        result = got;
        if (hasSharedHash(ops)) stats[3]++;
        else {
            for (char s2 : "PCHB".toCharArray()) {
                String g = oracle(cap, s2, ops, 0, new HashMap<>());
                if (!g.equals(got)) throw new IllegalStateException("shape " + s2 + " differs without shared hashes: " + ops);
            }
            stats[4]++;
        }
    }
    stats[0]++;
    rows.add((cap < 0 ? "-" : String.valueOf(cap)) + "\t" + shape + "\t" + ops + "\t" + result);
}

// Raw hash code whose spread hash is s (the spread is its own inverse).
int rawOf(int s) { return s ^ (s >>> 16); }
String put(int id, int h) { return "+" + id + ":" + h; }
String del(int id, int h) { return "-" + id + ":" + h; }
String itdel(int id, int h) { return "!" + id + ":" + h; }
String join(List<String> l) { return String.join(",", l); }

// keys 0..n-1 with spread hashes (hi_j << 6) | low: one bin of a 64-bin table
List<String> bin64(int n, int low, int[] hi) { var l = new ArrayList<String>(); for (int j = 0; j < n; j++) l.add(put(j, rawOf((hi[j] << 6) | low))); return l; }
int[] seqHi(int n, int start, int step) { int[] a = new int[n]; for (int j = 0; j < n; j++) a[j] = start + j * step; return a; }

void handRows() {
    var hand = new ArrayList<Object[]>(); // {cap, ops}
    // 1. treeify: ascending, descending, scrambled high bits, other bins around, signed order
    for (int n = 8; n <= 12; n++) hand.add(new Object[]{64, join(bin64(n, 3, seqHi(n, 0, 1)))});
    for (int n = 9; n <= 12; n++) hand.add(new Object[]{64, join(bin64(n, 3, seqHi(n, n, -1)))});
    hand.add(new Object[]{64, join(bin64(9, 5, new int[]{7, 2, 9, 4, 1, 8, 3, 6, 5}))});
    hand.add(new Object[]{64, join(bin64(12, 5, new int[]{50, 3, 41, 17, 29, 8, 33, 12, 46, 21, 38, 2}))});
    { var l = new ArrayList<String>(); l.add(put(100, 1)); l.add(put(101, 63)); l.addAll(bin64(10, 3, seqHi(10, 1, 3))); l.add(put(102, 2)); hand.add(new Object[]{64, join(l)}); }
    { // spread hashes with the sign bit set sort first
        var l = new ArrayList<String>(); int[] hi = {5, 0x3FFFFFF, 2, 0x2000000, 9, 0x2000001, 1, 0x3000000, 4, 7};
        for (int j = 0; j < hi.length; j++) l.add(put(j, rawOf((hi[j] << 6) | 3))); hand.add(new Object[]{64, join(l)});
    }
    // long list formed below 64 buckets, treeified at 64 (hash_order.md example 4)
    { var l = new ArrayList<String>(); for (int j = 0; j < 12; j++) l.add(put(j, 64 * j + 3)); hand.add(new Object[]{-1, join(l)}); }
    { var l = new ArrayList<String>(); for (int j = 0; j < 12; j++) l.add(put(j, 128 * j + 3)); hand.add(new Object[]{-1, join(l)}); }
    hand.add(new Object[]{128, join(bin64(9, 3, seqHi(9, 0, 2)))});
    // 2. inserts into a tree bin: below all, above all, between, causing rotations at the root
    {
        var base = bin64(9, 3, seqHi(9, 10, 10)); // hi 10..90
        int[][] adds = {{5}, {95}, {45}, {15, 25, 35}, {91, 92, 93, 94, 96, 97, 98}, {1, 2, 3, 4, 6, 7, 8}, {55, 44, 66, 33, 77, 22, 88, 11}};
        for (int[] a : adds) { var l = new ArrayList<>(base); int id = 50; for (int h : a) l.add(put(id++, rawOf((h << 6) | 3))); hand.add(new Object[]{64, join(l)}); }
        var l = new ArrayList<>(base); l.add(put(3, rawOf((40 << 6) | 3))); l.add(put(0, rawOf((10 << 6) | 3))); hand.add(new Object[]{64, join(l)}); // re-puts
    }
    // 3. growth with tree bins: halves of sizes (a, b) by bit 6 of the spread hash
    for (int[] ab : new int[][]{{6, 6}, {7, 5}, {5, 7}, {7, 7}, {12, 0}, {0, 12}, {9, 3}, {6, 3}, {8, 8}}) {
        var l = new ArrayList<String>(); int id = 0;
        int a = ab[0], b = ab[1];
        for (int j = 0; j < Math.max(a, b); j++) {
            if (j < a) l.add(put(id++, rawOf(((2 * j + 2) << 7) | 3)));
            if (j < b) l.add(put(id++, rawOf(((2 * j + 3) << 7) | 64 | 3)));
        }
        if (a + b < 9) continue;
        for (int f = 0; id + f < 49; f++) l.add(put(1000 + f, f + 4)); // fillers (ids >= 1000) until the table grows to 128
        hand.add(new Object[]{64, join(l)});
        l.add("&"); hand.add(new Object[]{64, join(l)});
    }
    // 4. removal: of the root, of a leaf, of a node with two children; down to the untreeify point
    {
        var base = bin64(12, 3, seqHi(12, 1, 1));
        for (int victim : new int[]{3, 0, 7, 11, 5}) { var l = new ArrayList<>(base); l.add(del(victim, rawOf(((victim + 1) << 6) | 3))); hand.add(new Object[]{64, join(l)}); }
        var l = new ArrayList<>(base);
        for (int v : new int[]{3, 5, 1, 7, 9, 0, 2, 4, 6, 8}) { l.add(del(v, rawOf(((v + 1) << 6) | 3))); hand.add(new Object[]{64, join(l)}); }
        l = new ArrayList<>(base);
        for (int v = 11; v >= 0; v--) { l.add(del(v, rawOf(((v + 1) << 6) | 3))); if (v % 2 == 0) hand.add(new Object[]{64, join(l)}); }
        // removal, then the bin grows again: list again (no treeify until the next append to >= 8)
        l = new ArrayList<>(base); for (int v = 0; v < 8; v++) l.add(del(v, rawOf(((v + 1) << 6) | 3)));
        for (int j = 20; j < 30; j++) l.add(put(j, rawOf(((j + 1) << 6) | 3))); hand.add(new Object[]{64, join(l)});
        // iterator removal: the root is not moved to the front and the bin never becomes a list
        l = new ArrayList<>(base); l.add(itdel(3, rawOf((4 << 6) | 3))); hand.add(new Object[]{64, join(l)});
        l = new ArrayList<>(base);
        for (int v : new int[]{3, 5, 1, 7, 9, 0, 2, 4, 6, 8}) { l.add(itdel(v, rawOf(((v + 1) << 6) | 3))); hand.add(new Object[]{64, join(l)}); }
        l.add(put(40, rawOf((40 << 6) | 3))); l.add(put(41, rawOf((1 << 6) | 3))); hand.add(new Object[]{64, join(l)});
        l.add(del(10, rawOf((11 << 6) | 3))); hand.add(new Object[]{64, join(l)});
        // iterator removals then growth: a 1-key tree splits into a list
        l = new ArrayList<>(base); for (int v = 0; v < 11; v++) l.add(itdel(v, rawOf(((v + 1) << 6) | 3)));
        for (int f = 0; f < 48; f++) l.add(put(1000 + f, f + 4 + 65536)); hand.add(new Object[]{64, join(l)});
        // removeAll: through remove (set larger than the list) and through the iterator (not larger)
        String[] r3 = {"3:" + rawOf((4 << 6) | 3), "7:" + rawOf((8 << 6) | 3), "9:" + rawOf((10 << 6) | 3)};
        var absent = new ArrayList<String>(); for (int i = 0; i < 10; i++) absent.add((100 + i) + ":" + rawOf(((20 + i) << 6) | 3));
        for (int extra : new int[]{0, 8, 9, 10}) {
            var list = new ArrayList<>(List.of(r3)); list.addAll(absent.subList(0, extra));
            l = new ArrayList<>(base); l.add("/" + String.join(";", list)); hand.add(new Object[]{64, join(l)});
        }
    }
    // 5. equal hash codes inside a tree bin (NONDET unless the shape is C)
    { var l = new ArrayList<String>(); for (int j = 0; j < 12; j++) l.add(put(j, 3)); hand.add(new Object[]{64, join(l)}); }
    { var l = new ArrayList<String>(); for (int j = 0; j < 12; j++) l.add(put(j, rawOf(((j % 4) << 6) | 3))); hand.add(new Object[]{64, join(l)}); }
    { var l = bin64(10, 3, seqHi(10, 1, 1)); l.add(put(50, rawOf((5 << 6) | 3))); hand.add(new Object[]{64, join(l)}); } // new key sharing a hash
    { var l = bin64(10, 3, seqHi(10, 1, 1)); l.add(put(50, rawOf((5 << 6) | 3))); l.add(del(50, rawOf((5 << 6) | 3))); hand.add(new Object[]{64, join(l)}); }
    { var l = new ArrayList<String>(); for (int j = 0; j < 8; j++) l.add(put(j, 3)); hand.add(new Object[]{64, join(l)}); } // list only
    { var l = bin64(9, 3, seqHi(9, 1, 1)); l.add(put(60, rawOf((100 << 6) | 3))); l.add(put(61, rawOf((100 << 6) | 3 | 64))); hand.add(new Object[]{64, join(l)}); }
    // 6. copies of maps with tree bins, and the GATK pattern (sized HashSet, removals, HashMap copy)
    for (String c : new String[]{"&", "P", "Q16", "Q64", "Q256", "S", "@", "S,@", "&,S,@"}) {
        var l = bin64(12, 3, new int[]{50, 3, 41, 17, 29, 8, 33, 12, 46, 21, 38, 2});
        for (int j = 0; j < 10; j++) l.add(put(200 + j, rawOf((j << 6) | 9)));
        l.add(c); hand.add(new Object[]{64, join(l)});
        var l2 = new ArrayList<>(l); l2.add(put(300, rawOf((60 << 6) | 3))); hand.add(new Object[]{64, join(l2)});
    }
    for (var h : hand) for (char s : "PCHB".toCharArray()) row((Integer) h[0], s, (String) h[1]);
}

// Generated rows, biased to tree bins: many keys sharing low spread-hash bits, capacity >= 64
// mostly, mixed puts and removals, copies.
String genOps(Random r, boolean ties, int[] capOut) {
    int[] caps = {-1, -1, 64, 64, 100, 128, 128, 256, 0, 1, 16, 17, 3, 48, 96};
    capOut[0] = caps[r.nextInt(caps.length)];
    int L = 4 + r.nextInt(6), np = 1 + r.nextInt(3); int[] pats = new int[np]; for (int i = 0; i < np; i++) pats[i] = r.nextInt(1 << L);
    double pRandom = r.nextDouble() * 0.3, pTie = ties ? r.nextDouble() * 0.08 : 0;
    boolean smallHigh = r.nextBoolean();
    int n = 10 + r.nextInt(90);
    var ids = new ArrayList<int[]>(); var live = new ArrayList<int[]>(); var ops = new ArrayList<String>(); int next = 0;
    var used = new HashSet<Integer>();
    boolean isSet = false;
    for (int step = 0; step < n; step++) {
        double u = r.nextDouble();
        if (u < 0.55 || live.isEmpty()) {
            int h;
            if (pTie > 0 && !ids.isEmpty() && r.nextDouble() < pTie) h = ids.get(r.nextInt(ids.size()))[1];
            else {
                int tries = 0;
                do {
                    int s;
                    if (r.nextDouble() < pRandom || tries++ > 50) s = r.nextInt();
                    else { int hi = smallHigh ? r.nextInt(64) : r.nextInt(1 << (32 - L)); s = (hi << L) | pats[r.nextInt(np)]; }
                    h = rawOf(s);
                } while (!ties && used.contains(h));
            }
            used.add(h);
            int[] e = {next++, h}; ids.add(e); live.add(e); ops.add(put(e[0], e[1]));
        } else if (u < 0.60) { int[] e = ids.get(r.nextInt(ids.size())); ops.add(put(e[0], e[1])); if (!live.contains(e)) live.add(e); }
        else if (u < 0.80) { int[] e = r.nextDouble() < 0.9 ? live.get(r.nextInt(live.size())) : ids.get(r.nextInt(ids.size())); ops.add(del(e[0], e[1])); live.remove(e); }
        else if (u < 0.90) { int[] e = live.get(r.nextInt(live.size())); ops.add(itdel(e[0], e[1])); live.remove(e); }
        else if (u < 0.94) {
            var chosen = new ArrayList<int[]>();
            if (r.nextDouble() < 0.15) { chosen.addAll(live); Collections.shuffle(chosen, r); }
            else {
                int k = 1 + r.nextInt(Math.min(live.size() + 2, 12));
                var lv = new ArrayList<>(live); Collections.shuffle(lv, r);
                for (int i = 0; i < k; i++) { int[] e = (r.nextDouble() < 0.85 && i < lv.size()) ? lv.get(i) : ids.get(r.nextInt(ids.size())); if (!chosen.contains(e)) chosen.add(e); }
            }
            if (chosen.isEmpty()) chosen.add(ids.get(0));
            var sb = new StringBuilder("/");
            for (int i = 0; i < chosen.size(); i++) { if (i > 0) sb.append(';'); sb.append(chosen.get(i)[0]).append(':').append(chosen.get(i)[1]); live.remove(chosen.get(i)); }
            ops.add(sb.toString());
        } else if (u < 0.97) {
            String[] c = isSet ? new String[]{"S", "@"} : new String[]{"&", "S", "P", "Q", "@"};
            String o = c[r.nextInt(c.length)];
            if (o.equals("Q")) o = "Q" + new int[]{0, 1, 16, 64, 100, 128, 512}[r.nextInt(7)];
            isSet = o.equals("S");
            ops.add(o);
        } else {
            int p = pats[r.nextInt(np)], k = 5 + r.nextInt(11);
            for (int i = 0; i < k; i++) {
                int h;
                int tries = 0;
                do { int hi = smallHigh && tries++ < 50 ? r.nextInt(256) : r.nextInt(1 << (32 - L)); h = rawOf((hi << L) | p); } while (!ties && used.contains(h));
                used.add(h);
                int[] e = {next++, h}; ids.add(e); live.add(e); ops.add(put(e[0], e[1]));
            }
        }
    }
    return join(ops);
}

// GATK's allele-filter pattern: new HashSet<>(haplotypes) (capacity max((int)(n/.75f)+1, 16)),
// removeAll rounds, and the kept haplotypes copied into a new HashMap in set order.
String genGatk(Random r, int[] capOut) {
    int n = 9 + r.nextInt(90), L = 6 + r.nextInt(3), low = r.nextInt(1 << L);
    capOut[0] = Math.max((int) (n / .75f) + 1, 16);
    var keys = new ArrayList<int[]>(); var used = new HashSet<Integer>();
    for (int i = 0; i < n; i++) {
        int h; do { int s = r.nextDouble() < 0.5 ? (r.nextInt(1 << (32 - L)) << L) | low : r.nextInt(); h = rawOf(s); } while (!used.add(h));
        keys.add(new int[]{i, h});
    }
    var ops = new ArrayList<String>(); for (int[] k : keys) ops.add(put(k[0], k[1]));
    var live = new ArrayList<>(keys);
    int rounds = r.nextInt(4);
    for (int t = 0; t < rounds && !live.isEmpty(); t++) {
        int k = 1 + r.nextInt(Math.max(1, live.size() / 3)); if (r.nextInt(8) == 0) k = live.size();
        var sub = new ArrayList<int[]>(); for (int[] e : keys) if (live.contains(e) && sub.size() < k && r.nextBoolean()) sub.add(e);
        if (sub.isEmpty()) sub.add(live.get(0));
        var sb = new StringBuilder("/");
        for (int i = 0; i < sub.size(); i++) { if (i > 0) sb.append(';'); sb.append(sub.get(i)[0]).append(':').append(sub.get(i)[1]); live.remove(sub.get(i)); }
        ops.add(sb.toString());
    }
    if (r.nextBoolean()) ops.add("@");
    return join(ops);
}

int GEN_CASES = 2400, GATK_CASES = 400;
void generatedRows() {
    Random r = new Random(0x7EEB1D5L);
    int[] cap = new int[1];
    for (int i = 0; i < GEN_CASES; i++) {
        boolean ties = i % 4 == 3;
        char shape = "PCHB".charAt(r.nextInt(4));
        String ops = genOps(r, ties, cap);
        row(cap[0], shape, ops);
    }
    for (int i = 0; i < GATK_CASES; i++) { String ops = genGatk(r, cap); row(cap[0], 'H', ops); }
}

// jshell carries on after an exception: a failure prints FAILED, writes nothing and exits with 1.
boolean writeAll() {
    try {
        handRows();
        int handCount = rows.size();
        generatedRows();
        Files.write(Paths.get(OUT), rows);
        System.out.println(OUT + ": " + rows.size() + " rows (" + handCount + " hand-made, " + (rows.size() - handCount) + " generated)");
        System.out.println("NONDET rows: " + stats[1] + " (of which the JVM order varied under the 3 identity-hash perturbations: " + stats[2] + ")");
        System.out.println("deterministic rows in which some keys share a hash code: " + stats[3]);
        System.out.println("deterministic rows checked identical across shapes P/C/H/B: " + stats[4]);
        return true;
    } catch (Throwable t) {
        System.out.println("FAILED, nothing written: " + t);
        t.printStackTrace(System.out);
        return false;
    }
}
boolean OK = writeAll();
/exit OK ? 0 : 1
