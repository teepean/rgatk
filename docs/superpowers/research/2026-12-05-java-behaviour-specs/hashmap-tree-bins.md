# Behaviour specification: `java.util.HashMap` / `HashSet` iteration order with tree bins (JDK 17)

Status: clean-room behaviour specification for rgatk (GPL-3.0-or-later). It extends
[hashmap-order.md](hashmap-order.md), whose section 6 stops where a bin becomes a **tree bin**. It
states, as rules and arithmetic, the iteration order of a JDK 17 `HashMap` (and of a `HashSet`, which
is a `HashMap` of its elements) once tree bins exist: how a bin turns into a tree bin, where later
keys go, what growth and removal do, and when the order cannot be predicted at all. It contains no
source code. It was derived only from black-box experiments on the oracle JVM (iteration order of
maps whose keys have chosen `hashCode()` values, and counts of `compareTo` calls) and from the Java SE
17 API documentation. No OpenJDK source, in any form, was read.

Oracle JVM: `scripts/oracle/java-home` (Homebrew `openjdk@17` on the Mac), the JVM that
`scripts/oracle/gatk` runs GATK 4.6.2.0 on:

    openjdk version "17.0.21.1" 2026-11-17
    OpenJDK Runtime Environment Homebrew (build 17.0.21.1+0)
    OpenJDK 64-Bit Server VM Homebrew (build 17.0.21.1+0, mixed mode, sharing)

Scope: everything in hashmap-order.md (`new HashMap<>()`, `new HashMap<>(n)`, `put` / `add`,
`remove`, iteration), plus removal through an iterator (`Iterator.remove`), `removeAll`, the copy
constructors `new HashMap<>(Map)` and `new HashSet<>(Collection)`, `putAll` into a freshly made map,
and the keys' `compareTo` where it matters. Only the keys and their order matter, never the values.

Terms, as in hashmap-order.md: the *hash* of a key is its `hashCode()` (32-bit two's complement);
the *spread hash* h' is h XOR (h >>> 16); the table has *capacity* C (a power of two); the key's bin
is h' mod C; iteration visits the bins in increasing index order. Because the spread is a bijection on
32-bit patterns, two keys have equal spread hashes exactly when they have equal hash codes.

## Fixture

`crates/rgatk-java/tests/data/hc/hash_order_tree.tsv`, written by
`scripts/oracle/hash-order-tree-fixtures.jsh`, run from the repo root:

    "$(scripts/oracle/java-home)/bin/jshell" -J-Duser.language=en -J-Duser.country=US \
      -R-Duser.language=en -R-Duser.country=US scripts/oracle/hash-order-tree-fixtures.jsh

(no GATK jar and no reflection are needed; about 5 seconds). Its output is byte-identical between
runs. One row per case, tab separated: `capacity \t shape \t operations \t result`.

- **capacity**: `-` for `new HashMap<>()`, else `n` for `new HashMap<>(n)`, as in `hash_order.tsv`.
- **shape**: the key class. It only matters when keys with equal hash codes meet in a tree bin
  (section 7). All shapes have `equals` = "same id" and `hashCode` = the given hash.
  - `P`: a plain final class, not `Comparable`.
  - `C`: `final class CK implements Comparable<CK>`; `compareTo` orders by ascending numeric id.
  - `H`: Haplotype-shaped: `final class HK extends SA`, `class SA implements AL`,
    `interface AL extends Comparable<AL>`, `compareTo` on the key's bytes as htsjdk's
    `SimpleAllele.compareBases` does. This is the declaration pattern of GATK's `Haplotype extends
    SimpleAllele`, `SimpleAllele implements Allele`, `Allele extends Comparable<Allele>`.
  - `B`: `final class BK extends Base`, `class Base implements Comparable<Base>`.
- **operations**: comma separated, applied in order to the current container, which starts as the
  map of the capacity column:
  - `+id:hash`: `put` / `add` the key `id` (hash `hash`); `-id:hash`: `remove(key)`.
  - `!id:hash`: iterate the keys and remove that key with `Iterator.remove()`.
  - `/id:hash;id:hash;…`: `keys.removeAll(list of those keys, in that order)`.
  - `&`: replace the container by `new HashMap<>(container)`; `P`: by `new HashMap<>()` followed by
    `putAll(container)`; `Qn`: by `new HashMap<>(n)` followed by `putAll(container)` (these three
    only when the container is a map).
  - `S`: replace it by `new HashSet<>(keys of the container)`.
  - `@`: replace it by `new HashMap<>()` into which every key is `put` in the container's iteration
    order (the pattern of GATK's `AlleleLikelihoods.removeAllelesToSubset`).
  A key id always carries the same hash; different ids may share a hash.
- **result**: the ids in iteration order (empty for an empty container), or `NONDET` when the tie
  rule of section 7 applies.

Row counts: **3224 rows**: 424 hand-made (106 cases × the 4 shapes, covering every rule below) and
2800 generated (2400 general cases biased to tree bins: many keys sharing low spread-hash bits,
capacities mostly ≥ 64, 10–99 steps (a step may be a burst of 5–15 puts) mixing puts, removals, iterator removals, `removeAll` and
copies, one case in four allowing shared hash codes; plus 400 cases of GATK's allele-filter pattern:
`new HashSet<>(haplotypes)`-sized set, `removeAll` rounds, then `@`). 2238 rows contain a tree bin at
some point; 164 rows are `NONDET` (54 `P`, 48 `H`, 62 `B`, none `C`); 68 results are empty.
Per rule, rows exercising: treeify 2238, insertion into a tree bin 2133, split into a list 149, split
and rebuild 178, split keeping the whole tree 160, untreeify on removal 237, tree removal by `remove`
1651, by iterator 1213, removal of a key with two tree children 1605, `compareTo`-ordered ties 57.

The generator also checks itself and writes nothing (exit status 1) if a check fails: every row is
recomputed by a model written from this spec (fed the real `System.identityHashCode` of the key
objects) and must equal the JVM's order; every deterministic row must give the same order when the
key objects are created in shuffled orders after extra identity-hash requests (3 variants), and, if
no two of its keys share a hash code, the same order for all four shapes.

## 1. When a bin becomes a tree bin

As in hashmap-order.md section 6: when `put` appends a **new** key to a bin that is an ordinary list
already holding 8 or more keys, then if C < 64 the table grows instead, and if C ≥ 64 the bin is
converted into a tree bin (*treeify*, section 3) right away, before the size check of the insertion.
The size check (grow when size > ⌊0.75·C⌋) then applies as usual.

Once a bin is a tree bin, putting further keys into it never triggers the long-bin rule again
(section 4). A tree bin turns back into an ordinary list only by growth (section 5) or by `remove`
(section 6). A list bin that becomes long again later (for example after it was turned back into a
list) is treeified again by the same rule.

## 2. What a tree bin is, observably

A tree bin holds its keys twice:

- the **bin order**, a sequence of its keys: this is the order iteration uses inside the bin;
- a **red-black tree**: a binary search tree under the **tree order** below, with every node
  coloured red or black, kept balanced by the standard red-black insertion and deletion procedures
  (Cormen, Leiserson, Rivest and Stein, *Introduction to Algorithms*, chapter "Red-Black Trees"),
  with the case choices spelled out in section 8.

The tree matters for the order in exactly three ways: which key is the **root** (the root is moved
to the front of the bin order after most operations), where a newly inserted key lands in the bin
order (just after its tree parent), and the shape tests that decide when a tree bin becomes a list
again.

**Tree order** of a key x against a key y already in the tree (x is the key being placed):

1. Compare the spread hashes as **signed** 32-bit integers: x goes left of y if h'(x) < h'(y),
   right if h'(x) > h'(y). (Within one bin of a table with C ≥ 64 the low bits are equal, so this
   orders by the high bits; a spread hash with the top bit set is negative and sorts first.)
2. Equal spread hashes (equal hash codes): if the key class is **self-comparable** (section 7) and
   `x.compareTo(y)` is not 0, x goes left when it is negative and right when it is positive.
3. Otherwise a **tie-break** decides, which depends on identity hash codes: see section 7. Results
   that depend on it are `NONDET`.

## 3. Treeify

When a list bin is converted (section 1), with its keys k1, …, km in list order (km is the key just
appended, m ≥ 9):

1. Build the tree by inserting k1, k2, …, km in that order into an empty red-black tree: k1 becomes
   the (black) root; each next key descends from the root by the tree order to an empty child
   position, is attached there coloured red, and the insertion fix-up (section 8) runs.
2. The bin order is the list order, except that the key at the root of the finished tree is moved to
   the front. The other keys keep their list order.

Tree building does not reorder anything else; the other bins are untouched.

## 4. Inserting into a tree bin

`put(k)` on a tree bin:

1. If the bin holds a key equal to k, nothing changes (same as for lists).
2. Otherwise descend from the root by the tree order (k against each node's key) to an empty child
   position, attach k there coloured red. In the **bin order, k is placed immediately after the key
   of its tree parent** (whether it became the left or the right child).
3. Run the insertion fix-up (section 8).
4. If the root key is not first in the bin order, move it to the front (the others keep their order).
5. The size increases by one; if it now exceeds the threshold, the table grows (section 5).

## 5. Growth with tree bins

Growth doubles C as in hashmap-order.md section 5. List bins split order-preservingly as described
there (a list bin never becomes a tree bin by growth, however long it is). A **tree bin** at old index
j splits by bit log2(C) of each key's spread hash: walk the bin order; keys with the bit 0 form the
*low half* (new bin j), keys with the bit 1 the *high half* (new bin j + C), each in bin order. Then
each half independently:

| half has | other half | the new bin is |
|---|---|---|
| 0 keys | — | empty |
| 1 to 6 keys | any | an ordinary list, in the half's order |
| 7 or more keys | not empty | a new tree bin, built by treeify (section 3) from the half's order: root key moved to the front |
| 7 or more keys | empty | the old tree bin unchanged (same tree, same bin order) |

The last row means a bin whose keys all stay together keeps its tree and its bin order exactly, even
when its first key is not the root (possible after iterator removals, section 6).

## 6. Removal

### 6.1 `remove(key)` (also `HashSet.remove`, and `removeAll`'s remove path)

On a tree bin holding a key equal to the removed key:

1. Take the key out of the bin order. If the bin is now empty, it becomes an empty bin; done.
2. **Small-tree test**, on the tree as it is before this removal changes its shape: if the root has
   no right child, or has no left child, or its left child has no left child, then the bin becomes an
   **ordinary list** of the remaining keys in bin order, and the tree is gone. Done.
3. Otherwise delete the key from the red-black tree (section 8, deletion).
4. Move the root key to the front of the bin order, if it is not already there.

The size decreases by one; nothing else changes (no growth, no shrinking). Removing an absent key
does nothing.

### 6.2 Removal through an iterator (`Iterator.remove()` on the map's key set or on the `HashSet`)

1. Take the key out of the bin order; if the bin is now empty, it becomes an empty bin.
2. Otherwise delete it from the tree (section 8). There is **no small-tree test** (the bin stays a
   tree bin, down to a single key) and the **root is not moved to the front**.

So after an iterator removal the first key of a tree bin need not be its root. The next `put` into
that bin, or the next `remove(key)` that leaves it a tree, moves the root to the front; the
small-tree test of a later `remove(key)` looks at the actual root, wherever it stands in the bin
order. Iteration continues with the keys after the removed one, in the order they had.

### 6.3 `removeAll(c)` on a `HashSet` or a `HashMap` key set

As documented for `AbstractSet.removeAll` in the Java SE 17 API: if the set's size is **strictly
greater** than `c.size()`, each element of `c`, in `c`'s iteration order, is removed with
`remove(key)` (section 6.1); otherwise (size smaller **or equal**, checked by experiment) the set is
iterated and each of its keys contained in `c` is removed through the iterator (section 6.2). GATK's
allele filter calls `activeHaplotypes.removeAll(list)` with a list of active haplotypes, so the
iterator path is taken exactly when the list holds every active haplotype.

## 7. Equal hash codes in a tree bin: self-comparable keys and the tie rule

A key class is **self-comparable** when the class of the key object itself names `Comparable<X>` in
its own `implements` clause with X being exactly that class (`final class K implements
Comparable<K>`, or a record declared that way). `String` is self-comparable. Established by counting
`compareTo` calls while 12 keys with one hash code fill a 64-bin map:

| key class declaration | `compareTo` calls | distinct orders over 6 allocation patterns |
|---|---|---|
| `final class C1 implements Comparable<C1>` | 37 | 1 (ordered by `compareTo`) |
| `record C7(…) implements Comparable<C7>` | 37 | 1 |
| `class C2 implements Comparable` (raw) | 0 | 6 |
| `class C3 implements Comparable<Object>` | 0 | 6 |
| `class C4 implements I4`, `interface I4 extends Comparable<C4>` | 0 | 6 |
| Haplotype shape `H` (comparable only through an interface of a superclass) | 0 | 6 |
| `B`: subclass of `class Base implements Comparable<Base>` | 0 | 6 |
| `C8 implements Comparable<C8>` whose `compareTo` returns 0 for some unequal keys | 34 | 4 |

So GATK's `Haplotype` is **not** self-comparable: its class declares only `Locatable`, and its
`Comparable<Allele>` comes from `SimpleAllele`'s interface `Allele` (checked with the public
reflection call `getGenericInterfaces()` on the real classes from the GATK jar). Its `compareTo` is
never called by `HashMap`.

**The tie rule.** In a tree bin, when the tree order must place a key relative to an unequal key with
the same hash code, and the keys are not self-comparable (or `compareTo` returns 0), the direction
comes from the keys' identity hash codes (`System.identityHashCode`): the key being placed goes left
when its identity hash code is less than or equal to the other key's, else right. (For keys of
different classes the class names take part first; this was not characterised, see Open questions.)
This happens:

- in treeify (section 3) and in a split that rebuilds a tree (section 5), whenever two keys of the
  bin share a hash code;
- in `put` of a **new** key into a tree bin that already holds a key with the same hash code
  (the descent always reaches such a key). Putting a key that is already present changes nothing and
  needs no tie-break.

Removal and lookups never need it.

Identity hash codes are not reproducible: the experiments show the resulting order changes when
unrelated objects have had their identity hash codes requested earlier, when the same key objects are
created in a different order, and with a different garbage collector (`-XX:+UseParallelGC`), while
repeated fresh runs of the same program with the same flags gave the same order (as did
`-XX:hashCode=2`, which makes every identity hash code equal: every tie then goes left). In GATK they
depend on everything the JVM did before. **rgatk treats the order as unpredictable (`NONDET`) from
the first tie-break on, for the rest of the map's life and for every container copied from it.** The
fixture marks exactly those rows `NONDET`; the model reproduced the JVM's order on every one of them
when given the real identity hash codes, which confirms the rule.

Not affected: keys with equal hash codes that share a **list** bin (ordinary list rules), and
self-comparable keys whose `compareTo` never returns 0 for unequal keys (fixture shape `C`:
deterministic, ordered by `compareTo`; the new key's `compareTo` is called with the existing key as
argument, verified by flipping the direction in the model, which then fails).

**Haplotype-shaped keys with distinct hash codes give a deterministic order**: the tree order is then
decided by the spread hashes alone, no tie-break ever happens, and the order is the same for all four
shapes (checked on 2753 fixture rows) and for real GATK `Haplotype` objects (300 cases of 9–28
haplotypes sharing a bin of a 64-bin map, with removals: identical to plain keys with the same hash
codes).

## 8. The red-black procedures

Rotations: *rotate left at n* lets n's right child r take n's place (under n's parent, or as the
root), makes n the left child of r, and makes r's former left subtree n's right subtree; *rotate right*
is the mirror image. A node that becomes the root is black.

**Insertion fix-up** for a newly attached red node x. Repeat:

1. If x has no parent, colour x black (it is the root); stop.
2. Let p be x's parent. If p is black, or p has no parent, stop.
3. Let g be p's parent and u g's other child (the uncle). If u exists and is red: colour p and u
   black, g red, set x = g, repeat.
4. Otherwise, if p is g's left child: if x is p's right child, rotate left at p and let x be the old p
   (now the child of the old x, which is now g's child) and p its new parent. Colour p black, g red,
   rotate right at g; stop. If p is g's right child, do the mirror image (swap left and right).

**Deletion** of the node z holding the removed key (section 6.1 step 3, 6.2 step 2):

1. If z has two children: let s be the node of the smallest key in z's right subtree (the in-order
   successor). s's key takes z's place in the tree (z's colour stays with the place), and the node to
   unlink becomes s's old place. The bin order is not affected: s's key keeps its bin-order position.
   (The predecessor is not used; a model using it fails.)
2. The node y to unlink now has at most one child c.
   - If c exists: c takes y's place (as the root, coloured black, if y was the root). If y was black,
     run the deletion fix-up from c.
   - If y has no child: if y is black, run the deletion fix-up from y while it is still in place;
     then detach y.

**Deletion fix-up** from x. Repeat:

1. If x is the root, stop.
2. If x is red, colour it black; stop.
3. Let p be x's parent and, if x is p's left child, s be p's right child (s always exists here).
   - If s is red: colour s black and p red, rotate left at p, and let s be p's new right child.
   - If both children of s are missing or black: colour s red, set x = p, repeat.
   - Otherwise: if s's right child is missing or black, colour s's left child black and s red,
     rotate right at s, and let s be p's new right child. Then give s p's colour, colour s's right
     child (if any) and p black, rotate left at p; stop.
   If x is p's right child, do the mirror image.

These are the textbook procedures; the order observed is sensitive to their case choices (section 10).

## 9. Copies

A copy is built by putting the source's keys one by one, **in the source's iteration order**, into a
new table with the capacity below, using all the ordinary and tree-bin rules. The source's trees are
not copied: tree bins in the copy arise only from its own long-bin rule. With s = the source size and
t = (int)(s / 0.75f + 1.0f) (single-precision division then truncation; for 0 ≤ s < 6,291,458 this equals
⌊4s/3⌋ + 1, and so does `(int)(s / 0.75f) + 1` below: checked exhaustively):

| construction | initial capacity of the new table |
|---|---|
| `new HashMap<>(map)`, or `new HashMap<>()` then `putAll(map)` | s = 0: 16 (as `new HashMap<>()`); else the smallest power of two ≥ t (so 1 key → 2, 5 keys → 8, 12 keys → 32) |
| `new HashMap<>(n)` then `putAll(map)` | the larger of `new HashMap<>(n)`'s capacity (hashmap-order.md section 2) and, if s > 0, the smallest power of two ≥ t |
| `new HashSet<>(collection)` | the smallest power of two ≥ max((int)(s / 0.75f) + 1, 16) (so ≤ 11 keys → 16, 12 keys → 32) |
| `new HashMap<>()` and `put` in a loop (GATK's `removeAllelesToSubset`) | 16, growing as usual |

Checked for s = 0…200 with each construction (6633 cases) and on every copy in the fixture. GATK's
`new HashSet<>(readLikelihoods.alleles())` is therefore `new HashMap<>(max((int)(n/0.75f) + 1, 16))`
plus `add` in list order, which is what rgatk's allele filter already builds.

## 10. How the rules were established

Each rule was first observed on hand-made cases, then written into a model (in Java, from this text,
not from JDK code) and compared with the JVM on generated cases built like the fixture's (random
capacity, key shape, 10–199 steps, shared low bits, shared hash codes, copies): **more than 30,000
cases**, all identical to the JVM; the 26,000 of them with event counters had about 150,000
treeifies, 1.8 million tree insertions, 780,000 tree removals and 186,000 identity tie-breaks (the
model was given the real identity hash codes). Then each rule was altered in the model one at a time;
every alteration fails on the same 1500 cases (the last row: on 1500 shape-`C` cases):

| model altered to … | cases differing (of 1500) |
|---|---|
| compare spread hashes unsigned | 514 |
| tie-break the other way round | 415 |
| never move the root to the front | 967 |
| place an inserted key at the end of the bin order | 977 |
| place an inserted key just before its parent | 970 |
| split threshold ≤ 5 instead of ≤ 6 | 85 |
| split threshold ≤ 7 instead of ≤ 6 | 73 |
| rebuild the tree on a split even when the other half is empty | 221 |
| apply the small-tree test on iterator removal too | 9 |
| drop the "left child has no left child" part of the small-tree test | 99 |
| delete via the in-order predecessor | 699 |
| move the root to the front on iterator removal too | 52 |
| `HashSet` copy capacity as `HashMap`'s | 2 (10 of 6633 in the capacity sweep) |
| `HashMap` copy capacity at least 16 | 1 (22 of 6633 in the capacity sweep) |
| `compareTo` with the arguments swapped (shape `C` only) | 546 |

The `removeAll` equal-size case was settled separately (a 12-key tree bin, `removeAll` of a 12-element
list holding the root and two other keys: the result keeps the old bin order without the removed
keys, i.e. no root moved to the front, as the iterator path does).

## 11. Worked examples

All in `new HashMap<>(64)`, hashes below 65536 (so spread = hash), all in bin 3. Tree drawings list
a node as key(colour)[left, right].

1. **Treeify.** Keys 0…8 with hashes 64·j + 3 (3, 67, …, 515). The ninth put appends key 8 to a
   bin of 8 with C = 64: treeify. Inserting 0…8 in that order (ascending) gives
   3(B)[1(R)[0(B), 2(B)], 5(R)[4(B), 7(B)[6(R), 8(R)]]]. Root 3 moves to the front:
   **3,0,1,2,4,5,6,7,8**. (Descending hashes give the same result; eight keys stay a list
   0,…,7.)
2. **Insertion.** Same shape with hashes 640·(j + 1) + 3. Put key 9 with hash 2883 (= 45·64 + 3):
   3 → right to 5 (3843) → left to 4 (3203) → left of 4 is empty: key 9 becomes 4's left child, so it
   goes right after 4 in bin order; 4 is black, no fix-up: **3,0,1,2,4,9,5,6,7,8**. With hash 323
   instead it becomes 0's left child: **3,0,9,1,2,4,5,6,7,8**; with hash 6083, 8's right child:
   **3,0,1,2,4,5,6,7,8,9**.
3. **Removal of the root.** From example 1, `remove(key 3)`: the small-tree test passes (3 has both
   children, 1 has a left child). 3 has two children, so its successor 4 takes the root place, and
   4's old place (a black leaf, left child of 5) is removed: fix-up with p = 5, s = 7 whose right
   child 8 is red: 7 takes 5's colour (red), 8 and 5 become black, rotate left at 5. Tree
   4(B)[1(R)[0, 2], 7(R)[5(B)[–, 6(R)], 8(B)]]; root 4 to the front: **4,0,1,2,5,6,7,8**. Removing
   key 3 through the iterator instead gives the same tree but no move: **0,1,2,4,5,6,7,8**; a
   following `put` of key 9 (hash 579) attaches it after 8 and moves the root: **4,0,1,2,5,6,7,8,9**.
4. **Back to a list.** From example 1, `remove(key 0)`: test passes (1 has left child 0); 0 is a
   black leaf: fix-up with s = 2 (black, no children) colours 2 red and moves to p = 1, which is red:
   colour it black. Tree 3(B)[1(B)[–, 2(R)], 5(R)…], order 3,1,2,4,…,8. Putting 0 back now would make
   it 1's left child: 3,1,0,2,4,5,6,7,8. Instead `remove(key 1)`: the root's left child 1 has no left
   child, so the bin becomes the list **3,2,4,5,6,7,8**; putting 1 back appends it:
   **3,2,4,5,6,7,8,1** (8 keys, still a list). Putting 0 then appends to a list of 8 at C = 64:
   treeify of 3,2,4,5,6,7,8,1,0 (hashes 195, 131, 259, …, 67, 3, in that list order), root 5:
   5,3,2,4,6,7,8,1,0; then key 9 (579) lands after 8: **5,3,2,4,6,7,8,9,1,0**.
5. **Growth.** Twelve keys in bin 3: ids 0, 2, 4, 6, 8, 10, 11 with spread bit 6 clear (hashes
   ((2j + 2)·128) + 3) and ids 1, 3, 5, 7, 9 with it set (hashes ((2j + 3)·128) + 67), put
   alternately; then filler keys 1000… with hashes 4, 5, … in their own bins. The bin treeifies at
   the ninth key; before growth its order is 3,0,1,2,4,…,11. The 49th key exceeds the threshold 48:
   C becomes 128. Low half 0,2,4,6,8,10,11 (7 keys, other half not empty): rebuilt as a tree, root 2:
   bin 3 = 2,0,4,6,8,10,11. High half 3,1,5,7,9 (5 keys): a list in bin 67. Iteration:
   **2,0,4,6,8,10,11, fillers 1000…1036, 3,1,5,7,9**.
6. **Ties.** Twelve keys with hash 3 in a 64-bin map: shape `C` gives **3,0,1,2,…,11** (ordered by
   `compareTo`, like distinct ascending hashes); shapes `P`, `H`, `B` give orders such as
   9,2,0,1,3,10,4,5,6,7,8,11 or 0,2,9,10,1,3,4,5,6,7,11,8 depending on earlier identity-hash
   activity: `NONDET`.

## 12. Summary

| quantity | value |
|---|---|
| treeify when | append of a new key to a list bin already holding ≥ 8 keys, C ≥ 64 |
| tree order | signed spread hash; then `compareTo` if the class is self-comparable; else identity tie-break (`NONDET`) |
| self-comparable | the key's own class declares `Comparable<itself>` (or `String`); not via a superclass or an interface |
| bin order after treeify | list order with the root key moved to the front |
| tree insertion | new key right after its tree parent in bin order; then root to the front |
| growth split of a tree bin | halves by bit log2(C), in bin order; ≤ 6 keys: list; ≥ 7: treeify again, unless the other half is empty (tree kept as is) |
| `remove(key)` | untreeify if root lacks a right child, a left child, or a left-left grandchild (before deleting); else successor deletion, root to the front |
| iterator removal | successor deletion only: no untreeify, no root move |
| `removeAll(c)` | `remove` per element of `c` if the set is larger than `c`, else iterator removal |
| copy constructors / `putAll` into a fresh map | source iteration order into a presized table (section 9) |
| `NONDET` | a tie-break was needed: unequal keys with equal hash codes, not ordered by `compareTo`, in a tree bin |

## Open questions and limits

- **Mixed key classes.** With equal hash codes and keys of different classes, the class names
  appear to take part in the tie-break before identity hash codes; not characterised (rgatk's maps
  hold one key class). Treat as `NONDET`.
- **`putAll` into a non-empty map**, `retainAll`, `removeIf`, `clear`, `compute*`/`merge`, `replace`
  and `LinkedHashMap` were not examined.
- **Identity hash codes.** The tie rule (left when the identity hash code is ≤ the other's) matched
  every observed case, but since rgatk never reproduces identity hash codes it only needs the fact
  that a tie-break happened; the direction is documented for completeness.
- **Huge tables**: capacities above 2^10 in tree-bin cases, the maximum capacity 2^30, and copy
  sizes of 6,291,458 or more (where the float arithmetic of section 9 departs from ⌊4s/3⌋ + 1) were
  not tested.
- The fixture's key objects are not GATK `Haplotype`s; shape `H` copies their declaration pattern,
  and a separate experiment with real `Haplotype` objects (distinct hash codes) agreed with it.
