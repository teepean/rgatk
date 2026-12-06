# Behaviour specification: `java.util.PriorityQueue` order and `max`/`min` tie choice (JDK 17)

Status: clean-room behaviour specification for rgatk (GPL-3.0-or-later). It states exactly which
element a JDK 17 `PriorityQueue` returns from `poll`/`peek`, including among elements that compare
equal, and the order its iterator, `stream()` and `toString()` visit elements. It also states which
of several equal extremes `Stream.max`/`min` and `Collections.max`/`min` return. It contains no JDK
source code. Everything here can be rebuilt without reading any JDK implementation.

Provenance: Java SE 17 API documentation (javadoc text for `PriorityQueue`, `AbstractQueue`,
`Stream`, `Collections`, `Comparator`, `Double.compare`), general knowledge of array-backed binary
heaps described in our own words, and black-box experiments run in `jshell` on OpenJDK 17.0.21.1
(Homebrew, macOS arm64). Date: 2026-12-06. Author: spec agent. No OpenJDK source was read.

The javadoc says only that the head is "the least element with respect to the specified ordering",
that "if multiple elements are tied for least value, the head is one of those elements — ties are
broken arbitrarily", and that the iterator visits elements in no particular order. Everything below
about tie order and iteration order comes from experiments (section 10). It describes JDK 17 as it
behaves, not as it is documented.

## 0. What GATK 4.6.2.0 uses (HaplotypeCaller paths)

| Call site | Construction | Methods used |
|---|---|---|
| `graphs/GraphBasedKBestHaplotypeFinder.findBestHaplotypes` | `new PriorityQueue<>(Comparator)`: score descending, then bases by `BASES_COMPARATOR.reversed()` | `add`, `poll`, `isEmpty` |
| `graphs/MultiSampleEdge` | `new PriorityQueue<Integer>(int capacity)` (natural order) | `add`, `size`, `poll` (drop the minimum when size = capacity + 1), `peek`; `toString` only in an exception message |
| `graphs/AdaptiveChainPruner.pruneLowWeightChains` | `new PriorityQueue<>(Comparator)`: −logOdds, then first-vertex sequence, then bases | `add`, `poll`, `isEmpty` |
| `graphs/JunctionTreeKBestHaplotypeFinder` (linked de Bruijn mode only) | `new PriorityQueue<>(Comparator)`: score descending, **no tie-breaker** | `add`, `addAll`, `poll`, `isEmpty`, `size` |
| `HaplotypeCallerGenotypingEngine.whichAllelesToKeepBasedonHapScores` | `new PriorityQueue<>()` (natural order of a `Comparable`) | `add`, `poll` |
| `HaplotypeCallerEngine` / `ReadThreadingAssembler.addAssembledVariantsToEventMapOutput` (debug `--debug-assembly-variants-out` only) | `new PriorityQueue<>(200, VariantContextComparator)` | `add`, `size`, `stream().limit(200).forEachOrdered`, `forEach`. Iteration order (section 6) matters here. |
| `readthreading/AbstractReadThreadingGraph.getHeaviestIncomingEdge` / `getHeaviestOutgoingEdge` | `set.stream().max(Comparator.comparingInt(getMultiplicity))` | `Stream.max` (section 8) |
| `graphs/AdaptiveChainPruner.getMaxWeightChain`, `JunctionTreeKBestHaplotypeFinder.enqueueNextPivotalEdge` | `collection.stream().max(...)` | `Stream.max` |
| `AlleleFilteringHC` | `Collections.min(list)` | `Collections.min` (section 8) |

GATK never calls `remove(Object)`, `contains`, `clear`, `offer`, `iterator().remove()` or the
`PriorityQueue(Collection)` / `PriorityQueue(SortedSet)` / `PriorityQueue(PriorityQueue)`
constructors on these queues. `remove(Object)` is specified anyway (section 5) because it is cheap
and was validated. The copy constructors are **not** covered: they build the heap differently, and
an implementation must not assume they match a sequence of `add` calls.

Covered methods: constructors `()`, `(int)`, `(Comparator)`, `(int, Comparator)`; `add` (= `offer`),
`addAll`, `peek`, `poll`, `remove(Object)`, `size`, `isEmpty`, `iterator()` / `forEach` / `stream()` /
`toArray()` / `toString()` order; `Stream.max`, `Stream.min`, `Collections.max`, `Collections.min`
(with and without a comparator).

## 1. State and the comparison

A queue holds an ordered **array** `a[0], a[1], …, a[n−1]`, where n = `size()`. Index 0 is the
**root**. For index i, the **parent** is ⌊(i − 1) / 2⌋ (for i > 0), the **left child** is 2i + 1 and
the **right child** is 2i + 2 (each exists only if it is < n).

`cmp(x, y)` is the queue's comparator, or `x.compareTo(y)` when the queue was built without one.
Only its sign matters. Two elements **tie** when `cmp` returns 0. Ties are resolved only by
**array position**, never by insertion time. A tie is not FIFO and not LIFO (see the examples).

Heap property, kept after every operation: for every i > 0, `cmp(a[parent(i)], a[i]) ≤ 0`.

The rules assume a consistent comparator (sign of `cmp(x, y)` = −sign of `cmp(y, x)`, transitive).
All GATK comparators listed above are consistent. `Comparator.comparingDouble` compares with
`Double.compare`, which per its javadoc is a total order: −0.0 < 0.0, and NaN equals itself and is
greater than every other value, +∞ included. A Rust port must use the same total order (not
`partial_cmp`).

## 2. Constructors

- Every constructor creates an empty queue (n = 0).
- The initial capacity has **no observable effect on order**. Random tests with capacities 1–20 and
  with the default constructor give identical arrays for identical operation sequences.
- `new PriorityQueue<>(cap)` with cap < 1 throws `IllegalArgumentException` (observed for cap = 0;
  the javadoc says "less than 1").
- With no comparator, elements must be mutually `Comparable`.

## 3. Insertion: `add(x)` / `offer(x)` / `addAll(c)`

`add(null)` throws `NullPointerException`. Otherwise `add` always returns `true` and does:

    i ← n;  n ← n + 1            # the new slot is the end of the array
    while i > 0:
        p ← parent(i)
        if cmp(x, a[p]) ≥ 0: stop          # equal to the parent: x does NOT move above it
        a[i] ← a[p];  i ← p                 # the parent moves down one level
    a[i] ← x

So a new element climbs only past ancestors that are **strictly greater** than it.

`addAll(c)` is the same as calling `add` on each element of `c` in `c`'s iteration order
(javadoc of `AbstractQueue.addAll`, confirmed by experiment). It returns `true` if `c` was non-empty.

## 4. Head access: `peek()` and `poll()`

`peek()` returns `a[0]`, or `null` when empty. It does not change the array.

`poll()` returns `null` when empty. Otherwise:

    result ← a[0]
    n ← n − 1;  x ← a[n]                     # take the LAST element out of the array
    if n > 0: sift_down(0, x)
    return result

`sift_down(i, x)` places x starting at slot i:

    loop:
        l ← 2i + 1
        if l ≥ n: stop                      # i is a leaf
        c ← l
        if l + 1 < n and cmp(a[l+1], a[l]) < 0: c ← l + 1
                                            # the RIGHT child wins only if strictly smaller;
                                            # on a tie between the children the LEFT one is used
        if cmp(x, a[c]) ≤ 0: stop           # x equal to the smaller child: x STAYS (child does not rise)
        a[i] ← a[c];  i ← c                  # the child moves up one level
    a[i] ← x

Tie rules in one place:

1. Rising (add): stop at an equal parent.
2. Sinking (poll/remove): stop at an equal smaller child.
3. Choosing which child to compare against: left on a tie.

## 5. `remove(Object o)`

1. Scan the array from index 0 upwards. Take the **first** index i with `o.equals(a[i])`. (`equals`,
   not the comparator, decides the match. If several elements are equal, the one with the lowest
   array index is removed.) If there is none, return `false` and change nothing.
2. Remove index i and return `true`:

       n ← n − 1
       if i = n: done                       # it was the last slot; nothing else moves
       x ← a[n]                             # the old last element fills the hole
       sift_down(i, x)
       if x is still at slot i (it did not move down): sift_up(i, x)   # the loop of section 3, starting at i

   Equivalently, always run sift-up on whatever is at slot i afterwards. If x moved down, the
   element now at i is not strictly smaller than its parent, so sift-up does nothing. Testing showed
   no difference between the two forms.

## 6. Iteration, `forEach`, `stream()`, `toArray()`, `toString()`

All of these visit the elements in **array order** `a[0], a[1], …, a[n−1]`. In general this is
**not** sorted order. `toString()` gives `"[" + elements joined by ", " + "]"` in the same order
(`AbstractCollection.toString` format, e.g. `[3, 5, 5]`). `stream().limit(k)` takes the first k
array slots. `size()` = n. `isEmpty()` is n = 0.

## 7. Consequences that surprise people

- Equal keys do not come out in insertion order. Seven equal elements added as tags 0..6 poll as
  0, 6, 5, 4, 3, 2, 1 (example 1).
- A sorted list fed in with `add` is not the poll order of its ties. Only the comparator order is
  guaranteed. The order within a tie depends on the whole history of adds and polls.
- A `reversed()` comparator does not reverse tie order. It is just another comparator, and the same
  rules apply (example 5).
- Rust's `std::collections::BinaryHeap` is a max-heap with its own sift strategy, and its tie order
  is not specified to match. Do not use it. Implement sections 3–5 directly on a `Vec<T>`.

## 8. `Stream.max` / `Stream.min` / `Collections.max` / `Collections.min`

For a sequential stream or any collection, with or without an explicit comparator:

- **max** returns the **first** element, in encounter order, among those that tie for the greatest.
  Scan left to right and replace the candidate only when the next element is **strictly greater**
  (`cmp(next, candidate) > 0`).
- **min** returns the **first** element, in encounter order, among those that tie for the least.
  Replace only when strictly smaller.

Encounter order is the source collection's iteration order: list order for a `List`, insertion order
for a `LinkedHashSet`, bucket order for a `HashSet` (see `hashmap-order.md`), and the edge set's
iteration order for JGraphT `incomingEdgesOf`/`outgoingEdgesOf`. `Stream.max`/`min` on an empty
stream return `Optional.empty()`. `Collections.max`/`min` on an empty collection throw
`NoSuchElementException` (javadoc). `stream().max(c.reversed())` is the first element that ties for
the **least** under `c`. It is not the last.

Example: elements (key/tag) `1/0, 3/1, 3/2, 0/3, 3/4, 0/5` ordered by key: `max` → `3/1` (both
`Stream.max` and `Collections.max`); `min` → `0/3` (both); `stream().max(byKey.reversed())` → `0/3`.

## 9. Worked examples (real JDK 17 output; elements written key/tag, tag = insertion number)

Comparator: by key ascending unless stated. "array" is `toString()` after the operation, i.e. the
backing array order of section 6. `+k` = add key k, `P` = poll, `-k` = `remove(Object)` of the first
element whose key is k (equality is by key).

1. **All equal.** `+2` ×7 → array `[2/0, 2/1, 2/2, 2/3, 2/4, 2/5, 2/6]` (no element rises past an
   equal parent). Then poll ×7 → `2/0, 2/6, 2/5, 2/4, 2/3, 2/2, 2/1`. Arrays after each poll:
   `[2/6, 2/1, 2/2, 2/3, 2/4, 2/5]`, `[2/5, 2/1, 2/2, 2/3, 2/4]`, `[2/4, 2/1, 2/2, 2/3]`,
   `[2/3, 2/1, 2/2]`, `[2/2, 2/1]`, `[2/1]`, `[]`.

2. **Interleaved, heavy ties.** Ops `+1,+0,+1,+0,+2,+0,P,+1,+0,P,P,P,P,P,P`:

   | op | returns | array after |
   |---|---|---|
   | +1 | | `[1/0]` |
   | +0 | | `[0/1, 1/0]` |
   | +1 | | `[0/1, 1/0, 1/2]` |
   | +0 | | `[0/1, 0/3, 1/2, 1/0]` |
   | +2 | | `[0/1, 0/3, 1/2, 1/0, 2/4]` |
   | +0 | | `[0/1, 0/3, 0/5, 1/0, 2/4, 1/2]` |
   | P | `0/1` | `[0/3, 1/2, 0/5, 1/0, 2/4]` |
   | +1 | | `[0/3, 1/2, 0/5, 1/0, 2/4, 1/6]` |
   | +0 | | `[0/3, 1/2, 0/5, 1/0, 2/4, 1/6, 0/7]` |
   | P | `0/3` | `[0/7, 1/2, 0/5, 1/0, 2/4, 1/6]` |
   | P | `0/7` | `[0/5, 1/2, 1/6, 1/0, 2/4]` |
   | P | `0/5` | `[1/2, 1/0, 1/6, 2/4]` |
   | P | `1/2` | `[1/0, 2/4, 1/6]` |
   | P | `1/0` | `[1/6, 2/4]` |
   | P | `1/6` | `[2/4]` |

   The first poll shows the left-child rule: `1/2` (last) sinks from the root, the children `0/3`
   and `0/5` tie, so the left one, `0/3`, rises.

3. **Child tie and equal child.** `+0,+1,+1,+5` → `[0/0, 1/1, 1/2, 5/3]`; `P` → `0/0`, array
   `[1/1, 5/3, 1/2]` (children `1/1` and `1/2` tie, left rises; `5/3` ends in slot 1). Continue
   `+0,+1,+2,+1` → `[0/4, 1/1, 1/2, 5/3, 1/5, 2/6, 1/7]`; `P` → `0/4`, array
   `[1/7, 1/1, 1/2, 5/3, 1/5, 2/6]` (the moved `1/7` equals the smaller child `1/1` and stays at the
   root).

4. **remove(Object).** `+0,+5,+1,+6,+7,+2,+3` → `[0/0, 5/1, 1/2, 6/3, 7/4, 2/5, 3/6]`.
   `-6` → `true`, `[0/0, 3/6, 1/2, 5/1, 7/4, 2/5]` (`3/6` fills slot 3, has no children, rises past
   `5/1`). `-7` → `true`, `[0/0, 2/5, 1/2, 5/1, 3/6]`. `-0` → `true`, `[1/2, 2/5, 3/6, 5/1]`
   (the head removal behaves like a poll). `-9` → `false`, unchanged. Duplicate match: from
   `+0,+1,+1,+1,+1` (array `[0/0, 1/1, 1/2, 1/3, 1/4]`), `-1` removes `1/1` (lowest index) →
   `[0/0, 1/4, 1/2, 1/3]`.

5. **Reversed comparator (max-first, as in the k-best finders).** `+3,+1,+3,+2,+3` →
   `[3/0, 3/4, 3/2, 1/1, 2/3]`; polls → `3/0, 3/4, 3/2, 2/3, 1/1`.

6. **MultiSampleEdge pattern** (`PriorityQueue<Integer>(2)`; after each add, poll if size = 3; then
   peek). Adding 4, 7, 1, 7, 3 gives arrays `[4]`, `[4, 7]`, `[4, 7]`, `[7, 7]`, `[7, 7]` and peeks
   4, 4, 4, 7, 7. Equal `Integer`s cannot be told apart, so only values matter here.

## 10. Validation evidence and fixtures

Script: `scripts/oracle/java-fixtures-pq.jsh` (no JDK source; it contains a model written from this
spec and a driver). Run with `$(brew --prefix openjdk@17)/bin/jshell -q scripts/oracle/java-fixtures-pq.jsh`.

- **PriorityQueue: 100000 / 100000 random operation sequences matched.** Each sequence uses a random
  constructor (`()`, `(cap)`, `(Comparator)`, `(cap, Comparator)`, cap 1–20), 1–80 operations mixing
  `add`, `addAll` (0–4 elements), `peek`, `poll` (also on an empty queue) and `remove(Object)`. Keys
  are drawn from ranges of size 1, 2, 4, 10 or 1000, so many sequences are almost all ties. Elements
  are distinct objects carrying tags. After every operation the script checks: the return value by
  object identity, `size`, `isEmpty`, and the whole array by identity through `toArray()`,
  `iterator()` and `toString()`. At the end it drains the queue with `poll` and checks every step.
  Seed 20261206.
- **max/min: 100000 / 100000 random collections matched** the first-in-encounter-order rule for
  `Stream.max`, `Stream.min`, `Collections.max`, `Collections.min` (with a comparator, and with
  natural order for lists), on `ArrayList`, `LinkedHashSet` and `HashSet` sources of 1–30 elements
  with keys in 0..3.
- **Negative controls** (10000 sequences each, model deliberately changed): rising past an equal
  parent matched only 2454; right child on a tie 4635; sinking past an equal child 2753; removing the
  last instead of the first `equals` match 4704; max returning the last tie 1070/10000 collections.
  The test therefore separates every alternative tie rule. Running sift-up unconditionally after
  `removeAt` matched 10000, which confirms the equivalence noted in section 5.

Fixture generation: `PQ_FIXTURE_OUT=/path/pq_order.tsv` makes the script also write 150 cases (seed
7; `PQ_FIXTURE_CASES=N` changes the count), one per line, tab-separated, after a `#` header:

1. constructor: `-` (no args), `cap=N`, `cmp` (comparator by key), or `cap=N,cmp`. Natural order and
   the comparator order are both "by key".
2. operations, comma-separated: `+k` add key k; `Ak;k;…` addAll of a list (an empty list is written
   `A`); `K` peek; `P` poll; `-k` remove(Object) of an element equal to key k (equality is by key
   only). Tags are assigned 0, 1, 2, … in insertion order, counting the elements of `addAll`.
3. outputs of `K`, `P` and `-k`, in order and comma-separated: `key/tag`, `null`, or `true`/`false`
   (`-` if there are none).
4. final array order, space-separated `key/tag` (`-` if empty).

## 11. Implementation checklist for `JavaPriorityQueue<T>`

- `Vec<T>` plus a comparator `Fn(&T, &T) -> Ordering`. The capacity argument is accepted (reject
  < 1 like Java if the API mirrors it) but ignored for order.
- `add`: push, then rise with a strict `Less` test against the parent.
- `poll`: take slot 0, pop the last element, sink it from 0 if anything remains. Pick the right child
  only if it is strictly `Less` than the left. Stop when the element is `Less` than or `Equal` to the
  chosen child.
- `remove`: first index whose element is `==`-equal (Java `equals`). If it is the last slot, just
  pop. Otherwise put the popped last element in the hole, sink it, and if it did not move, raise it.
- `iter()` yields the `Vec` in index order. `peek` = `first()`.
- `max_by_first` / `min_by_first` helpers: keep the first extreme; replace only on strict improvement.
