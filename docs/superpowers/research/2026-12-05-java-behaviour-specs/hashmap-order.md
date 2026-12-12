# Behaviour specification: `java.util.HashMap` / `HashSet` iteration order (JDK 17)

Status: clean-room behaviour specification for rgatk (GPL-3.0-or-later). It states what the
iteration order of a JDK 17 `HashMap` (and of a `HashSet`, which is a `HashMap` of its elements)
is after a sequence of insertions and removals, as rules and arithmetic. It contains no source code
and is written so that the order can be reproduced without reading any JDK implementation.

Scope: the default constructor `new HashMap<>()`, the sized constructor `new HashMap<>(n)` (default
load factor 0.75), `put` (= `HashSet.add`), `remove`, and iteration over `keySet()` (= iteration of
the `HashSet`). Only the keys and their order matter. Keys are compared with `equals`; each key has a
32-bit `hashCode()`.

Fixtures (all from the oracle JVM, JDK 17.0.21):

- `crates/rgatk-java/tests/data/hc/hash_order.tsv`: `capacity \t operations \t result`. The capacity
  is `-` for `new HashMap<>()` or the integer `n` for `new HashMap<>(n)`. Operations are
  comma-separated `+id:hash` (put the key `id`, whose `hashCode()` is `hash`) or `-id:hash` (remove
  key `id`). Two keys are equal exactly when their ids are equal; the same id always carries the same
  hash, and different ids may share a hash. The result is the ids in iteration order, or `TREE` if
  at any point a bin was converted to a tree bin (see section 6).
- `hash_order_digest.tsv`: digest over 3000 generated cases (generator described in
  `crates/rgatk-java/tests/hash_order.rs`); the third column is the number of `TREE` cases.
- `crates/rgatk-java/tests/data/hash_set_order.tsv`: `HashSet<String>` built with `new HashSet<>()`
  and `add` in the given order (fields separated by U+0001, `null` written as U+0000), and its
  iteration order.

Throughout, "hash" means the key's `hashCode()` as a 32-bit two's-complement integer; shifts are
described on its 32-bit pattern.

## 1. Key hash and the spread hash

The hash code of a key is taken from the public API:

- `String.hashCode()`: s[0]·31^(n−1) + s[1]·31^(n−2) + … + s[n−1] over the UTF-16 code units, in
  32-bit wrapping arithmetic (Java SE 17 API documentation).
- A `null` key (allowed in `HashMap` and `HashSet`) has hash 0.
- In `hash_order.tsv` the hash is given explicitly.

The map does not use the hash directly. It uses the **spread hash**

    h' = h XOR (h shifted right logically by 16 bits)

on the 32-bit pattern: the upper 16 bits are unchanged, and the lower 16 bits become the XOR of the
lower and upper halves. For `null`, h' = 0.

Examples: h = 1 gives h' = 1; h = 65537 (0x00010001) gives h' = 0x00010000; h = −1 (0xFFFFFFFF)
gives h' = 0xFFFF0000; h = −2147483648 (0x80000000) gives h' = 0x80008000.

## 2. Table capacity, threshold and bucket index

The map has a table of **capacity** C buckets (bins), always a power of two, and a **threshold**.
The table is created lazily, on the first insertion; before that there are no bins (removing from a
map without a table does nothing).

Capacity of the table created at the first insertion:

- `new HashMap<>()`: C = 16.
- `new HashMap<>(n)` with n ≥ 0: C = the smallest power of two that is ≥ n, except that n = 0 and
  n = 1 both give C = 1. (So n = 3 → 4, n = 16 → 16, n = 17 → 32, n = 100 → 128.) Values above 2^30
  are clamped to 2^30.

Threshold: whenever a table of capacity C is in use, the threshold is ⌊0.75 · C⌋, i.e. 0 for C = 1,
1 for C = 2, 3 for C = 4, and 3C/4 for C ≥ 4. (For C = 2^30, the maximum, the threshold is
2^31 − 1 and the table never grows again.)

The **bucket index** of a key in a table of capacity C is h' mod C, i.e. the low log2(C) bits of the
spread hash.

## 3. Bins and iteration order

Each bin holds its keys as an ordered list. Iteration visits the bins in increasing index order
0, 1, …, C − 1, and within each bin visits the keys in list order. Empty bins contribute nothing.

## 4. Insertion (`put` / `HashSet.add`)

To insert key k with spread hash h':

1. If there is no table yet, create it (section 2).
2. Look in bin i = h' mod C. If the bin contains a key equal to k (equal spread hash and `equals`
   true), nothing structural happens: the key keeps its current position, the size is unchanged, no
   growth or tree check happens. (In a `HashMap` the value is replaced; it does not affect order.)
3. Otherwise k is appended at the **end** of bin i's list. Let L be the number of keys the bin held
   before the append. If L ≥ 8 (so the bin now holds 9 or more keys), the "long bin" rule of
   section 6 is applied now, before the size check.
4. The size increases by one. If the new size is strictly greater than the threshold, the table
   grows (section 5).

Note that in step 3–4 two growths can happen for one insertion: one from the long-bin rule and then
another from the size check (which uses the threshold of the table as it is after the first
growth).

## 5. Growth (resize) and redistribution

Growth doubles the capacity from C to 2C (unless C is already 2^30) and sets the threshold to
⌊0.75 · 2C⌋. Every key moves to bin h' mod 2C, which is either its old index j (if bit
log2(C) of h' is 0) or j + C (if that bit is 1).

Order after growth: for each old bin j, the keys that stay in j keep their relative order, and the
keys that move to j + C keep their relative order. Because new bin j receives keys only from old
bin j and new bin j + C only from old bin j, the new lists are exactly the order-preserving split of
the old lists. (A bin with a single key simply moves that key to its new index.)

Growth never reorders keys within a bin otherwise, and the table never shrinks.

## 6. The long-bin rule: grow instead of treeify below 64 buckets, tree bin otherwise

When an insertion appends a new key to a bin that already held 8 or more keys (step 3 above):

- if the table capacity is less than 64, the table grows once (section 5) instead; the bin may
  still be long afterwards, and every later append of a new key to a bin holding ≥ 8 keys applies
  the rule again;
- if the capacity is 64 or more, JDK 17 converts that bin into a **tree bin**, whose iteration order
  this spec does not cover. `hash_order.tsv` marks such cases `TREE` at the moment it happens,
  regardless of what later operations would do. (rgatk first reported them as unsupported; it now
  models them from the spec below, except for unequal keys with equal hash codes meeting in a tree
  bin.)

Tree-bin iteration order is specified separately in [hashmap-tree-bins.md](hashmap-tree-bins.md).

Re-inserting an existing key never triggers the rule (no append happens). Removals never trigger
it.

## 7. Removal

Removing key k looks in bin h' mod C; if a key equal to k is there, it is unlinked from the list
and the other keys of the bin keep their relative order. The size decreases by one. Nothing else
changes: no shrinking, no reordering, the threshold is unchanged. Removing an absent key does
nothing. A later insertion of the same key appends it at the end of its bin like any new key.

## 8. Worked examples (from `hash_order.tsv`)

1. `16 | +0:25,+1:24,+2:41,+3:30 | 1,0,2,3`. Capacity 16. Spread hashes equal the hashes (all
   < 65536). Bins: 25 mod 16 = 9 → [0]; 24 → 8 → [1]; 41 → 9 → [0, 2]; 30 → 14 → [3]. Iteration:
   bin 8, bin 9, bin 14 → 1, 0, 2, 3.
2. `- | +0:1,+1:65537,+2:0,+3:1 | 1,2,0,3`. Spread: 1 → 1; 65537 → 65536 (index 0); 0 → 0; key 3
   has hash 1 (index 1, a different key from key 0). Bin 0 = [1, 2], bin 1 = [0, 3].
3. `1 | +0:31,+1:0,+2:33,+3:58,+4:8,-1:0 | 4,2,3,0`. `new HashMap<>(1)`: C = 1, threshold 0.
   Put 0 → size 1 > 0 → grow to C = 2 (threshold 1): key 0 to bin 1. Put 1 (bin 0) → size 2 > 1 →
   grow to 4 (threshold 3): key 0 to bin 3, key 1 stays in bin 0. Put 2 (33 mod 4 = 1), put 3
   (58 mod 4 = 2) → size 4 > 3 → grow to 8: bins 0 [1], 1 [2], 2 [3], 7 [0]. Put 4 (8 mod 8 = 0)
   → bin 0 = [1, 4]. Remove 1 → bin 0 = [4]. Iteration: 4, 2, 3, 0.
4. `- | +0:3,+1:67,…,+11:707 | TREE` (hashes 64·j + 3). All keys have index 3 in tables of 16, 32
   and 64. Keys 0–7 fill bin 3 (8 keys). Key 8 is appended to a bin of 8 with C = 16 < 64 → grow
   to 32 (all stay in bin 3). Key 9 appended to a bin of 9 with C = 32 → grow to 64. Key 10 appended
   to a bin of 10 with C = 64 → tree bin → `TREE`.
5. In a table of 16, nine keys with hashes 16·j (all index 0) do not treeify: the ninth append grows
   the table to 32 (test `treeify_is_reported` in `crates/rgatk-java/tests/hash_order.rs`).
6. `new HashMap<>(128)` with nine keys of hashes 128·j: the ninth append to bin 0 (holding 8) with
   C = 128 ≥ 64 → `TREE`; with only eight keys the result is an ordinary list.

## 9. Summary of the numbers

| quantity | value |
|---|---|
| default initial capacity | 16 |
| sized constructor capacity | smallest power of two ≥ n; 1 for n ∈ {0, 1}; at most 2^30 |
| threshold | ⌊0.75 · C⌋ |
| grow when | size after an insertion of a new key > threshold |
| long-bin rule | append of a new key to a bin already holding ≥ 8 keys |
| long-bin action | grow if C < 64, else tree bin (unsupported in rgatk) |
| bucket index | (h XOR (h logical-shift-right 16)) mod C |
