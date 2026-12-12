//! Iteration order of a JDK 17 `java.util.HashMap` / `HashSet` keyed by Java hash codes.
//!
//! Written from the clean-room behaviour specs
//! docs/superpowers/research/2026-12-05-java-behaviour-specs/hashmap-order.md and
//! hashmap-tree-bins.md (both derived from black-box experiments on the oracle JVM) and the Java SE
//! 17 API documentation; no OpenJDK source consulted. The red-black procedures are the textbook
//! (Cormen, Leiserson, Rivest and Stein) ones, with the case choices the tree-bin spec states.
//!
//! **Tree bins are modelled** (tree-bin spec sections 1 to 9): treeify, insertion into a tree
//! bin, the growth split (list, rebuilt tree, or the tree kept whole), `remove(key)` with its
//! small-tree test and root-to-front, iterator removal (neither), `removeAll`'s choice between
//! the two, and the copy constructors.
//!
//! **The one case not modelled** (spec section 7): two unequal keys with equal hash codes that
//! must be placed relative to each other in a tree bin, when the key class is not
//! self-comparable (or its `compareTo` returns 0 for them). Java then breaks the tie by identity
//! hash codes, which are not reproducible, so the order is unpredictable from that point on, for
//! the rest of the map's life and for every copy of it: [`Nondeterministic`].

use std::cmp::Ordering;

const MAX_CAPACITY: usize = 1 << 30;
/// A bin that already holds this many keys triggers the long-bin rule on the next new append.
const LONG_BIN: usize = 8;
/// Tables smaller than this grow instead of turning a long bin into a tree bin.
const MIN_TREE_CAPACITY: usize = 64;
/// A tree-bin half of at most this many keys becomes an ordinary list when the table grows.
const SPLIT_TO_LIST: usize = 6;
/// No node / no slot.
const NIL: u32 = u32::MAX;
const LEFT: usize = 0;
const RIGHT: usize = 1;

/// Error: two unequal keys with equal hash codes had to be ordered in a tree bin, and the keys are
/// not self-comparable (or `compareTo` returned 0): Java breaks the tie by identity hash codes, so
/// the iteration order is not reproducible (tree-bin spec section 7, the fixture's `NONDET`).
/// After this error the map must be discarded: its contents are unspecified.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Nondeterministic;

/// `x.compareTo(y)` of a self-comparable key class (`final class K implements Comparable<K>`):
/// `x` is the key being placed, `y` a key already in the tree.
pub type SelfCompare<K> = fn(&K, &K) -> Ordering;

/// A red-black tree node; `slot` indexes [`JavaHashOrder::slots`] (`NIL` once unlinked).
#[derive(Debug, Clone)]
struct Node {
    slot: u32,
    kids: [u32; 2],
    parent: u32,
    red: bool,
}

/// The red-black tree of a tree bin. Unlinked nodes stay in `nodes` with `slot == NIL`.
#[derive(Debug, Clone)]
struct Tree {
    nodes: Vec<Node>,
    root: u32,
}

/// A bin: its keys in bin order (the order iteration uses), and its tree if it is a tree bin.
#[derive(Debug, Clone, Default)]
struct Bin {
    order: Vec<u32>,
    tree: Option<Tree>,
}

/// Models the key order of a `HashMap` (default load factor 0.75) under inserts, removals and
/// copies, tree bins included.
#[derive(Debug, Clone)]
pub struct JavaHashOrder<K: Eq> {
    /// `None` until the first insertion (lazy allocation, as in Java).
    table: Option<Vec<Bin>>,
    /// The keys with their spread hashes; bins and trees refer to them by index.
    slots: Vec<Option<(i32, K)>>,
    free: Vec<u32>,
    /// Capacity used when the table is created.
    initial_capacity: usize,
    len: usize,
    /// `Some` for a self-comparable key class.
    compare: Option<SelfCompare<K>>,
    /// Bins turned into tree bins by the long-bin rule so far.
    treeifies: usize,
}

impl<K: Eq> Default for JavaHashOrder<K> {
    fn default() -> Self {
        Self::new()
    }
}

/// `h ^ (h >>> 16)` on the 32-bit pattern. Its own inverse.
fn spread(h: i32) -> i32 {
    h ^ (((h as u32) >> 16) as i32)
}

/// Threshold for a table of capacity `c`: floor(0.75 * c).
fn threshold(c: usize) -> usize {
    (c as u64 * 3 / 4) as usize
}

/// The table size for a requested capacity `n`: the smallest power of two >= `n` (1 for `n` of
/// 0 or 1), at most 2^30.
fn table_size_for(n: usize) -> usize {
    if n <= 1 {
        1
    } else {
        n.min(MAX_CAPACITY).next_power_of_two()
    }
}

/// `(int) (s / 0.75f + 1.0f)`: the capacity a map copy asks for (tree-bin spec section 9).
fn copy_request(s: usize) -> usize {
    (s as f32 / 0.75f32 + 1.0f32) as usize
}

impl Tree {
    fn kid(&self, n: u32, side: usize) -> u32 {
        self.nodes[n as usize].kids[side]
    }

    fn parent(&self, n: u32) -> u32 {
        self.nodes[n as usize].parent
    }

    fn is_red(&self, n: u32) -> bool {
        n != NIL && self.nodes[n as usize].red
    }

    fn set_red(&mut self, n: u32, red: bool) {
        self.nodes[n as usize].red = red;
    }

    /// The side of `p` that `n` hangs on.
    fn side_of(&self, p: u32, n: u32) -> usize {
        if self.kid(p, LEFT) == n {
            LEFT
        } else {
            RIGHT
        }
    }

    /// Puts `new` where `old` was under `old`'s parent (or as the black root).
    fn replace_in_parent(&mut self, old: u32, new: u32) {
        let p = self.parent(old);
        if new != NIL {
            self.nodes[new as usize].parent = p;
        }
        if p == NIL {
            self.root = new;
            if new != NIL {
                self.set_red(new, false);
            }
        } else {
            let side = self.side_of(p, old);
            self.nodes[p as usize].kids[side] = new;
        }
    }

    /// Rotation at `x` towards `side`: rotating left (`side == LEFT`) lets x's right child take
    /// x's place, x becoming its left child; rotating right is the mirror image.
    fn rotate(&mut self, x: u32, side: usize) {
        let other = 1 - side;
        let y = self.kid(x, other);
        let inner = self.kid(y, side);
        self.nodes[x as usize].kids[other] = inner;
        if inner != NIL {
            self.nodes[inner as usize].parent = x;
        }
        self.replace_in_parent(x, y);
        self.nodes[y as usize].kids[side] = x;
        self.nodes[x as usize].parent = y;
    }

    /// Insertion fix-up for the newly attached node `x` (tree-bin spec section 8).
    fn fix_insert(&mut self, mut x: u32) {
        self.set_red(x, true);
        loop {
            let mut p = self.parent(x);
            if p == NIL {
                self.set_red(x, false);
                self.root = x;
                return;
            }
            let g = self.parent(p);
            if !self.is_red(p) || g == NIL {
                return;
            }
            let side = self.side_of(g, p);
            let uncle = self.kid(g, 1 - side);
            if self.is_red(uncle) {
                self.set_red(uncle, false);
                self.set_red(p, false);
                self.set_red(g, true);
                x = g;
                continue;
            }
            if x == self.kid(p, 1 - side) {
                x = p;
                self.rotate(x, side);
                p = self.parent(x);
            }
            self.set_red(p, false);
            self.set_red(g, true);
            self.rotate(g, 1 - side);
            return;
        }
    }

    /// Deletion fix-up from `x` (tree-bin spec section 8).
    fn fix_delete(&mut self, mut x: u32) {
        loop {
            if x == self.root {
                return;
            }
            if self.is_red(x) {
                self.set_red(x, false);
                return;
            }
            let mut p = self.parent(x);
            let side = self.side_of(p, x);
            let mut s = self.kid(p, 1 - side);
            if self.is_red(s) {
                self.set_red(s, false);
                self.set_red(p, true);
                self.rotate(p, side);
                p = self.parent(x);
                s = self.kid(p, 1 - side);
            }
            if s == NIL {
                x = p;
                continue;
            }
            let near = self.kid(s, side);
            let mut far = self.kid(s, 1 - side);
            if !self.is_red(far) && !self.is_red(near) {
                self.set_red(s, true);
                x = p;
                continue;
            }
            if !self.is_red(far) {
                self.set_red(near, false);
                self.set_red(s, true);
                self.rotate(s, 1 - side);
                s = self.kid(p, 1 - side);
                far = self.kid(s, 1 - side);
            }
            let p_red = self.is_red(p);
            self.set_red(s, p_red);
            if far != NIL {
                self.set_red(far, false);
            }
            self.set_red(p, false);
            self.rotate(p, side);
            return;
        }
    }

    /// Deletes the node holding `slot` (tree-bin spec section 8): with two children, the in-order
    /// successor's key takes its place in the tree and the successor's old place is unlinked.
    fn delete(&mut self, slot: u32) {
        let mut z = self
            .nodes
            .iter()
            .position(|n| n.slot == slot)
            .expect("tree node of a key in a tree bin") as u32;
        if self.kid(z, LEFT) != NIL && self.kid(z, RIGHT) != NIL {
            let mut s = self.kid(z, RIGHT);
            while self.kid(s, LEFT) != NIL {
                s = self.kid(s, LEFT);
            }
            self.nodes[z as usize].slot = self.nodes[s as usize].slot;
            z = s;
        }
        let child = match self.kid(z, LEFT) {
            NIL => self.kid(z, RIGHT),
            c => c,
        };
        let black = !self.is_red(z);
        if child != NIL {
            self.replace_in_parent(z, child);
            if black {
                self.fix_delete(child);
            }
        } else {
            if black {
                self.fix_delete(z);
            }
            let p = self.parent(z);
            if p != NIL {
                let side = self.side_of(p, z);
                self.nodes[p as usize].kids[side] = NIL;
            } else {
                self.root = NIL;
            }
        }
        let n = &mut self.nodes[z as usize];
        n.slot = NIL;
        n.kids = [NIL, NIL];
        n.parent = NIL;
    }

    /// The small-tree test of `remove(key)` on the tree before the deletion: the root lacks a
    /// right child, or a left child, or its left child lacks a left child.
    fn is_small(&self) -> bool {
        let r = self.root;
        let left = self.kid(r, LEFT);
        self.kid(r, RIGHT) == NIL || left == NIL || self.kid(left, LEFT) == NIL
    }
}

impl Bin {
    /// Moves the root's key to the front of the bin order, if it is not already there.
    fn root_first(&mut self) {
        let Some(tree) = &self.tree else { return };
        let root = tree.nodes[tree.root as usize].slot;
        if self.order[0] != root {
            let at = self
                .order
                .iter()
                .position(|&s| s == root)
                .expect("the root's key is in the bin");
            self.order.remove(at);
            self.order.insert(0, root);
        }
    }
}

/// The keys and the tree order (tree-bin spec section 2).
struct TreeOrder<'a, K> {
    slots: &'a [Option<(i32, K)>],
    compare: Option<SelfCompare<K>>,
}

impl<K> TreeOrder<'_, K> {
    fn entry(&self, slot: u32) -> &(i32, K) {
        self.slots[slot as usize]
            .as_ref()
            .expect("a live slot in a bin")
    }

    /// The side of `p` that the key `(h, key)` (not yet in the tree) goes to: signed spread
    /// hashes, then a self-comparable `compareTo`; otherwise identity hash codes decide.
    fn side(&self, h: i32, key: &K, p: u32, tree: &Tree) -> Result<usize, Nondeterministic> {
        let (ph, pk) = self.entry(tree.nodes[p as usize].slot);
        let order = match h.cmp(ph) {
            Ordering::Equal => match self.compare {
                Some(cmp) => cmp(key, pk),
                None => Ordering::Equal,
            },
            o => o,
        };
        match order {
            Ordering::Less => Ok(LEFT),
            Ordering::Greater => Ok(RIGHT),
            Ordering::Equal => Err(Nondeterministic),
        }
    }

    /// The empty child position the key `(h, key)` descends to from the root.
    fn descend(&self, h: i32, key: &K, tree: &Tree) -> Result<(u32, usize), Nondeterministic> {
        let mut p = tree.root;
        loop {
            let side = self.side(h, key, p, tree)?;
            match tree.kid(p, side) {
                NIL => return Ok((p, side)),
                c => p = c,
            }
        }
    }

    /// Treeify (tree-bin spec section 3): the keys inserted in `order` into an empty red-black
    /// tree; the bin order is `order` with the root's key moved to the front.
    fn treeify(&self, order: Vec<u32>) -> Result<Bin, Nondeterministic> {
        let mut tree = Tree {
            nodes: Vec::with_capacity(order.len()),
            root: NIL,
        };
        for &slot in &order {
            let x = tree.nodes.len() as u32;
            if tree.root == NIL {
                tree.nodes.push(Node {
                    slot,
                    kids: [NIL, NIL],
                    parent: NIL,
                    red: false,
                });
                tree.root = x;
                continue;
            }
            let (h, key) = self.entry(slot);
            let (p, side) = self.descend(*h, key, &tree)?;
            tree.nodes.push(Node {
                slot,
                kids: [NIL, NIL],
                parent: p,
                red: true,
            });
            tree.nodes[p as usize].kids[side] = x;
            tree.fix_insert(x);
        }
        let mut bin = Bin {
            order,
            tree: Some(tree),
        };
        bin.root_first();
        Ok(bin)
    }
}

impl<K: Eq> JavaHashOrder<K> {
    /// `new HashMap<>()`: a table of 16 bins is created on the first insertion.
    pub fn new() -> Self {
        Self::with_table_size(16)
    }

    /// `new HashMap<>(n)`: the table is created on the first insertion with the smallest power of
    /// two >= `n` (1 for `n` of 0 or 1), at most 2^30.
    pub fn with_initial_capacity(n: usize) -> Self {
        Self::with_table_size(table_size_for(n))
    }

    /// `new HashSet<>(collection)` of a collection of `len` elements, before its elements are
    /// added (in the collection's order): `new HashMap<>(max((int) (len / 0.75f) + 1, 16))`.
    pub fn for_hash_set_copy(len: usize) -> Self {
        Self::with_initial_capacity((((len as f32) / 0.75f32) as usize + 1).max(16))
    }

    fn with_table_size(c: usize) -> Self {
        Self {
            table: None,
            slots: Vec::new(),
            free: Vec::new(),
            initial_capacity: c,
            len: 0,
            compare: None,
            treeifies: 0,
        }
    }

    /// Declares the key class self-comparable (its own class declares `Comparable<itself>`, as
    /// `String` does) with `compareTo` = `cmp`: keys with equal hash codes in a tree bin are then
    /// ordered by it, and only a `compareTo` of 0 between unequal keys is [`Nondeterministic`].
    /// Without it (the default) every such tie is. A class that gets `Comparable` from a
    /// superclass or an interface (GATK's `Haplotype`, htsjdk's `Allele`) is not self-comparable.
    pub fn self_comparable(mut self, cmp: SelfCompare<K>) -> Self {
        self.compare = Some(cmp);
        self
    }

    /// How many bins the long-bin rule has turned into tree bins in this map (not counting the
    /// maps it was copied from, nor the trees rebuilt by growth).
    pub fn treeifies(&self) -> usize {
        self.treeifies
    }

    fn index(spread_hash: i32, capacity: usize) -> usize {
        (spread_hash as u32 as usize) & (capacity - 1)
    }

    fn entry(&self, slot: u32) -> &(i32, K) {
        self.slots[slot as usize]
            .as_ref()
            .expect("a live slot in a bin")
    }

    fn alloc(&mut self, h: i32, key: K) -> u32 {
        match self.free.pop() {
            Some(s) => {
                self.slots[s as usize] = Some((h, key));
                s
            }
            None => {
                self.slots.push(Some((h, key)));
                (self.slots.len() - 1) as u32
            }
        }
    }

    /// The bin index and the slot of an equal key, if present.
    fn find(&self, h: i32, key: &K) -> Option<(usize, u32)> {
        let table = self.table.as_ref()?;
        let i = Self::index(h, table.len());
        table[i]
            .order
            .iter()
            .find(|&&s| {
                let (eh, ek) = self.entry(s);
                *eh == h && ek == key
            })
            .map(|&s| (i, s))
    }

    /// Doubles the table (hashmap-order.md section 5, tree-bin spec section 5).
    fn grow(&mut self) -> Result<(), Nondeterministic> {
        let Some(table) = self.table.as_mut() else {
            return Ok(());
        };
        let c = table.len();
        if c >= MAX_CAPACITY {
            return Ok(());
        }
        let old = std::mem::take(table);
        let mut new: Vec<Bin> = Vec::new();
        new.resize_with(c * 2, Bin::default);
        let keys = TreeOrder {
            slots: &self.slots,
            compare: self.compare,
        };
        for (j, bin) in old.into_iter().enumerate() {
            let (low, high): (Vec<u32>, Vec<u32>) = bin
                .order
                .iter()
                .partition(|&&s| keys.entry(s).0 as u32 as usize & c == 0);
            if bin.tree.is_none() {
                // Order preserving split: keys land in j or j + c, in their old order.
                new[j].order = low;
                new[j + c].order = high;
                continue;
            }
            let (low_empty, high_empty) = (low.is_empty(), high.is_empty());
            let mut whole = Some(bin);
            for (at, half, other_empty) in [(j, low, high_empty), (j + c, high, low_empty)] {
                new[at] = if half.is_empty() {
                    Bin::default()
                } else if half.len() <= SPLIT_TO_LIST {
                    Bin {
                        order: half,
                        tree: None,
                    }
                } else if other_empty {
                    // Every key stays together: the same tree and the same bin order.
                    whole.take().expect("one half holds every key")
                } else {
                    keys.treeify(half)?
                };
            }
        }
        *self.table.as_mut().expect("the table being grown") = new;
        Ok(())
    }

    /// Inserts a key with the given Java `hashCode`. `Ok(true)` if the key is new, `Ok(false)` if
    /// an equal key was present (its position is unchanged). `Err(Nondeterministic)` if the key
    /// (or a tree built by the insertion) must be ordered against an unequal key with the same
    /// hash code in a tree bin; the map must then be discarded.
    pub fn insert(&mut self, java_hash: i32, key: K) -> Result<bool, Nondeterministic> {
        let h = spread(java_hash);
        if self.find(h, &key).is_some() {
            return Ok(false);
        }
        let init = self.initial_capacity;
        let c = self
            .table
            .get_or_insert_with(|| {
                let mut t = Vec::new();
                t.resize_with(init, Bin::default);
                t
            })
            .len();
        let i = Self::index(h, c);
        // A tree bin: where the key attaches (before anything changes).
        let attach = match &self.table.as_ref().expect("the table")[i].tree {
            Some(tree) => {
                let keys = TreeOrder {
                    slots: &self.slots,
                    compare: self.compare,
                };
                Some(keys.descend(h, &key, tree)?)
            }
            None => None,
        };
        let slot = self.alloc(h, key);
        let bin = &mut self.table.as_mut().expect("the table")[i];
        if let (Some((p, side)), Some(tree)) = (attach, bin.tree.as_mut()) {
            // Tree insertion (section 4): the new key goes right after its tree parent.
            let x = tree.nodes.len() as u32;
            tree.nodes.push(Node {
                slot,
                kids: [NIL, NIL],
                parent: p,
                red: true,
            });
            tree.nodes[p as usize].kids[side] = x;
            let parent_slot = tree.nodes[p as usize].slot;
            let at = bin
                .order
                .iter()
                .position(|&s| s == parent_slot)
                .expect("the tree parent is in the bin");
            bin.order.insert(at + 1, slot);
            tree.fix_insert(x);
            bin.root_first();
        } else {
            let before = bin.order.len();
            bin.order.push(slot);
            if before >= LONG_BIN {
                if c < MIN_TREE_CAPACITY {
                    self.grow()?;
                } else {
                    let order = std::mem::take(&mut bin.order);
                    let keys = TreeOrder {
                        slots: &self.slots,
                        compare: self.compare,
                    };
                    let treeified = keys.treeify(order)?;
                    self.table.as_mut().expect("the table")[i] = treeified;
                    self.treeifies += 1;
                }
            }
        }
        self.len += 1;
        if self.len > threshold(self.table.as_ref().map_or(0, Vec::len)) {
            self.grow()?;
        }
        Ok(true)
    }

    /// Removes the key in `slot` of bin `i`: `remove(key)` (tree-bin spec section 6.1), or
    /// `Iterator.remove()` (6.2: no small-tree test, no root-to-front).
    fn remove_slot(&mut self, i: usize, slot: u32, by_iterator: bool) {
        let bin = &mut self.table.as_mut().expect("the table")[i];
        let at = bin
            .order
            .iter()
            .position(|&s| s == slot)
            .expect("the key is in its bin");
        bin.order.remove(at);
        if let Some(tree) = bin.tree.as_mut() {
            if bin.order.is_empty() || (!by_iterator && tree.is_small()) {
                bin.tree = None;
            } else {
                tree.delete(slot);
                if !by_iterator {
                    bin.root_first();
                }
            }
        }
        self.slots[slot as usize] = None;
        self.free.push(slot);
        self.len -= 1;
    }

    /// `remove(key)`; true if it was present. In a list bin the other keys keep their order; in
    /// a tree bin the bin may turn back into a list, or its root move to the front.
    pub fn remove(&mut self, java_hash: i32, key: &K) -> bool {
        match self.find(spread(java_hash), key) {
            Some((i, slot)) => {
                self.remove_slot(i, slot, false);
                true
            }
            None => false,
        }
    }

    /// Removal of `key` through an iterator (`Iterator.remove()` on the key set or the
    /// `HashSet`); true if it was present. A tree bin stays a tree bin and its root does not move.
    pub fn remove_by_iterator(&mut self, java_hash: i32, key: &K) -> bool {
        match self.find(spread(java_hash), key) {
            Some((i, slot)) => {
                self.remove_slot(i, slot, true);
                true
            }
            None => false,
        }
    }

    /// `removeAll(c)` of `java.util.AbstractSet` (which `HashSet` and the key set inherit) for a
    /// collection `c` given as (Java hash, key) in its iteration order, duplicates included:
    /// if this set is larger than `c`, `remove` of each element of `c` in order; otherwise this
    /// set is iterated and every key `c` contains is removed through the iterator. True if the set
    /// changed.
    pub fn remove_all(&mut self, c: &[(i32, K)]) -> bool {
        if self.len > c.len() {
            let mut changed = false;
            for (h, k) in c {
                changed |= self.remove(*h, k);
            }
            return changed;
        }
        let Some(table) = self.table.as_ref() else {
            return false;
        };
        let doomed: Vec<(usize, u32)> = table
            .iter()
            .enumerate()
            .flat_map(|(i, b)| b.order.iter().map(move |&s| (i, s)))
            .filter(|&(_, s)| c.iter().any(|(_, k)| *k == self.entry(s).1))
            .collect();
        for &(i, s) in &doomed {
            self.remove_slot(i, s, true);
        }
        !doomed.is_empty()
    }

    /// True if an equal key is present.
    pub fn contains(&self, java_hash: i32, key: &K) -> bool {
        self.find(spread(java_hash), key).is_some()
    }

    /// Keys in Java iteration order: bins by increasing index, each bin in bin order.
    pub fn iter(&self) -> impl Iterator<Item = &K> {
        let slots = &self.slots;
        self.table.iter().flat_map(move |t| {
            t.iter().flat_map(move |b| {
                b.order
                    .iter()
                    .map(move |&s| &slots[s as usize].as_ref().expect("a live slot").1)
            })
        })
    }

    /// Number of keys.
    pub fn len(&self) -> usize {
        self.len
    }

    /// True if there are no keys.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
}

impl<K: Eq + Clone> JavaHashOrder<K> {
    /// `target` with this map's keys put in this map's iteration order (tree-bin spec section 9:
    /// the trees are not copied). The copy keeps the self-comparable `compareTo`.
    fn copy_into(&self, mut target: Self) -> Result<Self, Nondeterministic> {
        target.compare = self.compare;
        let keys: Vec<(i32, K)> = self
            .table
            .iter()
            .flat_map(|t| t.iter().flat_map(|b| b.order.iter()))
            .map(|&s| self.entry(s).clone())
            .collect();
        for (h, k) in keys {
            target.insert(spread(h), k)?;
        }
        Ok(target)
    }

    /// `new HashMap<>(map)`, or `new HashMap<>()` followed by `putAll(map)`: a table of 16 for
    /// an empty map, else the smallest power of two >= `(int) (size / 0.75f + 1.0f)`.
    pub fn map_copy(&self) -> Result<Self, Nondeterministic> {
        let c = match self.len {
            0 => 16,
            s => table_size_for(copy_request(s)),
        };
        self.copy_into(Self::with_table_size(c))
    }

    /// `new HashMap<>(n)` followed by `putAll(map)`: the larger of `new HashMap<>(n)`'s table and,
    /// for a non-empty map, [`map_copy`](Self::map_copy)'s.
    pub fn put_all_copy(&self, n: usize) -> Result<Self, Nondeterministic> {
        let mut c = table_size_for(n);
        if self.len > 0 {
            c = c.max(table_size_for(copy_request(self.len)));
        }
        self.copy_into(Self::with_table_size(c))
    }

    /// `new HashSet<>(keys)`: see [`for_hash_set_copy`](Self::for_hash_set_copy).
    pub fn hash_set_copy(&self) -> Result<Self, Nondeterministic> {
        self.copy_into(Self::for_hash_set_copy(self.len))
    }

    /// `new HashMap<>()` with every key `put` in this map's iteration order (GATK's
    /// `AlleleLikelihoods.removeAllelesToSubset`).
    pub fn reinsert_copy(&self) -> Result<Self, Nondeterministic> {
        self.copy_into(Self::new())
    }
}
