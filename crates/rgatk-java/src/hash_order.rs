//! Iteration order of a JDK 17 `java.util.HashMap` / `HashSet` keyed by Java hash codes.
//!
//! Written from docs/superpowers/research/2026-12-05-java-behaviour-specs/hashmap-order.md and the
//! Java SE 17 API documentation; no OpenJDK source consulted.

const MAX_CAPACITY: usize = 1 << 30;
/// A bin that already holds this many keys triggers the long-bin rule on the next new append.
const LONG_BIN: usize = 8;
/// Tables smaller than this grow instead of turning a long bin into a tree bin.
const MIN_TREE_CAPACITY: usize = 64;

/// Error: a bin would have become a tree bin (table capacity at least 64), whose iteration order
/// is not modelled. After `Err(TreeBin)` the map must be discarded: its contents are unspecified.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TreeBin;

/// Models the key order of a `HashMap` (default load factor 0.75) under inserts and removals.
#[derive(Debug, Clone)]
pub struct JavaHashOrder<K: Eq> {
    /// `None` until the first insertion (lazy allocation, as in Java).
    table: Option<Vec<Vec<(i32, K)>>>,
    /// Capacity used when the table is created.
    initial_capacity: usize,
    len: usize,
}

impl<K: Eq> Default for JavaHashOrder<K> {
    fn default() -> Self {
        Self::new()
    }
}

/// `h ^ (h >>> 16)` on the 32-bit pattern.
fn spread(h: i32) -> i32 {
    h ^ (((h as u32) >> 16) as i32)
}

/// Threshold for a table of capacity `c`: floor(0.75 * c).
fn threshold(c: usize) -> usize {
    (c as u64 * 3 / 4) as usize
}

impl<K: Eq> JavaHashOrder<K> {
    /// `new HashMap<>()`: a table of 16 bins is created on the first insertion.
    pub fn new() -> Self {
        Self {
            table: None,
            initial_capacity: 16,
            len: 0,
        }
    }

    /// `new HashMap<>(n)`: the table is created on the first insertion with the smallest power of
    /// two >= `n` (1 for `n` of 0 or 1), at most 2^30.
    pub fn with_initial_capacity(n: usize) -> Self {
        let c = if n <= 1 {
            1
        } else {
            n.min(MAX_CAPACITY).next_power_of_two()
        };
        Self {
            table: None,
            initial_capacity: c,
            len: 0,
        }
    }

    fn index(spread_hash: i32, capacity: usize) -> usize {
        (spread_hash as u32 as usize) & (capacity - 1)
    }

    fn grow(table: &mut Vec<Vec<(i32, K)>>) {
        let c = table.len();
        if c >= MAX_CAPACITY {
            return;
        }
        let old = std::mem::take(table);
        let mut new: Vec<Vec<(i32, K)>> = Vec::new();
        new.resize_with(c * 2, Vec::new);
        for (j, bin) in old.into_iter().enumerate() {
            for (h, k) in bin {
                // Order preserving split: keys land in j or j + c, appended in old order.
                new[Self::index(h, c * 2)].push((h, k));
                debug_assert!(Self::index(h, c * 2) == j || Self::index(h, c * 2) == j + c);
            }
        }
        *table = new;
    }

    /// Inserts a key with the given Java `hashCode`. `Ok(true)` if the key is new, `Ok(false)` if
    /// an equal key was present (its position is unchanged). `Err(TreeBin)` if a bin would become
    /// a tree bin; the map must then be discarded.
    pub fn insert(&mut self, java_hash: i32, key: K) -> Result<bool, TreeBin> {
        let h = spread(java_hash);
        let init = self.initial_capacity;
        let table = self.table.get_or_insert_with(|| {
            let mut t = Vec::new();
            t.resize_with(init, Vec::new);
            t
        });
        let i = Self::index(h, table.len());
        if table[i].iter().any(|(eh, ek)| *eh == h && *ek == key) {
            return Ok(false);
        }
        let before = table[i].len();
        table[i].push((h, key));
        if before >= LONG_BIN {
            if table.len() < MIN_TREE_CAPACITY {
                Self::grow(table);
            } else {
                return Err(TreeBin);
            }
        }
        self.len += 1;
        if self.len > threshold(table.len()) {
            Self::grow(table);
        }
        Ok(true)
    }

    /// Removes `key`; true if it was present. Other keys keep their order.
    pub fn remove(&mut self, java_hash: i32, key: &K) -> bool {
        let h = spread(java_hash);
        let Some(table) = self.table.as_mut() else {
            return false;
        };
        let i = Self::index(h, table.len());
        match table[i].iter().position(|(eh, ek)| *eh == h && ek == key) {
            Some(p) => {
                table[i].remove(p);
                self.len -= 1;
                true
            }
            None => false,
        }
    }

    /// True if an equal key is present.
    pub fn contains(&self, java_hash: i32, key: &K) -> bool {
        let h = spread(java_hash);
        match &self.table {
            None => false,
            Some(t) => t[Self::index(h, t.len())]
                .iter()
                .any(|(eh, ek)| *eh == h && ek == key),
        }
    }

    /// Keys in Java iteration order: bins by increasing index, each bin in list order.
    pub fn iter(&self) -> impl Iterator<Item = &K> {
        self.table
            .iter()
            .flat_map(|t| t.iter().flat_map(|b| b.iter().map(|(_, k)| k)))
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
