//! Iteration order of `new HashSet<String>()` after adds.
//!
//! Written from docs/superpowers/research/2026-12-05-java-behaviour-specs/hashmap-order.md and the
//! Java SE 17 API documentation; no OpenJDK source consulted.

use crate::hash::string_hash_code;
use crate::hash_order::JavaHashOrder;

/// Iteration order of a `HashSet<String>` built with `new HashSet<>()` and `add` in the given
/// order. `None` is the null element (hash 0). Duplicates are ignored, as `HashSet.add` does
/// (the first occurrence keeps its position).
///
/// # Panics
/// If two unequal strings with equal hash codes meet in a tree bin (rgatk does not pass
/// `String.compareTo`, so that order counts as unmodelled).
pub fn hash_set_iteration_order(insertion_order: &[Option<String>]) -> Vec<Option<String>> {
    let mut m: JavaHashOrder<Option<String>> = JavaHashOrder::new();
    for e in insertion_order {
        let h = e.as_deref().map_or(0, string_hash_code);
        if m.insert(h, e.clone()).is_err() {
            panic!(
                "hash_set_iteration_order: equal hash codes in a tree bin, which is not modelled"
            );
        }
    }
    m.iter().cloned().collect()
}
