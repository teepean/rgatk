use crate::hash::string_hash_code;

/// Iteration order of a default `java.util.HashSet<String>` (initial capacity 16, load factor
/// 0.75) after adding the (unique) items in `insertion_order`. `None` models `null` (hash 0).
///
/// Models `new HashSet<>()` followed by `add` in order. Limitation: a bin reaching 8 entries
/// triggers resize-or-treeify in Java; that is not modelled.
// Port of java/util/HashMap.java (JDK 17): `hash`, `putVal`, `resize`.
pub fn hash_set_iteration_order(insertion_order: &[Option<String>]) -> Vec<Option<String>> {
    let mut buckets: Vec<Vec<(u32, &Option<String>)>> = vec![Vec::new(); 16];
    let mut size = 0usize;
    for item in insertion_order {
        let h = item.as_deref().map_or(0, |s| string_hash_code(s) as u32);
        let h = h ^ (h >> 16);
        let idx = (h as usize) & (buckets.len() - 1);
        buckets[idx].push((h, item));
        size += 1;
        if size > buckets.len() * 3 / 4 {
            // Resize: walking old bins in order and appending preserves the relative order
            // of the lo/hi split that Java performs.
            let mut grown: Vec<Vec<(u32, &Option<String>)>> = vec![Vec::new(); buckets.len() * 2];
            let mask = grown.len() - 1;
            for e in buckets.into_iter().flatten() {
                grown[(e.0 as usize) & mask].push(e);
            }
            buckets = grown;
        }
    }
    buckets
        .into_iter()
        .flatten()
        .map(|(_, v)| v.clone())
        .collect()
}
