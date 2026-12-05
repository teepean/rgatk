//! Library names, ids and per-library metrics.

use crate::metrics::FlowDuplicationMetrics;
use rgatk_java::java_utf16_cmp;
use std::collections::HashMap;

const UNKNOWN_LIBRARY: &str = "Unknown Library";

/// The library of each read group (`RG ID` -> `LB`), as `LibraryIdGenerator::library_name`
/// looks it up; a copy can go to other threads (pass 2's workers).
#[derive(Debug, Clone)]
pub struct LibraryNames {
    read_groups: HashMap<String, Option<String>>,
}

impl LibraryNames {
    // Port of picard/src/main/java/picard/sam/markduplicates/util/LibraryIdGenerator.java:110
    pub fn library_name(&self, rg: Option<&[u8]>) -> String {
        if let Some(id) = rg {
            if let Some(Some(lb)) = self.read_groups.get(String::from_utf8_lossy(id).as_ref()) {
                return lb.clone();
            }
        }
        UNKNOWN_LIBRARY.to_string()
    }
}

// Port of picard/src/main/java/picard/sam/markduplicates/util/LibraryIdGenerator.java:52
pub struct LibraryIdGenerator {
    names: LibraryNames,
    library_ids: HashMap<String, i16>,
    next_library_id: i16,
    metrics: HashMap<String, FlowDuplicationMetrics>,
}

impl LibraryIdGenerator {
    // Port of picard/src/main/java/picard/sam/markduplicates/util/LibraryIdGenerator.java:62
    pub fn new(read_groups: &[(String, Option<String>)]) -> Self {
        let mut metrics: HashMap<String, FlowDuplicationMetrics> = HashMap::new();
        for (_, lb) in read_groups {
            let library = lb.clone().unwrap_or_else(|| UNKNOWN_LIBRARY.to_string());
            metrics
                .entry(library.clone())
                .or_insert_with(|| FlowDuplicationMetrics {
                    library,
                    ..Default::default()
                });
        }
        LibraryIdGenerator {
            names: LibraryNames {
                read_groups: read_groups.iter().cloned().collect(),
            },
            library_ids: HashMap::new(),
            next_library_id: 1,
            metrics,
        }
    }

    // Port of picard/src/main/java/picard/sam/markduplicates/util/LibraryIdGenerator.java:110
    pub fn library_name(&self, rg: Option<&[u8]>) -> String {
        self.names.library_name(rg)
    }

    /// The read groups' libraries, for looking them up elsewhere.
    pub fn names(&self) -> LibraryNames {
        self.names.clone()
    }

    // Port of picard/src/main/java/picard/sam/markduplicates/util/LibraryIdGenerator.java:125
    pub fn library_id(&mut self, rg: Option<&[u8]>) -> i16 {
        let library = self.library_name(rg);
        if let Some(&id) = self.library_ids.get(&library) {
            return id;
        }
        let id = self.next_library_id;
        self.next_library_id = self.next_library_id.wrapping_add(1);
        self.library_ids.insert(library, id);
        id
    }

    // Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:207
    pub fn metrics_for(&mut self, library: &str) -> &mut FlowDuplicationMetrics {
        self.metrics
            .entry(library.to_string())
            .or_insert_with(|| FlowDuplicationMetrics {
                library: library.to_string(),
                ..Default::default()
            })
    }

    /// The library ids handed out so far, by id (tests compare generators with it).
    #[cfg(test)]
    pub(crate) fn assigned_ids(&self) -> Vec<(i16, String)> {
        let mut v: Vec<_> = self
            .library_ids
            .iter()
            .map(|(name, &id)| (id, name.clone()))
            .collect();
        v.sort();
        v
    }

    /// Metrics in Java `TreeMap<String,..>` order.
    // Port of picard/src/main/java/picard/sam/markduplicates/util/LibraryIdGenerator.java:52
    pub fn into_metrics(self) -> Vec<FlowDuplicationMetrics> {
        let mut v: Vec<_> = self.metrics.into_values().collect();
        v.sort_by(|a, b| java_utf16_cmp(&a.library, &b.library));
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn gen() -> LibraryIdGenerator {
        LibraryIdGenerator::new(&[("rg1".into(), Some("libB".into())), ("rg2".into(), None)])
    }

    #[test]
    fn rg_without_lb_is_unknown_library() {
        assert_eq!(gen().library_name(Some(b"rg2")), "Unknown Library");
        assert_eq!(gen().library_name(Some(b"rg1")), "libB");
    }

    #[test]
    fn missing_rg_is_unknown_library() {
        assert_eq!(gen().library_name(None), "Unknown Library");
        assert_eq!(gen().library_name(Some(b"nope")), "Unknown Library");
    }

    #[test]
    fn names_look_up_as_the_generator() {
        let g = gen();
        let names = g.names();
        for rg in [None, Some(b"rg1".as_slice()), Some(b"rg2"), Some(b"nope")] {
            assert_eq!(names.library_name(rg), g.library_name(rg), "{rg:?}");
        }
    }

    #[test]
    fn library_ids_in_first_seen_order() {
        let mut g = gen();
        assert_eq!(g.library_id(None), 1);
        assert_eq!(g.library_id(Some(b"rg1")), 2);
        assert_eq!(g.library_id(Some(b"rg2")), 1);
        assert_eq!(g.library_id(Some(b"rg1")), 2);
    }

    #[test]
    fn metrics_sorted_by_java_string_order() {
        let mut g = LibraryIdGenerator::new(&[("a".into(), Some("b_lib".into()))]);
        g.metrics_for("Zlib");
        g.metrics_for("alib");
        g.metrics_for("\u{1F600}");
        g.metrics_for("\u{FF21}");
        let names: Vec<_> = g.into_metrics().into_iter().map(|m| m.library).collect();
        // UTF-16 order: surrogate pair (D83D) sorts before U+FF21.
        assert_eq!(
            names,
            vec!["Zlib", "alib", "b_lib", "\u{1F600}", "\u{FF21}"]
        );
    }

    #[test]
    fn prepopulated_from_read_groups() {
        let m = gen().into_metrics();
        let names: Vec<_> = m.iter().map(|m| m.library.as_str()).collect();
        assert_eq!(names, vec!["Unknown Library", "libB"]);
    }
}
