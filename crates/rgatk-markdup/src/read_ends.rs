//! Read ends and the MarkDuplicates sort comparator.
use std::cmp::Ordering;

/// Port of picard/src/main/java/picard/sam/markduplicates/util/ReadEnds.java:31
pub const F: i8 = 0;
pub const R: i8 = 1;

/// Port of picard/.../util/ReadEnds.java:33 and ReadEndsForMarkDuplicates.java:51
/// (fields and defaults), plus PhysicalLocationShort tile/x/y (defaults -1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadEnds {
    pub library_id: i16,
    pub orientation: i8,
    pub read1_reference_index: i32,
    pub read1_coordinate: i32,
    pub read2_reference_index: i32,
    pub read2_coordinate: i32,
    pub read_group: i16,
    pub tile: i16,
    pub x: i32,
    pub y: i32,
    pub score: i16,
    pub read1_index_in_file: i64,
    pub read2_index_in_file: i64,
}

impl Default for ReadEnds {
    fn default() -> Self {
        ReadEnds {
            library_id: 0,
            orientation: 0,
            read1_reference_index: -1,
            read1_coordinate: -1,
            read2_reference_index: -1,
            read2_coordinate: -1,
            read_group: -1,
            tile: -1,
            x: -1,
            y: -1,
            score: 0,
            read1_index_in_file: -1,
            read2_index_in_file: -1,
        }
    }
}

impl ReadEnds {
    /// Port of picard/.../util/ReadEnds.java:49 (isPaired): read2ReferenceIndex != -1
    pub fn is_paired(&self) -> bool {
        self.read2_reference_index != -1
    }
}

/// Sign of a Java `int` difference as an Ordering.
fn sign(d: i32) -> Ordering {
    d.cmp(&0)
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:982
/// (ReadEndsMDComparator.compare, useBarcodes = false).
pub fn compare_md(a: &ReadEnds, b: &ReadEnds) -> Ordering {
    let steps: [(i32, i32); 9] = [
        (a.library_id as i32, b.library_id as i32),
        (a.read1_reference_index, b.read1_reference_index),
        (a.read1_coordinate, b.read1_coordinate),
        (a.orientation as i32, b.orientation as i32),
        (a.read2_reference_index, b.read2_reference_index),
        (a.read2_coordinate, b.read2_coordinate),
        (a.tile as i32, b.tile as i32),
        (a.x, b.x),
        (a.y, b.y),
    ];
    for (l, r) in steps {
        let d = sign(l.wrapping_sub(r));
        if d != Ordering::Equal {
            return d;
        }
    }
    // Long.compare tie-breaks
    a.read1_index_in_file
        .cmp(&b.read1_index_in_file)
        .then(a.read2_index_in_file.cmp(&b.read2_index_in_file))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_read_ends_match_java() {
        let e = ReadEnds::default();
        assert_eq!((e.library_id, e.orientation, e.score), (0, 0, 0));
        assert_eq!(e.read1_reference_index, -1);
        assert_eq!(e.read1_coordinate, -1);
        assert_eq!(e.read2_reference_index, -1);
        assert_eq!(e.read2_coordinate, -1);
        assert_eq!((e.read_group, e.tile, e.x, e.y), (-1, -1, -1, -1));
        assert_eq!((e.read1_index_in_file, e.read2_index_in_file), (-1, -1));
        assert!(!e.is_paired());
        assert_eq!((F, R), (0, 1));
    }

    #[test]
    fn comparator_orders_by_library_then_ref_then_coord_then_orientation_then_read2_then_tile_xy_then_index(
    ) {
        let base = ReadEnds::default();
        let mods: [fn(&mut ReadEnds); 11] = [
            |e| e.library_id = 1,
            |e| e.read1_reference_index = 5,
            |e| e.read1_coordinate = 5,
            |e| e.orientation = 1,
            |e| e.read2_reference_index = 5,
            |e| e.read2_coordinate = 5,
            |e| e.tile = 5,
            |e| e.x = 5,
            |e| e.y = 5,
            |e| e.read1_index_in_file = 5,
            |e| e.read2_index_in_file = 5,
        ];
        for (i, m) in mods.iter().enumerate() {
            let mut hi = base;
            m(&mut hi);
            assert_eq!(compare_md(&base, &hi), Ordering::Less, "step {i}");
            assert_eq!(compare_md(&hi, &base), Ordering::Greater, "step {i}");
            // earlier keys dominate later ones
            if i + 1 < mods.len() {
                let mut lo = base;
                lo.library_id = if i == 0 { 0 } else { 1 };
                let mut h2 = hi;
                if i > 0 {
                    h2.library_id = 1;
                }
                assert_eq!(compare_md(&lo, &h2), Ordering::Less);
            }
        }
        assert_eq!(compare_md(&base, &base), Ordering::Equal);
    }

    #[test]
    fn comparator_uses_int_subtraction() {
        let mut a = ReadEnds::default();
        let mut b = ReadEnds::default();
        a.read1_coordinate = i32::MIN;
        b.read1_coordinate = 1;
        assert_eq!(compare_md(&a, &b), Ordering::Greater);
    }
}
