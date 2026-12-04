//! Flow-mode duplicate sets: walks sorted fragment read ends and emits duplicate indexes.
use std::cmp::Ordering;

use crate::args::FlowArgs;
use crate::error::MarkDupError;
use crate::flow::END_INSIGNIFICANT_VALUE;
use crate::read_ends::ReadEnds;
use crate::sorting::ExternalSorter;

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:84
/// (generateDuplicateIndexes, fragment part; useBarcodes = false). Returns the number of
/// duplicate indexes added to `out` (MarkDuplicates.numDuplicateIndices).
pub fn generate_duplicate_indexes<I, C>(
    sorted: I,
    flow: &FlowArgs,
    out: &mut ExternalSorter<i64, C>,
) -> Result<u64, MarkDupError>
where
    I: IntoIterator<Item = Result<ReadEnds, MarkDupError>>,
    C: Fn(&i64, &i64) -> Ordering,
{
    let mut num_duplicates: u64 = 0;
    let mut first_of_next_chunk: Option<ReadEnds> = None;
    let mut c2_min = i32::MAX;
    let mut c2_max = i32::MIN;
    let mut c1_min = i32::MAX;
    let mut c1_max = i32::MIN;
    let mut next_chunk: Vec<ReadEnds> = Vec::with_capacity(200);
    let mut contains_pairs = false;
    let mut contains_frags = false;

    for next in sorted {
        let next = next?;
        let joins = match &first_of_next_chunk {
            Some(first) => are_comparable_with_end_significance(
                first, &next, flow, c2_min, c2_max, c1_min, c1_max,
            ),
            None => false,
        };
        if joins {
            next_chunk.push(next);
            contains_pairs = contains_pairs || next.is_paired();
            contains_frags = contains_frags || !next.is_paired();
            if next.read2_coordinate != END_INSIGNIFICANT_VALUE {
                c2_min = c2_min.min(next.read2_coordinate);
                c2_max = c2_max.max(next.read2_coordinate);
                c1_min = c1_min.min(next.read1_coordinate);
                c1_max = c1_max.max(next.read1_coordinate);

                if first_of_next_chunk.map(|f| f.read2_coordinate) == Some(END_INSIGNIFICANT_VALUE)
                {
                    first_of_next_chunk = Some(next);
                }
            }
        } else {
            if next_chunk.len() > 1 && contains_frags {
                mark_duplicate_fragments(&next_chunk, contains_pairs, out, &mut num_duplicates)?;
            }
            next_chunk.clear();
            next_chunk.push(next);
            first_of_next_chunk = Some(next);
            c1_min = next.read1_coordinate;
            c1_max = next.read1_coordinate;
            if next.read2_coordinate != END_INSIGNIFICANT_VALUE {
                c2_min = next.read2_coordinate;
                c2_max = next.read2_coordinate;
            } else {
                c2_min = i32::MAX;
                c2_max = i32::MIN;
            }
            contains_pairs = next.is_paired();
            contains_frags = !next.is_paired();
        }
    }
    // Java calls this unconditionally for the last chunk.
    mark_duplicate_fragments(&next_chunk, contains_pairs, out, &mut num_duplicates)?;
    Ok(num_duplicates)
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:201
/// (areComparableForDuplicates, compareRead2 = false, useBarcodes = false).
fn are_comparable_for_duplicates(lhs: &ReadEnds, rhs: &ReadEnds) -> bool {
    lhs.library_id == rhs.library_id
        && lhs.read1_reference_index == rhs.read1_reference_index
        && lhs.orientation == rhs.orientation
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:231
/// (areComparableForDuplicatesWithEndSignificance).
fn are_comparable_with_end_significance(
    lhs: &ReadEnds,
    rhs: &ReadEnds,
    flow: &FlowArgs,
    lhs_c2_min: i32,
    lhs_c2_max: i32,
    lhs_c1_min: i32,
    lhs_c1_max: i32,
) -> bool {
    are_comparable_for_duplicates(lhs, rhs)
        && end_coor_in_range_with_uncertainty(
            lhs_c1_min,
            lhs_c1_max,
            rhs.read1_coordinate,
            flow.unpaired_start_uncertainty,
        )
        && (!end_coor_significant(lhs.read2_coordinate, rhs.read2_coordinate)
            || end_coor_in_range_with_uncertainty(
                lhs_c2_min,
                lhs_c2_max,
                rhs.read2_coordinate,
                flow.unpaired_end_uncertainty,
            ))
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:249
fn end_coor_significant(lhs: i32, rhs: i32) -> bool {
    lhs != END_INSIGNIFICANT_VALUE && rhs != END_INSIGNIFICANT_VALUE
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:253
/// (Java `int` arithmetic).
fn end_coor_in_range_with_uncertainty(min: i32, max: i32, coor: i32, uncertainty: i32) -> bool {
    coor >= min.wrapping_sub(uncertainty) && coor <= max.wrapping_add(uncertainty)
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:954
/// (markDuplicateFragments) with addIndexAsDuplicate (:835). The kept read is the first with
/// the strictly highest score (starting from maxScore 0 / best null).
fn mark_duplicate_fragments<C>(
    list: &[ReadEnds],
    contains_pairs: bool,
    out: &mut ExternalSorter<i64, C>,
    num_duplicates: &mut u64,
) -> Result<(), MarkDupError>
where
    C: Fn(&i64, &i64) -> Ordering,
{
    if contains_pairs {
        for end in list {
            if !end.is_paired() {
                out.add(end.read1_index_in_file)?;
                *num_duplicates += 1;
            }
        }
    } else {
        let mut max_score: i16 = 0;
        let mut best: Option<usize> = None;
        for (i, end) in list.iter().enumerate() {
            if end.score > max_score || best.is_none() {
                max_score = end.score;
                best = Some(i);
            }
        }
        for (i, end) in list.iter().enumerate() {
            if Some(i) != best {
                out.add(end.read1_index_in_file)?;
                *num_duplicates += 1;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read_ends::compare_md;

    fn end(idx: i64, start: i32, end: i32, score: i16) -> ReadEnds {
        ReadEnds {
            library_id: 1,
            read1_reference_index: 0,
            read1_coordinate: start,
            read2_coordinate: end,
            score,
            read1_index_in_file: idx,
            ..Default::default()
        }
    }

    fn with_end(uncertainty: i32) -> FlowArgs {
        FlowArgs {
            use_end_in_unpaired_reads: true,
            unpaired_end_uncertainty: uncertainty,
            ..Default::default()
        }
    }

    /// Runs the given ends (already in sort order) and returns the sorted duplicate indexes.
    fn dups(ends: Vec<ReadEnds>, flow: &FlowArgs) -> Vec<i64> {
        let mut out: ExternalSorter<i64> = ExternalSorter::new(1000, &[], i64::cmp);
        let n = generate_duplicate_indexes(ends.into_iter().map(Ok), flow, &mut out).unwrap();
        let v: Vec<i64> = out.finish().unwrap().map(Result::unwrap).collect();
        assert_eq!(n as usize, v.len());
        v
    }

    #[test]
    fn keeps_first_of_highest_score() {
        let e = vec![
            end(0, 100, 200, 10),
            end(1, 100, 200, 30),
            end(2, 100, 200, 20),
            end(3, 100, 200, 30),
        ];
        assert_eq!(dups(e, &with_end(0)), vec![0, 2, 3]);
    }

    #[test]
    fn equal_scores_keep_first_in_sort_order() {
        let e = vec![
            end(5, 100, 200, 7),
            end(2, 100, 200, 7),
            end(9, 100, 200, 7),
        ];
        assert_eq!(dups(e, &with_end(0)), vec![2, 9]);
        // negative scores: the first read still starts as best (best == null)
        let e = vec![end(0, 100, 200, -1), end(1, 100, 200, -1)];
        assert_eq!(dups(e, &with_end(0)), vec![1]);
        let e = vec![end(0, 100, 200, -1), end(1, 100, 200, 0)];
        assert_eq!(dups(e, &with_end(0)), vec![0]);
    }

    #[test]
    fn different_library_not_duplicates() {
        let mut b = end(1, 100, 200, 5);
        b.library_id = 2;
        assert!(dups(vec![end(0, 100, 200, 5), b], &with_end(0)).is_empty());
        // reference and orientation separate too
        let mut c = end(1, 100, 200, 5);
        c.orientation = 1;
        assert!(dups(vec![end(0, 100, 200, 5), c], &with_end(0)).is_empty());
        let mut d = end(1, 100, 200, 5);
        d.read1_reference_index = 1;
        assert!(dups(vec![end(0, 100, 200, 5), d], &with_end(0)).is_empty());
    }

    #[test]
    fn end_uncertainty_window() {
        // 100 -> window [98,102]; 101 grows max -> [98,103]; 103 joins.
        let e = vec![end(0, 50, 100, 1), end(1, 50, 101, 2), end(2, 50, 103, 3)];
        assert_eq!(dups(e, &with_end(2)), vec![0, 1]);
        // without the growth 103 would be outside [98,102]
        let e = vec![end(0, 50, 100, 1), end(2, 50, 103, 3)];
        assert!(dups(e, &with_end(2)).is_empty());
        // uncertainty 0: ends must match exactly
        let e = vec![end(0, 50, 100, 1), end(1, 50, 101, 2)];
        assert!(dups(e, &with_end(0)).is_empty());
    }

    #[test]
    fn start_uncertainty_window() {
        let flow = FlowArgs {
            unpaired_start_uncertainty: 1,
            ..Default::default()
        };
        // read2 unset (-1) everywhere: "significant" (-1 != 0) and equal.
        let e = vec![end(0, 50, -1, 1), end(1, 51, -1, 2), end(2, 53, -1, 3)];
        // 51 is in [49,51] and widens the start range to [50,51]; 53 is outside [49,52].
        assert_eq!(dups(e, &flow), vec![0]);
    }

    #[test]
    fn start_window_does_not_grow_with_insignificant_end() {
        let flow = FlowArgs {
            use_end_in_unpaired_reads: true,
            unpaired_start_uncertainty: 1,
            ..Default::default()
        };
        // 51 joins with insignificant end: start range stays [50,50] -> 52 is outside [49,51]
        let e = vec![end(0, 50, 200, 1), end(1, 51, 0, 2), end(2, 52, 200, 3)];
        assert_eq!(dups(e, &flow), vec![0]);
        // with a significant end, 51 widens the range to [50,51] -> 52 joins
        let e = vec![end(0, 50, 200, 1), end(1, 51, 200, 2), end(2, 52, 200, 3)];
        assert_eq!(dups(e, &flow), vec![0, 1]);
    }

    #[test]
    fn insignificant_end_joins_any() {
        // first has a significant end; insignificant (0) ends join regardless of end
        let e = vec![end(0, 50, 100, 1), end(1, 50, 0, -1), end(2, 50, 0, -1)];
        assert_eq!(dups(e, &with_end(0)), vec![1, 2]);
        // first insignificant, then two different significant ends: the second significant
        // end is compared against the (replaced) first one
        let e = vec![end(0, 50, 0, -1), end(1, 50, 300, 4), end(2, 50, 300, 9)];
        assert_eq!(dups(e, &with_end(0)), vec![0, 1]);
    }

    #[test]
    fn first_of_chunk_replaced_by_significant_end() {
        // chunk starts with end 0 (insignificant), then 100 joins and replaces the first,
        // then 103 (uncertainty 2) is outside [98,102] -> not joined.
        let a = vec![end(0, 50, 0, 10), end(1, 50, 100, 20), end(2, 50, 103, 30)];
        let got_a = dups(a, &with_end(2));
        assert_eq!(got_a, vec![0]);
        // same with the first having end 100: identical result
        let b = vec![
            end(0, 50, 100, 10),
            end(1, 50, 100, 20),
            end(2, 50, 103, 30),
        ];
        assert_eq!(dups(b, &with_end(2)), got_a);
    }

    #[test]
    fn singletons_and_empty_input() {
        assert!(dups(vec![], &with_end(0)).is_empty());
        assert!(dups(vec![end(0, 1, 2, 3)], &with_end(0)).is_empty());
        let e = vec![end(0, 1, 2, 3), end(1, 5, 6, 3), end(2, 5, 6, 4)];
        // final chunk is always marked
        assert_eq!(dups(e, &with_end(0)), vec![1]);
    }

    #[test]
    fn errors_propagate() {
        let mut out: ExternalSorter<i64> = ExternalSorter::new(10, &[], i64::cmp);
        let items = vec![Ok(end(0, 1, 2, 3)), Err(MarkDupError::Bam("boom".into()))];
        assert!(generate_duplicate_indexes(items, &with_end(0), &mut out).is_err());
    }

    #[test]
    fn deep_pileup_keeps_one() {
        const N: i64 = 300_000;
        let mut sorter: ExternalSorter<ReadEnds> = ExternalSorter::new(10_000, &[], compare_md);
        // reverse file order so the sorter really has to reorder; best score at index 1234
        for i in (0..N).rev() {
            let score = if i == 1234 { 50 } else { 10 };
            sorter.add(end(i, 1000, 2000, score)).unwrap();
        }
        let mut out: ExternalSorter<i64> = ExternalSorter::new(10_000, &[], i64::cmp);
        let n =
            generate_duplicate_indexes(sorter.finish().unwrap(), &with_end(0), &mut out).unwrap();
        assert_eq!(n, 299_999);
        let mut expect = 0i64;
        let mut count = 0u64;
        for v in out.finish().unwrap() {
            let v = v.unwrap();
            if expect == 1234 {
                expect += 1;
            }
            assert_eq!(v, expect);
            expect += 1;
            count += 1;
        }
        assert_eq!(count, 299_999);
    }
}
