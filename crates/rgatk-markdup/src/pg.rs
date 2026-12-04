//! `@PG` ID chaining.

use rgatk_java::{hash_set_iteration_order, positive_four_digit_base36};
use std::collections::HashSet;

/// One new `@PG` record to add to the output header.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NewPg {
    pub id: String,
    /// The existing `PG` tag value this record chains from (`None` for reads without `PG`).
    pub previous: Option<String>,
}

// Port of picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:132
// and htsjdk/src/main/java/htsjdk/samtools/SAMFileHeader.java:410 (`PgIdGenerator`).
pub fn chain_pg_ids(
    existing_header_pg_ids: &[String],
    pg_ids_seen_insertion_order: &[Option<String>],
    program_record_id: &str,
) -> Vec<NewPg> {
    // A Java HashSet holds unique values: dedupe, keeping first occurrence.
    let mut uniq: Vec<Option<String>> = Vec::new();
    for s in pg_ids_seen_insertion_order {
        if !uniq.contains(s) {
            uniq.push(s.clone());
        }
    }
    let mut taken: HashSet<String> = existing_header_pg_ids.iter().cloned().collect();
    let mut record_counter: i32 = taken.len() as i32;
    let mut out = Vec::new();
    for seen in hash_set_iteration_order(&uniq) {
        let id = if !taken.contains(program_record_id) {
            taken.insert(program_record_id.to_string());
            record_counter = record_counter.wrapping_add(1);
            program_record_id.to_string()
        } else {
            let new_id = loop {
                let cand = format!(
                    "{program_record_id}.{}",
                    positive_four_digit_base36(record_counter)
                );
                record_counter = record_counter.wrapping_add(1);
                if !taken.contains(&cand) {
                    break cand;
                }
            };
            taken.insert(new_id.clone());
            new_id
        };
        out.push(NewPg { id, previous: seen });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn s(v: &[&str]) -> Vec<String> {
        v.iter().map(|x| x.to_string()).collect()
    }

    #[test]
    fn pg_single_null_seen() {
        let out = chain_pg_ids(&s(&["bwa"]), &[None], "MarkDuplicates");
        assert_eq!(
            out,
            vec![NewPg {
                id: "MarkDuplicates".into(),
                previous: None
            }]
        );
    }

    #[test]
    fn pg_collides_with_existing() {
        // taken = {bwa, MarkDuplicates}; counter starts at 2.
        let out = chain_pg_ids(&s(&["bwa", "MarkDuplicates"]), &[None], "MarkDuplicates");
        assert_eq!(
            out,
            vec![NewPg {
                id: "MarkDuplicates.2".into(),
                previous: None
            }]
        );
    }

    #[test]
    fn pg_multiple_seen_follow_hashset_order() {
        // Golden `mixed`: header @PG pgA, pgB, pgC, samtools (4); pass 1 sees pgA, pgB and
        // a read without PG. GATK output: null -> MarkDuplicates, pgB -> .5, pgA -> .6.
        let existing = s(&["pgA", "pgB", "pgC", "samtools"]);
        let seen = [Some("pgA".to_string()), Some("pgB".to_string()), None];
        let out = chain_pg_ids(&existing, &seen, "MarkDuplicates");
        // Chain order is the HashSet iteration order: null, pgB, pgA.
        let np = |id: &str, prev: Option<&str>| NewPg {
            id: id.into(),
            previous: prev.map(Into::into),
        };
        assert_eq!(
            out,
            vec![
                np("MarkDuplicates", None),
                np("MarkDuplicates.5", Some("pgB")),
                np("MarkDuplicates.6", Some("pgA")),
            ]
        );
    }

    #[test]
    fn pg_existing_pg_fixture_skips_taken_ids() {
        // Golden `existing_pg`: header has MarkDuplicates, MarkDuplicates.1, samtools (3).
        // GATK allocated .3, .4, .5 (the base id is taken; counter starts at 3).
        let existing = s(&["MarkDuplicates", "MarkDuplicates.1", "samtools"]);
        let seen = [
            Some("MarkDuplicates".to_string()),
            Some("MarkDuplicates.1".to_string()),
            None,
        ];
        let np = |id: &str, prev: Option<&str>| NewPg {
            id: id.into(),
            previous: prev.map(Into::into),
        };
        assert_eq!(
            chain_pg_ids(&existing, &seen, "MarkDuplicates"),
            vec![
                np("MarkDuplicates.3", None),
                np("MarkDuplicates.4", Some("MarkDuplicates.1")),
                np("MarkDuplicates.5", Some("MarkDuplicates")),
            ]
        );
        // Duplicate seen entries are deduplicated like a HashSet.
        let dup = [
            seen[0].clone(),
            seen[1].clone(),
            None,
            seen[0].clone(),
            None,
        ];
        assert_eq!(chain_pg_ids(&existing, &dup, "MarkDuplicates").len(), 3);
    }
}
