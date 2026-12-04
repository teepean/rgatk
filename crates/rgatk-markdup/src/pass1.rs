//! Pass 1: read the coordinate-sorted input and build sorted fragment read ends.
use std::cmp::Ordering;

use noodles::bam;

use crate::args::FlowArgs;
use crate::error::MarkDupError;
use crate::flow::{flow_duplicate_score, read_end_coordinate};
use crate::input::{data_offset, OpenedInput};
use crate::library::LibraryIdGenerator;
use crate::read_ends::{compare_md, ReadEnds, F, R};
use crate::read_name::ReadNameParser;
use crate::record::{self, HeaderInfo, RecordScratch};
use crate::sorting::{ExternalSorter, SortedIter};
use crate::MarkDupArgs;

/// The read-end comparator as a nameable fn pointer.
pub type ReadEndsCmp = fn(&ReadEnds, &ReadEnds) -> Ordering;

pub struct Pass1 {
    /// Fragment read ends in `compare_md` order.
    pub fragments: SortedIter<ReadEnds, ReadEndsCmp>,
    /// `PG` values seen (None = record without `PG`), unique, in first-seen order.
    pub pg_ids_seen: Vec<Option<String>>,
    pub libraries: LibraryIdGenerator,
    /// Records processed before the first unplaced unmapped record.
    pub records_seen: u64,
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:475
/// (buildSortedReadEndLists, coordinate order, useBarcodes = false) with the flow-mode
/// buildReadEnds (MarkDuplicatesForFlowHelper.java:168 over MarkDuplicates.java:653).
///
/// Reads `source` (the input's header and record blocks); uses `args.flow`,
/// `max_read_ends_in_ram`, `tmp_dirs`, `cancel` and `assume_coordinate_sorted`.
///
/// The header must say `SO:coordinate` unless `args.assume_coordinate_sorted` (Java fails later,
/// at picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:299, after reading the
/// input once). After the first unplaced unmapped record the rest of the file is scanned without
/// building ends or touching PG / library state; a mapped or placed record there is
/// `NotCoordinateSorted`, whatever order is assumed. `cancel` is polled every
/// `cancel::CHECK_INTERVAL` records (`Interrupted`).
pub fn build_read_ends(source: OpenedInput, args: &MarkDupArgs) -> Result<Pass1, MarkDupError> {
    let (flow, cancel) = (&args.flow, &args.cancel);
    let OpenedInput {
        header,
        blocks: mut input,
    } = source;
    let info = HeaderInfo::new(&header);
    if !args.assume_coordinate_sorted && info.sort_order() != Some(b"coordinate".as_slice()) {
        return Err(MarkDupError::NotCoordinateSorted {
            detail: format!(
                "header sort order is {}, expected coordinate",
                info.sort_order()
                    .map(|s| String::from_utf8_lossy(s).into_owned())
                    .unwrap_or_else(|| "unset".to_string())
            ),
        });
    }

    let mut sorter: ExternalSorter<ReadEnds, ReadEndsCmp> = ExternalSorter::new(
        args.max_read_ends_in_ram,
        &args.tmp_dirs,
        compare_md as ReadEndsCmp,
    )
    .with_cancel(cancel.clone());
    let mut libraries = LibraryIdGenerator::new(&info.library_pairs());
    let mut parser = ReadNameParser::new();
    let mut scratch = RecordScratch::new();
    // HashSet in Java; kept unique in first-seen order (raw bytes; latin-1 decoding is injective).
    let mut pg_seen_raw: Vec<Option<Vec<u8>>> = Vec::new();
    let mut pg_ids_seen: Vec<Option<String>> = Vec::new();

    let mut block: Vec<u8> = Vec::new();
    let mut index: i64 = 0;
    let mut reached_unmapped_tail = false;
    while input.next_block(&mut block)? {
        cancel.check_every(index as u64)?;
        let rec = record_ref(&block, index)?;
        // pgIdsSeen.add(rec.getStringAttribute("PG")) for every record, before the break.
        let pg = record::pg_tag_bytes(&rec)?;
        if !pg_seen_raw.iter().any(|s| s.as_deref() == pg) {
            pg_seen_raw.push(pg.map(<[u8]>::to_vec));
            pg_ids_seen.push(pg.map(record::latin1));
        }

        let flags = rec.flags();
        if flags.is_unmapped() {
            if record::reference_index(&rec)? == -1 {
                // Unmapped reads with no coordinate: nothing more for pass 1 (coordinate order).
                reached_unmapped_tail = true;
                break;
            }
            // Unmapped but placed with the mapped reads: skip.
        } else if !(flags.is_secondary() || flags.is_supplementary()) {
            let ends = build_flow_read_ends(
                &rec,
                &info,
                index,
                flow,
                &mut libraries,
                &mut parser,
                &mut scratch,
            )?;
            sorter.add(ends)?;
        }
        index += 1;
    }

    if reached_unmapped_tail {
        let mut tail: u64 = 0;
        while input.next_block(&mut block)? {
            cancel.check_every(tail)?;
            let rec = record_ref(&block, index + tail as i64)?;
            tail += 1;
            if !rec.flags().is_unmapped() || record::reference_index(&rec)? != -1 {
                return Err(MarkDupError::NotCoordinateSorted {
                    detail: format!(
                        "record {} follows the unplaced unmapped reads",
                        String::from_utf8_lossy(record::read_name(&rec))
                    ),
                });
            }
        }
    }

    Ok(Pass1 {
        fragments: sorter.finish()?,
        pg_ids_seen,
        libraries,
        records_seen: index as u64,
    })
}

/// A record block as a `bam::RecordRef`, after checking its fixed fields fit (record number
/// `index` in the error).
fn record_ref(block: &[u8], index: i64) -> Result<bam::RecordRef<'_>, MarkDupError> {
    data_offset(block)
        .and_then(|_| bam::RecordRef::new(block))
        .ok_or_else(|| MarkDupError::Bam(format!("malformed BAM record #{index}")))
}

/// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:168
/// (buildReadEnds) over picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:653.
fn build_flow_read_ends(
    rec: &bam::RecordRef<'_>,
    info: &HeaderInfo,
    index: i64,
    flow: &FlowArgs,
    libraries: &mut LibraryIdGenerator,
    parser: &mut ReadNameParser,
    scratch: &mut RecordScratch,
) -> Result<ReadEnds, MarkDupError> {
    // --- MarkDuplicates.buildReadEnds ---
    let flags = rec.flags();
    let rg = record::rg_tag(rec)?;
    let r = scratch.flow_read(rec, info)?;
    let mut ends = ReadEnds {
        read1_reference_index: record::reference_index(rec)?,
        read1_coordinate: if r.reverse {
            r.unclipped_end
        } else {
            r.unclipped_start
        },
        orientation: if r.reverse { R } else { F },
        read1_index_in_file: index,
        ..Default::default()
    };
    // The base DuplicateScoringStrategy score is computed here in Java (no side effects) and
    // overwritten by the flow score below; skipped.
    let paired_with_mapped_mate = flags.is_segmented() && !flags.is_mate_unmapped();
    if paired_with_mapped_mate {
        ends.read2_reference_index = record::mate_reference_index(rec)?;
    }
    ends.library_id = libraries.library_id(rg);
    if parser.add_location_information(r.name, &mut ends) {
        ends.read_group = info.read_group_index(rg);
    }

    // --- flow-mode adjustments ---
    if paired_with_mapped_mate {
        return Err(MarkDupError::PairedReadInFlowMode {
            read: record::describe(rec, info)?,
        });
    }
    ends.read1_coordinate = read_end_coordinate(&r, !r.reverse, true, flow)?;
    if flow.use_end_in_unpaired_reads {
        ends.read2_coordinate = read_end_coordinate(&r, r.reverse, false, flow)?;
    }
    ends.score = flow_duplicate_score(&r, ends.read2_coordinate, flow)?;
    Ok(ends)
}
