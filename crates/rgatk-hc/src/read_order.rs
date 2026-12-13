// Ported from GATK 4.6.2.0 ReadCoordinateComparator.java, ReadUtils.java and SAMRecordToGATKReadAdapter.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// Unclipped starts and ends follow htsjdk 4.2.0 (MIT) SAMUtils.java.
//! Read geometry and ordering as GATK's `GATKRead` presents it: the positions of a mapped read
//! (0 for an unmapped one, `ReadConstants.UNSET_POSITION`), soft and unclipped starts and ends,
//! the reference-coordinate to read-index walk, fragment-size and adaptor-boundary rules, and
//! `ReadCoordinateComparator`.
//!
//! `ReadCoordinateComparator(header)` only uses the header to turn contig names into indices;
//! an `HcRead` already holds the indices, so [`read_coordinate_cmp`] takes no header.

use std::cmp::Ordering;

use crate::cigar::{consumes_read, consumes_reference, is_clipping};
use crate::reads::{CigarOp, HcRead};

pub const READ_INDEX_NOT_FOUND: i32 = -1;

const PAIRED: u16 = 0x1;
const PROPER_PAIR: u16 = 0x2;
const UNMAPPED: u16 = 0x4;
const MATE_UNMAPPED: u16 = 0x8;
const REVERSE: u16 = 0x10;
const MATE_REVERSE: u16 = 0x20;
const FIRST: u16 = 0x40;
const SECOND: u16 = 0x80;
const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;
const SUPPLEMENTARY: u16 = 0x800;

/// `GATKRead.isPaired`.
pub fn is_paired(r: &HcRead) -> bool {
    r.flags & PAIRED != 0
}

/// `GATKRead.isReverseStrand`.
pub fn is_reverse(r: &HcRead) -> bool {
    r.flags & REVERSE != 0
}

/// `GATKRead.mateIsUnmapped` for a paired read: the flag, no mate contig, or no mate start.
pub fn mate_is_unmapped(r: &HcRead) -> bool {
    r.flags & MATE_UNMAPPED != 0 || r.mate_contig.is_none() || r.mate_start.is_none_or(|s| s == 0)
}

/// `GATKRead.getMateStart` (0 when the mate is unmapped).
pub fn mate_start(r: &HcRead) -> i32 {
    if mate_is_unmapped(r) {
        0
    } else {
        r.mate_start.unwrap_or(0)
    }
}

/// `GATKRead.getStart`: 0 for an unmapped read.
pub fn read_start(r: &HcRead) -> i32 {
    if r.is_unmapped() {
        0
    } else {
        r.start
    }
}

/// `GATKRead.getEnd`: 0 for an unmapped read.
pub fn read_end(r: &HcRead) -> i32 {
    if r.is_unmapped() {
        0
    } else {
        r.end
    }
}

/// `ReadUtils.getSoftStart`: the start less the leading soft clips (hard clips are skipped).
pub fn soft_start(r: &HcRead) -> i32 {
    let mut s = read_start(r);
    for &(op, n) in &r.cigar {
        if op == CigarOp::SoftClip {
            s -= n as i32;
        } else if op != CigarOp::HardClip {
            break;
        }
    }
    s
}

/// `ReadUtils.getSoftEnd`.
pub fn soft_end(r: &HcRead) -> i32 {
    let mut found_aligned = false;
    let mut e = read_end(r);
    for &(op, n) in r.cigar.iter().rev() {
        if op == CigarOp::SoftClip {
            e += n as i32;
        } else if op != CigarOp::HardClip {
            found_aligned = true;
            break;
        }
    }
    if !found_aligned {
        e = read_end(r);
    }
    e
}

/// `GATKRead.getUnclippedStart`: 0 for an unmapped read, else the start less every leading soft
/// and hard clip.
pub fn unclipped_start(r: &HcRead) -> i32 {
    if r.is_unmapped() {
        return 0;
    }
    let mut s = r.start;
    for &(op, n) in &r.cigar {
        if is_clipping(op) {
            s -= n as i32;
        } else {
            break;
        }
    }
    s
}

/// `GATKRead.getUnclippedEnd`.
pub fn unclipped_end(r: &HcRead) -> i32 {
    if r.is_unmapped() {
        return 0;
    }
    let mut e = r.end;
    for &(op, n) in r.cigar.iter().rev() {
        if is_clipping(op) {
            e += n as i32;
        } else {
            break;
        }
    }
    e
}

/// `ReadUtils.hasWellDefinedFragmentSize`.
pub fn has_well_defined_fragment_size(r: &HcRead) -> bool {
    if r.template_len == 0 || !is_paired(r) || r.is_unmapped() || mate_is_unmapped(r) {
        return false;
    }
    if is_reverse(r) == (r.flags & MATE_REVERSE != 0) {
        return false;
    }
    if is_reverse(r) {
        read_end(r) > mate_start(r)
    } else {
        // Java int arithmetic wraps
        read_start(r) <= mate_start(r).wrapping_add(r.template_len)
    }
}

/// `ReadUtils.getAdaptorBoundary`: `None` is `CANNOT_COMPUTE_ADAPTOR_BOUNDARY`.
pub fn adaptor_boundary(r: &HcRead) -> Option<i32> {
    if !has_well_defined_fragment_size(r) {
        None
    } else if is_reverse(r) {
        Some(mate_start(r).wrapping_sub(1))
    } else {
        Some(read_start(r).wrapping_add(r.template_len.wrapping_abs()))
    }
}

/// `ReadUtils.isInsideRead`.
pub fn is_inside_read(r: &HcRead, coord: i32) -> bool {
    coord >= read_start(r) && coord <= read_end(r)
}

/// `ReadUtils.getReadIndexForReferenceCoordinate(alignmentStart, cigar, refCoord)`: the 0-based
/// read index of a reference coordinate (soft clips count as aligned; inside a deletion the index
/// after it) and the operator of the element holding it; `None` is `(READ_INDEX_NOT_FOUND, null)`.
pub fn read_index_for_reference_coordinate(
    alignment_start: i32,
    cigar: &[(CigarOp, u32)],
    ref_coord: i32,
) -> Option<(i32, CigarOp)> {
    if ref_coord < alignment_start {
        return None;
    }
    let mut last_read = 0i32;
    let mut last_ref = alignment_start;
    for &(op, n) in cigar {
        let first_read = last_read;
        let first_ref = last_ref;
        let n = n as i32;
        if consumes_read(op) {
            last_read += n;
        }
        if consumes_reference(op) || op == CigarOp::SoftClip {
            last_ref += n;
        }
        if first_ref <= ref_coord && ref_coord < last_ref {
            let at = first_read
                + if consumes_read(op) {
                    ref_coord - first_ref
                } else {
                    0
                };
            return Some((at, op));
        }
    }
    None
}

/// `ReadUtils.getReadIndexForReferenceCoordinate(read, refCoord)`.
pub fn read_index_for_ref(r: &HcRead, ref_coord: i32) -> Option<(i32, CigarOp)> {
    read_index_for_reference_coordinate(soft_start(r), &r.cigar, ref_coord)
}

/// `ReadUtils.getSAMFlagsForRead`.
pub fn sam_flags_for_read(r: &HcRead) -> i32 {
    let paired = is_paired(r);
    let unmapped = r.is_unmapped();
    let mut f = 0u16;
    if paired {
        f |= PAIRED;
    }
    if paired && r.flags & PROPER_PAIR != 0 {
        f |= PROPER_PAIR;
    }
    if unmapped {
        f |= UNMAPPED;
    }
    if paired && mate_is_unmapped(r) {
        f |= MATE_UNMAPPED;
    }
    if !unmapped && is_reverse(r) {
        f |= REVERSE;
    }
    if paired && !mate_is_unmapped(r) && r.flags & MATE_REVERSE != 0 {
        f |= MATE_REVERSE;
    }
    if paired && r.flags & FIRST != 0 {
        f |= FIRST;
    }
    if paired && r.flags & SECOND != 0 {
        f |= SECOND;
    }
    f |= r.flags & (SECONDARY | QC_FAIL | DUPLICATE | SUPPLEMENTARY);
    i32::from(f)
}

/// `ReadCoordinateComparator.compareCoordinates`: unplaced reads (no contig) are not
/// representable as `HcRead`, so this is the contig index then the assigned start.
pub fn compare_coordinates(a: &HcRead, b: &HcRead) -> Ordering {
    a.contig.cmp(&b.contig).then(a.start.cmp(&b.start))
}

/// `ReadCoordinateComparator.compare`: coordinates, forward before reverse strand, name, SAM
/// flags, mapping quality, for two paired reads the mate contig and start, then fragment length.
pub fn read_coordinate_cmp(a: &HcRead, b: &HcRead) -> Ordering {
    let c = compare_coordinates(a, b);
    if c != Ordering::Equal {
        return c;
    }
    if is_reverse(a) != is_reverse(b) {
        return if is_reverse(a) {
            Ordering::Greater
        } else {
            Ordering::Less
        };
    }
    let c = a.name.cmp(&b.name);
    if c != Ordering::Equal {
        return c;
    }
    let c = sam_flags_for_read(a).cmp(&sam_flags_for_read(b));
    if c != Ordering::Equal {
        return c;
    }
    let c = a.mapq.cmp(&b.mapq);
    if c != Ordering::Equal {
        return c;
    }
    if is_paired(a) && is_paired(b) {
        let mate_index = |r: &HcRead| {
            if mate_is_unmapped(r) {
                -1
            } else {
                r.mate_contig.map_or(-1, |c| c as i64)
            }
        };
        let c = mate_index(a).cmp(&mate_index(b));
        if c != Ordering::Equal {
            return c;
        }
        let c = mate_start(a).cmp(&mate_start(b));
        if c != Ordering::Equal {
            return c;
        }
    }
    a.template_len.cmp(&b.template_len)
}
