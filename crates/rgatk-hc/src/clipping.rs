// Ported from GATK 4.6.2.0 ReadClipper.java, ClippingOp.java, ClippingRepresentation.java, CigarUtils.java (clipCigar, alignmentStartShift, revertSoftClips), ReadUtils.java (emptyRead, base indel qualities), SAMRecordToGATKReadAdapter.java (hardClipAttributes) and FlowBasedRead.java (HARD_CLIPPED_TAGS) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The `H` value as a `byte[]` (StringUtil.hexStringToBytes) and arrays re-stored signed (SAMRecord.setAttribute) follow htsjdk 4.2.0 (MIT).
//! GATK's `ReadClipper` for the operations HaplotypeCaller's region finalisation uses: hard
//! clipping low-quality tails, soft-clipped bases, a reference interval and adaptor sequence, and
//! reverting soft clips. Every function returns a new read; a read with no bases left is GATK's
//! `ReadUtils.emptyRead` (unmapped, MAPQ 0, no CIGAR, no bases, no attributes but `RG`).
//!
//! Where GATK throws (`GATKException`, `IllegalArgumentException`, a `NullPointerException`
//! from an unmatched reference coordinate, a base quality above 127 reaching
//! `setBaseQualities`) the function returns `HcError::ReadClipping`. Soft-clip representations
//! of `ClippingOp` are not ported (HaplotypeCaller does not use them). Flow mode's
//! `hardClipAttributes` (the flow tags sliced with every hard clip) is [`ReadClipper::flow_tags`].

use std::ops::Range;

use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;

use crate::cigar::CigarBuilder;
use crate::cigar::{consumes_read, consumes_reference, is_clipping, reference_length, Cigar};
use crate::error::HcError;
use crate::read_order::{
    adaptor_boundary, is_inside_read, is_reverse, read_end, read_index_for_ref, read_start,
    soft_start, READ_INDEX_NOT_FOUND,
};
use crate::reads::{CigarOp, HcRead};

const UNMAPPED: u16 = 0x4;
/// `ReadUtils.DEFAULT_INSERTION_DELETION_QUAL`.
const DEFAULT_INSERTION_DELETION_QUAL: u8 = 45;
const BI: Tag = Tag::new(b'B', b'I');
const BD: Tag = Tag::new(b'B', b'D');

fn err(msg: impl Into<String>) -> HcError {
    HcError::ReadClipping(msg.into())
}

fn len(read: &HcRead) -> i32 {
    read.bases.len() as i32
}

/// Recomputes `end` after the CIGAR or start changed (htsjdk `getAlignmentEnd`).
fn refresh_end(read: &mut HcRead) {
    read.end = read.start + reference_length(&read.cigar) - 1;
}

/// `GATKRead.setPosition(contig, start)`: also clears the unmapped flag.
fn set_position(read: &mut HcRead, start: i32) {
    read.start = start;
    read.flags &= !UNMAPPED;
    refresh_end(read);
}

/// `ReadUtils.emptyRead`.
pub fn empty_read(read: &HcRead) -> HcRead {
    let mut e = read.clone();
    e.flags |= UNMAPPED;
    e.mapq = 0;
    e.cigar = Vec::new();
    e.bases = Vec::new();
    e.quals = Vec::new();
    let rg = e.data.get(&Tag::READ_GROUP).cloned();
    e.data.clear();
    if let Some(rg) = rg {
        e.data.insert(Tag::READ_GROUP, rg);
    }
    refresh_end(&mut e);
    e
}

/// `GATKRead.isEmpty`.
pub fn is_empty(read: &HcRead) -> bool {
    read.bases.is_empty()
}

/// `CigarUtils.clipCigar` with a hard or soft clipping operator.
pub fn clip_cigar(
    cigar: &[(CigarOp, u32)],
    start: i32,
    stop: i32,
    clipping_operator: CigarOp,
) -> Result<Cigar, HcError> {
    if !is_clipping(clipping_operator) {
        return Err(err("Not a clipping operator"));
    }
    let clip_left = start == 0;
    let mut b = CigarBuilder::new(true);
    let mut element_start = 0i32;
    for &(op, n) in cigar {
        if op == CigarOp::HardClip {
            b.add((op, n))?;
            continue;
        }
        let n_i = n as i32;
        let element_end = element_start + if consumes_read(op) { n_i } else { 0 };
        if element_end <= start || element_start >= stop {
            // deletions at the edge of the clipping are meaningless and skipped
            if consumes_read(op) || (element_start != start && element_start != stop) {
                b.add((op, n))?;
            }
        } else {
            let unclipped = if clip_left {
                element_end - stop
            } else {
                start - element_start
            };
            let clipped = n_i - unclipped;
            if unclipped <= 0 {
                if consumes_read(op) {
                    b.add((clipping_operator, n))?;
                }
            } else if clip_left {
                b.add((clipping_operator, clipped as u32))?;
                b.add((op, unclipped as u32))?;
            } else {
                b.add((op, unclipped as u32))?;
                b.add((clipping_operator, clipped as u32))?;
            }
        }
        element_start = element_end;
    }
    b.make()
}

/// `CigarUtils.alignmentStartShift`: reference bases the first `num_clipped` read bases span.
pub fn alignment_start_shift(cigar: &[(CigarOp, u32)], num_clipped: i32) -> i32 {
    let mut ref_clipped = 0;
    let mut element_start = 0i32;
    for &(op, n) in cigar {
        if op == CigarOp::HardClip {
            continue;
        }
        let n = n as i32;
        let element_end = element_start + if consumes_read(op) { n } else { 0 };
        if element_end <= num_clipped {
            if consumes_reference(op) {
                ref_clipped += n;
            }
        } else if element_start < num_clipped {
            if consumes_reference(op) {
                ref_clipped += num_clipped - element_start;
            }
            break;
        }
        element_start = element_end;
    }
    ref_clipped
}

/// `CigarUtils.revertSoftClips`.
pub fn revert_soft_clips(cigar: &[(CigarOp, u32)]) -> Result<Cigar, HcError> {
    let mut b = CigarBuilder::new(true);
    for &(op, n) in cigar {
        if op == CigarOp::SoftClip {
            b.add((CigarOp::Match, n))?;
        } else {
            b.add((op, n))?;
        }
    }
    b.make()
}

fn tag_quals(read: &HcRead, tag: Tag) -> Result<Option<Vec<u8>>, HcError> {
    match read.data.get(&tag) {
        None => Ok(None),
        Some(Value::String(s)) => {
            let mut out = Vec::with_capacity(s.len());
            for &c in s.iter() {
                if !(33..=126).contains(&c) {
                    return Err(err(format!("Invalid fastq character: {}", c as char)));
                }
                out.push(c - 33);
            }
            Ok(Some(out))
        }
        Some(_) => Err(err("base indel qualities are not a string")),
    }
}

fn quals_tag_string(quals: &[u8]) -> Result<String, HcError> {
    quals
        .iter()
        .map(|&q| {
            if q > 93 {
                Err(err(format!("Cannot encode phred score: {q}")))
            } else {
                Ok((33 + q) as char)
            }
        })
        .collect()
}

/// `ReadUtils.hasBaseIndelQualities`.
pub fn has_base_indel_qualities(read: &HcRead) -> bool {
    read.data.get(&BI).is_some() || read.data.get(&BD).is_some()
}

/// `ReadUtils.getBaseInsertionQualities` (flat Q45 when the read has none).
pub fn base_insertion_qualities(read: &HcRead) -> Result<Vec<u8>, HcError> {
    Ok(tag_quals(read, BI)?
        .unwrap_or_else(|| vec![DEFAULT_INSERTION_DELETION_QUAL; read.quals.len()]))
}

/// `ReadUtils.getBaseDeletionQualities`.
pub fn base_deletion_qualities(read: &HcRead) -> Result<Vec<u8>, HcError> {
    Ok(tag_quals(read, BD)?
        .unwrap_or_else(|| vec![DEFAULT_INSERTION_DELETION_QUAL; read.quals.len()]))
}

/// `ReadUtils.setInsertionBaseQualities`.
pub fn set_insertion_base_qualities(read: &mut HcRead, quals: &[u8]) -> Result<(), HcError> {
    read.data.insert(BI, Value::from(quals_tag_string(quals)?));
    Ok(())
}

/// `ReadUtils.setDeletionBaseQualities`.
pub fn set_deletion_base_qualities(read: &mut HcRead, quals: &[u8]) -> Result<(), HcError> {
    read.data.insert(BD, Value::from(quals_tag_string(quals)?));
    Ok(())
}

/// `GATKRead.setBaseQualities`: a Java byte below zero (a raw quality above 127) is rejected.
pub fn set_base_qualities(read: &mut HcRead, quals: Vec<u8>) -> Result<(), HcError> {
    if let Some(&b) = quals.iter().find(|&&b| (b as i8) < 0) {
        return Err(err(format!("Base quality score {} is invalid", b as i8)));
    }
    read.quals = quals;
    Ok(())
}

/// GATK's `ReadClipper` (with `ClippingOp`): every hard clip also slices the flow tags when
/// `flow_tags` holds, as `SAMRecordToGATKReadAdapter.hardClipAttributes` does for a read whose
/// read group has a flow order (`FlowOrderReadGroups::has_flow_order`). The free functions of
/// this module are [`ReadClipper::NORMAL`]'s.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReadClipper {
    pub flow_tags: bool,
}

impl ReadClipper {
    /// A clipper that leaves the flow tags alone (every read in normal mode, and in flow mode a
    /// read whose read group has no `FO`).
    pub const NORMAL: ReadClipper = ReadClipper { flow_tags: false };
}

/// `FlowBasedRead.HARD_CLIPPED_TAGS`, in its order.
pub const HARD_CLIPPED_TAGS: [Tag; 7] = [
    Tag::new(b't', b'p'),
    Tag::new(b'k', b'r'),
    Tag::new(b't', b'i'),
    Tag::new(b'k', b'h'),
    Tag::new(b'k', b'f'),
    Tag::new(b'k', b'd'),
    Tag::new(b't', b'0'),
];

/// htsjdk's `byte[]` of an `H` value (`StringUtil.hexStringToBytes`); `None` for text htsjdk
/// would not have parsed.
pub(crate) fn hex_to_bytes(hex: &[u8]) -> Option<Vec<u8>> {
    if !hex.len().is_multiple_of(2) {
        return None;
    }
    hex.chunks(2)
        .map(|p| {
            let digit = |c: u8| (c as char).to_digit(16);
            Some((digit(p[0])? * 16 + digit(p[1])?) as u8)
        })
        .collect()
}

/// `range` of an array whose length is `original_length`, re-stored as the signed type of its
/// width: htsjdk's `getAttribute` gives the Java array whatever its sign, and `setAttribute`
/// stores it without the unsigned flag.
fn slice_array(a: &Array, range: Range<usize>, original_length: usize) -> Option<Array> {
    let signed = match a {
        Array::Int8(v) if v.len() == original_length => Array::Int8(v[range].to_vec()),
        Array::UInt8(v) if v.len() == original_length => {
            Array::Int8(v[range].iter().map(|&x| x as i8).collect())
        }
        Array::Int16(v) if v.len() == original_length => Array::Int16(v[range].to_vec()),
        Array::UInt16(v) if v.len() == original_length => {
            Array::Int16(v[range].iter().map(|&x| x as i16).collect())
        }
        Array::Int32(v) if v.len() == original_length => Array::Int32(v[range].to_vec()),
        Array::UInt32(v) if v.len() == original_length => {
            Array::Int32(v[range].iter().map(|&x| x as i32).collect())
        }
        Array::Float(v) if v.len() == original_length => Array::Float(v[range].to_vec()),
        _ => return None,
    };
    Some(signed)
}

/// `SAMRecordToGATKReadAdapter.hardClipAttributes` (SAMRecordToGATKReadAdapter.java:764-811)
/// for a read whose read group has a flow order (the caller's [`ReadClipper::flow_tags`]): each
/// of [`HARD_CLIPPED_TAGS`] that is a string or an array of the pre-clip length
/// `original_length` becomes its `new_start..new_start + new_length`. An `H` value is htsjdk's
/// `byte[]`, so it is re-stored as `B:c`; a `Z` value's bytes are htsjdk's chars (one per byte).
/// Other value types and other lengths are left alone.
fn hard_clip_attributes(
    read: &mut HcRead,
    new_start: usize,
    new_length: usize,
    original_length: usize,
) {
    let range = new_start..new_start + new_length;
    for tag in HARD_CLIPPED_TAGS {
        let clipped = match read.data.get(&tag) {
            Some(Value::String(s)) if s.len() == original_length => {
                Value::String(s[range.clone()].into())
            }
            Some(Value::Hex(h)) => match hex_to_bytes(h) {
                Some(b) if b.len() == original_length => Value::Array(Array::Int8(
                    b[range.clone()].iter().map(|&x| x as i8).collect(),
                )),
                _ => continue,
            },
            Some(Value::Array(a)) => match slice_array(a, range.clone(), original_length) {
                Some(a) => Value::Array(a),
                None => continue,
            },
            _ => continue,
        };
        read.data.insert(tag, clipped);
    }
}

/// `ClippingOp.applyHardClipBases`: hard clips bases `start..=stop` (a left clip when
/// `start == 0`, else a right clip).
fn apply_hard_clip_bases(
    clipper: ReadClipper,
    read: &HcRead,
    start: i32,
    stop: i32,
) -> Result<HcRead, HcError> {
    let new_length = len(read) - (stop - start + 1);
    if new_length == 0 {
        return Ok(empty_read(read));
    }
    if new_length < 0 {
        return Err(err("NegativeArraySizeException"));
    }
    let new_cigar = if read.is_unmapped() {
        Vec::new()
    } else {
        clip_cigar(&read.cigar, start, stop + 1, CigarOp::HardClip)?
    };
    let copy_start = if start == 0 { stop + 1 } else { 0 } as usize;
    let nl = new_length as usize;
    let slice = |v: &[u8]| -> Result<Vec<u8>, HcError> {
        v.get(copy_start..copy_start + nl)
            .map(<[u8]>::to_vec)
            .ok_or_else(|| err("ArrayIndexOutOfBoundsException"))
    };
    let new_bases = slice(&read.bases)?;
    let new_quals = slice(&read.quals)?;

    let mut out = read.clone();
    if clipper.flow_tags {
        hard_clip_attributes(&mut out, copy_start, nl, read.bases.len());
    }
    out.bases = new_bases;
    set_base_qualities(&mut out, new_quals)?;
    out.cigar = new_cigar;
    if start == 0 && !read.is_unmapped() {
        let shift = alignment_start_shift(&read.cigar, stop + 1);
        set_position(&mut out, read.start + shift);
    }
    refresh_end(&mut out);

    if has_base_indel_qualities(read) {
        let bi = slice(&base_insertion_qualities(read)?)?;
        let bd = slice(&base_deletion_qualities(read)?)?;
        set_insertion_base_qualities(&mut out, &bi)?;
        set_deletion_base_qualities(&mut out, &bd)?;
    }
    Ok(out)
}

/// `ClippingOp.applyRevertSoftClippedBases`.
fn apply_revert_soft_clipped_bases(clipper: ReadClipper, read: &HcRead) -> Result<HcRead, HcError> {
    match (read.cigar.first(), read.cigar.last()) {
        (Some(&(a, _)), Some(&(b, _))) if is_clipping(a) || is_clipping(b) => {}
        _ => return Ok(read.clone()),
    }
    let mut unclipped = read.clone();
    unclipped.cigar = revert_soft_clips(&read.cigar)?;
    let new_start = soft_start(read);
    if new_start <= 0 {
        // reads cannot start before the contig: hard clip the reverted bases that would
        set_position(&mut unclipped, 1);
        let mut clipped = apply_hard_clip_bases(clipper, &unclipped, 0, -new_start)?;
        if !clipped.is_unmapped() {
            set_position(&mut clipped, 1);
        }
        Ok(clipped)
    } else {
        set_position(&mut unclipped, new_start);
        Ok(unclipped)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Algorithm {
    HardClip,
    Revert,
}

/// `ReadClipper.clipRead` over the ops (inclusive read-index ranges) added so far.
fn clip_read(
    clipper: ReadClipper,
    read: &HcRead,
    ops: &[(i32, i32)],
    algorithm: Algorithm,
) -> Result<HcRead, HcError> {
    if ops.is_empty() {
        return Ok(read.clone());
    }
    let mut clipped = read.clone();
    for &(start, stop) in ops {
        let read_length = len(&clipped);
        if start < read_length {
            let stop = if stop >= read_length {
                read_length - 1
            } else {
                stop
            };
            clipped = match algorithm {
                Algorithm::HardClip => apply_hard_clip_bases(clipper, &clipped, start, stop)?,
                Algorithm::Revert => apply_revert_soft_clipped_bases(clipper, &clipped)?,
            };
        }
    }
    if is_empty(&clipped) {
        return Ok(empty_read(&clipped));
    }
    Ok(clipped)
}

impl ReadClipper {
    /// `ReadClipper.clipByReferenceCoordinates` with hard clipping. Exactly one of `ref_start`,
    /// `ref_stop` is negative.
    fn hard_clip_by_reference_coordinates(
        self,
        read: &HcRead,
        ref_start: i32,
        ref_stop: i32,
    ) -> Result<HcRead, HcError> {
        if is_empty(read) {
            return Ok(read.clone());
        }
        let (start, stop);
        if ref_start < 0 {
            if ref_stop < 0 {
                return Err(err(format!(
                "Only one of refStart or refStop must be < 0, not both ({ref_start}, {ref_stop})"
            )));
            }
            start = 0;
            // an unmatched coordinate is a null operator in GATK: NullPointerException
            let (idx, op) = read_index_for_ref(read, ref_stop)
                .ok_or_else(|| err("NullPointerException: reference coordinate not in read"))?;
            // inside a deletion the index after it is returned; do not overclip by one
            stop = idx - if consumes_read(op) { 0 } else { 1 };
        } else {
            if ref_stop >= 0 {
                return Err(err(format!(
                    "Either refStart or refStop must be < 0 ({ref_start}, {ref_stop})"
                )));
            }
            start = read_index_for_ref(read, ref_start).map_or(READ_INDEX_NOT_FOUND, |(i, _)| i);
            stop = len(read) - 1;
        }
        if start == READ_INDEX_NOT_FOUND || stop == READ_INDEX_NOT_FOUND {
            return Ok(read.clone());
        }
        if start < 0 || stop > len(read) - 1 {
            return Err(err(
                "Trying to clip before the start or after the end of a read",
            ));
        }
        if start > stop {
            return Err(err(format!(
            "START ({start}) > ({stop}) STOP -- this should never happen, please check read: {} (CIGAR: {})",
            read.name_str(),
            crate::cigar::cigar_string(&read.cigar)
        )));
        }
        if start > 0 && stop < len(read) - 1 {
            return Err(err(format!(
                "Trying to clip the middle of the read: start {start}, stop {stop}, cigar: {}",
                crate::cigar::cigar_string(&read.cigar)
            )));
        }
        clip_read(self, read, &[(start, stop)], Algorithm::HardClip)
    }

    /// `ReadClipper.hardClipByReferenceCoordinatesLeftTail`.
    pub fn hard_clip_by_reference_coordinates_left_tail(
        self,
        read: &HcRead,
        ref_stop: i32,
    ) -> Result<HcRead, HcError> {
        self.hard_clip_by_reference_coordinates(read, -1, ref_stop)
    }

    /// `ReadClipper.hardClipByReferenceCoordinatesRightTail`.
    pub fn hard_clip_by_reference_coordinates_right_tail(
        self,
        read: &HcRead,
        ref_start: i32,
    ) -> Result<HcRead, HcError> {
        self.hard_clip_by_reference_coordinates(read, ref_start, -1)
    }

    /// `ReadClipper.hardClipBothEndsByReferenceCoordinates`.
    pub fn hard_clip_both_ends_by_reference_coordinates(
        self,
        read: &HcRead,
        left: i32,
        right: i32,
    ) -> Result<HcRead, HcError> {
        if is_empty(read) || left == right {
            return Ok(empty_read(read));
        }
        let left_tail_read = self.hard_clip_by_reference_coordinates(read, right, -1)?;
        // clipping one tail may drop adjacent deletions so that the left cut is no longer in the read
        if left > read_end(&left_tail_read) {
            return Ok(empty_read(read));
        }
        self.hard_clip_by_reference_coordinates_left_tail(&left_tail_read, left)
    }

    /// `ReadClipper.hardClipLowQualEnds`: tails with base quality `<= low_qual` (compared as Java
    /// signed bytes, so raw qualities above 127 count as low).
    pub fn hard_clip_low_qual_ends(self, read: &HcRead, low_qual: u8) -> Result<HcRead, HcError> {
        if is_empty(read) {
            return Ok(read.clone());
        }
        let low = low_qual as i8;
        let read_length = len(read);
        let q = |i: i32| read.quals.get(i as usize).map(|&b| b as i8);
        let mut left = 0;
        let mut right = read_length - 1;
        while right >= 0 {
            match q(right) {
                Some(v) if v <= low => right -= 1,
                Some(_) => break,
                None => return Err(err("ArrayIndexOutOfBoundsException")),
            }
        }
        while left < read_length {
            match q(left) {
                Some(v) if v <= low => left += 1,
                Some(_) => break,
                None => return Err(err("ArrayIndexOutOfBoundsException")),
            }
        }
        if left > right {
            return Ok(empty_read(read));
        }
        let mut ops = Vec::new();
        if right < read_length - 1 {
            ops.push((right + 1, read_length - 1));
        }
        if left > 0 {
            ops.push((0, left - 1));
        }
        clip_read(self, read, &ops, Algorithm::HardClip)
    }

    /// `ReadClipper.hardClipSoftClippedBases`.
    pub fn hard_clip_soft_clipped_bases(self, read: &HcRead) -> Result<HcRead, HcError> {
        if is_empty(read) {
            return Ok(read.clone());
        }
        let mut read_index = 0i32;
        let mut cut_left = -1;
        let mut cut_right = -1;
        let mut right_tail = false;
        for &(op, n) in &read.cigar {
            if op == CigarOp::SoftClip {
                if right_tail {
                    cut_right = read_index;
                } else {
                    cut_left = read_index + n as i32 - 1;
                }
            } else if op != CigarOp::HardClip {
                right_tail = true;
            }
            if consumes_read(op) {
                read_index += n as i32;
            }
        }
        // the (right) end is cut first, or the read coordinates change
        let mut ops = Vec::new();
        if cut_right >= 0 {
            ops.push((cut_right, len(read) - 1));
        }
        if cut_left >= 0 {
            ops.push((0, cut_left));
        }
        clip_read(self, read, &ops, Algorithm::HardClip)
    }

    /// `ReadClipper.hardClipToRegion`: hard clips the read to the reference interval
    /// `ref_start..=ref_stop` (an empty read when it does not overlap).
    pub fn hard_clip_to_region(
        self,
        read: &HcRead,
        ref_start: i32,
        ref_stop: i32,
    ) -> Result<HcRead, HcError> {
        let start = read_start(read);
        let stop = read_end(read);
        if start <= ref_stop && stop >= ref_start {
            if start < ref_start && stop > ref_stop {
                self.hard_clip_both_ends_by_reference_coordinates(read, ref_start - 1, ref_stop + 1)
            } else if start < ref_start {
                self.hard_clip_by_reference_coordinates_left_tail(read, ref_start - 1)
            } else if stop > ref_stop {
                self.hard_clip_by_reference_coordinates_right_tail(read, ref_stop + 1)
            } else {
                Ok(read.clone())
            }
        } else {
            Ok(empty_read(read))
        }
    }

    /// `ReadClipper.hardClipAdaptorSequence`.
    pub fn hard_clip_adaptor_sequence(self, read: &HcRead) -> Result<HcRead, HcError> {
        match adaptor_boundary(read) {
            Some(boundary) if is_inside_read(read, boundary) => {
                if is_reverse(read) {
                    self.hard_clip_by_reference_coordinates_left_tail(read, boundary)
                } else {
                    self.hard_clip_by_reference_coordinates_right_tail(read, boundary)
                }
            }
            _ => Ok(read.clone()),
        }
    }

    /// `ReadClipper.revertSoftClippedBases`: every soft clip becomes a match; a start at or before
    /// the contig start is hard clipped to position 1.
    pub fn revert_soft_clipped_bases(self, read: &HcRead) -> Result<HcRead, HcError> {
        if is_empty(read) {
            return Ok(read.clone());
        }
        clip_read(self, read, &[(0, 0)], Algorithm::Revert)
    }
}

/// `ReadClipper.hardClipByReferenceCoordinatesLeftTail` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_by_reference_coordinates_left_tail(
    read: &HcRead,
    ref_stop: i32,
) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_by_reference_coordinates_left_tail(read, ref_stop)
}

/// `ReadClipper.hardClipByReferenceCoordinatesRightTail` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_by_reference_coordinates_right_tail(
    read: &HcRead,
    ref_start: i32,
) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_by_reference_coordinates_right_tail(read, ref_start)
}

/// `ReadClipper.hardClipBothEndsByReferenceCoordinates` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_both_ends_by_reference_coordinates(
    read: &HcRead,
    left: i32,
    right: i32,
) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_both_ends_by_reference_coordinates(read, left, right)
}

/// `ReadClipper.hardClipLowQualEnds` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_low_qual_ends(read: &HcRead, low_qual: u8) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_low_qual_ends(read, low_qual)
}

/// `ReadClipper.hardClipSoftClippedBases` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_soft_clipped_bases(read: &HcRead) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_soft_clipped_bases(read)
}

/// `ReadClipper.hardClipToRegion` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_to_region(
    read: &HcRead,
    ref_start: i32,
    ref_stop: i32,
) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_to_region(read, ref_start, ref_stop)
}

/// `ReadClipper.hardClipAdaptorSequence` ([`ReadClipper::NORMAL`]).
pub fn hard_clip_adaptor_sequence(read: &HcRead) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.hard_clip_adaptor_sequence(read)
}

/// `ReadClipper.revertSoftClippedBases` ([`ReadClipper::NORMAL`]).
pub fn revert_soft_clipped_bases(read: &HcRead) -> Result<HcRead, HcError> {
    ReadClipper::NORMAL.revert_soft_clipped_bases(read)
}
