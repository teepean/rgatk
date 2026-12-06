// Ported from GATK 4.6.2.0 CigarUtils.java and AlignmentUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `CigarUtils.calculateCigar` and the `AlignmentUtils` helpers it and the haplotype code use:
//! `leftAlignIndels`, `normalizeAlleles`, `trimCigarByBases`, `trimCigarByReference` and
//! `getBasesCoveringRefInterval`. GATK's `IllegalArgumentException`/`IllegalStateException`
//! become `HcError::Cigar`.

use crate::cigar::{
    consumes_read, consumes_reference, is_alignment, is_indel, read_length, reference_length,
    Cigar, CigarBuilder, CigarResult,
};
use crate::error::HcError;
use crate::reads::CigarOp;
use crate::sw::{align, SwOverhang, SwParameters};

const SW_PAD: &[u8] = b"NNNNNNNNNN";

fn err(msg: impl Into<String>) -> HcError {
    HcError::Cigar(msg.into())
}

fn length_on_read(e: (CigarOp, u32)) -> i32 {
    if consumes_read(e.0) {
        e.1 as i32
    } else {
        0
    }
}

fn length_on_reference(e: (CigarOp, u32)) -> i32 {
    if consumes_reference(e.0) {
        e.1 as i32
    } else {
        0
    }
}

/// `CigarUtils.calculateCigar`: the CIGAR mapping `alt` onto `reference` (both anchored at the
/// ends of the padded assembly region), or `None` when no reasonable alignment was found.
pub fn calculate_cigar(
    reference: &[u8],
    alt: &[u8],
    haplotype_to_reference_sw_parameters: &SwParameters,
    strategy: SwOverhang,
) -> Result<Option<Cigar>, HcError> {
    if alt.is_empty() {
        // horrible edge case from the unit tests, where this path has no bases
        return Ok(Some(vec![(CigarOp::Deletion, reference.len() as u32)]));
    }
    if reference == alt {
        return Ok(Some(vec![(CigarOp::Match, reference.len() as u32)]));
    }

    let padded_ref = [SW_PAD, reference, SW_PAD].concat();
    let padded_path = [SW_PAD, alt, SW_PAD].concat();
    let alignment = align(
        &padded_ref,
        &padded_path,
        haplotype_to_reference_sw_parameters,
        strategy,
    )?;

    if is_sw_failure(&alignment) {
        return Ok(None);
    }

    // cut off the padding bases
    let base_start = SW_PAD.len() as i32;
    let base_end = padded_path.len() as i32 - SW_PAD.len() as i32 - 1; // inclusive
    let trimmed = trim_cigar_by_bases(&alignment.cigar, base_start, base_end)?;
    let mut non_standard = trimmed.cigar;
    // leading deletions removed by trimming shift the alignment start to the right
    let trimmed_leading_deletions = trimmed.leading_deletion_bases_removed;
    // trailing deletions are kept in order to left-align
    let trimmed_trailing_deletions = trimmed.trailing_deletion_bases_removed;
    if trimmed_trailing_deletions > 0 {
        non_standard.push((CigarOp::Deletion, trimmed_trailing_deletions as u32));
    }

    let left_aligned = left_align_indels(&non_standard, reference, alt, trimmed_leading_deletions)?;

    let total_leading = trimmed_leading_deletions + left_aligned.leading_deletion_bases_removed;
    let total_trailing = left_aligned.trailing_deletion_bases_removed;
    if total_leading == 0 && total_trailing == 0 {
        return Ok(Some(left_aligned.cigar));
    }
    let mut result = Vec::new();
    if total_leading > 0 {
        result.push((CigarOp::Deletion, total_leading as u32));
    }
    result.extend(left_aligned.cigar);
    if total_trailing > 0 {
        result.push((CigarOp::Deletion, total_trailing as u32));
    }
    Ok(Some(result))
}

/// `CigarUtils.isSWFailure`.
fn is_sw_failure(alignment: &crate::sw::SwAlignment) -> bool {
    alignment.offset > 0
        || alignment
            .cigar
            .iter()
            .any(|&(op, _)| op == CigarOp::SoftClip)
}

/// `IndexRange` (mutable inclusive start, exclusive end).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IndexRange {
    pub from: i32,
    pub to: i32,
}

impl IndexRange {
    pub fn new(from: i32, to: i32) -> Self {
        IndexRange { from, to }
    }
    pub fn size(&self) -> i32 {
        self.to - self.from
    }
    pub fn shift_left(&mut self, n: i32) {
        self.from -= n;
        self.to -= n;
    }
    pub fn shift_start(&mut self, n: i32) {
        self.from += n;
    }
    pub fn shift_start_left(&mut self, n: i32) {
        self.from -= n;
    }
    pub fn shift_end_left(&mut self, n: i32) {
        self.to -= n;
    }
}

/// `AlignmentUtils.leftAlignIndels(cigar, ref, read, readStart)`: moves indels left across
/// repeats; `read_start` is the 0-based position on `reference` of the first aligned read base.
pub fn left_align_indels(
    cigar: &[(CigarOp, u32)],
    reference: &[u8],
    read: &[u8],
    read_start: i32,
) -> Result<CigarResult, HcError> {
    if read_start < 0 {
        return Err(err(
            "read start within reference base array must be non-negative",
        ));
    }
    if !cigar.iter().any(|&(op, _)| is_indel(op)) {
        return Ok(CigarResult {
            cigar: cigar.to_vec(),
            leading_deletion_bases_removed: 0,
            trailing_deletion_bases_removed: 0,
        });
    }

    // reference bases from the start of the read to the rightmost indel
    let last_indel = cigar.iter().rposition(|&(op, _)| is_indel(op)).unwrap();
    let necessary_ref_length = read_start
        + cigar[..=last_indel]
            .iter()
            .map(|&e| length_on_reference(e))
            .sum::<i32>();
    if necessary_ref_length > reference.len() as i32 {
        return Err(err("read goes past end of reference"));
    }

    // traverse the cigar from right to left, one base past the end of the read
    let mut result_right_to_left: Vec<(CigarOp, u32)> = Vec::new();
    let ref_length = reference_length(cigar);
    let mut ref_indel_range = IndexRange::new(read_start + ref_length, read_start + ref_length);
    let mut read_indel_range = IndexRange::new(read.len() as i32, read.len() as i32);
    for n in (0..cigar.len()).rev() {
        let element = cigar[n];
        if is_indel(element.0) {
            // accumulate the read and ref bases consumed; shift only at an alignment block
            ref_indel_range.shift_start_left(length_on_reference(element));
            read_indel_range.shift_start_left(length_on_read(element));
        } else if ref_indel_range.size() == 0 && read_indel_range.size() == 0 {
            result_right_to_left.push(element);
            ref_indel_range.shift_left(length_on_reference(element));
            read_indel_range.shift_left(length_on_read(element));
        } else {
            // there's an indel that we need to left-align; we can shift into matches, not clips
            let max_shift = if is_alignment(element.0) {
                element.1 as i32
            } else {
                0
            };
            let mut bounds = [ref_indel_range, read_indel_range];
            let (shift_left, shift_right) =
                normalize_alleles(&[reference, read], &mut bounds, max_shift, true)?;
            ref_indel_range = bounds[0];
            read_indel_range = bounds[1];

            // new match alignments on the right due to left-alignment
            result_right_to_left.push((CigarOp::Match, shift_right as u32));

            let emit_indel = n == 0 || shift_left < max_shift || !is_alignment(element.0);
            // we may have shifted right to make the alleles parsimonious
            let new_match_on_left_due_to_trimming = if shift_left < 0 { -shift_left } else { 0 };
            let remaining_bases_on_left = if shift_left < 0 {
                element.1 as i32
            } else {
                element.1 as i32 - shift_left
            };

            if emit_indel {
                result_right_to_left.push((CigarOp::Deletion, ref_indel_range.size() as u32));
                result_right_to_left.push((CigarOp::Insertion, read_indel_range.size() as u32));
                ref_indel_range.shift_end_left(ref_indel_range.size());
                read_indel_range.shift_end_left(read_indel_range.size());

                ref_indel_range.shift_left(
                    new_match_on_left_due_to_trimming
                        + if consumes_reference(element.0) {
                            remaining_bases_on_left
                        } else {
                            0
                        },
                );
                read_indel_range.shift_left(
                    new_match_on_left_due_to_trimming
                        + if consumes_read(element.0) {
                            remaining_bases_on_left
                        } else {
                            0
                        },
                );
            }
            result_right_to_left.push((CigarOp::Match, new_match_on_left_due_to_trimming as u32));
            result_right_to_left.push((element.0, remaining_bases_on_left as u32));
        }
    }

    // indels at the start of the cigar with no adjacent non-indel element to the left
    result_right_to_left.push((CigarOp::Deletion, ref_indel_range.size() as u32));
    result_right_to_left.push((CigarOp::Insertion, read_indel_range.size() as u32));

    if read_indel_range.from != 0 {
        return Err(err(
            "Given cigar does not account for all bases of the read",
        ));
    }
    let mut builder = CigarBuilder::default();
    builder.add_all(result_right_to_left.into_iter().rev())?;
    builder.make_and_record_deletions_removed_result()
}

/// `AlignmentUtils.normalizeAlleles`: shifts the allele `bounds` left across repeats (and, when
/// `trim`, drops shared bases at both ends); returns `(startShift, endShift)`. Adjusts `bounds`
/// as a side effect.
pub fn normalize_alleles(
    sequences: &[&[u8]],
    bounds: &mut [IndexRange],
    max_shift: i32,
    trim: bool,
) -> Result<(i32, i32), HcError> {
    if sequences.is_empty() {
        return Err(err("Empty collection"));
    }
    if sequences.len() != bounds.len() {
        return Err(err("Must have one initial allele range per sequence"));
    }
    if bounds.iter().any(|b| max_shift > b.from) {
        return Err(err("maxShift goes past the start of a sequence"));
    }

    let mut start_shift = 0;
    let mut end_shift = 0;

    // consume any redundant shared bases at the end of the alleles
    let mut min_size = bounds.iter().map(|b| b.size()).min().unwrap();
    while trim && min_size > 0 && last_base_on_right_is_same(sequences, bounds) {
        bounds.iter_mut().for_each(|b| b.shift_end_left(1));
        min_size -= 1;
        end_shift += 1;
    }
    while trim && min_size > 0 && first_base_on_left_is_same(sequences, bounds) {
        bounds.iter_mut().for_each(|b| b.shift_start(1));
        min_size -= 1;
        start_shift -= 1;
    }

    // shift left while the last bases on the right are equal among all sequences and the next
    // bases on the left are all equal
    while start_shift < max_shift
        && next_base_on_left_is_same(sequences, bounds)
        && last_base_on_right_is_same(sequences, bounds)
    {
        bounds.iter_mut().for_each(|b| b.shift_left(1));
        start_shift += 1;
        end_shift += 1;
    }
    Ok((start_shift, end_shift))
}

fn last_base_on_right_is_same(sequences: &[&[u8]], bounds: &[IndexRange]) -> bool {
    let first = sequences[0][(bounds[0].to - 1) as usize];
    sequences
        .iter()
        .zip(bounds)
        .all(|(s, b)| s[(b.to - 1) as usize] == first)
}

fn first_base_on_left_is_same(sequences: &[&[u8]], bounds: &[IndexRange]) -> bool {
    let first = sequences[0][bounds[0].from as usize];
    sequences
        .iter()
        .zip(bounds)
        .all(|(s, b)| s[b.from as usize] == first)
}

fn next_base_on_left_is_same(sequences: &[&[u8]], bounds: &[IndexRange]) -> bool {
    let first = sequences[0][(bounds[0].from - 1) as usize];
    sequences
        .iter()
        .zip(bounds)
        .all(|(s, b)| s[(b.from - 1) as usize] == first)
}

/// `AlignmentUtils.trimCigarByReference`: keeps reference bases `start..=end` (0-based).
pub fn trim_cigar_by_reference(
    cigar: &[(CigarOp, u32)],
    start: i32,
    end: i32,
) -> Result<CigarResult, HcError> {
    trim_cigar(cigar, start, end, true)
}

/// `AlignmentUtils.trimCigarByBases`: keeps read bases `start..=end` (0-based).
pub fn trim_cigar_by_bases(
    cigar: &[(CigarOp, u32)],
    start: i32,
    end: i32,
) -> Result<CigarResult, HcError> {
    trim_cigar(cigar, start, end, false)
}

fn trim_cigar(
    cigar: &[(CigarOp, u32)],
    start: i32,
    end: i32,
    by_reference: bool,
) -> Result<CigarResult, HcError> {
    if start < 0 {
        return Err(err("start position can't be negative"));
    }
    if end < start {
        return Err(err(format!("end {end} is before start {start}")));
    }
    let mut new_elements = CigarBuilder::default();
    let mut element_end = 0;
    for &elt in cigar {
        let element_start = element_end;
        element_end = element_start
            + if by_reference {
                length_on_reference(elt)
            } else {
                length_on_read(elt)
            };

        // zero-length elements at both ends are included
        if element_end < start || (element_end == start && element_start < start) {
            continue;
        } else if element_start > end && element_end > end + 1 {
            break;
        }

        let overlap_length = if element_end == element_start {
            elt.1 as i32
        } else {
            (end + 1).min(element_end) - start.max(element_start)
        };
        new_elements.add((elt.0, overlap_length as u32))?;
    }
    if element_end <= end {
        return Err(err(format!(
            "cigar elements don't reach end position (inclusive) {end}"
        )));
    }
    new_elements.make_and_record_deletions_removed_result()
}

/// `AlignmentUtils.getBasesCoveringRefInterval`: the bases covering reference offsets
/// `ref_start..=ref_end`, or `None` if either end falls inside a deletion.
pub fn get_bases_covering_ref_interval(
    ref_start: i32,
    ref_end: i32,
    bases: &[u8],
    bases_start_on_ref: i32,
    bases_to_ref_cigar: &[(CigarOp, u32)],
) -> Result<Option<Vec<u8>>, HcError> {
    if ref_start < 0 || ref_end < ref_start {
        return Err(err(format!("Bad start {ref_start} and/or stop {ref_end}")));
    }
    if bases_start_on_ref < 0 {
        return Err(err(format!(
            "BasesStartOnRef must be >= 0 but got {bases_start_on_ref}"
        )));
    }
    if bases.len() as i32 != read_length(bases_to_ref_cigar) {
        return Err(err(format!(
            "Mismatch in length between reference bases {} and cigar length {}",
            bases.len(),
            crate::cigar::cigar_string(bases_to_ref_cigar)
        )));
    }

    let mut ref_pos = bases_start_on_ref;
    let mut bases_pos: i32 = 0;
    let mut bases_start: i32 = -1;
    let mut bases_stop: i32 = -1;
    let mut done = false;

    for &(op, len) in bases_to_ref_cigar {
        if done {
            break;
        }
        match op {
            CigarOp::Insertion => bases_pos += len as i32,
            CigarOp::Match | CigarOp::SequenceMismatch | CigarOp::SequenceMatch => {
                for _ in 0..len {
                    if ref_pos == ref_start {
                        bases_start = bases_pos;
                    }
                    if ref_pos == ref_end {
                        bases_stop = bases_pos;
                        done = true;
                        break;
                    }
                    ref_pos += 1;
                    bases_pos += 1;
                }
            }
            CigarOp::Deletion => {
                for _ in 0..len {
                    if ref_pos == ref_end || ref_pos == ref_start {
                        // a start or an end inside a deletion fails
                        return Ok(None);
                    }
                    ref_pos += 1;
                }
            }
            _ => {
                return Err(err(format!(
                    "Unsupported operator {}{}",
                    len,
                    crate::cigar::op_char(op)
                )))
            }
        }
    }

    if bases_start == -1 || bases_stop == -1 {
        return Err(err(format!(
            "Never found start {bases_start} or stop {bases_stop} given cigar {}",
            crate::cigar::cigar_string(bases_to_ref_cigar)
        )));
    }
    Ok(Some(
        bases[bases_start as usize..=bases_stop as usize].to_vec(),
    ))
}
