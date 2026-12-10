// Ported from GATK 4.6.2.0 AssemblyBasedCallerUtils.java, AlignmentUtils.java, Haplotype.java and SAMRecordToGATKReadAdapter.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Realigning reads to their best haplotype (`AssemblyBasedCallerUtils.
//! realignReadsToTheirBestHaplotype`), as `HaplotypeCallerEngine.callRegion` does after the read
//! likelihoods: each read's best haplotype by `bestAllelesBreakingTies(
//! HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY)`, then `AlignmentUtils.createReadAlignedToRef`: the
//! read (soft clips removed) Smith-Waterman aligned to that haplotype with
//! `ALIGNMENT_TO_BEST_HAPLOTYPE` and the `SOFTCLIP` overhang strategy, the alignment projected
//! through the haplotype's CIGAR onto the reference (`applyCigarToCigar`), left-aligned against
//! the reference haplotype, and the original clips put back. Genotyping's read-overlap test and
//! the annotations use these realigned reads.
//!
//! GATK's exceptions here (`IllegalArgumentException`, `IllegalStateException`,
//! `GATKException`, the `NullPointerException` of `Utils.nonNull`) are `HcError::Cigar`.

use std::sync::Arc;

use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;

use crate::cigar::{
    cigar_string, consumes_read, consumes_reference, is_clipping, read_length, reference_length,
    Cigar, CigarBuilder,
};
use crate::cigar_utils::{left_align_indels, trim_cigar_by_bases};
use crate::clipping::hard_clip_soft_clipped_bases;
use crate::error::HcError;
use crate::haplotype::Haplotype;
use crate::likelihoods::AlleleLikelihoods;
use crate::reads::{CigarOp, HcRead};
use crate::sw::{align, SwOverhang, SwParameters, ALIGNMENT_TO_BEST_HAPLOTYPE};

/// `AlignmentUtils.HAPLOTYPE_TAG`: the tag holding the best haplotype's `hashCode` on an
/// informative realigned read.
pub const HAPLOTYPE_TAG: [u8; 2] = *b"HC";

/// `Haplotype.getConsolidatedPaddedCigar` pad used by `createReadAlignedToRef`.
const HAPLOTYPE_CIGAR_PAD: u32 = 1000;

fn err(msg: impl Into<String>) -> HcError {
    HcError::Cigar(msg.into())
}

/// `AssemblyBasedCallerUtils.HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY`:
/// `(isReference ? 1 : 0) + (cigar == null ? 0 : 1 - numCigarElements)`. An empty CIGAR is
/// GATK's `null`.
pub fn haplotype_alignment_tiebreaking_priority(h: &Haplotype) -> f64 {
    let reference_term = if h.is_ref { 1 } else { 0 };
    let cigar_term = if h.cigar.is_empty() {
        0
    } else {
        1 - h.cigar.len() as i32
    };
    f64::from(reference_term + cigar_term)
}

/// `AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype` with the normal-mode aligner and
/// parameters (`SmithWatermanJavaAligner`, `ALIGNMENT_TO_BEST_HAPLOTYPE`): every read of
/// `likelihoods` realigned to its best haplotype (alleles are indexes into `haplotypes`), ties
/// broken by [`haplotype_alignment_tiebreaking_priority`], informative reads tagged `HC`.
/// `padded_reference_loc` is the assembly's padded reference location (1-based); its start is
/// the reference coordinate of `alignmentStartHapwrtRef == 0`.
///
/// Returned in evidence order, one per read, for `AlleleLikelihoods::change_evidence`; a read
/// whose Smith-Waterman alignment fails is returned unchanged (GATK maps it to itself: the same
/// shared read).
pub fn realign_reads_to_best_haplotype(
    likelihoods: &AlleleLikelihoods<usize>,
    haplotypes: &[Haplotype],
    ref_haplotype: &Haplotype,
    padded_reference_loc: (i32, i32),
) -> Result<Vec<Arc<HcRead>>, HcError> {
    if let Some(&h) = likelihoods.alleles.iter().find(|&&h| h >= haplotypes.len()) {
        return Err(err(format!(
            "haplotype index {h} out of range for {} haplotypes",
            haplotypes.len()
        )));
    }
    let best_alleles = likelihoods.best_alleles_breaking_ties(|_, &h| {
        haplotype_alignment_tiebreaking_priority(&haplotypes[h])
    });
    let mut result = Vec::with_capacity(best_alleles.len());
    for best in &best_alleles {
        let original = &likelihoods.evidence[best.evidence];
        // Utils.nonNull(haplotype): only without alleles
        let Some(a) = best.allele else {
            return Err(err("Null object is not allowed here."));
        };
        let haplotype = &haplotypes[likelihoods.alleles[a]];
        let realigned = create_read_aligned_to_ref(
            original,
            haplotype,
            ref_haplotype,
            padded_reference_loc.0,
            best.is_informative(),
            &ALIGNMENT_TO_BEST_HAPLOTYPE,
        )?;
        result.push(realigned.map_or_else(|| Arc::clone(original), Arc::new));
    }
    Ok(result)
}

/// `AlignmentUtils.createReadAlignedToRef`: `original` aligned to `haplotype`, then projected
/// onto the reference through the haplotype's CIGAR. `reference_start` is the 1-based reference
/// position of the padded reference array's first base. `Ok(None)` when the Smith-Waterman
/// alignment fails (offset -1; GATK then returns the original read).
///
/// The copy gets the new start (moved right by any leading deletion that left-alignment
/// removed), the unmapped flag cleared (`setPosition`), the new CIGAR with the original's clip
/// elements around it, and, if `is_informative`, `HC:i` = the haplotype's `hashCode`. Errors:
/// `reference_start < 1`, a haplotype without a CIGAR, an unmapped read (`setPosition` with a
/// null contig), and GATK's CIGAR/length checks.
pub fn create_read_aligned_to_ref(
    original: &HcRead,
    haplotype: &Haplotype,
    ref_haplotype: &Haplotype,
    reference_start: i32,
    is_informative: bool,
    read_to_haplotype_sw_parameters: &SwParameters,
) -> Result<Option<HcRead>, HcError> {
    if haplotype.cigar.is_empty() {
        return Err(err("Null object is not allowed here."));
    }
    if reference_start < 1 {
        return Err(err(format!(
            "reference start much be >= 1 but got {reference_start}"
        )));
    }

    // the Smith-Waterman alignment of read -> haplotype
    let read_minus_soft_clips = hard_clip_soft_clipped_bases(original)?;
    let soft_clipped_bases = original.bases.len() as i32 - read_minus_soft_clips.bases.len() as i32;
    let sw = align(
        &haplotype.bases,
        &read_minus_soft_clips.bases,
        read_to_haplotype_sw_parameters,
        SwOverhang::SoftClip,
    )?;
    if sw.offset == -1 {
        // sw can fail (reasons not clear) so if it happens just don't realign the read
        return Ok(None);
    }
    let sw_cigar = CigarBuilder::default()
        .add_all(sw.cigar.iter().copied())?
        .make()?;

    let mut copied = original.clone();
    // only informative reads are given the haplotype tag
    if is_informative {
        copied.data.insert(
            Tag::new(HAPLOTYPE_TAG[0], HAPLOTYPE_TAG[1]),
            Value::Int32(haplotype.java_hash_code()),
        );
    }

    // the read start w.r.t. the reference from the SW result and the hap -> ref cigar
    let right_padded_haplotype_vs_ref_cigar =
        consolidated_padded_cigar(haplotype, HAPLOTYPE_CIGAR_PAD)?;
    let read_start_on_ref_haplotype =
        read_start_on_reference_haplotype(&right_padded_haplotype_vs_ref_cigar, sw.offset)?;
    let read_start_on_reference =
        reference_start + haplotype.alignment_start_hap_wrt_ref + read_start_on_ref_haplotype;

    // read -> ref = read -> hap mapped through hap -> ref (hap elements before the read removed)
    let haplotype_to_ref = trim_cigar_by_bases(
        &right_padded_haplotype_vs_ref_cigar,
        sw.offset,
        read_length(&right_padded_haplotype_vs_ref_cigar) - 1,
    )?
    .cigar;
    let read_to_ref_cigar = apply_cigar_to_cigar(&sw_cigar, &haplotype_to_ref)?;
    let left_aligned = left_align_indels(
        &read_to_ref_cigar,
        &ref_haplotype.bases,
        &read_minus_soft_clips.bases,
        read_start_on_ref_haplotype,
    )?;
    // left-alignment may have moved a deletion to the read start and removed it
    set_position(
        &mut copied,
        read_start_on_reference + left_aligned.leading_deletion_bases_removed,
    )?;

    // the SW cigar has none of the original read's clips: put them back
    let new_cigar =
        append_clipped_elements_from_cigar_to_cigar(&left_aligned.cigar, &original.cigar)?;
    set_cigar(&mut copied, new_cigar);

    if read_length(&left_aligned.cigar) + soft_clipped_bases != copied.bases.len() as i32 {
        return Err(err(format!(
            "Cigar {} with read length {} != read length {} for read {}\nhapToRef {} length {}/{}\nreadToHap {} length {}/{}",
            cigar_string(&left_aligned.cigar),
            read_length(&left_aligned.cigar),
            copied.bases.len(),
            copied.name_str(),
            cigar_string(&haplotype_to_ref),
            read_length(&haplotype_to_ref),
            reference_length(&haplotype_to_ref),
            cigar_string(&sw_cigar),
            read_length(&sw_cigar),
            reference_length(&sw_cigar)
        )));
    }
    Ok(Some(copied))
}

/// `Haplotype.getConsolidatedPaddedCigar(padSize)`: the CIGAR plus `padSize` M, through a
/// default `CigarBuilder` (which, unlike `setCigar`'s, drops a leading deletion).
fn consolidated_padded_cigar(haplotype: &Haplotype, pad_size: u32) -> Result<Cigar, HcError> {
    let mut builder = CigarBuilder::default();
    builder.add_all(haplotype.cigar.iter().copied())?;
    builder.add((CigarOp::Match, pad_size))?;
    builder.make()
}

/// `SAMRecordToGATKReadAdapter.setPosition(getContig(), start)`: `getContig()` is null for an
/// unmapped read, and a null contig or a start below 1 is an `IllegalArgumentException`; the
/// unmapped flag is cleared.
fn set_position(read: &mut HcRead, start: i32) -> Result<(), HcError> {
    if read.is_unmapped() || start < 1 {
        return Err(err(format!(
            "contig must be non-null and not equal to *, and start must be >= 1\nContig: {}\nStart: {start}",
            if read.is_unmapped() {
                "null".to_string()
            } else {
                read.contig.to_string()
            }
        )));
    }
    read.start = start;
    read.flags &= !0x4;
    read.end = start + reference_length(&read.cigar) - 1;
    Ok(())
}

/// `setCigar`: the CIGAR and htsjdk's alignment end (`start + reference length - 1`).
fn set_cigar(read: &mut HcRead, cigar: Cigar) {
    read.end = read.start + reference_length(&cigar) - 1;
    read.cigar = cigar;
}

/// `AlignmentUtils.appendClippedElementsFromCigarToCigar`: the leading and trailing clip
/// elements of `original_clipped_cigar` put around `cigar_to_have_clipped_elements_added`
/// (unconsolidated, as GATK's `new Cigar(list)`). An empty original is GATK's
/// `NullPointerException`.
pub fn append_clipped_elements_from_cigar_to_cigar(
    cigar_to_have_clipped_elements_added: &[(CigarOp, u32)],
    original_clipped_cigar: &[(CigarOp, u32)],
) -> Result<Cigar, HcError> {
    if original_clipped_cigar.is_empty() {
        return Err(err("the original read has no cigar elements"));
    }
    let mut first_index = 0usize;
    let mut last_index = original_clipped_cigar.len() - 1;
    let mut first_element = original_clipped_cigar[first_index];
    let mut last_element = original_clipped_cigar[last_index];
    let mut result = Vec::new();
    while is_clipping(first_element.0) && first_index != last_index {
        result.push(first_element);
        first_index += 1;
        first_element = original_clipped_cigar[first_index];
    }
    result.extend_from_slice(cigar_to_have_clipped_elements_added);

    let mut end_cigar_elements_to_reverse = Vec::new();
    while is_clipping(last_element.0) && first_index != last_index {
        end_cigar_elements_to_reverse.push(last_element);
        last_index -= 1;
        last_element = original_clipped_cigar[last_index];
    }
    // keep the original soft/hard clip order in mixed clipping
    result.extend(end_cigar_elements_to_reverse.into_iter().rev());
    Ok(result)
}

/// `AlignmentUtils.readStartOnReferenceHaplotype`: the reference-haplotype offset of a read's
/// first aligned base, given its offset on a haplotype and the haplotype-vs-reference CIGAR
/// (both haplotypes assumed to start at the same place).
pub fn read_start_on_reference_haplotype(
    haplotype_vs_ref_cigar: &[(CigarOp, u32)],
    read_start_on_haplotype: i32,
) -> Result<i32, HcError> {
    if read_start_on_haplotype == 0 {
        return Ok(0);
    }
    // move forward until enough haplotype bases are consumed to reach the read start; the
    // reference bases consumed give the reference start
    let mut ref_bases_consumed_before_read_start = 0;
    let mut haplotype_bases_consumed = 0;
    for &(op, len) in haplotype_vs_ref_cigar {
        if consumes_reference(op) {
            ref_bases_consumed_before_read_start += len as i32;
        }
        if consumes_read(op) {
            haplotype_bases_consumed += len as i32;
        }
        if haplotype_bases_consumed >= read_start_on_haplotype {
            let excess = if consumes_reference(op) {
                haplotype_bases_consumed - read_start_on_haplotype
            } else {
                0
            };
            return Ok(ref_bases_consumed_before_read_start - excess);
        }
    }
    Err(err("Cigar doesn't reach the read start"))
}

/// `CigarPairTransform.getCigarSet` classes: M = {M, =, X}, I = {I, S}, D = {D}.
#[derive(Clone, Copy, PartialEq, Eq)]
enum OpClass {
    M,
    I,
    D,
}

fn op_class(op: CigarOp) -> Option<OpClass> {
    match op {
        CigarOp::Match | CigarOp::SequenceMatch | CigarOp::SequenceMismatch => Some(OpClass::M),
        CigarOp::Insertion | CigarOp::SoftClip => Some(OpClass::I),
        CigarOp::Deletion => Some(OpClass::D),
        _ => None,
    }
}

/// `AlignmentUtils.cigarPairTransformers` lookup: (op13, advance12, advance23); `None` op13 is
/// the no-op of a deletion against an insertion.
fn transform(op12: CigarOp, op23: CigarOp) -> Result<(Option<CigarOp>, u32, u32), HcError> {
    use OpClass::{D, I, M};
    let t = match (op_class(op12), op_class(op23)) {
        (Some(M), Some(M)) => (Some(CigarOp::Match), 1, 1),
        (Some(M), Some(I)) => (Some(CigarOp::Insertion), 1, 1),
        (Some(M), Some(D)) => (Some(CigarOp::Deletion), 0, 1),
        (Some(D), Some(M)) => (Some(CigarOp::Deletion), 1, 1),
        (Some(D), Some(D)) => (Some(CigarOp::Deletion), 0, 1),
        (Some(D), Some(I)) => (None, 1, 1),
        (Some(I), Some(M)) => (Some(CigarOp::Insertion), 1, 0),
        (Some(I), Some(D)) => (Some(CigarOp::Insertion), 1, 0),
        (Some(I), Some(I)) => (Some(CigarOp::Insertion), 1, 0),
        _ => {
            return Err(err(format!(
                "No transformer for operators {} and {}",
                operator_name(op12),
                operator_name(op23)
            )))
        }
    };
    Ok(t)
}

/// htsjdk `CigarOperator.toString` (the enum constant names).
fn operator_name(op: CigarOp) -> &'static str {
    match op {
        CigarOp::Match => "M",
        CigarOp::Insertion => "I",
        CigarOp::Deletion => "D",
        CigarOp::Skip => "N",
        CigarOp::SoftClip => "S",
        CigarOp::HardClip => "H",
        CigarOp::Pad => "P",
        CigarOp::SequenceMatch => "EQ",
        CigarOp::SequenceMismatch => "X",
    }
}

/// `AlignmentUtils.applyCigarToCigar`: the CIGAR mapping 1 -> 3 from `first_to_second` (1 -> 2)
/// and `second_to_third` (2 -> 3), one base at a time through a default `CigarBuilder` (leading
/// and trailing deletions dropped). An operator outside M/=/X/I/S/D is GATK's
/// `IllegalStateException`; an empty result is `CigarBuilder.make`'s.
pub fn apply_cigar_to_cigar(
    first_to_second: &[(CigarOp, u32)],
    second_to_third: &[(CigarOp, u32)],
) -> Result<Cigar, HcError> {
    let mut new_elements = CigarBuilder::default();
    let (n12, n23) = (first_to_second.len(), second_to_third.len());
    let (mut cigar12_i, mut cigar23_i) = (0usize, 0usize);
    let (mut elt12_i, mut elt23_i) = (0u32, 0u32);
    while cigar12_i < n12 && cigar23_i < n23 {
        let elt12 = first_to_second[cigar12_i];
        let elt23 = second_to_third[cigar23_i];
        let (op13, advance12, advance23) = transform(elt12.0, elt23.0)?;
        if let Some(op) = op13 {
            new_elements.add((op, 1))?;
        }
        elt12_i += advance12;
        elt23_i += advance23;
        // an exhausted element moves on to the next one
        if elt12_i == elt12.1 {
            cigar12_i += 1;
            elt12_i = 0;
        }
        if elt23_i == elt23.1 {
            cigar23_i += 1;
            elt23_i = 0;
        }
    }
    new_elements.make()
}
