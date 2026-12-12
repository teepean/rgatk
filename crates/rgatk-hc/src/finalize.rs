// Ported from GATK 4.6.2.0 AssemblyBasedCallerUtils.java, FragmentUtils.java, FragmentCollection.java and ReferenceConfidenceModel.java (ORIGINAL_SOFTCLIP_START_TAG, ORIGINAL_SOFTCLIP_END_TAG) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// QualityUtil.getPhredScoreFromErrorProbability follows htsjdk 4.2.0 (MIT).
//! `AssemblyBasedCallerUtils.finalizeRegion` with the arguments HaplotypeCaller's normal mode
//! passes (`errorCorrectReads` false, `dontUseSoftClippedBases` false, `minTailQuality` 9
//! (`--min-base-quality-score` 10 minus one), `correctOverlappingBaseQualities` true,
//! `softClipLowQualityEnds` false, `overrideSoftclipFragmentCheck` false,
//! `trackHardclippedReads` true, as `assembleReads` passes in both modes), and the overlapping-mate quality correction
//! (`cleanOverlappingReadPairs`, `FragmentUtils.adjustQualsOfOverlappingPairedFragments`).
//!
//! The reads header is not needed: the sort uses contig indices and the engine runs a single
//! sample, so the per-sample split of `cleanOverlappingReadPairs` is one group. Read contigs
//! (`HcRead::contig`, `mate_contig`) are reads-header indices, as the reads header orders GATK's
//! sort (`ReadCoordinateComparator(readsHeader)`); a read is on the region's contig when its
//! contig is [`AssemblyRegion::reads_contig`], the region's contig matched by name.
//!
//! [`finalize_region_in`] adds flow mode (`--flow-mode ADVANCED`), whose arguments differ:
//! `minTailQuality` is the mode's (`-mbq` minus one, so the byte −1 by default) and
//! `overrideSoftclipFragmentCheck` is true, so every read's soft clips are reverted (through the
//! wrapper that records `os`/`oe`); every clip of a read whose read group has a flow order also
//! slices its flow tags ([`ReadClipper::flow_tags`]). `assembleReads` passes
//! `trackHardclippedReads` true in both modes (only `referenceModelForNoVariation` passes
//! `usePileupDetection`). rgatk does not port the second list it feeds
//! (`hardClipLowQualEnds(hardClipSoftClippedBases(originalRead))`), a gap shared by normal and
//! flow mode, not a flow difference.

use std::collections::HashMap;

use noodles::sam;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;

use crate::cigar::read_length;
use crate::clipping::{is_empty, set_base_qualities, ReadClipper};
use crate::error::HcError;
use crate::flow::read_group::FlowOrderReadGroups;
use crate::flow::EngineMode;
use crate::read_order::{
    has_well_defined_fragment_size, is_paired, mate_is_unmapped, mate_start, read_coordinate_cmp,
    read_end, read_index_for_ref, read_start, soft_start,
};
use crate::reads::HcRead;
use crate::regions::AssemblyRegion;

/// `HaplotypeCallerEngine`'s tail-clip quality: `--min-base-quality-score` (10) minus one.
pub const MIN_TAIL_QUALITY: u8 = 9;

/// `FragmentUtils.HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL`: `round(-10 log10(1e-4)) / 2`.
pub const HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL: i32 = 20;

/// `ReferenceConfidenceModel.ORIGINAL_SOFTCLIP_START_TAG`: a reverted read's aligned start
/// before the revert.
pub const ORIGINAL_SOFTCLIP_START_TAG: Tag = Tag::new(b'o', b's');

/// `ReferenceConfidenceModel.ORIGINAL_SOFTCLIP_END_TAG`: a reverted read's aligned end before
/// the revert.
pub const ORIGINAL_SOFTCLIP_END_TAG: Tag = Tag::new(b'o', b'e');

fn err(msg: impl Into<String>) -> HcError {
    HcError::ReadClipping(msg.into())
}

/// `AssemblyBasedCallerUtils.HardClipAndPossiblyAddToCollection`. `reads_contig` is the
/// region's contig as a reads-header index ([`AssemblyRegion::reads_contig`]): GATK's
/// `overlaps(region.getPaddedSpan())` compares contig names.
fn clip_and_collect(
    clipper: ReadClipper,
    out: &mut Vec<HcRead>,
    reads_contig: usize,
    padded_start: i32,
    padded_end: i32,
    read: HcRead,
) -> Result<(), HcError> {
    if read_start(&read) <= read_end(&read) && !read.is_unmapped() {
        let adaptor_clipped = clipper.hard_clip_adaptor_sequence(&read)?;
        if !is_empty(&adaptor_clipped) && read_length(&adaptor_clipped.cigar) > 0 {
            let clipped =
                clipper.hard_clip_to_region(&adaptor_clipped, padded_start, padded_end)?;
            let overlaps = !adaptor_clipped.is_unmapped()
                && adaptor_clipped.contig == reads_contig
                && read_start(&adaptor_clipped) <= padded_end
                && padded_start <= read_end(&adaptor_clipped);
            if read_start(&clipped) <= read_end(&clipped) && !is_empty(&clipped) && overlaps {
                out.push(clipped);
            }
        }
    }
    Ok(())
}

/// `finalizeRegion` for normal mode: the region's reads soft-clip-handled, low-quality-tail
/// clipped, adaptor clipped, clipped to the padded span, kept when still overlapping it, stably
/// sorted by `ReadCoordinateComparator`, with overlapping mates' base qualities corrected.
pub fn finalize_region(region: &AssemblyRegion) -> Result<Vec<HcRead>, HcError> {
    let clipper = ReadClipper::NORMAL;
    let reads_contig = region.reads_contig;
    let mut reads_to_use = Vec::with_capacity(region.reads.len());
    for original in &region.reads {
        let temp = if !has_well_defined_fragment_size(original) {
            clipper.hard_clip_soft_clipped_bases(original)?
        } else {
            clipper.revert_soft_clipped_bases(original)?
        };
        let read = clipper.hard_clip_low_qual_ends(&temp, MIN_TAIL_QUALITY)?;
        clip_and_collect(
            clipper,
            &mut reads_to_use,
            reads_contig,
            region.padded_start,
            region.padded_end,
            read,
        )?;
    }
    sort_and_clean(reads_to_use)
}

/// `finalizeRegion`'s last steps: the stable `ReadCoordinateComparator` sort (`List.sort`, as
/// `slice::sort_by`) and the overlapping mates' quality correction.
fn sort_and_clean(mut reads_to_use: Vec<HcRead>) -> Result<Vec<HcRead>, HcError> {
    reads_to_use.sort_by(read_coordinate_cmp);
    clean_overlapping_read_pairs(&mut reads_to_use)?;
    Ok(reads_to_use)
}

/// `AssemblyBasedCallerUtils.revertSoftClippedBases` (the private wrapper,
/// AssemblyBasedCallerUtils.java:1026-1033): the read's soft clips reverted
/// (`ReadClipper.revertSoftClippedBases`), with [`ORIGINAL_SOFTCLIP_START_TAG`] and
/// [`ORIGINAL_SOFTCLIP_END_TAG`] set to its `getStart`/`getEnd` before the revert, as `Int32`
/// (Java's `Integer`). For a read without bases GATK's revert returns the read itself, and the
/// tags land on it; here the copy returned carries them.
pub fn revert_soft_clipped_bases_with_tags(
    clipper: ReadClipper,
    read: &HcRead,
) -> Result<HcRead, HcError> {
    let soft_start = read_start(read);
    let soft_end = read_end(read);
    let mut result = clipper.revert_soft_clipped_bases(read)?;
    result
        .data
        .insert(ORIGINAL_SOFTCLIP_START_TAG, Value::Int32(soft_start));
    result
        .data
        .insert(ORIGINAL_SOFTCLIP_END_TAG, Value::Int32(soft_end));
    Ok(result)
}

/// `finalizeRegion` in `mode`. `Normal` is [`finalize_region`] (GATK's `os`/`oe` on the
/// reverted reads are never read there, so they are not set). `Flow` passes
/// `overrideSoftclipFragmentCheck` true and `minTailQuality` [`EngineMode::min_tail_quality`]:
/// every read is reverted with `os`/`oe` ([`revert_soft_clipped_bases_with_tags`]), its tails
/// clipped at that quality, then adaptor- and region-clipped, sorted and pair-corrected as in
/// normal mode; each read's clips slice its flow tags when its read group in `header` has a flow
/// order.
pub fn finalize_region_in(
    region: &AssemblyRegion,
    header: &sam::Header,
    mode: &EngineMode,
) -> Result<Vec<HcRead>, HcError> {
    if mode.flow().is_none() {
        return finalize_region(region);
    }
    finalize_region_with(region, mode, &FlowOrderReadGroups::from_header(header))
}

/// [`finalize_region_in`] in flow mode with the header's flow-order read groups, built once by
/// the caller (`mode` must be `Flow`).
pub(crate) fn finalize_region_with(
    region: &AssemblyRegion,
    mode: &EngineMode,
    groups: &FlowOrderReadGroups,
) -> Result<Vec<HcRead>, HcError> {
    let min_tail_quality = mode.min_tail_quality();
    let reads_contig = region.reads_contig;
    let mut reads_to_use = Vec::with_capacity(region.reads.len());
    for original in &region.reads {
        // every clip keeps RG, so the read group decides for all of this read's clips
        let clipper = ReadClipper {
            flow_tags: groups.has_flow_order(original),
        };
        let temp = revert_soft_clipped_bases_with_tags(clipper, original)?;
        let read = clipper.hard_clip_low_qual_ends(&temp, min_tail_quality)?;
        clip_and_collect(
            clipper,
            &mut reads_to_use,
            reads_contig,
            region.padded_start,
            region.padded_end,
            read,
        )?;
    }
    sort_and_clean(reads_to_use)
}

/// `AssemblyBasedCallerUtils.cleanOverlappingReadPairs` for one sample, `setConflictingToZero`
/// true and no PCR indel qualities, over reads sorted by alignment start
/// (`FragmentCollection.create`).
pub fn clean_overlapping_read_pairs(reads: &mut [HcRead]) -> Result<(), HcError> {
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    let mut name_map: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut last_start = -1;
    for (i, r) in reads.iter().enumerate() {
        if read_start(r) < last_start {
            return Err(err(format!(
                "FragmentUtils.create assumes that the incoming objects are ordered by SAMRecord \
                 alignment start, but saw a read {} with alignment start {} before the previous \
                 start {}",
                r.name_str(),
                read_start(r),
                last_start
            )));
        }
        last_start = read_start(r);
        if !is_paired(r) || mate_is_unmapped(r) || mate_start(r) == 0 || mate_start(r) > read_end(r)
        {
            continue;
        }
        match name_map.remove(&r.name) {
            Some(first) => pairs.push((first, i)),
            None => {
                name_map.insert(r.name.clone(), i);
            }
        }
    }
    for (a, b) in pairs {
        let (head, tail) = reads.split_at_mut(b);
        adjust_quals_of_overlapping_paired_fragments(&mut head[a], &mut tail[0], true)?;
    }
    Ok(())
}

/// `FragmentUtils.adjustQualsOfOverlappingPairedFragments` with no PCR indel quality: in the
/// bases both mates cover, equal bases cap both qualities at half the PCR SNV quality and unequal
/// bases (with `set_conflicting_to_zero`) set both to 0. The two arguments are the pair's left and
/// right members as `FragmentCollection` lists them.
pub fn adjust_quals_of_overlapping_paired_fragments(
    left: &mut HcRead,
    right: &mut HcRead,
    set_conflicting_to_zero: bool,
) -> Result<(), HcError> {
    let in_order = soft_start(left) < soft_start(right);
    let (first, second) = if in_order {
        (left, right)
    } else {
        (right, left)
    };
    if first.name != second.name {
        return Err(err(format!(
            "attempting to merge two reads with different names {} and {}",
            first.name_str(),
            second.name_str()
        )));
    }
    // don't adjust fragments that do not overlap
    if read_end(first) < read_start(second) || first.contig != second.contig {
        return Ok(());
    }
    // the offset and operator in the first read at the start of the second
    let Some((offset, operator)) = read_index_for_ref(first, read_start(second)) else {
        return Ok(()); // no overlap
    };
    if crate::cigar::is_clipping(operator) {
        return Ok(()); // overlap only in a clipped region
    }
    let end_base = |r: &HcRead| read_index_for_ref(r, read_end(r)).map_or(-1, |(i, _)| i);
    let first_read_end_base = end_base(first);
    let second_read_end_base = end_base(second);
    let first_read_stop = offset;
    let second_offset = read_index_for_ref(second, read_start(second)).map_or(-1, |(i, _)| i);
    let num_overlapping =
        (first_read_end_base - first_read_stop).min(second_read_end_base - second_offset) + 1;

    let mut first_quals = first.quals.clone();
    let mut second_quals = second.quals.clone();
    for i in 0..num_overlapping {
        let fi = (first_read_stop + i) as usize;
        let si = (second_offset + i) as usize;
        let oob = || err("ArrayIndexOutOfBoundsException");
        let fb = *first.bases.get(fi).ok_or_else(oob)?;
        let sb = *second.bases.get(si).ok_or_else(oob)?;
        let fq = first_quals.get_mut(fi).ok_or_else(oob)?;
        let sq = second_quals.get_mut(si).ok_or_else(oob)?;
        if fb == sb {
            *fq = (i32::from(*fq as i8)).min(HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL) as u8;
            *sq = (i32::from(*sq as i8)).min(HALF_OF_DEFAULT_PCR_SNV_ERROR_QUAL) as u8;
        } else if set_conflicting_to_zero {
            *fq = 0;
            *sq = 0;
        }
    }
    set_base_qualities(first, first_quals)?;
    set_base_qualities(second, second_quals)?;
    Ok(())
}
