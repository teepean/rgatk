// Ported from GATK 4.6.2.0 AssemblyBasedCallerUtils.java, FragmentUtils.java and FragmentCollection.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// QualityUtil.getPhredScoreFromErrorProbability follows htsjdk 4.2.0 (MIT).
//! `AssemblyBasedCallerUtils.finalizeRegion` with the arguments HaplotypeCaller's normal mode
//! passes (`errorCorrectReads` false, `dontUseSoftClippedBases` false, `minTailQuality` 9
//! (`--min-base-quality-score` 10 minus one), `correctOverlappingBaseQualities` true,
//! `softClipLowQualityEnds` false, `overrideSoftclipFragmentCheck` false,
//! `trackHardclippedReads` false), and the overlapping-mate quality correction
//! (`cleanOverlappingReadPairs`, `FragmentUtils.adjustQualsOfOverlappingPairedFragments`).
//!
//! The reads header is not needed: the sort uses contig indices and the engine runs a single
//! sample, so the per-sample split of `cleanOverlappingReadPairs` is one group.

use std::collections::HashMap;

use crate::cigar::read_length;
use crate::clipping::{
    hard_clip_adaptor_sequence, hard_clip_low_qual_ends, hard_clip_soft_clipped_bases,
    hard_clip_to_region, is_empty, revert_soft_clipped_bases, set_base_qualities,
};
use crate::error::HcError;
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

fn err(msg: impl Into<String>) -> HcError {
    HcError::ReadClipping(msg.into())
}

/// `AssemblyBasedCallerUtils.HardClipAndPossiblyAddToCollection`.
fn clip_and_collect(
    out: &mut Vec<HcRead>,
    contig: usize,
    padded_start: i32,
    padded_end: i32,
    read: HcRead,
) -> Result<(), HcError> {
    if read_start(&read) <= read_end(&read) && !read.is_unmapped() {
        let adaptor_clipped = hard_clip_adaptor_sequence(&read)?;
        if !is_empty(&adaptor_clipped) && read_length(&adaptor_clipped.cigar) > 0 {
            let clipped = hard_clip_to_region(&adaptor_clipped, padded_start, padded_end)?;
            let overlaps = !adaptor_clipped.is_unmapped()
                && adaptor_clipped.contig == contig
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
    let contig = region.span.contig;
    let mut reads_to_use = Vec::with_capacity(region.reads.len());
    for original in &region.reads {
        let temp = if !has_well_defined_fragment_size(original) {
            hard_clip_soft_clipped_bases(original)?
        } else {
            revert_soft_clipped_bases(original)?
        };
        let read = hard_clip_low_qual_ends(&temp, MIN_TAIL_QUALITY)?;
        clip_and_collect(
            &mut reads_to_use,
            contig,
            region.padded_start,
            region.padded_end,
            read,
        )?;
    }
    // List.sort is stable, as is slice::sort_by
    reads_to_use.sort_by(read_coordinate_cmp);
    clean_overlapping_read_pairs(&mut reads_to_use)?;
    Ok(reads_to_use)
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
