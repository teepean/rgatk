// Ported from GATK 4.6.2.0 AssemblyRegionTrimmer.java, AssemblyRegion.java (trim), AssemblyRegionArgumentCollection.java, TandemRepeat.java, GATKVariantContextUtils.java and SimpleInterval.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! `AssemblyRegionTrimmer.trim` (the default, non-legacy trimming): the span of the events that
//! overlap the region's active span, and that span padded per event (20 for a SNP, 75 for an
//! indel, 75 plus the longest tandem-repeat stretch for an indel in a short tandem repeat),
//! clipped to the region's padded span.
//!
//! The tandem-repeat test (`TandemRepeat.getNumTandemRepeatUnits`) reads the reference of the
//! walker's `ReferenceContext`, which `AssemblyRegionWalker` builds over the region's padded span
//! (AssemblyRegionWalker.java:200-202): the reference after the event's first base up to the end
//! of the padded span.

use crate::error::HcError;
use crate::events::Event;
use crate::regions::{AssemblyRegion, ASSEMBLY_REGION_PADDING};

/// `--padding-around-snps` default.
pub const SNP_PADDING_FOR_GENOTYPING: i32 = 20;
/// `--padding-around-indels` default.
pub const INDEL_PADDING_FOR_GENOTYPING: i32 = 75;
/// `--padding-around-strs` default.
pub const STR_PADDING_FOR_GENOTYPING: i32 = 75;

/// `getNumTandemRepeatUnits`' answer: the repeat counts (reference, then alternate) and the
/// repeat unit.
pub type RepeatUnits = (Vec<i32>, Vec<u8>);

/// A non-variant flank of a trimmed region (`nonVariantLeftFlankRegion` /
/// `nonVariantRightFlankRegion`): `originalRegion.trim(flank, assemblyRegionPadding)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Flank {
    /// The flank (1-based, inclusive): the part of the region's span left or right of the
    /// variant span.
    pub span: (i32, i32),
    /// The flank padded by [`ASSEMBLY_REGION_PADDING`] (`expandWithinContig`), intersected with
    /// the region's padded span (which lies within the contig).
    pub padded_span: (i32, i32),
}

/// `AssemblyRegionTrimmer.Result`: every field `None` when no event overlaps the region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TrimResult {
    /// The events' span within the region's active span (1-based, inclusive).
    pub variant_span: Option<(i32, i32)>,
    /// The padded events' span within the region's padded span.
    pub padded_span: Option<(i32, i32)>,
    /// `nonVariantLeftFlankRegion()` when variation is present: `[region start, variant start -
    /// 1]`, `None` when the variant span starts at the region start. (Without variation GATK's
    /// left flank is the whole region; callers use the region itself there.)
    pub left_flank: Option<Flank>,
    /// `nonVariantRightFlankRegion()`: `[variant end + 1, region end]`, `None` when the variant
    /// span ends at the region end (or without variation).
    pub right_flank: Option<Flank>,
}

impl TrimResult {
    /// `isVariationPresent`.
    pub fn is_variation_present(&self) -> bool {
        self.variant_span.is_some()
    }
}

/// `SimpleInterval.intersect` (the caller guarantees the overlap).
fn intersect(a: (i32, i32), b: (i32, i32)) -> (i32, i32) {
    (a.0.max(b.0), a.1.min(b.1))
}

/// `AssemblyRegionTrimmer.trim(region, events, referenceContext)` in non-legacy mode;
/// `region.contig_ref` gives the reference of the padded span. `events` need not be sorted
/// (only their extremes count). An error only for a reference that does not cover the padded
/// span (GATK's array bounds).
pub fn trim(region: &AssemblyRegion, events: &[Event]) -> Result<TrimResult, HcError> {
    let span = (region.span.start, region.span.end);
    let padded = (region.padded_start, region.padded_end);
    let in_region: Vec<&Event> = events
        .iter()
        .filter(|e| e.contig == region.span.contig && e.start <= span.1 && span.0 <= e.end)
        .collect();
    if in_region.is_empty() {
        return Ok(TrimResult {
            variant_span: None,
            padded_span: None,
            left_flank: None,
            right_flank: None,
        });
    }
    let mut min_start = in_region.iter().map(|e| e.start).min().expect("non-empty");
    let mut max_end = in_region.iter().map(|e| e.end).max().expect("non-empty");
    let variant_span = intersect((min_start, max_end), span);

    let window = padded_reference(region)?;
    for e in &in_region {
        let mut padding = SNP_PADDING_FOR_GENOTYPING;
        if e.is_indel() {
            padding = INDEL_PADDING_FOR_GENOTYPING;
            if let Some((repeats, unit)) = num_tandem_repeat_units_in_window(window, padded.0, e)? {
                let most_repeats = repeats.iter().copied().max().unwrap_or(0);
                let longest_str = most_repeats * unit.len() as i32;
                padding = STR_PADDING_FOR_GENOTYPING + longest_str;
            }
        }
        min_start = min_start.min((e.start - padding).max(1));
        max_end = max_end.max(e.end + padding);
    }
    let padded_span = intersect((min_start, max_end), padded);
    let flank = |span: (i32, i32)| Flank {
        span,
        // AssemblyRegion.trim(span, padding): span.expandWithinContig(padding) intersected with
        // the region's padded span (itself within the contig, so the contig end needs no clip)
        padded_span: intersect(
            (
                (span.0 - ASSEMBLY_REGION_PADDING).max(1),
                span.1.saturating_add(ASSEMBLY_REGION_PADDING),
            ),
            padded,
        ),
    };
    Ok(TrimResult {
        variant_span: Some(variant_span),
        padded_span: Some(padded_span),
        left_flank: (span.0 < variant_span.0).then(|| flank((span.0, variant_span.0 - 1))),
        right_flank: (variant_span.1 < span.1).then(|| flank((variant_span.1 + 1, span.1))),
    })
}

/// `ReferenceContext.getBases()` over the region's padded span.
fn padded_reference(region: &AssemblyRegion) -> Result<&[u8], HcError> {
    let (s, e) = (region.padded_start, region.padded_end);
    usize::try_from(s - 1)
        .ok()
        .zip(usize::try_from(e).ok())
        .and_then(|(a, b)| region.contig_ref.get(a..b))
        .ok_or_else(|| {
            HcError::Assembly(format!(
                "the padded span {s}-{e} does not lie within the contig reference of {} bases",
                region.contig_ref.len()
            ))
        })
}

/// `TandemRepeat.getNumTandemRepeatUnits(ref, event)` with `window` the reference context's
/// bases starting at `window_start`: the repeat counts of the reference and alternate alleles
/// and the repeat unit, or `None` when the event is not an indel or not a tandem expansion.
fn num_tandem_repeat_units_in_window(
    window: &[u8],
    window_start: i32,
    e: &Event,
) -> Result<Option<RepeatUnits>, HcError> {
    // +1 to exclude leading match base common to VC's ref and alt alleles
    let start_index = e.start + 1 - window_start;
    let rest = usize::try_from(start_index)
        .ok()
        .and_then(|i| window.get(i..))
        .ok_or_else(|| {
            HcError::Assembly(format!(
                "event start {} lies outside the reference window starting at {window_start}",
                e.start
            ))
        })?;
    Ok(get_num_tandem_repeat_units(
        &e.ref_allele,
        &e.alt_allele,
        rest,
    ))
}

/// `GATKVariantContextUtils.getNumTandemRepeatUnits(refAllele, [altAllele], refBasesStartingAtVCWithoutPad)`:
/// `None` unless the alleles differ in length and both the reference and the alternate allele
/// (without their first base) followed by the reference context are a positive number of
/// repeats of the repeat unit beyond those of the reference allele alone; else the counts
/// `[ref, alt]` and the unit.
pub fn get_num_tandem_repeat_units(
    ref_allele: &[u8],
    alt_allele: &[u8],
    ref_bases_starting_at_vc_without_pad: &[u8],
) -> Option<RepeatUnits> {
    if alt_allele.len() == ref_allele.len() {
        // only indels are tandem repeats
        return None;
    }
    let ref_bases = &ref_allele[1..];
    let alt_bases = &alt_allele[1..];
    let (counts, unit) = get_num_tandem_repeat_units_bases(
        ref_bases,
        alt_bases,
        ref_bases_starting_at_vc_without_pad,
    );
    // repetition count = 0 means allele is not a tandem expansion of context
    if counts[0] == 0 || counts[1] == 0 {
        return None;
    }
    Some((vec![counts[0], counts[1]], unit))
}

/// `GATKVariantContextUtils.getNumTandemRepeatUnits(refBases, altBases, remainingRefContext)`.
pub fn get_num_tandem_repeat_units_bases(
    ref_bases: &[u8],
    alt_bases: &[u8],
    remaining_ref_context: &[u8],
) -> ([i32; 2], Vec<u8>) {
    // find first repeat unit based on either ref or alt, whichever is longer
    let long_b = if alt_bases.len() > ref_bases.len() {
        alt_bases
    } else {
        ref_bases
    };
    let repeat_unit_length = find_repeated_substring(long_b);
    // Arrays.copyOf pads with 0 past the end (an empty allele gives the unit [0])
    let repeat_unit: Vec<u8> = (0..repeat_unit_length)
        .map(|i| long_b.get(i).copied().unwrap_or(0))
        .collect();
    let repetitions_in_ref = find_number_of_repetitions(&repeat_unit, ref_bases, true);
    let with_context = |a: &[u8]| [a, remaining_ref_context].concat();
    let counts = [
        find_number_of_repetitions(&repeat_unit, &with_context(ref_bases), true)
            - repetitions_in_ref,
        find_number_of_repetitions(&repeat_unit, &with_context(alt_bases), true)
            - repetitions_in_ref,
    ];
    (counts, repeat_unit)
}

/// `GATKVariantContextUtils.findRepeatedSubstring`: the length of the shortest prefix of which
/// `bases` is a whole number of copies (a partial last copy never matches: GATK compares it
/// zero-padded); 1 for empty input.
pub fn find_repeated_substring(bases: &[u8]) -> usize {
    let mut rep_length = 1;
    while rep_length <= bases.len() {
        let unit = &bases[..rep_length];
        let all_match = (rep_length..bases.len())
            .step_by(rep_length)
            .all(|start| bases.get(start..start + rep_length) == Some(unit));
        if all_match {
            return rep_length;
        }
        rep_length += 1;
    }
    rep_length
}

/// `GATKVariantContextUtils.findNumberOfRepetitions(repeatUnit, testString, leadingRepeats)`:
/// how many copies of `repeat_unit` start (or, for trailing repeats, end) `test_string`.
/// `repeat_unit` must not be empty.
pub fn find_number_of_repetitions(
    repeat_unit: &[u8],
    test_string: &[u8],
    leading_repeats: bool,
) -> i32 {
    assert!(!repeat_unit.is_empty(), "empty repeatUnit");
    let unit = repeat_unit.len();
    if test_string.len() < unit {
        return 0;
    }
    let length_difference = test_string.len() - unit;
    let mut num_repeats = 0;
    if leading_repeats {
        let mut start = 0;
        while start <= length_difference {
            if &test_string[start..start + unit] != repeat_unit {
                return num_repeats;
            }
            num_repeats += 1;
            start += unit;
        }
    } else {
        let mut start = length_difference as isize;
        while start >= 0 {
            let s = start as usize;
            if &test_string[s..s + unit] != repeat_unit {
                return num_repeats;
            }
            num_repeats += 1;
            start -= unit as isize;
        }
    }
    num_repeats
}
