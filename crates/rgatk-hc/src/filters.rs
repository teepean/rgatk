// Ported from GATK 4.6.2.0 HaplotypeCallerEngine.java, MappingQualityReadFilter.java, ReadFilterLibrary.java, WellformedReadFilter.java, AlignmentAgreesWithHeaderReadFilter.java, ReadUtils.java, CigarUtils.java and SAMRecordToGATKReadAdapter.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// `cigar_is_valid` ports htsjdk 4.2.0 Cigar.java and CigarOperator.java (MIT).
//! HaplotypeCaller's default read filters (`HaplotypeCallerEngine.makeStandardHCReadFilters`,
//! HaplotypeCallerEngine.java:463-476), in GATK's order. `--flow-mode ADVANCED` changes only the
//! mapping-quality minimum ([`failing_hc_filter_in`]). GATK combines them as a short-circuit AND (`CountingReadFilter`), so the first
//! failing filter is the one its summary line counts.

use noodles::sam;

use crate::{CigarOp, HcRead};

/// `HaplotypeCallerEngine.DEFAULT_READ_QUALITY_FILTER_THRESHOLD`: `--minimum-mapping-quality`
/// in normal mode.
pub const HC_MIN_MAPPING_QUALITY: u8 = 20;

/// `QualityUtils.MAPPING_QUALITY_UNAVAILABLE`.
const MAPPING_QUALITY_UNAVAILABLE: u8 = 255;

const SECONDARY: u16 = 0x100;
const QC_FAIL: u16 = 0x200;
const DUPLICATE: u16 = 0x400;

/// The HC default filters, named after GATK's classes, in GATK's order.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum HcReadFilter {
    /// `MappingQualityReadFilter`: MAPQ >= 20 (normal mode; the mode's minimum in flow mode),
    /// no upper limit.
    MappingQuality,
    /// `MappingQualityAvailableReadFilter`: MAPQ != 255.
    MappingQualityAvailable,
    /// `MappedReadFilter`: not `GATKRead.isUnmapped`.
    Mapped,
    /// `NotSecondaryAlignmentReadFilter` (supplementary reads pass).
    NotSecondaryAlignment,
    /// `NotDuplicateReadFilter`.
    NotDuplicate,
    /// `PassesVendorQualityCheckReadFilter`.
    PassesVendorQualityCheck,
    /// `NonZeroReferenceLengthAlignmentReadFilter`.
    NonZeroReferenceLengthAlignment,
    /// `GoodCigarReadFilter` (`CigarUtils.isGood`).
    GoodCigar,
    /// `WellformedReadFilter`.
    Wellformed,
}

impl HcReadFilter {
    /// GATK's class name, as its filter summary prints it.
    pub fn gatk_name(self) -> &'static str {
        match self {
            HcReadFilter::MappingQuality => "MappingQualityReadFilter",
            HcReadFilter::MappingQualityAvailable => "MappingQualityAvailableReadFilter",
            HcReadFilter::Mapped => "MappedReadFilter",
            HcReadFilter::NotSecondaryAlignment => "NotSecondaryAlignmentReadFilter",
            HcReadFilter::NotDuplicate => "NotDuplicateReadFilter",
            HcReadFilter::PassesVendorQualityCheck => "PassesVendorQualityCheckReadFilter",
            HcReadFilter::NonZeroReferenceLengthAlignment => {
                "NonZeroReferenceLengthAlignmentReadFilter"
            }
            HcReadFilter::GoodCigar => "GoodCigarReadFilter",
            HcReadFilter::Wellformed => "WellformedReadFilter",
        }
    }
}

/// True when `read` passes every HC default filter; `header` is the reads header.
pub fn passes_hc_filters(read: &HcRead, header: &sam::Header) -> bool {
    failing_hc_filter(read, header).is_none()
}

/// The first HC default filter `read` fails, in GATK's order, or `None`.
pub fn failing_hc_filter(read: &HcRead, header: &sam::Header) -> Option<HcReadFilter> {
    failing_hc_filter_in(read, header, HC_MIN_MAPPING_QUALITY)
}

/// [`failing_hc_filter`] with `MappingQualityReadFilter`'s minimum at `min_mq`
/// (`--minimum-mapping-quality`: 20 in normal mode, 1 under `--flow-mode ADVANCED`,
/// `crate::flow::EngineMode::read_filter_min_mq`). The other filters are the same in every mode.
pub fn failing_hc_filter_in(
    read: &HcRead,
    header: &sam::Header,
    min_mq: u8,
) -> Option<HcReadFilter> {
    use HcReadFilter::*;
    // MappingQualityReadFilter.java:44-49 (GATKRead.getMappingQuality is the stored MAPQ).
    if read.mapq < min_mq {
        return Some(MappingQuality);
    }
    // ReadFilterLibrary.java MappingQualityAvailableReadFilter.
    if read.mapq == MAPPING_QUALITY_UNAVAILABLE {
        return Some(MappingQualityAvailable);
    }
    // ReadFilterLibrary.java MappedReadFilter; SAMRecordToGATKReadAdapter.java:425-429.
    if read.is_unmapped() {
        return Some(Mapped);
    }
    if read.flags & SECONDARY != 0 {
        return Some(NotSecondaryAlignment);
    }
    if read.flags & DUPLICATE != 0 {
        return Some(NotDuplicate);
    }
    if read.flags & QC_FAIL != 0 {
        return Some(PassesVendorQualityCheck);
    }
    // ReadFilterLibrary.java NonZeroReferenceLengthAlignmentReadFilter.
    if !read
        .cigar
        .iter()
        .any(|&(op, n)| op.consumes_reference() && n > 0)
    {
        return Some(NonZeroReferenceLengthAlignment);
    }
    if !cigar_is_good(&read.cigar) {
        return Some(GoodCigar);
    }
    if !wellformed(read, header) {
        return Some(Wellformed);
    }
    None
}

/// WellformedReadFilter.java:61-71: the conjunction, in order, of
/// `ValidAlignmentStart`, `ValidAlignmentEnd`, `AlignmentAgreesWithHeader`, `HasReadGroup`,
/// `MatchingBasesAndQuals`, `ReadLengthEqualsCigarLength`, `SeqIsStored`, `CigarContainsNoNOperator`.
fn wellformed(read: &HcRead, header: &sam::Header) -> bool {
    let unmapped = read.is_unmapped();
    // ValidAlignmentStartReadFilter.
    if !(unmapped || read.start > 0) {
        return false;
    }
    // ValidAlignmentEndReadFilter.
    if !(unmapped || i64::from(read.end) - i64::from(read.start) + 1 >= 0) {
        return false;
    }
    // AlignmentAgreesWithHeaderReadFilter → ReadUtils.alignmentAgreesWithHeader
    // (ReadUtils.java:894-903): the contig is in the header and the start is within it.
    if !unmapped {
        match header.reference_sequences().get_index(read.contig) {
            None => return false,
            Some((_, sq)) => {
                if i64::from(read.start) > sq.length().get() as i64 {
                    return false;
                }
            }
        }
    }
    // HasReadGroupReadFilter: an RG attribute of any value.
    if read.data.get(b"RG").is_none() {
        return false;
    }
    // MatchingBasesAndQualsReadFilter.
    if read.bases.len() != read.quals.len() {
        return false;
    }
    // ReadLengthEqualsCigarLengthReadFilter.
    if !(unmapped || read.bases.len() as i64 == read.cigar_read_length()) {
        return false;
    }
    // SeqIsStoredReadFilter.
    if read.bases.is_empty() {
        return false;
    }
    // CigarContainsNoNOperator.
    !read.cigar.iter().any(|&(op, _)| op == CigarOp::Skip)
}

/// CigarUtils.java:96-141 (`isGood`): valid as htsjdk's `Cigar.isValid`, no consecutive I/D
/// elements, and no deletion as the first or last element other than clips.
fn cigar_is_good(cigar: &[(CigarOp, u32)]) -> bool {
    cigar_is_valid(cigar)
        && !has_consecutive_indels(cigar)
        && !starts_or_ends_with_deletion_ignoring_clips(cigar)
}

fn is_indel(op: CigarOp) -> bool {
    matches!(op, CigarOp::Insertion | CigarOp::Deletion)
}

fn is_clipping(op: CigarOp) -> bool {
    matches!(op, CigarOp::SoftClip | CigarOp::HardClip)
}

/// htsjdk Cigar.java:238-241: `M = X I D N`.
fn is_real(op: CigarOp) -> bool {
    matches!(
        op,
        CigarOp::Match
            | CigarOp::SequenceMatch
            | CigarOp::SequenceMismatch
            | CigarOp::Insertion
            | CigarOp::Deletion
            | CigarOp::Skip
    )
}

/// CigarUtils.java:111-122.
fn has_consecutive_indels(cigar: &[(CigarOp, u32)]) -> bool {
    let mut prev_indel = false;
    for &(op, _) in cigar {
        let indel = is_indel(op);
        if prev_indel && indel {
            return true;
        }
        prev_indel = indel;
    }
    false
}

/// CigarUtils.java:127-141.
fn starts_or_ends_with_deletion_ignoring_clips(cigar: &[(CigarOp, u32)]) -> bool {
    let first = |mut ops: Box<dyn Iterator<Item = &(CigarOp, u32)> + '_>| {
        ops.find(|(op, _)| !is_clipping(*op))
            .is_some_and(|(op, _)| *op == CigarOp::Deletion)
    };
    first(Box::new(cigar.iter())) || first(Box::new(cigar.iter().rev()))
}

/// htsjdk Cigar.java:142-236 (`isValid(null, -1) == null`). An empty CIGAR is valid.
fn cigar_is_valid(cigar: &[(CigarOp, u32)]) -> bool {
    if cigar.is_empty() {
        return true;
    }
    let n = cigar.len();
    let mut seen_real = false;
    for (i, &(op, len)) in cigar.iter().enumerate() {
        if len == 0 {
            return false;
        }
        if is_clipping(op) {
            if op == CigarOp::HardClip {
                if i != 0 && i != n - 1 {
                    return false;
                }
            } else if i == 0 || i == n - 1 {
                // A soft clip at either end.
            } else if i == 1 {
                if n == 3 && cigar[2].0 == CigarOp::HardClip {
                    // S one from the start and one from the end, inside H.
                } else if cigar[0].0 != CigarOp::HardClip {
                    return false;
                }
            } else if i == n - 2 {
                if cigar[n - 1].0 != CigarOp::HardClip {
                    return false;
                }
            } else {
                return false;
            }
        } else if is_real(op) {
            seen_real = true;
            // An M or P between any pair of the same I/D operator.
            if is_indel(op) {
                for &(next, _) in &cigar[i + 1..] {
                    if (is_real(next) && !is_indel(next)) || next == CigarOp::Pad {
                        break;
                    }
                    if is_indel(next) && op == next {
                        return false;
                    }
                }
            }
        } else if op == CigarOp::Pad {
            if i == 0 {
                // Allowed: a read may start in the middle of a pad.
            } else if i == n - 1 || !is_real(cigar[i - 1].0) || !is_real(cigar[i + 1].0) {
                return false;
            }
        }
    }
    seen_real
}

#[cfg(test)]
mod tests {
    use super::*;
    use CigarOp::*;

    #[test]
    fn htsjdk_cigar_validity() {
        assert!(cigar_is_valid(&[]));
        assert!(cigar_is_valid(&[(Match, 10)]));
        assert!(!cigar_is_valid(&[(SoftClip, 10)]), "no real operator");
        assert!(cigar_is_valid(&[(HardClip, 1), (SoftClip, 1), (Match, 1)]));
        assert!(cigar_is_valid(&[
            (SoftClip, 1),
            (Match, 1),
            (SoftClip, 1),
            (HardClip, 1)
        ]));
        assert!(!cigar_is_valid(&[
            (HardClip, 1),
            (SoftClip, 1),
            (HardClip, 1)
        ]));
        assert!(!cigar_is_valid(&[
            (Match, 1),
            (SoftClip, 1),
            (Match, 1),
            (Match, 1)
        ]));
        assert!(!cigar_is_valid(&[
            (Insertion, 1),
            (Insertion, 1),
            (Match, 1)
        ]));
        // I then D: the same-operator rule allows it (GATK's own check rejects it).
        assert!(cigar_is_valid(&[
            (Match, 1),
            (Insertion, 1),
            (Deletion, 1),
            (Match, 1)
        ]));
        // I N I: N is real and ends the scan; I P I: P ends it too.
        assert!(cigar_is_valid(&[
            (Match, 1),
            (Insertion, 1),
            (Skip, 1),
            (Insertion, 1),
            (Match, 1)
        ]));
        assert!(cigar_is_valid(&[
            (Match, 1),
            (Insertion, 1),
            (Pad, 1),
            (Insertion, 1),
            (Match, 1)
        ]));
        assert!(!cigar_is_valid(&[(Match, 1), (Pad, 1)]));
        assert!(!cigar_is_valid(&[(Match, 1), (Pad, 1), (SoftClip, 1)]));
    }

    #[test]
    fn gatk_cigar_rules() {
        assert!(has_consecutive_indels(&[
            (Match, 1),
            (Deletion, 1),
            (Insertion, 1),
            (Match, 1)
        ]));
        assert!(!has_consecutive_indels(&[
            (Insertion, 1),
            (Match, 1),
            (Deletion, 1)
        ]));
        assert!(starts_or_ends_with_deletion_ignoring_clips(&[
            (HardClip, 1),
            (SoftClip, 1),
            (Deletion, 1),
            (Match, 1)
        ]));
        assert!(starts_or_ends_with_deletion_ignoring_clips(&[
            (Match, 1),
            (Deletion, 1),
            (SoftClip, 1)
        ]));
        assert!(!starts_or_ends_with_deletion_ignoring_clips(&[
            (SoftClip, 1),
            (Insertion, 1),
            (Match, 1)
        ]));
        assert!(!starts_or_ends_with_deletion_ignoring_clips(&[(
            SoftClip, 1
        )]));
    }
}
