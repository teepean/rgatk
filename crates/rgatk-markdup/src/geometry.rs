//! Record geometry: reference length, alignment end, unclipped start/end.
use noodles::sam::alignment::record::cigar::op::Kind as CigarOp;

/// Port of htsjdk/src/main/java/htsjdk/samtools/Cigar.java:76 (getReferenceLength)
pub fn reference_length(cigar: &[(CigarOp, u32)]) -> i32 {
    let mut length: i32 = 0;
    for &(op, len) in cigar {
        match op {
            CigarOp::Match
            | CigarOp::Deletion
            | CigarOp::Skip
            | CigarOp::SequenceMatch
            | CigarOp::SequenceMismatch => length = length.wrapping_add(len as i32),
            _ => {}
        }
    }
    length
}

/// Port of htsjdk SAMRecord.getAlignmentEnd: start + referenceLength - 1.
pub fn alignment_end(alignment_start: i32, cigar: &[(CigarOp, u32)]) -> i32 {
    alignment_start
        .wrapping_add(reference_length(cigar))
        .wrapping_sub(1)
}

fn is_clip(op: CigarOp) -> bool {
    matches!(op, CigarOp::SoftClip | CigarOp::HardClip)
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMUtils.java:775 (getUnclippedStart)
pub fn unclipped_start(alignment_start: i32, cigar: &[(CigarOp, u32)]) -> i32 {
    let mut s = alignment_start;
    for &(op, len) in cigar {
        if is_clip(op) {
            s = s.wrapping_sub(len as i32);
        } else {
            break;
        }
    }
    s
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/SAMUtils.java:799 (getUnclippedEnd)
pub fn unclipped_end(alignment_end: i32, cigar: &[(CigarOp, u32)]) -> i32 {
    let mut e = alignment_end;
    for &(op, len) in cigar.iter().rev() {
        if is_clip(op) {
            e = e.wrapping_add(len as i32);
        } else {
            break;
        }
    }
    e
}

#[cfg(test)]
mod tests {
    use super::*;
    use CigarOp::*;

    #[test]
    fn unclipped_start_end_with_soft_and_hard_clips() {
        let c = [
            (HardClip, 2),
            (SoftClip, 3),
            (Match, 10),
            (SoftClip, 4),
            (HardClip, 1),
        ];
        assert_eq!(unclipped_start(100, &c), 95);
        let end = alignment_end(100, &c);
        assert_eq!(end, 109);
        assert_eq!(unclipped_end(end, &c), 114);
    }

    #[test]
    fn reference_length_ops() {
        let c = [
            (Match, 5),
            (Insertion, 2),
            (Deletion, 3),
            (Skip, 4),
            (SequenceMatch, 1),
            (SequenceMismatch, 1),
            (Pad, 9),
        ];
        assert_eq!(reference_length(&c), 14);
    }
}
