mod iter;

use noodles_core::Position;
use noodles_sam as sam;

use self::iter::Iter;
use super::Feature;
use crate::container::compression_header::preservation_map::{
    SubstitutionMatrix, substitution_matrix::Base,
};

pub(super) struct Sequence<'r, 'c: 'r> {
    reference_sequence: Option<&'c [u8]>,
    substitution_matrix: &'r SubstitutionMatrix,
    features: &'r [Feature<'c>],
    alignment_start: Position,
    read_length: usize,
}

impl<'r, 'c: 'r> Sequence<'r, 'c> {
    pub(super) fn new(
        reference_sequence: Option<&'c [u8]>,
        substitution_matrix: &'r SubstitutionMatrix,
        features: &'r [Feature<'c>],
        alignment_start: Position,
        read_length: usize,
    ) -> Self {
        Self {
            reference_sequence,
            substitution_matrix,
            features,
            alignment_start,
            read_length,
        }
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        dst.clear();
        dst.reserve(self.read_length);

        let mut reference_position = usize::from(self.alignment_start) - 1;
        let mut read_position = 1;

        for feature in self.features {
            if matches!(
                feature,
                Feature::Scores { .. } | Feature::QualityScore { .. }
            ) {
                continue;
            }

            let feature_position = usize::from(feature.position());
            let match_len = feature_position - read_position;

            if match_len > 0 {
                let reference_sequence =
                    self.reference_sequence.expect("missing reference sequence");

                let start = reference_position;
                let end = start + match_len;
                // rgatk: `N` past the end of the reference sequence (was `&reference_sequence[start..end]`).
                extend_reference_bases(dst, reference_sequence, start, end);

                reference_position += match_len;
                read_position += match_len;
            }

            match feature {
                Feature::Bases { bases, .. } => {
                    dst.extend_from_slice(bases);
                    reference_position += bases.len();
                    read_position += bases.len();
                }
                Feature::ReadBase { base, .. } => {
                    dst.push(*base);
                    reference_position += 1;
                    read_position += 1;
                }
                Feature::Substitution { code, .. } => {
                    let reference_sequence =
                        self.reference_sequence.expect("missing reference sequence");

                    // rgatk: `N` past the end of the reference sequence (htsjdk
                    // CRAMRecordReadFeatures.java:424; was `reference_sequence[reference_position]`).
                    let raw_reference_base = reference_sequence
                        .get(reference_position)
                        .copied()
                        .unwrap_or(b'N');
                    let reference_base = Base::try_from(raw_reference_base).unwrap_or(Base::N);

                    let read_base = self.substitution_matrix.get(reference_base, *code);

                    let raw_read_base = if raw_reference_base.is_ascii_lowercase() {
                        u8::from(read_base).to_ascii_lowercase()
                    } else {
                        u8::from(read_base)
                    };

                    dst.push(raw_read_base);

                    reference_position += 1;
                    read_position += 1;
                }
                Feature::Insertion { bases, .. } | Feature::SoftClip { bases, .. } => {
                    dst.extend_from_slice(bases);
                    read_position += bases.len();
                }
                Feature::Deletion { len, .. } | Feature::ReferenceSkip { len, .. } => {
                    reference_position += *len;
                }
                Feature::InsertBase { base, .. } => {
                    dst.push(*base);
                    read_position += 1;
                }
                Feature::Padding { .. } | Feature::HardClip { .. } => {}
                Feature::Scores { .. } | Feature::QualityScore { .. } => unreachable!(),
            }
        }

        if read_position <= self.read_length {
            let reference_sequence = self.reference_sequence.expect("missing reference sequence");

            let start = reference_position;
            let len = self.read_length - read_position + 1;
            let end = start + len;
            // rgatk: `N` past the end of the reference sequence (was `&reference_sequence[start..end]`).
            extend_reference_bases(dst, reference_sequence, start, end);
        } else if self.reference_sequence.is_none() && read_position != self.read_length + 1 {
            panic!("missing reference sequence");
        }
    }
}

// rgatk: the 0-based reference bases `start..end`, with `N` for each position past the end of the
// reference sequence, as htsjdk reads them (CRAMRecordReadFeatures.java:397-403, :419, :466-471;
// SequenceUtil.toBamReadBasesInPlace maps the unset bytes to `N`). The same rule as
// `iter::ReferenceSequence::slice`, so `clone_into_vec` gives the bytes `iter()` gives.
fn extend_reference_bases(dst: &mut Vec<u8>, reference_sequence: &[u8], start: usize, end: usize) {
    let in_start = start.min(reference_sequence.len());
    let in_end = end.min(reference_sequence.len()).max(in_start);
    dst.extend(&reference_sequence[in_start..in_end]);
    let missing = end.saturating_sub(start) - (in_end - in_start);
    dst.resize(dst.len() + missing, b'N');
}

impl sam::alignment::record::Sequence for Sequence<'_, '_> {
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    fn len(&self) -> usize {
        self.read_length
    }

    fn get(&self, i: usize) -> Option<u8> {
        self.iter().nth(i)
    }

    fn iter(&self) -> Box<dyn Iterator<Item = u8> + '_> {
        Box::new(Iter::new(
            self.reference_sequence,
            self.substitution_matrix,
            self.features,
            self.alignment_start,
            self.read_length,
        ))
    }

    fn clone_into_vec(&self, dst: &mut Vec<u8>) {
        self.clone_into_vec(dst);
    }
}

#[cfg(test)]
mod tests {
    use std::borrow::Cow;

    use super::*;

    #[test]
    fn test_clone_into_vec() {
        let reference_sequence = b"CGTCYCGTAACACTAG";
        let substitution_matrix = SubstitutionMatrix::default();

        let features = [
            Feature::Bases {
                position: const { Position::new(2).unwrap() },
                bases: Cow::from(b"A"),
            },
            Feature::Scores {
                position: const { Position::new(2).unwrap() },
                quality_scores: Cow::from(&[0]),
            },
            Feature::ReadBase {
                position: const { Position::new(3).unwrap() },
                base: b'C',
                quality_score: 0,
            },
            Feature::Substitution {
                position: const { Position::new(4).unwrap() },
                code: 0b00,
            },
            Feature::Substitution {
                position: const { Position::new(5).unwrap() },
                code: 0b11,
            },
            Feature::Insertion {
                position: const { Position::new(6).unwrap() },
                bases: Cow::from(b"G"),
            },
            Feature::Deletion {
                position: const { Position::new(7).unwrap() },
                len: 1,
            },
            Feature::InsertBase {
                position: const { Position::new(7).unwrap() },
                base: b'A',
            },
            Feature::QualityScore {
                position: const { Position::new(7).unwrap() },
                quality_score: 0,
            },
            Feature::ReferenceSkip {
                position: const { Position::new(8).unwrap() },
                len: 1,
            },
            Feature::SoftClip {
                position: const { Position::new(8).unwrap() },
                bases: Cow::from(b"T"),
            },
            Feature::Padding {
                position: const { Position::new(9).unwrap() },
                len: 1,
            },
            Feature::HardClip {
                position: const { Position::new(9).unwrap() },
                len: 1,
            },
        ];

        let sequence = Sequence::new(
            Some(reference_sequence),
            &substitution_matrix,
            &features,
            Position::MIN,
            9,
        );

        let mut actual = Vec::new();
        sequence.clone_into_vec(&mut actual);
        assert_eq!(actual, b"CACATGATT");
    }

    // rgatk
    #[test]
    fn test_clone_into_vec_past_the_end_of_the_reference_sequence() {
        use sam::alignment::record::Sequence as _;

        let reference_sequence = b"ACGTACGT";
        let substitution_matrix = SubstitutionMatrix::default();

        let features = [
            Feature::Deletion {
                position: const { Position::new(3).unwrap() },
                len: 2,
            },
            Feature::Substitution {
                position: const { Position::new(4).unwrap() },
                code: 0b00,
            },
        ];

        for (features, read_length) in [(&[][..], 6), (&features[..], 5)] {
            let sequence = Sequence::new(
                Some(reference_sequence),
                &substitution_matrix,
                features,
                const { Position::new(5).unwrap() },
                read_length,
            );

            let mut actual = Vec::new();
            sequence.clone_into_vec(&mut actual);
            assert_eq!(actual, sequence.iter().collect::<Vec<_>>());
            assert_eq!(actual.len(), read_length);
            assert_eq!(actual.last(), Some(&b'N'));
        }
    }
}
