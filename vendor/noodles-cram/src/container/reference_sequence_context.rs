use std::{cmp, io};

use noodles_core::Position;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Context {
    reference_sequence_id: usize,
    alignment_start: Position,
    alignment_end: Position,
    // rgatk: the stored span, which may be 0 (a container or slice whose records all have a
    // zero-length alignment, e.g. samtools' `xx#minimal.sam`); htsjdk accepts it
    // (AlignmentContext.java:125-127 checks only the start of a single-reference context).
    alignment_span: usize,
}

impl Context {
    fn new(
        reference_sequence_id: usize,
        alignment_start: Position,
        alignment_end: Position,
    ) -> Self {
        Self {
            reference_sequence_id,
            alignment_start,
            alignment_end,
            // rgatk
            alignment_span: usize::from(alignment_end) - usize::from(alignment_start) + 1,
        }
    }

    // rgatk: a context of span 0 (`alignment_end` = `alignment_start`).
    fn empty(reference_sequence_id: usize, alignment_start: Position) -> Self {
        Self {
            reference_sequence_id,
            alignment_start,
            alignment_end: alignment_start,
            alignment_span: 0,
        }
    }

    pub fn reference_sequence_id(&self) -> usize {
        self.reference_sequence_id
    }

    pub fn alignment_start(&self) -> Position {
        self.alignment_start
    }

    // rgatk: the stored span (was `alignment_end - alignment_start + 1`, which cannot be 0).
    pub fn alignment_span(&self) -> usize {
        self.alignment_span
    }

    pub fn alignment_end(&self) -> Position {
        self.alignment_end
    }
}

// rgatk: the docs below are new; the enum is public in rgatk's copy (see `container.rs`).
/// The reference sequence context of a container or slice.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ReferenceSequenceContext {
    /// Records on one reference sequence.
    Some(Context),
    /// Unmapped records.
    #[default]
    None,
    /// Records on more than one reference sequence.
    Many,
}

impl ReferenceSequenceContext {
    /// A context on one reference sequence.
    pub fn some(
        reference_sequence_id: usize,
        alignment_start: Position,
        alignment_end: Position,
    ) -> Self {
        Self::Some(Context::new(
            reference_sequence_id,
            alignment_start,
            alignment_end,
        ))
    }

    /// Returns whether this is a multi-reference context.
    pub fn is_many(&self) -> bool {
        matches!(self, Self::Many)
    }

    /// Widens the context to include a record.
    pub fn update(
        &mut self,
        reference_sequence_id: Option<usize>,
        alignment_start: Option<Position>,
        alignment_end: Option<Position>,
    ) {
        *self = match (*self, reference_sequence_id, alignment_start, alignment_end) {
            (Self::Some(context), Some(record_id), Some(record_start), Some(record_end)) => {
                if record_id == context.reference_sequence_id() {
                    let start = cmp::min(record_start, context.alignment_start());
                    let end = cmp::max(record_end, context.alignment_end());
                    Self::some(record_id, start, end)
                } else {
                    Self::Many
                }
            }
            (Self::Some(..), ..) => Self::Many,
            (Self::None, Some(_), ..) => Self::Many,
            (Self::None, None, ..) => Self::None,
            (Self::Many, ..) => Self::Many,
        }
    }
}

impl TryFrom<(i32, i32, i32)> for ReferenceSequenceContext {
    type Error = io::Error;

    fn try_from(
        (raw_reference_sequence_id, raw_alignment_start, raw_alignment_span): (i32, i32, i32),
    ) -> Result<Self, Self::Error> {
        const UNMAPPED: i32 = -1;
        const MULTIREF: i32 = -2;

        match raw_reference_sequence_id {
            UNMAPPED => Ok(Self::None),
            MULTIREF => Ok(Self::Many),
            _ => {
                let reference_sequence_id = usize::try_from(raw_reference_sequence_id)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

                let alignment_start = usize::try_from(raw_alignment_start)
                    .and_then(Position::try_from)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

                // rgatk: span 0 is accepted (was `NonZero::try_from`, failing with "number
                // would be zero for non-zero type"); samtools writes it for a container or slice
                // whose records all have a zero-length alignment, and htsjdk reads it.
                let alignment_span = usize::try_from(raw_alignment_span)
                    .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;

                if alignment_span == 0 {
                    return Ok(Self::Some(Context::empty(
                        reference_sequence_id,
                        alignment_start,
                    )));
                }

                let alignment_end = alignment_start
                    // SAFETY: `alignment_span > 0`.
                    .checked_add(alignment_span - 1)
                    .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidData))?;

                Ok(Self::some(
                    reference_sequence_id,
                    alignment_start,
                    alignment_end,
                ))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_alignment_span() -> Result<(), noodles_core::position::TryFromIntError> {
        let context = Context::new(0, Position::try_from(8)?, Position::try_from(13)?);
        assert_eq!(context.alignment_span(), 6);
        Ok(())
    }

    #[test]
    fn test_update() -> Result<(), noodles_core::position::TryFromIntError> {
        let mut context =
            ReferenceSequenceContext::some(0, Position::try_from(8)?, Position::try_from(13)?);
        context.update(Some(0), Position::new(5), Position::new(21));
        assert_eq!(
            context,
            ReferenceSequenceContext::some(0, Position::try_from(5)?, Position::try_from(21)?)
        );

        let mut context =
            ReferenceSequenceContext::some(0, Position::try_from(8)?, Position::try_from(13)?);
        context.update(None, None, None);
        assert_eq!(context, ReferenceSequenceContext::Many);

        let mut context = ReferenceSequenceContext::None;
        context.update(Some(0), Some(Position::MIN), Some(Position::MIN));
        assert_eq!(context, ReferenceSequenceContext::Many);

        let mut context = ReferenceSequenceContext::None;
        context.update(None, None, None);
        assert_eq!(context, ReferenceSequenceContext::None);

        let mut context = ReferenceSequenceContext::Many;
        context.update(Some(0), Some(Position::MIN), Some(Position::MIN));
        assert_eq!(context, ReferenceSequenceContext::Many);

        let mut context = ReferenceSequenceContext::Many;
        context.update(None, None, None);
        assert_eq!(context, ReferenceSequenceContext::Many);

        Ok(())
    }

    #[test]
    fn test_try_from_i32_i32_i32_for_reference_sequence_context()
    -> Result<(), Box<dyn std::error::Error>> {
        assert_eq!(
            ReferenceSequenceContext::try_from((0, 5, 8))?,
            ReferenceSequenceContext::some(0, Position::try_from(5)?, Position::try_from(12)?)
        );

        assert_eq!(
            ReferenceSequenceContext::try_from((-1, 0, 0))?,
            ReferenceSequenceContext::None
        );

        assert_eq!(
            ReferenceSequenceContext::try_from((-2, 0, 0))?,
            ReferenceSequenceContext::Many
        );

        // rgatk: span 0 is valid; the end is the start.
        let ReferenceSequenceContext::Some(context) =
            ReferenceSequenceContext::try_from((1, 4, 0))?
        else {
            panic!("expected a context");
        };
        assert_eq!(context.reference_sequence_id(), 1);
        assert_eq!(context.alignment_start(), Position::try_from(4)?);
        assert_eq!(context.alignment_end(), Position::try_from(4)?);
        assert_eq!(context.alignment_span(), 0);

        for triplet in [
            (-3, 0, 0), // invalid reference sequence ID
            (0, -1, 1), // invalid alignment start
            (0, 0, 1),  // invalid alignment start
            (0, 1, -1), // invalid alignment span
        ] {
            assert!(matches!(
                ReferenceSequenceContext::try_from(triplet),
                Err(e) if e.kind() == io::ErrorKind::InvalidData
            ));
        }

        Ok(())
    }
}
