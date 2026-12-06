// Ported from GATK 4.6.2.0 CigarBuilder.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! CIGAR plumbing: the [`Cigar`] type, operator predicates (htsjdk `CigarOperator`), the text
//! codec (htsjdk `TextCigarCodec` behaviour) and GATK's [`CigarBuilder`].

use crate::error::HcError;
use crate::reads::CigarOp;

/// A CIGAR as `(operator, length)` elements, in order.
pub type Cigar = Vec<(CigarOp, u32)>;

/// htsjdk `CigarOperator.consumesReadBases`.
pub fn consumes_read(op: CigarOp) -> bool {
    matches!(
        op,
        CigarOp::Match
            | CigarOp::Insertion
            | CigarOp::SoftClip
            | CigarOp::SequenceMatch
            | CigarOp::SequenceMismatch
    )
}

/// htsjdk `CigarOperator.consumesReferenceBases`.
pub fn consumes_reference(op: CigarOp) -> bool {
    matches!(
        op,
        CigarOp::Match
            | CigarOp::Deletion
            | CigarOp::Skip
            | CigarOp::SequenceMatch
            | CigarOp::SequenceMismatch
    )
}

/// htsjdk `CigarOperator.isClipping` (S or H).
pub fn is_clipping(op: CigarOp) -> bool {
    matches!(op, CigarOp::SoftClip | CigarOp::HardClip)
}

/// htsjdk `CigarOperator.isIndel` (I or D).
pub fn is_indel(op: CigarOp) -> bool {
    matches!(op, CigarOp::Insertion | CigarOp::Deletion)
}

/// htsjdk `CigarOperator.isAlignment` (M, = or X).
pub fn is_alignment(op: CigarOp) -> bool {
    matches!(
        op,
        CigarOp::Match | CigarOp::SequenceMatch | CigarOp::SequenceMismatch
    )
}

/// The SAM character of an operator.
pub fn op_char(op: CigarOp) -> char {
    match op {
        CigarOp::Match => 'M',
        CigarOp::Insertion => 'I',
        CigarOp::Deletion => 'D',
        CigarOp::Skip => 'N',
        CigarOp::SoftClip => 'S',
        CigarOp::HardClip => 'H',
        CigarOp::Pad => 'P',
        CigarOp::SequenceMatch => '=',
        CigarOp::SequenceMismatch => 'X',
    }
}

/// The operator of a SAM character.
pub fn op_from_char(c: char) -> Option<CigarOp> {
    Some(match c {
        'M' => CigarOp::Match,
        'I' => CigarOp::Insertion,
        'D' => CigarOp::Deletion,
        'N' => CigarOp::Skip,
        'S' => CigarOp::SoftClip,
        'H' => CigarOp::HardClip,
        'P' => CigarOp::Pad,
        '=' => CigarOp::SequenceMatch,
        'X' => CigarOp::SequenceMismatch,
        _ => return None,
    })
}

/// htsjdk `Cigar.toString` (`*` for an empty CIGAR).
pub fn cigar_string(c: &[(CigarOp, u32)]) -> String {
    if c.is_empty() {
        return "*".to_string();
    }
    c.iter()
        .map(|&(op, n)| format!("{n}{}", op_char(op)))
        .collect()
}

/// htsjdk `TextCigarCodec.decode`; `*` and the empty string decode to an empty CIGAR.
pub fn parse_cigar(s: &str) -> Result<Cigar, HcError> {
    let bad = || HcError::Cigar(format!("invalid CIGAR string: {s}"));
    if s.is_empty() || s == "*" {
        return Ok(Vec::new());
    }
    let mut out = Vec::new();
    let mut n: Option<u32> = None;
    for c in s.chars() {
        if let Some(d) = c.to_digit(10) {
            n = Some(
                n.unwrap_or(0)
                    .checked_mul(10)
                    .and_then(|v| v.checked_add(d))
                    .ok_or_else(bad)?,
            );
        } else {
            out.push((op_from_char(c).ok_or_else(bad)?, n.take().ok_or_else(bad)?));
        }
    }
    if n.is_some() {
        return Err(bad());
    }
    Ok(out)
}

/// htsjdk `Cigar.getReferenceLength`.
pub fn reference_length(c: &[(CigarOp, u32)]) -> i32 {
    c.iter()
        .filter(|&&(op, _)| consumes_reference(op))
        .map(|&(_, n)| n as i32)
        .sum()
}

/// htsjdk `Cigar.getReadLength` (soft clips count, hard clips do not).
pub fn read_length(c: &[(CigarOp, u32)]) -> i32 {
    c.iter()
        .filter(|&&(op, _)| consumes_read(op))
        .map(|&(_, n)| n as i32)
        .sum()
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Section {
    LeftHardClip,
    LeftSoftClip,
    Middle,
    RightSoftClip,
    RightHardClip,
}

/// What `CigarBuilder.Result` carries: the CIGAR and the deletion bases dropped from its ends.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CigarResult {
    pub cigar: Cigar,
    pub leading_deletion_bases_removed: i32,
    pub trailing_deletion_bases_removed: i32,
}

/// GATK `CigarBuilder`: merges consecutive identical operators, drops leading and trailing
/// deletions (unless built with `remove_deletions_at_ends == false`), shifts deletions left of
/// adjacent insertions and validates the clip structure. Every GATK `IllegalStateException`
/// becomes `HcError::Cigar`.
#[derive(Clone, Debug)]
pub struct CigarBuilder {
    elements: Cigar,
    last_operator: Option<CigarOp>,
    section: Section,
    remove_deletions_at_ends: bool,
    leading_deletion_bases_removed: i32,
    trailing_deletion_bases_removed: i32,
    trailing_deletion_bases_removed_in_make: i32,
}

impl Default for CigarBuilder {
    fn default() -> Self {
        Self::new(true)
    }
}

impl CigarBuilder {
    pub fn new(remove_deletions_at_ends: bool) -> Self {
        CigarBuilder {
            elements: Vec::new(),
            last_operator: None,
            section: Section::LeftHardClip,
            remove_deletions_at_ends,
            leading_deletion_bases_removed: 0,
            trailing_deletion_bases_removed: 0,
            trailing_deletion_bases_removed_in_make: 0,
        }
    }

    fn last_two_elements_were_deletion_and_insertion(&self) -> bool {
        self.last_operator == Some(CigarOp::Insertion)
            && self.elements.len() > 1
            && self.elements[self.elements.len() - 2].0 == CigarOp::Deletion
    }

    pub fn add(&mut self, element: (CigarOp, u32)) -> Result<&mut Self, HcError> {
        let (operator, length) = element;
        if length == 0 {
            return Ok(self);
        }
        let rm = self.remove_deletions_at_ends;

        // skip a deletion after clipping, ie at the beginning of the read; also one that
        // follows a leading insertion
        if rm && operator == CigarOp::Deletion {
            match self.last_operator {
                None => {
                    self.leading_deletion_bases_removed += length as i32;
                    return Ok(self);
                }
                Some(last) if is_clipping(last) => {
                    self.leading_deletion_bases_removed += length as i32;
                    return Ok(self);
                }
                Some(CigarOp::Insertion)
                    if self.elements.len() == 1
                        || is_clipping(self.elements[self.elements.len() - 2].0) =>
                {
                    self.leading_deletion_bases_removed += length as i32;
                    return Ok(self);
                }
                _ => {}
            }
        }

        self.advance_section_and_validate_cigar_order(operator)?;

        if Some(operator) == self.last_operator {
            let n = self.elements.len() - 1;
            self.elements[n].1 += length;
        } else if let Some(last) = self.last_operator {
            let size = self.elements.len();
            if is_clipping(operator) {
                // just started clipping on the right and the last operator was a deletion:
                // remove it; likewise a deletion followed by an insertion
                if rm && !consumes_read(last) && !is_clipping(last) {
                    self.trailing_deletion_bases_removed += self.elements[size - 1].1 as i32;
                    self.elements[size - 1] = element;
                    self.last_operator = Some(operator);
                } else if rm && self.last_two_elements_were_deletion_and_insertion() {
                    self.trailing_deletion_bases_removed += self.elements[size - 2].1 as i32;
                    self.elements[size - 2] = self.elements[size - 1];
                    self.elements[size - 1] = element;
                } else {
                    self.elements.push(element);
                    self.last_operator = Some(operator);
                }
            } else if operator == CigarOp::Deletion && last == CigarOp::Insertion {
                // shift deletions to the left of the insertion, merging into a deletion before it
                if size > 1 && self.elements[size - 2].0 == CigarOp::Deletion {
                    self.elements[size - 2].1 += length;
                } else {
                    self.elements.insert(size - 1, element);
                }
            } else {
                self.elements.push(element);
                self.last_operator = Some(operator);
            }
        } else {
            self.elements.push(element);
            self.last_operator = Some(operator);
        }
        Ok(self)
    }

    pub fn add_all<I: IntoIterator<Item = (CigarOp, u32)>>(
        &mut self,
        elements: I,
    ) -> Result<&mut Self, HcError> {
        for e in elements {
            self.add(e)?;
        }
        Ok(self)
    }

    /// `make(allowEmpty)`; removes a trailing deletion from the builder's own state, as GATK.
    pub fn make_allow_empty(&mut self, allow_empty: bool) -> Result<Cigar, HcError> {
        if self.section == Section::LeftSoftClip
            && self.elements.first().map(|e| e.0) == Some(CigarOp::SoftClip)
        {
            return Err(HcError::Cigar("cigar is completely soft-clipped".into()));
        }
        self.trailing_deletion_bases_removed_in_make = 0;
        if self.remove_deletions_at_ends && self.last_operator == Some(CigarOp::Deletion) {
            self.trailing_deletion_bases_removed_in_make =
                self.elements[self.elements.len() - 1].1 as i32;
            self.elements.pop();
        } else if self.remove_deletions_at_ends
            && self.last_two_elements_were_deletion_and_insertion()
        {
            self.trailing_deletion_bases_removed_in_make =
                self.elements[self.elements.len() - 2].1 as i32;
            let n = self.elements.len();
            self.elements.remove(n - 2);
        }
        if !allow_empty && self.elements.is_empty() {
            return Err(HcError::Cigar(
                "No cigar elements left after removing leading and trailing deletions.".into(),
            ));
        }
        Ok(self.elements.clone())
    }

    /// `make()`.
    pub fn make(&mut self) -> Result<Cigar, HcError> {
        self.make_allow_empty(false)
    }

    fn advance_section_and_validate_cigar_order(&mut self, op: CigarOp) -> Result<(), HcError> {
        let s = self.section;
        if op == CigarOp::HardClip {
            if matches!(
                s,
                Section::LeftSoftClip | Section::Middle | Section::RightSoftClip
            ) {
                self.section = Section::RightHardClip;
            }
        } else if op == CigarOp::SoftClip {
            if s == Section::RightHardClip {
                return Err(HcError::Cigar(
                    "cigar has already reached its right hard clip".into(),
                ));
            }
            if s == Section::LeftHardClip {
                self.section = Section::LeftSoftClip;
            } else if s == Section::Middle {
                self.section = Section::RightSoftClip;
            }
        } else {
            if matches!(s, Section::RightSoftClip | Section::RightHardClip) {
                return Err(HcError::Cigar(
                    "cigar has already reached right clip".into(),
                ));
            }
            if matches!(s, Section::LeftHardClip | Section::LeftSoftClip) {
                self.section = Section::Middle;
            }
        }
        Ok(())
    }

    pub fn leading_deletion_bases_removed(&self) -> i32 {
        self.leading_deletion_bases_removed
    }

    pub fn trailing_deletion_bases_removed(&self) -> i32 {
        self.trailing_deletion_bases_removed + self.trailing_deletion_bases_removed_in_make
    }

    /// `makeAndRecordDeletionsRemovedResult`.
    pub fn make_and_record_deletions_removed_result(&mut self) -> Result<CigarResult, HcError> {
        let cigar = self.make()?;
        Ok(CigarResult {
            cigar,
            leading_deletion_bases_removed: self.leading_deletion_bases_removed(),
            trailing_deletion_bases_removed: self.trailing_deletion_bases_removed(),
        })
    }
}
