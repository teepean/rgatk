// Ported from GATK 4.6.2.0 Haplotype.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `Haplotype`: bases, the reference flag, the CIGAR against the padded reference
//! haplotype, the offset into the reference array, the genome location and the k-best score.
//!
//! Equality is GATK's `equals` (the uniqueness value, the reference flag and the bases; the
//! uniqueness value is always 0 outside flow mode's uncollapse) and hashing GATK's `hashCode` (the
//! bases), so a `HashSet<Haplotype>` or the assembler's `LinkedHashSet` behave as GATK's. Equal
//! haplotypes have equal bases, so equal haplotypes hash alike. Not ported: the event map
//! (`crate::events` keeps events beside the haplotypes).

use std::cmp::Ordering;
use std::hash::{Hash, Hasher};

use crate::cigar::{read_length, Cigar, CigarBuilder};
use crate::error::HcError;

/// A haplotype (`htsjdk` `Allele` bases plus GATK's alignment state).
#[derive(Clone, Debug)]
pub struct Haplotype {
    pub bases: Vec<u8>,
    pub is_ref: bool,
    /// The CIGAR against the reference haplotype; empty until set (GATK's `null`).
    pub cigar: Cigar,
    /// `alignmentStartHapwrtRef`: the offset of the reference haplotype within the padded
    /// reference array (`fullReferenceWithPadding`), not a genome position.
    pub alignment_start_hap_wrt_ref: i32,
    /// `genomeLocation` as (contig index, 1-based start, end).
    pub location: Option<(usize, i32, i32)>,
    /// The k-best path score; `NaN` unless set.
    pub score: f64,
    /// `uniquenessValue`: tells apart haplotypes of the same bases and reference flag (flow
    /// mode's uncollapse sets it to the haplotype's index; 0 otherwise). Part of equality, not of
    /// the hash.
    pub uniqueness: i32,
    /// `isCollapsed`: flow mode's uncollapse filled a homopolymer back in; the haplotype's SNP
    /// and MNP events then carry `XC` ([`crate::events::Event::xc`]). Not part of equality.
    pub collapsed: bool,
}

impl Haplotype {
    /// `new Haplotype(bases, isRef)`.
    pub fn new(bases: &[u8], is_ref: bool) -> Self {
        Haplotype {
            bases: bases.to_vec(),
            is_ref,
            cigar: Cigar::new(),
            alignment_start_hap_wrt_ref: 0,
            location: None,
            score: f64::NAN,
            uniqueness: 0,
            collapsed: false,
        }
    }

    /// `length()`.
    pub fn len(&self) -> usize {
        self.bases.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    /// `isNonReference()`.
    pub fn is_non_reference(&self) -> bool {
        !self.is_ref
    }

    /// `setCigar`: the CIGAR consolidated by `new CigarBuilder(false)` (adjacent equal operators
    /// merged, end deletions kept); `HcError::Cigar` (GATK's `IllegalArgumentException`) when its
    /// read length is not the haplotype's length, or when the builder rejects it.
    pub fn set_cigar(&mut self, cigar: &[(crate::reads::CigarOp, u32)]) -> Result<(), HcError> {
        let mut builder = CigarBuilder::new(false);
        builder.add_all(cigar.iter().copied())?;
        let made = builder.make()?;
        if read_length(&made) != self.len() as i32 {
            return Err(HcError::Cigar(format!(
                "Read length {} not equal to the read length of the cigar {} {}",
                self.len(),
                read_length(cigar),
                crate::cigar::cigar_string(&made)
            )));
        }
        self.cigar = made;
        Ok(())
    }

    /// `hashCode()` = `Arrays.hashCode(getBases())` over Java's signed bytes; the `HC` tag of
    /// the bamout haplotype records.
    pub fn java_hash_code(&self) -> i32 {
        self.bases.iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(i32::from(b as i8))
        })
    }

    /// `insertAllele(refAllele, altAllele, insertLocation)` (Haplotype.java:258-292): a new
    /// non-reference haplotype with `alt_allele` in place of the `ref_allele` bases at genome
    /// position `ref_start`, found through the CIGAR from the location's start
    /// (`ReadUtils.getReadIndexForReferenceCoordinate`). A deletion starting one base before the
    /// haplotype drops its first `|ref| - |alt|` bases instead. `Ok(None)` (GATK's `null`) when the
    /// position is outside the haplotype or inside a deletion, or the reference allele would run
    /// past the end. GATK's exceptions are `HcError::Flow` with their text: no location or no
    /// CIGAR (`NullPointerException`), and a result without bases (`new Haplotype(new byte[0])`,
    /// "Null alleles are not supported").
    pub fn insert_allele(
        &self,
        ref_allele: &[u8],
        alt_allele: &[u8],
        ref_start: i32,
    ) -> Result<Option<Haplotype>, HcError> {
        let npe = || HcError::Flow("java.lang.NullPointerException".into());
        let start = self.location.map(|(_, s, _)| s).ok_or_else(npe)?;
        let my_bases = &self.bases;
        // the zeroth-base deletion: the common base is outside the haplotype
        if ref_allele.len() > alt_allele.len() && ref_start == start - 1 {
            let del_size = ref_allele.len() - alt_allele.len();
            if del_size > my_bases.len() {
                return Ok(None);
            }
            return Self::new_non_ref(&my_bases[del_size..]).map(Some);
        }
        if self.cigar.is_empty() {
            return Err(npe());
        }
        let Some((index, op)) =
            crate::read_order::read_index_for_reference_coordinate(start, &self.cigar, ref_start)
        else {
            return Ok(None);
        };
        if !crate::cigar::consumes_read(op) {
            return Ok(None);
        }
        let index = index as usize;
        if index + ref_allele.len() > my_bases.len() {
            return Ok(None);
        }
        let mut bases = Vec::with_capacity(my_bases.len() + alt_allele.len());
        bases.extend_from_slice(&my_bases[..index]);
        bases.extend_from_slice(alt_allele);
        bases.extend_from_slice(&my_bases[index + ref_allele.len()..]);
        Self::new_non_ref(&bases).map(Some)
    }

    /// `new Haplotype(bases)`: htsjdk's `Allele` refuses no bases.
    fn new_non_ref(bases: &[u8]) -> Result<Haplotype, HcError> {
        if bases.is_empty() {
            return Err(HcError::Flow(
                "java.lang.IllegalArgumentException: Null alleles are not supported".into(),
            ));
        }
        Ok(Haplotype::new(bases, false))
    }

    /// `SIZE_AND_BASE_ORDER`: by length, then by the base string (`String.compareTo`, the
    /// bytes as unsigned for ASCII bases).
    pub fn size_and_base_cmp(a: &Haplotype, b: &Haplotype) -> Ordering {
        a.bases
            .len()
            .cmp(&b.bases.len())
            .then_with(|| a.bases.cmp(&b.bases))
    }
}

/// `equals`: same uniqueness value, reference flag and bases.
impl PartialEq for Haplotype {
    fn eq(&self, other: &Self) -> bool {
        self.uniqueness == other.uniqueness
            && self.is_ref == other.is_ref
            && self.bases == other.bases
    }
}

impl Eq for Haplotype {}

/// `hashCode`: the bases only (consistent with [`PartialEq`], whose equal haplotypes have equal
/// bases).
impl Hash for Haplotype {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.bases.hash(state);
    }
}

impl Haplotype {
    /// `trim(loc, ignoreRefState)`: the haplotype cut down to exactly the reference interval
    /// `start..=end` (which `location` must contain): the bases covering it, the CIGAR trimmed
    /// by reference with a leading or trailing insertion removed (end deletions kept), the
    /// location set to the interval, the offset moved by the trimmed reference bases, the score
    /// kept. `None` when the interval starts or ends inside a deletion, or nothing but an
    /// insertion would be left. `ignore_ref_state` makes the result non-reference.
    ///
    /// GATK's `IllegalArgumentException`s (no location, an interval not inside it, no CIGAR)
    /// are `HcError::Assembly`; CIGAR failures are `HcError::Cigar`.
    pub fn trim(
        &self,
        start: i32,
        end: i32,
        ignore_ref_state: bool,
    ) -> Result<Option<Haplotype>, HcError> {
        let Some((contig, loc_start, loc_end)) = self.location else {
            return Err(HcError::Assembly(
                "Cannot trim a Haplotype without containing GenomeLoc".into(),
            ));
        };
        if !(start >= loc_start && end <= loc_end) {
            return Err(HcError::Assembly(format!(
                "Can only trim a Haplotype to a containing span.  My loc is {loc_start}-{loc_end} \
                 but wanted trim to {start}-{end}"
            )));
        }
        if self.cigar.is_empty() {
            return Err(HcError::Assembly(
                "Cannot trim haplotype without a cigar".into(),
            ));
        }
        let new_start = start - loc_start;
        let new_stop = new_start + end - start;
        // None if the bases covering the interval start or end in a deletion
        let new_bases = crate::cigar_utils::get_bases_covering_ref_interval(
            new_start,
            new_stop,
            &self.bases,
            0,
            &self.cigar,
        )?;
        let Some(new_bases) = new_bases.filter(|b| !b.is_empty()) else {
            return Ok(None);
        };
        // trimCigarByReference keeps leading and trailing insertions, while the bases above
        // leave them out: drop them from the CIGAR (end deletions stay, for the coordinates)
        let new_cigar =
            crate::cigar_utils::trim_cigar_by_reference(&self.cigar, new_start, new_stop)?.cigar;
        let (Some(&(first, _)), Some(&(last, _))) = (new_cigar.first(), new_cigar.last()) else {
            return Err(HcError::Assembly(
                "trimming left an empty haplotype cigar".into(),
            ));
        };
        let leading_insertion = !crate::cigar::consumes_reference(first);
        let trailing_insertion = !crate::cigar::consumes_reference(last);
        let first_keep = usize::from(leading_insertion);
        let last_keep_exclusive = new_cigar.len() - usize::from(trailing_insertion);
        if last_keep_exclusive <= first_keep {
            // the entire cigar is an insertion
            return Ok(None);
        }
        let trimmed_cigar = if !(leading_insertion || trailing_insertion) {
            new_cigar
        } else {
            let mut builder = CigarBuilder::new(false);
            builder.add_all(new_cigar[first_keep..last_keep_exclusive].iter().copied())?;
            builder.make()?
        };
        let mut ret = Haplotype::new(&new_bases, !ignore_ref_state && self.is_ref);
        ret.set_cigar(&trimmed_cigar)?;
        ret.location = Some((contig, start, end));
        ret.score = self.score;
        ret.alignment_start_hap_wrt_ref = new_start + self.alignment_start_hap_wrt_ref;
        Ok(Some(ret))
    }
}
