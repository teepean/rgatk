// Ported from GATK 4.6.2.0 EventMap.java, Event.java, AssemblyResultSet.java and BaseUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The allele rules port htsjdk 4.2.0 Allele.java and SimpleAllele.java (MIT).
//! Variation events of assembled haplotypes: GATK's `Event` (a biallelic variant in minimal
//! representation), `EventMap.fromHaplotype` (the events a haplotype's CIGAR spells against the
//! padded reference, with same-start events merged into compound events) and
//! `AssemblyResultSet.getVariationEvents` (every haplotype's events in a `TreeSet` ordered by
//! `HAPLOTYPE_EVENT_COMPARATOR`).
//!
//! Alleles are kept as their bases. htsjdk's `Allele.create` upper-cases the bases and accepts
//! only `ACGTN` in either case (`.`, `*` and symbolic alleles cannot arise from a haplotype whose
//! events pass `BaseUtils.isRegularBase`); anything else is GATK's `IllegalArgumentException`,
//! here [`HcError::Event`].

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::error::HcError;
use crate::haplotype::Haplotype;
use crate::reads::CigarOp;

fn err(msg: impl Into<String>) -> HcError {
    HcError::Event(msg.into())
}

/// `BaseUtils.isRegularBase`: `ACGT` in either case, and `*` (GATK's wildcard counts as `A`).
pub fn is_regular_base(b: u8) -> bool {
    matches!(
        b,
        b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'*'
    )
}

/// `BaseUtils.isAllRegularBases`.
pub fn is_all_regular_bases(bases: &[u8]) -> bool {
    bases.iter().all(|&b| is_regular_base(b))
}

/// htsjdk `Allele.create(bases, isRef)` for the base alleles events use: the bases upper-cased;
/// an error for an empty allele ("Null alleles are not supported") or a base other than `ACGTN`.
fn make_allele(bases: &[u8]) -> Result<Vec<u8>, HcError> {
    if bases.is_empty() {
        return Err(err("Null alleles are not supported"));
    }
    let up = bases.to_ascii_uppercase();
    if let Some(&b) = up
        .iter()
        .find(|b| !matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
    {
        return Err(if up.len() == 1 {
            err(format!("Illegal base [{}] seen in the allele", b as char))
        } else {
            err(format!(
                "Unexpected base in allele bases '{}'",
                String::from_utf8_lossy(&up)
            ))
        });
    }
    Ok(up)
}

/// GATK's `Event`: a biallelic variant on `contig` (an index; GATK's equality ignores it) from
/// `start` to `end` (1-based, inclusive), its alleles in minimal representation.
#[derive(Clone, Debug)]
pub struct Event {
    pub contig: usize,
    pub start: i32,
    pub end: i32,
    pub ref_allele: Vec<u8>,
    pub alt_allele: Vec<u8>,
    /// The `XC` variant attribute (`AssemblyBasedCallerUtils.EXT_COLLAPSED_TAG`, value `"1"`):
    /// set on the SNP and MNP events of a collapsed haplotype ([`Haplotype::collapsed`],
    /// EventMap.java:131-133). Not part of equality, as GATK's `Event.equals` ignores attributes.
    pub xc: bool,
}

impl Event {
    /// `new Event(contig, start, ref, alt)`: the alleles created (`Allele.create`) and put in
    /// minimal representation (a common suffix removed when both alleles are longer than one
    /// base); `end = start + |ref| - 1`.
    pub fn new(
        contig: usize,
        start: i32,
        ref_bases: &[u8],
        alt_bases: &[u8],
    ) -> Result<Self, HcError> {
        let r = make_allele(ref_bases)?;
        let a = make_allele(alt_bases)?;
        let (r, a) = minimal_representation(r, a)?;
        Ok(Event {
            contig,
            start,
            end: start + r.len() as i32 - 1,
            ref_allele: r,
            alt_allele: a,
            xc: false,
        })
    }

    /// `isSNP`.
    pub fn is_snp(&self) -> bool {
        self.ref_allele.len() == 1 && self.ref_allele.len() == self.alt_allele.len()
    }

    /// `isIndel` (event alleles are never symbolic).
    pub fn is_indel(&self) -> bool {
        self.ref_allele.len() != self.alt_allele.len()
    }

    /// `isSimpleInsertion`.
    pub fn is_simple_insertion(&self) -> bool {
        self.ref_allele.len() == 1 && self.alt_allele.len() > 1
    }

    /// `isSimpleDeletion`.
    pub fn is_simple_deletion(&self) -> bool {
        self.ref_allele.len() > 1 && self.alt_allele.len() == 1
    }

    /// `isMNP`.
    pub fn is_mnp(&self) -> bool {
        self.ref_allele.len() > 1 && self.ref_allele.len() == self.alt_allele.len()
    }
}

/// `Event.equals`: the start and both alleles (not the contig, not the attributes).
impl PartialEq for Event {
    fn eq(&self, other: &Self) -> bool {
        self.start == other.start
            && self.ref_allele == other.ref_allele
            && self.alt_allele == other.alt_allele
    }
}

impl Eq for Event {}

/// `Event.makeMinimalRepresentation`.
fn minimal_representation(r: Vec<u8>, a: Vec<u8>) -> Result<(Vec<u8>, Vec<u8>), HcError> {
    let different_last_base = r.last() != a.last();
    if r.len() == 1 || a.len() == 1 || different_last_base {
        return Ok((r, a));
    }
    if r == a {
        return Err(err("ref and alt alleles are identical"));
    }
    let min_len = r.len().min(a.len());
    let mut overlap = 0;
    while overlap < min_len && r[r.len() - 1 - overlap] == a[a.len() - 1 - overlap] {
        overlap += 1;
    }
    let new_r = make_allele(&r[..r.len() - overlap])?;
    let new_a = make_allele(&a[..a.len() - overlap])?;
    Ok((new_r, new_a))
}

/// `HAPLOTYPE_EVENT_COMPARATOR`: by start, then the reference allele's length, then the
/// alternate allele (`Allele.compareTo` between two non-reference alleles: the bases as signed
/// bytes, then the length).
pub fn haplotype_event_cmp(a: &Event, b: &Event) -> Ordering {
    a.start
        .cmp(&b.start)
        .then(a.ref_allele.len().cmp(&b.ref_allele.len()))
        .then_with(|| allele_bases_cmp(&a.alt_allele, &b.alt_allele))
}

/// `SimpleAllele.compareBases`.
fn allele_bases_cmp(a: &[u8], b: &[u8]) -> Ordering {
    for (&x, &y) in a.iter().zip(b) {
        let c = (x as i8).cmp(&(y as i8));
        if c != Ordering::Equal {
            return c;
        }
    }
    a.len().cmp(&b.len())
}

/// `EventMap.makeCompoundEvents(e1, e2)`: two events with the same start merged into one.
/// A SNP with an insertion appends the inserted bases to the SNP's alternate base; a SNP with
/// any other event takes the other's reference allele and the SNP's alternate; an insertion with
/// a deletion takes the deletion's reference and the insertion's alternate. Two SNPs, or two
/// non-SNP events that are not an insertion and a deletion, are GATK's
/// `IllegalArgumentException`.
pub fn make_compound_events(e1: &Event, e2: &Event) -> Result<Event, HcError> {
    if e1.start != e2.start {
        return Err(err("e1 and e2 must have the same start"));
    }
    if e1.is_snp() || e2.is_snp() {
        if e1.is_snp() && e2.is_snp() {
            return Err(err(
                "Trying to put two overlapping SNPs in one EventMap.  This could be a CIGAR bug.",
            ));
        }
        let (snp, indel) = if e1.is_snp() { (e1, e2) } else { (e2, e1) };
        if snp.ref_allele == indel.ref_allele {
            // SNP + insertion. Example: A -> G (e1) + A -> CT (e2) = A -> GT
            let mut alt = snp.alt_allele.clone();
            alt.extend_from_slice(&indel.alt_allele[1..]);
            Event::new(snp.contig, snp.start, &snp.ref_allele, &alt)
        } else {
            // SNP + deletion. Example:  A -> T + AC -> A = AC -> T
            Event::new(snp.contig, snp.start, &indel.ref_allele, &snp.alt_allele)
        }
    } else {
        // insertion + deletion.  Example: AC -> A + A -> AGT = AC -> AGT
        let ok = (e1.is_simple_deletion() && e2.is_simple_insertion())
            || (e1.is_simple_insertion() && e2.is_simple_deletion());
        if !ok {
            return Err(err(
                "Can only merge single insertion with deletion (or vice versa)",
            ));
        }
        let (insertion, deletion) = if e1.is_simple_insertion() {
            (e1, e2)
        } else {
            (e2, e1)
        };
        Event::new(
            e1.contig,
            e1.start,
            &deletion.ref_allele,
            &insertion.alt_allele,
        )
    }
}

/// GATK's `EventMap`: a haplotype's events keyed (and ordered) by start, one per start.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct EventMap {
    map: BTreeMap<i32, Event>,
}

impl EventMap {
    /// `new EventMap(events)`: each event added in order, a second event at a start merged with
    /// the first ([`make_compound_events`]).
    pub fn new(events: Vec<Event>) -> Result<Self, HcError> {
        let mut m = EventMap::default();
        for e in events {
            m.add_event(e)?;
        }
        Ok(m)
    }

    /// `addEvent`.
    fn add_event(&mut self, e: Event) -> Result<(), HcError> {
        match self.map.get_mut(&e.start) {
            Some(old) => *old = make_compound_events(old, &e)?,
            None => {
                self.map.insert(e.start, e);
            }
        }
        Ok(())
    }

    /// `getEvents`: in start order.
    pub fn events(&self) -> impl Iterator<Item = &Event> {
        self.map.values()
    }

    /// `getStartPositions`.
    pub fn start_positions(&self) -> impl Iterator<Item = i32> + '_ {
        self.map.keys().copied()
    }

    /// `getNumberOfEvents`.
    pub fn len(&self) -> usize {
        self.map.len()
    }

    pub fn is_empty(&self) -> bool {
        self.map.is_empty()
    }

    /// `getOverlappingEvents(loc)`: the events starting at or before `loc` and ending at or after
    /// it; at the start of an insertion, deletions ending at `loc` are left out.
    pub fn overlapping_events(&self, loc: i32) -> Vec<&Event> {
        let overlapping: Vec<&Event> = self
            .map
            .range(..=loc)
            .map(|(_, e)| e)
            .filter(|e| e.end >= loc)
            .collect();
        let has_insertion = overlapping.iter().any(|e| e.is_simple_insertion());
        overlapping
            .into_iter()
            .filter(|e| !(has_insertion && e.is_simple_deletion() && e.end == loc))
            .collect()
    }
}

/// `EventMap.fromHaplotype(haplotype, ref, refLoc, 0)`: the events of `h` against `full_ref`,
/// whose first base is at `ref_loc_start`, with phased substitutions never merged into MNPs
/// (`--max-mnp-distance` 0). The events' contig is that of `h`'s location (0 without one).
pub fn event_map_from_haplotype(
    h: &Haplotype,
    full_ref: &[u8],
    ref_loc_start: i32,
) -> Result<EventMap, HcError> {
    event_map_from_haplotype_with_mnp_distance(h, full_ref, ref_loc_start, 0)
}

/// `EventMap.fromHaplotype` with a `maxMnpDistance`: substitutions in one alignment block whose
/// offsets differ by at most `max_mnp_distance` from the previous one are merged into an MNP.
pub fn event_map_from_haplotype_with_mnp_distance(
    h: &Haplotype,
    full_ref: &[u8],
    ref_loc_start: i32,
    max_mnp_distance: i32,
) -> Result<EventMap, HcError> {
    EventMap::new(haplotype_events(
        h,
        full_ref,
        ref_loc_start,
        max_mnp_distance,
    )?)
}

/// `EventMap.getEvents`.
fn haplotype_events(
    h: &Haplotype,
    full_ref: &[u8],
    ref_loc_start: i32,
    max_mnp_distance: i32,
) -> Result<Vec<Event>, HcError> {
    if max_mnp_distance < 0 {
        return Err(err(format!(
            "maxMnpDistance may not be negative. {max_mnp_distance}"
        )));
    }
    if h.cigar.is_empty() {
        // GATK dereferences the null CIGAR
        return Err(err(
            "Cannot extract events from a haplotype without a cigar",
        ));
    }
    let contig = h.location.map_or(0, |l| l.0);
    let cigar = &h.cigar;
    let alignment = &h.bases;
    let mut ref_pos = h.alignment_start_hap_wrt_ref;
    if ref_pos < 0 {
        // Protection against SW failures
        return Ok(Vec::new());
    }
    let ref_at = |i: i32| -> Result<u8, HcError> {
        usize::try_from(i)
            .ok()
            .and_then(|i| full_ref.get(i).copied())
            .ok_or_else(|| {
                err(format!(
                    "reference index {i} out of bounds for length {}",
                    full_ref.len()
                ))
            })
    };
    let alt_at = |i: i32| -> Result<u8, HcError> {
        usize::try_from(i)
            .ok()
            .and_then(|i| alignment.get(i).copied())
            .ok_or_else(|| {
                err(format!(
                    "haplotype index {i} out of bounds for length {}",
                    alignment.len()
                ))
            })
    };
    let mut proposed = Vec::new();
    let mut alignment_pos: i32 = 0;
    let n = cigar.len();
    for (cigar_index, &(op, len)) in cigar.iter().enumerate() {
        let element_length = len as i32;
        match op {
            CigarOp::Insertion => {
                // forbid insertions at start of contig or not resolved within the haplotype
                if ref_pos > 0 && cigar_index > 0 && cigar_index < n - 1 {
                    let insertion_start = ref_loc_start + ref_pos - 1;
                    let ref_byte = ref_at(ref_pos - 1)?;
                    let mut insertion_bases = vec![ref_byte];
                    for i in alignment_pos..alignment_pos + element_length {
                        // Arrays.copyOfRange pads past the end with 0, which is not regular
                        insertion_bases.push(alt_at(i).unwrap_or(0));
                    }
                    if is_all_regular_bases(&insertion_bases) {
                        proposed.push(Event::new(
                            contig,
                            insertion_start,
                            &[ref_byte],
                            &insertion_bases,
                        )?);
                    }
                }
                alignment_pos += element_length;
            }
            CigarOp::SoftClip => alignment_pos += element_length,
            CigarOp::Deletion => {
                // forbid deletions at the beginning of a contig
                if ref_pos > 0 {
                    let deletion_bases: Vec<u8> = (ref_pos - 1..ref_pos + element_length)
                        .map(|i| ref_at(i).unwrap_or(0))
                        .collect();
                    let deletion_start = ref_loc_start + ref_pos - 1;
                    let ref_byte = ref_at(ref_pos - 1)?;
                    if is_regular_base(ref_byte) && is_all_regular_bases(&deletion_bases) {
                        proposed.push(Event::new(
                            contig,
                            deletion_start,
                            &deletion_bases,
                            &[ref_byte],
                        )?);
                    }
                }
                ref_pos += element_length;
            }
            CigarOp::Match | CigarOp::SequenceMatch | CigarOp::SequenceMismatch => {
                // a FIFO queue of substitutions
                let mut mismatch_offsets = std::collections::VecDeque::new();
                for offset in 0..element_length {
                    let ref_byte = ref_at(ref_pos + offset)?;
                    let alt_byte = alt_at(alignment_pos + offset)?;
                    if ref_byte != alt_byte
                        && is_regular_base(ref_byte)
                        && is_regular_base(alt_byte)
                    {
                        mismatch_offsets.push_back(offset);
                    }
                }
                while let Some(start) = mismatch_offsets.pop_front() {
                    let mut end = start;
                    while let Some(&next) = mismatch_offsets.front() {
                        if next - end > max_mnp_distance {
                            break;
                        }
                        end = next;
                        mismatch_offsets.pop_front();
                    }
                    let r = (ref_pos + start..=ref_pos + end)
                        .map(ref_at)
                        .collect::<Result<Vec<u8>, _>>()?;
                    let a = (alignment_pos + start..=alignment_pos + end)
                        .map(alt_at)
                        .collect::<Result<Vec<u8>, _>>()?;
                    let mut event = Event::new(contig, ref_loc_start + ref_pos + start, &r, &a)?;
                    if h.collapsed {
                        event.xc = true;
                    }
                    proposed.push(event);
                }
                ref_pos += element_length;
                alignment_pos += element_length;
            }
            other => {
                return Err(err(format!(
                    "Unsupported cigar operator created during SW alignment: {}",
                    crate::cigar::op_char(other)
                )));
            }
        }
    }
    Ok(proposed)
}

/// `AssemblyResultSet.getVariationEvents(0)` of a fresh result set: the event map of every
/// haplotype (in result-set order) against the padded reference, gathered into a `TreeSet`
/// ordered by [`haplotype_event_cmp`] (the first of two comparator-equal events is kept).
pub fn variation_events(set: &crate::assembler::AssemblyResultSet) -> Result<Vec<Event>, HcError> {
    let mut sorted: Vec<Event> = Vec::new();
    for h in &set.haplotypes {
        let map = event_map_from_haplotype(
            h,
            &set.full_reference_with_padding,
            set.padded_reference_loc.0,
        )?;
        for e in map.events() {
            if let Err(i) = sorted.binary_search_by(|x| haplotype_event_cmp(x, e)) {
                sorted.insert(i, e.clone());
            }
        }
    }
    Ok(sorted)
}
