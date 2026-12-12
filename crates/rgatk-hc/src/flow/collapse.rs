// Ported from GATK 4.6.2.0 LongHomopolymerHaplotypeCollapsingEngine.java,
// AssemblyBasedCallerUtils.java (assembleReads' collapse threshold), HaplotypeCallerEngine.java
// (possiblyUncollapseHaplotypesInReadLikelihoods), AlleleFiltering.java (findReferenceHaplotype)
// and AlleleLikelihoods.java (changeAlleles) (Copyright Broad Institute, Inc.; Apache License 2.0,
// see LICENSE-APACHE-2.0 and NOTICE). The reverse complement ports htsjdk 4.2.0 SequenceUtil.java
// (MIT). Changes: translated to Rust by rgatk contributors, 2026.

//! Flow mode's long-homopolymer collapsing engine: whether it exists for a region, and what it
//! does after the likelihoods.
//!
//! `assembleReads` (AssemblyBasedCallerUtils.java:366-377) takes the collapse size from the
//! header under the mode (`--flow-assembly-collapse-hmer-size -1`: the largest `mc` of the read
//! groups, [`collapse_hmer_size`](super::read_group::collapse_hmer_size)), and builds the engine
//! only when that size is above 0 and the reference over the region's padded span has a run of
//! more than that many equal bases. Assembly itself is not collapsed in 4.6.2.0: the engine acts
//! after the likelihoods ([`uncollapse_haplotypes`], `possiblyUncollapseHaplotypesInReadLikelihoods`,
//! HaplotypeCallerEngine.java:1046-1061): a deletion against the reference inside or next to a
//! homopolymer the haplotype carries at full flow length is filled back in, haplotypes that become
//! equal are merged, and their likelihoods marginalised (per read, the best).
//!
//! The engine runs with `partialMode` false (`--flow-assembly-collapse-partial-mode` is not set by
//! the mode) and `NEW_SW_PARAMETERS` (`getHaplotypeToReferenceSWParameters()` at its defaults).

use crate::cigar::{consumes_read, consumes_reference};
use crate::error::HcError;
use crate::haplotype::Haplotype;
use crate::likelihoods::{AlleleLikelihoods, ReferenceFlag};
use crate::reads::CigarOp;
use crate::sw::{self, SwOverhang, NEW_SW_PARAMETERS};

/// `AssemblyBasedCallerUtils.EXT_COLLAPSED_TAG`: the INFO key of a call made from an event of a
/// collapsed haplotype (its value is always `"1"`).
pub const EXT_COLLAPSED_TAG: &str = "XC";

/// `LongHomopolymerHaplotypeCollapsingEngine.needsCollapsing(bases, hmerSizeThreshold)`
/// (LongHomopolymerHaplotypeCollapsingEngine.java:102-131): true once a base equals the one
/// before it for the `t`-th time in a row, that is, for a run of at least `t + 1` equal bases.
/// The scan starts from the base 0, as GATK's does.
pub fn needs_collapsing(bases: &[u8], t: i32) -> bool {
    let mut last_base = 0u8;
    let mut base_same_count = 0i32;
    for &base in bases {
        if base == last_base {
            base_same_count += 1;
            if base_same_count >= t {
                return true;
            }
        } else {
            last_base = base;
            base_same_count = 0;
        }
    }
    false
}

/// What `uncollapseByRef` gives (`UncollapseResult`): the haplotype's bases with deletions in long
/// homopolymers filled back in, the alignment's offset, and whether anything was filled in.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Uncollapsed {
    pub bases: Vec<u8>,
    pub offset: i32,
    pub collapsed: bool,
}

/// htsjdk `SequenceUtil.complement`: `ACGT` in either case to its complement, anything else as is.
fn complement(b: u8) -> u8 {
    match b {
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

/// htsjdk `SequenceUtil.reverseComplement(byte[])`.
pub(crate) fn reverse_complement(bases: &[u8]) -> Vec<u8> {
    bases.iter().rev().map(|&b| complement(b)).collect()
}

/// `sameBase(bases, ofs, base, length)`: `bases[ofs, ofs + length)` all `base`; false when the
/// window runs past the end, and (GATK's caught `ArrayIndexOutOfBoundsException`) when it starts
/// below 0 and is not empty.
fn same_base(bases: &[u8], ofs: i64, base: u8, length: i64) -> bool {
    if ofs + length > bases.len() as i64 {
        return false;
    }
    if length <= 0 {
        // the while loop does not run (a negative length would count down forever in Java;
        // never asked: the length is the threshold, above 0)
        return length == 0;
    }
    if ofs < 0 {
        return false;
    }
    bases[ofs as usize..(ofs + length) as usize]
        .iter()
        .all(|&b| b == base)
}

/// `onHomoPolymer(bases, ofs, base, t)` of an engine of threshold `t`
/// (LongHomopolymerHaplotypeCollapsingEngine.java:419-445): some window of `t` bases starting at
/// `ofs + tick`, `tick` in `[0, t)`, is all `base` ([`same_base`]).
pub fn on_homopolymer(reference: &[u8], ofs: i32, base: u8, t: i32) -> bool {
    (0..t).any(|tick| {
        same_base(
            reference,
            i64::from(ofs) + i64::from(tick),
            base,
            i64::from(t),
        )
    })
}

fn flow_err(msg: impl Into<String>) -> HcError {
    HcError::Flow(msg.into())
}

/// `ref[i]`, or GATK's `ArrayIndexOutOfBoundsException` (never seen: a deletion lies inside the
/// reference).
fn byte_at(bases: &[u8], i: i32) -> Result<u8, HcError> {
    usize::try_from(i)
        .ok()
        .and_then(|i| bases.get(i).copied())
        .ok_or_else(|| {
            flow_err(format!(
                "java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}",
                bases.len()
            ))
        })
}

/// `uncollapseByRef(bases, ref, rev)` of an engine of threshold `t` without partial mode
/// (LongHomopolymerHaplotypeCollapsingEngine.java:315-417): with `rev`, both reverse-complemented
/// first; `bases` aligned to `reference` (Smith-Waterman, `NEW_SW_PARAMETERS`, INDEL overhangs);
/// then the CIGAR walked, the bases of every element that consumes them copied, and a deletion
/// filled back in, with its length of one base, when the up to `t` haplotype bases right after or
/// right before it hold a run of `t` equal bases ([`needs_collapsing`] at `t - 1`) and the
/// reference has a homopolymer of `t` of the base at the deletion's start just before it
/// ([`on_homopolymer`] from `refOfs - t`), else of the base at its end just after it. With `rev`
/// the result is reverse-complemented back. Smith-Waterman's errors are returned.
pub fn uncollapse_by_ref(
    bases: &[u8],
    reference: &[u8],
    t: i32,
    rev: bool,
) -> Result<Uncollapsed, HcError> {
    let (bases, reference) = if rev {
        (reverse_complement(bases), reverse_complement(reference))
    } else {
        (bases.to_vec(), reference.to_vec())
    };
    let alignment = sw::align(&reference, &bases, &NEW_SW_PARAMETERS, SwOverhang::Indel)?;
    let deleted: usize = alignment
        .cigar
        .iter()
        .filter(|(op, _)| *op == CigarOp::Deletion)
        .map(|&(_, l)| l as usize)
        .sum();
    let mut result: Vec<u8> = Vec::with_capacity(bases.len() + deleted);
    let mut collapsed = false;
    let mut bases_ofs = alignment.offset;
    let mut ref_ofs: i32 = 0;
    for &(op, len) in &alignment.cigar {
        let len_i = len as i32;
        if op != CigarOp::Deletion {
            if consumes_read(op) {
                let from = usize::try_from(bases_ofs).ok();
                let slice = from.and_then(|f| bases.get(f..f + len as usize));
                let Some(slice) = slice else {
                    return Err(flow_err(format!(
                        "java.lang.ArrayIndexOutOfBoundsException: arraycopy: last source index {} \
                         out of bounds for byte[{}]",
                        bases_ofs + len_i,
                        bases.len()
                    )));
                };
                result.extend_from_slice(slice);
                bases_ofs += len_i;
            }
        } else {
            // check whether the incoming bases contain a homopolymer
            let n = bases.len() as i64;
            let ofs = i64::from(bases_ofs);
            let fwd_end = (ofs + i64::from(t)).min(n);
            let bck_start = (ofs - i64::from(t)).max(0);
            let fwd_slice = &bases[ofs as usize..fwd_end.max(ofs) as usize];
            let bck_slice = &bases[bck_start as usize..ofs as usize];
            if needs_collapsing(fwd_slice, t - 1) || needs_collapsing(bck_slice, t - 1) {
                // a deletion at the end of an hmer or at its beginning
                let start_base = byte_at(&reference, ref_ofs)?;
                if on_homopolymer(&reference, ref_ofs - t, start_base, t) {
                    // fill with the base up to the end of the homopolymer on the reference
                    result.extend(std::iter::repeat_n(start_base, len as usize));
                    collapsed = true;
                } else {
                    let end_base = byte_at(&reference, ref_ofs + len_i - 1)?;
                    if on_homopolymer(&reference, ref_ofs + len_i, end_base, t) {
                        // fill with the base from the start of the homopolymer on the reference
                        result.extend(std::iter::repeat_n(end_base, len as usize));
                        collapsed = true;
                    }
                }
            }
        }
        if consumes_reference(op) {
            ref_ofs += len_i;
        }
    }
    let bases = if rev {
        reverse_complement(&result)
    } else {
        result
    };
    Ok(Uncollapsed {
        bases,
        offset: alignment.offset,
        collapsed,
    })
}

/// `uncollapsedPartialRef(loc)`: the reference under a haplotype's location,
/// `Arrays.copyOfRange(fullRef, start - refLoc.start, + length)` (padded with the byte 0 past the
/// end of `full_ref`, as `copyOfRange` pads).
fn uncollapsed_partial_ref(
    h: &Haplotype,
    full_ref: &[u8],
    ref_loc_start: i32,
) -> Result<Vec<u8>, HcError> {
    let Some((_, start, end)) = h.location else {
        return Err(flow_err(
            "java.lang.NullPointerException: Cannot invoke \"htsjdk.samtools.util.Locatable.getStart()\" \
             because \"ucLoc\" is null",
        ));
    };
    let from = i64::from(start) - i64::from(ref_loc_start);
    let size = i64::from(end) - i64::from(start) + 1;
    if from < 0 || from > full_ref.len() as i64 || size < 0 {
        return Err(flow_err(format!(
            "java.lang.ArrayIndexOutOfBoundsException: the haplotype location {start}-{end} is \
             outside the padded reference from {ref_loc_start} ({} bases)",
            full_ref.len()
        )));
    }
    let from = from as usize;
    let to = from + size as usize;
    let mut out = full_ref[from..to.min(full_ref.len())].to_vec();
    out.resize(size as usize, 0);
    Ok(out)
}

/// `uncollapseHmersInHaplotypes(haplotypes, false, null)` of the engine of threshold `t` over
/// `full_ref` (`fullReferenceWithPadding`, at `padded_ref_loc`)
/// (LongHomopolymerHaplotypeCollapsingEngine.java:184-262), in list order:
/// 1. the reference under each non-reference haplotype's location (in list order, so its errors
///    come first);
/// 2. each non-reference haplotype uncollapsed forward and reverse ([`uncollapse_by_ref`]); the
///    reverse result wins only when it is strictly longer. A new non-reference haplotype of those
///    bases takes the score and location, the offset and the collapsed flag; the reference
///    haplotype is kept as it is;
/// 3. every haplotype's uniqueness value set to its index;
/// 4. with a reference haplotype in the list (the first one gives the bases and the offset), every
///    non-reference haplotype re-aligned to it (Smith-Waterman, `NEW_SW_PARAMETERS`, INDEL
///    overhangs): the CIGAR set as `setCigar` sets it (no left alignment), the offset the
///    alignment's plus the reference haplotype's. Without one the non-reference haplotypes keep
///    no CIGAR.
pub fn uncollapse_hmers_in_haplotypes(
    haplotypes: &[Haplotype],
    full_ref: &[u8],
    padded_ref_loc: (i32, i32),
    t: i32,
) -> Result<Vec<Haplotype>, HcError> {
    let mut reference: Option<(&[u8], i32)> = None;
    let mut partial_refs: Vec<Option<Vec<u8>>> = Vec::with_capacity(haplotypes.len());
    for h in haplotypes {
        if h.is_ref {
            if reference.is_none() {
                reference = Some((&h.bases, h.alignment_start_hap_wrt_ref));
            }
            partial_refs.push(None);
        } else {
            partial_refs.push(Some(uncollapsed_partial_ref(
                h,
                full_ref,
                padded_ref_loc.0,
            )?));
        }
    }
    let mut result: Vec<Haplotype> = Vec::with_capacity(haplotypes.len());
    for (h, partial) in haplotypes.iter().zip(partial_refs) {
        let mut aligned = match partial {
            None => h.clone(),
            Some(r) => {
                let fwd = uncollapse_by_ref(&h.bases, &r, t, false)?;
                let rev = uncollapse_by_ref(&h.bases, &r, t, true)?;
                let chosen = if rev.bases.len() > fwd.bases.len() {
                    rev
                } else {
                    fwd
                };
                let mut a = Haplotype::new(&chosen.bases, false);
                a.score = h.score;
                a.location = h.location;
                a.alignment_start_hap_wrt_ref = chosen.offset;
                a.collapsed = chosen.collapsed;
                a
            }
        };
        aligned.uniqueness = result.len() as i32;
        result.push(aligned);
    }
    if let Some((ref_bases, ref_offset)) = reference {
        for h in result.iter_mut().filter(|h| !h.is_ref) {
            let alignment = sw::align(ref_bases, &h.bases, &NEW_SW_PARAMETERS, SwOverhang::Indel)?;
            h.set_cigar(&alignment.cigar)?;
            h.alignment_start_hap_wrt_ref = alignment.offset + ref_offset;
        }
    }
    Ok(result)
}

/// `identicalBySequence(haplotypes)` (LongHomopolymerHaplotypeCollapsingEngine.java:142-172): the
/// haplotypes grouped by bases in a `LinkedHashMap` (first appearance order), each group keyed by
/// its first haplotype, as `(key, members)` indexes into `haplotypes`. When the reference
/// haplotype (the first) is not a key, because a non-reference haplotype of its bases came first,
/// its group is re-keyed by the reference and moves to the end. Without a reference haplotype it
/// is GATK's `IllegalArgumentException`.
pub fn identical_by_sequence(
    haplotypes: &[Haplotype],
) -> Result<Vec<(usize, Vec<usize>)>, HcError> {
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    for (i, h) in haplotypes.iter().enumerate() {
        match groups
            .iter_mut()
            .find(|(k, _)| haplotypes[*k].bases == h.bases)
        {
            Some((_, members)) => members.push(i),
            None => groups.push((i, vec![i])),
        }
    }
    // AlleleFiltering.findReferenceHaplotype: the first reference haplotype
    let Some(ref_index) = haplotypes.iter().position(|h| h.is_ref) else {
        return Err(flow_err(
            "java.lang.IllegalArgumentException: Reference haplotype missing from the list of alleles",
        ));
    };
    // containsKey / contains use Haplotype.equals (uniqueness, reference flag, bases)
    let is_ref = |k: usize| haplotypes[k] == haplotypes[ref_index];
    if !groups.iter().any(|(k, _)| is_ref(*k)) {
        if let Some(g) = groups
            .iter()
            .position(|(_, members)| members.iter().any(|&m| is_ref(m)))
        {
            let (_, members) = groups.remove(g);
            groups.push((ref_index, members));
        }
    }
    Ok(groups)
}

/// A new allele of the marginalisation: only its reference flag matters there.
#[derive(Clone)]
struct GroupKey(bool);

impl ReferenceFlag for GroupKey {
    fn is_reference(&self) -> bool {
        self.0
    }
}

/// `possiblyUncollapseHaplotypesInReadLikelihoods` with the engine of threshold `t`
/// (HaplotypeCallerEngine.java:1046-1061): the haplotypes of `likelihoods` (its alleles index
/// `haplotypes`) uncollapsed in the likelihoods' allele order ([`uncollapse_hmers_in_haplotypes`]),
/// grouped by sequence ([`identical_by_sequence`]), the alleles replaced by the uncollapsed
/// haplotypes position by position (`changeAlleles`: the likelihoods are not recomputed), and the
/// likelihoods marginalised over the groups (per read, the `Math.max` of the group's rows). Gives
/// the groups' key haplotypes in the map's order and the marginalised likelihoods, whose alleles
/// are indexes into that list (`0..n`, so the reference index is the reference group's place).
/// The filtered evidence is shared with `likelihoods`', as `marginalize` shares it.
pub fn uncollapse_haplotypes(
    likelihoods: AlleleLikelihoods<usize>,
    haplotypes: &[Haplotype],
    full_ref: &[u8],
    padded_ref_loc: (i32, i32),
    t: i32,
) -> Result<(Vec<Haplotype>, AlleleLikelihoods<usize>), HcError> {
    let in_order: Vec<Haplotype> = likelihoods
        .alleles
        .iter()
        .map(|&i| {
            haplotypes.get(i).cloned().ok_or_else(|| {
                HcError::Internal(format!("haplotype {i} of the likelihoods does not exist"))
            })
        })
        .collect::<Result<_, _>>()?;
    let uncollapsed = uncollapse_hmers_in_haplotypes(&in_order, full_ref, padded_ref_loc, t)?;
    let groups = identical_by_sequence(&uncollapsed)?;
    let mapping: Vec<(GroupKey, Vec<usize>)> = groups
        .iter()
        .map(|(k, members)| (GroupKey(uncollapsed[*k].is_ref), members.clone()))
        .collect();
    let mut next = 0usize;
    let marginalised = likelihoods.marginalize(&mapping)?.map_alleles(|_| {
        next += 1;
        next - 1
    });
    let mut slots: Vec<Option<Haplotype>> = uncollapsed.into_iter().map(Some).collect();
    let keys: Vec<Haplotype> = groups
        .iter()
        .map(|(k, _)| slots[*k].take().expect("a key is one haplotype"))
        .collect();
    Ok((keys, marginalised))
}

/// What flow mode's assembly of a region recorded for the steps after it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FlowAssembly {
    /// The collapse size: the largest `mc` of the header's read groups (0 without a flow one).
    pub collapse_hmer_size: i32,
    /// The collapsing engine exists: the size is above 0 and the padded span's reference needs
    /// collapsing ([`needs_collapsing`]).
    pub collapsing: bool,
    /// The adaptive pruner stopped at its variant cap with tied chains queued, for one of the
    /// region's kmer graphs (`PruneOutcome::tied_at_cut_off`): the documented divergence.
    pub pruner_tied_at_cut_off: bool,
}

impl FlowAssembly {
    /// The record for a region whose padded-span reference is `ref_bases`, under collapse size
    /// `collapse_hmer_size`.
    pub fn new(collapse_hmer_size: i32, ref_bases: &[u8], pruner_tied_at_cut_off: bool) -> Self {
        FlowAssembly {
            collapse_hmer_size,
            collapsing: collapse_hmer_size > 0 && needs_collapsing(ref_bases, collapse_hmer_size),
            pruner_tied_at_cut_off,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn needs_collapsing_finds_runs_longer_than_the_threshold() {
        // a run of t + 1 equal bases is needed
        assert!(!needs_collapsing(b"ACAAAG", 3));
        assert!(needs_collapsing(b"ACAAAAG", 3));
        assert!(needs_collapsing(b"AAAA", 3));
        assert!(!needs_collapsing(b"AAA", 3));
        assert!(!needs_collapsing(b"", 1));
        assert!(needs_collapsing(b"GG", 1));
        assert!(!needs_collapsing(b"ACGT", 1));
        // mc 20: 21 equal bases
        let mut r = b"C".repeat(5);
        r.extend(b"T".repeat(20));
        r.extend(b"G");
        assert!(!needs_collapsing(&r, 20));
        r.insert(10, b'T');
        assert!(needs_collapsing(&r, 20));
        // GATK starts from the byte 0, so a leading 0 byte counts as a repeat
        assert!(needs_collapsing(&[0, 0], 2));
        // a threshold of 0 or below is met by any repeat (never asked: the size must be above 0)
        assert!(needs_collapsing(b"AA", 0));
        let f = FlowAssembly::new(0, b"AAAAAAAAAAAAAAAAAAAAAAAA", false);
        assert!(!f.collapsing);
        assert!(FlowAssembly::new(12, &b"A".repeat(13), true).collapsing);
        assert!(!FlowAssembly::new(12, &b"A".repeat(12), false).collapsing);
    }
}
