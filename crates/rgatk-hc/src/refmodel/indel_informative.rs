// Ported from GATK 4.6.2.0 ReferenceConfidenceModel.java (calcNReadsWithNoPlausibleIndelsReads, getCigarModifiedOffset, readHasNoPlausibleIdealsOfSize, calculateBaselineMMQualities, traverseEndOfReadForIndelMismatches, isMismatchAndNotAnAlignmentGap), AlignmentUtils.java (getBasesAndBaseQualitiesAlignedOneToOne), CigarUtils.java (countRefBasesAndSoftClips) and Nucleotide.java (intersect) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! The indel-informative read count of the reference-confidence model
//! (ReferenceConfidenceModel.java:594-825): how many reads at a position rule out an indel of up
//! to 10 bases starting there.
//!
//! GATK caches a `BitSet` per read (the transient attribute `IDL`) the first time the read is
//! queried in a `calculateRefConfidence` call, relative to that query's read and reference
//! offsets, and later queries only look up their read offset in it. Here the cache is one slot
//! per read of the section, dropped with the section (GATK clears the attribute at the end of the
//! call). Quirks kept: an empty cache when the first query is within 10 bases of the read end or
//! of the padded reference end; read offsets that count soft-clipped bases while the aligned read
//! of an I/D CIGAR leaves them out; qualities summed as Java signed bytes.

use std::borrow::Cow;

use crate::cigar::{consumes_read, consumes_reference};
use crate::pileup::SpanPileup;
use crate::{CigarOp, HcRead};

/// `ReferenceConfidenceModel.MAX_N_INDEL_INFORMATIVE_READS`.
pub(crate) const MAX_N_INDEL_INFORMATIVE_READS: usize = 40;
/// `AlignmentUtils.GAP_CHARACTER`.
const GAP_CHARACTER: u8 = b'-';

/// A `java.util.BitSet` (only what the model uses): bits past the end read as false.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct BitSet(Vec<bool>);

impl BitSet {
    fn get(&self, i: usize) -> bool {
        self.0.get(i).copied().unwrap_or(false)
    }

    fn grow(&mut self, len: usize) {
        if self.0.len() < len {
            self.0.resize(len, false);
        }
    }

    fn set(&mut self, i: usize, v: bool) {
        self.grow(i + 1);
        self.0[i] = v;
    }

    /// `flip(from, to)`, `from <= to`.
    fn flip(&mut self, from: usize, to: usize) {
        self.grow(to);
        for b in &mut self.0[from..to] {
            *b = !*b;
        }
    }
}

/// The per-read cache of one `calculateRefConfidence` call: slot `i` belongs to read `i` of the
/// section's sorted reads.
pub(crate) type IndelCache = Vec<Option<BitSet>>;

/// `Nucleotide.decode(b).mask` (`0bTGCA`): IUPAC codes in either case, `U` as `T`; any other byte
/// is `X` (mask 0).
fn nucleotide_mask(b: u8) -> u8 {
    const A: u8 = 1;
    const C: u8 = 2;
    const G: u8 = 4;
    const T: u8 = 8;
    match b.to_ascii_uppercase() {
        b'A' => A,
        b'C' => C,
        b'G' => G,
        b'T' | b'U' => T,
        b'R' => A | G,
        b'Y' => C | T,
        b'S' => C | G,
        b'W' => A | T,
        b'K' => G | T,
        b'M' => A | C,
        b'B' => C | G | T,
        b'D' => A | G | T,
        b'H' => A | C | T,
        b'V' => A | C | G,
        b'N' => A | C | G | T,
        _ => 0,
    }
}

/// `isMismatchAndNotAnAlignmentGap`: `!Nucleotide.intersect(readBase, refBase) && readBase != '-'`.
fn is_mismatch_and_not_an_alignment_gap(read_base: u8, ref_base: u8) -> bool {
    nucleotide_mask(read_base) & nucleotide_mask(ref_base) == 0 && read_base != GAP_CHARACTER
}

/// `getCigarModifiedOffset` (ReferenceConfidenceModel.java:813-825): the lengths of the M/=/X/D/N
/// and **S** elements before the element's CIGAR element, plus the offset into it when that
/// element consumes reference or is S.
fn cigar_modified_offset(read: &HcRead, cigar_index: usize, offset_in_cigar: usize) -> usize {
    let counts = |op: CigarOp| consumes_reference(op) || op == CigarOp::SoftClip;
    let mut offset = if counts(read.cigar[cigar_index].0) {
        offset_in_cigar
    } else {
        0
    };
    for &(op, len) in &read.cigar[..cigar_index] {
        if counts(op) {
            offset += len as usize;
        }
    }
    offset
}

/// `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne(read)` (AlignmentUtils.java:243-300):
/// the read's own bases and qualities when the CIGAR has no I or D; otherwise arrays sized by
/// `countRefBasesAndSoftClips` holding the M/=/X bases, `-` (quality 0) for D and N, and nothing
/// for inserted or soft-clipped bases (so the arrays end in zero bytes, one per soft-clipped base).
fn aligned_one_to_one(read: &HcRead) -> (Cow<'_, [u8]>, Cow<'_, [u8]>) {
    let saw_indel = read
        .cigar
        .iter()
        .any(|&(op, _)| op == CigarOp::Insertion || op == CigarOp::Deletion);
    if !saw_indel {
        return (Cow::Borrowed(&read.bases), Cow::Borrowed(&read.quals));
    }
    let n: usize = read
        .cigar
        .iter()
        .filter(|&&(op, _)| consumes_reference(op) || op == CigarOp::SoftClip)
        .map(|&(_, len)| len as usize)
        .sum();
    let mut bases = vec![0u8; n];
    let mut quals = vec![0u8; n];
    let mut literal = 0usize;
    let mut padded = 0usize;
    for &(op, len) in &read.cigar {
        let len = len as usize;
        if consumes_read(op) {
            if !consumes_reference(op) {
                literal += len;
            } else {
                bases[padded..padded + len].copy_from_slice(&read.bases[literal..literal + len]);
                quals[padded..padded + len].copy_from_slice(&read.quals[literal..literal + len]);
                literal += len;
                padded += len;
            }
        } else if consumes_reference(op) {
            for j in 0..len {
                bases[padded + j] = GAP_CHARACTER;
                quals[padded + j] = 0;
            }
            padded += len;
        }
    }
    (Cow::Owned(bases), Cow::Owned(quals))
}

/// A Java `byte` quality as the `int` it promotes to.
fn jq(q: u8) -> i32 {
    i32::from(q as i8)
}

/// `calculateBaselineMMQualities`: for each read offset from `read_start`, the sum of the
/// mismatching qualities from there to the end of the read or reference.
fn baseline_mm_qualities(
    read_bases: &[u8],
    read_quals: &[u8],
    read_start: usize,
    ref_bases: &[u8],
    ref_start: usize,
) -> Vec<i32> {
    let n = (read_bases.len() - read_start).min(ref_bases.len() - ref_start);
    let mut results = vec![0; n];
    let mut sum = 0i32;
    for i in (0..n).rev() {
        if is_mismatch_and_not_an_alignment_gap(
            read_bases[read_start + i],
            ref_bases[ref_start + i],
        ) {
            sum = sum.wrapping_add(jq(read_quals[read_start + i]));
        }
        results[i] = sum;
    }
    results
}

/// The arguments of one `traverseEndOfReadForIndelMismatches` pass that stay fixed per read.
struct Traverse<'a> {
    read_start: i64,
    read_bases: &'a [u8],
    read_quals: &'a [u8],
    last_read_base_to_mark: i64,
    secondary_read_break: i64,
    ref_start: i64,
    ref_bases: &'a [u8],
    baseline: &'a [i32],
}

impl Traverse<'_> {
    /// `traverseEndOfReadForIndelMismatches` (ReferenceConfidenceModel.java:729-769).
    fn run(&self, informative: &mut BitSet, indel_size: i64, insertion: bool) {
        let global_cost = self.baseline[0];
        let mut base_quality_sum = 0i32;
        let insertion_length = if insertion { indel_size } else { 0 };
        let deletion_length = if insertion { 0 } else { indel_size };
        let n = (self.read_bases.len() as i64 - self.read_start - insertion_length)
            .min(self.ref_bases.len() as i64 - self.ref_start - deletion_length);
        let mut read_offset = n + insertion_length - 1;
        let mut ref_offset = n + deletion_length - 1;
        while read_offset >= 0 && ref_offset >= 0 {
            let read_base = self.read_bases[(self.read_start + read_offset) as usize];
            let ref_base = self.ref_bases[(self.ref_start + ref_offset) as usize];
            if is_mismatch_and_not_an_alignment_gap(read_base, ref_base) {
                base_quality_sum = base_quality_sum
                    .wrapping_add(jq(self.read_quals[(self.read_start + read_offset) as usize]));
                if base_quality_sum > global_cost {
                    break;
                }
            }
            let site = read_offset.min(ref_offset);
            let at = self.read_start + site;
            if self.read_bases[at as usize] != GAP_CHARACTER
                && at < self.last_read_base_to_mark
                && at <= self.secondary_read_break
                && self.baseline[site as usize] >= base_quality_sum
            {
                informative.set(at as usize, true);
            }
            read_offset -= 1;
            ref_offset -= 1;
        }
    }
}

/// The bitset `readHasNoPlausibleIdealsOfSize` computes on a read's first query
/// (ReferenceConfidenceModel.java:603-688).
fn informative_bases(
    read: &HcRead,
    read_start: i64,
    ref_bases: &[u8],
    ref_start: i64,
    max_indel_size: i64,
) -> BitSet {
    let mut informative = BitSet::default();
    let read_len = read.bases.len() as i64;
    let ref_len = ref_bases.len() as i64;
    if read_len - read_start < max_indel_size || ref_len - ref_start < max_indel_size {
        return informative;
    }
    let secondary_read_break = read_len - max_indel_size;
    let (read_bases, read_quals) = aligned_one_to_one(read);
    let aligned_len = read_bases.len() as i64;
    if aligned_len - read_start <= max_indel_size {
        return informative;
    }
    let (last_read_base_to_mark, reference_was_shorter) =
        if aligned_len < ref_len - ref_start + read_start + 1 {
            (aligned_len - max_indel_size, false)
        } else {
            (ref_len - ref_start + read_start - max_indel_size + 1, true)
        };
    let baseline = baseline_mm_qualities(
        &read_bases,
        &read_quals,
        read_start as usize,
        ref_bases,
        ref_start as usize,
    );
    let t = Traverse {
        read_start,
        read_bases: &read_bases,
        read_quals: &read_quals,
        last_read_base_to_mark,
        secondary_read_break,
        ref_start,
        ref_bases,
        baseline: &baseline,
    };
    for indel_size in 1..=max_indel_size {
        t.run(&mut informative, indel_size, false);
        t.run(&mut informative, indel_size, true);
    }
    if last_read_base_to_mark <= secondary_read_break {
        informative.flip(0, last_read_base_to_mark as usize);
        if reference_was_shorter {
            informative.set((last_read_base_to_mark - 1) as usize, false);
        }
    } else {
        informative.flip(0, (secondary_read_break + 1) as usize);
    }
    informative
}

/// `readHasNoPlausibleIdealsOfSize(read, readStart, refBases, refStart, maxIndelSize,
/// useCachedResults = true)`: the read's cached bit at `read_start`, the cache being computed at
/// this query if the read has none yet.
fn read_has_no_plausible_indels_of_size(
    cache: &mut Option<BitSet>,
    read: &HcRead,
    read_start: usize,
    ref_bases: &[u8],
    ref_start: usize,
    max_indel_size: usize,
) -> bool {
    let bits = cache.get_or_insert_with(|| {
        informative_bases(
            read,
            read_start as i64,
            ref_bases,
            ref_start as i64,
            max_indel_size as i64,
        )
    });
    bits.get(read_start)
}

/// `calcNReadsWithNoPlausibleIndelsReads(pileup, pileupOffsetIntoRef, ref, maxIndelSize)`
/// (ReferenceConfidenceModel.java:785-810): the elements that are not a deletion and not just
/// before a deletion or insertion and whose read rules out the indels, counted in pileup order
/// and stopping (so later reads are not queried) once the count passes 40, which returns 40.
pub(crate) fn calc_n_reads_with_no_plausible_indels(
    pileup: &SpanPileup,
    reads: &[&HcRead],
    cache: &mut IndelCache,
    pileup_offset_into_ref: usize,
    ref_bases: &[u8],
    max_indel_size: usize,
) -> usize {
    let mut n_informative = 0;
    for (p, &(cigar_index, offset_in_cigar)) in pileup.elements.iter().zip(&pileup.cigar_positions)
    {
        if p.before_deletion || p.before_insertion || p.is_deletion {
            continue;
        }
        let read = reads[p.read];
        let offset = cigar_modified_offset(read, cigar_index, offset_in_cigar);
        if read_has_no_plausible_indels_of_size(
            &mut cache[p.read],
            read,
            offset,
            ref_bases,
            pileup_offset_into_ref,
            max_indel_size,
        ) {
            n_informative += 1;
            if n_informative > MAX_N_INDEL_INFORMATIVE_READS {
                return MAX_N_INDEL_INFORMATIVE_READS;
            }
        }
    }
    n_informative
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nucleotide_intersection() {
        assert!(!is_mismatch_and_not_an_alignment_gap(b'A', b'a'));
        assert!(!is_mismatch_and_not_an_alignment_gap(b'N', b'C'));
        assert!(!is_mismatch_and_not_an_alignment_gap(b'R', b'G'));
        assert!(is_mismatch_and_not_an_alignment_gap(b'R', b'C'));
        assert!(!is_mismatch_and_not_an_alignment_gap(b'-', b'C'));
        assert!(is_mismatch_and_not_an_alignment_gap(0, b'C'));
        assert!(is_mismatch_and_not_an_alignment_gap(b'X', b'N'));
        assert!(!is_mismatch_and_not_an_alignment_gap(b'u', b'T'));
    }

    #[test]
    fn bitset_flip_and_get() {
        let mut b = BitSet::default();
        b.set(3, true);
        b.flip(0, 5);
        assert_eq!(
            (0..7).map(|i| b.get(i)).collect::<Vec<_>>(),
            [true, true, true, false, true, false, false]
        );
    }
}
