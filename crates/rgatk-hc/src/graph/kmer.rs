// Ported from GATK 4.6.2.0 Kmer.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `Kmer`: a run of bases compared by value.
//!
//! GATK's `Kmer` may view a range of a shared array until `bases()` copies it out; this one
//! always owns its bases, so the lazily-updated `start()` is gone. It borrows as `[u8]`, so the
//! read-threading graph's kmer maps are looked up by slice without building a `Kmer`.

use std::borrow::Borrow;
use std::fmt;
use std::hash::{Hash, Hasher};

/// `Kmer`: equality and hashing by bases.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct Kmer {
    bases: Vec<u8>,
}

impl Kmer {
    /// `new Kmer(byte[])` / `new Kmer(String)`: the whole sequence.
    pub fn new(bases: impl Into<Vec<u8>>) -> Kmer {
        Kmer {
            bases: bases.into(),
        }
    }

    /// `new Kmer(bases, start, length)`. Panics with GATK's `IllegalArgumentException` message
    /// if the range does not fit.
    pub fn from_range(bases: &[u8], start: usize, length: usize) -> Kmer {
        assert!(
            start + length <= bases.len(),
            "start + length {} must be <= bases.length {} but got {start} with length {length}",
            start + length,
            bases.len()
        );
        Kmer::new(&bases[start..start + length])
    }

    /// `subKmer(newStart, newLength)`.
    pub fn sub_kmer(&self, new_start: usize, new_length: usize) -> Kmer {
        Kmer::from_range(&self.bases, new_start, new_length)
    }

    /// `bases()`.
    pub fn bases(&self) -> &[u8] {
        &self.bases
    }

    /// `length()`.
    pub fn len(&self) -> usize {
        self.bases.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    /// `hashCode()`: `h = 31 * h + base` over the (signed) bases, Java `int` arithmetic.
    pub fn java_hash_code(&self) -> i32 {
        self.bases.iter().fold(0i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(b as i8 as i32)
        })
    }

    /// `getDifferingPositions(other, maxDistance, differingIndeces, differingBases)`: the number
    /// of positions where the kmers differ (each recorded with `other`'s base), `-1` as soon as
    /// it exceeds `max_distance`, 0 if the lengths differ. Panics if `max_distance <= 0` (GATK's
    /// `IllegalArgumentException`). (GATK indexes `other`'s backing array from 0, which is the
    /// kmer itself here, as this `Kmer` always owns its bases.)
    pub fn differing_positions(
        &self,
        other: &Kmer,
        max_distance: i32,
        differing_indices: &mut [i32],
        differing_bases: &mut [u8],
    ) -> i32 {
        assert!(
            max_distance > 0,
            "maxDistance must be positive but was {max_distance}"
        );
        let mut dist = 0i32;
        if self.len() == other.len() {
            for (i, (&a, &b)) in self.bases.iter().zip(&other.bases).enumerate() {
                if a != b {
                    differing_indices[dist as usize] = i as i32;
                    differing_bases[dist as usize] = b;
                    dist += 1;
                    if dist > max_distance {
                        return -1;
                    }
                }
            }
        }
        dist
    }
}

impl Hash for Kmer {
    fn hash<H: Hasher>(&self, state: &mut H) {
        // must hash as the borrowed `[u8]`
        self.bases.as_slice().hash(state);
    }
}

impl Borrow<[u8]> for Kmer {
    fn borrow(&self) -> &[u8] {
        &self.bases
    }
}

impl fmt::Debug for Kmer {
    /// `toString()`: `Kmer{<bases>}`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Kmer{{{}}}", String::from_utf8_lossy(&self.bases))
    }
}
