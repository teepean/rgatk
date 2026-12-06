// Ported from GATK 4.6.2.0 GraphUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! GATK's `GraphUtils`: shared prefix / suffix lengths of vertex sequences.

use super::base_graph::GraphVertex;
use super::vertex::SeqVertex;

/// `commonMaximumPrefixLength`: how many leading bytes all of `list_of_bytes` (at least one)
/// share.
pub fn common_maximum_prefix_length<B: AsRef<[u8]>>(list_of_bytes: &[B]) -> usize {
    let min_length = min_kmer_length(list_of_bytes);
    let first = list_of_bytes[0].as_ref();
    for (i, &b) in first.iter().enumerate().take(min_length) {
        if list_of_bytes[1..].iter().any(|x| x.as_ref()[i] != b) {
            return i;
        }
    }
    min_length
}

/// `commonMaximumSuffixLength`: how many trailing bytes all of `list_of_bytes` share, at most
/// `min_length` (which must not exceed the shortest length).
pub fn common_maximum_suffix_length<B: AsRef<[u8]>>(
    list_of_bytes: &[B],
    min_length: usize,
) -> usize {
    let first = list_of_bytes[0].as_ref();
    for suffix_len in 0..min_length {
        let b = first[first.len() - suffix_len - 1];
        if list_of_bytes[1..].iter().any(|x| {
            let x = x.as_ref();
            x[x.len() - suffix_len - 1] != b
        }) {
            return suffix_len;
        }
    }
    min_length
}

/// `getKmers`: the vertices' sequences, in iteration order.
pub fn get_kmers<'a>(vertices: impl IntoIterator<Item = &'a SeqVertex>) -> Vec<&'a [u8]> {
    vertices.into_iter().map(|v| v.sequence()).collect()
}

/// `minKmerLength`: the shortest length, 0 for none.
pub fn min_kmer_length<B: AsRef<[u8]>>(kmers: &[B]) -> usize {
    kmers.iter().map(|k| k.as_ref().len()).min().unwrap_or(0)
}
