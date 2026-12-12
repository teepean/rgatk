// Ported from GATK 4.6.2.0 FlowBasedKeyCodec.java and FlowBasedReadUtils.java (findLeftClipping,
// findRightClipping) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0
// and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.

//! Flow keys: a base sequence in flow space. Under the flow order `TGCA`, `GGAAT` is the key
//! `0,2,0,2,1`: flow by flow, the length of the run of the flow's base (0 when the next base is
//! another). Reads and haplotypes alike are keyed in reference orientation from flow 0.

use crate::HcError;

/// A JDK `ArrayIndexOutOfBoundsException` as `HcError::Flow`: the class, then the JDK's message
/// (which alone would not say what failed).
pub(crate) fn index_out_of_bounds(index: i64, length: usize) -> HcError {
    HcError::Flow(format!(
        "java.lang.ArrayIndexOutOfBoundsException: Index {index} out of bounds for length {length}"
    ))
}

/// `FlowBasedKeyCodec.baseArrayToKey(bases, order)` (FlowBasedKeyCodec.java:18-49). An `N`
/// matches every flow and joins the current run. A fifth zero flow in a row (a base outside the
/// order and `N`, such as an IUPAC code or a lower-case base) is GATK's `GATKException`.
pub fn base_array_to_key(bases: &[u8], order: &[u8; 4]) -> Result<Vec<i32>, HcError> {
    let mut key = Vec::new();
    let mut loc = 0;
    let mut flow = 0;
    let mut period_guard = 0;
    while loc < bases.len() {
        let flow_base = order[flow % 4];
        if bases[loc] != flow_base && bases[loc] != b'N' {
            key.push(0);
            period_guard += 1;
            if period_guard > 4 {
                return Err(HcError::Flow(format!(
                    "baseArrayToKey periodGuard tripped, on {}, flowOrder: {} This probably \
                     indicates the presence of a base (value) in the sequence that is not \
                     included in the provided flow order",
                    String::from_utf8_lossy(bases),
                    String::from_utf8_lossy(order)
                )));
            }
        } else {
            let mut count = 0;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') {
                loc += 1;
                count += 1;
            }
            key.push(count);
            period_guard = 0;
        }
        flow += 1;
    }
    Ok(key)
}

/// `FlowBasedKeyCodec.getKeyToBase(key)` (:56-64): per flow, the index of the last base before
/// it (`-1` for flow 0). An empty key is the JDK's index error, as in GATK.
pub fn key_to_base(key: &[i32]) -> Result<Vec<i32>, HcError> {
    if key.is_empty() {
        return Err(index_out_of_bounds(0, 0));
    }
    let mut result = Vec::with_capacity(key.len());
    result.push(-1);
    for i in 1..key.len() {
        result.push(result[i - 1] + key[i - 1]);
    }
    Ok(result)
}

/// `FlowBasedKeyCodec.getFlowToBase(order, n)` (:73-79): the base of each of `n` flows.
pub fn flow_to_base(order: &[u8; 4], n: usize) -> Vec<u8> {
    (0..n).map(|i| order[i % 4]).collect()
}

/// `FlowBasedReadUtils.findLeftClipping` (FlowBasedReadUtils.java:229-249): clipping
/// `base_clip` bases from the left drops `[0]` flows and `[1]` bases of the next one. The first
/// flow whose bases reach `base_clip` stops it; when none does, flow 0. `[0, 0]` for no clip.
/// `flow2base` and `key` are non-empty (a key of at least one base).
pub fn find_left_clipping(base_clip: i32, flow2base: &[i32], key: &[i32]) -> [i32; 2] {
    if base_clip == 0 {
        return [0, 0];
    }
    let stop = (0..flow2base.len())
        .find(|&i| flow2base[i] + key[i] >= base_clip)
        .unwrap_or(0);
    [stop as i32, base_clip - flow2base[stop] - 1]
}

/// `FlowBasedReadUtils.findRightClipping` (:255-272): [`find_left_clipping`] over the reversed
/// key and its `flow2base`.
pub fn find_right_clipping(base_clip: i32, r_flow2base: &[i32], r_key: &[i32]) -> [i32; 2] {
    find_left_clipping(base_clip, r_flow2base, r_key)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flow_to_base_cycles() {
        assert_eq!(flow_to_base(b"TGCA", 6), b"TGCATG".to_vec());
        assert!(flow_to_base(b"TGCA", 0).is_empty());
    }
}
