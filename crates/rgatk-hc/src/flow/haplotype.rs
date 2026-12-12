// Ported from GATK 4.6.2.0 FlowBasedHaplotype.java (Copyright Broad Institute, Inc.; Apache
// License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk
// contributors, 2026.

//! GATK's `FlowBasedHaplotype`: a haplotype's flow key (and its reverse), keyed in reference
//! orientation from flow 0 as reads are, with its genome location and CIGAR. The key is never
//! modified: flow clipping only chooses a window of it.

use super::key::{
    base_array_to_key, find_left_clipping, find_right_clipping, flow_to_base, key_to_base,
};
use crate::cigar::Cigar;
use crate::haplotype::Haplotype;
use crate::HcError;

#[derive(Debug, Clone, PartialEq)]
pub struct FlowBasedHaplotype {
    key: Vec<i32>,
    r_key: Vec<i32>,
    flow2base: Vec<i32>,
    r_flow2base: Vec<i32>,
    flow_order: Vec<u8>,
    start: i32,
    end: i32,
    cigar: Cigar,
    /// `length()`: the haplotype's base count.
    length: usize,
}

impl FlowBasedHaplotype {
    /// `new FlowBasedHaplotype(h, order)` (FlowBasedHaplotype.java:26-36). Every haplotype the
    /// likelihood engine sees has a genome location; one without is an internal error here
    /// (GATK would fail at its first `getStart`).
    pub fn new(h: &Haplotype, order: &[u8; 4]) -> Result<FlowBasedHaplotype, HcError> {
        let key = base_array_to_key(&h.bases, order)?;
        let (_, start, end) = h.location.ok_or_else(|| {
            HcError::Internal("a flow haplotype without a genome location".to_owned())
        })?;
        let flow2base = key_to_base(&key)?;
        let r_key: Vec<i32> = key.iter().rev().copied().collect();
        let r_flow2base = key_to_base(&r_key)?;
        let flow_order = flow_to_base(order, key.len());
        Ok(FlowBasedHaplotype {
            key,
            r_key,
            flow2base,
            r_flow2base,
            flow_order,
            start,
            end,
            cigar: h.cigar.clone(),
            length: h.bases.len(),
        })
    }

    /// `getKey()`.
    pub fn key(&self) -> &[i32] {
        &self.key
    }

    /// `getFlowOrderArray()`: the base of each flow.
    pub fn flow_order(&self) -> &[u8] {
        &self.flow_order
    }

    /// `getStart()`: the start of the haplotype's genome location.
    pub fn start(&self) -> i32 {
        self.start
    }

    /// `getEnd()`.
    pub fn end(&self) -> i32 {
        self.end
    }

    /// `length()`: the haplotype's base count.
    pub fn length(&self) -> usize {
        self.length
    }

    /// `getCigar()`: the haplotype's CIGAR against the reference.
    pub fn cigar(&self) -> &Cigar {
        &self.cigar
    }

    /// `findLeftClipping(bases)`: `[flows dropped, bases of the next flow dropped]` for a clip of
    /// `bases` from the left.
    pub fn find_left_clipping(&self, bases: i32) -> [i32; 2] {
        find_left_clipping(bases, &self.flow2base, &self.key)
    }

    /// `findRightClipping(bases)`: the same from the right, over the reversed key.
    pub fn find_right_clipping(&self, bases: i32) -> [i32; 2] {
        find_right_clipping(bases, &self.r_flow2base, &self.r_key)
    }
}
