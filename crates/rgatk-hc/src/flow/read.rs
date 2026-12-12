// Ported from GATK 4.6.2.0 FlowBasedRead.java (the tp path), FlowBasedReadUtils.java
// (hasFlowTags), CigarUtils.java (countClippedBases) and SAMRecordToGATKReadAdapter.java
// (getLength) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and
// NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The tag errors and the read's text follow htsjdk 4.2.0 SAMRecord.java (getStringAttribute,
// getSignedByteArrayAttribute, toString) and SAMUtils.java (fastqToPhred) (MIT).

//! GATK's `FlowBasedRead` on its production path (a read with `tp`): the read's flow key and its
//! flow matrix, the probability of each hmer length at each flow, and the clipping that trims it
//! to a haplotype.
//!
//! GATK's defaults of `FlowBasedArgumentCollection` are the only ones (flow mode accepts no
//! other): an empty cell holds 0.001, boundary flows are spread, no matrix mods, no `t0` use and
//! of the matrix filters only `clipProbs`. The read keeps GATK's `REFERENCE` direction (the `tp`
//! path never flips), so `applyAlignment` is a clipping of nothing.
//!
//! GATK's exceptions are `HcError::Flow` with GATK's (or htsjdk's) message; the JDK's array
//! exceptions, whose messages alone say nothing, carry their class name too.

use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_java::jmath;

use super::key::{
    base_array_to_key, find_left_clipping, find_right_clipping, flow_to_base, index_out_of_bounds,
    key_to_base,
};
use crate::cigar::{cigar_string, is_clipping, Cigar};
use crate::read_order::{read_end, read_start};
use crate::reads::CigarOp;
use crate::{HcError, HcRead};

/// `FlowBasedRead.FLOW_MATRIX_TAG_NAME`.
const TP: Tag = Tag::new(b't', b'p');
/// `FlowBasedRead.FLOW_MATRIX_T0_TAG_NAME`.
const T0: Tag = Tag::new(b't', b'0');
/// The legacy flow tags `kr` and `ti` (`FLOW_MATRiX_OLD_TAG_KR`, `_TI`).
const KR: Tag = Tag::new(b'k', b'r');
const TI: Tag = Tag::new(b't', b'i');

/// `fbargs.fillingValue` (`FlowBasedArgumentCollection.DEFAULT_FILLING_VALUE`): an empty cell,
/// GATK's `perHmerMinErrorProb`.
const FILL: f64 = 0.001;
/// `clipProbs`' threshold, `perHmerMinErrorProb * 3`.
const CLIP_THRESHOLD: f64 = FILL * 3.0;
/// `MINIMAL_CALL_PROB`.
const MINIMAL_CALL_PROB: f64 = 0.1;
/// `MINIMAL_READ_LENGTH`, GATK's `minimalReadLength` (only `SNVMapper` changes it).
const MINIMAL_READ_LENGTH: i32 = 10;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_FIRST_OF_PAIR: u16 = 0x40;

/// `FlowBasedReadUtils.hasFlowTags`: whether the read has `tp`, `kr` or `ti` (of any type).
pub fn has_flow_tags(read: &HcRead) -> bool {
    [TP, KR, TI].iter().any(|t| read.data.get(t).is_some())
}

/// htsjdk's `SAMRecord.toString` (SAMRecord.java:2373-2397): the name, `1/2` or `2/2` for a
/// paired read, the base count, and where it is aligned (`contig` is its reference name).
pub fn sam_record_text(read: &HcRead, contig: &str) -> String {
    let mut s = read.name_str();
    if read.flags & FLAG_PAIRED != 0 {
        s.push_str(if read.flags & FLAG_FIRST_OF_PAIR != 0 {
            " 1/2"
        } else {
            " 2/2"
        });
    }
    s.push_str(&format!(" {}b", read.bases.len()));
    if read.flags & FLAG_UNMAPPED != 0 {
        s.push_str(" unmapped read.");
    } else {
        s.push_str(&format!(
            " aligned to {contig}:{}-{}.",
            read.start, read.end
        ));
    }
    s
}

/// The Java class htsjdk holds a tag value as, as `getClass()` prints it after `class `.
fn java_class(v: &Value) -> &'static str {
    match v {
        Value::Character(_) => "java.lang.Character",
        Value::Float(_) => "java.lang.Float",
        Value::String(_) => "java.lang.String",
        Value::Hex(_) | Value::Array(Array::Int8(_) | Array::UInt8(_)) => "[B",
        Value::Array(Array::Int16(_) | Array::UInt16(_)) => "[S",
        Value::Array(Array::Int32(_) | Array::UInt32(_)) => "[I",
        Value::Array(Array::Float(_)) => "[F",
        other => match other.as_int() {
            Some(i) if i32::try_from(i).is_ok() => "java.lang.Integer",
            _ => "java.lang.Long",
        },
    }
}

/// `samRecord.getSignedByteArrayAttribute("tp")` of a read that has `tp`: a `byte[]` (`B:c`,
/// or `H`) that is not the unsigned `B:C`.
fn signed_tp(read: &HcRead) -> Result<Vec<i8>, HcError> {
    match read.data.get(&TP) {
        Some(Value::Array(Array::Int8(v))) => Ok(v.clone()),
        Some(Value::Array(Array::UInt8(_))) => {
            Err(HcError::Flow("Value for tag tp is not signed".to_owned()))
        }
        Some(Value::Hex(h)) => match crate::clipping::hex_to_bytes(h) {
            Some(b) => Ok(b.into_iter().map(|x| x as i8).collect()),
            None => Err(HcError::Flow(format!(
                "Value for tag tp is not a valid hex string: {}",
                String::from_utf8_lossy(h)
            ))),
        },
        Some(other) => Err(HcError::Flow(format!(
            "Value for tag tp is not a byte[]: class {}",
            java_class(other)
        ))),
        None => Err(HcError::Internal("tp vanished".to_owned())),
    }
}

/// `SAMUtils.fastqToPhred(samRecord.getStringAttribute("t0"))`: parsed for its errors only (a
/// `t0` that is not a `Z` string, or a character outside 33..=126); GATK does not use the values
/// without `--flow-use-t0-tag`.
fn check_t0(read: &HcRead) -> Result<(), HcError> {
    match read.data.get(&T0) {
        None => Ok(()),
        Some(Value::String(s)) => {
            match String::from_utf8_lossy(s)
                .chars()
                .find(|&c| (c as u32) < 33 || (c as u32) > 126)
            {
                Some(c) => Err(HcError::Flow(format!("Invalid fastq character: {c}"))),
                None => Ok(()),
            }
        }
        Some(other) => Err(HcError::Flow(format!(
            "Value for tag t0 is not a String: class {}",
            java_class(other)
        ))),
    }
}

/// `CigarUtils.countClippedBases(cigar, tail, HARD_CLIP)` (CigarUtils.java:267-289): the hard
/// clips at the left (`left`) or right end, before the first element that is not a clip.
fn count_hard_clipped_bases(cigar: &Cigar, left: bool) -> Result<i32, HcError> {
    let size = cigar.len();
    if size < 2 {
        if size == 1 && !is_clipping(cigar[0].0) {
            return Ok(0);
        }
        return Err(HcError::Flow(
            "cigar is empty or completely clipped.".to_owned(),
        ));
    }
    let mut result = 0;
    for n in 0..size {
        let (op, len) = cigar[if left { n } else { size - n - 1 }];
        if !is_clipping(op) {
            return Ok(result);
        } else if op == CigarOp::HardClip {
            result += len as i32;
        }
    }
    Err(HcError::Flow(format!(
        "Input cigar {} is completely clipped.",
        cigar_string(cigar)
    )))
}

/// The first and last flows of `key` that are not zero (`findFirstNonZero`, `findLastNonZero`).
fn first_non_zero(key: &[i32]) -> Option<usize> {
    key.iter().position(|&k| k != 0)
}

fn last_non_zero(key: &[i32]) -> Option<usize> {
    key.iter().rposition(|&k| k != 0)
}

/// A flow read: its key and flow matrix, with GATK's clipping state.
///
/// The matrix is dense and stored by flow: cell `(hmer, flow)` is at `flow * rows + hmer`, with
/// `rows = max_hmer + 1`. Every value is GATK's double, bit for bit.
#[derive(Debug, Clone, PartialEq)]
pub struct FlowBasedRead {
    key: Vec<i32>,
    flow2base: Vec<i32>,
    flow_order: Vec<u8>,
    max_hmer: i32,
    /// `max_hmer + 1`.
    rows: usize,
    matrix: Vec<f64>,
    valid: bool,
    base_clipped: bool,
    trim_left_base: i32,
    trim_right_base: i32,
    /// `getStart`, `getEnd` and `getLength` of the read (never changed by flow clipping).
    start: i32,
    end: i32,
    length: i32,
}

impl FlowBasedRead {
    /// `new FlowBasedRead(read, order, maxHmer, fbargs)` with GATK's default `fbargs`
    /// (FlowBasedRead.java:199-247 and `readFlowMatrix`, :275-348). `contig` is the read's
    /// reference name, for the text of the error on a read without flow tags.
    ///
    /// In GATK's order: the flow-tag check; the key of the bases as they are (soft clips
    /// included); the matrix, every cell 0.001; the `tp` and `t0` checks; per flow, `tp`'s
    /// probabilities (a cell exactly 0.001 is replaced, any other added to), then the call's
    /// probability `max(0.1, 1 - Σ rows 0..max_hmer)`; `clipProbs`; and the spread of the first
    /// and last non-zero flows at an end without a hard clip (or every end of an unmapped read).
    pub fn new(
        read: &HcRead,
        contig: &str,
        order: &[u8; 4],
        max_hmer: i32,
    ) -> Result<FlowBasedRead, HcError> {
        if !has_flow_tags(read) {
            return Err(HcError::Flow(format!(
                "FlowBasedRead can only be used on flow reads. failing read: {}",
                sam_record_text(read, contig)
            )));
        }
        if read.data.get(&TP).is_none() {
            // FlowBasedRead.java:214-223: the vestigial kr/ti formats (plan 3c-1b Task 10).
            return Err(HcError::Flow(format!(
                "rgatk does not support yet the legacy flow tags kr/ti without tp: {}",
                sam_record_text(read, contig)
            )));
        }

        let key = base_array_to_key(&read.bases, order)?;
        let flow2base = key_to_base(&key)?;
        let flow_order = flow_to_base(order, key.len());
        let rows = max_hmer.wrapping_add(1);
        if rows < 0 {
            return Err(HcError::Flow(format!(
                "java.lang.NegativeArraySizeException: {rows}"
            )));
        }
        if rows == 0 {
            // Arrays.fill(flowMatrix[0], ...) on a matrix of no rows.
            return Err(index_out_of_bounds(0, 0));
        }
        let rows = rows as usize;
        let n_flows = key.len();
        let mut r = FlowBasedRead {
            key,
            flow2base,
            flow_order,
            max_hmer,
            rows,
            matrix: vec![FILL; rows * n_flows],
            valid: true,
            base_clipped: false,
            trim_left_base: 0,
            trim_right_base: 0,
            start: read_start(read),
            end: read_end(read),
            length: read.bases.len() as i32,
        };

        let tp = signed_tp(read)?;
        check_t0(read)?;
        let probs: Vec<f64> = read
            .quals
            .iter()
            .map(|&q| {
                // A signed Java byte, widened to double.
                let q = f64::from(q as i8);
                jmath::pow(10.0, -q / 10.0)
            })
            .collect();

        let mut qual_ofs: i32 = 0;
        for i in 0..n_flows {
            let run = r.key[i];
            if run > 0 {
                r.parse_single_hmer(&probs, &tp, i, run, qual_ofs)?;
            }
            let col = &mut r.matrix[i * rows..(i + 1) * rows];
            let mut total_error_prob = 0.0;
            for cell in &col[..max_hmer as usize] {
                total_error_prob += *cell;
            }
            col[run.min(max_hmer) as usize] = jmath::max(MINIMAL_CALL_PROB, 1.0 - total_error_prob);
            qual_ofs += run;
        }
        r.clip_probs();

        if read.flags & FLAG_UNMAPPED != 0 || count_hard_clipped_bases(&read.cigar, true)? == 0 {
            r.spread(first_non_zero(&r.key))?;
        }
        if read.flags & FLAG_UNMAPPED != 0 || count_hard_clipped_bases(&read.cigar, false)? == 0 {
            r.spread(last_non_zero(&r.key))?;
        }
        Ok(r)
    }

    /// `parseSingleHmer` (:352-364): each base of the hmer at `flow` with a non-zero `tp` puts
    /// its error probability on the row `run + tp` (clamped to `0..=max_hmer`).
    fn parse_single_hmer(
        &mut self,
        probs: &[f64],
        tp: &[i8],
        flow: usize,
        run: i32,
        qual_ofs: i32,
    ) -> Result<(), HcError> {
        for i in qual_ofs..qual_ofs + run {
            let t = *tp
                .get(i as usize)
                .ok_or_else(|| index_out_of_bounds(i64::from(i), tp.len()))?;
            if t != 0 {
                let loc = (run + i32::from(t)).min(self.max_hmer).max(0) as usize;
                let p = *probs
                    .get(i as usize)
                    .ok_or_else(|| index_out_of_bounds(i64::from(i), probs.len()))?;
                let cell = &mut self.matrix[flow * self.rows + loc];
                if *cell == FILL {
                    *cell = p;
                } else {
                    *cell += p;
                }
            }
        }
        Ok(())
    }

    /// `clipProbs` (:821-831): a cell of rows `0..max_hmer` at most 0.003, not the flow's call,
    /// becomes 0.001.
    fn clip_probs(&mut self) {
        for i in 0..self.max_hmer as usize {
            for j in 0..self.key.len() {
                let cell = &mut self.matrix[j * self.rows + i];
                if *cell <= CLIP_THRESHOLD && self.key[j] != i as i32 {
                    *cell = FILL;
                }
            }
        }
    }

    /// `spreadFlowLengthProbsAcrossCountsAtFlow` (:253-270): the rows from the flow's call up to
    /// `max_hmer` all get their mean (at least 0.001), summed in row order.
    fn spread(&mut self, flow: Option<usize>) -> Result<(), HcError> {
        let Some(flow) = flow else {
            return Ok(());
        };
        let call = self.key[flow];
        if call == 0 {
            return Err(HcError::Flow(
                "Boundary key value should not be zero for the spreading".to_owned(),
            ));
        }
        if call < 0 {
            return Err(index_out_of_bounds(i64::from(call), self.rows));
        }
        let number_to_fill = self.max_hmer - call + 1;
        let col = &mut self.matrix[flow * self.rows..(flow + 1) * self.rows];
        let range = call as usize..self.rows;
        let mut total = 0.0;
        for cell in col.get(range.clone()).unwrap_or(&[]) {
            total += *cell;
        }
        let fill = jmath::max(total / f64::from(number_to_fill), FILL);
        for cell in col.get_mut(range).unwrap_or(&mut []) {
            *cell = fill;
        }
        Ok(())
    }

    /// `shiftColumnUp` (:548-556): the column at `flow` moves `shift` rows up; the rows it
    /// leaves at the top get 0 (not 0.001).
    fn shift_column_up(&mut self, flow: usize, shift: usize) {
        let col = &mut self.matrix[flow * self.rows..(flow + 1) * self.rows];
        let rows = col.len();
        for i in 0..rows - shift {
            col[i] = col[i + shift];
        }
        for cell in &mut col[rows - shift..] {
            *cell = 0.0;
        }
    }

    /// `applyAlignment()` (:454-476) on a `tp` read: its direction is already `REFERENCE` and
    /// its format the base format, so it is `applyClipping(0, 0, 0, 0, false)`, which strips
    /// leading and trailing zero flows.
    pub fn apply_alignment(&mut self) -> Result<(), HcError> {
        self.apply_clipping(0, 0, 0, 0, false)
    }

    /// `applyBaseClipping(left, right, spread)` (:563-582): `left` and `right` bases clipped in
    /// flow space. A read left with fewer than 10 bases (of [`length`](Self::length), which
    /// clipping never reduces) is made invalid and not clipped. Either way the trims are
    /// recorded and the read counts as base-clipped.
    pub fn apply_base_clipping(
        &mut self,
        left: i32,
        right: i32,
        spread: bool,
    ) -> Result<(), HcError> {
        let [clip_left, left_hmer_clip] = find_left_clipping(left, &self.flow2base, &self.key);
        let r_key: Vec<i32> = self.key.iter().rev().copied().collect();
        let r_flow2base = key_to_base(&r_key)?;
        let [clip_right, right_hmer_clip] = find_right_clipping(right, &r_flow2base, &r_key);
        if self.length.wrapping_sub(left).wrapping_sub(right) < MINIMAL_READ_LENGTH {
            self.valid = false;
        } else {
            self.apply_clipping(
                clip_left,
                left_hmer_clip,
                clip_right,
                right_hmer_clip,
                spread,
            )?;
            self.valid = true;
        }
        self.base_clipped = true;
        self.trim_left_base = left;
        self.trim_right_base = right;
        Ok(())
    }

    /// `applyClipping` (:584-633): drops `clip_left` flows and `left_hmer_clip` bases of the next
    /// (and the same on the right), then the zero flows this leaves at either end. A boundary
    /// flow that was partly clipped and kept has its column shifted up. With `spread`, both
    /// ends are spread again.
    fn apply_clipping(
        &mut self,
        mut clip_left: i32,
        left_hmer_clip: i32,
        mut clip_right: i32,
        right_hmer_clip: i32,
        spread: bool,
    ) -> Result<(), HcError> {
        let original_length = self.key.len() as i32;
        if clip_left < 0
            || clip_right < 0
            || clip_left >= original_length
            || clip_right >= original_length
        {
            return Err(HcError::Flow(format!(
                "Weird read clip calculated: left/right/keyLength {clip_left}/{clip_right}/{original_length}"
            )));
        }
        let max_plus_2 = self.max_hmer + 2;
        if left_hmer_clip < 0
            || right_hmer_clip < 0
            || left_hmer_clip >= max_plus_2
            || right_hmer_clip >= max_plus_2
        {
            return Err(HcError::Flow(format!(
                "Weird read clip calculated: left/right/maxHmer+2 {left_hmer_clip}/{right_hmer_clip}/{max_plus_2}"
            )));
        }

        let key_at = |key: &[i32], i: i32| -> Result<i32, HcError> {
            usize::try_from(i)
                .ok()
                .and_then(|u| key.get(u).copied())
                .ok_or_else(|| index_out_of_bounds(i64::from(i), key.len()))
        };
        self.key[clip_left as usize] -= left_hmer_clip;
        let mut shift_left = true;
        while key_at(&self.key, clip_left)? == 0 {
            clip_left += 1;
            shift_left = false;
        }
        self.key[(original_length - clip_right - 1) as usize] -= right_hmer_clip;
        let mut shift_right = true;
        while key_at(&self.key, original_length - 1 - clip_right)? == 0 {
            clip_right += 1;
            shift_right = false;
        }

        let (from, to) = (clip_left, original_length - clip_right);
        if from > to {
            // Arrays.copyOfRange's IllegalArgumentException.
            return Err(HcError::Flow(format!("{from} > {to}")));
        }
        let (from, to) = (from as usize, to as usize);
        self.key = self.key[from..to].to_vec();
        self.flow2base = key_to_base(&self.key)?;
        self.flow_order = self.flow_order[from..to].to_vec();
        self.matrix = self.matrix[from * self.rows..to * self.rows].to_vec();

        if shift_left {
            self.shift_column_up(0, left_hmer_clip as usize);
        }
        if shift_right {
            self.shift_column_up(self.key.len() - 1, right_hmer_clip as usize);
        }
        if spread {
            self.spread(first_non_zero(&self.key))?;
            self.spread(last_non_zero(&self.key))?;
        }
        Ok(())
    }

    /// `getProb(flow, hmer)` (:444-447): the cell of `min(hmer, max_hmer)`, at most 1 (a cell
    /// summed from several low-quality bases can exceed it). `hmer` is not negative.
    pub fn prob(&self, flow: usize, hmer: i32) -> f64 {
        let p = self.matrix[flow * self.rows + hmer.min(self.max_hmer) as usize];
        if p <= 1.0 {
            p
        } else {
            1.0
        }
    }

    /// The raw matrix cell of `hmer` (`0..=max_hmer`) at `flow`.
    pub fn cell(&self, hmer: usize, flow: usize) -> f64 {
        self.matrix[flow * self.rows + hmer]
    }

    /// `isValid()`: false after a base clipping that left fewer than 10 bases.
    pub fn is_valid(&self) -> bool {
        self.valid
    }

    /// `isBaseClipped()`.
    pub fn is_base_clipped(&self) -> bool {
        self.base_clipped
    }

    /// `getKey()`.
    pub fn key(&self) -> &[i32] {
        &self.key
    }

    /// The private `flow2base`: per flow, the index of the last base before it.
    pub fn flow2base(&self) -> &[i32] {
        &self.flow2base
    }

    /// `getFlowOrderArray()`: the base of each flow.
    pub fn flow_order(&self) -> &[u8] {
        &self.flow_order
    }

    /// `getMaxHmer()`.
    pub fn max_hmer(&self) -> i32 {
        self.max_hmer
    }

    /// `getKeyLength()` / `getNFlows()`.
    pub fn n_flows(&self) -> usize {
        self.key.len()
    }

    /// `getStart()`: the read's alignment start (0 for an unmapped read), never changed by flow
    /// clipping.
    pub fn start(&self) -> i32 {
        self.start
    }

    /// `getEnd()`: the read's alignment end (0 for an unmapped read).
    pub fn end(&self) -> i32 {
        self.end
    }

    /// `getTrimmedStart()` = `trimLeftBase + getStart()`.
    pub fn trimmed_start(&self) -> i32 {
        self.trim_left_base + self.start
    }

    /// `getTrimmedEnd()` = `getEnd() - trimRightBase`.
    pub fn trimmed_end(&self) -> i32 {
        self.end - self.trim_right_base
    }

    /// `getLength()`: the read's base count, never reduced by flow clipping.
    pub fn length(&self) -> i32 {
        self.length
    }
}
