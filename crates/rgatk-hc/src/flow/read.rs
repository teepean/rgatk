// Ported from GATK 4.6.2.0 FlowBasedRead.java (the tp path and the vestigial kr and ti paths),
// FlowBasedReadUtils.java (hasFlowTags), CigarUtils.java (countClippedBases),
// SAMRecordToGATKReadAdapter.java (getLength), QualityUtils.java (qualToErrorProb) and
// GATKException.java (ReadAttributeTypeMismatch) (Copyright Broad Institute, Inc.; Apache License
// 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// The tag errors and the read's text follow htsjdk 4.2.0 SAMRecord.java (getStringAttribute,
// getByteArrayAttribute, getSignedByteArrayAttribute, toString), SAMUtils.java (fastqToPhred) and
// SequenceUtil.java (reverseComplement) (MIT).

//! GATK's `FlowBasedRead`: the read's flow key and its flow matrix, the probability of each hmer
//! length at each flow, and the clipping that trims it to a haplotype.
//!
//! GATK's defaults of `FlowBasedArgumentCollection` are the only ones (flow mode accepts no
//! other): boundary flows are spread, no matrix mods, no `t0` use and of the matrix filters only
//! `clipProbs`.
//!
//! A read with `tp` takes the production path: an empty cell holds 0.001 (`fillingValue`), and
//! the read is in GATK's `REFERENCE` direction, in the base format, so `applyAlignment` is a
//! clipping of nothing. A read without `tp` takes one of GATK's vestigial paths, which never set
//! `perHmerMinErrorProb`, so an empty cell holds 0:
//! - with `kr`, `readVestigialFlowMatrixFromKR`: the key is `kr` as stored, in the `SYNTHESIS`
//!   direction, with the sparse cells `kh`/`kf`/`kd` (phreds, quantized). `applyAlignment` flips
//!   the key and matrix of a reverse-strand read, then (unless the read also has `ti`) clips the
//!   flows of the CIGAR's leading and trailing hard clips;
//! - otherwise (with `ti`), `readVestigialFlowMatrixFromTI`: the key of the bases, and per hmer
//!   the call's and one neighbour's probability from the quality and `ti` of its first base.
//!
//! GATK's exceptions are `HcError::Flow` with GATK's (or htsjdk's) message; the JDK's array
//! exceptions, whose messages alone say nothing, carry their class name too.

use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::value::Array;
use noodles::sam::alignment::record_buf::data::field::Value;
use rgatk_java::jmath;

use super::collapse::reverse_complement;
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
/// The legacy flow tags `kr`, `ti`, `kh`, `kf` and `kd` (`FLOW_MATRiX_OLD_TAG_KR`, ...).
const KR: Tag = Tag::new(b'k', b'r');
const TI: Tag = Tag::new(b't', b'i');
const KH: Tag = Tag::new(b'k', b'h');
const KF: Tag = Tag::new(b'k', b'f');
const KD: Tag = Tag::new(b'k', b'd');

/// `fbargs.fillingValue` (`FlowBasedArgumentCollection.DEFAULT_FILLING_VALUE`): an empty cell,
/// GATK's `perHmerMinErrorProb`.
const FILL: f64 = 0.001;
/// `MINIMAL_CALL_PROB`.
const MINIMAL_CALL_PROB: f64 = 0.1;
/// `MINIMAL_READ_LENGTH`, GATK's `minimalReadLength` (only `SNVMapper` changes it).
const MINIMAL_READ_LENGTH: i32 = 10;
/// `fbargs.probabilityScalingFactor` (`DEFAULT_PROB_SCALING_FACTOR`) and
/// `fbargs.probabilityQuantization` (`DEFAULT_QUANTIZATION`), of the `kr` path.
const PROB_SCALING_FACTOR: i32 = 10;
const PROB_QUANTIZATION: i32 = 121;
/// `quantizeProbs`' `bin_size`, `6 * probabilityScalingFactor / (float) nQuants`: an `int` over a
/// `float`, so a `float` division, widened to `double`.
const QUANT_BIN_SIZE: f64 = ((6 * PROB_SCALING_FACTOR) as f32 / PROB_QUANTIZATION as f32) as f64;

const FLAG_PAIRED: u16 = 0x1;
const FLAG_UNMAPPED: u16 = 0x4;
const FLAG_REVERSE: u16 = 0x10;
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
/// `t0` that is not a `Z` string, or a character outside 33..=126, one character per byte); GATK
/// does not use the values without `--flow-use-t0-tag`.
fn check_t0(read: &HcRead) -> Result<(), HcError> {
    match read.data.get(&T0) {
        None => Ok(()),
        // one character per byte, as htsjdk reads a Z value
        Some(Value::String(s)) => match s.iter().find(|&&b| !(33..=126).contains(&b)) {
            Some(&b) => Err(HcError::Flow(format!(
                "Invalid fastq character: {}",
                b as char
            ))),
            None => Ok(()),
        },
        Some(other) => Err(HcError::Flow(format!(
            "Value for tag t0 is not a String: class {}",
            java_class(other)
        ))),
    }
}

/// htsjdk's `byte[]` of a `B:c`, `B:C` or `H` value, `None` for any other type; an `H` value
/// that is not hex is `Err` (htsjdk would not have decoded the record).
fn byte_array(name: &str, v: &Value) -> Result<Option<Vec<u8>>, HcError> {
    Ok(match v {
        Value::Array(Array::Int8(v)) => Some(v.iter().map(|&x| x as u8).collect()),
        Value::Array(Array::UInt8(v)) => Some(v.clone()),
        Value::Hex(h) => Some(crate::clipping::hex_to_bytes(h).ok_or_else(|| {
            HcError::Flow(format!(
                "Value for tag {name} is not a valid hex string: {}",
                String::from_utf8_lossy(h)
            ))
        })?),
        _ => None,
    })
}

/// `FlowBasedRead.getAttributeAsIntArray(name, isSigned)` (FlowBasedRead.java:405-430): the
/// read's array `name` as `int`s, `None` when it is absent. A `byte[]` (`B:c`, `B:C`, `H`) is
/// read signed or, without `signed`, as `& 0xff`; a `short[]` or `int[]` as its Java values
/// (signed, whatever the SAM type's sign). Any other type is GATK's `ReadAttributeTypeMismatch`.
fn int_array(
    read: &HcRead,
    tag: Tag,
    name: &str,
    signed: bool,
) -> Result<Option<Vec<i32>>, HcError> {
    let Some(v) = read.data.get(&tag) else {
        return Ok(None);
    };
    if let Some(bytes) = byte_array(name, v)? {
        return Ok(Some(
            bytes
                .into_iter()
                .map(|b| {
                    if signed {
                        i32::from(b as i8)
                    } else {
                        i32::from(b)
                    }
                })
                .collect(),
        ));
    }
    match v {
        Value::Array(Array::Int16(v)) => Ok(Some(v.iter().map(|&x| i32::from(x)).collect())),
        Value::Array(Array::UInt16(v)) => {
            Ok(Some(v.iter().map(|&x| i32::from(x as i16)).collect()))
        }
        Value::Array(Array::Int32(v)) => Ok(Some(v.clone())),
        Value::Array(Array::UInt32(v)) => Ok(Some(v.iter().map(|&x| x as i32).collect())),
        _ => Err(HcError::Flow(format!(
            "Attribute {name} not of (or convertible to) type integer array"
        ))),
    }
}

/// `samRecord.getByteArrayAttribute("ti")` of a read that has `ti`: a `byte[]` of either sign
/// (`B:c`, `B:C` or `H`), as Java's signed bytes.
fn ti_bytes(read: &HcRead) -> Result<Vec<i8>, HcError> {
    let Some(v) = read.data.get(&TI) else {
        return Err(HcError::Internal("ti vanished".to_owned()));
    };
    match byte_array("ti", v)? {
        Some(b) => Ok(b.into_iter().map(|x| x as i8).collect()),
        None => Err(HcError::Flow(format!(
            "Value for tag ti is not a byte[]: class {}",
            java_class(v)
        ))),
    }
}

/// `quantizeProbs(kd)` (FlowBasedRead.java:880-890): each positive phred `p` becomes
/// `(byte) (bin_size * (byte) (p / bin_size) + 1)`, Java's narrowing (`double` to `int`, saturating
/// with NaN as 0, then to `byte`) at both casts.
fn quantize_probs(kd: &mut [i32]) {
    for k in kd.iter_mut().filter(|k| **k > 0) {
        let bin = (f64::from(*k) / QUANT_BIN_SIZE) as i32 as i8;
        *k = i32::from((QUANT_BIN_SIZE * f64::from(bin) + 1.0) as i32 as i8);
    }
}

/// The lengths of the CIGAR's first and last elements where they are hard clips (0 where not):
/// what `findLeftClippingFromCigar` and `findRightClippingFromCigar` clip.
fn cigar_end_hard_clips(cigar: &Cigar) -> (i32, i32) {
    let hard = |e: Option<&(CigarOp, u32)>| match e {
        Some(&(CigarOp::HardClip, len)) => len as i32,
        _ => 0,
    };
    (hard(cigar.first()), hard(cigar.last()))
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
    /// `perHmerMinErrorProb`: an empty cell, 0.001 on the `tp` path and 0 on the vestigial ones.
    min_error: f64,
    /// GATK's direction is `SYNTHESIS` (a `kr` read before `applyAlignment`).
    synthesis: bool,
    /// `isReverseStrand()`.
    reverse: bool,
    /// `isBaseFormat()`: the read has `ti` or `tp`.
    base_format: bool,
    /// The CIGAR's leading and trailing hard clips ([`cigar_end_hard_clips`]).
    cigar_hard_clips: (i32, i32),
}

impl FlowBasedRead {
    /// `new FlowBasedRead(read, order, maxHmer, fbargs)` with GATK's default `fbargs`
    /// (FlowBasedRead.java:199-247). `contig` is the read's reference name, for the text of the
    /// error on a read without flow tags.
    ///
    /// In GATK's order: the flow-tag check; the matrix of `tp` ([`Self::read_tp`]), else of `kr`
    /// ([`Self::read_kr`]), else of `ti` ([`Self::read_ti`]); and the spread of the first and
    /// last non-zero flows at an end without a hard clip (or every end of an unmapped read).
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
        let r = if read.data.get(&TP).is_some() {
            Self::read_tp(read, order, max_hmer)?
        } else if read.data.get(&KR).is_some() {
            Self::read_kr(read, order, max_hmer)?
        } else {
            Self::read_ti(read, order, max_hmer)?
        };
        r.spread_unclipped_ends(read)
    }

    /// The read with `key`, its `flow2base` and flow order, every cell `min_error`
    /// (`new double[maxHmer + 1][key.length]`, a `NegativeArraySizeException` for `max_hmer`
    /// below -1).
    fn with_key(
        read: &HcRead,
        key: Vec<i32>,
        order: &[u8; 4],
        max_hmer: i32,
        min_error: f64,
        synthesis: bool,
    ) -> Result<FlowBasedRead, HcError> {
        let flow2base = key_to_base(&key)?;
        let flow_order = flow_to_base(order, key.len());
        let rows = max_hmer.wrapping_add(1);
        if rows < 0 {
            return Err(HcError::Flow(format!(
                "java.lang.NegativeArraySizeException: {rows}"
            )));
        }
        let rows = rows as usize;
        let n_flows = key.len();
        Ok(FlowBasedRead {
            key,
            flow2base,
            flow_order,
            max_hmer,
            rows,
            matrix: vec![min_error; rows * n_flows],
            valid: true,
            base_clipped: false,
            trim_left_base: 0,
            trim_right_base: 0,
            start: read_start(read),
            end: read_end(read),
            length: read.bases.len() as i32,
            min_error,
            synthesis,
            reverse: read.flags & FLAG_REVERSE != 0,
            base_format: read.data.get(&TI).is_some() || read.data.get(&TP).is_some(),
            cigar_hard_clips: cigar_end_hard_clips(&read.cigar),
        })
    }

    /// The constructor's last step (FlowBasedRead.java:229-237): unless the read is mapped with a
    /// hard clip at that end, the first and the last non-zero flow are spread.
    fn spread_unclipped_ends(mut self, read: &HcRead) -> Result<FlowBasedRead, HcError> {
        if read.flags & FLAG_UNMAPPED != 0 || count_hard_clipped_bases(&read.cigar, true)? == 0 {
            self.spread(first_non_zero(&self.key))?;
        }
        if read.flags & FLAG_UNMAPPED != 0 || count_hard_clipped_bases(&read.cigar, false)? == 0 {
            self.spread(last_non_zero(&self.key))?;
        }
        Ok(self)
    }

    /// `readFlowMatrix` (:275-348), the production path: the key of the bases as they are (soft
    /// clips included); the matrix, every cell 0.001 (with no rows, GATK's index error); the
    /// `tp` and `t0` checks; per flow, `tp`'s probabilities (a cell exactly 0.001 is replaced,
    /// any other added to), then the call's probability `max(0.1, 1 - Σ rows 0..max_hmer)`; and
    /// `clipProbs`.
    fn read_tp(read: &HcRead, order: &[u8; 4], max_hmer: i32) -> Result<FlowBasedRead, HcError> {
        let key = base_array_to_key(&read.bases, order)?;
        let mut r = Self::with_key(read, key, order, max_hmer, FILL, false)?;
        if r.rows == 0 {
            // Arrays.fill(flowMatrix[0], ...) on a matrix of no rows.
            return Err(index_out_of_bounds(0, 0));
        }
        let rows = r.rows;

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
        for i in 0..r.key.len() {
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
        Ok(r)
    }

    /// `readVestigialFlowMatrixFromKR` (:1066-1106): the key is `kr` (signed), in the synthesis
    /// direction; every cell 0. `kh` (signed), `kf` (`& 0xff` for bytes) and `kd` (signed), each
    /// optional, get one more entry per flow (its call, the flow, phred 0); the phreds are
    /// quantized and become `max(10^(-kd / 10), 0)`; each entry puts its probability on the cell
    /// of its flow and hmer (`kh & 0xff`, above `max_hmer` the last row) when larger
    /// (`fillFlowMatrix`, :482-495); then `clipProbs`.
    fn read_kr(read: &HcRead, order: &[u8; 4], max_hmer: i32) -> Result<FlowBasedRead, HcError> {
        let key = int_array(read, KR, "kr", true)?
            .ok_or_else(|| HcError::Internal("kr vanished".to_owned()))?;
        let mut r = Self::with_key(read, key, order, max_hmer, 0.0, true)?;
        let mut kh = int_array(read, KH, "kh", true)?.unwrap_or_default();
        let mut kf = int_array(read, KF, "kf", false)?.unwrap_or_default();
        let mut kd = int_array(read, KD, "kd", true)?.unwrap_or_default();
        let n_flows = r.key.len();
        kh.extend_from_slice(&r.key);
        kf.extend(0..n_flows as i32);
        kd.extend(std::iter::repeat_n(0, n_flows));
        quantize_probs(&mut kd);
        // phredToProb (:984-991)
        let kd_probs: Vec<f64> = kd
            .iter()
            .map(|&k| {
                let p = jmath::pow(
                    10.0,
                    f64::from(k.wrapping_neg()) / f64::from(PROB_SCALING_FACTOR),
                );
                jmath::max(p, r.min_error)
            })
            .collect();
        // fillFlowMatrix, in Java's order of evaluation: kf[i], the row, the flow, kdProbs[i]
        for (i, &h) in kh.iter().enumerate() {
            let pos = *kf
                .get(i)
                .ok_or_else(|| index_out_of_bounds(i as i64, kf.len()))?;
            let hmer = h & 0xff;
            let row = if hmer > max_hmer { max_hmer } else { hmer };
            if row < 0 || row as usize >= r.rows {
                return Err(index_out_of_bounds(i64::from(row), r.rows));
            }
            if pos < 0 || pos as usize >= n_flows {
                return Err(index_out_of_bounds(i64::from(pos), n_flows));
            }
            let p = *kd_probs
                .get(i)
                .ok_or_else(|| index_out_of_bounds(i as i64, kd_probs.len()))?;
            let cell = &mut r.matrix[pos as usize * r.rows + row as usize];
            *cell = jmath::max(*cell, p);
        }
        r.clip_probs();
        Ok(r)
    }

    /// `readVestigialFlowMatrixFromTI` (:999-1062): the key of the bases; every cell 0; each
    /// quality's error probability doubled (`qualToErrorProb`, which rejects a negative quality).
    /// Per flow, with `run` its call and `q` its first base's quality: a 1-mer halves its
    /// probability `p`; the call's cell (if `run <= max_hmer`) is `max(0.1, 1 - p)` (1 for a zero
    /// flow); unless `q` is 40, the cell of `run - 1` (`ti` 0) or `run + 1` gets `p` over the
    /// call's cell, which then becomes itself over itself. Then `clipProbs`.
    fn read_ti(read: &HcRead, order: &[u8; 4], max_hmer: i32) -> Result<FlowBasedRead, HcError> {
        let key = base_array_to_key(&read.bases, order)?;
        let mut r = Self::with_key(read, key, order, max_hmer, 0.0, false)?;
        let rows = r.rows;
        let quals: Vec<i8> = read.quals.iter().map(|&q| q as i8).collect();
        let ti = ti_bytes(read)?;
        let mut probs = Vec::with_capacity(quals.len());
        for &q in &quals {
            let q = f64::from(q);
            if q < 0.0 {
                return Err(HcError::Flow(format!("qual must be >= 0.0 but got {q:?}")));
            }
            probs.push(jmath::pow(10.0, q / -10.0) * 2.0);
        }
        let at = |v_len: usize, i: i32| -> Result<usize, HcError> {
            usize::try_from(i)
                .ok()
                .filter(|&u| u < v_len)
                .ok_or_else(|| index_out_of_bounds(i64::from(i), v_len))
        };
        let mut qual_ofs: i32 = 0;
        for i in 0..r.key.len() {
            let run = r.key[i];
            if run == 1 {
                let o = at(probs.len(), qual_ofs)?;
                probs[o] /= 2.0;
            }
            // run is never negative (a key of bases), so its cell exists when run <= max_hmer
            let call = i * rows + run as usize;
            if run <= max_hmer {
                r.matrix[call] = if run > 0 {
                    1.0 - probs[at(probs.len(), qual_ofs)?]
                } else {
                    1.0
                };
                r.matrix[call] = jmath::max(MINIMAL_CALL_PROB, r.matrix[call]);
            }
            if run != 0 {
                if quals[at(quals.len(), qual_ofs)?] != 40 {
                    let run1 = if ti[at(ti.len(), qual_ofs)?] == 0 {
                        run - 1
                    } else {
                        run + 1
                    };
                    if run1 <= max_hmer && run <= max_hmer {
                        r.matrix[i * rows + run1 as usize] =
                            probs[at(probs.len(), qual_ofs)?] / r.matrix[call];
                    }
                    if run <= max_hmer {
                        r.matrix[call] /= r.matrix[call];
                    }
                }
                qual_ofs += run;
            }
        }
        r.clip_probs();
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

    /// `clipProbs` (:821-831): a cell of rows `0..max_hmer` at most `3 · min_error` (0.003 on
    /// the `tp` path), not the flow's call, becomes `min_error`.
    fn clip_probs(&mut self) {
        let threshold = self.min_error * 3.0;
        for i in 0..self.max_hmer.max(0) as usize {
            for j in 0..self.key.len() {
                let cell = &mut self.matrix[j * self.rows + i];
                if *cell <= threshold && self.key[j] != i as i32 {
                    *cell = self.min_error;
                }
            }
        }
    }

    /// `spreadFlowLengthProbsAcrossCountsAtFlow` (:253-270): the rows from the flow's call up to
    /// `max_hmer` all get their mean (at least `min_error`), summed in row order.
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
        let fill = jmath::max(total / f64::from(number_to_fill), self.min_error);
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

    /// `applyAlignment()` (:454-476). A read in the `SYNTHESIS` direction (a `kr` read) on the
    /// reverse strand has its matrix (`flipMatrix`, :520-524) and key reversed and its flow order
    /// reverse-complemented. Outside the base format (a `kr` read without `ti`), the flows of the
    /// CIGAR's leading and trailing hard clips are then clipped (`findLeftClippingFromCigar`,
    /// `findRightClippingFromCigar`, :635-675); otherwise `applyClipping(0, 0, 0, 0, false)` strips
    /// only leading and trailing zero flows. The read is then in the `REFERENCE` direction.
    pub fn apply_alignment(&mut self) -> Result<(), HcError> {
        if self.synthesis && self.reverse {
            let rows = self.rows;
            let mut flipped = Vec::with_capacity(self.matrix.len());
            for col in self.matrix.chunks(rows.max(1)).rev() {
                flipped.extend_from_slice(col);
            }
            if rows > 0 {
                self.matrix = flipped;
            }
            self.key.reverse();
            self.flow2base = key_to_base(&self.key)?;
            self.flow_order = reverse_complement(&self.flow_order);
        }
        let ([clip_left, left_hmer_clip], [clip_right, right_hmer_clip]) = if self.base_format {
            ([0, 0], [0, 0])
        } else {
            let (left, right) = self.cigar_hard_clips;
            let left = find_left_clipping(left, &self.flow2base, &self.key);
            let right = if right == 0 {
                [0, 0]
            } else {
                let r_key: Vec<i32> = self.key.iter().rev().copied().collect();
                let r_flow2base = key_to_base(&r_key)?;
                find_right_clipping(right, &r_flow2base, &r_key)
            };
            (left, right)
        };
        self.apply_clipping(
            clip_left,
            left_hmer_clip,
            clip_right,
            right_hmer_clip,
            false,
        )?;
        self.synthesis = false;
        Ok(())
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
            if self.rows == 0 {
                // flowMatrix[0].length on a matrix of no rows (a vestigial read at mc -1).
                return Err(index_out_of_bounds(0, 0));
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    fn read_with_t0(t0: &[u8]) -> HcRead {
        let mut data = noodles::sam::alignment::record_buf::Data::default();
        data.insert(T0, Value::String(t0.to_vec().into()));
        HcRead {
            name: b"r".to_vec(),
            flags: 0,
            contig: 0,
            start: 1,
            end: 1,
            cigar: vec![(CigarOp::Match, 1)],
            bases: b"A".to_vec(),
            quals: vec![30],
            mapq: 60,
            mate_contig: None,
            mate_start: None,
            template_len: 0,
            data,
        }
    }

    /// htsjdk reads a `Z` value one character per byte (as `clipping`'s attributes do), so a
    /// byte outside 33..=126 is named as that byte's character, never a UTF-8 decoding of it.
    #[test]
    fn t0_is_one_character_per_byte() {
        assert!(check_t0(&read_with_t0(b"!~I")).is_ok());
        let message = |t0: &[u8]| match check_t0(&read_with_t0(t0)) {
            Err(HcError::Flow(m)) => m,
            other => panic!("{t0:?}: {other:?}"),
        };
        // "é" in UTF-8: its first byte, 0xC3, is the first bad character
        assert_eq!(message("Ié".as_bytes()), "Invalid fastq character: \u{c3}");
        // not UTF-8 at all
        assert_eq!(message(b"I\xff"), "Invalid fastq character: \u{ff}");
        assert_eq!(message(b"I I"), "Invalid fastq character:  ");
    }
}
