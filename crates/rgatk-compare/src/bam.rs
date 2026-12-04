//! BAM comparison: records in file order, header as parsed records.

use crate::alignment::AlignmentReader;
use anyhow::Result;
use noodles::sam;
use noodles::sam::alignment::record_buf::data::field::{value::Array, Value};
use noodles::sam::alignment::{Record, RecordBuf};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Maximum number of record diffs kept in `record_diffs`.
const MAX_RECORD_DIFFS: usize = 50;

#[derive(Debug, Default)]
pub struct BamDiff {
    pub records_compared: u64,
    pub header_diffs: Vec<String>,
    /// The first 50 record diffs.
    pub record_diffs: Vec<String>,
    /// Total number of record diffs (including those not kept).
    pub record_diff_count: u64,
}

impl BamDiff {
    pub fn is_empty(&self) -> bool {
        self.header_diffs.is_empty() && self.record_diff_count == 0
    }

    fn record(&mut self, msg: String) {
        self.record_diff_count += 1;
        if self.record_diffs.len() < MAX_RECORD_DIFFS {
            self.record_diffs.push(msg);
        }
    }
}

/// A tag value with integer widths normalised to i64 and floats as bit patterns.
#[derive(Debug, PartialEq)]
enum NVal {
    Int(i64),
    Float(u32),
    Char(u8),
    Str(String),
    Hex(String),
    IntArray(Vec<i64>),
    FloatArray(Vec<u32>),
}

fn normalise(v: &Value) -> NVal {
    match v {
        Value::Character(c) => NVal::Char(*c),
        Value::Int8(n) => NVal::Int(i64::from(*n)),
        Value::UInt8(n) => NVal::Int(i64::from(*n)),
        Value::Int16(n) => NVal::Int(i64::from(*n)),
        Value::UInt16(n) => NVal::Int(i64::from(*n)),
        Value::Int32(n) => NVal::Int(i64::from(*n)),
        Value::UInt32(n) => NVal::Int(i64::from(*n)),
        Value::Float(f) => NVal::Float(f.to_bits()),
        Value::String(s) => NVal::Str(s.to_string()),
        Value::Hex(s) => NVal::Hex(s.to_string()),
        Value::Array(a) => match a {
            Array::Int8(x) => NVal::IntArray(x.iter().map(|&n| i64::from(n)).collect()),
            Array::UInt8(x) => NVal::IntArray(x.iter().map(|&n| i64::from(n)).collect()),
            Array::Int16(x) => NVal::IntArray(x.iter().map(|&n| i64::from(n)).collect()),
            Array::UInt16(x) => NVal::IntArray(x.iter().map(|&n| i64::from(n)).collect()),
            Array::Int32(x) => NVal::IntArray(x.iter().map(|&n| i64::from(n)).collect()),
            Array::UInt32(x) => NVal::IntArray(x.iter().map(|&n| i64::from(n)).collect()),
            Array::Float(x) => NVal::FloatArray(x.iter().map(|f| f.to_bits()).collect()),
        },
    }
}

fn tags(r: &RecordBuf) -> BTreeMap<String, NVal> {
    r.data()
        .iter()
        .map(|(t, v)| {
            (
                String::from_utf8_lossy(t.as_ref()).into_owned(),
                normalise(v),
            )
        })
        .collect()
}

fn header_lines(h: &sam::Header) -> Result<Vec<String>> {
    let mut w = sam::io::Writer::new(Vec::new());
    w.write_header(h)?;
    Ok(String::from_utf8(w.into_inner())?
        .lines()
        .map(str::to_owned)
        .collect())
}

/// Parse a header line into (record type, canonical field list). Field order
/// within a line is irrelevant; @CO is kept verbatim; @PG keeps only ID/PN/PP.
fn canonical(line: &str) -> (String, String) {
    let mut parts = line.split('\t');
    let kind = parts.next().unwrap_or("").to_owned();
    if kind == "@CO" {
        return (kind, line.to_owned());
    }
    let mut fields: Vec<&str> = parts.collect();
    if kind == "@PG" {
        fields.retain(|f| ["ID:", "PN:", "PP:"].iter().any(|p| f.starts_with(p)));
    }
    fields.sort_unstable();
    (kind.clone(), format!("{kind}\t{}", fields.join("\t")))
}

fn diff_headers(e: &sam::Header, a: &sam::Header) -> Result<Vec<String>> {
    let (mut le, mut la) = (header_lines(e)?, header_lines(a)?);
    align_m5(&mut le, &mut la);
    let canon =
        |ls: &[String]| -> Vec<(String, String)> { ls.iter().map(|l| canonical(l)).collect() };
    let (ce, ca) = (canon(&le), canon(&la));
    let mut diffs = Vec::new();
    for kind in ["@HD", "@SQ", "@RG", "@PG", "@CO"] {
        let xe: Vec<&String> = ce
            .iter()
            .filter(|(k, _)| k == kind)
            .map(|(_, l)| l)
            .collect();
        let xa: Vec<&String> = ca
            .iter()
            .filter(|(k, _)| k == kind)
            .map(|(_, l)| l)
            .collect();
        if xe.len() != xa.len() {
            diffs.push(format!(
                "header {kind}: record count expected {}, actual {}",
                xe.len(),
                xa.len()
            ));
        }
        for i in 0..xe.len().min(xa.len()) {
            if xe[i] != xa[i] {
                diffs.push(format!(
                    "header {kind} record {i}: expected {:?}, actual {:?}",
                    xe[i], xa[i]
                ));
            }
        }
    }
    Ok(diffs)
}

fn name(r: &RecordBuf) -> String {
    r.name()
        .map(|n| n.to_string())
        .unwrap_or_else(|| "*".into())
}

fn diff_record(idx: u64, e: &RecordBuf, a: &RecordBuf, out: &mut BamDiff) {
    let id = format!("record {idx} ({})", name(e));
    let mut chk = |field: &str, x: String, y: String| {
        if x != y {
            out.record(format!("{id}: {field} expected {x}, actual {y}"));
        }
    };
    chk("QNAME", name(e), name(a));
    chk(
        "FLAG",
        format!("{}", e.flags().bits()),
        format!("{}", a.flags().bits()),
    );
    chk(
        "RNAME",
        format!("{:?}", e.reference_sequence_id()),
        format!("{:?}", a.reference_sequence_id()),
    );
    chk(
        "POS",
        format!("{:?}", e.alignment_start().map(usize::from)),
        format!("{:?}", a.alignment_start().map(usize::from)),
    );
    chk(
        "MAPQ",
        format!("{:?}", e.mapping_quality().map(u8::from)),
        format!("{:?}", a.mapping_quality().map(u8::from)),
    );
    chk(
        "CIGAR",
        format!("{:?}", e.cigar().as_ref()),
        format!("{:?}", a.cigar().as_ref()),
    );
    chk(
        "RNEXT",
        format!("{:?}", e.mate_reference_sequence_id()),
        format!("{:?}", a.mate_reference_sequence_id()),
    );
    chk(
        "PNEXT",
        format!("{:?}", e.mate_alignment_start().map(usize::from)),
        format!("{:?}", a.mate_alignment_start().map(usize::from)),
    );
    chk(
        "TLEN",
        e.template_length().to_string(),
        a.template_length().to_string(),
    );
    let seq = |r: &RecordBuf| String::from_utf8_lossy(r.sequence().as_ref()).into_owned();
    chk("SEQ", seq(e), seq(a));
    chk(
        "QUAL",
        format!("{:?}", e.quality_scores().as_ref()),
        format!("{:?}", a.quality_scores().as_ref()),
    );
    let (te, ta) = (tags(e), tags(a));
    for k in te.keys().chain(ta.keys().filter(|k| !te.contains_key(*k))) {
        if te.get(k) != ta.get(k) {
            out.record(format!(
                "{id}: tag {k} expected {:?}, actual {:?}",
                te.get(k),
                ta.get(k)
            ));
        }
    }
}

/// Comparison options.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BamDiffOptions {
    /// Compare each record's auxiliary fields including their type codes (`XA:c:5` differs from
    /// `XA:i:5`): in stored order when both files have the same format, as a tag-sorted set when
    /// the formats differ (CRAM decoding places `RG` last). Default: compare tag values only.
    pub strict_tags: bool,
    /// Reference FASTA, required for CRAM files.
    pub reference: Option<PathBuf>,
    /// Compare records only, skipping the header.
    pub records_only: bool,
}

impl BamDiffOptions {
    /// Strict tags, no reference, header compared.
    pub const STRICT: BamDiffOptions = BamDiffOptions {
        strict_tags: true,
        reference: None,
        records_only: false,
    };
}

/// Compare two alignment files (lenient tags): header, then records in file order.
pub fn diff_bams(expected: &Path, actual: &Path) -> Result<BamDiff> {
    diff_bams_with(expected, actual, &BamDiffOptions::default())
}

/// The auxiliary fields of a record as `TAG:type:value` strings, in stored order, with the exact
/// type code (`B` arrays as `B:<subtype>,v1,v2`).
fn strict_tags(r: &dyn Record) -> Result<Vec<String>> {
    use noodles::sam::alignment::record::data::field::value::Array as A;
    use noodles::sam::alignment::record::data::field::Value as V;
    fn arr<T: std::fmt::Display>(
        sub: char,
        it: impl Iterator<Item = std::io::Result<T>>,
    ) -> Result<String> {
        let mut s = format!("B:{sub}");
        for v in it {
            s.push_str(&format!(",{}", v?));
        }
        Ok(s)
    }
    let mut out = Vec::new();
    for f in r.data().iter() {
        let (tag, v) = f?;
        let tv = match v {
            V::Character(c) => format!("A:{}", c as char),
            V::Int8(n) => format!("c:{n}"),
            V::UInt8(n) => format!("C:{n}"),
            V::Int16(n) => format!("s:{n}"),
            V::UInt16(n) => format!("S:{n}"),
            V::Int32(n) => format!("i:{n}"),
            V::UInt32(n) => format!("I:{n}"),
            V::Float(x) => format!("f:{:#010x}", x.to_bits()),
            V::String(s) => format!("Z:{}", String::from_utf8_lossy(s)),
            V::Hex(s) => format!("H:{}", String::from_utf8_lossy(s.as_ref())),
            V::Array(a) => match a {
                A::Int8(x) => arr('c', x.iter())?,
                A::UInt8(x) => arr('C', x.iter())?,
                A::Int16(x) => arr('s', x.iter())?,
                A::UInt16(x) => arr('S', x.iter())?,
                A::Int32(x) => arr('i', x.iter())?,
                A::UInt32(x) => arr('I', x.iter())?,
                A::Float(x) => arr(
                    'f',
                    x.iter()
                        .map(|f| f.map(|v| format!("{:#010x}", v.to_bits()))),
                )?,
            },
        };
        out.push(format!("{}:{tv}", String::from_utf8_lossy(tag.as_ref())));
    }
    Ok(out)
}

/// `@SQ M5` is compared only when both headers carry it for the sequence (noodles adds it when
/// writing CRAM where GATK adds none): drops `M5:` from `@SQ` lines unless both sides have it.
fn align_m5(e: &mut [String], a: &mut [String]) {
    let sq = |l: &String| l.starts_with("@SQ\t");
    let m5 = |l: &str| -> Option<String> {
        l.split('\t')
            .find(|f| f.starts_with("M5:"))
            .map(str::to_owned)
    };
    let strip = |l: &mut String| {
        *l = l
            .split('\t')
            .filter(|f| !f.starts_with("M5:"))
            .collect::<Vec<_>>()
            .join("\t");
    };
    let ie: Vec<usize> = (0..e.len()).filter(|&i| sq(&e[i])).collect();
    let ia: Vec<usize> = (0..a.len()).filter(|&i| sq(&a[i])).collect();
    for (&i, &j) in ie.iter().zip(&ia) {
        if m5(&e[i]).is_none() || m5(&a[j]).is_none() {
            strip(&mut e[i]);
            strip(&mut a[j]);
        }
    }
}

/// Compare two BAM/CRAM files (format by magic): header, then records in file order.
pub fn diff_bams_with(expected: &Path, actual: &Path, opts: &BamDiffOptions) -> Result<BamDiff> {
    let reference = opts.reference.as_deref();
    let mut re = AlignmentReader::open(expected, reference)?;
    let mut ra = AlignmentReader::open(actual, reference)?;
    let same_format = re.format() == ra.format();
    let mut out = BamDiff::default();
    if !opts.records_only {
        out.header_diffs = diff_headers(re.header(), ra.header())?;
    }
    let mut idx = 0u64;
    loop {
        match (re.next_record()?, ra.next_record()?) {
            (None, None) => break,
            (Some(e), Some(a)) => {
                diff_record(idx, &e, &a, &mut out);
                if opts.strict_tags {
                    let (mut te, mut ta) = (strict_tags(&e)?, strict_tags(&a)?);
                    if !same_format {
                        te.sort_unstable();
                        ta.sort_unstable();
                    }
                    if te != ta {
                        out.record(format!(
                            "record {idx} ({}): aux fields (strict) expected [{}], actual [{}]",
                            name(&e),
                            te.join(" "),
                            ta.join(" ")
                        ));
                    }
                }
                out.records_compared += 1;
            }
            (Some(e), None) => {
                out.record(format!(
                    "record count mismatch: actual ended at record {idx}; expected has more (next {})",
                    name(&e)
                ));
                break;
            }
            (None, Some(a)) => {
                out.record(format!(
                    "record count mismatch: expected ended at record {idx}; actual has more (next {})",
                    name(&a)
                ));
                break;
            }
        }
        idx += 1;
    }
    Ok(out)
}
