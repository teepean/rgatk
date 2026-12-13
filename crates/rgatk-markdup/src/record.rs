//! BAM record helpers: header lookups, tag accessors and `FlowRead` construction.
use std::collections::HashMap;
use std::io;

use bstr::BStr;
use noodles::bam;
use noodles::core::Position;
use noodles::sam;
use noodles::sam::alignment::record::cigar::op::Kind as CigarOp;
use noodles::sam::alignment::record::data::field::{Tag, Value};
use noodles::sam::alignment::record::Flags;
use noodles::sam::header::record::value::map::header::tag as hd_tag;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag_key;

use crate::error::MarkDupError;
use crate::flow::{self, FlowRead, TmTag};
use crate::geometry;

const TM: Tag = Tag::new(b't', b'm');

#[derive(Debug, Clone)]
struct ReadGroupInfo {
    id: Vec<u8>,
    library: Option<Vec<u8>>,
    flow_order: Option<Vec<u8>>,
}

/// Header-derived lookups used per record.
#[derive(Debug, Clone)]
pub struct HeaderInfo {
    /// @RG records in header order.
    read_groups: Vec<ReadGroupInfo>,
    by_id: HashMap<Vec<u8>, usize>,
    /// Index of the first @RG (header order) with an FO.
    first_flow_order: Option<usize>,
    reference_names: Vec<Vec<u8>>,
    sort_order: Option<Vec<u8>>,
}

impl HeaderInfo {
    pub fn new(header: &sam::Header) -> Self {
        let mut read_groups = Vec::new();
        let mut by_id = HashMap::new();
        let mut first_flow_order = None;
        for (id, rg) in header.read_groups() {
            let lb = rg
                .other_fields()
                .get(&rg_tag_key::LIBRARY)
                .map(|v| v.to_vec());
            let fo = rg
                .other_fields()
                .get(&rg_tag_key::FLOW_ORDER)
                .map(|v| v.to_vec());
            if fo.is_some() && first_flow_order.is_none() {
                first_flow_order = Some(read_groups.len());
            }
            by_id.entry(id.to_vec()).or_insert(read_groups.len());
            read_groups.push(ReadGroupInfo {
                id: id.to_vec(),
                library: lb,
                flow_order: fo,
            });
        }
        let reference_names = header
            .reference_sequences()
            .keys()
            .map(|k| k.to_vec())
            .collect();
        let sort_order = header
            .header()
            .and_then(|h| h.other_fields().get(&hd_tag::SORT_ORDER))
            .map(|v| v.to_vec());
        HeaderInfo {
            read_groups,
            by_id,
            first_flow_order,
            reference_names,
            sort_order,
        }
    }

    /// `@HD SO` value, if any.
    pub fn sort_order(&self) -> Option<&[u8]> {
        self.sort_order.as_deref()
    }

    /// (RG ID, LB) pairs in header order, for `LibraryIdGenerator::new`.
    pub fn library_pairs(&self) -> Vec<(String, Option<String>)> {
        self.read_groups
            .iter()
            .map(|g| {
                (
                    String::from_utf8_lossy(&g.id).into_owned(),
                    g.library
                        .as_ref()
                        .map(|l| String::from_utf8_lossy(l).into_owned()),
                )
            })
            .collect()
    }

    /// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:470
    /// (FlowOrder constructor): the record's read group FO if that group exists and has one,
    /// else the first @RG with an FO, else none.
    pub fn flow_order(&self, rg: Option<&[u8]>) -> Option<&[u8]> {
        if let Some(i) = rg.and_then(|id| self.by_id.get(id)) {
            if let Some(fo) = &self.read_groups[*i].flow_order {
                return Some(fo);
            }
        }
        self.first_flow_order
            .and_then(|i| self.read_groups[i].flow_order.as_deref())
    }

    /// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicates.java:676-691:
    /// the count of @RG records before the first one whose ID equals `rg` (the @RG count when
    /// none matches; 0 when the record has no RG). Java `short` arithmetic.
    pub fn read_group_index(&self, rg: Option<&[u8]>) -> i16 {
        let mut n: i16 = 0;
        if let Some(rg) = rg {
            for g in &self.read_groups {
                if g.id.as_slice() == rg {
                    break;
                } else {
                    n = n.wrapping_add(1);
                }
            }
        }
        n
    }

    /// htsjdk SAMRecord.getContig / getReferenceName: "*" when the index is -1 or unknown.
    pub fn reference_name(&self, index: i32) -> &[u8] {
        usize::try_from(index)
            .ok()
            .and_then(|i| self.reference_names.get(i))
            .map(|v| v.as_slice())
            .unwrap_or(b"*")
    }
}

/// The BAM record accessors the helpers below use, so they work on both `bam::Record`
/// (pass 1, read through noodles) and `bam::RecordRef` (pass 2, raw blocks).
pub trait BamRecord {
    fn flags(&self) -> Flags;
    fn name(&self) -> Option<&BStr>;
    fn reference_sequence_id(&self) -> Option<io::Result<usize>>;
    fn mate_reference_sequence_id(&self) -> Option<io::Result<usize>>;
    fn alignment_start(&self) -> Option<io::Result<Position>>;
    fn cigar(&self) -> bam::record::Cigar<'_>;
    fn sequence(&self) -> bam::record::Sequence<'_>;
    /// Empty when BAM marks the qualities missing.
    fn quality_scores(&self) -> bam::record::QualityScores<'_>;
    fn data(&self) -> bam::record::Data<'_>;
}

macro_rules! impl_bam_record {
    ($t:ty) => {
        impl BamRecord for $t {
            fn flags(&self) -> Flags {
                <$t>::flags(self)
            }
            fn name(&self) -> Option<&BStr> {
                <$t>::name(self)
            }
            fn reference_sequence_id(&self) -> Option<io::Result<usize>> {
                <$t>::reference_sequence_id(self)
            }
            fn mate_reference_sequence_id(&self) -> Option<io::Result<usize>> {
                <$t>::mate_reference_sequence_id(self)
            }
            fn alignment_start(&self) -> Option<io::Result<Position>> {
                <$t>::alignment_start(self)
            }
            fn cigar(&self) -> bam::record::Cigar<'_> {
                <$t>::cigar(self)
            }
            fn sequence(&self) -> bam::record::Sequence<'_> {
                <$t>::sequence(self)
            }
            fn quality_scores(&self) -> bam::record::QualityScores<'_> {
                <$t>::quality_scores(self)
            }
            fn data(&self) -> bam::record::Data<'_> {
                <$t>::data(self)
            }
        }
    };
}

impl_bam_record!(bam::Record);
impl_bam_record!(bam::RecordRef<'_>);

fn bam_err(e: io::Error) -> MarkDupError {
    MarkDupError::Bam(e.to_string())
}

/// htsjdk getReadName: BAM stores a missing name as "*".
pub fn read_name(rec: &impl BamRecord) -> &[u8] {
    rec.name().map(|n| n.as_ref()).unwrap_or(b"*")
}

/// htsjdk getReferenceIndex (-1 when unset).
pub fn reference_index(rec: &impl BamRecord) -> Result<i32, MarkDupError> {
    match rec.reference_sequence_id().transpose().map_err(bam_err)? {
        Some(i) => Ok(i as i32),
        None => Ok(-1),
    }
}

/// htsjdk getMateReferenceIndex (-1 when unset).
pub fn mate_reference_index(rec: &impl BamRecord) -> Result<i32, MarkDupError> {
    match rec
        .mate_reference_sequence_id()
        .transpose()
        .map_err(bam_err)?
    {
        Some(i) => Ok(i as i32),
        None => Ok(-1),
    }
}

/// htsjdk getAlignmentStart (0 when unset).
pub fn alignment_start(rec: &impl BamRecord) -> Result<i32, MarkDupError> {
    match rec.alignment_start().transpose().map_err(bam_err)? {
        Some(p) => Ok(usize::from(p) as i32),
        None => Ok(0),
    }
}

/// The value htsjdk sees for `tag`: its attribute list keeps the LAST of repeated tags
/// (htsjdk/src/main/java/htsjdk/samtools/BinaryTagCodec.java:269 `readTags` via
/// SAMBinaryTagAndValue.insert). Every field is decoded, as htsjdk does.
fn last_value(rec: &impl BamRecord, tag: Tag) -> Option<io::Result<Value<'_>>> {
    let mut found = None;
    for field in rec.data().iter() {
        match field {
            Ok((t, v)) if t == tag => found = Some(Ok(v)),
            Ok(_) => {}
            Err(e) => return Some(Err(e)),
        }
    }
    found
}

/// A `Z` tag read as Java does with getStringAttribute / `(String) getAttribute`:
/// `Ok(None)` if absent, an error if present with another type.
fn string_tag(rec: &impl BamRecord, tag: Tag) -> Result<Option<&[u8]>, MarkDupError> {
    match last_value(rec, tag) {
        None => Ok(None),
        Some(Err(e)) => Err(bam_err(e)),
        Some(Ok(Value::String(s))) => Ok(Some(s.as_ref())),
        Some(Ok(_)) => Err(MarkDupError::NonStringTag {
            read: String::from_utf8_lossy(read_name(rec)).into_owned(),
            tag: String::from_utf8_lossy(tag.as_ref()).into_owned(),
        }),
    }
}

/// The record's `RG` value (htsjdk `(String) rec.getAttribute("RG")`; a non-string value is an
/// error, as Java's cast / getStringAttribute throw).
pub fn rg_tag(rec: &impl BamRecord) -> Result<Option<&[u8]>, MarkDupError> {
    string_tag(rec, Tag::READ_GROUP)
}

/// The record's `PG` value as Java sees it (htsjdk getStringAttribute("PG")). htsjdk decodes BAM
/// strings one byte per char (StringUtil.bytesToString), i.e. as ISO-8859-1.
pub fn pg_tag(rec: &impl BamRecord) -> Result<Option<String>, MarkDupError> {
    Ok(pg_tag_bytes(rec)?.map(latin1))
}

/// Raw bytes of the record's `PG` value (see [`pg_tag`]).
pub fn pg_tag_bytes(rec: &impl BamRecord) -> Result<Option<&[u8]>, MarkDupError> {
    string_tag(rec, Tag::PROGRAM)
}

/// htsjdk StringUtil.bytesToString: each byte becomes the char with that code point.
pub fn latin1(b: &[u8]) -> String {
    b.iter().map(|&c| c as char).collect()
}

fn tm_tag(rec: &impl BamRecord) -> Result<TmTag<'_>, MarkDupError> {
    match last_value(rec, TM) {
        None => Ok(TmTag::Absent),
        Some(Err(e)) => Err(bam_err(e)),
        Some(Ok(Value::String(s))) => Ok(TmTag::String(s.as_ref())),
        Some(Ok(_)) => Ok(TmTag::NonString),
    }
}

/// htsjdk SAMRecord.toString(), used in Picard error messages.
pub fn describe(rec: &impl BamRecord, info: &HeaderInfo) -> Result<String, MarkDupError> {
    let mut s = String::from_utf8_lossy(read_name(rec)).into_owned();
    let flags = rec.flags();
    if flags.is_segmented() {
        s.push_str(if flags.is_first_segment() {
            " 1/2"
        } else {
            " 2/2"
        });
    }
    s.push_str(&format!(" {}b", rec.sequence().len()));
    if flags.is_unmapped() {
        s.push_str(" unmapped read.");
    } else {
        let mut cigar = Vec::new();
        collect_cigar(rec, &mut cigar)?;
        let start = alignment_start(rec)?;
        let end = geometry::alignment_end(start, &cigar);
        s.push_str(&format!(
            " aligned to {}:{}-{}.",
            String::from_utf8_lossy(info.reference_name(reference_index(rec)?)),
            start,
            end
        ));
    }
    Ok(s)
}

/// The first CIGAR operator code above 8 in `raw` (BAM CIGAR words, little-endian u32 of
/// `len << 4 | op`). htsjdk throws `IllegalArgumentException("Unrecognized CigarOperator: N")`
/// when it decodes (CigarOperator.java:130-145, `binaryToEnum`) or encodes (BAMRecordCodec.java:
/// 110-121, `encode` via `BinaryCigarCodec`) such a code.
pub fn check_cigar_codes(raw: &[u8]) -> Result<(), u32> {
    for chunk in raw.as_chunks::<4>().0 {
        let code = u32::from_le_bytes(*chunk) & 0xf;
        if code > 8 {
            return Err(code);
        }
    }
    Ok(())
}

/// The error for an unrecognised CIGAR operator `code` in the record named `name`.
pub fn cigar_code_error(name: &[u8], code: u32) -> MarkDupError {
    MarkDupError::Bam(format!(
        "record {}: Unrecognized CigarOperator: {code}",
        String::from_utf8_lossy(name)
    ))
}

fn collect_cigar(rec: &impl BamRecord, out: &mut Vec<(CigarOp, u32)>) -> Result<(), MarkDupError> {
    out.clear();
    let cigar = rec.cigar();
    check_cigar_codes(cigar.as_ref()).map_err(|c| cigar_code_error(read_name(rec), c))?;
    for op in cigar.iter() {
        let op = op.map_err(bam_err)?;
        out.push((op.kind(), op.len() as u32));
    }
    Ok(())
}

/// Reusable buffers for decoding records into [`FlowRead`]s.
#[derive(Debug, Default)]
pub struct RecordScratch {
    bases: Vec<u8>,
    cigar: Vec<(CigarOp, u32)>,
}

impl RecordScratch {
    pub fn new() -> Self {
        Self::default()
    }

    /// The fields of `rec` the flow helper reads, as htsjdk exposes them:
    /// - bases decoded from 4-bit codes;
    /// - qualities empty when BAM marks them missing (first byte 0xFF, htsjdk
    ///   BAMRecord.decodeBaseQualities), so `MissingQualities` fires where Java throws;
    /// - alignment end 0 for unmapped reads (htsjdk getAlignmentEnd);
    /// - `tm` kept as absent / string / non-string; the error for a non-string value is raised
    ///   only where Java reads it;
    /// - flow order resolved from the header (read group FO, else first @RG with FO).
    pub fn flow_read<'a>(
        &'a mut self,
        rec: &'a impl BamRecord,
        info: &'a HeaderInfo,
    ) -> Result<FlowRead<'a>, MarkDupError> {
        let flags = rec.flags();
        self.bases.clear();
        self.bases.extend(rec.sequence().iter());
        collect_cigar(rec, &mut self.cigar)?;
        let raw_quals = rec.quality_scores().as_bytes();
        let quals: &[u8] = if raw_quals.first() == Some(&0xFF) {
            &[]
        } else {
            raw_quals
        };
        let unmapped = flags.is_unmapped();
        let start = alignment_start(rec)?;
        let end = if unmapped {
            0
        } else {
            geometry::alignment_end(start, &self.cigar)
        };
        let flow_order = info.flow_order(rg_tag(rec)?);
        Ok(FlowRead {
            name: read_name(rec),
            reverse: flags.is_reverse_complemented(),
            qc_fail: flags.is_qc_fail(),
            unmapped,
            paired: flags.is_segmented(),
            bases: &self.bases,
            quals,
            alignment_start: start,
            alignment_end: end,
            unclipped_start: geometry::unclipped_start(start, &self.cigar),
            unclipped_end: geometry::unclipped_end(end, &self.cigar),
            tm: tm_tag(rec)?,
            flow_order,
        })
    }

    /// htsjdk-record form of
    /// picard/src/main/java/picard/sam/markduplicates/util/ReadEndsForMarkDuplicates.java:97
    /// (`isSingleEndReadKnownFragment`), as pass 2 calls it on every record: decodes only what
    /// that function reads (CIGAR, positions and `tm` are needed for mapped unpaired reads only).
    pub fn is_single_end_read_known_fragment(
        &mut self,
        rec: &impl BamRecord,
    ) -> Result<bool, MarkDupError> {
        let flags = rec.flags();
        let unmapped = flags.is_unmapped();
        let paired = flags.is_segmented();
        // Unmapped or paired reads return false before any other field is read.
        let (start, end, unclipped_start, unclipped_end) = if unmapped || paired {
            (0, 0, 0, 0)
        } else {
            collect_cigar(rec, &mut self.cigar)?;
            let start = alignment_start(rec)?;
            let end = geometry::alignment_end(start, &self.cigar);
            (
                start,
                end,
                geometry::unclipped_start(start, &self.cigar),
                geometry::unclipped_end(end, &self.cigar),
            )
        };
        let r = FlowRead {
            name: read_name(rec),
            reverse: flags.is_reverse_complemented(),
            qc_fail: flags.is_qc_fail(),
            unmapped,
            paired,
            bases: &[],
            quals: &[],
            alignment_start: start,
            alignment_end: end,
            unclipped_start,
            unclipped_end,
            tm: tm_tag(rec)?,
            flow_order: None,
        };
        flow::is_single_end_read_known_fragment(&r)
    }
}
