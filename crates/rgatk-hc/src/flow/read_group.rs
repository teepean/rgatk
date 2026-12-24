// Ported from GATK 4.6.2.0 FlowBasedReadUtils.java (ReadGroupInfo), NGSPlatform.java,
// FlowBasedRead.java (MAX_CLASS, MAX_CLASS_READ_GROUP_TAG), AssemblyBasedCallerUtils.java
// (determineFlowAssemblyColapseHmer), SamplePartitioner.java (its message) and
// SAMRecordToGATKReadAdapter.java (hardClipAttributes' read-group guard) (Copyright Broad
// Institute, Inc.; Apache License 2.0, see LICENSE and NOTICE). Changes: translated to
// Rust by rgatk contributors, 2026.
// `SAMReadGroupRecord`'s text in the Ultima error follows htsjdk 4.2.0 AbstractSAMHeaderRecord.java
// and SAMTextHeaderCodec.java (MIT).

//! The read-group fields flow mode reads: the platform (`PL`), the flow order (`FO`) and the
//! largest hmer class (`mc`), as `FlowBasedReadUtils.ReadGroupInfo` reads them.
//!
//! GATK validates nothing up front: a `ReadGroupInfo` is built where a stage first needs one (the
//! collapse size at every assembled region, the likelihood engine's first read), so the errors
//! here are raised by those callers, at those points.

use noodles::sam;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
use noodles::sam::header::record::value::map::ReadGroup;
use noodles::sam::header::record::value::Map;

use crate::{HcError, HcRead};

/// `FlowBasedRead.MAX_CLASS`: the largest hmer class of a flow read group without `mc`.
pub const MAX_CLASS: i32 = 12;

/// `FlowBasedRead.MAX_CLASS_READ_GROUP_TAG`.
const MAX_CLASS_TAG: &[u8; 2] = b"mc";

/// GATK's `NGSPlatform`, in its enum order (the order `from_read_group_pl` tries them in).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NgsPlatform {
    Illumina,
    Solid,
    Ls454,
    CompleteGenomics,
    Pacbio,
    IonTorrent,
    Capillary,
    Helicos,
    Ultima,
    Unknown,
}

impl NgsPlatform {
    /// Every platform, in enum order.
    pub const ALL: [NgsPlatform; 10] = [
        NgsPlatform::Illumina,
        NgsPlatform::Solid,
        NgsPlatform::Ls454,
        NgsPlatform::CompleteGenomics,
        NgsPlatform::Pacbio,
        NgsPlatform::IonTorrent,
        NgsPlatform::Capillary,
        NgsPlatform::Helicos,
        NgsPlatform::Ultima,
        NgsPlatform::Unknown,
    ];

    /// `BAM_PL_NAMES` (upper case), in order.
    fn pl_names(self) -> &'static [&'static str] {
        match self {
            NgsPlatform::Illumina => &["ILLUMINA", "SLX", "SOLEXA"],
            NgsPlatform::Solid => &["SOLID"],
            NgsPlatform::Ls454 => &["454", "LS454"],
            NgsPlatform::CompleteGenomics => &["COMPLETE"],
            NgsPlatform::Pacbio => &["PACBIO"],
            NgsPlatform::IonTorrent => &["IONTORRENT"],
            NgsPlatform::Capillary => &["CAPILLARY"],
            NgsPlatform::Helicos => &["HELICOS"],
            NgsPlatform::Ultima => &["ULTIMA"],
            NgsPlatform::Unknown => &["UNKNOWN"],
        }
    }
}

/// `NGSPlatform.fromReadGroupPL` (NGSPlatform.java:83-95): the first platform, in enum order,
/// one of whose names the upper-cased `pl` contains; `Unknown` without a `PL` or a match.
pub fn from_read_group_pl(pl: Option<&str>) -> NgsPlatform {
    let Some(pl) = pl else {
        return NgsPlatform::Unknown;
    };
    // String.toUpperCase (the run's locale is en-US: Unicode's full upper-case mapping).
    let pl = pl.to_uppercase();
    NgsPlatform::ALL
        .into_iter()
        .find(|p| p.pl_names().iter().any(|name| pl.contains(name)))
        .unwrap_or(NgsPlatform::Unknown)
}

/// `FlowBasedReadUtils.ReadGroupInfo`: whether a read group is a flow platform, its flow order
/// and its largest hmer class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReadGroupInfo {
    pub is_flow_platform: bool,
    /// `FO` of a flow read group (absent for an `LS454` one without it); `None` otherwise.
    pub flow_order: Option<String>,
    /// `mc` of a flow read group ([`MAX_CLASS`] without it); 0 otherwise.
    pub max_class: i32,
}

/// A read-group field as htsjdk's `getAttribute` gives it.
fn field(rg: &Map<ReadGroup>, tag: &[u8; 2]) -> Option<String> {
    rg.other_fields()
        .iter()
        .find(|(k, _)| <_ as AsRef<[u8; 2]>>::as_ref(*k) == tag)
        .map(|(_, v)| String::from_utf8_lossy(v.as_ref()).into_owned())
}

/// `SAMReadGroupRecord.toString` (`AbstractSAMHeaderRecord.toString`): the class name and the
/// attributes other than `ID`, in header order, as Java prints a `LinkedHashMap`. (htsjdk
/// rewrites a parseable `DT` as `Date.toString`; it is printed here as the file has it.)
fn read_group_text(rg: &Map<ReadGroup>) -> String {
    let fields: Vec<String> = rg
        .other_fields()
        .iter()
        .map(|(k, v)| format!("{k}={}", String::from_utf8_lossy(v.as_ref())))
        .collect();
    format!("SAMReadGroupRecord{{{}}}", fields.join(", "))
}

/// `new ReadGroupInfo(readGroup)` (FlowBasedReadUtils.java:54-86) for a header read group.
fn info_of(rg: &Map<ReadGroup>) -> Result<ReadGroupInfo, HcError> {
    let pl = rg.other_fields().get(&rg_tag::PLATFORM).map(|v| {
        // htsjdk's header attributes are Strings.
        String::from_utf8_lossy(v.as_ref()).into_owned()
    });
    let flow_order = rg
        .other_fields()
        .get(&rg_tag::FLOW_ORDER)
        .map(|v| String::from_utf8_lossy(v.as_ref()).into_owned());
    let is_flow_platform = match from_read_group_pl(pl.as_deref()) {
        // Old Ultima data can have PL LS454 and no FO.
        NgsPlatform::Ls454 => true,
        NgsPlatform::Ultima => {
            if flow_order.is_none() {
                return Err(HcError::Flow(format!(
                    "Malformed Ultima read group identified, aborting: {}",
                    read_group_text(rg)
                )));
            }
            true
        }
        _ => false,
    };
    if !is_flow_platform {
        return Ok(ReadGroupInfo {
            is_flow_platform,
            flow_order: None,
            max_class: 0,
        });
    }
    let max_class = match field(rg, MAX_CLASS_TAG) {
        None => MAX_CLASS,
        Some(mc) => rgatk_java::jparse::parse_int(&mc)
            // Integer.parseInt's NumberFormatException (radix 10). Java also accepts non-ASCII
            // Unicode digits here; jparse does not (its documented limit).
            .ok_or_else(|| HcError::Flow(format!("For input string: \"{mc}\"")))?,
    };
    Ok(ReadGroupInfo {
        is_flow_platform,
        flow_order,
        max_class,
    })
}

/// The `ReadGroupInfo` of the read group named `rg` (a read's `RG`), as
/// `FlowBasedReadUtils.getReadGroupInfo` builds it. A name the header lacks (or none) is an error
/// with the text of GATK's earlier failure on such a read: `LocusIteratorByState`'s
/// `SamplePartitioner` is offered it with sample name `null`.
pub fn read_group_info(header: &sam::Header, rg: Option<&[u8]>) -> Result<ReadGroupInfo, HcError> {
    match rg.and_then(|name| header.read_groups().get(name)) {
        Some(rg) => info_of(rg),
        None => Err(HcError::Flow(
            "Offered read with sample name null to SamplePartitioner but this sample wasn't \
             provided as one of possible samples at construction"
                .to_owned(),
        )),
    }
}

/// `AssemblyBasedCallerUtils.determineFlowAssemblyColapseHmer` (AssemblyBasedCallerUtils.java:
/// 418-428): the largest `ReadGroupInfo.maxClass` over the header's read groups, in header
/// order, from 0; the first read group's error, if any.
pub fn collapse_hmer_size(header: &sam::Header) -> Result<i32, HcError> {
    let mut result = 0;
    for rg in header.read_groups().values() {
        let info = info_of(rg)?;
        if info.max_class >= result {
            result = info.max_class;
        }
    }
    Ok(result)
}

/// The header's read groups with a flow order (`FO`): the guard of
/// `SAMRecordToGATKReadAdapter.hardClipAttributes`, which slices the flow tags only for a read
/// whose read group is in the header and has `FO` (SAMRecordToGATKReadAdapter.java:768-770).
#[derive(Debug, Clone, Default)]
pub struct FlowOrderReadGroups {
    /// The IDs, in header order.
    ids: Vec<Vec<u8>>,
}

impl FlowOrderReadGroups {
    pub fn from_header(header: &sam::Header) -> Self {
        FlowOrderReadGroups {
            ids: header
                .read_groups()
                .iter()
                .filter(|(_, rg)| rg.other_fields().get(&rg_tag::FLOW_ORDER).is_some())
                .map(|(id, _)| id.to_vec())
                .collect(),
        }
    }

    /// Whether any read group has a flow order.
    pub fn has_any(&self) -> bool {
        !self.ids.is_empty()
    }

    /// Whether `read`'s `RG` (a String; `SAMRecord.getReadGroup`) names one of them.
    pub fn has_flow_order(&self, read: &HcRead) -> bool {
        match read.data.get(b"RG") {
            Some(Value::String(id)) => self.ids.iter().any(|f| f.as_slice() == id.as_slice()),
            _ => false,
        }
    }
}
