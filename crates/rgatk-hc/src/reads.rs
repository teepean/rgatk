// Ported from GATK 4.6.2.0 ReadsPathDataSource.java, SamReaderQueryingIterator.java, IUPACReadTransformer.java, BaseUtils.java, SAMRecordToGATKReadAdapter.java and IntervalUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
// Query semantics and record decoding follow htsjdk 4.2.0 (MIT) QueryInterval.java,
// BAMQueryMultipleIntervalsIteratorFilter.java, SamFiles.java, BAMRecord.java,
// CRAMCompressionRecord.java and CramRecordReader.java, as cited per item.
//! The reads of one contig as HaplotypeCaller's engine sees them: an indexed query over the
//! padded intervals of a shard (`MultiIntervalLocalReadShard.iterator` →
//! `ReadsPathDataSource.setTraversalBounds` → `SamReaderQueryingIterator` →
//! htsjdk `queryOverlapping`), each record as htsjdk's `SAMRecord` for it, and the pre-filter
//! `IUPACReadTransformer(strict = true)` (`HaplotypeCallerEngine.makeStandardHCReadTransformer`).
//!
//! The caller applies, in GATK's order: `iupac_transform` to every queried read (filtered or
//! not), then `filters::failing_hc_filter_in` (the mode's mapping-quality minimum), then the
//! `downsample::PositionalDownsampler`.

use std::collections::VecDeque;
use std::fmt;
use std::fs::File;
use std::io::{self, BufReader, Read, SeekFrom};
use std::path::{Path, PathBuf};

use noodles::core::Position;
use noodles::csi::BinningIndex;
use noodles::sam::alignment::io::Write as _;
use noodles::sam::alignment::record_buf::data::field::Value as ValueBuf;
use noodles::sam::alignment::record_buf::Data;
use noodles::{bam, bgzf, cram, csi, fasta, sam};
use rgatk_common::reference::Reference;

use crate::{HcError, Interval};

/// CIGAR operation kinds (noodles' `Kind`: `Match`, `Insertion`, `Deletion`, `Skip`,
/// `SoftClip`, `HardClip`, `Pad`, `SequenceMatch`, `SequenceMismatch`).
pub use noodles::sam::alignment::record::cigar::op::Kind as CigarOp;

const UNMAPPED: u16 = 0x4;
const PAIRED: u16 = 0x1;
const MATE_UNMAPPED: u16 = 0x8;
const MATE_REVERSE: u16 = 0x20;

/// One read as GATK's `SAMRecordToGATKReadAdapter` over htsjdk's `SAMRecord` presents it.
#[derive(Debug, Clone, PartialEq)]
pub struct HcRead {
    /// `QNAME` (`*` when the record has none).
    pub name: Vec<u8>,
    pub flags: u16,
    /// Index of the read's reference sequence in the **reads** header (`ReadSource::header`).
    pub contig: usize,
    /// htsjdk `getAlignmentStart`: 1-based `POS`, 0 when the record has none.
    pub start: i32,
    /// `start + reference length of the CIGAR - 1` (htsjdk `getAlignmentEnd` for a read without
    /// the unmapped flag; `start - 1` when the CIGAR consumes no reference).
    pub end: i32,
    pub cigar: Vec<(CigarOp, u32)>,
    /// Empty for `SEQ *`.
    pub bases: Vec<u8>,
    /// Phred values; empty for `QUAL *` (htsjdk `NULL_QUALS`).
    pub quals: Vec<u8>,
    /// `MAPQ` as stored (255 = unavailable).
    pub mapq: u8,
    /// Mate reference index in the reads header.
    pub mate_contig: Option<usize>,
    /// Mate 1-based start.
    pub mate_start: Option<i32>,
    pub template_len: i32,
    pub data: Data,
}

impl HcRead {
    /// GATK `GATKRead.isUnmapped` (SAMRecordToGATKReadAdapter.java:425-429): the unmapped flag,
    /// or no reference, or no alignment start.
    pub fn is_unmapped(&self) -> bool {
        self.flags & UNMAPPED != 0 || self.start == 0
    }

    /// Bases the CIGAR consumes from the read (htsjdk `Cigar.getReadLength`).
    pub fn cigar_read_length(&self) -> i64 {
        self.cigar
            .iter()
            .filter(|(op, _)| op.consumes_read())
            .map(|&(_, n)| i64::from(n))
            .sum()
    }

    /// The read name for messages.
    pub fn name_str(&self) -> String {
        String::from_utf8_lossy(&self.name).into_owned()
    }
}

/// `IUPACReadTransformer(strictMode = true).apply` (IUPACReadTransformer.java:30-41), i.e.
/// `BaseUtils.convertIUPACtoN(bases, true, false)` (BaseUtils.java:122-137) with the map
/// `baseIndexWithIupacMap` (:44-83): `ACGT` in either case are kept as they are, `N` and the IUPAC
/// codes `RYMKWSBDHV` in either case become `N`, and any other byte (`*`, `=`, `.`, `-`, `U`,
/// `X`, ...) is a `UserException.BadInput`. The bases are changed in place, as GATK's copy is
/// then set on the read.
pub fn iupac_transform(read: &mut HcRead) -> Result<(), HcError> {
    for i in 0..read.bases.len() {
        match read.bases[i] {
            b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' => {}
            b'N' | b'n' | b'R' | b'r' | b'Y' | b'y' | b'M' | b'm' | b'K' | b'k' | b'W' | b'w'
            | b'S' | b's' | b'B' | b'b' | b'D' | b'd' | b'H' | b'h' | b'V' | b'v' => {
                read.bases[i] = b'N'
            }
            base => {
                return Err(HcError::BadReadBase {
                    read: read.name_str(),
                    base,
                })
            }
        }
    }
    Ok(())
}

enum Format {
    Bam,
    Cram,
}

enum Source {
    Bam {
        reader: bam::io::Reader<bgzf::io::Reader<BufReader<File>>>,
        index: Box<dyn BinningIndex + Send>,
    },
    Cram {
        reader: cram::io::Reader<BufReader<File>>,
        index: cram::crai::Index,
        repository: fasta::Repository,
        /// The contig of the last query: the repository is cleared when it changes.
        last_contig: Option<usize>,
    },
}

/// An indexed BAM or CRAM opened as GATK's `ReadsPathDataSource` opens it.
pub struct ReadSource {
    path: PathBuf,
    header: sam::Header,
    /// Reference dictionary names (`Reference::dictionary`), indexed by `Interval::contig`.
    reference_names: Vec<String>,
    source: Source,
}

impl fmt::Debug for ReadSource {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ReadSource")
            .field("path", &self.path)
            .finish_non_exhaustive()
    }
}

impl ReadSource {
    /// Whether the reads header's contig `id` has a read that GATK would pile up: one that, after
    /// the IUPAC transform, passes the HaplotypeCaller read filters. GATK fetches the contig's
    /// reference bases only for such reads, so only they make a contig the reference lacks an
    /// error (oracle cases bam_extra, bam_extra_reads, bam_extra_mq0). The BAM index answers "none"
    /// without decoding when it has no chunk for the contig.
    pub fn has_filtered_reads(&mut self, id: usize) -> Result<bool, HcError> {
        self.has_filtered_reads_in(id, crate::filters::HC_MIN_MAPPING_QUALITY)
    }

    /// [`ReadSource::has_filtered_reads`] with the mapping-quality filter's minimum at `min_mq`
    /// ([`crate::failing_hc_filter_in`]).
    pub fn has_filtered_reads_in(&mut self, id: usize, min_mq: u8) -> Result<bool, HcError> {
        if let Source::Bam { index, .. } = &self.source {
            let chunks = index.query(id, noodles::core::region::Interval::from(..));
            if chunks.is_ok_and(|c| c.is_empty()) {
                return Ok(false);
            }
        }
        let header = self.header.clone();
        let len = usize::from(header.reference_sequences()[id].length()) as i32;
        let whole = [Interval {
            contig: 0,
            start: 1,
            end: len,
        }];
        for read in self.query_reads_contig(id, &whole)? {
            let mut read = read?;
            crate::iupac_transform(&mut read)?;
            if crate::failing_hc_filter_in(&read, &header, min_mq).is_none() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Opens `input` (BAM or CRAM, told apart by content), with its index: `read_index` when
    /// given, else the one beside it as htsjdk finds it (`SamFiles.findIndex`). GATK needs an
    /// index to query by interval (`ReadsPathDataSource.java:255`, `raiseExceptionForMissingIndex`).
    /// The header's dictionary is checked against `reference`'s as GATK checks it (names and
    /// lengths; for CRAM the reference must hold every contig of the header). Nothing is hashed.
    pub fn open(
        input: &Path,
        read_index: Option<&Path>,
        reference: &Reference,
    ) -> Result<ReadSource, HcError> {
        let io_err = |source| HcError::Io {
            path: input.to_path_buf(),
            source,
        };
        let format = detect_format(input)?;
        let index_path = match read_index {
            Some(p) => p.to_path_buf(),
            None => find_index(input, &format).ok_or_else(|| HcError::MissingIndex {
                path: input.to_path_buf(),
            })?,
        };
        let index_err = |source| HcError::Io {
            path: index_path.clone(),
            source,
        };
        let file = || {
            File::open(input)
                .map(|f| BufReader::with_capacity(1 << 16, f))
                .map_err(io_err)
        };
        let is_cram = matches!(format, Format::Cram);
        let (header, source) = match format {
            Format::Bam => {
                let mut reader = bam::io::Reader::new(file()?);
                let header = reader.read_header().map_err(io_err)?;
                // htsjdk BAMFileReader.java:449: a name ending in `.csi` (any case) is a CSI.
                let is_csi = index_path
                    .file_name()
                    .map(|n| n.to_string_lossy().to_lowercase().ends_with(".csi"))
                    .unwrap_or(false);
                let index: Box<dyn BinningIndex + Send> = if is_csi {
                    Box::new(csi::fs::read(&index_path).map_err(index_err)?)
                } else {
                    Box::new(bam::bai::fs::read(&index_path).map_err(index_err)?)
                };
                (header, Source::Bam { reader, index })
            }
            Format::Cram => {
                let mut reader = cram::io::Reader::new(file()?);
                let header = reader.read_header().map_err(io_err)?;
                let index = cram::crai::fs::read(&index_path).map_err(index_err)?;
                let repository = reference.new_repository()?;
                (
                    header,
                    Source::Cram {
                        reader,
                        index,
                        repository,
                        last_contig: None,
                    },
                )
            }
        };
        // GATKTool.validateSequenceDictionaries: names and lengths only, the reference a superset
        // of the reads for CRAM (SequenceDictionaryUtils.validateCRAMDictionaryAgainstReference).
        let reference_dict = rgatk_common::dictionary::SequenceDictionary {
            contigs: reference
                .dictionary()
                .into_iter()
                .map(|(name, length)| rgatk_common::dictionary::DictContig { name, length })
                .collect(),
        };
        rgatk_common::dictionary::validate_dictionaries(
            "reference",
            &reference_dict,
            "reads",
            &rgatk_common::dictionary::dictionary_from_sam_header(&header),
            is_cram,
        )?;
        Ok(ReadSource {
            path: input.to_path_buf(),
            header,
            reference_names: reference.dictionary().into_iter().map(|(n, _)| n).collect(),
            source,
        })
    }

    /// The reads header (`HcRead::contig` and `mate_contig` index its reference sequences).
    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    /// The reads-header index of reference-dictionary contig `ref_contig`, matched by name.
    pub fn reads_contig(&self, ref_contig: usize) -> Option<usize> {
        let name = self.reference_names.get(ref_contig)?;
        self.header
            .reference_sequences()
            .get_index_of(name.as_bytes())
    }

    /// The reads overlapping any of `padded` (intervals on reference-dictionary contig `contig`),
    /// each once, in file (coordinate) order: htsjdk `SamReader.queryOverlapping` over
    /// `QueryInterval.optimizeIntervals` of the intervals (SamReaderQueryingIterator.java:81-101,
    /// :118-121). Overlap is htsjdk's (`compareIntervalToRecord`): the alignment span, an unmapped
    /// read placed at its mate counting as its start alone. Placed unmapped reads are returned;
    /// unplaced ones never. No intervals: no reads (SamReaderQueryingIterator.java:78-79).
    pub fn query(
        &mut self,
        contig: usize,
        padded: &[Interval],
    ) -> Result<impl Iterator<Item = Result<HcRead, HcError>> + '_, HcError> {
        let name = self.reference_names.get(contig).cloned().ok_or_else(|| {
            HcError::Interval(format!(
                "contig index {contig} is not in the reference dictionary"
            ))
        })?;
        // IntervalUtils.convertSimpleIntervalToQueryInterval (IntervalUtils.java:217-227).
        let reads_id = self
            .reads_contig(contig)
            .ok_or(HcError::ContigNotInReads { contig: name })?;
        self.query_reads_contig(reads_id, padded)
    }

    /// [`ReadSource::query`] on the reads header's contig `reads_id` (only the intervals'
    /// `start`/`end` are used).
    fn query_reads_contig(
        &mut self,
        reads_id: usize,
        padded: &[Interval],
    ) -> Result<impl Iterator<Item = Result<HcRead, HcError>> + '_, HcError> {
        let intervals = optimize_intervals(
            padded
                .iter()
                .map(|iv| QueryInterval {
                    reference_index: reads_id as i32,
                    start: iv.start,
                    end: iv.end,
                })
                .collect(),
        );
        let path = &self.path;
        let header = &self.header;
        let reads_err = |e: io::Error| HcError::Reads {
            path: path.clone(),
            message: e.to_string(),
        };
        let inner = if intervals.is_empty() {
            Inner::Empty
        } else {
            match &mut self.source {
                Source::Bam { reader, index } => {
                    let mut chunks = Vec::new();
                    for iv in &intervals {
                        let (Ok(start), Ok(end)) = (
                            Position::try_from(iv.start.max(1) as usize),
                            Position::try_from(iv.end.max(1) as usize),
                        ) else {
                            continue;
                        };
                        chunks.extend(
                            index
                                .query(reads_id, (start..=end).into())
                                .map_err(reads_err)?,
                        );
                    }
                    let chunks = csi::binning_index::merge_chunks(&chunks);
                    Inner::Bam {
                        reader: bam::io::Reader::from(csi::io::Query::new(
                            reader.get_mut(),
                            chunks,
                        )),
                    }
                }
                Source::Cram {
                    reader,
                    index,
                    repository,
                    last_contig,
                } => {
                    if *last_contig != Some(reads_id) {
                        repository.clear();
                        *last_contig = Some(reads_id);
                    }
                    Inner::Cram {
                        reader,
                        offsets: cram_container_offsets(index, reads_id, &intervals).into_iter(),
                        repository: repository.clone(),
                        records: VecDeque::new(),
                    }
                }
            }
        };
        Ok(Query {
            path,
            header,
            filter: IntervalFilter {
                intervals,
                index: 0,
            },
            inner,
            record: bam::Record::default(),
            done: false,
        })
    }
}

/// Port of htsjdk SamFiles.java:37-106 (`findIndex`, `lookForIndex`, `unsymlinkAndLookForIndex`),
/// for the index kinds rgatk reads: `x.bam` → `x.bai`, `x.csi`, `x.bam.bai`, `x.bam.csi`;
/// `x.cram` → `x.crai`, `x.cram.crai` (htsjdk would also take `x.cram.bai`/`x.cram.csi`, a
/// CRAM index format noodles does not read); then the same beside the file the path links to.
fn find_index(input: &Path, format: &Format) -> Option<PathBuf> {
    fn look(path: &Path, format: &Format) -> Option<PathBuf> {
        let name = path.file_name()?.to_string_lossy().into_owned();
        let sibling = |n: String| {
            let p = path.with_file_name(n);
            p.is_file().then_some(p)
        };
        match format {
            Format::Bam => {
                if let Some(stem) = name.strip_suffix(".bam") {
                    if let Some(p) =
                        sibling(format!("{stem}.bai")).or_else(|| sibling(format!("{stem}.csi")))
                    {
                        return Some(p);
                    }
                }
                sibling(format!("{name}.bai")).or_else(|| sibling(format!("{name}.csi")))
            }
            Format::Cram => {
                if let Some(stem) = name.strip_suffix(".cram") {
                    if let Some(p) = sibling(format!("{stem}.crai")) {
                        return Some(p);
                    }
                }
                sibling(format!("{name}.crai"))
            }
        }
    }
    look(input, format).or_else(|| {
        let real = std::fs::canonicalize(input).ok()?;
        look(&real, format)
    })
}

/// BAM (BGZF whose data starts `BAM\1`) or CRAM (`CRAM` magic), by content.
fn detect_format(input: &Path) -> Result<Format, HcError> {
    let io_err = |source| HcError::Io {
        path: input.to_path_buf(),
        source,
    };
    let mut magic = [0u8; 4];
    let mut file = File::open(input).map_err(io_err)?;
    let n = read_up_to(&mut file, &mut magic).map_err(io_err)?;
    if n == 4 && &magic == b"CRAM" {
        return Ok(Format::Cram);
    }
    if n >= 2 && magic[..2] == [0x1f, 0x8b] {
        let mut bgzf = bgzf::io::Reader::new(File::open(input).map_err(io_err)?);
        let mut bam_magic = [0u8; 4];
        if read_up_to(&mut bgzf, &mut bam_magic).unwrap_or(0) == 4 && &bam_magic == b"BAM\x01" {
            return Ok(Format::Bam);
        }
    }
    Err(HcError::NotBamOrCram {
        path: input.to_path_buf(),
    })
}

fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..])? {
            0 => break,
            k => n += k,
        }
    }
    Ok(n)
}

/// htsjdk `QueryInterval` (QueryInterval.java): 1-based closed; `end <= 0` means to the end of
/// the reference sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct QueryInterval {
    reference_index: i32,
    start: i32,
    end: i32,
}

impl QueryInterval {
    /// QueryInterval.java:28-38 (`compareTo`).
    fn compare(&self, other: &QueryInterval) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        self.reference_index
            .cmp(&other.reference_index)
            .then(self.start.cmp(&other.start))
            .then(if self.end == other.end {
                Ordering::Equal
            } else if self.end == 0 {
                Ordering::Greater
            } else if other.end == 0 {
                Ordering::Less
            } else {
                self.end.cmp(&other.end)
            })
    }

    /// QueryInterval.java:47-49.
    fn ends_at_start_of(&self, other: &QueryInterval) -> bool {
        self.reference_index == other.reference_index && self.end + 1 == other.start
    }

    /// QueryInterval.java:54-61 with htsjdk CoordMath.overlaps.
    fn overlaps(&self, other: &QueryInterval) -> bool {
        if self.reference_index != other.reference_index {
            return false;
        }
        let this_end = if self.end == 0 { i32::MAX } else { self.end };
        let other_end = if other.end == 0 { i32::MAX } else { other.end };
        coord_overlaps(self.start, this_end, other.start, other_end)
    }
}

/// htsjdk CoordMath.java:47-50.
pub(crate) fn coord_overlaps(start: i32, end: i32, start2: i32, end2: i32) -> bool {
    (start2 >= start && start2 <= end)
        || (end2 >= start && end2 <= end)
        || encloses(start2, end2, start, end)
}

/// htsjdk CoordMath.java:53-55.
fn encloses(outer_start: i32, outer_end: i32, inner_start: i32, inner_end: i32) -> bool {
    inner_start >= outer_start && inner_end <= outer_end
}

/// htsjdk QueryInterval.java:74-96 (`optimizeIntervals`): sorted, overlapping and abutting
/// intervals merged.
fn optimize_intervals(mut input: Vec<QueryInterval>) -> Vec<QueryInterval> {
    if input.is_empty() {
        return input;
    }
    input.sort_by(QueryInterval::compare);
    let mut unique = Vec::new();
    let mut previous = input[0];
    for next in &input[1..] {
        if previous.ends_at_start_of(next) || previous.overlaps(next) {
            let new_end = if previous.end == 0 || next.end == 0 {
                0
            } else {
                previous.end.max(next.end)
            };
            previous = QueryInterval {
                end: new_end,
                ..previous
            };
        } else {
            unique.push(previous);
            previous = *next;
        }
    }
    unique.push(previous);
    unique
}

/// The fields of a record that htsjdk's query filter looks at.
struct RecordPlace {
    /// `getReferenceIndex`: -1 for none.
    reference_index: i32,
    /// `getAlignmentStart`: 0 for none.
    start: i32,
    unmapped: bool,
    /// Reference length of the CIGAR.
    reference_length: i32,
}

enum FilterState {
    Matches,
    Continue,
    Stop,
}

/// htsjdk BAMQueryMultipleIntervalsIteratorFilter.java (`contained = false`), the filter of both
/// `BAMFileReader.createIndexIterator` (BAMFileReader.java:942-955) and
/// `CRAMFileReader.CRAMIntervalIterator` (CRAMFileReader.java:534-622).
struct IntervalFilter {
    intervals: Vec<QueryInterval>,
    index: usize,
}

impl IntervalFilter {
    /// BAMQueryMultipleIntervalsIteratorFilter.java:20-38.
    fn compare_to_filter(&mut self, record: &RecordPlace) -> FilterState {
        while self.index < self.intervals.len() {
            match compare_interval_to_record(&self.intervals[self.index], record) {
                IntervalComparison::Before => self.index += 1,
                IntervalComparison::After => return FilterState::Continue,
                IntervalComparison::Contained | IntervalComparison::Overlapping => {
                    return FilterState::Matches
                }
            }
        }
        FilterState::Stop
    }
}

enum IntervalComparison {
    Before,
    After,
    Contained,
    Overlapping,
}

/// BAMQueryMultipleIntervalsIteratorFilter.java:40-58. `getAlignmentEnd` (SAMRecord.java:610-619)
/// is 0 for a read with the unmapped flag and `start + reference length - 1` otherwise; an
/// unmapped read with a start ends at its start.
fn compare_interval_to_record(
    interval: &QueryInterval,
    record: &RecordPlace,
) -> IntervalComparison {
    let interval_end = if interval.end <= 0 {
        i32::MAX
    } else {
        interval.end
    };
    let alignment_end = if record.unmapped && record.start != 0 {
        record.start
    } else if record.unmapped {
        0
    } else {
        record.start + record.reference_length - 1
    };
    if interval.reference_index < record.reference_index {
        IntervalComparison::Before
    } else if interval.reference_index > record.reference_index {
        IntervalComparison::After
    } else if interval_end < record.start {
        IntervalComparison::Before
    } else if alignment_end < interval.start {
        IntervalComparison::After
    } else if encloses(interval.start, interval_end, record.start, alignment_end) {
        IntervalComparison::Contained
    } else {
        IntervalComparison::Overlapping
    }
}

/// Byte offsets of the containers whose CRAI entries on `reads_id` intersect an interval, in
/// file order, each once. htsjdk turns the CRAI into a BAI-style index and reads the merged
/// spans (CRAMFileReader.java:516-526); the containers here are a superset of those spans, and
/// the exact selection is the record filter's.
fn cram_container_offsets(
    index: &cram::crai::Index,
    reads_id: usize,
    intervals: &[QueryInterval],
) -> Vec<u64> {
    let mut offsets: Vec<u64> = index
        .iter()
        .filter(|r| r.reference_sequence_id() == Some(reads_id))
        .filter(|r| {
            let Some(start) = r.alignment_start() else {
                return true;
            };
            let start = usize::from(start) as i64;
            let end = start + (r.alignment_span().max(1) as i64) - 1;
            intervals
                .iter()
                .any(|iv| start <= i64::from(iv.end) && end >= i64::from(iv.start))
        })
        .map(|r| r.offset())
        .collect();
    offsets.sort_unstable();
    offsets.dedup();
    offsets
}

enum Inner<'a> {
    Empty,
    Bam {
        reader: bam::io::Reader<csi::io::Query<'a, bgzf::io::Reader<BufReader<File>>>>,
    },
    Cram {
        reader: &'a mut cram::io::Reader<BufReader<File>>,
        offsets: std::vec::IntoIter<u64>,
        repository: fasta::Repository,
        /// The current container's records, BAM-encoded.
        records: VecDeque<bam::Record>,
    },
}

struct Query<'a> {
    path: &'a Path,
    header: &'a sam::Header,
    filter: IntervalFilter,
    inner: Inner<'a>,
    record: bam::Record,
    done: bool,
}

impl Query<'_> {
    fn reads_err(&self, message: String) -> HcError {
        HcError::Reads {
            path: self.path.to_path_buf(),
            message,
        }
    }

    /// The next record in file order (BAM-encoded) into `self.record`; false at the end.
    fn next_record(&mut self) -> Result<bool, HcError> {
        match &mut self.inner {
            Inner::Empty => Ok(false),
            Inner::Bam { reader } => match reader.read_record(&mut self.record) {
                Ok(n) => Ok(n != 0),
                Err(e) => Err(self.reads_err(e.to_string())),
            },
            Inner::Cram {
                reader,
                offsets,
                repository,
                records,
            } => loop {
                if let Some(r) = records.pop_front() {
                    self.record = r;
                    return Ok(true);
                }
                let Some(offset) = offsets.next() else {
                    return Ok(false);
                };
                let decoded = read_cram_container(reader, offset, self.header, repository);
                match decoded {
                    Ok(rs) => *records = rs,
                    Err(e) => {
                        return Err(HcError::Reads {
                            path: self.path.to_path_buf(),
                            message: e.to_string(),
                        })
                    }
                }
            },
        }
    }

    fn is_cram(&self) -> bool {
        matches!(self.inner, Inner::Cram { .. })
    }
}

/// The records of the container at `offset`, each BAM-encoded by noodles (as rgatk-markdup's
/// `cram_decode::encode_as_htsjdk_bam` does: noodles' BAM base encoding upper-cases and maps
/// bases outside `=ABCDGHKMNRSTVWY` to `N`, as htsjdk's `SequenceUtil.toBamReadBasesInPlace`
/// does on CRAM decode, and its CIGAR path keeps htsjdk's CIGAR for `SEQ *` records); the
/// remaining htsjdk decode differences are applied in `hc_read`.
fn read_cram_container(
    reader: &mut cram::io::Reader<BufReader<File>>,
    offset: u64,
    header: &sam::Header,
    repository: &fasta::Repository,
) -> io::Result<VecDeque<bam::Record>> {
    reader.seek(SeekFrom::Start(offset))?;
    let mut container = cram::io::reader::Container::default();
    if reader.read_container(&mut container)? == 0 {
        return Ok(VecDeque::new());
    }
    let compression_header = container.compression_header()?;
    let mut writer = bam::io::Writer::from(Vec::new());
    for slice in container.slices() {
        let slice = slice?;
        let (core, external) = slice.decode_blocks()?;
        let records = slice.records(
            repository.clone(),
            header,
            &compression_header,
            &core,
            &external,
        )?;
        for record in records.iter() {
            writer.write_alignment_record(header, &record)?;
        }
    }
    let bytes = writer.into_inner();
    let mut reader = bam::io::Reader::from(&bytes[..]);
    let mut out = VecDeque::new();
    loop {
        let mut record = bam::Record::default();
        if reader.read_record(&mut record)? == 0 {
            break;
        }
        out.push_back(record);
    }
    Ok(out)
}

fn record_place(record: &bam::Record) -> io::Result<RecordPlace> {
    let reference_index = match record.reference_sequence_id().transpose()? {
        Some(id) => id as i32,
        None => -1,
    };
    let start = match record.alignment_start().transpose()? {
        Some(p) => usize::from(p) as i32,
        None => 0,
    };
    let mut reference_length = 0i32;
    for op in record.cigar().iter() {
        let op = op?;
        if op.kind().consumes_reference() {
            reference_length += op.len() as i32;
        }
    }
    Ok(RecordPlace {
        reference_index,
        start,
        unmapped: record.flags().is_unmapped(),
        reference_length,
    })
}

/// htsjdk's `SAMRecord` of a BAM record (BAMRecord.java) or of a CRAM record (`cram`: the
/// noodles BAM encoding of it, then CRAMCompressionRecord.java's decode rules that noodles does
/// not share, as in rgatk-markdup `cram_decode::apply_htsjdk_decoding`).
fn hc_read(record: &bam::Record, place: &RecordPlace, cram: bool) -> io::Result<HcRead> {
    let mut flags = u16::from(record.flags());
    let mut mapq = record.mapping_quality().map_or(255, u8::from);
    let mut mate_contig = record.mate_reference_sequence_id().transpose()?;
    let mut mate_start = record
        .mate_alignment_start()
        .transpose()?
        .map(|p| usize::from(p) as i32);
    let raw_quals = record.quality_scores();
    let raw_quals = raw_quals.as_ref();
    let quals = if cram {
        // CRAMCompressionRecord.java:303-311 and CramRecordReader.java:225: no MAPQ is stored
        // for an unmapped read, so it is 0.
        if flags & UNMAPPED != 0 || place.reference_index < 0 {
            mapq = 0;
        }
        // CRAMCompressionRecord.java:319-331 and :799-810: a read that is not paired has no mate
        // reference or start, and loses the mate flags 0x8 and 0x20.
        if flags & PAIRED == 0 {
            mate_contig = None;
            mate_start = None;
            flags &= !(MATE_UNMAPPED | MATE_REVERSE);
        }
        // CRAMCompressionRecord.java:418-430: missing (0xFF) scores become 30, all missing is
        // no qualities.
        if raw_quals.iter().all(|&q| q == 0xff) {
            Vec::new()
        } else {
            raw_quals
                .iter()
                .map(|&q| if q == 0xff { b'?' - b'!' } else { q })
                .collect()
        }
    } else if raw_quals.first() == Some(&0xff) {
        // BAMRecord.java:421-436: a first score of 0xFF means no qualities.
        Vec::new()
    } else {
        raw_quals.to_vec()
    };
    let mut cigar = Vec::new();
    for op in record.cigar().iter() {
        let op = op?;
        cigar.push((op.kind(), op.len() as u32));
    }
    let mut data = Data::default();
    for field in record.data().iter() {
        let (tag, value) = field?;
        data.insert(tag, ValueBuf::try_from(value)?);
    }
    Ok(HcRead {
        name: record
            .name()
            .map_or_else(|| b"*".to_vec(), |n| <[u8]>::to_vec(n.as_ref())),
        flags,
        contig: place.reference_index as usize,
        start: place.start,
        end: place.start + place.reference_length - 1,
        cigar,
        bases: record.sequence().iter().collect(),
        quals,
        mapq,
        mate_contig,
        mate_start,
        template_len: record.template_length(),
        data,
    })
}

impl Iterator for Query<'_> {
    type Item = Result<HcRead, HcError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }
        let result = loop {
            match self.next_record() {
                Ok(true) => {}
                Ok(false) => break None,
                Err(e) => break Some(Err(e)),
            }
            let place = match record_place(&self.record) {
                Ok(p) => p,
                Err(e) => break Some(Err(self.reads_err(e.to_string()))),
            };
            match self.filter.compare_to_filter(&place) {
                FilterState::Continue => continue,
                FilterState::Stop => break None,
                FilterState::Matches => {
                    break Some(
                        hc_read(&self.record, &place, self.is_cram())
                            .map_err(|e| self.reads_err(e.to_string())),
                    )
                }
            }
        };
        if !matches!(result, Some(Ok(_))) {
            self.done = true;
        }
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn qi(start: i32, end: i32) -> QueryInterval {
        QueryInterval {
            reference_index: 0,
            start,
            end,
        }
    }

    #[test]
    fn optimize_intervals_sorts_and_merges_overlapping_and_abutting() {
        assert_eq!(
            optimize_intervals(vec![qi(300, 400), qi(100, 150), qi(151, 200), qi(120, 130)]),
            vec![qi(100, 200), qi(300, 400)]
        );
        assert_eq!(
            optimize_intervals(vec![qi(5, 0), qi(10, 20)]),
            vec![qi(5, 0)]
        );
        assert_eq!(
            optimize_intervals(vec![qi(1, 10), qi(12, 20)]),
            vec![qi(1, 10), qi(12, 20)]
        );
        assert!(optimize_intervals(Vec::new()).is_empty());
    }

    fn place(start: i32, reference_length: i32, unmapped: bool) -> RecordPlace {
        RecordPlace {
            reference_index: 0,
            start,
            unmapped,
            reference_length,
        }
    }

    /// A BAM record with `flags`, `quals` (raw), mate on contig 0 at 500.
    fn bam_record(flags: u16, quals: &[u8]) -> bam::Record {
        use noodles::sam::alignment::record::cigar::Op;
        use noodles::sam::alignment::record::{Flags, MappingQuality};
        use noodles::sam::alignment::RecordBuf;
        let header: sam::Header = "@SQ\tSN:c\tLN:1000\n".parse().unwrap();
        let record = RecordBuf::builder()
            .set_name("r")
            .set_flags(Flags::from(flags))
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(10).unwrap())
            .set_mapping_quality(MappingQuality::new(37).unwrap())
            .set_cigar([Op::new(CigarOp::Match, 2)].into_iter().collect())
            .set_mate_reference_sequence_id(0)
            .set_mate_alignment_start(Position::try_from(500).unwrap())
            .set_template_length(77)
            .set_sequence(b"AC".to_vec().into())
            .set_quality_scores(vec![50; quals.len()].into())
            .build();
        let mut writer = bam::io::Writer::from(Vec::new());
        writer.write_alignment_record(&header, &record).unwrap();
        let mut bytes = writer.into_inner();
        // noodles will not write 0xFF scores: patch them in after block_size, the 32 fixed
        // bytes, the name "r\0", one CIGAR op and one byte of packed bases.
        bytes[43..43 + quals.len()].copy_from_slice(quals);
        let mut out = bam::Record::default();
        bam::io::Reader::from(&bytes[..])
            .read_record(&mut out)
            .unwrap();
        out
    }

    fn decoded(flags: u16, quals: &[u8], cram: bool) -> HcRead {
        let r = bam_record(flags, quals);
        hc_read(&r, &record_place(&r).unwrap(), cram).unwrap()
    }

    #[test]
    fn bam_quality_rule_is_the_first_score() {
        assert_eq!(decoded(0, &[30, 7], false).quals, [30, 7]);
        assert!(decoded(0, &[0xff, 7], false).quals.is_empty());
        assert_eq!(decoded(0, &[7, 0xff], false).quals, [7, 0xff]);
    }

    #[test]
    fn cram_decode_rules() {
        // CRAMCompressionRecord.java:418-430: missing scores become 30 unless all are missing.
        assert_eq!(decoded(0, &[0xff, 7], true).quals, [30, 7]);
        assert!(decoded(0, &[0xff, 0xff], true).quals.is_empty());
        // Not paired: no mate, 0x8/0x20 cleared, TLEN kept.
        let r = decoded(0x40 | 0x20 | 0x8 | 0x2, &[30, 30], true);
        assert_eq!(r.flags, 0x40 | 0x2);
        assert_eq!(
            (r.mate_contig, r.mate_start, r.template_len),
            (None, None, 77)
        );
        assert_eq!(r.mapq, 37);
        // Paired: kept. Unmapped: MAPQ 0.
        let r = decoded(0x1 | 0x8 | 0x20 | 0x4, &[30, 30], true);
        assert_eq!(r.flags, 0x1 | 0x8 | 0x20 | 0x4);
        assert_eq!((r.mate_contig, r.mate_start), (Some(0), Some(500)));
        assert_eq!(r.mapq, 0);
        // BAM keeps all of it.
        let r = decoded(0x20 | 0x8 | 0x4, &[30, 30], false);
        assert_eq!((r.flags, r.mapq), (0x20 | 0x8 | 0x4, 37));
        assert_eq!((r.mate_contig, r.mate_start), (Some(0), Some(500)));
    }

    #[test]
    fn htsjdk_overlap_rules() {
        let mut f = IntervalFilter {
            intervals: vec![qi(100, 200)],
            index: 0,
        };
        // Ends at 99: before the interval.
        assert!(matches!(
            f.compare_to_filter(&place(90, 10, false)),
            FilterState::Continue
        ));
        assert!(matches!(
            f.compare_to_filter(&place(91, 10, false)),
            FilterState::Matches
        ));
        // No reference length: ends one before its start.
        assert!(matches!(
            f.compare_to_filter(&place(100, 0, false)),
            FilterState::Continue
        ));
        assert!(matches!(
            f.compare_to_filter(&place(101, 0, false)),
            FilterState::Matches
        ));
        // Placed unmapped: ends at its start, whatever its CIGAR.
        assert!(matches!(
            f.compare_to_filter(&place(100, 0, true)),
            FilterState::Matches
        ));
        assert!(matches!(
            f.compare_to_filter(&place(200, 50, false)),
            FilterState::Matches
        ));
        assert!(matches!(
            f.compare_to_filter(&place(201, 5, false)),
            FilterState::Stop
        ));
        // Other references.
        let mut f = IntervalFilter {
            intervals: vec![qi(100, 200)],
            index: 0,
        };
        let mut other = place(150, 10, false);
        other.reference_index = -1;
        assert!(matches!(f.compare_to_filter(&other), FilterState::Continue));
        other.reference_index = 1;
        assert!(matches!(f.compare_to_filter(&other), FilterState::Stop));
    }
}
