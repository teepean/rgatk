// Ported from GATK 4.6.2.0 ReadsPathDataSource.java, SamReaderQueryingIterator.java, IUPACReadTransformer.java, BaseUtils.java, SAMRecordToGATKReadAdapter.java and IntervalUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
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
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value as ValueBuf;
use noodles::sam::alignment::record_buf::Data;
use noodles::sam::header::record::value::map::read_group::tag as rg_tag;
use noodles::{bam, bgzf, cram, csi, fasta, sam};
use rgatk_common::cram21::CramInput;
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
    /// CRAM of version `major.minor` (2.1 is read through `rgatk_common::cram21`).
    Cram {
        major: u8,
        minor: u8,
    },
}

enum CramIndex {
    Crai(cram::crai::Index),
    /// htsjdk's BAI over a CRAM (`CRAMBAIIndexer`): a chunk's "virtual position" is the
    /// container's file offset << 16 | the slice's number in it.
    Bai(bam::bai::Index),
}

enum Source {
    Bam {
        reader: bam::io::Reader<bgzf::io::Reader<BufReader<File>>>,
        index: Box<dyn BinningIndex + Send>,
    },
    Cram {
        reader: cram::io::Reader<BufReader<CramInput<File>>>,
        index: CramIndex,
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
    /// Set by [`ReadSource::name_missing_sample`]: reads that name no read group of `header`
    /// get this one's ID.
    default_read_group: Option<Vec<u8>>,
}

/// The sample, and the ID of the read group added for it, of reads whose header names none
/// ([`ReadSource::name_missing_sample`]).
pub const DEFAULT_SAMPLE: &str = "sample";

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
        let is_cram = matches!(format, Format::Cram { .. });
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
            Format::Cram { major, minor } => {
                let input = File::open(input)
                    .and_then(|f| CramInput::open(f, major, minor))
                    .map_err(io_err)?;
                let mut reader = cram::io::Reader::new(BufReader::with_capacity(1 << 16, input));
                let header = reader.read_header().map_err(io_err)?;
                // Told apart by content, as htsjdk does (SamIndexes.asBaiSeekableStreamOrNull).
                let mut magic = Vec::new();
                File::open(&index_path)
                    .and_then(|f| f.take(4).read_to_end(&mut magic))
                    .map_err(index_err)?;
                let index = if magic == b"BAI\x01" {
                    CramIndex::Bai(bam::bai::fs::read(&index_path).map_err(index_err)?)
                } else {
                    CramIndex::Crai(cram::crai::fs::read(&index_path).map_err(index_err)?)
                };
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
            default_read_group: None,
        })
    }

    /// Not in GATK, which refuses such reads: when the header names no sample (no `@RG` line, or
    /// none with `SM`), makes all reads one sample, [`DEFAULT_SAMPLE`], and returns true. Every
    /// `@RG` line gets that `SM` and keeps its other fields. From here on a read without `RG`, or
    /// whose `RG` is not in the header, gets the header's read group if there is exactly one (so
    /// in flow mode it has its flow order), else one added with the ID [`DEFAULT_SAMPLE`]. So the
    /// rest of the run sees the reads as if they had been given a read group (`samtools
    /// addreplacerg`). A header that names a sample is left alone, and false is returned.
    pub fn name_missing_sample(&mut self) -> bool {
        if !crate::regions::samples_from_header(&self.header).is_empty() {
            return false;
        }
        let groups = self.header.read_groups_mut();
        let default = match groups.keys().next() {
            Some(id) if groups.len() == 1 => id.to_vec(),
            _ => {
                groups.entry(DEFAULT_SAMPLE.into()).or_default();
                DEFAULT_SAMPLE.into()
            }
        };
        for group in groups.values_mut() {
            group
                .other_fields_mut()
                .insert(rg_tag::SAMPLE, DEFAULT_SAMPLE.into());
        }
        self.default_read_group = Some(default);
        true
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
        let default_read_group = self.default_read_group.as_deref();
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
                        reader: csi::io::Query::new(reader.get_mut(), chunks),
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
                    let offsets = match index {
                        CramIndex::Crai(index) => {
                            cram_container_offsets(index, reads_id, &intervals)
                        }
                        CramIndex::Bai(index) => {
                            cram_container_offsets_bai(index, reads_id, &intervals)
                                .map_err(reads_err)?
                        }
                    };
                    Inner::Cram {
                        reader,
                        offsets: offsets.into_iter(),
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
            block: Vec::new(),
            done: false,
            default_read_group,
        })
    }
}

/// Port of htsjdk SamFiles.java:37-106 (`findIndex`, `lookForIndex`, `unsymlinkAndLookForIndex`),
/// for the index kinds rgatk reads: `x.bam` → `x.bai`, `x.csi`, `x.bam.bai`, `x.bam.csi`;
/// `x.cram` → `x.crai`, `x.cram.crai`, `x.cram.bai` (htsjdk would also take `x.cram.csi`, which
/// it never writes); then the same beside the file the path links to.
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
            Format::Cram { .. } => {
                if let Some(stem) = name.strip_suffix(".cram") {
                    if let Some(p) = sibling(format!("{stem}.crai")) {
                        return Some(p);
                    }
                }
                sibling(format!("{name}.crai")).or_else(|| sibling(format!("{name}.bai")))
            }
        }
    }
    look(input, format).or_else(|| {
        let real = std::fs::canonicalize(input).ok()?;
        look(&real, format)
    })
}

/// BAM (BGZF whose data starts `BAM\1`) or CRAM (`CRAM` magic), by content. A CRAM of a version
/// htsjdk does not read fails here, before any index is looked for: htsjdk reads the CRAM header
/// first (`CramIO.readCramHeader`, CramIO.java:131-132).
fn detect_format(input: &Path) -> Result<Format, HcError> {
    let io_err = |source| HcError::Io {
        path: input.to_path_buf(),
        source,
    };
    let mut magic = [0u8; 6];
    let mut file = File::open(input).map_err(io_err)?;
    let n = read_up_to(&mut file, &mut magic).map_err(io_err)?;
    if n >= 4 && &magic[..4] == b"CRAM" {
        let reads_err = |message| HcError::Reads {
            path: input.to_path_buf(),
            message,
        };
        if n < 6 {
            // htsjdk reads the missing version bytes as -1.
            let byte = |i: usize| if i < n { i32::from(magic[i]) } else { -1 };
            return Err(reads_err(format!(
                "CRAM version {}.{} is not supported",
                byte(4),
                byte(5)
            )));
        }
        let (major, minor) = (magic[4], magic[5]);
        rgatk_common::cram21::check_cram_version(major, minor).map_err(reads_err)?;
        return Ok(Format::Cram { major, minor });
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
#[derive(Debug)]
struct RecordPlace {
    /// `getReferenceIndex`: -1 for none.
    reference_index: i32,
    /// `getAlignmentStart`: 0 for none.
    start: i32,
    unmapped: bool,
    /// Reference length of the CIGAR; 0 for a read with the unmapped flag, whose CIGAR is not
    /// decoded.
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
            // One base more than the span: htsjdk records a multi-reference slice's span one base
            // short (Slice.java), and the record filter decides anyway.
            let end = start + r.alignment_span().max(1) as i64;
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

/// [`cram_container_offsets`] from a BAI over the CRAM. htsjdk writes one chunk per slice and
/// merges only chunks of one container, so the containers are the chunks' starts.
fn cram_container_offsets_bai(
    index: &bam::bai::Index,
    reads_id: usize,
    intervals: &[QueryInterval],
) -> io::Result<Vec<u64>> {
    let mut offsets = Vec::new();
    for iv in intervals {
        let (Ok(start), Ok(end)) = (
            Position::try_from(iv.start.max(1) as usize),
            Position::try_from(iv.end.max(1) as usize),
        ) else {
            continue;
        };
        let chunks = index.query(reads_id, (start..=end).into())?;
        offsets.extend(chunks.iter().map(|c| c.start().compressed()));
    }
    offsets.sort_unstable();
    offsets.dedup();
    Ok(offsets)
}

enum Inner<'a> {
    Empty,
    Bam {
        reader: csi::io::Query<'a, bgzf::io::Reader<BufReader<File>>>,
    },
    Cram {
        reader: &'a mut cram::io::Reader<BufReader<CramInput<File>>>,
        offsets: std::vec::IntoIter<u64>,
        repository: fasta::Repository,
        /// The current container's records, BAM-encoded (record blocks without `block_size`).
        records: VecDeque<Vec<u8>>,
    },
}

struct Query<'a> {
    path: &'a Path,
    header: &'a sam::Header,
    filter: IntervalFilter,
    inner: Inner<'a>,
    /// The current record: a BAM record block without its `block_size`.
    block: Vec<u8>,
    done: bool,
    /// [`ReadSource::default_read_group`].
    default_read_group: Option<&'a [u8]>,
}

impl Query<'_> {
    /// Gives `read` the default read group, if there is one and the read names none of the
    /// header's ([`ReadSource::name_missing_sample`]).
    fn with_read_group(&self, mut read: HcRead) -> HcRead {
        if let Some(default) = self.default_read_group {
            let known = matches!(read.data.get(b"RG"), Some(ValueBuf::String(id))
                if self.header.read_groups().contains_key(id.as_slice()));
            if !known {
                read.data
                    .insert(Tag::READ_GROUP, ValueBuf::String(default.into()));
            }
        }
        read
    }

    fn reads_err(&self, message: String) -> HcError {
        HcError::Reads {
            path: self.path.to_path_buf(),
            message,
        }
    }

    /// The next record in file order (a BAM record block) into `self.block`; false at the end.
    fn next_record(&mut self) -> Result<bool, HcError> {
        match &mut self.inner {
            Inner::Empty => Ok(false),
            Inner::Bam { reader } => match read_block(reader, &mut self.block) {
                Ok(more) => Ok(more),
                Err(e) => Err(self.reads_err(e.to_string())),
            },
            Inner::Cram {
                reader,
                offsets,
                repository,
                records,
            } => loop {
                if let Some(r) = records.pop_front() {
                    self.block = r;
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
    reader: &mut cram::io::Reader<BufReader<CramInput<File>>>,
    offset: u64,
    header: &sam::Header,
    repository: &fasta::Repository,
) -> io::Result<VecDeque<Vec<u8>>> {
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
            rgatk_common::cram_record::write_as_bam(&mut writer, header, &record)?;
        }
    }
    let bytes = writer.into_inner();
    let mut src = &bytes[..];
    let mut out = VecDeque::new();
    loop {
        let mut block = Vec::new();
        if !read_block(&mut src, &mut block)? {
            break;
        }
        out.push_back(block);
    }
    Ok(out)
}

/// The smallest BAM record block: the 32 bytes of fixed fields.
const MIN_BLOCK_SIZE: usize = 32;

/// One BAM record into `block`, without its `block_size`: a u32 LE `block_size`, then that many
/// bytes. False at a clean end of input (no byte of a `block_size`). The block is checked to hold
/// the fields its lengths give (name, CIGAR, SEQ, QUAL), as noodles' BAM reader checks it, so
/// `bam::RecordRef` can read them.
fn read_block(reader: &mut impl Read, block: &mut Vec<u8>) -> io::Result<bool> {
    let mut size = [0u8; 4];
    match read_up_to(reader, &mut size)? {
        0 => return Ok(false),
        4 => {}
        _ => {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "failed to fill whole buffer",
            ))
        }
    }
    let n = u32::from_le_bytes(size) as usize;
    if n < MIN_BLOCK_SIZE {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    block.resize(n, 0);
    reader.read_exact(block)?;
    let name_len = usize::from(block[8]);
    let cigar_ops = usize::from(u16::from_le_bytes([block[12], block[13]]));
    let bases = u32::from_le_bytes([block[16], block[17], block[18], block[19]]) as usize;
    if n < MIN_BLOCK_SIZE + name_len + 4 * cigar_ops + bases.div_ceil(2) + bases {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    Ok(true)
}

/// A view of a block `read_block` read.
fn record_ref(block: &[u8]) -> io::Result<bam::RecordRef<'_>> {
    bam::RecordRef::new(block).ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))
}

/// The i32 LE at `offset` of a record block.
fn block_i32(block: &[u8], offset: usize) -> i32 {
    i32::from_le_bytes([
        block[offset],
        block[offset + 1],
        block[offset + 2],
        block[offset + 3],
    ])
}

/// htsjdk `CigarOperator.binaryToEnum` (CigarOperator.java:122-144): BAM op codes 0..=8 are
/// `M I D N S H P = X`; any other code is an `IllegalArgumentException`.
fn cigar_op(code: u32) -> Option<CigarOp> {
    Some(match code {
        0 => CigarOp::Match,
        1 => CigarOp::Insertion,
        2 => CigarOp::Deletion,
        3 => CigarOp::Skip,
        4 => CigarOp::SoftClip,
        5 => CigarOp::HardClip,
        6 => CigarOp::Pad,
        7 => CigarOp::SequenceMatch,
        8 => CigarOp::SequenceMismatch,
        _ => return None,
    })
}

/// Raw BAM CIGAR words as htsjdk's `BinaryCigarCodec.decode` reads them
/// (BinaryCigarCodec.java:59-88: `op = w & 0xf`, `len = w >>> 4`), each op by
/// [`cigar_op`]; `Err(code)` for the first code above 8.
fn decode_cigar(raw: &[u8]) -> Result<Vec<(CigarOp, u32)>, u32> {
    let mut ops = Vec::with_capacity(raw.len() / 4);
    for w in raw.as_chunks::<4>().0 {
        let w = u32::from_le_bytes(*w);
        ops.push((cigar_op(w & 0xf).ok_or(w & 0xf)?, w >> 4));
    }
    Ok(ops)
}

/// The reference length of raw BAM CIGAR words (htsjdk `Cigar.getReferenceLength` of
/// [`decode_cigar`]'s ops, without building them); `Err(code)` as there.
fn cigar_reference_length(raw: &[u8]) -> Result<i32, u32> {
    let mut length = 0i32;
    for w in raw.as_chunks::<4>().0 {
        let w = u32::from_le_bytes(*w);
        if cigar_op(w & 0xf).ok_or(w & 0xf)?.consumes_reference() {
            length += (w >> 4) as i32;
        }
    }
    Ok(length)
}

/// htsjdk's message for a CIGAR op code above 8 (CigarOperator.java:143).
fn unrecognized_cigar_op(code: u32) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("Unrecognized CigarOperator: {code}"),
    )
}

/// The place of a record block as htsjdk's query filter reads it from a `BAMRecord`.
/// `getAlignmentStart` is raw POS + 1 (BAMRecordCodec.java:271), 0 for raw -1. `getAlignmentEnd`
/// (SAMRecord.java:610-619) returns 0 for a read with the unmapped flag without decoding its
/// CIGAR (a `BAMRecord` decodes it lazily, BAMRecord.java:270-288), so such a read's CIGAR is not
/// read here (reference length 0; `compare_interval_to_record` does not use it); any other read's
/// CIGAR is decoded, and an op code above 8 fails as htsjdk's does.
fn record_place(block: &[u8]) -> io::Result<RecordPlace> {
    let record = record_ref(block)?;
    let reference_index = match record.reference_sequence_id().transpose()? {
        Some(id) => id as i32,
        None => -1,
    };
    let start = block_i32(block, 4).wrapping_add(1);
    let unmapped = record.flags().is_unmapped();
    let reference_length = if unmapped {
        0
    } else {
        cigar_reference_length(record.cigar().as_ref()).map_err(unrecognized_cigar_op)?
    };
    Ok(RecordPlace {
        reference_index,
        start,
        unmapped,
        reference_length,
    })
}

/// htsjdk's `SAMRecord` of a BAM record (BAMRecord.java) or of a CRAM record (`cram`: the
/// noodles BAM encoding of it, then CRAMCompressionRecord.java's decode rules that noodles does
/// not share, as in rgatk-markdup `cram_decode::apply_htsjdk_decoding`).
fn hc_read(block: &[u8], place: &RecordPlace, cram: bool) -> io::Result<HcRead> {
    let record = record_ref(block)?;
    let mut flags = u16::from(record.flags());
    let mut mapq = record.mapping_quality().map_or(255, u8::from);
    let mut mate_contig = record.mate_reference_sequence_id().transpose()?;
    // BAMRecordCodec.java:279 and BAMRecord.java:118: `mateAlignmentStart` is raw PNEXT + 1,
    // whatever its value (htsjdk's 0, raw -1, is none).
    let raw_pnext = block_i32(block, 24);
    let mut mate_start = (raw_pnext != -1).then(|| raw_pnext.wrapping_add(1));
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
    // A read with the unmapped flag whose CIGAR does not decode: htsjdk never decodes it on
    // HaplotypeCaller's path (its place needs no CIGAR, and the read filters reject the read
    // before any filter reads the CIGAR), so it is kept with no CIGAR.
    let (cigar, reference_length) = match decode_cigar(record.cigar().as_ref()) {
        Ok(cigar) if place.unmapped => {
            let length = cigar
                .iter()
                .filter(|(op, _)| op.consumes_reference())
                .map(|&(_, n)| n as i32)
                .sum();
            (cigar, length)
        }
        Ok(cigar) => (cigar, place.reference_length),
        Err(_) if place.unmapped => (Vec::new(), 0),
        Err(code) => return Err(unrecognized_cigar_op(code)),
    };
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
        end: place.start + reference_length - 1,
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
            let place = match record_place(&self.block) {
                Ok(p) => p,
                Err(e) => break Some(Err(self.reads_err(e.to_string()))),
            };
            match self.filter.compare_to_filter(&place) {
                FilterState::Continue => continue,
                FilterState::Stop => break None,
                FilterState::Matches => {
                    break Some(
                        hc_read(&self.block, &place, self.is_cram())
                            .map(|read| self.with_read_group(read))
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

    /// A BAM record block (no `block_size`) with `flags`, `quals` (raw), mate on contig 0 at 500.
    fn bam_record(flags: u16, quals: &[u8]) -> Vec<u8> {
        use noodles::sam::alignment::io::Write as _;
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
        let mut block = Vec::new();
        assert!(read_block(&mut &bytes[..], &mut block).unwrap());
        block
    }

    /// A record block on contig 0 at POS 1 (raw 0), named `r`, with `flags`, RNEXT `rnext`, raw
    /// PNEXT `raw_pnext`, the CIGAR words `ops` as `(code, len)`, and SEQ `A`s and QUAL 30s as
    /// long as the read length the codes 0..=8 give.
    fn block_with(flags: u16, rnext: i32, raw_pnext: i32, ops: &[(u32, u32)]) -> Vec<u8> {
        let read_len: u32 = ops
            .iter()
            .filter(|(code, _)| matches!(code, 0 | 1 | 4 | 7 | 8))
            .map(|&(_, n)| n)
            .sum();
        let mut b = Vec::new();
        b.extend(0i32.to_le_bytes()); // refID
        b.extend(0i32.to_le_bytes()); // POS
        b.push(2); // l_read_name
        b.push(60); // MAPQ
        b.extend(4680u16.to_le_bytes()); // bin
        b.extend((ops.len() as u16).to_le_bytes());
        b.extend(flags.to_le_bytes());
        b.extend(read_len.to_le_bytes());
        b.extend(rnext.to_le_bytes());
        b.extend(raw_pnext.to_le_bytes());
        b.extend(0i32.to_le_bytes()); // TLEN
        b.extend(b"r\0");
        for &(code, len) in ops {
            b.extend(((len << 4) | code).to_le_bytes());
        }
        b.extend(std::iter::repeat_n(0x11, read_len.div_ceil(2) as usize)); // A
        b.extend(std::iter::repeat_n(30, read_len as usize));
        b
    }

    fn decoded(flags: u16, quals: &[u8], cram: bool) -> HcRead {
        let b = bam_record(flags, quals);
        hc_read(&b, &record_place(&b).unwrap(), cram).unwrap()
    }

    #[test]
    fn decode_cigar_follows_htsjdk_binary_to_enum() {
        let words: Vec<u8> = (0u32..=8)
            .flat_map(|op| ((3 << 4) | op).to_le_bytes())
            .collect();
        let ops = decode_cigar(&words).unwrap();
        assert_eq!(
            ops.iter().map(|(k, _)| *k).collect::<Vec<_>>(),
            [
                CigarOp::Match,
                CigarOp::Insertion,
                CigarOp::Deletion,
                CigarOp::Skip,
                CigarOp::SoftClip,
                CigarOp::HardClip,
                CigarOp::Pad,
                CigarOp::SequenceMatch,
                CigarOp::SequenceMismatch
            ]
        );
        assert!(ops.iter().all(|&(_, n)| n == 3));
        assert_eq!(decode_cigar(&((2u32 << 4) | 9).to_le_bytes()), Err(9));
        assert_eq!(decode_cigar(&((2u32 << 4) | 15).to_le_bytes()), Err(15));
    }

    #[test]
    fn pnext_below_minus_one_is_htsjdk_mate_start() {
        // mpileup-SCR.bam: RNEXT *, PNEXT -155264056 (raw -155264057)
        let b = block_with(99, -1, -155_264_057, &[(0, 5)]);
        let r = hc_read(&b, &record_place(&b).unwrap(), false).unwrap();
        assert_eq!((r.mate_contig, r.mate_start), (None, Some(-155_264_056)));
        let b = block_with(99, 0, -1, &[(0, 5)]);
        assert_eq!(
            hc_read(&b, &record_place(&b).unwrap(), false)
                .unwrap()
                .mate_start,
            None
        );
    }

    #[test]
    fn op_9_is_ignored_on_unmapped_reads_and_fatal_on_mapped_ones() {
        let ops = [(0, 1), (9, 2), (0, 1)]; // 1M2B1M (view.003.expected.sam p005)
        let b = block_with(0x4, 0, 24, &ops);
        let p = record_place(&b).unwrap();
        assert_eq!(p.reference_length, 0);
        assert!(hc_read(&b, &p, false).unwrap().cigar.is_empty());
        let e = record_place(&block_with(0, 0, 24, &ops)).unwrap_err();
        assert_eq!(e.to_string(), "Unrecognized CigarOperator: 9");
    }

    #[test]
    fn unmapped_read_keeps_its_decodable_cigar_and_end() {
        // An unmapped read's CIGAR is not needed for its place, but `HcRead` keeps it, as before.
        let b = block_with(0x4, 0, 24, &[(0, 3), (2, 2), (0, 1)]);
        let r = hc_read(&b, &record_place(&b).unwrap(), false).unwrap();
        assert_eq!(
            r.cigar,
            [
                (CigarOp::Match, 3),
                (CigarOp::Deletion, 2),
                (CigarOp::Match, 1)
            ]
        );
        assert_eq!((r.start, r.end), (1, 6));
    }

    #[test]
    fn read_block_splits_on_block_size() {
        let a = block_with(0, -1, -1, &[(0, 3)]);
        let b = block_with(0x4, -1, -1, &[]);
        let mut bytes = Vec::new();
        for blk in [&a, &b] {
            bytes.extend((blk.len() as u32).to_le_bytes());
            bytes.extend(blk.iter());
        }
        let mut src = &bytes[..];
        let mut block = Vec::new();
        assert!(read_block(&mut src, &mut block).unwrap());
        assert_eq!(block, a);
        assert!(read_block(&mut src, &mut block).unwrap());
        assert_eq!(block, b);
        assert!(!read_block(&mut src, &mut block).unwrap());
        // A truncated record, a block_size cut short and a block too small for its fields fail.
        assert!(read_block(&mut &bytes[..bytes.len() - 1], &mut block).is_ok());
        let mut src = &bytes[a.len() + 4..bytes.len() - 1];
        assert!(read_block(&mut src, &mut block).is_err());
        assert!(read_block(&mut &[1u8, 0][..], &mut block).is_err());
        let mut short = (a.len() as u32 - 1).to_le_bytes().to_vec();
        short.extend(&a[..a.len() - 1]);
        assert!(read_block(&mut &short[..], &mut block).is_err());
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
