// Ported from GATK 4.6.2.0 FeatureDataSource.java (the index requirement), GATKTool.java
// (validateSequenceDictionaries) and ReferenceContext.java (setWindow's contig check) (Copyright
// Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE), and from htsjdk
// 4.2.0 AbstractVCFCodec.java (decodeLine, parseInfo, parseAlleles, createGenotypeMap,
// oneAllele, parseGenotypeAlleles, decodeInts), ParsingUtils.java (split) and VCFHeader.java
// (getSequenceDictionary) (MIT licence, Copyright (c) The Broad Institute). Changes: translated
// to Rust by rgatk contributors, 2026.

//! The gVCF reader of GenotypeGVCFs.
//!
//! [`GvcfReader::open`] makes GATK's startup checks in its order, then [`GvcfReader::next_line`]
//! hands out the record lines in file order, checking every record's contig (blocks included)
//! but skipping block records (ALT exactly `<NON_REF>`), which GenotypeGVCFs always drops
//! (recon §4 step 2). [`decode_record`] decodes a line the way htsjdk's `AbstractVCFCodec` does
//! for the fields GenotypeGVCFs uses (recon §5.1–5.2): INFO values stay text.

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::num::NonZeroUsize;
use std::path::Path;

use noodles::bgzf;
use rgatk_common::cancel::CancelFlag;
use rgatk_common::dictionary::{validate_dictionaries, DictContig, SequenceDictionary};

use super::header::{InfoType, InputHeader};
use crate::error::HcError;
use crate::variant::{Allele, Genotype};
use crate::vcf_out::has_block_compressed_extension;

/// One record line of the gVCF (never a block), with its contig checked.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RawRecord {
    /// Index into the input header's `contigs`.
    pub contig: usize,
    /// POS (1-based).
    pub start: i32,
    /// The 1-based line number in the file.
    pub line_number: u64,
    /// The line, without its line end.
    pub line: String,
}

/// An INFO value as htsjdk decodes it: one value is a `String`, a comma list a `List<String>`,
/// a bare key of a Flag (or undeclared) key `true`. `k=` and a bare key of a declared non-Flag
/// key are htsjdk's shared missing-value constant ([`InfoText::Missing`]), which reads as text
/// `.` but is not an ordinary string: `getAttributeAsInt` gives it the default, where a literal
/// `.` ([`InfoText::Value`]) is parsed and fails.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum InfoText {
    Missing,
    Value(String),
    List(Vec<String>),
    Flag,
}

/// A decoded record: the alleles as written (`<NON_REF>` included, REF first), INFO in file
/// order (a repeated key keeps its first place and its last value, as htsjdk's `HashMap`), and
/// the sample's genotype. ID, QUAL and FILTER are not kept: GenotypeGVCFs replaces them.
#[derive(Clone, Debug, PartialEq)]
pub struct GvcfRecord {
    pub contig: usize,
    pub start: i32,
    pub alleles: Vec<Allele>,
    pub info: Vec<(String, InfoText)>,
    pub genotype: Genotype,
}

/// The gVCF columns: 8 fixed, FORMAT and the one sample.
const COLUMNS: usize = 10;

/// The ALT of a block record.
const BLOCK_ALT: &str = "<NON_REF>";

/// Reads a gVCF for GenotypeGVCFs.
pub struct GvcfReader {
    input: Box<dyn BufRead + Send>,
    header: InputHeader,
    contigs: ContigCheck,
    line_number: u64,
    blocks_skipped: u64,
    buf: Vec<u8>,
    /// Polled by [`GvcfReader::next_line`] on the lines it scans ([`GvcfReader::set_cancel`]).
    cancel: Option<CancelFlag>,
}

impl GvcfReader {
    /// Opens the gVCF at `path` as GATK starts GenotypeGVCFs, given the reference's sequence
    /// dictionary `reference` (names and lengths, in order):
    /// 1. a block-compressed name without `<path>.tbi` is [`HcError::MissingFeatureIndex`]
    ///    (`FeatureDataSource`); a plain file needs no index;
    /// 2. the header is parsed;
    /// 3. a header naming other than one sample is [`HcError::GvcfSamples`];
    /// 4. the reference and the gVCF's `##contig` dictionaries are compared
    ///    (`validateDictionaries("reference", …, "features", …)`, no superset or order
    ///    requirement); a gVCF without `##contig` lines has no dictionary and is not compared.
    ///
    /// A BGZF file (recognised by its gzip magic) is decompressed on the calling thread with
    /// `decompress_threads` 0, else on that many threads; other files are read as text.
    pub fn open(
        path: &Path,
        reference: &[(String, u64)],
        decompress_threads: usize,
    ) -> Result<GvcfReader, HcError> {
        assert_file_is_readable(path)?;
        if has_block_compressed_extension(path) {
            let mut tbi = path.as_os_str().to_owned();
            tbi.push(".tbi");
            if !Path::new(&tbi).is_file() {
                return Err(HcError::MissingFeatureIndex {
                    path: path.display().to_string(),
                });
            }
        }
        let io_err = |source| HcError::Io {
            path: path.to_path_buf(),
            source,
        };
        let mut file = File::open(path).map_err(io_err)?;
        let mut magic = [0u8; 2];
        let n = read_up_to(&mut file, &mut magic).map_err(io_err)?;
        file.seek(SeekFrom::Start(0)).map_err(io_err)?;
        let input: Box<dyn BufRead + Send> = if n == 2 && magic == [0x1f, 0x8b] {
            match NonZeroUsize::new(decompress_threads) {
                None => Box::new(bgzf::io::Reader::new(file)),
                Some(n) => Box::new(bgzf::io::MultithreadedReader::with_worker_count(n, file)),
            }
        } else {
            Box::new(BufReader::with_capacity(1 << 16, file))
        };
        let mut reader = GvcfReader {
            input,
            header: InputHeader {
                path: path.to_path_buf(),
                meta: Vec::new(),
                contigs: Vec::new(),
                info_types: HashMap::new(),
                sample: String::new(),
            },
            contigs: ContigCheck::default(),
            line_number: 0,
            blocks_skipped: 0,
            buf: Vec::with_capacity(256),
            cancel: None,
        };

        let mut lines = Vec::new();
        while reader.read_line()? {
            let line = reader.line_text()?.to_owned();
            let last = !line.starts_with('#') || line.starts_with("#CHROM");
            lines.push(line);
            if last {
                break;
            }
        }
        let header = InputHeader::parse(path, &lines)?;

        if !header.contigs.is_empty() {
            let dict = |contigs: &[(String, u64)]| SequenceDictionary {
                contigs: contigs
                    .iter()
                    .map(|(name, length)| DictContig {
                        name: name.clone(),
                        length: *length,
                    })
                    .collect(),
            };
            validate_dictionaries(
                "reference",
                &dict(reference),
                "features",
                &dict(&header.contigs),
                false,
            )?;
        }
        let reference_names: HashSet<String> = reference.iter().map(|(n, _)| n.clone()).collect();
        reader.contigs = ContigCheck {
            names: header.contigs.iter().map(|(n, _)| n.clone()).collect(),
            ids: header
                .contigs
                .iter()
                .enumerate()
                .map(|(i, (name, _))| (name.clone(), i))
                .collect(),
            in_reference: header
                .contigs
                .iter()
                .map(|(name, _)| reference_names.contains(name))
                .collect(),
            reference_names,
            last: None,
        };
        reader.header = header;
        Ok(reader)
    }

    /// The gVCF's header.
    pub fn header(&self) -> &InputHeader {
        &self.header
    }

    /// From now on [`GvcfReader::next_line`] polls `cancel` every
    /// [`rgatk_common::cancel::CHECK_INTERVAL`] lines it scans, blocks included (a whole-genome
    /// gVCF can hold long runs of blocks between two variant lines), and returns
    /// [`HcError::Interrupted`] once it is set.
    pub fn set_cancel(&mut self, cancel: CancelFlag) {
        self.cancel = Some(cancel);
    }

    /// The block records skipped so far.
    pub fn blocks_skipped(&self) -> u64 {
        self.blocks_skipped
    }

    /// The next record line that is not a block, or `None` at the end. Every record is checked
    /// first, blocks included: a contig the reference lacks is
    /// [`HcError::ReferenceLacksContig`] (GATK's `ReferenceContext` at that record), and one the
    /// header does not declare is [`HcError::VcfInput`]. Lines starting `#` after the header are
    /// skipped, as htsjdk skips them. With a cancel flag ([`GvcfReader::set_cancel`]) a
    /// cancelled run is [`HcError::Interrupted`].
    pub fn next_line(&mut self) -> Result<Option<RawRecord>, HcError> {
        loop {
            if !self.read_line()? {
                return Ok(None);
            }
            let line_number = self.line_number;
            if self
                .cancel
                .as_ref()
                .is_some_and(|c| c.is_cancelled_every(line_number))
            {
                return Err(HcError::Interrupted);
            }
            let (contig, start, block) = {
                let line = std::str::from_utf8(&self.buf).map_err(|_| {
                    self.input_error(line_number, "the line is not valid UTF-8".into())
                })?;
                if line.starts_with('#') {
                    continue;
                }
                let mut cols = line.splitn(COLUMNS + 1, '\t');
                let chrom = cols.next().unwrap_or("");
                let pos = cols.next();
                let alt = cols.nth(2);
                if cols.clone().count() != COLUMNS - 5 {
                    let n = line.split('\t').count();
                    return Err(self.input_error(
                        line_number,
                        format!("expected {COLUMNS} tab-separated columns and saw {n}"),
                    ));
                }
                let contig = self.contigs.check(chrom).map_err(|undeclared| {
                    if undeclared {
                        HcError::VcfInput {
                            path: self.header.path.clone(),
                            line: line_number,
                            message: format!(
                                "the contig {chrom} is not declared by a ##contig header line"
                            ),
                        }
                    } else {
                        HcError::ReferenceLacksContig {
                            contig: chrom.to_owned(),
                        }
                    }
                })?;
                let pos = pos.unwrap_or("");
                let start = pos.parse::<i32>().map_err(|_| {
                    self.input_error(line_number, format!("the position {pos} is not an integer"))
                })?;
                (contig, start, alt == Some(BLOCK_ALT))
            };
            if block {
                self.blocks_skipped += 1;
                continue;
            }
            let bytes = std::mem::replace(&mut self.buf, Vec::with_capacity(256));
            // Checked as UTF-8 above.
            let line = String::from_utf8(bytes)
                .map_err(|e| HcError::Internal(format!("gVCF line not UTF-8: {e}")))?;
            return Ok(Some(RawRecord {
                contig,
                start,
                line_number,
                line,
            }));
        }
    }

    fn input_error(&self, line: u64, message: String) -> HcError {
        HcError::VcfInput {
            path: self.header.path.clone(),
            line,
            message,
        }
    }

    /// Reads the next line into `buf`, without its line end (`\n` or `\r\n`); false at the end.
    fn read_line(&mut self) -> Result<bool, HcError> {
        self.buf.clear();
        let n = self
            .input
            .read_until(b'\n', &mut self.buf)
            .map_err(|source| HcError::Io {
                path: self.header.path.clone(),
                source,
            })?;
        if n == 0 {
            return Ok(false);
        }
        if self.buf.last() == Some(&b'\n') {
            self.buf.pop();
            if self.buf.last() == Some(&b'\r') {
                self.buf.pop();
            }
        }
        self.line_number += 1;
        Ok(true)
    }

    /// The current line as text.
    fn line_text(&self) -> Result<&str, HcError> {
        std::str::from_utf8(&self.buf)
            .map_err(|_| self.input_error(self.line_number, "the line is not valid UTF-8".into()))
    }
}

/// The record contig check: the header's contigs and which of them the reference has.
#[derive(Default)]
struct ContigCheck {
    /// The header's contig names, in order.
    names: Vec<String>,
    /// Header contig names to their index.
    ids: HashMap<String, usize>,
    /// Per header contig: whether the reference has it.
    in_reference: Vec<bool>,
    reference_names: HashSet<String>,
    /// The header contig of the previous record.
    last: Option<usize>,
}

impl ContigCheck {
    /// The header contig index of `chrom`. Errors: `Err(false)` when the reference lacks it
    /// (checked first), `Err(true)` when the header does not declare it.
    fn check(&mut self, chrom: &str) -> Result<usize, bool> {
        if let Some(c) = self.last {
            if self.names[c] == chrom {
                return Ok(c);
            }
        }
        let Some(&c) = self.ids.get(chrom) else {
            return Err(self.reference_names.contains(chrom));
        };
        if !self.in_reference[c] {
            return Err(false);
        }
        self.last = Some(c);
        Ok(c)
    }
}

/// Reads until `buf` is full or the input ends; the number of bytes read.
fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// The FORMAT keys HaplotypeCaller writes in a gVCF; any other is refused.
const FORMAT_KEYS: [&str; 10] = [
    "GT", "AD", "DP", "GQ", "MIN_DP", "PGT", "PID", "PL", "PS", "SB",
];

/// Decodes `raw` as htsjdk's `AbstractVCFCodec` does, for the fields GenotypeGVCFs uses
/// (recon §5.1–5.2):
/// - **INFO** split on `;`: `k=v` is a `Value`, a comma list a `List`, `k=` the missing `.`; a
///   bare key is a `Flag` when the header declares it a Flag or does not declare it, else `.`;
///   `k=0` of a Flag key is skipped.
/// - **GT**: allele indexes (`.` is `None`), phased when the GT has a `|`.
/// - **Other FORMAT keys**: AD and PL int lists (one that does not parse is absent, as
///   `decodeInts` returns null); DP, GQ, MIN_DP and PS ints (GQ `-1` is absent); SB 4 ints;
///   PGT and PID strings. `.` and trailing missing fields are absent. A key HaplotypeCaller
///   never writes is an error naming it.
/// - ID, QUAL and FILTER are ignored.
pub fn decode_record(raw: &RawRecord, header: &InputHeader) -> Result<GvcfRecord, HcError> {
    let err = |message: String| HcError::VcfInput {
        path: header.path.clone(),
        line: raw.line_number,
        message,
    };
    let cols: Vec<&str> = raw.line.split('\t').collect();
    if cols.len() != COLUMNS {
        return Err(err(format!(
            "expected {COLUMNS} tab-separated columns and saw {}",
            cols.len()
        )));
    }

    let allele = |text: &str, is_ref: bool| {
        if text.is_empty() {
            return Err(err("empty alleles are not permitted in VCF records".into()));
        }
        Allele::create(text.as_bytes(), is_ref).map_err(|e| err(e.to_string()))
    };
    let mut alleles = vec![allele(cols[3], true)?];
    if cols[4] != "." {
        for alt in cols[4].split(',') {
            alleles.push(allele(alt, false)?);
        }
    }

    let info = parse_info(cols[7], header).map_err(err)?;
    let genotype = parse_genotype(cols[8], cols[9], alleles.len()).map_err(err)?;
    Ok(GvcfRecord {
        contig: raw.contig,
        start: raw.start,
        alleles,
        info,
        genotype,
    })
}

/// `AbstractVCFCodec.parseInfo`.
fn parse_info(field: &str, header: &InputHeader) -> Result<Vec<(String, InfoText)>, String> {
    if field.is_empty() {
        return Err(
            "The VCF specification requires a valid (non-zero length) info field".to_owned(),
        );
    }
    let mut out: Vec<(String, InfoText)> = Vec::new();
    if field == "." {
        return Ok(out);
    }
    if field.contains(' ') {
        return Err(format!(
            "The VCF specification does not allow for whitespace in the INFO field. Offending \
             field value was \"{field}\""
        ));
    }
    let is_flag = |key: &str| header.info_types.get(key) == Some(&InfoType::Flag);
    for item in field.split(';') {
        let (key, value) = match item.split_once('=') {
            Some((key, value)) => {
                let value = if value.contains(',') {
                    InfoText::List(value.split(',').map(str::to_owned).collect())
                } else if value.is_empty() {
                    InfoText::Missing
                } else if value == "0" && is_flag(key) {
                    continue;
                } else {
                    InfoText::Value(value.to_owned())
                };
                (key, value)
            }
            None => match header.info_types.get(item) {
                Some(t) if *t != InfoType::Flag => (item, InfoText::Missing),
                _ => (item, InfoText::Flag),
            },
        };
        match out.iter_mut().find(|(k, _)| k == key) {
            Some(slot) => slot.1 = value,
            None => out.push((key.to_owned(), value)),
        }
    }
    Ok(out)
}

/// `AbstractVCFCodec.createGenotypeMap` for the one sample, with rgatk's typed fields.
fn parse_genotype(format: &str, sample: &str, n_alleles: usize) -> Result<Genotype, String> {
    let keys: Vec<&str> = format.split(':').collect();
    let values: Vec<&str> = sample.split(':').collect();
    if keys.len() < values.len() {
        return Err(format!(
            "There are too many keys for the sample, keys = {format}, values = {sample}"
        ));
    }
    if let Some(key) = keys.iter().find(|k| !FORMAT_KEYS.contains(k)) {
        return Err(format!(
            "the FORMAT key {key} is not one HaplotypeCaller writes; rgatk GenotypeGVCFs does \
             not genotype it"
        ));
    }
    match keys.iter().position(|k| *k == "GT") {
        Some(0) => {}
        Some(i) => {
            return Err(format!(
                "Saw GT field at position {i}, but it must be at the first position for \
                 genotypes when present"
            ))
        }
        None => return Err("the genotype has no GT field".to_owned()),
    }
    let gt = values[0];
    let mut g = Genotype {
        phased: gt.contains('|'),
        ..Default::default()
    };
    for token in gt.split(['/', '|']).filter(|t| !t.is_empty()) {
        if token == "." {
            g.alleles.push(None);
            continue;
        }
        let i: usize = token.parse().map_err(|_| {
            format!("The following invalid GT allele index was encountered in the file: {token}")
        })?;
        if i >= n_alleles {
            return Err(format!(
                "The allele with index {token} is not defined in the REF/ALT columns in the record"
            ));
        }
        g.alleles.push(Some(i));
    }
    if g.alleles.is_empty() {
        return Err(format!("the GT {gt} names no allele"));
    }

    let int = |key: &str, v: &str| {
        v.parse::<i32>()
            .map_err(|_| format!("the FORMAT {key} value {v} is not an integer"))
    };
    let ints =
        |v: &str| -> Option<Vec<i32>> { v.split(',').map(|x| x.parse::<i32>().ok()).collect() };
    for (key, &v) in keys.iter().zip(&values).skip(1) {
        if v == "." {
            continue;
        }
        match *key {
            "AD" => g.ad = ints(v),
            "PL" => g.pl = ints(v),
            "DP" => g.dp = Some(int(key, v)?),
            "GQ" => {
                if v != "-1" {
                    g.gq = Some(int(key, v)?);
                }
            }
            "MIN_DP" => g.min_dp = Some(int(key, v)?),
            "PS" => g.ps = Some(int(key, v)?),
            "SB" => {
                g.sb = Some(
                    ints(v)
                        .filter(|sb| sb.len() == 4)
                        .ok_or_else(|| format!("the FORMAT SB value {v} is not 4 integers"))?,
                )
            }
            "PGT" => g.pgt = Some(v.to_owned()),
            "PID" => g.pid = Some(v.to_owned()),
            _ => unreachable!("FORMAT keys are checked above"),
        }
    }
    Ok(g)
}

/// `IOUtils.assertFileIsReadable(Path)`: exists, is a regular file, is readable; the message
/// carries the absolute path as a `file:` URI (`Path.toAbsolutePath().toUri()`).
fn assert_file_is_readable(path: &Path) -> Result<(), HcError> {
    let fail = |reason: &'static str| {
        let abs = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
        let text = abs.to_string_lossy().replace('\\', "/").replace(' ', "%20");
        let uri = if text.starts_with('/') {
            format!("file://{text}")
        } else {
            format!("file:///{text}")
        };
        HcError::CouldNotReadInputFile { uri, reason }
    };
    let meta = std::fs::metadata(path).map_err(|_| fail("It doesn't exist."))?;
    if !meta.is_file() {
        return Err(fail("It isn't a regular file"));
    }
    if File::open(path).is_err() {
        return Err(fail("It is not readable, check the file permissions"));
    }
    Ok(())
}
