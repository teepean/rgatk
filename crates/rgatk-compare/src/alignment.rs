//! A reader over BAM or CRAM files (format detected by file magic, not extension).
//!
//! CRAM normalisations applied while reading, so that "no difference" means what GATK's (htsjdk's)
//! reading would show: an unmapped read without a stored MAPQ reads as MAPQ 0 (noodles reports it
//! as unavailable/255; htsjdk 0), and `RG` is the read-group replacement that CRAM decoding
//! rebuilds from the read-group id, so it comes last among a read's tags (which is why strict tag
//! comparison is order-insensitive between a BAM and a CRAM). Nothing else is normalised.

use anyhow::{bail, Context, Result};
use noodles::sam::alignment::record::MappingQuality;
use noodles::sam::alignment::Record;
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, cram, fasta, sam};
use std::collections::VecDeque;
use std::fs::File;
use std::io::Read;
use std::path::Path;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlignmentFormat {
    Bam,
    Cram,
}

/// Detects the format by magic: `CRAM` for CRAM, a gzip/BGZF stream starting `1f 8b` for BAM.
pub fn detect_format(path: &Path) -> Result<AlignmentFormat> {
    let mut f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut magic = [0u8; 4];
    let mut got = 0;
    while got < 4 {
        let n = f.read(&mut magic[got..])?;
        if n == 0 {
            break;
        }
        got += n;
    }
    match &magic[..got] {
        b"CRAM" => Ok(AlignmentFormat::Cram),
        [0x1f, 0x8b, ..] => Ok(AlignmentFormat::Bam),
        _ => bail!("{}: neither a BAM nor a CRAM file", path.display()),
    }
}

enum Source {
    Bam {
        reader: bam::io::Reader<noodles::bgzf::io::Reader<File>>,
        record: bam::Record,
    },
    Cram {
        reader: cram::io::Reader<File>,
        container: cram::io::reader::Container,
        repository: fasta::Repository,
        pending: VecDeque<(RecordBuf, Option<Vec<String>>)>,
        /// Reference of the previous container, so a contig stays cached while it is reused.
        last_reference: Option<usize>,
    },
}

pub struct AlignmentReader {
    header: sam::Header,
    source: Source,
}

pub(crate) fn repository(reference: &Path) -> Result<fasta::Repository> {
    let mut builder = fasta::io::indexed_reader::Builder::default();
    let mut fai = reference.as_os_str().to_owned();
    fai.push(".fai");
    if !Path::new(&fai).exists() {
        eprintln!(
            "note: {} has no .fai; indexing it in memory",
            reference.display()
        );
        let index = fasta::fs::index(reference)
            .with_context(|| format!("indexing {}", reference.display()))?;
        builder = builder.set_index(index);
    }
    let reader = builder
        .build_from_path(reference)
        .with_context(|| format!("opening reference {}", reference.display()))?;
    Ok(fasta::Repository::new(
        fasta::repository::adapters::IndexedReader::new(reader),
    ))
}

impl AlignmentReader {
    /// Opens a BAM or CRAM. A CRAM needs `reference` (`-R`).
    pub fn open(path: &Path, reference: Option<&Path>) -> Result<Self> {
        let format = detect_format(path)?;
        let f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        match format {
            AlignmentFormat::Bam => {
                let mut reader = bam::io::Reader::new(f);
                let header = reader
                    .read_header()
                    .with_context(|| format!("reading header of {}", path.display()))?;
                Ok(Self {
                    header,
                    source: Source::Bam {
                        reader,
                        record: bam::Record::default(),
                    },
                })
            }
            AlignmentFormat::Cram => {
                let Some(reference) = reference else {
                    bail!(
                        "{} is a CRAM file; a reference is required (-R ref.fa)",
                        path.display()
                    );
                };
                let repository = repository(reference)?;
                let mut reader = cram::io::Reader::new(f);
                let header = reader
                    .read_header()
                    .with_context(|| format!("reading header of {}", path.display()))?;
                Ok(Self {
                    header,
                    source: Source::Cram {
                        reader,
                        container: cram::io::reader::Container::default(),
                        repository,
                        pending: VecDeque::new(),
                        last_reference: None,
                    },
                })
            }
        }
    }

    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    pub fn format(&self) -> AlignmentFormat {
        match self.source {
            Source::Bam { .. } => AlignmentFormat::Bam,
            Source::Cram { .. } => AlignmentFormat::Cram,
        }
    }

    pub fn next_record(&mut self) -> Result<Option<RecordBuf>> {
        Ok(self.next_entry(false)?.map(|(r, _)| r))
    }

    /// The next record plus, when `strict`, its aux fields as typed `TAG:type:value` strings in
    /// stored order, taken from the source record (a `RecordBuf` conversion would merge a
    /// repeated tag into one).
    pub fn next_entry(&mut self, strict: bool) -> Result<Option<(RecordBuf, Option<Vec<String>>)>> {
        match &mut self.source {
            Source::Bam { reader, record } => {
                if reader.read_record(record)? == 0 {
                    return Ok(None);
                }
                let tags = strict.then(|| strict_tags(record)).transpose()?;
                Ok(Some((
                    RecordBuf::try_from_alignment_record(&self.header, record)?,
                    tags,
                )))
            }
            Source::Cram {
                reader,
                container,
                repository,
                pending,
                last_reference,
            } => loop {
                if let Some(r) = pending.pop_front() {
                    return Ok(Some(r));
                }
                if reader.read_container(container)? == 0 {
                    return Ok(None);
                }
                let ch = container.compression_header()?;
                let first_new = pending.len();
                for slice in container.slices() {
                    let slice = slice?;
                    let (core, external) = slice.decode_blocks()?;
                    let records =
                        slice.records(repository.clone(), &self.header, &ch, &core, &external)?;
                    for record in records.iter() {
                        let mut r = RecordBuf::try_from_alignment_record(&self.header, &record)?;
                        // CRAM stores no MAPQ for unmapped reads; htsjdk reads them as 0
                        // (CRAMCompressionRecord.java:225), noodles as "unavailable" (255).
                        if r.flags().is_unmapped() && r.mapping_quality().is_none() {
                            *r.mapping_quality_mut() = MappingQuality::new(0);
                        }
                        let tags = strict.then(|| strict_tags(&record)).transpose()?;
                        pending.push_back((r, tags));
                    }
                }
                // Contigs are cached whole by the repository. Keep the cache while consecutive
                // containers stay on one reference (the common case on a sorted whole-genome
                // CRAM); otherwise drop it so memory stays at about one contig.
                let mut ids = pending
                    .iter()
                    .skip(first_new)
                    .map(|(r, _)| r.reference_sequence_id());
                let single = ids.next().filter(|first| ids.all(|id| id == *first));
                match single {
                    Some(Some(id)) if *last_reference == Some(id) => {}
                    Some(Some(id)) => {
                        repository.clear();
                        *last_reference = Some(id);
                    }
                    _ => {
                        repository.clear();
                        *last_reference = None;
                    }
                }
            },
        }
    }
}

/// The auxiliary fields of a record as `TAG:type:value` strings, in stored order, with the exact
/// type code (`B` arrays as `B:<subtype>,v1,v2`).
pub fn strict_tags(r: &dyn Record) -> Result<Vec<String>> {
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
