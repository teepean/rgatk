//! A reader over BAM or CRAM files (format detected by file magic, not extension).

use anyhow::{bail, Context, Result};
use noodles::sam::alignment::record::MappingQuality;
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
        pending: VecDeque<RecordBuf>,
    },
}

pub struct AlignmentReader {
    header: sam::Header,
    source: Source,
}

fn repository(reference: &Path) -> Result<fasta::Repository> {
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
        match &mut self.source {
            Source::Bam { reader, record } => {
                if reader.read_record(record)? == 0 {
                    return Ok(None);
                }
                Ok(Some(RecordBuf::try_from_alignment_record(
                    &self.header,
                    record,
                )?))
            }
            Source::Cram {
                reader,
                container,
                repository,
                pending,
            } => loop {
                if let Some(r) = pending.pop_front() {
                    return Ok(Some(r));
                }
                if reader.read_container(container)? == 0 {
                    return Ok(None);
                }
                repository.clear();
                let ch = container.compression_header()?;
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
                        pending.push_back(r);
                    }
                }
            },
        }
    }
}
