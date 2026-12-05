//! The `REFERENCE_SEQUENCE` FASTA: the check GATK applies to it whatever the input format, the
//! sequence repository CRAM decoding reads from, and the check of the header's `@SQ` lines
//! (`LN`, `M5`) against it.
use std::collections::HashMap;
use std::io::{self, BufRead, Seek, SeekFrom};
use std::path::{Path, PathBuf};

use md5::{Digest, Md5};
use noodles::core::Region;
use noodles::fasta::{self, fai};
use noodles::sam;
use noodles::sam::header::record::value::map::reference_sequence::tag as sq_key;

use crate::error::MarkDupError;

/// An indexed FASTA (`<path>.fai`, or an index built in memory when there is none).
#[derive(Clone)]
pub struct Reference {
    path: PathBuf,
    index: fai::Index,
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/util/FileExtensions.java:38-48 (`FASTA`).
const FASTA_EXTENSIONS: [&str; 10] = [
    ".fasta",
    ".fasta.gz",
    ".fas",
    ".fas.gz",
    ".fa",
    ".fa.gz",
    ".fna",
    ".fna.gz",
    ".txt",
    ".txt.gz",
];

/// What GATK checks of `REFERENCE_SEQUENCE` for every input format, BAM included: MarkDuplicates
/// passes it to `SamReaderFactory.referenceSequence`
/// (picard/src/main/java/picard/sam/markduplicates/util/AbstractMarkDuplicatesCommandLineProgram.java:246),
/// which builds a `ReferenceSource` (htsjdk/src/main/java/htsjdk/samtools/SamReaderFactory.java:261-263)
/// that opens the FASTA at once (htsjdk/src/main/java/htsjdk/samtools/cram/ref/ReferenceSource.java:73-79).
/// Port of htsjdk/src/main/java/htsjdk/samtools/reference/ReferenceSequenceFileFactory.java:133-146
/// and :250-254 (`getFastaExtension`): the file name must end in one of htsjdk's FASTA extensions
/// (case-sensitive), then the file must open (htsjdk/src/main/java/htsjdk/samtools/reference/FastaSequenceFile.java:64,
/// or the indexed reader when a `.fai` exists). GATK fails with exit 3 (checked with the oracle);
/// rgatk with `UnsupportedReference` / `PathIo`.
pub fn check_path(path: &Path) -> Result<(), MarkDupError> {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if !FASTA_EXTENSIONS.iter().any(|ext| name.ends_with(ext)) {
        return Err(MarkDupError::UnsupportedReference {
            path: path.to_path_buf(),
        });
    }
    std::fs::File::open(path).map_err(|source| MarkDupError::PathIo {
        action: "cannot read reference",
        path: path.to_path_buf(),
        source,
    })?;
    Ok(())
}

/// Opens `path` (after `check_path`) with its `.fai` index; without one (GATK needs none for
/// MarkDuplicates) the FASTA is indexed in memory and a note says so on stderr.
pub fn open(path: &Path) -> Result<Reference, MarkDupError> {
    let read_error = |source| MarkDupError::PathIo {
        action: "cannot read reference",
        path: path.to_path_buf(),
        source,
    };
    check_path(path)?;
    let index = match fasta::fs::read_associated_index(path) {
        Ok(index) => index,
        Err(e) if e.kind() == io::ErrorKind::NotFound => {
            eprintln!(
                "rgatk MarkDuplicates: note: {} has no .fai index; indexing it in memory",
                path.display()
            );
            fasta::fs::index(path).map_err(read_error)?
        }
        Err(source) => {
            return Err(MarkDupError::PathIo {
                action: "cannot read the .fai index of reference",
                path: path.to_path_buf(),
                source,
            })
        }
    };
    // Fails now, not at the first CRAM slice, if the FASTA cannot be opened.
    fasta::io::indexed_reader::Builder::default()
        .set_index(index.clone())
        .build_from_path(path)
        .map_err(read_error)?;
    Ok(Reference {
        path: path.to_path_buf(),
        index,
    })
}

impl Reference {
    /// A repository over the FASTA with its own cache (and its own file handle): CRAM slices
    /// take their reference bases from one. It caches every contig it loads until `clear()` or
    /// until it and every clone are dropped; the CRAM reader and writer give each run of
    /// containers on one contig a repository of its own.
    pub fn new_repository(&self) -> Result<fasta::Repository, MarkDupError> {
        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(self.index.clone())
            .build_from_path(&self.path)
            .map_err(|e| self.read_error(e))?;
        let file_len = std::fs::metadata(&self.path)
            .map_err(|e| self.read_error(e))?
            .len();
        Ok(fasta::Repository::new(UppercaseContigs {
            reader,
            file_len,
        }))
    }

    /// Checks the header's `@SQ` lines against the FASTA, in header order, and stops at the first
    /// mismatch (`ReferenceMismatch` naming the contig):
    /// - an `@SQ` with `M5`: the contig must be in the FASTA, with the `@SQ`'s `LN` and with that
    ///   MD5 (hex, any case) of its sequence with the bytes outside `!`..`~` removed and letters
    ///   uppercased (SAM spec 1.3, `M5`);
    /// - an `@SQ` without `M5` whose contig is in the FASTA: same length as `LN` (a shorter
    ///   contig would make noodles panic slicing it for a CRAM slice,
    ///   noodles-cram io/reader/container/slice.rs:517-520). htsjdk does not compare lengths;
    ///   such a FASTA would decode wrong bases.
    ///
    /// Contigs only in the FASTA, and `@SQ`s without `M5` missing from it, are allowed (decoding a
    /// read on such a contig fails, `UppercaseContigs`). Reads one contig into memory at a time.
    pub fn verify_header_md5s(&self, header: &sam::Header) -> Result<(), MarkDupError> {
        let by_name: HashMap<&[u8], &fai::Record> = self
            .index
            .as_ref()
            .iter()
            .map(|r| (r.name().as_ref(), r))
            .collect();
        let mut reader = None;
        for (name, sq) in header.reference_sequences() {
            let m5 = sq.other_fields().get(&sq_key::MD5_CHECKSUM);
            let name: &[u8] = name.as_ref();
            let mismatch = |detail: String| MarkDupError::ReferenceMismatch {
                contig: String::from_utf8_lossy(name).into_owned(),
                detail,
            };
            let record = match (by_name.get(name), m5) {
                (Some(record), _) => record,
                (None, None) => continue,
                (None, Some(_)) => {
                    return Err(mismatch(format!(
                        "the contig is not in {}",
                        self.path.display()
                    )))
                }
            };
            let header_length = sq.length().get() as u64;
            if record.length() != header_length {
                return Err(mismatch(format!(
                    "length {} in {}, LN {header_length} in the header",
                    record.length(),
                    self.path.display()
                )));
            }
            let Some(m5) = m5 else {
                continue;
            };
            let reader = match &mut reader {
                Some(r) => r,
                None => reader.insert(
                    fasta::io::indexed_reader::Builder::default()
                        .set_index(self.index.clone())
                        .build_from_path(&self.path)
                        .map_err(|e| self.read_error(e))?,
                ),
            };
            let contig = reader
                .query(&Region::new(name, ..))
                .map_err(|e| self.read_error(e))?;
            let actual = hex(&normalized_md5(contig.sequence().as_ref()));
            let expected = String::from_utf8_lossy(m5.as_ref()).to_ascii_lowercase();
            if actual != expected {
                return Err(mismatch(format!(
                    "MD5 {actual} in {}, M5 {expected} in the header",
                    self.path.display()
                )));
            }
        }
        Ok(())
    }

    fn read_error(&self, source: io::Error) -> MarkDupError {
        MarkDupError::PathIo {
            action: "cannot read reference",
            path: self.path.clone(),
            source,
        }
    }
}

/// The `M5` digest (SAM spec 1.3: "All characters outside of the inclusive range 33 ('!') to
/// 126 ('~') are stripped out and all lowercase characters are converted to uppercase").
fn normalized_md5(sequence: &[u8]) -> [u8; 16] {
    let mut hasher = Md5::new();
    let mut buf = Vec::with_capacity(1 << 16);
    for chunk in sequence.chunks(1 << 16) {
        buf.clear();
        buf.extend(
            chunk
                .iter()
                .filter(|b| (b'!'..=b'~').contains(*b))
                .map(u8::to_ascii_uppercase),
        );
        hasher.update(&buf);
    }
    hasher.finalize().into()
}

fn hex(bytes: &[u8]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
}

/// Repository adapter returning each contig upper-cased, as htsjdk's reference source hands
/// CRAM decoding its bases. Port of
/// htsjdk/src/main/java/htsjdk/samtools/cram/ref/ReferenceSource.java:128-138 (`addToCache`:
/// `StringUtil.toUpperCase` of every byte). A contig missing from the FASTA is an error, not
/// noodles' panic on a missing sequence.
///
/// The bases are read as noodles' `IndexedReader::query` of the whole contig reads them (from the
/// `.fai` offset to the next definition line or the end of the file, line ends dropped), into a
/// buffer of the `.fai` length and upper-cased in place: `fasta::Repository::get` clones what this
/// returns, so a contig is held twice while it loads, and a buffer grown by doubling (`query`)
/// or an upper-cased copy would add up to one more contig (250 MB for hs37d5's chr1).
struct UppercaseContigs<R> {
    reader: fasta::io::IndexedReader<R>,
    /// The FASTA's size: bounds the buffer a corrupt `.fai` length could ask for.
    file_len: u64,
}

impl<R> UppercaseContigs<R>
where
    R: BufRead + Seek,
{
    fn read_contig(&mut self, name: &[u8]) -> io::Result<Vec<u8>> {
        let index = self.reader.index();
        let offset = index.query(&Region::new(name, ..))?;
        let length = index
            .as_ref()
            .iter()
            .find(|r| r.name() == name)
            .map_or(0, fai::Record::length);
        let capacity = usize::try_from(length.min(self.file_len)).unwrap_or(0);
        self.reader.get_mut().seek(SeekFrom::Start(offset))?;
        let mut bases = Vec::with_capacity(capacity);
        self.reader.read_sequence(&mut bases)?;
        bases.make_ascii_uppercase();
        Ok(bases)
    }
}

impl<R> fasta::repository::Adapter for UppercaseContigs<R>
where
    R: BufRead + Seek + Send + Sync,
{
    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        Some(
            self.read_contig(name)
                .map(|bases| {
                    fasta::Record::new(
                        fasta::record::Definition::new(name, None),
                        fasta::record::Sequence::from(bases),
                    )
                })
                .map_err(|e| {
                    io::Error::new(
                        e.kind(),
                        format!("reference contig {}: {e}", String::from_utf8_lossy(name)),
                    )
                }),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normalized_md5_strips_and_uppercases() {
        // samtools/htslib: md5 of "ACGT" (the SAM spec's normalised form of "ac gt\n").
        let want = hex(&normalized_md5(b"ACGT"));
        assert_eq!(want, "f1f8f4bf413b16ad135722aa4591043e");
        assert_eq!(hex(&normalized_md5(b"ac gt\n")), want);
        assert_eq!(
            hex(&normalized_md5(b"")),
            "d41d8cd98f00b204e9800998ecf8427e"
        );
    }
}
