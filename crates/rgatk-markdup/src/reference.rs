//! The `REFERENCE_SEQUENCE` FASTA: the check GATK applies to it whatever the input format, the
//! sequence repository CRAM decoding reads from, and the check of the header's `@SQ` lines
//! (`LN`, `M5`) against it.
use std::collections::HashMap;
use std::io::{self, BufRead, Seek};
use std::path::{Path, PathBuf};

use md5::{Digest, Md5};
use noodles::core::Region;
use noodles::fasta::{self, fai};
use noodles::sam;
use noodles::sam::header::record::value::map::reference_sequence::tag as sq_key;

use crate::error::MarkDupError;

/// An indexed FASTA (`<path>.fai`, or an index built in memory when there is none).
pub struct Reference {
    path: PathBuf,
    index: fai::Index,
    repository: fasta::Repository,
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
    let reader = fasta::io::indexed_reader::Builder::default()
        .set_index(index.clone())
        .build_from_path(path)
        .map_err(read_error)?;
    Ok(Reference {
        path: path.to_path_buf(),
        index,
        repository: fasta::Repository::new(UppercaseContigs { reader }),
    })
}

impl Reference {
    /// The repository CRAM slices take their reference bases from. It caches every contig it
    /// loads until `clear()` (shared by every clone): the CRAM reader clears it when the
    /// container reference changes.
    pub fn repository(&self) -> fasta::Repository {
        self.repository.clone()
    }

    /// A repository over the same FASTA with its own cache (and its own file handle), for a
    /// CRAM writer that clears its cache independently of the reader's.
    pub fn new_repository(&self) -> Result<fasta::Repository, MarkDupError> {
        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(self.index.clone())
            .build_from_path(&self.path)
            .map_err(|e| self.read_error(e))?;
        Ok(fasta::Repository::new(UppercaseContigs { reader }))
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
struct UppercaseContigs<R> {
    reader: fasta::io::IndexedReader<R>,
}

impl<R> fasta::repository::Adapter for UppercaseContigs<R>
where
    R: BufRead + Seek + Send + Sync,
{
    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        let record = match self.reader.query(&Region::new(name, ..)) {
            Ok(r) => r,
            Err(e) => {
                return Some(Err(io::Error::new(
                    e.kind(),
                    format!("reference contig {}: {e}", String::from_utf8_lossy(name)),
                )))
            }
        };
        let bases = record.sequence().as_ref();
        if !bases.iter().any(u8::is_ascii_lowercase) {
            return Some(Ok(record));
        }
        let upper: fasta::record::Sequence = bases.iter().map(u8::to_ascii_uppercase).collect();
        Some(Ok(fasta::Record::new(record.definition().clone(), upper)))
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
