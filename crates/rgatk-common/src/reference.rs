// Ported from GATK 4.6.2.0 CachingIndexedFastaSequenceFile.java and BaseUtils.java (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026. (Only `Reference::contig_bases` ports GATK code; the rest of this file ports htsjdk, MIT, as cited per item.)
//! The `REFERENCE_SEQUENCE` FASTA: the check GATK applies to it whatever the input format, the
//! sequence repository CRAM decoding reads from, and the check of the header's `@SQ` lines
//! (`LN`, `M5`) against it.
use std::collections::HashMap;
use std::io::{self, BufRead, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use md5::{Digest, Md5};
use noodles::core::Region;
use noodles::fasta::{self, fai};
use noodles::sam;
use noodles::sam::header::record::value::map::reference_sequence::tag as sq_key;

use crate::error::RefError;

/// An indexed FASTA (`<path>.fai`, or an index built in memory when there is none).
#[derive(Clone)]
pub struct Reference {
    path: PathBuf,
    index: fai::Index,
}

/// Port of htsjdk/src/main/java/htsjdk/samtools/util/FileExtensions.java:38-48 (`FASTA`).
pub(crate) const FASTA_EXTENSIONS: [&str; 10] = [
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
pub fn check_path(path: &Path) -> Result<(), RefError> {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    if !FASTA_EXTENSIONS.iter().any(|ext| name.ends_with(ext)) {
        return Err(RefError::UnsupportedReference {
            path: path.to_path_buf(),
        });
    }
    std::fs::File::open(path).map_err(|source| RefError::PathIo {
        action: "cannot read reference",
        path: path.to_path_buf(),
        source,
    })?;
    Ok(())
}

/// Opens `path` (after `check_path`) with its `.fai` index; without one (GATK needs none for
/// MarkDuplicates) the FASTA is indexed in memory and a note says so on stderr.
pub fn open(path: &Path) -> Result<Reference, RefError> {
    let read_error = |source| RefError::PathIo {
        action: "cannot read reference",
        path: path.to_path_buf(),
        source,
    };
    check_path(path)?;
    let index = match fasta::fs::read_associated_index(path) {
        Ok(index) => index,
        Err(e) if e.kind() == io::ErrorKind::NotFound => {
            eprintln!(
                "rgatk: note: {} has no .fai index; indexing it in memory",
                path.display()
            );
            fasta::fs::index(path).map_err(read_error)?
        }
        Err(source) => {
            return Err(RefError::PathIo {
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

/// Opens `path` the way GATK's `CachingIndexedFastaSequenceFile` does
/// (CachingIndexedFastaSequenceFile.java:173-192; AbstractIndexedFastaSequenceFile.java:102-125):
/// the FASTA must have a supported extension and open, then its `.fai` (`<name>.fai`) and its
/// `.dict` ([`crate::dictionary::dict_path`]) must exist, in that order, and the `.dict` must list
/// the `.fai`'s contigs with the same names, order and lengths. Nothing is hashed.
pub fn open_gatk(path: &Path) -> Result<Reference, RefError> {
    check_path(path)?;
    let dict_path = crate::dictionary::dict_path(path)?;
    let mut fai_name = path.as_os_str().to_owned();
    fai_name.push(".fai");
    let fai_path = PathBuf::from(fai_name);
    if !fai_path.exists() {
        return Err(RefError::MissingFai {
            index: fai_path,
            fasta: path.to_path_buf(),
        });
    }
    if !dict_path.exists() {
        return Err(RefError::MissingDict {
            dict: dict_path,
            fasta: path.to_path_buf(),
        });
    }
    let index = fasta::fs::read_associated_index(path).map_err(|source| RefError::PathIo {
        action: "cannot read the .fai index of reference",
        path: path.to_path_buf(),
        source,
    })?;
    let dict = crate::dictionary::read_dict(&dict_path)?;
    let mismatch = |detail: String| RefError::DictIndexMismatch {
        fasta: path.to_path_buf(),
        detail,
    };
    let entries: Vec<&fai::Record> = index.as_ref().iter().collect();
    if dict.contigs.len() != entries.len() {
        return Err(mismatch(
            "Sequence dictionary and index contain different numbers of contigs".to_string(),
        ));
    }
    for (sq, entry) in dict.contigs.iter().zip(&entries) {
        let fai_name = String::from_utf8_lossy(entry.name());
        if sq.name != fai_name {
            let abs = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
            return Err(mismatch(format!(
                "Mismatch between sequence dictionary fasta index for {}, sequence '{}' != '{}'.",
                abs.display(),
                sq.name,
                fai_name
            )));
        }
        if sq.length != entry.length() {
            return Err(mismatch(format!(
                "Index length does not match dictionary length for contig: {}",
                sq.name
            )));
        }
    }
    fasta::io::indexed_reader::Builder::default()
        .set_index(index.clone())
        .build_from_path(path)
        .map_err(|source| RefError::PathIo {
            action: "cannot read reference",
            path: path.to_path_buf(),
            source,
        })?;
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
    pub fn new_repository(&self) -> Result<fasta::Repository, RefError> {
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
    /// read on such a contig fails, `UppercaseContigs`). Each contig is streamed through the
    /// digest (`streamed_md5`), never held whole: reading hs37d5's 86 contigs whole peaked at
    /// 1.4 GB.
    pub fn verify_header_md5s(&self, header: &sam::Header) -> Result<(), RefError> {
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
            let mismatch = |detail: String| RefError::ReferenceMismatch {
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
            let actual = hex(&streamed_md5(reader, name).map_err(|e| self.read_error(e))?);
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

    /// Adds `M5` to every `@SQ` of `header` without one whose contig is in the FASTA, streaming
    /// the contig through the digest (`streamed_md5`). The value is what noodles' CRAM writer
    /// would add (noodles-cram io/writer/header.rs:58-80: lower-case hex of the same digest,
    /// appended to the `@SQ`'s fields), but noodles loads every such contig whole into one
    /// repository first (3.3 GB for hs37d5); with every `M5` present it loads none. `@SQ`s whose
    /// contig is not in the FASTA are left for the writer to fail on, as before.
    pub fn add_missing_md5s(&self, header: &mut sam::Header) -> Result<(), RefError> {
        let in_fasta: std::collections::HashSet<&[u8]> = self
            .index
            .as_ref()
            .iter()
            .map(|r| r.name().as_ref())
            .collect();
        let mut reader = None;
        for (name, sq) in header.reference_sequences_mut() {
            let name: &[u8] = name.as_ref();
            if sq.other_fields().contains_key(&sq_key::MD5_CHECKSUM) || !in_fasta.contains(name) {
                continue;
            }
            let reader = match &mut reader {
                Some(r) => r,
                None => reader.insert(
                    fasta::io::indexed_reader::Builder::default()
                        .set_index(self.index.clone())
                        .build_from_path(&self.path)
                        .map_err(|e| self.read_error(e))?,
                ),
            };
            let md5 = streamed_md5(reader, name).map_err(|e| self.read_error(e))?;
            sq.other_fields_mut()
                .insert(sq_key::MD5_CHECKSUM, hex(&md5).into());
        }
        Ok(())
    }

    /// Every sequence of the FASTA as `(name, length)`, in `.fai` order: the reference sequence
    /// dictionary that `Interval::contig` indexes (GATK reads it from the `.dict`, which
    /// `CreateSequenceDictionary` writes in FASTA order).
    pub fn dictionary(&self) -> Vec<(String, u64)> {
        self.index
            .as_ref()
            .iter()
            .map(|r| (String::from_utf8_lossy(r.name()).into_owned(), r.length()))
            .collect()
    }

    /// The contig's length from the `.fai`, or `None` when the FASTA has no such contig.
    pub fn contig_len(&self, name: &str) -> Option<u64> {
        self.index
            .as_ref()
            .iter()
            .find(|r| r.name().as_ref() as &[u8] == name.as_bytes())
            .map(fai::Record::length)
    }

    /// The whole contig as GATK's default `CachingIndexedFastaSequenceFile` presents it.
    ///
    /// With default settings (`preserveCase` and `preserveIUPAC` false, CachingIndexedFastaSequenceFile.java:
    /// 100-129, 145-157) every fetched range is first upper-cased
    /// (`StringUtil.toUpperCase`, :324 and :343) and then passed through
    /// `BaseUtils.convertIUPACtoN(bases, errorOnBadReferenceBase = true, ..)` (:325 and :344).
    /// That (BaseUtils.java:58-83, :122-137) maps `baseIndexWithIupacMap`: `A C G T` are kept,
    /// `N R Y M K W S B D H V` (either case, so after upper-casing the upper-case letters)
    /// become `N`, and every other byte (including `*`, `-`, `U`, `X`) throws
    /// `UserException.BadInput`, here `RefError::BadReferenceBase` (1-based position in the contig).
    /// `ignoreConversionOfFirstByte` (`start < 1` / `cache.start == 0`, :325, :344) is not
    /// needed: with `cache.start == 0` htsjdk returns the byte before base 1 (a line
    /// terminator), so the byte GATK skips is never a base. Converting every base gives
    /// identical output (the iupac golden, with an IUPAC first base on chr2, confirms it).
    /// The bases are read into a buffer of the `.fai` length, as `new_repository` does.
    pub fn contig_bases(&self, name: &str) -> Result<Vec<u8>, RefError> {
        if self.contig_len(name).is_none() {
            return Err(RefError::MissingContig {
                contig: name.to_string(),
                path: self.path.clone(),
            });
        }
        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(self.index.clone())
            .build_from_path(&self.path)
            .map_err(|e| self.read_error(e))?;
        let file_len = std::fs::metadata(&self.path)
            .map_err(|e| self.read_error(e))?
            .len();
        let mut bases = UppercaseContigs { reader, file_len }
            .read_contig(name.as_bytes())
            .map_err(|e| self.read_error(e))?;
        convert_iupac_to_n(name, &mut bases)?;
        Ok(bases)
    }

    /// [`Reference::contig_bases`] read straight into a shared buffer: the bases go into the
    /// `Arc<[u8]>` as they are read, so the contig is never held twice (`Arc::from` a `Vec`
    /// copies it). When the sequence is not exactly the `.fai` length the bytes come from
    /// [`Reference::contig_bases`] instead, so the result is the same in every case.
    pub fn contig_bases_shared(&self, name: &str) -> Result<Arc<[u8]>, RefError> {
        if self.contig_len(name).is_none() {
            return Err(RefError::MissingContig {
                contig: name.to_string(),
                path: self.path.clone(),
            });
        }
        let reader = fasta::io::indexed_reader::Builder::default()
            .set_index(self.index.clone())
            .build_from_path(&self.path)
            .map_err(|e| self.read_error(e))?;
        let file_len = std::fs::metadata(&self.path)
            .map_err(|e| self.read_error(e))?
            .len();
        let read = UppercaseContigs { reader, file_len }
            .read_contig_shared(name.as_bytes())
            .map_err(|e| self.read_error(e))?;
        let Some(mut bases) = read else {
            return self.contig_bases(name).map(Arc::from);
        };
        let buf = Arc::get_mut(&mut bases).expect("a new Arc has no other owner");
        convert_iupac_to_n(name, buf)?;
        Ok(bases)
    }

    fn read_error(&self, source: io::Error) -> RefError {
        RefError::PathIo {
            action: "cannot read reference",
            path: self.path.clone(),
            source,
        }
    }
}

/// The `M5` digest (SAM spec 1.3: "All characters outside of the inclusive range 33 ('!') to
/// 126 ('~') are stripped out and all lowercase characters are converted to uppercase"), fed in
/// pieces.
struct NormalizedMd5 {
    hasher: Md5,
    buf: Vec<u8>,
}

impl NormalizedMd5 {
    fn new() -> Self {
        NormalizedMd5 {
            hasher: Md5::new(),
            buf: Vec::with_capacity(1 << 16),
        }
    }

    fn update(&mut self, bases: &[u8]) {
        for chunk in bases.chunks(1 << 16) {
            self.buf.clear();
            self.buf.extend(
                chunk
                    .iter()
                    .filter(|b| (b'!'..=b'~').contains(*b))
                    .map(u8::to_ascii_uppercase),
            );
            self.hasher.update(&self.buf);
        }
    }

    fn finalize(self) -> [u8; 16] {
        self.hasher.finalize().into()
    }
}

#[cfg(test)]
fn normalized_md5(sequence: &[u8]) -> [u8; 16] {
    let mut digest = NormalizedMd5::new();
    digest.update(sequence);
    digest.finalize()
}

/// The `M5` digest of contig `name`, its bases read as `UppercaseContigs` reads them (from the
/// `.fai` offset to the next definition line or the end of the file, line ends dropped) and fed
/// to the digest one buffered line at a time: a few buffers live, whatever the contig's size.
fn streamed_md5<R>(reader: &mut fasta::io::IndexedReader<R>, name: &[u8]) -> io::Result<[u8; 16]>
where
    R: BufRead + Seek,
{
    let offset = reader.index().query(&Region::new(name, ..))?;
    reader.get_mut().seek(SeekFrom::Start(offset))?;
    let mut fasta = fasta::io::Reader::new(reader.get_mut());
    let mut bases = fasta.sequence_reader();
    let mut digest = NormalizedMd5::new();
    loop {
        let chunk = bases.fill_buf()?;
        if chunk.is_empty() {
            break;
        }
        let n = chunk.len();
        digest.update(chunk);
        bases.consume(n);
    }
    Ok(digest.finalize())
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

impl<R> UppercaseContigs<R>
where
    R: BufRead + Seek,
{
    /// `read_contig` into an `Arc<[u8]>` of the `.fai` length, allocated once: `None` when the
    /// sequence (up to the next definition or the end) is not exactly that long, or the length
    /// exceeds the file.
    fn read_contig_shared(&mut self, name: &[u8]) -> io::Result<Option<Arc<[u8]>>> {
        let index = self.reader.index();
        let offset = index.query(&Region::new(name, ..))?;
        let length = index
            .as_ref()
            .iter()
            .find(|r| r.name() == name)
            .map_or(0, fai::Record::length);
        let Some(length) = usize::try_from(length)
            .ok()
            .filter(|&l| l as u64 <= self.file_len)
        else {
            return Ok(None);
        };
        // a TrustedLen iterator: one allocation of the final size
        let mut bases: Arc<[u8]> = std::iter::repeat_n(0u8, length).collect();
        let buf = Arc::get_mut(&mut bases).expect("a new Arc has no other owner");
        let inner = self.reader.get_mut();
        inner.seek(SeekFrom::Start(offset))?;
        let mut fasta_reader = fasta::io::Reader::new(inner);
        let mut sequence = fasta_reader.sequence_reader();
        match sequence.read_exact(buf) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => return Ok(None),
            Err(e) => return Err(e),
        }
        if !sequence.fill_buf()?.is_empty() {
            return Ok(None);
        }
        buf.make_ascii_uppercase();
        Ok(Some(bases))
    }
}

/// The base conversion of [`Reference::contig_bases`] on upper-cased bases
/// (`BaseUtils.convertIUPACtoN(bases, true, ..)`).
fn convert_iupac_to_n(name: &str, bases: &mut [u8]) -> Result<(), RefError> {
    for (i, b) in bases.iter_mut().enumerate() {
        match *b {
            b'A' | b'C' | b'G' | b'T' => {}
            b'N' | b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V' => *b = b'N',
            base => {
                return Err(RefError::BadReferenceBase {
                    contig: name.to_string(),
                    position: i as u64 + 1,
                    base,
                })
            }
        }
    }
    Ok(())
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

    fn fasta_file(dir: &Path, text: &str) -> PathBuf {
        let path = dir.join("r.fa");
        std::fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn contig_bases_uppercases_and_maps_iupac_to_n() {
        let dir = tempfile::tempdir().unwrap();
        let path = fasta_file(dir.path(), ">c1 desc\nacGTnRYKMswBDHVx\n>c2\nGGcc\n");
        // 'x' is neither ACGT nor IUPAC: GATK throws.
        let r = open(&path).unwrap();
        assert!(matches!(
            r.contig_bases("c1"),
            Err(RefError::BadReferenceBase {
                base: b'X',
                position: 16,
                ..
            })
        ));
        let path = fasta_file(dir.path(), ">c1 desc\nacGTnRYKMswBDHVu\n>c2\nGGcc\n");
        let r = open(&path).unwrap();
        assert!(r.contig_bases("c1").is_err());
        let path = fasta_file(dir.path(), ">c1 desc\nacGTnRYKMswBDHV\n>c2\nGGcc\n");
        let r = open(&path).unwrap();
        assert_eq!(r.contig_bases("c1").unwrap(), b"ACGTNNNNNNNNNNN");
        assert_eq!(r.contig_bases("c2").unwrap(), b"GGCC");
        assert!(matches!(
            r.contig_bases("nope"),
            Err(RefError::MissingContig { .. })
        ));
    }

    /// `contig_bases_shared` gives what `contig_bases` gives, the error included.
    fn assert_shared_matches(r: &Reference, name: &str) {
        match (r.contig_bases(name), r.contig_bases_shared(name)) {
            (Ok(a), Ok(b)) => assert_eq!(&a[..], &b[..], "{name}"),
            (Err(a), Err(b)) => assert_eq!(a.to_string(), b.to_string(), "{name}"),
            (a, b) => panic!("{name}: {a:?} vs {b:?}"),
        }
    }

    #[test]
    fn contig_bases_shared_reads_the_same_bases() {
        let dir = tempfile::tempdir().unwrap();
        for text in [
            ">c1 desc\nacGTnRYKMswBDHV\n>c2\nGGcc\n",
            ">c1\nACGTA\nCCGTA\nGG\n>c2\nAC\n>c3\nA\n\n>c4\nTTTT",
            ">c1\r\nACGTA\r\nCCGTA\r\nGG\r\n>c2\r\nAC\r\n",
            ">c1\nACGTA\nCCxTA\n>c2\nACGT\n",
            ">c1\nACG\n",
        ] {
            let path = fasta_file(dir.path(), text);
            let r = open(&path).unwrap();
            for name in ["c1", "c2", "c3", "c4", "nope"] {
                assert_shared_matches(&r, name);
            }
        }
        // a .fai whose lengths are wrong: one too short, one too long
        let path = dir.path().join("f.fa");
        std::fs::write(&path, ">c1\nACGTA\nCCGTA\n>c2\nACGT\n").unwrap();
        std::fs::write(
            dir.path().join("f.fa.fai"),
            "c1\t8\t4\t5\t6\nc2\t9\t20\t4\t5\n",
        )
        .unwrap();
        let r = open(&path).unwrap();
        assert_eq!(r.contig_bases_shared("c1").unwrap().len(), 10);
        assert_eq!(&r.contig_bases_shared("c2").unwrap()[..], b"ACGT");
        for name in ["c1", "c2"] {
            assert_shared_matches(&r, name);
        }
    }

    #[test]
    fn contig_bases_rejects_star_and_gap() {
        let dir = tempfile::tempdir().unwrap();
        for bad in ["A*C", "A-C"] {
            let path = fasta_file(dir.path(), &format!(">c\n{bad}\n"));
            assert!(open(&path).unwrap().contig_bases("c").is_err());
        }
    }

    #[test]
    fn contig_len_from_the_index() {
        let dir = tempfile::tempdir().unwrap();
        let path = fasta_file(dir.path(), ">c1\nACGT\nAC\n>c2\nG\n");
        let r = open(&path).unwrap();
        assert_eq!(r.contig_len("c1"), Some(6));
        assert_eq!(r.contig_len("c2"), Some(1));
        assert_eq!(r.contig_len("c3"), None);
        assert_eq!(
            r.dictionary(),
            vec![("c1".to_string(), 6), ("c2".to_string(), 1)]
        );
    }
}
