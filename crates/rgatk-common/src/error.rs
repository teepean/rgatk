// Ported from GATK 4.6.2.0 BaseUtils.java (error message reproduced verbatim) (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Errors of the shared reference code.
use std::path::PathBuf;

#[derive(Debug, thiserror::Error)]
pub enum RefError {
    /// An I/O error on a named file or directory.
    #[error("{action} {}: {source}", path.display())]
    PathIo {
        action: &'static str,
        path: PathBuf,
        source: std::io::Error,
    },
    /// `REFERENCE_SEQUENCE` does not end in one of htsjdk's FASTA extensions.
    #[error(
        "{}: not a supported reference file type (the name must end in .fasta, .fa, .fas, .fna \
         or .txt, optionally followed by .gz)",
        path.display()
    )]
    UnsupportedReference { path: PathBuf },
    /// The FASTA does not match an `@SQ` of the header (a contig with `M5` missing, another
    /// length or another MD5); `contig` is the first such `@SQ` in header order.
    #[error("reference does not match the header's @SQ {contig}: {detail}")]
    ReferenceMismatch { contig: String, detail: String },
    /// The contig is not in the FASTA.
    #[error("contig {contig} is not in the reference {}", path.display())]
    MissingContig { contig: String, path: PathBuf },
    /// GATK's `MissingReferenceFaiFile` (UserException.java:262-269).
    #[error(
        "Fasta index file {} for reference {} does not exist. Please see \
         https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format \
         for help creating it.",
        crate::dictionary::path_uri(index),
        crate::dictionary::path_uri(fasta)
    )]
    MissingFai { index: PathBuf, fasta: PathBuf },
    /// GATK's `MissingReferenceDictFile` (UserException.java:279-286).
    #[error(
        "Fasta dict file {} for reference {} does not exist. Please see \
         https://gatk.broadinstitute.org/hc/articles/360035531652-FASTA-Reference-genome-format \
         for help creating it.",
        crate::dictionary::path_uri(dict),
        crate::dictionary::path_uri(fasta)
    )]
    MissingDict { dict: PathBuf, fasta: PathBuf },
    /// htsjdk's dictionary-against-index check failed, as GATK reports it
    /// (`UserException.CouldNotReadInputFile`, UserException.java:74-76).
    #[error(
        "Couldn't read file {}. Error was: {detail}",
        crate::dictionary::path_uri(fasta)
    )]
    DictIndexMismatch { fasta: PathBuf, detail: String },
    /// GATK's `IncompatibleSequenceDictionaries` (UserException.java:354-366): the whole message.
    #[error("{message}")]
    IncompatibleDictionaries { message: String },
    /// A byte GATK's reference reader rejects (`BaseUtils.convertIUPACtoN`, bad input).
    #[error(
        "We encountered a non-standard non-IUPAC base in the provided input sequence: '{}' \
         (contig {contig}, position {position})",
        *base as char
    )]
    BadReferenceBase {
        contig: String,
        position: u64,
        base: u8,
    },
}
