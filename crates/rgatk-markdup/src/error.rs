//! Error type for rgatk-markdup.

#[derive(Debug, thiserror::Error)]
pub enum MarkDupError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    /// An I/O error on a named file or directory.
    #[error("{action} {}: {source}", path.display())]
    PathIo {
        action: &'static str,
        path: std::path::PathBuf,
        source: std::io::Error,
    },
    /// The input is neither BAM nor CRAM 3.x (`detected`: `"SAM"`, `"gzip"`, `"CRAM 2.x"`,
    /// `"unknown"`, ...), found by file magic.
    #[error(
        "{}: {detected} is not supported; the input must be BAM or CRAM 3.x",
        path.display()
    )]
    UnsupportedInput {
        path: std::path::PathBuf,
        detected: &'static str,
    },
    /// A CRAM file is read or written without `REFERENCE_SEQUENCE` (a usage error, exit 2).
    #[error("{what} needs a reference: give --REFERENCE_SEQUENCE (-R) <fasta>")]
    ReferenceRequired { what: String },
    /// `REFERENCE_SEQUENCE` does not end in one of htsjdk's FASTA extensions.
    #[error(
        "{}: not a supported reference file type (the name must end in .fasta, .fa, .fas, .fna \
         or .txt, optionally followed by .gz)",
        path.display()
    )]
    UnsupportedReference { path: std::path::PathBuf },
    /// The FASTA does not match an `@SQ` of the header (a contig with `M5` missing, another
    /// length or another MD5); `contig` is the first such `@SQ` in header order.
    #[error("reference does not match the header's @SQ {contig}: {detail}")]
    ReferenceMismatch { contig: String, detail: String },
    /// Reading the CRAM or the FASTA failed.
    #[error("CRAM error: {0}")]
    Cram(String),
    #[error("BAM error: {0}")]
    Bam(String),
    /// Java would throw ArrayIndexOutOfBoundsException reading base qualities.
    #[error("read {read} has missing or too-short base qualities")]
    MissingQualities { read: String },
    /// Java would spin forever in the skip-first-N-flows loop (base not in flow order).
    #[error("read {read} has a base that is not in the flow order")]
    FlowOrderLoop { read: String },
    #[error("{0}")]
    InvalidFlowArgs(String),
    /// Java's getStringAttribute throws when `tm` is not a string; raised lazily where Java
    /// reads `tm` (see `FlowRead::tm_value`).
    #[error("read {read} has a non-string tm tag")]
    NonStringClippingTag { read: String },
    /// Port of picard/src/main/java/picard/sam/markduplicates/MarkDuplicatesForFlowHelper.java:173
    /// (`read` is htsjdk SAMRecord.toString()).
    #[error("FLOW_MODE does not support paired reads. offending read: {read}")]
    PairedReadInFlowMode { read: String },
    /// The input is not coordinate sorted (header `SO`, a placed/mapped record after the
    /// unplaced unmapped tail, or placed records out of (reference, position) order).
    #[error("input is not coordinate sorted: {detail}")]
    NotCoordinateSorted { detail: String },
    /// A tag Java reads with getStringAttribute / a `(String)` cast has another type.
    #[error("read {read}: value for tag {tag} is not a String")]
    NonStringTag { read: String, tag: String },
    /// An `@RG DT` value htsjdk would re-parse with a parser rgatk does not port
    /// (see `run_date`).
    #[error("unsupported @RG DT value {value:?}: {reason}")]
    UnsupportedRunDate { value: String, reason: String },
    /// The run was cancelled (Ctrl-C / SIGTERM, see `cancel`); temporary files were removed.
    #[error("interrupted")]
    Interrupted,
    /// Output that Java would produce but this port cannot reproduce faithfully.
    #[error("{0}")]
    Unsupported(String),
}

impl From<rgatk_common::error::RefError> for MarkDupError {
    /// Keeps every user-visible message of the reference checks.
    fn from(e: rgatk_common::error::RefError) -> Self {
        use rgatk_common::error::RefError;
        match e {
            RefError::PathIo {
                action,
                path,
                source,
            } => MarkDupError::PathIo {
                action,
                path,
                source,
            },
            RefError::UnsupportedReference { path } => MarkDupError::UnsupportedReference { path },
            RefError::ReferenceMismatch { contig, detail } => {
                MarkDupError::ReferenceMismatch { contig, detail }
            }
            other => MarkDupError::Unsupported(other.to_string()),
        }
    }
}
