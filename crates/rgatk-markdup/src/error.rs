//! Error type for rgatk-markdup.

#[derive(Debug, thiserror::Error)]
pub enum MarkDupError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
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
    /// The input is not coordinate sorted (header `SO`, or a placed/mapped record after the
    /// unplaced unmapped tail).
    #[error("input is not coordinate sorted: {detail}")]
    NotCoordinateSorted { detail: String },
    /// A tag Java reads with getStringAttribute / a `(String)` cast has another type.
    #[error("read {read}: value for tag {tag} is not a String")]
    NonStringTag { read: String, tag: String },
    /// Output that Java would produce but this port cannot reproduce faithfully.
    #[error("{0}")]
    Unsupported(String),
}
