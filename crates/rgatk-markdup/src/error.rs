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
    /// Java's getStringAttribute throws when `tm` is not a string; the caller
    /// (record conversion) reports this when it meets a non-string `tm`.
    #[error("read {read} has a non-string tm tag")]
    NonStringClippingTag { read: String },
    /// Output that Java would produce but this port cannot reproduce faithfully.
    #[error("{0}")]
    Unsupported(String),
}
