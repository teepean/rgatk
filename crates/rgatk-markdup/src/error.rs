//! Error type for rgatk-markdup.

#[derive(Debug, thiserror::Error)]
pub enum MarkDupError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    #[error("BAM error: {0}")]
    Bam(String),
}
