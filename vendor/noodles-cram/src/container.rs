//! CRAM container and fields.

pub(crate) mod block;
pub mod block_content_encoder_map;
pub mod compression_header;
mod header;
mod reference_sequence_context;
pub(crate) mod slice;

pub(crate) use self::header::Header;
pub use self::{
    block_content_encoder_map::BlockContentEncoderMap, compression_header::CompressionHeader,
};
// rgatk: `ReferenceSequenceContext` is public (was `pub(crate)`), so rgatk's tests can match a
// slice's reference sequence context.
pub use self::reference_sequence_context::ReferenceSequenceContext;
