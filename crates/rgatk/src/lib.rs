//! rgatk library: the GATK/Picard command-line layer shared by rgatk's tools, and the global
//! allocator of every binary that links it (the rgatk binary does).
pub mod cli_compat;
pub mod gatk_args;
pub mod ggvcf_options;
pub mod hc_options;
pub mod markdup_options;

/// `rgatk_markdup::allocator`: bounds the memory of CRAM decoding. Registered here, not in
/// main.rs, so that the tests linking this library run under it too (tests/realloc_rss.rs).
#[global_allocator]
static GLOBAL: rgatk_markdup::allocator::CopyLargeRealloc =
    rgatk_markdup::allocator::CopyLargeRealloc;
