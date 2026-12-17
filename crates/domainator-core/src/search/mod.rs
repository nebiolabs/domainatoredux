//! Sequence search: hmmer-pure-rs and infernox wrappers and the [`SearchResult`] model that
//! domainate/domain_search turn into `Domainator` GenBank features.

pub mod foldseek;
pub mod hmm_compare;
pub mod hmm_read;
pub mod hmm_write;
pub mod hmmer;
pub mod infernal;
pub mod nhmmer;
pub mod references;
pub mod results;
pub mod seq_compare;

pub use results::SearchResult;

/// An hmmer-pure-rs error as an [`std::io::Error`], the error type of every search
/// entry point. hmmer-pure-rs returns these for input it used to panic on (a
/// malformed model, an unknown alphabet).
pub(crate) fn hmmer_io_error(e: hmmer_pure_rs::errors::HmmerError) -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, e.to_string())
}
