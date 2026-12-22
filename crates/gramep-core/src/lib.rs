//! Core algorithms of GRAMEP. No Python bindings.

pub mod alphabet;
pub mod annotate;
pub mod autok;
pub mod call;
pub mod callable;
pub mod config;
pub mod count;
pub mod density;
pub mod entropy;
pub mod error;
pub mod fasta;
pub mod features;
pub mod hotspot;
pub mod io;
pub mod kmer;
pub mod multilevel;
pub mod normalize;
pub mod partition;
pub mod refindex;
pub mod samples;
pub mod select;
pub mod stability;

/// Version of the gramep-core crate.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

#[cfg(test)]
mod testutil;
