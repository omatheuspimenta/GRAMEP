//! Output writers: pure functions from results to file contents.

pub mod bed;
pub mod consensus;
pub mod manifest;
pub mod tsv;
pub mod vcf;

use crate::call::{Calls, EventKind, SignalKind};
use crate::refindex::Reference;

pub(crate) fn contig_name(reference: &Reference, index: u32) -> &str {
    reference
        .contigs()
        .get(index as usize)
        .map_or(".", |c| c.name.as_str())
}

pub(crate) fn sample_name(calls: &Calls, index: u32) -> &str {
    calls
        .sample_names
        .get(index as usize)
        .map_or(".", String::as_str)
}

pub(crate) fn event_type(kind: EventKind) -> &'static str {
    match kind {
        EventKind::Snp => "SNP",
        EventKind::Ins => "INS",
        EventKind::Del => "DEL",
    }
}

pub(crate) fn signal_type(kind: SignalKind) -> &'static str {
    match kind {
        SignalKind::Del => "DEL",
        SignalKind::Ins => "INS",
        SignalKind::Inv => "INV",
        SignalKind::Bnd => "BND",
    }
}
