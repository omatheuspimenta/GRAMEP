use std::path::{Path, PathBuf};

use crate::call::{call_class, CallContext, Calls};
use crate::config::{Ambiguous, Cut, Frequency, Strand};
use crate::count::{sample_kmers, Accumulator};
use crate::fasta::for_each_record;
use crate::refindex::{RefPositions, RefSet, Reference};
use crate::select::select;

pub(crate) fn data(rel: &str) -> PathBuf {
    PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
}

fn records(path: &Path) -> Vec<(String, Vec<u8>)> {
    let mut out = Vec::new();
    for_each_record(path, |id, seq| {
        out.push((id.to_string(), seq.to_vec()));
        Ok(())
    })
    .unwrap();
    out
}

pub(crate) type Samples = Vec<(String, Vec<Vec<u8>>)>;

pub(crate) fn fixture_exclusive(fixture: &str) -> (Samples, Vec<u64>) {
    let k = 15;
    let strand = Strand::Stranded;
    let ref_path = data(&format!("{fixture}/reference.fasta"));
    let var_path = data(&format!("{fixture}/variant.fasta"));
    let samples: Samples = records(&var_path)
        .into_iter()
        .map(|(id, seq)| (id, vec![seq]))
        .collect();
    let refset = RefSet::<u64>::build(&ref_path, k, strand).unwrap();
    let mut acc = Accumulator::new();
    for (_, contigs) in &samples {
        let slices: Vec<&[u8]> = contigs.iter().map(Vec::as_slice).collect();
        let sample = sample_kmers::<u64>(&slices, k, strand, Ambiguous::SkipKmer);
        acc.add_sample(&sample);
    }
    let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();
    let exclusive: Vec<u64> = sel.exclusive.into_iter().map(|(kmer, _)| kmer).collect();
    (samples, exclusive)
}

pub(crate) fn fixture_calls(fixture: &str) -> (Reference, Calls) {
    let k = 15;
    let strand = Strand::Stranded;
    let ref_path = data(&format!("{fixture}/reference.fasta"));
    let (samples, exclusive) = fixture_exclusive(fixture);
    let reference = Reference::load(&ref_path).unwrap();
    let refset = RefSet::<u64>::build(&ref_path, k, strand).unwrap();
    let positions = RefPositions::<u64>::build(&reference, k, strand).unwrap();
    let ctx = CallContext {
        reference: &reference,
        refset: &refset,
        positions: &positions,
        exclusive: &exclusive,
        k,
        strand,
    };
    let calls = call_class(&ctx, &samples);
    (reference, calls)
}
