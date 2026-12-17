//! Benchmarks of k-mer iteration, per-sample counting and the entropy threshold.

use std::hint::black_box;
use std::path::Path;

use criterion::{criterion_group, criterion_main, Criterion};
use gramep_core::config::{Ambiguous, Strand};
use gramep_core::count::sample_kmers;
use gramep_core::entropy::threshold_from_histogram;
use gramep_core::fasta::for_each_record;
use gramep_core::kmer::KmerIter;
use gramep_core::partition::{minimizer_hash, superkmers};

fn records(rel: &str) -> Vec<Vec<u8>> {
    let base = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data");
    let path = Path::new(base).join(rel);
    let mut out = Vec::new();
    for_each_record(&path, |_, seq| {
        out.push(seq.to_vec());
        Ok(())
    })
    .expect("read fixture");
    out
}

fn kmer_iter(c: &mut Criterion) {
    let seq = records("syn_snp/reference.fasta")
        .into_iter()
        .next()
        .expect("reference record");
    let mut group = c.benchmark_group("kmer_iter");
    group.bench_function("stranded_k15", |b| {
        b.iter(|| KmerIter::<u64>::new(black_box(&seq), 15, false).count())
    });
    group.bench_function("canonical_k15", |b| {
        b.iter(|| KmerIter::<u64>::new(black_box(&seq), 15, true).count())
    });
    group.bench_function("stranded_k40_u128", |b| {
        b.iter(|| KmerIter::<u128>::new(black_box(&seq), 40, false).count())
    });
    group.finish();
}

fn sample_kmers_bench(c: &mut Criterion) {
    let seqs = records("syn_snp/variant.fasta");
    let slices: Vec<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
    let mut group = c.benchmark_group("sample_kmers");
    group.bench_function("syn_snp_20_records", |b| {
        b.iter(|| {
            sample_kmers::<u64>(
                black_box(&slices),
                15,
                Strand::Stranded,
                Ambiguous::SkipKmer,
            )
        })
    });
    group.finish();
}

fn threshold(c: &mut Criterion) {
    let hist: Vec<(u64, u64)> = (1..=2000u64).rev().map(|v| (v, 1_000_000 / v)).collect();
    let mut group = c.benchmark_group("threshold");
    group.bench_function("2000_values", |b| {
        b.iter(|| threshold_from_histogram(black_box(&hist)))
    });
    group.finish();
}

fn partition(c: &mut Criterion) {
    let seq = records("syn_snp/reference.fasta")
        .into_iter()
        .next()
        .expect("reference record");
    let mut group = c.benchmark_group("partition");
    group.bench_function("minimizer_hash_ref_k15", |b| {
        b.iter(|| {
            KmerIter::<u64>::new(black_box(&seq), 15, false)
                .fold(0u64, |acc, (_, x)| acc ^ minimizer_hash(x, 15, true))
        })
    });
    group.bench_function("superkmers_ref_k15", |b| {
        b.iter(|| superkmers::<u64>(black_box(&seq), 15, true).len())
    });
    group.finish();
}

criterion_group!(benches, kmer_iter, sample_kmers_bench, threshold, partition);
criterion_main!(benches);
