//! Subsampling stability diagnostic for threshold and exclusive k-mer selection.

use std::cmp::Ordering;
use std::fmt::Write as _;

use crate::config::{Cut, Frequency};
use crate::count::{Accumulator, SampleKmers};
use crate::error::GramepError;
use crate::kmer::KmerBits;
use crate::partition::splitmix64;
use crate::refindex::RefSet;
use crate::select::{select, Selection};

/// Number of random subsampling replicates per tier.
pub const REPLICATES: usize = 10;
/// Maximum number of samples retained in the stability reservoir.
pub const POOL_SIZE: usize = 100;
/// Target number of sketched k-mers per sample when samples are large.
pub const SKETCH_TARGET: usize = 50_000;
/// Mean Jaccard similarity threshold below which stability is flagged as low confidence.
pub const LOW_CONFIDENCE_JACCARD: f64 = 0.9;

/// Subsampling tiers strictly below `class_size`, followed by `class_size` itself.
pub fn tiers(class_size: usize) -> Vec<usize> {
    if class_size < 2 {
        return Vec::new();
    }
    let mut out = Vec::new();
    for t in [2usize, 3, 5] {
        if t < class_size {
            out.push(t);
        }
    }
    let mut m = 10usize;
    while m < class_size {
        for factor in [1usize, 2, 5] {
            if let Some(t) = m.checked_mul(factor) {
                if t < class_size {
                    out.push(t);
                }
            }
        }
        match m.checked_mul(10) {
            Some(next) => m = next,
            None => break,
        }
    }
    out.push(class_size);
    out
}

fn kmer_hash<K: KmerBits>(kmer: K) -> u64 {
    let x = kmer.to_u128();
    splitmix64((x as u64) ^ ((x >> 64) as u64))
}

/// A seeded reservoir of per-sample k-mer sets, sketched when samples are large.
#[derive(Debug, Clone)]
pub struct StabilityPool<K> {
    capacity: usize,
    sketch_target: usize,
    seed: u64,
    seen: u64,
    limit: Option<u64>,
    scale: f64,
    samples: Vec<SampleKmers<K>>,
}

impl<K: KmerBits> StabilityPool<K> {
    /// Creates an empty reservoir holding up to `capacity` samples.
    pub fn new(capacity: usize, sketch_target: usize, seed: u64) -> Self {
        Self {
            capacity,
            sketch_target,
            seed,
            seen: 0,
            limit: None,
            scale: 1.0,
            samples: Vec::new(),
        }
    }

    /// Offers one sample via Algorithm R; calls `make` only when the sample is admitted.
    pub fn offer_with<F>(&mut self, make: F) -> Result<(), GramepError>
    where
        F: FnOnce() -> Result<SampleKmers<K>, GramepError>,
    {
        self.seen = self.seen.saturating_add(1);
        if self.capacity == 0 {
            return Ok(());
        }
        let slot = if self.samples.len() < self.capacity {
            None
        } else {
            let mixed = splitmix64(self.seed ^ self.seen.wrapping_mul(0x9E37_79B9_7F4A_7C15));
            let j = mixed % self.seen;
            if j >= self.capacity as u64 {
                return Ok(());
            }
            Some(j as usize)
        };

        let mut sample = make()?;
        if self.limit.is_none() {
            let n = sample.kmers.len();
            if n <= self.sketch_target {
                self.limit = Some(u64::MAX);
                self.scale = 1.0;
            } else {
                let fraction = self.sketch_target as f64 / n as f64;
                self.limit = Some((u64::MAX as f64 * fraction) as u64);
                self.scale = n as f64 / self.sketch_target as f64;
            }
        }
        sample.kmers.retain(|&(kmer, _)| self.keeps(kmer));
        match slot {
            None => self.samples.push(sample),
            Some(idx) => {
                if let Some(dst) = self.samples.get_mut(idx) {
                    *dst = sample;
                }
            }
        }
        Ok(())
    }

    /// Number of samples currently stored in the reservoir.
    pub fn len(&self) -> usize {
        self.samples.len()
    }

    /// Whether the reservoir contains no samples.
    pub fn is_empty(&self) -> bool {
        self.samples.is_empty()
    }

    /// Total number of samples offered to the reservoir.
    pub fn seen(&self) -> u64 {
        self.seen
    }

    /// Scale factor applied to sketched exclusive k-mer counts.
    pub fn scale(&self) -> f64 {
        self.scale
    }

    /// Whether `kmer` satisfies the sketch threshold.
    pub fn keeps(&self, kmer: K) -> bool {
        match self.limit {
            None | Some(u64::MAX) => true,
            Some(limit) => kmer_hash(kmer) <= limit,
        }
    }
}

/// One row of the subsampling stability table.
#[derive(Debug, Clone, PartialEq)]
pub struct StabilityRow {
    /// Number of samples in the subset, or the full class size on the final row.
    pub n_samples: usize,
    /// Replicate index (`0..REPLICATES` for subsets, `0` for the full-data row).
    pub replicate: usize,
    /// Selected k-mer count threshold.
    pub threshold: u64,
    /// Estimated number of exclusive k-mers (scaled when sketched).
    pub n_exclusive: u64,
    /// Jaccard similarity of the subset exclusive set to the full exclusive set.
    pub jaccard: f64,
}

fn jaccard<K: Ord>(a: &[K], b: &[K]) -> f64 {
    if a.is_empty() && b.is_empty() {
        return 1.0;
    }
    let mut i = 0usize;
    let mut j = 0usize;
    let mut intersection = 0usize;
    while let (Some(ka), Some(kb)) = (a.get(i), b.get(j)) {
        match ka.cmp(kb) {
            Ordering::Less => i += 1,
            Ordering::Greater => j += 1,
            Ordering::Equal => {
                intersection += 1;
                i += 1;
                j += 1;
            }
        }
    }
    let union = a.len() + b.len() - intersection;
    intersection as f64 / union as f64
}

fn sample_indices(pool_len: usize, n: usize, seed: u64, replicate: usize) -> Vec<usize> {
    let mut s = splitmix64(seed ^ ((n as u64) << 32) ^ replicate as u64);
    let mut indices: Vec<usize> = (0..pool_len).collect();
    for i in 0..n {
        s = splitmix64(s);
        let j = i + (s % (pool_len - i) as u64) as usize;
        indices.swap(i, j);
    }
    indices.truncate(n);
    indices
}

/// Evaluates threshold and exclusive-set stability across subsampling tiers and full data.
#[allow(clippy::too_many_arguments)]
pub fn stability_rows<K: KmerBits>(
    class: &str,
    class_size: usize,
    pool: &StabilityPool<K>,
    full: &Selection<K>,
    refset: &RefSet<K>,
    frequency: Frequency,
    cut: Cut,
    seed: u64,
) -> Result<Vec<StabilityRow>, GramepError> {
    if class_size < 2 {
        return Err(GramepError::TooFewSamples {
            class: class.to_string(),
            n: class_size,
        });
    }

    let full_kmers: Vec<K> = full
        .exclusive
        .iter()
        .map(|&(kmer, _)| kmer)
        .filter(|&kmer| pool.keeps(kmer))
        .collect();

    let mut rows = Vec::new();
    for n in tiers(class_size) {
        if n >= class_size || n > pool.len() {
            continue;
        }
        for replicate in 0..REPLICATES {
            let mut acc = Accumulator::new();
            for idx in sample_indices(pool.len(), n, seed, replicate) {
                if let Some(sample) = pool.samples.get(idx) {
                    acc.add_sample(sample);
                }
            }
            let (threshold, subset_kmers): (u64, Vec<K>) =
                match select(&acc, refset, frequency, cut) {
                    Ok(sel) => (
                        sel.threshold.value,
                        sel.exclusive.into_iter().map(|(kmer, _)| kmer).collect(),
                    ),
                    Err(GramepError::EmptyInput { .. }) => (0, Vec::new()),
                    Err(err) => return Err(err),
                };
            let n_exclusive = (subset_kmers.len() as f64 * pool.scale()).round() as u64;
            let similarity = jaccard(&subset_kmers, &full_kmers);
            rows.push(StabilityRow {
                n_samples: n,
                replicate,
                threshold,
                n_exclusive,
                jaccard: similarity,
            });
        }
    }

    rows.push(StabilityRow {
        n_samples: class_size,
        replicate: 0,
        threshold: full.threshold.value,
        n_exclusive: full.exclusive.len() as u64,
        jaccard: 1.0,
    });

    Ok(rows)
}

/// Returns a low-confidence warning when there are no qualifying tiers or when the mean Jaccard
/// at the largest tier of at most half the class size is below `LOW_CONFIDENCE_JACCARD`.
/// A tier close to the class size is almost the full data and reads optimistic.
pub fn low_confidence(rows: &[StabilityRow], class_size: usize) -> Option<String> {
    let Some(m) = rows
        .iter()
        .filter(|r| 2 * r.n_samples <= class_size)
        .map(|r| r.n_samples)
        .max()
    else {
        return Some("low confidence: too few samples for a stability check".into());
    };
    let mut sum = 0.0;
    let mut count = 0usize;
    for row in rows.iter().filter(|r| r.n_samples == m) {
        sum += row.jaccard;
        count += 1;
    }
    let mean = sum / count as f64;
    if mean < LOW_CONFIDENCE_JACCARD {
        let limit = LOW_CONFIDENCE_JACCARD;
        let msg = format!("low confidence: mean Jaccard {mean:.3} at n = {m} is below {limit}");
        Some(msg)
    } else {
        None
    }
}

/// Renders `rows` as a tab-separated table with header.
pub fn render_tsv(rows: &[StabilityRow]) -> String {
    let header = "n_samples\treplicate\tthreshold\tn_exclusive\tjaccard_to_full\n";
    let mut out = String::from(header);
    for row in rows {
        let n = row.n_samples;
        let rep = row.replicate;
        let thr = row.threshold;
        let exc = row.n_exclusive;
        let jac = row.jaccard;
        let _ = writeln!(out, "{n}\t{rep}\t{thr}\t{exc}\t{jac:.6}");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::{Ambiguous, Strand};
    use crate::count::sample_kmers;
    use crate::testutil::{data, fixture_exclusive};

    struct SynSnpFixture {
        pool: StabilityPool<u64>,
        full: Selection<u64>,
        refset: RefSet<u64>,
        class_size: usize,
    }

    fn syn_snp_fixture(limit: usize, seed: u64) -> SynSnpFixture {
        let (samples, _) = fixture_exclusive("syn_snp");
        let class_size = limit.min(samples.len());
        let ref_path = data("syn_snp/reference.fasta");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let mut pool = StabilityPool::<u64>::new(POOL_SIZE, SKETCH_TARGET, seed);
        let mut acc = Accumulator::new();
        for (_, contigs) in samples.iter().take(class_size) {
            let slices: Vec<&[u8]> = contigs.iter().map(Vec::as_slice).collect();
            let sk = sample_kmers::<u64>(&slices, 15, Strand::Stranded, Ambiguous::SkipKmer);
            acc.add_sample(&sk);
            pool.offer_with(|| Ok(sk)).unwrap();
        }
        let full = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();
        SynSnpFixture {
            pool,
            full,
            refset,
            class_size,
        }
    }

    #[test]
    fn tier_sequence() {
        assert!(tiers(1).is_empty());
        assert_eq!(tiers(2), [2]);
        assert_eq!(tiers(3), [2, 3]);
        assert_eq!(tiers(20), [2, 3, 5, 10, 20]);
        assert_eq!(tiers(21), [2, 3, 5, 10, 20, 21]);
        assert_eq!(tiers(120), [2, 3, 5, 10, 20, 50, 100, 120]);
    }

    #[test]
    fn reservoir_keeps_first_capacity() {
        let mut pool = StabilityPool::<u64>::new(3, SKETCH_TARGET, 0);
        let mut calls = 0usize;
        for i in 0..3u64 {
            pool.offer_with(|| {
                calls += 1;
                Ok(SampleKmers {
                    kmers: vec![(i, 1)],
                    skipped_windows: 0,
                    dropped_records: 0,
                })
            })
            .unwrap();
        }
        assert_eq!(pool.len(), 3);
        assert_eq!(pool.seen(), 3);
        assert_eq!(calls, 3);
    }

    #[test]
    fn reservoir_is_seeded() {
        let run = |seed: u64| -> (Vec<u64>, usize) {
            let mut pool = StabilityPool::<u64>::new(5, SKETCH_TARGET, seed);
            let mut calls = 0usize;
            for i in 0..100u64 {
                pool.offer_with(|| {
                    calls += 1;
                    Ok(SampleKmers {
                        kmers: vec![(i, 1)],
                        skipped_windows: 0,
                        dropped_records: 0,
                    })
                })
                .unwrap();
            }
            let kmers = pool.samples.iter().map(|s| s.kmers[0].0).collect();
            (kmers, calls)
        };
        let (first, calls) = run(42);
        let (second, _) = run(42);
        assert_eq!(first, second);
        assert_eq!(first.len(), 5);
        assert!(calls < 100);
    }

    #[test]
    fn capacity_zero_never_calls_make() {
        let mut pool = StabilityPool::<u64>::new(0, SKETCH_TARGET, 0);
        let mut calls = 0usize;
        for i in 0..10u64 {
            pool.offer_with(|| {
                calls += 1;
                Ok(SampleKmers {
                    kmers: vec![(i, 1)],
                    skipped_windows: 0,
                    dropped_records: 0,
                })
            })
            .unwrap();
        }
        assert_eq!(calls, 0);
        assert_eq!(pool.len(), 0);
        assert!(pool.is_empty());
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn sketch_when_large() {
        let mut pool = StabilityPool::<u64>::new(POOL_SIZE, 10, 0);
        let kmers: Vec<(u64, u32)> = (0..1000u64).map(|x| (x, 1)).collect();
        pool.offer_with(|| {
            Ok(SampleKmers {
                kmers,
                skipped_windows: 0,
                dropped_records: 0,
            })
        })
        .unwrap();
        assert_eq!(pool.scale(), 100.0);
        let stored = &pool.samples[0].kmers;
        assert!(stored.len() < 1000);
        assert!(stored.iter().all(|&(kmer, _)| pool.keeps(kmer)));
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn no_sketch_when_small() {
        let mut pool = StabilityPool::<u64>::new(POOL_SIZE, 10, 0);
        let kmers: Vec<(u64, u32)> = (0..5u64).map(|x| (x, 1)).collect();
        pool.offer_with(|| {
            Ok(SampleKmers {
                kmers,
                skipped_windows: 0,
                dropped_records: 0,
            })
        })
        .unwrap();
        assert_eq!(pool.scale(), 1.0);
        assert_eq!(pool.samples[0].kmers.len(), 5);
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn syn_snp_rows() {
        let f = syn_snp_fixture(20, 0);
        let rows = stability_rows(
            "variant",
            f.class_size,
            &f.pool,
            &f.full,
            &f.refset,
            Frequency::Prevalence,
            Cut::Classical,
            0,
        )
        .unwrap();
        assert_eq!(rows.len(), 41);

        for (tier_idx, &n) in [2usize, 3, 5, 10].iter().enumerate() {
            for rep in 0..REPLICATES {
                let row = &rows[tier_idx * REPLICATES + rep];
                assert_eq!(row.n_samples, n);
                assert_eq!(row.replicate, rep);
            }
        }

        let last = &rows[40];
        assert_eq!(last.n_samples, 20);
        assert_eq!(last.replicate, 0);
        assert_eq!(last.threshold, f.full.threshold.value);
        assert_eq!(last.n_exclusive, f.full.exclusive.len() as u64);
        assert_eq!(last.jaccard, 1.0);

        let n10: Vec<f64> = rows
            .iter()
            .filter(|r| r.n_samples == 10)
            .map(|r| r.jaccard)
            .collect();
        assert_eq!(n10.len(), REPLICATES);
        let mean = n10.iter().sum::<f64>() / n10.len() as f64;
        assert!(mean >= 0.5, "mean Jaccard at n=10 was {mean}");
    }

    #[test]
    fn rows_deterministic() {
        let a = syn_snp_fixture(20, 0);
        let b = syn_snp_fixture(20, 0);
        let rows_a = stability_rows(
            "variant",
            a.class_size,
            &a.pool,
            &a.full,
            &a.refset,
            Frequency::Prevalence,
            Cut::Classical,
            0,
        )
        .unwrap();
        let rows_b = stability_rows(
            "variant",
            b.class_size,
            &b.pool,
            &b.full,
            &b.refset,
            Frequency::Prevalence,
            Cut::Classical,
            0,
        )
        .unwrap();
        assert_eq!(render_tsv(&rows_a), render_tsv(&rows_b));
    }

    #[test]
    fn two_samples_low_confidence() {
        let f = syn_snp_fixture(2, 0);
        let rows = stability_rows(
            "variant",
            f.class_size,
            &f.pool,
            &f.full,
            &f.refset,
            Frequency::Prevalence,
            Cut::Classical,
            0,
        )
        .unwrap();
        assert_eq!(rows.len(), 1);
        assert_eq!(rows[0].n_samples, 2);
        let msg = low_confidence(&rows, 2).unwrap();
        assert!(msg.starts_with("low confidence"));
    }

    #[test]
    fn one_sample_too_few() {
        let f = syn_snp_fixture(1, 0);
        let res = stability_rows(
            "variant",
            f.class_size,
            &f.pool,
            &f.full,
            &f.refset,
            Frequency::Prevalence,
            Cut::Classical,
            0,
        );
        assert!(matches!(res, Err(GramepError::TooFewSamples { n: 1, .. })));
    }

    #[test]
    fn render_header() {
        let header = "n_samples\treplicate\tthreshold\tn_exclusive\tjaccard_to_full\n";
        assert_eq!(render_tsv(&[]), header);
        let row = StabilityRow {
            n_samples: 2,
            replicate: 0,
            threshold: 3,
            n_exclusive: 10,
            jaccard: 0.5,
        };
        let expected = format!("{header}2\t0\t3\t10\t0.500000\n");
        assert_eq!(render_tsv(&[row]), expected);
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn jaccard_edge_cases() {
        assert_eq!(jaccard::<u64>(&[], &[]), 1.0);
        assert_eq!(jaccard(&[1u64, 2], &[3, 4]), 0.0);
        assert_eq!(jaccard(&[1u64, 2, 3], &[2, 3, 4]), 0.5);
    }

    fn make_row(n_samples: usize, jaccard: f64) -> StabilityRow {
        StabilityRow {
            n_samples,
            replicate: 0,
            threshold: 1,
            n_exclusive: 1,
            jaccard,
        }
    }

    #[test]
    fn half_rule_uses_tier_20_for_51() {
        let rows = vec![
            make_row(2, 1.0),
            make_row(3, 1.0),
            make_row(5, 1.0),
            make_row(10, 1.0),
            make_row(20, 0.95),
            make_row(50, 0.5),
            make_row(51, 1.0),
        ];
        assert_eq!(low_confidence(&rows, 51), None);
    }

    #[test]
    fn half_rule_flags_tier_20() {
        let rows = vec![
            make_row(2, 1.0),
            make_row(3, 1.0),
            make_row(5, 1.0),
            make_row(10, 1.0),
            make_row(20, 0.5),
            make_row(50, 0.99),
            make_row(51, 1.0),
        ];
        assert_eq!(
            low_confidence(&rows, 51).as_deref(),
            Some("low confidence: mean Jaccard 0.500 at n = 20 is below 0.9")
        );
    }

    #[test]
    fn half_rule_four_samples() {
        let rows = vec![make_row(2, 0.8), make_row(3, 1.0), make_row(4, 1.0)];
        let msg = low_confidence(&rows, 4).unwrap();
        assert!(msg.contains("at n = 2"), "got: {msg}");
    }

    #[test]
    fn half_rule_three_samples_too_few() {
        let rows = vec![make_row(2, 1.0), make_row(3, 1.0)];
        assert_eq!(
            low_confidence(&rows, 3).as_deref(),
            Some("low confidence: too few samples for a stability check")
        );
    }
}
