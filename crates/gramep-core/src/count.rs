//! Per-sample k-mer sets, accumulation over samples, and count histograms.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::alphabet::encode;
use crate::config::{Ambiguous, Frequency, Strand};
use crate::kmer::{KmerBits, KmerIter};

/// The distinct k-mers of one sample and what was left out.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SampleKmers<K> {
    /// Distinct k-mers sorted by packed value, each with its number of occurrences.
    pub kmers: Vec<(K, u32)>,
    /// Windows of length k that yielded no k-mer because they hold an ambiguous byte.
    pub skipped_windows: u64,
    /// Records left out entirely because they hold an ambiguous byte (`DropSequence`).
    pub dropped_records: u64,
}

/// K-mers of one sample made of the records `seqs`.
pub fn sample_kmers<K: KmerBits>(
    seqs: &[&[u8]],
    k: usize,
    strand: Strand,
    ambiguous: Ambiguous,
) -> SampleKmers<K> {
    let mut raw = Vec::new();
    let mut skipped_windows: u64 = 0;
    let mut dropped_records: u64 = 0;
    let canonical = strand == Strand::Canonical;

    for &seq in seqs {
        if ambiguous == Ambiguous::DropSequence && seq.iter().any(|&b| encode(b).is_none()) {
            dropped_records = dropped_records.saturating_add(1);
            continue;
        }
        let mut yielded: u64 = 0;
        for (_, kmer) in KmerIter::<K>::new(seq, k, canonical) {
            raw.push(kmer);
            yielded = yielded.saturating_add(1);
        }
        let windows = if seq.len() >= k {
            seq.len().saturating_sub(k).saturating_add(1) as u64
        } else {
            0
        };
        skipped_windows = skipped_windows.saturating_add(windows.saturating_sub(yielded));
    }

    raw.sort_unstable();
    let mut kmers: Vec<(K, u32)> = Vec::new();
    for kmer in raw {
        match kmers.last_mut() {
            Some(last) if last.0 == kmer => {
                last.1 = last.1.saturating_add(1);
            }
            _ => kmers.push((kmer, 1)),
        }
    }

    SampleKmers {
        kmers,
        skipped_windows,
        dropped_records,
    }
}

/// Prevalence and total count of every k-mer seen over the samples added so far.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Accumulator<K> {
    entries: Vec<(K, u32, u64)>,
    n_samples: u64,
    skipped_windows: u64,
    dropped_records: u64,
}

impl<K> Default for Accumulator<K> {
    fn default() -> Self {
        Self {
            entries: Vec::new(),
            n_samples: 0,
            skipped_windows: 0,
            dropped_records: 0,
        }
    }
}

impl<K: KmerBits> Accumulator<K> {
    /// An empty accumulator.
    pub fn new() -> Self {
        Self::default()
    }

    /// An accumulator holding `entries` (must be sorted by k-mer, distinct), with zero
    /// samples counted.
    pub fn from_sorted_entries(entries: Vec<(K, u32, u64)>) -> Self {
        Self {
            entries,
            n_samples: 0,
            skipped_windows: 0,
            dropped_records: 0,
        }
    }

    /// The entries, sorted by k-mer.
    pub fn into_entries(self) -> Vec<(K, u32, u64)> {
        self.entries
    }

    /// Merges one sample: prevalence + 1 and total + occurrences for each of its k-mers.
    pub fn add_sample(&mut self, sample: &SampleKmers<K>) {
        let mut merged = Vec::with_capacity(self.entries.len().max(sample.kmers.len()));
        let mut a = self.entries.iter().copied().peekable();
        let mut b = sample.kmers.iter().copied().peekable();

        while let (Some(&(ak, prev, tot)), Some(&(bk, count))) = (a.peek(), b.peek()) {
            match ak.cmp(&bk) {
                Ordering::Less => {
                    merged.push((ak, prev, tot));
                    a.next();
                }
                Ordering::Greater => {
                    merged.push((bk, 1, u64::from(count)));
                    b.next();
                }
                Ordering::Equal => {
                    merged.push((
                        ak,
                        prev.saturating_add(1),
                        tot.saturating_add(u64::from(count)),
                    ));
                    a.next();
                    b.next();
                }
            }
        }
        merged.extend(a);
        merged.extend(b.map(|(k, count)| (k, 1, u64::from(count))));

        self.entries = merged;
        self.n_samples = self.n_samples.saturating_add(1);
        self.skipped_windows = self.skipped_windows.saturating_add(sample.skipped_windows);
        self.dropped_records = self.dropped_records.saturating_add(sample.dropped_records);
    }

    /// `(kmer, prevalence, total)` sorted by packed k-mer value.
    pub fn entries(&self) -> &[(K, u32, u64)] {
        &self.entries
    }

    /// Number of samples added.
    pub fn n_samples(&self) -> u64 {
        self.n_samples
    }

    /// Sum of `skipped_windows` over the samples added.
    pub fn skipped_windows(&self) -> u64 {
        self.skipped_windows
    }

    /// Sum of `dropped_records` over the samples added.
    pub fn dropped_records(&self) -> u64 {
        self.dropped_records
    }

    /// `(count value, number of k-mers)` for the chosen frequency, highest value first.
    pub fn histogram(&self, frequency: Frequency) -> Vec<(u64, u64)> {
        let mut counts: BTreeMap<u64, u64> = BTreeMap::new();
        for &(_, prevalence, total) in &self.entries {
            let value = match frequency {
                Frequency::Prevalence => u64::from(prevalence),
                Frequency::Total => total,
            };
            let entry = counts.entry(value).or_insert(0);
            *entry = entry.saturating_add(1);
        }
        counts.into_iter().rev().collect()
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;
    use std::path::PathBuf;

    use proptest::prelude::*;

    use super::*;
    use crate::fasta::for_each_record;

    fn data(rel: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
    }

    fn records(rel: &str) -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        for_each_record(data(rel), |_, seq| {
            out.push(seq.to_vec());
            Ok(())
        })
        .unwrap();
        out
    }

    fn accumulate(
        samples: &[Vec<u8>],
        k: usize,
        strand: Strand,
        ambiguous: Ambiguous,
    ) -> Accumulator<u64> {
        let mut acc = Accumulator::new();
        for seq in samples {
            let sk = sample_kmers::<u64>(&[seq.as_slice()], k, strand, ambiguous);
            acc.add_sample(&sk);
        }
        acc
    }

    #[test]
    fn tiny_example() {
        let samples = vec![b"ACGTA".to_vec(), b"CGTAC".to_vec()];
        let acc = accumulate(&samples, 3, Strand::Stranded, Ambiguous::SkipKmer);
        let decoded: Vec<(String, u32, u64)> = acc
            .entries()
            .iter()
            .map(|&(kmer, prev, tot)| (kmer.unpack(3), prev, tot))
            .collect();
        assert_eq!(
            decoded,
            vec![
                ("ACG".to_string(), 1, 1),
                ("CGT".to_string(), 2, 2),
                ("GTA".to_string(), 2, 2),
                ("TAC".to_string(), 1, 1),
            ]
        );
    }

    #[test]
    fn repeat_counts() {
        let samples = vec![b"AAAAA".to_vec()];
        let acc = accumulate(&samples, 3, Strand::Stranded, Ambiguous::SkipKmer);
        let decoded: Vec<(String, u32, u64)> = acc
            .entries()
            .iter()
            .map(|&(kmer, prev, tot)| (kmer.unpack(3), prev, tot))
            .collect();
        assert_eq!(decoded, vec![("AAA".to_string(), 1, 3)]);
    }

    #[test]
    fn syn_snp_histogram_prevalence() {
        let recs = records("syn_snp/variant.fasta");
        let acc = accumulate(&recs, 15, Strand::Stranded, Ambiguous::SkipKmer);
        assert_eq!(
            acc.histogram(Frequency::Prevalence),
            vec![(20, 1656), (19, 1500), (18, 30), (2, 30), (1, 1500)]
        );
    }

    #[test]
    fn syn_snp_histogram_total() {
        let recs = records("syn_snp/variant.fasta");
        let acc = accumulate(&recs, 15, Strand::Stranded, Ambiguous::SkipKmer);
        assert_eq!(
            acc.histogram(Frequency::Total),
            vec![(20, 1656), (19, 1500), (18, 30), (2, 30), (1, 1500)]
        );
    }

    #[test]
    fn syn_snp_distinct() {
        let recs = records("syn_snp/variant.fasta");
        let acc = accumulate(&recs, 15, Strand::Stranded, Ambiguous::SkipKmer);
        assert_eq!(acc.entries().len(), 4716);
        assert_eq!(acc.n_samples(), 20);
    }

    #[test]
    fn order_independent() {
        let mut recs = records("syn_snp/variant.fasta");
        let fwd = accumulate(&recs, 15, Strand::Stranded, Ambiguous::SkipKmer);
        recs.reverse();
        let rev = accumulate(&recs, 15, Strand::Stranded, Ambiguous::SkipKmer);
        assert_eq!(fwd, rev);
    }

    #[test]
    fn drop_sequence_mode() {
        let mut recs = records("syn_snp/variant.fasta");
        recs.extend(records("syn_edge/with_n.fasta"));
        let acc = accumulate(&recs, 15, Strand::Stranded, Ambiguous::DropSequence);
        assert_eq!(acc.dropped_records(), 1);
        assert_eq!(acc.n_samples(), 21);
        assert_eq!(
            acc.histogram(Frequency::Prevalence),
            vec![(20, 1656), (19, 1500), (18, 30), (2, 30), (1, 1500)]
        );
    }

    #[test]
    fn skip_kmer_mode() {
        let recs = records("syn_edge/with_n.fasta");
        let sk = sample_kmers::<u64>(&[&recs[0]], 15, Strand::Stranded, Ambiguous::SkipKmer);
        assert_eq!(sk.skipped_windows, 19);
        assert_eq!(sk.dropped_records, 0);
        assert!(!sk.kmers.is_empty());
    }

    #[test]
    fn short_record_has_no_windows() {
        let sk = sample_kmers::<u64>(&[b"ACGT"], 15, Strand::Stranded, Ambiguous::SkipKmer);
        assert!(sk.kmers.is_empty());
        assert_eq!(sk.skipped_windows, 0);
    }

    #[test]
    fn entries_roundtrip() {
        let samples = vec![b"ACGTAC".to_vec(), b"CGTACG".to_vec()];
        let acc = accumulate(&samples, 3, Strand::Stranded, Ambiguous::SkipKmer);
        let mut cloned = acc.clone();
        let entries = acc.into_entries();
        let mut rebuilt = Accumulator::from_sorted_entries(entries);
        let third = sample_kmers::<u64>(&[b"GTACGT"], 3, Strand::Stranded, Ambiguous::SkipKmer);
        cloned.add_sample(&third);
        rebuilt.add_sample(&third);
        assert_eq!(rebuilt.entries(), cloned.entries());
    }

    proptest! {
        #[test]
        fn matches_hashmap(
            samples in proptest::collection::vec("[ACGTN]{0,40}", 1..=6),
            k in 3usize..=8,
            canonical in any::<bool>(),
            drop in any::<bool>(),
        ) {
            let strand = if canonical {
                Strand::Canonical
            } else {
                Strand::Stranded
            };
            let ambiguous = if drop {
                Ambiguous::DropSequence
            } else {
                Ambiguous::SkipKmer
            };
            let sample_bytes: Vec<Vec<u8>> = samples
                .iter()
                .map(|s| s.as_bytes().to_vec())
                .collect();
            let acc = accumulate(&sample_bytes, k, strand, ambiguous);

            let mut expected: HashMap<u64, (u32, u64)> = HashMap::new();
            for s in &sample_bytes {
                if drop && s.contains(&b'N') {
                    continue;
                }
                let mut per_sample: HashMap<u64, u32> = HashMap::new();
                for window in s.windows(k) {
                    if let Some(mut kmer) = u64::pack(window) {
                        if canonical {
                            kmer = kmer.canonical(k);
                        }
                        *per_sample.entry(kmer).or_insert(0) += 1;
                    }
                }
                for (kmer, count) in per_sample {
                    let entry = expected.entry(kmer).or_insert((0, 0));
                    entry.0 += 1;
                    entry.1 += u64::from(count);
                }
            }
            let mut expected_vec: Vec<(u64, u32, u64)> = expected
                .into_iter()
                .map(|(kmer, (prev, tot))| (kmer, prev, tot))
                .collect();
            expected_vec.sort_unstable_by_key(|&(kmer, _, _)| kmer);
            prop_assert_eq!(acc.entries(), expected_vec.as_slice());
        }
    }
}
