//! Reference uniqueness curve and automatic k-mer size selection.

use std::path::Path;

use crate::call::find_runs;
use crate::config::{Ambiguous, Cut, Frequency, Strand};
use crate::count::{sample_kmers, Accumulator};
use crate::error::GramepError;
use crate::kmer::{validate_k, KmerBits, KmerIter, Width};
use crate::refindex::{RefSet, Reference};
use crate::select::select;

/// Candidate k-mer sizes evaluated during automatic selection.
pub const CANDIDATES: [usize; 11] = [11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31];

/// Minimum fraction of distinct k-mers required before considering a candidate.
pub const MIN_UNIQUENESS: f64 = 0.999;

/// Maximum relative change in event count between two consecutive candidates for a plateau.
pub const PLATEAU_TOLERANCE: f64 = 0.01;

/// Maximum number of samples used when estimating event counts per candidate k.
pub const MAX_SUBSAMPLE: usize = 50;

/// Why a k was chosen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    /// Two consecutive candidates had event counts within `PLATEAU_TOLERANCE`.
    Plateau,
    /// All evaluated candidates changed by at least `PLATEAU_TOLERANCE`.
    NoPlateau,
    /// No candidate reached `MIN_UNIQUENESS`.
    NoUniqueCandidate,
}

impl Reason {
    /// Short human-readable label for the reason.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Plateau => "plateau",
            Self::NoPlateau => "no plateau",
            Self::NoUniqueCandidate => "no unique candidate",
        }
    }
}

/// Result of automatic k-mer size selection.
#[derive(Debug, Clone, PartialEq)]
pub struct Choice {
    /// Selected k-mer size.
    pub k: usize,
    /// Why this k was selected.
    pub reason: Reason,
    /// `(k, events)` for every evaluated candidate, in order.
    pub evaluated: Vec<(usize, u64)>,
}

/// Fraction of distinct k-mers over all valid k-mer windows in `reference`.
///
/// Windows containing an ambiguous base are not counted. In `Strand::Canonical` mode,
/// a k-mer and its reverse complement are treated as the same k-mer. Returns `0.0`
/// when `reference` contains no valid windows of length `k`.
pub fn uniqueness(reference: &Reference, k: usize, strand: Strand) -> Result<f64, GramepError> {
    match validate_k(k)? {
        Width::Narrow => Ok(uniqueness_with::<u64>(reference, k, strand)),
        Width::Wide => Ok(uniqueness_with::<u128>(reference, k, strand)),
    }
}

fn uniqueness_with<K: KmerBits>(reference: &Reference, k: usize, strand: Strand) -> f64 {
    let canonical = strand == Strand::Canonical;
    let mut kmers: Vec<K> = Vec::new();
    for contig in reference.contigs() {
        for (_, kmer) in KmerIter::<K>::new(&contig.seq, k, canonical) {
            kmers.push(kmer);
        }
    }
    let total = kmers.len();
    if total == 0 {
        return 0.0;
    }
    kmers.sort_unstable();
    kmers.dedup();
    kmers.len() as f64 / total as f64
}

/// Picks a k-mer size from `candidates` using `uniqueness` as a lower bound and
/// stopping at the first plateau in `events`.
pub fn choose_k<U, E>(
    candidates: &[usize],
    mut uniqueness: U,
    mut events: E,
) -> Result<Choice, GramepError>
where
    U: FnMut(usize) -> Result<f64, GramepError>,
    E: FnMut(usize) -> Result<u64, GramepError>,
{
    let Some(&last_candidate) = candidates.last() else {
        return Err(GramepError::Internal("no k candidates".into()));
    };

    let mut start_idx = None;
    for (idx, &k) in candidates.iter().enumerate() {
        if uniqueness(k)? >= MIN_UNIQUENESS {
            start_idx = Some(idx);
            break;
        }
    }

    let Some(start) = start_idx else {
        return Ok(Choice {
            k: last_candidate,
            reason: Reason::NoUniqueCandidate,
            evaluated: Vec::new(),
        });
    };

    let mut evaluated = Vec::new();
    let mut prev: Option<(usize, u64)> = None;
    for &k in candidates.iter().skip(start) {
        let count = events(k)?;
        evaluated.push((k, count));
        if let Some((prev_k, prev_count)) = prev {
            let denom = prev_count.max(1) as f64;
            let change = count.abs_diff(prev_count) as f64 / denom;
            if change < PLATEAU_TOLERANCE {
                return Ok(Choice {
                    k: prev_k,
                    reason: Reason::Plateau,
                    evaluated,
                });
            }
        }
        prev = Some((k, count));
    }

    let last_k = prev.map_or(last_candidate, |(k, _)| k);
    Ok(Choice {
        k: last_k,
        reason: Reason::NoPlateau,
        evaluated,
    })
}

/// Returns at most `max` evenly spaced items from `items`, preserving order.
pub fn subsample<T: Clone>(items: &[T], max: usize) -> Vec<T> {
    if max == 0 {
        return Vec::new();
    }
    if items.len() <= max {
        return items.to_vec();
    }
    (0..max)
        .filter_map(|i| items.get(i * items.len() / max).cloned())
        .collect()
}

/// Counts informative runs across `samples` at k-mer size `k`.
pub fn informative_runs(
    reference_path: &Path,
    samples: &[(String, Vec<Vec<u8>>)],
    k: usize,
    strand: Strand,
    frequency: Frequency,
    ambiguous: Ambiguous,
) -> Result<u64, GramepError> {
    match validate_k(k)? {
        Width::Narrow => {
            informative_runs_with::<u64>(reference_path, samples, k, strand, frequency, ambiguous)
        }
        Width::Wide => {
            informative_runs_with::<u128>(reference_path, samples, k, strand, frequency, ambiguous)
        }
    }
}

fn informative_runs_with<K: KmerBits>(
    reference_path: &Path,
    samples: &[(String, Vec<Vec<u8>>)],
    k: usize,
    strand: Strand,
    frequency: Frequency,
    ambiguous: Ambiguous,
) -> Result<u64, GramepError> {
    let refset = RefSet::<K>::build(reference_path, k, strand)?;
    let mut acc = Accumulator::new();
    for (_, contigs) in samples {
        let slices: Vec<&[u8]> = contigs.iter().map(Vec::as_slice).collect();
        let sample = sample_kmers::<K>(&slices, k, strand, ambiguous);
        acc.add_sample(&sample);
    }
    // auto-k was calibrated with the classical cut.
    let selection = select(&acc, &refset, frequency, Cut::Classical)?;
    let exclusive: Vec<K> = selection.exclusive.into_iter().map(|(k, _)| k).collect();
    let mut total: u64 = 0;
    for (_, contigs) in samples {
        for contig in contigs {
            let scan = find_runs(contig, k, strand, &refset, &exclusive);
            let informative = scan.runs.iter().filter(|run| run.informative).count() as u64;
            total = total.saturating_add(informative);
        }
    }
    Ok(total)
}

/// Selects k-mer size automatically for one class using a deterministic subsample.
pub fn auto_k(
    reference_path: &Path,
    samples: &[(String, Vec<Vec<u8>>)],
    strand: Strand,
    frequency: Frequency,
    ambiguous: Ambiguous,
) -> Result<Choice, GramepError> {
    let reference = Reference::load(reference_path)?;
    let sub = subsample(samples, MAX_SUBSAMPLE);
    choose_k(
        &CANDIDATES,
        |k| uniqueness(&reference, k, strand),
        |k| informative_runs(reference_path, &sub, k, strand, frequency, ambiguous),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::{data, fixture_exclusive};

    fn lcg_seq(seed: u64, length: usize) -> Vec<u8> {
        let mut state = seed;
        let mut out = Vec::with_capacity(length);
        for _ in 0..length {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            out.push(b"ACGT"[(state >> 62) as usize]);
        }
        out
    }

    #[test]
    fn syn_ref_uniqueness() {
        let ref_bytes = lcg_seq(42, 3200);
        let reference = Reference::from_records(vec![("syn_ref".into(), ref_bytes)]);
        let expected = [
            (7, 0.911396),
            (9, 0.993421),
            (11, 0.999687),
            (13, 1.0),
            (15, 1.0),
        ];
        for (k, exp) in expected {
            let got = uniqueness(&reference, k, Strand::Stranded).unwrap();
            assert!((got - exp).abs() < 1e-6, "k={k}: got {got}, expected {exp}");
        }
    }

    #[test]
    fn uniqueness_monotone() {
        for seed in 1..=5u64 {
            let seq = lcg_seq(seed, 5000);
            let reference = Reference::from_records(vec![("seq".into(), seq)]);
            let mut prev = 0.0_f64;
            for k in 3..=31 {
                let got = uniqueness(&reference, k, Strand::Stranded).unwrap();
                assert!(got >= prev - 1e-12, "seed={seed}, k={k}: {got} < {prev}");
                prev = got;
            }
        }
    }

    #[test]
    fn uniqueness_edge_cases() {
        let short = Reference::from_records(vec![("short".into(), b"ACGT".to_vec())]);
        assert_eq!(uniqueness(&short, 5, Strand::Stranded).unwrap(), 0.0);
        assert!(matches!(
            uniqueness(&short, 0, Strand::Stranded),
            Err(GramepError::InvalidK { k: 0 })
        ));
        assert_eq!(uniqueness(&short, 4, Strand::Canonical).unwrap(), 1.0);

        let poly_a = Reference::from_records(vec![("a".into(), b"AAAAA".to_vec())]);
        let got = uniqueness_with::<u64>(&poly_a, 2, Strand::Stranded);
        assert!((got - 0.25).abs() < 1e-12);
    }

    #[test]
    fn plateau_second_candidate() {
        let counts = [100, 150, 151, 151, 151];
        let mut calls = 0usize;
        let choice = choose_k(
            &CANDIDATES[..5],
            |_| Ok(1.0),
            |_| {
                let val = counts[calls];
                calls += 1;
                Ok(val)
            },
        )
        .unwrap();
        assert_eq!(choice.k, 13);
        assert_eq!(choice.reason, Reason::Plateau);
        assert_eq!(calls, 3);
    }

    #[test]
    fn strictly_increasing_no_plateau() {
        let mut calls = 0usize;
        let choice = choose_k(
            &CANDIDATES,
            |_| Ok(1.0),
            |_| {
                calls += 1;
                Ok(100 * calls as u64)
            },
        )
        .unwrap();
        assert_eq!(choice.k, 31);
        assert_eq!(choice.reason, Reason::NoPlateau);
        assert_eq!(choice.evaluated.len(), 11);
        assert_eq!(calls, 11);
    }

    #[test]
    fn dip_does_not_stop() {
        let counts = [100, 90, 150, 150, 150];
        let mut calls = 0usize;
        let choice = choose_k(
            &CANDIDATES[..5],
            |_| Ok(1.0),
            |_| {
                let val = counts[calls];
                calls += 1;
                Ok(val)
            },
        )
        .unwrap();
        assert_eq!(choice.k, 15);
        assert_eq!(choice.reason, Reason::Plateau);
    }

    #[test]
    fn evaluations_bounded() {
        let curves: [&[u64]; 2] = [&[100, 150, 151, 151, 151], &[100, 90, 150, 150, 150]];
        for counts in curves {
            let mut calls = 0usize;
            let choice = choose_k(
                &CANDIDATES[..5],
                |_| Ok(1.0),
                |_| {
                    let val = counts[calls];
                    calls += 1;
                    Ok(val)
                },
            )
            .unwrap();
            let pos = choice
                .evaluated
                .iter()
                .position(|&(k, _)| k == choice.k)
                .unwrap();
            assert!(calls <= pos + 2);
        }

        let mut calls = 0usize;
        let choice = choose_k(
            &CANDIDATES,
            |_| Ok(1.0),
            |_| {
                calls += 1;
                Ok(100 * calls as u64)
            },
        )
        .unwrap();
        let pos = choice
            .evaluated
            .iter()
            .position(|&(k, _)| k == choice.k)
            .unwrap();
        assert!(calls <= pos + 2);
    }

    #[test]
    fn lower_bound_skips_repetitive_k() {
        let choice = choose_k(
            &CANDIDATES,
            |k| Ok(if k < 15 { 0.99 } else { 1.0 }),
            |_| Ok(10),
        )
        .unwrap();
        assert_eq!(choice.k, 15);
        assert_eq!(choice.reason, Reason::Plateau);
        assert_eq!(choice.evaluated, vec![(15, 10), (17, 10)]);
    }

    #[test]
    fn no_unique_candidate() {
        let mut called = false;
        let choice = choose_k(
            &CANDIDATES,
            |_| Ok(0.5),
            |_| {
                called = true;
                Ok(0)
            },
        )
        .unwrap();
        assert_eq!(choice.k, 31);
        assert_eq!(choice.reason, Reason::NoUniqueCandidate);
        assert!(choice.evaluated.is_empty());
        assert!(!called);
    }

    #[test]
    fn reason_strings() {
        assert_eq!(Reason::Plateau.as_str(), "plateau");
        assert_eq!(Reason::NoPlateau.as_str(), "no plateau");
        assert_eq!(Reason::NoUniqueCandidate.as_str(), "no unique candidate");
    }

    #[test]
    fn subsample_rules() {
        let ten: Vec<usize> = (0..10).collect();
        assert_eq!(subsample(&ten, 50), ten);

        let hundred: Vec<usize> = (0..100).collect();
        let expected_fifty: Vec<usize> = (0..100).step_by(2).collect();
        assert_eq!(subsample(&hundred, 50), expected_fifty);

        let seven: Vec<usize> = (0..7).collect();
        assert_eq!(subsample(&seven, 3), vec![0, 2, 4]);

        assert!(subsample(&ten, 0).is_empty());
    }

    #[test]
    fn informative_runs_syn_snp() {
        let (samples, _) = fixture_exclusive("syn_snp");
        let ref_path = data("syn_snp/reference.fasta");
        let count = informative_runs(
            &ref_path,
            &samples,
            15,
            Strand::Stranded,
            Frequency::Prevalence,
            Ambiguous::SkipKmer,
        )
        .unwrap();
        assert_eq!(count, 38);
    }

    #[test]
    fn auto_k_syn_snp() {
        let (samples, _) = fixture_exclusive("syn_snp");
        let ref_path = data("syn_snp/reference.fasta");
        let choice = auto_k(
            &ref_path,
            &samples,
            Strand::Stranded,
            Frequency::Prevalence,
            Ambiguous::SkipKmer,
        )
        .unwrap();
        assert!(choice.k % 2 == 1 && (11..=31).contains(&choice.k));
        assert!(!choice.evaluated.is_empty());
        assert!(choice.evaluated.len() <= 11);
        assert_eq!(choice.evaluated[0].0, 11);
        if choice.reason == Reason::Plateau {
            let second_last = choice.evaluated[choice.evaluated.len() - 2].0;
            assert_eq!(choice.k, second_last);
        }
    }

    #[test]
    fn auto_k_deterministic() {
        let (samples, _) = fixture_exclusive("syn_snp");
        let ref_path = data("syn_snp/reference.fasta");
        let first = auto_k(
            &ref_path,
            &samples,
            Strand::Stranded,
            Frequency::Prevalence,
            Ambiguous::SkipKmer,
        )
        .unwrap();
        let second = auto_k(
            &ref_path,
            &samples,
            Strand::Stranded,
            Frequency::Prevalence,
            Ambiguous::SkipKmer,
        )
        .unwrap();
        assert_eq!(first, second);
    }
}
