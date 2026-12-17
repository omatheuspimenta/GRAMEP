//! Informative and exclusive k-mer selection (maximum-entropy threshold).

use crate::config::{Cut, Frequency};
use crate::count::Accumulator;
use crate::entropy::{threshold_from_histogram, Threshold};
use crate::error::GramepError;
use crate::kmer::KmerBits;
use crate::multilevel::multilevel_threshold;
use crate::refindex::RefSet;

/// Result of the selection for one class.
#[derive(Debug, Clone, PartialEq)]
pub struct Selection<K> {
    /// Threshold and entropy curve of the chosen frequency.
    pub threshold: Threshold,
    /// Number of k-mers whose count is at least the threshold.
    pub n_informative: u64,
    /// Informative k-mers absent from the reference, with their count, sorted by k-mer.
    pub exclusive: Vec<(K, u64)>,
    /// Number of informative k-mers present in the reference.
    pub shared_informative: u64,
}

/// Threshold of `hist` for `cut`: the classical cut, refined by
/// `multilevel_threshold` when `cut` is `Multilevel` and `frequency` is `Prevalence`
/// (the refinement compares counts with the number of samples, which only
/// prevalence counts allow).
pub fn choose_threshold(
    hist: &[(u64, u64)],
    n_samples: u64,
    frequency: Frequency,
    cut: Cut,
) -> Result<Threshold, GramepError> {
    let mut threshold = threshold_from_histogram(hist)?;
    if cut == Cut::Multilevel && frequency == Frequency::Prevalence {
        let (value, levels) = multilevel_threshold(hist, n_samples, threshold.classical);
        threshold.value = value;
        threshold.levels = levels;
    }
    Ok(threshold)
}

/// Selects informative and exclusive k-mers of `acc` against `refset`.
pub fn select<K: KmerBits>(
    acc: &Accumulator<K>,
    refset: &RefSet<K>,
    frequency: Frequency,
    cut: Cut,
) -> Result<Selection<K>, GramepError> {
    let threshold = choose_threshold(&acc.histogram(frequency), acc.n_samples(), frequency, cut)?;
    let mut n_informative: u64 = 0;
    let mut exclusive: Vec<(K, u64)> = Vec::new();
    let mut shared_informative: u64 = 0;

    for &(kmer, prevalence, total) in acc.entries() {
        let count = match frequency {
            Frequency::Prevalence => u64::from(prevalence),
            Frequency::Total => total,
        };
        if count < threshold.value {
            continue;
        }
        n_informative = n_informative.saturating_add(1);
        if refset.contains(kmer) {
            shared_informative = shared_informative.saturating_add(1);
        } else {
            exclusive.push((kmer, count));
        }
    }

    Ok(Selection {
        threshold,
        n_informative,
        exclusive,
        shared_informative,
    })
}

#[cfg(test)]
mod tests {
    use std::path::{Path, PathBuf};

    use super::*;
    use crate::config::{Ambiguous, Strand};
    use crate::count::sample_kmers;
    use crate::fasta::for_each_record;

    fn data(rel: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
    }

    fn records(path: &Path) -> Vec<Vec<u8>> {
        let mut out = Vec::new();
        for_each_record(path, |_, seq| {
            out.push(seq.to_vec());
            Ok(())
        })
        .unwrap();
        out
    }

    fn records_as_samples(path: &Path, k: usize, strand: Strand) -> Accumulator<u64> {
        let mut acc = Accumulator::new();
        for seq in records(path) {
            let sample = sample_kmers::<u64>(&[seq.as_slice()], k, strand, Ambiguous::SkipKmer);
            acc.add_sample(&sample);
        }
        acc
    }

    fn files_as_samples(dir: &Path, k: usize, strand: Strand) -> Accumulator<u64> {
        let mut paths: Vec<PathBuf> = std::fs::read_dir(dir)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .filter(|path| path.is_file())
            .collect();
        paths.sort();
        let mut acc = Accumulator::new();
        for path in paths {
            let recs = records(&path);
            let slices: Vec<&[u8]> = recs.iter().map(Vec::as_slice).collect();
            let sample = sample_kmers::<u64>(&slices, k, strand, Ambiguous::SkipKmer);
            acc.add_sample(&sample);
        }
        acc
    }

    fn ref_text(path: &Path) -> Vec<String> {
        records(path)
            .into_iter()
            .map(|seq| String::from_utf8(seq).unwrap().to_ascii_uppercase())
            .collect()
    }

    fn reverse_complement(s: &str) -> String {
        s.bytes()
            .rev()
            .map(|b| match b {
                b'A' | b'a' => 'T',
                b'C' | b'c' => 'G',
                b'G' | b'g' => 'C',
                b'T' | b't' => 'A',
                other => other as char,
            })
            .collect()
    }

    #[test]
    fn syn_snp_virus() {
        let ref_path = data("syn_snp/reference.fasta");
        let var_path = data("syn_snp/variant.fasta");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let acc = records_as_samples(&var_path, 15, Strand::Stranded);
        let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();

        assert_eq!(sel.threshold.value, 18);
        assert_eq!(sel.n_informative, 3186);
        assert_eq!(sel.exclusive.len(), 30);
        let count_20 = sel.exclusive.iter().filter(|&&(_, c)| c == 20).count();
        let count_18 = sel.exclusive.iter().filter(|&&(_, c)| c == 18).count();
        assert_eq!(count_20, 15);
        assert_eq!(count_18, 15);
        assert_eq!(sel.shared_informative, 3186 - 30);
    }

    #[test]
    fn syn_snp_total_same() {
        let ref_path = data("syn_snp/reference.fasta");
        let var_path = data("syn_snp/variant.fasta");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let acc = records_as_samples(&var_path, 15, Strand::Stranded);
        let sel_prev = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();
        let sel_total = select(&acc, &refset, Frequency::Total, Cut::Classical).unwrap();

        assert_eq!(sel_total.threshold.value, sel_prev.threshold.value);
        let prev_kmers: Vec<u64> = sel_prev.exclusive.iter().map(|&(k, _)| k).collect();
        let total_kmers: Vec<u64> = sel_total.exclusive.iter().map(|&(k, _)| k).collect();
        assert_eq!(total_kmers, prev_kmers);
    }

    #[test]
    fn syn_multi_canonical() {
        let ref_path = data("syn_multi/reference.fasta");
        let samples_dir = data("syn_multi/samples");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Canonical).unwrap();
        let acc = files_as_samples(&samples_dir, 15, Strand::Canonical);
        let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();

        assert_eq!(sel.threshold.value, 18);
        assert_eq!(sel.exclusive.len(), 30);
    }

    #[test]
    fn syn_multi_stranded() {
        let ref_path = data("syn_multi/reference.fasta");
        let samples_dir = data("syn_multi/samples");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let acc = files_as_samples(&samples_dir, 15, Strand::Stranded);
        let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();

        assert_eq!(sel.threshold.value, 18);
        assert_eq!(sel.exclusive.len(), 1016);
    }

    #[test]
    fn syn_indel_threshold() {
        let ref_path = data("syn_indel/reference.fasta");
        let var_path = data("syn_indel/variant.fasta");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let acc = records_as_samples(&var_path, 15, Strand::Stranded);
        let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();

        assert_eq!(sel.threshold.value, 20);
    }

    #[test]
    fn exclusive_absent_from_reference() {
        let snp_ref_path = data("syn_snp/reference.fasta");
        let snp_ref_recs = ref_text(&snp_ref_path);
        let snp_refset = RefSet::<u64>::build(&snp_ref_path, 15, Strand::Stranded).unwrap();
        let snp_acc = records_as_samples(&data("syn_snp/variant.fasta"), 15, Strand::Stranded);
        let snp_sel = select(&snp_acc, &snp_refset, Frequency::Prevalence, Cut::Classical).unwrap();
        for &(kmer, _) in &snp_sel.exclusive {
            let s = kmer.unpack(15);
            assert!(snp_ref_recs.iter().all(|rec| !rec.contains(&s)));
        }

        let multi_ref_path = data("syn_multi/reference.fasta");
        let multi_ref_recs = ref_text(&multi_ref_path);
        let multi_refset = RefSet::<u64>::build(&multi_ref_path, 15, Strand::Canonical).unwrap();
        let multi_acc = files_as_samples(&data("syn_multi/samples"), 15, Strand::Canonical);
        let multi_sel = select(
            &multi_acc,
            &multi_refset,
            Frequency::Prevalence,
            Cut::Classical,
        )
        .unwrap();
        for &(kmer, _) in &multi_sel.exclusive {
            let s = kmer.unpack(15);
            let rc = reverse_complement(&s);
            let absent = multi_ref_recs
                .iter()
                .all(|rec| !rec.contains(&s) && !rec.contains(&rc));
            assert!(absent);
        }
    }

    #[test]
    fn exclusive_sorted() {
        let ref_path = data("syn_multi/reference.fasta");
        let samples_dir = data("syn_multi/samples");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let acc = files_as_samples(&samples_dir, 15, Strand::Stranded);
        let sel = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();

        assert!(sel.exclusive.windows(2).all(|w| w[0].0 < w[1].0));
    }

    #[test]
    fn empty_accumulator_is_error() {
        let ref_path = data("syn_snp/reference.fasta");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let res = select(
            &Accumulator::<u64>::new(),
            &refset,
            Frequency::Prevalence,
            Cut::Classical,
        );

        assert!(matches!(res, Err(GramepError::EmptyInput { .. })));
    }

    #[test]
    fn choose_threshold_fixture() {
        let text = std::fs::read_to_string(data("histograms/ay3.tsv")).unwrap();
        let hist: Vec<(u64, u64)> = text
            .lines()
            .skip(1)
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let (v, n) = line.split_once('\t').unwrap();
                (v.parse().unwrap(), n.parse().unwrap())
            })
            .collect();

        let ml_prev =
            choose_threshold(&hist, 14_237, Frequency::Prevalence, Cut::Multilevel).unwrap();
        assert_eq!(ml_prev.value, 129);
        assert_eq!(ml_prev.classical, 8);
        assert_eq!(ml_prev.levels, 6);

        let ml_tot = choose_threshold(&hist, 14_237, Frequency::Total, Cut::Multilevel).unwrap();
        assert_eq!(ml_tot.value, 8);
        assert_eq!(ml_tot.classical, 8);
        assert_eq!(ml_tot.levels, 1);

        let cl_prev =
            choose_threshold(&hist, 14_237, Frequency::Prevalence, Cut::Classical).unwrap();
        assert_eq!(cl_prev.value, 8);
        assert_eq!(cl_prev.levels, 1);
    }

    #[test]
    fn select_multilevel_never_below_classical() {
        let ref_path = data("syn_multi/reference.fasta");
        let samples_dir = data("syn_multi/samples");
        let refset = RefSet::<u64>::build(&ref_path, 15, Strand::Stranded).unwrap();
        let acc = files_as_samples(&samples_dir, 15, Strand::Stranded);
        let classical = select(&acc, &refset, Frequency::Prevalence, Cut::Classical).unwrap();
        let multilevel = select(&acc, &refset, Frequency::Prevalence, Cut::Multilevel).unwrap();

        assert!(multilevel.threshold.value >= multilevel.threshold.classical);
        assert_eq!(multilevel.threshold.classical, classical.threshold.value);
        assert!(multilevel
            .exclusive
            .iter()
            .all(|item| classical.exclusive.contains(item)));
    }
}
