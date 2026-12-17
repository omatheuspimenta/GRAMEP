//! Sparse sample-by-k-mer count matrix.

use rayon::prelude::*;

use crate::config::Strand;
use crate::error::GramepError;
use crate::kmer::{KmerBits, KmerIter};

/// Sample-by-k-mer occurrence counts in compressed sparse row form.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CountMatrix {
    /// Row pointers: `indptr[i]..indptr[i + 1]` index the non-zeros of row `i`.
    pub indptr: Vec<i64>,
    /// Column of each non-zero, ascending within a row.
    pub indices: Vec<i32>,
    /// Count of each non-zero (never 0).
    pub data: Vec<u32>,
    /// Number of columns (`kmers.len()`).
    pub n_cols: usize,
}

fn count_sample<K: KmerBits>(
    contigs: &[Vec<u8>],
    kmers: &[K],
    k: usize,
    canonical: bool,
) -> (Vec<i32>, Vec<u32>) {
    if kmers.is_empty() {
        return (Vec::new(), Vec::new());
    }
    let mut cols: Vec<i32> = Vec::new();
    for contig in contigs {
        for (_, kmer) in KmerIter::<K>::new(contig, k, canonical) {
            if let Ok(col) = kmers.binary_search(&kmer) {
                cols.push(col as i32);
            }
        }
    }
    cols.sort_unstable();
    let mut row_indices = Vec::new();
    let mut row_data = Vec::new();
    let mut iter = cols.into_iter();
    if let Some(mut current) = iter.next() {
        let mut count: u32 = 1;
        for col in iter {
            if col == current {
                count = count.saturating_add(1);
            } else {
                row_indices.push(current);
                row_data.push(count);
                current = col;
                count = 1;
            }
        }
        row_indices.push(current);
        row_data.push(count);
    }
    (row_indices, row_data)
}

/// Counts occurrences of each k-mer in `kmers` across `samples` in CSR form.
pub fn count_matrix<K: KmerBits + Send + Sync>(
    samples: &[(String, Vec<Vec<u8>>)],
    kmers: &[K],
    k: usize,
    strand: Strand,
) -> Result<CountMatrix, GramepError> {
    if k == 0 || k > K::MAX_K {
        return Err(GramepError::InvalidK { k });
    }
    if kmers.len() > i32::MAX as usize {
        return Err(GramepError::Internal("too many k-mer columns".into()));
    }
    if let Some((first, rest)) = kmers.split_first() {
        let mut prev = *first;
        for &kmer in rest {
            if kmer <= prev {
                return Err(GramepError::Internal(
                    "k-mer columns must be sorted and distinct".into(),
                ));
            }
            prev = kmer;
        }
    }

    let canonical = strand == Strand::Canonical;
    let rows: Vec<(Vec<i32>, Vec<u32>)> = samples
        .par_iter()
        .map(|(_, contigs)| count_sample(contigs, kmers, k, canonical))
        .collect();

    let total_nnz: usize = rows.iter().map(|(idx, _)| idx.len()).sum();
    let mut indptr = Vec::with_capacity(samples.len() + 1);
    let mut indices = Vec::with_capacity(total_nnz);
    let mut data = Vec::with_capacity(total_nnz);
    indptr.push(0_i64);
    for (row_idx, row_dat) in rows {
        indices.extend(row_idx);
        data.extend(row_dat);
        indptr.push(indices.len() as i64);
    }

    Ok(CountMatrix {
        indptr,
        indices,
        data,
        n_cols: kmers.len(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::fixture_exclusive;

    fn pack(s: &[u8]) -> u64 {
        u64::pack(s).unwrap()
    }

    #[test]
    fn syn_snp_matrix() {
        let (samples, exclusive) = fixture_exclusive("syn_snp");
        let mat = count_matrix(&samples, &exclusive, 15, Strand::Stranded).unwrap();
        assert_eq!(mat.n_cols, 30);
        assert_eq!(mat.indptr.len(), 21);
        assert_eq!(mat.indptr.last(), Some(&570));
        assert!(mat.data.iter().all(|&d| d == 1));
        for (row, win) in mat.indptr.windows(2).enumerate() {
            let start = win[0] as usize;
            let end = win[1] as usize;
            let expected_nnz = if row < 18 { 30 } else { 15 };
            assert_eq!(end - start, expected_nnz);
            assert!(mat.indices[start..end].windows(2).all(|w| w[0] < w[1]));
        }
    }

    #[test]
    fn counts_repeats() {
        let cols = [pack(b"ACGT"), pack(b"CGTA"), pack(b"TTTT")];
        let samples = vec![("s".to_string(), vec![b"ACGTACGT".to_vec()])];
        let mat = count_matrix(&samples, &cols, 4, Strand::Stranded).unwrap();
        assert_eq!(mat.indptr, vec![0, 2]);
        assert_eq!(mat.indices, vec![0, 1]);
        assert_eq!(mat.data, vec![2, 1]);
    }

    #[test]
    fn canonical_mode() {
        let cols = [pack(b"AAAA")];
        let samples = vec![
            ("a".to_string(), vec![b"AAAA".to_vec()]),
            ("t".to_string(), vec![b"TTTT".to_vec()]),
        ];
        let stranded = count_matrix(&samples, &cols, 4, Strand::Stranded).unwrap();
        assert_eq!(stranded.indptr, vec![0, 1, 1]);
        assert_eq!(stranded.indices, vec![0]);
        assert_eq!(stranded.data, vec![1]);

        let canonical = count_matrix(&samples, &cols, 4, Strand::Canonical).unwrap();
        assert_eq!(canonical.indptr, vec![0, 1, 2]);
        assert_eq!(canonical.indices, vec![0, 0]);
        assert_eq!(canonical.data, vec![1, 1]);
    }

    #[test]
    fn ambiguous_windows_skipped() {
        let cols = [pack(b"ACGT")];
        let samples = vec![("s".to_string(), vec![b"ACGTNACGT".to_vec()])];
        let mat = count_matrix(&samples, &cols, 4, Strand::Stranded).unwrap();
        assert_eq!(mat.indptr, vec![0, 1]);
        assert_eq!(mat.indices, vec![0]);
        assert_eq!(mat.data, vec![2]);
    }

    #[test]
    fn multi_contig_sample() {
        let cols = [pack(b"ACGT")];
        let samples = vec![("s".to_string(), vec![b"ACGT".to_vec(), b"ACGT".to_vec()])];
        let mat = count_matrix(&samples, &cols, 4, Strand::Stranded).unwrap();
        assert_eq!(mat.indptr, vec![0, 1]);
        assert_eq!(mat.indices, vec![0]);
        assert_eq!(mat.data, vec![2]);
    }

    #[test]
    fn rejects_unsorted_and_bad_k() {
        let samples: Vec<(String, Vec<Vec<u8>>)> = Vec::new();
        let unsorted = [pack(b"CGTA"), pack(b"ACGT")];
        assert!(matches!(
            count_matrix(&samples, &unsorted, 4, Strand::Stranded),
            Err(GramepError::Internal(_))
        ));
        let dup = [pack(b"ACGT"), pack(b"ACGT")];
        assert!(matches!(
            count_matrix(&samples, &dup, 4, Strand::Stranded),
            Err(GramepError::Internal(_))
        ));
        let valid = [pack(b"ACGT")];
        assert!(matches!(
            count_matrix(&samples, &valid, 0, Strand::Stranded),
            Err(GramepError::InvalidK { k: 0 })
        ));
    }

    #[test]
    fn empty_inputs() {
        let cols = [pack(b"ACGT")];
        let no_samples: Vec<(String, Vec<Vec<u8>>)> = Vec::new();
        let mat = count_matrix(&no_samples, &cols, 4, Strand::Stranded).unwrap();
        assert_eq!(mat.indptr, vec![0]);
        assert!(mat.indices.is_empty());
        assert!(mat.data.is_empty());
        assert_eq!(mat.n_cols, 1);

        let samples = vec![
            ("a".to_string(), vec![b"ACGT".to_vec()]),
            ("b".to_string(), vec![b"TTTT".to_vec()]),
        ];
        let no_cols: [u64; 0] = [];
        let mat = count_matrix(&samples, &no_cols, 4, Strand::Stranded).unwrap();
        assert_eq!(mat.indptr, vec![0, 0, 0]);
        assert!(mat.indices.is_empty());
        assert!(mat.data.is_empty());
        assert_eq!(mat.n_cols, 0);
    }
}
