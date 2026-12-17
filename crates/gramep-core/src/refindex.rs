//! Reference k-mer set: sorted distinct k-mers with a uniqueness flag.

use std::path::Path;

use crate::alphabet::{decode, encode};
use crate::config::Strand;
use crate::error::GramepError;
use crate::fasta::for_each_record;
use crate::kmer::{KmerBits, KmerIter};

/// Distinct k-mers of a reference, sorted by packed value.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RefSet<K> {
    entries: Vec<(K, bool)>,
    k: usize,
    strand: Strand,
}

impl<K: KmerBits> RefSet<K> {
    /// Reads every record of the reference at `path` and collects its k-mers (canonical
    /// form when `strand` is `Canonical`). `k` must be in `3..=K::MAX_K`.
    pub fn build(path: &Path, k: usize, strand: Strand) -> Result<Self, GramepError> {
        if k < 3 || k > K::MAX_K {
            return Err(GramepError::InvalidK { k });
        }
        let mut seqs: Vec<Vec<u8>> = Vec::new();
        let mut longest: Option<(String, usize)> = None;
        for_each_record(path, |id, seq| {
            let update = match &longest {
                None => true,
                Some((_, best)) => seq.len() > *best,
            };
            if update {
                longest = Some((id.to_string(), seq.len()));
            }
            seqs.push(seq.to_vec());
            Ok(())
        })?;
        if let Some((id, len)) = longest {
            if len < k {
                return Err(GramepError::SequenceTooShort { id, len, k });
            }
        }
        let slices: Vec<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
        Self::from_sequences(&slices, k, strand)
    }

    /// Same as `build`, from sequences already in memory (one slice per record).
    pub fn from_sequences(seqs: &[&[u8]], k: usize, strand: Strand) -> Result<Self, GramepError> {
        if k < 3 || k > K::MAX_K {
            return Err(GramepError::InvalidK { k });
        }
        let canonical = strand == Strand::Canonical;
        let mut all: Vec<K> = Vec::new();
        for &seq in seqs {
            for (_, kmer) in KmerIter::<K>::new(seq, k, canonical) {
                all.push(kmer);
            }
        }
        all.sort_unstable();
        let mut entries: Vec<(K, bool)> = Vec::new();
        for kmer in all {
            match entries.last_mut() {
                Some((prev, unique)) if *prev == kmer => *unique = false,
                _ => entries.push((kmer, true)),
            }
        }
        Ok(Self { entries, k, strand })
    }

    /// Whether `kmer` occurs in the reference (binary search).
    pub fn contains(&self, kmer: K) -> bool {
        self.entries
            .binary_search_by_key(&kmer, |&(x, _)| x)
            .is_ok()
    }

    /// Whether `kmer` occurs exactly once in the reference.
    pub fn is_unique(&self, kmer: K) -> bool {
        match self.entries.binary_search_by_key(&kmer, |&(x, _)| x) {
            Ok(idx) => matches!(self.entries.get(idx), Some(&(_, true))),
            Err(_) => false,
        }
    }

    /// Number of distinct k-mers.
    pub fn n_distinct(&self) -> usize {
        self.entries.len()
    }

    /// `(kmer, occurs_once)` sorted by packed value.
    pub fn entries(&self) -> &[(K, bool)] {
        &self.entries
    }

    /// The k-mer size.
    pub fn k(&self) -> usize {
        self.k
    }

    /// The strand mode.
    pub fn strand(&self) -> Strand {
        self.strand
    }
}

fn normalise_seq(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .map(|&b| match encode(b) {
            Some(code) => decode(code),
            None => b.to_ascii_uppercase(),
        })
        .collect()
}

/// One reference sequence (upper case, `U` read as `T`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Contig {
    /// Record id (header up to the first space or tab).
    pub name: String,
    /// Normalised bases.
    pub seq: Vec<u8>,
}

/// The reference contigs in file order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Reference {
    contigs: Vec<Contig>,
}

impl Reference {
    /// Reads every record of the FASTA file at `path`.
    pub fn load(path: &Path) -> Result<Self, GramepError> {
        let mut contigs = Vec::new();
        for_each_record(path, |id, seq| {
            contigs.push(Contig {
                name: id.to_string(),
                seq: normalise_seq(seq),
            });
            Ok(())
        })?;
        Ok(Self { contigs })
    }

    /// Builds a reference from `(name, sequence)` pairs (sequences are normalised).
    pub fn from_records(records: Vec<(String, Vec<u8>)>) -> Self {
        let contigs = records
            .into_iter()
            .map(|(name, seq)| Contig {
                name,
                seq: normalise_seq(&seq),
            })
            .collect();
        Self { contigs }
    }

    /// The contigs.
    pub fn contigs(&self) -> &[Contig] {
        &self.contigs
    }
}

/// Where a unique reference k-mer lies.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Anchor {
    /// Index of the contig in the reference.
    pub contig: u32,
    /// 0-based start of the k-mer on the contig's forward strand.
    pub pos: u32,
    /// True when the looked-up k-mer is the reverse complement of the reference k-mer.
    pub reverse: bool,
}

/// Source of unique reference anchors for sample k-mers.
pub trait AnchorSource<K>: std::fmt::Debug + Send + Sync {
    /// Anchor of the sample k-mer `kmer` (its own forward value) if its key occurs
    /// exactly once in the reference; `None` otherwise or when the key is not known.
    fn anchor(&self, kmer: K) -> Option<Anchor>;
}

fn kmer_key<K: KmerBits>(kmer: K, k: usize, strand: Strand) -> K {
    match strand {
        Strand::Stranded => kmer,
        Strand::Canonical => kmer.canonical(k),
    }
}

fn lookup_anchor<K: KmerBits>(
    entries: &[(K, u32, u32, bool)],
    kmer: K,
    k: usize,
    strand: Strand,
) -> Option<Anchor> {
    let key = kmer_key(kmer, k, strand);
    let idx = entries.binary_search_by_key(&key, |&(x, _, _, _)| x).ok()?;
    let &(_, contig, pos, key_is_rc) = entries.get(idx)?;
    let f = if key_is_rc { key.revcomp(k) } else { key };
    Some(Anchor {
        contig,
        pos,
        reverse: kmer != f,
    })
}

/// Positions of the reference k-mers that occur exactly once.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RefPositions<K> {
    // (key, contig, pos, key_is_revcomp_of_forward), sorted by key
    entries: Vec<(K, u32, u32, bool)>,
    k: usize,
    strand: Strand,
}

impl<K: KmerBits> RefPositions<K> {
    /// Indexes the unique k-mers of `reference`. `k` must be in `3..=K::MAX_K`.
    pub fn build(reference: &Reference, k: usize, strand: Strand) -> Result<Self, GramepError> {
        if k < 3 || k > K::MAX_K {
            return Err(GramepError::InvalidK { k });
        }
        let mut all: Vec<(K, u32, u32, bool)> = Vec::new();
        for (idx, contig) in reference.contigs().iter().enumerate() {
            let contig_idx = u32::try_from(idx).map_err(|_| {
                GramepError::Internal("reference too large for 32-bit positions".into())
            })?;
            for (start, f) in KmerIter::<K>::new(&contig.seq, k, false) {
                let pos = u32::try_from(start).map_err(|_| {
                    GramepError::Internal("reference too large for 32-bit positions".into())
                })?;
                let key = match strand {
                    Strand::Stranded => f,
                    Strand::Canonical => f.canonical(k),
                };
                all.push((key, contig_idx, pos, key != f));
            }
        }
        all.sort_unstable_by_key(|&(key, _, _, _)| key);
        let mut entries: Vec<(K, u32, u32, bool)> = Vec::new();
        let mut iter = all.into_iter().peekable();
        while let Some(item) = iter.next() {
            let mut duplicate = false;
            while matches!(iter.peek(), Some(next) if next.0 == item.0) {
                iter.next();
                duplicate = true;
            }
            if !duplicate {
                entries.push(item);
            }
        }
        Ok(Self { entries, k, strand })
    }

    /// Anchor of the sample k-mer `kmer` (its own forward value), if its key is unique.
    pub fn get(&self, kmer: K) -> Option<Anchor> {
        lookup_anchor(&self.entries, kmer, self.k, self.strand)
    }

    /// Number of unique k-mers.
    pub fn n_unique(&self) -> usize {
        self.entries.len()
    }

    /// The k-mer size.
    pub fn k(&self) -> usize {
        self.k
    }

    /// The strand mode.
    pub fn strand(&self) -> Strand {
        self.strand
    }
}

/// The full index of unique reference k-mers.
pub type FullIndex<K> = RefPositions<K>;

impl<K: KmerBits> AnchorSource<K> for RefPositions<K> {
    fn anchor(&self, kmer: K) -> Option<Anchor> {
        self.get(kmer)
    }
}

/// Positions of a chosen set of reference k-mers.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OnDemand<K> {
    entries: Vec<(K, u32, u32, bool)>, // unique keys only, sorted, same layout as RefPositions
    k: usize,
    strand: Strand,
    n_stored: usize,
}

impl<K: KmerBits> OnDemand<K> {
    /// Scans `reference` once and records, for the key of every k-mer in `wanted`
    /// (sample k-mers, forward values), whether it occurs exactly once and where.
    pub fn build(
        reference: &Reference,
        k: usize,
        strand: Strand,
        wanted: &[K],
    ) -> Result<Self, GramepError> {
        if k < 3 || k > K::MAX_K {
            return Err(GramepError::InvalidK { k });
        }
        let mut keys: Vec<K> = wanted.iter().map(|&x| kmer_key(x, k, strand)).collect();
        keys.sort_unstable();
        keys.dedup();
        let n_stored = keys.len();
        let mut hits: Vec<(u32, u32, u32, bool)> = vec![(0, 0, 0, false); n_stored];
        for (idx, contig) in reference.contigs().iter().enumerate() {
            let contig_idx = u32::try_from(idx).map_err(|_| {
                GramepError::Internal("reference too large for 32-bit positions".into())
            })?;
            for (start, f) in KmerIter::<K>::new(&contig.seq, k, false) {
                let pos = u32::try_from(start).map_err(|_| {
                    GramepError::Internal("reference too large for 32-bit positions".into())
                })?;
                let key = kmer_key(f, k, strand);
                if let Ok(slot) = keys.binary_search(&key) {
                    if let Some(entry) = hits.get_mut(slot) {
                        entry.0 = entry.0.saturating_add(1);
                        if entry.0 == 1 {
                            entry.1 = contig_idx;
                            entry.2 = pos;
                            entry.3 = key != f;
                        }
                    }
                }
            }
        }
        let entries: Vec<(K, u32, u32, bool)> = keys
            .into_iter()
            .zip(hits)
            .filter_map(|(key, (count, contig, pos, key_is_rc))| {
                (count == 1).then_some((key, contig, pos, key_is_rc))
            })
            .collect();
        Ok(Self {
            entries,
            k,
            strand,
            n_stored,
        })
    }

    /// Number of distinct keys asked for (the memory proxy).
    pub fn n_stored(&self) -> usize {
        self.n_stored
    }
}

impl<K: KmerBits> AnchorSource<K> for OnDemand<K> {
    fn anchor(&self, kmer: K) -> Option<Anchor> {
        lookup_anchor(&self.entries, kmer, self.k, self.strand)
    }
}

#[cfg(test)]
mod tests {
    use std::path::PathBuf;

    use super::*;

    fn data(rel: &str) -> PathBuf {
        PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data")).join(rel)
    }

    fn first_record(rel: &str) -> Vec<u8> {
        let mut first = None;
        for_each_record(data(rel), |_id, seq| {
            if first.is_none() {
                first = Some(seq.to_vec());
            }
            Ok(())
        })
        .unwrap();
        first.unwrap()
    }

    #[test]
    fn syn_snp_distinct() {
        let path = data("syn_snp/reference.fasta");
        let set = RefSet::<u64>::build(&path, 15, Strand::Stranded).unwrap();
        assert_eq!(set.n_distinct(), 3186);
        assert!(set.entries().iter().all(|e| e.1));
    }

    #[test]
    fn syn_multi_distinct_both_modes() {
        let path = data("syn_multi/reference.fasta");
        let stranded = RefSet::<u64>::build(&path, 15, Strand::Stranded).unwrap();
        let canonical = RefSet::<u64>::build(&path, 15, Strand::Canonical).unwrap();
        assert_eq!(stranded.n_distinct(), 3158);
        assert_eq!(canonical.n_distinct(), 3158);
    }

    #[test]
    fn contains_reference_not_substitution() {
        let reference = first_record("syn_snp/reference.fasta");
        let path = data("syn_snp/reference.fasta");
        let set = RefSet::<u64>::build(&path, 15, Strand::Stranded).unwrap();
        assert!(set.contains(u64::pack(&reference[0..15]).unwrap()));
        let mut mutated = reference[3040..3055].to_vec();
        mutated[9] = match mutated[9] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let kmer = u64::pack(&mutated).unwrap();
        assert!(!set.contains(kmer));
    }

    #[test]
    fn multi_record_no_spanning() {
        let reference = first_record("syn_snp/reference.fasta");
        let path = data("syn_multi/reference.fasta");
        let set = RefSet::<u64>::build(&path, 15, Strand::Stranded).unwrap();
        for (start, end) in [(0, 1200), (1200, 2200), (2200, 3200)] {
            let first = u64::pack(&reference[start..start + 15]).unwrap();
            let last = u64::pack(&reference[end - 15..end]).unwrap();
            assert!(set.contains(first));
            assert!(set.contains(last));
        }
        let span_ab = u64::pack(&reference[1193..1208]).unwrap();
        let span_bc = u64::pack(&reference[2193..2208]).unwrap();
        assert!(!set.contains(span_ab));
        assert!(!set.contains(span_bc));
    }

    #[test]
    fn canonical_contains_both_strands() {
        let reference = first_record("syn_snp/reference.fasta");
        let path = data("syn_snp/reference.fasta");
        let set = RefSet::<u64>::build(&path, 15, Strand::Canonical).unwrap();
        let x = u64::pack(&reference[100..115]).unwrap();
        let rc = x.revcomp(15);
        assert!(set.contains(x.canonical(15)));
        assert!(set.contains(rc.canonical(15)));
    }

    #[test]
    fn uniqueness_flag() {
        let seqs: &[&[u8]] = &[b"AAAAAAA", b"ACGTTGCA"];
        let set = RefSet::<u64>::from_sequences(seqs, 3, Strand::Stranded).unwrap();
        assert!(!set.is_unique(u64::pack(b"AAA").unwrap()));
        assert!(set.is_unique(u64::pack(b"ACG").unwrap()));
        let ggg = u64::pack(b"GGG").unwrap();
        assert!(!set.contains(ggg));
        assert!(!set.is_unique(ggg));
    }

    #[test]
    fn invalid_k() {
        let seqs: &[&[u8]] = &[b"ACGT"];
        assert!(matches!(
            RefSet::<u64>::from_sequences(seqs, 2, Strand::Stranded),
            Err(GramepError::InvalidK { k: 2 })
        ));
        assert!(matches!(
            RefSet::<u64>::from_sequences(seqs, 33, Strand::Stranded),
            Err(GramepError::InvalidK { k: 33 })
        ));
        let wide = RefSet::<u128>::from_sequences(seqs, 33, Strand::Stranded).unwrap();
        assert_eq!(wide.n_distinct(), 0);
    }

    #[test]
    fn missing_file_is_io() {
        let path = data("syn_edge/nope.fasta");
        let res = RefSet::<u64>::build(&path, 15, Strand::Stranded);
        assert!(matches!(res, Err(GramepError::Io { .. })));
    }

    #[test]
    fn resolves_every_kmer() {
        let path = data("syn_snp/reference.fasta");
        let reference = Reference::load(&path).unwrap();
        let seq = &reference.contigs()[0].seq;
        for strand in [Strand::Stranded, Strand::Canonical] {
            let pos = RefPositions::<u64>::build(&reference, 15, strand).unwrap();
            assert_eq!(pos.n_unique(), 3186);
            assert_eq!(pos.k(), 15);
            assert_eq!(pos.strand(), strand);
            for (start, x) in KmerIter::<u64>::new(seq, 15, false) {
                assert_eq!(
                    pos.get(x),
                    Some(Anchor {
                        contig: 0,
                        pos: start as u32,
                        reverse: false,
                    })
                );
            }
        }
    }

    #[test]
    fn duplicated_region_is_none() {
        let ref_seq = first_record("syn_snp/reference.fasta");
        let x = &ref_seq[0..500];
        let mut doubled = Vec::with_capacity(1000);
        doubled.extend_from_slice(x);
        doubled.extend_from_slice(x);
        let reference = Reference::from_records(vec![("xx".into(), doubled.clone())]);
        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        for s in 0..=485 {
            let kmer = u64::pack(&doubled[s..s + 15]).unwrap();
            assert_eq!(pos.get(kmer), None);
        }
        let junction = u64::pack(&doubled[490..505]).unwrap();
        assert_eq!(
            pos.get(junction),
            Some(Anchor {
                contig: 0,
                pos: 490,
                reverse: false,
            })
        );
    }

    #[test]
    fn canonical_reverse_flag() {
        let reference = Reference::load(&data("syn_snp/reference.fasta")).unwrap();
        let seq = &reference.contigs()[0].seq;
        let canonical = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();
        for (s, f) in KmerIter::<u64>::new(seq, 15, false) {
            assert_eq!(
                canonical.get(f.revcomp(15)),
                Some(Anchor {
                    contig: 0,
                    pos: s as u32,
                    reverse: true,
                })
            );
            assert_eq!(canonical.get(f).map(|a| a.reverse), Some(false));
        }
        let stranded = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let first = u64::pack(&seq[0..15]).unwrap();
        assert_eq!(stranded.get(first.revcomp(15)), None);
    }

    #[test]
    fn multi_contig_positions() {
        let reference = Reference::load(&data("syn_multi/reference.fasta")).unwrap();
        let contigs = reference.contigs();
        let names: Vec<&str> = contigs.iter().map(|c| c.name.as_str()).collect();
        let lens: Vec<usize> = contigs.iter().map(|c| c.seq.len()).collect();
        assert_eq!(names, ["chrA", "chrB", "chrC"]);
        assert_eq!(lens, [1200, 1000, 1000]);

        let pos = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let chrb_10 = u64::pack(&contigs[1].seq[10..25]).unwrap();
        assert_eq!(
            pos.get(chrb_10),
            Some(Anchor {
                contig: 1,
                pos: 10,
                reverse: false,
            })
        );

        let ref_seq = first_record("syn_snp/reference.fasta");
        let span_ab = u64::pack(&ref_seq[1193..1208]).unwrap();
        let span_bc = u64::pack(&ref_seq[2193..2208]).unwrap();
        assert_eq!(pos.get(span_ab), None);
        assert_eq!(pos.get(span_bc), None);
    }

    #[test]
    fn palindrome_is_forward() {
        let reference = Reference::from_records(vec![("p".into(), b"TTTTTACGTAAAAA".to_vec())]);
        let pos = RefPositions::<u64>::build(&reference, 4, Strand::Canonical).unwrap();
        let acgt = u64::pack(b"ACGT").unwrap();
        assert_eq!(
            pos.get(acgt),
            Some(Anchor {
                contig: 0,
                pos: 5,
                reverse: false,
            })
        );
    }

    #[test]
    fn normalises_sequences() {
        let reference = Reference::from_records(vec![("c".into(), b"acguNn".to_vec())]);
        assert_eq!(reference.contigs()[0].seq, b"ACGTNN");
    }

    #[test]
    fn invalid_k_and_missing_file() {
        let r = Reference::from_records(vec![("c".into(), b"ACGT".to_vec())]);
        assert!(matches!(
            RefPositions::<u64>::build(&r, 2, Strand::Stranded),
            Err(GramepError::InvalidK { k: 2 })
        ));
        assert!(matches!(
            RefPositions::<u64>::build(&r, 33, Strand::Stranded),
            Err(GramepError::InvalidK { k: 33 })
        ));
        let missing = data("syn_edge/nope.fasta");
        let res = Reference::load(&missing);
        assert!(matches!(res, Err(GramepError::Io { .. })));
    }

    #[test]
    fn on_demand_matches_full() {
        let reference = Reference::load(&data("syn_snp/reference.fasta")).unwrap();
        let seq = &reference.contigs()[0].seq;
        let full_stranded = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();
        let full_canonical = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();

        let mut base_wanted: Vec<u64> = Vec::new();
        for (i, (_, f)) in KmerIter::<u64>::new(seq, 15, false).enumerate() {
            if i % 7 == 0 {
                base_wanted.push(f);
            }
            if i % 11 == 0 {
                base_wanted.push(f.revcomp(15));
            }
        }
        let absent_seq = b"ACGT".repeat(20);
        for (_, kmer) in KmerIter::<u64>::new(&absent_seq, 15, false).take(50) {
            assert_eq!(full_stranded.get(kmer), None);
            assert_eq!(full_canonical.get(kmer), None);
            base_wanted.push(kmer);
        }

        for (strand, full) in [
            (Strand::Stranded, &full_stranded),
            (Strand::Canonical, &full_canonical),
        ] {
            let od = OnDemand::<u64>::build(&reference, 15, strand, &base_wanted).unwrap();
            let mut expected_keys: Vec<u64> = base_wanted
                .iter()
                .map(|&x| match strand {
                    Strand::Stranded => x,
                    Strand::Canonical => x.canonical(15),
                })
                .collect();
            expected_keys.sort_unstable();
            expected_keys.dedup();
            assert_eq!(od.n_stored(), expected_keys.len());
            for &x in &base_wanted {
                assert_eq!(od.anchor(x), full.get(x));
            }
        }
    }

    #[test]
    fn on_demand_duplicate_is_none() {
        let ref_seq = first_record("syn_snp/reference.fasta");
        let x = &ref_seq[0..500];
        let mut doubled = Vec::with_capacity(1000);
        doubled.extend_from_slice(x);
        doubled.extend_from_slice(x);
        let reference = Reference::from_records(vec![("xx".into(), doubled.clone())]);
        let k100 = u64::pack(&doubled[100..115]).unwrap();
        let k490 = u64::pack(&doubled[490..505]).unwrap();
        let od = OnDemand::<u64>::build(&reference, 15, Strand::Stranded, &[k100, k490]).unwrap();
        assert_eq!(od.anchor(k100), None);
        assert_eq!(
            od.anchor(k490),
            Some(Anchor {
                contig: 0,
                pos: 490,
                reverse: false,
            })
        );
    }

    #[test]
    fn short_reference_is_rejected() {
        let path = data("syn_edge/short.fasta");
        let err = RefSet::<u64>::build(&path, 15, Strand::Stranded).unwrap_err();
        assert!(matches!(
            err,
            GramepError::SequenceTooShort { ref id, len: 10, k: 15 } if id == "short"
        ));
        let ok = RefSet::<u64>::build(&path, 10, Strand::Stranded).unwrap();
        assert_eq!(ok.n_distinct(), 1);
    }
}
