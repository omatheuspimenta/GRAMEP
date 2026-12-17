//! Minimizer-based assignment of k-mers to bins.

use std::cmp::Reverse;
use std::collections::{BTreeMap, BinaryHeap, VecDeque};
use std::fs::{File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;

use crate::alphabet::encode;
use crate::config::{Ambiguous, Cut, Frequency, Strand};
use crate::count::{sample_kmers, Accumulator, SampleKmers};
use crate::error::GramepError;
use crate::kmer::KmerBits;
use crate::refindex::RefSet;
use crate::select::{choose_threshold, Selection};

/// One step of SplitMix64 from state `x` (a bijection on `u64`).
pub fn splitmix64(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Minimizer length for k-mer size `k`: `min(9, k - 2)`, and 1 for `k < 3`.
pub fn minimizer_len(k: usize) -> usize {
    k.saturating_sub(2).clamp(1, 9)
}

/// Smallest `splitmix64` hash over the m-mers of `kmer` (canonical m-mers when
/// `canonical`), with `m = minimizer_len(k)`.
pub fn minimizer_hash<K: KmerBits>(kmer: K, k: usize, canonical: bool) -> u64 {
    let m = minimizer_len(k);
    if k < m {
        return u64::MAX;
    }
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut best = u64::MAX;
    for i in 0..k {
        let code = kmer.sub(i, 1, k) as u8;
        fwd = fwd.roll(code, m);
        rc = rc.roll_rc(code, m);
        if i + 1 >= m {
            let x = if canonical { fwd.min(rc) } else { fwd };
            best = best.min(splitmix64(x));
        }
    }
    best
}

/// Bin of `kmer` among `p` bins: `minimizer_hash % p` (`p == 0` is treated as 1).
pub fn bin_of<K: KmerBits>(kmer: K, k: usize, canonical: bool, p: usize) -> usize {
    let hash = minimizer_hash(kmer, k, canonical);
    (hash % p.max(1) as u64) as usize
}

static SPILL_COUNTER: AtomicU64 = AtomicU64::new(0);

#[derive(Debug)]
struct Spill {
    dir: PathBuf,
    writers: Vec<Option<BufWriter<File>>>,
    skm_bytes: Vec<u64>,
    cnt_bytes: Vec<u64>,
}

fn skm_path(dir: &Path, bin: usize) -> PathBuf {
    dir.join(format!("bin-{bin:04}.skm"))
}

fn cnt_path(dir: &Path, bin: usize) -> PathBuf {
    dir.join(format!("bin-{bin:04}.cnt"))
}

fn cnt_tmp_path(dir: &Path, bin: usize) -> PathBuf {
    dir.join(format!("bin-{bin:04}.cnt.tmp"))
}

fn io_err(path: &Path, source: std::io::Error) -> GramepError {
    GramepError::Io {
        path: path.to_path_buf(),
        source,
    }
}

fn read_exact_or_eof<R: Read>(
    r: &mut R,
    buf: &mut [u8],
    path: &Path,
    msg: &str,
) -> Result<bool, GramepError> {
    let mut read = 0usize;
    while let Some(dst) = buf.get_mut(read..) {
        if dst.is_empty() {
            break;
        }
        match r.read(dst) {
            Ok(0) => {
                if read == 0 {
                    return Ok(false);
                }
                return Err(io_err(
                    path,
                    std::io::Error::new(std::io::ErrorKind::UnexpectedEof, msg),
                ));
            }
            Ok(n) => read += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(io_err(path, e)),
        }
    }
    Ok(true)
}

fn write_counts<K: KmerBits>(path: &Path, entries: &[(K, u32, u64)]) -> Result<u64, GramepError> {
    let file = File::create(path).map_err(|e| io_err(path, e))?;
    let mut writer = BufWriter::new(file);
    let mut written: u64 = 0;
    for &(kmer, prevalence, total) in entries {
        let bytes = kmer.to_u128().to_le_bytes();
        let kmer_bytes = bytes
            .get(..K::BYTES)
            .ok_or_else(|| GramepError::Internal("invalid k-mer byte width".into()))?;
        writer.write_all(kmer_bytes).map_err(|e| io_err(path, e))?;
        writer
            .write_all(&prevalence.to_le_bytes())
            .map_err(|e| io_err(path, e))?;
        writer
            .write_all(&total.to_le_bytes())
            .map_err(|e| io_err(path, e))?;
        written = written.saturating_add((K::BYTES + 12) as u64);
    }
    writer.flush().map_err(|e| io_err(path, e))?;
    Ok(written)
}

struct CountsReader<K> {
    path: PathBuf,
    reader: Option<BufReader<File>>,
    _marker: std::marker::PhantomData<K>,
}

impl<K: KmerBits> CountsReader<K> {
    fn open(path: &Path) -> Result<Self, GramepError> {
        match File::open(path) {
            Ok(file) => Ok(Self {
                path: path.to_path_buf(),
                reader: Some(BufReader::new(file)),
                _marker: std::marker::PhantomData,
            }),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Self {
                path: path.to_path_buf(),
                reader: None,
                _marker: std::marker::PhantomData,
            }),
            Err(e) => Err(io_err(path, e)),
        }
    }

    fn next_entry(&mut self) -> Result<Option<(K, u32, u64)>, GramepError> {
        let Some(reader) = self.reader.as_mut() else {
            return Ok(None);
        };
        let entry_len = K::BYTES + 12;
        let mut buf = [0u8; 28];
        let Some(entry_buf) = buf.get_mut(..entry_len) else {
            return Err(GramepError::Internal("unsupported k-mer byte width".into()));
        };
        if !read_exact_or_eof(reader, entry_buf, &self.path, "truncated counts entry")? {
            return Ok(None);
        }

        let mut kmer_bytes = [0u8; 16];
        let (Some(k_src), Some(k_dst)) =
            (entry_buf.get(..K::BYTES), kmer_bytes.get_mut(..K::BYTES))
        else {
            return Err(GramepError::Internal("invalid k-mer slice".into()));
        };
        k_dst.copy_from_slice(k_src);
        let kmer = K::from_u128(u128::from_le_bytes(kmer_bytes));

        let Some(prev_bytes) = entry_buf.get(K::BYTES..K::BYTES + 4) else {
            return Err(GramepError::Internal("invalid prevalence slice".into()));
        };
        let prev_arr: [u8; 4] = prev_bytes
            .try_into()
            .map_err(|_| GramepError::Internal("invalid prevalence width".into()))?;
        let prevalence = u32::from_le_bytes(prev_arr);

        let Some(tot_bytes) = entry_buf.get(K::BYTES + 4..K::BYTES + 12) else {
            return Err(GramepError::Internal("invalid total slice".into()));
        };
        let tot_arr: [u8; 8] = tot_bytes
            .try_into()
            .map_err(|_| GramepError::Internal("invalid total width".into()))?;
        let total = u64::from_le_bytes(tot_arr);

        Ok(Some((kmer, prevalence, total)))
    }
}

fn read_skm_record<R: Read>(
    r: &mut R,
    path: &Path,
) -> Result<Option<(u32, SuperKmer)>, GramepError> {
    let mut sample_buf = [0u8; 4];
    if !read_exact_or_eof(r, &mut sample_buf, path, "truncated sample id")? {
        return Ok(None);
    }
    let sample = u32::from_le_bytes(sample_buf);
    match SuperKmer::read_from(r).map_err(|e| io_err(path, e))? {
        Some(sk) => Ok(Some((sample, sk))),
        None => Err(io_err(
            path,
            std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "truncated super-k-mer record",
            ),
        )),
    }
}

fn flush_sample<K: KmerBits>(acc: &mut Accumulator<K>, raw: &mut Vec<K>) {
    raw.sort_unstable();
    let mut kmers: Vec<(K, u32)> = Vec::new();
    for kmer in raw.drain(..) {
        match kmers.last_mut() {
            Some(last) if last.0 == kmer => {
                last.1 = last.1.saturating_add(1);
            }
            _ => kmers.push((kmer, 1)),
        }
    }
    acc.add_sample(&SampleKmers {
        kmers,
        skipped_windows: 0,
        dropped_records: 0,
    });
}

fn merge_bin<K: KmerBits>(
    cnt_file: &Path,
    skm_file: &Path,
    tmp_file: &Path,
    k: usize,
    canonical: bool,
) -> Result<u64, GramepError> {
    let mut reader = CountsReader::<K>::open(cnt_file)?;
    let mut entries = Vec::new();
    while let Some(entry) = reader.next_entry()? {
        entries.push(entry);
    }
    let mut acc = Accumulator::from_sorted_entries(entries);

    let file = File::open(skm_file).map_err(|e| io_err(skm_file, e))?;
    let mut skm_reader = BufReader::new(file);
    let mut current_sample: Option<u32> = None;
    let mut raw: Vec<K> = Vec::new();

    while let Some((sample, sk)) = read_skm_record(&mut skm_reader, skm_file)? {
        if current_sample.is_some_and(|cur| cur != sample) {
            flush_sample(&mut acc, &mut raw);
        }
        current_sample = Some(sample);
        raw.extend(sk.kmers::<K>(k, canonical));
    }
    if current_sample.is_some() {
        flush_sample(&mut acc, &mut raw);
    }

    let merged = acc.into_entries();
    write_counts(tmp_file, &merged)
}

/// K-mer counts split into bins by minimizer.
#[derive(Debug)]
pub struct PartitionedAccumulator<K> {
    k: usize,
    strand: Strand,
    ambiguous: Ambiguous,
    memory_budget: u64,
    tmpdir: PathBuf,
    bins: Vec<Accumulator<K>>,
    n_samples: u64,
    skipped_windows: u64,
    dropped_records: u64,
    spill: Option<Spill>,
    peak_tmp_bytes: u64,
}

impl<K> Drop for PartitionedAccumulator<K> {
    fn drop(&mut self) {
        if let Some(mut spill) = self.spill.take() {
            spill.writers.clear();
            let _ = std::fs::remove_dir_all(&spill.dir);
        }
    }
}

impl<K: KmerBits> PartitionedAccumulator<K> {
    /// Creates a partitioned accumulator with `p.max(1)` empty bins.
    pub fn new(
        p: usize,
        memory_budget: u64,
        tmpdir: &Path,
        k: usize,
        strand: Strand,
        ambiguous: Ambiguous,
    ) -> Self {
        let n_bins = p.max(1);
        let bins = (0..n_bins).map(|_| Accumulator::new()).collect();
        Self {
            k,
            strand,
            ambiguous,
            memory_budget,
            tmpdir: tmpdir.to_path_buf(),
            bins,
            n_samples: 0,
            skipped_windows: 0,
            dropped_records: 0,
            spill: None,
            peak_tmp_bytes: 0,
        }
    }

    fn estimated_bytes(&self) -> u64 {
        let mut distinct: u64 = 0;
        for bin in &self.bins {
            distinct = distinct.saturating_add(bin.entries().len() as u64);
        }
        distinct.saturating_mul(std::mem::size_of::<(K, u32, u64)>() as u64)
    }

    fn update_peak(&mut self) {
        if let Some(spill) = &self.spill {
            let skm_total: u64 = spill
                .skm_bytes
                .iter()
                .copied()
                .fold(0u64, u64::saturating_add);
            let cnt_total: u64 = spill
                .cnt_bytes
                .iter()
                .copied()
                .fold(0u64, u64::saturating_add);
            self.peak_tmp_bytes = self.peak_tmp_bytes.max(skm_total.saturating_add(cnt_total));
        }
    }

    fn spill_bins(&mut self) -> Result<(), GramepError> {
        let id = SPILL_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = self
            .tmpdir
            .join(format!("gramep-spill-{}-{id}", std::process::id()));
        std::fs::create_dir(&dir).map_err(|e| io_err(&dir, e))?;

        let n_bins = self.bins.len();
        self.spill = Some(Spill {
            dir: dir.clone(),
            writers: (0..n_bins).map(|_| None).collect(),
            skm_bytes: vec![0; n_bins],
            cnt_bytes: vec![0; n_bins],
        });

        for (b, bin) in self.bins.iter_mut().enumerate() {
            if bin.entries().is_empty() {
                continue;
            }
            let entries = std::mem::take(bin).into_entries();
            let path = cnt_path(&dir, b);
            let bytes = write_counts(&path, &entries)?;
            if let Some(slot) = self.spill.as_mut().and_then(|s| s.cnt_bytes.get_mut(b)) {
                *slot = bytes;
            }
        }
        self.update_peak();
        Ok(())
    }

    fn add_sample_spilled(&mut self, seqs: &[&[u8]]) -> Result<(), GramepError> {
        let n_bins = self.bins.len();
        let k = self.k;
        let canonical = self.strand == Strand::Canonical;
        let ambiguous = self.ambiguous;
        let sample = self.n_samples.min(u64::from(u32::MAX)) as u32;
        let mut skipped: u64 = 0;
        let mut dropped: u64 = 0;

        let Some(spill) = self.spill.as_mut() else {
            return Err(GramepError::Internal("missing spill state".into()));
        };

        for &seq in seqs {
            if ambiguous == Ambiguous::DropSequence && seq.iter().any(|&b| encode(b).is_none()) {
                dropped = dropped.saturating_add(1);
                continue;
            }
            let mut yielded: u64 = 0;
            for (hash, sk) in superkmers::<K>(seq, k, canonical) {
                let b = (hash % n_bins as u64) as usize;
                let Some(slot) = spill.writers.get_mut(b) else {
                    return Err(GramepError::Internal(format!("invalid bin index {b}")));
                };
                let writer = match slot.as_mut() {
                    Some(w) => w,
                    None => {
                        let path = skm_path(&spill.dir, b);
                        let file = OpenOptions::new()
                            .create(true)
                            .append(true)
                            .open(&path)
                            .map_err(|e| io_err(&path, e))?;
                        slot.insert(BufWriter::new(file))
                    }
                };
                writer
                    .write_all(&sample.to_le_bytes())
                    .map_err(|e| io_err(&skm_path(&spill.dir, b), e))?;
                sk.write_to(writer)
                    .map_err(|e| io_err(&skm_path(&spill.dir, b), e))?;
                if let Some(bytes) = spill.skm_bytes.get_mut(b) {
                    *bytes = bytes.saturating_add(4 + sk.stored_bytes() as u64);
                }
                let n_kmers = (sk.n_bases as usize).saturating_sub(k).saturating_add(1) as u64;
                yielded = yielded.saturating_add(n_kmers);
            }
            let windows = if seq.len() >= k {
                seq.len().saturating_sub(k).saturating_add(1) as u64
            } else {
                0
            };
            skipped = skipped.saturating_add(windows.saturating_sub(yielded));
        }

        self.n_samples = self.n_samples.saturating_add(1);
        self.skipped_windows = self.skipped_windows.saturating_add(skipped);
        self.dropped_records = self.dropped_records.saturating_add(dropped);
        self.update_peak();
        Ok(())
    }

    /// Counts k-mers of one sample made of `seqs` and merges them into the bins.
    pub fn add_sample(&mut self, seqs: &[&[u8]]) -> Result<(), GramepError> {
        if self.spill.is_some() {
            return self.add_sample_spilled(seqs);
        }
        let s = sample_kmers::<K>(seqs, self.k, self.strand, self.ambiguous);
        let n_bins = self.bins.len();
        let canonical = self.strand == Strand::Canonical;
        let mut per_bin: Vec<Vec<(K, u32)>> = vec![Vec::new(); n_bins];
        if n_bins == 1 {
            if let Some(bucket) = per_bin.get_mut(0) {
                *bucket = s.kmers;
            }
        } else {
            for (kmer, count) in s.kmers {
                let b = bin_of(kmer, self.k, canonical, n_bins);
                if let Some(bucket) = per_bin.get_mut(b) {
                    bucket.push((kmer, count));
                }
            }
        }
        for (bin, kmers) in self.bins.iter_mut().zip(per_bin) {
            if kmers.is_empty() {
                continue;
            }
            bin.add_sample(&SampleKmers {
                kmers,
                skipped_windows: 0,
                dropped_records: 0,
            });
        }
        self.n_samples = self.n_samples.saturating_add(1);
        self.skipped_windows = self.skipped_windows.saturating_add(s.skipped_windows);
        self.dropped_records = self.dropped_records.saturating_add(s.dropped_records);
        if self.estimated_bytes() > self.memory_budget {
            self.spill_bins()?;
        }
        Ok(())
    }

    /// Merges any spilled super-k-mer files into each bin's counts file.
    pub fn finish(&mut self) -> Result<(), GramepError> {
        let Some(spill) = self.spill.as_mut() else {
            return Ok(());
        };
        if spill.skm_bytes.iter().all(|&n| n == 0) {
            return Ok(());
        }
        for (b, slot) in spill.writers.iter_mut().enumerate() {
            if let Some(mut writer) = slot.take() {
                writer
                    .flush()
                    .map_err(|e| io_err(&skm_path(&spill.dir, b), e))?;
            }
        }

        let dir = spill.dir.clone();
        let skm_bytes = spill.skm_bytes.clone();
        let cnt_bytes = spill.cnt_bytes.clone();
        let k = self.k;
        let canonical = self.strand == Strand::Canonical;
        let n_bins = self.bins.len();

        let new_cnt_bytes: Vec<u64> = (0..n_bins)
            .into_par_iter()
            .map(|b| {
                let skm_size = skm_bytes.get(b).copied().unwrap_or(0);
                let old_cnt_size = cnt_bytes.get(b).copied().unwrap_or(0);
                if skm_size == 0 {
                    return Ok(old_cnt_size);
                }
                merge_bin::<K>(
                    &cnt_path(&dir, b),
                    &skm_path(&dir, b),
                    &cnt_tmp_path(&dir, b),
                    k,
                    canonical,
                )
            })
            .collect::<Result<Vec<u64>, _>>()?;

        let skm_total: u64 = skm_bytes.iter().copied().fold(0u64, u64::saturating_add);
        let cnt_total: u64 = cnt_bytes.iter().copied().fold(0u64, u64::saturating_add);
        let tmp_total: u64 = skm_bytes
            .iter()
            .zip(&new_cnt_bytes)
            .filter(|&(&s, _)| s > 0)
            .map(|(_, &sz)| sz)
            .fold(0u64, u64::saturating_add);
        let peak = skm_total
            .saturating_add(cnt_total)
            .saturating_add(tmp_total);
        self.peak_tmp_bytes = self.peak_tmp_bytes.max(peak);

        for (b, &skm_size) in skm_bytes.iter().enumerate() {
            if skm_size == 0 {
                continue;
            }
            let tmp = cnt_tmp_path(&dir, b);
            let cnt = cnt_path(&dir, b);
            let skm = skm_path(&dir, b);
            std::fs::rename(&tmp, &cnt).map_err(|e| io_err(&tmp, e))?;
            std::fs::remove_file(&skm).map_err(|e| io_err(&skm, e))?;
        }

        if let Some(spill) = self.spill.as_mut() {
            spill.cnt_bytes = new_cnt_bytes;
            spill.skm_bytes.fill(0);
        }
        Ok(())
    }

    /// Number of bins.
    pub fn n_bins(&self) -> usize {
        self.bins.len()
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

    /// Configured memory budget in bytes.
    pub fn memory_budget(&self) -> u64 {
        self.memory_budget
    }

    /// Directory reserved for spilling bins to disk.
    pub fn tmpdir(&self) -> &Path {
        &self.tmpdir
    }

    /// K-mer length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Strand treatment for k-mers.
    pub fn strand(&self) -> Strand {
        self.strand
    }

    /// Peak temporary disk usage in bytes observed across spilled files.
    pub fn peak_tmp_bytes(&self) -> u64 {
        self.peak_tmp_bytes
    }

    /// Whether bins have been spilled to disk.
    pub fn is_spilled(&self) -> bool {
        self.spill.is_some()
    }

    /// Total number of distinct k-mers across all bins.
    pub fn n_distinct(&mut self) -> Result<u64, GramepError> {
        self.finish()?;
        if let Some(spill) = &self.spill {
            let entry_bytes = (K::BYTES + 12) as u64;
            let total = spill
                .cnt_bytes
                .iter()
                .map(|&bytes| bytes / entry_bytes)
                .fold(0u64, u64::saturating_add);
            return Ok(total);
        }
        let mut total: u64 = 0;
        for bin in &self.bins {
            total = total.saturating_add(bin.entries().len() as u64);
        }
        Ok(total)
    }

    /// `(count value, number of k-mers)` summed across all bins, highest value first.
    pub fn histogram(&mut self, frequency: Frequency) -> Result<Vec<(u64, u64)>, GramepError> {
        self.finish()?;
        let mut counts: BTreeMap<u64, u64> = BTreeMap::new();
        if let Some(spill) = &self.spill {
            for b in 0..self.bins.len() {
                if spill.cnt_bytes.get(b).copied().unwrap_or(0) == 0 {
                    continue;
                }
                let mut reader = CountsReader::<K>::open(&cnt_path(&spill.dir, b))?;
                while let Some((_, prevalence, total)) = reader.next_entry()? {
                    let value = match frequency {
                        Frequency::Prevalence => u64::from(prevalence),
                        Frequency::Total => total,
                    };
                    let entry = counts.entry(value).or_insert(0);
                    *entry = entry.saturating_add(1);
                }
            }
            return Ok(counts.into_iter().rev().collect());
        }
        for bin in &self.bins {
            for (value, n_kmers) in bin.histogram(frequency) {
                let entry = counts.entry(value).or_insert(0);
                *entry = entry.saturating_add(n_kmers);
            }
        }
        Ok(counts.into_iter().rev().collect())
    }

    /// Visits every `(kmer, prevalence, total)` across all bins in ascending k-mer order.
    pub fn for_each_entry<F>(&mut self, mut f: F) -> Result<(), GramepError>
    where
        F: FnMut(K, u32, u64) -> Result<(), GramepError>,
    {
        self.finish()?;
        if let Some(spill) = &self.spill {
            let mut readers: Vec<CountsReader<K>> = Vec::with_capacity(self.bins.len());
            let mut heap: BinaryHeap<Reverse<(K, usize, u32, u64)>> = BinaryHeap::new();
            for b in 0..self.bins.len() {
                let mut reader = CountsReader::<K>::open(&cnt_path(&spill.dir, b))?;
                if let Some((kmer, prevalence, total)) = reader.next_entry()? {
                    heap.push(Reverse((kmer, b, prevalence, total)));
                }
                readers.push(reader);
            }
            while let Some(Reverse((kmer, bin_idx, prevalence, total))) = heap.pop() {
                if let Some(reader) = readers.get_mut(bin_idx) {
                    if let Some((next_kmer, next_prev, next_tot)) = reader.next_entry()? {
                        heap.push(Reverse((next_kmer, bin_idx, next_prev, next_tot)));
                    }
                }
                f(kmer, prevalence, total)?;
            }
            return Ok(());
        }
        let mut slices: Vec<&[(K, u32, u64)]> =
            self.bins.iter().map(Accumulator::entries).collect();
        let mut heap: BinaryHeap<Reverse<(K, usize)>> = BinaryHeap::new();
        for (bin_idx, entries) in slices.iter().enumerate() {
            if let Some(&(kmer, _, _)) = entries.first() {
                heap.push(Reverse((kmer, bin_idx)));
            }
        }
        while let Some(Reverse((_, bin_idx))) = heap.pop() {
            let Some(entries) = slices.get_mut(bin_idx) else {
                continue;
            };
            let Some((&(kmer, prevalence, total), rest)) = entries.split_first() else {
                continue;
            };
            *entries = rest;
            if let Some(&(next_kmer, _, _)) = rest.first() {
                heap.push(Reverse((next_kmer, bin_idx)));
            }
            f(kmer, prevalence, total)?;
        }
        Ok(())
    }

    /// Selects informative and exclusive k-mers across all bins against `refset`.
    pub fn select(
        &mut self,
        refset: &RefSet<K>,
        frequency: Frequency,
        cut: Cut,
    ) -> Result<Selection<K>, GramepError> {
        self.finish()?;
        let threshold = choose_threshold(
            &self.histogram(frequency)?,
            self.n_samples(),
            frequency,
            cut,
        )?;
        let mut n_informative: u64 = 0;
        let mut exclusive: Vec<(K, u64)> = Vec::new();
        let mut shared_informative: u64 = 0;

        self.for_each_entry(|kmer, prevalence, total| {
            let count = match frequency {
                Frequency::Prevalence => u64::from(prevalence),
                Frequency::Total => total,
            };
            if count < threshold.value {
                return Ok(());
            }
            n_informative = n_informative.saturating_add(1);
            if refset.contains(kmer) {
                shared_informative = shared_informative.saturating_add(1);
            } else {
                exclusive.push((kmer, count));
            }
            Ok(())
        })?;

        Ok(Selection {
            threshold,
            n_informative,
            exclusive,
            shared_informative,
        })
    }
}

/// A maximal run of consecutive k-mers of one record that share a minimizer, stored as
/// 2-bit packed bases.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SuperKmer {
    /// Number of bases (number of k-mers + k - 1).
    pub n_bases: u32,
    /// Bases, 4 per byte, first base in the most significant bits of byte 0.
    pub packed: Vec<u8>,
}

impl SuperKmer {
    /// Packs `bases` (every byte must encode; returns `None` otherwise or when there are
    /// more than `u32::MAX` bases).
    pub fn from_bases(bases: &[u8]) -> Option<Self> {
        let n_bases = u32::try_from(bases.len()).ok()?;
        let mut packed = Vec::with_capacity(bases.len().div_ceil(4));
        for chunk in bases.chunks(4) {
            let mut byte = 0u8;
            for (j, &b) in chunk.iter().enumerate() {
                let code = encode(b)?;
                byte |= code << (6 - 2 * j);
            }
            packed.push(byte);
        }
        Some(Self { n_bases, packed })
    }

    /// Bytes used when stored: 4 + packed length.
    pub fn stored_bytes(&self) -> usize {
        4 + self.packed.len()
    }

    /// Base code (0..=3) at position `i`, or `None` past the end.
    pub fn code(&self, i: usize) -> Option<u8> {
        if i >= self.n_bases as usize {
            return None;
        }
        let byte = *self.packed.get(i / 4)?;
        let shift = 6 - 2 * (i % 4);
        Some((byte >> shift) & 3)
    }

    /// Its k-mers in order (canonical values when `canonical`).
    pub fn kmers<K: KmerBits>(&self, k: usize, canonical: bool) -> Vec<K> {
        let n = self.n_bases as usize;
        if k == 0 || k > K::MAX_K || n < k {
            return Vec::new();
        }
        let mut out = Vec::with_capacity(n - k + 1);
        let mut x = K::ZERO;
        for i in 0..n {
            let Some(code) = self.code(i) else {
                break;
            };
            x = x.roll(code, k);
            if i + 1 >= k {
                out.push(if canonical { x.canonical(k) } else { x });
            }
        }
        out
    }

    /// Writes `n_bases` (u32 little-endian) then the packed bytes.
    pub fn write_to<W: std::io::Write>(&self, w: &mut W) -> std::io::Result<()> {
        w.write_all(&self.n_bases.to_le_bytes())?;
        w.write_all(&self.packed)
    }

    /// Reads one super-k-mer; `Ok(None)` at a clean end of stream (no byte left),
    /// `Err` with kind `UnexpectedEof` when the stream ends inside a record.
    pub fn read_from<R: std::io::Read>(r: &mut R) -> std::io::Result<Option<Self>> {
        let mut len_buf = [0u8; 4];
        let mut read = 0;
        while let Some(dst) = len_buf.get_mut(read..) {
            if dst.is_empty() {
                break;
            }
            match r.read(dst) {
                Ok(0) => {
                    if read == 0 {
                        return Ok(None);
                    }
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::UnexpectedEof,
                        "truncated super-k-mer length",
                    ));
                }
                Ok(n) => read += n,
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
        let n_bases = u32::from_le_bytes(len_buf);
        let n_bytes = (n_bases as usize).div_ceil(4);
        let mut packed = vec![0u8; n_bytes];
        r.read_exact(&mut packed)?;
        Ok(Some(Self { n_bases, packed }))
    }
}

/// Super-k-mers of one record with their minimizer hash, in record order.
pub fn superkmers<K: KmerBits>(seq: &[u8], k: usize, canonical: bool) -> Vec<(u64, SuperKmer)> {
    if k == 0 || k > K::MAX_K {
        return Vec::new();
    }
    let m = minimizer_len(k);
    let mut out = Vec::new();
    let mut current: Option<(usize, usize, u64)> = None;
    let push_run = |out: &mut Vec<(u64, SuperKmer)>, first: usize, last: usize, hash: u64| {
        if let Some(sk) = seq.get(first..last + k).and_then(SuperKmer::from_bases) {
            out.push((hash, sk));
        }
    };

    let mut deque: VecDeque<(usize, u64)> = VecDeque::new();
    let mut valid: usize = 0;
    let mut fwd: u64 = 0;
    let mut rc: u64 = 0;

    for (i, &byte) in seq.iter().enumerate() {
        let Some(code) = encode(byte) else {
            valid = 0;
            deque.clear();
            continue;
        };
        fwd = fwd.roll(code, m);
        rc = rc.roll_rc(code, m);
        valid += 1;

        if valid >= m {
            let m_start = i + 1 - m;
            let x = if canonical { fwd.min(rc) } else { fwd };
            let h = splitmix64(x);
            while deque.back().is_some_and(|&(_, back_h)| back_h >= h) {
                deque.pop_back();
            }
            deque.push_back((m_start, h));
        }

        if valid >= k {
            let start = i + 1 - k;
            while deque.front().is_some_and(|&(pos, _)| pos < start) {
                deque.pop_front();
            }
            let hash = deque.front().map_or(u64::MAX, |&(_, h)| h);
            match current {
                Some((first, last, cur_hash)) if start == last + 1 && hash == cur_hash => {
                    current = Some((first, start, cur_hash));
                }
                Some((first, last, cur_hash)) => {
                    push_run(&mut out, first, last, cur_hash);
                    current = Some((start, start, hash));
                }
                None => {
                    current = Some((start, start, hash));
                }
            }
        }
    }

    if let Some((first, last, cur_hash)) = current {
        push_run(&mut out, first, last, cur_hash);
    }

    out
}

#[cfg(test)]
mod tests {
    use std::collections::HashMap;

    use proptest::prelude::*;

    use crate::fasta::for_each_record;
    use crate::kmer::KmerIter;

    use super::*;

    const REF_PATH: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/data/syn_snp/reference.fasta"
    );
    const VARIANT_PATH: &str = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/data/syn_snp/variant.fasta"
    );

    fn ref_seq() -> Vec<u8> {
        let mut seq = Vec::new();
        for_each_record(REF_PATH, |_, s| {
            seq = s.to_vec();
            Ok(())
        })
        .unwrap();
        seq
    }

    fn naive_hash(kmer: &str, canonical: bool) -> u64 {
        let m = minimizer_len(kmer.len());
        kmer.as_bytes()
            .windows(m)
            .map(|w| {
                let x = u64::pack(w).unwrap();
                let x = if canonical { x.canonical(m) } else { x };
                splitmix64(x)
            })
            .min()
            .unwrap_or(u64::MAX)
    }

    #[test]
    fn splitmix64_first_output() {
        assert_eq!(splitmix64(0), 0xE220_A839_7B1D_CDAF);
    }

    #[test]
    fn minimizer_len_values() {
        assert_eq!(minimizer_len(3), 1);
        assert_eq!(minimizer_len(10), 8);
        assert_eq!(minimizer_len(11), 9);
        assert_eq!(minimizer_len(15), 9);
        assert_eq!(minimizer_len(31), 9);
        assert_eq!(minimizer_len(64), 9);
    }

    #[test]
    fn matches_naive() {
        let seq = ref_seq();
        for (_, x) in KmerIter::<u64>::new(&seq, 15, false) {
            let s = x.unpack(15);
            for c in [false, true] {
                assert_eq!(minimizer_hash(x, 15, c), naive_hash(&s, c));
            }
        }
        for (_, x) in KmerIter::<u128>::new(&seq, 40, false) {
            let s = x.unpack(40);
            for c in [false, true] {
                assert_eq!(minimizer_hash(x, 40, c), naive_hash(&s, c));
            }
        }
    }

    #[test]
    fn equal_values_same_bin() {
        let mut seen: HashMap<u64, usize> = HashMap::new();
        for_each_record(VARIANT_PATH, |_, seq| {
            for (_, x) in KmerIter::<u64>::new(seq, 15, false) {
                let bin = bin_of(x, 15, false, 16);
                if let Some(&prev) = seen.get(&x) {
                    assert_eq!(prev, bin);
                } else {
                    seen.insert(x, bin);
                }
            }
            Ok(())
        })
        .unwrap();
        assert!(!seen.is_empty());
    }

    #[test]
    fn canonical_revcomp_same_bin() {
        let seq = ref_seq();
        for (_, x) in KmerIter::<u64>::new(&seq, 15, false) {
            let rc = x.revcomp(15);
            assert_eq!(bin_of(x, 15, true, 16), bin_of(rc, 15, true, 16));
        }
        for (_, x) in KmerIter::<u128>::new(&seq, 40, false) {
            let rc = x.revcomp(40);
            assert_eq!(bin_of(x, 40, true, 64), bin_of(rc, 40, true, 64));
        }
    }

    #[test]
    fn ref_bins_balanced() {
        let seq = ref_seq();
        let mut counts = [0usize; 16];
        let mut total = 0usize;
        for (_, x) in KmerIter::<u64>::new(&seq, 15, false) {
            counts[bin_of(x, 15, false, 16)] += 1;
            total += 1;
        }
        assert_eq!(total, 3186);
        for &count in &counts {
            assert!(count >= 1);
            assert!(count * 4 <= 3186);
        }
    }

    #[test]
    fn single_bin() {
        let seq = ref_seq();
        let (_, x) = KmerIter::<u64>::new(&seq, 15, false).next().unwrap();
        assert_eq!(bin_of(x, 15, false, 1), 0);
        assert_eq!(bin_of(x, 15, false, 0), 0);
    }

    const CASES: [(&str, Strand); 4] = [
        ("syn_snp", Strand::Stranded),
        ("syn_multi", Strand::Stranded),
        ("syn_multi", Strand::Canonical),
        ("syn_indel", Strand::Stranded),
    ];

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

    fn samples_of(case: &str) -> Vec<Vec<Vec<u8>>> {
        match case {
            "syn_snp" | "syn_indel" => records(&data(&format!("{case}/variant.fasta")))
                .into_iter()
                .map(|r| vec![r])
                .collect(),
            "syn_multi" => {
                let mut paths: Vec<PathBuf> = std::fs::read_dir(data("syn_multi/samples"))
                    .unwrap()
                    .map(|entry| entry.unwrap().path())
                    .filter(|path| path.is_file())
                    .collect();
                paths.sort();
                paths.into_iter().map(|p| records(&p)).collect()
            }
            other => panic!("unknown case: {other}"),
        }
    }

    fn reference_of(case: &str) -> PathBuf {
        data(&format!("{case}/reference.fasta"))
    }

    fn single(case: &str, strand: Strand) -> Accumulator<u64> {
        let mut acc = Accumulator::new();
        for sample in samples_of(case) {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            let sk = sample_kmers::<u64>(&slices, 15, strand, Ambiguous::SkipKmer);
            acc.add_sample(&sk);
        }
        acc
    }

    fn partitioned(case: &str, strand: Strand, p: usize) -> PartitionedAccumulator<u64> {
        let mut acc = PartitionedAccumulator::new(
            p,
            u64::MAX,
            &std::env::temp_dir(),
            15,
            strand,
            Ambiguous::SkipKmer,
        );
        for sample in samples_of(case) {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            acc.add_sample(&slices).unwrap();
        }
        acc
    }

    fn entries_of(acc: &mut PartitionedAccumulator<u64>) -> Vec<(u64, u32, u64)> {
        let mut out = Vec::new();
        acc.for_each_entry(|kmer, prev, tot| {
            out.push((kmer, prev, tot));
            Ok(())
        })
        .unwrap();
        out
    }

    #[test]
    fn partition_count_invariant() {
        for (case, strand) in CASES {
            let refset = RefSet::<u64>::build(&reference_of(case), 15, strand).unwrap();
            let mut base = partitioned(case, strand, 1);
            let base_prev = base.histogram(Frequency::Prevalence).unwrap();
            let base_tot = base.histogram(Frequency::Total).unwrap();
            let base_sel = base
                .select(&refset, Frequency::Prevalence, Cut::Classical)
                .unwrap();

            for p in [1, 2, 16, 64] {
                let mut acc = partitioned(case, strand, p);
                assert_eq!(acc.histogram(Frequency::Prevalence).unwrap(), base_prev);
                assert_eq!(acc.histogram(Frequency::Total).unwrap(), base_tot);
                let sel = acc
                    .select(&refset, Frequency::Prevalence, Cut::Classical)
                    .unwrap();
                assert_eq!(sel.threshold.value, base_sel.threshold.value);
                assert_eq!(sel.n_informative, base_sel.n_informative);
                assert_eq!(sel.shared_informative, base_sel.shared_informative);
                assert_eq!(sel.exclusive, base_sel.exclusive);
            }
        }
    }

    #[test]
    fn matches_single_accumulator() {
        for (case, strand) in CASES {
            let refset = RefSet::<u64>::build(&reference_of(case), 15, strand).unwrap();
            let s_acc = single(case, strand);
            let mut p_acc = partitioned(case, strand, 16);

            assert_eq!(entries_of(&mut p_acc), s_acc.entries());
            assert_eq!(
                p_acc.histogram(Frequency::Prevalence).unwrap(),
                s_acc.histogram(Frequency::Prevalence)
            );
            assert_eq!(
                p_acc.histogram(Frequency::Total).unwrap(),
                s_acc.histogram(Frequency::Total)
            );

            for cut in [Cut::Classical, Cut::Multilevel] {
                let s_sel =
                    crate::select::select(&s_acc, &refset, Frequency::Prevalence, cut).unwrap();
                let p_sel = p_acc.select(&refset, Frequency::Prevalence, cut).unwrap();
                assert_eq!(p_sel.threshold.value, s_sel.threshold.value);
                assert_eq!(p_sel.threshold.classical, s_sel.threshold.classical);
                assert_eq!(p_sel.threshold.levels, s_sel.threshold.levels);
                assert_eq!(p_sel.n_informative, s_sel.n_informative);
                assert_eq!(p_sel.shared_informative, s_sel.shared_informative);
                assert_eq!(p_sel.exclusive, s_sel.exclusive);
            }

            assert_eq!(p_acc.n_samples(), s_acc.n_samples());
            assert_eq!(p_acc.skipped_windows(), s_acc.skipped_windows());
            assert_eq!(p_acc.dropped_records(), s_acc.dropped_records());
            assert_eq!(p_acc.n_distinct().unwrap(), s_acc.entries().len() as u64);
        }
    }

    #[test]
    fn known_values() {
        let snp_ref = RefSet::<u64>::build(&reference_of("syn_snp"), 15, Strand::Stranded).unwrap();
        let mut snp_acc = partitioned("syn_snp", Strand::Stranded, 16);
        let snp_sel = snp_acc
            .select(&snp_ref, Frequency::Prevalence, Cut::Classical)
            .unwrap();
        assert_eq!(snp_sel.threshold.value, 18);
        assert_eq!(snp_sel.n_informative, 3186);
        assert_eq!(snp_sel.exclusive.len(), 30);

        let multi_stranded_ref =
            RefSet::<u64>::build(&reference_of("syn_multi"), 15, Strand::Stranded).unwrap();
        let mut multi_stranded_acc = partitioned("syn_multi", Strand::Stranded, 16);
        let multi_stranded_sel = multi_stranded_acc
            .select(&multi_stranded_ref, Frequency::Prevalence, Cut::Classical)
            .unwrap();
        assert_eq!(multi_stranded_sel.exclusive.len(), 1016);

        let multi_canon_ref =
            RefSet::<u64>::build(&reference_of("syn_multi"), 15, Strand::Canonical).unwrap();
        let mut multi_canon_acc = partitioned("syn_multi", Strand::Canonical, 16);
        let multi_canon_sel = multi_canon_acc
            .select(&multi_canon_ref, Frequency::Prevalence, Cut::Classical)
            .unwrap();
        assert_eq!(multi_canon_sel.exclusive.len(), 30);
    }

    #[test]
    fn entries_sorted() {
        let mut acc = partitioned("syn_multi", Strand::Canonical, 64);
        let entries = entries_of(&mut acc);
        assert!(!entries.is_empty());
        assert!(entries.windows(2).all(|w| w[0].0 < w[1].0));
    }

    #[test]
    fn bins_are_used() {
        let acc = partitioned("syn_snp", Strand::Stranded, 16);
        assert_eq!(acc.n_bins(), 16);
        for bin in &acc.bins {
            assert!(!bin.entries().is_empty());
        }
    }

    #[test]
    fn empty_is_error() {
        let refset = RefSet::<u64>::build(&reference_of("syn_snp"), 15, Strand::Stranded).unwrap();
        let mut acc = PartitionedAccumulator::<u64>::new(
            16,
            u64::MAX,
            &std::env::temp_dir(),
            15,
            Strand::Stranded,
            Ambiguous::SkipKmer,
        );
        assert_eq!(acc.histogram(Frequency::Prevalence).unwrap(), vec![]);
        assert!(matches!(
            acc.select(&refset, Frequency::Prevalence, Cut::Classical),
            Err(GramepError::EmptyInput { .. })
        ));
    }

    #[test]
    fn error_from_visitor_stops() {
        let mut acc = partitioned("syn_snp", Strand::Stranded, 16);
        let mut calls = 0usize;
        let err = acc
            .for_each_entry(|_, _, _| {
                calls += 1;
                if calls == 3 {
                    Err(GramepError::Internal("stop".into()))
                } else {
                    Ok(())
                }
            })
            .unwrap_err();
        assert_eq!(calls, 3);
        assert!(matches!(err, GramepError::Internal(ref msg) if msg == "stop"));
    }

    fn naive_superkmers<K: KmerBits>(
        seq: &[u8],
        k: usize,
        canonical: bool,
    ) -> Vec<(u64, SuperKmer)> {
        let mut out = Vec::new();
        let mut current: Option<(usize, usize, u64)> = None;
        let push_run = |out: &mut Vec<(u64, SuperKmer)>, first: usize, last: usize, hash: u64| {
            if let Some(sk) = seq.get(first..last + k).and_then(SuperKmer::from_bases) {
                out.push((hash, sk));
            }
        };

        for (start, kmer) in KmerIter::<K>::new(seq, k, false) {
            let hash = minimizer_hash(kmer, k, canonical);
            match current {
                Some((first, last, cur_hash)) if start == last + 1 && hash == cur_hash => {
                    current = Some((first, start, cur_hash));
                }
                Some((first, last, cur_hash)) => {
                    push_run(&mut out, first, last, cur_hash);
                    current = Some((start, start, hash));
                }
                None => {
                    current = Some((start, start, hash));
                }
            }
        }

        if let Some((first, last, cur_hash)) = current {
            push_run(&mut out, first, last, cur_hash);
        }

        out
    }

    proptest! {
        #[test]
        fn minimizer_hash_property(
            s64 in "[ACGT]{3,32}",
            s128 in "[ACGT]{33,64}",
            canonical in any::<bool>(),
        ) {
            let k64 = s64.len();
            let kmer64 = u64::pack(s64.as_bytes()).unwrap();
            prop_assert_eq!(
                minimizer_hash(kmer64, k64, canonical),
                naive_hash(&s64, canonical)
            );

            let k128 = s128.len();
            let kmer128 = u128::pack(s128.as_bytes()).unwrap();
            prop_assert_eq!(
                minimizer_hash(kmer128, k128, canonical),
                naive_hash(&s128, canonical)
            );
        }

        #[test]
        fn superkmers_match_naive(
            seq in "[ACGTNacgtu]{0,300}",
            k in 3usize..=31,
            canonical in any::<bool>(),
        ) {
            let bytes = seq.as_bytes();
            prop_assert_eq!(
                superkmers::<u64>(bytes, k, canonical),
                naive_superkmers::<u64>(bytes, k, canonical)
            );
        }
    }

    #[test]
    fn superkmers_match_naive_ref() {
        let seq = ref_seq();
        for k in [11, 15, 21, 31] {
            for canonical in [false, true] {
                assert_eq!(
                    superkmers::<u64>(&seq, k, canonical),
                    naive_superkmers::<u64>(&seq, k, canonical)
                );
            }
        }
        for canonical in [false, true] {
            assert_eq!(
                superkmers::<u128>(&seq, 40, canonical),
                naive_superkmers::<u128>(&seq, 40, canonical)
            );
        }
    }

    proptest! {
        #[test]
        fn superkmer_roundtrip(
            seq in "[ACGTNacgtu]{0,200}",
            k in 3usize..=20,
            canonical in any::<bool>(),
        ) {
            let bytes = seq.as_bytes();
            let runs = superkmers::<u64>(bytes, k, canonical);
            let mut got: Vec<u64> = Vec::new();
            for (hash, sk) in &runs {
                for x in sk.kmers::<u64>(k, false) {
                    prop_assert_eq!(minimizer_hash(x, k, canonical), *hash);
                }
                got.extend(sk.kmers::<u64>(k, canonical));
            }
            got.sort_unstable();
            let mut expected: Vec<u64> = KmerIter::<u64>::new(bytes, k, canonical)
                .map(|(_, x)| x)
                .collect();
            expected.sort_unstable();
            prop_assert_eq!(got, expected);
        }
    }

    #[test]
    fn superkmer_ref_size() {
        let seq = ref_seq();
        let stranded = superkmers::<u64>(&seq, 15, false);
        assert_eq!(stranded.len(), 804);
        let total_kmers: usize = stranded
            .iter()
            .map(|(_, sk)| sk.kmers::<u64>(15, false).len())
            .sum();
        assert_eq!(total_kmers, 3186);
        let total_bytes: usize = stranded.iter().map(|(_, sk)| sk.stored_bytes()).sum();
        assert_eq!(total_bytes, 7171);
        assert!(total_bytes * 100 < 40 * 8 * 3186);

        let canonical = superkmers::<u64>(&seq, 15, true);
        assert_eq!(canonical.len(), 800);
        let canon_bytes: usize = canonical.iter().map(|(_, sk)| sk.stored_bytes()).sum();
        assert_eq!(canon_bytes, 7136);
    }

    #[test]
    fn superkmer_wide() {
        let seq = ref_seq();
        for canonical in [false, true] {
            let runs = superkmers::<u128>(&seq, 40, canonical);
            let mut got: Vec<u128> = Vec::new();
            for (hash, sk) in &runs {
                for x in sk.kmers::<u128>(40, false) {
                    assert_eq!(minimizer_hash(x, 40, canonical), *hash);
                }
                got.extend(sk.kmers::<u128>(40, canonical));
            }
            got.sort_unstable();
            let mut expected: Vec<u128> = KmerIter::<u128>::new(&seq, 40, canonical)
                .map(|(_, x)| x)
                .collect();
            expected.sort_unstable();
            assert_eq!(got, expected);
        }
    }

    #[test]
    fn superkmer_maximal() {
        let seq = ref_seq();
        let runs = superkmers::<u64>(&seq, 15, false);
        assert!(!runs.is_empty());
        assert!(runs.windows(2).all(|w| w[0].0 != w[1].0));
    }

    #[test]
    fn stream_roundtrip() {
        let seq = ref_seq();
        let runs = superkmers::<u64>(&seq, 15, false);
        let expected: Vec<SuperKmer> = runs.into_iter().map(|(_, sk)| sk).collect();
        let expected_bytes: usize = expected.iter().map(SuperKmer::stored_bytes).sum();

        let mut buf = Vec::new();
        for sk in &expected {
            sk.write_to(&mut buf).unwrap();
        }
        assert_eq!(buf.len(), expected_bytes);

        let mut reader = buf.as_slice();
        let mut actual = Vec::new();
        while let Some(sk) = SuperKmer::read_from(&mut reader).unwrap() {
            actual.push(sk);
        }
        assert_eq!(actual, expected);
    }

    #[test]
    fn stream_truncated() {
        let seq = ref_seq();
        let runs = superkmers::<u64>(&seq, 15, false);
        let mut buf = Vec::new();
        for (_, sk) in &runs {
            sk.write_to(&mut buf).unwrap();
        }

        let mut truncated = &buf[..buf.len() - 1];
        let mut count = 0usize;
        loop {
            match SuperKmer::read_from(&mut truncated) {
                Ok(Some(_)) => count += 1,
                Ok(None) => panic!("expected UnexpectedEof"),
                Err(e) => {
                    assert_eq!(e.kind(), std::io::ErrorKind::UnexpectedEof);
                    break;
                }
            }
        }
        assert_eq!(count, runs.len() - 1);

        let mut short: &[u8] = &[1, 2];
        let err = SuperKmer::read_from(&mut short).unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::UnexpectedEof);
    }

    #[test]
    fn from_bases_rejects_ambiguous() {
        assert_eq!(SuperKmer::from_bases(b"ACGN"), None);
        let lower = SuperKmer::from_bases(b"acgu").unwrap();
        let upper = SuperKmer::from_bases(b"ACGT").unwrap();
        assert_eq!(lower, upper);
        assert_eq!(upper.n_bases, 4);
        assert_eq!(upper.packed, vec![0b0001_1011]);
    }

    fn spilled(case: &str, strand: Strand, p: usize, tmp: &Path) -> PartitionedAccumulator<u64> {
        let mut acc = PartitionedAccumulator::new(p, 1, tmp, 15, strand, Ambiguous::SkipKmer);
        for sample in samples_of(case) {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            acc.add_sample(&slices).unwrap();
        }
        acc
    }

    #[test]
    fn spill_invariant() {
        for (case, strand) in CASES {
            let refset = RefSet::<u64>::build(&reference_of(case), 15, strand).unwrap();
            let mut mem = partitioned(case, strand, 16);
            let mem_entries = entries_of(&mut mem);
            let mem_prev = mem.histogram(Frequency::Prevalence).unwrap();
            let mem_tot = mem.histogram(Frequency::Total).unwrap();
            let mem_sel = mem
                .select(&refset, Frequency::Prevalence, Cut::Classical)
                .unwrap();
            let mem_distinct = mem.n_distinct().unwrap();

            for p in [1, 2, 16, 64] {
                let tmp = tempfile::tempdir().unwrap();
                let mut acc = spilled(case, strand, p, tmp.path());
                assert!(acc.is_spilled());
                assert_eq!(entries_of(&mut acc), mem_entries);
                assert_eq!(acc.histogram(Frequency::Prevalence).unwrap(), mem_prev);
                assert_eq!(acc.histogram(Frequency::Total).unwrap(), mem_tot);
                let sel = acc
                    .select(&refset, Frequency::Prevalence, Cut::Classical)
                    .unwrap();
                assert_eq!(sel.threshold.value, mem_sel.threshold.value);
                assert_eq!(sel.n_informative, mem_sel.n_informative);
                assert_eq!(sel.shared_informative, mem_sel.shared_informative);
                assert_eq!(sel.exclusive, mem_sel.exclusive);
                assert_eq!(acc.n_samples(), mem.n_samples());
                assert_eq!(acc.skipped_windows(), mem.skipped_windows());
                assert_eq!(acc.dropped_records(), mem.dropped_records());
                assert_eq!(acc.n_distinct().unwrap(), mem_distinct);
                assert!(acc.peak_tmp_bytes() > 0);
            }
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(64))]

        #[test]
        fn spill_matches_memory(
            samples in proptest::collection::vec(
                proptest::collection::vec("[ACGTNacgt]{0,60}", 1..=3),
                1..=6,
            ),
            k in 3usize..=8,
            p in 1usize..=8,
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
            let tmp = tempfile::tempdir().unwrap();
            let mut mem =
                PartitionedAccumulator::<u64>::new(p, u64::MAX, tmp.path(), k, strand, ambiguous);
            let mut disk =
                PartitionedAccumulator::<u64>::new(p, 1, tmp.path(), k, strand, ambiguous);
            for sample in &samples {
                let slices: Vec<&[u8]> = sample.iter().map(String::as_bytes).collect();
                mem.add_sample(&slices).unwrap();
                disk.add_sample(&slices).unwrap();
            }
            prop_assert_eq!(entries_of(&mut disk), entries_of(&mut mem));
            prop_assert_eq!(disk.skipped_windows(), mem.skipped_windows());
            prop_assert_eq!(disk.dropped_records(), mem.dropped_records());
            prop_assert_eq!(disk.n_samples(), mem.n_samples());
        }
    }

    #[test]
    fn tmpdir_empty_after_drop() {
        let refset = RefSet::<u64>::build(&reference_of("syn_snp"), 15, Strand::Stranded).unwrap();
        let tmp = tempfile::tempdir().unwrap();
        {
            let mut acc = spilled("syn_snp", Strand::Stranded, 16, tmp.path());
            let _ = acc
                .select(&refset, Frequency::Prevalence, Cut::Classical)
                .unwrap();
        }
        assert_eq!(std::fs::read_dir(tmp.path()).unwrap().count(), 0);
    }

    #[cfg(unix)]
    #[test]
    fn readonly_tmpdir_is_io_error() {
        use std::os::unix::fs::PermissionsExt;

        let tmp = tempfile::tempdir().unwrap();
        let set_mode = |mode: u32| {
            std::fs::set_permissions(tmp.path(), std::fs::Permissions::from_mode(mode)).unwrap();
        };

        set_mode(0o555);
        let probe = tmp.path().join("probe");
        if File::create(&probe).is_ok() {
            let _ = std::fs::remove_file(&probe);
            set_mode(0o755);
            return;
        }

        let sample = samples_of("syn_snp").into_iter().next().unwrap();
        let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
        let mut acc = PartitionedAccumulator::<u64>::new(
            16,
            1,
            tmp.path(),
            15,
            Strand::Stranded,
            Ambiguous::SkipKmer,
        );
        let res = acc.add_sample(&slices);
        let count = std::fs::read_dir(tmp.path()).unwrap().count();
        set_mode(0o755);

        assert!(matches!(res, Err(GramepError::Io { .. })));
        assert_eq!(count, 0);
    }

    #[test]
    fn memory_mode_writes_nothing() {
        let refset = RefSet::<u64>::build(&reference_of("syn_snp"), 15, Strand::Stranded).unwrap();
        let tmp = tempfile::tempdir().unwrap();
        let mut acc = PartitionedAccumulator::<u64>::new(
            16,
            u64::MAX,
            tmp.path(),
            15,
            Strand::Stranded,
            Ambiguous::SkipKmer,
        );
        for sample in samples_of("syn_snp") {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            acc.add_sample(&slices).unwrap();
        }
        let _ = acc
            .select(&refset, Frequency::Prevalence, Cut::Classical)
            .unwrap();
        assert!(!acc.is_spilled());
        assert_eq!(acc.peak_tmp_bytes(), 0);
        assert_eq!(std::fs::read_dir(tmp.path()).unwrap().count(), 0);
    }

    #[test]
    fn wide_kmers_spill() {
        let tmp = tempfile::tempdir().unwrap();
        let mut mem = PartitionedAccumulator::<u128>::new(
            16,
            u64::MAX,
            tmp.path(),
            40,
            Strand::Stranded,
            Ambiguous::SkipKmer,
        );
        let mut disk = PartitionedAccumulator::<u128>::new(
            16,
            1,
            tmp.path(),
            40,
            Strand::Stranded,
            Ambiguous::SkipKmer,
        );
        for sample in samples_of("syn_snp") {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            mem.add_sample(&slices).unwrap();
            disk.add_sample(&slices).unwrap();
        }
        assert!(disk.is_spilled());
        let mut mem_entries = Vec::new();
        mem.for_each_entry(|kmer, prev, tot| {
            mem_entries.push((kmer, prev, tot));
            Ok(())
        })
        .unwrap();
        let mut disk_entries = Vec::new();
        disk.for_each_entry(|kmer, prev, tot| {
            disk_entries.push((kmer, prev, tot));
            Ok(())
        })
        .unwrap();
        assert_eq!(disk_entries, mem_entries);
        assert_eq!(
            disk.histogram(Frequency::Prevalence).unwrap(),
            mem.histogram(Frequency::Prevalence).unwrap()
        );
        assert_eq!(
            disk.histogram(Frequency::Total).unwrap(),
            mem.histogram(Frequency::Total).unwrap()
        );
    }

    #[test]
    fn add_after_finish() {
        let samples = samples_of("syn_snp");
        assert_eq!(samples.len(), 20);
        let tmp = tempfile::tempdir().unwrap();
        let mut acc = PartitionedAccumulator::<u64>::new(
            16,
            1,
            tmp.path(),
            15,
            Strand::Stranded,
            Ambiguous::SkipKmer,
        );
        for sample in &samples[..10] {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            acc.add_sample(&slices).unwrap();
        }
        let _ = acc.histogram(Frequency::Prevalence).unwrap();
        for sample in &samples[10..] {
            let slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
            acc.add_sample(&slices).unwrap();
        }
        let mut mem = partitioned("syn_snp", Strand::Stranded, 16);
        assert_eq!(entries_of(&mut acc), entries_of(&mut mem));
    }

    #[test]
    fn threads_invariant() {
        let refset =
            RefSet::<u64>::build(&reference_of("syn_multi"), 15, Strand::Canonical).unwrap();
        let run = |threads: usize| {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                let tmp = tempfile::tempdir().unwrap();
                let mut acc = spilled("syn_multi", Strand::Canonical, 64, tmp.path());
                let entries = entries_of(&mut acc);
                let sel = acc
                    .select(&refset, Frequency::Prevalence, Cut::Classical)
                    .unwrap();
                (entries, sel)
            })
        };
        let (entries_1, sel_1) = run(1);
        let (entries_4, sel_4) = run(4);
        assert_eq!(entries_1, entries_4);
        assert_eq!(sel_1.threshold.value, sel_4.threshold.value);
        assert_eq!(sel_1.n_informative, sel_4.n_informative);
        assert_eq!(sel_1.shared_informative, sel_4.shared_informative);
        assert_eq!(sel_1.exclusive, sel_4.exclusive);
    }
}
