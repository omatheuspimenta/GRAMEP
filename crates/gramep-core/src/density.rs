//! Windowed mutation density and callable-sequence mask.

use std::fmt::Write;

use crate::config::Strand;
use crate::kmer::{KmerBits, KmerIter};
use crate::refindex::{RefSet, Reference};

/// Default window size in bases.
pub const DEFAULT_WINDOW: usize = 10_000;
/// Minimum automatic window size in bases.
pub const MIN_WINDOW: usize = 100;
/// Target minimum number of windows along the longest contig.
pub const MIN_WINDOWS: usize = 100;
/// Minimum fraction of callable bases required for an unmasked window.
pub const MASK_FRACTION: f64 = 0.5;

/// Chooses the default window size from the longest contig length.
pub fn default_window(longest: usize) -> usize {
    (longest / MIN_WINDOWS).clamp(MIN_WINDOW, DEFAULT_WINDOW)
}

/// Summary of one reference window.
#[derive(Debug, Clone, PartialEq)]
pub struct Window {
    /// Index of the contig in the reference.
    pub contig: usize,
    /// 0-based inclusive start coordinate.
    pub start: usize,
    /// 0-based exclusive end coordinate.
    pub end: usize,
    /// Number of distinct mutation sites in `[start, end)`.
    pub n_sites: u64,
    /// Number of callable bases in `[start, end)`.
    pub callable: u64,
    /// Whether the window has too few callable bases.
    pub masked: bool,
}

/// Counts callable bases per contig and per window.
pub fn callable_counts<K: KmerBits>(
    reference: &Reference,
    refset: &RefSet<K>,
    window: usize,
) -> Vec<Vec<u64>> {
    let w = window.max(1);
    let k = refset.k();
    let canonical = refset.strand() == Strand::Canonical;
    reference
        .contigs()
        .iter()
        .map(|contig| {
            let len = contig.seq.len();
            if len == 0 {
                return Vec::new();
            }
            let n_windows = (len - 1) / w + 1;
            let mut counts = vec![0u64; n_windows];
            for (start, kmer) in KmerIter::<K>::new(&contig.seq, k, canonical) {
                if !refset.is_unique(kmer) {
                    continue;
                }
                if let Some(slot) = counts.get_mut(start / w) {
                    *slot += 1;
                }
            }
            counts
        })
        .collect()
}

/// Builds per-window site counts and callable masks in contig then window order.
pub fn windows(
    reference: &Reference,
    sites: &[(usize, usize)],
    callable: &[Vec<u64>],
    window: usize,
) -> Vec<Window> {
    let w = window.max(1);
    let mut sorted = sites.to_vec();
    sorted.sort_unstable();
    sorted.dedup();

    let mut out = Vec::new();
    let mut site_idx = 0usize;

    for (contig_idx, contig) in reference.contigs().iter().enumerate() {
        let len = contig.seq.len();
        if len == 0 {
            continue;
        }
        let n_windows = (len - 1) / w + 1;
        let contig_callable = callable.get(contig_idx).map(Vec::as_slice).unwrap_or(&[]);

        for win_idx in 0..n_windows {
            let start = win_idx * w;
            let end = start.saturating_add(w).min(len);
            let mut n_sites = 0u64;

            while let Some(&(c, pos)) = sorted.get(site_idx) {
                if c > contig_idx || (c == contig_idx && pos >= end) {
                    break;
                }
                if c == contig_idx && pos >= start {
                    n_sites += 1;
                }
                site_idx += 1;
            }

            let call = contig_callable.get(win_idx).copied().unwrap_or(0);
            let masked = (call as f64) < MASK_FRACTION * ((end - start) as f64);
            out.push(Window {
                contig: contig_idx,
                start,
                end,
                n_sites,
                callable: call,
                masked,
            });
        }
    }

    out
}

/// Renders unmasked windows with `callable > 0` as 4-column bedGraph lines.
pub fn render_bedgraph(reference: &Reference, windows: &[Window]) -> String {
    let contigs = reference.contigs();
    let mut out = String::new();
    for win in windows {
        if win.masked || win.callable == 0 {
            continue;
        }
        let Some(contig) = contigs.get(win.contig) else {
            continue;
        };
        let density = (win.n_sites as f64) * 1000.0 / (win.callable as f64);
        let name = &contig.name;
        let start = win.start;
        let end = win.end;
        let _ = writeln!(out, "{name}\t{start}\t{end}\t{density:.6}");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg_seq(seed: u64, len: usize) -> Vec<u8> {
        const BASES: [u8; 4] = *b"ACGT";
        let mut state = seed;
        let mut seq = Vec::with_capacity(len);
        for _ in 0..len {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(BASES[(state >> 62) as usize]);
        }
        seq
    }

    #[test]
    fn counts_and_ends() {
        let reference = Reference::from_records(vec![("c0".into(), vec![b'A'; 25_000])]);
        let sites = [(0, 5), (0, 15), (0, 25), (0, 10_005)];
        let callable = vec![vec![10_000, 10_000, 5_000]];
        let wins = windows(&reference, &sites, &callable, 10_000);
        assert_eq!(wins.len(), 3);
        assert_eq!(
            wins.iter().map(|w| w.start).collect::<Vec<_>>(),
            vec![0, 10_000, 20_000]
        );
        assert_eq!(
            wins.iter().map(|w| w.end).collect::<Vec<_>>(),
            vec![10_000, 20_000, 25_000]
        );
        assert_eq!(
            wins.iter().map(|w| w.n_sites).collect::<Vec<_>>(),
            vec![3, 1, 0]
        );
        assert!(wins.iter().all(|w| !w.masked));
    }

    #[test]
    fn repeated_sites_count_once() {
        let reference = Reference::from_records(vec![("c0".into(), vec![b'A'; 1_000])]);
        let sites = [(0, 5), (0, 5), (0, 6)];
        let callable = vec![vec![1_000]];
        let wins = windows(&reference, &sites, &callable, 1_000);
        assert_eq!(wins.len(), 1);
        assert_eq!(wins[0].n_sites, 2);
    }

    #[test]
    fn n_window_masked() {
        let mut seq = lcg_seq(42, 10_000);
        seq.resize(20_000, b'N');
        let slices = [seq.as_slice()];
        let res = RefSet::<u64>::from_sequences(&slices, 15, Strand::Stranded);
        let refset = res.unwrap();
        let reference = Reference::from_records(vec![("c0".into(), seq)]);
        let counts = callable_counts(&reference, &refset, 10_000);
        assert_eq!(counts.len(), 1);
        assert_eq!(counts[0].len(), 2);
        assert!(counts[0][0] >= 9_900);
        assert_eq!(counts[0][1], 0);

        let wins = windows(&reference, &[], &counts, 10_000);
        assert_eq!(wins.len(), 2);
        assert!(!wins[0].masked);
        assert!(wins[1].masked);
    }

    #[test]
    fn short_contig_one_window() {
        let reference = Reference::from_records(vec![("c0".into(), vec![b'A'; 500])]);
        let wins = windows(&reference, &[], &[vec![500]], 10_000);
        assert_eq!(wins.len(), 1);
        assert_eq!(wins[0].start, 0);
        assert_eq!(wins[0].end, 500);
    }

    #[test]
    fn bedgraph_values() {
        let reference = Reference::from_records(vec![("chr".into(), vec![b'A'; 2_000])]);
        let sites = [(0, 10), (0, 20), (0, 1_500)];
        let wins = windows(&reference, &sites, &[vec![800, 400]], 1_000);
        assert!(!wins[0].masked);
        assert!(wins[1].masked);
        let bg = render_bedgraph(&reference, &wins);
        assert_eq!(bg, "chr\t0\t1000\t2.500000\n");
    }

    #[test]
    fn default_window_rule() {
        assert_eq!(default_window(29_903), 299);
        assert_eq!(default_window(3_200), 100);
        assert_eq!(default_window(5_000_000), 10_000);
        assert_eq!(default_window(500_000), 5_000);
    }

    #[test]
    fn repeat_not_callable() {
        let half = lcg_seq(42, 1_000);
        let mut seq = half.clone();
        seq.extend_from_slice(&half);
        let slices = [seq.as_slice()];
        let res = RefSet::<u64>::from_sequences(&slices, 15, Strand::Stranded);
        let refset = res.unwrap();
        let reference = Reference::from_records(vec![("c0".into(), seq)]);
        let counts = callable_counts(&reference, &refset, 2_000);
        assert_eq!(counts.len(), 1);
        assert_eq!(counts[0].len(), 1);
        assert!(counts[0][0] < 50);
    }

    #[test]
    fn many_contigs_linear() {
        let records = (0..20_000)
            .map(|i| (format!("c{i}"), vec![b'A'; 50]))
            .collect();
        let reference = Reference::from_records(records);
        let sites: Vec<(usize, usize)> = (0..20_000).map(|i| (i, 10)).collect();
        let callable = vec![vec![50]; 20_000];
        let wins = windows(&reference, &sites, &callable, 100);
        assert_eq!(wins.len(), 20_000);
        assert!(wins.iter().all(|w| w.n_sites == 1));
    }
}
