//! Callable samples per reference window: ambiguous bytes of each sample placed on
//! the reference through anchors.

use crate::alphabet::encode;
use crate::call::{place_flank, ANCHOR_SPAN};
use crate::kmer::KmerBits;
use crate::refindex::{Anchor, AnchorSource, Reference};

/// Maximal runs of ambiguous bytes of `seq`, as `[start, end)` intervals in order.
pub fn ambiguous_gaps(seq: &[u8]) -> Vec<(usize, usize)> {
    let mut gaps = Vec::new();
    let mut start: Option<usize> = None;
    for (i, &b) in seq.iter().enumerate() {
        if encode(b).is_none() {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(s) = start.take() {
            gaps.push((s, i));
        }
    }
    if let Some(s) = start {
        gaps.push((s, seq.len()));
    }
    gaps
}

/// Starts of the windows of length `k` just left and just right of `gap` in a contig of
/// length `seq_len`: left is `gap.0 - k` when `gap.0 >= k`, right is `gap.1` when
/// `gap.1 + k <= seq_len`.
pub fn gap_flanks(gap: (usize, usize), k: usize, seq_len: usize) -> (Option<usize>, Option<usize>) {
    let left = gap.0.checked_sub(k);
    let right = match gap.1.checked_add(k) {
        Some(end) if end <= seq_len => Some(gap.1),
        _ => None,
    };
    (left, right)
}

fn window_kmer<K: KmerBits>(seq: &[u8], start: usize, k: usize) -> Option<K> {
    let end = start.checked_add(k)?;
    let window = seq.get(start..end)?;
    K::pack(window)
}

/// Appends to `out`, for every gap of `seq`, the packed k-mers (`K::pack`, forward value) of
/// the windows `left - j` and `right + j` for `j in 0..ANCHOR_SPAN` (left/right from
/// `gap_flanks`) that lie inside `seq` and contain no ambiguous byte. An index built from these
/// k-mers can place every gap whose flank window has a solid anchor (`place_flank` step 0).
pub fn gap_span_kmers<K: KmerBits>(seq: &[u8], k: usize, out: &mut Vec<K>) {
    for gap in ambiguous_gaps(seq) {
        let (left, right) = gap_flanks(gap, k, seq.len());
        if let Some(l) = left {
            for j in 0..ANCHOR_SPAN {
                if let Some(w) = l.checked_sub(j) {
                    if let Some(kmer) = window_kmer(seq, w, k) {
                        out.push(kmer);
                    }
                }
            }
        }
        if let Some(r) = right {
            for j in 0..ANCHOR_SPAN {
                if let Some(w) = r.checked_add(j) {
                    if let Some(kmer) = window_kmer(seq, w, k) {
                        out.push(kmer);
                    }
                }
            }
        }
    }
}

/// Reference interval of the sample interval `[lo, hi)` given that the sample window starting
/// at `w` matches the reference k-mer at `anchor`. With `d_lo = lo - w` and `d_hi = hi - w`
/// (signed): forward `[pos + d_lo, pos + d_hi)`, reverse `[pos + k - d_hi, pos + k - d_lo)`.
/// The result is clamped to `[0, contig_len]`; `None` when it is empty.
pub fn map_interval(
    w: usize,
    anchor: Anchor,
    k: usize,
    lo: usize,
    hi: usize,
    contig_len: usize,
) -> Option<(u32, u32, u32)> {
    if hi <= lo {
        return None;
    }
    let w_i = i64::try_from(w).ok()?;
    let k_i = i64::try_from(k).ok()?;
    let lo_i = i64::try_from(lo).ok()?;
    let hi_i = i64::try_from(hi).ok()?;
    let pos_i = i64::from(anchor.pos);
    let len_i = i64::try_from(contig_len).ok()?;

    let d_lo = lo_i.checked_sub(w_i)?;
    let d_hi = hi_i.checked_sub(w_i)?;
    let (raw_start, raw_end) = if anchor.reverse {
        (
            pos_i.checked_add(k_i)?.checked_sub(d_hi)?,
            pos_i.checked_add(k_i)?.checked_sub(d_lo)?,
        )
    } else {
        (pos_i.checked_add(d_lo)?, pos_i.checked_add(d_hi)?)
    };

    let start = raw_start.clamp(0, len_i);
    let end = raw_end.clamp(0, len_i);
    if end <= start {
        return None;
    }
    Some((
        anchor.contig,
        u32::try_from(start).ok()?,
        u32::try_from(end).ok()?,
    ))
}

/// Reference intervals of the ambiguous gaps of one sample contig `seq`. Each gap is placed
/// with `place_flank(seq, left, true, k, positions)` when it has a left window, otherwise (or
/// when that fails) with `place_flank(seq, right, false, k, positions)`; the window and anchor
/// returned by `place_flank` are passed to `map_interval` (contig length from `reference`).
/// Gaps that neither side places, or whose anchor contig is not in `reference`, are skipped.
/// The result is in gap order (not merged).
pub fn place_gaps<K: KmerBits, A: AnchorSource<K> + ?Sized>(
    seq: &[u8],
    k: usize,
    reference: &Reference,
    positions: &A,
) -> Vec<(u32, u32, u32)> {
    let contigs = reference.contigs();
    let mut out = Vec::new();
    for (lo, hi) in ambiguous_gaps(seq) {
        let (left, right) = gap_flanks((lo, hi), k, seq.len());
        let placed = left
            .and_then(|l| place_flank(seq, l, true, k, positions))
            .or_else(|| right.and_then(|r| place_flank(seq, r, false, k, positions)));
        let Some((w, anchor)) = placed else {
            continue;
        };
        let Some(contig) = usize::try_from(anchor.contig)
            .ok()
            .and_then(|idx| contigs.get(idx))
        else {
            continue;
        };
        if let Some(interval) = map_interval(w, anchor, k, lo, hi, contig.seq.len()) {
            out.push(interval);
        }
    }
    out
}

/// Sorts `intervals` and merges, per contig, every interval with the previous one when
/// `next.start < prev.end + k - 1` (overlapping, adjacent, or so close that one window of
/// length `k` would meet both). After merging, no window of length `k` meets two intervals of
/// the list, and no window lies entirely in a filled gap.
pub fn merge_for_windows(intervals: &mut Vec<(u32, u32, u32)>, k: usize) {
    if intervals.len() < 2 {
        return;
    }
    let gap = u32::try_from(k.max(1)).unwrap_or(u32::MAX) - 1;
    intervals.sort_unstable();
    let mut write = 0usize;
    for read in 1..intervals.len() {
        let Some(&next) = intervals.get(read) else {
            break;
        };
        if let Some(prev) = intervals.get_mut(write) {
            if next.0 == prev.0 && next.1 < prev.2.saturating_add(gap) {
                prev.2 = prev.2.max(next.2);
                continue;
            }
        }
        write += 1;
        if let Some(slot) = intervals.get_mut(write) {
            *slot = next;
        }
    }
    intervals.truncate(write + 1);
}

/// Placed ambiguous intervals of all samples of a class, per contig, for window counts.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BlockedIndex {
    starts: Vec<Vec<u32>>,
    ends: Vec<Vec<u32>>,
    k: usize,
}

impl BlockedIndex {
    /// An empty index for `n_contigs` reference contigs and windows of length `k`.
    pub fn new(n_contigs: usize, k: usize) -> Self {
        Self {
            starts: vec![Vec::new(); n_contigs],
            ends: vec![Vec::new(); n_contigs],
            k,
        }
    }

    /// Adds the intervals of one sample, already passed through `merge_for_windows` with the
    /// same `k`. Intervals on a contig `>= n_contigs` are ignored.
    pub fn add_sample(&mut self, intervals: &[(u32, u32, u32)]) {
        for &(contig, start, end) in intervals {
            let Ok(idx) = usize::try_from(contig) else {
                continue;
            };
            if let (Some(s), Some(e)) = (self.starts.get_mut(idx), self.ends.get_mut(idx)) {
                s.push(start);
                e.push(end);
            }
        }
    }

    /// Sorts the stored starts and ends; call once after the last `add_sample`.
    pub fn finish(&mut self) {
        for s in &mut self.starts {
            s.sort_unstable();
        }
        for e in &mut self.ends {
            e.sort_unstable();
        }
    }

    /// Number of samples with an interval meeting `[start, end)` on `contig`:
    /// `#(starts < end) - #(ends <= start)` (use `partition_point`). 0 for an unknown contig or
    /// when `end <= start`.
    pub fn count(&self, contig: u32, start: u32, end: u32) -> u64 {
        if end <= start {
            return 0;
        }
        let Ok(idx) = usize::try_from(contig) else {
            return 0;
        };
        let (Some(starts), Some(ends)) = (self.starts.get(idx), self.ends.get(idx)) else {
            return 0;
        };
        let n_started = starts.partition_point(|&s| s < end);
        let n_ended = ends.partition_point(|&e| e <= start);
        u64::try_from(n_started.saturating_sub(n_ended)).unwrap_or(u64::MAX)
    }

    /// Largest `count(c, s, s + k)` over every contig `c` and every `s` (0 when empty).
    pub fn max_window_count(&self) -> u64 {
        let gap = u32::try_from(self.k.max(1)).unwrap_or(u32::MAX) - 1;
        let mut best = 0u64;
        let mut events: Vec<(u32, i8)> = Vec::new();
        for (starts, ends) in self.starts.iter().zip(&self.ends) {
            if starts.is_empty() && ends.is_empty() {
                continue;
            }
            events.clear();
            events.reserve(starts.len().saturating_add(ends.len()));
            for &a in starts {
                events.push((a.saturating_sub(gap), 1));
            }
            for &b in ends {
                events.push((b, -1));
            }
            events.sort_unstable();
            let mut cur = 0u64;
            for &(_, delta) in &events {
                if delta > 0 {
                    cur = cur.saturating_add(1);
                    if cur > best {
                        best = cur;
                    }
                } else {
                    cur = cur.saturating_sub(1);
                }
            }
        }
        best
    }

    /// True when no interval was added.
    pub fn is_empty(&self) -> bool {
        self.starts.iter().all(Vec::is_empty)
    }
}

/// Placed ambiguous intervals of up to 128 pooled samples, per contig, as disjoint segments,
/// each with the mask of the samples (bit `p` = slot `p`) whose intervals cover it.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SlotCover {
    contigs: Vec<Vec<(u32, u32, u128)>>,
}

impl SlotCover {
    /// Builds the cover from `gaps[p]`, the `(contig, start, end)` intervals of slot `p`.
    /// Returns `None` when `gaps.len() > 128`. Intervals with `contig >= n_contigs` or
    /// `start >= end` are ignored.
    pub fn new(n_contigs: usize, gaps: &[Vec<(u32, u32, u32)>]) -> Option<Self> {
        if gaps.len() > 128 {
            return None;
        }
        let mut per_contig: Vec<Vec<(u32, u32, u128)>> = vec![Vec::new(); n_contigs];
        let mut points: Vec<Vec<u32>> = vec![Vec::new(); n_contigs];
        for (p, sample_gaps) in gaps.iter().enumerate() {
            let bit = 1u128 << p;
            for &(contig, start, end) in sample_gaps {
                if start >= end {
                    continue;
                }
                let Ok(idx) = usize::try_from(contig) else {
                    continue;
                };
                if let (Some(segs), Some(pts)) = (per_contig.get_mut(idx), points.get_mut(idx)) {
                    segs.push((start, end, bit));
                    pts.push(start);
                    pts.push(end);
                }
            }
        }

        let mut contigs: Vec<Vec<(u32, u32, u128)>> = Vec::with_capacity(n_contigs);
        for (mut intervals, mut pts) in per_contig.into_iter().zip(points) {
            if pts.is_empty() {
                contigs.push(Vec::new());
                continue;
            }
            intervals.sort_unstable();
            pts.sort_unstable();
            pts.dedup();
            let mut out = Vec::new();
            let mut active: Vec<(u32, u128)> = Vec::new();
            let mut next_iv = 0usize;
            for pair in pts.windows(2) {
                let &[x0, x1] = pair else {
                    continue;
                };
                while let Some(&(a, b, bit)) = intervals.get(next_iv) {
                    if a > x0 {
                        break;
                    }
                    next_iv += 1;
                    if b > x0 {
                        active.push((b, bit));
                    }
                }
                active.retain(|&(b, _)| b > x0);
                let mut mask = 0u128;
                for &(_, bit) in &active {
                    mask |= bit;
                }
                if mask != 0 {
                    out.push((x0, x1, mask));
                }
            }
            contigs.push(out);
        }
        Some(Self { contigs })
    }

    /// Whether no segment was built.
    pub fn is_empty(&self) -> bool {
        self.contigs.iter().all(Vec::is_empty)
    }

    /// OR of the masks of the segments that meet `[start, end)` on `contig`; 0 when none,
    /// when `start >= end`, or when `contig` is out of range.
    pub fn mask(&self, contig: u32, start: u32, end: u32) -> u128 {
        if start >= end {
            return 0;
        }
        let Ok(idx) = usize::try_from(contig) else {
            return 0;
        };
        let Some(segs) = self.contigs.get(idx) else {
            return 0;
        };
        let first = segs.partition_point(|&(_, s_end, _)| s_end <= start);
        let mut mask = 0u128;
        for &(s_start, _, s_mask) in segs.iter().skip(first) {
            if s_start >= end {
                break;
            }
            mask |= s_mask;
        }
        mask
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::alphabet::{complement, decode};
    use crate::config::Strand;
    use crate::refindex::{OnDemand, RefPositions};

    fn pseudo_random_seq(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..len)
            .map(|_| {
                x = x
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1_442_695_040_888_963_407);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect()
    }

    fn revcomp(seq: &[u8]) -> Vec<u8> {
        seq.iter()
            .rev()
            .map(|&b| match encode(b) {
                Some(code) => decode(complement(code)),
                None => b,
            })
            .collect()
    }

    fn test_reference() -> (Vec<u8>, Reference) {
        let seq = pseudo_random_seq(3000, 7);
        let reference = Reference::from_records(vec![("r".into(), seq.clone())]);
        (seq, reference)
    }

    fn anchor(pos: u32, reverse: bool) -> Anchor {
        Anchor {
            contig: 0,
            pos,
            reverse,
        }
    }

    #[test]
    fn ambiguous_gaps_cases() {
        assert_eq!(ambiguous_gaps(b"ACNNGTRA"), vec![(2, 4), (6, 7)]);
        assert_eq!(ambiguous_gaps(b""), Vec::new());
        assert_eq!(ambiguous_gaps(b"NNN"), vec![(0, 3)]);
        assert_eq!(ambiguous_gaps(b"acgtuACGTU"), Vec::new());
    }

    #[test]
    fn gap_flanks_cases() {
        assert_eq!(gap_flanks((10, 12), 5, 30), (Some(5), Some(12)));
        assert_eq!(gap_flanks((3, 4), 5, 30), (None, Some(4)));
        assert_eq!(gap_flanks((25, 27), 5, 30), (Some(20), None));
        assert_eq!(gap_flanks((5, 6), 5, 30), (Some(0), Some(6)));
        assert_eq!(gap_flanks((20, 25), 5, 30), (Some(15), Some(25)));
    }

    #[test]
    fn map_interval_cases() {
        let k = 15;
        let len = 5000;
        assert_eq!(
            map_interval(100, anchor(1000, false), k, 120, 125, len),
            Some((0, 1020, 1025))
        );
        assert_eq!(
            map_interval(200, anchor(2000, false), k, 190, 195, len),
            Some((0, 1990, 1995))
        );
        assert_eq!(
            map_interval(100, anchor(1000, true), k, 120, 125, len),
            Some((0, 990, 995))
        );
        assert_eq!(map_interval(10, anchor(2, false), k, 0, 5, len), None);
        assert_eq!(
            map_interval(10, anchor(2, false), k, 0, 12, len),
            Some((0, 0, 4))
        );
        assert_eq!(
            map_interval(0, anchor(4990, false), k, 5, 20, len),
            Some((0, 4995, 5000))
        );
        assert_eq!(
            map_interval(100, anchor(1000, false), k, 120, 120, len),
            None
        );
    }

    #[test]
    fn place_gaps_stranded() {
        let (ref_seq, reference) = test_reference();
        let positions = RefPositions::<u64>::build(&reference, 15, Strand::Stranded).unwrap();

        let mut mid = ref_seq.clone();
        mid[1500..1503].fill(b'N');
        assert_eq!(
            place_gaps(&mid, 15, &reference, &positions),
            vec![(0, 1500, 1503)]
        );

        let mut head = ref_seq.clone();
        head[0..10].fill(b'N');
        assert_eq!(
            place_gaps(&head, 15, &reference, &positions),
            vec![(0, 0, 10)]
        );

        let mut tail = ref_seq;
        tail[2990..3000].fill(b'N');
        assert_eq!(
            place_gaps(&tail, 15, &reference, &positions),
            vec![(0, 2990, 3000)]
        );
    }

    #[test]
    fn place_gaps_canonical() {
        let (ref_seq, reference) = test_reference();
        let positions = RefPositions::<u64>::build(&reference, 15, Strand::Canonical).unwrap();

        let mut masked = ref_seq;
        masked[1500..1503].fill(b'N');
        let sample = revcomp(&masked);
        assert_eq!(
            place_gaps(&sample, 15, &reference, &positions),
            vec![(0, 1500, 1503)]
        );
    }

    #[test]
    fn gap_span_kmers_and_on_demand() {
        let (ref_seq, reference) = test_reference();
        let mut sample = ref_seq;
        sample[1500..1503].fill(b'N');

        let mut kmers: Vec<u64> = Vec::new();
        gap_span_kmers(&sample, 15, &mut kmers);
        assert_eq!(kmers.len(), 2 * ANCHOR_SPAN);

        let index = OnDemand::build(&reference, 15, Strand::Stranded, &kmers).unwrap();
        assert_eq!(
            place_gaps(&sample, 15, &reference, &index),
            vec![(0, 1500, 1503)]
        );
    }

    #[test]
    fn merge_for_windows_cases() {
        let mut a = vec![(0, 100, 110), (0, 120, 130)];
        merge_for_windows(&mut a, 15);
        assert_eq!(a, vec![(0, 100, 130)]);

        let mut b = vec![(0, 100, 110), (0, 124, 130)];
        merge_for_windows(&mut b, 15);
        assert_eq!(b, vec![(0, 100, 110), (0, 124, 130)]);

        let mut c = vec![(1, 5, 6), (0, 50, 60), (0, 10, 20)];
        merge_for_windows(&mut c, 15);
        assert_eq!(c, vec![(0, 10, 20), (0, 50, 60), (1, 5, 6)]);

        let mut d = vec![(0, 10, 40), (0, 20, 30)];
        merge_for_windows(&mut d, 15);
        assert_eq!(d, vec![(0, 10, 40)]);
    }

    #[test]
    fn blocked_index_counts() {
        let mut idx = BlockedIndex::new(2, 15);
        idx.add_sample(&[(0, 100, 110)]);
        idx.add_sample(&[(0, 105, 200)]);
        idx.add_sample(&[(1, 0, 5)]);
        idx.finish();

        assert_eq!(idx.count(0, 90, 105), 1);
        assert_eq!(idx.count(0, 95, 110), 2);
        assert_eq!(idx.count(0, 110, 125), 1);
        assert_eq!(idx.count(1, 0, 15), 1);
        assert_eq!(idx.count(5, 0, 15), 0);
        assert_eq!(idx.count(0, 50, 50), 0);
        assert_eq!(idx.max_window_count(), 2);
        assert!(!idx.is_empty());

        let mut empty = BlockedIndex::new(1, 15);
        empty.finish();
        assert_eq!(empty.max_window_count(), 0);
        assert!(empty.is_empty());
    }

    #[test]
    fn slot_cover_masks() {
        let gaps = vec![vec![(0, 10, 20)], vec![(0, 15, 30), (1, 5, 6)]];
        let cover = SlotCover::new(2, &gaps).unwrap();
        assert!(!cover.is_empty());
        assert_eq!(cover.mask(0, 0, 10), 0);
        assert_eq!(cover.mask(0, 9, 11), 0b01);
        assert_eq!(cover.mask(0, 16, 17), 0b11);
        assert_eq!(cover.mask(0, 20, 25), 0b10);
        assert_eq!(cover.mask(0, 30, 40), 0);
        assert_eq!(cover.mask(1, 0, 6), 0b10);
        assert_eq!(cover.mask(2, 0, 100), 0);
        assert_eq!(cover.mask(0, 12, 12), 0);
        assert_eq!(cover.mask(0, 0, 100), 0b11);
    }

    #[test]
    fn slot_cover_limits() {
        let too_many: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); 129];
        assert_eq!(SlotCover::new(1, &too_many), None);

        let full: Vec<Vec<(u32, u32, u32)>> = (0u32..128).map(|p| vec![(0, p, p + 1)]).collect();
        let cover = SlotCover::new(1, &full).unwrap();
        assert_eq!(cover.mask(0, 127, 128), 1u128 << 127);

        assert!(SlotCover::new(1, &[]).unwrap().is_empty());
    }
}
