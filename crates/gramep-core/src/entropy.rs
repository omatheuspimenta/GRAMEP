//! Maximum-entropy threshold of k-mer counts.
//!
//! Algorithm:
//! 1. Groups with the same count value are processed from highest value down, so the first group
//!    whose own maximum of `h` is within `TOLERANCE` of the global maximum `h*` determines the
//!    threshold.
//! 2. Inside a group with value `v` and `m` k-mers, preceded by total count `A` and total
//!    `B = Σ c·log2(c)`, `h(j) = left(j) + right(j)` where `left` increases and `right` is
//!    quasi-convex, allowing an exact branch-and-bound search via
//!    `left(hi) + max(right(lo), right(hi))`.

use std::cmp::Reverse;
use std::path::PathBuf;

use crate::error::GramepError;

/// Tolerance of the tie rule: the first cut within this distance of the maximum wins.
const TOLERANCE: f64 = 1e-9;

/// One point of the entropy curve, for one distinct count value.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurvePoint {
    /// Count value of this group.
    pub count_value: u64,
    /// Number of k-mers with this count.
    pub n_kmers: u64,
    /// Number of k-mers with this count or higher.
    pub cumulative_kmers: u64,
    /// Entropy sum `h` at the last cut inside this group (for the final group, the last
    /// evaluated cut; 0 when there is no cut at all).
    pub entropy_sum: f64,
}

/// The chosen threshold and the entropy curve it was chosen from.
#[derive(Debug, Clone, PartialEq)]
pub struct Threshold {
    /// The threshold actually used: k-mers with at least this count are informative.
    pub value: u64,
    /// The classical single-cut maximum-entropy threshold.
    pub classical: u64,
    /// Number of entropy levels behind `value` (1 for the classical cut).
    pub levels: usize,
    /// One point per distinct count value, highest first.
    pub curve: Vec<CurvePoint>,
}

fn empty_input() -> GramepError {
    GramepError::EmptyInput {
        path: PathBuf::from("k-mer counts"),
    }
}

fn count_overflow() -> GramepError {
    GramepError::Internal("k-mer count overflow".into())
}

/// Compensated (Kahan) summation.
struct Kahan {
    sum: f64,
    comp: f64,
}

impl Kahan {
    fn new() -> Self {
        Self {
            sum: 0.0,
            comp: 0.0,
        }
    }

    fn add(&mut self, x: f64) {
        let y = x - self.comp;
        let t = self.sum + y;
        self.comp = (t - self.sum) - y;
        self.sum = t;
    }
}

/// Entropy terms of the cuts inside one group (see the module algorithm notes).
struct Group {
    a: u128,
    b: f64,
    v: u64,
    v_log_v: f64,
    c_n: u128,
    t_n: f64,
}

impl Group {
    fn c_t(&self, j: u64) -> (u128, f64) {
        (
            self.a + j as u128 * self.v as u128,
            self.b + j as f64 * self.v_log_v,
        )
    }

    fn left(&self, j: u64) -> f64 {
        let (c, t) = self.c_t(j);
        let c = c as f64;
        c.log2() - t / c
    }

    fn right(&self, j: u64) -> f64 {
        let (c, t) = self.c_t(j);
        let r = self.c_n.saturating_sub(c) as f64;
        r.log2() - (self.t_n - t) / r
    }

    fn h(&self, j: u64) -> f64 {
        self.left(j) + self.right(j)
    }

    /// Maximum of `h(j)` over `1..=last` (requires `last >= 1`) via branch-and-bound.
    ///
    /// On any interval `[lo, hi]`, `left(j)` is non-decreasing and `right(j)` is quasi-convex
    /// (so its maximum lies at an endpoint). Thus `left(hi) + max(right(lo), right(hi))` bounds
    /// `h` over `[lo, hi]`.
    fn max_over(&self, last: u64) -> f64 {
        let mut best = self.h(1).max(self.h(last));
        let mut stack: Vec<(u64, u64)> = Vec::new();
        if last > 1 {
            stack.push((1, last));
        }
        while let Some((lo, hi)) = stack.pop() {
            if hi - lo <= 1 {
                continue;
            }
            let bound = self.left(hi) + self.right(lo).max(self.right(hi));
            if bound <= best {
                continue;
            }
            let mid = lo + (hi - lo) / 2;
            best = best.max(self.h(mid));
            stack.push((lo, mid));
            stack.push((mid, hi));
        }
        best
    }
}

/// Threshold of a histogram of `(count value, number of k-mers)` pairs, in any order.
pub fn threshold_from_histogram(hist: &[(u64, u64)]) -> Result<Threshold, GramepError> {
    let mut groups: Vec<(u64, u64)> = hist
        .iter()
        .copied()
        .filter(|&(v, m)| v >= 1 && m >= 1)
        .collect();
    groups.sort_unstable_by_key(|&(v, _)| Reverse(v));

    let mut merged: Vec<(u64, u64)> = Vec::with_capacity(groups.len());
    for (v, m) in groups {
        match merged.last_mut() {
            Some((last_v, last_m)) if *last_v == v => {
                *last_m = last_m.checked_add(m).ok_or_else(count_overflow)?;
            }
            _ => merged.push((v, m)),
        }
    }

    if merged.is_empty() {
        return Err(empty_input());
    }

    let mut n: u64 = 0;
    for &(_, m) in &merged {
        n = n.checked_add(m).ok_or_else(count_overflow)?;
    }
    if let (1, Some(&(v, _))) = (n, merged.first()) {
        return Ok(Threshold {
            value: v,
            classical: v,
            levels: 1,
            curve: vec![CurvePoint {
                count_value: v,
                n_kmers: 1,
                cumulative_kmers: 1,
                entropy_sum: 0.0,
            }],
        });
    }

    let mut c_n: u128 = 0;
    let mut t_n_acc = Kahan::new();
    for &(v, m) in &merged {
        c_n += v as u128 * m as u128;
        let vf = v as f64;
        t_n_acc.add(m as f64 * (vf * vf.log2()));
    }
    let t_n = t_n_acc.sum;

    let mut a: u128 = 0;
    let mut b = Kahan::new();
    let mut cumulative: u64 = 0;
    let mut last_h: f64 = 0.0;
    let mut maxima = Vec::with_capacity(merged.len());
    let mut curve = Vec::with_capacity(merged.len());
    let n_groups = merged.len();

    for (idx, &(v, m)) in merged.iter().enumerate() {
        let is_final = idx + 1 == n_groups;
        let last = if is_final { m.saturating_sub(1) } else { m };
        let vf = v as f64;
        let g = Group {
            a,
            b: b.sum,
            v,
            v_log_v: vf * vf.log2(),
            c_n,
            t_n,
        };
        if last >= 1 {
            maxima.push(g.max_over(last));
            last_h = g.h(last);
        } else {
            maxima.push(f64::NEG_INFINITY);
        }
        cumulative = cumulative.checked_add(m).ok_or_else(count_overflow)?;
        curve.push(CurvePoint {
            count_value: v,
            n_kmers: m,
            cumulative_kmers: cumulative,
            entropy_sum: last_h,
        });
        a += v as u128 * m as u128;
        b.add(m as f64 * g.v_log_v);
    }

    let h_star = maxima.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let threshold_bound = h_star - TOLERANCE;
    let value = merged
        .iter()
        .zip(maxima.iter())
        .find(|&(_, &m_max)| m_max >= threshold_bound)
        .map(|(&(v, _), _)| v)
        .ok_or_else(|| GramepError::Internal("no valid cut found".into()))?;

    Ok(Threshold {
        value,
        classical: value,
        levels: 1,
        curve,
    })
}

/// Threshold of a list of counts (one entry per k-mer); builds the histogram first.
pub fn threshold_from_counts(counts: &[u64]) -> Result<Threshold, GramepError> {
    let mut sorted = counts.to_vec();
    sorted.sort_unstable_by(|a, b| b.cmp(a));
    let mut hist: Vec<(u64, u64)> = Vec::new();
    for v in sorted {
        match hist.last_mut() {
            Some((last_v, last_m)) if *last_v == v => {
                *last_m = last_m.checked_add(1).ok_or_else(count_overflow)?;
            }
            _ => hist.push((v, 1)),
        }
    }
    threshold_from_histogram(&hist)
}

#[cfg(test)]
mod tests {
    use std::time::{Duration, Instant};

    use proptest::prelude::*;

    use super::*;

    fn slice_entropy(xs: &[u64]) -> f64 {
        let sum: f64 = xs.iter().map(|&x| x as f64).sum();
        xs.iter()
            .map(|&x| {
                let p = x as f64 / sum;
                if p > 0.0 {
                    -p * p.log2()
                } else {
                    0.0
                }
            })
            .sum()
    }

    fn quadratic(counts: &[u64]) -> u64 {
        let mut c = counts.to_vec();
        c.sort_unstable_by(|a, b| b.cmp(a));
        if c.len() == 1 {
            return c[0];
        }
        let hs: Vec<f64> = (1..c.len())
            .map(|s| slice_entropy(&c[..s]) + slice_entropy(&c[s..]))
            .collect();
        let h_star = hs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        for (idx, &h) in hs.iter().enumerate() {
            if h >= h_star - TOLERANCE {
                return c[idx];
            }
        }
        unreachable!()
    }

    fn scan(hist: &[(u64, u64)]) -> u64 {
        let mut groups: Vec<(u64, u64)> = hist
            .iter()
            .copied()
            .filter(|&(v, m)| v >= 1 && m >= 1)
            .collect();
        groups.sort_unstable_by_key(|&(v, _)| Reverse(v));
        let mut merged: Vec<(u64, u64)> = Vec::new();
        for (v, m) in groups {
            match merged.last_mut() {
                Some((last_v, last_m)) if *last_v == v => {
                    *last_m += m;
                }
                _ => merged.push((v, m)),
            }
        }
        let n: u64 = merged.iter().map(|&(_, m)| m).sum();
        if n == 1 {
            return merged[0].0;
        }
        let c_n: u128 = merged.iter().map(|&(v, m)| v as u128 * m as u128).sum();
        let t_n: f64 = merged
            .iter()
            .map(|&(v, m)| {
                let vf = v as f64;
                m as f64 * vf * vf.log2()
            })
            .sum();

        let mut a: u128 = 0;
        let mut b: f64 = 0.0;
        let mut maxima = Vec::with_capacity(merged.len());
        let n_groups = merged.len();
        for (idx, &(v, m)) in merged.iter().enumerate() {
            let is_final = idx + 1 == n_groups;
            let last = if is_final { m - 1 } else { m };
            let vf = v as f64;
            let v_log_v = vf * vf.log2();
            let mut g_max = f64::NEG_INFINITY;
            for j in 1..=last {
                let c = a + j as u128 * v as u128;
                let cf = c as f64;
                let t = b + j as f64 * v_log_v;
                let r = (c_n - c) as f64;
                let h = cf.log2() - t / cf + r.log2() - (t_n - t) / r;
                g_max = g_max.max(h);
            }
            maxima.push(g_max);
            a += v as u128 * m as u128;
            b += m as f64 * v_log_v;
        }
        let h_star = maxima.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        merged
            .iter()
            .zip(maxima.iter())
            .find(|&(_, &m_max)| m_max >= h_star - TOLERANCE)
            .map(|(&(v, _), _)| v)
            .unwrap()
    }

    #[test]
    fn table_counts() {
        let cases: &[(&[u64], u64)] = &[
            (&[10, 5, 3, 2], 5),
            (&[1, 1, 1, 1], 1),
            (&[7], 7),
            (&[5, 5], 5),
            (&[9, 1], 9),
            (&[4, 4, 4, 1, 1, 1], 4),
            (&[100, 50, 50, 2, 1, 1, 1], 50),
            (&[3, 2, 1], 2),
        ];
        for &(counts, expected) in cases {
            assert_eq!(threshold_from_counts(counts).unwrap().value, expected);
        }
    }

    #[test]
    fn table_histograms() {
        let h1 = &[(20, 1656), (19, 1500), (18, 30), (2, 30), (1, 1500)];
        assert_eq!(threshold_from_histogram(h1).unwrap().value, 18);
        let h2 = &[(20, 2956), (18, 30), (2, 30)];
        assert_eq!(threshold_from_histogram(h2).unwrap().value, 20);
    }

    #[test]
    fn empty_input_is_error() {
        assert!(matches!(
            threshold_from_counts(&[]),
            Err(GramepError::EmptyInput { .. })
        ));
        assert!(matches!(
            threshold_from_histogram(&[(0, 5), (3, 0)]),
            Err(GramepError::EmptyInput { .. })
        ));
    }

    #[test]
    fn curve_values() {
        let t = threshold_from_counts(&[10, 5, 3, 2]).unwrap();
        let expected = [1.485475, 1.889246, 1.415269];
        for (pt, &exp) in t.curve[0..3].iter().zip(expected.iter()) {
            assert!((pt.entropy_sum - exp).abs() < 1e-5);
        }
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn curve_shape() {
        let t = threshold_from_counts(&[10, 5, 3, 2]).unwrap();
        assert_eq!(t.curve.len(), 4);
        let counts: Vec<u64> = t.curve.iter().map(|p| p.count_value).collect();
        let n_kmers: Vec<u64> = t.curve.iter().map(|p| p.n_kmers).collect();
        let cumulative: Vec<u64> = t.curve.iter().map(|p| p.cumulative_kmers).collect();
        assert_eq!(counts, [10, 5, 3, 2]);
        assert_eq!(n_kmers, [1, 1, 1, 1]);
        assert_eq!(cumulative, [1, 2, 3, 4]);
        assert_eq!(t.curve[3].entropy_sum, t.curve[2].entropy_sum);
    }

    #[test]
    fn single_kmer() {
        let t = threshold_from_counts(&[7]).unwrap();
        assert_eq!(t.value, 7);
        assert_eq!(
            t.curve,
            [CurvePoint {
                count_value: 7,
                n_kmers: 1,
                cumulative_kmers: 1,
                entropy_sum: 0.0,
            }]
        );
    }

    #[test]
    fn unordered_and_duplicate_entries() {
        let from_hist = threshold_from_histogram(&[(2, 1), (5, 1), (2, 2)]).unwrap();
        let from_counts = threshold_from_counts(&[5, 2, 2, 2]).unwrap();
        assert_eq!(from_hist, from_counts);
    }

    #[test]
    fn large_histogram_is_fast() {
        let start = Instant::now();
        let t = threshold_from_histogram(&[(1, 500_000_000), (2, 1_000)]).unwrap();
        let elapsed = start.elapsed();
        assert_eq!(t.value, 1);
        assert!(elapsed < Duration::from_secs(30));
    }

    #[test]
    fn no_overflow() {
        let t = threshold_from_histogram(&[(4_000_000_000, 3)]).unwrap();
        assert_eq!(t.value, 4_000_000_000);
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(2000))]

        #[test]
        fn linear_equals_quadratic(
            counts in proptest::collection::vec(1u64..=40, 1..=60),
        ) {
            prop_assert_eq!(threshold_from_counts(&counts).unwrap().value, quadratic(&counts));
        }
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(300))]

        #[test]
        fn matches_per_cut_scan(
            hist in proptest::collection::vec((1u64..=40, 1u64..=5000), 1..=8),
        ) {
            prop_assert_eq!(threshold_from_histogram(&hist).unwrap().value, scan(&hist));
        }
    }
}
