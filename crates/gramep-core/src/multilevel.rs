//! Multilevel maximum-entropy refinement of the k-mer count threshold.
//!
//! On large sample collections, the single classical maximum-entropy cut often falls very low,
//! admitting thousands of rare variants as class-exclusive. Refining the partition by raising
//! the number of levels raises the top cut while it stays at or below half the class size
//! (`2 * cut <= n_samples`). This keeps the threshold at least as high as the classical cut and
//! never drops any k-mer present in more than half the samples that the classical cut retained.

use std::cmp::Reverse;

/// Largest number of levels tried by [`multilevel_threshold`].
pub const MAX_LEVELS: usize = 64;

fn normalize_histogram(hist: &[(u64, u64)]) -> Vec<(u64, u64)> {
    let mut groups: Vec<(u64, u64)> = hist
        .iter()
        .copied()
        .filter(|&(v, n)| v >= 1 && n >= 1)
        .collect();
    groups.sort_unstable_by_key(|&(v, _)| Reverse(v));

    let mut bins: Vec<(u64, u64)> = Vec::with_capacity(groups.len());
    for (v, n) in groups {
        match bins.last_mut() {
            Some((last_v, last_n)) if *last_v == v => {
                *last_n = last_n.saturating_add(n);
            }
            _ => bins.push((v, n)),
        }
    }
    bins
}

struct Dp {
    bins: Vec<(u64, u64)>,
    a: Vec<f64>,
    b: Vec<f64>,
    prev: Vec<f64>,
    args: Vec<Vec<usize>>,
    groups: usize,
}

impl Dp {
    fn new(bins: Vec<(u64, u64)>) -> Self {
        let m = bins.len();
        let mut a = Vec::with_capacity(m + 1);
        let mut b = Vec::with_capacity(m + 1);
        let mut sum_a = 0.0;
        let mut sum_b = 0.0;
        a.push(0.0);
        b.push(0.0);
        for &(v, n) in &bins {
            let nv = n as f64 * v as f64;
            sum_a += nv;
            sum_b += nv * (v as f64).ln();
            a.push(sum_a);
            b.push(sum_b);
        }
        let mut prev = vec![f64::NEG_INFINITY; m + 1];
        prev[0] = 0.0;
        Self {
            bins,
            a,
            b,
            prev,
            args: Vec::new(),
            groups: 0,
        }
    }

    fn group_entropy(&self, i: usize, j: usize) -> f64 {
        let a = self.a[j] - self.a[i];
        if a <= 0.0 {
            0.0
        } else {
            a.ln() - (self.b[j] - self.b[i]) / a
        }
    }

    fn advance(&mut self) -> bool {
        let m = self.bins.len();
        let g = self.groups + 1;
        if g > m {
            return false;
        }
        let mut next = vec![f64::NEG_INFINITY; m + 1];
        let mut arg = vec![0usize; m + 1];
        for j in g..=m {
            let mut best_val = f64::NEG_INFINITY;
            let mut best_i = 0;
            for i in (g - 1)..j {
                let prev_val = self.prev[i];
                if !prev_val.is_finite() {
                    continue;
                }
                let cand = prev_val + self.group_entropy(i, j);
                if cand > best_val {
                    best_val = cand;
                    best_i = i;
                }
            }
            next[j] = best_val;
            arg[j] = best_i;
        }
        self.prev = next;
        self.args.push(arg);
        self.groups = g;
        true
    }

    fn top_cut(&self) -> Option<u64> {
        if self.groups < 2 {
            return None;
        }
        let mut j = self.bins.len();
        for row in self.args[1..].iter().rev() {
            j = row[j];
        }
        j.checked_sub(1).map(|idx| self.bins[idx].0)
    }

    fn next_top_cut(&mut self) -> Option<u64> {
        if !self.advance() {
            return None;
        }
        self.top_cut()
    }
}

fn exceeds_half(value: u64, n_samples: u64) -> bool {
    u128::from(value) * 2 > u128::from(n_samples)
}

/// Top cut of the best partition of `hist` into `levels + 1` groups, or `None` when
/// `levels == 0` or the histogram has fewer than `levels + 1` distinct values.
pub fn top_cut(hist: &[(u64, u64)], levels: usize) -> Option<u64> {
    if levels == 0 {
        return None;
    }
    let bins = normalize_histogram(hist);
    let target_groups = levels.checked_add(1)?;
    if bins.len() < target_groups {
        return None;
    }
    let mut dp = Dp::new(bins);
    for _ in 0..target_groups {
        dp.advance();
    }
    dp.top_cut()
}

/// The refined threshold and the number of levels that produced it (see the rule).
pub fn multilevel_threshold(hist: &[(u64, u64)], n_samples: u64, classical: u64) -> (u64, usize) {
    if exceeds_half(classical, n_samples) {
        return (classical, 1);
    }
    let bins = normalize_histogram(hist);
    let m = bins.len();
    let mut best_value = classical;
    let mut levels = 1;
    if m < 3 {
        return (best_value, levels);
    }
    let mut dp = Dp::new(bins);
    dp.advance();
    dp.advance();
    for level in 2..=MAX_LEVELS {
        if level + 1 > m {
            break;
        }
        let Some(t) = dp.next_top_cut() else {
            break;
        };
        if exceeds_half(t, n_samples) {
            break;
        }
        levels = level;
        best_value = best_value.max(t);
    }
    (best_value, levels)
}

#[cfg(test)]
mod tests {
    use std::time::{Duration, Instant};

    use crate::entropy::threshold_from_histogram;

    use super::*;

    const FIXTURES: &[(&str, u64)] = &[
        ("ay3", 14_237),
        ("ay25", 12_961),
        ("alpha", 51),
        ("gamma", 50),
        ("ay3_n500", 500),
        ("ay3_n100", 100),
    ];

    fn load_fixture(name: &str) -> Vec<(u64, u64)> {
        let path = crate::testutil::data(&format!("histograms/{name}.tsv"));
        let text = std::fs::read_to_string(path).unwrap();
        text.lines()
            .skip(1)
            .filter(|line| !line.trim().is_empty())
            .map(|line| {
                let (v, n) = line.split_once('\t').unwrap();
                (v.parse().unwrap(), n.parse().unwrap())
            })
            .collect()
    }

    #[test]
    fn top_cuts_ay3() {
        let h = load_fixture("ay3");
        let cuts: Vec<u64> = (1..=8).map(|l| top_cut(&h, l).unwrap()).collect();
        assert_eq!(cuts, [8, 29, 46, 76, 94, 129, 14205, 14205]);
    }

    #[test]
    fn top_cuts_ay25() {
        let h = load_fixture("ay25");
        let cuts: Vec<u64> = (1..=8).map(|l| top_cut(&h, l).unwrap()).collect();
        assert_eq!(cuts, [9, 28, 41, 71, 83, 116, 12936, 12936]);
    }

    #[test]
    fn top_cuts_small() {
        let h500 = load_fixture("ay3_n500");
        let cuts500: Vec<u64> = (1..=3).map(|l| top_cut(&h500, l).unwrap()).collect();
        assert_eq!(cuts500, [5, 10, 499]);

        let h100 = load_fixture("ay3_n100");
        let cuts100: Vec<u64> = (1..=2).map(|l| top_cut(&h100, l).unwrap()).collect();
        assert_eq!(cuts100, [4, 100]);

        let h_alpha = load_fixture("alpha");
        let cuts_alpha: Vec<u64> = (1..=3).map(|l| top_cut(&h_alpha, l).unwrap()).collect();
        assert_eq!(cuts_alpha, [51, 51, 51]);
    }

    #[test]
    fn level_one_is_classical() {
        for &(name, _) in FIXTURES {
            let h = load_fixture(name);
            let classical = threshold_from_histogram(&h).unwrap().value;
            assert_eq!(top_cut(&h, 1), Some(classical));
        }
    }

    #[test]
    fn threshold_rule() {
        let expected = [
            ("ay3", 14_237, (129, 6)),
            ("ay25", 12_961, (116, 6)),
            ("alpha", 51, (51, 1)),
            ("gamma", 50, (50, 1)),
            ("ay3_n500", 500, (10, 2)),
            ("ay3_n100", 100, (4, 1)),
        ];
        for (name, n, exp) in expected {
            let h = load_fixture(name);
            let classical = threshold_from_histogram(&h).unwrap().value;
            assert_eq!(multilevel_threshold(&h, n, classical), exp);
        }
    }

    #[test]
    fn never_below_classical_nor_above_half() {
        for &(name, n) in FIXTURES {
            let h = load_fixture(name);
            let classical = threshold_from_histogram(&h).unwrap().value;
            let (value, _) = multilevel_threshold(&h, n, classical);
            assert!(value >= classical);
            if 2 * classical <= n {
                assert!(2 * value <= n);
            }
        }
    }

    #[test]
    fn edge_cases() {
        assert_eq!(top_cut(&[], 1), None);
        assert_eq!(multilevel_threshold(&[], 10, 3), (3, 1));

        let single = [(5, 7)];
        assert_eq!(top_cut(&single, 1), None);
        assert_eq!(multilevel_threshold(&single, 5, 5), (5, 1));
        assert_eq!(multilevel_threshold(&single, 10, 5), (5, 1));
        assert_eq!(multilevel_threshold(&single, 100, 5), (5, 1));

        let unordered = [(2, 1), (9, 2), (2, 3), (5, 1)];
        let ordered = [(9, 2), (5, 1), (2, 4)];
        assert_eq!(top_cut(&unordered, 0), None);
        assert_eq!(top_cut(&unordered, 1), top_cut(&ordered, 1));
        assert_eq!(top_cut(&unordered, 2), top_cut(&ordered, 2));
    }

    #[test]
    fn ay3_is_fast() {
        let h = load_fixture("ay3");
        let classical = threshold_from_histogram(&h).unwrap().value;
        let start = Instant::now();
        let res = multilevel_threshold(&h, 14_237, classical);
        let elapsed = start.elapsed();
        assert_eq!(res, (129, 6));
        assert!(elapsed < Duration::from_secs(2));
    }
}
