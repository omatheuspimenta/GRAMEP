//! Windowed hotspot statistics under Poisson and negative-binomial models.

use std::fmt::Write;

use crate::density::Window;
use crate::refindex::Reference;

const EPS: f64 = 1e-15;
const FPMIN: f64 = 1e-300;
const MAX_IT: usize = 1_000;
/// Initial simplex step of the Nelder-Mead search, in log units.
const NM_STEP: f64 = 0.5;
/// Maximum function evaluations of one Nelder-Mead search.
const NM_MAX_EVALS: usize = 4_000;
/// Nelder-Mead stops when the simplex values differ by at most this (relative).
const NM_FTOL: f64 = 1e-12;
/// ... and its vertices by at most this (absolute, log units).
const NM_XTOL: f64 = 1e-9;
const TSV_HEADER: &str = "contig\tstart0\tend0\tn_sites\tfold\tq_poisson\tq_nb\tconfidence\n";

/// Benjamini-Hochberg false discovery rate threshold.
pub const Q_LEVEL: f64 = 0.05;

pub use crate::config::HotspotModel;

/// Confidence tier of a merged hotspot island.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Confidence {
    /// Significant under both Poisson and negative-binomial models.
    High,
    /// Significant under Poisson only.
    Possible,
}

impl Confidence {
    /// String representation used in TSV and BED output.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::High => "high_confidence",
            Self::Possible => "possible",
        }
    }
}

/// Per-window test results for one tested (unmasked, positive-callable) window.
#[derive(Debug, Clone, PartialEq)]
pub struct WindowTest {
    /// Index into the input `&[Window]` slice.
    pub window: usize,
    /// Expected number of sites under the genome-wide background rate.
    pub expected: f64,
    /// Poisson upper-tail p-value.
    pub p_poisson: f64,
    /// Benjamini-Hochberg adjusted Poisson q-value.
    pub q_poisson: f64,
    /// Negative-binomial upper-tail p-value (`None` under `HotspotModel::Poisson`).
    pub p_nb: Option<f64>,
    /// Benjamini-Hochberg adjusted negative-binomial q-value (`None` under `HotspotModel::Poisson`).
    pub q_nb: Option<f64>,
}

/// A maximal run of adjacent significant windows.
#[derive(Debug, Clone, PartialEq)]
pub struct Island {
    /// Contig index in the reference.
    pub contig: usize,
    /// 0-based inclusive start coordinate.
    pub start: usize,
    /// 0-based exclusive end coordinate.
    pub end: usize,
    /// Total mutation sites across the island's windows.
    pub n_sites: u64,
    /// Total expected sites across the island's windows.
    pub expected: f64,
    /// Minimum Poisson q-value across the island's windows.
    pub q_poisson: f64,
    /// Minimum negative-binomial q-value across the island's windows (`None` for `Poisson`).
    pub q_nb: Option<f64>,
    /// Confidence tier.
    pub confidence: Confidence,
}

/// Full output of hotspot testing across a slice of density windows.
#[derive(Debug, Clone, PartialEq)]
pub struct Hotspots {
    /// One entry per tested window, in input order.
    pub tests: Vec<WindowTest>,
    /// Merged hotspot islands.
    pub islands: Vec<Island>,
    /// Whether the negative-binomial model was rejected by the likelihood-ratio test (or could not
    /// be fitted), so Poisson is used.
    pub nb_fallback: bool,
    /// Estimated negative-binomial size parameter `r`, if estimated.
    pub nb_size: Option<f64>,
    /// Background rate per callable base of the negative-binomial fit (None on fallback).
    pub nb_rate: Option<f64>,
}

fn ln_gamma(x: f64) -> f64 {
    const C0: f64 = 0.999_999_999_999_809_9;
    const COEFFS: [f64; 8] = [
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        let s = (std::f64::consts::PI * x).sin();
        return std::f64::consts::PI.ln() - s.abs().ln() - ln_gamma(1.0 - x);
    }
    let z = x - 1.0;
    let mut sum = C0;
    for (i, &c) in COEFFS.iter().enumerate() {
        sum += c / (z + (i + 1) as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + sum.ln()
}

fn gser(a: f64, x: f64) -> f64 {
    let gln = ln_gamma(a);
    let pre = (-x + a * x.ln() - gln).exp();
    if pre == 0.0 {
        return 0.0;
    }
    let mut ap = a;
    let mut sum = 1.0 / a;
    let mut del = sum;
    for _ in 0..MAX_IT {
        ap += 1.0;
        del *= x / ap;
        sum += del;
        if del.abs() < sum.abs() * EPS {
            break;
        }
    }
    (sum * pre).clamp(0.0, 1.0)
}

fn gcf(a: f64, x: f64) -> f64 {
    let gln = ln_gamma(a);
    let pre = (-x + a * x.ln() - gln).exp();
    if pre == 0.0 {
        return 0.0;
    }
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / FPMIN;
    let mut d = if b.abs() < FPMIN {
        1.0 / FPMIN
    } else {
        1.0 / b
    };
    let mut h = d;
    for i in 1..=MAX_IT {
        let fi = i as f64;
        let an = -fi * (fi - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = b + an / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    (pre * h).clamp(0.0, 1.0)
}

fn gamma_p(a: f64, x: f64) -> f64 {
    if a <= 0.0 || x <= 0.0 {
        return 0.0;
    }
    if x < a + 1.0 {
        gser(a, x)
    } else {
        (1.0 - gcf(a, x)).clamp(0.0, 1.0)
    }
}

fn betacf(a: f64, b: f64, x: f64) -> f64 {
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAX_IT {
        let fm = m as f64;
        let m2 = 2.0 * fm;
        let aa = fm * (b - fm) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + fm) * (qab + fm) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

fn beta_i(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let log_bt = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln();
    let bt = log_bt.exp();
    if x > (a + 1.0) / (a + b + 2.0) {
        if bt == 0.0 {
            return 1.0;
        }
        (1.0 - bt * betacf(b, a, 1.0 - x) / b).clamp(0.0, 1.0)
    } else {
        if bt == 0.0 {
            return 0.0;
        }
        (bt * betacf(a, b, x) / a).clamp(0.0, 1.0)
    }
}

/// Upper-tail Poisson probability `P(X >= k)` for `X ~ Poisson(lambda)`.
pub fn poisson_tail(k: u64, lambda: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if lambda <= 0.0 || lambda.is_nan() {
        return 0.0;
    }
    gamma_p(k as f64, lambda)
}

/// Upper-tail negative-binomial probability `P(X >= k)` for given `mean` and `size`.
pub fn nb_tail(k: u64, mean: f64, size: f64) -> f64 {
    if k == 0 {
        return 1.0;
    }
    if mean <= 0.0 || mean.is_nan() || size <= 0.0 || size.is_nan() {
        return 0.0;
    }
    let p = size / (size + mean);
    beta_i(k as f64, size, (1.0 - p).clamp(0.0, 1.0))
}

/// Benjamini-Hochberg adjusted q-values in input order.
pub fn bh_adjust(p: &[f64]) -> Vec<f64> {
    let m = p.len();
    if m == 0 {
        return Vec::new();
    }
    let mut indexed: Vec<(usize, f64)> = p.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut running = 1.0f64;
    let mf = m as f64;
    let mut adjusted = vec![0.0; m];
    for (rank0, &(orig_idx, pv)) in indexed.iter().enumerate().rev() {
        let rank = (rank0 + 1) as f64;
        let val = (pv * mf / rank).min(1.0);
        if val < running {
            running = val;
        }
        if let Some(slot) = adjusted.get_mut(orig_idx) {
            *slot = running;
        }
    }
    adjusted
}

fn nm_eval(f: &dyn Fn(&[f64]) -> f64, x: &[f64], evals: &mut usize) -> f64 {
    *evals += 1;
    let v = f(x);
    if v.is_finite() {
        v
    } else {
        f64::INFINITY
    }
}

fn nelder_mead(f: &dyn Fn(&[f64]) -> f64, x0: &[f64]) -> (Vec<f64>, f64) {
    let n = x0.len();
    let mut evals = 0usize;

    let mut simplex: Vec<(Vec<f64>, f64)> = Vec::with_capacity(n + 1);
    simplex.push((x0.to_vec(), nm_eval(f, x0, &mut evals)));
    for i in 0..n {
        let mut v = x0.to_vec();
        if let Some(slot) = v.get_mut(i) {
            *slot += NM_STEP;
        }
        let val = nm_eval(f, &v, &mut evals);
        simplex.push((v, val));
    }
    if n == 0 {
        return simplex.swap_remove(0);
    }

    loop {
        simplex.sort_by(|a, b| a.1.total_cmp(&b.1));
        let f0 = simplex[0].1;
        let fn_ = simplex[n].1;
        let f_conv = fn_ - f0 <= NM_FTOL * (1.0 + f0.abs());
        let x_conv = simplex[1..].iter().all(|(v, _)| {
            v.iter()
                .zip(&simplex[0].0)
                .all(|(a, b)| (a - b).abs() <= NM_XTOL)
        });
        if evals >= NM_MAX_EVALS || (f_conv && x_conv) {
            break;
        }

        let mut c = vec![0.0; n];
        for (v, _) in &simplex[..n] {
            for (cj, &vj) in c.iter_mut().zip(v) {
                *cj += vj;
            }
        }
        let nf = n as f64;
        for cj in &mut c {
            *cj /= nf;
        }
        let w = simplex[n].0.clone();

        let xr: Vec<f64> = c.iter().zip(&w).map(|(&cj, &wj)| cj + (cj - wj)).collect();
        let fr = nm_eval(f, &xr, &mut evals);
        if f0 <= fr && fr < simplex[n - 1].1 {
            simplex[n] = (xr, fr);
            continue;
        }
        if fr < f0 {
            let xe: Vec<f64> = c
                .iter()
                .zip(&w)
                .map(|(&cj, &wj)| cj + 2.0 * (cj - wj))
                .collect();
            let fe = nm_eval(f, &xe, &mut evals);
            simplex[n] = if fe < fr { (xe, fe) } else { (xr, fr) };
            continue;
        }
        if fr < fn_ {
            let xc: Vec<f64> = c
                .iter()
                .zip(&xr)
                .map(|(&cj, &xrj)| cj + 0.5 * (xrj - cj))
                .collect();
            let fc = nm_eval(f, &xc, &mut evals);
            if fc <= fr {
                simplex[n] = (xc, fc);
                continue;
            }
        } else {
            let xc: Vec<f64> = c
                .iter()
                .zip(&w)
                .map(|(&cj, &wj)| cj + 0.5 * (wj - cj))
                .collect();
            let fc = nm_eval(f, &xc, &mut evals);
            if fc < fn_ {
                simplex[n] = (xc, fc);
                continue;
            }
        }

        let v0 = simplex[0].0.clone();
        for (v, val) in &mut simplex[1..] {
            for (vj, &v0j) in v.iter_mut().zip(&v0) {
                *vj = v0j + 0.5 * (*vj - v0j);
            }
            *val = nm_eval(f, v, &mut evals);
        }
    }

    simplex.swap_remove(0)
}

/// ln P(X = x), X ~ NB(mean mu, size r).
fn nb_ln_pmf(x: u64, mu: f64, r: f64) -> f64 {
    if r <= 0.0 || mu < 0.0 {
        return f64::NEG_INFINITY;
    }
    if x == 0 {
        return -r * (mu / r).ln_1p();
    }
    if mu == 0.0 {
        return f64::NEG_INFINITY;
    }
    let mut s = 0.0;
    for j in 0..x {
        s += (r + j as f64).ln();
    }
    s - ln_gamma((x + 1) as f64) - r * (mu / r).ln_1p() + (x as f64) * (mu.ln() - (r + mu).ln())
}

/// ln P(X < c), X ~ NB(mean mu, size r), c >= 1: sum of the pmf from 0 in log space.
fn nb_ln_cdf_below(c: u64, mu: f64, r: f64) -> f64 {
    if c == 0 || r <= 0.0 || mu < 0.0 {
        return f64::NEG_INFINITY;
    }
    if mu == 0.0 {
        return 0.0;
    }
    let mut lp = -r * (mu / r).ln_1p();
    let mut max_lp = lp;
    let mut sum_exp = 1.0;
    let ln_p = mu.ln() - (r + mu).ln();
    for k in 0..c - 1 {
        let kf = k as f64;
        lp += ((kf + r) / (kf + 1.0)).ln() + ln_p;
        if lp > max_lp {
            sum_exp = sum_exp * (max_lp - lp).exp() + 1.0;
            max_lp = lp;
        } else {
            sum_exp += (lp - max_lp).exp();
        }
    }
    max_lp + sum_exp.ln()
}

fn pois_ln_pmf(x: u64, mu: f64) -> f64 {
    if mu < 0.0 {
        return f64::NEG_INFINITY;
    }
    if x == 0 {
        return -mu;
    }
    if mu == 0.0 {
        return f64::NEG_INFINITY;
    }
    (x as f64) * mu.ln() - mu - ln_gamma((x + 1) as f64)
}

fn pois_ln_cdf_below(c: u64, mu: f64) -> f64 {
    if c == 0 || mu < 0.0 {
        return f64::NEG_INFINITY;
    }
    if mu == 0.0 {
        return 0.0;
    }
    let mut lp = -mu;
    let mut max_lp = lp;
    let mut sum_exp = 1.0;
    let ln_mu = mu.ln();
    for k in 0..c - 1 {
        lp += ln_mu - ((k + 1) as f64).ln();
        if lp > max_lp {
            sum_exp = sum_exp * (max_lp - lp).exp() + 1.0;
            max_lp = lp;
        } else {
            sum_exp += (lp - max_lp).exp();
        }
    }
    max_lp + sum_exp.ln()
}

fn lr_pvalue(lr: f64) -> f64 {
    0.5 * (1.0 - gamma_p(0.5, lr / 2.0))
}

fn is_high(q_nb: Option<f64>) -> bool {
    matches!(q_nb, Some(q) if q <= Q_LEVEL)
}

fn build_islands(windows: &[Window], tests: &[WindowTest]) -> Vec<Island> {
    let mut islands = Vec::new();
    let mut current: Option<(usize, Island)> = None;

    for test in tests {
        if test.q_poisson > Q_LEVEL {
            if let Some((_, island)) = current.take() {
                islands.push(island);
            }
            continue;
        }
        let Some(win) = windows.get(test.window) else {
            continue;
        };
        if let Some((prev_idx, island)) = current.as_mut() {
            if *prev_idx + 1 == test.window
                && island.contig == win.contig
                && island.end == win.start
            {
                *prev_idx = test.window;
                island.end = win.end;
                island.n_sites += win.n_sites;
                island.expected += test.expected;
                island.q_poisson = island.q_poisson.min(test.q_poisson);
                island.q_nb = match (island.q_nb, test.q_nb) {
                    (Some(a), Some(b)) => Some(a.min(b)),
                    _ => None,
                };
                if is_high(test.q_nb) {
                    island.confidence = Confidence::High;
                }
                continue;
            }
        }
        if let Some((_, island)) = current.take() {
            islands.push(island);
        }
        let confidence = if is_high(test.q_nb) {
            Confidence::High
        } else {
            Confidence::Possible
        };
        current = Some((
            test.window,
            Island {
                contig: win.contig,
                start: win.start,
                end: win.end,
                n_sites: win.n_sites,
                expected: test.expected,
                q_poisson: test.q_poisson,
                q_nb: test.q_nb,
                confidence,
            },
        ));
    }

    if let Some((_, island)) = current {
        islands.push(island);
    }
    islands
}

struct NbFit {
    /// Negative binomial rejected (or not estimable): Poisson is used.
    fallback: bool,
    /// Fitted size `r` (None on fallback).
    size: Option<f64>,
    /// Fitted background rate per callable base (None on fallback).
    rate: Option<f64>,
}

const NB_FALLBACK: NbFit = NbFit {
    fallback: true,
    size: None,
    rate: None,
};

fn truncated_nll(
    bg: &[(u64, f64, Option<u64>)],
    rate: f64,
    ln_pmf: impl Fn(u64, f64) -> f64,
    ln_cdf_below: impl Fn(u64, f64) -> f64,
) -> f64 {
    if !rate.is_finite() || rate <= 0.0 {
        return f64::INFINITY;
    }
    let mut sum = 0.0;
    for &(x, cal, cutoff) in bg {
        let mu = rate * cal;
        let lp = ln_pmf(x, mu);
        let lc = cutoff.map_or(0.0, |c| ln_cdf_below(c, mu));
        let term = lp - lc;
        if !term.is_finite() {
            return f64::INFINITY;
        }
        sum += term;
    }
    -sum
}

fn fit_background(
    tested: &[(usize, &Window)],
    expected: &[f64],
    p_poisson: &[f64],
    q_poisson: &[f64],
    lambda0: f64,
) -> NbFit {
    let sig: Vec<bool> = q_poisson.iter().map(|&q| q <= Q_LEVEL).collect();
    let mut t_max = 0.0_f64;
    let mut any_sig = false;
    for (&is_sig, &p) in sig.iter().zip(p_poisson) {
        if is_sig {
            any_sig = true;
            if p > t_max {
                t_max = p;
            }
        }
    }
    let trunc_p = if any_sig && t_max > 0.0 {
        Some(t_max)
    } else {
        None
    };

    let mut bg: Vec<(u64, f64, Option<u64>)> = Vec::new();
    for ((&(_, w), &exp), &is_sig) in tested.iter().zip(expected).zip(&sig) {
        if is_sig {
            continue;
        }
        let cutoff = trunc_p.map(|t| {
            let mut c = w.n_sites + 1;
            while poisson_tail(c, exp) > t {
                c += 1;
            }
            c
        });
        bg.push((w.n_sites, w.callable as f64, cutoff));
    }

    let total_x: u128 = bg.iter().map(|&(x, _, _)| x as u128).sum();
    if bg.len() < 2 || total_x == 0 {
        return NB_FALLBACK;
    }

    let sum_cal: f64 = bg.iter().map(|&(_, cal, _)| cal).sum();
    let rate0 = (total_x as f64) / sum_cal;
    let count = bg.len() as f64;
    let cal_bar = sum_cal / count;
    let d: Vec<f64> = bg
        .iter()
        .map(|&(x, cal, _)| (x as f64) * cal_bar / cal)
        .collect();
    let m = d.iter().sum::<f64>() / count;
    let mut sq_sum = 0.0;
    for &di in &d {
        let diff = di - m;
        sq_sum += diff * diff;
    }
    let v = sq_sum / count;
    let r0 = if v > m { (m * m) / (v - m) } else { m };

    let nll_nb = |rate: f64, r: f64| -> f64 {
        if !r.is_finite() || r <= 0.0 {
            return f64::INFINITY;
        }
        truncated_nll(
            &bg,
            rate,
            |x, mu| nb_ln_pmf(x, mu, r),
            |c, mu| nb_ln_cdf_below(c, mu, r),
        )
    };
    let nll_poisson = |rate: f64| truncated_nll(&bg, rate, pois_ln_pmf, pois_ln_cdf_below);

    let ln_rate0 = rate0.ln();
    let ln_r0 = r0.ln();
    let (nb_params, mut nll_nb_val) =
        nelder_mead(&|p| nll_nb(p[0].exp(), p[1].exp()), &[ln_rate0, ln_r0]);
    let mut rate_nb = nb_params[0].exp();
    let mut r_nb = nb_params[1].exp();
    if rate_nb > lambda0 {
        let (r_params, val) = nelder_mead(&|p| nll_nb(lambda0, p[0].exp()), &[ln_r0]);
        rate_nb = lambda0;
        r_nb = r_params[0].exp();
        nll_nb_val = val;
    }

    let (pois_params, mut nll_pois_val) = nelder_mead(&|p| nll_poisson(p[0].exp()), &[ln_rate0]);
    if pois_params[0].exp() > lambda0 {
        nll_pois_val = nll_poisson(lambda0);
    }

    let lr = (2.0 * (nll_pois_val - nll_nb_val)).max(0.0);
    if lr_pvalue(lr) <= Q_LEVEL {
        NbFit {
            fallback: false,
            size: Some(r_nb),
            rate: Some(rate_nb),
        }
    } else {
        NB_FALLBACK
    }
}

/// Tests unmasked windows with `callable > 0` for mutation hotspots and merges adjacent hits.
pub fn hotspots(windows: &[Window], model: HotspotModel) -> Hotspots {
    let tested: Vec<(usize, &Window)> = windows
        .iter()
        .enumerate()
        .filter(|(_, w)| !w.masked && w.callable > 0)
        .collect();
    if tested.is_empty() {
        return Hotspots {
            tests: Vec::new(),
            islands: Vec::new(),
            nb_fallback: true,
            nb_size: None,
            nb_rate: None,
        };
    }

    let total_sites: u128 = tested.iter().map(|(_, w)| w.n_sites as u128).sum();
    let total_callable: u128 = tested.iter().map(|(_, w)| w.callable as u128).sum();
    let lambda0 = (total_sites as f64) / (total_callable as f64);

    let expected: Vec<f64> = tested
        .iter()
        .map(|(_, w)| lambda0 * (w.callable as f64))
        .collect();
    let p_poisson: Vec<f64> = tested
        .iter()
        .zip(&expected)
        .map(|((_, w), &exp)| poisson_tail(w.n_sites, exp))
        .collect();
    let q_poisson = bh_adjust(&p_poisson);

    let (nb_fallback, nb_size, nb_rate, p_nb, q_nb) = match model {
        HotspotModel::Poisson => (false, None, None, None, None),
        HotspotModel::Both => {
            let fit = fit_background(&tested, &expected, &p_poisson, &q_poisson, lambda0);
            let p_vals = match (fit.size, fit.rate) {
                (Some(r), Some(rate)) => tested
                    .iter()
                    .map(|(_, w)| nb_tail(w.n_sites, rate * (w.callable as f64), r))
                    .collect(),
                _ => p_poisson.clone(),
            };
            let q_vals = bh_adjust(&p_vals);
            (fit.fallback, fit.size, fit.rate, Some(p_vals), Some(q_vals))
        }
    };

    let tests: Vec<WindowTest> = (0..tested.len())
        .filter_map(|i| {
            let &(win_idx, _) = tested.get(i)?;
            let exp = *expected.get(i)?;
            let pp = *p_poisson.get(i)?;
            let qp = *q_poisson.get(i)?;
            let p_nb_i = p_nb.as_ref().and_then(|v| v.get(i).copied());
            let q_nb_i = q_nb.as_ref().and_then(|v| v.get(i).copied());
            Some(WindowTest {
                window: win_idx,
                expected: exp,
                p_poisson: pp,
                q_poisson: qp,
                p_nb: p_nb_i,
                q_nb: q_nb_i,
            })
        })
        .collect();

    let islands = build_islands(windows, &tests);
    Hotspots {
        tests,
        islands,
        nb_fallback,
        nb_size,
        nb_rate,
    }
}

/// Renders hotspot islands as TSV with header.
pub fn render_tsv(reference: &Reference, hs: &Hotspots) -> String {
    let contigs = reference.contigs();
    let mut out = String::from(TSV_HEADER);
    for island in &hs.islands {
        let Some(contig) = contigs.get(island.contig) else {
            continue;
        };
        let fold = if island.expected > 0.0 {
            (island.n_sites as f64) / island.expected
        } else {
            0.0
        };
        let q_nb = match island.q_nb {
            Some(q) => format!("{q:.3e}"),
            None => String::new(),
        };
        let name = &contig.name;
        let start = island.start;
        let end = island.end;
        let sites = island.n_sites;
        let qp = island.q_poisson;
        let conf = island.confidence.as_str();
        let _ = writeln!(
            out,
            "{name}\t{start}\t{end}\t{sites}\t{fold:.3}\t{qp:.3e}\t{q_nb}\t{conf}"
        );
    }
    out
}

/// Renders hotspot islands as 4-column BED without header.
pub fn render_bed(reference: &Reference, hs: &Hotspots) -> String {
    let contigs = reference.contigs();
    let mut out = String::new();
    for island in &hs.islands {
        let Some(contig) = contigs.get(island.contig) else {
            continue;
        };
        let name = &contig.name;
        let start = island.start;
        let end = island.end;
        let conf = island.confidence.as_str();
        let _ = writeln!(out, "{name}\t{start}\t{end}\t{conf}");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn win(contig: usize, i: usize, w: usize, n_sites: u64, callable: u64) -> Window {
        Window {
            contig,
            start: i * w,
            end: (i + 1) * w,
            n_sites,
            callable,
            masked: false,
        }
    }

    fn planted_windows(w: usize, callable: u64) -> Vec<Window> {
        (0..200)
            .map(|i| {
                let n_sites = if (50..=52).contains(&i) { 40 } else { 2 };
                win(0, i, w, n_sites, callable)
            })
            .collect()
    }

    fn assert_rel(got: f64, expected: f64, tol: f64) {
        assert!(
            (got - expected).abs() <= expected.abs() * tol,
            "got {got}, expected {expected}"
        );
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn poisson_tail() {
        assert!((super::poisson_tail(5, 1.0) - 0.0036598468).abs() < 1e-9);
        assert_eq!(super::poisson_tail(0, 2.0), 1.0);
        assert!((super::poisson_tail(1, 2.5) - 0.9179150014).abs() < 1e-9);
        assert_rel(super::poisson_tail(30, 3.0), 4.277047721e-20, 1e-6);
        assert_rel(super::poisson_tail(100, 10.0), 5.398589728e-63, 1e-6);
    }

    #[test]
    fn nb_tail_values() {
        assert_rel(nb_tail(25, 5.0, 1.25), 0.006490682972, 1e-6);
        assert_rel(nb_tail(40, 2.5, 0.5), 1.40439967848e-4, 1e-6);
        assert_rel(nb_tail(3, 2.0, 4.0), 0.3196159122, 1e-6);
        assert_rel(nb_tail(1, 0.5, 2.0), 0.36, 1e-6);
    }

    #[test]
    fn bh_adjust() {
        let got = super::bh_adjust(&[0.01, 0.04, 0.03, 0.005]);
        let expected = [0.02, 0.04, 0.04, 0.02];
        assert_eq!(got.len(), expected.len());
        for (a, b) in got.iter().zip(expected.iter()) {
            assert!((a - b).abs() < 1e-12, "got {a}, expected {b}");
        }
        assert!(super::bh_adjust(&[]).is_empty());
    }

    #[test]
    fn nb_fallback() {
        let wins: Vec<Window> = (0..100).map(|i| win(0, i, 1_000, 5, 1_000)).collect();
        let hs = hotspots(&wins, HotspotModel::Both);
        assert!(hs.nb_fallback);
        assert!(hs.nb_size.is_none());
        assert!(hs.nb_rate.is_none());
        assert!(hs.islands.is_empty());
    }

    #[test]
    fn planted_hotspot() {
        let wins = planted_windows(10_000, 10_000);
        let hs = hotspots(&wins, HotspotModel::Both);
        assert!(hs.nb_rate.is_none());
        assert_eq!(hs.islands.len(), 1);
        assert_eq!(hs.islands[0].start, 500_000);
        assert_eq!(hs.islands[0].end, 530_000);
        assert_eq!(hs.islands[0].n_sites, 120);
        assert_eq!(hs.islands[0].confidence, Confidence::High);
    }

    #[test]
    fn planted_hotspot_small_windows() {
        let wins = planted_windows(1_000, 1_000);
        let hs = hotspots(&wins, HotspotModel::Both);
        assert_eq!(hs.islands.len(), 1);
        assert_eq!(hs.islands[0].start, 50_000);
        assert_eq!(hs.islands[0].end, 53_000);
        assert_eq!(hs.islands[0].n_sites, 120);
        assert_eq!(hs.islands[0].confidence, Confidence::High);
    }

    #[test]
    fn poisson_only_island() {
        let mut wins: Vec<Window> = (0..100).map(|i| win(0, i, 1_000, 0, 1_000)).collect();
        wins.extend((100..200).map(|i| win(0, i, 1_000, 10, 1_000)));
        wins.push(win(0, 200, 1_000, 25, 1_000));
        let hs = hotspots(&wins, HotspotModel::Both);
        assert!(!hs.nb_fallback);
        assert_rel(hs.nb_size.unwrap(), 0.275879, 1e-3);
        assert_eq!(hs.islands.len(), 1);
        assert_eq!(hs.islands[0].start, 200_000);
        assert_eq!(hs.islands[0].end, 201_000);
        assert_eq!(hs.islands[0].confidence, Confidence::Possible);
    }

    #[test]
    fn masked_windows_ignored() {
        let mut wins = planted_windows(10_000, 10_000);
        wins[51].masked = true;
        let hs = hotspots(&wins, HotspotModel::Both);
        assert_eq!(hs.tests.len(), 199);
        assert_eq!(hs.islands.len(), 2);
        assert_eq!(hs.islands[0].start, 500_000);
        assert_eq!(hs.islands[0].end, 510_000);
        assert_eq!(hs.islands[0].confidence, Confidence::High);
        assert_eq!(hs.islands[1].start, 520_000);
        assert_eq!(hs.islands[1].end, 530_000);
        assert_eq!(hs.islands[1].confidence, Confidence::High);
    }

    #[test]
    fn islands_merge_adjacent_only() {
        let wins: Vec<Window> = (0..100)
            .map(|i| {
                let n_sites = if matches!(i, 10 | 11 | 13) { 40 } else { 1 };
                win(0, i, 10_000, n_sites, 10_000)
            })
            .collect();
        let hs = hotspots(&wins, HotspotModel::Both);
        assert_eq!(hs.islands.len(), 2);
        assert_eq!(hs.islands[0].start, 100_000);
        assert_eq!(hs.islands[0].end, 120_000);
        assert_eq!(hs.islands[1].start, 130_000);
        assert_eq!(hs.islands[1].end, 140_000);
    }

    #[test]
    fn poisson_model_only() {
        let wins = planted_windows(10_000, 10_000);
        let hs = hotspots(&wins, HotspotModel::Poisson);
        assert!(hs.nb_rate.is_none());
        assert_eq!(hs.islands.len(), 1);
        assert_eq!(hs.islands[0].confidence, Confidence::Possible);
        assert!(hs.islands[0].q_nb.is_none());
        assert!(hs.tests.iter().all(|t| t.p_nb.is_none()));
    }

    #[test]
    fn render_formats() {
        let reference = Reference::from_records(vec![("chr".into(), vec![b'A'; 10])]);
        let wins = planted_windows(10_000, 10_000);
        let hs = hotspots(&wins, HotspotModel::Both);
        let tsv = render_tsv(&reference, &hs);
        let (header, body) = tsv.split_once('\n').unwrap();
        assert_eq!(
            header,
            "contig\tstart0\tend0\tn_sites\tfold\tq_poisson\tq_nb\tconfidence"
        );
        assert!(body.starts_with("chr\t500000\t530000\t120\t"));
        assert!(body.ends_with("\thigh_confidence\n"));
        let bed = render_bed(&reference, &hs);
        assert_eq!(bed, "chr\t500000\t530000\thigh_confidence\n");
    }

    fn fixture_windows(name: &str) -> Vec<Window> {
        let path = crate::testutil::data(&format!("hotspots/{name}.txt"));
        let text = std::fs::read_to_string(path).unwrap();
        text.split_whitespace()
            .enumerate()
            .map(|(i, tok)| win(0, i, 1_000, tok.parse().unwrap(), 1_000))
            .collect()
    }

    #[test]
    fn nb_joint_background() {
        let wins = fixture_windows("nb_background");
        let hs = hotspots(&wins, HotspotModel::Both);
        assert!(!hs.nb_fallback);
        assert_rel(hs.nb_size.unwrap(), 0.523848, 1e-3);
        assert_rel(hs.nb_rate.unwrap(), 1083.0 / 500_000.0, 1e-9);
        assert_eq!(hs.islands.len(), 31);
        for island in &hs.islands {
            assert_ne!(island.confidence, Confidence::High);
        }
    }

    #[test]
    fn nb_joint_five_hotspots() {
        let wins = fixture_windows("nb_five_hotspots");
        let hs = hotspots(&wins, HotspotModel::Both);
        assert!(!hs.nb_fallback);
        assert_rel(hs.nb_size.unwrap(), 1.912648, 1e-3);
        assert_rel(hs.nb_rate.unwrap(), 0.00182276294, 1e-3);
        assert_eq!(hs.islands.len(), 9);
        let high_starts: Vec<usize> = hs
            .islands
            .iter()
            .filter(|i| i.confidence == Confidence::High)
            .map(|i| i.start)
            .collect();
        assert_eq!(
            high_starts,
            [45_000, 50_000, 150_000, 250_000, 350_000, 450_000]
        );
    }

    #[test]
    fn nb_joint_variable_callable() {
        let mut wins = fixture_windows("nb_five_hotspots");
        for (i, w) in wins.iter_mut().enumerate() {
            w.callable = if i % 2 == 0 { 1_000 } else { 500 };
        }
        let hs = hotspots(&wins, HotspotModel::Both);
        assert_rel(hs.nb_size.unwrap(), 1.765444, 1e-3);
        assert_rel(hs.nb_rate.unwrap(), 0.00253104218, 1e-3);
        assert_eq!(hs.islands.len(), 10);
        let high_starts: Vec<usize> = hs
            .islands
            .iter()
            .filter(|i| i.confidence == Confidence::High)
            .map(|i| i.start)
            .collect();
        assert_eq!(
            high_starts,
            [45_000, 50_000, 65_000, 150_000, 250_000, 350_000, 450_000]
        );
    }

    #[test]
    fn ln_pmf_values() {
        let p = pois_ln_pmf(5, 2.0);
        assert!((p - (-3.321755)).abs() < 1e-6, "got {p}");
        let nb_large = nb_ln_pmf(5, 2.0, 1e12);
        assert!((nb_large - p).abs() < 1e-6, "got {nb_large}, pois {p}");
        let nb = nb_ln_pmf(2, 2.0, 1.0);
        assert!((nb - (4.0_f64 / 27.0).ln()).abs() < 1e-12, "got {nb}");
    }

    #[test]
    fn ln_cdf_below_values() {
        let nb = nb_ln_cdf_below(3, 2.0, 1.0);
        assert!((nb - (19.0_f64 / 27.0).ln()).abs() < 1e-12, "got {nb}");
        let pois = pois_ln_cdf_below(3, 2.0);
        let expected = (5.0 * (-2.0_f64).exp()).ln();
        assert!((pois - expected).abs() < 1e-12, "got {pois}");
        let large = pois_ln_cdf_below(1_200, 1_000.0);
        assert!(
            large.is_finite() && large > -1e-6 && large <= 0.0,
            "got {large}"
        );
    }

    #[test]
    #[allow(clippy::float_cmp)]
    fn lr_pvalue_values() {
        assert_eq!(lr_pvalue(0.0), 0.5);
        let p = lr_pvalue(2.705543454);
        assert!((p - 0.05).abs() < 1e-6, "got {p}");
    }

    #[test]
    fn nelder_mead_quadratic() {
        let (xy, _) = nelder_mead(
            &|p| (p[0] - 1.0).powi(2) + (p[1] + 2.0).powi(2),
            &[0.0, 0.0],
        );
        assert!((xy[0] - 1.0).abs() < 1e-6, "got x={}", xy[0]);
        assert!((xy[1] + 2.0).abs() < 1e-6, "got y={}", xy[1]);
        let (x, _) = nelder_mead(&|p| (p[0] - 3.0).powi(2), &[0.0]);
        assert!((x[0] - 3.0).abs() < 1e-6, "got x={}", x[0]);
    }
}
