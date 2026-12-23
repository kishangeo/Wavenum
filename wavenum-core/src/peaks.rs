//! Peak finding (scipy.signal.find_peaks equivalent) and Gaussian / Lorentzian / Voigt fitting.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::util::{argsort, diff, median, min_max, round_half_even, Res};
use nalgebra::{DMatrix, DVector};
use num_complex::Complex64;
use serde::Serialize;
use std::f64::consts::PI;

pub struct Found {
    pub idx: Vec<usize>,
    pub prominence: Vec<f64>,
    pub left_base: Vec<usize>,
    pub right_base: Vec<usize>,
}

fn local_maxima(x: &[f64]) -> Vec<usize> {
    let n = x.len();
    let mut out = Vec::new();
    if n < 3 {
        return out;
    }
    let (mut i, i_max) = (1, n - 1);
    while i < i_max {
        if x[i - 1] < x[i] {
            let mut ahead = i + 1;
            while ahead < i_max && x[ahead] == x[i] {
                ahead += 1;
            }
            if x[ahead] < x[i] {
                out.push((i + ahead - 1) / 2);
                i = ahead;
            }
        }
        i += 1;
    }
    out
}

fn prominences(x: &[f64], peaks: &[usize]) -> (Vec<f64>, Vec<usize>, Vec<usize>) {
    let n = x.len();
    let (mut p, mut lb, mut rb) = (Vec::new(), Vec::new(), Vec::new());
    for &pk in peaks {
        let (mut left_min, mut left_base) = (x[pk], pk);
        let mut i = pk as isize;
        while i >= 0 && x[i as usize] <= x[pk] {
            if x[i as usize] < left_min {
                left_min = x[i as usize];
                left_base = i as usize;
            }
            i -= 1;
        }
        let (mut right_min, mut right_base) = (x[pk], pk);
        let mut i = pk;
        while i < n && x[i] <= x[pk] {
            if x[i] < right_min {
                right_min = x[i];
                right_base = i;
            }
            i += 1;
        }
        p.push(x[pk] - left_min.max(right_min));
        lb.push(left_base);
        rb.push(right_base);
    }
    (p, lb, rb)
}

/// scipy.signal.find_peaks with height (minimum), distance (samples) and prominence (minimum).
pub fn find_peaks(x: &[f64], height: Option<f64>, distance: Option<usize>, prominence: Option<f64>) -> Found {
    let mut peaks = local_maxima(x);
    if let Some(h) = height {
        peaks.retain(|&p| x[p] >= h);
    }
    if let Some(d) = distance {
        if d > 1 && peaks.len() > 1 {
            let pr: Vec<f64> = peaks.iter().map(|&p| x[p]).collect();
            let order = argsort(&pr);
            let mut keep = vec![true; peaks.len()];
            for &j in order.iter().rev() {
                if !keep[j] {
                    continue;
                }
                let mut k = j as isize - 1;
                while k >= 0 && peaks[j] - peaks[k as usize] < d {
                    keep[k as usize] = false;
                    k -= 1;
                }
                let mut k = j + 1;
                while k < peaks.len() && peaks[k] - peaks[j] < d {
                    keep[k] = false;
                    k += 1;
                }
            }
            peaks = peaks.into_iter().zip(keep).filter(|(_, k)| *k).map(|(p, _)| p).collect();
        }
    }
    let (mut prom, mut lb, mut rb) = prominences(x, &peaks);
    if let Some(pmin) = prominence {
        let keep: Vec<bool> = prom.iter().map(|&p| p >= pmin).collect();
        let f = |v: Vec<usize>| v.into_iter().zip(&keep).filter(|(_, k)| **k).map(|(a, _)| a).collect::<Vec<_>>();
        peaks = f(peaks);
        lb = f(lb);
        rb = f(rb);
        prom = prom.into_iter().zip(&keep).filter(|(_, k)| **k).map(|(a, _)| a).collect();
    }
    Found { idx: peaks, prominence: prom, left_base: lb, right_base: rb }
}

/// scipy.signal.peak_widths at rel_height = 0.5 (in samples).
pub fn widths(x: &[f64], f: &Found) -> Vec<f64> {
    f.idx
        .iter()
        .enumerate()
        .map(|(k, &pk)| {
            let h = x[pk] - f.prominence[k] * 0.5;
            let mut i = pk;
            while f.left_base[k] < i && h < x[i] {
                i -= 1;
            }
            let mut left = i as f64;
            if x[i] < h {
                left += (h - x[i]) / (x[i + 1] - x[i]);
            }
            let mut i = pk;
            while i < f.right_base[k] && h < x[i] {
                i += 1;
            }
            let mut right = i as f64;
            if x[i] < h {
                right -= (h - x[i]) / (x[i - 1] - x[i]);
            }
            right - left
        })
        .collect()
}

#[derive(Serialize, Debug, Clone)]
pub struct PeakOut {
    pub x: f64,
    pub y: f64,
    pub fwhm: f64,
}

/// prominence / height are fractions of the intensity range; distance is in x units.
pub fn find(x: &[f64], y: &[f64], prominence: f64, height: f64, distance: f64) -> Vec<PeakOut> {
    let (lo, hi) = min_max(y);
    let rng = if hi > lo { hi - lo } else { 1.0 };
    let step = { let s = median(&diff(x).iter().map(|v| v.abs()).collect::<Vec<_>>()); if s > 0.0 { s } else { 1.0 } };
    let d = round_half_even(distance / step).max(1.0) as usize;
    let f = find_peaks(y, Some(lo + height * rng), Some(d), Some(prominence * rng));
    let w = widths(y, &f);
    f.idx.iter().zip(w).map(|(&i, wi)| PeakOut { x: x[i], y: y[i], fwhm: wi * (x[i + 1] - x[i - 1]) / 2.0 }).collect()
}

// ------------------------------------------------------------------ profiles

/// Faddeeva function w(z) for Im z >= 0, Humlicek (1982) W4 rational approximation (~1e-4 relative).
pub fn faddeeva(z: Complex64) -> Complex64 {
    let (x, y) = (z.re, z.im);
    let t = Complex64::new(y, -x);
    let s = x.abs() + y;
    if s >= 15.0 {
        t * 0.5641896 / (0.5 + t * t)
    } else if s >= 5.5 {
        let u = t * t;
        t * (1.410474 + u * 0.5641896) / (0.75 + u * (3.0 + u))
    } else if y >= 0.195 * x.abs() - 0.176 {
        (16.4955 + t * (20.20933 + t * (11.96482 + t * (3.778987 + t * 0.5642236))))
            / (16.4955 + t * (38.82363 + t * (39.27121 + t * (21.69274 + t * (6.699398 + t)))))
    } else {
        let u = t * t;
        u.exp()
            - t * (36183.31 - u * (3321.9905 - u * (1540.787 - u * (219.0313 - u * (35.76683 - u * (1.320522 - u * 0.56419))))))
                / (32066.6 - u * (24322.84 - u * (9022.228 - u * (2186.181 - u * (364.2191 - u * (61.57037 - u * (1.841439 - u)))))))
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Profile {
    Gaussian,
    Lorentzian,
    Voigt,
}

impl Profile {
    pub fn parse(s: &str) -> Res<Self> {
        match s {
            "gaussian" => Ok(Self::Gaussian),
            "lorentzian" => Ok(Self::Lorentzian),
            "voigt" => Ok(Self::Voigt),
            _ => Err(format!("Unknown profile '{s}'")),
        }
    }
    /// Area-normalised profile times amplitude (lmfit conventions; Voigt with gamma = sigma).
    pub fn eval(self, x: f64, amp: f64, c: f64, sig: f64) -> f64 {
        let d = x - c;
        match self {
            Self::Gaussian => amp / (sig * (2.0 * PI).sqrt()) * (-d * d / (2.0 * sig * sig)).exp(),
            Self::Lorentzian => amp / PI * sig / (d * d + sig * sig),
            Self::Voigt => {
                let z = Complex64::new(d, sig) / (sig * 2f64.sqrt());
                amp * faddeeva(z).re / (sig * (2.0 * PI).sqrt())
            }
        }
    }
    /// (d/d amp, d/d c, d/d sig) of `eval`: exact derivatives for the fitter.
    pub fn grad(self, x: f64, amp: f64, c: f64, sig: f64) -> (f64, f64, f64) {
        let d = x - c;
        match self {
            Self::Gaussian => {
                let u = (-d * d / (2.0 * sig * sig)).exp() / (sig * (2.0 * PI).sqrt());
                (u, amp * u * d / (sig * sig), amp * u * (d * d / (sig * sig * sig) - 1.0 / sig))
            }
            Self::Lorentzian => {
                let q = d * d + sig * sig;
                (sig / (PI * q), amp / PI * 2.0 * sig * d / (q * q), amp / PI * (d * d - sig * sig) / (q * q))
            }
            Self::Voigt => {
                let k = 1.0 / (sig * 2f64.sqrt());
                let z = Complex64::new(d, sig) * k;
                let w = faddeeva(z);
                // w'(z) = -2 z w(z) + 2i/sqrt(pi)
                let dw = -2.0 * z * w + Complex64::new(0.0, 2.0 / PI.sqrt());
                let n = 1.0 / (sig * (2.0 * PI).sqrt());
                let u = w.re * n;
                (u, amp * n * (dw * -k).re, amp * n * (dw * (-d * k / sig)).re - amp * u / sig)
            }
        }
    }
    pub fn fwhm(self, sig: f64) -> f64 {
        match self {
            Self::Gaussian => 2.0 * (2.0 * 2f64.ln()).sqrt() * sig,
            Self::Lorentzian => 2.0 * sig,
            Self::Voigt => 1.0692 * sig + (0.8664 * sig * sig + 5.545083 * sig * sig).sqrt(),
        }
    }
    pub fn height(self, amp: f64, sig: f64) -> f64 {
        self.eval(0.0, amp, 0.0, sig)
    }
}

// ------------------------------------------------------------------ bounded Levenberg-Marquardt

#[derive(Clone, Copy)]
enum Bound {
    Free,
    Min(f64),
    Both(f64, f64),
}

fn to_ext(q: f64, b: Bound) -> f64 {
    match b {
        Bound::Free => q,
        Bound::Min(lo) => lo - 1.0 + (q * q + 1.0).sqrt(),
        Bound::Both(lo, hi) => lo + (q.sin() + 1.0) * (hi - lo) / 2.0,
    }
}

fn to_int(p: f64, b: Bound) -> f64 {
    match b {
        Bound::Free => p,
        Bound::Min(lo) => ((p - lo + 1.0).powi(2) - 1.0).max(0.0).sqrt(),
        Bound::Both(lo, hi) => (2.0 * (p - lo) / (hi - lo) - 1.0).clamp(-1.0, 1.0).asin(),
    }
}

/// Minimise sum(residual(p)^2) over bounded parameters (MINUIT-style transforms, as lmfit does).
/// Restarts from the previous optimum until a fresh run no longer improves the fit.
/// `jac(p)` gives d residual / d p (n x m) in the bounded parameters.
type Jac<'a> = &'a dyn Fn(&[f64]) -> DMatrix<f64>;
fn levmar(p0: &[f64], bounds: &[Bound], resid: &dyn Fn(&[f64]) -> Vec<f64>, jac: Jac) -> Vec<f64> {
    let cost = |p: &[f64]| resid(p).iter().map(|v| v * v).sum::<f64>();
    let mut p = levmar_once(p0, bounds, resid, jac);
    let mut c = cost(&p);
    for _ in 0..20 {
        let pn = levmar_once(&p, bounds, resid, jac);
        let cn = cost(&pn);
        if !(cn < c * (1.0 - 1e-10)) {
            break;
        }
        p = pn;
        c = cn;
    }
    p
}

fn levmar_once(p0: &[f64], bounds: &[Bound], resid: &dyn Fn(&[f64]) -> Vec<f64>, jacf: Jac) -> Vec<f64> {
    let m = p0.len();
    let ext = |q: &[f64]| -> Vec<f64> { q.iter().zip(bounds).map(|(&v, &b)| to_ext(v, b)).collect() };
    let mut q: Vec<f64> = p0.iter().zip(bounds).map(|(&v, &b)| to_int(v, b)).collect();
    let mut r = resid(&ext(&q));
    let mut cost: f64 = r.iter().map(|v| v * v).sum();
    let mut lam = 1e-3;
    let mut small = 0;
    let mut scale: Vec<f64> = vec![0.0; m];
    for _ in 0..200 * (m + 1) {
        // exact Jacobian, chained through the bound transforms
        let mut jac = jacf(&ext(&q));
        for j in 0..m {
            let d = match bounds[j] {
                Bound::Free => 1.0,
                Bound::Min(_) => q[j] / (q[j] * q[j] + 1.0).sqrt(),
                Bound::Both(lo, hi) => q[j].cos() * (hi - lo) / 2.0,
            };
            jac.column_mut(j).scale_mut(d);
        }
        let jt = jac.transpose();
        let jtj = &jt * &jac;
        let g = &jt * DVector::from_column_slice(&r);
        // MINPACK-style scaling: the largest squared column norm seen so far
        for j in 0..m {
            scale[j] = scale[j].max(jtj[(j, j)]);
        }
        let mut improved = false;
        for _ in 0..30 {
            let mut a = jtj.clone();
            for j in 0..m {
                a[(j, j)] += lam * scale[j].max(1e-12);
            }
            let Some(step) = a.lu().solve(&(-&g)) else {
                lam *= 10.0;
                continue;
            };
            let qn: Vec<f64> = q.iter().zip(step.iter()).map(|(a, b)| a + b).collect();
            let rn = resid(&ext(&qn));
            let cn: f64 = rn.iter().map(|v| v * v).sum();
            if cn.is_finite() && cn < cost {
                let rel = (cost - cn) / cost.max(f64::MIN_POSITIVE);
                q = qn;
                r = rn;
                cost = cn;
                lam = (lam / 3.0).max(1e-12);
                improved = true;
                small = if rel < 1.5e-8 { small + 1 } else { 0 }; // MINPACK ftol, as lmfit and SciPy
                break;
            }
            lam *= 4.0;
        }
        if !improved || small >= 2 || cost == 0.0 {
            break;
        }
    }
    ext(&q)
}

#[derive(Serialize, Debug, Clone)]
pub struct FitRow {
    pub center: f64,
    pub height: f64,
    pub fwhm: f64,
    pub area: f64,
    pub r2: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub err: Option<RowErr>,
}

/// Standard errors of one peak; None where a parameter stopped at its limit or the data do not constrain the peak.
#[derive(Serialize, Debug, Clone, Default)]
pub struct RowErr {
    pub center: Option<f64>,
    pub height: Option<f64>,
    pub fwhm: Option<f64>,
    pub area: Option<f64>,
}

/// Standard errors from the covariance matrix s^2 (J'J)^-1, with s^2 the residual variance: they hold for
/// independent noise and the right number of peaks. Same as `_errors` in backend/peaks.py.
fn errors(prof: Profile, j: &DMatrix<f64>, residual: &[f64], p: &[f64], bounds: &[Bound]) -> Vec<RowErr> {
    let size: Vec<f64> = (0..p.len()).map(|k| j.column(k).norm()).collect();
    let free: Vec<usize> = (0..p.len()).filter(|&k| size[k] > 0.0 && match bounds[k] {
        Bound::Free => true,
        Bound::Min(lo) => p[k] > lo,
        // a centre has a window around it, a width a smallest and a largest value
        Bound::Both(lo, hi) if (k - 2) % 3 == 0 => (p[k] - lo).min(hi - p[k]) > 1e-3 * (hi - lo),
        Bound::Both(lo, hi) => p[k] > lo * 1.001 && p[k] < hi * 0.999,
    }).collect();
    let a = DMatrix::from_fn(j.nrows(), free.len(), |r, c| j[(r, free[c])] / size[free[c]]);
    let s2 = residual.iter().map(|v| v * v).sum::<f64>() / (j.nrows().saturating_sub(free.len())).max(1) as f64;
    let inv = (a.transpose() * &a).try_inverse();
    let cov = |r: usize, c: usize| -> f64 {
        match (&inv, free.iter().position(|&k| k == r), free.iter().position(|&k| k == c)) {
            (Some(m), Some(u), Some(v)) => m[(u, v)] / (size[r] * size[c]) * s2,
            _ => f64::NAN,
        }
    };
    let sd = |v: f64| (v >= 0.0).then(|| v.sqrt());
    (2..p.len()).step_by(3).map(|c| {
        let (s, a) = (c + 1, c + 2);
        let (gs, ga) = (-prof.height(p[a], p[s]) / p[s], prof.height(1.0, p[s]));
        let lost = cov(a, a) > (100.0 * p[a]).powi(2); // no peak to speak of
        let sd3 = |v: f64| if lost { None } else { sd(v) };
        RowErr {
            center: sd3(cov(c, c)),
            height: sd3(gs * gs * cov(s, s) + 2.0 * gs * ga * cov(s, a) + ga * ga * cov(a, a)),
            fwhm: sd3(cov(s, s) * prof.fwhm(1.0).powi(2)),
            area: sd(cov(a, a)),
        }
    }).collect()
}

#[derive(Serialize, Debug)]
pub struct FitOut {
    pub x: Vec<f64>,
    pub fit: Vec<f64>,
    pub residual: Vec<f64>,
    pub background: Vec<f64>,
    pub components: Vec<Vec<f64>>,
    pub table: Vec<FitRow>,
    pub r2: f64,
    pub profile: String,
}

/// Half the width of the band at c, at half its height above `low`, on its steeper side.
fn half_width(x: &[f64], y: &[f64], c: f64, low: f64, step: f64) -> f64 {
    let near = (0..x.len()).min_by(|&a, &b| (x[a] - c).abs().total_cmp(&(x[b] - c).abs())).unwrap_or(0);
    let top = (near.saturating_sub(3)..(near + 4).min(x.len())).max_by(|&a, &b| y[a].total_cmp(&y[b])).unwrap_or(near);
    let half = (y[top] + low) / 2.0;
    let (mut a, mut b) = (top, top);
    while a > 0 && y[a] > half {
        a -= 1;
    }
    while b + 1 < x.len() && y[b] > half {
        b += 1;
    }
    (x[top] - x[a]).min(x[b] - x[top]).max(step)
}

/// Fit one profile per centre plus a linear background over [xmin, xmax].
pub fn fit(x: &[f64], y: &[f64], centers: &[f64], profile: &str, xmin: Option<f64>, xmax: Option<f64>) -> Res<FitOut> {
    fit_with(x, y, centers, profile, xmin, xmax, None, None)
}

/// As `fit`, with optional (center, sigma, height) starts per peak and a limit on each centre's shift
/// from the given one (both used by the Monte Carlo fit), like backend/peaks.py.
#[allow(clippy::too_many_arguments)]
fn fit_with(x: &[f64], y: &[f64], centers: &[f64], profile: &str, xmin: Option<f64>, xmax: Option<f64>,
            starts: Option<&[(f64, f64, f64)]>, max_shift: Option<f64>) -> Res<FitOut> {
    let prof = Profile::parse(profile)?;
    let (xs, ys) = crate::util::sort_xy(x, y);
    let (lo, hi) = (xmin.unwrap_or(f64::NEG_INFINITY), xmax.unwrap_or(f64::INFINITY));
    let keep: Vec<usize> = (0..xs.len()).filter(|&i| xs[i] >= lo && xs[i] <= hi).collect();
    let x: Vec<f64> = keep.iter().map(|&i| xs[i]).collect();
    let y: Vec<f64> = keep.iter().map(|&i| ys[i]).collect();
    if x.is_empty() {
        return Err("No peaks inside the fit range".into());
    }
    let mut cs: Vec<f64> = centers.iter().copied().filter(|&c| c >= x[0] && c <= x[x.len() - 1]).collect();
    cs.sort_by(|a, b| a.total_cmp(b));
    if cs.is_empty() {
        return Err("No peaks inside the fit range".into());
    }
    if x.len() < 4 * cs.len() + 2 {
        return Err("Too few data points in the fit range".into());
    }
    let step = median(&diff(&x));
    let span = x[x.len() - 1] - x[0];
    let ymin = min_max(&y).0;
    // parameters: [slope, intercept, (center, sigma, amplitude) per peak]
    let mut p0 = vec![0.0, ymin];
    let mut bounds = vec![Bound::Free, Bound::Free];
    for (k, &c) in cs.iter().enumerate() {
        let mut h = (crate::util::interp(&[c], &x, &y)[0] - ymin).max(1e-9);
        let gap = cs.iter().filter(|&&o| o != c).map(|o| (c - o).abs()).fold(f64::INFINITY, f64::min);
        let mut sig = (3.0 * step).max(span / 50.0).min(if gap.is_finite() { (gap / 2.0).max(step) } else { span });
        let win = max_shift.filter(|&m| m > 0.0).unwrap_or((3.0 * sig).max(5.0 * step));
        let mut c0 = c;
        if let Some(st) = starts {
            (c0, sig, h) = st[k];
        }
        p0.extend([c0, sig.clamp(step / 4.0, span / 2.0), h * sig * 2.5]);
        bounds.extend([Bound::Both(c - win, c + win), Bound::Both(step / 4.0, span / 2.0), Bound::Min(0.0)]);
    }
    let model = |p: &[f64], xi: f64| -> f64 {
        let mut v = p[0] * xi + p[1];
        for k in 0..cs.len() {
            v += prof.eval(xi, p[2 + 3 * k + 2], p[2 + 3 * k], p[2 + 3 * k + 1]);
        }
        v
    };
    let resid = |p: &[f64]| -> Vec<f64> { x.iter().zip(&y).map(|(&xi, &yi)| model(p, xi) - yi).collect() };
    let jac = |p: &[f64]| -> DMatrix<f64> {
        let mut j = DMatrix::zeros(x.len(), p.len());
        for (i, &xi) in x.iter().enumerate() {
            j[(i, 0)] = xi;
            j[(i, 1)] = 1.0;
            for k in 0..cs.len() {
                let o = 2 + 3 * k;
                let (da, dc, ds) = prof.grad(xi, p[o + 2], p[o], p[o + 1]);
                j[(i, o)] = dc;
                j[(i, o + 1)] = ds;
                j[(i, o + 2)] = da;
            }
        }
        j
    };
    let mut p = levmar(&p0, &bounds, &resid, &jac);
    if starts.is_none() {
        // from one start, fits of several overlapping peaks can stop in a poorer minimum: also a narrower start and
        // one with the widths read from the data, as in backend/peaks.py
        let low = median(&y);
        let cost = |p: &[f64]| resid(p).iter().map(|v| v * v).sum::<f64>();
        for read in [false, true] {
            let mut n0 = p0.clone();
            for (k, &c) in cs.iter().enumerate() {
                let s0 = p0[3 + 3 * k];
                let s = (if read { half_width(&x, &y, c, low, step).min(1.5 * s0) } else { s0 / 3.0 }).clamp(step / 4.0, span / 2.0);
                n0[4 + 3 * k] *= s / s0;
                n0[3 + 3 * k] = s;
            }
            let q = levmar(&n0, &bounds, &resid, &jac);
            if cost(&q) < cost(&p) * (1.0 - 1e-6) {
                p = q;
            }
        }
    }
    let best: Vec<f64> = x.iter().map(|&xi| model(&p, xi)).collect();
    let residual: Vec<f64> = y.iter().zip(&best).map(|(a, b)| a - b).collect();
    let ym = crate::util::mean(&y);
    let ss_tot = { let s: f64 = y.iter().map(|v| (v - ym) * (v - ym)).sum(); if s > 0.0 { s } else { 1.0 } };
    let r2 = 1.0 - residual.iter().map(|v| v * v).sum::<f64>() / ss_tot;
    // hardly better than a straight line (peaks as high as the noise gain about 0.02, a dip under 0.001)
    let xm = crate::util::mean(&x);
    let (sxx, sxy) = x.iter().zip(&y).fold((0.0, 0.0), |(a, b), (xi, yi)| (a + (xi - xm).powi(2), b + (xi - xm) * (yi - ym)));
    let left = ss_tot - sxy * sxy / sxx;
    if starts.is_none() && left > 1e-12 * ss_tot && residual.iter().map(|v| v * v).sum::<f64>() > 0.999 * left {
        return Err("No band that points up was found at the marked positions. Convert transmittance to absorbance, or mark other peaks.".into());
    }
    let background: Vec<f64> = x.iter().map(|&xi| p[0] * xi + p[1]).collect();
    let mut components = Vec::new();
    let mut table = Vec::new();
    let mut err = errors(prof, &jac(&p), &residual, &p, &bounds);
    for k in 0..cs.len() {
        let (c, s, a) = (p[2 + 3 * k], p[2 + 3 * k + 1], p[2 + 3 * k + 2]);
        components.push(x.iter().zip(&background).map(|(&xi, b)| prof.eval(xi, a, c, s) + b).collect());
        table.push(FitRow { center: c, height: prof.height(a, s), fwhm: prof.fwhm(s), area: a, r2, err: Some(std::mem::take(&mut err[k])) });
    }
    Ok(FitOut { x, fit: best, residual, background, components, table, r2, profile: profile.into() })
}

#[derive(Serialize, Debug)]
pub struct McRun {
    pub r2: f64,
    pub table: Vec<FitRow>,
}

#[derive(Serialize, Debug)]
pub struct McOut {
    pub best: FitOut,
    pub runs: Vec<McRun>,
    pub centers: Vec<f64>,
    pub max_shift: f64,
}

/// Monte Carlo peak deconvolution (after SpecXY, Gies et al. 2024): the fit repeated from random starts
/// (centre within +-max_shift, width x0.5-2, height x0.5-1.5); run 0 uses the ordinary starts. Same method as
/// backend/peaks.py mc_fit (the random sequences differ, so individual runs do too).
#[allow(clippy::too_many_arguments)]
pub fn mc_fit(x: &[f64], y: &[f64], centers: &[f64], profile: &str, xmin: Option<f64>, xmax: Option<f64>,
              runs: usize, max_shift: f64, seed: u64) -> Res<McOut> {
    use rayon::prelude::*;
    let base = fit_with(x, y, centers, profile, xmin, xmax, None, Some(max_shift))?;
    let xs = base.x.clone();
    let ys: Vec<f64> = base.fit.iter().zip(&base.residual).map(|(a, b)| a + b).collect();
    let mut cs: Vec<f64> = centers.iter().copied().filter(|&c| c >= xs[0] && c <= xs[xs.len() - 1]).collect();
    cs.sort_by(|a, b| a.total_cmp(b));
    let step = median(&diff(&xs));
    let span = xs[xs.len() - 1] - xs[0];
    let ymin = min_max(&ys).0;
    let fits: Vec<FitOut> = (1..runs.max(1)).into_par_iter().filter_map(|i| {
        // splitmix64 per run, so results do not depend on thread scheduling
        let mut st = seed.wrapping_add((i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let mut uni = |lo: f64, hi: f64| {
            st = st.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = st;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            lo + (hi - lo) * ((z ^ (z >> 31)) >> 11) as f64 / (1u64 << 53) as f64
        };
        let starts: Vec<(f64, f64, f64)> = cs.iter().map(|&c| {
            let gap = cs.iter().filter(|&&o| o != c).map(|o| (c - o).abs()).fold(f64::INFINITY, f64::min);
            let sig = (3.0 * step).max(span / 50.0).min(if gap.is_finite() { (gap / 2.0).max(step) } else { span });
            let c0 = c + uni(-max_shift, max_shift);
            let h = (crate::util::interp(&[c0], &xs, &ys)[0] - ymin).max(1e-9);
            (c0, sig * uni(0.5, 2.0), h * uni(0.5, 1.5))
        }).collect();
        fit_with(&xs, &ys, &cs, profile, None, None, Some(&starts), Some(max_shift)).ok()
    }).collect();
    // the runs' own spread is what counts there, so they go without standard errors
    let bare = |t: &[FitRow]| t.iter().map(|r| FitRow { err: None, ..r.clone() }).collect::<Vec<_>>();
    let mut runs_out = vec![McRun { r2: base.r2, table: bare(&base.table) }];
    let mut best = base;
    for f in fits {
        runs_out.push(McRun { r2: f.r2, table: bare(&f.table) });
        if f.r2 > best.r2 {
            best = f;
        }
    }
    Ok(McOut { best, runs: runs_out, centers: cs, max_shift })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn monte_carlo_fit() {
        let xs: Vec<f64> = (0..601).map(|i| 300.0 + i as f64 * 0.5).collect();
        let lor = |x: f64, c: f64, h: f64, w: f64| h / (1.0 + ((x - c) / (w / 2.0)).powi(2));
        let ys: Vec<f64> = xs.iter().enumerate().map(|(i, &x)| lor(x, 464.0, 100.0, 8.0) + lor(x, 500.0, 40.0, 12.0) + 5.0 + 0.3 * noise(i)).collect();
        let mc = mc_fit(&xs, &ys, &[462.0, 502.0], "lorentzian", None, None, 20, 6.0, 1).unwrap();
        assert!(mc.runs.len() >= 15);
        let c: Vec<f64> = mc.runs.iter().map(|r| r.table[0].center).collect();
        assert!(c.iter().cloned().fold(f64::MIN, f64::max) - c.iter().cloned().fold(f64::MAX, f64::min) < 1.0);
        assert!(mc.runs.iter().all(|r| (r.table[1].center - 502.0).abs() <= 6.0 + 1e-9));
        assert!((mc.best.table[0].center - 464.0).abs() < 0.2);
    }

    #[test]
    fn awkward_marks() {
        let x: Vec<f64> = (0..601).map(|i| 300.0 + 0.5 * i as f64).collect();
        let y: Vec<f64> = x.iter().map(|v| 5.0 + 100.0 / (1.0 + ((v - 464.0) / 4.0).powi(2))).collect();
        assert!(fit(&x, &y, &[464.0, 464.1], "lorentzian", None, None).unwrap().r2 > 0.99); // two marks on one band
        let down: Vec<f64> = y.iter().map(|v| -v).collect();
        assert!(fit(&x, &down, &[464.0], "lorentzian", None, None).is_err_and(|e| e.contains("points up")));
    }

    /// From the ordinary start alone, the Python engine stops at R2 = 0.937 here.
    #[test]
    fn second_start() {
        let x: Vec<f64> = (0..601).map(|i| 300.0 + 0.5 * i as f64).collect();
        let bands = [(378.0, 36.0, 15.0), (392.0, 78.0, 3.0), (508.0, 90.0, 15.0), (525.0, 81.0, 5.0)];
        let y: Vec<f64> = x.iter().map(|v| bands.iter().map(|(c, h, w): &(f64, f64, f64)| h / (1.0 + ((v - c) / (w / 2.0)).powi(2))).sum()).collect();
        assert!(fit(&x, &y, &[377.0, 390.0, 506.0, 525.0], "lorentzian", None, None).unwrap().r2 > 0.9999);
    }

    #[test]
    fn standard_errors() {
        let xs: Vec<f64> = (0..601).map(|i| 300.0 + i as f64 * 0.5).collect();
        let ys: Vec<f64> = xs.iter().enumerate().map(|(i, &x)| 100.0 / (1.0 + ((x - 464.0) / 4.0).powi(2)) + 5.0 + noise(i)).collect();
        let e = |k: f64| {
            let y: Vec<f64> = ys.iter().map(|v| v * k).collect();
            fit(&xs, &y, &[464.0], "lorentzian", None, None).unwrap().table[0].err.clone().unwrap()
        };
        let (a, b) = (e(1.0), e(1e-9)); // the same whatever the intensity unit
        assert!((a.center.unwrap() / b.center.unwrap() - 1.0).abs() < 0.01 && a.center.unwrap() < 0.05, "{a:?} {b:?}");
        // a dip beside a real peak: nothing to give an error for, and the real peak keeps its own
        let dip: Vec<f64> = xs.iter().zip(&ys).map(|(&x, &y)| y - 60.0 * (-((x - 560.0) / 8.0).powi(2)).exp()).collect();
        let t = fit(&xs, &dip, &[464.0, 560.0], "lorentzian", None, None).unwrap().table;
        assert!(t[0].err.as_ref().unwrap().center.is_some(), "{t:?}");
        let d = t[1].err.clone().unwrap();
        assert!(d.center.is_none(), "{d:?}");
        assert!(d.fwhm.map_or(true, |v| v < 1e4), "{d:?}");
    }

    #[test]
    fn profile_gradients() {
        for prof in [Profile::Gaussian, Profile::Lorentzian, Profile::Voigt] {
            for x in [455.0, 463.0, 464.0, 471.0] {
                let (a, c, s) = (120.0, 464.2, 3.7);
                let (da, dc, ds) = prof.grad(x, a, c, s);
                let h = 1e-6;
                let num = |f: &dyn Fn(f64) -> f64| (f(h) - f(-h)) / (2.0 * h);
                let close = |u: f64, v: f64| (u - v).abs() <= 1e-5 * (1.0 + v.abs());
                assert!(close(da, num(&|e| prof.eval(x, a + e, c, s))), "amp");
                assert!(close(dc, num(&|e| prof.eval(x, a, c + e, s))), "center");
                assert!(close(ds, num(&|e| prof.eval(x, a, c, s + e))), "sigma");
            }
        }
    }

    /// Timing:`cargo test --release mc_speed -- --ignored --nocapture`
    #[test]
    #[ignore]
    fn mc_speed() {
        let xs: Vec<f64> = (0..1600).map(|i| 200.0 + i as f64 * 0.5).collect();
        let pk = [(464.0, 100.0), (355.0, 30.0), (206.0, 40.0), (128.0, 25.0)];
        let ys: Vec<f64> = xs.iter().enumerate().map(|(i, &x)| pk.iter().map(|&(c, a)| a / (1.0 + ((x - c) / 4.0).powi(2))).sum::<f64>() + 1.5 + noise(i)).collect();
        for prof in ["lorentzian", "gaussian", "voigt"] {
            let t = std::time::Instant::now();
            let mc = mc_fit(&xs, &ys, &[464.0, 355.0, 206.0, 128.0], prof, None, None, 100, 5.0, 1).unwrap();
            println!("{prof}: {} runs, {:.1} s, best R2 {:.5}", mc.runs.len(), t.elapsed().as_secs_f64(), mc.best.r2);
        }
    }

    fn noise(i: usize) -> f64 {
        // deterministic pseudo-noise in [-0.5, 0.5)
        let mut v = (i as u64).wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        v ^= v >> 33;
        (v % 10_000) as f64 / 10_000.0 - 0.5
    }

    #[test]
    fn faddeeva_known_values() {
        assert!((faddeeva(Complex64::new(0.0, 0.0)).re - 1.0).abs() < 1e-4);
        // w(i) = erfcx(1) = 0.4275835762
        assert!((faddeeva(Complex64::new(0.0, 1.0)).re - 0.4275835762).abs() < 1e-4);
        // Voigt profile integrates to the amplitude
        let s: f64 = (-20000..20000).map(|i| Profile::Voigt.eval(i as f64 * 0.01, 3.0, 0.0, 2.0) * 0.01).sum();
        assert!((s - 3.0).abs() < 0.02, "{s}");
    }

    #[test]
    fn find_and_fit_two_peaks() {
        let xs: Vec<f64> = (0..601).map(|i| 300.0 + 0.5 * i as f64).collect();
        let lor = |x: f64, c: f64, h: f64, w: f64| h / (1.0 + ((x - c) / (w / 2.0)).powi(2));
        let ys: Vec<f64> = xs.iter().enumerate().map(|(i, &x)| lor(x, 464.0, 100.0, 8.0) + lor(x, 500.0, 40.0, 12.0) + 5.0 + 0.6 * noise(i)).collect();
        let pk = find(&xs, &ys, 0.1, 0.0, 10.0);
        assert_eq!(pk.iter().map(|p| p.x.round()).collect::<Vec<_>>(), vec![464.0, 500.0]);
        let r = fit(&xs, &ys, &pk.iter().map(|p| p.x).collect::<Vec<_>>(), "lorentzian", None, None).unwrap();
        let t = &r.table;
        assert!((t[0].center - 464.0).abs() < 0.2 && (t[0].fwhm - 8.0).abs() < 0.5 && (t[1].fwhm - 12.0).abs() < 1.0, "{t:?}");
        assert!((t[0].height - 100.0).abs() < 2.0);
        assert!(r.r2 > 0.995);
        for prof in ["gaussian", "voigt"] {
            assert!(fit(&xs, &ys, &[464.0, 500.0], prof, None, None).unwrap().r2 > 0.9);
        }
    }

    #[test]
    fn scipy_plateau_and_distance() {
        let y = [0.0, 1.0, 3.0, 3.0, 3.0, 1.0, 0.0, 2.0, 0.0, 5.0, 0.0];
        let f = find_peaks(&y, None, None, None);
        assert_eq!(f.idx, vec![3, 7, 9]);
        assert_eq!(f.prominence, vec![3.0, 2.0, 5.0]);
        let f = find_peaks(&y, None, Some(3), None);
        assert_eq!(f.idx, vec![3, 9]);
    }
}
