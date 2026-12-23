//! Non-destructive preprocessing pipeline.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::linalg::{polyfit_eval, savgol, whittaker};
use crate::util::{diff, mean, median, min_max, sort_xy, std, trapz, Res};
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

#[derive(Deserialize, Serialize, Clone, Debug)]
pub struct Step {
    #[serde(rename = "type")]
    pub kind: String,
    #[serde(default = "yes")]
    pub enabled: bool,
    #[serde(default)]
    pub params: Map<String, Value>,
}
fn yes() -> bool {
    true
}

#[derive(Serialize, Debug)]
pub struct BaselineOut {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub input: Vec<f64>,
}

#[derive(Serialize, Debug)]
pub struct Processed {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub baseline: Option<BaselineOut>,
}

fn num(p: &Map<String, Value>, k: &str, d: f64) -> f64 {
    match p.get(k) {
        Some(Value::Number(n)) => n.as_f64().unwrap_or(d),
        Some(Value::String(s)) => s.trim().parse().unwrap_or(d),
        _ => d,
    }
}
fn text<'a>(p: &'a Map<String, Value>, k: &str, d: &'a str) -> &'a str {
    p.get(k).and_then(|v| v.as_str()).unwrap_or(d)
}

pub fn crop(x: Vec<f64>, y: Vec<f64>, p: &Map<String, Value>) -> (Vec<f64>, Vec<f64>) {
    let (lo, hi) = (num(p, "min", f64::NEG_INFINITY), num(p, "max", f64::INFINITY));
    let keep: Vec<usize> = (0..x.len()).filter(|&i| x[i] >= lo && x[i] <= hi).collect();
    if keep.len() < 5 {
        return (x, y);
    }
    (keep.iter().map(|&i| x[i]).collect(), keep.iter().map(|&i| y[i]).collect())
}

/// Cosmic-ray removal. A spike is a run of up to `width` points that starts with an outlying up-jump
/// (modified Z-score of the first difference > threshold, Whitaker & Hayes 2018) and stands on flat ground:
/// the steps just outside it, and from one side to the other, are at most 5 % of its height plus noise.
/// Real bands, however sharp, have wings. Of all widths the one with the flattest ground is taken, so that the
/// part of a cosmic ray that spills into the next point goes too. A straight line replaces the points.
/// Same algorithm as backend/processing.py.
pub fn despike(y: &[f64], threshold: f64, width: usize) -> Vec<f64> {
    let n = y.len();
    let mut out = y.to_vec();
    if n < 5 {
        return out;
    }
    let d = diff(y);
    let md = median(&d);
    let e: Vec<f64> = d.iter().map(|v| (v - md).abs()).collect();
    let mut noise = median(&e);
    let slack = 1.5 * noise / 0.6745;
    if noise == 0.0 {
        // coarse steps: most differences may be equal
        let some: Vec<f64> = e.into_iter().filter(|&v| v > 0.0).collect();
        if some.is_empty() {
            return out;
        }
        noise = median(&some);
    }
    noise /= 0.6745;
    let mut i = 1;
    while i < n - 1 {
        let (mut end, mut flattest) = (0, f64::INFINITY);
        if out[i] - out[i - 1] > threshold * noise {
            for b in i + 1..=(i + width).min(n - 1) {
                let h = min_max(&out[i..b]).1 - out[i - 1].max(out[b]);
                let before = if i > 1 { (out[i - 1] - out[i - 2]).abs() } else { 0.0 };
                let after = if b < n - 1 { (out[b + 1] - out[b]).abs() } else { 0.0 };
                let step = before.max(after).max((out[b] - out[i - 1]).abs());
                if h > threshold * noise && step < 0.05 * h + slack && step / h < flattest {
                    (end, flattest) = (b, step / h);
                }
            }
        }
        if end > 0 {
            let (p, q) = (out[i - 1], out[end]);
            for j in i..end {
                out[j] = p + (q - p) * (j - i + 1) as f64 / (end - i + 1) as f64;
            }
            i = end;
        }
        i += 1;
    }
    out
}

/// Asymmetric least squares (pybaselines asls).
pub fn asls(y: &[f64], lam: f64, p: f64) -> Vec<f64> {
    let n = y.len();
    let mut w = vec![1.0; n];
    let mut z = y.to_vec();
    for _ in 0..=50 {
        z = whittaker(y, &w, lam);
        let nw: Vec<f64> = (0..n).map(|i| if y[i] > z[i] { p } else { 1.0 - p }).collect();
        let num: f64 = nw.iter().zip(&w).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
        let den: f64 = w.iter().map(|a| a * a).sum::<f64>().sqrt().max(f64::EPSILON);
        w = nw;
        if num / den < 1e-3 {
            break;
        }
    }
    z
}

/// Background of a Raman spectrum with fluorescence, as frontend/src/unmix.ts has it for maps: smooth over `length` (cm-1),
/// whatever the point spacing. Asymmetrically reweighted penalised least squares (arPLS; Baek et al. 2015, Analyst 140,
/// 250) in three passes; a polynomial is taken off first where that leaves clearly less.
pub fn background(x: &[f64], y: &[f64], length: f64) -> Vec<f64> {
    let n = y.len();
    let span = if n > 0 { (x[n - 1] - x[0]).abs() } else { 0.0 };
    if n < 5 || !(span > 0.0) {
        return vec![0.0; n];
    }
    let lam = (length / (span / (n - 1) as f64)).powi(4);
    let passes = |mut r: Vec<f64>| {
        let mut w = vec![1.0; n];
        for _ in 0..3 {
            let mut z = vec![0.0; n];
            for _ in 0..30 {
                z = whittaker(&r, &w, lam);
                let below: Vec<f64> = r.iter().zip(&z).map(|(a, b)| a - b).filter(|d| *d < 0.0).collect();
                if below.len() < 2 {
                    break;
                }
                let m = mean(&below);
                let s = (below.iter().map(|d| (d - m).powi(2)).sum::<f64>() / below.len() as f64).sqrt();
                if !(s > 0.0) {
                    break;
                }
                let v: Vec<f64> = r.iter().zip(&z).map(|(a, b)| 1.0 / (1.0 + (2.0 * (a - b - 2.0 * s + m) / s).min(50.0).exp())).collect();
                let change: f64 = v.iter().zip(&w).map(|(a, b)| (a - b).powi(2)).sum();
                let size: f64 = w.iter().map(|a| a * a).sum();
                w = v;
                if change < 1e-4 * size {
                    break;
                }
            }
            r.iter_mut().zip(&z).for_each(|(a, b)| *a -= b);
        }
        r
    };
    // polynomial along the lower edge, on means of neighbouring points: least squares, points above cut down to it, repeated
    let m = n.min(200);
    let (mut t, mut count, mut z) = (vec![0.0; m], vec![0.0; m], vec![0.0; m]);
    for i in 0..n {
        t[i * m / n] += y[i];
        count[i * m / n] += 1.0;
    }
    t.iter_mut().zip(&count).for_each(|(a, c)| *a /= c);
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(p, q)| p * q).sum::<f64>();
    let mut basis: Vec<Vec<f64>> = Vec::new();
    for d in 0..=((span / (3.2 * length)) as i32).min(20) {
        let mut v: Vec<f64> = (0..m).map(|i| (2.0 * i as f64 / (m - 1) as f64 - 1.0).powi(d)).collect();
        for _ in 0..2 {
            for b in &basis {
                let c = dot(&v, b);
                v.iter_mut().zip(b).for_each(|(p, q)| *p -= c * q);
            }
        }
        let size = dot(&v, &v).sqrt();
        basis.push(v.iter().map(|p| p / size).collect());
    }
    for _ in 0..30 {
        z.fill(0.0);
        for b in &basis {
            let c = dot(&t, b);
            z.iter_mut().zip(b).for_each(|(p, q)| *p += c * q);
        }
        t.iter_mut().zip(&z).for_each(|(p, q)| *p = p.min(*q));
    }
    let flat: Vec<f64> = (0..n)
        .map(|i| {
            let q = (i as f64 + 0.5) * m as f64 / n as f64 - 0.5;
            let a = (q.floor().max(0.0) as usize).min(m - 2);
            y[i] - (z[a] + (q - a as f64) * (z[a + 1] - z[a]))
        })
        .collect();
    let (plain, bent) = (passes(y.to_vec()), passes(flat));
    let size = |r: &[f64]| r.iter().map(|v| v.abs()).sum::<f64>();
    let rest = if size(&bent) < 0.7 * size(&plain) { bent } else { plain };
    y.iter().zip(&rest).map(|(a, b)| a - b).collect()
}

/// Adaptive iteratively reweighted penalized least squares (pybaselines airpls).
pub fn airpls(y: &[f64], lam: f64) -> Vec<f64> {
    let n = y.len();
    let y_l1: f64 = y.iter().map(|v| v.abs()).sum::<f64>().max(f64::EPSILON);
    let mut w = vec![1.0; n];
    let mut z = y.to_vec();
    let log_max = f64::MAX.ln();
    for i in 1..=51 {
        z = whittaker(y, &w, lam);
        let r: Vec<f64> = (0..n).map(|k| y[k] - z[k]).collect();
        let neg: Vec<usize> = (0..n).filter(|&k| r[k] < 0.0).collect();
        if neg.len() < 2 {
            break;
        }
        let r_l1 = neg.iter().map(|&k| r[k]).sum::<f64>().abs();
        if r_l1 / y_l1 < 1e-3 {
            break;
        }
        for k in 0..n {
            w[k] = 0.0;
        }
        for &k in &neg {
            w[k] = ((-(i as f64) / r_l1) * r[k]).clamp(0.0, log_max - 1e-9).exp();
        }
    }
    z
}

/// Iterative modified polynomial (pybaselines imodpoly, num_std = 1).
pub fn imodpoly(x: &[f64], y: &[f64], order: usize) -> Vec<f64> {
    let mut yy = y.to_vec();
    let mut base = polyfit_eval(x, &yy, order);
    let mut dev = std(&yy.iter().zip(&base).map(|(a, b)| a - b).collect::<Vec<_>>());
    for _ in 0..250 {
        yy = yy.iter().zip(&base).map(|(a, b)| a.min(b + dev)).collect();
        base = polyfit_eval(x, &yy, order);
        let nd = std(&yy.iter().zip(&base).map(|(a, b)| a - b).collect::<Vec<_>>());
        let done = (nd - dev).abs() / dev.abs().max(f64::EPSILON) < 1e-3;
        dev = nd;
        if done {
            break;
        }
    }
    base
}

/// Lower convex hull (monotone chain), interpolated onto x.
pub fn rubberband(x: &[f64], y: &[f64]) -> Vec<f64> {
    let mut hull: Vec<usize> = Vec::new();
    for i in 0..x.len() {
        while hull.len() >= 2 {
            let (a, b) = (hull[hull.len() - 2], hull[hull.len() - 1]);
            if (x[b] - x[a]) * (y[i] - y[a]) - (y[b] - y[a]) * (x[i] - x[a]) <= 0.0 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(i);
    }
    let hx: Vec<f64> = hull.iter().map(|&i| x[i]).collect();
    let hy: Vec<f64> = hull.iter().map(|&i| y[i]).collect();
    crate::util::interp(x, &hx, &hy)
}

pub fn baseline(x: &[f64], y: &[f64], p: &Map<String, Value>) -> Vec<f64> {
    let lam = 10f64.powf(num(p, "lam", 6.0));
    match text(p, "method", "als") {
        "als" => asls(y, lam, num(p, "p", 0.01)),
        "airpls" => airpls(y, lam),
        "curved" => background(x, y, 50.0),
        "poly" => imodpoly(x, y, num(p, "order", 3.0) as usize),
        _ => rubberband(x, y),
    }
}

fn odd_window(w: f64, n: usize) -> usize {
    let w = (w as i64 | 1) as usize;
    w.min(n - (1 - n % 2))
}

pub fn smooth(y: &[f64], p: &Map<String, Value>) -> Vec<f64> {
    let n = y.len();
    let w = odd_window(num(p, "window", 9.0), n);
    if w < 3 {
        return y.to_vec();
    }
    if text(p, "method", "savgol") == "savgol" {
        let order = (num(p, "order", 3.0) as usize).min(w - 1);
        return savgol(y, w, order, 0, 1.0);
    }
    let h = w / 2;
    (0..n).map(|i| (0..w).map(|k| y[(i + k).saturating_sub(h).min(n - 1)]).sum::<f64>() / w as f64).collect()
}

pub fn normalize(x: &[f64], y: &[f64], method: &str) -> Vec<f64> {
    match method {
        "minmax" => {
            let (lo, hi) = min_max(y);
            let r = hi - lo;
            if r != 0.0 { y.iter().map(|v| (v - lo) / r).collect() } else { y.to_vec() }
        }
        "vector" => {
            let nrm = y.iter().map(|v| v * v).sum::<f64>().sqrt();
            if nrm != 0.0 { y.iter().map(|v| v / nrm).collect() } else { y.to_vec() }
        }
        "area" => {
            let a = trapz(y, x).abs();
            if a != 0.0 { y.iter().map(|v| v / a).collect() } else { y.to_vec() }
        }
        _ => {
            let (m, s) = (mean(y), std(y));
            if s != 0.0 { y.iter().map(|v| (v - m) / s).collect() } else { y.to_vec() }
        }
    }
}

pub fn derivative(x: &[f64], y: &[f64], p: &Map<String, Value>) -> Vec<f64> {
    let n = y.len();
    let w = odd_window(num(p, "window", 11.0), n);
    let order = num(p, "order", 1.0) as usize;
    if w < 5 {
        return y.to_vec();
    }
    let poly = (num(p, "poly", 3.0) as usize).max(order + 1).min(w - 1);
    // chain rule, so the result is right on unevenly spaced axes too (grating spectrometers, nm -> Raman shift)
    let x1 = savgol(x, w, poly, 1, 1.0);
    if x1.iter().any(|v| !(*v > 0.0)) {  // repeated x values
        let delta = median(&diff(x));
        return savgol(y, w, poly, order, if delta != 0.0 && delta.is_finite() { delta } else { 1.0 });
    }
    let y1 = savgol(y, w, poly, 1, 1.0);
    if order == 1 {
        return y1.iter().zip(&x1).map(|(a, b)| a / b).collect();
    }
    let (x2, y2) = (savgol(x, w, poly, 2, 1.0), savgol(y, w, poly, 2, 1.0));
    (0..n).map(|i| (y2[i] * x1[i] - y1[i] * x2[i]) / x1[i].powi(3)).collect()
}

pub fn convert(x: Vec<f64>, y: Vec<f64>, p: &Map<String, Value>) -> (Vec<f64>, Vec<f64>) {
    match text(p, "mode", "t2a") {
        "t2a" => {
            let pct = y.iter().cloned().fold(f64::NEG_INFINITY, f64::max) > 1.5;
            let y2 = y.iter().map(|v| -((if pct { v / 100.0 } else { *v }).max(1e-6)).log10()).collect();
            (x, y2)
        }
        "a2t" => {
            let y2 = y.iter().map(|v| 100.0 * 10f64.powf(-v)).collect();
            (x, y2)
        }
        m @ ("nm2shift" | "nm2wn") => {
            let laser = num(p, "laser", 532.0);
            if m == "nm2shift" && !(laser > 0.0) {
                return (x, y); // wavelength still being typed
            }
            let (mut nx, mut ny) = (Vec::new(), Vec::new());
            for (a, b) in x.iter().zip(&y) {
                if *a > 0.0 {
                    nx.push(if m == "nm2shift" { 1e7 / laser - 1e7 / a } else { 1e7 / a });
                    ny.push(*b);
                }
            }
            sort_xy(&nx, &ny)
        }
        _ => (x, y),
    }
}

pub fn resample(x: Vec<f64>, y: Vec<f64>, step: f64) -> (Vec<f64>, Vec<f64>) {
    if step <= 0.0 || x.len() < 2 || step > x[x.len() - 1] - x[0] || (x[x.len() - 1] - x[0]) / step > 2_000_000.0 {
        return (x, y);
    }
    let nx = crate::util::arange(x[0], x[x.len() - 1] + step * 1e-6, step);
    let ny = crate::util::interp(&nx, &x, &y);
    (nx, ny)
}

pub fn run_pipeline(x: &[f64], y: &[f64], steps: &[Step]) -> Res<Processed> {
    if x.len() != y.len() || x.is_empty() {
        return Err("x and y must be non-empty and of equal length".into());
    }
    let (mut x, mut y) = sort_xy(x, y);
    let mut base = None;
    for s in steps.iter().filter(|s| s.enabled) {
        let p = &s.params;
        match s.kind.as_str() {
            "crop" => (x, y) = crop(x, y, p),
            "despike" => y = despike(&y, num(p, "threshold", 7.0), num(p, "width", 3.0) as usize),
            "baseline" if y.len() < 5 => {} // too short to tell a background from the signal
            "baseline" => {
                let b = baseline(&x, &y, p);
                let corrected: Vec<f64> = y.iter().zip(&b).map(|(a, c)| a - c).collect();
                base = Some(BaselineOut { x: x.clone(), y: b, input: y });
                y = corrected;
            }
            // reflectance spectra: band depth 1 - R/Rc (bands point up) or the ratio R/Rc
            "continuum" if y.len() < 5 || x.windows(2).any(|w| w[1] <= w[0]) || crate::util::min_max(&y).1 <= 0.0 => {}
            "continuum" => {
                let c = crate::library::continuum(&x, &y);
                let ratio = text(p, "as", "depth") == "ratio";
                let out = y.iter().zip(&c).map(|(v, c)| if *c > 0.0 { v / c } else { 1.0 }).map(|r| if ratio { r } else { 1.0 - r }).collect();
                base = Some(BaselineOut { x: x.clone(), y: c, input: y });
                y = out;
            }
            "smooth" => y = smooth(&y, p),
            "normalize" => y = normalize(&x, &y, text(p, "method", "minmax")),
            "derivative" => y = derivative(&x, &y, p),
            "convert" => (x, y) = convert(x, y, p),
            "resample" => (x, y) = resample(x, y, num(p, "step", 1.0)),
            "shift" => {
                let dx = num(p, "dx", 0.0);
                x.iter_mut().for_each(|v| *v += dx);
            }
            _ => {}
        }
    }
    Ok(Processed { x, y, baseline: base })
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn steps(v: Value) -> Vec<Step> {
        serde_json::from_value(v).unwrap()
    }

    #[test]
    fn pipeline_like_python() {
        let xs: Vec<f64> = (0..1701).map(|i| 100.0 + i as f64).collect();
        let mut ys: Vec<f64> = xs.iter().map(|x| 100.0 / (1.0 + ((x - 464.0) / 5.0).powi(2)) + 0.02 * x + 50.0).collect();
        ys[700] += 500.0;
        let r = run_pipeline(&xs, &ys, &steps(json!([
            {"type": "crop", "params": {"min": 200, "max": 1500}},
            {"type": "despike", "params": {"threshold": 7, "width": 3}},
            {"type": "baseline", "params": {"method": "als", "lam": 6, "p": 0.01}},
            {"type": "smooth", "params": {"method": "savgol", "window": 7, "order": 3}},
            {"type": "normalize", "params": {"method": "minmax"}}
        ]))).unwrap();
        assert!(r.x[0] >= 200.0 && *r.x.last().unwrap() <= 1500.0);
        let imax = (0..r.y.len()).max_by(|&a, &b| r.y[a].total_cmp(&r.y[b])).unwrap();
        assert!((r.x[imax] - 464.0).abs() < 2.0);
        let i800 = r.x.iter().position(|&v| v == 800.0).unwrap();
        assert!(r.y[i800] < 0.05, "spike or baseline survived: {}", r.y[i800]);
        let clean: Vec<f64> = xs.iter().map(|x| 100.0 / (1.0 + ((x - 464.0) / 5.0).powi(2)) + 0.02 * x + 50.0).collect();
        for m in ["airpls", "curved", "poly", "rubberband"] {
            let b = run_pipeline(&xs, &clean, &steps(json!([{"type": "baseline", "params": {"method": m}}]))).unwrap();
            let imax = (0..b.y.len()).max_by(|&a, &c| b.y[a].total_cmp(&b.y[c])).unwrap();
            assert!((b.x[imax] - 464.0).abs() < 2.0, "{m}");
        }
        // a sharp real peak must survive despiking
        let sharp: Vec<f64> = xs.iter().map(|x| 100.0 / (1.0 + ((x - 464.0) / 6.0).powi(2))).collect();
        assert_eq!(despike(&sharp, 7.0, 3), sharp);
        let mut calcite = vec![0.0; 50]; // as sharp as real bands get
        calcite[20..31].copy_from_slice(&[2.0, 3.0, 5.0, 11.0, 68.0, 100.0, 20.0, 5.0, 3.0, 2.0, 1.0]);
        assert_eq!(despike(&calcite, 7.0, 3), calcite);
    }

    #[test]
    fn other_steps() {
        let xs: Vec<f64> = (0..201).map(|i| 100.0 + 0.5 * i as f64).collect();
        let sq: Vec<f64> = xs.iter().map(|x| x * x).collect();
        let d = run_pipeline(&xs, &sq, &steps(json!([{"type": "derivative", "params": {"order": 1, "window": 7}}]))).unwrap();
        assert!((d.y[100] - 2.0 * xs[100]).abs() < 1e-6);
        let xu: Vec<f64> = (0..400).map(|i| if i < 200 { 100.0 + i as f64 / 2.0 } else { 202.0 + (i - 200) as f64 * 2.0 }).collect();
        for (order, want) in [(1, 800.0), (2, 2.0)] {
            let d = run_pipeline(&xu, &xu.iter().map(|x| x * x).collect::<Vec<_>>(), &steps(json!([{"type": "derivative", "params": {"order": order, "window": 7}}]))).unwrap();
            assert!((crate::util::interp(&[400.0], &d.x, &d.y)[0] - want).abs() < 1e-6 * want);
        }
        let a = run_pipeline(&xs, &vec![10.0; 201], &steps(json!([{"type": "convert", "params": {"mode": "t2a"}}]))).unwrap();
        assert!((a.y[0] - 1.0).abs() < 1e-9);
        let s = run_pipeline(&[532.0, 550.0, 600.0], &[1.0, 2.0, 3.0], &steps(json!([{"type": "convert", "params": {"mode": "nm2shift", "laser": 532}}]))).unwrap();
        assert!(s.x[0].abs() < 1e-9 && (s.x[1] - 615.2).abs() < 0.1);
        let r = run_pipeline(&[0.0, 1.0, 4.0], &[0.0, 1.0, 4.0], &steps(json!([{"type": "resample", "params": {"step": 0.5}}, {"type": "shift", "params": {"dx": 2}}]))).unwrap();
        assert_eq!(r.x.len(), 9);
        assert_eq!(r.x[0], 2.0);
        assert_eq!(r.y[3], 1.5);
        // a sloping continuum with one 20 % band at 1.9 um
        let lam: Vec<f64> = (0..421).map(|i| 0.4 + 0.005 * i as f64).collect();
        let refl: Vec<f64> = lam.iter().map(|l| (0.3 + 0.1 * l) * (1.0 - 0.2 * (-((l - 1.9) / 0.05).powi(2)).exp())).collect();
        let c = run_pipeline(&lam, &refl, &steps(json!([{"type": "continuum", "params": {"as": "depth"}}]))).unwrap();
        let k = (0..c.y.len()).max_by(|&a, &b| c.y[a].total_cmp(&c.y[b])).unwrap();
        assert!((c.y[k] - 0.2).abs() < 1e-3 && (c.x[k] - 1.9).abs() < 0.006);
        // impossible settings leave the data alone
        for s in [json!([{"type": "convert", "params": {"mode": "nm2shift", "laser": 0}}]), json!([{"type": "resample", "params": {"step": 5000}}]), json!([{"type": "baseline", "params": {}}])] {
            let r = run_pipeline(&[1.0, 2.0, 4.0], &[3.0, 1.0, 2.0], &steps(s)).unwrap();
            assert_eq!((r.x, r.y), (vec![1.0, 2.0, 4.0], vec![3.0, 1.0, 2.0]));
        }
    }
}
