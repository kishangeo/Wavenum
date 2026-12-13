//! Whittaker smoother (banded solve) and polynomial / Savitzky-Golay least squares.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use nalgebra::{DMatrix, DVector};

/// Solve (diag(w) + lam * D'D) z = w * y, where D is the second-difference matrix.
/// The system is symmetric positive definite with bandwidth 2: banded LDL' factorisation.
pub fn whittaker(y: &[f64], w: &[f64], lam: f64) -> Vec<f64> {
    let n = y.len();
    if n < 3 {
        return y.to_vec();
    }
    // D'D diagonals for second differences: main, first and second off-diagonals
    let mut d0 = vec![6.0; n];
    let mut d1 = vec![-4.0; n - 1];
    let d2 = vec![1.0; n - 2];
    d0[0] = 1.0;
    d0[n - 1] = 1.0;
    d0[1] = 5.0;
    d0[n - 2] = 5.0;
    d1[0] = -2.0;
    d1[n - 2] = -2.0;
    if n == 3 {
        d0[1] = 4.0;
    }
    // A = W + lam D'D, stored by diagonals a0 (main), a1, a2
    let a0: Vec<f64> = (0..n).map(|i| w[i] + lam * d0[i]).collect();
    let a1: Vec<f64> = d1.iter().map(|v| lam * v).collect();
    let a2: Vec<f64> = d2.iter().map(|v| lam * v).collect();
    // LDL': L unit lower triangular with sub-diagonals l1 (L[i][i-1]) and l2 (L[i][i-2])
    let mut d = vec![0.0; n];
    let mut l1 = vec![0.0; n];
    let mut l2 = vec![0.0; n];
    for i in 0..n {
        if i >= 2 {
            l2[i] = a2[i - 2] / d[i - 2];
        }
        if i >= 1 {
            let corr = if i >= 2 { l2[i] * l1[i - 1] * d[i - 2] } else { 0.0 };
            l1[i] = (a1[i - 1] - corr) / d[i - 1];
        }
        let mut di = a0[i];
        if i >= 1 {
            di -= l1[i] * l1[i] * d[i - 1];
        }
        if i >= 2 {
            di -= l2[i] * l2[i] * d[i - 2];
        }
        d[i] = di;
    }
    // forward solve L u = w y, then D, then L'
    let mut u: Vec<f64> = (0..n).map(|i| w[i] * y[i]).collect();
    for i in 0..n {
        if i >= 1 {
            u[i] -= l1[i] * u[i - 1];
        }
        if i >= 2 {
            u[i] -= l2[i] * u[i - 2];
        }
    }
    for i in 0..n {
        u[i] /= d[i];
    }
    for i in (0..n).rev() {
        if i + 1 < n {
            u[i] -= l1[i + 1] * u[i + 1];
        }
        if i + 2 < n {
            u[i] -= l2[i + 2] * u[i + 2];
        }
    }
    u
}

/// Least-squares polynomial: returns fitted values at x (x is scaled to [-1, 1] for conditioning).
pub fn polyfit_eval(x: &[f64], y: &[f64], order: usize) -> Vec<f64> {
    let (lo, hi) = crate::util::min_max(x);
    let s = if hi > lo { 2.0 / (hi - lo) } else { 1.0 };
    let xs: Vec<f64> = x.iter().map(|v| (v - lo) * s - 1.0).collect();
    let v = DMatrix::from_fn(x.len(), order + 1, |i, j| xs[i].powi(j as i32));
    let coef = lstsq(&v, &DVector::from_column_slice(y));
    (v * coef).iter().copied().collect()
}

pub fn lstsq(a: &DMatrix<f64>, b: &DVector<f64>) -> DVector<f64> {
    let svd = a.clone().svd(true, true);
    svd.solve(b, 1e-12).unwrap_or_else(|_| DVector::zeros(a.ncols()))
}

fn factorial(n: usize) -> f64 {
    (1..=n).map(|v| v as f64).product()
}

/// Savitzky-Golay filter equivalent to scipy.signal.savgol_filter(mode='interp').
pub fn savgol(y: &[f64], window: usize, order: usize, deriv: usize, delta: f64) -> Vec<f64> {
    let n = y.len();
    let h = window / 2;
    // design matrix for offsets -h..h
    let a = DMatrix::from_fn(window, order + 1, |i, j| (i as f64 - h as f64).powi(j as i32));
    let pinv = a.clone().pseudo_inverse(1e-12).expect("savgol pseudo-inverse");
    let scale = factorial(deriv) / delta.powi(deriv as i32);
    let coeff: Vec<f64> = (0..window).map(|k| pinv[(deriv, k)] * scale).collect();
    let mut out = vec![0.0; n];
    for i in h..n.saturating_sub(h) {
        out[i] = (0..window).map(|k| coeff[k] * y[i + k - h]).sum();
    }
    // edges: fit a polynomial to the first / last window and evaluate (derivative) there
    let edge = |start: usize, out: &mut Vec<f64>, idx: std::ops::Range<usize>| {
        let xs: Vec<f64> = (0..window).map(|k| k as f64).collect();
        let v = DMatrix::from_fn(window, order + 1, |i, j| xs[i].powi(j as i32));
        let c = lstsq(&v, &DVector::from_iterator(window, (0..window).map(|k| y[start + k])));
        for i in idx {
            let t = (i - start) as f64;
            let mut s = 0.0;
            for j in deriv..=order {
                let fall = factorial(j) / factorial(j - deriv);
                s += c[j] * fall * t.powi((j - deriv) as i32);
            }
            out[i] = s / delta.powi(deriv as i32);
        }
    };
    edge(0, &mut out, 0..h);
    edge(n - window, &mut out, n - h..n);
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn whittaker_matches_dense() {
        let n = 12;
        let y: Vec<f64> = (0..n).map(|i| ((i * 7) % 5) as f64 + 0.3 * i as f64).collect();
        let w: Vec<f64> = (0..n).map(|i| if i % 3 == 0 { 0.1 } else { 1.0 }).collect();
        let lam = 37.0;
        let z = whittaker(&y, &w, lam);
        let dm = DMatrix::from_fn(n - 2, n, |i, j| match j as isize - i as isize { 0 => 1.0, 1 => -2.0, 2 => 1.0, _ => 0.0 });
        let a = DMatrix::from_diagonal(&DVector::from_vec(w.clone())) + lam * dm.transpose() * &dm;
        let b = DVector::from_iterator(n, (0..n).map(|i| w[i] * y[i]));
        let zd = a.lu().solve(&b).unwrap();
        for i in 0..n {
            assert!((z[i] - zd[i]).abs() < 1e-9, "{i}: {} vs {}", z[i], zd[i]);
        }
    }
    #[test]
    fn savgol_poly_exact() {
        let y: Vec<f64> = (0..30).map(|i| { let x = i as f64; 0.5 * x * x - 3.0 * x + 1.0 }).collect();
        let s = savgol(&y, 7, 3, 0, 1.0);
        let d = savgol(&y, 7, 3, 1, 1.0);
        for i in 0..30 {
            assert!((s[i] - y[i]).abs() < 1e-8);
            assert!((d[i] - (i as f64 - 3.0)).abs() < 1e-8);
        }
    }
}
