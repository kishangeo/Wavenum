//! Small numeric helpers shared by the modules (NumPy / SciPy equivalents).
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

pub type Res<T> = Result<T, String>;

pub fn min_max(a: &[f64]) -> (f64, f64) {
    a.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)))
}

pub fn median(a: &[f64]) -> f64 {
    if a.is_empty() {
        return f64::NAN;
    }
    let mut v = a.to_vec();
    v.sort_by(|p, q| p.total_cmp(q));
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}

pub fn mean(a: &[f64]) -> f64 {
    a.iter().sum::<f64>() / a.len() as f64
}

/// Population standard deviation (numpy default, ddof = 0).
pub fn std(a: &[f64]) -> f64 {
    let m = mean(a);
    (a.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / a.len() as f64).sqrt()
}

pub fn diff(a: &[f64]) -> Vec<f64> {
    a.windows(2).map(|w| w[1] - w[0]).collect()
}

/// numpy.trapz(y, x)
pub fn trapz(y: &[f64], x: &[f64]) -> f64 {
    (1..y.len()).map(|i| 0.5 * (y[i] + y[i - 1]) * (x[i] - x[i - 1])).sum()
}

/// numpy.interp for ascending xp (clamps outside the range).
pub fn interp(x: &[f64], xp: &[f64], fp: &[f64]) -> Vec<f64> {
    let n = xp.len();
    x.iter()
        .map(|&v| {
            if v <= xp[0] {
                return fp[0];
            }
            if v >= xp[n - 1] {
                return fp[n - 1];
            }
            let j = xp.partition_point(|&p| p <= v); // xp[j-1] <= v < xp[j]
            let (x0, x1) = (xp[j - 1], xp[j]);
            let t = if x1 > x0 { (v - x0) / (x1 - x0) } else { 0.0 };
            fp[j - 1] + t * (fp[j] - fp[j - 1])
        })
        .collect()
}

/// numpy.searchsorted(a, v, side='left')
pub fn searchsorted(a: &[f64], v: f64) -> usize {
    a.partition_point(|&p| p < v)
}

/// numpy.arange(start, stop, step) length rule.
pub fn arange(start: f64, stop: f64, step: f64) -> Vec<f64> {
    let n = ((stop - start) / step).ceil().max(0.0) as usize;
    (0..n).map(|i| start + i as f64 * step).collect()
}

/// Indices that sort `a` ascending (stable).
pub fn argsort(a: &[f64]) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..a.len()).collect();
    idx.sort_by(|&i, &j| a[i].total_cmp(&a[j]));
    idx
}

/// Sort x ascending and carry y along.
pub fn sort_xy(x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let o = argsort(x);
    (o.iter().map(|&i| x[i]).collect(), o.iter().map(|&i| y[i]).collect())
}

/// scipy.ndimage.uniform_filter1d(a, size, mode='nearest') for odd size.
pub fn uniform_filter_nearest(a: &[f64], size: usize) -> Vec<f64> {
    let n = a.len();
    if n == 0 || size <= 1 {
        return a.to_vec();
    }
    let h = (size / 2) as isize;
    let at = |i: isize| a[i.clamp(0, n as isize - 1) as usize];
    let mut out = Vec::with_capacity(n);
    let mut s: f64 = (-h..=h).map(at).sum();
    for i in 0..n as isize {
        out.push(s / size as f64);
        s += at(i + h + 1) - at(i - h);
    }
    out
}

/// Python's round(): halves go to the even neighbour.
pub fn round_half_even(v: f64) -> f64 {
    v.round_ties_even()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn helpers() {
        assert_eq!(median(&[3.0, 1.0, 2.0, 10.0]), 2.5);
        assert_eq!(interp(&[1.5, 5.0, -1.0], &[0.0, 1.0, 2.0], &[0.0, 10.0, 20.0]), vec![15.0, 20.0, 0.0]);
        assert_eq!(searchsorted(&[1.0, 2.0, 3.0], 2.0), 1);
        assert_eq!(arange(50.0, 4001.0, 2.0).len(), 1976);
        assert_eq!(uniform_filter_nearest(&[0.0, 0.0, 3.0, 0.0, 0.0], 3), vec![0.0, 1.0, 1.0, 1.0, 0.0]);
        assert_eq!(round_half_even(2.5), 2.0);
    }
}
