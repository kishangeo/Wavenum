//! Chemometrics on the loaded spectra: PCA scores / loadings and k-means grouping.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::util::{diff, interp, median, sort_xy, Res};
use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

#[derive(Deserialize, Debug)]
pub struct Xy {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

#[derive(Serialize, Debug)]
pub struct PcaOut {
    pub scores: Vec<Vec<f64>>,
    pub explained: Vec<f64>,
    pub x: Vec<f64>,
    pub loadings: Vec<Vec<f64>>,
    pub clusters: Option<Vec<usize>>,
}

pub fn pca(spectra: &[Xy], clusters: usize, norm: &str) -> Res<PcaOut> {
    if spectra.len() < 3 {
        return Err("PCA needs at least 3 spectra".into());
    }
    let sorted: Vec<(Vec<f64>, Vec<f64>)> = spectra.iter().map(|s| sort_xy(&s.x, &s.y)).collect();
    if sorted.iter().any(|(x, _)| x.len() < 2) {
        return Err("Every spectrum needs at least two points".into());
    }
    let lo = sorted.iter().map(|(x, _)| x[0]).fold(f64::NEG_INFINITY, f64::max);
    let hi = sorted.iter().map(|(x, _)| x[x.len() - 1]).fold(f64::INFINITY, f64::min);
    if hi <= lo {
        return Err("The spectra have no common x range".into());
    }
    let step = { let s = median(&diff(&sorted[0].0).iter().map(|v| v.abs()).collect::<Vec<_>>()); if s > 0.0 { s } else { 1.0 } };
    let n = ((hi - lo) / step).clamp(50.0, 4000.0) as usize;
    let g: Vec<f64> = (0..n).map(|i| lo + (hi - lo) * i as f64 / (n - 1) as f64).collect();
    let mut a = DMatrix::from_fn(sorted.len(), n, |_, _| 0.0);
    for (r, (x, y)) in sorted.iter().enumerate() {
        let row = interp(&g, x, y);
        let (m, sd) = (crate::util::mean(&row), crate::util::std(&row));
        let nrm = row.iter().map(|v| v * v).sum::<f64>().sqrt();
        for (c, v) in row.iter().enumerate() {
            a[(r, c)] = match norm {
                "snv" => (v - m) / (sd + 1e-12),
                "vector" => v / (nrm + 1e-12),
                _ => *v,
            };
        }
    }
    for c in 0..n {
        let m = a.column(c).mean();
        a.column_mut(c).iter_mut().for_each(|v| *v -= m);
    }
    let svd = a.svd(true, true);
    let (u, s, vt) = (svd.u.unwrap(), svd.singular_values, svd.v_t.unwrap());
    // singular values from nalgebra are sorted descending
    let k = 3.min(s.len());
    let total: f64 = s.iter().map(|v| v * v).sum::<f64>();
    let total = if total > 0.0 { total } else { 1.0 };
    // fix the sign so the largest |loading| of each component is positive (deterministic output)
    let mut sign = vec![1.0; k];
    for (j, sg) in sign.iter_mut().enumerate() {
        let row = vt.row(j);
        let imax = (0..n).max_by(|&p, &q| row[p].abs().total_cmp(&row[q].abs())).unwrap();
        if row[imax] < 0.0 {
            *sg = -1.0;
        }
    }
    let scores: Vec<Vec<f64>> = (0..sorted.len()).map(|i| (0..k).map(|j| sign[j] * u[(i, j)] * s[j]).collect()).collect();
    let loadings: Vec<Vec<f64>> = (0..k).map(|j| (0..n).map(|c| sign[j] * vt[(j, c)]).collect()).collect();
    let labels = (clusters > 1 && clusters <= spectra.len()).then(|| kmeans(&scores, clusters));
    Ok(PcaOut { scores, explained: (0..k).map(|j| s[j] * s[j] / total).collect(), x: g, loadings, clusters: labels })
}

fn d2(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(p, q)| (p - q) * (p - q)).sum()
}

/// k-means with k-means++ seeding (fixed seed, so results are repeatable) and Lloyd iterations.
pub fn kmeans(pts: &[Vec<f64>], k: usize) -> Vec<usize> {
    let mut seed: u64 = 0x9E3779B97F4A7C15;
    let mut rand = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut cent = vec![pts[0].clone()];
    while cent.len() < k {
        let dist: Vec<f64> = pts.iter().map(|p| cent.iter().map(|c| d2(p, c)).fold(f64::INFINITY, f64::min)).collect();
        let tot: f64 = dist.iter().sum();
        let mut r = rand() * tot;
        let mut pick = pts.len() - 1;
        for (i, d) in dist.iter().enumerate() {
            if r < *d {
                pick = i;
                break;
            }
            r -= d;
        }
        cent.push(pts[pick].clone());
    }
    let mut lab = vec![0; pts.len()];
    for _ in 0..100 {
        let new: Vec<usize> = pts.iter().map(|p| (0..k).min_by(|&a, &b| d2(p, &cent[a]).total_cmp(&d2(p, &cent[b]))).unwrap()).collect();
        let changed = new != lab;
        lab = new;
        for (c, cv) in cent.iter_mut().enumerate() {
            let members: Vec<&Vec<f64>> = pts.iter().zip(&lab).filter(|(_, l)| **l == c).map(|(p, _)| p).collect();
            if !members.is_empty() {
                for d in 0..cv.len() {
                    cv[d] = members.iter().map(|m| m[d]).sum::<f64>() / members.len() as f64;
                }
            }
        }
        if !changed {
            break;
        }
    }
    lab
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn two_groups_separate() {
        let x: Vec<f64> = (0..500).map(|i| 100.0 + 900.0 * i as f64 / 499.0).collect();
        let g = |c: f64, j: usize| Xy { x: x.clone(), y: x.iter().enumerate().map(|(i, v)| (-((v - c) / 10.0).powi(2)).exp() + 0.001 * (((i * 31 + j * 17) % 13) as f64 - 6.0)).collect() };
        let sp: Vec<Xy> = (0..4).map(|j| g(300.0, j)).chain((0..4).map(|j| g(700.0, j + 4))).collect();
        let r = pca(&sp, 2, "snv").unwrap();
        let pc1: Vec<f64> = r.scores.iter().map(|s| s[0]).collect();
        assert!(pc1[..4].iter().all(|v| v.signum() == pc1[0].signum()) && pc1[4..].iter().all(|v| v.signum() != pc1[0].signum()));
        assert!(r.explained[0] > 0.9);
        let c = r.clusters.unwrap();
        assert!(c[..4].iter().all(|&v| v == c[0]) && c[4..].iter().all(|&v| v == c[4]) && c[0] != c[4]);
    }
}
