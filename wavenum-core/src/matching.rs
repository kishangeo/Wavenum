//! Library search: cosine + Pearson + shift-tolerant peak matching, optional two-phase mixture check.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::library::{band_depth, grid, grid_spec, to_grid, Store};
use crate::peaks::find_peaks;
use crate::processing::{asls, background};
use crate::util::{min_max, round_half_even, searchsorted, sort_xy, uniform_filter_nearest, Res};
use serde::Serialize;
use std::collections::HashSet;

/// Wavelength the XRD library was computed at: pymatgen's 'CuKa', the weighted K-alpha average.
pub const CU_KA: f64 = 1.54184;
const PREFILTER: usize = 300; // peak scoring only for the best N by first-pass score
// mixture check: phases of the sample, phases of each residual, phases subtracted
const POOL: usize = 30;
const SECOND: usize = 8;
const FIRST: usize = 8;
const PAIRS: usize = 5; // reported

#[derive(Serialize, Debug, Clone)]
pub struct RefCurve {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

#[derive(Serialize, Debug, Clone)]
pub struct Match {
    pub name: String,
    pub formula: String,
    pub system: String,
    pub info: String,
    pub library: String,
    pub score: f64,
    pub cosine: f64,
    pub pearson: f64,
    pub peak: f64,
    pub pairs: Vec<[f64; 2]>,
    pub ref_peaks: Vec<[f64; 2]>,
    /// Part of the sample's signal (squared) that this reference does not cover: not compared.
    pub outside: f64,
    #[serde(rename = "ref", skip_serializing_if = "Option::is_none")]
    pub reference: Option<RefCurve>,
    #[serde(skip)]
    lib: String,
    #[serde(skip)]
    k: usize,
    #[serde(skip)]
    range: (usize, usize),
}

#[derive(Serialize, Debug, Clone)]
pub struct Component {
    pub name: String,
    pub fraction: f64,
}

#[derive(Serialize, Debug, Clone)]
pub struct Pair {
    pub score: f64,
    pub r2: f64,
    pub components: Vec<Component>,
}

#[derive(Serialize, Debug, Clone)]
pub struct Mixture {
    pub r2: f64,
    pub single_r2: f64,
    pub gain: f64,
    pub likely: bool,
    pub score: f64,
    pub components: Vec<Component>,
    pub others: Vec<Pair>,
}

#[derive(Serialize, Debug)]
pub struct MatchResult {
    pub matches: Vec<Match>,
    pub mixture: Option<Mixture>,
    /// Reflectance only: the band depths that were compared, for the mirror plot.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sample: Option<RefCurve>,
}

/// Intensity-weighted fraction of reference peaks found in the sample and of sample peaks explained by
/// the reference, combined as a harmonic mean. Returns (score 0-1, [[sample_pos, ref_pos], ...]).
pub fn peak_score(sample: &[[f64; 2]], reference: &[[f64; 2]], tol: f64) -> (f64, Vec<[f64; 2]>) {
    if sample.is_empty() || reference.is_empty() {
        return (0.0, vec![]);
    }
    let hit = |s: &[f64; 2], r: &[f64; 2]| (s[0] - r[0]).abs() <= tol;
    let ref_hit: Vec<bool> = reference.iter().map(|r| sample.iter().any(|s| hit(s, r))).collect();
    let smp_hit: Vec<bool> = sample.iter().map(|s| reference.iter().any(|r| hit(s, r))).collect();
    let rsum: f64 = reference.iter().map(|r| r[1]).sum();
    let ssum: f64 = sample.iter().map(|s| s[1]).sum();
    let a = reference.iter().zip(&ref_hit).filter(|(_, h)| **h).map(|(r, _)| r[1]).sum::<f64>() / rsum;
    let b = sample.iter().zip(&smp_hit).filter(|(_, h)| **h).map(|(s, _)| s[1]).sum::<f64>() / ssum;
    let pairs = reference
        .iter()
        .zip(&ref_hit)
        .filter(|(_, h)| **h)
        .map(|(r, _)| {
            let s = sample.iter().min_by(|p, q| (p[0] - r[0]).abs().total_cmp(&(q[0] - r[0]).abs())).unwrap();
            [s[0], r[0]]
        })
        .collect();
    let score = if a + b != 0.0 && (a + b).is_finite() { 2.0 * a * b / (a + b) } else { 0.0 };
    (if score.is_finite() { score } else { 0.0 }, pairs)
}

fn sample_peaks(x: &[f64], y: &[f64], n: usize) -> Vec<[f64; 2]> {
    let (lo, hi) = min_max(y);
    let rng = if hi > lo { hi - lo } else { 1.0 };
    let f = find_peaks(y, None, None, Some(0.04 * rng));
    let mut order: Vec<usize> = (0..f.idx.len()).collect();
    // numpy: argsort ascending then reversed, so equal prominences put the later peak first
    order.sort_by(|&a, &b| f.prominence[a].total_cmp(&f.prominence[b]));
    order.reverse();
    let mut out: Vec<[f64; 2]> = order.iter().take(n).map(|&k| [x[f.idx[k]], y[f.idx[k]] - lo]).collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    out
}

fn combine(cos: f64, pear: f64, peak: f64, w: &[f64]) -> f64 {
    let tot: f64 = w.iter().sum();
    let tot = if tot != 0.0 { tot } else { 1.0 };
    100.0 * (w[0] * cos + w[1] * pear.max(0.0) + w[2] * peak) / tot
}

fn blur_size(tol: f64, technique: &str, factor: f64) -> usize {
    let step = grid_spec(technique).unwrap().2;
    2 * (round_half_even(tol / factor / step).max(1.0) as usize) + 1
}

struct Spectral {
    out: Vec<Match>,
    g: Vec<f64>,
    range: (usize, usize),
}

fn match_spectra(store: &Store, x: &[f64], y: &[f64], technique: &str, libs: &[String], tol: f64, w: &[f64], peaks: Option<&[[f64; 2]]>) -> Res<Spectral> {
    let g = grid(technique);
    let (row, lo, hi) = to_grid(x, y, technique).ok_or("Spectrum does not overlap the library range")?;
    let mut q: Vec<f64> = row.iter().map(|&v| v as f64 / 255.0).collect();
    let (i0, i1) = (searchsorted(&g, lo), searchsorted(&g, hi) + 1);
    let sp: Vec<[f64; 2]> = match peaks {
        Some(p) => p.to_vec(),
        None => sample_peaks(&g[i0..i1], &q[i0..i1], 15),
    };
    // blur sample and references over about the tolerance window so correlation survives calibration drift
    let blur = blur_size(tol, technique, 2.0);
    let raman = technique == "raman";
    if raman {
        q.iter_mut().for_each(|v| *v = v.sqrt()); // square root: weak bands count too, one strong band does not decide alone
    }
    let qb = uniform_filter_nearest(&q[i0..i1], blur);
    q[i0..i1].copy_from_slice(&qb);
    let dq = gradient(&qb);
    let dc = cum_sq(&dq);
    let mut c1 = vec![0.0; q.len() + 1];
    let mut c2 = vec![0.0; q.len() + 1];
    for i in 0..q.len() {
        c1[i + 1] = c1[i] + q[i];
        c2[i + 1] = c2[i] + q[i] * q[i];
    }
    let need = 100f64.max(0.25 * (i1 - i0) as f64);
    let mut cands: Vec<(f64, f64, String, usize)> = Vec::new();
    for lid in libs {
        let Ok(l) = store.load(lid) else { continue };
        if l.meta.kind != "spectra" || l.meta.technique != technique {
            continue;
        }
        let Some(m) = &l.matrix else { continue };
        for (k, e) in l.meta.entries.iter().enumerate() {
            let a = searchsorted(&g, e.lo.unwrap_or(g[0])).max(i0);
            let b = (searchsorted(&g, e.hi.unwrap_or(g[g.len() - 1])) + 1).min(i1);
            let n = b.saturating_sub(a) as f64;
            if n < need {
                continue;
            }
            let raw: Vec<f64> = m.row(k)[i0..i1].iter().map(|&v| if raman { (v as f64 / 255.0).sqrt() } else { v as f64 / 255.0 }).collect();
            let mf = uniform_filter_nearest(&raw, blur);
            let (mut sm, mut smm, mut smq) = (0.0, 0.0, 0.0);
            // reference sums over the same overlap as the sample sums, or the blur leaks reference
            // intensity outside it and cosine/Pearson can exceed 1 (wide tolerance)
            for j in a - i0..b - i0 {
                let v = mf[j];
                sm += v;
                smm += v * v;
                smq += v * q[i0 + j];
            }
            let (sq, sqq) = (c1[b] - c1[a], c2[b] - c2[a]);
            // a very wide blur flattens rows and the Pearson denominator cancels: keep both in [-1, 1]
            let cos = (smq / (smm * sqq).sqrt()).clamp(-1.0, 1.0);
            let pear = if raman { slopes(&gradient(&mf), &dq, &dc, a - i0, b - i0) } else { (n * smq - sm * sq) / ((n * smm - sm * sm) * (n * sqq - sq * sq)).sqrt() }.clamp(-1.0, 1.0);
            if cos.is_finite() && pear.is_finite() {
                cands.push((cos, pear, lid.clone(), k));
            }
        }
    }
    cands.sort_by(|p, r| (w[0] * r.0 + w[1] * r.1.max(0.0)).total_cmp(&(w[0] * p.0 + w[1] * p.1.max(0.0))));
    let mut out = Vec::new();
    // with no weight on the correlations there is no first-pass ranking: score the peaks of every candidate
    let take = if w[0] + w[1] > 0.0 { PREFILTER } else { usize::MAX };
    for (cos, pear, lid, k) in cands.into_iter().take(take) {
        let l = store.load(&lid)?;
        let e = &l.meta.entries[k];
        let (elo, ehi) = (e.lo.unwrap_or(f64::NEG_INFINITY), e.hi.unwrap_or(f64::INFINITY));
        let rp: Vec<[f64; 2]> = e.peaks.iter().copied().filter(|p| lo <= p[0] && p[0] <= hi).collect();
        let sps: Vec<[f64; 2]> = sp.iter().copied().filter(|p| p[0] >= elo && p[0] <= ehi).collect();
        let (ps, pairs) = peak_score(&sps, &rp, tol);
        let j0 = searchsorted(&g, elo).max(i0);
        let j1 = (searchsorted(&g, ehi) + 1).min(i1);
        out.push(Match {
            name: e.name.clone(), formula: e.formula.clone(), system: e.system.clone(), info: e.info.clone(),
            library: l.meta.title.clone(), score: combine(cos, pear, ps, w), cosine: cos, pearson: pear, peak: ps,
            pairs, ref_peaks: e.peaks.clone(), outside: ((1.0 - (c2[j1] - c2[j0]) / c2[q.len()].max(f64::MIN_POSITIVE)) * 1e3).round() / 1e3, reference: None, lib: lid, k, range: (j0, j1),
        });
    }
    Ok(Spectral { out, g, range: (i0, i1) })
}

fn distinct(mut res: Vec<Match>, n: usize) -> Vec<Match> {
    res.sort_by(|a, b| b.score.total_cmp(&a.score));
    let mut seen = HashSet::new();
    let mut top = Vec::new();
    for r in res {
        if seen.insert(r.name.to_lowercase()) {
            top.push(r);
        }
        if top.len() == n {
            break;
        }
    }
    top
}

/// Slope at every point, like numpy.gradient.
fn gradient(y: &[f64]) -> Vec<f64> {
    let n = y.len();
    if n < 2 {
        return vec![0.0; n];
    }
    (0..n).map(|i| if i == 0 { y[1] - y[0] } else if i == n - 1 { y[i] - y[i - 1] } else { (y[i + 1] - y[i - 1]) / 2.0 }).collect()
}

fn cum_sq(y: &[f64]) -> Vec<f64> {
    let mut c = vec![0.0; y.len() + 1];
    for (i, v) in y.iter().enumerate() {
        c[i + 1] = c[i] + v * v;
    }
    c
}

/// Correlation of the slopes of a (blurred) reference with those of the sample over their overlap [a, b); dc = cum_sq(dq).
/// Slopes ignore what is left of the background. The step at the end of a reference is not a band.
fn slopes(d: &[f64], dq: &[f64], dc: &[f64], a: usize, b: usize) -> f64 {
    let (p, r) = if a > 0 || b < d.len() { (a + 1, b.saturating_sub(1)) } else { (a, b) };
    if p >= r {
        return f64::NAN;
    }
    dot(&d[p..r], &dq[p..r]) / (dot(&d[p..r], &d[p..r]) * (dc[b] - dc[a])).sqrt()
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(p, q)| p * q).sum()
}

/// Two-phase check. Candidates: the best phases of the sample plus the best phases of what each of the best
/// single phases leaves unexplained, taking out all of that phase and only 60 % of it. Every pair is fitted by
/// least squares and scored like a single reference (cosine of the square roots and correlation of the slopes);
/// the best pair is compared with the best single phase.
#[allow(clippy::too_many_arguments)]
fn mixture(store: &Store, res: Vec<Match>, g: &[f64], range: (usize, usize), x: &[f64], y: &[f64], technique: &str, libs: &[String], tol: f64) -> Res<Option<Mixture>> {
    let (i0, i1) = range;
    let n = i1 - i0;
    let blur = blur_size(tol, technique, 2.0);
    let smooth = |v: &[f64]| uniform_filter_nearest(v, blur);
    let root = |v: &[f64]| smooth(&v.iter().map(|a| a.sqrt()).collect::<Vec<_>>());
    let row = to_grid(x, y, technique).ok_or("Spectrum does not overlap the library range")?.0;
    let yq: Vec<f64> = row[i0..i1].iter().map(|&v| v as f64 / 255.0).collect();
    let get = |lid: &str, k: usize| -> Res<Vec<f64>> {
        let l = store.load(lid)?;
        let m = l.matrix.as_ref().ok_or("Library without spectra")?;
        Ok(m.row(k)[i0..i1].iter().map(|&v| v as f64 / 255.0).collect())
    };
    // without the peaks: those of the other phase would count against a candidate
    let pool = distinct(res.into_iter().filter(|t| t.outside <= 0.2).map(|mut t| { t.score = t.cosine + t.pearson; t }).collect(), POOL);
    if pool.is_empty() {
        return Ok(None);
    }
    let b = smooth(&yq);
    let mut left: Vec<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> = Vec::new(); // blurred root, its sums, slopes, their sums
    for t in pool.iter().take(FIRST) {
        let c = get(&t.lib, t.k)?;
        let cs = smooth(&c);
        let k = dot(&cs, &b) / dot(&cs, &cs).max(f64::MIN_POSITIVE);
        for f in [1.0, 0.6] {
            let v: Vec<f64> = yq.iter().zip(&c).map(|(p, q)| (p - f * k * q).max(0.0)).collect();
            if min_max(&v).1 > 0.05 {
                let q = root(&v);
                let d = gradient(&q);
                left.push((cum_sq(&q), cum_sq(&d), q, d));
            }
        }
    }
    let mut items: Vec<(String, String, usize)> = pool.iter().map(|t| (t.name.clone(), t.lib.clone(), t.k)).collect();
    if !left.is_empty() {
        let s2 = cum_sq(&yq);
        let mut found: Vec<Vec<(f64, usize, usize)>> = vec![Vec::new(); left.len()];
        for (li, lid) in libs.iter().enumerate() {
            let Ok(l) = store.load(lid) else { continue };
            if l.meta.kind != "spectra" || l.meta.technique != technique {
                continue;
            }
            let Some(m) = &l.matrix else { continue };
            for (k, e) in l.meta.entries.iter().enumerate() {
                let lo = searchsorted(g, e.lo.unwrap_or(g[0])).clamp(i0, i1) - i0;
                let hi = ((searchsorted(g, e.hi.unwrap_or(g[g.len() - 1])) + 1).clamp(i0, i1) - i0).max(lo);
                if (s2[hi] - s2[lo]) / s2[n].max(f64::MIN_POSITIVE) < 0.8 {
                    continue; // the phase has to cover the signal
                }
                let mf = root(&m.row(k)[i0..i1].iter().map(|&v| v as f64 / 255.0).collect::<Vec<_>>());
                let (d, mm) = (gradient(&mf), dot(&mf, &mf));
                for ((q2, d2, q, dq), f) in left.iter().zip(&mut found) {
                    let v = dot(&mf, q) / (mm * (q2[hi] - q2[lo])).sqrt() + slopes(&d, dq, d2, lo, hi);
                    if v.is_finite() && v > 0.0 {
                        f.push((v, li, k));
                    }
                }
            }
        }
        for mut f in found {
            f.sort_by(|p, r| r.0.total_cmp(&p.0));
            let mut seen = HashSet::new();
            for (_, li, k) in f {
                if seen.len() == SECOND {
                    break;
                }
                let name = store.load(&libs[li])?.meta.entries[k].name.clone();
                if seen.insert(name.to_lowercase()) {
                    items.push((name, libs[li].clone(), k));
                }
            }
        }
    }
    let mut seen = HashSet::new();
    items.retain(|t| seen.insert(t.clone()));
    let c: Vec<Vec<f64>> = items.iter().map(|t| get(&t.1, t.2)).collect::<Res<_>>()?;
    let cs: Vec<Vec<f64>> = c.iter().map(|v| smooth(v)).collect();
    let qs = root(&yq);
    let qd = gradient(&qs);
    let (ns, nd) = (dot(&qs, &qs).sqrt(), dot(&qd, &qd).sqrt());
    let score = |fit: &[f64]| -> f64 {
        let f = root(fit);
        let d = gradient(&f);
        let v = (dot(&f, &qs) / (dot(&f, &f).sqrt() * ns) + dot(&d, &qd) / (dot(&d, &d).sqrt() * nd)) / 2.0;
        if v.is_finite() { v } else { 0.0 }
    };
    let ss = dot(&b, &b).max(f64::MIN_POSITIVE);
    let names: Vec<String> = items.iter().map(|t| t.0.to_lowercase()).collect();
    let r: Vec<f64> = cs.iter().map(|v| dot(v, &b)).collect();
    let mut pairs: Vec<(f64, usize, usize, f64, f64)> = Vec::new();
    for i in 0..items.len() {
        let gii = dot(&cs[i], &cs[i]);
        for j in i + 1..items.len() {
            let (gjj, gij) = (dot(&cs[j], &cs[j]), dot(&cs[i], &cs[j]));
            let det = gii * gjj - gij * gij;
            let (k1, k2) = ((r[i] * gjj - r[j] * gij) / det, (r[j] * gii - r[i] * gij) / det);
            if det <= 1e-9 * gii * gjj || k1 <= 0.0 || k2 <= 0.0 || names[i] == names[j] {
                continue;
            }
            let fit: Vec<f64> = c[i].iter().zip(&c[j]).map(|(p, q)| k1 * p + k2 * q).collect();
            pairs.push((score(&fit), i, j, k1, k2));
        }
    }
    pairs.sort_by(|p, q| q.0.total_cmp(&p.0));
    let mut seen = HashSet::new();
    let mut best: Vec<Pair> = Vec::new();
    for (v, i, j, k1, k2) in pairs {
        let key = if names[i] < names[j] { (&names[i], &names[j]) } else { (&names[j], &names[i]) };
        if best.len() == PAIRS {
            break;
        }
        if seen.insert(key) {
            let f = k1 / (k1 + k2);
            best.push(Pair { score: 100.0 * v, r2: (k1 * r[i] + k2 * r[j]) / ss,
                components: vec![Component { name: items[i].0.clone(), fraction: f }, Component { name: items[j].0.clone(), fraction: 1.0 - f }] });
        }
    }
    if best.is_empty() {
        return Ok(None);
    }
    let top = best.remove(0);
    let gain = top.score / 100.0 - c.iter().map(|v| score(v)).fold(0.0, f64::max);
    let single_r2 = cs.iter().zip(&r).map(|(v, r)| r * r / dot(v, v).max(1e-12)).fold(0.0, f64::max) / ss;
    let small = top.components[0].fraction.min(top.components[1].fraction);
    // on 100 pure spectra from other laboratories a gain of 0.08 is exceeded by 10 %, by about 80 % of mixtures
    Ok(Some(Mixture { score: top.score, r2: top.r2, single_r2, gain, likely: gain > 0.08 && small > 0.1, components: top.components, others: best }))
}

fn match_xrd(store: &Store, x: &[f64], y: &[f64], libs: &[String], tol: f64, w: &[f64], peaks: Option<&[[f64; 2]]>, wavelength: f64) -> Vec<Match> {
    let (lo, hi) = min_max(y);
    let yn: Vec<f64> = y.iter().map(|v| (v - lo) / if hi > lo { hi - lo } else { 1.0 }).collect();
    let sp: Vec<[f64; 2]> = match peaks {
        Some(p) => p.to_vec(),
        None => sample_peaks(x, &yn, 25),
    };
    let mut scored: Vec<(f64, Vec<[f64; 2]>, Vec<[f64; 2]>, String, usize, String)> = Vec::new();
    for lid in libs {
        let Ok(l) = store.load(lid) else { continue };
        if l.meta.kind != "peaks" || l.meta.technique != "xrd" {
            continue;
        }
        for (k, e) in l.meta.entries.iter().enumerate() {
            let mut rp: Vec<[f64; 2]> = e.peaks.clone();
            if (wavelength - CU_KA).abs() > 1e-4 {
                // re-map 2-theta via d-spacing
                rp = rp.into_iter().filter_map(|p| {
                    let s = (p[0] / 2.0).to_radians().sin() * wavelength / CU_KA;
                    (s < 1.0).then(|| [2.0 * s.asin().to_degrees(), p[1]])
                }).collect();
            }
            rp.retain(|p| p[0] >= x[0] && p[0] <= x[x.len() - 1]);
            let (ps, pairs) = peak_score(&sp, &rp, tol);
            scored.push((ps, pairs, rp, lid.clone(), k, l.meta.title.clone()));
        }
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0));
    let ynorm = dot(&yn, &yn).sqrt();
    let ymean = crate::util::mean(&yn);
    let mut res = Vec::new();
    for (ps, pairs, rp, lid, k, title) in scored.into_iter().take(PREFILTER) {
        let Ok(l) = store.load(&lid) else { continue };
        let e = &l.meta.entries[k];
        let mut r: Vec<f64> = x.iter().map(|&xi| rp.iter().map(|p| p[1] * (-0.5 * ((xi - p[0]) / 0.08).powi(2)).exp()).sum()).collect();
        let m = min_max(&r).1;
        let m = if m != 0.0 { m } else { 1.0 };
        r.iter_mut().for_each(|v| *v /= m);
        let nr = dot(&r, &r).sqrt();
        let den = nr * ynorm;
        let cos = dot(&r, &yn) / if den != 0.0 { den } else { 1.0 };
        let rmean = crate::util::mean(&r);
        let sd = crate::util::std(&r);
        let pear = if sd != 0.0 {
            let cov: f64 = r.iter().zip(&yn).map(|(a, b)| (a - rmean) * (b - ymean)).sum();
            let vy: f64 = yn.iter().map(|b| (b - ymean).powi(2)).sum();
            cov / ((r.iter().map(|a| (a - rmean).powi(2)).sum::<f64>() * vy).sqrt())
        } else {
            0.0
        };
        res.push(Match {
            name: e.name.clone(), formula: e.formula.clone(), system: e.system.clone(), info: e.info.clone(), library: title,
            score: combine(cos, pear, ps, w), cosine: cos, pearson: if pear.is_finite() { pear } else { 0.0 }, peak: ps, pairs,
            ref_peaks: rp, outside: 0.0, reference: Some(RefCurve { x: x.to_vec(), y: r }), lib: lid, k, range: (0, 0),
        });
    }
    res
}

fn cos_pearson(u: &[f64], v: &[f64]) -> (f64, f64) {
    let cos = |a: &[f64], b: &[f64]| {
        let n = (dot(a, a) * dot(b, b)).sqrt();
        if n > 0.0 { dot(a, b) / n } else { 0.0 }
    };
    let centred = |a: &[f64]| { let m = crate::util::mean(a); a.iter().map(|v| v - m).collect::<Vec<_>>() };
    (cos(u, v), cos(&centred(u), &centred(v)))
}

/// Reflectance: compared as band depths (continuum removed over the shared range), so brightness, grain
/// size and slope do not decide. Scores as for the other spectra: cosine, Pearson, band positions.
#[allow(clippy::too_many_arguments)]
fn match_vnir(store: &Store, x: &[f64], y: &[f64], libs: &[String], tol: f64, w: &[f64], peaks: Option<&[[f64; 2]]>, n: usize) -> Res<MatchResult> {
    let g = grid("vnir");
    let (_, lo, hi) = to_grid(x, y, "vnir").ok_or("Spectrum does not overlap the library range (0.35-4 µm)")?;
    let (i0, i1) = (searchsorted(&g, lo), searchsorted(&g, hi) + 1);
    let gg = &g[i0..i1];
    let q = band_depth(gg, &crate::util::interp(gg, x, y));
    let qmax = min_max(&q).1;
    if qmax < 0.01 {
        return Err("No absorption band deeper than 1 % in this spectrum, so there is nothing to identify".into());
    }
    let sp = peaks.map(|p| p.to_vec()).unwrap_or_else(|| sample_peaks(gg, &q, 15));
    let blur = blur_size(tol, "vnir", 2.0);
    let qb = uniform_filter_nearest(&q, blur);
    // (cosine, Pearson, library, entry, first grid point, band depths)
    let mut cands: Vec<(f64, f64, std::sync::Arc<crate::library::Loaded>, usize, usize, Vec<f64>)> = Vec::new();
    for lid in libs {
        let Ok(l) = store.load(lid) else { continue };
        if l.meta.kind != "spectra" || l.meta.technique != "vnir" {
            continue;
        }
        let Some(m) = &l.matrix else { continue };
        for (k, e) in l.meta.entries.iter().enumerate() {
            let a = searchsorted(&g, e.lo.unwrap_or(g[0])).max(i0);
            let b = (searchsorted(&g, e.hi.unwrap_or(g[g.len() - 1])) + 1).min(i1);
            if (b.saturating_sub(a) as f64) < (0.8 * (i1 - i0) as f64).max(21.0) {
                continue;
            }
            let row: Vec<f64> = m.row(k)[a..b].iter().map(|&v| v as f64).collect();
            let d = band_depth(&g[a..b], &row);
            if min_max(&d).1 < 0.01 {
                continue;
            }
            let (cos, pear) = cos_pearson(&qb[a - i0..b - i0], &uniform_filter_nearest(&d, blur));
            cands.push((cos, pear, l.clone(), k, a, d));
        }
    }
    cands.sort_by(|p, r| (w[0] * r.0 + w[1] * r.1.max(0.0)).total_cmp(&(w[0] * p.0 + w[1] * p.1.max(0.0))));
    let take = if w[0] + w[1] > 0.0 { PREFILTER } else { usize::MAX };
    let out = cands.into_iter().take(take).map(|(cos, pear, l, k, a, d)| {
        let e = &l.meta.entries[k];
        let gx = &g[a..a + d.len()];
        let dmax = min_max(&d).1;
        let rp: Vec<[f64; 2]> = sample_peaks(gx, &d, 15).into_iter().map(|p| [p[0], p[1] * 100.0 / dmax]).collect();
        let sps: Vec<[f64; 2]> = sp.iter().copied().filter(|p| p[0] >= gx[0] && p[0] <= gx[gx.len() - 1]).collect();
        let (ps, pairs) = peak_score(&sps, &rp, tol);
        Match {
            name: e.name.clone(), formula: e.formula.clone(), system: e.system.clone(), info: e.info.clone(), library: l.meta.title.clone(),
            score: combine(cos, pear, ps, w), cosine: cos, pearson: pear, peak: ps, pairs, ref_peaks: rp, outside: 0.0,
            reference: Some(RefCurve { x: gx.to_vec(), y: d.iter().map(|v| (v / dmax * 1e4).round() / 1e4).collect() }),
            lib: l.meta.id.clone(), k, range: (0, 0),
        }
    }).collect();
    let sample = RefCurve { x: gg.to_vec(), y: q.iter().map(|v| (v / qmax * 1e4).round() / 1e4).collect() };
    Ok(MatchResult { matches: distinct(out, n), mixture: None, sample: Some(sample) })
}

pub struct Query<'a> {
    pub x: &'a [f64],
    pub y: &'a [f64],
    pub technique: &'a str,
    pub libraries: &'a [String],
    pub tolerance: f64,
    pub weights: &'a [f64],
    pub mixture: bool,
    pub peaks: Option<&'a [[f64; 2]]>,
    pub wavelength: f64,
    pub n: usize,
    pub auto_baseline: bool,
}

pub fn run(store: &Store, qr: &Query) -> Res<MatchResult> {
    if qr.weights.len() < 3 {
        return Err("weights must have three values".into());
    }
    let (x, mut y) = sort_xy(qr.x, qr.y);
    if x.is_empty() {
        return Err("Empty spectrum".into());
    }
    if qr.technique == "vnir" {
        return match_vnir(store, &x, &y, qr.libraries, qr.tolerance, qr.weights, qr.peaks, qr.n);
    }
    if qr.auto_baseline && y.len() > 20 {
        // search copy only; the workspace spectrum is untouched
        // Raman: cut, not lifted by its deepest dip, which the square root would enlarge
        let (b, floor) = if qr.technique == "raman" { (background(&x, &y, 50.0), 0.0) } else { (asls(&y, 1e6, 0.01), f64::NEG_INFINITY) };
        y = y.iter().zip(&b).map(|(a, c)| (a - c).max(floor)).collect();
    }
    if qr.technique == "moss" {
        // transmission: absorption points down, the references point up
        let (lo, hi) = min_max(&y);
        let mid = crate::util::median(&y);
        if mid - lo > hi - mid {
            y.iter_mut().for_each(|v| *v = hi - *v);
        }
    }
    if qr.technique == "xrd" {
        let m = match_xrd(store, &x, &y, qr.libraries, qr.tolerance, qr.weights, qr.peaks, qr.wavelength);
        return Ok(MatchResult { matches: distinct(m, qr.n), mixture: None, sample: None });
    }
    if grid_spec(qr.technique).is_none() {
        return Err(format!("Unknown technique '{}'", qr.technique));
    }
    let s = match_spectra(store, &x, &y, qr.technique, qr.libraries, qr.tolerance, qr.weights, qr.peaks)?;
    let mix = if qr.mixture && !s.out.is_empty() {
        mixture(store, s.out.clone(), &s.g, s.range, &x, &y, qr.technique, qr.libraries, qr.tolerance)?
    } else {
        None
    };
    let mut top = distinct(s.out, qr.n);
    for t in top.iter_mut() {
        let l = store.load(&t.lib)?;
        let m = l.matrix.as_ref().unwrap();
        let (j0, j1) = t.range;
        let ry: Vec<f64> = m.row(t.k)[j0..j1].iter().map(|&v| v as f64).collect();
        let mx = { let v = min_max(&ry).1; if v != 0.0 { v } else { 1.0 } };
        t.reference = Some(RefCurve { x: s.g[j0..j1].to_vec(), y: ry.iter().map(|v| (v / mx * 1e4).round() / 1e4).collect() });
    }
    let sample = (qr.technique == "moss").then(|| {
        let (lo, hi) = min_max(&y);
        let r = if hi > lo { hi - lo } else { 1.0 };
        RefCurve { x: x.clone(), y: y.iter().map(|v| ((v - lo) / r * 1e4).round() / 1e4).collect() }
    });
    Ok(MatchResult { matches: top, mixture: mix, sample })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn peak_score_and_slopes() {
        let (s, pairs) = peak_score(&[[464.0, 1.0], [206.0, 0.3]], &[[466.0, 100.0], [128.0, 25.0]], 8.0);
        assert!((s - 2.0 * 0.8 * (1.0 / 1.3) / (0.8 + 1.0 / 1.3)).abs() < 1e-12);
        assert_eq!(pairs, vec![[464.0, 466.0]]);
        let y = [0.0, 1.0, 4.0, 1.0, 0.0, 2.0];
        let d = gradient(&y);
        assert_eq!(d, vec![1.0, 2.0, 0.0, -2.0, 0.5, 2.0]);
        assert!((slopes(&d, &d, &cum_sq(&d), 0, 6) - 1.0).abs() < 1e-12); // a constant background changes nothing
        assert!(slopes(&d, &d, &cum_sq(&d), 2, 3).is_nan());
    }
}
