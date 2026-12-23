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
const POOL: usize = 12;
const SECOND: usize = 5;
const FIRST: usize = 3;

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
pub struct Mixture {
    pub r2: f64,
    pub single_r2: f64,
    pub gain: f64,
    pub likely: bool,
    pub second_peak: f64,
    pub components: Vec<Component>,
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
    let qb = uniform_filter_nearest(&q[i0..i1], blur);
    q[i0..i1].copy_from_slice(&qb);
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
            let raw: Vec<f64> = m.row(k)[i0..i1].iter().map(|&v| v as f64 / 255.0).collect();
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
            let pear = ((n * smq - sm * sq) / ((n * smm - sm * sm) * (n * sqq - sq * sq)).sqrt()).clamp(-1.0, 1.0);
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

fn col(store: &Store, t: &Match, range: (usize, usize), blur: usize) -> Res<Vec<f64>> {
    let l = store.load(&t.lib)?;
    let m = l.matrix.as_ref().ok_or("library without spectra")?;
    let row: Vec<f64> = m.row(t.k)[range.0..range.1].iter().map(|&v| v as f64 / 255.0).collect();
    Ok(uniform_filter_nearest(&row, blur))
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(p, q)| p * q).sum()
}

/// Non-negative least squares for one column: (coefficient, residual norm).
fn nnls1(c: &[f64], b: &[f64]) -> (f64, f64) {
    let cc = dot(c, c);
    let k = if cc > 0.0 { (dot(c, b) / cc).max(0.0) } else { 0.0 };
    (k, b.iter().zip(c).map(|(p, q)| (p - k * q).powi(2)).sum::<f64>().sqrt())
}

/// Exact non-negative least squares for two columns: ([k1, k2], residual norm).
fn nnls2(c1: &[f64], c2: &[f64], b: &[f64]) -> ([f64; 2], f64) {
    let res = |k1: f64, k2: f64| b.iter().zip(c1).zip(c2).map(|((p, a), c)| (p - k1 * a - k2 * c).powi(2)).sum::<f64>().sqrt();
    let (a11, a12, a22) = (dot(c1, c1), dot(c1, c2), dot(c2, c2));
    let (r1, r2) = (dot(c1, b), dot(c2, b));
    let det = a11 * a22 - a12 * a12;
    let mut best: Option<([f64; 2], f64)> = None;
    let mut consider = |k: [f64; 2]| {
        let r = res(k[0], k[1]);
        if best.map_or(true, |(_, br)| r < br) {
            best = Some((k, r));
        }
    };
    if det.abs() > 1e-12 {
        let k1 = (r1 * a22 - r2 * a12) / det;
        let k2 = (a11 * r2 - a12 * r1) / det;
        if k1 > 0.0 && k2 > 0.0 {
            return ([k1, k2], res(k1, k2));
        }
    }
    consider([nnls1(c1, b).0, 0.0]);
    consider([0.0, nnls1(c2, b).0]);
    best.unwrap()
}

fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let (ma, mb) = (a.iter().sum::<f64>() / n, b.iter().sum::<f64>() / n);
    let (mut sab, mut saa, mut sbb) = (0.0, 0.0, 0.0);
    for (p, q) in a.iter().zip(b) {
        sab += (p - ma) * (q - mb);
        saa += (p - ma) * (p - ma);
        sbb += (q - mb) * (q - mb);
    }
    if saa > 0.0 && sbb > 0.0 { sab / (saa * sbb).sqrt() } else { 0.0 }
}

/// Two-phase check. Candidates: the best phases of the sample plus the best phases of what each of the
/// three best single phases leaves unexplained. Every pair is fitted by non-negative least squares and
/// scored like a single reference (cosine, Pearson, peaks) with the fitted sum as the reference; the best
/// pair is compared with the best single phase.
#[allow(clippy::too_many_arguments)]
fn mixture(store: &Store, res: Vec<Match>, g: &[f64], range: (usize, usize), x: &[f64], y: &[f64], technique: &str, libs: &[String], tol: f64, w: &[f64]) -> Res<Option<Mixture>> {
    let (i0, i1) = range;
    let gg = &g[i0..i1];
    // blurred over twice the tolerance so a small shift does not leave a fake residual
    let blur = blur_size(tol, technique, 1.0);
    let row = to_grid(x, y, technique).ok_or("Spectrum does not overlap the library range")?.0;
    let qraw: Vec<f64> = row[i0..i1].iter().map(|&v| v as f64 / 255.0).collect();
    let b = uniform_filter_nearest(&qraw, blur);
    let ss = { let s = dot(&b, &b); if s != 0.0 { s } else { 1.0 } };
    let sp = sample_peaks(gg, &qraw, 15);
    let (glo, ghi) = (gg[0], gg[gg.len() - 1]);
    let rpk = |t: &Match, k: f64| -> Vec<[f64; 2]> { t.ref_peaks.iter().filter(|p| glo <= p[0] && p[0] <= ghi).map(|p| [p[0], p[1] * k]).collect() };
    let score = |fit: &[f64], rp: &[[f64; 2]]| -> f64 {
        let nf = (dot(fit, fit) * dot(&b, &b)).sqrt();
        let cos = if nf != 0.0 { dot(fit, &b) / nf } else { 0.0 };
        combine(cos, pearson(fit, &b), peak_score(&sp, rp, tol).0, w)
    };
    let bmax = min_max(&b).1;
    let mut pool = distinct(res, POOL);
    let mut names: HashSet<String> = pool.iter().map(|t| t.name.to_lowercase()).collect();
    let (mut single_r2, mut single) = (0.0f64, 0.0f64);
    for i in 0..pool.len().min(FIRST) {
        let c = col(store, &pool[i], range, blur)?;
        let (k, r) = nnls1(&c, &b);
        single_r2 = single_r2.max(1.0 - r * r / ss);
        single = single.max(score(&c, &rpk(&pool[i], 1.0)));
        let left: Vec<f64> = b.iter().zip(&c).map(|(p, q)| (p - k * q).max(0.0)).collect();
        if min_max(&left).1 > 0.15 * bmax {
            let Ok(s2) = match_spectra(store, gg, &left, technique, libs, tol, w, None) else { continue };
            for t2 in distinct(s2.out, SECOND) {
                if names.insert(t2.name.to_lowercase()) {
                    pool.push(t2);
                }
            }
        }
    }
    let cols: Vec<Vec<f64>> = pool.iter().map(|t| col(store, t, range, blur)).collect::<Res<_>>()?;
    let mut best: Option<(f64, usize, usize, [f64; 2], f64)> = None;
    for i in 0..pool.len() {
        for j in i + 1..pool.len() {
            let (k, r) = nnls2(&cols[i], &cols[j], &b);
            if k[0].min(k[1]) <= 0.0 {
                continue;
            }
            let fit: Vec<f64> = cols[i].iter().zip(&cols[j]).map(|(p, q)| k[0] * p + k[1] * q).collect();
            let mut rp = rpk(&pool[i], k[0]);
            rp.extend(rpk(&pool[j], k[1]));
            let v = score(&fit, &rp);
            if best.map_or(true, |m| v > m.0) {
                best = Some((v, i, j, k, 1.0 - r * r / ss));
            }
        }
    }
    let Some((v, i, j, k, r2)) = best else { return Ok(None) };
    // the peaks of each phase must be present in what the other phase leaves unexplained
    let mut ev = f64::INFINITY;
    for (a, o, ko) in [(i, j, k[1]), (j, i, k[0])] {
        let left: Vec<f64> = b.iter().zip(&cols[o]).map(|(p, q)| (p - ko * q).max(0.0)).collect();
        ev = ev.min(peak_score(&sample_peaks(gg, &left, 15), &rpk(&pool[a], 1.0), tol).0);
    }
    let s = k[0] + k[1];
    let gain = (v - single) / 100.0;
    Ok(Some(Mixture {
        r2, single_r2, gain, second_peak: ev, likely: gain > 0.04 && k[0].min(k[1]) / s > 0.1 && ev >= 0.6,
        components: vec![Component { name: pool[i].name.clone(), fraction: k[0] / s }, Component { name: pool[j].name.clone(), fraction: k[1] / s }],
    }))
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
        let b = if qr.technique == "raman" { background(&x, &y, 50.0) } else { asls(&y, 1e6, 0.01) };
        y = y.iter().zip(&b).map(|(a, c)| a - c).collect();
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
        mixture(store, s.out.clone(), &s.g, s.range, &x, &y, qr.technique, qr.libraries, qr.tolerance, qr.weights)?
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
    fn peak_score_and_nnls() {
        let (s, pairs) = peak_score(&[[464.0, 1.0], [206.0, 0.3]], &[[466.0, 100.0], [128.0, 25.0]], 8.0);
        assert!((s - 2.0 * 0.8 * (1.0 / 1.3) / (0.8 + 1.0 / 1.3)).abs() < 1e-12);
        assert_eq!(pairs, vec![[464.0, 466.0]]);
        let c1 = [1.0, 0.0, 1.0];
        let c2 = [0.0, 1.0, 1.0];
        let b = [2.0, 3.0, 5.0];
        let (k, r) = nnls2(&c1, &c2, &b);
        assert!((k[0] - 2.0).abs() < 1e-12 && (k[1] - 3.0).abs() < 1e-12 && r < 1e-12);
        let (k, _) = nnls2(&c1, &c2, &[-1.0, 3.0, 2.0]);
        assert_eq!(k[0], 0.0);
    }
}
