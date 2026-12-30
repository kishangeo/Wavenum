//! Library search: cosine + Pearson + shift-tolerant peak matching, optional search for the phases of a mixture.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::library::{band_depth, grid, grid_spec, phase_key, to_grid, Store};
use crate::peaks::find_peaks;
use crate::processing::{asls, background, despike};
use crate::util::{min_max, round_half_even, searchsorted, sort_xy, uniform_filter_nearest, Res};
use rayon::prelude::*;
use serde::Serialize;
use std::collections::{HashMap, HashSet};

/// Wavelength the XRD library was computed at: pymatgen's 'CuKa', the weighted K-alpha average.
pub const CU_KA: f64 = 1.54184;
/// 2theta range of the library patterns for Cu Ka (builder.rs).
const XRD_RANGE: (f64, f64) = (4.0, 90.0);
const PREFILTER: usize = 300; // peak scoring only for the best N by first-pass score
// mixture search: most phases, phases of the sample, phases of each residual, combinations taken further and
// subtracted at each step, combinations reported
const MOST: usize = 4;
const POOL: usize = 30;
const SECOND: usize = 8;
const BEAM: usize = 20;
const FIRST: usize = 8;
const REPORT: usize = 5;
const FTIR_HIGH: f64 = 0.3; // weight of FTIR bands above 1800 cm-1, where adsorbed water and C-H of organic traces add bands
const SHIFT_COST: f64 = 0.005; // per cm-1 a reference is moved to fit the calibration of the sample
const ELEMENTS: &str = " Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr \
Nb Mo Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th U "; // H to F are hardly seen by EDS: never used to exclude a phase

/// Raman and XRD: a common mineral goes before a rare one that scores up to this much better.
const COMMON_BONUS: f64 = 0.02;
/// Times this much in the list of matches for Raman (not in mixtures).
const RAMAN_LIST: f64 = 2.0;

/// Common rock-forming, ore, alteration and meteorite minerals.
fn is_common(name: &str) -> bool {
    static COMMON: std::sync::OnceLock<HashSet<String>> = std::sync::OnceLock::new();
    listed(name, COMMON.get_or_init(|| include_str!("../../backend/common_minerals.txt").split_whitespace().flat_map(|n| [n.to_string(), phase_key(n)]).collect()))
}

/// Minerals named by Rubin and Ma (2017), Meteoritic minerals and their origins, that the libraries hold.
fn is_meteoritic(name: &str) -> bool {
    static METEORITIC: std::sync::OnceLock<HashSet<String>> = std::sync::OnceLock::new();
    let known = METEORITIC.get_or_init(|| include_str!("../../backend/meteorite_minerals.txt").split_whitespace().flat_map(|n| [n.to_string(), phase_key(n)]).collect());
    listed(name, known) || listed(name.split('(').next().unwrap(), known)
}

/// Whether a list holds a mineral, also with a suffix such as in Allanite-(Ce).
fn listed(name: &str, c: &HashSet<String>) -> bool {
    let n: String = phase_key(name).chars().filter(char::is_ascii_lowercase).collect();
    c.contains(&n) || ["ce", "la", "nd", "y", "ca", "na", "k", "mg", "fe"].iter().any(|s| n.strip_suffix(s).is_some_and(|m| c.contains(m)))
}

fn bonus(technique: &str, name: &str) -> f64 {
    if matches!(technique, "raman" | "xrd") && is_common(name) { COMMON_BONUS } else { 0.0 }
}

/// Elements of a formula, without light ones and traces (fewer than 0.15 atoms).
fn elements_of(formula: &str) -> HashSet<String> {
    let c: Vec<char> = formula.chars().collect();
    let mut out = HashSet::new();
    let mut i = 0;
    while i < c.len() {
        if !c[i].is_ascii_uppercase() {
            i += 1;
            continue;
        }
        let mut e = c[i].to_string();
        i += 1;
        if i < c.len() && c[i].is_ascii_lowercase() {
            e.push(c[i]);
            i += 1;
        }
        let mut n = String::new();
        while i < c.len() && (c[i].is_ascii_digit() || (c[i] == '.' && !n.contains('.'))) {
            n.push(c[i]);
            i += 1;
        }
        if ELEMENTS.contains(&format!(" {e} ")) && n.parse::<f64>().map_or(true, |v| v >= 0.15) {
            out.insert(e);
        }
    }
    out
}

/// Whether a Raman reference can point to a mineral. One without a band (only the rise beside the laser line) and the
/// rare-earth glass standards (GlassDy ...) fit what is left of any background. Own libraries stay.
fn tells(meta: &crate::library::Meta, e: &crate::library::Entry) -> bool {
    let glass = e.name.strip_prefix("Glass").is_some_and(|r| { let b = r.as_bytes(); matches!(b.len(), 1 | 2) && b[0].is_ascii_uppercase() && b[1..].iter().all(u8::is_ascii_lowercase) });
    meta.technique != "raman" || meta.id.starts_with("user_") || (!glass && e.peaks.iter().any(|p| p[0] >= e.lo.unwrap_or(0.0) + 20.0))
}

/// Whether a phase consists of the given elements only; phases without a formula stay. The word "meteorite" among
/// the elements leaves only minerals known from meteorites; own libraries stay.
fn allowed(lib: &str, e: &crate::library::Entry, elements: &[String]) -> bool {
    let meteorite = elements.iter().any(|w| w == "meteorite");
    (elements.iter().all(|w| w == "meteorite" || w == "unusual") || elements_of(&e.formula).iter().all(|e| elements.contains(e)))
        && (!meteorite || lib.starts_with("user_") || is_meteoritic(&e.name))
}

/// Grid steps by which a reference may move to meet the calibration of the sample.
fn shifts(tol: f64, technique: &str) -> Vec<isize> {
    let n = if matches!(technique, "raman" | "ftir") { (round_half_even(tol / grid_spec(technique).unwrap().2) as isize / 2).min(4) } else { 0 };
    (-n..=n).map(|k| 2 * k).collect()
}

/// Values moved by s points; what comes in from the side is 0.
fn moved(v: &[f64], s: isize) -> Vec<f64> {
    (0..v.len() as isize).map(|i| if i - s >= 0 && i - s < v.len() as isize { v[(i - s) as usize] } else { 0.0 }).collect()
}


#[derive(Serialize, Debug, Clone)]
pub struct RefCurve {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

#[derive(Serialize, Debug, Clone)]
pub struct Match {
    pub name: String,
    /// The same for every way of writing the name.
    pub key: String,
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
    /// cm-1 by which the bands of the sample lie above those of the reference.
    pub shift: f64,
    /// XRD: how many times the layer lines of the reference were raised for grains lying flat; 1 is the reference as it is.
    pub texture: f64,
    /// Part of the sample's signal that this reference does not cover: not compared.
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
    /// XRD: its share by weight, when the reference intensity ratio of every phase is known.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub weight: Option<f64>,
    /// Phases that fit nearly as well in its place.
    pub alternatives: Vec<String>,
    /// By how much the bands of the sample lie above those of the reference.
    pub shift: f64,
    /// Its part of the fit, to be drawn; the sum is 1 at the top. Best combination only.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub y: Vec<f64>,
}

#[derive(Serialize, Debug, Clone)]
pub struct Combination {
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
    pub others: Vec<Combination>,
    /// Axis of the fit.
    pub x: Vec<f64>,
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

fn match_spectra(store: &Store, x: &[f64], y: &[f64], technique: &str, libs: &[String], tol: f64, w: &[f64], peaks: Option<&[[f64; 2]]>, elements: &[String]) -> Res<Spectral> {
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
    let use_slopes = matches!(technique, "raman" | "ftir");
    let high = high(technique, &g[i0..i1]);
    if use_slopes {
        q.iter_mut().for_each(|v| *v = v.sqrt()); // square root: weak bands count too, one strong band does not decide alone
    }
    let qb = uniform_filter_nearest(&q[i0..i1], blur);
    q[i0..i1].copy_from_slice(&qb);
    let step = grid_spec(technique).unwrap().2;
    // Raman and FTIR: the sample moved against the references: (shift, values, their sums, slopes, their sums)
    let views: Vec<View> = if use_slopes { shifts(tol, technique).into_iter().map(|k| view(&qb, k, step, &high)).collect() } else { Vec::new() };
    let mut c1 = vec![0.0; q.len() + 1];
    let mut c2 = vec![0.0; q.len() + 1];
    for i in 0..q.len() {
        c1[i + 1] = c1[i] + q[i];
        c2[i + 1] = c2[i] + q[i] * q[i];
    }
    let need = 100f64.max(0.25 * (i1 - i0) as f64);
    let mut cands: Vec<(f64, f64, String, usize, isize)> = Vec::new();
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
            if n < need || !tells(&l.meta, e) || !allowed(&l.meta.id, e, elements) {
                continue;
            }
            let raw: Vec<f64> = m.row(k)[i0..i1].iter().map(|&v| if use_slopes { (v as f64 / 255.0).sqrt() } else { v as f64 / 255.0 }).collect();
            let mut mf = uniform_filter_nearest(&raw, blur);
            let mut d = Vec::new();
            if use_slopes {
                d = weighted(gradient(&mf), &high);
                mf = weighted(mf, &high);
            }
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
            let (mut cos, mut pear, mut by) = (smq / (smm * sqq).sqrt(), (n * smq - sm * sq) / ((n * smm - sm * sm) * (n * sqq - sq * sq)).sqrt(), 0);
            if use_slopes {
                (cos, pear, by) = best_view(&mf[..], &d, smm, &views, a - i0, b - i0);
            }
            let (cos, pear) = (cos.clamp(-1.0, 1.0), pear.clamp(-1.0, 1.0));
            if cos.is_finite() && pear.is_finite() {
                cands.push((cos, pear, lid.clone(), k, by));
            }
        }
    }
    cands.sort_by(|p, r| (w[0] * r.0 + w[1] * r.1.max(0.0)).total_cmp(&(w[0] * p.0 + w[1] * p.1.max(0.0))));
    let mut out = Vec::new();
    // with no weight on the correlations there is no first-pass ranking: score the peaks of every candidate
    let take = if w[0] + w[1] > 0.0 { PREFILTER } else { usize::MAX };
    for (cos, pear, lid, k, by) in cands.into_iter().take(take) {
        let l = store.load(&lid)?;
        let e = &l.meta.entries[k];
        let (elo, ehi) = (e.lo.unwrap_or(f64::NEG_INFINITY), e.hi.unwrap_or(f64::INFINITY));
        let rp: Vec<[f64; 2]> = e.peaks.iter().copied().filter(|p| lo <= p[0] && p[0] <= hi).collect();
        let sps: Vec<[f64; 2]> = sp.iter().copied().filter(|p| p[0] >= elo && p[0] <= ehi).collect();
        let (ps, pairs) = peak_score(&sps, &rp, tol);
        let j0 = searchsorted(&g, elo).max(i0);
        let j1 = (searchsorted(&g, ehi) + 1).min(i1);
        out.push(Match {
            name: e.name.clone(), key: String::new(), formula: e.formula.clone(), system: e.system.clone(), info: e.info.clone(),
            library: l.meta.title.clone(), score: combine(cos, pear, ps, w), cosine: cos, pearson: pear, peak: ps,
            pairs, ref_peaks: e.peaks.clone(), shift: by as f64 * step, texture: 1.0, outside: ((1.0 - (c2[j1] - c2[j0]) / c2[q.len()].max(f64::MIN_POSITIVE)) * 1e3).round() / 1e3, reference: None, lib: lid, k, range: (j0, j1),
        });
    }
    Ok(Spectral { out, g, range: (i0, i1) })
}

/// Points by which a mineral goes up the list because other references of it score nearly as well as its best one:
/// half a point each, less the further they lie below, 1.5 at most. The same spectrum in two libraries counts once.
fn agree<'a>(keys: &'a [String], scores: &[f64]) -> HashMap<&'a str, f64> {
    let mut by: HashMap<&str, Vec<f64>> = HashMap::new();
    for (k, &s) in keys.iter().zip(scores) {
        by.entry(k).or_default().push(s);
    }
    by.into_iter()
        .map(|(k, mut v)| {
            v.sort_by(|a, b| b.total_cmp(a));
            let sum: f64 = v.windows(2).filter(|w| w[0] - w[1] > 1e-4).map(|w| ((w[1] - v[0]) / 2.0).exp()).sum();
            (k, 0.5 * sum.min(3.0))
        })
        .collect()
}

fn distinct(res: Vec<Match>, n: usize, technique: &str) -> Vec<Match> {
    let keys: Vec<String> = res.iter().map(|r| phase_key(&r.name)).collect();
    let up = if technique == "raman" { agree(&keys, &res.iter().map(|r| r.score).collect::<Vec<_>>()) } else { HashMap::new() };
    let common = 100.0 * if technique == "raman" { RAMAN_LIST } else { 1.0 };
    let mut res: Vec<(f64, Match)> =
        res.into_iter().zip(&keys).map(|(r, k)| (r.score + common * bonus(technique, &r.name) + up.get(k.as_str()).unwrap_or(&0.0), r)).collect();
    res.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut seen = HashSet::new();
    let mut top = Vec::new();
    for (_, mut r) in res {
        r.key = phase_key(&r.name);
        if seen.insert(r.key.clone()) {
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

/// The sample (or what is left of it) moved by -shift points: shift, its cost, values, their sums, slopes, their sums.
type View = (isize, f64, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>);

/// Weight of each grid point: FTIR bands above 1800 cm-1 (water, organic traces) count less.
fn high(technique: &str, g: &[f64]) -> Vec<f64> {
    g.iter().map(|&v| if technique == "ftir" && v > 1800.0 { FTIR_HIGH } else { 1.0 }).collect()
}

fn weighted(mut v: Vec<f64>, h: &[f64]) -> Vec<f64> {
    v.iter_mut().zip(h).for_each(|(a, b)| *a *= b);
    v
}

fn view(q: &[f64], k: isize, step: f64, h: &[f64]) -> View {
    let v = moved(q, -k);
    let d = weighted(gradient(&v), h);
    let v = weighted(v, h);
    let (c, dc) = (cum_sq(&v), cum_sq(&d));
    (k, SHIFT_COST * k.unsigned_abs() as f64 * step, v, c, d, dc)
}

/// Cosine, correlation of the slopes (both less the cost of the shift) and shift of the view that fits a reference best.
/// mf: blurred reference, 0 outside [a, b); mm: its sum of squares.
fn best_view(mf: &[f64], d: &[f64], mm: f64, views: &[View], a: usize, b: usize) -> (f64, f64, isize) {
    let mut best = (f64::NAN, f64::NAN, 0);
    for (k, cost, v, c, dv, dc) in views {
        let (p, r) = (dot(&mf[a..b], &v[a..b]) / (mm * (c[b] - c[a])).sqrt() - cost, slopes(d, dv, dc, a, b) - cost);
        if (p + r).is_finite() && !(p + r <= best.0 + best.1) {
            best = (p, r, *k);
        }
    }
    best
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

/// A phase to try: name, library, entry, shift in grid steps.
type Phase = (String, String, usize, isize);

/// Best phases for each spectrum of `left` (what is left of the sample). A phase has to cover at least 80 % of
/// the signal of the whole sample y.
#[allow(clippy::too_many_arguments)]
fn search(store: &Store, left: &[Vec<f64>], technique: &str, libs: &[String], g: &[f64], (i0, i1): (usize, usize), blur: usize, sh: &[isize], y: &[f64], elements: &[String]) -> Res<Vec<Vec<Phase>>> {
    let n = i1 - i0;
    let step = grid_spec(technique).unwrap().2;
    let root = |v: &[f64]| uniform_filter_nearest(&v.iter().map(|a| a.sqrt()).collect::<Vec<_>>(), blur);
    let h = high(technique, &g[i0..i1]);
    let views: Vec<Vec<View>> = left.iter().map(|v| { let q = root(v); sh.iter().map(|&k| view(&q, k, step, &h)).collect() }).collect();
    let s2 = cum_sq(y);
    let mut found: Vec<Vec<(f64, usize, usize, isize)>> = vec![Vec::new(); left.len()];
    for (li, lid) in libs.iter().enumerate() {
        let Ok(l) = store.load(lid) else { continue };
        if l.meta.kind != "spectra" || l.meta.technique != technique {
            continue;
        }
        let Some(m) = &l.matrix else { continue };
        let rows: Vec<Vec<(f64, isize)>> = l.meta.entries.par_iter().enumerate().map(|(k, e)| {
            let lo = searchsorted(g, e.lo.unwrap_or(g[0])).clamp(i0, i1) - i0;
            let hi = ((searchsorted(g, e.hi.unwrap_or(g[g.len() - 1])) + 1).clamp(i0, i1) - i0).max(lo);
            if (s2[hi] - s2[lo]) / s2[n].max(f64::MIN_POSITIVE) < 0.8 || !tells(&l.meta, e) || !allowed(&l.meta.id, e, elements) {
                return Vec::new();
            }
            let mf = root(&m.row(k)[i0..i1].iter().map(|&v| v as f64 / 255.0).collect::<Vec<_>>());
            let d = weighted(gradient(&mf), &h);
            let mf = weighted(mf, &h);
            let mm = dot(&mf, &mf);
            let extra = 2.0 * bonus(technique, &e.name);
            views.iter().map(|v| { let (p, r, by) = best_view(&mf, &d, mm, v, lo, hi); (p + r + extra, by) }).collect()
        }).collect();
        for (k, r) in rows.iter().enumerate() {
            for (f, &(v, by)) in found.iter_mut().zip(r) {
                if v.is_finite() && v > 0.0 {
                    f.push((v, li, k, by));
                }
            }
        }
    }
    let mut out = Vec::new();
    for mut f in found {
        f.sort_by(|p, r| r.0.total_cmp(&p.0));
        let mut seen = HashSet::new();
        let mut top = Vec::new();
        for (_, li, k, by) in f {
            if top.len() == POOL {
                break;
            }
            let name = store.load(&libs[li])?.meta.entries[k].name.clone();
            if seen.insert(phase_key(&name)) {
                top.push((name, libs[li].clone(), k, by));
            }
        }
        out.push(top);
    }
    Ok(out)
}

/// Solution of the symmetric system a w = b by Gauss elimination (a few unknowns).
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for i in 0..n {
        let p = (i..n).max_by(|&p, &q| a[p][i].abs().total_cmp(&a[q][i].abs())).unwrap();
        a.swap(i, p);
        b.swap(i, p);
        for r in i + 1..n {
            let f = a[r][i] / a[i][i];
            for c in i..n {
                a[r][c] -= f * a[i][c];
            }
            b[r] -= f * b[i];
        }
    }
    for i in (0..n).rev() {
        b[i] = (b[i] - (i + 1..n).map(|c| a[i][c] * b[c]).sum::<f64>()) / a[i][i];
    }
    b
}

/// Mixture search in a spectrum on the library grid.
#[allow(clippy::too_many_arguments)]
fn spectra_mixture(store: &Store, g: &[f64], range: (usize, usize), x: &[f64], y: &[f64], technique: &str, libs: &[String], tol: f64, elements: &[String]) -> Res<Option<Mixture>> {
    let (i0, i1) = range;
    let blur = blur_size(tol, technique, 2.0);
    let sh = shifts(tol, technique);
    let sample = to_grid(x, y, technique).ok_or("Spectrum does not overlap the library range")?.0;
    let yq: Vec<f64> = sample[i0..i1].iter().map(|&v| v as f64 / 255.0).collect();
    let row = |t: &Phase| -> Res<Vec<f64>> {
        let l = store.load(&t.1)?;
        let m = l.matrix.as_ref().ok_or("Library without spectra")?;
        Ok(moved(&m.row(t.2)[i0..i1].iter().map(|&v| v as f64 / 255.0).collect::<Vec<_>>(), t.3))
    };
    mixture(&yq, &|t| bonus(technique, &t.0), &|v| uniform_filter_nearest(v, blur), &|left| search(store, left, technique, libs, g, range, blur, &sh, &yq, elements), &row, &few_bands, if technique == "ftir" { 0.035 } else { 0.06 }, [1.0, 0.6], &high(technique, &g[i0..i1]), &|_| f64::NAN).map(|m| drawn(m, &g[i0..i1], grid_spec(technique).unwrap().2))
}

/// Adds the x axis of the fit, and gives shifts in its unit.
fn drawn(mix: Option<Mixture>, x: &[f64], step: f64) -> Option<Mixture> {
    let r = |v: f64| (v * 1e4).round() / 1e4;
    mix.map(|mut m| {
        m.x = x.iter().map(|&v| r(v)).collect();
        m.components.iter_mut().for_each(|c| c.shift = r(c.shift * step));
        m
    })
}

const XRD_STEP: f64 = 0.04; // degrees 2-theta
const FEW: f64 = 0.06; // XRD: score taken off a phase with a single reflection in the range, half of it for two

fn gauss(x: f64, fwhm: f64) -> f64 {
    (-4.0 * std::f64::consts::LN_2 * (x / fwhm).powi(2)).exp()
}

/// Gaussian of the given width out to `half` steps on each side.
fn kernel(half: usize, fwhm: f64) -> Vec<f64> {
    (0..=2 * half).map(|i| gauss((i as f64 - half as f64) * XRD_STEP, fwhm)).collect()
}

/// Convolution with a symmetric kernel, zeros beyond the ends, same length.
fn convolve(v: &[f64], k: &[f64]) -> Vec<f64> {
    let (n, h) = (v.len(), k.len() / 2);
    (0..n).map(|i| (i.saturating_sub(h)..(i + h + 1).min(n)).map(|j| v[j] * k[j + h - i]).sum()).collect()
}

/// Mixture search in a powder pattern. The references are lists of reflections, drawn with the width of the
/// sample's own peaks after both are broadened by the tolerance.
fn xrd_mixture(store: &Store, x: &[f64], y: &[f64], libs: &[String], tol: f64, wavelength: f64, elements: &[String]) -> Res<Option<Mixture>> {
    let steps = |v: f64| round_half_even(v / XRD_STEP) as usize;
    let g = crate::util::arange(x[0], x[x.len() - 1], XRD_STEP);
    if g.len() < (2 * steps(2.0 * tol) + 1).max(100) {
        return Ok(None);
    }
    let mut kern = kernel(steps(2.0 * tol), tol);
    let ks: f64 = kern.iter().sum();
    kern.iter_mut().for_each(|v| *v /= ks);
    let mut yq = convolve(&crate::util::interp(&g, x, y), &kern);
    let mut d = vec![0.0];
    d.extend(crate::util::diff(&yq).iter().map(|v| v.abs()));
    let (noise, mid) = (crate::util::median(&d), crate::util::median(&yq).max(0.0));
    yq.iter_mut().for_each(|v| *v = (*v - mid - 3.0 * noise).max(0.0));
    let top = min_max(&yq).1;
    if top <= 0.0 {
        return Ok(None);
    }
    yq.iter_mut().for_each(|v| *v /= top);
    let found = find_peaks(&yq, Some(0.05), None, None);
    let w = crate::peaks::widths(&yq, &found);
    if w.is_empty() {
        return Ok(None);
    }
    let width = (crate::util::median(&w) * XRD_STEP).clamp(tol, 5.0 * tol);
    let w2 = width * 2f64.sqrt(); // the square root of a Gaussian peak is wider
    let kern2 = kernel(steps(1.5 * w2), w2);
    if kern2.len() > g.len() {
        return Ok(None);
    }
    let kn = dot(&kern2, &kern2).sqrt();
    let end = g[g.len() - 1];
    struct Ref {
        name: String,
        lid: String,
        k: usize,
        at: Vec<(isize, f64)>, // grid position and square root of the intensity
        norm: f64,
        extra: f64,
    }
    let mut refs: Vec<Ref> = Vec::new();
    for lid in libs {
        let Ok(l) = store.load(lid) else { continue };
        if l.meta.kind != "peaks" || l.meta.technique != "xrd" {
            continue;
        }
        let use_it = usable(&l.meta, elements);
        refs.extend(l.meta.entries.par_iter().enumerate().filter(|(k, _)| use_it[*k]).filter_map(|(k, e)| {
            let rp = reflections(&e.peaks, wavelength, g[0], end);
            let mut norm: f64 = rp.iter().map(|p| p[1]).sum();
            for i in 0..rp.len() {
                for q in rp[i + 1..].iter().take(11) {
                    norm += 2.0 * (rp[i][1] * q[1]).sqrt() * gauss(q[0] - rp[i][0], w2 * 2f64.sqrt()); // overlapping reflections
                }
            }
            // a phase with one or two strong reflections in the range can explain any single peak: weak evidence
            let lines = rp.iter().map(|p| p[1]).sum::<f64>().powi(2) / rp.iter().map(|p| p[1] * p[1]).sum::<f64>(); // effective number
            (norm > 0.0).then(|| Ref { name: e.name.clone(), lid: lid.clone(), k, norm: norm.sqrt(), extra: bonus("xrd", &e.name) - FEW / lines,
                at: rp.iter().map(|p| (round_half_even((p[0] - g[0]) / XRD_STEP) as isize, p[1].sqrt())).collect() })
        }).collect::<Vec<_>>());
    }
    let by = steps(tol / 4.0) as isize;
    let last = g.len() as isize - 1;
    let find = |left: &[Vec<f64>]| -> Res<Vec<Vec<Phase>>> {
        Ok(left.par_iter().map(|r| {
            let q: Vec<f64> = r.iter().map(|v| v.sqrt()).collect();
            let v = convolve(&q, &kern2);
            let den = dot(&q, &q).sqrt() * kn;
            let mut s: Vec<(f64, usize, isize)> = refs.iter().enumerate().map(|(i, e)| {
                let mut best = (f64::NEG_INFINITY, 0);
                for k in [-by, 0, by] {
                    let t: f64 = e.at.iter().map(|&(p, a)| a * v[(p + k).clamp(0, last) as usize]).sum();
                    if t > best.0 {
                        best = (t, k);
                    }
                }
                (best.0 / e.norm / if den > 0.0 { den } else { 1.0 } + e.extra, i, best.1)
            }).collect();
            s.sort_by(|p, q| q.0.total_cmp(&p.0));
            let mut seen = HashSet::new();
            let mut out: Vec<Phase> = Vec::new();
            for &(t, i, k) in s.iter().take(400) {
                if out.len() < POOL && t > 0.0 && seen.insert(phase_key(&refs[i].name)) {
                    out.push((refs[i].name.clone(), refs[i].lid.clone(), refs[i].k, k));
                }
            }
            out
        }).collect())
    };
    let per = std::cell::RefCell::new(HashMap::new()); // reference -> weight that gives a drawn pattern of height 1
    let row = |t: &Phase| -> Res<Vec<f64>> {
        let l = store.load(&t.1)?;
        let mut f = vec![0.0; g.len()];
        for p in reflections(&l.meta.entries[t.2].peaks, wavelength, g[0], end) {
            for (f, x) in f.iter_mut().zip(&g) {
                *f += p[1] * gauss(x - p[0] - t.3 as f64 * XRD_STEP, width);
            }
        }
        let m = min_max(&f).1;
        let m = if m > 0.0 { m } else { 1.0 };
        per.borrow_mut().insert(t.clone(), l.meta.entries[t.2].rir.map_or(f64::NAN, |r| 1.0 / m / r)); // matrix-flushing method (Chung 1974)
        f.iter_mut().for_each(|v| *v /= m);
        Ok(f)
    };
    let extra: HashMap<(&str, usize), f64> = refs.iter().map(|r| ((r.lid.as_str(), r.k), r.extra)).collect();
    // 0.05 is passed by 93-94 % of simulated 60:40 patterns, 42-47 % of 85:15 and 5-6 % of pure ones (two draws of 200 each)
    mixture(&yq, &|t| extra[&(t.1.as_str(), t.2)], &|v| v.to_vec(), &find, &row, &|_| 0.0, 0.05, [2.0, 1.0], &vec![1.0; g.len()], &|t| per.borrow()[t]).map(|m| drawn(m, &g, XRD_STEP))
}

/// Raman and FTIR: score taken off a combination for a phase with a single band, half of it for two.
const FEW_BANDS: f64 = 0.03;

/// What a phase costs: one with few strong bands can explain any leftover. r: its spectrum.
fn few_bands(r: &[f64]) -> f64 {
    let p: Vec<f64> = r.windows(3).filter(|w| w[1] > w[0] && w[1] >= w[2] && w[1] > 0.03).map(|w| w[1]).collect();
    if p.is_empty() { FEW_BANDS } else { FEW_BANDS * dot(&p, &p) / p.iter().sum::<f64>().powi(2) }
}

/// Phases of a mixture, up to MOST. Phases are added one at a time: candidates are the best phases of the sample
/// and of what the best combinations so far leave unexplained, after `take` times their fit is taken out (twice for XRD, where grain
/// orientation leaves parts of the strong peaks that would hide a weak phase). Every combination
/// is fitted by least squares and scored like a single reference (cosine of the square roots and correlation of
/// the slopes), less the cost of every phase. Another phase counts only when it raises the score clearly:
/// the second by more than `second`, which 84 % of two-phase Raman mixtures pass and about 1 in 10 pure spectra from other laboratories.
#[allow(clippy::type_complexity)]
fn mixture(yq: &[f64], bonus: &dyn Fn(&Phase) -> f64, smooth: &(dyn Fn(&[f64]) -> Vec<f64> + Sync), find: &dyn Fn(&[Vec<f64>]) -> Res<Vec<Vec<Phase>>>, row: &dyn Fn(&Phase) -> Res<Vec<f64>>, cost: &dyn Fn(&[f64]) -> f64, second: f64, take: [f64; 2], h: &[f64], per: &dyn Fn(&Phase) -> f64) -> Res<Option<Mixture>> {
    let root = |v: &[f64]| smooth(&v.iter().map(|a| a.sqrt()).collect::<Vec<_>>());
    let qs = root(yq);
    let qd = weighted(gradient(&qs), h);
    let qs = weighted(qs, h);
    let (ns, nd) = (dot(&qs, &qs).sqrt(), dot(&qd, &qd).sqrt());
    let score = |fit: &[f64]| -> f64 {
        let f = root(fit);
        let d = weighted(gradient(&f), h);
        let f = weighted(f, h);
        let v = (dot(&f, &qs) / (dot(&f, &f).sqrt() * ns) + dot(&d, &qd) / (dot(&d, &d).sqrt() * nd)) / 2.0;
        if v.is_finite() { v } else { 0.0 }
    };
    let sum = |c: &[usize], w: &[f64], m: &[Vec<f64>]| -> Vec<f64> { (0..yq.len()).map(|p| c.iter().zip(w).map(|(&i, w)| w * m[i][p]).sum()).collect() };
    let b = smooth(yq);
    let mut pool: Vec<Phase> = find(&[yq.to_vec()])?.remove(0);
    if pool.is_empty() {
        return Ok(None);
    }
    let mut c: Vec<Vec<f64>> = pool.iter().map(row).collect::<Res<_>>()?;
    let mut common: Vec<f64> = pool.iter().map(bonus).collect();
    let mut costs: Vec<f64> = c.iter().map(|v| cost(v)).collect();
    let mut cs: Vec<Vec<f64>> = c.iter().map(|v| smooth(v)).collect();
    type Level = Vec<(f64, Vec<usize>, Vec<f64>)>; // score, phases, weights
    let mut first: Level = (0..pool.len()).map(|k| (score(&c[k]) + common[k] - costs[k], vec![k], vec![dot(&cs[k], &b) / dot(&cs[k], &cs[k]).max(f64::MIN_POSITIVE)])).collect();
    first.sort_by(|p, q| q.0.total_cmp(&p.0));
    let mut levels = vec![first];
    for m in 2..=MOST {
        let last = levels.last().unwrap();
        let mut left = Vec::new();
        for (_, i, w) in last.iter().take(FIRST) {
            let fit = sum(i, w, &c);
            for f in take {
                let v: Vec<f64> = yq.iter().zip(&fit).map(|(p, q)| (p - f * q).max(0.0)).collect();
                if min_max(&v).1 > 0.03 {
                    left.push(v);
                }
            }
        }
        for t in find(&left)?.into_iter().flat_map(|r| r.into_iter().take(SECOND)) {
            if !pool.contains(&t) {
                c.push(row(&t)?);
                cs.push(smooth(c.last().unwrap()));
                costs.push(cost(c.last().unwrap()));
                common.push(bonus(&t));
                pool.push(t);
            }
        }
        let names: Vec<String> = pool.iter().map(|t| phase_key(&t.0)).collect();
        let start: Vec<Vec<usize>> = if m == 2 { (0..pool.len()).map(|i| vec![i]).collect() } else { last.iter().take(BEAM).map(|t| t.1.clone()).collect() };
        let mut cand: Vec<Vec<usize>> = Vec::new();
        for s in &start {
            for j in (0..pool.len()).filter(|&j| s.iter().all(|&i| names[i] != names[j])) {
                let mut t = s.clone();
                t.push(j);
                t.sort_unstable();
                cand.push(t);
            }
        }
        cand.sort();
        cand.dedup();
        let gram: Vec<Vec<f64>> = cs.par_iter().map(|p| cs.iter().map(|q| dot(p, q)).collect()).collect();
        let r: Vec<f64> = cs.iter().map(|v| dot(v, &b)).collect();
        let ridge = 1e-6 * (0..pool.len()).map(|i| gram[i][i]).sum::<f64>() / pool.len() as f64;
        let mut level: Level = cand.into_par_iter().filter_map(|i| {
            let a = i.iter().map(|&p| i.iter().map(|&q| gram[p][q] + if p == q { ridge } else { 0.0 }).collect()).collect();
            let w = solve(a, i.iter().map(|&p| r[p]).collect());
            let all: f64 = w.iter().map(|v| v.abs()).sum();
            w.iter().all(|&v| v > 0.03 * all).then(|| (score(&sum(&i, &w, &c)) + i.iter().map(|&p| common[p]).sum::<f64>() / m as f64 - i.iter().map(|&p| costs[p]).sum::<f64>(), i, w))
        }).collect();
        if level.is_empty() {
            break;
        }
        level.sort_by(|p, q| q.0.total_cmp(&p.0));
        level.truncate(2 * BEAM);
        levels.push(level);
    }
    if levels.len() < 2 {
        return Ok(None);
    }
    let names: Vec<String> = pool.iter().map(|t| phase_key(&t.0)).collect();
    let plain = |v: f64, i: &[usize]| v - i.iter().map(|&p| common[p]).sum::<f64>() / i.len() as f64; // score without the bonus
    let gain: Vec<f64> = levels.windows(2).map(|l| plain(l[1][0].0, &l[1][0].1) - plain(l[0][0].0, &l[0][0].1)).collect();
    // phases beyond the first that count
    let k = gain.iter().enumerate().take_while(|(i, g)| **g > if *i > 0 { 0.025 } else { second }).count();
    let level = &levels[k.max(1)];
    let ss = dot(&b, &b).max(f64::MIN_POSITIVE);
    let r2 = |i: &[usize], w: &[f64]| 1.0 - b.iter().zip(sum(i, w, &cs)).map(|(p, q)| (p - q).powi(2)).sum::<f64>() / ss;
    let mut seen = HashSet::new();
    let mut best: Vec<Combination> = Vec::new();
    for (v, i, w) in level {
        let mut key: Vec<&String> = i.iter().map(|&p| &names[p]).collect();
        key.sort();
        if best.len() == REPORT || !seen.insert(key) {
            continue;
        }
        let mut o: Vec<usize> = (0..i.len()).collect();
        o.sort_by(|&p, &q| w[q].total_cmp(&w[p]));
        let all: f64 = w.iter().sum();
        let mass = |p: usize| w[p] * per(&pool[i[p]]);
        let mass_all: f64 = (0..i.len()).map(mass).sum();
        best.push(Combination { score: 100.0 * (plain(*v, i) + i.iter().map(|&p| costs[p]).sum::<f64>()), r2: r2(i, w),
            components: o.iter().map(|&p| Component { name: pool[i[p]].0.clone(), fraction: w[p] / all, weight: Some(mass(p) / mass_all).filter(|v| v.is_finite()), alternatives: Vec::new(), shift: pool[i[p]].3 as f64, y: Vec::new() }).collect() });
    }
    let mut top = best.remove(0);
    let (v0, i0, w0) = &level[0];
    let mut o: Vec<usize> = (0..i0.len()).collect();
    o.sort_by(|&p, &q| w0[q].total_cmp(&w0[p]));
    let high = min_max(&sum(i0, w0, &c)).1.max(f64::MIN_POSITIVE);
    for (part, &p) in top.components.iter_mut().zip(&o) {
        part.y = c[i0[p]].iter().map(|v| (v * w0[p] / high * 1e4).round() / 1e4).collect();
    }
    for part in &mut top.components {
        let own = phase_key(&part.name);
        for (v, i, _) in &level[1..] {
            let new: Vec<usize> = i.iter().copied().filter(|&p| i0.iter().all(|&q| names[q] != names[p])).collect();
            let swaps_this = new.len() == 1 && i.iter().all(|&p| names[p] != own);
            if *v > v0 - 0.02 && swaps_this && part.alternatives.len() < 3 && part.alternatives.iter().all(|a| phase_key(a) != names[new[0]]) {
                part.alternatives.push(pool[new[0]].0.clone());
            }
        }
    }
    let single_r2 = (0..pool.len()).map(|p| r2(&[p], &[dot(&cs[p], &b) / dot(&cs[p], &cs[p]).max(f64::MIN_POSITIVE)])).fold(f64::NEG_INFINITY, f64::max);
    Ok(Some(Mixture { score: top.score, r2: top.r2, single_r2, gain: gain[0], likely: k > 0, components: top.components, others: best, x: Vec::new() }))
}

/// Which entries to search: those made of the given elements; structures under pressure, at high temperature or
/// from theory only for minerals without an ordinary entry, or when the word "unusual" is among the elements.
/// Frozen gases, solid only near absolute zero or under pressure, only with that word; own libraries stay.
fn usable(meta: &crate::library::Meta, elements: &[String]) -> Vec<bool> {
    let all = elements.iter().any(|w| w == "unusual");
    let normal: HashSet<&str> = meta.entries.iter().filter(|e| !all && e.cond.is_empty()).map(|e| e.name.as_str()).collect();
    meta.entries.par_iter().map(|e| (e.cond.is_empty() || !normal.contains(e.name.as_str())) && allowed(&meta.id, e, elements)
        && (all || meta.id.starts_with("user_") || !matches!(e.formula.strip_suffix('2').unwrap_or(&e.formula), "He" | "Ne" | "Ar" | "Kr" | "Xe" | "H" | "N" | "O" | "F"))).collect()
}

fn reflections(peaks: &[[f64; 2]], wavelength: f64, lo: f64, hi: f64) -> Vec<[f64; 2]> {
    let map = (wavelength - CU_KA).abs() > 1e-4; // the library has Cu Ka: re-map 2-theta via d-spacing
    peaks.iter().filter_map(|p| {
        let s = if map { (p[0] / 2.0).to_radians().sin() * wavelength / CU_KA } else { 0.0 };
        (s < 1.0).then(|| if map { [2.0 * s.asin().to_degrees(), p[1]] } else { *p })
    }).filter(|p| p[0] >= lo && p[0] <= hi).collect()
}

const ZERO_STEP: f64 = 0.02; // zero-point shifts tried in XRD (°)
const ZERO_COST: f64 = 10.0; // points taken off the score per degree

fn at_zero(rp: &[[f64; 2]], z: f64) -> Vec<[f64; 2]> {
    rp.iter().map(|p| [p[0] + z, p[1]]).collect()
}

/// Zero-point shift within the tolerance that brings the lines of a reference closest to those of the sample.
fn zero(sp: &[[f64; 2]], rp: &[[f64; 2]], tol: f64, narrow: f64) -> f64 {
    let n = (tol.min(0.2) / ZERO_STEP).round_ties_even() as i32;
    if sp.is_empty() || rp.is_empty() {
        return 0.0;
    }
    let mut best = (f64::NEG_INFINITY, 0.0);
    for k in -n..=n {
        let z = k as f64 * ZERO_STEP * narrow;
        let fit: f64 = rp.iter().flat_map(|r| sp.iter().map(move |s| (r[1] * s[1]).max(0.0).sqrt() * (-0.5 * ((r[0] + z - s[0]) / (0.08 * narrow)).powi(2)).exp())).sum();
        if fit > best.0 {
            best = (fit, z);
        }
    }
    let digits = if narrow == 1.0 { 100.0 } else { 10000.0 };
    (best.1 * digits).round() / digits
}

/// Grains lying flat raise the layer lines of a reference this many times; points taken off the score per step.
const TEXTURE: [f64; 3] = [1.0, 4.0, 16.0];
const TEXTURE_COST: f64 = 5.0;

/// Which reflections are orders of the first one (001, 002, ...), as sheets lying flat in the holder enhance them:
/// the sine of theta is a whole multiple of that of the first line, to 0.06 degrees 2-theta.
fn layers(rp: &[[f64; 2]], first: f64, narrow: f64) -> Vec<bool> {
    rp.iter().map(|p| {
        let s = (p[0] / 2.0).to_radians().sin();
        (s / first - (s / first).round()).abs() * first / (1.0 - s * s).sqrt() * 360.0 / std::f64::consts::PI < 0.06 * narrow
    }).collect()
}

#[allow(clippy::too_many_arguments)]
fn match_xrd(store: &Store, x: &[f64], y: &[f64], libs: &[String], tol: f64, w: &[f64], peaks: Option<&[[f64; 2]]>, wavelength: f64, elements: &[String]) -> Vec<Match> {
    // lines crowd towards 0 with short wavelengths (Mo, synchrotron) and are as much narrower
    let narrow = (wavelength / CU_KA).min(1.0);
    let (lo, hi) = min_max(y);
    let yn: Vec<f64> = y.iter().map(|v| (v - lo) / if hi > lo { hi - lo } else { 1.0 }).collect();
    let sp: Vec<[f64; 2]> = match peaks {
        Some(p) => p.to_vec(),
        None => sample_peaks(x, &yn, 25),
    };
    let mut scored: Vec<(f64, Vec<[f64; 2]>, String, usize, String)> = Vec::new();
    for lid in libs {
        let Ok(l) = store.load(lid) else { continue };
        if l.meta.kind != "peaks" || l.meta.technique != "xrd" {
            continue;
        }
        let use_it = usable(&l.meta, elements);
        scored.par_extend(l.meta.entries.par_iter().enumerate().filter(|(k, _)| use_it[*k]).map(|(k, e)| {
            let rp = reflections(&e.peaks, wavelength, x[0], x[x.len() - 1]);
            // the first choice also allows for a zero-point error
            let first = [0.0, -0.6 * tol, 0.6 * tol].iter().map(|z| peak_score(&sp, &at_zero(&rp, *z), tol).0 - z.abs() * ZERO_COST / 100.0).fold(f64::NEG_INFINITY, f64::max);
            (first, rp, lid.clone(), k, l.meta.title.clone())
        }));
    }
    scored.sort_by(|a, b| b.0.total_cmp(&a.0));
    // square roots, as for Raman and FTIR: weak lines count too; the background and twice its scatter are taken off first
    let base = crate::util::median(&yn);
    let scatter = 1.4826 * crate::util::median(&yn.iter().map(|v| (v - base).abs()).collect::<Vec<_>>());
    let yq: Vec<f64> = yn.iter().map(|v| (v - base - 2.0 * scatter).max(0.0).sqrt()).collect();
    let mean = crate::util::mean(&yn);
    let yc: Vec<f64> = yn.iter().map(|v| v - mean).collect();
    let (ql, cl) = (dot(&yq, &yq).sqrt(), dot(&yc, &yc).sqrt());
    scored.truncate(PREFILTER);
    scored.into_par_iter().filter_map(|(_, rp, lid, k, title)| {
        let l = store.load(&lid).ok()?;
        let e = &l.meta.entries[k];
        let mut best: Option<Match> = None;
        let mut shown = Vec::new();
        let z1 = zero(&sp, &rp, tol, narrow);
        let first = e.peaks.iter().map(|p| p[0]).fold(f64::INFINITY, f64::min);
        let flat = layers(&rp, (first / 2.0).to_radians().sin() * wavelength / CU_KA, narrow);
        for z in [0.0, z1].into_iter().take(if z1 == 0.0 { 1 } else { 2 }) {
          // the layer lines and the others are drawn once, then added in each proportion
          let part = |which: bool| -> Vec<f64> {
              let mut out = vec![0.0; x.len()];
              for (p, _) in rp.iter().zip(&flat).filter(|(_, l)| **l == which) {
                  // each line only where it is above 1e-21 of its height
                  let (a, b) = (searchsorted(x, p[0] + z - 0.8 * narrow), searchsorted(x, p[0] + z + 0.8 * narrow));
                  for i in a..b {
                      out[i] += p[1] * (-0.5 * ((x[i] - p[0] - z) / (0.08 * narrow)).powi(2)).exp();
                  }
              }
              out
          };
          let (plain, layer) = (part(false), part(true));
          let (pp, pl, ll, py, ly) = (dot(&plain, &plain), dot(&plain, &layer), dot(&layer, &layer), dot(&plain, &yc), dot(&layer, &yc));
          for (step, f) in TEXTURE.into_iter().enumerate() {
            let lines: Vec<[f64; 2]> = rp.iter().zip(&flat).map(|(p, l)| [p[0], if *l { p[1] * f } else { p[1] }]).collect();
            let mut r: Vec<f64> = plain.iter().zip(&layer).map(|(a, b)| a + f * b).collect();
            let total: f64 = r.iter().sum();
            let over = |a: f64, n: f64| if n > 0.0 { a / n } else { 0.0 };
            let cos = over(r.iter().zip(&yq).filter(|(_, q)| **q > 0.0).map(|(v, q)| v.sqrt() * q).sum(), total.sqrt() * ql);
            let pear = over(py + f * ly, (pp + 2.0 * f * pl + f * f * ll - total * total / x.len() as f64).max(0.0).sqrt() * cl);
            let (ps, pairs) = peak_score(&sp, &at_zero(&lines, z), tol);
            let score = (combine(cos, pear, ps, w) - ZERO_COST * z.abs() / narrow - TEXTURE_COST * step as f64).max(0.0);
            if z == 0.0 && step == 0 {
                let m = min_max(&r).1;
                r.iter_mut().for_each(|v| *v /= if m != 0.0 { m } else { 1.0 });
                shown = r; // drawn where the reference has its lines
            }
            if best.as_ref().is_none_or(|b| score > b.score) {
                best = Some(Match {
                    name: e.name.clone(), key: String::new(), formula: e.formula.clone(), system: e.system.clone(), info: e.info.clone(), library: title.clone(),
                    score, cosine: cos, pearson: pear, peak: ps, pairs: pairs.into_iter().map(|p| [p[0], p[1] - z]).collect(),
                    ref_peaks: rp.clone(), shift: z, texture: f, outside: 0.0, reference: None, lib: lid.clone(), k, range: (0, 0),
                });
            }
          }
        }
        best.map(|b| Match { reference: Some(RefCurve { x: x.to_vec(), y: shown }), ..b })
    }).collect()
}

/// Reflectance: compared as band depths (continuum removed over the shared range), so brightness, grain
/// size and slope do not decide. Scores as for Raman and FTIR: cosine of the square roots (weak bands count
/// too), correlation of the slopes, band positions.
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
    let root = |d: &[f64]| uniform_filter_nearest(&d.iter().map(|v| v.max(0.0).sqrt()).collect::<Vec<_>>(), blur);
    let qb = root(&q);
    let wide = 2 * blur - 1; // slopes: smoother, or noise decides where bands are weak (lunar soils)
    let dq = gradient(&uniform_filter_nearest(&q, wide));
    let cosine = |a: &[f64], b: &[f64]| {
        let n = (dot(a, a) * dot(b, b)).sqrt();
        if n > 0.0 { dot(a, b) / n } else { 0.0 }
    };
    // (cosine, correlation of the slopes, library, entry, first grid point, band depths)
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
            // slopes over the whole range, where the depth beyond a reference is 0
            let mut full = vec![0.0; i1 - i0];
            full[a - i0..b - i0].copy_from_slice(&d);
            let r = a - i0..b - i0;
            let cos = cosine(&qb[r.clone()], &root(&full)[r.clone()]);
            let pear = cosine(&dq[r.clone()], &gradient(&uniform_filter_nearest(&full, wide))[r]);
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
            name: e.name.clone(), key: String::new(), formula: e.formula.clone(), system: e.system.clone(), info: e.info.clone(), library: l.meta.title.clone(),
            score: combine(cos, pear, ps, w), cosine: cos, pearson: pear, peak: ps, pairs, ref_peaks: rp, shift: 0.0, texture: 1.0, outside: 0.0,
            reference: Some(RefCurve { x: gx.to_vec(), y: d.iter().map(|v| (v / dmax * 1e4).round() / 1e4).collect() }),
            lib: l.meta.id.clone(), k, range: (0, 0),
        }
    }).collect();
    let sample = RefCurve { x: gg.to_vec(), y: q.iter().map(|v| (v / qmax * 1e4).round() / 1e4).collect() };
    Ok(MatchResult { matches: distinct(out, n, ""), mixture: None, sample: Some(sample) })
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
    /// Elements known to be in the sample; empty: no restriction.
    pub elements: &'a [String],
}

/// Noise of a spectrum (standard deviation), from the difference between each point and the mean of its neighbours.
fn noise(y: &[f64]) -> f64 {
    let d: Vec<f64> = y.windows(3).map(|w| (w[1] - (w[0] + w[2]) / 2.0).abs()).collect();
    crate::util::median(&d) / 0.6745 / 1.5f64.sqrt()
}

pub fn run(store: &Store, qr: &Query) -> Res<MatchResult> {
    if qr.weights.len() < 3 {
        return Err("weights must have three values".into());
    }
    let (mut x, mut y) = sort_xy(qr.x, qr.y);
    if x.is_empty() {
        return Err("Empty spectrum".into());
    }
    let mut peaks = qr.peaks.map(|p| p.to_vec());
    if qr.technique == "xrd" {
        // beyond the range of the references every peak would count as unexplained
        let end = |t: f64, slack: f64| 2.0 * ((t / 2.0).to_radians().sin() * qr.wavelength / CU_KA).min(1.0).asin().to_degrees() + slack;
        let (lo, hi) = (end(XRD_RANGE.0, -1e-6), end(XRD_RANGE.1, 1e-6));
        let inside = |v: f64| v >= lo && v <= hi;
        if x.iter().filter(|v| inside(**v)).count() > 20 {
            y = x.iter().zip(&y).filter(|(v, _)| inside(**v)).map(|(_, w)| *w).collect();
            x.retain(|v| inside(*v));
            peaks = peaks.map(|mut p| { p.retain(|q| inside(q[0])); p }).filter(|p| !p.is_empty());
        }
    }
    if qr.technique == "vnir" {
        return match_vnir(store, &x, &y, qr.libraries, qr.tolerance, qr.weights, qr.peaks, qr.n);
    }
    let last = y.len() - 1;
    if qr.technique == "ftir" && last > 1 {
        (y[0], y[last]) = (y[1], y[last - 1]); // as in to_grid, before the baseline
    }
    if qr.technique == "raman" {
        y = despike(&y, 7.0, 3); // one cosmic ray would shrink every band
    }
    let cut = qr.auto_baseline && y.len() > 20;
    let sigma = if qr.technique == "raman" && y.len() > 20 { noise(&y) } else { 0.0 };
    if cut {
        // search copy only; the workspace spectrum is untouched
        // Raman: cut, not lifted by its deepest dip, which the square root would enlarge
        // FTIR: a stiffer baseline, because its bands are broad
        let (b, floor) = match qr.technique {
            "raman" => (background(&x, &y, 50.0), 0.0),
            t => (asls(&y, if t == "ftir" { 1e8 } else { 1e6 }, 0.01), f64::NEG_INFINITY),
        };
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
    // what was compared, 0 to 1, for the mirror plot; left out when it is the spectrum as sent
    let sample = (cut || qr.technique == "moss").then(|| {
        let (lo, hi) = min_max(&y);
        let r = if hi > lo { hi - lo } else { 1.0 };
        RefCurve { x: x.clone(), y: y.iter().map(|v| ((v - lo) / r * 1e4).round() / 1e4).collect() }
    });
    if qr.technique == "xrd" {
        let m = match_xrd(store, &x, &y, qr.libraries, qr.tolerance, qr.weights, peaks.as_deref(), qr.wavelength, qr.elements);
        let mix = if qr.mixture { xrd_mixture(store, &x, &y, qr.libraries, qr.tolerance, qr.wavelength, qr.elements)? } else { None };
        return Ok(MatchResult { matches: distinct(m, qr.n, "xrd"), mixture: mix, sample });
    }
    if grid_spec(qr.technique).is_none() {
        return Err(format!("Unknown technique '{}'", qr.technique));
    }
    let s = match_spectra(store, &x, &y, qr.technique, qr.libraries, qr.tolerance, qr.weights, qr.peaks, qr.elements)?;
    let mix = if qr.mixture && !s.out.is_empty() {
        if sigma > 0.0 {
            // mixtures in Raman: twice the noise is taken off, or its square root looks like a second mineral
            let floor = if cut { 2.0 * sigma } else { min_max(&y).0 + 5.0 * sigma }; // noise reaches about 3 times below its mean
            y.iter_mut().for_each(|v| *v = (*v - floor).max(0.0));
        }
        spectra_mixture(store, &s.g, s.range, &x, &y, qr.technique, qr.libraries, qr.tolerance, qr.elements)?
    } else {
        None
    };
    let mut top = distinct(s.out, qr.n, qr.technique);
    for t in top.iter_mut() {
        let l = store.load(&t.lib)?;
        let m = l.matrix.as_ref().unwrap();
        let (j0, j1) = t.range;
        let ry: Vec<f64> = m.row(t.k)[j0..j1].iter().map(|&v| v as f64).collect();
        let mx = { let v = min_max(&ry).1; if v != 0.0 { v } else { 1.0 } };
        t.reference = Some(RefCurve { x: s.g[j0..j1].to_vec(), y: ry.iter().map(|v| (v / mx * 1e4).round() / 1e4).collect() });
    }
    Ok(MatchResult { matches: top, mixture: mix, sample })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn peak_score_and_slopes() {
        let entry = |name: &str, formula: &str| crate::library::Entry { name: name.into(), formula: formula.into(), system: String::new(), info: String::new(), lo: None, hi: None, peaks: vec![], cond: String::new(), rir: None };
        let may = |formula: &str, el: &[String]| allowed("rod_raman", &entry("Calcite", formula), el);
        let met = ["meteorite".to_string()];
        assert!(allowed("rod_raman", &entry("Forsterite (Olivine)", "Mg2SiO4"), &met) && !allowed("rod_raman", &entry("Berlinite", "AlPO4"), &met) && allowed("user_mine", &entry("Berlinite", "AlPO4"), &met));
        let hot = |name: &str| crate::library::Entry { cond: "6 GPa".into(), ..entry(name, "SiO2") };
        let two = crate::library::Meta { id: "x".into(), title: String::new(), technique: "xrd".into(), citation: String::new(), kind: "peaks".into(), entries: vec![entry("Quartz", "SiO2"), hot("Quartz"), hot("Seifertite"), entry("Nitrogen", "N2")] };
        assert_eq!(usable(&two, &[]), [true, false, true, false]);
        let raman = crate::library::Meta { id: "x".into(), title: String::new(), technique: "raman".into(), citation: String::new(), kind: "spectra".into(), entries: vec![] };
        let band = |name: &str, at: f64| crate::library::Entry { lo: Some(88.0), peaks: vec![[at, 100.0]], ..entry(name, "") };
        assert_eq!([("Miersite", 94.0), ("GlassDy", 990.0), ("Quartz", 464.0), ("Glassy", 500.0)].map(|(n, p)| tells(&raman, &band(n, p))), [false, false, true, true]);
        assert_eq!(usable(&two, &["unusual".to_string(), "Si".to_string()]), [true; 4]);
        let (s, pairs) = peak_score(&[[464.0, 1.0], [206.0, 0.3]], &[[466.0, 100.0], [128.0, 25.0]], 8.0);
        assert!((s - 2.0 * 0.8 * (1.0 / 1.3) / (0.8 + 1.0 / 1.3)).abs() < 1e-12);
        assert_eq!(pairs, vec![[464.0, 466.0]]);
        let lines = [[26.64, 100.0], [20.86, 22.0], [50.14, 13.0]];
        assert_eq!(zero(&at_zero(&lines, 0.12), &lines, 0.2, 1.0), 0.12);
        assert_eq!((zero(&lines, &lines, 0.2, 1.0), zero(&[], &lines, 0.2, 1.0)), (0.0, 0.0));
        assert_eq!(layers(&[[8.88, 1.0], [17.81, 1.0], [19.9, 1.0], [26.85, 1.0]], (8.88f64 / 2.0).to_radians().sin(), 1.0), [true, true, false, true]); // muscovite 002, 004, 110, 006
        let y = [0.0, 1.0, 4.0, 1.0, 0.0, 2.0];
        let d = gradient(&y);
        assert_eq!(d, vec![1.0, 2.0, 0.0, -2.0, 0.5, 2.0]);
        assert!((slopes(&d, &d, &cum_sq(&d), 0, 6) - 1.0).abs() < 1e-12); // a constant background changes nothing
        assert!(slopes(&d, &d, &cum_sq(&d), 2, 3).is_nan());
        assert_eq!(moved(&[1.0, 2.0, 3.0], 1), vec![0.0, 1.0, 2.0]);
        assert_eq!(moved(&[1.0, 2.0, 3.0], -1), vec![2.0, 3.0, 0.0]);
        let w = solve(vec![vec![0.0, 2.0, 1.0], vec![2.0, 1.0, 0.0], vec![1.0, 0.0, 3.0]], vec![7.0, 4.0, 10.0]);
        assert!(w.iter().zip([1.0, 2.0, 3.0]).all(|(a, b)| (a - b).abs() < 1e-12), "{w:?}");
        let known = ["Mg".to_string(), "Si".to_string()];
        assert!(phase_key("Barite") == phase_key("Baryte") && phase_key("Barite (Wards)") == phase_key("Baryte") && phase_key("AllaniteCe") == phase_key("Allanite-(Ce)"));
        assert!(phase_key("Monazite") == phase_key("Monazite-(Ce)") && phase_key("Monazite") != phase_key("Monazite-(La)") && is_common("Monazite-(La)"));
        assert!(phase_key("Muscovite-2M1") == phase_key("Muscovite") && phase_key("Spodumene-II") != phase_key("Spodumene"));
        assert!(phase_key("Antarcticite (Sr)") != phase_key("Antarcticite") && phase_key("Diamond") != phase_key("Lonsdaleite"));
        assert!(is_meteoritic("Baryte") && is_meteoritic("Apatite-(CaF)"));
        let keys: Vec<String> = ["a", "a", "a", "b"].map(String::from).to_vec();
        assert!((noise(&[0.0, 1.0, 0.0, 1.0, 0.0]) - 1.0 / 0.6745 / 1.5f64.sqrt()).abs() < 1e-12);
        let ag = agree(&keys, &[80.0, 78.0, 80.0, 81.0]); // the second 80 is a copy
        assert!((ag["a"] - 0.5 * (-1f64).exp()).abs() < 1e-9 && ag["b"] == 0.0);
        let one: Vec<f64> = (0..500).map(|i| (-((i as f64 - 200.0) / 5.0).powi(2)).exp()).collect();
        let two: Vec<f64> = one.iter().zip(one.iter().rev()).map(|(a, b)| a + b).collect();
        assert!((few_bands(&one) - FEW_BANDS).abs() < 1e-9 && (few_bands(&two) - FEW_BANDS / 2.0).abs() < 1e-6);
        assert!(is_common("Quartz") && is_common("AllaniteCe") && !is_common("Petersenite-(Ce)"));
        assert!(may("Mg1.9 Fe0.1 Si O4", &known) && !may("Mg1.8 Fe0.2 Si O4", &known) && may("", &known) && !may("CaMg(CO3)2", &known));
    }
}
