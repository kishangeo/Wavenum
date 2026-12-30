//! Reference-library storage: <id>.json metadata (+ <id>.npy uint8 matrix for spectral libraries).
//! Same on-disk format as the Python version, so libraries built there load here unchanged.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::peaks::find_peaks;
use crate::util::{arange, interp, min_max, sort_xy, Res};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::SystemTime;

pub fn grid_spec(technique: &str) -> Option<(f64, f64, f64)> {
    match technique {
        "raman" => Some((50.0, 4000.0, 2.0)),
        "ftir" => Some((400.0, 4000.0, 2.0)),
        "vnir" => Some((0.35, 4.0, 0.005)), // reflectance, x in micrometres
        "moss" => Some((-10.0, 10.0, 0.05)), // Moessbauer: velocity in mm/s, absorption pointing up
        _ => None,
    }
}

pub fn grid(technique: &str) -> Vec<f64> {
    let (a, b, s) = grid_spec(technique).expect("technique without a spectral grid");
    arange(a, b + s / 2.0, s)
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Entry {
    pub name: String,
    #[serde(default)]
    pub formula: String,
    #[serde(default)]
    pub system: String,
    #[serde(default)]
    pub info: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lo: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hi: Option<f64>,
    #[serde(default)]
    pub peaks: Vec<[f64; 2]>,
    /// Pressure or temperature of a structure that does not show the mineral at ordinary conditions.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub cond: String,
    /// XRD: reference intensity ratio to corundum (I/Ic), for amounts in a mixture.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rir: Option<f64>,
}

#[derive(Serialize, Deserialize, Clone, Debug)]
pub struct Meta {
    pub id: String,
    pub title: String,
    pub technique: String,
    #[serde(default)]
    pub citation: String,
    pub kind: String,
    pub entries: Vec<Entry>,
}

pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<u8>,
}

impl Matrix {
    pub fn row(&self, k: usize) -> &[u8] {
        &self.data[k * self.cols..(k + 1) * self.cols]
    }
}

pub struct Loaded {
    pub meta: Meta,
    pub matrix: Option<Matrix>,
}

#[derive(Serialize, Debug, Clone)]
pub struct LibInfo {
    pub id: String,
    pub title: String,
    pub technique: String,
    pub kind: String,
    pub citation: String,
    pub n: usize,
}

// ------------------------------------------------------------------ .npy (uint8, 2-D, C order)

fn read_npy(path: &Path) -> Res<Matrix> {
    let b = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    if b.len() < 10 || &b[1..6] != b"NUMPY" {
        return Err(format!("{}: not a .npy file", path.display()));
    }
    let (hlen, start) = if b[6] == 1 { (u16::from_le_bytes([b[8], b[9]]) as usize, 10) } else { (u32::from_le_bytes([b[8], b[9], b[10], b[11]]) as usize, 12) };
    let header = String::from_utf8_lossy(&b[start..start + hlen]);
    if !header.contains("'|u1'") || header.contains("'fortran_order': True") {
        return Err(format!("{}: expected a C-ordered uint8 matrix", path.display()));
    }
    let shape = header.split("'shape':").nth(1).and_then(|s| s.split(')').next()).ok_or("npy without shape")?;
    let dims: Vec<usize> = shape.trim_start_matches([' ', '(']).split(',').filter_map(|t| t.trim().parse().ok()).collect();
    let (rows, cols) = match dims.as_slice() {
        [r, c] => (*r, *c),
        _ => return Err("npy matrix must be 2-D".into()),
    };
    let data = b[start + hlen..].to_vec();
    if data.len() < rows * cols {
        return Err(format!("{}: truncated", path.display()));
    }
    Ok(Matrix { rows, cols, data })
}

fn write_npy(path: &Path, rows: usize, cols: usize, data: &[u8]) -> Res<()> {
    let mut h = format!("{{'descr': '|u1', 'fortran_order': False, 'shape': ({rows}, {cols}), }}");
    while (10 + h.len() + 1) % 64 != 0 {
        h.push(' ');
    }
    h.push('\n');
    let mut out = b"\x93NUMPY\x01\x00".to_vec();
    out.extend((h.len() as u16).to_le_bytes());
    out.extend(h.as_bytes());
    out.extend(data);
    std::fs::write(path, out).map_err(|e| e.to_string())
}

// ------------------------------------------------------------------ spectra -> grid rows

/// The same text for one mineral however a library writes it: Barite and Baryte, AllaniteCe and Allanite-(Ce),
/// Brucite and Brucite (deuterated). A short note in brackets may be an element and stays.
pub fn phase_key(name: &str) -> String {
    static SYNONYMS: std::sync::OnceLock<std::collections::HashMap<&str, &str>> = std::sync::OnceLock::new();
    let same = SYNONYMS.get_or_init(|| {
        include_str!("../../backend/mineral_synonyms.txt").lines().flat_map(|l| l.split_whitespace().map(|w| (w, l.split_whitespace().next().unwrap()))).collect()
    });
    let n = name.trim().to_lowercase();
    let plain = match n.split_once(" (") {
        Some((a, b)) if a.len() > 3 && a.ends_with("ite") && a.bytes().all(|c| c.is_ascii_lowercase()) && !b.starts_with("mars") && b.chars().take_while(|&c| c != ')').count() > 3 => a,
        _ => &n,
    };
    let k: String = plain.chars().filter(|c| c.is_alphanumeric()).collect();
    if k.is_empty() { n } else { same.get(k.as_str()).map_or(k, |s| s.to_string()) }
}

/// Upper convex hull of y(x), the usual continuum of reflectance spectra (Clark & Roush 1984); x ascending.
pub fn continuum(x: &[f64], y: &[f64]) -> Vec<f64> {
    let neg: Vec<f64> = y.iter().map(|v| -v).collect();
    crate::processing::rubberband(x, &neg).into_iter().map(|v| -v).collect()
}

/// 1 - R / continuum: absorption bands as upward peaks, independent of brightness and slope.
pub fn band_depth(x: &[f64], y: &[f64]) -> Vec<f64> {
    continuum(x, y).iter().zip(y).map(|(c, v)| if *c > 0.0 { 1.0 - v / c } else { 0.0 }).collect()
}

/// Resample one spectrum onto the technique grid, scaled to 0-255. Returns (row, lo, hi).
pub fn to_grid(x: &[f64], y: &[f64], technique: &str) -> Option<(Vec<u8>, f64, f64)> {
    let (xs, mut ys) = {
        let (a, b): (Vec<f64>, Vec<f64>) = x.iter().zip(y).filter(|(a, b)| a.is_finite() && b.is_finite()).map(|(a, b)| (*a, *b)).unzip();
        sort_xy(&a, &b)
    };
    let n = xs.len();
    if n < 10 {
        return None;
    }
    if technique == "ftir" {
        // a third of the RRUFF files begin and end with a zero that was not measured
        (ys[0], ys[n - 1]) = (ys[1], ys[n - 2]);
    }
    let g = grid(technique);
    let (x0, x1) = (xs[0], xs[xs.len() - 1]);
    let inside: Vec<usize> = (0..g.len()).filter(|&i| g[i] >= x0 && g[i] <= x1).collect();
    if inside.len() < 20 {
        return None;
    }
    let gi: Vec<f64> = inside.iter().map(|&i| g[i]).collect();
    let vi = interp(&gi, &xs, &ys);
    // reflectance keeps its zero: band depths are ratios
    let lo = if technique == "vnir" { 0.0 } else { min_max(&vi).0 };
    let mut v = vec![0.0; g.len()];
    for (k, &i) in inside.iter().enumerate() {
        v[i] = (vi[k] - lo).max(0.0);
    }
    let m = min_max(&v).1;
    if m <= 0.0 {
        return None;
    }
    let row = v.iter().map(|a| (a / m * 255.0).round_ties_even() as u8).collect();
    Some((row, gi[0], gi[gi.len() - 1]))
}

/// [[position, relative intensity 0-100], ...] for the strongest peaks of a grid row.
pub fn top_peaks(row: &[u8], technique: &str, n: usize) -> Vec<[f64; 2]> {
    let mut y: Vec<f64> = row.iter().map(|&v| v as f64 / 255.0).collect();
    if technique == "vnir" {
        // the bands of a reflectance spectrum are the maxima of its band depth
        let Some((a, b)) = row.iter().position(|&v| v > 0).zip(row.iter().rposition(|&v| v > 0)) else { return vec![] };
        let d = band_depth(&grid(technique)[a..=b], &y[a..=b]);
        let m = { let m = min_max(&d).1; if m > 0.0 { m } else { 1.0 } };
        y.fill(0.0);
        d.iter().enumerate().for_each(|(i, v)| y[a + i] = v / m);
    }
    let f = find_peaks(&y, None, Some(3), Some(0.03));
    let g = grid(technique);
    let mut order: Vec<usize> = (0..f.idx.len()).collect();
    // numpy: argsort ascending then reversed, so equal prominences put the later peak first
    order.sort_by(|&a, &b| f.prominence[a].total_cmp(&f.prominence[b]));
    order.reverse();
    let mut out: Vec<[f64; 2]> = order.iter().take(n).map(|&k| [g[f.idx[k]], (y[f.idx[k]] * 1000.0).round_ties_even() / 10.0]).collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]));
    out
}

pub struct Item {
    pub name: String,
    pub formula: String,
    pub system: String,
    pub info: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

// ------------------------------------------------------------------ the store

/// Libraries are read from several folders (bundled, then user); a later folder wins on id clashes.
pub struct Store {
    dirs: Vec<PathBuf>,
    cache: Mutex<HashMap<String, (SystemTime, Arc<Loaded>)>>,
}

impl Store {
    pub fn new(dirs: Vec<PathBuf>) -> Self {
        Store { dirs, cache: Mutex::new(HashMap::new()) }
    }

    pub fn user_dir(&self) -> Option<&PathBuf> {
        self.dirs.last()
    }

    fn json_path(&self, id: &str) -> Option<PathBuf> {
        self.dirs.iter().rev().map(|d| d.join(format!("{id}.json"))).find(|p| p.exists())
    }

    pub fn ids(&self) -> Vec<String> {
        let mut ids: Vec<String> = Vec::new();
        for d in &self.dirs {
            if let Ok(rd) = std::fs::read_dir(d) {
                for e in rd.flatten() {
                    let name = e.file_name().to_string_lossy().to_string();
                    if let Some(id) = name.strip_suffix(".json") {
                        if !id.starts_with('_') && !ids.iter().any(|i| i == id) {
                            ids.push(id.to_string());
                        }
                    }
                }
            }
        }
        ids.sort();
        ids
    }

    pub fn load(&self, id: &str) -> Res<Arc<Loaded>> {
        if id.contains(['/', '\\']) || id.contains("..") {
            return Err("invalid library id".into());
        }
        let p = self.json_path(id).ok_or_else(|| format!("Unknown library '{id}'"))?;
        let mt = std::fs::metadata(&p).and_then(|m| m.modified()).map_err(|e| e.to_string())?;
        if let Some((t, l)) = self.cache.lock().unwrap().get(id) {
            if *t == mt {
                return Ok(l.clone());
            }
        }
        let text = std::fs::read_to_string(&p).map_err(|e| e.to_string())?;
        let meta: Meta = serde_json::from_str(&text).map_err(|e| format!("{}: {e}", p.display()))?;
        let npy = p.with_extension("npy");
        let matrix = if npy.exists() { Some(read_npy(&npy)?) } else { None };
        let l = Arc::new(Loaded { meta, matrix });
        self.cache.lock().unwrap().insert(id.to_string(), (mt, l.clone()));
        Ok(l)
    }

    pub fn list(&self) -> Vec<LibInfo> {
        self.ids()
            .iter()
            .filter_map(|id| self.load(id).ok())
            .map(|l| {
                let m = &l.meta;
                LibInfo { id: m.id.clone(), title: m.title.clone(), technique: m.technique.clone(), kind: m.kind.clone(), citation: m.citation.clone(), n: m.entries.len() }
            })
            .collect()
    }

    /// Reference data per technique: {technique: {spectra, libraries, phases}} (distinct names), as library.py stats().
    pub fn stats(&self) -> serde_json::Value {
        let mut acc: std::collections::BTreeMap<String, (usize, usize, std::collections::HashSet<String>)> = Default::default();
        for id in self.ids() {
            let Ok(l) = self.load(&id) else { continue };
            let t = acc.entry(l.meta.technique.clone()).or_default();
            t.0 += l.meta.entries.len();
            t.1 += 1;
            t.2.extend(l.meta.entries.iter().map(|e| e.name.trim().to_lowercase()));
        }
        serde_json::Value::Object(acc.into_iter().map(|(k, (s, n, p))| (k, serde_json::json!({ "spectra": s, "libraries": n, "phases": p.len() }))).collect())
    }

    /// Entries whose name or formula contains q (case-insensitive).
    pub fn search(&self, q: &str, technique: &str, limit: usize) -> Vec<serde_json::Value> {
        let q = q.trim().to_lowercase();
        if q.is_empty() {
            return vec![];
        }
        let same = phase_key(&q); // Barite also finds Baryte
        let mut out: Vec<(u8, String, serde_json::Value)> = Vec::new();
        for info in self.list().into_iter().filter(|l| l.technique == technique) {
            let Ok(l) = self.load(&info.id) else { continue };
            for (k, e) in l.meta.entries.iter().enumerate() {
                let name = e.name.to_lowercase();
                // names first, then formulas, then sample details (number, meteorite, place)
                let rank = if name.starts_with(&q) || phase_key(&name) == same { 0 } else if name.contains(&q) || e.formula.to_lowercase().replace(' ', "").contains(&q) { 1 }
                    else if e.info.to_lowercase().contains(&q) { 2 } else { 3 };
                if rank < 3 {
                    out.push((rank, name, serde_json::json!({
                        "lib": info.id, "k": k, "name": e.name, "formula": e.formula, "system": e.system,
                        "info": e.info, "library": info.title })));
                }
            }
        }
        out.sort_by(|a, b| (a.0, &a.1).cmp(&(b.0, &b.1)));
        out.into_iter().take(limit).map(|t| t.2).collect()
    }

    /// One reference as a plottable spectrum.
    pub fn entry(&self, id: &str, k: usize) -> Res<serde_json::Value> {
        let l = self.load(id)?;
        let e = l.meta.entries.get(k).ok_or("No such library entry")?;
        if let Some(m) = &l.matrix {
            let g = grid(&l.meta.technique);
            let (lo, hi) = (e.lo.unwrap_or(f64::NEG_INFINITY), e.hi.unwrap_or(f64::INFINITY));
            let row = m.row(k);
            let (x, y): (Vec<f64>, Vec<f64>) = (0..g.len()).filter(|&i| g[i] >= lo && g[i] <= hi).map(|i| (g[i], (row[i] as f64 / 255.0 * 1e4).round() / 1e4)).unzip();
            return Ok(serde_json::json!({ "name": e.name, "x": x, "y": y }));
        }
        let x: Vec<f64> = arange(4.0, 90.0, 0.02).into_iter().map(|v| (v * 1000.0).round() / 1000.0).collect();
        let y: Vec<f64> = x.iter().map(|&xi| {
            let s: f64 = e.peaks.iter().map(|p| p[1] * (-0.5 * ((xi - p[0]) / 0.06).powi(2)).exp()).sum();
            (s * 1000.0).round() / 1000.0
        }).collect();
        Ok(serde_json::json!({ "name": e.name, "x": x, "y": y }))
    }

    pub fn save_spectra(&self, dir: &Path, id: &str, title: &str, technique: &str, citation: &str, items: Vec<Item>) -> Res<usize> {
        let mut rows: Vec<u8> = Vec::new();
        let mut entries = Vec::new();
        for mut it in items {
            if technique == "vnir" && min_max(&it.x).1 > 100.0 {
                it.x.iter_mut().for_each(|v| *v /= 1000.0); // nanometres
            }
            let Some((row, lo, hi)) = to_grid(&it.x, &it.y, technique) else { continue };
            let peaks = top_peaks(&row, technique, 15);
            rows.extend(&row);
            entries.push(Entry { name: it.name, formula: it.formula, system: it.system, info: it.info, lo: Some(lo), hi: Some(hi), peaks, cond: String::new(), rir: None });
        }
        if entries.is_empty() {
            return Ok(0);
        }
        std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
        let cols = grid(technique).len();
        write_npy(&dir.join(format!("{id}.npy")), entries.len(), cols, &rows)?;
        let n = entries.len();
        let meta = Meta { id: id.into(), title: title.into(), technique: technique.into(), citation: citation.into(), kind: "spectra".into(), entries };
        std::fs::write(dir.join(format!("{id}.json")), serde_json::to_string(&meta).unwrap()).map_err(|e| e.to_string())?;
        self.cache.lock().unwrap().remove(id);
        Ok(n)
    }

    /// Import a folder of RRUFF-style .txt files as a user library.
    pub fn import_folder(&self, folder: &str, technique: &str, title: Option<&str>) -> Res<serde_json::Value> {
        if grid_spec(technique).is_none() {
            return Err("Folder import supports Raman, FTIR and reflectance spectra".into());
        }
        let folder = Path::new(folder);
        if !folder.is_dir() {
            return Err(format!("Not a folder: {}", folder.display()));
        }
        let mut files = Vec::new();
        collect_txt(folder, &mut files);
        files.sort();
        if files.is_empty() {
            return Err("No .txt files found in that folder".into());
        }
        let stem = folder.file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "folder".into());
        let slug: String = stem.chars().map(|c| if c.is_alphanumeric() { c.to_ascii_lowercase() } else { '_' }).collect();
        let id = format!("user_{}", slug.trim_matches('_'));
        let items: Vec<Item> = files.iter().filter_map(|f| read_rruff_txt(f)).collect();
        let dir = self.user_dir().ok_or("No user library folder")?.clone();
        let n = self.save_spectra(&dir, &id, title.unwrap_or(&format!("{stem} (imported)")), technique, &format!("Imported from {}", folder.display()), items)?;
        Ok(serde_json::json!({ "id": id, "n": n }))
    }
}

fn collect_txt(dir: &Path, out: &mut Vec<PathBuf>) {
    if let Ok(rd) = std::fs::read_dir(dir) {
        for e in rd.flatten() {
            let p = e.path();
            if p.is_dir() {
                collect_txt(&p, out);
            } else if p.extension().map(|e| e.eq_ignore_ascii_case("txt")).unwrap_or(false) {
                out.push(p);
            }
        }
    }
}

/// RRUFF text file: '##KEY=value' header lines then 'x, y' rows.
pub fn read_rruff_txt(path: &Path) -> Option<Item> {
    let text = String::from_utf8_lossy(&std::fs::read(path).ok()?).to_string();
    let mut hdr: HashMap<String, String> = HashMap::new();
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("##") {
            let (k, v) = rest.split_once('=').unwrap_or((rest, ""));
            hdr.insert(k.trim().to_uppercase(), v.trim().to_string());
            continue;
        }
        let parts: Vec<&str> = line.trim().split([',', ';', ' ', '\t']).filter(|t| !t.is_empty()).collect();
        if parts.len() >= 2 {
            if let (Ok(a), Ok(b)) = (parts[0].parse::<f64>(), parts[1].parse::<f64>()) {
                x.push(a);
                y.push(b);
            }
        }
    }
    let stem = path.file_stem()?.to_string_lossy().to_string();
    let name = hdr.get("NAMES").filter(|s| !s.is_empty()).cloned().unwrap_or_else(|| stem.split("__").next().unwrap_or(&stem).to_string());
    let formula = hdr.get("IDEAL CHEMISTRY").map(|s| s.replace(['_', '^'], "")).unwrap_or_default();
    let info = hdr.get("RRUFFID").cloned().unwrap_or(stem);
    Some(Item { name, formula, system: String::new(), info, x, y })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn grid_and_npy_roundtrip() {
        assert_eq!(grid("raman").len(), 1976);
        assert_eq!(grid("ftir").len(), 1801);
        // ends not measured (0), as in RRUFF infrared files
        let fx = grid("ftir");
        let mut pad: Vec<f64> = fx.iter().map(|v| 0.5 + (-((v - 1000.0) / 20.0).powi(2)).exp()).collect();
        (pad[0], pad[1800]) = (0.0, 0.0);
        let r = to_grid(&fx, &pad, "ftir").unwrap().0;
        assert_eq!((r[0], r[100], r[1800]), (0, 0, 0));
        let dir = std::env::temp_dir().join(format!("wavenum_test_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let s = Store::new(vec![dir.clone()]);
        let x: Vec<f64> = (0..1000).map(|i| 100.0 + i as f64).collect();
        let y: Vec<f64> = x.iter().map(|v| 10.0 / (1.0 + ((v - 464.0) / 5.0).powi(2))).collect();
        let n = s.save_spectra(&dir, "t", "Test", "raman", "", vec![Item { name: "Q".into(), formula: "SiO2".into(), system: String::new(), info: String::new(), x, y }]).unwrap();
        assert_eq!(n, 1);
        let l = s.load("t").unwrap();
        let m = l.matrix.as_ref().unwrap();
        assert_eq!((m.rows, m.cols), (1, 1976));
        assert_eq!(l.meta.entries[0].peaks[0], [464.0, 100.0]);
        assert_eq!(s.search("sio", "raman", 10).len(), 1);
        std::fs::remove_dir_all(&dir).ok();
    }
}
