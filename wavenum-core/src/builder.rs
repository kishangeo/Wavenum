//! Download the open reference databases and build the libraries. Port of backend/download_databases.py
//! and backend/build_library.py, producing the same files.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use crate::crystal::{crystal_from_cif, parse_cif, rir, top_xrd_peaks, xrd_pattern_abs};
use crate::library::{grid, Entry, Item, Meta, Store};
use crate::matching::CU_KA;
use crate::sgd::read_sgdr;
use crate::util::Res;
use rayon::prelude::*;
use serde::Serialize;
use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

#[derive(Serialize, Clone, Default, Debug)]
pub struct Status {
    pub running: bool,
    pub step: String,
    pub done: usize,
    pub total: usize,
    pub log: Vec<String>,
    pub error: Option<String>,
}

pub type Progress = Arc<Mutex<Status>>;

fn set(p: &Progress, step: &str, done: usize, total: usize) {
    let mut s = p.lock().unwrap();
    s.step = step.into();
    s.done = done;
    s.total = total;
}

fn log(p: &Progress, line: String) {
    p.lock().unwrap().log.push(line);
}

// ------------------------------------------------------------------ downloading

const SPECTRAGRYPH: &str = "https://www.effemm2.de/spectragryph/databases/";
pub const SG_FILES: [&str; 22] = [
    "RRUFF_Raman_DB_5185excellent_entries_2017_01", "RRUFF_Raman_DB_3087entries_02", "RRUFF_FTIR_DB_882entries_01",
    "CHSOS_Raman_pigments_database_123entries", "CHSOS_Reflectance_pigments_database_70entries", "CHSOS_XRF_pigments_59entries",
    "Carbohydrates_Raman_Database_24entries", "Elements_Minerals_XRF_Database_95entries", "JPL_ASTER_allSections_2409spectra",
    "Kimmel_Center_IR_spectra_library_363entries", "LIBS_reference%20materials", "PSLC_database_144entries", "PharmExcipients_75_entries",
    "PhotochemCAD_abs_fl_166_org_compounds", "Primpke_FTIR_Microplastics_380_entries", "SLoPP_Raman_microplastics_276entries",
    "SWGDRUG_624_entries", "UCL_Chemistry_RamanLibrary_55pigments", "USGS_splib06_Minerals_881spectra", "USGS_splib07_Minerals_1275spectra",
    "USGS_splib07_allSections_2456spectra", "archaeometrielabor_db03",
];
const ROD_LIST: &str = "https://solsa.crystallography.net/rod/result.php?format=urls&text=";
const COD_RANGE: std::ops::Range<u32> = 9_000_000..9_018_000;

fn agent() -> ureq::Agent {
    let tls = ureq::tls::TlsConfig::builder().provider(ureq::tls::TlsProvider::NativeTls).build();
    // a stalled server fails that file (retried on the next run) instead of hanging the build
    ureq::Agent::config_builder()
        .tls_config(tls)
        .user_agent("Wavenum database downloader")
        .timeout_connect(Some(std::time::Duration::from_secs(20)))
        .timeout_recv_response(Some(std::time::Duration::from_secs(60)))
        .build()
        .into()
}

/// Download url to dest through a temporary file. Ok(false) if the server has no such file (404).
fn fetch(agent: &ureq::Agent, url: &str, dest: &Path) -> Res<bool> {
    let resp = match agent.get(url).call() {
        Ok(r) => r,
        Err(ureq::Error::StatusCode(404)) => return Ok(false),
        Err(e) => return Err(format!("{url}: {e}")),
    };
    let tmp = dest.with_extension("part");
    let mut f = std::fs::File::create(&tmp).map_err(|e| e.to_string())?;
    let mut reader = resp.into_body().into_reader();
    std::io::copy(&mut reader, &mut f).map_err(|e| format!("{url}: {e}"))?;
    drop(f);
    std::fs::rename(&tmp, dest).map_err(|e| e.to_string())?;
    Ok(true)
}

fn zip_ok(p: &Path) -> bool {
    std::fs::File::open(p).ok().and_then(|f| zip::ZipArchive::new(f).ok()).is_some()
}

fn many(agent: &ureq::Agent, jobs: Vec<(String, PathBuf)>, p: &Progress, step: &str) -> usize {
    let todo: Vec<_> = jobs.into_iter().filter(|(_, d)| !d.exists()).collect();
    let total = todo.len();
    let done = std::sync::atomic::AtomicUsize::new(0);
    let got = std::sync::atomic::AtomicUsize::new(0);
    let pool = rayon::ThreadPoolBuilder::new().num_threads(8).build().unwrap();
    pool.install(|| {
        todo.par_iter().for_each(|(u, d)| {
            if matches!(fetch(agent, u, d), Ok(true)) {
                got.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            let n = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            if n % 25 == 0 || n == total {
                set(p, step, n, total);
            }
        })
    });
    got.into_inner()
}

/// The Spectragryph collections (RRUFF and others, about 315 MB in 22 zips), four at a time.
pub fn download_sg(raw: &Path, p: &Progress) -> Res<()> {
    let agent = agent();
    let sg = raw.join("spectragryph");
    std::fs::create_dir_all(&sg).map_err(|e| e.to_string())?;
    let step = "Downloading RRUFF and other collections (about 315 MB)";
    let done = std::sync::atomic::AtomicUsize::new(0);
    set(p, step, 0, SG_FILES.len());
    let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
    pool.install(|| {
        SG_FILES.par_iter().for_each(|name| {
            let dest = sg.join(format!("{}.zip", name.replace("%20", "_")));
            if !(dest.exists() && zip_ok(&dest)) {
                if let Err(e) = fetch(&agent, &format!("{SPECTRAGRYPH}{name}.zip"), &dest) {
                    log(p, format!("{e}; run again to retry"));
                } else if !zip_ok(&dest) {
                    log(p, format!("{} is incomplete; run again to retry", dest.display()));
                }
            }
            set(p, step, done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1, SG_FILES.len());
        })
    });
    Ok(())
}

/// Every download, including ROD and COD (about 19,000 single files). The desktop installer already carries the
/// libraries built from those two, so `run_all` skips them.
pub fn download(raw: &Path, p: &Progress) -> Res<()> {
    download_sg(raw, p)?;
    let agent = agent();
    let rod = raw.join("rod");
    std::fs::create_dir_all(&rod).map_err(|e| e.to_string())?;
    let mut list = String::new();
    agent.get(ROD_LIST).call().map_err(|e| e.to_string())?.into_body().into_reader().read_to_string(&mut list).map_err(|e| e.to_string())?;
    let mut ids: Vec<String> = list.split(|c: char| !c.is_ascii_alphanumeric() && c != '.').filter_map(|t| t.strip_suffix(".rod")).filter(|t| t.chars().all(|c| c.is_ascii_digit())).map(String::from).collect();
    ids.sort();
    ids.dedup();
    let n = many(&agent, ids.iter().map(|i| (format!("https://solsa.crystallography.net/rod/{i}.rod"), rod.join(format!("{i}.rod")))).collect(), p, "Downloading Raman Open Database");
    log(p, format!("ROD: {n} new of {} listed", ids.len()));
    let cod = raw.join("cod_amcsd");
    std::fs::create_dir_all(&cod).map_err(|e| e.to_string())?;
    let n = many(&agent, COD_RANGE.map(|i| (format!("http://www.crystallography.net/cod/{i}.cif"), cod.join(format!("{i}.cif")))).collect(), p, "Downloading COD mineral structures");
    log(p, format!("COD: {n} new structures"));
    Ok(())
}

// ------------------------------------------------------------------ building

fn save_peaks(dir: &Path, id: &str, title: &str, technique: &str, citation: &str, entries: Vec<Entry>) -> Res<usize> {
    std::fs::create_dir_all(dir).map_err(|e| e.to_string())?;
    let n = entries.len();
    let meta = Meta { id: id.into(), title: title.into(), technique: technique.into(), citation: citation.into(), kind: "peaks".into(), entries };
    std::fs::write(dir.join(format!("{id}.json")), serde_json::to_string(&meta).unwrap()).map_err(|e| e.to_string())?;
    Ok(n)
}

pub fn build_starter(store: &Store, lib: &Path) -> Res<usize> {
    let g = grid("raman");
    let items = crate::starter_data::STARTER.iter().map(|(name, formula, system, peaks)| {
        let w: f64 = if *name == "Halite" { 30.0 } else { 5.0 }; // Lorentzian HWHM, cm-1
        let y = g.iter().map(|x| peaks.iter().map(|(c, i)| i * w * w / ((x - c).powi(2) + w * w)).sum()).collect();
        Item { name: name.to_string(), formula: formula.to_string(), system: system.to_string(), info: "synthetic profile".into(), x: g.clone(), y }
    }).collect();
    store.save_spectra(lib, "starter", "Starter minerals (synthetic)", "raman", "Built-in synthetic Lorentzian profiles from characteristic literature peak positions.", items)
}

pub fn build_starter_ftir(store: &Store, lib: &Path) -> Res<usize> {
    let g = grid("ftir");
    let items = crate::starter_data::STARTER_FTIR.iter().map(|(name, formula, system, rruff_id, peaks)| {
        let w: f64 = 16.0; // Lorentzian HWHM, cm-1 (infrared bands are broader than Raman bands)
        let y = g.iter().map(|x| peaks.iter().map(|(c, i)| i * w * w / ((x - c).powi(2) + w * w)).sum()).collect();
        Item { name: name.to_string(), formula: formula.to_string(), system: system.to_string(), info: format!("synthetic, after RRUFF {rruff_id}"), x: g.clone(), y }
    }).collect();
    store.save_spectra(lib, "starter_ftir", "Starter minerals (synthetic FTIR)", "ftir", "Synthetic Lorentzian profiles at band positions of RRUFF infrared spectra (Lafuente et al. 2015).", items)
}

/// "6.14 GPa" or "900 K" for a structure above 0.5 GPa or 450 K, else "".
// ponytail: tags only; backend/build_library.py, which makes the bundled library, also reads the title
fn conditions(cif: &str) -> String {
    let num = |tag: &str| cif.lines().find_map(|l| l.strip_prefix("_diffrn_ambient_").or_else(|| l.strip_prefix("_cell_measurement_"))?.strip_prefix(tag)?.trim().split('(').next()?.parse::<f64>().ok());
    let mut out = Vec::new();
    if let Some(p) = num("pressure").map(|kpa| kpa / 1e6).filter(|&p| p > 0.5) {
        out.push(format!("{p:.2} GPa"));
    }
    if let Some(t) = num("temperature").filter(|&t| t > 450.0) {
        out.push(format!("{t:.0} K"));
    }
    out.join(", ")
}

#[test]
fn reads_conditions() {
    assert_eq!(conditions("_diffrn_ambient_pressure 6.14e+06\n_diffrn_ambient_temperature 900\n"), "6.14 GPa, 900 K");
    assert_eq!(conditions("_cell_measurement_temperature 298\n_diffrn_ambient_pressure 100"), "");
}

pub fn build_cod(raw: &Path, lib: &Path, p: &Progress) -> Res<usize> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(raw.join("cod_amcsd")).map_err(|e| e.to_string())?.flatten().map(|e| e.path()).filter(|p| p.extension().map(|e| e == "cif").unwrap_or(false)).collect();
    files.sort();
    let total = files.len();
    let done = std::sync::atomic::AtomicUsize::new(0);
    let res: Vec<Option<Entry>> = files.par_iter().map(|f| {
        let n = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if n % 250 == 0 {
            set(p, "Computing XRD patterns (COD)", n, total);
        }
        let text = String::from_utf8_lossy(&std::fs::read(f).ok()?).to_string();
        let c = crystal_from_cif(&text).ok()?;
        if c.mineral.is_empty() || c.sites.len() > 400 {
            return None;
        }
        let (pat, strongest) = xrd_pattern_abs(&c, CU_KA, 4.0, 90.0).ok()?;
        let rir = rir(&c, strongest).map(|r| (r * 1000.0).round() / 1000.0);
        let cond = conditions(&text);
        let info = format!("COD {}{}{cond}", f.file_stem()?.to_string_lossy(), if cond.is_empty() { "" } else { ", " });
        Some(Entry { name: c.mineral, formula: c.formula, system: c.system, info, lo: None, hi: None, peaks: top_xrd_peaks(&pat, 40), cond, rir })
    }).collect();
    let entries: Vec<Entry> = res.into_iter().flatten().collect();
    let mut minerals: HashMap<String, [String; 2]> = HashMap::new();
    for e in &entries {
        minerals.entry(e.name.to_lowercase()).or_insert([e.formula.clone(), e.system.clone()]);
    }
    std::fs::create_dir_all(lib).map_err(|e| e.to_string())?;
    std::fs::write(lib.join("_minerals.json"), serde_json::to_string(&minerals).unwrap()).map_err(|e| e.to_string())?;
    save_peaks(lib, "cod_minerals_xrd", "COD minerals (AMCSD-derived), computed powder XRD", "xrd",
        "Crystallography Open Database (CC0), entries 9000000-9017999 (American Mineralogist Crystal Structure Database). Patterns computed for Cu K-alpha.", entries)
}

// zip stem prefix -> (lib id, title, technique; None = from each record)
const SGD: [(&str, &str, &str, Option<&str>); 13] = [
    ("RRUFF_Raman_DB_5185", "rruff_raman_excellent", "RRUFF Raman (excellent quality)", Some("raman")),
    ("RRUFF_Raman_DB_3087", "rruff_raman", "RRUFF Raman", Some("raman")),
    ("RRUFF_FTIR", "rruff_ftir", "RRUFF Infrared", Some("ftir")),
    ("CHSOS_Raman", "chsos_raman_pigments", "CHSOS pigments (Raman)", Some("raman")),
    ("UCL_Chemistry", "ucl_raman_pigments", "UCL pigments (Raman)", Some("raman")),
    ("SLoPP", "slopp_raman_microplastics", "SLoPP/SLoPP-E microplastics (Raman)", Some("raman")),
    ("Carbohydrates", "carbohydrates_raman", "Carbohydrates (Raman)", Some("raman")),
    ("PharmExcipients", "pharm_excipients", "Pharmaceutical excipients", Some("raman")),
    ("archaeometrielabor", "archaeometrielabor", "Archaeometrielabor", None),
    ("Kimmel", "kimmel_ftir", "Kimmel Center archaeological IR", Some("ftir")),
    ("Primpke", "primpke_ftir_microplastics", "Primpke microplastics (FTIR)", Some("ftir")),
    ("SWGDRUG", "swgdrug_ftir", "SWGDRUG drugs (FTIR)", Some("ftir")),
    ("PSLC", "pslc_ftir_polymers", "PSLC polymers (FTIR)", Some("ftir")),
];
const SGD_CITE: &str = "Converted from the Spectragryph database collection (effemm2.de/spectragryph); original data owners as cited there.";

fn rruff_name(title: &str) -> (String, String) {
    let p: Vec<&str> = title.split("__").collect();
    if p.len() < 2 {
        return (title.trim().to_string(), String::new());
    }
    let mut info = p[1].to_string();
    if p.len() > 5 && p[2] == "Raman" {
        info += &format!(" {} nm {}", p[3], p[5]);
    }
    (p[0].trim().to_string(), info)
}

fn technique_of(xlabel: &str) -> Option<&'static str> {
    let s = xlabel.to_lowercase();
    if s.contains("raman") {
        Some("raman")
    } else if s.contains("wavenumber") || s.contains("1/cm") || s.contains("cm-1") {
        Some("ftir")
    } else {
        None
    }
}

pub fn build_sgd(store: &Store, raw: &Path, lib: &Path, p: &Progress) -> Res<()> {
    let minerals: HashMap<String, [String; 2]> = std::fs::read_to_string(lib.join("_minerals.json")).ok().and_then(|t| serde_json::from_str(&t).ok()).unwrap_or_default();
    let mut zips: Vec<PathBuf> = std::fs::read_dir(raw.join("spectragryph")).map_err(|e| e.to_string())?.flatten().map(|e| e.path()).filter(|p| p.extension().map(|e| e == "zip").unwrap_or(false)).collect();
    zips.sort();
    for (zi, z) in zips.iter().enumerate() {
        let fname = z.file_name().unwrap().to_string_lossy().to_string();
        let Some((_, lib_id, title, tech)) = SGD.iter().find(|s| fname.starts_with(s.0)) else { continue };
        set(p, "Building Spectragryph / RRUFF libraries", zi, zips.len());
        let Ok(mut zf) = std::fs::File::open(z).map_err(|e| e.to_string()).and_then(|f| zip::ZipArchive::new(f).map_err(|e| e.to_string())) else {
            log(p, format!("skipped {fname} (incomplete download)"));
            continue;
        };
        let Some(idx) = (0..zf.len()).find(|&i| zf.by_index(i).ok().map(|f| format!("{:?}", f.name()).to_lowercase().contains(".sgdr")).unwrap_or(false)) else { continue };
        let mut buf = Vec::new();
        zf.by_index(idx).map_err(|e| e.to_string())?.read_to_end(&mut buf).map_err(|e| e.to_string())?;
        let recs = match read_sgdr(&buf) {
            Ok(r) => r,
            Err(e) => {
                log(p, format!("{fname}: {e}"));
                continue;
            }
        };
        let mut by_tech: Vec<(&str, Vec<Item>)> = Vec::new();
        for r in recs {
            let t = match r.method { 2 => Some("ftir"), 3 => Some("raman"), _ => None }.or(*tech).or_else(|| technique_of(&r.xlabel));
            let Some(t) = t else { continue };
            let (name, info) = if lib_id.starts_with("rruff") { rruff_name(&r.title) } else { (r.title.trim().trim_end_matches(';').trim().to_string(), String::new()) };
            let [mut f, s] = minerals.get(&name.to_lowercase()).cloned().unwrap_or_default();
            // RRUFF records carry the ideal formula in a 50-character field: use it when it fits
            if let Some(chem) = r.xlabel.split("##CHEMISTRY=").nth(1).and_then(|v| v.split_whitespace().next()) {
                if r.xlabel.chars().count() < 50 || f.is_empty() {
                    f = chem.replace(['_', '^'], "");
                }
            }
            let item = Item { name, formula: f, system: s, info, x: r.x, y: r.y };
            match by_tech.iter_mut().find(|b| b.0 == t) {
                Some(b) => b.1.push(item),
                None => by_tech.push((t, vec![item])),
            }
        }
        let multi = by_tech.len() > 1;
        for (t, items) in by_tech {
            let lid = if multi { format!("{lib_id}_{t}") } else { lib_id.to_string() };
            let n = store.save_spectra(lib, &lid, title, t, SGD_CITE, items)?;
            log(p, format!("{lid}: {n}"));
        }
    }
    Ok(())
}

pub fn build_rod(store: &Store, raw: &Path, lib: &Path, p: &Progress) -> Res<usize> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(raw.join("rod")).map_err(|e| e.to_string())?.flatten().map(|e| e.path()).filter(|p| p.extension().map(|e| e == "rod").unwrap_or(false)).collect();
    files.sort();
    set(p, "Building Raman Open Database library", 0, files.len());
    let items: Vec<Item> = files.iter().filter_map(|f| {
        let b = parse_cif(&String::from_utf8_lossy(&std::fs::read(f).ok()?)).ok()?;
        let (xs, ys) = (b.column("_raman_spectrum.raman_shift")?, b.column("_raman_spectrum.intensity")?);
        let (x, y): (Vec<f64>, Vec<f64>) = xs.iter().zip(&ys).filter_map(|(a, c)| Some((a.parse::<f64>().ok()?, c.parse::<f64>().ok()?))).unzip();
        let tag = |t: &str| b.get(t).map(|v| v.trim_matches(['\'', '"']).trim().to_string()).filter(|v| !v.is_empty() && v != "?");
        let stem = f.file_stem()?.to_string_lossy().to_string();
        let name = tag("_chemical_name_mineral").or_else(|| tag("_chemical_name_common")).or_else(|| tag("_chemical_name_systematic")).or_else(|| tag("_chemical_formula_sum")).unwrap_or(stem.clone());
        let laser = tag("_raman_measurement_device.excitation_laser_wavelength");
        Some(Item { name, formula: tag("_chemical_formula_sum").unwrap_or_default(), system: tag("_space_group_crystal_system").unwrap_or_default(),
            info: format!("ROD {stem}{}", laser.map(|l| format!(", {l} nm")).unwrap_or_default()), x, y })
    }).collect();
    store.save_spectra(lib, "rod_raman", "Raman Open Database (ROD)", "raman", "Raman Open Database, solsa.crystallography.net/rod (CC0). El Mendili et al., J. Appl. Cryst. 52 (2019) 618.", items)
}

pub const COMMUNITY_URL: &str = "https://raw.githubusercontent.com/kishangeo/Wavenum/main/databases/community/minerals.json";

/// Community minerals pack (databases/community/minerals.json). Raman and FTIR entries: literature band
/// positions drawn as Lorentzians. XRD entries: peaks are [d-spacing in angstrom, relative intensity], stored as
/// 2-theta for Cu K-alpha. Same output as build_library.py `community`.
pub fn build_community(store: &Store, pack: &Path, lib: &Path) -> Res<usize> {
    let text = std::fs::read_to_string(pack).map_err(|e| format!("{}: {e}", pack.display()))?;
    let v: serde_json::Value = serde_json::from_str(&text).map_err(|e| e.to_string())?;
    let s = |m: &serde_json::Value, k: &str| m[k].as_str().unwrap_or("").to_string();
    let (mut raman, mut ftir, mut xrd) = (Vec::new(), Vec::new(), Vec::new());
    for m in v["minerals"].as_array().ok_or("community pack: no minerals list")? {
        let peaks: Vec<(f64, f64)> = m["peaks"].as_array().into_iter().flatten()
            .filter_map(|p| Some((p[0].as_f64()?, p[1].as_f64()?))).collect();
        if peaks.is_empty() || s(m, "source").is_empty() {
            return Err(format!("community pack: {} needs peaks and a source", s(m, "name")));
        }
        let note = s(m, "note");
        let info = if note.is_empty() { s(m, "source") } else { format!("{} | {note}", s(m, "source")) };
        let t = s(m, "technique");
        if t == "xrd" {
            let mut pk: Vec<[f64; 2]> = peaks.iter().filter(|(d, _)| *d > 0.78)
                .map(|(d, i)| [((2.0 * (CU_KA / (2.0 * d)).asin().to_degrees()) * 1000.0).round() / 1000.0, *i]).collect();
            pk.sort_by(|a, b| a[0].partial_cmp(&b[0]).unwrap());
            xrd.push(Entry { name: s(m, "name"), formula: s(m, "formula"), system: s(m, "system"), info, lo: None, hi: None, peaks: pk, cond: String::new(), rir: None });
            continue;
        }
        let (g, w) = if t == "ftir" { (grid("ftir"), 16.0_f64) } else { (grid("raman"), 8.0_f64) };
        let y = g.iter().map(|x| peaks.iter().map(|(c, i)| i * w * w / ((x - c).powi(2) + w * w)).sum()).collect();
        let item = Item { name: s(m, "name"), formula: s(m, "formula"), system: s(m, "system"), info, x: g, y };
        if t == "ftir" { ftir.push(item) } else { raman.push(item) }
    }
    let cite = "Wavenum community pack: published peak positions; source DOI per entry.";
    let mut n = store.save_spectra(lib, "community_raman", "Community minerals (literature peaks)", "raman", cite, raman)?;
    if !ftir.is_empty() {
        n += store.save_spectra(lib, "community_ftir", "Community minerals (literature FTIR bands)", "ftir", cite, ftir)?;
    }
    if !xrd.is_empty() {
        n += save_peaks(lib, "community_xrd", "Community minerals (literature d-spacings)", "xrd", cite, xrd)?;
    }
    Ok(n)
}

/// Download everything (skipping files already present), then build all libraries into `lib`.
/// Desktop build: RRUFF and the other Spectragryph collections plus the community pack. ROD and COD XRD ship
/// with the installer.
pub fn run_all(raw: &Path, lib: &Path, p: &Progress) -> Res<()> {
    let store = Store::new(vec![lib.to_path_buf()]);
    download_sg(raw, p)?;
    set(p, "Updating community minerals pack", 0, 1);
    let pack = raw.join("community_minerals.json");
    if let Err(e) = fetch(&agent(), COMMUNITY_URL, &pack) {
        log(p, format!("community pack not updated: {e}"));
    }
    if pack.exists() {
        log(p, format!("community_raman: {}", build_community(&store, &pack, lib)?));
    }
    log(p, format!("starter: {}", build_starter(&store, lib)?));
    log(p, format!("starter_ftir: {}", build_starter_ftir(&store, lib)?));
    build_sgd(&store, raw, lib, p)?;
    set(p, "Finished", 1, 1);
    Ok(())
}
