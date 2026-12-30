//! Wavenum desktop app: a Tauri window around the web interface, with all computation in Rust
//! (wavenum-core). Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

use serde::Deserialize;
use std::path::PathBuf;
use tauri::ipc::{InvokeBody, Request};
use tauri::{Manager, State};
use wavenum_core::{analysis, formats, library::Store, matching, peaks, processing};

#[cfg(windows)]
mod ms_store;

struct AppState {
    store: Store,
    user_dir: PathBuf,
    build: wavenum_core::builder::Progress,
}

type Out<T> = Result<T, String>;

fn percent_decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' && i + 2 < b.len() {
            if let Ok(v) = u8::from_str_radix(&s[i + 1..i + 3], 16) {
                out.push(v);
                i += 3;
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// File contents arrive as the raw request body; the file name in the `x-name` header.
#[tauri::command]
async fn parse(request: Request<'_>) -> Out<formats::Table> {
    let InvokeBody::Raw(bytes) = request.body() else { return Err("expected the file contents".into()) };
    let name = request.headers().get("x-name").and_then(|v| v.to_str().ok()).map(percent_decode).unwrap_or_default();
    formats::parse_file(&name, bytes)
}

/// Renishaw .wdf map -> binary payload (see wavenum_core::maps); text maps are read in the interface.
#[tauri::command]
async fn map_wdf(request: Request<'_>) -> Out<tauri::ipc::Response> {
    let InvokeBody::Raw(bytes) = request.body() else { return Err("expected the file contents".into()) };
    let name = request.headers().get("x-name").and_then(|v| v.to_str().ok()).map(percent_decode).unwrap_or_default();
    wavenum_core::maps::wdf_map(&name, bytes).map(tauri::ipc::Response::new).map_err(|e| format!("Could not read {name} as a Renishaw map: {e}"))
}

/// Exports: the webview has no downloads, so a Save As dialog asks where the file goes. "" when the user cancels.
#[tauri::command]
async fn save_file(app: tauri::AppHandle, request: Request<'_>) -> Out<String> {
    let InvokeBody::Raw(bytes) = request.body() else { return Err("expected the file contents".into()) };
    let name = request.headers().get("x-name").and_then(|v| v.to_str().ok()).map(percent_decode).unwrap_or_default();
    // suggest a plain file name: no folders, no characters Windows rejects
    let name: String = name.rsplit(['/', '\\']).next().unwrap_or("").chars().map(|c| if "<>:\"|?*".contains(c) || c.is_control() { '_' } else { c }).collect();
    let name = if name.trim_matches(['.', ' ']).is_empty() { "wavenum_export".to_string() } else { name };
    let mut dialog = rfd::FileDialog::new().set_title("Save as").set_file_name(&name);
    if let Some(ext) = std::path::Path::new(&name).extension().and_then(|e| e.to_str()) {
        dialog = dialog.add_filter(ext.to_uppercase(), &[ext]);
    }
    if let Ok(dir) = app.path().download_dir() {
        dialog = dialog.set_directory(dir);
    }
    let Some(dest) = dialog.save_file() else { return Ok(String::new()) };
    std::fs::write(&dest, bytes).map_err(|e| format!("Could not save {}: {e}", dest.display()))?;
    Ok(dest.display().to_string())
}

/// Whether the Microsoft Store has an update ready for this copy; null for copies that did not come from the Store.
#[tauri::command]
async fn store_update() -> Out<Option<bool>> {
    #[cfg(windows)]
    return tauri::async_runtime::spawn_blocking(|| match ms_store::copy() {
        true => ms_store::available().map(Some).map_err(|e| e.message()),
        false => Ok(None),
    }).await.map_err(|e| e.to_string())?;
    #[cfg(not(windows))]
    Ok(None)
}

const SETUP: &str = if cfg!(target_arch = "aarch64") { "Wavenum-windows-arm64-setup.exe" } else { "Wavenum-windows-x64-setup.exe" };

/// Downloads and installs an update without leaving the app. A copy from the Microsoft Store is updated through the
/// Store's own service. Otherwise the release's installer is downloaded to the temp folder and started with only a
/// progress bar; Wavenum closes so that it can be replaced, and the installer opens the new version.
#[tauri::command]
async fn install_update(window: tauri::WebviewWindow, version: String) -> Out<()> {
    #[cfg(windows)]
    if ms_store::copy() {
        let hwnd = window.hwnd().map_err(|e| e.to_string())?.0 as isize;
        return tauri::async_runtime::spawn_blocking(move || ms_store::install(hwnd, |f| { let _ = window.run_on_main_thread(f); })).await.map_err(|e| e.to_string())?;
    }
    if version.is_empty() || !version.chars().all(|c| c.is_ascii_digit() || c == '.') {
        return Err("Unexpected version number".into());
    }
    if !cfg!(windows) {
        // the installer is for Windows only; elsewhere the release page has the packages
        return open_url(format!("https://github.com/kishangeo/Wavenum/releases/tag/v{version}")).await;
    }
    let url = format!("https://github.com/kishangeo/Wavenum/releases/download/v{version}/{SETUP}");
    let dir = std::env::temp_dir().join("wavenum-update");
    let dest = dir.join(format!("Wavenum-{version}-setup.exe"));
    let path = dest.clone();
    tauri::async_runtime::spawn_blocking(move || -> Out<()> {
        std::fs::create_dir_all(&dir).map_err(|e| e.to_string())?;
        let part = dest.with_extension("part");
        // curl.exe ships with Windows 10 and 11; written under a temporary name so a broken download never looks complete
        let mut c = std::process::Command::new("curl.exe");
        c.args(["-fsSL", "--retry", "2", "-o"]).arg(&part).arg(&url);
        #[cfg(windows)]
        { use std::os::windows::process::CommandExt; c.creation_flags(0x0800_0000); } // no console window
        let out = c.output().map_err(|e| format!("Could not start the download: {e}"))?;
        if !out.status.success() || std::fs::metadata(&part).map(|m| m.len() < 1_000_000).unwrap_or(true) {
            let _ = std::fs::remove_file(&part);
            return Err("Could not download the update. Check your internet connection and try again.".into());
        }
        std::fs::rename(&part, &dest).map_err(|e| e.to_string())
    }).await.map_err(|e| e.to_string())??;
    // /P: progress bar only, /R: open Wavenum when done, /UPDATE: keep settings and shortcuts
    std::process::Command::new(&path).args(["/P", "/R", "/UPDATE"]).spawn().map_err(|e| format!("Could not start the installer: {e}"))?;
    window.app_handle().exit(0);
    Ok(())
}

/// External links (website, release notes, manual) open in the system browser; only http(s) is allowed.
#[tauri::command]
async fn open_url(url: String) -> Out<()> {
    if !(url.starts_with("https://") || url.starts_with("http://")) {
        return Err("Only web links can be opened".into());
    }
    #[cfg(windows)]
    let r = std::process::Command::new("rundll32").args(["url.dll,FileProtocolHandler", &url]).spawn();
    #[cfg(target_os = "macos")]
    let r = std::process::Command::new("open").arg(&url).spawn();
    #[cfg(all(unix, not(target_os = "macos")))]
    let r = std::process::Command::new("xdg-open").arg(&url).spawn();
    r.map(|_| ()).map_err(|e| format!("Could not open {url}: {e}"))
}

#[derive(Deserialize)]
struct ProcessReq {
    x: Vec<f64>,
    y: Vec<f64>,
    steps: Vec<processing::Step>,
}

#[tauri::command]
async fn process(req: ProcessReq) -> Out<processing::Processed> {
    processing::run_pipeline(&req.x, &req.y, &req.steps)
}

#[derive(Deserialize)]
struct FindReq {
    x: Vec<f64>,
    y: Vec<f64>,
    #[serde(default = "d_prom")]
    prominence: f64,
    #[serde(default)]
    height: f64,
    #[serde(default = "d_dist")]
    distance: f64,
}
fn d_prom() -> f64 {
    0.05
}
fn d_dist() -> f64 {
    10.0
}

#[tauri::command]
async fn peaks_find(req: FindReq) -> Out<Vec<peaks::PeakOut>> {
    if req.x.len() != req.y.len() || req.x.len() < 3 {
        return Err("Need at least three points".into());
    }
    let (x, y) = wavenum_core::util::sort_xy(&req.x, &req.y);
    Ok(peaks::find(&x, &y, req.prominence, req.height, req.distance))
}

#[derive(Deserialize)]
struct FitReq {
    x: Vec<f64>,
    y: Vec<f64>,
    centers: Vec<f64>,
    #[serde(default = "d_profile")]
    profile: String,
    xmin: Option<f64>,
    xmax: Option<f64>,
}
fn d_profile() -> String {
    "lorentzian".into()
}

#[tauri::command]
async fn peaks_fit(req: FitReq) -> Out<peaks::FitOut> {
    peaks::fit(&req.x, &req.y, &req.centers, &req.profile, req.xmin, req.xmax)
}

#[derive(Deserialize)]
struct McReq {
    #[serde(flatten)]
    fit: FitReq,
    #[serde(default = "d_runs")]
    runs: usize,
    #[serde(default = "d_shift")]
    max_shift: f64,
    #[serde(default = "d_seed")]
    seed: u64,
}
fn d_runs() -> usize { 100 }
fn d_shift() -> f64 { 5.0 }
fn d_seed() -> u64 { 1 }

#[tauri::command]
async fn peaks_mc(req: McReq) -> Out<peaks::McOut> {
    if !(2..=1000).contains(&req.runs) {
        return Err("Runs must be between 2 and 1000".into());
    }
    let f = req.fit;
    peaks::mc_fit(&f.x, &f.y, &f.centers, &f.profile, f.xmin, f.xmax, req.runs, req.max_shift, req.seed)
}

#[tauri::command]
async fn config() -> Out<serde_json::Value> {
    Ok(serde_json::json!({ "read_only": false, "desktop": true }))
}

#[tauri::command]
async fn libraries(state: State<'_, AppState>) -> Out<Vec<wavenum_core::library::LibInfo>> {
    Ok(state.store.list())
}

#[tauri::command]
async fn stats(state: State<'_, AppState>) -> Out<serde_json::Value> {
    Ok(state.store.stats())
}

#[derive(Deserialize)]
struct SearchReq {
    q: String,
    technique: String,
}

#[tauri::command]
async fn libraries_search(state: State<'_, AppState>, req: SearchReq) -> Out<Vec<serde_json::Value>> {
    Ok(state.store.search(&req.q, &req.technique, 60))
}

#[derive(Deserialize)]
struct EntryReq {
    lib: String,
    k: usize,
}

#[tauri::command]
async fn libraries_entry(state: State<'_, AppState>, req: EntryReq) -> Out<serde_json::Value> {
    state.store.entry(&req.lib, req.k)
}

#[derive(Deserialize)]
struct ImportReq {
    folder: String,
    #[serde(default = "d_tech")]
    technique: String,
    title: Option<String>,
}
fn d_tech() -> String {
    "raman".into()
}

#[tauri::command]
async fn libraries_import(state: State<'_, AppState>, req: ImportReq) -> Out<serde_json::Value> {
    state.store.import_folder(&req.folder, &req.technique, req.title.as_deref())
}

#[tauri::command]
async fn libraries_folder(state: State<'_, AppState>) -> Out<String> {
    Ok(state.user_dir.display().to_string())
}

/// Download the open databases into the app's data folder and build the full libraries there.
#[tauri::command]
async fn libraries_build(state: State<'_, AppState>) -> Out<wavenum_core::builder::Status> {
    let p = state.build.clone();
    {
        let mut s = p.lock().unwrap();
        if s.running {
            return Err("A build is already running".into());
        }
        *s = wavenum_core::builder::Status { running: true, step: "Starting".into(), total: 1, ..Default::default() };
    }
    let lib = state.user_dir.clone();
    let raw = lib.parent().map(|d| d.join("raw")).unwrap_or_else(|| lib.join("raw"));
    std::thread::spawn(move || {
        let r = wavenum_core::builder::run_all(&raw, &lib, &p);
        let mut s = p.lock().unwrap();
        if let Err(e) = r {
            s.error = Some(format!("{}: {e}", s.step));
        }
        s.running = false;
    });
    Ok(state.build.lock().unwrap().clone())
}

/// Bundled example files (samples/examples), for learning the app.
#[tauri::command]
async fn examples(app: tauri::AppHandle) -> Out<serde_json::Value> {
    let p = app.path().resource_dir().map_err(|e| e.to_string())?.join("examples").join("examples.json");
    let text = std::fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))?;
    serde_json::from_str(&text).map_err(|e| e.to_string())
}

#[derive(Deserialize)]
struct ExampleReq {
    name: String,
}

#[tauri::command]
async fn example_file(app: tauri::AppHandle, req: ExampleReq) -> Out<tauri::ipc::Response> {
    if req.name.contains(['/', '\\']) || req.name.contains("..") {
        return Err("invalid example name".into());
    }
    let p = app.path().resource_dir().map_err(|e| e.to_string())?.join("examples").join(&req.name);
    std::fs::read(&p).map(tauri::ipc::Response::new).map_err(|_| "No such example file".into())
}

#[tauri::command]
async fn libraries_build_status(state: State<'_, AppState>) -> Out<wavenum_core::builder::Status> {
    Ok(state.build.lock().unwrap().clone())
}

#[derive(Deserialize)]
struct MatchReq {
    x: Vec<f64>,
    y: Vec<f64>,
    technique: String,
    libraries: Vec<String>,
    #[serde(default = "d_tol")]
    tolerance: f64,
    #[serde(default = "d_w")]
    weights: Vec<f64>,
    #[serde(default)]
    mixture: bool,
    peaks: Option<Vec<[f64; 2]>>,
    #[serde(default = "d_wl")]
    wavelength: f64,
    #[serde(default = "d_n")]
    n: usize,
    #[serde(default)]
    auto_baseline: bool,
    elements: Option<Vec<String>>,
}
fn d_tol() -> f64 {
    8.0
}
fn d_w() -> Vec<f64> {
    vec![0.4, 0.2, 0.4]
}
fn d_wl() -> f64 {
    matching::CU_KA
}
fn d_n() -> usize {
    10
}

#[tauri::command]
async fn match_spectrum(state: State<'_, AppState>, req: MatchReq) -> Out<matching::MatchResult> {
    matching::run(&state.store, &matching::Query {
        x: &req.x, y: &req.y, technique: &req.technique, libraries: &req.libraries, tolerance: req.tolerance,
        weights: &req.weights, mixture: req.mixture, peaks: req.peaks.as_deref(), wavelength: req.wavelength,
        n: req.n, auto_baseline: req.auto_baseline, elements: req.elements.as_deref().unwrap_or(&[]),
    })
}

#[derive(Deserialize)]
struct PcaReq {
    spectra: Vec<analysis::Xy>,
    #[serde(default)]
    clusters: usize,
    #[serde(default = "d_norm")]
    norm: String,
}
fn d_norm() -> String {
    "snv".into()
}

#[tauri::command]
async fn pca(req: PcaReq) -> Out<analysis::PcaOut> {
    analysis::pca(&req.spectra, req.clusters, &req.norm)
}

fn main() {
    tauri::Builder::default()
        .setup(|app| {
            let _ = std::fs::remove_dir_all(std::env::temp_dir().join("wavenum-update")); // the installer of the last update
            // libraries: those bundled with the installer, then the user's own folder (imports land there)
            let bundled = app.path().resource_dir()?.join("library");
            let user = app.path().app_data_dir()?.join("library");
            std::fs::create_dir_all(&user)?;
            app.manage(AppState { store: Store::new(vec![bundled, user.clone()]), user_dir: user, build: Default::default() });
            // the default window is larger than some laptop screens: fit it, or its edges (on a Mac the close button) are off-screen
            if let Some(w) = app.get_webview_window("main") {
                if let (Ok(Some(m)), Ok(size), Ok(at)) = (w.current_monitor(), w.outer_size(), w.outer_position()) {
                    let area = m.work_area();
                    // macOS shrinks a large window by itself but leaves it where the larger one was centred, partly off-screen
                    if size.width > area.size.width || size.height > area.size.height || at.x < area.position.x || at.y < area.position.y {
                        let bar = (40.0 * m.scale_factor()) as u32; // title bar; the true height is not known before the window is drawn
                        let _ = w.set_size(tauri::PhysicalSize::new(size.width.min(area.size.width), size.height.min(area.size.height.saturating_sub(bar))));
                        let _ = w.set_position(area.position);
                    }
                }
            }
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            parse, process, peaks_find, peaks_fit, peaks_mc, libraries, stats, libraries_search, libraries_entry,
            libraries_import, libraries_folder, libraries_build, libraries_build_status, match_spectrum, pca, examples, example_file, config, map_wdf, save_file, open_url, store_update, install_update
        ])
        .run(tauri::generate_context!())
        .expect("error while running Wavenum");
}
