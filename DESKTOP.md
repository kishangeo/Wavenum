# Wavenum desktop app

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

The Windows desktop app is the same interface as the web app (`frontend/`), wrapped in a Tauri window, with
all computation done in Rust instead of the Python backend:

- `wavenum-core/`: the Rust library (file readers, preprocessing, peak fitting, library matching, PCA, CIF to
  XRD pattern, `.wdf` maps, library builder).
- `frontend/src-tauri/`: the Tauri shell (`src/main.rs`), app configuration, icons and the Microsoft Store
  packaging (`msix/`).

Both are released under the MIT licence with the rest of the repository. Every change to the computation
goes into both versions: `backend/` (Python, web app) and `wavenum-core/` (Rust, desktop app).

## Installing

Install Wavenum from the [Microsoft Store](https://apps.microsoft.com/detail/9MW3K9068R9X), or download
`Wavenum-windows-x64-setup.exe` from the [Releases](https://github.com/kishangeo/Wavenum/releases) page and run it. It installs for the current user (no administrator rights) and adds a Start-menu entry.
Windows 10/11 with the Microsoft Edge WebView2 runtime is required; the installer fetches WebView2 if
it is missing.

The installers contain every reference library that the website has, so nothing has to be downloaded. When built from source without
them, the app has the libraries of this repository (ROD, COD-derived XRD patterns, reflectance and Mössbauer sets, starter set) and
**Mineral ID → Download & build full libraries** downloads the open databases (~450 MB) into
`%APPDATA%\io.github.kishangeo.wavenum\raw` and builds the others (RRUFF, ROD, COD, pigments,
polymers, ...) in Rust into `%APPDATA%\io.github.kishangeo.wavenum\library` in about a minute; folders
imported with *Mineral ID → Import* are stored there too. Renishaw `.wdf` maps are read in Rust (`wavenum-core/src/maps.rs`, checked against renishawWiRE on six real
files in `tests/parity.rs`); the rest of the Map tab runs in the interface, so it is shared with the web app.
CIF files load as computed XRD patterns
(Rust port of pymatgen's CifParser + XRDCalculator, identical peaks for 99.9% of 14,342 COD minerals).

Parity with the web app: `cargo test --release -p wavenum-core -- --include-ignored` (needs the local
databases); regenerate references with `wavenum-core/tests/make_parity_fixture.py` after changing Python code.

## Building

Requirements: Rust (stable), Node.js 18+, and on Windows the WebView2 runtime.

```bash
cd frontend
npm ci
npx tauri build        # installer: target/release/bundle/nsis/
```

**Linux** (tested on Ubuntu 24.04): install `libwebkit2gtk-4.1-dev libgtk-3-dev librsvg2-dev libxdo-dev patchelf` and build with
`npx tauri build --bundles deb,appimage`. **macOS**: `npx tauri build --bundles app,dmg`; built and started on an Apple-silicon Mac at GitHub, not signed by Apple. The GitHub workflow
*Desktop builds* does both on demand.

The computation lives in the `wavenum-core` crate. `cargo test -p wavenum-core` runs its unit tests and a
parity test against reference outputs recorded from the Python backend
(`wavenum-core/tests/make_parity_fixture.py`).

