<p align="center">
  <img src="frontend/public/logo.svg" alt="Wavenum logo" width="96" height="96">
</p>

<h1 align="center">Wavenum</h1>

<p align="center">
  Local-first Raman, FTIR and XRD processing, peak analysis and mineral identification.<br>
  Created by <a href="https://kishangeo.github.io/">Kishan Tiwari</a><br><br>
  <a href="https://doi.org/10.5281/zenodo.24421170"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24421170.svg" alt="DOI 10.5281/zenodo.24421170"></a><br><br>
  <a href="https://apps.microsoft.com/detail/9MW3K9068R9X?mode=direct"><img src="https://get.microsoft.com/images/en-us%20dark.svg" alt="Get Wavenum from the Microsoft Store" width="200"></a>
</p>

---

<p align="center">
  <img src="docs/screenshot.jpg" alt="Wavenum identifying a quartz Raman spectrum: processing pipeline on the left, mirror plot of sample against the quartz reference in the centre, ranked library matches on the right" width="100%">
  <br><em>A quartz Raman spectrum after despiking and baseline correction, identified against the libraries (mirror plot: sample above, reference below).</em>
</p>

Wavenum is a browser-based spectroscopy workbench with a small Python backend. It runs entirely on
your own computer: spectra are never uploaded anywhere. It was built for identifying minerals in
meteorites and rocks, and also works for pigments, polymers and other materials covered by the
bundled reference libraries.

## Features

**Data in and out**
- Drag-and-drop loading of text tables (`.txt .csv .xy .dat …`, delimiter and header detection, column picker),
  Excel, JCAMP-DX, Thermo SPC, Nicolet SPA, Bruker OPUS, Agilent ASP, PANalytical XRDML, Rigaku RAS,
  Bruker UXD, Renishaw WDF and CIF (loaded as a computed powder pattern). See [File formats](#file-formats).
- Plot digitizer: click a curve in a PNG, JPG, TIFF or PDF page and it is followed into a spectrum, past
  peak labels, grid lines and stacked neighbours; figures without numbers on the y axis work too.
- Example files for learning: **Open an example file…** in the sidebar loads Raman, FTIR, XRD and reflectance examples
  in each common format (CSV, RRUFF text, Excel, JCAMP-DX, `.xy`, XRDML, CIF) plus figures for the digitizer
  (`samples/examples`).
- Export processed data (`.csv`/`.txt`), peak tables, PCA scores, and publication figures as PNG, JPG,
  TIFF, EPS, SVG or PDF (vector) at 150–1200 DPI, with the size in mm (journal column presets), font,
  labels, ticks and legend. The DPI is written into PNG, JPG and TIFF files.
- **Curve selector:** choose which curves are shown (each spectrum, baseline, fit, components, residual,
  reference, peak markers); the plot and the exported figure follow the selection.
- Save and reopen a whole workspace as a `.wavenum.json` session.

**Processing** — a non-destructive pipeline per spectrum: every step can be toggled, reordered, undone,
saved as a JSON preset and batch-applied to all spectra.
- Crop, cosmic-ray despiking (narrow spikes that stand on flat ground, so narrow real peaks are kept), baseline (ALS, airPLS, iterative polynomial, rubberband,
  with baseline overlay), Savitzky–Golay or moving-average smoothing, normalization (min–max, vector,
  area, SNV), derivatives, unit conversion (transmittance ↔ absorbance, nm → Raman shift), resampling,
  x-axis calibration shift.
- Overlay or stacked views; average spectra; scaled spectral subtraction.

**Peaks**
- Automatic peak finding (prominence, height, distance) plus click-to-add/remove.
- Gaussian, Lorentzian and Voigt fitting with components, residuals and a table of centre, height,
  FWHM, area (with standard errors) and R²; XRD d-spacings; one CSV for all visible spectra.
- Choice of the profile and the number of peaks by the Bayesian information criterion.
- **Monte Carlo deconvolution** (after SpecXY, Gies et al. 2024): the fit is repeated up to 1,000 times from
  random starting positions, widths and heights, with each peak limited to a maximum shift. It reports mean ± sd
  of position, FWHM, area and height over the runs within a chosen R² of the best, a histogram per peak and
  parameter, and a CSV of every run, so you can see how well each parameter is constrained.
- **Olivine composition** from the ~820/850 cm⁻¹ doublet (Kuebler et al. 2006).
- **Carbonaceous-matter thermometry** from fitted D and G bands (Beyssac et al. 2002; Kouketsu et al. 2014;
  Busemann et al. 2007), with each calibration's fitting protocol shown alongside.

**Identification**
- Library search scored by cosine similarity, Pearson correlation and shift-tolerant peak matching
  (adjustable weights and tolerance), with a mirror plot of sample against reference.
- Automatic baseline correction of the search copy, so raw spectra can be searched directly.
- Each first match comes with the share of right answers measured in tests for such a match, and with its mineral group.
- Mixture search for Raman, FTIR and XRD: up to four minerals, with alternatives for each and other combinations that fit;
  estimated weight percent for XRD, from calculated reference intensity ratios.
- Optional limits: elements in the sample (e.g. from EDS), or only minerals known from meteorites (after Rubin and Ma 2017).
- **Many spectra at once:** *Identify all* lists the best match of every open spectrum in one table, with a count per
  mineral and notes on weak matches, saved as .csv.
- **Cross-technique identification:** load Raman, FTIR, XRD and/or reflectance data of the same mineral and get one
  ranking from all of them.
- Library browser: look up any reference by mineral name or formula and overlay it.
- Import your own folders of RRUFF-style `.txt` spectra as additional libraries.

**H₂O quantification** (FTIR; after SpecXY/SpecDB, Gies et al. 2024, Eq. 9)
- Beer–Lambert water content from the integrated O–H absorbance of a spectrum or of fitted peaks:
  c = 10⁶ · M(H₂O) · f · A / (t · ρ · ε), with thickness, density and orientation factor (sum of three
  polarised spectra, isotropic, or unpolarised random grains).
- Absorption coefficients: Libowitzky & Rossman 1997 (wavenumber-dependent, any mineral), Bell et al. 1995
  (clinopyroxene, orthopyroxene, garnet), Bell et al. 2003 and Withers et al. 2012 (olivine), Johnson &
  Rossman 2003 (plagioclase), or your own ε.
- On FTIR maps the same calibration turns an integrated-absorbance map into a ppm H₂O map.

**Reflectance spectra** (VNIR, 0.35–4 µm; remote sensing and planetary missions)
- Continuum removal by the upper convex hull, shown as band depth or as the ratio; nanometres are converted to µm.
- The 1 and 2 µm bands of olivine and pyroxene: centre, depth, width, area and band area ratio, checked against published
  values for 63 ordinary chondrites (MacLennan et al. 2024); ordinary-chondrite mineralogy after Dunn et al. 2010.
- ENVI image cubes (CRISM, M³, Chandrayaan-2 IIRS, airborne) read on your own computer, with band-depth and 1/2 µm band maps; ENVI spectral
  libraries; ASD FieldSpec files.
- Identification by band depths against 4,516 mineral spectra (USGS Spectral Library 7 and RELAB), 1,902 spectra of meteorites in
  32 classes, 723 lunar samples, 242 spectra of 49 places on the Moon from orbit (M³ on Chandrayaan-1) and 31 CRISM type spectra from
  Mars orbit; optionally the hydration bands alone (1.7–2.6 µm), for clays, sulfates and carbonates in soils and rocks.

**Mössbauer spectra** (⁵⁷Fe; meteorites, Mars rovers)
- Least-squares fit of singlets, doublets and sextets with start values for the usual minerals; isomer shift, quadrupole splitting,
  hyperfine field, width and area with standard errors. Checked on 230 spectra of the rovers Spirit and Opportunity
  against the published iron fractions; 235 of them form a searchable library.

**Chemometrics** — PCA scores and loadings with optional k-means grouping.

**Maps** (Map tab, after SpecXY; Gies et al. 2024, [doi:10.1016/j.cageo.2024.105626](https://doi.org/10.1016/j.cageo.2024.105626))
- Load Raman, FTIR, XRD or reflectance maps from text (wide `X, Y, spectrum…`, long `X, Y, shift, intensity`, or the SpecXY
  matrix with the signal axis in column 1), Renishaw `.wdf` maps, line and depth scans, and element maps
  (EPMA, EDS, LA-ICP-MS value grids or images) as layers of the same area.
- Map types: intensity at a position, band area with a linear baseline, ratio and log ratio of two
  bands, band position, FWHM and a signal quality index; calibration factor and 0–1 normalisation.
- Map calculator (A + − × ÷ B), masks by value range, k-means classes of the spectra with class means
  sent to the workspace, unmixing into component spectra and their shares (non-negative matrix
  factorisation), pixel spectra, region means and line profiles, CSV export of every layer.
- An example Raman map with matching SiO₂, CaO and Fe₂O₃ element maps is in **Open an example map…**.

## User manual

The full manual is built into the app: click **Help** in the header (it can be saved as a PDF from there).
It is also on the website at [wavenum.vercel.app/app/manual.html](https://wavenum.vercel.app/app/manual.html) and in
this repository as [`frontend/public/manual.html`](frontend/public/manual.html).

The header shows the version and how much reference data Wavenum is searching for the selected technique
(spectra, distinct phase names and libraries), counted from the libraries actually installed.

## Installation

The web app runs at [wavenum.vercel.app/app](https://wavenum.vercel.app/app/), with nothing to install; the project website,
with downloads, is [wavenum.vercel.app](https://wavenum.vercel.app/).

On Windows, the simplest way is the desktop app from the
[Microsoft Store](https://apps.microsoft.com/detail/9MW3K9068R9X): it needs no Python or Node.js and works offline.
Without the Store, take the installer for [x64](https://github.com/kishangeo/Wavenum/releases/latest/download/Wavenum-windows-x64-setup.exe)
or [ARM](https://github.com/kishangeo/Wavenum/releases/latest/download/Wavenum-windows-arm64-setup.exe) PCs. The app looks for updates and installs them itself.
Its source code (a Rust core and a Tauri shell around the same interface) is in this repository too; building it is
described in [DESKTOP.md](DESKTOP.md).
To run the web version from source instead:

Requirements: Python 3.10 or newer, and Node.js 18 or newer (only to build the interface).

```bash
git clone https://github.com/kishangeo/Wavenum.git
cd Wavenum

python -m venv .venv
# Windows:      .venv\Scripts\activate
# macOS/Linux:  source .venv/bin/activate
pip install -r requirements.txt
pip install -r requirements-xrd.txt   # optional: building the COD XRD library (pymatgen); .cif files load without it

cd frontend
npm ci
npm run build
cd ..
```

## Running

```bash
python backend/main.py
```

Then open <http://127.0.0.1:8765>. On Windows, `run.bat` starts the server and opens the browser.

## Deploying to Vercel

The repository includes a `vercel.json`, so it can be imported into [Vercel](https://vercel.com) as is: the
interface is built into static files and the Python backend runs as a function (`app.py`). The hosted version
differs from running Wavenum on your own computer:

- **Spectra are sent to the server** for processing, so it is no longer local-only. Use your own computer for
  unpublished data.
- It is read-only: *Download & build full libraries* and folder *Import* are switched off, and only the
  libraries in the repository (ROD, the COD-derived XRD patterns and the Raman and FTIR starter sets) are available.

To try the same read-only mode locally, set `WAVENUM_READ_ONLY=1` before starting the server.

## Reference libraries

The repository ships with the libraries whose licences allow redistribution, so identification works
straight after installation:

| Technique | Library | Entries | Licence |
|---|---|---|---|
| Raman | Raman Open Database (ROD); 806 of its entries are RRUFF spectra, so they repeat spectra of the full RRUFF libraries below | 1,131 | CC0 |
| Raman | Starter minerals (synthetic profiles at literature peak positions) | 31 | MIT (this project) |
| Raman | [Community minerals](databases/community/README.md): recently described minerals (meteorite shock phases, El Ali phosphates and others) from published Raman peaks, source DOI per entry | 24 | MIT (this project) |
| XRD | [Community minerals](databases/community/README.md): d-spacings from published structures (kopernikite, reidite, hemleyite, elgoresyite) | 4 | MIT (this project) |
| FTIR | Starter minerals (synthetic profiles at RRUFF infrared band positions) | 38 | MIT (this project) |
| VNIR | USGS Spectral Library 7, minerals (reflectance; Kokaly et al. 2017, [doi:10.3133/ds1035](https://doi.org/10.3133/ds1035)) | 1,266 | Public domain |
| VNIR | RELAB minerals, meteorites and lunar samples (Brown University, NASA PDS) | 5,875 | Public |
| VNIR | Moon from orbit, 49 landing sites, maria and craters (Moon Mineralogy Mapper on Chandrayaan-1; Green et al. 2011, NASA PDS) | 242 | Public |
| VNIR | CRISM type spectra (Viviano-Beck et al. 2014, NASA PDS) | 31 | Public |
| Mössbauer | Mars rovers Spirit and Opportunity (Morris et al. 2006, 2008, NASA PDS) | 235 | Public |
| XRD | COD mineral structures 9000000–9017999 (AMCSD-derived), powder patterns computed for Cu Kα (1.54184 Å) | 14,343 (4,107 minerals) | CC0 |

The full set adds about 10,000 more spectra, including the RRUFF Raman and infrared collections. These
are not redistributed here. Click **Mineral ID → Download & build full libraries** in the app, or run
(about 450 MB; files already downloaded are reused). Running it again updates the libraries: new Raman Open
Database entries and the latest [community minerals pack](databases/community/README.md) are fetched.

```bash
python backend/download_databases.py
python backend/build_library.py
```

| Technique | Library | Entries |
|---|---|---|
| Raman | RRUFF Raman (excellent quality) | 5,185 |
| Raman | RRUFF Raman | 3,087 |
| Raman | CHSOS pigments, UCL pigments, SLoPP/SLoPP-E microplastics, carbohydrates, pharmaceutical excipients | 613 |
| FTIR | RRUFF infrared | 882 |
| FTIR | Kimmel Center, Primpke microplastics, SWGDRUG, PSLC polymers, Archaeometrielabor | 1,546 |

These come from the [Spectragryph database collection](https://www.effemm2.de/spectragryph/down_databases.html)
(RRUFF as a 2017 snapshot), read with a reverse-engineered `.sgdr` reader (`backend/sgd.py`).
Newer RRUFF data can be added with *Mineral ID → Import* pointing at an unzipped RRUFF folder.

Please cite the original data owners when you publish matches: RRUFF (Lafuente et al. 2015),
ROD (El Mendili et al. 2019), COD (Gražulis et al. 2009), AMCSD (Downs & Hall-Wallace 2003), and the
owners listed on the Spectragryph page for the other collections.

## File formats

| Format | Extensions | Tested |
|---|---|---|
| Delimited text, RRUFF text | `.txt .csv .xy .xye .dat .asc .dpt .prn` | yes |
| Excel | `.xlsx` | yes |
| JCAMP-DX | `.jdx .dx .jcm .jcamp` | yes, real file |
| Thermo / Galactic SPC | `.spc` (new and old format) | yes, real files |
| Nicolet OMNIC | `.spa` | yes, real file |
| Bruker OPUS | `.0 .1 …` | yes, real file |
| Agilent | `.asp` | yes, real file |
| PerkinElmer | `.sp` | yes, real file |
| Crystal structure | `.cif` | yes |
| PANalytical | `.xrdml` | synthetic input only |
| Rigaku | `.rasx` | yes, real files |
| Rigaku | `.ras` | synthetic input only |
| Bruker / Siemens | `.raw` (versions 1.01 and 4), `.brml` (scans, not two-dimensional frames), `.uxd` | yes, real files |
| Philips PC-APD | `.rd` | yes, real files (version 3; version 5 with synthetic input) |
| GSAS | `.gss .gsa .fxye` and others with a BANK line (constant wavelength) | yes, real files (STD; ESD and FXYE with synthetic input) |
| Renishaw WiRE | `.wdf` (single spectra, maps, line and depth scans) | yes, real files |
| specDB (MATLAB FTIR database) | `.mat` (v7.3); a picker lists every spectrum, spot maps as their mean | yes, real files |

Files containing several spectra load the first non-empty one in the workspace; open them in the Map tab to use all of them. Horiba, WITec and older Bruker
`.raw` files are not supported; export those to text or JCAMP-DX.
Sample files and bug reports for any format are welcome.

## Calibrations used

| Calculator | Equation | Source |
|---|---|---|
| Olivine Fo | Eqs. (1)–(3), Table 4 coefficients; ±10 Fo for the two-peak form | Kuebler, Jolliff, Wang & Haskin (2006), *GCA* 70, 6201–6222, [doi:10.1016/j.gca.2006.07.035](https://doi.org/10.1016/j.gca.2006.07.035) |
| CM temperature (R2) | T = −445·R2 + 641; 330–650 °C, ±50 °C | Beyssac et al. (2002), *J. Metamorph. Geol.* 20, 859–871, [doi:10.1046/j.1525-1314.2002.00408.x](https://doi.org/10.1046/j.1525-1314.2002.00408.x) |
| CM temperature (D1, D2 width) | T = −2.15·FWHM-D1 + 478; T = −6.78·FWHM-D2 + 535; c. 150–400 °C | Kouketsu et al. (2014), *Island Arc* 23, 33–50, [doi:10.1111/iar.12057](https://doi.org/10.1111/iar.12057) |
| Chondrite PMT | PMT = 931 − 5.10·ΓD + 0.0091·ΓD² | Busemann, Alexander & Nittler (2007), *MAPS* 42, 1387–1416, [doi:10.1111/j.1945-5100.2007.tb00581.x](https://doi.org/10.1111/j.1945-5100.2007.tb00581.x) |

Each thermometer is valid only with the fitting protocol of its paper (band model, profile, laser);
the interface summarises these next to the result.

## Known limitations

- Library spectra are stored on a 2 cm⁻¹ grid as 8-bit intensities: ample for matching, not for quantitative work.
- XRD references are ideal powder patterns with a fixed peak width (the search allows for platy grains lying flat); cells with more than
  400 atoms are skipped.
- Mixture fractions of Raman and FTIR are spectral weights, not modal abundances. The weight percent for XRD is an estimate, not a refinement.
- The digitizer assumes linear axes.
- EPS figures are embedded high-resolution images; use PDF or SVG for vector output.
- Maps are held in memory in the browser (a 100 × 100 map of 1,000-point spectra uses about 40 MB).
- Each spectrum belongs to the technique selected when it was loaded; diffractometer and CIF files go to XRD by themselves.

## Development

| Path | Contents |
|---|---|
| `backend/main.py` | FastAPI app; serves the built interface |
| `app.py`, `vercel.json` | Vercel entry point and build configuration |
| `backend/processing.py` | text parsing and the preprocessing pipeline |
| `backend/formats.py` | instrument file readers |
| `backend/peaks.py` | peak finding and fitting |
| `backend/matching.py` | library matching and mixture search |
| `backend/library.py` | library storage, search and folder import |
| `backend/analysis.py` | PCA and k-means |
| `backend/sgd.py` | Spectragryph `.sgdr` reader |
| `backend/download_databases.py`, `build_library.py` | fetch and index the reference data |
| `frontend/` | React, TypeScript, Tailwind CSS and Plotly interface |

Self-checks: `python backend/processing.py`, `peaks.py`, `formats.py` and `analysis.py` each print `ok`.
For interface work run `npm run dev` in `frontend/` (it proxies `/api` to the backend on port 8765).

## Citing Wavenum

If Wavenum helps your research, please cite it as:

> Tiwari, K. (2026). *Wavenum: local-first Raman, FTIR and XRD processing and mineral identification* (version 0.19.0).
> Zenodo. https://doi.org/10.5281/zenodo.24421170

This DOI always resolves to the latest version; each release also has its own DOI on Zenodo
(0.6.0: [10.5281/zenodo.24421171](https://doi.org/10.5281/zenodo.24421171); 0.7.1: [10.5281/zenodo.24421683](https://doi.org/10.5281/zenodo.24421683); 0.8.0: [10.5281/zenodo.24424618](https://doi.org/10.5281/zenodo.24424618); 0.8.1: [10.5281/zenodo.24433269](https://doi.org/10.5281/zenodo.24433269); 0.9.0: [10.5281/zenodo.24434188](https://doi.org/10.5281/zenodo.24434188); 0.9.1: [10.5281/zenodo.24435035](https://doi.org/10.5281/zenodo.24435035); 0.10.0: [10.5281/zenodo.24447299](https://doi.org/10.5281/zenodo.24447299); 0.10.1: [10.5281/zenodo.24464257](https://doi.org/10.5281/zenodo.24464257); 0.10.2: [10.5281/zenodo.24464511](https://doi.org/10.5281/zenodo.24464511); 0.11.0: [10.5281/zenodo.24490423](https://doi.org/10.5281/zenodo.24490423); 0.11.1: [10.5281/zenodo.24491268](https://doi.org/10.5281/zenodo.24491268); 0.12.0: [10.5281/zenodo.24523443](https://doi.org/10.5281/zenodo.24523443); 0.12.1: [10.5281/zenodo.24524183](https://doi.org/10.5281/zenodo.24524183); 0.12.2: [10.5281/zenodo.24532232](https://doi.org/10.5281/zenodo.24532232); 0.12.3: [10.5281/zenodo.24548300](https://doi.org/10.5281/zenodo.24548300); 0.12.4: [10.5281/zenodo.24552320](https://doi.org/10.5281/zenodo.24552320); 0.12.5: [10.5281/zenodo.24559723](https://doi.org/10.5281/zenodo.24559723); 0.12.6: [10.5281/zenodo.24657588](https://doi.org/10.5281/zenodo.24657588); 0.12.7: [10.5281/zenodo.24786961](https://doi.org/10.5281/zenodo.24786961); 0.13.0: [10.5281/zenodo.25009926](https://doi.org/10.5281/zenodo.25009926); 0.13.1: [10.5281/zenodo.25036922](https://doi.org/10.5281/zenodo.25036922); 0.13.2: [10.5281/zenodo.25145077](https://doi.org/10.5281/zenodo.25145077); 0.13.3: [10.5281/zenodo.25369215](https://doi.org/10.5281/zenodo.25369215); 0.13.4: [10.5281/zenodo.25377043](https://doi.org/10.5281/zenodo.25377043); 0.13.5: [10.5281/zenodo.25514014](https://doi.org/10.5281/zenodo.25514014); 0.14.0: [10.5281/zenodo.25552001](https://doi.org/10.5281/zenodo.25552001); 0.15.0: [10.5281/zenodo.25592231](https://doi.org/10.5281/zenodo.25592231); 0.15.1: [10.5281/zenodo.25595636](https://doi.org/10.5281/zenodo.25595636); 0.16.0: [10.5281/zenodo.25636842](https://doi.org/10.5281/zenodo.25636842); 0.17.0: [10.5281/zenodo.25763443](https://doi.org/10.5281/zenodo.25763443); 0.18.0: [10.5281/zenodo.25801043](https://doi.org/10.5281/zenodo.25801043); 0.18.1: [10.5281/zenodo.25823980](https://doi.org/10.5281/zenodo.25823980); 0.19.0: [10.5281/zenodo.25828321](https://doi.org/10.5281/zenodo.25828321)). [CITATION.cff](CITATION.cff) has the details.

## Licence

Code: MIT, see [LICENSE](LICENSE). Bundled reference data keep their own licences (see above).

Contact: Kishan Tiwari, kishantiwari@iitkgp.ac.in · <https://kishangeo.github.io/>
