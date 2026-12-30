//! Parity with the Python backend: compares this crate's outputs with those recorded by
//! tests/make_parity_fixture.py. Library and sample-file checks are skipped if the data is absent.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

use serde_json::Value;
use std::path::PathBuf;
use wavenum_core::{analysis, formats, library, matching, peaks, processing};

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).parent().unwrap().to_path_buf()
}

fn fixture() -> Value {
    let p = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/parity.json");
    serde_json::from_str(&std::fs::read_to_string(p).expect("run make_parity_fixture.py first")).unwrap()
}

fn vecf(v: &Value) -> Vec<f64> {
    v.as_array().unwrap().iter().map(|a| a.as_f64().unwrap_or(f64::NAN)).collect()
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-12)
}

#[test]
fn file_formats() {
    let f = fixture();
    for (name, want) in f["formats"].as_object().unwrap() {
        let p = root().join("samples/formats").join(name);
        let Ok(raw) = std::fs::read(&p) else { eprintln!("skip {name}: sample missing"); continue };
        let t = formats::parse_file(name, &raw).unwrap_or_else(|e| panic!("{name}: {e}"));
        let (x, y) = (&t.data[0], t.data.last().unwrap());
        let n = x.len() as u64;
        let ymean = y.iter().sum::<f64>() / y.len() as f64;
        let xmin = x.iter().cloned().fold(f64::INFINITY, f64::min);
        let xmax = x.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let ymin = y.iter().cloned().fold(f64::INFINITY, f64::min);
        let ymax = y.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        eprintln!("{name:32} n={n} (py {}) x {xmin:.2}..{xmax:.2} y {ymin:.4}..{ymax:.4}", want["n"]);
        assert_eq!(n, want["n"].as_u64().unwrap(), "{name}: point count");
        for (got, key) in [(xmin, "xmin"), (xmax, "xmax"), (ymin, "ymin"), (ymax, "ymax"), (ymean, "ymean")] {
            assert!(rel(got, want[key].as_f64().unwrap()) < 1e-5, "{name}: {key} {got} vs {}", want[key]);
        }
    }
}

#[test]
fn pipeline_steps() {
    let f = fixture();
    let x = vecf(&f["pipeline_input"]["x"]);
    let y = vecf(&f["pipeline_input"]["y"]);
    // allowed max |difference| as a fraction of the Python output range
    let tol = |k: &str| match k {
        "airpls" => 1e-2,
        "poly" => 5e-3,
        _ => 1e-6,
    };
    for (k, want) in f["pipeline"].as_object().unwrap() {
        let steps: Vec<processing::Step> = serde_json::from_value(f["pipeline_steps"][k].clone()).unwrap();
        let got = processing::run_pipeline(&x, &y, &steps).unwrap().y;
        let want = vecf(want);
        assert_eq!(got.len(), want.len(), "{k}: length");
        let (lo, hi) = want.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(*v), h.max(*v)));
        let worst = got.iter().zip(&want).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max) / (hi - lo);
        eprintln!("pipeline {k:10} max diff {worst:.2e} of range");
        assert!(worst < tol(k), "{k}: {worst:e}");
    }
}

#[test]
fn peak_find_and_fit() {
    let f = fixture();
    let x = vecf(&f["peaks_input"]["x"]);
    let y = vecf(&f["peaks_input"]["y"]);
    let got = peaks::find(&x, &y, 0.05, 0.0, 5.0);
    let want = f["find"].as_array().unwrap();
    assert_eq!(got.len(), want.len(), "peak count");
    for (g, w) in got.iter().zip(want) {
        assert_eq!(g.x, w["x"].as_f64().unwrap());
        assert!(rel(g.fwhm, w["fwhm"].as_f64().unwrap()) < 1e-9, "fwhm {} vs {}", g.fwhm, w["fwhm"]);
    }
    for (prof, want) in f["fit"].as_object().unwrap() {
        let r = peaks::fit(&x, &y, &[400.0, 464.0, 480.0, 620.0], prof, None, None).unwrap();
        for (g, w) in r.table.iter().zip(want.as_array().unwrap()) {
            let (c, fw, a) = (w["center"].as_f64().unwrap(), w["fwhm"].as_f64().unwrap(), w["area"].as_f64().unwrap());
            eprintln!("fit {prof:10} c {:.3}/{c:.3} fwhm {:.3}/{fw:.3} area {:.1}/{a:.1} r2 {:.5}/{:.5}", g.center, g.fwhm, g.area, g.r2, w["r2"].as_f64().unwrap());
            assert!((g.center - c).abs() < 0.05 && rel(g.fwhm, fw) < 0.01 && rel(g.area, a) < 0.01, "{prof}");
            assert!((g.r2 - w["r2"].as_f64().unwrap()).abs() < 1e-3);
            let e = g.err.as_ref().unwrap();
            for (q, v) in [("center", e.center), ("height", e.height), ("fwhm", e.fwhm), ("area", e.area)] {
                assert!(rel(v.unwrap(), w["err"][q].as_f64().unwrap()) < 0.02, "{prof} standard error of {q}: {v:?} vs {}", w["err"][q]);
            }
        }
    }
}

fn store() -> Option<library::Store> {
    let d = root().join("databases/library");
    d.join("rod_raman.json").exists().then(|| library::Store::new(vec![d]))
}

#[test]
fn library_peaks_match() {
    let (Some(s), f) = (store(), fixture()) else { eprintln!("skip: no libraries"); return };
    // Ties (equal heights or prominences, common in 8-bit library rows) are broken differently by
    // NumPy's unstable argsort, so the check is on overall agreement rather than identical lists.
    let (mut same, mut total, mut rows_identical, mut rows) = (0, 0, 0, 0);
    for (lid, entries) in f["top_peaks"].as_object().unwrap() {
        let Ok(l) = s.load(lid) else { continue };
        let m = l.matrix.as_ref().unwrap();
        for (k, want) in entries.as_object().unwrap() {
            let got = library::top_peaks(m.row(k.parse().unwrap()), &l.meta.technique, 15);
            let want: Vec<[f64; 2]> = serde_json::from_value(want.clone()).unwrap();
            assert_eq!(got.len(), want.len(), "{lid} row {k}");
            let c = got.iter().filter(|g| want.contains(g)).count();
            same += c;
            total += want.len();
            rows += 1;
            rows_identical += (c == want.len()) as usize;
        }
    }
    let frac = same as f64 / total as f64;
    eprintln!("top peaks: {rows_identical}/{rows} rows identical, {:.1}% of peaks identical", 100.0 * frac);
    assert!(frac > 0.97, "only {:.1}% of library peaks agree", 100.0 * frac);
}

#[test]
fn library_matching() {
    let (Some(s), f) = (store(), fixture()) else { eprintln!("skip: no libraries"); return };
    let libs: Vec<String> = serde_json::from_value(f["libraries"].clone()).unwrap();
    for (name, case) in f["match"].as_object().unwrap() {
        let q = &case["query"];
        // a fresh copy of the repository has only the open libraries: scores are comparable when all of a technique are there
        if libs.iter().any(|l| f["library_technique"][l] == q["technique"] && s.load(l).is_err()) {
            eprintln!("skip {name}: not every {} library is installed", q["technique"]);
            continue;
        }
        let (x, y) = (vecf(&q["x"]), vecf(&q["y"]));
        let w = vecf(&q["weights"]);
        let elements: Vec<String> = q["elements"].as_array().map_or(Vec::new(), |a| a.iter().map(|v| v.as_str().unwrap().to_string()).collect());
        let r = matching::run(&s, &matching::Query {
            x: &x, y: &y, technique: q["technique"].as_str().unwrap(), libraries: &libs, tolerance: q["tol"].as_f64().unwrap(),
            weights: &w, mixture: q["mixture"].as_bool().unwrap(), peaks: None, wavelength: q["wavelength"].as_f64().unwrap_or(matching::CU_KA), n: 10,
            auto_baseline: q["auto_baseline"].as_bool().unwrap(), elements: &elements,
        }).unwrap();
        let want = case["top"].as_array().unwrap();
        let got: Vec<(&str, f64)> = r.matches.iter().take(5).map(|m| (m.name.as_str(), m.score)).collect();
        eprintln!("match {name:12} rust {:?}", got.iter().map(|g| format!("{} {:.1}", g.0, g.1)).collect::<Vec<_>>());
        eprintln!("{:19}python {:?}", "", want.iter().map(|w| format!("{} {:.1}", w["name"].as_str().unwrap(), w["score"].as_f64().unwrap())).collect::<Vec<_>>());
        assert_eq!(got[0].0, want[0]["name"].as_str().unwrap(), "{name}: top match");
        assert!((got[0].1 - want[0]["score"].as_f64().unwrap()).abs() < 1.0, "{name}: top score");
        let common = got.iter().filter(|g| want.iter().any(|w| w["name"].as_str().unwrap() == g.0)).count();
        assert!(common >= 4, "{name}: only {common} of the top 5 agree");
        let drawn = r.sample.as_ref().map(|s| (s.y.len() as f64, s.y.iter().sum::<f64>()));
        assert_eq!(drawn.is_some(), case["sample"].is_array(), "{name}: drawn spectrum");
        if let Some((n, sum)) = drawn {
            let want = case["sample"][1].as_f64().unwrap();
            // one point more or less where the spectrum ends on a grid point
            assert!((n - case["sample"][0].as_f64().unwrap()).abs() <= 1.0 && (sum - want).abs() < 0.02 * want, "{name}: drawn spectrum {sum} / {want}");
        }
        if let Some(wm) = case["mixture"].as_object() {
            let m = r.mixture.as_ref().expect("mixture expected");
            let names: Vec<&str> = m.components.iter().map(|c| c.name.as_str()).collect();
            eprintln!("{:19}mixture rust {names:?} likely {} / python {:?} likely {}", "", m.likely, wm["names"], wm["likely"]);
            assert_eq!(m.likely, wm["likely"].as_bool().unwrap(), "{name}: mixture flag");
            let want_names: Vec<&str> = wm["names"].as_array().unwrap().iter().map(|v| v.as_str().unwrap()).collect();
            assert_eq!(names, want_names, "{name}: mixture phases");
            for (c, w) in m.components.iter().zip(wm["weights"].as_array().unwrap()) {
                assert_eq!(c.weight.is_some(), w.is_number(), "{name}: weight of {}", c.name);
                assert!((c.weight.unwrap_or(0.0) - w.as_f64().unwrap_or(0.0)).abs() < 0.002, "{name}: weight of {} {:?} {w}", c.name, c.weight);
            }
            assert_eq!(m.x.len(), wm["n"].as_u64().unwrap() as usize, "{name}: axis of the fit");
            for (k, c) in m.components.iter().enumerate() {
                let area = wm["areas"][k].as_f64().unwrap();
                assert!((c.shift - wm["shifts"][k].as_f64().unwrap()).abs() < 1e-3, "{name}: shift of {}", c.name);
                assert!(c.y.len() == m.x.len() && (c.y.iter().sum::<f64>() - area).abs() < 0.02 * area, "{name}: curve of {}", c.name);
            }
        }
    }
}

#[test]
fn pca_parity() {
    let f = fixture();
    let sp: Vec<analysis::Xy> = serde_json::from_value(f["pca"]["spectra"].clone()).unwrap();
    let r = analysis::pca(&sp, 2, "snv").unwrap();
    let want = vecf(&f["pca"]["explained"]);
    for (g, w) in r.explained.iter().zip(&want) {
        assert!((g - w).abs() < 1e-6, "explained {g} vs {w}");
    }
    let wc: Vec<usize> = serde_json::from_value(f["pca"]["clusters"].clone()).unwrap();
    let gc = r.clusters.unwrap();
    let same = |a: &[usize]| (0..a.len()).flat_map(|i| (0..a.len()).map(move |j| (i, j))).map(|(i, j)| a[i] == a[j]).collect::<Vec<_>>();
    assert_eq!(same(&gc), same(&wc), "cluster partition");
    eprintln!("pca explained {:?}", r.explained);
}

#[test]
fn cif_xrd_matches_pymatgen() {
    use std::collections::HashMap;
    use wavenum_core::crystal;
    let Some(s) = store() else { eprintln!("skip: no libraries"); return };
    let dir = root().join("databases/raw/cod_amcsd");
    if !dir.exists() {
        eprintln!("skip: no COD files");
        return;
    }
    let l = s.load("cod_minerals_xrd").unwrap();
    let by_id: HashMap<&str, &library::Entry> = l.meta.entries.iter().map(|e| (e.info[4..].split(',').next().unwrap(), e)).collect();
    let (mut n, mut same_top, mut good, mut sys_same, mut sys_n, mut failed) = (0, 0, 0, 0, 0, Vec::new());
    let mut ids: Vec<&&str> = by_id.keys().collect();
    ids.sort();
    for id in ids.iter().step_by(25) {
        let want = by_id[**id];
        let text = std::fs::read_to_string(dir.join(format!("{id}.cif"))).unwrap();
        let got = match crystal::crystal_from_cif(&text).and_then(|c| {
            let p = crystal::xrd_pattern(&c, 1.54184, 4.0, 90.0)?;
            Ok((c.system.clone(), crystal::top_xrd_peaks(&p, 40)))
        }) {
            Ok(v) => v,
            Err(e) => { failed.push(format!("{id}: {e}")); continue; }
        };
        n += 1;
        let top = |v: &[[f64; 2]]| v.iter().cloned().fold([0.0, 0.0], |b, p| if p[1] > b[1] { p } else { b });
        same_top += ((top(&got.1)[0] - top(&want.peaks)[0]).abs() < 0.01) as usize;
        // a peak agrees if the other list has one within 0.01 degrees and 1 intensity unit
        let hit = want.peaks.iter().filter(|w| got.1.iter().any(|g| (g[0] - w[0]).abs() < 0.01 && (g[1] - w[1]).abs() <= 1.0)).count();
        good += (hit as f64 >= 0.9 * want.peaks.len() as f64) as usize;
        if !want.system.is_empty() {
            sys_n += 1;
            sys_same += (got.0 == want.system) as usize;
        }
    }
    eprintln!("CIF->XRD: {n} structures; same strongest peak {same_top}; >=90% of peaks agree {good}; crystal system {sys_same}/{sys_n}; failed {}", failed.len());
    for f in failed.iter().take(5) { eprintln!("  failed {f}"); }
    assert!(good as f64 >= 0.95 * n as f64 && same_top as f64 >= 0.97 * n as f64);
}

/// Builds every library from databases/raw with the Rust builder (no download) and compares entry counts
/// with the Python-built libraries. Slow: run with `cargo test --release -- --ignored build_matches`.
#[test]
#[ignore]
fn build_matches_python() {
    use wavenum_core::builder;
    let raw = root().join("databases/raw");
    let Some(py) = store() else { return };
    let out = std::env::temp_dir().join("wavenum_build_test");
    std::fs::remove_dir_all(&out).ok();
    let st = library::Store::new(vec![out.clone()]);
    let p = builder::Progress::default();
    let t = std::time::Instant::now();
    builder::build_starter(&st, &out).unwrap();
    builder::build_starter_ftir(&st, &out).unwrap();
    builder::build_cod(&raw, &out, &p).unwrap();
    builder::build_sgd(&st, &raw, &out, &p).unwrap();
    builder::build_rod(&st, &raw, &out, &p).unwrap();
    builder::build_community(&st, &root().join("databases/community/minerals.json"), &out).unwrap();
    eprintln!("built in {:.0} s; log {:?}", t.elapsed().as_secs_f64(), p.lock().unwrap().log);
    for info in py.list() {
        let ours = st.load(&info.id).map(|l| l.meta.entries.len()).unwrap_or(0);
        eprintln!("{:28} python {:6}  rust {:6}", info.id, info.n, ours);
        let tol = if info.id == "cod_minerals_xrd" { 0.02 } else { 0.0 };
        assert!((ours as f64 - info.n as f64).abs() <= tol * info.n as f64, "{}", info.id);
    }
}

#[test]
fn example_files() {
    let f = fixture();
    let Some(ex) = f["examples"].as_object() else { return };
    let mut bad = Vec::new();
    for (name, want) in ex {
        let raw = std::fs::read(root().join("samples/examples").join(name)).unwrap();
        let t = match formats::parse_file(name, &raw) {
            Ok(t) => t,
            Err(e) => { bad.push(format!("{name}: {e}")); continue; }
        };
        let cols: Vec<String> = serde_json::from_value(want["columns"].clone()).unwrap();
        let n = t.data[0].len() as u64;
        let xmin = t.data[0].iter().cloned().fold(f64::INFINITY, f64::min);
        let xmax = t.data[0].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let ymax: Vec<f64> = t.data[1..].iter().map(|c| c.iter().cloned().fold(f64::NEG_INFINITY, f64::max)).collect();
        let ysum: Vec<f64> = t.data[1..].iter().map(|c| c.iter().sum()).collect();
        let ok = t.columns == cols && n == want["n"].as_u64().unwrap() && rel(xmin, want["xmin"].as_f64().unwrap()) < 1e-9
            && rel(xmax, want["xmax"].as_f64().unwrap()) < 1e-9
            && ymax.iter().zip(want["ymax"].as_array().unwrap()).all(|(a, b)| rel(*a, b.as_f64().unwrap()) < 1e-6)
            && ysum.iter().zip(want["ysum"].as_array().unwrap()).all(|(a, b)| rel(*a, b.as_f64().unwrap()) < 1e-6);
        eprintln!("example {name:30} {} cols {:?} n={n} x {xmin}..{xmax}", if ok { "same" } else { "DIFFERENT" }, t.columns);
        if !ok {
            bad.push(format!("{name}: rust {:?} n={n} x {xmin}..{xmax} ymax {ymax:?}; python {want}", t.columns));
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// Real Renishaw files (samples/formats/wdf, not distributed): the Rust single-spectrum and map readers must
/// agree with the Python ones (renishawWiRE).
#[test]
fn wdf_files() {
    use wavenum_core::maps;
    let dir = root().join("samples/formats/wdf/spectra_files");
    let fx = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/wdf.json");
    let (Ok(_), Ok(text)) = (std::fs::read_dir(&dir), std::fs::read_to_string(&fx)) else { eprintln!("skip: no WDF samples"); return };
    let want: Value = serde_json::from_str(&text).unwrap();
    for (name, w) in want.as_object().unwrap() {
        let raw = std::fs::read(dir.join(name)).unwrap();
        let t = formats::parse_file(name, &raw).unwrap();
        let ysum: f64 = t.data[1].iter().sum();
        let ws = &w["single"];
        assert_eq!(t.data[0].len() as u64, ws["n"].as_u64().unwrap(), "{name} single n");
        assert!(rel(ysum, ws["ysum"].as_f64().unwrap()) < 1e-6 || (ysum == 0.0 && ws["ysum"].as_f64().unwrap() == 0.0), "{name} single values {ysum} vs {}", ws["ysum"]);
        let b = maps::wdf_map(name, &raw).unwrap();
        let hl = u32::from_le_bytes(b[0..4].try_into().unwrap()) as usize;
        let h: Value = serde_json::from_slice(&b[4..4 + hl]).unwrap();
        let off = 4 + hl + (4 - (4 + hl) % 4) % 4;
        let sum: f64 = b[off..].chunks(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).sum();
        let wm = &w["map"];
        let pxs: f64 = h["px"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).sum();
        let pys: f64 = h["py"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).sum();
        eprintln!("wdf {name:16} count {} npts {} sum {sum:.1}", h["count"], h["axis"].as_array().unwrap().len());
        assert_eq!(h["count"], wm["count"], "{name} count");
        assert_eq!(h["axis"].as_array().unwrap().len() as u64, wm["npts"].as_u64().unwrap(), "{name} npts");
        assert!(rel(sum, wm["sum"].as_f64().unwrap()) < 1e-6, "{name} spectra sum {sum} vs {}", wm["sum"]);
        assert!((pxs - wm["px"][2].as_f64().unwrap()).abs() < 1e-6 * pxs.abs().max(1.0), "{name} x positions");
        assert!((pys - wm["py"][2].as_f64().unwrap()).abs() < 1e-6 * pys.abs().max(1.0), "{name} y positions");
    }
}

#[test]
fn community_pack() {
    // the Rust builder must give the same libraries as build_library.py `community`
    let dir = std::env::temp_dir().join("wavenum_community_test");
    let _ = std::fs::remove_dir_all(&dir);
    let store = wavenum_core::library::Store::new(vec![dir.clone()]);
    let n = wavenum_core::builder::build_community(&store, &root().join("databases/community/minerals.json"), &dir).unwrap();
    let mut total = 0;
    for id in ["community_raman", "community_ftir", "community_xrd"] {
        let p = root().join(format!("databases/library/{id}.json"));
        if !p.exists() {
            assert!(!dir.join(format!("{id}.json")).exists(), "{id} built by Rust only");
            continue;
        }
        let py: Value = serde_json::from_str(&std::fs::read_to_string(p).unwrap()).unwrap();
        let rs: Value = serde_json::from_str(&std::fs::read_to_string(dir.join(format!("{id}.json"))).unwrap()).unwrap();
        let (a, b) = (py["entries"].as_array().unwrap(), rs["entries"].as_array().unwrap());
        assert_eq!(a.len(), b.len(), "{id}");
        total += a.len();
        for (a, b) in a.iter().zip(b) {
            assert_eq!(a["name"], b["name"]);
            assert_eq!(a["info"], b["info"]);
            assert_eq!(a["peaks"], b["peaks"], "{id} {}", a["name"]);
        }
    }
    assert_eq!(n, total);
}
