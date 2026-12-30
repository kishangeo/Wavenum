//! CIF reading and powder X-ray diffraction patterns.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
//!
//! Follows pymatgen's CifParser (symmetry expansion, site merging, occupancy rules) and XRDCalculator
//! (structure factors with tabulated atomic scattering factors, Lorentz-polarisation factor, peaks merged
//! within 1e-5 degrees, scaled to 100) so results match the Python version. The scattering-factor table
//! data/atomic_scattering_params.json is taken from pymatgen (MIT licence, (c) Materials Virtual Lab).

use crate::util::Res;
use num_complex::Complex64;
use std::collections::HashMap;
use std::f64::consts::PI;
use std::sync::OnceLock;

// ------------------------------------------------------------------ minimal CIF reader

#[derive(Default, Debug)]
pub struct CifBlock {
    pub name: String,
    pub items: HashMap<String, String>,
    pub loops: Vec<(Vec<String>, Vec<Vec<String>>)>,
}

impl CifBlock {
    pub fn get(&self, tag: &str) -> Option<&str> {
        self.items.get(&tag.to_lowercase()).map(|s| s.as_str())
    }
    /// Column of a looped tag (or a single value as a one-element column).
    pub fn column(&self, tag: &str) -> Option<Vec<String>> {
        let t = tag.to_lowercase();
        for (tags, rows) in &self.loops {
            if let Some(i) = tags.iter().position(|x| *x == t) {
                return Some(rows.iter().map(|r| r.get(i).cloned().unwrap_or_default()).collect());
            }
        }
        self.get(&t).map(|v| vec![v.to_string()])
    }
}

fn tokenize(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut lines = text.lines().peekable();
    while let Some(line) = lines.next() {
        if let Some(first) = line.strip_prefix(';') {
            // semicolon text field up to a line starting with ';'
            let mut s = first.to_string();
            for l in lines.by_ref() {
                if l.starts_with(';') {
                    break;
                }
                s.push('\n');
                s.push_str(l);
            }
            out.push(s.trim().to_string());
            continue;
        }
        let c: Vec<char> = line.chars().collect();
        let mut i = 0;
        while i < c.len() {
            if c[i].is_whitespace() {
                i += 1;
                continue;
            }
            if c[i] == '#' {
                break;
            }
            if c[i] == '\'' || c[i] == '"' {
                let q = c[i];
                let mut j = i + 1;
                // a quote closes only when followed by whitespace or end of line
                while j < c.len() && !(c[j] == q && (j + 1 == c.len() || c[j + 1].is_whitespace())) {
                    j += 1;
                }
                out.push(c[i + 1..j.min(c.len())].iter().collect());
                i = j + 1;
                continue;
            }
            let mut j = i;
            while j < c.len() && !c[j].is_whitespace() {
                j += 1;
            }
            out.push(c[i..j].iter().collect());
            i = j;
        }
    }
    out
}

/// Parse the first data block of a CIF.
pub fn parse_cif(text: &str) -> Res<CifBlock> {
    let tok = tokenize(text);
    let mut b = CifBlock::default();
    let mut i = 0;
    let mut started = false;
    while i < tok.len() {
        let t = &tok[i];
        let lower = t.to_lowercase();
        if lower.starts_with("data_") {
            if started {
                break;
            }
            started = true;
            b.name = t[5..].to_string();
            i += 1;
        } else if lower == "loop_" {
            i += 1;
            let mut tags = Vec::new();
            while i < tok.len() && tok[i].starts_with('_') {
                tags.push(tok[i].to_lowercase());
                i += 1;
            }
            let mut vals = Vec::new();
            while i < tok.len() && !tok[i].starts_with('_') {
                let l = tok[i].to_lowercase();
                if l == "loop_" || l.starts_with("data_") {
                    break;
                }
                vals.push(tok[i].clone());
                i += 1;
            }
            if !tags.is_empty() {
                let rows = vals.chunks(tags.len()).filter(|r| r.len() == tags.len()).map(|r| r.to_vec()).collect();
                b.loops.push((tags, rows));
            }
        } else if t.starts_with('_') {
            let v = tok.get(i + 1).cloned().unwrap_or_default();
            b.items.insert(lower, v);
            i += 2;
        } else {
            i += 1;
        }
    }
    if !started && b.items.is_empty() {
        return Err("Not a CIF file".into());
    }
    Ok(b)
}

/// CIF number: strips the standard uncertainty, e.g. "5.4309(2)" -> 5.4309. "?" and "." are not numbers.
pub fn cif_num(s: &str) -> Option<f64> {
    let s = s.split('(').next().unwrap_or("").trim();
    if s.is_empty() || s == "?" || s == "." {
        return None;
    }
    s.parse().ok()
}

// ------------------------------------------------------------------ elements and scattering factors

const ELEMENTS: [&str; 118] = [
    "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr",
    "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag",
    "Cd", "In", "Sn", "Sb", "Te", "I", "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm",
    "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",
    "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Nh", "Fl",
    "Mc", "Lv", "Ts", "Og",
];

fn atomic_number(sym: &str) -> Option<u32> {
    match sym {
        "D" | "T" => Some(1),
        _ => ELEMENTS.iter().position(|e| *e == sym).map(|i| i as u32 + 1),
    }
}

fn is_element(sym: &str) -> bool {
    atomic_number(sym).is_some()
}

fn scattering() -> &'static HashMap<String, Vec<[f64; 2]>> {
    static T: OnceLock<HashMap<String, Vec<[f64; 2]>>> = OnceLock::new();
    T.get_or_init(|| serde_json::from_str(include_str!("data/atomic_scattering_params.json")).expect("scattering table"))
}

fn title(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        Some(f) => f.to_uppercase().chain(c.flat_map(|x| x.to_lowercase())).collect(),
        None => String::new(),
    }
}

/// pymatgen CifParser._parse_symbol
fn parse_symbol(sym: &str) -> Option<String> {
    for (k, v) in [("Hw", "H"), ("Ow", "O"), ("Wat", "O"), ("wat", "O"), ("OH2", ""), ("OH", ""), ("NO3", "N")] {
        if sym.starts_with(k) {
            return Some(v.to_string());
        }
    }
    let two: String = sym.chars().take(2).collect();
    if two.chars().count() == 2 && is_element(&title(&two)) {
        return Some(title(&two));
    }
    let one: String = sym.chars().take(1).collect::<String>().to_uppercase();
    if is_element(&one) {
        return Some(one);
    }
    let w: String = sym.trim_start_matches('w').chars().take_while(|c| c.is_ascii_alphabetic()).collect();
    if w.chars().next().map(|c| c.is_ascii_uppercase()).unwrap_or(false) {
        return Some(w);
    }
    None
}

fn implicit_h(sym: &str) -> f64 {
    if sym.starts_with("Wat") || sym.starts_with("wat") {
        2.0
    } else if sym.starts_with("O-H") {
        1.0
    } else {
        0.0
    }
}

// ------------------------------------------------------------------ symmetry operations

type Affine = ([[f64; 3]; 3], [f64; 3]);

/// Parse an operation such as "-x+1/2, y, -z+1/2" (also "x-y", "1/2+x", "0.5+x").
fn parse_op(s: &str) -> Option<Affine> {
    let s: String = s.chars().filter(|c| !c.is_whitespace() && *c != '\'').collect::<String>().to_lowercase();
    let parts: Vec<&str> = s.split(',').collect();
    if parts.len() != 3 {
        return None;
    }
    let mut rot = [[0.0; 3]; 3];
    let mut tr = [0.0; 3];
    for (r, p) in parts.iter().enumerate() {
        let mut sign = 1.0;
        let mut num = String::new();
        let chars: Vec<char> = p.chars().collect();
        let mut i = 0;
        let flush = |num: &mut String, sign: f64, tr: &mut [f64; 3]| -> Option<()> {
            if !num.is_empty() {
                let v = if let Some((a, b)) = num.split_once('/') { a.parse::<f64>().ok()? / b.parse::<f64>().ok()? } else { num.parse::<f64>().ok()? };
                tr[r] += sign * v;
                num.clear();
            }
            Some(())
        };
        while i < chars.len() {
            let c = chars[i];
            match c {
                '+' | '-' => {
                    flush(&mut num, sign, &mut tr)?;
                    sign = if c == '-' { -1.0 } else { 1.0 };
                }
                'x' | 'y' | 'z' => {
                    let col = (c as u8 - b'x') as usize;
                    let coef = if num.is_empty() { 1.0 } else { let v = num.parse::<f64>().ok()?; num.clear(); v };
                    rot[r][col] += sign * coef;
                    sign = 1.0;
                }
                '*' => {}
                _ => num.push(c),
            }
            i += 1;
        }
        flush(&mut num, sign, &mut tr)?;
    }
    Some((rot, tr))
}

fn apply(op: &Affine, p: &[f64; 3]) -> [f64; 3] {
    let (r, t) = op;
    [0, 1, 2].map(|i| r[i][0] * p[0] + r[i][1] * p[1] + r[i][2] * p[2] + t[i])
}

fn pbc_match(a: &[f64; 3], b: &[f64; 3], tol: f64) -> bool {
    (0..3).all(|i| {
        let d = a[i] - b[i];
        (d - d.round()).abs() < tol
    })
}

// ------------------------------------------------------------------ structure

#[derive(Debug, Clone)]
pub struct Site {
    pub frac: [f64; 3],
    pub species: Vec<(String, f64)>,
}

#[derive(Debug, Clone)]
pub struct Crystal {
    pub mineral: String,
    pub formula: String,
    pub system: String,
    pub cell: [f64; 6],
    pub sites: Vec<Site>,
}

const SITE_TOL: f64 = 1e-4;

fn system_from_number(n: u32) -> &'static str {
    match n {
        1..=2 => "triclinic",
        3..=15 => "monoclinic",
        16..=74 => "orthorhombic",
        75..=142 => "tetragonal",
        143..=167 => "trigonal",
        168..=194 => "hexagonal",
        195..=230 => "cubic",
        _ => "",
    }
}

pub fn crystal_from_cif(text: &str) -> Res<Crystal> {
    let b = parse_cif(text)?;
    let g = |t: &str| b.get(t).and_then(cif_num);
    let cell = [g("_cell_length_a"), g("_cell_length_b"), g("_cell_length_c"), g("_cell_angle_alpha"), g("_cell_angle_beta"), g("_cell_angle_gamma")];
    if cell.iter().any(|v| v.is_none()) {
        return Err("Cannot determine lattice: missing or incomplete _cell_length/_cell_angle data".into());
    }
    let cell = cell.map(|v| v.unwrap());
    // symmetry operations
    let mut ops: Vec<Affine> = Vec::new();
    for tag in ["_symmetry_equiv_pos_as_xyz", "_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz_", "_space_group_symop_operation_xyz_"] {
        if let Some(col) = b.column(tag) {
            ops = col.iter().filter_map(|s| parse_op(s)).collect();
            if !ops.is_empty() {
                break;
            }
        }
    }
    if ops.is_empty() {
        ops.push(([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], [0.0; 3]));
    }
    let labels = b.column("_atom_site_label").ok_or("CIF has no atom sites")?;
    let types = b.column("_atom_site_type_symbol");
    let occ = b.column("_atom_site_occupancy");
    let (fx, fy, fz) = (b.column("_atom_site_fract_x"), b.column("_atom_site_fract_y"), b.column("_atom_site_fract_z"));
    let (fx, fy, fz) = match (fx, fy, fz) {
        (Some(a), Some(c), Some(d)) => (a, c, d),
        _ => return Err("CIF has no fractional coordinates".into()),
    };
    // asymmetric unit: coordinate -> composition, merging symmetry-equivalent entries
    let mut asym: Vec<([f64; 3], Vec<(String, f64)>)> = Vec::new();
    for (i, label) in labels.iter().enumerate() {
        let raw = types.as_ref().and_then(|t| t.get(i)).filter(|s| !s.is_empty() && *s != "?" && *s != ".").cloned().unwrap_or_else(|| label.clone());
        let Some(sym) = parse_symbol(&raw) else { continue };
        if sym.is_empty() {
            continue;
        }
        let o = occ.as_ref().and_then(|c| c.get(i)).and_then(|s| cif_num(s)).unwrap_or(1.0);
        if o <= 0.0 {
            continue; // pymatgen check_occu: unoccupied sites are skipped
        }
        let coord = match (fx.get(i).and_then(|s| cif_num(s)), fy.get(i).and_then(|s| cif_num(s)), fz.get(i).and_then(|s| cif_num(s))) {
            (Some(a), Some(c), Some(d)) => [a, c, d],
            _ => return Err(format!("Site {label} has no numeric coordinates")),
        };
        let mut comp = vec![(sym, o.max(1e-8))];
        let h = implicit_h(&raw);
        if h > 0.0 {
            comp.push(("H".into(), h));
        }
        // first symmetry operation that maps this coordinate onto an existing site wins
        let mut matched = None;
        'ops: for op in &ops {
            let img = apply(op, &coord);
            for (k, (c, _)) in asym.iter().enumerate() {
                if pbc_match(&img, c, SITE_TOL) {
                    matched = Some(k);
                    break 'ops;
                }
            }
        }
        match matched {
            Some(k) => {
                for (s, v) in comp {
                    match asym[k].1.iter_mut().find(|e| e.0 == s) {
                        Some(e) => e.1 += v,
                        None => asym[k].1.push((s, v)),
                    }
                }
            }
            None => asym.push((coord, comp)),
        }
    }
    // O with implicit hydrogens scatters as O (the hydrogens are not placed)
    for (_, comp) in asym.iter_mut() {
        if comp.len() == 2 && comp.iter().any(|e| e.0 == "O") && comp.iter().any(|e| e.0 == "H") {
            comp.retain(|e| e.0 == "O");
        }
    }
    // expand each group of identical compositions, deduplicating images greedily
    let key = |c: &Vec<(String, f64)>| { let mut v: Vec<String> = c.iter().map(|(s, o)| format!("{s}:{o:.10}")).collect(); v.sort(); v.join(",") };
    let mut groups: Vec<(String, Vec<(String, f64)>, Vec<[f64; 3]>)> = Vec::new();
    for (c, comp) in &asym {
        let k = key(comp);
        match groups.iter_mut().find(|g| g.0 == k) {
            Some(g) => g.2.push(*c),
            None => groups.push((k, comp.clone(), vec![*c])),
        }
    }
    let mut sites = Vec::new();
    for (_, comp, coords) in groups {
        let total: f64 = comp.iter().map(|e| e.1).sum();
        let species: Vec<(String, f64)> = if total > 1.0 { comp.iter().map(|(s, o)| (s.clone(), o / total)).collect() } else { comp.clone() };
        let mut kept: Vec<[f64; 3]> = Vec::new();
        for c in coords {
            for op in &ops {
                let mut img = apply(op, &c);
                img.iter_mut().for_each(|v| *v -= v.floor());
                if !kept.iter().any(|k| pbc_match(&img, k, SITE_TOL)) {
                    kept.push(img);
                }
            }
        }
        sites.extend(kept.into_iter().map(|f| Site { frac: f, species: species.clone() }));
    }
    if sites.is_empty() {
        return Err("CIF structure has no sites".into());
    }
    let unq = |s: Option<&str>| s.map(|v| v.trim_matches(['\'', '"']).trim().to_string()).unwrap_or_default();
    let mut system = unq(b.get("_space_group_crystal_system").or(b.get("_symmetry_cell_setting"))).to_lowercase();
    if system.is_empty() || system == "?" {
        let n = b.get("_space_group_it_number").or(b.get("_symmetry_int_tables_number")).and_then(cif_num).unwrap_or(0.0);
        system = system_from_number(n as u32).to_string();
    }
    if system == "rhombohedral" {
        system = "trigonal".into();
    }
    let clean = |s: String| s.split_whitespace().collect::<Vec<_>>().join(" ");
    Ok(Crystal { mineral: clean(unq(b.get("_chemical_name_mineral"))), formula: clean(unq(b.get("_chemical_formula_sum"))), system, cell, sites })
}

// ------------------------------------------------------------------ powder pattern

fn lattice_matrix(c: &[f64; 6]) -> [[f64; 3]; 3] {
    let (a, b, cc) = (c[0], c[1], c[2]);
    let (al, be, ga) = (c[3].to_radians(), c[4].to_radians(), c[5].to_radians());
    let val = ((al.cos() * be.cos() - ga.cos()) / (al.sin() * be.sin())).clamp(-1.0, 1.0);
    let gs = val.acos();
    [[a * be.sin(), 0.0, a * be.cos()], [-b * al.sin() * gs.cos(), b * al.sin() * gs.sin(), b * al.cos()], [0.0, 0.0, cc]]
}

fn inv3(m: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    let c = |r: usize, s: usize| {
        let (r1, r2) = ((r + 1) % 3, (r + 2) % 3);
        let (s1, s2) = ((s + 1) % 3, (s + 2) % 3);
        m[r1][s1] * m[r2][s2] - m[r1][s2] * m[r2][s1]
    };
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = c(j, i) / det;
        }
    }
    out
}

/// Powder pattern [(two_theta, intensity scaled to 100)], sorted by angle, like pymatgen's XRDCalculator.
pub fn xrd_pattern(cr: &Crystal, wavelength: f64, tt_min: f64, tt_max: f64) -> Res<Vec<(f64, f64)>> {
    Ok(xrd_pattern_abs(cr, wavelength, tt_min, tt_max)?.0)
}

/// Corundum's strongest line (COD 9007498) for one cell, over the volume and mass of the cell: the unit of `rir`.
const CORUNDUM: f64 = 5.585;

/// Element -> atomic mass (u) and the anomalous scattering f', f'' for Cu Ka (Henke et al. 1993, from the periodictable package).
fn elements() -> &'static HashMap<String, [f64; 3]> {
    static T: std::sync::OnceLock<HashMap<String, [f64; 3]>> = std::sync::OnceLock::new();
    T.get_or_init(|| serde_json::from_str(include_str!("data/elements.json")).expect("element table"))
}

/// Reference intensity ratio I/Ic: the strongest line of a mineral against that of corundum in a 1:1 mixture by weight,
/// from the structure alone (Hubbard & Snyder 1988). `strongest` is the second result of `xrd_pattern_abs` for Cu Ka.
pub fn rir(cr: &Crystal, strongest: f64) -> Option<f64> {
    let m = lattice_matrix(&cr.cell);
    let cross = [m[1][1] * m[2][2] - m[1][2] * m[2][1], m[1][2] * m[2][0] - m[1][0] * m[2][2], m[1][0] * m[2][1] - m[1][1] * m[2][0]];
    let volume = (m[0][0] * cross[0] + m[0][1] * cross[1] + m[0][2] * cross[2]).abs();
    let mass: f64 = cr.sites.iter().flat_map(|s| &s.species).map(|(sym, o)| o * elements().get(sym).map_or(f64::NAN, |e| e[0])).sum();
    let r = strongest / (volume * mass) / CORUNDUM;
    (r.is_finite() && r > 0.0).then_some(r)
}

/// Also the intensity of the strongest line for one unit cell, before scaling and with anomalous scattering (Cu Ka).
pub fn xrd_pattern_abs(cr: &Crystal, wavelength: f64, tt_min: f64, tt_max: f64) -> Res<(Vec<(f64, f64)>, f64)> {
    let table = scattering();
    let m = lattice_matrix(&cr.cell);
    let inv = inv3(&m);
    // crystallographic reciprocal lattice: rows of inv(M)^T
    let rl = [0, 1, 2].map(|i| [inv[0][i], inv[1][i], inv[2][i]]);
    let (min_r, max_r) = ((tt_min / 2.0).to_radians().sin() * 2.0 / wavelength, (tt_max / 2.0).to_radians().sin() * 2.0 / wavelength);
    let len = |v: &[f64; 3]| (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    let nmax = [0, 1, 2].map(|i| (max_r * len(&m[i])).floor() as i64 + 1);
    // species groups
    struct Grp<'a> {
        z: f64,
        anomalous: [f64; 2],
        coeff: &'a [[f64; 2]],
        sites: Vec<([f64; 3], f64)>,
    }
    let mut groups: Vec<(String, Grp)> = Vec::new();
    for s in &cr.sites {
        for (sym, o) in &s.species {
            let coeff = table.get(sym.as_str()).ok_or_else(|| format!("Unable to calculate XRD pattern as there is no scattering coefficients for {sym}."))?;
            let z = atomic_number(sym).unwrap_or(0) as f64;
            match groups.iter_mut().find(|g| g.0 == *sym) {
                Some(g) => g.1.sites.push((s.frac, *o)),
                None => groups.push((sym.clone(), Grp { z, anomalous: elements().get(sym).map_or([0.0; 2], |e| [e[1], e[2]]), coeff, sites: vec![(s.frac, *o)] })),
            }
        }
    }
    let mut refl: Vec<(f64, [i64; 3])> = Vec::new();
    for h in -nmax[0]..=nmax[0] {
        for k in -nmax[1]..=nmax[1] {
            for l in -nmax[2]..=nmax[2] {
                if !(h > 0 || (h == 0 && k > 0) || (h == 0 && k == 0 && l > 0)) {
                    continue; // Friedel pairs counted once (x2 below)
                }
                let gv = [0, 1, 2].map(|j| h as f64 * rl[0][j] + k as f64 * rl[1][j] + l as f64 * rl[2][j]);
                let gl = len(&gv);
                if gl <= max_r + 1e-8 && gl >= min_r {
                    refl.push((gl, [h, k, l]));
                }
            }
        }
    }
    refl.sort_by(|a, b| a.0.total_cmp(&b.0).then((-a.1[0], -a.1[1], -a.1[2]).cmp(&(-b.1[0], -b.1[1], -b.1[2]))));
    let mut peaks: Vec<(i64, f64, f64, f64)> = Vec::new(); // (bin, intensity, two_theta, intensity with anomalous scattering)
    let mut index: HashMap<i64, usize> = HashMap::new();
    for (gl, hkl) in refl {
        let theta = (wavelength * gl / 2.0).clamp(-1.0, 1.0).asin();
        let s2 = (gl / 2.0) * (gl / 2.0);
        let (mut f, mut a, mut b) = (Complex64::ZERO, Complex64::ZERO, Complex64::ZERO); // a, b: from f0 + f' and from f''
        for (_, g) in &groups {
            let fs = g.z - 41.78214 * s2 * g.coeff.iter().map(|c| c[0] * (-c[1] * s2).exp()).sum::<f64>();
            let mut ph = Complex64::new(0.0, 0.0);
            for (r, o) in &g.sites {
                let gr = hkl[0] as f64 * r[0] + hkl[1] as f64 * r[1] + hkl[2] as f64 * r[2];
                ph += Complex64::from_polar(*o, 2.0 * PI * gr);
            }
            f += fs * ph;
            a += (fs + g.anomalous[0]) * ph;
            b += g.anomalous[1] * ph;
        }
        let i_hkl = f.norm_sqr();
        let lorentz = (1.0 + (2.0 * theta).cos().powi(2)) / (theta.sin().powi(2) * theta.cos());
        let inten = 2.0 * i_hkl * lorentz;
        let full = 2.0 * (a.norm_sqr() + b.norm_sqr()) * lorentz; // mean of the Friedel pair
        let tt = (2.0 * theta).to_degrees();
        let bin = (tt / 1e-5).round() as i64;
        match index.get(&bin) {
            Some(&p) => { peaks[p].1 += inten; peaks[p].3 += full }
            None => {
                index.insert(bin, peaks.len());
                peaks.push((bin, inten, tt, full));
            }
        }
    }
    if peaks.is_empty() {
        return Ok((vec![], 0.0));
    }
    peaks.sort_by_key(|p| p.0);
    let (mx, full) = peaks.iter().fold((0.0, 0.0), |m, p| if p.1 > m.0 { (p.1, p.3) } else { m });
    if mx <= 0.0 {
        return Ok((vec![], 0.0));
    }
    Ok((peaks.into_iter().filter(|p| p.1 / mx * 100.0 > 1e-3).map(|p| (p.2, p.1 / mx * 100.0)).collect(), full))
}

/// The strongest `n` peaks (intensity >= 1) as [[two_theta, I], ...] sorted by angle, rounded as in the
/// Python library builder.
pub fn top_xrd_peaks(pattern: &[(f64, f64)], n: usize) -> Vec<[f64; 2]> {
    let mut order: Vec<usize> = (0..pattern.len()).collect();
    order.sort_by(|&a, &b| pattern[a].1.total_cmp(&pattern[b].1));
    order.reverse();
    let mut out: Vec<[f64; 2]> = order.into_iter().take(n).filter(|&i| pattern[i].1 >= 1.0)
        .map(|i| [(pattern[i].0 * 1000.0).round() / 1000.0, (pattern[i].1 * 10.0).round() / 10.0]).collect();
    out.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    out
}

/// A CIF file as a continuous Cu K-alpha profile, like the Python version's CIF loader.
pub fn cif_profile(text: &str) -> Res<(Vec<f64>, Vec<f64>)> {
    let cr = crystal_from_cif(text)?;
    let pat = xrd_pattern(&cr, crate::matching::CU_KA, 4.0, 90.0)?;
    let x = crate::util::arange(4.0, 90.0, 0.02);
    let y = x.iter().map(|&xi| pat.iter().map(|(c, i)| i * (-0.5 * ((xi - c) / 0.06).powi(2)).exp()).sum()).collect();
    Ok((x, y))
}

#[cfg(test)]
mod tests {
    use super::*;
    const NACL: &str = "data_halite\n_chemical_name_mineral Halite\n_cell_length_a 5.6402(3)\n_cell_length_b 5.6402\n_cell_length_c 5.6402\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n_symmetry_Int_Tables_number 225\nloop_\n_symmetry_equiv_pos_as_xyz\nx,y,z\nx,1/2+y,1/2+z\n1/2+x,y,1/2+z\n1/2+x,1/2+y,z\nloop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\nNa 0 0 0\nCl 0.5 0.5 0.5\n";

    #[test]
    fn halite_pattern() {
        let c = crystal_from_cif(NACL).unwrap();
        assert_eq!(c.sites.len(), 8);
        assert_eq!(c.system, "cubic");
        let p = xrd_pattern(&c, 1.5406, 4.0, 90.0).unwrap();
        // strongest NaCl reflection is (200) at 31.7 degrees, (111) is weak at 27.4
        let best = p.iter().cloned().fold((0.0, 0.0), |b, q| if q.1 > b.1 { q } else { b });
        assert!((best.0 - 31.70).abs() < 0.02, "{best:?}");
        assert!(p.iter().any(|q| (q.0 - 27.36).abs() < 0.03 && q.1 < 20.0));
        let strongest = xrd_pattern_abs(&c, crate::matching::CU_KA, 4.0, 90.0).unwrap().1;
        assert!((rir(&c, strongest).unwrap() - 4.70).abs() < 0.05);
    }

    #[test]
    fn symmetry_operation_parsing() {
        let (r, t) = parse_op("-x+1/2, y-x, 0.25+z").unwrap();
        assert_eq!(r, [[-1.0, 0.0, 0.0], [-1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        assert_eq!(t, [0.5, 0.0, 0.25]);
    }
}
