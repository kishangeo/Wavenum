//! Spectrum file parsing: text tables, Excel, and instrument / exchange formats.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
//!
//! Text tables (.txt .csv .xy .dat ... and RRUFF text), Excel (.xlsx .xls .ods), JCAMP-DX (.jdx .dx .jcm),
//! Galactic/Thermo SPC, Nicolet OMNIC SPA, Bruker OPUS (.0 .1 ...), PerkinElmer SP, Renishaw WiRE WDF, Agilent ASP,
//! PANalytical XRDML, Rigaku RAS and RASX, Bruker/Siemens UXD, RAW and BRML, Philips PC-APD RD, GSAS (known by its BANK line), specDB MATLAB projects (.mat) and CIF (computed powder pattern). Files holding several
//! spectra yield the first.

use crate::util::Res;
use serde::Serialize;
use std::collections::HashMap;

#[derive(Serialize, Debug, Clone)]
pub struct Table {
    pub columns: Vec<String>,
    pub data: Vec<Vec<f64>>, // one vector per column
    /// Files holding many spectra on different x grids (specDB) fill this instead of columns / data.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub spectra: Vec<Named>,
    /// What the file holds that was not opened (further sheets or spectra).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
    /// X-ray wavelength (K-alpha 1, in angstrom) noted in a diffractometer file.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wavelength: Option<f64>,
}

fn first_of(mut t: Table, n: usize, more: &str) -> Table {
    if n > 1 {
        t.note = Some(format!("This file holds {n} spectra; the first one was opened.{more}"));
    }
    t
}

#[derive(Serialize, Debug, Clone)]
pub struct Named {
    pub name: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

fn xy(x: Vec<f64>, y: Vec<f64>, xn: &str, yn: &str) -> Res<Table> {
    let (mut xs, mut ys) = (Vec::new(), Vec::new());
    for (a, b) in x.into_iter().zip(y) {
        if a.is_finite() && b.is_finite() {
            xs.push(a);
            ys.push(b);
        }
    }
    if xs.len() < 3 {
        return Err("No usable data points in file".into());
    }
    Ok(Table { columns: vec![xn.into(), yn.into()], data: vec![xs, ys], spectra: vec![], note: None, wavelength: None })
}

fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    if n < 2 {
        return vec![a; n];
    }
    (0..n).map(|i| a + (b - a) * i as f64 / (n - 1) as f64).collect()
}

// ------------------------------------------------------------------ text and Excel tables

/// A line with commas, semicolons or tabs is split on those only, so header names may contain spaces
/// ("quartz x") and empty cells stay in place (""); other lines are split on whitespace.
fn tokens(line: &str) -> Vec<String> {
    let line = line.trim_matches([' ', '\r', '\n']);
    if !line.contains([',', ';', '\t']) {
        return line.split_whitespace().map(String::from).collect();
    }
    // "100,5 1,2": decimal commas, columns separated by spaces
    let parts: Vec<&str> = line.split_whitespace().collect();
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let decimal = |t: &str| {
        let t = t.strip_prefix(['-', '+']).unwrap_or(t);
        match t.split_once(',') {
            Some((a, b)) => digits(a) && digits(b),
            None => digits(t),
        }
    };
    if parts.len() > 1 && parts[0].contains(',') && parts.iter().all(|t| decimal(t)) {
        return parts.iter().map(|t| t.replace(',', ".")).collect();
    }
    let cells: Vec<String> = line.split([',', ';', '\t']).map(|t| t.trim().to_string()).collect();
    // numbers separated by spaces as well ("100 1;", "100, 1 5")
    if cells.iter().any(|t| t.contains(char::is_whitespace)) {
        let mixed: Vec<String> = line.split(|c: char| c == ',' || c == ';' || c.is_whitespace()).filter(|t| !t.is_empty()).map(String::from).collect();
        if mixed.iter().all(|t| to_float(t).is_some()) {
            return mixed;
        }
    }
    cells
}

fn to_float(t: &str) -> Option<f64> {
    t.parse::<f64>().ok()
}

/// Finds the numeric block of a table, skipping metadata and header lines. Empty cells read as NaN
/// (null in JSON), so tables whose columns have different lengths (Wavenum's all-spectra export) keep
/// every value; a row with a missing value is kept, columns or rows with no value at all are dropped.
pub fn parse_table(rows: &[Vec<String>]) -> Res<Table> {
    // trailing empty cells (a trailing separator, or a short column at the end) are not columns
    let trim = |r: &Vec<String>| r.iter().rposition(|t| !t.is_empty()).map_or(0, |i| i + 1);
    let gappy: Vec<bool> = rows.iter().map(|r| r.iter().any(|t| t.is_empty())).collect();
    let num: Vec<Vec<Option<f64>>> = rows
        .iter()
        .map(|r| r[..trim(r)].iter().map(|t| if t.is_empty() { Some(f64::NAN) } else { to_float(t) }).collect())
        .collect();
    let is_num: Vec<bool> = num
        .iter()
        .map(|r| r.len() >= 2 && r.iter().all(|v| v.is_some()) && r.iter().filter(|v| !v.unwrap().is_nan()).count() >= 2)
        .collect();
    if !is_num.iter().any(|&b| b) {
        return Err("No columns of numbers found. Wavenum reads text tables (two or more columns of numbers, e.g. .csv or .txt), Excel workbooks and the instrument formats listed in the open box.".into());
    }
    // most common column count among complete numeric rows (rows with empty cells may be cut short;
    // without any complete row the widest one counts); ties: the count seen first
    let any_full = (0..rows.len()).any(|i| is_num[i] && !gappy[i]);
    let mut counts: Vec<(usize, usize)> = Vec::new();
    for (i, r) in num.iter().enumerate() {
        if is_num[i] && (!gappy[i] || !any_full) {
            match counts.iter_mut().find(|c| c.0 == r.len()) {
                Some(c) => c.1 += 1,
                None => counts.push((r.len(), 1)),
            }
        }
    }
    let ncol = if any_full {
        counts.iter().fold((0, 0), |best, &c| if c.1 > best.1 { c } else { best }).0
    } else {
        counts.iter().map(|c| c.0).max().unwrap()
    };
    // shorter rows count only when they had empty cells (a column that ended early), not stray number lines
    let keep: Vec<usize> = (0..rows.len()).filter(|&i| is_num[i] && (num[i].len() == ncol || (gappy[i] && num[i].len() < ncol))).collect();
    let header: Vec<String> = if keep[0] > 0 { let h = &rows[keep[0] - 1]; h[..trim(h)].to_vec() } else { vec![] };
    let named = header.len() == ncol;
    let names: Vec<String> = header.iter().filter(|h| !h.is_empty()).cloned().collect();
    let mut columns = if named { header } else { (1..=ncol).map(|i| format!("Column {i}")).collect() };
    let mut data = vec![Vec::with_capacity(keep.len()); ncol];
    for &i in &keep {
        let r: Vec<f64> = (0..ncol).map(|c| num[i].get(c).map_or(f64::NAN, |v| v.unwrap())).collect();
        if r.iter().any(|v| v.is_finite()) {
            for (c, v) in r.into_iter().enumerate() {
                data[c].push(if v.is_finite() { v } else { f64::NAN });
            }
        }
    }
    let used: Vec<bool> = data.iter().map(|c| c.iter().any(|v| v.is_finite())).collect();
    let mut k = used.iter();
    columns.retain(|_| *k.next().unwrap());
    let mut k = used.iter();
    data.retain(|_| *k.next().unwrap());
    if !named && names.len() == columns.len() {
        columns = names; // doubled separators in the data but not in the header
    }
    Ok(Table { columns, data, spectra: vec![], note: None, wavelength: None })
}

pub fn parse_text(text: &str) -> Res<Table> {
    let text = text.trim_start_matches('\u{feff}');
    let text = text.replace('"', "");
    // decimal commas, told from the number rows themselves: a full stop in a header line says nothing
    let any = text.lines().any(comma_row);
    let rows: Vec<Vec<String>> = text
        .lines()
        .map(|l| {
            if any && comma_row(l) {
                tokens(&l.replace(',', "."))
            } else if any && l.contains([';', '\t']) {
                let parts: Vec<&str> = l.split(',').enumerate().map(|(i, t)| if i > 0 { t.trim_start_matches(' ') } else { t }).collect();
                tokens(&parts.join(" "))
            } else {
                tokens(l)
            }
        })
        .collect();
    parse_table(&rows)
}

/// "100,5;1,0": numbers separated by ';' or tab, at least one of them with a decimal comma.
fn comma_row(l: &str) -> bool {
    let cells: Vec<&str> = l.split([';', '\t']).map(str::trim).filter(|t| !t.is_empty()).collect();
    let digits = |s: &str| !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit());
    let signless = |s: &str| s.strip_prefix(['-', '+']).unwrap_or(s).to_string();
    let number = |t: &str| {
        let t = signless(t);
        let (m, e) = t.split_once(['e', 'E']).map_or((t.as_str(), None), |(m, e)| (m, Some(e)));
        e.map_or(true, |e| digits(&signless(e))) && m.split_once(',').map_or(digits(m), |(a, b)| digits(a) && digits(b))
    };
    cells.len() > 1 && l.contains(',') && cells.iter().all(|t| number(t))
}

/// UTF-16 (with its byte-order mark, e.g. Excel's "Unicode text"), UTF-8, else Latin-1.
fn decode(raw: &[u8]) -> String {
    let wide = |f: fn([u8; 2]) -> u16| String::from_utf16_lossy(&raw[2..].chunks_exact(2).map(|c| f([c[0], c[1]])).collect::<Vec<_>>());
    match raw {
        [0xff, 0xfe, ..] => wide(u16::from_le_bytes),
        [0xfe, 0xff, ..] => wide(u16::from_be_bytes),
        _ => std::str::from_utf8(raw).map_or_else(|_| raw.iter().map(|&b| b as char).collect(), String::from),
    }
}

fn parse_excel(raw: &[u8]) -> Res<Table> {
    use calamine::{open_workbook_auto_from_rs, Reader};
    let mut wb = open_workbook_auto_from_rs(std::io::Cursor::new(raw.to_vec())).map_err(|e| format!("Could not read workbook: {e}"))?;
    // the first sheet with columns of numbers; a note says so when there are others
    let (mut found, mut first, mut err) = (Vec::new(), None, None);
    for sheet in wb.sheet_names() {
        match wb.worksheet_range(&sheet).map_err(|e| e.to_string()).and_then(|r| sheet_table(&r)) {
            Ok(t) => {
                found.push(format!("“{sheet}”"));
                first.get_or_insert(t);
            }
            Err(e) => {
                err.get_or_insert(e);
            }
        }
    }
    let mut t = first.ok_or_else(|| err.unwrap_or_else(|| "Workbook has no sheets".into()))?;
    if found.len() > 1 {
        t.note = Some(format!("Opened sheet {}. Not opened: {}", found[0], found[1..].join(", ")));
    }
    Ok(t)
}

fn sheet_table(range: &calamine::Range<calamine::Data>) -> Res<Table> {
    use calamine::Data;
    let rows: Vec<Vec<String>> = range
        .rows()
        .map(|r| {
            r.iter()
                .map(|c| match c {
                    Data::Empty => String::new(),
                    Data::Float(v) => v.to_string(),
                    Data::Int(v) => v.to_string(),
                    Data::String(s) => s.trim().to_string(),
                    Data::Bool(b) => b.to_string(),
                    other => other.to_string(),
                })
                .collect()
        })
        .collect();
    parse_table(&rows)
}

// ------------------------------------------------------------------ JCAMP-DX

fn jcamp_tokens(line: &str) -> Vec<(char, String)> {
    // returns (kind, text): kind 'a' AFFN, 's' SQZ, 'd' DIF, 'u' DUP
    let mut out: Vec<(char, String)> = Vec::new();
    let chars: Vec<char> = line.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let c = chars[i];
        let kind = match c {
            '@' | 'A'..='I' | 'a'..='i' => 's',
            '%' | 'J'..='R' | 'j'..='r' => 'd',
            'S'..='Z' | 's' => 'u',
            '0'..='9' | '.' => 'a',
            '+' | '-' => 'a',
            _ => {
                i += 1;
                continue;
            }
        };
        let mut t = String::new();
        t.push(c);
        i += 1;
        while i < chars.len() {
            let d = chars[i];
            let prev = t.chars().last().unwrap();
            let cont = d.is_ascii_digit() || d == '.' || (kind == 'a' && (d == 'E' || d == 'e'))
                || (kind == 'a' && (d == '+' || d == '-') && (prev == 'E' || prev == 'e'));
            if !cont {
                break;
            }
            t.push(d);
            i += 1;
        }
        out.push((kind, t));
    }
    out
}

fn sqz_digit(c: char) -> (f64, char) {
    // value of the leading pseudo-digit and its family
    match c {
        '@' => (0.0, 's'),
        'A'..='I' => ((c as u8 - b'A' + 1) as f64, 's'),
        'a'..='i' => (-((c as u8 - b'a' + 1) as f64), 's'),
        '%' => (0.0, 'd'),
        'J'..='R' => ((c as u8 - b'J' + 1) as f64, 'd'),
        'j'..='r' => (-((c as u8 - b'j' + 1) as f64), 'd'),
        'S'..='Z' => ((c as u8 - b'S' + 1) as f64, 'u'),
        's' => (9.0, 'u'),
        _ => (0.0, 'a'),
    }
}

fn pseudo_value(t: &str) -> f64 {
    let mut it = t.chars();
    let (lead, _) = sqz_digit(it.next().unwrap());
    let rest: String = it.collect();
    let neg = lead < 0.0;
    let s = format!("{}{}", lead.abs() as i64, rest);
    let v: f64 = s.parse().unwrap_or(0.0);
    if neg { -v } else { v }
}

/// Decodes one (X++(Y..Y)) data line into its numbers (X first). `dif_last` reports whether the
/// line ended in DIF form (then the next line's first Y repeats this line's last Y).
fn jcamp_line(line: &str) -> (Vec<f64>, bool) {
    let mut vals: Vec<f64> = Vec::new();
    let mut last_dif: Option<f64> = None;
    let mut ended_dif = false;
    for (kind, t) in jcamp_tokens(line) {
        match kind {
            'a' => match t.parse::<f64>() {
                Ok(v) => {
                    vals.push(v);
                    last_dif = None;
                    ended_dif = false;
                }
                Err(_) => continue,
            },
            's' => {
                vals.push(pseudo_value(&t));
                last_dif = None;
                ended_dif = false;
            }
            'd' => {
                let d = pseudo_value(&t);
                let prev = *vals.last().unwrap_or(&0.0);
                vals.push(prev + d);
                last_dif = Some(d);
                ended_dif = true;
            }
            'u' => {
                let n = pseudo_value(&t) as usize;
                for _ in 1..n {
                    let prev = *vals.last().unwrap_or(&0.0);
                    vals.push(match last_dif { Some(d) => prev + d, None => prev });
                }
            }
            _ => {}
        }
    }
    (vals, ended_dif)
}

pub fn read_jcamp(raw: &[u8]) -> Res<Table> {
    let text = String::from_utf8_lossy(raw);
    let mut t = jcamp_first(&text)?;
    let unit = t.columns[0].trim().to_uppercase();
    if ["MICROMETERS", "MICROMETRES", "MICROMETER", "MICROMETRE", "MICRONS", "MICRON", "UM"].contains(&unit.as_str()) {
        // older infrared files, e.g. from the NIST WebBook
        let mut p: Vec<(f64, f64)> = t.data[0].iter().zip(&t.data[1]).filter(|(x, _)| **x > 0.0).map(|(x, y)| (1e4 / x, *y)).collect();
        p.sort_by(|a, b| a.0.total_cmp(&b.0));
        t = xy(p.iter().map(|p| p.0).collect(), p.iter().map(|p| p.1).collect(), "1/CM", &t.columns[1])?;
        t.note = Some("The x axis was converted from µm to cm⁻¹.".into());
        return Ok(t);
    }
    // a compound (LINK) file holds its spectra as blocks
    let n = text.lines().filter(|l| ["##XYDATA", "##XYPOINTS"].iter().any(|k| l.trim().to_uppercase().starts_with(k))).count();
    Ok(first_of(t, n, ""))
}

fn jcamp_first(text: &str) -> Res<Table> {
    let mut ldr: HashMap<String, String> = HashMap::new();
    let mut mode: Option<String> = None;
    let (mut ys, mut pts): (Vec<f64>, Vec<(f64, f64)>) = (Vec::new(), Vec::new());
    let mut prev_dif = false;
    let mut first_x: Option<f64> = None;
    for line in text.lines() {
        let l = line.trim();
        if let Some(rest) = l.strip_prefix("##") {
            let (k, v) = rest.split_once('=').unwrap_or((rest, ""));
            let key = k.trim().to_uppercase().replace([' ', '-', '_', '/'], "");
            if key == "END" && (!ys.is_empty() || !pts.is_empty()) {
                break;
            }
            let v = v.trim().to_string();
            mode = match key.as_str() {
                "XYDATA" if v.replace(' ', "").to_uppercase().contains("X++(Y..Y)") => Some("xy".into()),
                // point pairs, also when written as ##XYDATA=(XY..XY)
                "XYDATA" | "XYPOINTS" | "PEAKTABLE" | "DATATABLE" => Some("pairs".into()),
                _ => None,
            };
            ldr.entry(key).or_insert(v);
            continue;
        }
        if l.starts_with("$$") || l.is_empty() {
            continue;
        }
        let l = l.split("$$").next().unwrap_or("");
        match mode.as_deref() {
            Some("xy") => {
                let (vals, ended) = jcamp_line(l);
                if vals.len() < 2 {
                    continue;
                }
                if first_x.is_none() {
                    first_x = Some(vals[0]);
                }
                let skip = if prev_dif && !ys.is_empty() { 2 } else { 1 };
                ys.extend_from_slice(&vals[skip.min(vals.len())..]);
                prev_dif = ended;
            }
            Some("pairs") => {
                let v: Vec<f64> = jcamp_tokens(l).into_iter().filter_map(|(_, t)| t.parse().ok()).collect();
                for p in v.chunks(2) {
                    if p.len() == 2 {
                        pts.push((p[0], p[1]));
                    }
                }
            }
            _ => {}
        }
    }
    let num = |k: &str| ldr.get(k).and_then(|v| v.split_whitespace().next()).and_then(|v| v.parse::<f64>().ok());
    let xf = num("XFACTOR").unwrap_or(1.0);
    let yf = num("YFACTOR").unwrap_or(1.0);
    let xu = ldr.get("XUNITS").cloned().unwrap_or_else(|| "x".into());
    let yu = ldr.get("YUNITS").cloned().unwrap_or_else(|| "y".into());
    if !ys.is_empty() {
        let n = ys.len();
        let x0 = num("FIRSTX").unwrap_or(first_x.unwrap_or(0.0) * xf);
        let x = match (num("LASTX"), num("DELTAX")) {
            (Some(x1), _) => linspace(x0, x1, n),
            (None, Some(dx)) => (0..n).map(|i| x0 + dx * i as f64).collect(),
            _ => (0..n).map(|i| i as f64).collect(),
        };
        let mut t = xy(x, ys.iter().map(|v| v * yf).collect(), &xu, &yu)?;
        if t.data[0].first() > t.data[0].last() {
            t.data[0].reverse();
            t.data[1].reverse();
        }
        return Ok(t);
    }
    if !pts.is_empty() {
        pts.sort_by(|a, b| a.0.total_cmp(&b.0));
        return xy(pts.iter().map(|p| p.0 * xf).collect(), pts.iter().map(|p| p.1 * yf).collect(), &xu, &yu);
    }
    Err("JCAMP file has no XY data block".into())
}

// ------------------------------------------------------------------ binary helpers

fn u16le(b: &[u8], o: usize) -> Res<u16> {
    b.get(o..o + 2).map(|s| u16::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "file truncated".into())
}
fn u32le(b: &[u8], o: usize) -> Res<u32> {
    b.get(o..o + 4).map(|s| u32::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "file truncated".into())
}
fn i32le(b: &[u8], o: usize) -> Res<i32> {
    u32le(b, o).map(|v| v as i32)
}
fn u64le(b: &[u8], o: usize) -> Res<u64> {
    b.get(o..o + 8).map(|s| u64::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "file truncated".into())
}
fn f32le(b: &[u8], o: usize) -> Res<f32> {
    u32le(b, o).map(f32::from_bits)
}
fn f64le(b: &[u8], o: usize) -> Res<f64> {
    u64le(b, o).map(f64::from_bits)
}
fn f32s(b: &[u8], o: usize, n: usize) -> Res<Vec<f64>> {
    (0..n).map(|i| f32le(b, o + 4 * i).map(|v| v as f64)).collect()
}

// ------------------------------------------------------------------ SPC

/// Galactic SPC: new format (version byte 0x4B) and the old one (0x4D), with evenly spaced x.
pub fn read_spc(raw: &[u8]) -> Res<Table> {
    if raw.len() < 256 {
        return Err("file too short for SPC".into());
    }
    let (mut ftflgs, fversn) = (raw[0], raw[1]);
    let old = fversn == 0x4D;
    let (fexp, fnpts, ffirst, flast, mut pos, spectra);
    if old {
        (fexp, fnpts) = (u16le(raw, 2)? as i16 as i32, f32le(raw, 4)?.max(0.0) as usize);
        (ffirst, flast, pos) = (f32le(raw, 8)? as f64, f32le(raw, 12)? as f64, 224);
        let step = fnpts.saturating_mul(if ftflgs & 1 != 0 { 2 } else { 4 }).saturating_add(32);
        spectra = if ftflgs & 4 != 0 { (raw.len() - pos) / step } else { 1 };
        ftflgs &= 7;
    } else if fversn == 0x4B {
        (fexp, fnpts) = (raw[3] as i8 as i32, i32le(raw, 4)?.max(0) as usize);
        (ffirst, flast, pos) = (f64le(raw, 8)?, f64le(raw, 16)?, 512);
        spectra = i32le(raw, 24)?.max(0) as usize;
    } else {
        return Err(format!("This kind of SPC file ({fversn:#x}) is not read; save it as JCAMP-DX or text"));
    }
    let (xyxys, txvals, y16, tmulti_exp) = (ftflgs & 0x40 != 0, ftflgs & 0x80 != 0, ftflgs & 0x01 != 0, ftflgs & 0x04 != 0);
    let mut x: Option<Vec<f64>> = None;
    if txvals && !xyxys {
        x = Some(f32s(raw, pos, fnpts)?);
        pos += 4 * fnpts;
    }
    let subexp = *raw.get(pos + 1).ok_or("file truncated")? as i8;
    let mut n = fnpts;
    if xyxys {
        n = i32le(raw, pos + 16)? as usize;
    }
    pos += 32;
    if xyxys {
        x = Some(f32s(raw, pos, n)?);
        pos += 4 * n;
    }
    let exp = if tmulti_exp || xyxys { subexp as i32 } else { fexp };
    let y: Vec<f64> = if exp == -128 {
        f32s(raw, pos, n)?
    } else if y16 {
        (0..n).map(|i| u16le(raw, pos + 2 * i).map(|v| v as i16 as f64 * 2f64.powi(exp - 16))).collect::<Res<_>>()?
    } else {
        // in the old format the two halves of each number are swapped
        (0..n).map(|i| u32le(raw, pos + 4 * i).map(|v| if old { v.rotate_left(16) } else { v } as i32 as f64 * 2f64.powi(exp - 32))).collect::<Res<_>>()?
    };
    let x = x.unwrap_or_else(|| linspace(ffirst, flast, n));
    Ok(first_of(xy(x, y, "x", "y")?, spectra, ""))
}

/// PerkinElmer .sp: nested blocks of type (int16), size (int32) and content; -29838 holds the first and last x,
/// -29828 the ordinates (float64 behind a six-byte head).
pub fn read_sp(raw: &[u8]) -> Res<Table> {
    if !raw.starts_with(b"PEPE") {
        return Err("This kind of .sp file is not read; save it as JCAMP-DX or text".into());
    }
    let (mut pos, mut ends, mut y) = (44, None, None);
    while pos + 6 <= raw.len() && (ends.is_none() || y.is_none()) {
        let (kind, size) = (u16le(raw, pos)? as i16, i32le(raw, pos + 2)?);
        pos += 6;
        if kind == 120 { continue } // the data set, which holds the other blocks
        if size < 0 { break }
        if kind == -29838 {
            ends = Some((f64le(raw, pos + 2)?, f64le(raw, pos + 10)?));
        } else if kind == -29828 {
            y = Some((0..(size as usize).saturating_sub(6) / 8).map(|i| f64le(raw, pos + 6 + 8 * i)).collect::<Res<Vec<f64>>>()?);
        }
        pos += size as usize;
    }
    let (Some((a, b)), Some(y)) = (ends, y) else { return Err("No spectrum in this .sp file".into()) };
    xy(linspace(a, b, y.len()), y, "cm-1", "Intensity")
}

// ------------------------------------------------------------------ OMNIC SPA

/// Nicolet OMNIC .spa: section table at 304 (16-byte entries: u16 type, u32 offset, u32 size).
/// Type 2 = spectrum header (points @+4, first/last x @+16/+20), type 3 = float32 intensities.
pub fn read_spa(raw: &[u8]) -> Res<Table> {
    let n_sec = u16le(raw, 294)? as usize;
    let (mut hdr, mut data) = (None, None);
    for i in 0..n_sec {
        let o = 304 + 16 * i;
        let typ = u16le(raw, o)?;
        let (off, size) = (u32le(raw, o + 2)? as usize, u32le(raw, o + 6)? as usize);
        if typ == 2 && hdr.is_none() {
            hdr = Some(off);
        }
        if typ == 3 && data.is_none() {
            data = Some((off, size));
        }
    }
    let (hdr, (doff, dsize)) = match (hdr, data) {
        (Some(h), Some(d)) => (h, d),
        _ => return Err("Not a readable OMNIC .spa file".into()),
    };
    let n = (u32le(raw, hdr + 4)? as usize).min(dsize / 4);
    let (first, last) = (f32le(raw, hdr + 16)? as f64, f32le(raw, hdr + 20)? as f64);
    xy(linspace(first, last, n), f32s(raw, doff, n)?, "Wavenumber", "Intensity")
}

// ------------------------------------------------------------------ Bruker OPUS

struct OpusBlock {
    code: u32,
    len: usize,
    off: usize,
}

fn opus_params(raw: &[u8], off: usize, len: usize) -> HashMap<String, f64> {
    let mut out = HashMap::new();
    let end = (off + 4 * len).min(raw.len());
    let mut p = off;
    while p + 8 <= end {
        let name = String::from_utf8_lossy(&raw[p..p + 3]).to_string();
        if name == "END" {
            break;
        }
        let (typ, size) = match (u16le(raw, p + 4), u16le(raw, p + 6)) {
            (Ok(t), Ok(s)) => (t, 2 * s as usize),
            _ => break,
        };
        let v = p + 8;
        match typ {
            0 => if let Ok(x) = i32le(raw, v) { out.insert(name, x as f64); },
            1 => if let Ok(x) = f64le(raw, v) { out.insert(name, x); },
            _ => {}
        }
        p = v + size;
    }
    out
}

pub fn read_opus(raw: &[u8]) -> Res<Table> {
    if u32le(raw, 0)? != 0xfefe0a0a {
        return Err("Not a Bruker OPUS file".into());
    }
    let dirp = i32le(raw, 12)? as usize;
    let nb = i32le(raw, 20)? as usize;
    let blocks: Vec<OpusBlock> = (0..nb)
        .filter_map(|i| {
            let o = dirp + 12 * i;
            Some(OpusBlock { code: u32le(raw, o).ok()?, len: i32le(raw, o + 4).ok()? as usize, off: i32le(raw, o + 8).ok()? as usize })
        })
        .collect();
    let field = |c: u32| ((c >> 2) & 3, (c >> 4) & 0x3f, (c >> 10) & 0x7f); // (type, param, data)
    // candidate data blocks: not interferogram (2) or phase (3); ratioed (3) before sample (1) before reference (2)
    let mut cands: Vec<(u32, &OpusBlock)> = blocks
        .iter()
        .filter(|b| { let (_, pa, da) = field(b.code); pa == 0 && da != 0 && da != 2 && da != 3 })
        .map(|b| { let (ty, _, _) = field(b.code); (match ty { 3 => 0, 1 => 1, 2 => 2, _ => 3 }, b) })
        .collect();
    cands.sort_by_key(|c| c.0);
    for (_, b) in cands {
        // its data-status parameters: same code with param field = 1
        let want = (b.code & !(0x3f << 4)) | (1 << 4);
        let Some(pb) = blocks.iter().find(|p| p.code == want) else { continue };
        let p = opus_params(raw, pb.off, pb.len);
        let (Some(&npt), Some(&fxv), Some(&lxv)) = (p.get("NPT"), p.get("FXV"), p.get("LXV")) else { continue };
        let n = (npt as usize).min(b.len);
        let csf = p.get("CSF").copied().unwrap_or(1.0);
        let y: Vec<f64> = if p.get("DPF").copied().unwrap_or(1.0) == 2.0 {
            (0..n).map(|i| i32le(raw, b.off + 4 * i).map(|v| v as f64 * csf)).collect::<Res<_>>()?
        } else {
            f32s(raw, b.off, n)?.into_iter().map(|v| v * csf).collect()
        };
        let label = match field(b.code).2 { 4 => "Absorbance", 5 => "Transmittance", 1 => "Single channel", _ => "Intensity" };
        let mut t = xy(linspace(fxv, lxv, n), y, "Wavenumber", label)?;
        if t.data[0].first() > t.data[0].last() {
            t.data[0].reverse();
            t.data[1].reverse();
        }
        return Ok(t);
    }
    Err("No spectrum block found in OPUS file".into())
}

// ------------------------------------------------------------------ Renishaw WDF

/// Renishaw WiRE .wdf: 16-byte block headers (4-char name, u32 uid, u64 size). WDF1 header gives points
/// per spectrum (@60) and x-list length (@88); DATA holds float32 spectra, XLST the float32 x axis.
pub fn read_wdf(raw: &[u8]) -> Res<Table> {
    if raw.get(0..4) != Some(b"WDF1") {
        return Err("Not a Renishaw WDF file".into());
    }
    let pps = u32le(raw, 60)? as usize;
    let xlen = u32le(raw, 88)? as usize;
    let (mut data, mut xlst) = (None, None);
    let mut p = 0usize;
    while p + 16 <= raw.len() {
        let name = &raw[p..p + 4];
        let size = u64le(raw, p + 8)? as usize;
        if size < 16 {
            break;
        }
        match name {
            b"DATA" if data.is_none() => data = Some(p + 16),
            b"XLST" if xlst.is_none() => xlst = Some(p + 16 + 8),
            _ => {}
        }
        p += size;
    }
    let (d, xo) = data.zip(xlst).ok_or("WDF file has no DATA / XLST block")?;
    let n = pps.min(xlen);
    // first spectrum that is not all zero (depth series can start with an empty one); maps -> Map tab
    let count = (u64le(raw, 72)? as usize).max(1);
    let mut y = f32s(raw, d, n)?;
    for i in 0..count {
        let Ok(s) = f32s(raw, d + 4 * i * pps, n) else { break };
        if s.iter().any(|v| *v != 0.0) {
            y = s;
            break;
        }
    }
    let mut t = xy(f32s(raw, xo, n)?, y, "Raman shift", "Counts")?;
    if t.data[0].first() > t.data[0].last() {
        t.data[0].reverse();
        t.data[1].reverse();
    }
    Ok(first_of(t, count, " Open it in the Map tab to see all of them."))
}

// ------------------------------------------------------------------ small text formats

/// Agilent .asp: point count, first x, last x, three more header lines, then one Y per line.
pub fn read_asp(raw: &[u8]) -> Res<Table> {
    let v: Vec<f64> = String::from_utf8_lossy(raw).split_whitespace().filter_map(|t| t.parse().ok()).collect();
    if v.len() < 7 {
        return Err("Not an Agilent .asp file".into());
    }
    let n = (v[0] as usize).min(v.len() - 6);
    xy(linspace(v[1], v[2], n), v[6..6 + n].to_vec(), "Wavenumber", "Intensity")
}

pub fn read_xrdml(raw: &[u8]) -> Res<Table> {
    let text = String::from_utf8_lossy(raw);
    let doc = roxmltree::Document::parse(&text).map_err(|e| format!("Bad XRDML: {e}"))?;
    let nums = |n: roxmltree::Node| -> Vec<f64> { n.text().unwrap_or("").split_whitespace().filter_map(|t| t.parse().ok()).collect() };
    let mut found = doc.descendants().filter(|n| n.has_tag_name("scan")).filter_map(|scan| {
        let get = |k: &str| scan.descendants().find(|n| n.has_tag_name(k));
        let pos = scan.descendants().find(|n| n.has_tag_name("positions") && n.attribute("axis") == Some("2Theta"))?;
        let counts = if get("intensities").is_none() { get("counts") } else { None };
        Some((pos, get("intensities").or(counts)?, counts.and(get("beamAttenuationFactors"))))
    });
    let (pos, y_el, att) = found.next().ok_or("No 2Theta scan with intensities in XRDML file")?;
    let n = 1 + found.count();
    let mut y = nums(y_el);
    // <counts> are as detected, behind the attenuator
    if let Some(a) = att.map(nums).filter(|a| a.len() == y.len()) {
        y.iter_mut().zip(a).for_each(|(v, a)| *v *= a);
    }
    let child = |name: &str| pos.children().find(|c| c.has_tag_name(name));
    let x = if let Some(l) = child("listPositions") {
        nums(l)
    } else {
        let s = child("startPosition").and_then(|c| c.text()?.trim().parse().ok()).ok_or("XRDML without start position")?;
        let e = child("endPosition").and_then(|c| c.text()?.trim().parse().ok()).ok_or("XRDML without end position")?;
        linspace(s, e, y.len())
    };
    Ok(first_of(xy(x, y, "2theta", "Counts")?, n, ""))
}

fn is_asd(raw: &[u8]) -> bool {
    raw.starts_with(b"ASD") || raw.starts_with(b"asd") || (raw.starts_with(b"as") && raw.get(2).is_some_and(|c| (b'2'..=b'8').contains(c)))
}

/// ASD (FieldSpec, TerraSpec) .asd: 484-byte header, the spectrum, then for file version 2 and later the white
/// reference taken with it. Raw counts divided by that reference give reflectance.
pub fn read_asd(raw: &[u8]) -> Res<Table> {
    if !is_asd(raw) || raw.len() < 484 {
        return Err("Not an ASD spectrometer file".into());
    }
    let f32le = |o: usize| f32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as f64;
    let (x0, dx) = (f32le(191), f32le(195));
    let (kind, n) = (raw[186], u16le(raw, 204)? as usize);
    let size = match raw[199] {
        0 | 1 => 4,
        2 => 8,
        _ => 0,
    };
    if size == 0 || dx <= 0.0 || dx.is_nan() {
        return Err("Unknown data format in this ASD file".into());
    }
    let values = |o: usize| -> Option<Vec<f64>> {
        Some(raw.get(o..o + n * size)?.chunks(size).map(|b| match raw[199] {
            0 => f32::from_le_bytes(b.try_into().unwrap()) as f64,
            1 => i32::from_le_bytes(b.try_into().unwrap()) as f64,
            _ => f64::from_le_bytes(b.try_into().unwrap()),
        }).collect())
    };
    let y = values(484).ok_or("file truncated")?;
    let x: Vec<f64> = (0..n).map(|i| x0 + dx * i as f64).collect();
    if kind <= 1 {
        let o = 484 + n * size; // reference: flag (2 bytes), two times (8 + 8), description (length + text), values
        if raw[2].is_ascii_digit() && u16le(raw, o).unwrap_or(0) != 0 {
            if let Some(r) = u16le(raw, o + 18).ok().and_then(|l| values(o + 20 + l as usize)) {
                if 2 * r.iter().filter(|v| **v > 0.0).count() > n {
                    let q = y.iter().zip(&r).map(|(a, b)| if *b > 0.0 { a / b } else { f64::NAN }).collect();
                    return xy(x, q, "Wavelength (nm)", "Reflectance");
                }
            }
        }
        if kind == 0 || y.iter().any(|v| *v > 10.0) {
            let mut t = xy(x, y, "Wavelength (nm)", "Counts")?;
            t.note = Some("This ASD file holds raw counts without a white reference, not reflectance.".into());
            return Ok(t);
        }
    }
    let name = match kind { 1 => "Reflectance", 2 | 4 => "Counts", 6 => "Transmittance", 8 => "Absorbance", _ => "Value" };
    let mut t = xy(x, y, "Wavelength (nm)", name)?;
    if kind == 2 || kind == 4 {
        t.note = Some(format!("This ASD file is {} measurement (uncalibrated counts), not reflectance.", if kind == 2 { "a radiance" } else { "an irradiance" }));
    }
    Ok(t)
}

/// Rigaku .ras: 'x y attenuation' rows between *RAS_INT_START and *RAS_INT_END.
pub fn read_ras(raw: &[u8]) -> Res<Table> {
    let text = String::from_utf8_lossy(raw);
    let a = text.find("*RAS_INT_START").ok_or("No intensity block in .ras file")?;
    let b = text[a..].find("*RAS_INT_END").map(|i| a + i).ok_or("No intensity block in .ras file")?;
    Ok(first_of(attenuated(&text[a + 14..b])?, text.matches("*RAS_INT_START").count(), ""))
}

fn attenuated(text: &str) -> Res<Table> {
    let (mut x, mut y) = (Vec::new(), Vec::new());
    for line in text.lines() {
        let v: Vec<f64> = line.split_whitespace().take(3).filter_map(|t| t.parse().ok()).collect();
        if v.len() >= 2 {
            x.push(v[0]);
            y.push(v[1] * v.get(2).copied().unwrap_or(1.0));
        }
    }
    xy(x, y, "2theta", "Counts")
}

/// The files `<stem><number>.<ext>` of a zip archive, in the order of the numbers in their paths, and the text of one of them.
struct Members<'a>(zip::ZipArchive<std::io::Cursor<&'a [u8]>>, Vec<String>);
impl<'a> Members<'a> {
    fn new(raw: &'a [u8], stem: &str, ext: &str) -> Res<Self> {
        let z = zip::ZipArchive::new(std::io::Cursor::new(raw)).map_err(|e| e.to_string())?;
        let numbered = |n: &str| n.rsplit('/').next().and_then(|f| f.strip_prefix(stem)?.strip_suffix(ext)).is_some_and(|d| !d.is_empty() && d.bytes().all(|b| b.is_ascii_digit()));
        let mut names: Vec<String> = z.file_names().filter_map(|n| n.ok()).map(|n| n.into_owned()).filter(|n| numbered(n)).collect();
        names.sort_by_key(|n| n.split(|c: char| !c.is_ascii_digit()).filter_map(|d| d.parse::<u64>().ok()).collect::<Vec<_>>());
        Ok(Self(z, names))
    }
    fn text(&mut self, name: &str) -> Res<String> {
        use std::io::Read;
        const MOST: u64 = 200_000_000;
        let mut b = Vec::new();
        self.0.by_name(name).map_err(|e| e.to_string())?.take(MOST + 1).read_to_end(&mut b).map_err(|e| e.to_string())?;
        if b.len() as u64 > MOST {
            return Err("The scan in this file is too large".into());
        }
        Ok(String::from_utf8_lossy(&b).trim_start_matches('\u{feff}').to_string())
    }
}

/// Rigaku .rasx: a zip archive with 'x y attenuation' rows in Data0/Profile0.txt.
pub fn read_rasx(raw: &[u8]) -> Res<Table> {
    let mut m = Members::new(raw, "Profile", ".txt")?;
    let first = m.1.first().cloned().ok_or("No profile in .rasx file")?;
    Ok(first_of(attenuated(&m.text(&first)?)?, m.1.len(), ""))
}

/// Bruker DIFFRAC .brml: a zip archive with one RawData<n>.xml per range. A Datum row holds one step; the
/// RawDataView elements say which of its columns are the angles and which the counts.
pub fn read_brml(raw: &[u8]) -> Res<Table> {
    let mut m = Members::new(raw, "RawData", ".xml")?;
    let mut frames = false;
    for name in m.1.clone() {
        let text = m.text(&name)?;
        let doc = roxmltree::Document::parse(&text).map_err(|e| e.to_string())?;
        for route in doc.descendants().filter(|n| n.has_tag_name("DataRoute")) {
            let (mut cx, mut cy): (Option<usize>, Option<(bool, usize)>) = (None, None);
            for v in route.descendants().filter(|n| n.has_tag_name("RawDataView")) {
                let start: usize = v.attribute("Start").and_then(|s| s.parse().ok()).unwrap_or(0);
                let kind = v.attribute(("http://www.w3.org/2001/XMLSchema-instance", "type")).unwrap_or("");
                let field = v.descendants().filter(|n| n.has_tag_name("FieldDefinitions")).position(|f| f.attribute("FieldName") == Some("TwoTheta"));
                cx = cx.or(field.map(|i| start + i));
                frames |= kind == "ExternallyRecordedRawDataView";
                if let (true, Some(r)) = (kind == "RecordedRawDataView" && v.attribute("Length") == Some("1"), v.children().find(|c| c.has_tag_name("Recording"))) {
                    let counts = ["LogicName", "Category"].iter().any(|a| r.attribute(*a).unwrap_or("").to_lowercase().contains("count"));
                    cy = Some(cy.map_or((!counts, start), |c| c.min((!counts, start))));
                }
            }
            let (Some(cx), Some((_, cy))) = (cx, cy) else { continue };
            let rows: Vec<Vec<f64>> = route.descendants().filter(|n| n.has_tag_name("Datum")).filter_map(|d| d.text())
                .map(|t| t.split(',').map(|v| v.trim().parse().unwrap_or(f64::NAN)).collect()).collect();
            if rows.len() > 2 {
                let col = |c: usize| rows.iter().map(|r| r.get(c).copied().unwrap_or(f64::NAN)).collect();
                return Ok(first_of(xy(col(cx), col(cy), "2theta", "Counts")?, m.1.len(), ""));
            }
        }
    }
    Err(if frames { "This file holds two-dimensional detector frames, not a scan; integrate them in DIFFRAC.EVA and save the result as .xy" }
        else { "No 2theta scan in this .brml file; save it as .xy in DIFFRAC.EVA" }.into())
}

/// Bruker .raw: 'RAW1.01' (DIFFRACplus) and 'RAW4.00' (DIFFRAC.EVA).
pub fn read_raw(raw: &[u8]) -> Res<Table> {
    let int = |o: usize| u32le(raw, o).map(|v| v as usize);
    let (n, start, step, size, data, ranges);
    if raw.starts_with(b"RAW1.01") {
        let o = 712;
        (n, start, step, size, ranges) = (int(o + 4)?, f64le(raw, o + 16)?, f64le(raw, o + 176)?, 4, int(12)?);
        data = o + int(o)? + int(o + 256)?;
    } else if raw.starts_with(b"RAW4") {
        let mut o = 61;
        while !matches!(int(o)?, 0 | 160) { // blocks of remarks, each with its type and length
            o += int(o + 4).ok().filter(|l| *l >= 8).ok_or("damaged header")?;
        }
        (n, start, step, size) = (int(o + 88)?, f64le(raw, o + 72)?, f64le(raw, o + 80)?, int(o + 136)?);
        data = o + 160 + int(o + 140)?;
        let (mut p, mut k) = (data.saturating_add(n.saturating_mul(size)), 1);
        while p.saturating_add(160) <= raw.len() && int(p + 136)? > 0 { // further ranges follow, built the same way
            p = p.saturating_add(160 + int(p + 140)?).saturating_add(int(p + 88)?.saturating_mul(int(p + 136)?));
            k += 1;
        }
        ranges = k;
    } else {
        return Err("This kind of .raw file is not read here. Save the scan as .xy, .uxd or .ras in the program of the diffractometer; image cubes (.raw with .hdr) open in Maps".into());
    }
    if size < 4 || !(step > 0.0 && step < 90.0) || data.saturating_add(n.saturating_mul(size)) > raw.len() {
        return Err("No 2theta scan in this .raw file; save it as .xy in DIFFRAC.EVA".into());
    }
    let y = (0..n).map(|i| f32le(raw, data + i * size).map(|v| v as f64)).collect::<Res<Vec<f64>>>()?;
    Ok(first_of(xy((0..n).map(|i| start + step * i as f64).collect(), y, "2theta", "Counts")?, ranges, ""))
}

/// Philips PC-APD, versions 3 and 5: step, start and end of the scan, then ten times the square root of the counts.
pub fn read_rd(raw: &[u8]) -> Res<Table> {
    if !raw.starts_with(b"V3RD") && !raw.starts_with(b"V5RD") {
        return Err("not a scan of Philips PC-APD".into());
    }
    let (step, start, end) = (f64le(raw, 214)?, f64le(raw, 222)?, f64le(raw, 230)?);
    if !(step > 0.0 && step < 90.0 && start < end && end <= 180.0) {
        return Err("no 2theta scan in this .rd file".into());
    }
    let n = ((end - start) / step).round() as usize + 1;
    let y: Vec<f64> = raw.get(if raw[1] == b'3' { 250 } else { 810 }..).unwrap_or(&[]).chunks_exact(2).take(n)
        .map(|b| { let v = u16::from_le_bytes([b[0], b[1]]) as u64; (v * v / 100) as f64 }).collect();
    xy((0..y.len()).map(|i| start + step * i as f64).collect(), y, "2theta", "Counts")
}

/// The BANK line of a GSAS file, in its first 4000 bytes: BANK number points records KIND ...
fn is_gsas(raw: &[u8]) -> bool {
    String::from_utf8_lossy(&raw[..raw.len().min(4000)]).lines().any(|l| {
        let t: Vec<&str> = l.split_whitespace().collect();
        l.starts_with("BANK ") && t.len() > 4 && t[1..4].iter().all(|v| v.bytes().all(|b| b.is_ascii_digit())) && t[4].starts_with(|c: char| c.is_ascii_uppercase())
    })
}

/// GSAS powder data with constant wavelength: the first bank, as counts (STD), counts and errors (ESD) or 2theta, counts (FXY, FXYE).
pub fn read_gsas(raw: &[u8]) -> Res<Table> {
    let text: String = raw.iter().map(|b| *b as char).collect(); // latin-1: one character per byte
    let banks = text.lines().filter(|l| l.starts_with("BANK")).count();
    let mut lines = text.lines().skip_while(|l| !l.starts_with("BANK"));
    let h: Vec<&str> = lines.next().unwrap_or("").split_whitespace().collect();
    let kind = h.get(9).map_or("STD".to_string(), |k| k.to_uppercase());
    if h.len() < 7 || !h[4].starts_with("CONS") || !matches!(kind.as_str(), "STD" | "ESD" | "FXY" | "FXYE") {
        return Err(format!("GSAS files of the kind {} {kind} are not read here; only patterns with constant wavelength and steps", h.get(4).unwrap_or(&"")));
    }
    let num = |t: &str| t.trim().parse::<f64>().map_err(|_| format!("GSAS file with {t:?} in place of a number"));
    let body = lines.take_while(|l| !l.starts_with("BANK")).filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let (mut x, mut y) = (Vec::new(), Vec::new());
    if kind.starts_with("FXY") {
        for l in body {
            let mut t = l.split_whitespace();
            x.push(num(t.next().unwrap_or(""))? / 100.0); // hundredths of a degree
            y.push(num(t.next().unwrap_or(""))?);
        }
    } else {
        // ten fields of 8 characters; in STD the first two count the detectors
        let skip = if kind == "STD" { 2 } else { 0 };
        for l in body {
            let c: Vec<char> = l.chars().take(80).collect();
            for f in c.chunks(8).filter(|f| f.len() > skip) {
                let t: String = f[skip..].iter().collect();
                if !t.trim().is_empty() {
                    y.push(num(&t)?);
                }
            }
        }
        if skip == 0 {
            y = y.into_iter().step_by(2).collect();
        }
        y.truncate(h[2].parse().unwrap_or(usize::MAX));
        let (start, step) = (num(h[5])?, num(h[6])?);
        x = (0..y.len()).map(|i| (start + step * i as f64) / 100.0).collect();
    }
    Ok(first_of(xy(x, y, "2theta", "Counts")?, banks, ""))
}

/// Bruker/Siemens UXD: '_START', '_STEPSIZE' keywords then counts (or 2theta/count pairs).
pub fn read_uxd(raw: &[u8]) -> Res<Table> {
    let text = String::from_utf8_lossy(raw);
    let mut kv: HashMap<String, f64> = HashMap::new();
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let (mut ranges, mut inside, mut last) = (0, false, String::new());
    for line in text.lines() {
        let l = line.trim();
        if let Some(rest) = l.strip_prefix('_') {
            inside = false;
            if rows.is_empty() {
                // keywords after the first range belong to the next one
                let (k, v) = rest.split_once('=').unwrap_or((rest, ""));
                last = k.trim().to_uppercase();
                if let Ok(v) = v.trim().parse() {
                    kv.insert(last.clone(), v);
                }
            }
        } else if l.starts_with(|c: char| c.is_ascii_digit() || c == '-' || c == '.') {
            ranges += usize::from(!inside);
            inside = true;
            if ranges == 1 {
                rows.push(l.split_whitespace().filter_map(|t| t.parse().ok()).collect());
            }
        }
    }
    if last != "COUNTS" && last != "CPS" && !rows.is_empty() && rows.iter().all(|r| r.len() == 2) {
        let t = xy(rows.iter().map(|r| r[0]).collect(), rows.iter().map(|r| r[1]).collect(), "2theta", "Counts")?;
        return Ok(first_of(t, ranges, ""));
    }
    let v: Vec<f64> = rows.concat();
    let (s, st) = (kv.get("START").copied().ok_or("UXD file without _START")?, kv.get("STEPSIZE").copied().ok_or("UXD file without _STEPSIZE")?);
    Ok(first_of(xy((0..v.len()).map(|i| s + st * i as f64).collect(), v, "2theta", "Counts")?, ranges, ""))
}

// ------------------------------------------------------------------ specDB (MATLAB v7.3 = HDF5)

/// specDB project: data2save.DB holds x_signal / y_signal per entry (cells of object references into
/// /#refs#) and data2save.Meta.SampleName the names. Multi-row entries (spot maps) give their mean.
pub fn read_specdb(raw: &[u8]) -> Res<Table> {
    use hdf5_reader::{reference::read_object_references, Dataset, Hdf5File};
    let e = |e: hdf5_reader::error::Error| e.to_string();
    let f = Hdf5File::from_bytes(raw).map_err(|_| "Not a MATLAB v7.3 (HDF5) file; only specDB .mat files are supported".to_string())?;
    let refs = f.group("/#refs#").map_err(e)?;
    let by_addr: HashMap<u64, Dataset> = refs.datasets().map_err(e)?.into_iter().map(|d| (d.address(), d)).collect();
    let cells = |path: &str| -> Res<Vec<u64>> {
        let d = f.dataset(path).map_err(|_| "Not a specDB file (no data2save.DB); only specDB .mat files are supported".to_string())?;
        read_object_references(&d.read_raw_bytes().map_err(e)?, refs.offset_size()).map_err(e)
    };
    let (xs, ys, names) = (cells("/data2save/DB/x_signal")?, cells("/data2save/DB/y_signal")?, cells("/data2save/Meta/SampleName")?);
    let nums = |a: u64| by_addr.get(&a).and_then(|d| d.read_array::<f64>().ok()).map(|a| a.iter().copied().collect::<Vec<f64>>());
    let mut out = Vec::new();
    for (i, (&xa, &ya)) in xs.iter().zip(&ys).enumerate() {
        let (Some(x), Some(y)) = (nums(xa), nums(ya)) else { continue };
        let n = x.len();
        if n < 3 || y.len() % n != 0 {
            continue;
        }
        let k = y.len() / n;
        let mean: Vec<f64> = (0..n).map(|j| (0..k).map(|r| y[r * n + j]).sum::<f64>() / k as f64).collect();
        let mut name = names.get(i).and_then(|a| by_addr.get(a)).and_then(|d| d.read_array::<u16>().ok())
            .map(|c| String::from_utf16_lossy(&c.iter().copied().collect::<Vec<u16>>()))
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| format!("spectrum {}", i + 1));
        if k > 1 {
            name += &format!(" (mean of {k})");
        }
        if let Ok(t) = xy(x, mean, "x", "y") {
            let mut d = t.data.into_iter();
            out.push(Named { name, x: d.next().unwrap(), y: d.next().unwrap() });
        }
    }
    if out.is_empty() {
        return Err("No spectra found in specDB file".into());
    }
    Ok(Table { columns: vec![], data: vec![], spectra: out, note: None, wavelength: None })
}

// ------------------------------------------------------------------ dispatch

/// X-ray wavelength (K-alpha 1, in angstrom) noted in a diffractometer file.
fn wavelength_of(ext: &str, raw: &[u8]) -> Option<f64> {
    let after = |tag: &str, text: &str| -> Option<f64> {
        let rest = &text[text.find(tag)? + tag.len()..];
        let i = rest.find(|c: char| c.is_ascii_digit()).filter(|i| *i <= 60)?;
        rest[i..].split(|c: char| !c.is_ascii_digit() && c != '.').next()?.parse().ok()
    };
    let head = String::from_utf8_lossy(&raw[..raw.len().min(2000)]);
    let zipped = |stem, ext, tag| { let mut m = Members::new(raw, stem, ext).ok()?; let first = m.1.first()?.clone(); after(tag, &m.text(&first).ok()?) };
    let w = match ext {
        "xrdml" => after("<kAlpha1", &String::from_utf8_lossy(raw)),
        "ras" => after("WAVE_LENGTH_ALPHA1", &String::from_utf8_lossy(raw)),
        "uxd" => after("_WL1", &String::from_utf8_lossy(raw)),
        "rasx" => zipped("MesurementConditions", ".xml", "<WavelengthKalpha1"),
        "brml" => zipped("RawData", ".xml", "<WaveLengthAlpha1"),
        "rd" => f64le(raw, 94).ok(),
        "raw" if raw.starts_with(b"RAW1.01") => f64le(raw, 624).ok(),
        "raw" if raw.starts_with(b"RAW4") => {
            let mut o = 61;
            while !matches!(u32le(raw, o).ok()?, 0 | 160) {
                o += (u32le(raw, o + 4).ok()? as usize).max(8);
            }
            f64le(raw, o + 112).ok()
        }
        _ if head.contains("Anode:") => after("Wavelength:", &head), // the head line of an .xy file from DIFFRAC.EVA
        _ => None,
    }?;
    (w > 0.1 && w < 3.0).then(|| (w * 1e6).round() / 1e6)
}

pub fn parse_file(name: &str, raw: &[u8]) -> Res<Table> {
    let lower = name.to_lowercase();
    let ext = lower.rsplit_once('.').map(|(_, e)| e).unwrap_or("");
    let r = match ext {
        "jdx" | "dx" | "jcm" | "jcamp" => read_jcamp(raw),
        "spc" => read_spc(raw),
        "spa" => read_spa(raw),
        "sp" if raw.starts_with(b"PEP") || raw[..raw.len().min(2000)].contains(&0) => read_sp(raw), // otherwise a text table
        "wdf" => read_wdf(raw),
        "asp" => read_asp(raw),
        "xrdml" => read_xrdml(raw),
        "ras" => read_ras(raw),
        "rasx" => read_rasx(raw),
        "uxd" => read_uxd(raw),
        "rd" => read_rd(raw),
        "brml" => read_brml(raw),
        "raw" if raw.starts_with(b"RAW") || raw[..raw.len().min(2000)].contains(&0) => read_raw(raw), // otherwise a text table
        "asd" => read_asd(raw),
        "mat" => read_specdb(raw),
        "xlsx" | "xls" | "xlsm" | "ods" => parse_excel(raw),
        "cif" => crate::crystal::cif_profile(&String::from_utf8_lossy(raw)).and_then(|(x, y)| xy(x, y, "2theta (Cu Ka, computed)", "Intensity")),
        e if !e.is_empty() && e.chars().all(|c| c.is_ascii_digit()) => if is_asd(raw) { read_asd(raw) } else { read_opus(raw) }, // older ASD files are numbered too
        _ if is_gsas(raw) => read_gsas(raw),
        // text tables: the message already says what is wrong, and the app puts the file name in front
        _ => return parse_text(&decode(raw)).map(|t| Table { wavelength: wavelength_of(ext, raw), ..t }),
    };
    r.map(|t| Table { wavelength: wavelength_of(ext, raw), ..t }).map_err(|e| if e.starts_with("Could not read") { e } else { format!("Could not read {name}: {e}") })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn text_table_with_header_and_decimal_comma() {
        let t = parse_text("# meta line\nShift;Int\n100,5;1,0\n101,5;2,0\n102,5;3,0\n").unwrap();
        assert_eq!(t.columns, vec!["Shift", "Int"]);
        assert_eq!(t.data[0][0], 100.5);
        // a full stop in the header, UTF-16 and quoted cells
        let utf16: Vec<u8> = "\u{feff}Shift cm-1\tInt\n100.5\t1.5\n101.5\t2\n".encode_utf16().flat_map(u16::to_le_bytes).collect();
        for raw in [&b"# Probe 3, 12.05.2026\nShift, cm-1;Int\n100,5;1,5\n101,5;2\n"[..], &utf16, b"\"Shift cm-1\",\"Int\"\n\"100.5\",\"1.5\"\n\"101.5\",\"2\"\n"] {
            let t = parse_file("m.csv", raw).unwrap();
            assert_eq!((t.columns, t.data), (vec!["Shift cm-1".to_string(), "Int".into()], vec![vec![100.5, 101.5], vec![1.5, 2.0]]));
        }
    }
    #[test]
    fn philips_and_gsas() {
        for (v, at) in [(b"V3RD", 250usize), (b"V5RD", 810)] {
            let mut h = vec![0u8; at];
            h[..4].copy_from_slice(v);
            for (o, q) in [(94, 1.54056f64), (214, 0.5), (222, 10.0), (230, 12.0)] {
                h[o..o + 8].copy_from_slice(&q.to_le_bytes());
            }
            h.extend([0u16, 10, 20, 100, 124].iter().flat_map(|q| q.to_le_bytes()));
            let t = parse_file("a.RD", &h).unwrap();
            assert_eq!((t.data, t.wavelength), (vec![vec![10.0, 10.5, 11.0, 11.5, 12.0], vec![0.0, 1.0, 4.0, 100.0, 153.0]], Some(1.54056)));
        }
        for (kind, body) in [("", " 1   153 1   161 1    21"), (" ESD", "     153    12.4     161    12.7      21     4.6"), (" FXYE", "500 153 12.4\n502 161 12.7\n504 21 4.6")] {
            let t = parse_file("a.gss", format!("title\nBANK    1       3       1 CONST        500.00      2.00     0.000     0.000{kind}\n{body}\n").as_bytes()).unwrap();
            assert_eq!(t.data, vec![vec![5.0, 5.02, 5.04], vec![153.0, 161.0, 21.0]], "{kind}");
        }
        assert!(parse_file("a.gss", b"BANK 1 3 1 SLOG 500 2 0 0 FXYE\n1 2 3\n").unwrap_err().contains("SLOG"));
    }

    #[test]
    fn small_formats() {
        let r = read_ras(b"*RAS_INT_START\n10.0 5 1\n10.1 7 2\n10.2 6 1\n*RAS_INT_END\n").unwrap();
        assert_eq!(r.data[1], vec![5.0, 14.0, 6.0]);
        // several ranges / scans / blocks: the first one, with a note
        let asd = |kind: u8, y: &[f64], r: Option<&[f64]>| {
            let mut h = vec![0u8; 484];
            h[..3].copy_from_slice(b"as7");
            (h[186], h[199]) = (kind, 2);
            h[191..195].copy_from_slice(&350f32.to_le_bytes());
            h[195..199].copy_from_slice(&1f32.to_le_bytes());
            h[204..206].copy_from_slice(&(y.len() as u16).to_le_bytes());
            y.iter().for_each(|v| h.extend(v.to_le_bytes()));
            h.extend(if r.is_some() { [255u8; 2] } else { [0; 2] });
            h.extend([0u8; 16]);
            h.extend(if r.is_some() { [3u8, 0] } else { [0; 2] });
            if let Some(r) = r {
                h.extend(b"ref");
                r.iter().for_each(|v| h.extend(v.to_le_bytes()));
            }
            h
        };
        let m = parse_file("a.asd", &asd(1, &[10.0, 20.0, 30.0], Some(&[100.0, 100.0, 60.0]))).unwrap();
        assert!(m.data == [[350.0, 351.0, 352.0], [0.1, 0.2, 0.5]] && m.columns[1] == "Reflectance" && m.note.is_none(), "{m:?}");
        assert!(parse_file("a.000", &asd(0, &[10.0, 20.0, 30.0], None)).unwrap().note.unwrap().contains("raw counts"));
        assert!(read_asd(&asd(2, &[1.0, 2.0, 3.0], None)).unwrap().note.unwrap().contains("radiance"));
        let two = |t: &Table| t.note.as_deref().is_some_and(|n| n.contains("2 spectra"));
        let m = read_uxd(b"_STEPSIZE=0.5\n_START=10\n_COUNTS\n1 2\n3 4\n_STEPSIZE=1\n_START=50\n_COUNTS\n9 9\n9 9\n").unwrap();
        assert!(m.data == [[10.0, 10.5, 11.0, 11.5], [1.0, 2.0, 3.0, 4.0]] && two(&m), "{m:?}");
        let m = read_uxd(b"_START=10\n_2THETACOUNTS\n10 5\n11 7\n12 6\n").unwrap();
        assert!(m.data == [[10.0, 11.0, 12.0], [5.0, 7.0, 6.0]] && m.note.is_none(), "{m:?}");
        let scan = |a, b, y: &str, att: &str| format!(r#"<scan><dataPoints><positions axis="2Theta"><startPosition>{a}</startPosition><endPosition>{b}</endPosition></positions>{att}<counts>{y}</counts></dataPoints></scan>"#);
        let m = read_xrdml(format!(r#"<m xmlns="http://x">{}{}</m>"#, scan(10, 12, "1 3 1", "<beamAttenuationFactors>1 100 1</beamAttenuationFactors>"), scan(50, 52, "7 7 7", "")).as_bytes()).unwrap();
        assert!(m.data == [[10.0, 11.0, 12.0], [1.0, 300.0, 1.0]] && two(&m), "{m:?}");
        let jdx = |unit: &str, pts: &str| format!("##TITLE=t\n##JCAMP-DX=4.24\n##DATA TYPE=INFRARED SPECTRUM\n##XUNITS={unit}\n##YUNITS=ABSORBANCE\n##XYPOINTS=(XY..XY)\n{pts}\n##END=\n");
        let m = read_jcamp(jdx("MICROMETERS", "2.5 1\n5 2\n10 3").as_bytes()).unwrap();
        assert!(m.data == [[1000.0, 2000.0, 4000.0], [3.0, 2.0, 1.0]] && m.note.is_some(), "{m:?}");
        let m = read_jcamp(format!("##TITLE=l\n##JCAMP-DX=4.24\n##DATA TYPE=LINK\n##BLOCKS=3\n{}{}##END=\n", jdx("1/CM", "400 1\n500 2\n600 3"), jdx("1/CM", "700 1\n800 2\n900 3")).as_bytes()).unwrap();
        assert!(m.data[0] == [400.0, 500.0, 600.0] && two(&m), "{m:?}");
        let u = read_uxd(b"_STEPSIZE = 0.5\n_START = 10\n_COUNTS\n1 2 3 4\n5 6\n").unwrap();
        assert_eq!(*u.data[0].last().unwrap(), 12.5);
        let x = read_xrdml(br#"<xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5"><xrdMeasurement><scan><dataPoints><positions axis="2Theta" unit="deg"><startPosition>10</startPosition><endPosition>20</endPosition></positions><intensities unit="counts">1 2 3 9 3 2 1 1 1 1 1</intensities></dataPoints></scan></xrdMeasurement></xrdMeasurements>"#).unwrap();
        assert_eq!(x.data[0][3], 13.0);
        assert_eq!(x.data[1][3], 9.0);
    }
    #[test]
    fn wavelength_old_spc_and_sp() {
        for (n, raw, w) in [("xrdml", &br#"<usedWavelength intended="K-Alpha 1"><kAlpha1 unit="Angstrom">1.7890100</kAlpha1>"#[..], Some(1.78901)), ("xrdml", b"<scan/>", None), ("txt", b"10 1.5406\n11 2\n", None),
            ("xy", b"'Id: \"s\" Anode: \"Co\" Wavelength: \"1.78897\" X: \"4.7\"\n20 4\n", Some(1.78897)), ("uxd", b"_WL_UNIT='A'\n_WL1=0.709300\n", Some(0.7093)),
            ("ras", b"*MEAS_COND_XG_WAVE_LENGTH_ALPHA1 \"1.540593\"\r\n", Some(1.540593))] {
            assert_eq!(wavelength_of(n, raw), w, "{n}");
        }
        let y = [3i32 << 20, -(5 << 20), 7];
        let mut o = vec![0u8, 0x4D, 32, 0];
        [3f32, 4000.0, 3998.0].iter().for_each(|v| o.extend(v.to_le_bytes()));
        o.resize(256, 0);
        y.iter().for_each(|v| o.extend(((*v as u32).rotate_left(16)).to_le_bytes()));
        let t = parse_file("a.spc", &o).unwrap();
        assert!(t.data == [[4000.0, 3999.0, 3998.0], [(3 << 20) as f64, -(5 << 20) as f64, 7.0]], "{t:?}");
        let mut b = Vec::new();
        b.extend((-29838i16).to_le_bytes()); b.extend(18i32.to_le_bytes()); b.extend([0, 0]);
        [4000f64, 3998.0].iter().for_each(|v| b.extend(v.to_le_bytes()));
        b.extend((-29828i16).to_le_bytes()); b.extend(30i32.to_le_bytes()); b.extend([0; 6]);
        [0.1f64, 0.2, 0.3].iter().for_each(|v| b.extend(v.to_le_bytes()));
        let mut f = b"PEPE".to_vec();
        f.resize(44, 0);
        f.extend(120i16.to_le_bytes()); f.extend((b.len() as i32).to_le_bytes()); f.extend(b);
        assert_eq!(parse_file("a.sp", &f).unwrap().data, [[4000.0, 3999.0, 3998.0], [0.1, 0.2, 0.3]]);
        assert_eq!(parse_file("t.sp", b"10 5\n11 7\n12 6\n").unwrap().data[1], [5.0, 7.0, 6.0]);
    }
    #[test]
    fn diffractometer_files() {
        use std::io::Write;
        let zipped = |files: &[(&str, &str)]| {
            let mut z = zip::ZipWriter::new(std::io::Cursor::new(Vec::new()));
            for (n, t) in files {
                z.start_file(*n, zip::write::SimpleFileOptions::default()).unwrap();
                z.write_all(t.as_bytes()).unwrap();
            }
            z.finish().unwrap().into_inner()
        };
        let two = |t: &Table| t.note.as_deref().is_some_and(|n| n.contains("2 spectra"));
        let r = parse_file("a.rasx", &zipped(&[("Data1/Profile0.txt", "50 1 1\n51 1 1\n52 1 1"), ("Data0/Profile0.txt", "\u{feff}10.0\t5\t1\r\n10.1\t7\t2\r\n10.2\t6\t1\r\n")])).unwrap();
        assert!(r.data == [[10.0, 10.1, 10.2], [5.0, 14.0, 6.0]] && two(&r), "{r:?}");
        let view = |kind: &str, start: u8, inner: &str| format!(r#"<RawDataView xsi:type="{kind}" Start="{start}" Length="1">{inner}</RawDataView>"#);
        let brml = |rows: &str, more: &str| format!(r#"<RawData xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"><DataRoute>{rows}<DataViews>{}{}{}{more}</DataViews></DataRoute></RawData>"#,
            view("VaryingRawDataView", 2, r#"<Varying><FieldDefinitions FieldName="TwoTheta"/><FieldDefinitions FieldName="Theta"/></Varying>"#),
            view("RecordedRawDataView", 4, r#"<Recording LogicName="Time" Category="Time"/>"#), view("RecordedRawDataView", 5, r#"<Recording LogicName="ScanCounter"/>"#));
        let r = parse_file("a.brml", &zipped(&[("Experiment0/RawData0.xml", &brml("<Datum>1,1,10,5,.2,7</Datum><Datum>1,1,11,5.5,.2,9</Datum><Datum>1,1,12,6,.2,8</Datum>", ""))])).unwrap();
        assert!(r.data == [[10.0, 11.0, 12.0], [7.0, 9.0, 8.0]] && r.note.is_none(), "{r:?}");
        let e = parse_file("a.brml", &zipped(&[("Experiment0/RawData0.xml", &brml("<Datum>1,1,10,5,.2,7</Datum>", &view("ExternallyRecordedRawDataView", 0, "")))])).unwrap_err();
        assert!(e.contains("detector frames"), "{e}");
        let raw1 = |start: f64, y: [f32; 3]| {
            let mut h = vec![0u8; 304];
            h[..4].copy_from_slice(&304u32.to_le_bytes());
            h[4..8].copy_from_slice(&3u32.to_le_bytes());
            h[16..24].copy_from_slice(&start.to_le_bytes());
            h[176..184].copy_from_slice(&0.5f64.to_le_bytes());
            y.iter().for_each(|v| h.extend(v.to_le_bytes()));
            h
        };
        let mut b = b"RAW1.01\0\x01\0\0\0\x02\0\0\0".to_vec();
        b.resize(712, 0);
        b.extend([raw1(10.0, [1.0, 5.0, 2.0]), raw1(50.0, [9.0; 3])].concat());
        let r = parse_file("a.raw", &b).unwrap();
        assert!(r.data == [[10.0, 10.5, 11.0], [1.0, 5.0, 2.0]] && two(&r), "{r:?}");
        assert!(parse_file("a.raw", &b[..1020]).is_err());
        let raw4 = |start: f64, y: [f32; 3]| {
            let mut h = vec![0u8; 180];
            h[72..80].copy_from_slice(&start.to_le_bytes());
            h[80..88].copy_from_slice(&0.5f64.to_le_bytes());
            (h[88], h[136], h[140]) = (3, 8, 20);
            y.iter().for_each(|v| { h.extend(v.to_le_bytes()); h.extend([1, 0, 0, 0]) });
            h
        };
        let mut b = b"RAW4.00".to_vec();
        b.resize(61, 0);
        b.extend(b"\x0a\0\0\0\x0c\0\0\0USER");
        b.extend(raw4(10.0, [1.0, 5.0, 2.0]));
        assert!(parse_file("a.raw", &b).unwrap().note.is_none());
        b.extend(raw4(50.0, [9.0; 3]));
        let r = parse_file("a.raw", &b).unwrap();
        assert!(r.data == [[10.0, 10.5, 11.0], [1.0, 5.0, 2.0]] && two(&r), "{r:?}");
        assert_eq!(parse_file("t.raw", b"10 5\n11 7\n12 6\n").unwrap().data[1], [5.0, 7.0, 6.0]);
        // real files on this computer, if any: print what was read, for comparison with the Python version
        for f in std::env::var("WAVENUM_FILES").unwrap_or_default().split(';').filter(|f| !f.is_empty()) {
            match parse_file(f, &std::fs::read(f).unwrap()) {
                Ok(t) => println!("{f} {} {:?} {:?} {:.6} {:?}", t.data[0].len(), t.data[0][0], t.data[0].last(), t.data[1].iter().sum::<f64>(), (t.note, t.wavelength)),
                Err(e) => println!("{f} {}", e.replace(f, "")),
            }
        }
    }
    #[test]
    fn specdb_samples() {
        // local specDB exports, if any (none are in the repository): each must read with named spectra
        let d = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../samples");
        let Ok(dir) = std::fs::read_dir(d) else { return };
        for e in dir.flatten() {
            let name = e.file_name().to_string_lossy().to_lowercase();
            if !(name.contains("specdb") && name.ends_with(".mat")) { continue }
            let t = read_specdb(&std::fs::read(e.path()).unwrap()).unwrap();
            assert!(!t.spectra.is_empty() && t.spectra.iter().all(|s| !s.name.is_empty()), "{name}");
        }
    }
    #[test]
    fn commented_csv() {
        // Wavenum's own processed-data export starts with '#' lines
        let t = parse_file("a_processed.csv", b"# Wavenum 0.13.4, Raman spectrum a\n# processing: Smoothing (window 11)\nx,y\n100,1\n200,2\n300,3\n").unwrap();
        assert_eq!(t.data[0], vec![100.0, 200.0, 300.0]);
        assert_eq!(t.data.last().unwrap(), &vec![1.0, 2.0, 3.0]);
        // with the UTF-8 byte-order mark that Wavenum's CSV exports carry for Excel
        for raw in [&b"\xef\xbb\xbf# W\nx,y\n100,1\n200,2\n"[..], &b"\xef\xbb\xbfx,y\n100,1\n200,2\n"[..]] {
            assert_eq!(parse_file("b.csv", raw).unwrap().data[0], vec![100.0, 200.0]);
        }
        // Wavenum's all-spectra export: header names with spaces, a shorter spectrum leaves empty cells
        let t = parse_file("all.csv", b"# W\nqz x,qz y,cal x,cal y\n100,1,100,2\n200,3,200,4\n").unwrap();
        assert_eq!(t.columns, vec!["qz x", "qz y", "cal x", "cal y"]);
        // whitespace-separated files still split on spaces
        assert_eq!(parse_file("c.txt", b"100 1\n200 2\n").unwrap().data[1], vec![1.0, 2.0]);
        // spectra of different lengths: the shorter one's cells are empty, nothing is lost
        let t = parse_file("all.csv", b"a x,a y,b x,b y\n100,1,100,2\n200,3,,\n300,5,,\n").unwrap();
        assert_eq!(t.columns.len(), 4);
        assert_eq!(t.data[1], vec![1.0, 3.0, 5.0]);
        assert!(t.data[3][0] == 2.0 && t.data[3][1].is_nan() && t.data[3][2].is_nan());
        let t = parse_file("all.csv", b"a x,a y,b x,b y\n100,1,100,2\n,,200,4\n").unwrap();
        assert_eq!(t.data[2], vec![100.0, 200.0]);
        // separators mixed with spaces, decimal commas with space-separated columns, doubled tabs
        for (raw, cols) in [
            (&b"100 1;\n200 2;\n"[..], vec![vec![100.0, 200.0], vec![1.0, 2.0]]),
            (&b"100.0, 1.0 5.0\n200.0, 2.0 6.0\n"[..], vec![vec![100.0, 200.0], vec![1.0, 2.0], vec![5.0, 6.0]]),
            (&b"100,5 1,2\n101,5 2\n"[..], vec![vec![100.5, 101.5], vec![1.2, 2.0]]),
            (&b"x\ty\n\t100\t\t1\n\t200\t\t2\n"[..], vec![vec![100.0, 200.0], vec![1.0, 2.0]]),
        ] {
            let t = parse_file("m.txt", raw).unwrap();
            assert_eq!(t.data, cols);
            assert!(t.columns.len() == cols.len() && (raw[0] != b'x' || t.columns == vec!["x", "y"]));
        }
        // a trailing separator is not an extra column, and the header still names the columns
        let t = parse_file("d.csv", b"x,y,\n1,2,\n3,4,\n").unwrap();
        assert_eq!(t.columns, vec!["x", "y"]);
        assert_eq!(t.data, vec![vec![1.0, 3.0], vec![2.0, 4.0]]);
    }
    #[test]
    fn jcamp_asdf() {
        // SQZ / DIF / DUP: values 1 2 3 4 4 4 5 ; line 2 starts with the y-check value
        let j = "##TITLE=t\n##XUNITS=1/CM\n##YUNITS=ABS\n##FIRSTX=1\n##LASTX=7\n##NPOINTS=7\n##YFACTOR=1\n##XYDATA=(X++(Y..Y))\n1 AJJJ%T\n6 DJ\n##END=\n";
        let t = read_jcamp(j.as_bytes()).unwrap();
        assert_eq!(t.data[1], vec![1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 5.0]);
        assert_eq!(t.data[0][6], 7.0);
        // (XY..XY) pairs under ##XYDATA, written in descending x
        let p = read_jcamp(b"##TITLE=p
##XUNITS=1/CM
##YUNITS=A
##YFACTOR=2
##XYDATA=(XY..XY)
4000, 0.1
3998, 0.2 3996, 0.4
##END=
").unwrap();
        assert_eq!(p.data[0], vec![3996.0, 3998.0, 4000.0]);
        assert_eq!(p.data[1], vec![0.8, 0.4, 0.2]);
    }
}
