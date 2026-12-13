//! Reader for Spectragryph spectral database files (.sgdr). Port of backend/sgd.py.
//! Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
//!
//! The format is undocumented; the layout was worked out from the files.
//!   file header: str16 'SGSpecDB', ..., int32 K @0x12 (category fields per record), int32 count @0x16
//!   per record:  int32 idx, str16 tag, K x int32 category indexes (first = method:
//!                0 UV-VIS, 1 NIR, 2 FTIR, 3 Raman, ...), then a record header and n float64 Y.
//!   record header: 0x000 ShortString source path, 0x100 ShortString title, 0x233 ShortString x label,
//!   ... float64 x0, dx ... three float64 -1.0, int32 n, then Y. n is found by its signature (the three
//!   -1.0 doubles). File format (float64 @0x0A): 32 -> Y starts 0x30 after n; 64 -> Y starts 0x38 after n
//!   and is followed by four string lists (per-record metadata). X is uniform: x[i] = x0 + i*dx.

use crate::util::Res;

pub struct Record {
    pub method: i32,
    pub title: String,
    pub xlabel: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

const WIN: usize = 0x460;

fn i32_at(b: &[u8], o: usize) -> Option<i32> {
    b.get(o..o + 4).map(|s| i32::from_le_bytes(s.try_into().unwrap()))
}
fn u16_at(b: &[u8], o: usize) -> Option<u16> {
    b.get(o..o + 2).map(|s| u16::from_le_bytes(s.try_into().unwrap()))
}
fn f64_at(b: &[u8], o: usize) -> Option<f64> {
    b.get(o..o + 8).map(|s| f64::from_le_bytes(s.try_into().unwrap()))
}

fn sstr(b: &[u8], o: usize) -> String {
    let n = b.get(o).copied().unwrap_or(0) as usize;
    b.get(o + 1..o + 1 + n).map(|s| s.iter().map(|&c| c as char).collect()).unwrap_or_default() // latin-1
}

fn locate(b: &[u8], s: usize) -> Option<(usize, usize, f64, f64)> {
    let neg3: Vec<u8> = [-1.0f64; 3].iter().flat_map(|v| v.to_le_bytes()).collect();
    let end = (s + WIN).min(b.len());
    let mut o = s + 0x340;
    while o + 24 <= end {
        if b[o..o + 24] == neg3[..] {
            let p = o + 24;
            let n = i32_at(b, p)?;
            if (2..=2_000_000).contains(&n) && p >= 0x50 {
                let (z1, z2, one) = (f64_at(b, p - 0x30)?, f64_at(b, p - 0x28)?, f64_at(b, p - 0x20)?);
                let back = if one == 1.0 && z1 == 0.0 && z2 == 0.0 { 0x50 } else { 0x28 };
                let (x0, dx) = (f64_at(b, p - back)?, f64_at(b, p - back + 8)?);
                if x0.is_finite() && dx.is_finite() && dx != 0.0 && x0.abs() < 1e7 && dx.abs() < 1e5 {
                    return Some((p, n as usize, x0, dx));
                }
            }
        }
        o += 1;
    }
    None
}

pub fn read_sgdr(b: &[u8]) -> Res<Vec<Record>> {
    if b.get(2..10) != Some(b"SGSpecDB") {
        return Err("not a Spectragryph database".into());
    }
    let k_cat = i32_at(b, 0x12).ok_or("truncated")? as usize;
    let count = i32_at(b, 0x16).ok_or("truncated")? as usize;
    let fmt = f64_at(b, 0x0A).ok_or("truncated")?;
    let gap = if fmt <= 32.0 { 0x30 } else { 0x38 };
    let start = |p: usize| -> Option<usize> {
        let s = p + 6 + u16_at(b, p + 4)? as usize + 4 * k_cat;
        (s + 0x3A0 < b.len()).then_some(s)
    };
    let mut out = Vec::new();
    let mut p = 0x1A;
    loop {
        let loc = start(p).and_then(|s| locate(b, s).map(|l| (s, l)));
        let Some((s, (n_at, n, x0, dx))) = loc else {
            if out.len() + 1 < count {
                return Err(format!("lost sync at record {} (offset {p:#x})", out.len()));
            }
            return Ok(out);
        };
        let ys = n_at + gap;
        if ys + 8 * n > b.len() {
            return Err("record runs past the end of the file".into());
        }
        let y: Vec<f64> = (0..n).map(|i| f64_at(b, ys + 8 * i).unwrap()).collect();
        let method = if k_cat > 0 { i32_at(b, s - 4 * k_cat).unwrap_or(-1) } else { -1 };
        out.push(Record { method, title: sstr(b, s + 0x100), xlabel: sstr(b, s + 0x233), x: (0..n).map(|i| x0 + dx * i as f64).collect(), y });
        p = ys + 8 * n;
        if fmt > 32.0 {
            for _ in 0..4 {
                let Some(c) = u16_at(b, p) else { return Ok(out) };
                p += 2;
                for _ in 0..c {
                    p += 2 + u16_at(b, p).unwrap_or(0) as usize;
                }
            }
        }
    }
}
