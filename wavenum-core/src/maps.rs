//! Renishaw WiRE .wdf maps for the Map tab (text maps and images are read in the interface).
//! Same payload as backend/maps.py: u32 header length, JSON header {name, axis, px, py, count},
//! padding to 4 bytes, float32 spectra. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
//!
//! Layout (as read by renishawWiRE): blocks of [4-char name, u32 uid, u64 size]. WDF1 header: points per
//! spectrum u32 @0x3C, capacity u64 @0x40, count u64 @0x48, x-list length u32 @0x58, origin-list count
//! u32 @0x5C. DATA: float32 spectra after the 16-byte block header. XLST: u32 type, u32 unit, float32 axis.
//! ORGN: lists from offset 0x14, each [u32 type (bit 31 = flag), u32 unit, 16-byte label, capacity x f64];
//! type 3 = X, 4 = Y (type 11, time, is stored as i64 and skipped here).

use crate::util::Res;

fn u32at(b: &[u8], o: usize) -> Res<u32> {
    b.get(o..o + 4).map(|s| u32::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "file truncated".into())
}
fn u64at(b: &[u8], o: usize) -> Res<u64> {
    b.get(o..o + 8).map(|s| u64::from_le_bytes(s.try_into().unwrap())).ok_or_else(|| "file truncated".into())
}

fn blocks(b: &[u8]) -> Vec<([u8; 4], usize, usize)> {
    let mut out = Vec::new();
    let mut p = 0usize;
    while p + 16 <= b.len() {
        let name: [u8; 4] = b[p..p + 4].try_into().unwrap();
        let Ok(size) = u64at(b, p + 8) else { break };
        let size = size as usize;
        if size < 16 || p + size > b.len() {
            break;
        }
        out.push((name, p, size));
        p += size;
    }
    out
}

pub fn encode(name: &str, axis: &[f64], px: &[f64], py: &[f64], spectra: &[f32]) -> Vec<u8> {
    let head = serde_json::json!({ "name": name, "axis": axis, "px": px, "py": py, "count": px.len() }).to_string().into_bytes();
    let pad = (4 - (4 + head.len()) % 4) % 4;
    let mut out = Vec::with_capacity(4 + head.len() + pad + spectra.len() * 4);
    out.extend((head.len() as u32).to_le_bytes());
    out.extend(&head);
    out.extend(std::iter::repeat(b' ').take(pad));
    for v in spectra {
        out.extend(v.to_le_bytes());
    }
    out
}

pub fn wdf_map(name: &str, b: &[u8]) -> Res<Vec<u8>> {
    if b.get(0..4) != Some(b"WDF1") {
        return Err("Not a Renishaw WDF file".into());
    }
    let pps = u32at(b, 0x3C)? as usize;
    let capacity = u64at(b, 0x40)? as usize;
    let count = u64at(b, 0x48)? as usize;
    let xlen = u32at(b, 0x58)? as usize;
    let norigin = u32at(b, 0x5C)? as usize;
    let bl = blocks(b);
    let find = |n: &[u8; 4]| bl.iter().find(|x| &x.0 == n).map(|x| (x.1, x.2));
    let (dpos, dsize) = find(b"DATA").ok_or("WDF file has no DATA block")?;
    let (xpos_blk, _) = find(b"XLST").ok_or("WDF file has no XLST block")?;
    let n = count.min((dsize - 16) / (4 * pps.max(1)));
    let s = pps.min(xlen);
    let f32at = |o: usize| u32at(b, o).map(f32::from_bits);
    let axis: Vec<f64> = (0..s).map(|i| f32at(xpos_blk + 24 + 4 * i).map(|v| v as f64)).collect::<Res<_>>()?;
    let mut spectra = Vec::with_capacity(n * s);
    for i in 0..n {
        for k in 0..s {
            spectra.push(f32at(dpos + 16 + 4 * (i * pps + k))?);
        }
    }
    let (mut px, mut py) = ((0..n).map(|i| i as f64).collect::<Vec<_>>(), vec![0.0; n]);
    let (mut hx, mut z) = (false, None);
    if let Some((opos, _)) = find(b"ORGN") {
        let inc = 0x18 + 8 * capacity;
        for l in 0..norigin {
            let start = opos + 0x14 + l * inc;
            let typ = u32at(b, start)? & 0x7FFF_FFFF;
            if (3..=5).contains(&typ) {
                let vals: Vec<f64> = (0..n).map(|i| u64at(b, start + 0x18 + 8 * i).map(f64::from_bits)).collect::<Res<_>>()?;
                match typ { 3 => { px = vals; hx = true } 4 => py = vals, _ => z = Some(vals) }
            }
        }
    }
    let flat = |v: &[f64]| v.iter().all(|&a| a == v[0]);
    if let Some(z) = z {
        if !hx || (flat(&px) && flat(&py)) { px = z } // depth scan: Z is the path coordinate
    }
    let stem = name.rsplit_once('.').map(|x| x.0).unwrap_or(name);
    Ok(encode(stem, &axis, &px, &py, &spectra))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn payload_layout() {
        let b = encode("t", &[1.0, 2.0, 3.0], &[0.0, 1.0], &[0.0, 0.0], &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        let hl = u32::from_le_bytes(b[0..4].try_into().unwrap()) as usize;
        let off = 4 + hl + (4 - (4 + hl) % 4) % 4;
        assert_eq!(off % 4, 0);
        assert_eq!(f32::from_le_bytes(b[off + 20..off + 24].try_into().unwrap()), 6.0);
    }
}
