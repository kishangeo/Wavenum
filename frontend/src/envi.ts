// ENVI files (a .hdr text header plus a binary data file), the common format of remote-sensing cubes (CRISM, M3, IIRS, airborne
// spectrometers) and of spectral libraries (.sli). Read in the browser piece by piece, so large cubes never upload.
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import type { SpecMap } from './maps'
import type { Named } from './specdb'
import type { Technique } from './store'

const LIMIT = 60e6 // values kept in memory (240 MB); larger cubes are averaged over blocks of pixels
export const isEnviData = (name: string) => /\.(img|bsq|bil|bip|sli|cub|qub|raw)$/i.test(name)

/** Header fields, keys in lower case; {lists} without their braces. */
export function enviHeader(text: string): Record<string, string> {
  if (!/^\s*ENVI/.test(text)) throw new Error('Not an ENVI header (.hdr): it must start with “ENVI”')
  const h: Record<string, string> = {}
  for (const m of text.matchAll(/^[ \t]*([^={}\r\n]+?)[ \t]*=[ \t]*(\{[^}]*\}|[^\r\n]*)/gm)) h[m[1].toLowerCase()] = m[2].replace(/^\{|\}$/g, '').trim()
  return h
}
const list = (s?: string) => (s ? s.split(',').map(t => t.trim()).filter(Boolean) : [])

type Kind = { size: number; get: (d: DataView, o: number, le: boolean) => number }
const KINDS: Record<string, Kind> = {
  1: { size: 1, get: (d, o) => d.getUint8(o) }, 2: { size: 2, get: (d, o, l) => d.getInt16(o, l) }, 3: { size: 4, get: (d, o, l) => d.getInt32(o, l) },
  4: { size: 4, get: (d, o, l) => d.getFloat32(o, l) }, 5: { size: 8, get: (d, o, l) => d.getFloat64(o, l) },
  12: { size: 2, get: (d, o, l) => d.getUint16(o, l) }, 13: { size: 4, get: (d, o, l) => d.getUint32(o, l) },
}

function common(h: Record<string, string>, file: Blob, technique: Technique) {
  const int = (k: string) => { const v = parseInt(h[k]); if (!(v > 0)) throw new Error(`The ENVI header has no “${k}”`); return v }
  const samples = int('samples'), lines = int('lines'), bands = int('bands')
  const kind = KINDS[h['data type']]
  if (!kind) throw new Error(`ENVI data type ${h['data type'] ?? '(missing)'} is not supported`)
  const offset = parseInt(h['header offset'] ?? '0') || 0
  if (file.size < offset + samples * lines * bands * kind.size)
    throw new Error(`The data file is smaller than its header says (${(file.size / 1e6).toFixed(1)} of ${((offset + samples * lines * bands * kind.size) / 1e6).toFixed(1)} MB): incomplete download, or not the file that belongs to this header`)
  const ignore = h['data ignore value'] === undefined ? NaN : parseFloat(h['data ignore value'])
  const scale = parseFloat(h['reflectance scale factor'] ?? '1') || 1
  const vnir = technique === 'vnir'
  const value = (v: number) => (v === ignore || Math.abs(v) > 1e30 || (vnir && (v <= -999 || (v / scale >= 65535))) ? NaN : v / scale)
  return { samples, lines, bands, kind, offset, le: (h['byte order'] ?? '0').trim() !== '1', value }
}

/** Wavelengths in the units of the technique (µm for reflectance), one per band. */
function axisOf(h: Record<string, string>, n: number, technique: Technique) {
  const w = list(h['wavelength']).map(Number)
  if (w.length !== n || w.some(v => !Number.isFinite(v))) throw new Error('The ENVI header lists no wavelength for each band, so this is not a spectral cube Wavenum can use')
  if (technique !== 'vnir') return w
  const u = (h['wavelength units'] ?? '').toLowerCase(), max = Math.max(...w)
  return /wavenumber|cm/.test(u) ? w.map(v => 1e4 / v) : /nano|^nm/.test(u) || max > 100 ? w.map(v => v / 1000) : w
}

/** ENVI spectral library: one spectrum per line. */
export async function readEnviLibrary(h: Record<string, string>, file: Blob, technique: Technique): Promise<Named[]> {
  const { samples, lines, kind, offset, le, value } = common(h, file, technique)
  const w = axisOf(h, samples, technique), names = list(h['spectra names'])
  const d = new DataView(await file.slice(offset, offset + samples * lines * kind.size).arrayBuffer())
  return Array.from({ length: lines }, (_, k) => {
    const y = w.map((_, i) => value(kind.get(d, (k * samples + i) * kind.size, le))), ok = y.map(Number.isFinite)
    return { name: names[k] ?? `spectrum ${k + 1}`, x: w.filter((_, i) => ok[i]), y: y.filter((_, i) => ok[i]) }
  }).filter(s => s.x.length >= 3)
}

// Chandrayaan-2 IIRS: bands ISRO lists as invalid or at the joins of the order-sorting filter at every exposure (archive SIS,
// Appendix H); its headers do not mark them. ponytail: bands saturated only at exposures e2-e4 (6 % of the files) stay in.
const IIRS_BAD = [[1, 6], [29, 34], [69, 75], [162, 171], [252, 256]]

/** ENVI image cube -> spectral map. `progress` gets 0-1. */
export async function readEnviCube(name: string, h: Record<string, string>, file: Blob, technique: Technique, progress: (f: number) => void = () => {}): Promise<{ map: SpecMap; note: string }> {
  const { samples, lines, bands, kind, offset, le, value } = common(h, file, technique)
  const w = axisOf(h, bands, technique)
  const iirs = bands === 256 && /\bIIRS\b/.test(h['description'] ?? '')
  const bbl = iirs && !h['bbl'] ? w.map((_, i) => (IIRS_BAD.some(([a, b]) => i + 1 >= a && i + 1 <= b) ? 0 : 1)) : list(h['bbl']).map(Number)
  // good bands in ascending order of wavelength, each wavelength once
  const use = w.map((_, i) => i).filter(i => bbl.length !== bands || bbl[i] !== 0).sort((a, b) => w[a] - w[b]).filter((b, i, u) => !i || w[b] > w[u[i - 1]])
  if (use.length < 5) throw new Error('This cube has fewer than 5 usable bands')
  const pos = new Int32Array(bands).fill(-1)
  use.forEach((b, k) => (pos[b] = k))
  const bin = Math.max(1, Math.ceil(Math.sqrt((samples * lines * use.length) / LIMIT)))
  const nx = Math.ceil(samples / bin), ny = Math.ceil(lines / bin), s = use.length
  const cube = new Float32Array(nx * ny * s), count = new Uint16Array(nx * ny * s)
  const add = (line: number, sample: number, band: number, v: number) => {
    const k = pos[band]
    if (k < 0 || Number.isNaN(v)) return
    const p = ((ny - 1 - Math.floor(line / bin)) * nx + Math.floor(sample / bin)) * s + k // the first line is the top of the image
    cube[p] += v
    count[p]++
  }
  // bsq: band after band; bil and bip: line after line. Read about 16 MB at a time.
  const il = (h['interleave'] ?? 'bsq').toLowerCase()
  if (!['bsq', 'bil', 'bip'].includes(il)) throw new Error(`ENVI interleave “${il}” is not supported (bsq, bil or bip)`)
  const outer = il === 'bsq' ? bands : lines, inner = il === 'bsq' ? samples * lines : samples * bands
  const step = Math.max(1, Math.floor(16e6 / (inner * kind.size)))
  for (let a = 0; a < outer; a += step) {
    const b = Math.min(outer, a + step)
    const d = new DataView(await file.slice(offset + a * inner * kind.size, offset + b * inner * kind.size).arrayBuffer())
    for (let q = a; q < b; q++) for (let j = 0; j < inner; j++) {
      const v = value(kind.get(d, ((q - a) * inner + j) * kind.size, le))
      if (il === 'bsq') add(Math.floor(j / samples), j % samples, q, v)
      else if (il === 'bil') add(q, j % samples, Math.floor(j / samples), v)
      else add(q, Math.floor(j / bands), j % bands, v)
    }
    progress(b / outer)
  }
  // Fill values: bands missing in most measured pixels go; other gaps are bridged; pixels with under half their bands are blank.
  const np = nx * ny, has = new Float64Array(s)
  let measured = 0
  for (let p = 0; p < np; p++) {
    let n = 0, any = false
    for (let k = 0; k < s; k++) if (count[p * s + k]) { n++; if (cube[p * s + k]) any = true }
    if (!any) count.fill(0, p * s, (p + 1) * s) // zero in every band: the empty border of a rotated strip, not a measurement
    if (!any || n < s / 2) continue
    measured++
    for (let k = 0; k < s; k++) if (count[p * s + k]) has[k]++
  }
  if (!measured) throw new Error('Every pixel of this cube is marked as missing')
  const good = use.map((_, k) => k).filter(k => has[k] >= measured / 2), t = good.length
  const out = new Float32Array(np * t).fill(NaN)
  const wg = good.map(k => w[use[k]])
  for (let p = 0; p < np; p++) {
    const at = good.map((k, i) => (count[p * s + k] ? i : -1)).filter(i => i >= 0)
    if (at.length < t / 2) continue
    for (const i of at) out[p * t + i] = cube[p * s + good[i]] / count[p * s + good[i]]
    if (at.length === t) continue
    for (let i = 0, j = 0; i < t; i++) {
      while (j < at.length && at[j] < i) j++
      if (at[j] === i) continue
      const l = at[j - 1], r = at[j]
      out[p * t + i] = l === undefined ? out[p * t + r] : r === undefined ? out[p * t + l]
        : out[p * t + l] + ((wg[i] - wg[l]) / (wg[r] - wg[l])) * (out[p * t + r] - out[p * t + l])
    }
  }
  const dropped = bands - t
  const note = [bin > 1 ? `averaged over ${bin} × ${bin} pixels to fit in memory` : '', dropped ? `${dropped} of ${bands} bands left out (marked bad, empty or repeated)` : '',
    iirs ? 'IIRS: do not rely on the 1 µm band or on reflectance beyond 2.5 µm (see the manual)' : ''].filter(Boolean).join('; ')
  const c = (n: number) => Array.from({ length: n }, (_, i) => i * bin)
  return { map: { name, technique, nx, ny, x: c(nx), y: c(ny), axis: Float64Array.from(wg), cube: out, unit: 'pixels' }, note }
}
