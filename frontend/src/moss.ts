// 57Fe Moessbauer spectra: sites as Lorentzian singlets, doublets and sextets, fitted by least squares.
// The areas and a straight background are linear and solved exactly at every step; only positions, splittings, fields and
// widths are searched (variable projection with Levenberg-Marquardt).
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

export type SiteKind = 'singlet' | 'doublet' | 'sextet'
/** d: isomer shift; q: quadrupole splitting (doublet) or shift 2ε (sextet), mm/s; b: hyperfine field, T; w: line FWHM, mm/s. */
export type Site = { name: string; kind: SiteKind; d: number; q: number; b: number; w: number; fixed?: boolean }
/** note: why this site should not be trusted, if so */
export type SiteFit = Site & { area: number; note: string; err: { d: number; q: number; b: number; w: number; area: number } }
export type MossFit = { sites: SiteFit[]; x: number[]; fit: number[]; background: number[]; components: number[][]; residual: number[]; r2: number; chi2: number; down: boolean }

// Zeeman positions of lines 1-3 per tesla, from the nuclear moments (ground 0.09044, excited -0.1549 nuclear magnetons) at 14.4129 keV
const Z = [0.160876, 0.093162, 0.025448]
const lines = (s: Site): [number, number][] =>  // position, share of the area
  s.kind === 'singlet' ? [[s.d, 1]]
    : s.kind === 'doublet' ? [[s.d - s.q / 2, 0.5], [s.d + s.q / 2, 0.5]]
      : Z.flatMap((z, i) => { const e = i ? -s.q / 2 : s.q / 2, a = (3 - i) / 12; return [[s.d + e - z * s.b, a], [s.d + e + z * s.b, a]] as [number, number][] })

const shape = (s: Site, x: number[]) => {
  const l = lines(s), h = s.w / 2
  return x.map(v => l.reduce((t, [p, a]) => t + (a * h) / Math.PI / ((v - p) ** 2 + h * h), 0))
}

/** Solves A p = b (symmetric, Cholesky with a tiny ridge); null if singular. With b omitted, the inverse. */
function solve(A: number[][], b: number[]): number[] | null {
  const n = b.length, L = A.map(r => r.slice())
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let s = L[i][j]
    for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k]
    if (i === j) { if (!(s > 0)) return null; L[i][i] = Math.sqrt(s) } else L[i][j] = s / L[j][j]
  }
  const y = b.slice()
  for (let i = 0; i < n; i++) { for (let k = 0; k < i; k++) y[i] -= L[i][k] * y[k]; y[i] /= L[i][i] }
  for (let i = n - 1; i >= 0; i--) { for (let k = i + 1; k < n; k++) y[i] -= L[k][i] * y[k]; y[i] /= L[i][i] }
  return y
}
const normal = (cols: number[][]) => { const N = cols.map(() => new Array(cols.length).fill(0)); cols.forEach((a, i) => { for (let j = 0; j <= i; j++) { let s = 0; const c = cols[j]; for (let k = 0; k < a.length; k++) s += a[k] * c[k]; N[i][j] = N[j][i] = s } }); return N }
const dot = (a: number[], b: number[]) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s }

type Key = 'd' | 'q' | 'b' | 'w'
const keysOf = (s: Site): Key[] => (s.fixed ? [] : s.kind === 'singlet' ? ['d', 'w'] : s.kind === 'doublet' ? ['d', 'q', 'w'] : ['d', 'q', 'b', 'w'])
const LABEL: Record<Key, string> = { d: 'δ', q: 'Quadrupole', b: 'Field', w: 'FWHM' }
const STEP: Record<Key, number> = { d: 1e-4, q: 1e-4, b: 1e-3, w: 1e-4 }

export function fitMoss(xs: number[], ys: number[], start: Site[]): MossFit {
  const o = xs.map((_, i) => i).filter(i => Number.isFinite(xs[i]) && Number.isFinite(ys[i])).sort((a, b) => xs[a] - xs[b])
  const x = o.map(i => xs[i]), y = o.map(i => ys[i]), n = x.length
  if (!start.length) throw new Error('Add at least one site')
  const free = start.flatMap((s, i) => keysOf(s).map(k => [i, k] as [number, Key]))
  if (n < 3 * (free.length + start.length + 2)) throw new Error('Too few points for this many sites')
  if (Math.max(Math.abs(x[0]), Math.abs(x[n - 1])) > 30) throw new Error('The x axis is not a velocity in mm/s: calibrate the spectrum first')
  // absorption (transmission geometry) points down, back-scattering up
  const sorted = [...y].sort((a, b) => a - b), mid = sorted[n >> 1], down = mid - sorted[0] > sorted[n - 1] - mid, sign = down ? -1 : 1
  const mean = y.reduce((s, v) => s + v, 0) / n, scale = sorted[n - 1] - sorted[0] || 1, yy = y.map(v => (v - mean) / scale), span = x[n - 1] - x[0]
  const one = x.map(() => 1), lin = x.map(v => v / span)
  const get = (p: number[]) => start.map((s, i) => { const t = { ...s }; free.forEach(([j, k], m) => { if (j === i) t[k] = p[m] }); return t })
  // areas >= 0: a site that would turn negative is left out of that solution
  const project = (p: number[]) => {
    const sh = get(p).map(s => shape(s, x).map(v => v * sign))
    let on = sh.map((_, i) => i)
    for (;;) {
      const cols = [one, lin, ...on.map(i => sh[i])], c = solve(normal(cols), cols.map(a => dot(a, yy)))
      if (!c) return null
      const neg = on.filter((_, k) => c[k + 2] < 0)
      if (neg.length) { on = on.filter(i => !neg.includes(i)); continue }
      const area = sh.map((_, i) => { const k = on.indexOf(i); return k < 0 ? 0 : c[k + 2] })
      const r = yy.map((v, i) => { let f = c[0] + c[1] * lin[i]; for (const j of on) f += area[j] * sh[j][i]; return v - f })
      return { r, ss: dot(r, r), c: [c[0], c[1]], area, sh }
    }
  }
  const limits = free.map(([i, k]) => { const s = start[i]
    return k === 'w' ? [0.19, Math.max(1.5, 2 * s.w)] : k === 'b' ? [Math.max(0, s.b - 8), s.b + 8] : k === 'd' ? [s.d - 0.6, s.d + 0.6] : s.kind === 'doublet' ? [0, s.q + 1.2] : [s.q - 0.6, s.q + 0.6] })
  const clamp = (p: number[]) => p.map((v, m) => Math.min(limits[m][1], Math.max(limits[m][0], v)))
  let p = clamp(free.map(([i, k]) => start[i][k])), cur = project(p)
  if (!cur) throw new Error('These sites cannot be told apart: remove one or change its start values')
  for (let it = 0, mu = 1e-2; it < 200 && free.length; it++) {
    const J = p.map((v, m) => { const q = p.slice(), h = STEP[free[m][1]]; q[m] = v + h; const s = project(q); return s ? s.r.map((r, i) => (r - cur!.r[i]) / h) : cur!.r.map(() => 0) })
    const N = normal(J), g = J.map(c => -dot(c, cur!.r))
    let better = false
    for (let t = 0; t < 12; t++, mu *= 4) {
      const dp = solve(N.map((row, i) => row.map((v, j) => (i === j ? v * (1 + mu) + 1e-12 : v))), g)
      if (!dp) continue
      const q = clamp(p.map((v, m) => v + dp[m])), s = project(q)
      if (s && s.ss < cur.ss) { better = cur.ss - s.ss > 1e-9 * cur.ss; p = q; cur = s; mu = Math.max(1e-7, mu / 10); break }
    }
    if (!better) break
  }
  const sites = get(p), total = cur.area.reduce((a, b) => a + b, 0)
  if (!(total > 0)) throw new Error('No absorption found at these sites: check the start values and the velocity scale')
  // standard errors from the full Jacobian (searched parameters, background and areas together)
  const at = (P: number[], c: number[], a: number[]) => { const sh = get(P).map(s => shape(s, x)); return x.map((_, i) => { let f = c[0] + c[1] * lin[i]; sh.forEach((h, j) => { f += sign * a[j] * h[i] }); return f }) }
  const f0 = at(p, cur.c, cur.area), J = [...p.map((v, m) => { const q = p.slice(), h = STEP[free[m][1]]; q[m] = v + h; const f = at(q, cur!.c, cur!.area); return f.map((u, i) => (u - f0[i]) / h) }), one, lin, ...cur.sh]
  const N = normal(J), s2 = cur.ss / Math.max(1, n - J.length), se = J.map((_, i) => { const e = J.map((_, j) => (i === j ? 1 : 0)), c = solve(N.map((r, a) => r.map((v, b) => (a === b ? v * (1 + 1e-10) + 1e-14 : v))), e); return c ? Math.sqrt(Math.max(0, c[i]) * s2) : NaN })
  const back = f0.map((_, i) => (cur!.c[0] + cur!.c[1] * lin[i]) * scale + mean)
  const components = cur.sh.map((h, j) => h.map((v, i) => back[i] + v * cur!.area[j] * scale))
  const fit = f0.map(v => v * scale + mean), residual = y.map((v, i) => v - fit[i])
  const counts = mid > 1000 && y.every(v => v > 0)  // looks like raw counts: Poisson statistics apply
  return {
    x, fit, background: back, components, residual, down, r2: 1 - cur.ss / dot(yy, yy), chi2: counts ? residual.reduce((s, r, i) => s + (r * r) / y[i], 0) / Math.max(1, n - J.length) : NaN,
    sites: sites.map((s, i) => { const e = (k: Key) => { const m = free.findIndex(q => q[0] === i && q[1] === k); return m < 0 ? 0 : se[m] }
      const area = (100 * cur!.area[i]) / total, ea = (100 * se[free.length + 2 + i]) / total
      if (!area) return { ...start[i], area, note: 'Not found in this spectrum', err: { d: 0, q: 0, b: 0, w: 0, area: ea } }
      const stuck = free.flatMap(([j, k], m) => (j === i && limits[m].some(v => Math.abs(p[m] - v) < 1e-6) ? [LABEL[k]] : []))
      const note = [area < 2 * ea ? 'Not significant: the area is within two standard errors of zero' : '',
        stuck.length ? `${stuck.join(' and ')} stopped at the limit of the search: this site may not belong here, or needs other start values` : ''].filter(Boolean).join('. ')
      return { ...s, area, note, err: { d: e('d'), q: e('q'), b: e('b'), w: e('w'), area: ea } } }),
  }
}
