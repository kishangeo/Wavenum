// The 1 and 2 µm absorption bands of olivine and pyroxene in reflectance spectra: centre, depth, width, area.
// Method as in Cloutis et al. (1986) and MacLennan et al. (2024, doi:10.1111/maps.14150): each band is divided by a
// straight line that touches the spectrum at both of its shoulders; band II ends at 2.45 µm.
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

export type Band = { center: number; depth: number; width: number; area: number; left: number; right: number }

/** Corners (indices) of the upper convex hull of y(x); x ascending. */
function hull(x: number[], y: number[]) {
  const h: number[] = []
  for (let i = 0; i < x.length; i++) {
    while (h.length > 1) {
      const a = h[h.length - 2], b = h[h.length - 1]
      if ((x[b] - x[a]) * (y[i] - y[a]) - (y[b] - y[a]) * (x[i] - x[a]) >= 0) h.pop(); else break
    }
    h.push(i)
  }
  return h
}

/** Moving average over ±half (x units), so noise does not decide where the shoulders are. */
function smoothed(x: number[], y: number[], half: number) {
  let a = 0, b = 0, sum = 0
  return x.map(v => {
    while (b < x.length && x[b] <= v + half) sum += y[b++]
    while (x[a] < v - half) sum -= y[a++]
    return sum / (b - a)
  })
}

/** The band whose deepest point lies in [s0, s1], with shoulders inside [lo, hi]. */
function band(x: number[], y: number[], lo: number, hi: number, s0: number, s1: number): Band | null {
  const idx = x.map((_, i) => i).filter(i => x[i] >= lo && x[i] <= hi)
  if (idx.length < 15 || x[idx[0]] > s0 || x[idx[idx.length - 1]] < s1) return null
  // the deepest point beside a gap in the sampling (e.g. CRISM's detector join near 1.03 µm, where brightness jumps) is no band
  const gaps = idx.slice(1).map((i, k) => x[i] - x[idx[k]]), usual = [...gaps].sort((a, b) => a - b)[gaps.length >> 1]
  const beside = (i: number) => gaps.slice(Math.max(0, i - 2), i + 2).some(g => g > 3 * usual)
  const xs = idx.map(i => x[i]), ys = idx.map(i => y[i]), h = hull(xs, ys)
  let best: Band | null = null
  for (let k = 1; k < h.length; k++) {
    const [a, b] = [h[k - 1], h[k]]
    if (b - a < 4) continue
    const d: number[] = []
    for (let i = a; i <= b; i++) d.push(1 - ys[i] / (ys[a] + ((xs[i] - xs[a]) * (ys[b] - ys[a])) / (xs[b] - xs[a])))
    let m = 0
    d.forEach((v, i) => { if (v > d[m]) m = i })
    const at = (i: number) => xs[a + i]
    if (at(m) < s0 || at(m) > s1 || d[m] < 0.01 || beside(a + m) || (best && best.depth >= d[m])) continue
    // centre: vertex of a parabola through the deepest tenth of the band
    let l = m, r = m
    while (l > 0 && d[l - 1] >= 0.9 * d[m]) l--
    while (r < d.length - 1 && d[r + 1] >= 0.9 * d[m]) r++
    let center = at(m)
    if (r - l >= 3) {
      let s = [0, 0, 0, 0, 0], t = [0, 0, 0]
      for (let i = l; i <= r; i++) { const u = at(i) - at(m); s = s.map((v, p) => v + u ** p); t = t.map((v, p) => v + d[i] * u ** p) }
      const det = (p: number[][]) => p[0][0] * (p[1][1] * p[2][2] - p[1][2] * p[2][1]) - p[0][1] * (p[1][0] * p[2][2] - p[1][2] * p[2][0]) + p[0][2] * (p[1][0] * p[2][1] - p[1][1] * p[2][0])
      const M = [[s[0], s[1], s[2]], [s[1], s[2], s[3]], [s[2], s[3], s[4]]]
      const put = (c: number) => M.map((row, i) => row.map((v, j) => (j === c ? t[i] : v)))
      const D = det(M), c1 = det(put(1)) / D, c2 = det(put(2)) / D
      const v = at(m) - c1 / (2 * c2)
      if (c2 < 0 && v >= at(l) && v <= at(r)) center = v
    }
    const half = d[m] / 2, cross = (i: number, j: number) => at(i) + ((half - d[i]) / (d[j] - d[i])) * (at(j) - at(i))
    let p = m, q = m
    while (p > 0 && d[p] > half) p--
    while (q < d.length - 1 && d[q] > half) q++
    const area = d.slice(1).reduce((sum, v, i) => sum + ((v + d[i]) / 2) * (at(i + 1) - at(i)), 0)
    best = { center, depth: d[m], width: cross(q, q - 1) - cross(p, p + 1), area, left: xs[a], right: xs[b] }
  }
  return best
}

/** Band I (near 1 µm) and band II (near 2 µm) of a reflectance spectrum; x ascending in µm. */
export function maficBands(x: number[], y: number[]) {
  const s = smoothed(x, y, 0.012)
  // noise as the median jump between neighbours that a straight line does not explain; these bands are over 0.1 µm wide
  const d = y.slice(1, -1).map((v, i) => Math.abs(v - (y[i] + y[i + 2]) / 2) / (Math.abs(v) || 1)).sort((p, q) => p - q)
  const noise = 1.2 * (d[d.length >> 1] ?? 0)
  const real = (b: Band | null) => (b && b.depth > 3 * noise && b.width > 0.1 ? b : null)
  return { one: real(band(x, s, 0.6, 1.8, 0.85, 1.15)), two: real(band(x, s, 1.2, 2.4501, 1.75, 2.25)) }
}

/** Equilibrated ordinary chondrites, Dunn et al. (2010) Icarus 208, 789: olivine / (olivine + pyroxene), Fa and Fs (mol %).
 *  Coefficients checked against two papers that reproduce them (arXiv:1310.2000 Eqs. 13-15, arXiv:1409.0359 Eqs. 4-6). */
export const dunn2010 = (bic: number, bar: number) => ({
  ol: -0.242 * bar + 0.728, fa: -1284.9 * bic ** 2 + 2656.5 * bic - 1342.3, fs: -879.1 * bic ** 2 + 1824.9 * bic - 921.7,
})
