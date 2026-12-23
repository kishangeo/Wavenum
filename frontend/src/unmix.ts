// Unmixing of spectral maps: every pixel as a sum of a few non-negative component spectra (non-negative matrix
// factorisation; Lee & Seung 1999, Nature 401, 788; updates by hierarchical alternating least squares).
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

export type Unmixed = {
  x: number[]; spectra: number[][]  // one spectrum per component, on the axis of the window
  share: Float32Array[]             // per component and pixel: its share (%) of the fitted signal; NaN where not used or without signal
  misfit: Float32Array              // per pixel: rms misfit divided by the noise; near 1 where the components suffice
  broad: boolean[]                  // per component: above half its maximum over a quarter of the range, like leftover background
  alike: [number, number][]         // pairs of components with nearly the same spectrum
}

const mid = (v: Float64Array) => v.sort()[v.length >> 1] ?? 0
/** Standard deviation of white noise from the median |difference| of neighbours, which bands hardly change. */
const noiseOf = (v: Float64Array) => mid(Float64Array.from(v.subarray(1), (q, i) => Math.abs(q - v[i]))) / 0.954

/** Removes the background: height above the lower convex hull, or band depth below the upper one (reflectance). The hull runs
 *  along the edge of the noise, so it is moved to the middle: the median of the points that are within the noise becomes 0. */
export function overHull(x: ArrayLike<number>, y: ArrayLike<number>, reflectance: boolean) {
  const n = y.length, h: number[] = [], sg = reflectance ? -1 : 1, out = new Float64Array(n)
  for (let i = 0; i < n; i++) {
    while (h.length > 1) {
      const a = h[h.length - 2], b = h[h.length - 1]
      if (sg * ((x[b] - x[a]) * (y[i] - y[a]) - (y[b] - y[a]) * (x[i] - x[a])) <= 0) h.pop(); else break
    }
    h.push(i)
  }
  for (let k = 1; k < h.length; k++) for (let a = h[k - 1], b = h[k], i = a; i <= b; i++) {
    const line = y[a] + ((x[i] - x[a]) * (y[b] - y[a])) / (x[b] - x[a])
    out[i] = reflectance ? (line > 0 ? 1 - y[i] / line : 0) : y[i] - line
  }
  const noise = noiseOf(out), low = mid(out.filter(v => v < 6 * noise))
  return out.map(v => v - low)
}

/** Smooth background by asymmetrically reweighted penalised least squares (arPLS; Baek et al. 2015, Analyst 140, 250):
 *  it follows curved fluorescence but not bands narrower than about 6 x `len` (units of x). */
export function background(x: ArrayLike<number>, y: ArrayLike<number>, len: number) {
  // one pass is too stiff at the ends of a curved background; two more on the remainder correct that
  const passes = (rest: Float64Array) => {
    const w = new Float64Array(rest.length).fill(1) // kept from pass to pass, which saves most of the time
    for (let pass = 0; pass < 3; pass++) { const z = smooth(x, rest, len, w); rest = rest.map((v, i) => v - z[i]) }
    return rest
  }
  const size = (r: Float64Array) => r.reduce((t, v) => t + Math.abs(v), 0)
  // Strong fluorescence: the ends of a steep curve pass for bands unless a polynomial is taken off first. But a polynomial
  // swings out where bands stand at the ends of the range, so it is used only where it leaves clearly less.
  const p = polynomial(y, Math.min(20, Math.floor(Math.abs(x[y.length - 1] - x[0]) / (3.2 * len))))
  const plain = passes(Float64Array.from(y)), bent = passes(Float64Array.from(y, (v, i) => v - p[i]))
  return (size(bent) < 0.7 * size(plain) ? bent : plain).map((v, i) => y[i] - v)
}

const bases = new Map<string, Float64Array[]>()
/** Polynomial along the lower edge of y (equidistant points): least squares, points above it cut down to it, repeated. */
function polynomial(y: ArrayLike<number>, degree: number) {
  const n = y.length, m = Math.min(200, n), key = `${m} ${degree}`
  let B = bases.get(key)
  if (!B) {
    B = []
    for (let d = 0; d <= degree; d++) {
      let v = Float64Array.from({ length: m }, (_, i) => ((2 * i) / (m - 1) - 1) ** d)
      for (let r = 0; r < 2; r++) for (const b of B) { const c = dot(v, b); v = v.map((q, i) => q - c * b[i]) }
      const size = Math.sqrt(dot(v, v))
      B.push(v.map(q => q / size))
    }
    bases.set(key, B)
  }
  // on means of neighbouring points, for speed; between them in straight lines
  const t = new Float64Array(m), w = new Float64Array(m), z = new Float64Array(m)
  for (let i = 0; i < n; i++) { const b = Math.floor((i * m) / n); t[b] += y[i]; w[b]++ }
  for (let i = 0; i < m; i++) t[i] /= w[i]
  for (let it = 0; it < 30; it++) {
    z.fill(0)
    for (const b of B) { const c = dot(t, b); for (let i = 0; i < m; i++) z[i] += c * b[i] }
    for (let i = 0; i < m; i++) t[i] = Math.min(t[i], z[i])
  }
  return Float64Array.from({ length: n }, (_, i) => {
    const q = ((i + 0.5) * m) / n - 0.5, a = Math.max(0, Math.min(m - 2, Math.floor(q)))
    return z[a] + (q - a) * (z[a + 1] - z[a])
  })
}
function smooth(x: ArrayLike<number>, y: ArrayLike<number>, len: number, w: Float64Array) {
  const n = y.length, lam = (len / (Math.abs(x[n - 1] - x[0]) / (n - 1))) ** 4
  // second-difference penalty lam D'D: main diagonal and the two above it
  const p0 = new Float64Array(n), p1 = new Float64Array(n), p2 = new Float64Array(n)
  for (let i = 0; i < n - 2; i++) { p0[i] += lam; p0[i + 1] += 4 * lam; p0[i + 2] += lam; p1[i] -= 2 * lam; p1[i + 1] -= 2 * lam; p2[i] += lam }
  const z = new Float64Array(n), d = new Float64Array(n), e = new Float64Array(n), f = new Float64Array(n)
  for (let it = 0; it < 30; it++) {
    // LDL' of the five-diagonal system (W + P) z = W y
    for (let i = 0; i < n; i++) {
      const e1 = i ? e[i - 1] : 0, d1 = i ? d[i - 1] : 0, f2 = i > 1 ? f[i - 2] : 0, d2 = i > 1 ? d[i - 2] : 0
      d[i] = w[i] + p0[i] - e1 * e1 * d1 - f2 * f2 * d2
      e[i] = (p1[i] - (i ? e1 * f[i - 1] * d1 : 0)) / d[i]
      f[i] = p2[i] / d[i]
      z[i] = w[i] * y[i] - e1 * (i ? z[i - 1] : 0) - f2 * (i > 1 ? z[i - 2] : 0)
    }
    for (let i = 0; i < n; i++) z[i] /= d[i]
    for (let i = n - 2; i >= 0; i--) z[i] -= e[i] * z[i + 1] + (i < n - 2 ? f[i] * z[i + 2] : 0)
    // points above the background lose their weight, by the spread of the points below it
    let c = 0, m = 0, s = 0
    for (let i = 0; i < n; i++) if (y[i] < z[i]) { c++; m += y[i] - z[i] }
    if (c < 2) break
    m /= c
    for (let i = 0; i < n; i++) if (y[i] < z[i]) s += (y[i] - z[i] - m) ** 2
    s = Math.sqrt(s / c)
    if (!(s > 0)) break
    let change = 0, size = 0
    for (let i = 0; i < n; i++) { const v = 1 / (1 + Math.exp(Math.min(50, (2 * (y[i] - z[i] - 2 * s + m)) / s))); change += (v - w[i]) ** 2; size += w[i] ** 2; w[i] = v }
    if (change < 1e-4 * size) break
  }
  return z
}

const ALIKE = 0.9
const dot = (a: Float64Array, b: Float64Array) => { let t = 0; for (let i = 0; i < a.length; i++) t += a[i] * b[i]; return t }

/** Non-negative least squares of V = A B for A (rows of V are independent), by coordinate descent on B's Gram matrix. */
function solve(VB: Float64Array[], G: Float64Array[], A: Float64Array[], sweeps: number) {
  const k = G.length
  for (let i = 0; i < A.length; i++) for (let it = 0; it < sweeps; it++) for (let j = 0; j < k; j++) {
    if (!(G[j][j] > 0)) { A[i][j] = 0; continue }
    let g = VB[i][j]
    for (let l = 0; l < k; l++) if (l !== j) g -= A[i][l] * G[j][l]
    A[i][j] = Math.max(0, g / G[j][j])
  }
}
const gram = (B: Float64Array[]) => B.map(a => Float64Array.from(B, b => dot(a, b)))
const flip = (A: Float64Array[], k: number) => Array.from({ length: k }, (_, j) => Float64Array.from(A, r => r[j]))

/** `at(p)` gives the background-free spectrum of pixel p; `pixels` the ones to use, `n` the number in the map. */
export async function unmix(x: number[], at: (p: number) => Float64Array, pixels: number[], n: number, k: number,
                            tick: (done: number) => Promise<void> = async () => {}): Promise<Unmixed> {
  const s = x.length, bins = Math.min(256, s)
  // every pixel is needed three times; keep the background-free spectra when they fit in 120 MB
  const raw = at, slot = new Map<number, number>(), kept = pixels.length * s < 3e7 ? new Float32Array(pixels.length * s) : null
  at = p => {
    const i = slot.get(p)
    if (i !== undefined) return Float64Array.from(kept!.subarray(i * s, i * s + s))
    const v = raw(p)
    if (kept) { kept.set(v, slot.size * s); slot.set(p, slot.size) }
    return v
  }
  const bin = (v: Float64Array) => {
    if (bins === s) return v
    const f = new Float64Array(bins), w = new Float64Array(bins)
    for (let i = 0; i < s; i++) { const b = Math.floor((i * bins) / s); f[b] += v[i]; w[b]++ }
    return f.map((q, b) => q / w[b])
  }
  // the components are learned on an even selection of at most 3000 pixels, then every pixel is fitted with them
  const step = Math.max(1, pixels.length / 3000), V: Float64Array[] = []
  for (let i = 0; i < pixels.length; i += step) { V.push(bin(at(pixels[Math.floor(i)]))); if (V.length % 200 === 0) await tick(0.2 * (i / pixels.length)) }
  if (V.length < 2 * k) throw new Error('Too few pixels for this number of components')
  const total = V.reduce((t, v) => t + dot(v, v), 0)
  if (!(total > 0)) throw new Error('There is no signal above the background in this range')
  // start: the purest pixels (successive projection), each averaged with the 5 pixels most like it against noise and spikes
  const shape = V.map(v => { const r = Math.sqrt(dot(v, v)) || 1; return v.map(q => q / r) })
  const strong = V.map(v => dot(v, v)).sort((a, b) => a - b)[V.length >> 1] * 0.05 // near-empty pixels are all noise
  const R = shape.map((v, i) => (dot(V[i], V[i]) >= strong ? v.slice() : new Float64Array(bins))), H: Float64Array[] = []
  while (H.length < k) {
    let best = 0
    const size = R.map(r => dot(r, r))
    size.forEach((v, i) => { if (v > size[best]) best = i })
    const like = shape.map((v, i) => [dot(v, shape[best]), i]).sort((a, b) => b[0] - a[0]).slice(0, 6)
    const h = new Float64Array(bins)
    for (const [, i] of like) for (let b = 0; b < bins; b++) h[b] += V[i][b] / 6
    H.push(h)
    const u = R[best].slice(), uu = dot(u, u) || 1
    for (const r of R) { const c = dot(r, u) / uu; for (let b = 0; b < bins; b++) r[b] -= c * u[b] }
  }
  let W = V.map(() => new Float64Array(k).fill(0)), Ht = flip(H, bins), last = Infinity
  const Vt = flip(V, bins)
  for (let it = 0; it < 400; it++) {
    const B = flip(Ht, k)
    solve(V.map(v => Float64Array.from(B, b => dot(v, b))), gram(B), W, it ? 2 : 20)
    const Wt = flip(W, k), G = gram(Wt), VW = Vt.map(v => Float64Array.from(Wt, w => dot(v, w)))
    solve(VW, G, Ht, 2)
    if (it % 10 === 9) {
      // |V - W H|^2 from the products at hand
      let e = total
      Ht.forEach((h, b) => { for (let j = 0; j < k; j++) { e -= 2 * h[j] * VW[b][j]; for (let l = 0; l < k; l++) e += h[j] * h[l] * G[j][l] } })
      if (last - e < 1e-6 * total) break
      last = e
      await tick(0.2 + 0.5 * Math.min(1, it / 200))
    }
  }
  // every pixel, then the components on the full axis
  const B = flip(Ht, k), GB = gram(B)
  W = pixels.map(() => new Float64Array(k))
  const VW = Array.from({ length: s }, () => new Float64Array(k))
  for (let i = 0; i < pixels.length; i++) {
    const v = at(pixels[i]), q = bin(v)
    solve([Float64Array.from(B, b => dot(q, b))], GB, [W[i]], 40)
    for (let c = 0; c < s; c++) if (v[c]) for (let j = 0; j < k; j++) VW[c][j] += v[c] * W[i][j]
    if (i % 200 === 199) await tick(0.7 + 0.15 * (i / pixels.length))
  }
  const F = Array.from({ length: s }, () => new Float64Array(k))
  solve(VW, gram(flip(W, k)), F, 40)
  const full = flip(F, k), area = full.map(f => f.reduce((t, v) => t + v, 0))
  // largest component first
  const load = full.map((_, j) => W.reduce((t, w) => t + w[j], 0) * area[j]), order = load.map((_, j) => j).sort((a, b) => load[b] - load[a])
  const share = order.map(() => new Float32Array(n).fill(NaN)), misfit = new Float32Array(n).fill(NaN)
  for (let i = 0; i < pixels.length; i++) {
    const v = at(pixels[i]), w = W[i], sum = w.reduce((t, q, j) => t + q * area[j], 0)
    const rest = v.map((q, c) => { for (let j = 0; j < k; j++) q -= w[j] * F[c][j]; return q })
    // smoothed data have almost no noise: not below 1 % of the signal then
    const floor = Math.max(noiseOf(rest), 0.01 * Math.sqrt(dot(v, v) / s))
    misfit[pixels[i]] = floor > 0 ? Math.sqrt(dot(rest, rest) / s) / floor : NaN
    // the fitted signal has to stand out from what the components pick up in pure noise
    let fitted = 0
    for (let c = 0; c < s; c++) fitted += (v[c] - rest[c]) ** 2
    if (sum > 0 && fitted > 9 * k * noiseOf(rest) ** 2) order.forEach((j, r) => { share[r][pixels[i]] = (100 * w[j] * area[j]) / sum })
    if (i % 200 === 199) await tick(0.85 + 0.15 * (i / pixels.length))
  }
  if (share[0].every(Number.isNaN)) throw new Error('No pixel has signal that stands out from the noise in this range')
  // spectra in the units of the map: as in the pixels that hold most of the component
  const spectra = order.map(j => {
    const top = W.map(w => w[j]).sort((a, b) => b - a)[Math.floor(0.003 * W.length)] || 1
    return Array.from(full[j], v => v * top)
  })
  const broad = spectra.map(y => { const top = Math.max(...y) / 2; return y.filter(v => v > top).length > 0.25 * s })
  const alike: [number, number][] = [], unit = spectra.map(y => { const v = Float64Array.from(y), r = Math.sqrt(dot(v, v)) || 1; return v.map(q => q / r) })
  for (let i = 0; i < k; i++) for (let j = i + 1; j < k; j++) if (dot(unit[i], unit[j]) > ALIKE) alike.push([i, j])
  return { x, spectra, share, misfit, broad, alike }
}
