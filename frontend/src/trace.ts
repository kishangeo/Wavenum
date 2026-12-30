// Curve tracing for the plot digitizer. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
// A figure usually draws the curve, the axes and the labels in the same black, so colour alone cannot find the curve.
// The colour gives the candidates (the vertical runs of matching pixels in each column) and the curve is the chain of
// runs that stays connected through the clicked points; frame lines are taken out first.
export type Pixels = { data: Uint8ClampedArray | Uint8Array; width: number; height: number }
export type RGB = [number, number, number]
type P = [number, number]
type Run = { a: number; b: number }
type State = Run & { cost: number; x: number; prev: State | null }

const dist = (d: Pixels['data'], i: number, c: RGB) => Math.hypot(d[i] - c[0], d[i + 1] - c[1], d[i + 2] - c[2])
const median = (v: number[]) => [...v].sort((p, q) => p - q)[v.length >> 1]

/** The paper: the most frequent colour. */
export function paperOf(im: Pixels): RGB {
  const n = new Map<number, number>(), a = im.data
  const step = 4 * Math.max(7, Math.floor(a.length / 4 / 2e5))
  for (let i = 0; i < a.length; i += step) { const k = (a[i] << 16) | (a[i + 1] << 8) | a[i + 2]; n.set(k, (n.get(k) || 0) + 1) }
  let paper = 0xffffff, most = 0
  n.forEach((v, k) => { if (v > most) { most = v; paper = k } })
  return [paper >> 16, (paper >> 8) & 255, paper & 255]
}

/** The colour that differs most from the paper within r pixels of a click (a click on a thin curve often meets only its
 *  pale edge; when it met only paper, a little further out), and a tolerance that takes in the curve and its soft edge
 *  but not the paper. null: nothing but paper there. */
export function curveColor(im: Pixels, x: number, y: number, r: number): { color: RGB; tol: number } | null {
  const paper = paperOf(im), a = im.data
  let far = -1, color: RGB = [0, 0, 0]
  for (const q of [r, 2 * r, 4 * r]) {
    for (let v = Math.max(0, y - q); v <= Math.min(im.height - 1, y + q); v++) for (let u = Math.max(0, x - q); u <= Math.min(im.width - 1, x + q); u++) {
      const i = (v * im.width + u) * 4, d = dist(a, i, paper)
      if (d > far) { far = d; color = [a[i], a[i + 1], a[i + 2]] }
    }
    if (far > 60) break
  }
  if (far < 25) return null
  return { color, tol: Math.max(5, Math.min(280, Math.round(far * 0.75))) }
}

/** An axis click moved to the middle of the tick or frame line under it (axis 0: a place along x, 1: along y). */
export function snap(im: Pixels, [x, y]: P, axis: 0 | 1, r: number): P {
  const paper = paperOf(im), at = axis ? y : x, across = axis ? x : y
  const n: number[] = [], pos: number[] = []
  for (let u = Math.round(at) - r; u <= Math.round(at) + r; u++) {
    let dark = 0
    for (let v = Math.round(across) - r; v <= Math.round(across) + r; v++) {
      const [px, py] = axis ? [v, u] : [u, v]
      if (px >= 0 && py >= 0 && px < im.width && py < im.height) dark += Math.min(1, dist(im.data, (py * im.width + px) * 4, paper) / 220)
    }
    pos.push(u); n.push(dark)
  }
  const base = median(n), top = Math.max(...n) - base
  if (top < r * 0.4) return [x, y]  // nothing that looks like a line
  let s = 0, w = 0
  n.forEach((v, k) => { const d = v - base; if (d > top / 2) { s += d * pos[k]; w += d } })
  return axis ? [x, s / w] : [s / w, y]
}

/** Follows the curve through the clicked points, as wide as the frame of the plot. Returns [column, row] in pixels. */
export function traceCurve(im: Pixels, xa: number, xb: number, color: RGB, tol: number, clicks: P[]): P[] {
  const { data, width: W, height: H } = im
  if (!clicks.length) return []
  let x0 = Math.max(0, Math.round(Math.min(xa, xb))), x1 = Math.min(W - 1, Math.round(Math.max(xa, xb)))
  const cy = clicks[0][1], mask = new Uint8Array(W * H), [cr, cg, cb] = color, lim = tol * tol
  for (let i = 0, p = 0; p < mask.length; i += 4, p++) {
    const r = data[i] - cr, g = data[i + 1] - cg, b = data[i + 2] - cb
    if (r * r + g * g + b * b <= lim) mask[p] = 1
  }
  const on = (x: number, y: number) => mask[y * W + x] === 1

  const paper = paperOf(im), ink = (x: number, y: number) => y >= 0 && y < H && dist(data, (y * W + x) * 4, paper) > 30
  // horizontal frame lines, in any colour: unbroken over (nearly) the whole calibrated width. The curve lies between the nearest two.
  const need = 0.9 * (x1 - x0), lines: { y: number; l: number; r: number }[] = [], mid = (x0 + x1) >> 1
  for (let y = 0; y < H; y++) {
    if (!ink(mid, y)) continue
    let l = mid, r = mid
    while (l > 0 && ink(l - 1, y)) l--
    while (r < W - 1 && ink(r + 1, y)) r++
    if (r - l >= need) lines.push({ y, l, r })
  }
  // a grid line does the same, but there the sides of the plot go on both ways
  const reach = Math.max(15, Math.round(0.04 * (x1 - x0)))
  const goesOn = (x: number, y: number) => { for (let k = 0; k <= reach; k++) if (!ink(x, y - k) || !ink(x, y + k)) return false; return true }
  const side = (x: number, step: number, y: number) => { for (let k = 0; k <= reach; k++) if (goesOn(x + k * step, y)) return true; return false }  // ticks may stick out
  // at the click only a line in another colour than the curve can be one
  const other = (y: number) => { let n = 0; for (let x = x0; x <= x1; x++) if (on(x, y)) n++; return n < 0.5 * (x1 - x0) }
  const grid = lines.filter(({ y, l, r }) => (Math.abs(y - cy) > 1 || other(y)) && side(l, 1, y) && side(r, -1, y))
  const frames = lines.filter(v => Math.abs(v.y - cy) > 1 && !grid.includes(v))
  const above = frames.filter(v => v.y < cy).pop(), below = frames.find(v => v.y > cy)
  const y0 = above ? above.y + 1 : 0, y1 = below ? below.y - 1 : H - 1
  const frame = below || above
  if (frame) { x0 = Math.min(x0, frame.l); x1 = Math.max(x1, frame.r) }
  const tall = (above && below ? 0.6 : 0.3) * (y1 - y0), edge = Math.max(8, (x1 - x0) * 0.015)

  // dotted and dashed grid lines: strokes at an even distance over the whole width or height (a noisy flat curve is broken
  // as often, but unevenly)
  const isDotted = (n: number, at: (k: number) => boolean) => {
    const starts: number[] = [], tenth = new Array(10).fill(0); let was = false
    for (let k = 0; k < n; k++) { const o = at(k); if (o) tenth[Math.floor(k / n * 10)]++; if (o && !was) starts.push(k); was = o }
    if (starts.length < 20 || Math.min(...tenth) < n * 0.0125) return false
    return [1, 2].some(m => {  // every stroke, or (dash and dot in turn) every second one
      const steps = starts.slice(m).map((v, k) => v - starts[k]), step = median(steps)
      return steps.filter(v => Math.abs(v - step) <= 1).length > 0.7 * steps.length
    })
  }
  const dotted = new Uint8Array(H)
  for (let y = y0; y <= y1; y++) if (isDotted(x1 - x0 + 1, k => on(x0 + k, y))) dotted[y] = 1
  for (const { y } of grid) for (let v = Math.max(y0, y - 2); v <= Math.min(y1, y + 2); v++) {
    let n = 0; for (let x = x0; x <= x1; x++) if (on(x, v)) n++
    if (n > 0.5 * (x1 - x0)) dotted[v] = 1  // with its soft edge
  }
  const whole = (x: number) => { let n = 0; for (let y = y0; y <= y1; y++) if (on(x, y)) n++; return n > 0.9 * (y1 - y0) }

  const runs: Run[][] = [], bars = new Set<number>(); let left = 0, right = x1 - x0 + 1
  for (let x = x0; x <= x1; x++) {
    const col: Run[] = []
    if (x - x0 >= edge && x1 - x >= edge && frame && (whole(x) || isDotted(y1 - y0 + 1, k => on(x, y0 + k)))) { runs.push([]); bars.add(x); continue }
    for (let y = y0; y <= y1; y++) if (on(x, y)) {
      const last = col[col.length - 1]
      if (last && y - last.b <= 2) last.b = y
      else col.push({ a: y, b: y })
    }
    if ((x - x0 < edge || x1 - x < edge) && col.some(r => r.b - r.a > tall)) {  // a side of the frame
      if (x - x0 < edge) left = x - x0 + 1
      else right = Math.min(right, x - x0)
      runs.push([])
    } else runs.push(col.filter(r => { for (let y = r.a; y <= r.b; y++) if (!dotted[y]) return true; return false }))
  }
  // outside the sides of the frame there are only ticks and numbers
  runs.splice(0, left, ...Array.from({ length: left }, () => []))
  runs.length = right; while (runs.length <= x1 - x0) runs.push([])
  // each click fixes the run nearest to it, looking a few columns around where the column itself is empty
  const fixed = new Map<number, Run>()
  for (const [px, py] of clicks) {
    let best = Infinity, at = -1, run: Run | null = null
    for (let x = Math.max(x0, Math.round(px) - 6); x <= Math.min(x1, Math.round(px) + 6); x++) for (const r of runs[x - x0]) {
      const d = Math.max(0, r.a - py, py - r.b) + Math.abs(x - px) * 0.5
      if (d < best) { best = d; at = x; run = r }
    }
    if (run) fixed.set(at, run)
  }
  if (!fixed.size) return []
  const first = Math.min(...fixed.keys())

  // cheapest chain of runs: a jump costs 1.5 per pixel between two runs (breaks of 2 pixels are free), a column without the curve 0.3
  let states: State[] = [], unseen = 0  // columns of a grid line just passed: a steep curve goes on by about a run in each
  for (let x = x0; x <= x1; x++) {
    if (bars.has(x)) { unseen++; continue }
    const only = fixed.get(x), next: State[] = []
    for (const r of only ? [only] : runs[x - x0]) {
      let cost = x <= first ? (x - x0) * 0.3 : Infinity, prev: State | null = null  // the curve may begin here
      for (const s of states) {
        const free = 3 + unseen * Math.max(r.b - r.a, s.b - s.a), gap = Math.max(0, r.a - s.b - free, s.a - r.b - free)
        const c = s.cost + 1.5 * gap + 0.0002 * Math.abs(r.a + r.b - s.a - s.b)
        if (c < cost) { cost = c; prev = s }
      }
      next.push({ ...r, cost, x, prev })
    }
    // a chain skips this column only where its line is broken
    if (!only) for (const s of states) if (!next.some(q => q.a <= s.b + 3 && q.b >= s.a - 3)) next.push({ ...s, cost: s.cost + 0.3 })
    unseen = 0
    // ponytail: the 60 cheapest chains are kept; more only if a figure stacks more curves than that
    states = next.length > 60 ? next.sort((p, q) => p.cost - q.cost).slice(0, 60) : next
  }
  const path: State[] = []
  let s: State | null = states.reduce((p, q) => (q.cost < p.cost ? q : p))
  for (; s; s = s.prev) path.push(s)
  path.reverse()
  // a tick or a letter at either end, further from the curve than it is long, is not the curve
  const cut = (p: State[]) => {
    for (let i = 1, end = Math.min(p.length, p.length >> 2); i < end; i++) if (Math.abs(p[i].x - p[i - 1].x) > i + 2) { p.splice(0, i); return true }
    return false
  }
  while (cut(path));
  path.reverse(); while (cut(path)); path.reverse()

  // the middle of the line: flat parts by weight, the end of the stroke at the top of a peak or the bottom of a valley
  // its thickness: the shortest runs, down the columns or (all of a noisy curve is steep) along the rows
  const fifth = (v: number[]) => v.sort((p, q) => p - q)[Math.floor(v.length * 0.2)]
  const across = path.map(({ a, b, x }) => { const y = (a + b) >> 1; let l = x, r = x; while (l > 0 && on(l - 1, y)) l--; while (r < W - 1 && on(r + 1, y)) r++; return r - l + 1 })
  const t = Math.min(fifth(path.map(r => r.b - r.a + 1)), fifth(across)), k = Math.max(1, Math.round(t / 2))
  return path.map((r, i) => {
    let y = (r.a + r.b) / 2
    if (r.b - r.a + 1 <= 1.6 * t) {
      let sw = 0, sy = 0
      for (let v = Math.max(0, r.a - 1); v <= Math.min(H - 1, r.b + 1); v++) { const w = Math.max(0, 1 - dist(data, (v * W + r.x) * 4, color) / (tol * 1.8)); sw += w; sy += w * v }
      if (sw) y = sy / sw
    } else {
      const L = path[Math.max(0, i - k)], R = path[Math.min(path.length - 1, i + k)]
      const top = r.a <= Math.min(L.a, R.a), foot = r.b >= Math.max(L.b, R.b)
      const up = Math.min(L.a, R.a) - r.a, down = r.b - Math.max(L.b, R.b)  // how far it goes beyond its neighbours
      if (top && up >= down) y = r.a + (t - 1) / 2
      else if (foot) y = r.b - (t - 1) / 2
    }
    return [r.x, y]
  })
}
