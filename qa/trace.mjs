// Check of the digitizer's tracing (frontend/src/trace.ts) on a drawn figure: frame, ticks, two stacked black curves
// with noise, a label on a peak; then the same with a grid. Run: node qa/trace.mjs (Node.js 22.18 or newer). Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import assert from 'node:assert'
import { curveColor, snap, traceCurve } from '../frontend/src/trace.ts'

const W = 700, H = 500, im = { data: new Uint8ClampedArray(W * H * 4).fill(255), width: W, height: H }
const dot = (x, y, v = 0) => { x = Math.round(x); y = Math.round(y); if (x >= 0 && x < W && y >= 0 && y < H) im.data.set([v, v, v, 255], (y * W + x) * 4) }
const box = (x0, y0, x1, y1) => { for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) dot(x, y) }
const L = 60, R = 660
box(L, 20, R, 21); box(L, 440, R, 441); box(L, 20, L + 1, 440); box(R, 20, R + 1, 440)         // frame
for (let x = L; x <= R; x += 100) box(x, 440, x + 1, 450)                                       // ticks
for (let y = 40; y < 440; y += 80) box(L - 9, y, L, y + 1)
const noise = x => 3 * Math.sin(x * 12.9898) * Math.sin(x * 78.233)
const band = (x, c, h, w) => h / (1 + ((x - c) / w) ** 2)
const curves = [x => 400 - band(x, 250, 150, 6) - band(x, 480, 60, 12) - noise(x), x => 200 - band(x, 300, 120, 8) - noise(x + 5)]
for (const f of curves) for (let x = L + 2; x < R - 1; x++) {
  const a = f(x), b = f(x + 1)
  for (let y = Math.min(a, b); y <= Math.max(a, b) + 1; y++) dot(x, y)
}
box(247, 206, 249, 240); box(252, 206, 254, 240)                                                // a label just above the first peak

assert.equal(curveColor(im, 120, 300, 3), null, 'only paper there')
assert(Math.abs(snap(im, [157, 447], 0, 6)[0] - 160.5) <= 1, 'an axis click moves to its tick')
const check = grid => curves.forEach((f, n) => {
  const x0 = 400, k = curveColor(im, x0, Math.round(f(x0)) + 3, 3)
  const t = traceCurve(im, L, R, k.color, k.tol, [[x0, f(x0) + 3]])
  assert(t.length > 0.97 * (R - L), `${grid} grid, curve ${n}: ${t.length} points`)
  const off = t.map(([x, y]) => Math.min(...[-1, 0, 1].map(d => Math.abs(f(x + d) - y)))).sort((a, b) => a - b)
  assert(off[Math.floor(off.length * 0.98)] < 6, `${grid} grid, curve ${n}: off by ${off[Math.floor(off.length * 0.98)]}`)
  const top = t.reduce((a, b) => (b[1] < a[1] ? b : a)), want = [250, 300][n]
  assert(Math.abs(top[0] - want) <= 2 && Math.abs(top[1] - f(want)) < 6, `${grid} grid, curve ${n}: top at ${top}, not ${want}, ${f(want)}`)
})
check('no')
for (const x of [160, 260, 360, 460, 560]) box(x, 22, x, 439)                                    // solid lines down the plot,
for (const y of [120, 200, 280, 360]) for (let x = L; x < R; x += 8) box(x, y, x + 4, y)          // dashed ones across it
check('with')
console.log('trace OK')
