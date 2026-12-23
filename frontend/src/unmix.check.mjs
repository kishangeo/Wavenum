// Self-check of unmix.ts on simulated maps with known components. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
// npx esbuild src/unmix.ts --format=esm --outfile=node_modules/.tmp/unmix.mjs && node src/unmix.check.mjs
import assert from 'node:assert'
import { background, overHull, unmix } from '../node_modules/.tmp/unmix.mjs'
let seed = 5
const u = () => (seed = (seed * 16807) % 2147483647) / 2147483647, gauss = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())
const x = Array.from({ length: 400 }, (_, i) => 100 + 3 * i)
const lines = [[[128, 35, 8], [206, 30, 14], [464, 100, 8]], [[156, 20, 10], [282, 35, 11], [713, 14, 6], [1086, 100, 5]], [[226, 60, 9], [292, 100, 14], [411, 45, 18], [612, 22, 24]]]
const pure = lines.map(l => x.map(v => l.reduce((t, [c, h, w]) => t + h / (1 + ((v - c) / (w / 2)) ** 2), 0)))
const cos = (a, b) => a.reduce((t, v, i) => t + v * b[i], 0) / Math.hypot(...a) / Math.hypot(...b)
const part = v => { const q = [...v].sort((a, b) => a - b); return [0.1, 0.5, 0.9].map(f => q[Math.floor(f * q.length)].toFixed(2)).join(' / ') + ' (10 / 50 / 90 %)' }
const time = Date.now()
for (const [what, noise, maxPure, spikes] of [['clean', 0.2, 1, 0], ['noisy', 5, 1, 0], ['at most 80 % pure', 2, 0.8, 0], ['cosmic rays', 2, 1, 40]]) {
  const n = 1500, frac = [], rows = []
  for (let p = 0; p < n; p++) {
    let f; do { f = [u(), u(), u()].map(v => -Math.log(v)); f = f.map(v => v ** 2); const t = f[0] + f[1] + f[2]; f = f.map(v => v / t) } while (Math.max(...f) > maxPure)
    frac.push(f)
    const slope = 20 * u()
    rows.push(x.map((v, i) => 30 + (slope * v) / 1300 + pure.reduce((t, q, j) => t + f[j] * q[i], 0) + noise * gauss()))
  }
  for (let q = 0; q < spikes; q++) rows[Math.floor(u() * n)][Math.floor(u() * 400)] += 800
  const r = await unmix(x, p => overHull(x, rows[p], false), rows.map((_, i) => i), n, 3)
  const score = pure.map(q => r.spectra.map(s => cos(q, s))), who = score.map(s => s.indexOf(Math.max(...s)))
  const area = pure.map(q => q.reduce((t, v) => t + v, 0))
  let e = 0
  for (let p = 0; p < n; p++) { const t = frac[p].reduce((q, v, j) => q + v * area[j], 0); for (let j = 0; j < 3; j++) e += Math.abs(r.share[who[j]][p] - (100 * frac[p][j] * area[j]) / t) / n / 3 }
  console.log(what, '| similarity', score.map(s => Math.max(...s).toFixed(3)).join(' '), '| mean error of the shares', e.toFixed(1), '% | misfit / noise', part(r.misfit))
  assert(new Set(who).size === 3 && Math.min(...score.map(s => Math.max(...s))) > (maxPure < 1 ? 0.98 : 0.97) && e < 5, what)
  // one component too few must show
  const two = await unmix(x, p => overHull(x, rows[p], false), rows.map((_, i) => i), n, 2)
  console.log('   with 2 components: misfit / noise', part(two.misfit))
  if (noise < 5) assert(two.misfit.filter(v => v > 1.5).length > 3 * r.misfit.filter(v => v > 1.5).length && two.misfit.filter(v => v > 1.5).length > 0.1 * n)
}
// reflectance: a band 30 % deep on a sloping continuum
const d = overHull(x, x.map(v => (0.4 + v / 5000) * (1 - 0.3 * Math.exp(-(((v - 700) / 60) ** 2)))), true)
assert(Math.abs(Math.max(...d) - 0.3) < 0.01 && Math.min(...d) > -0.01)
// fluorescence four times as strong as the bands: the curved background keeps it out, straight lines do not
{
  const f = Array.from({ length: 600 }, u), rows = f.map(q => { const h = 400 * u(), c = 700 + 200 * u(); return x.map((v, i) => 50 + q * pure[0][i] + (1 - q) * pure[1][i] + h * Math.exp(-(((v - c) / 450) ** 2)) + 2 * gauss()) })
  const go = at => unmix(x, at, f.map((_, i) => i), 600, 2)
  const r = await go(p => { const z = background(x, rows[p], 50); return z.map((v, i) => rows[p][i] - v) }), line = await go(p => overHull(x, rows[p], false))
  const s = [0, 1].map(j => Math.max(...r.spectra.map(q => cos(q, pure[j]))))
  console.log('fluorescence | similarity', s.map(v => v.toFixed(3)).join(' '), '| broad components', r.broad.join(), '| with straight lines', line.broad.join())
  assert(Math.min(...s) > 0.98 && !r.broad.includes(true) && line.broad.includes(true))
}
// bands at both ends of the range (hematite), without and with strong fluorescence
{
  const ax = Array.from({ length: 301 }, (_, i) => 100 + 4 * i), band = (v, [c, h, w]) => h / (1 + ((v - c) / (w / 2)) ** 2)
  const two = [[[128, 60, 12], [464, 100, 10], [206, 30, 14]], [[226, 100, 10], [292, 120, 12], [410, 60, 18], [1320, 150, 80]]].map(l => ax.map(v => l.reduce((t, b) => t + band(v, b), 0)))
  for (const [amp, least] of [[0, 0.94], [4000, 0.8]]) {
    const rows = Array.from({ length: 200 }, () => { const q = u(), h = amp * u(), c = 500 + 600 * u(), w = 300 + 300 * u(); return ax.map((v, i) => 50 + q * two[0][i] + (1 - q) * two[1][i] + h * Math.exp(-(((v - c) / w) ** 2)) + 2 * gauss()) })
    const r = await unmix(ax, p => { const z = background(ax, rows[p], 50); return z.map((v, i) => rows[p][i] - v) }, rows.map((_, i) => i), 200, 2)
    const s = two.map(p => Math.max(...r.spectra.map(q => cos(q, p))))
    console.log('bands at the ends, fluorescence', amp, '| similarity', s.map(v => v.toFixed(3)).join(' '))
    assert(Math.min(...s) > least)
  }
}
// every second pixel only noise on a curved background: no shares there
{
  const rows = Array.from({ length: 600 }, (_, i) => { const h = 400 * u(), q = u(); return x.map((v, c) => 50 + (i % 2 ? q * pure[0][c] + (1 - q) * pure[1][c] : 0) + h * Math.exp(-(((v - 800) / 450) ** 2)) + 2 * gauss()) })
  const go = keep => unmix(x, p => { const z = background(x, rows[p], 50); return z.map((v, i) => rows[p][i] - v) }, rows.map((_, i) => i).filter(keep), 600, 2)
  const r = await go(() => true), given = o => r.share[0].filter((v, i) => i % 2 === o && v >= 0).length / 300
  console.log('empty pixels | given a share', given(0).toFixed(3), '| with bands', given(1).toFixed(3))
  assert(given(0) < 0.1 && given(1) === 1 && !r.alike.length)
  console.log('only noise |', await go(i => i % 2 === 0).then(r => r.share[0].filter(v => v >= 0).length + ' pixels given a share', e => e.message))
}
console.log('unmix ok', Date.now() - time, 'ms')
