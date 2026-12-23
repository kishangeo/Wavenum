// Self-check of autoFit.ts with the real fit engine. Needs the app on localhost:8765. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
// npx esbuild src/autoFit.ts --format=esm --outfile=node_modules/.tmp/autoFit.mjs && node src/autoFit.check.mjs
import { autoFit } from '../node_modules/.tmp/autoFit.mjs'
import fs from 'node:fs'
// missedPeak as in Peaks.tsx
const src = fs.readFileSync(new URL('./Peaks.tsx', import.meta.url), 'utf8').match(/export function missedPeak[\s\S]*?\n\}\r?\n/)[0]
const missed = new Function(src.replace('export ', '').replace('(f: Fit, centers: number[], times = 6)', '(f, centers, times = 6)') + '; return missedPeak')()
let seed = +(process.argv[3] ?? 11)
const u = () => (seed = (seed * 16807) % 2147483647) / 2147483647, gauss = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())
const L = (v, c, h, w) => h / (1 + ((v - c) / (w / 2)) ** 2), G = (v, c, h, w) => h * Math.exp(-4 * Math.log(2) * ((v - c) / w) ** 2)
const x = Array.from({ length: 401 }, (_, i) => 300 + i)
const cases = {
  'one Lorentzian': ['lorentzian', [[464, 100, 10]], [464]],
  'one Gaussian': ['gaussian', [[464, 100, 14]], [464]],
  'two, one marked twice': ['lorentzian', [[400, 100, 10], [560, 60, 12]], [400, 560, 640]],
  'doublet, one marked': ['lorentzian', [[480, 100, 14], [506, 45, 14]], [480]],
  'three, one weak': ['gaussian', [[390, 100, 14], [470, 60, 14], [600, 12, 14]], [390, 470]],
}
const smooth = y => y.map((_, i) => { const w = y.slice(Math.max(0, i - 3), i + 4); return w.reduce((a, b) => a + b, 0) / w.length })
const post = async (centers, profile, y) => { const r = await fetch('http://localhost:8765/api/peaks/fit', { method: 'POST', headers: { 'content-type': 'application/json' }, body: JSON.stringify({ x, y, centers, profile }) }); if (!r.ok) throw new Error(await r.text()); return r.json() }
const only = process.argv[2]
await Promise.all([false, true].filter(s => !only || String(s) === only).map(async sm => {
  for (const [name, [shape, peaks, marks]] of Object.entries(cases)) {
    const runs = +(process.argv[4] ?? 3); let shapeOk = 0, nOk = 0; const got = []
    for (let k = 0; k < runs; k++) {
      let y = x.map(v => 20 + 0.01 * v + peaks.reduce((t, p) => t + (shape === 'gaussian' ? G : L)(v, ...p), 0) + 2 * gauss())
      if (sm) y = smooth(y)
      const r = await autoFit(marks, (c, p) => post(c, p, y), (f, c) => missed(f, c, 3))
      shapeOk += r.profile === shape; nOk += r.centers.length === peaks.length; got.push(r.profile[0] + r.centers.length)
    }
    console.log(sm ? 'smoothed' : 'raw     ', name.padEnd(24), `shape ${shapeOk}/${runs}`, `number ${nOk}/${runs}`, got.join(' '))
  }
}))
