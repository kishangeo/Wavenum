// Self-check of the Moessbauer fit: cd frontend && npx esbuild src/moss.ts --format=esm --outfile=node_modules/.tmp/moss.mjs && node src/moss.check.mjs
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import assert from 'node:assert'
import { fitMoss } from '../node_modules/.tmp/moss.mjs'
const ol = { name: 'olivine', kind: 'doublet', d: 1.14, q: 2.95, b: 0, w: 0.3 }, tr = { name: 'troilite', kind: 'sextet', d: 0.76, q: -0.15, b: 31, w: 0.35 }
let seed = 1
const u = () => (seed = (seed * 16807) % 2147483647) / 2147483647, gauss = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())
const x = Array.from({ length: 512 }, (_, i) => -11 + (22 * i) / 511)
const y = x.map(v => { const m = 1e6 * (1 - [-1, 1].reduce((s, k) => s + (0.05 * 0.15) / Math.PI / 2 / ((v - 1.14 - k * 1.475) ** 2 + 0.0225), 0)); return m + Math.sqrt(m) * gauss() })
const f = fitMoss(x, y, [{ ...ol, d: 1.1, q: 2.85 }, tr]), [a, b] = f.sites
assert(f.down && Math.abs(a.d - 1.14) < 5 * a.err.d && Math.abs(a.q - 2.95) < 5 * a.err.q && a.err.d < 0.01 && !a.note, JSON.stringify(a))
assert(b.area < 3 && b.note && Number.isFinite(b.err.d) && b.err.d < 10, JSON.stringify(b))  // troilite is not in this spectrum
if (!b.area) assert(b.d === tr.d && b.w === tr.w)  // its start values stay
const stuck = fitMoss(x, y, [{ ...ol, d: 0.3 }]).sites[0]
assert(/limit/.test(stuck.note), JSON.stringify(stuck))
console.log('moss ok')
