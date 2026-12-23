// Self-check of the pixel classes on simulated Raman maps with fluorescence. Run:
// for f in unmix maps; do npx esbuild src/$f.ts --bundle --format=esm --outfile=node_modules/.tmp/$f.mjs; done; node src/classes.check.mjs
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import assert from 'node:assert'
globalThis.matchMedia = () => ({ matches: false, addEventListener() {} }) // maps.ts imports the store, which reads the theme
globalThis.document = { addEventListener() {}, documentElement: { classList: { toggle() {}, add() {}, remove() {} }, style: {}, dataset: {} } }
const { background } = await import('../node_modules/.tmp/unmix.mjs'), { classify } = await import('../node_modules/.tmp/maps.mjs')

let seed = 5
const u = () => (seed = (seed * 16807) % 2147483647) / 2147483647, gauss = () => Math.sqrt(-2 * Math.log(u())) * Math.cos(2 * Math.PI * u())
const axis = Float64Array.from({ length: 401 }, (_, i) => 100 + 4 * i), n = 400
const minerals = [[[464, 100, 10], [206, 30, 14]], [[1086, 100, 8], [282, 35, 11]], [[820, 90, 14], [856, 100, 14]], []] // the last: no bands
const flat = (x, y) => { const z = background(x, y, 50); return z.map((v, i) => y[i] - v) }
for (const amp of [0, 100, 400, 4000]) {
  const cube = new Float32Array(n * 401)
  for (let p = 0; p < n; p++) {
    const h = amp * u(), c = 500 + 600 * u(), w = 300 + 300 * u(), s = 0.5 + u()
    axis.forEach((v, i) => { cube[p * 401 + i] = 50 + s * minerals[p % 4].reduce((t, [b, a, f]) => t + a / (1 + ((v - b) / (f / 2)) ** 2), 0) + h * Math.exp(-(((v - c) / w) ** 2)) + 2 * gauss() })
  }
  const { labels } = await classify({ name: 't', technique: 'raman', nx: 20, ny: 20, x: [], y: [], axis, cube }, 4, 100, 1700, null, flat)
  let right = 0
  for (let k = 1; k <= 4; k++) { const q = [0, 0, 0, 0]; labels.forEach((v, p) => { if (v === k) q[p % 4]++ }); right += Math.max(...q) / n }
  console.log('fluorescence', amp, '| pixels in the right class', (100 * right).toFixed(0) + ' %')
  assert(right > (amp > 1000 ? 0.85 : 0.98))
}
console.log('classes ok')
process.exit(0)
