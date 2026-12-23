// Self-check of pdfText.ts. Author: Kishan Tiwari
// npx esbuild src/pdfText.ts --format=esm --outfile=node_modules/.tmp/pdfText.mjs && node src/pdfText.check.mjs
import assert from 'node:assert'
import { pdfParts } from '../node_modules/.tmp/pdfText.mjs'
const f = s => pdfParts(s).parts.map(p => ({ plain: '', sup: '^', sub: '_', greek: '@' })[p.kind] + p.text).join('|')
assert.equal(f('Raman shift (cm⁻¹)'), 'Raman shift (cm|^–1|)')
assert.equal(f('2θ (°)'), '2|@q| (°)')
assert.equal(f('Fe²·⁵⁺ and Fe³⁺'), 'Fe|^2·5+| and Fe|^3+')
assert.equal(f('fit (R² 0.99), µm²'), 'fit (R² 0.99), µm²')
assert.equal(f('SiO₂ −10 ΔEQ'), 'SiO|_2| –10 |@D|EQ')
assert.deepEqual(pdfParts('岩石 1').bad, ['岩', '石'])
const greek = 'αβγδεζηθικλμνξοπρστυφχψωΑΒΓΔΕΖΗΘΙΚΛΜΝΞΟΠΡΣΤΥΦΧΨΩ'
assert.equal(pdfParts(greek).parts[0].text.length, 48)
console.log('pdfText ok')
