// H2O from FTIR absorbance (Beer-Lambert), as in SpecXY/SpecDB (Gies et al. 2024, Eq. 9).
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
//
// c(ppm wt H2O) = 1e6 * M(H2O) * A_tot / (t * rho * eps)
//   A_tot: total integrated absorbance (cm^-2) = orientation factor x measured A; t: thickness (cm);
//   rho: density (g/L); eps: integrated molar absorption coefficient (L mol^-1 cm^-2).
// (The equation as printed in Gies et al. 2024 lost its division signs; this is the dimensionally consistent form.)
import { NumField, useKept } from './NumField'
import { metric, type SpecMap } from './maps'
import { asTransmittance, dataOf, type Spectrum } from './store'
import SeriesCsv from './SeriesCsv'

const M_H2O = 18.01528

// eps in L mol^-1 cm^-2; density in g/cm3 (typical end-member values: edit for your sample)
export const CALIBRATIONS = [
  { id: 'lr97', name: 'Any mineral: Libowitzky & Rossman 1997 (wavenumber-dependent)', eps: NaN, rho: 3.3 },
  { id: 'cpx', name: 'Clinopyroxene: Bell et al. 1995', eps: 38300, rho: 3.3 },
  { id: 'opx', name: 'Orthopyroxene: Bell et al. 1995', eps: 80600, rho: 3.3 },
  { id: 'grt', name: 'Garnet (pyrope): Bell et al. 1995', eps: 6700, rho: 3.58 },
  { id: 'ol03', name: 'Olivine: Bell et al. 2003', eps: 28450, rho: 3.32 },
  { id: 'ol12', name: 'Olivine: Withers et al. 2012', eps: 45200, rho: 3.32 },
  { id: 'pl', name: 'Plagioclase: Johnson & Rossman 2003', eps: 107000, rho: 2.7 },
  { id: 'user', name: 'User-defined ε', eps: 10000, rho: 3.0 },
]
const ORIENT = [
  { f: 1, name: 'Sum of 3 polarised directions (×1)' },
  { f: 3, name: 'Isotropic mineral, one spectrum (×3)' },
  { f: 3, name: 'Unpolarised, randomly oriented grains (×3, approx.)' },
]

/** Libowitzky & Rossman (1997) Am. Mineral. 82, 1111-1115: eps_i = 246.6 (3753 - mean wavenumber). */
export const epsLR97 = (nu: number) => 246.6 * (3753 - nu)

/** ppm H2O per cm^-2 of measured integrated absorbance. */
export const ppmFactor = (thicknessUm: number, rhoGcm3: number, eps: number, orient: number) =>
  (1e6 * M_H2O * orient) / ((thicknessUm * 1e-4) * (rhoGcm3 * 1000) * eps)

/** Integrated absorbance over [x1, x2] above a straight baseline, and the absorbance-weighted mean wavenumber. */
function band(x: number[], y: number[], x1: number, x2: number) {
  const n = x.length
  const m: SpecMap = { name: '', technique: 'ftir', nx: 1, ny: 1, x: [0], y: [0], axis: Float64Array.from(x), cube: Float32Array.from(y) }
  const area = metric(m, 'area', x1, x2)[0]
  let w = 0, wx = 0
  const lo = Math.min(x1, x2), hi = Math.max(x1, x2)
  for (let k = 0; k < n; k++) if (x[k] >= lo && x[k] <= hi && y[k] > 0) { w += y[k]; wx += y[k] * x[k] }
  return { area, nu: w > 0 ? wx / w : (lo + hi) / 2 }
}

/** Why Beer-Lambert does not apply to this spectrum; '' if it does. */
const problemOf = (s: Spectrum) => {
  const on = (type: string) => s.pipeline.some(p => p.enabled && p.type === type)
  return asTransmittance(s) ? 'The spectrum is in transmittance, not absorbance' : on('normalize') ? 'Normalization removed the absorbance scale'
    : on('derivative') ? 'This is a derivative, not absorbance' : ''
}

type Props = {
  /** Peaks tab: the active spectrum. */
  a?: Spectrum
  /** Map tab: receives the ppm-per-absorbance factor to use as the map calibration C. */
  onFactor?: (c: number, window: [number, number]) => void
}

export default function Water({ a, onFactor }: Props) {
  const [cal, setCal] = useKept('h2o cal', 'cpx')
  const [eps, setEps] = useKept('h2o eps', 10000)
  const [rho, setRho] = useKept('h2o rho', 3.3)
  const [t, setT] = useKept('h2o t', 100)
  const [orient, setOrient] = useKept('h2o orient', 0)
  const [win, setWin] = useKept<[number, number]>('h2o win', [3000, 3800])
  const c = CALIBRATIONS.find(k => k.id === cal)!
  const pick = (id: string) => { const k = CALIBRATIONS.find(q => q.id === id)!; setCal(id); setRho(k.rho); if (id === 'user') setEps(k.eps) }
  const lo = Math.min(...win), hi = Math.max(...win)
  /** Everything the card shows for one spectrum; without one, the factor for the window centre. */
  const calc = (s?: Spectrum) => {
    const d = s && dataOf(s), o = d ? d.x.map((_, i) => i).sort((i, j) => d.x[i] - d.x[j]) : []
    const x = o.map(i => d!.x[i]), y = o.map(i => d!.y[i])
    // a band the spectrum does not reach would be integrated over the part that is there: no number then
    const short = !!d && (lo < x[0] || hi > x[x.length - 1])
    const why = short ? `The spectrum (${Math.round(x[0])}–${Math.round(x[x.length - 1])} cm⁻¹) does not cover the whole band` : s ? problemOf(s) : ''
    const b = d && !why ? band(x, y, lo, hi) : null
    const nu = b?.nu ?? (lo + hi) / 2
    const e = cal === 'lr97' ? epsLR97(nu) : cal === 'user' ? eps : c.eps
    const k = ppmFactor(t, rho, e, ORIENT[orient].f), ok = Number.isFinite(k) && k > 0
    const problem = why || (b && ok && b.area <= 0 ? 'No band above a straight baseline in this range' : '')
    const fitSum = problem ? 0 : s?.fit?.table.filter(p => p.center >= lo && p.center <= hi).reduce((q, p) => q + p.area, 0) ?? 0
    return { b, nu, e, k, ok, problem, fitSum }
  }
  const { b, nu, e, k, ok, problem, fitSum } = calc(a)
  const num = (label: string, v: number, set: (n: number) => void, step = 'any') => (
    <label className="text-xs">{label}<NumField className="field" step={step} value={v} onValue={v => set(v)} /></label>
  )
  const rows = (s: Spectrum) => {
    const r = calc(s), v = !!r.b && r.ok && !r.problem, f = v && r.fitSum > 0
    return [[v ? r.b!.area : '', v ? r.e : '', v ? r.k * r.b!.area : '', f ? r.fitSum : '', f ? r.k * r.fitSum : '', t, rho, ORIENT[orient].f, r.problem]]
  }

  return (
    <div className="card space-y-1.5">
      <div className="flex items-center"><span className="label flex-1">H₂O content (Beer–Lambert)</span>
        {a && <SeriesCsv a={a} name="h2o" what={`H2O content, ${c.name}, band ${lo}-${hi} cm-1; the same thickness and density are used for every spectrum`} rows={rows}
          head={['integrated absorbance (cm⁻²)', 'ε (L mol⁻¹ cm⁻²)', 'H₂O (ppm wt)', 'fitted peaks in band (cm⁻²)', 'H₂O from fitted peaks (ppm wt)', 'thickness (µm)', 'density (g/cm³)', 'orientation factor', 'note']} />}</div>
      <select className="field" value={cal} onChange={ev => pick(ev.target.value)}>
        {CALIBRATIONS.map(q => <option key={q.id} value={q.id}>{q.name}</option>)}
      </select>
      <div className="grid grid-cols-2 gap-1">
        {num('Band from (cm⁻¹)', win[0], v => setWin([v, win[1]]))}
        {num('to (cm⁻¹)', win[1], v => setWin([win[0], v]))}
        {num('Thickness (µm)', t, setT)}
        {num('Density (g/cm³)', rho, setRho)}
        {cal === 'user' ? num('ε (L mol⁻¹ cm⁻²)', eps, setEps) : (
          <div className="text-xs">ε (L mol⁻¹ cm⁻²)<div className="field tabular-nums">{Number.isFinite(e) ? e.toFixed(0) : '–'}</div></div>
        )}
      </div>
      <select className="field" value={orient} onChange={ev => setOrient(+ev.target.value)}>
        {ORIENT.map((o, i) => <option key={i} value={i}>{o.name}</option>)}
      </select>
      {cal === 'lr97' && <p className="text-[11px] text-slate-500">ε = 246.6 (3753 − ν̄) with ν̄ = {nu.toFixed(0)} cm⁻¹ {a ? '(absorbance-weighted mean of the band)' : '(window centre; use the band mean)'}.</p>}
      {problem && <p className="text-[11px] text-amber-700 dark:text-amber-400">{problem}, so no H₂O content is given.</p>}
      {b && ok && !problem && (
        <div className="space-y-0.5 text-xs tabular-nums">
          <div className="flex justify-between"><span>Integrated absorbance</span><span>{b.area.toFixed(2)} cm⁻²</span></div>
          <div className="flex justify-between font-medium"><span>H₂O</span><span>{(k * b.area).toFixed(0)} ppm wt</span></div>
          {fitSum > 0 && (
            <div className="flex justify-between"><span>From fitted peaks in band</span><span>{fitSum.toFixed(2)} cm⁻² → {(k * fitSum).toFixed(0)} ppm</span></div>
          )}
        </div>
      )}
      {onFactor && (
        <button className="btn w-full" disabled={!ok} onClick={() => onFactor(k, win)}>
          Make H₂O map (area {Math.min(...win)}–{Math.max(...win)} × {ok ? k.toPrecision(4) : '–'} ppm per cm⁻²)
        </button>
      )}
      <p className="text-[11px] text-slate-500">
        c = 10⁶ · M(H₂O) · f · A / (t · ρ · ε), on absorbance spectra with the background removed. Check that ε suits your mineral and
        band range; densities are typical values (SpecXY, Gies et al. 2024, Eq. 9).
      </p>
    </div>
  )
}
