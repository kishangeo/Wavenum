// Peak Analyzer tab: auto/manual peaks, profile fitting, peak table. Author: Kishan Tiwari
import type React from 'react'
import { useEffect, useRef, useState } from 'react'
import { autoFit } from './autoFit'
import McFit from './McFit'
import Moss from './MossPanel'
import { useKept } from './NumField'
import { ConfirmButton } from './Plot'
import Bands from './MaficBands'
import { ContinuumHint, TransmittanceHint } from './Preprocess'
import SeriesCsv from './SeriesCsv'
import Water from './Water'

declare const __APP_VERSION__: string
import { Radiation } from './Radiation'
import { TECH, tubeOf, useWl, api, fitRange, dataOf, sameProc, download, num, useActive, useStore, type Fit, type FitRow, type Peak, type Spectrum } from './store'

// Carbonaceous-matter Raman parameters from fitted D and G bands, with published thermometers.
// Equations checked against the papers:
//   Beyssac et al. (2002) J. Metamorph. Geol. 20, 859-871, eq. (1): T = -445 R2 + 641, R2 = D1/(G+D1+D2) areas
//   Kouketsu et al. (2014) Island Arc 23, 33-50, Eqs. 1-2 (Fig. 7): T = -2.15 FWHM-D1 + 478; T = -6.78 FWHM-D2 + 535
//   Busemann et al. (2007) MAPS 42, 1387-1416, Eq. (1): PMT = 931 - 5.10 GammaD + 0.0091 GammaD^2
export function carbonOf(rows: FitRow[]) {
  const best = (lo: number, hi: number) => rows.filter(r => r.center >= lo && r.center <= hi).sort((p, q) => q.height - p.height)[0]
  const d = best(1300, 1400), g = best(1540, 1605)
  if (!d || !g) return null
  const d2 = rows.find(r => r.center > 1605 && r.center <= 1635 && r !== g)
  const r1 = d.height / g.height
  const r2 = d.area / (d.area + g.area + (d2?.area ?? 0))
  const tB = -445 * r2 + 641, tK = -2.15 * d.fwhm + 478, tK2 = d2 ? -6.78 * d2.fwhm + 535 : NaN, tPMT = 931 - 5.1 * d.fwhm + 0.0091 * d.fwhm ** 2
  return { d, g, d2, r1, r2, tB, tK, tK2, tPMT }
}

function Carbon({ a }: { a: Spectrum }) {
  const c = a.fit && carbonOf(a.fit.table)
  if (!c) return null
  const { d, g, d2, r1, r2, tB, tK, tK2, tPMT } = c
  const row = (label: string, v: string, note = '') => (
    <div className="flex justify-between gap-2"><span>{label}</span><span className="tabular-nums">{v} <span className="text-slate-500">{note}</span></span></div>
  )
  const inR = (t: number, lo: number, hi: number) => (t >= lo && t <= hi ? '' : '(outside calibration)')
  return (
    <div className="card space-y-0.5 text-xs">
      <div className="flex items-center"><span className="label flex-1">Carbon D / G bands</span>
        <SeriesCsv a={a} name="carbon" what="carbon D and G bands of the fitted spectra; each thermometer is only valid with its own fitting protocol and range"
          head={['D position (cm⁻¹)', 'D FWHM (cm⁻¹)', 'G position (cm⁻¹)', 'G FWHM (cm⁻¹)', 'R1 = I(D)/I(G)', 'R2 = A(D)/A(D+G+D2)', 'D2 fitted', 'T Beyssac 2002 (°C)', 'T Kouketsu 2014 D1 (°C)', 'T Kouketsu 2014 D2 (°C)', 'PMT Busemann 2007 (°C)', 'note']}
          rows={s => {
            const q = s.fit && carbonOf(s.fit.table)
            if (!q) return []
            const out = [['Beyssac', q.tB, 330, 650], ['Kouketsu D1', q.tK, 150, 400], ['Kouketsu D2', q.tK2, 150, 400]] as [string, number, number, number][]
            return [[q.d.center, q.d.fwhm, q.g.center, q.g.fwhm, q.r1, q.r2, q.d2 ? 'yes' : 'no', q.tB, q.tK, q.tK2, q.tPMT,
              out.filter(([, t, lo, hi]) => t < lo || t > hi).map(([n]) => `${n} outside calibration`).join('; ')]]
          }} /></div>
      {row('D position / FWHM', `${d.center.toFixed(1)} / ${d.fwhm.toFixed(1)} cm⁻¹`)}
      {row('G position / FWHM', `${g.center.toFixed(1)} / ${g.fwhm.toFixed(1)} cm⁻¹`)}
      {row('R1 = I(D)/I(G)', r1.toFixed(3))}
      {row(`R2 = A(D)/A(D+G${d2 ? '+D2' : ''})`, r2.toFixed(3))}
      {row('T, Beyssac et al. 2002', `${tB.toFixed(0)} °C`, inR(tB, 330, 650))}
      {row('T, Kouketsu et al. 2014 (D1 width)', `${tK.toFixed(0)} °C`, inR(tK, 150, 400))}
      {d2 && row('T, Kouketsu et al. 2014 (D2 width)', `${tK2.toFixed(0)} °C`, inR(tK2, 150, 400))}
      {row('PMT, Busemann et al. 2007', `${tPMT.toFixed(0)} °C`)}
      <p className="pt-1 text-[11px] text-slate-500">Each thermometer is only valid with its own fitting protocol. <b>Beyssac 2002</b>: R2 = D1/(G+D1+D2) band areas from Voigt fits, 514.5 nm laser, regional metamorphism, 330–650 °C, ±50 °C. <b>Kouketsu 2014</b>: FWHM of D1 (±30 °C, preferred for 200–400 °C) and of D2 (±50 °C, better for 150–200 °C), applicable c. 150–400 °C while D1 is more intense than G. <b>Busemann 2007</b>: D-band width of chondritic insoluble organic matter, D and G fitted as two Lorentzians on a linear background, 532 nm laser, second-order polynomial fit (R² = 0.95). Here D2 is counted only if you fitted a separate component at 1605–1635 cm⁻¹.</p>
    </div>
  )
}

// Olivine Fo from the ~820 / ~850 cm-1 doublet: Kuebler et al. (2006) GCA 70, 6201-6222,
// Eqs. (1)-(3) with the Table 4 coefficients (transcribed from the paper, signs checked against the PDF).
// Fo = 100 Mg/(Mg+Fe+Mn), molar. x1 = DB1 position, x2 = DB2 position.
export function olivineFo(x1: number, x2: number) {
  return {
    db1: -484679.04514555 + 1172.7260643126 * x1 - 0.70922596841326 * x1 * x1,
    db2: -38847.125692649 + 86.908635300809 * x2 - 0.04838169365694 * x2 * x2,
    both: -206232.988995287 + 80.190397775029 * x1 + 399.350231139156 * x2 - 0.0424363912074934 * x1 * x1 - 0.235797345103088 * x2 * x2,
  }
}

function olivineOf(s: Spectrum) {
  const peaks = s.fit ? s.fit.table.map(r => ({ x: r.center, y: r.height })) : s.peaks
  const best = (lo: number, hi: number) => peaks.filter(p => p.x >= lo && p.x <= hi).sort((p, q) => q.y - p.y)[0]
  const p1 = best(812, 828), p2 = best(834, 860)
  if (!p1 || !p2) return null
  const fo = olivineFo(p1.x, p2.x)
  const out = p1.x < 815 || p1.x > 824.7 || p2.x < 837.4 || p2.x > 856.7
  return { p1, p2, fo, out }
}

function Olivine({ a }: { a: Spectrum }) {
  const o = olivineOf(a)
  if (!o) return null
  const { p1, p2, fo, out } = o
  const row = (label: string, v: string, note = '') => (
    <div className="flex justify-between gap-2"><span>{label}</span><span className="tabular-nums">{v} <span className="text-slate-500">{note}</span></span></div>
  )
  return (
    <div className="card space-y-0.5 text-xs">
      <div className="flex items-center"><span className="label flex-1">Olivine doublet → Fo (Kuebler et al. 2006)</span>
        <SeriesCsv a={a} name="olivine_fo" what="olivine Fo from the Raman doublet (Kuebler et al. 2006)"
          head={['DB1 (cm⁻¹)', 'DB2 (cm⁻¹)', 'Fo two-peak (Eq. 3)', 'Fo DB1 (Eq. 1)', 'Fo DB2 (Eq. 2)', 'positions from', 'note']}
          rows={s => { const q = olivineOf(s); return q ? [[q.p1.x, q.p2.x, q.fo.both, q.fo.db1, q.fo.db2, s.fit ? 'fit' : 'peak maxima', q.out ? 'outside calibration' : '']] : [] }} /></div>
      {row('DB1 / DB2 position', `${p1.x.toFixed(1)} / ${p2.x.toFixed(1)} cm⁻¹`)}
      {row('Fo, two-peak (Eq. 3)', fo.both.toFixed(0), '± 10')}
      {row('Fo, DB1 only (Eq. 1)', fo.db1.toFixed(0), 'better for Fe-rich')}
      {row('Fo, DB2 only (Eq. 2)', fo.db2.toFixed(0), 'better for Mg-rich')}
      {out && <p className="text-amber-600 dark:text-amber-400">Peak position outside the calibration data (DB1 815.0–824.7, DB2 837.4–856.7 cm⁻¹): result is an extrapolation.</p>}
      <p className="pt-1 text-[11px] text-slate-500">Fo = 100·Mg/(Mg+Fe+Mn). The calibration assumes peak positions accurate to about ±0.5 cm⁻¹, so calibrate the x axis (e.g. Si 520.7 cm⁻¹) and fit the doublet rather than reading raw maxima. Only shown when both peaks are present; other minerals with bands here will give meaningless values.</p>
    </div>
  )
}

// A band the fit left out shows as a bump in the residual, well above its noise: return its position.
export function missedPeak(f: Fit, centers: number[], times = 6) {
  const r = f.residual.map((_, i, v) => { const w = v.slice(Math.max(0, i - 2), i + 3); return w.reduce((s, a) => s + a, 0) / w.length })
  const d = f.residual.slice(1).map((v, i) => Math.abs(v - f.residual[i])).sort((p, q) => p - q)
  const noise = (d[d.length >> 1] ?? 0) / 0.954  // median |first difference| of white noise = 0.954 sd
  const span = Math.max(...f.fit) - Math.min(...f.fit)
  const i = r.indexOf(Math.max(...r))
  const x = f.x[i], gap = Math.abs(f.x[f.x.length - 1] - f.x[0]) / 100
  return r[i] > times * noise && r[i] > 0.03 * span && centers.every(c => Math.abs(c - x) > gap) ? x : null
}

const SD = ['center', 'height', 'fwhm', 'area'] as const
const sdOf = (r: FitRow) => SD.map(k => r.err?.[k] ?? NaN)

export default function Peaks() {
  const st = useStore()
  const a = useActive()
  const xrd = st.technique === 'xrd', vnir = st.technique === 'vnir', tech = TECH[st.technique]
  const [prom, setProm] = useKept(`${st.technique} prominence`, 0.05)
  const [tried, setTried] = useState<number | null>(null)
  const [copied, setCopied] = useState<boolean | null>(null)
  const [height, setHeight] = useKept(`${st.technique} height`, 0)
  const [dist, setDist] = useKept(`${st.technique} distance`, tech.dist)
  const [auto, setAuto] = useState(false)
  const [profile, setProfile] = useKept(`${st.technique} profile`, 'lorentzian')
  const [range, setRange] = useKept<[string, string]>(`${st.technique} region`, ['', ''])
  const [busy, setBusy] = useState(false)

  const lastFind = useRef(0)  // a slow older reply must not replace a newer one
  const find = async () => {
    if (!a) return
    const n = ++lastFind.current
    try {
      const d = dataOf(a)
      const peaks = await api<Peak[]>('/peaks/find', { x: d.x, y: d.y, prominence: prom, height, distance: dist })
      if (n !== lastFind.current) return
      if (sameProc(a)) st.patch(a.id, { peaks, fit: undefined })
      else if (!auto) throw new Error('The processing changed during the search. Press Find peaks again.')
    } catch (e) { st.fail(e) }
  }
  // live preview while dragging sliders
  useEffect(() => {
    if (!auto) return
    const t = setTimeout(find, 80)
    return () => clearTimeout(t)
  }, [prom, height, dist, auto, a?.proc])

  const [wl, setWl] = useWl(), tube = tubeOf(wl), dNote = (t: typeof tube) => `, d for ${t[0] && t[0].slice(0, 2) + ' Kα1 '}${t[2]} Å`
  if (!a) return <p className="text-xs text-slate-500">Load a spectrum to analyse peaks.</p>

  if (a.technique === 'moss') return <Moss a={a} />

  const fit = async (peaks = a.peaks) => {
    setBusy(true)
    try {
      const d = dataOf(a)
      const r = await api<Fit>('/peaks/fit', {
        x: d.x, y: d.y, centers: peaks.map(p => p.x), profile,
        ...fitRange(range),
      })
      if (!sameProc(a)) throw new Error('The processing changed during the fit, so its result was dropped. Fit again.')
      st.patch(a.id, { peaks, fit: r })
    } catch (e) { st.fail(e) } finally { setBusy(false) }
  }

  const auto_ = async () => {
    setBusy(true); setTried(0)
    try {
      const d = dataOf(a), r = fitRange(range)
      const best = await autoFit(a.peaks.map(p => p.x), (centers, profile) => api<Fit>('/peaks/fit', { x: d.x, y: d.y, centers, profile, ...r }), (f, c) => missedPeak(f, c, 3), setTried)
      if (!sameProc(a)) throw new Error('The processing changed during the fit, so its result was dropped. Fit again.')
      setProfile(best.profile)
      const at = (c: number) => { const k = d.x.reduce((b, x, i) => (Math.abs(x - c) < Math.abs(d.x[b] - c) ? i : b), 0); return a.peaks.find(p => p.x === c) ?? { x: d.x[k], y: d.y[k] } }
      st.patch(a.id, { peaks: best.centers.map(at), fit: best.fit })
      st.done(`${best.fit.table.length} ${best.profile[0].toUpperCase() + best.profile.slice(1)} peak(s) describe the data best (lowest BIC): ${best.added} added, ${best.dropped} removed. ${best.early ? 'Stopped after a minute, so more may be found by running it again. ' : ''}Check the residual.`)
    } catch (e) { st.fail(e) } finally { setBusy(false); setTried(null) }
  }

  const head = a.fit ? ['Center', 'Intensity', 'FWHM', 'Area', 'R²'] : ['Center', 'Intensity', 'FWHM']
  const rows: number[][] = a.fit
    ? a.fit.table.map(r => [r.center, r.height, r.fwhm, r.area, r.r2])
    : a.peaks.map(p => [p.x, p.y, p.fwhm ?? NaN])
  const bragg = (x: number, ka1 = tube[2]) => ka1 / (2 * Math.sin((x * Math.PI) / 360)) // d-spacing from the K-alpha-1 line of the tube
  if (xrd) {
    head.push('d (Å)')
    rows.forEach(r => r.push(bragg(r[0])))
  }
  const sdHead = [`sd Center (${tech.unit})`, 'sd Intensity', `sd FWHM (${tech.unit})`, 'sd Area']
  const sds = a.fit?.table.some(r => r.err) ? a.fit.table.map(sdOf) : null
  const unitHead = [...head.map(h => h === 'Center' || h === 'FWHM' ? `${h} (${tech.unit})` : h), ...(sds ? sdHead : [])] // exported tables carry units
  const text = (sep: string) => [unitHead.join(sep), ...rows.map((r, k) => [...r, ...(sds?.[k] ?? [])].map(num).join(sep))].join('\n')
  const fmt = (v: number, i: number) => (Number.isNaN(v) ? '–' : head[i] === 'R²' || head[i] === 'd (Å)' || (vnir && head[i] !== 'Area') ? v.toFixed(4) : Math.abs(v) >= 1e6 || (Math.abs(v) < 0.01 && v !== 0) ? v.toExponential(2) : v.toFixed(2))
  const slider = (label: string, v: number, set: (n: number) => void, min: number, max: number, step: number) => (
    <label className="block text-xs">
      <span className="flex justify-between"><span>{label}</span><span className="tabular-nums text-slate-500">{v}</span></span>
      <input type="range" className="slider w-full" style={{ '--p': `${((v) - (min)) / ((max) - (min)) * 100}%` } as React.CSSProperties} min={min} max={max} step={step} value={v} onChange={e => { set(+e.target.value); setAuto(true) }} />
    </label>
  )

  return (
    <div className="space-y-2">
      <TransmittanceHint />
      <ContinuumHint />
      {vnir && <Bands a={a} />}
      <div className="card space-y-1.5">
        <div className="label">Auto peak finder</div>
        {slider('Prominence (fraction of range)', prom, setProm, 0.005, 0.5, 0.005)}
        {slider('Minimum height (fraction of range)', height, setHeight, 0, 0.9, 0.01)}
        {slider(`Minimum distance (${tech.unit})`, dist, setDist, xrd ? 0.05 : vnir ? 0.01 : 1, xrd ? 5 : vnir ? 0.5 : 100, xrd ? 0.05 : vnir ? 0.01 : 1)}
        <div className="flex gap-1">
          <button className="btn btn-primary flex-1" onClick={find}>Find peaks</button>
          <ConfirmButton label="Clear" ask="Clear the fit too?" skip={!a.fit} onConfirm={() => { setAuto(false); st.patch(a.id, { peaks: [], fit: undefined }) }} />
        </div>
        <label className="flex items-center gap-2 text-xs">
          <input type="checkbox" checked={st.peakEdit} onChange={e => { setAuto(false); st.set({ peakEdit: e.target.checked }) }} />
          Manual edit: click the spectrum to add / remove a peak
        </label>
      </div>

      <div className="card space-y-1.5">
        <div className="label">Peak fitting / deconvolution</div>
        <select className="field" value={profile} onChange={e => setProfile(e.target.value)}>
          <option value="lorentzian">Lorentzian</option><option value="gaussian">Gaussian</option><option value="voigt">Voigt</option>
        </select>
        <div className="flex items-center gap-1 text-xs">
          Region <input className="field" inputMode="decimal" aria-label="Fit region start" placeholder="min" value={range[0]} onChange={e => setRange([e.target.value, range[1]])} />
          – <input className="field" inputMode="decimal" aria-label="Fit region end" placeholder="max" value={range[1]} onChange={e => setRange([range[0], e.target.value])} />
        </div>
        <button className="btn btn-primary w-full" disabled={!a.peaks.length || busy} onClick={() => fit()}>{busy ? 'Fitting…' : `Fit ${a.peaks.length} peak(s)`}</button>
        <button className="btn w-full" disabled={!a.peaks.length || busy} onClick={auto_} title="Fits with all three profiles, adds bands that the residual shows, removes peaks the data do not need, and keeps the best by the Bayesian information criterion">{tried === null ? 'Choose profile and number of peaks' : `Trying profiles and peaks… ${tried} fit(s) done`}</button>
        {(() => {
          const m = a.fit && missedPeak(a.fit, a.peaks.map(p => p.x))
          if (m == null) return null
          const d = dataOf(a), k = d.x.reduce((b, x, i) => (Math.abs(x - m) < Math.abs(d.x[b] - m) ? i : b), 0)
          const add = () => fit([...a.peaks, { x: d.x[k], y: d.y[k] }].sort((p, q) => p.x - q.x))
          return <p className="rounded-md bg-amber-50 p-1.5 text-xs text-amber-800 dark:bg-amber-950/50 dark:text-amber-300">
            The residual has a peak near {m.toFixed(tech.dec)} {tech.unit}: a band may be missing.{' '}
            <button className="font-semibold underline" disabled={busy} onClick={add}>Add it and refit</button></p>
        })()}
        <p className="text-[11px] text-slate-500">Fits every marked peak inside the region (blank = whole spectrum) plus a linear background.</p>
      </div>

      <McFit a={a} profile={profile} range={range} />

      {st.technique === 'ftir' && <Water a={a} />}
      {st.technique === 'raman' && <Carbon a={a} />}
      {st.technique === 'raman' && <Olivine a={a} />}

      <div className="card">
        <div className="mb-1 flex items-center gap-1">
          <span className="label flex-1">Peak table ({rows.length})</span>
          <button className="btn" disabled={!rows.length} title="Copy the table, tab-separated, for pasting into a spreadsheet" onClick={() => {
            navigator.clipboard.writeText(text('\t')).then(() => setCopied(true), () => setCopied(false))
            setTimeout(() => setCopied(null), 1500)
          }}>{copied === null ? 'Copy' : copied ? 'Copied' : 'Copy failed'}</button>
          <button className="btn" disabled={!rows.length} onClick={() => download(`${a.name}_peaks.csv`,
            `# Wavenum ${__APP_VERSION__}, ${TECH[st.technique].label} spectrum ${a.name}, ${a.fit ? `${a.fit.profile} fit, R² ${a.fit.r2.toFixed(4)}` : 'peak positions only (not fitted)'}${xrd ? dNote(tube) : ''}\n` + text(','), 'text/csv')}>CSV</button>
          <SeriesCsv a={a} many name="peaks" what={`peaks of the visible ${TECH[st.technique].label} spectra${xrd ? ', d for the wavelength of each' : ''}`}
            head={['profile', `Center (${tech.unit})`, 'Intensity', `FWHM (${tech.unit})`, 'Area', 'R²', ...sdHead, ...(xrd ? ['d (Å)', 'wavelength (Å)'] : [])]}
            rows={s => (s.fit ? s.fit.table.map(r => [s.fit!.profile, r.center, r.height, r.fwhm, r.area, r.r2, ...sdOf(r)]) : s.peaks.map(p => ['not fitted', p.x, p.y, p.fwhm ?? NaN, NaN, NaN, NaN, NaN, NaN, NaN]))
              .map(r => (xrd ? [...r, bragg(r[1] as number, tubeOf(s.wl ?? st.wl)[2]), tubeOf(s.wl ?? st.wl)[2]] : r))} />
        </div>
        {xrd && <div className="mb-1 flex items-center justify-between gap-2 text-xs"><span>Radiation{tube[0] && ` (d from ${tube[2]} Å)`}{a.wl && ', from the file'}</span>
          <Radiation wl={wl} onWl={setWl} title="Also used by Mineral ID" />
        </div>}
        {rows.length === 0 ? <p className="py-3 text-center text-xs text-slate-500">No peaks yet. Use Find peaks, or turn on manual edit and click the spectrum.</p> : <div className="max-h-72 overflow-auto">
          <table className="w-full text-right text-xs tabular-nums">
            <thead><tr className="text-slate-500">{head.map(h => <th key={h} className="px-1 font-medium">{h}</th>)}</tr></thead>
            <tbody>{rows.map((r, k) => <tr key={k} className="border-t border-slate-200 dark:border-slate-800">{r.map((v, i) => { const e = i < 4 ? sds?.[k][i] : undefined; return <td key={i} className="px-1">{fmt(v, i)}{sds && i < 4 && <div className="text-[10px] text-slate-500" title={Number.isFinite(e) ? 'Standard error' : 'No standard error: the fit stopped at a limit here'}>± {Number.isFinite(e) ? +e!.toPrecision(2) : '–'}</div>}</td> })}</tr>)}</tbody>
          </table>
        </div>}
        {sds && <p className="pt-1 text-[11px] text-slate-500">±: standard error of the fit, for independent noise and the right number of peaks. Smoothing before the fit makes it too small.</p>}
      </div>
    </div>
  )
}
