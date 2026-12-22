// Reflectance: the 1 and 2 µm bands of olivine and pyroxene, and ordinary-chondrite mineralogy from them.
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import { useEffect, useState } from 'react'
import { dunn2010, maficBands, type Band } from './bands'
import { csvHead, download, num, reflectanceOf, useStore, type Spectrum } from './store'

export default function Bands({ a }: { a: Spectrum }) {
  const fail = useStore(s => s.fail)
  const vis = useStore(s => s.spectra).filter(s => s.technique === 'vnir' && s.visible)
  const [r, setR] = useState<{ one: Band | null; two: Band | null } | null>(null)
  useEffect(() => {
    let live = true
    reflectanceOf(a).then(d => live && setR(maficBands(d.x, d.y))).catch(e => live && fail(e))
    return () => { live = false }
  }, [a.id, a.pipeline])
  if (!r) return null
  const { one, two } = r
  const lo = Math.min(...a.x.slice(0, 1), ...a.x.slice(-1)), hi = Math.max(...a.x.slice(0, 1), ...a.x.slice(-1))
  const bar = one && two ? two.area / one.area : null
  const oc = one && bar !== null && one.center >= 0.9 && one.center <= 1.06 && bar <= 1.3 ? dunn2010(one.center, bar) : null
  const rows: [string, (b: Band) => number, number][] = [['Centre (µm)', b => b.center, 3], ['Depth (%)', b => b.depth * 100, 1],
    ['Width, FWHM (µm)', b => b.width, 3], ['Area (µm)', b => b.area, 4], ['Shoulders (µm)', b => b.left, 2]]
  const show = (b: Band | null, f: (b: Band) => number, d: number, label: string) => !b ? '–' : label.startsWith('Shoulders') ? `${b.left.toFixed(2)}–${b.right.toFixed(2)}` : f(b).toFixed(d)
  const csv = () => download(`${a.name}_bands.csv`, [csvHead(`1 and 2 µm bands of ${a.name}`), 'band,center (µm),depth,FWHM (µm),area (µm),left (µm),right (µm)',
    ...([['I', one], ['II', two]] as [string, Band | null][]).filter(b => b[1]).map(([n, b]) => [n, b!.center, b!.depth, b!.width, b!.area, b!.left, b!.right].map(v => (typeof v === 'number' ? num(v) : v)).join(',')),
    ...(bar !== null ? [`# band area ratio II/I ${num(bar)}`] : [])].join('\n'), 'text/csv')
  // one row per visible spectrum
  const all = async () => {
    try {
      const cells = (b: Band | null) => (b ? [b.center, b.depth, b.width, b.area].map(num) : ['', '', '', ''])
      const rows: string[] = []
      for (const s of vis) {
        const d = await reflectanceOf(s), q = maficBands(d.x, d.y)
        rows.push([s.name.replace(/,/g, ' '), ...cells(q.one), ...cells(q.two), q.one && q.two ? num(q.two.area / q.one.area) : ''].join(','))
      }
      download('wavenum_bands_all.csv', [csvHead(`1 and 2 µm bands of ${vis.length} spectra (empty: no band found)`),
        'spectrum,band I center (µm),band I depth,band I FWHM (µm),band I area (µm),band II center (µm),band II depth,band II FWHM (µm),band II area (µm),band area ratio II/I', ...rows].join('\n'), 'text/csv')
    } catch (e) { fail(e) }
  }
  return (
    <div className="card space-y-1 text-xs">
      <div className="flex items-center"><span className="label flex-1">1 and 2 µm bands (olivine, pyroxene)</span><button className="btn" disabled={!one && !two} onClick={csv}>CSV</button>{vis.length > 1 && <button className="btn" title="One row for each visible spectrum" onClick={all}>All {vis.length} (CSV)</button>}</div>
      {!one && !two ? <p className="text-slate-500">{lo > 0.85 || hi < 1.6
        ? `The spectrum (${lo.toFixed(2)}–${hi.toFixed(2)} µm) does not cover these bands with their shoulders.` : 'No band near 1 or 2 µm.'}</p> : (<>
        <table className="w-full text-right tabular-nums">
          <thead><tr className="text-slate-500"><th className="text-left font-medium"></th><th className="font-medium">Band I</th><th className="font-medium">Band II</th></tr></thead>
          <tbody>{rows.map(([label, f, d]) => <tr key={label} className="border-t border-slate-200 dark:border-slate-800"><td className="text-left">{label}</td><td>{show(one, f, d, label)}</td><td>{show(two, f, d, label)}</td></tr>)}</tbody>
        </table>
        {bar !== null && <div className="flex justify-between font-medium"><span>Band area ratio II/I</span><span className="tabular-nums">{bar.toFixed(3)}</span></div>}
        {hi < 2.45 && <p className="text-slate-500">Band II needs data up to 2.45 µm.</p>}
        {oc && (
          <details>
            <summary className="cursor-pointer font-medium">If it is an ordinary chondrite (Dunn et al. 2010)</summary>
            <div className="mt-1 space-y-0.5 tabular-nums">
              <div className="flex justify-between"><span>Olivine / (olivine + pyroxene)</span><span>{oc.ol.toFixed(2)} ± 0.03</span></div>
              <div className="flex justify-between"><span>Fa in olivine</span><span>{oc.fa.toFixed(1)} ± 1.3 mol %</span></div>
              <div className="flex justify-between"><span>Fs in pyroxene</span><span>{oc.fs.toFixed(1)} ± 1.4 mol %</span></div>
              <p className="text-[11px] text-slate-500">Calibrated only on equilibrated H, L and LL chondrites (types 4–6) at room temperature; other rocks give meaningless values. An error of 0.005 µm in the centre changes Fa by about 1 mol %.</p>
            </div>
          </details>
        )}
        <p className="text-[11px] text-slate-500">Each band is divided by a straight line touching its shoulders; band II ends at 2.45 µm (MacLennan et al. 2024). Measured on the reflectance, whatever steps are shown. Iron oxides, sulfates and hydrated minerals also absorb near 0.9 and 1.9 µm: identify the mineral first.</p>
      </>)}
    </div>
  )
}
