// Moessbauer spectra: list of sites with start values, the fit, and its table. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import { useEffect, useState } from 'react'
import { XIcon } from './icons'
import { fitMoss, type Site, type SiteFit, type SiteKind } from './moss'
import { NumField, useKept } from './NumField'
import { csvHead, dataOf, download, num, useStore, type Spectrum } from './store'

// Start values near room temperature, relative to metallic iron. Chondrite phases as in Maksimova & Oshtrakh (2019)
const S = (name: string, kind: SiteKind, d: number, q: number, b = 0, w = 0.35): Site => ({ name, kind, d, q, b, w })
const PHASES = [S('Olivine', 'doublet', 1.14, 2.94), S('Pyroxene', 'doublet', 1.15, 2.11), S('Fe³⁺ (ferric oxide or silicate)', 'doublet', 0.37, 0.8, 0, 0.5),
  S('Troilite', 'sextet', 0.76, -0.15, 31), S('Kamacite (Fe-Ni metal)', 'sextet', 0.02, 0, 33.5), S('Taenite (Fe-Ni metal)', 'singlet', -0.08, 0),
  S('Magnetite A (Fe³⁺)', 'sextet', 0.28, 0, 49), S('Magnetite B (Fe²·⁵⁺)', 'sextet', 0.66, 0, 46), S('Hematite', 'sextet', 0.37, -0.2, 51.5), S('Goethite', 'sextet', 0.37, -0.26, 38, 0.5),
  S('Ilmenite', 'doublet', 1.07, 0.68), S('Jarosite', 'doublet', 0.38, 1.2), S('Pyrite', 'doublet', 0.31, 0.61)]
const of = (...n: string[]) => n.map(q => PHASES.find(p => p.name.startsWith(q))!)
const SETS: [string, Site[]][] = [['Ordinary chondrite', of('Olivine', 'Pyroxene', 'Troilite', 'Kamacite', 'Fe³⁺')],
  ['Basalt (Mars rovers)', of('Olivine', 'Pyroxene', 'Fe³⁺', 'Magnetite A', 'Magnetite B')], ['Metallic iron foil', [S('α-Fe', 'sextet', 0, 0, 33, 0.28)]]]

const plain = (s: SiteFit[]): Site[] => s.map(({ area, err, note, ...q }) => q)

export default function Moss({ a }: { a: Spectrum }) {
  const st = useStore()
  const [kept, setSites] = useKept<Site[] | null>('moss sites', null)
  // the result belongs to the spectrum, so sessions keep it; its sites are the start values after a session is reopened
  const r = a.fit?.moss ? { ...a.fit.moss, r2: a.fit.r2 } : null
  useEffect(() => { if (!kept && a.fit?.moss) setSites(plain(a.fit.moss.sites)) }, [kept, a.fit])
  const sites = kept ?? []
  const [busy, setBusy] = useState(false)
  const set = (i: number, p: Partial<Site>) => setSites(sites.map((s, k) => (k === i ? { ...s, ...p } : s)))
  const run = () => {
    setBusy(true)
    setTimeout(() => {  // let the button show that it works
      try {
        const d = dataOf(a), f = fitMoss(d.x, d.y, sites)
        setSites(plain(f.sites))
        st.patch(a.id, { peaks: [], fit: { x: f.x, fit: f.fit, residual: f.residual, components: f.components, names: f.sites.map(s => s.name), r2: f.r2, profile: 'Mössbauer sites', moss: { sites: f.sites, chi2: f.chi2 },
          table: f.sites.map(s => ({ center: s.d, height: NaN, fwhm: s.w, area: s.area, r2: f.r2 })) } })
      } catch (e) { st.fail(e) } finally { setBusy(false) }
    }, 20)
  }
  const pm = (v: number, e: number, d: number) => (e > 0 ? `${v.toFixed(d)} ± ${e.toFixed(d)}` : v.toFixed(d))
  const csv = () => r && download(`${a.name}_moessbauer.csv`, [csvHead(`Moessbauer fit of ${a.name}, R2 ${r.r2.toFixed(5)}${Number.isFinite(r.chi2) ? `, reduced chi2 ${r.chi2.toFixed(2)}` : ''}`),
    'site,type,isomer shift (mm/s),sd,quadrupole (mm/s),sd,field (T),sd,FWHM (mm/s),sd,area (%),sd,note',
    ...r.sites.map(s => [s.name.replace(/,/g, ' '), s.kind, ...([['d'], ['q'], ['b'], ['w'], ['area']] as ['d' | 'q' | 'b' | 'w' | 'area'][]).flatMap(([k]) => s.area || k === 'area' ? [num(s[k]), num(s.err[k])] : ['', '']), s.note.replace(/,/g, ';')].join(','))].join('\n'), 'text/csv')
  const field = (label: string, v: number, on: (v: number) => void, step: number) => <label className="text-[11px] text-slate-500">{label}<NumField className="field" step={step} value={+v.toFixed(3)} onValue={on} /></label>
  return (
    <div className="space-y-2 text-xs">
      <div className="card space-y-1.5">
        <div className="label">Sites</div>
        <div className="grid grid-cols-2 gap-1">
          <select className="field" aria-label="Start from a set of sites" value="" onChange={e => { const s = SETS[+e.target.value]; if (s) setSites(s[1].map(q => ({ ...q }))) }}>
            <option value="">Start from…</option>{SETS.map(([n], i) => <option key={n} value={i}>{n}</option>)}
          </select>
          <select className="field" aria-label="Add a site" value="" onChange={e => { const s = PHASES[+e.target.value]; if (s) setSites([...sites, { ...s }]) }}>
            <option value="">+ Add site…</option>{PHASES.map((p, i) => <option key={p.name} value={i}>{p.name}</option>)}
          </select>
        </div>
        {!sites.length && <p className="text-slate-500">Choose a set or add the sites you expect. Their values are starting points; the fit refines them.</p>}
        {sites.map((s, i) => (
          <div key={i} className="space-y-1 border-t border-slate-200 pt-1.5 dark:border-slate-800">
            <div className="flex items-center gap-1">
              <input className="min-w-0 flex-1 bg-transparent font-medium outline-none focus-visible:underline" aria-label="Name of the site" value={s.name} onChange={e => set(i, { name: e.target.value })} />
              <select className="field !w-24" aria-label={`Type of ${s.name}`} value={s.kind} onChange={e => set(i, { kind: e.target.value as SiteKind, ...(e.target.value === 'sextet' && !s.b ? { b: 33 } : {}) })}>
                <option value="singlet">Singlet</option><option value="doublet">Doublet</option><option value="sextet">Sextet</option>
              </select>
              <label className="flex items-center gap-1" title="Keep these values; only the area is fitted"><input type="checkbox" checked={!!s.fixed} onChange={e => set(i, { fixed: e.target.checked })} />Fix</label>
              <button aria-label={`Remove ${s.name}`} title="Remove" className="px-1 text-slate-400 hover:text-rose-500" onClick={() => setSites(sites.filter((_, k) => k !== i))}><XIcon /></button>
            </div>
            <div className="grid grid-cols-4 gap-1">
              {field('δ (mm/s)', s.d, d => set(i, { d }), 0.01)}
              {s.kind !== 'singlet' && field(s.kind === 'doublet' ? 'ΔEQ' : '2ε', s.q, q => set(i, { q }), 0.01)}
              {s.kind === 'sextet' && field('Field (T)', s.b, b => set(i, { b }), 0.1)}
              {field('FWHM', s.w, w => set(i, { w }), 0.01)}
            </div>
          </div>
        ))}
        {a.pipeline.some(s => s.enabled && s.type === 'smooth') && <p className="text-amber-700 dark:text-amber-400">Smoothing is on: the lines come out slightly too broad and the reduced χ² too low. Switch it off for the fit.</p>}
        <button className="btn btn-primary w-full" disabled={!sites.length || busy} onClick={run}>{busy ? 'Fitting…' : `Fit ${sites.length} site${sites.length === 1 ? '' : 's'}`}</button>
      </div>
      {r && (
        <div className="card space-y-1">
          <div className="flex items-center"><span className="label flex-1">Result</span><button className="btn" onClick={csv}>CSV</button></div>
          {r.sites.map((s, i) => (
            <div key={i} className="border-t border-slate-200 pt-1 dark:border-slate-800">
              <div className="flex justify-between font-medium"><span>{s.name}</span><span className="tabular-nums">{pm(s.area, s.err.area, 1)} %</span></div>
              {s.area > 0 && <div className="tabular-nums text-slate-500">δ {pm(s.d, s.err.d, 3)}{s.kind !== 'singlet' && ` · ${s.kind === 'doublet' ? 'ΔEQ' : '2ε'} ${pm(s.q, s.err.q, 3)}`}{s.kind === 'sextet' && ` · ${pm(s.b, s.err.b, 2)} T`} · FWHM {pm(s.w, s.err.w, 2)}</div>}
              {s.note && <p className="text-amber-700 dark:text-amber-400">{s.note}.</p>}
            </div>
          ))}
          {r.r2 < 0.5 && <p className="text-amber-700 dark:text-amber-400">This fit explains only {Math.max(0, r.r2 * 100).toFixed(0)} % of the variation: sites are missing, start values are far off, or the spectrum is too noisy.</p>}
          <p className="border-t border-slate-200 pt-1 tabular-nums dark:border-slate-800">R² {r.r2.toFixed(4)}{Number.isFinite(r.chi2) && ` · reduced χ² ${r.chi2.toFixed(2)}`}</p>
          <p className="text-[11px] text-slate-500">Areas are shares of the total absorption, not yet of the iron: Fe³⁺ sites absorb about 1.2 times more strongly than Fe²⁺ sites at room temperature. ± is one standard error of the fit.</p>
        </div>
      )}
      <p className="text-[11px] text-slate-500">δ relative to metallic iron. Sextet areas are fixed at 3 : 2 : 1, as for a powder. Spectra must be folded and calibrated in mm/s.</p>
    </div>
  )
}
