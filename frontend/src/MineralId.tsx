// Mineral ID tab: libraries, browsing, matching, cross-technique identification. Author: Kishan Tiwari
import type React from 'react'
import { useEffect, useMemo, useState } from 'react'
import { XIcon } from './icons'
import { NumField } from './NumField'
import { amorphous, chance, combine, inTen } from './chance'
import { TransmittanceHint } from './Preprocess'
import { Radiation } from './Radiation'
import { TECH, forTube, useWl, api, appConfig, csvHead, inTauri, dataOf, reflectanceOf, download, useActive, useStore, niceNames, isElement, pressable, type Lib, type Match, type Mixture, type Spectrum, type Technique } from './store'
declare const __APP_VERSION__: string

type Hit = { lib: string; k: number; name: string; formula: string; system: string; info: string; library: string }
type Cross = ReturnType<typeof combine> & { from: string }
type Answer = { matches: Match[]; mixture: Mixture | null; sample?: { x: number[]; y: number[] } }
/** One spectrum in the table of "Identify all". */
type Row = { id: string; name: string; proc: Spectrum['proc']; wl: number; best?: Match; second?: Match; unclear: boolean; note: string; mixture: string; odds?: ReturnType<typeof chance> }
type BuildStatus = { running: boolean; step: string; done: number; total: number; log: string[]; error: string | null }

// Download the open databases and build the full libraries (RRUFF, ROD, COD and others) in the background.
function BuildLibraries({ onDone }: { onDone: () => void }) {
  const fail = useStore(s => s.fail)
  const [b, setB] = useState<BuildStatus | null>(null)
  useEffect(() => { api<BuildStatus>('/libraries/build/status').then(setB).catch(() => {}) }, [])
  useEffect(() => {
    if (!b?.running) return
    const t = setTimeout(() => api<BuildStatus>('/libraries/build/status').then(n => { setB(n); if (!n.running) onDone() }).catch(fail), 1500)
    return () => clearTimeout(t)
  }, [b])
  const start = async () => {
    if (!window.confirm('Download about 315 MB of open spectral databases (RRUFF and others) and build the full libraries? This takes a while; files already downloaded are reused.')) return
    try { setB(await api<BuildStatus>('/libraries/build', {})) } catch (e) { fail(e) }
  }
  const pct = b && b.total ? Math.round((100 * b.done) / b.total) : 0
  return (
    <div className="space-y-1 border-t border-slate-200 pt-1.5 dark:border-slate-800">
      <button className="btn w-full" disabled={!!b?.running} onClick={start}>{b?.running ? 'Building libraries…' : 'Download & build full libraries'}</button>
      {b && (b.running || b.error || b.step === 'Finished') && (
        <div className="text-[11px] text-slate-500">
          <div className="flex justify-between"><span className="truncate">{b.step}</span><span className="tabular-nums">{b.total > 1 ? `${b.done}/${b.total}` : ''}</span></div>
          {b.running && <div className="h-1 rounded bg-slate-200 dark:bg-slate-800"><div className="h-1 rounded bg-teal-500" style={{ width: `${pct}%` }} /></div>}
          {b.error && <div className="text-rose-500">{b.error}</div>}
        </div>
      )}
    </div>
  )
}

// the tab unmounts when another tab is picked; keep the list so coming back shows it at once
let libCache: Lib[] | null = null
// matching settings outlive the tab too, so the results on screen keep matching the settings shown
const keep = { off: new Set<string>(), seen: new Set<string>(), tol: {} as Partial<Record<Technique, number>>, w: {} as Partial<Record<Technique, number[]>>, mixture: false, hydrated: false, meteorite: false, unusual: false, elements: '', autoBase: true, usePeaks: false }
// table of the last "Identify all"; also outlives the tab
let table: { technique: Technique; settings: string; total: number; rows: Row[] } | null = null
let stop = false
const cell = (v: string | number) => /[",\n]/.test(String(v)) ? `"${String(v).replace(/"/g, '""')}"` : String(v)
/** "Quartz 12 · Calcite 5 · unclear 3" */
const tally = (rows: Row[]) => {
  const n = new Map<string, number>()
  for (const r of rows) if (!r.unclear) n.set(r.best!.name, (n.get(r.best!.name) ?? 0) + 1)
  const none = rows.filter(r => r.unclear).length
  return [...[...n].sort((p, q) => q[1] - p[1]).map(([k, v]) => `${k} ${v}`), ...(none ? [`unclear ${none}`] : [])].join(' · ')
}
/** Share of a mineral in a mixture: by weight when it can be worked out (XRD), else of the fitted signal. */
const amount = (c: Mixture['components'][number]) => c.weight != null ? `≈${(c.weight * 100).toFixed(0)} wt%` : `${(c.fraction * 100).toFixed(0)} %`
const mixText = (m: Mixture | null) => m?.likely ? m.components.map(c => `${c.name} ${amount(c)}`).join(' + ') : ''
// non-mineral reference sets: off until chosen, and their matches carry a tag
const OTHER: Record<string, string> = {
  chsos_raman_pigments: 'pigment', ucl_raman_pigments: 'pigment', archaeometrielabor: 'artwork material',
  slopp_raman_microplastics: 'polymer', primpke_ftir_microplastics: 'polymer', pslc_ftir_polymers: 'polymer',
  relab_meteorites_vnir: 'meteorite', relab_lunar_vnir: 'Moon', m3_moon_vnir: 'Moon orbit', crism_types_vnir: 'Mars orbit', jaxa_asteroids_vnir: 'asteroid',
  carbohydrates_raman: 'organic', pharm_excipients: 'organic', swgdrug_ftir: 'drug', kimmel_ftir: 'archaeological',
}
const synthetic = (id: string) => id.startsWith('starter')
// synthetic starter profiles step aside once measured RRUFF references for the technique are installed
const offByDefault = (l: Lib, all: Lib[]) => l.id in OTHER || (synthetic(l.id) && all.some(x => x.technique === l.technique && x.id.startsWith('rruff')))
/** Short tag for a match from a non-mineral or synthetic library (by library title). */
const tagOf = (title: string, all: Lib[]) => {
  const l = all.find(x => x.title === title)
  return !l ? '' : OTHER[l.id] ?? (synthetic(l.id) ? 'synthetic' : '')
}
// different names for one phase ("calcite", "calcium_carbonate_calcite_Analar", "Quartz low") are not rivals
const phaseKey = (n: string) => n.toLowerCase().split(/[\s_(,]/)[0]
const samePhase = (a: string, b: string) => { const x = phaseKey(a), y = phaseKey(b); return !!x && !!y && (b.toLowerCase().includes(x) || a.toLowerCase().includes(y)) }

const shiftText = (s: number, t: Technique) => t === 'xrd' ? `lines ${s > 0 ? '+' : '−'}${+Math.abs(s).toFixed(3)}° from the reference` : `bands ${s > 0 ? '+' : '−'}${Math.abs(s)} cm⁻¹ from the reference`

/** How far to trust the first match: another phase as close, or a score too low. */
const doubts = (t: Technique, ms: Match[], libs: Lib[], standard: boolean, glass: boolean) => {
  const top = ms[0], rival = ms.slice(1).find(m => !samePhase(top.name, m.name))
  const odds = standard && !glass && top && !tagOf(top.library, libs) ? chance(t, ms) : null  // measured with minerals and the default weights
  return {
    odds,
    close: rival && top.peak > 0 && top.score - rival.score < (t === 'moss' ? 2 : 3) ? rival : null,
    weak: !!odds && odds.p < 0.4,
  }
}
const isGlass = (s: Spectrum, wl: number) => { const d = dataOf(s); return s.technique === 'xrd' && amorphous(d.x, d.y, wl) }
// has the user already baseline-corrected this spectrum?
const correctedOf = (s: Spectrum) => s.pipeline.some(p => p.enabled && (p.type === 'baseline' || p.type === 'derivative'))

export default function MineralId() {
  const st = useStore()
  const a = useActive()
  const tech = TECH[st.technique]
  const [libs, setLibs] = useState<Lib[] | null>(libCache)  // null while loading
  const [readOnly, setReadOnly] = useState(false)
  useEffect(() => { appConfig().then(c => setReadOnly(c.read_only)) }, [])
  const [off, setOff] = useState<Set<string>>(keep.off)  // deselected library ids
  const [, redraw] = useState(0)
  const tol = keep.tol[st.technique] ?? tech.tol // read directly, so the last technique's value is never shown for this one
  const setTol = (v: number) => { keep.tol[st.technique] = v; redraw(n => n + 1) }
  const vnir = st.technique === 'vnir', moss = st.technique === 'moss'
  const tolMin = st.technique === 'xrd' ? 0.01 : vnir ? 0.005 : moss ? 0.02 : 0.5
  const tolMax = +(tech.tol * 2).toFixed(2) // beyond ~2x the default window wrong phases overtake the right one (quartz example at 24 cm-1)
  const tolOk = tol >= tolMin && tol <= tolMax
  const [ws, setWs] = useState(keep.w)
  const [hydrated, setHydrated] = useState(keep.hydrated)
  const wStd = (t: Technique) => (t === 'raman' ? [0.1, 0.8, 0.1] : t === 'ftir' || t === 'vnir' ? [0.4, 0.6, 0] : [0.4, 0.2, 0.4]) // Raman, FTIR and VNIR: best in tests with spectra of RRUFF and other laboratories
  const wOf = (t: Technique) => ws[t] ?? wStd(t)
  const w = wOf(st.technique), standard = `${w}` === `${wStd(st.technique)}` && !(vnir && hydrated), setW = (v: number[]) => setWs({ ...ws, [st.technique]: v })
  const [mixture, setMixture] = useState(keep.mixture)
  const [autoBase, setAutoBase] = useState(keep.autoBase)
  const [usePeaks, setUsePeaks] = useState(keep.usePeaks)
  const [meteorite, setMeteorite] = useState(keep.meteorite)
  const [unusual, setUnusual] = useState(keep.unusual)
  const [elText, setElText] = useState(keep.elements)
  const elWords = elText.split(/[^A-Za-z]+/).filter(Boolean).map(e => e[0].toUpperCase() + e.slice(1).toLowerCase())
  const elWrong = elWords.filter(e => !isElement(e))
  const [wl, setWl] = useWl()
  useEffect(() => { Object.assign(keep, { off, w: ws, mixture, hydrated, meteorite, unusual, autoBase, usePeaks, elements: elText }) }, [off, ws, mixture, hydrated, meteorite, unusual, autoBase, usePeaks, elText])
  const settings = JSON.stringify([st.technique, tol, w, [...off].sort(), mixture, vnir && hydrated, meteorite, unusual, autoBase, usePeaks, elWords.join()])
  const [folder, setFolder] = useState('')
  const [busy, setBusy] = useState('')
  const [q, setQ] = useState('')
  const [found, setFound] = useState<{ q: string; hits: Hit[] }>({ q: '', hits: [] })
  const hits = found.q === q ? found.hits : []
  const [cross, setCross] = useState<Cross | null>(null)

  const refresh = () => api<Lib[]>('/libraries').then(l => {
    const fresh = l.filter(x => !keep.seen.has(x.id))
    if (fresh.length) {
      const o = new Set(keep.off)
      for (const x of fresh) { keep.seen.add(x.id); if (offByDefault(x, l)) o.add(x.id) }
      keep.off = o; setOff(o)
    }
    setLibs(libCache = l)
  }).catch(st.fail)
  useEffect(() => { refresh() }, [])
  useEffect(() => { setFound({ q: '', hits: [] }); setQ('') }, [st.technique])
  // library browser: search as you type
  useEffect(() => {
    if (q.trim().length < 2) return
    let live = true  // a reply to an older query must not overwrite a newer one
    const t = setTimeout(() => api<Hit[]>(`/libraries/search?technique=${st.technique}&q=${encodeURIComponent(q)}`).then(h => live && setFound({ q, hits: niceNames(h) })).catch(e => live && st.fail(e)), 200)
    return () => { live = false; clearTimeout(t) }
  }, [q, st.technique])

  const mine = (libs ?? []).filter(l => l.technique === st.technique)
  const others = mine.filter(l => l.id in OTHER)
  const picked = mine.some(l => !off.has(l.id))
  const libRow = (l: Lib) => (
    <label key={l.id} className="flex items-center gap-2 text-xs" title={l.citation}>
      <input type="checkbox" checked={!off.has(l.id)} onChange={e => { const s = new Set(off); e.target.checked ? s.delete(l.id) : s.add(l.id); setOff(s) }} />
      <span className="flex-1 truncate">{l.title}</span><span className="tabular-nums text-slate-500">{l.n.toLocaleString()}</span>
    </label>
  )
  // results belong to the spectrum that was searched, not to whichever is selected now
  const own = !!a && st.matchOf?.id === a.id
  const wlOf = (s: Spectrum) => s.wl ?? st.wl
  const searched = own ? null : st.spectra.find(s => s.id === st.matchOf?.id)
  const glass = useMemo(() => own && isGlass(a!, wlOf(a!)), [own, a, st.wl])
  const { close, weak, odds } = doubts(st.technique, st.matches, libs ?? [], standard, glass)
  const shortXrd = st.technique === 'xrd' && !!a && a.x[a.x.length - 1] - a.x[0] < 30 // degrees 2-theta
  const corrected = !!a && correctedOf(a)
  const group = st.spectra.filter(s => s.technique === st.technique)
  const [all, setAll] = useState(table)
  const ready = !busy && picked && tolOk && w.some(x => x > 0) && (vnir || moss || !elWrong.length)
  useEffect(() => () => { stop = true }, [])
  // what cross-technique ID uses: the first spectrum of each technique, the visible ones when they are of several techniques
  const firstOf = (l: Spectrum[]) => (Object.keys(TECH) as Technique[]).flatMap(t => t === 'moss' ? [] : l.filter(s => s.technique === t).slice(0, 1))
  const shown = firstOf(st.spectra.filter(s => s.visible)), toCross = shown.length > 1 ? shown : firstOf(st.spectra)

  const body = (t: Technique, d: { x: number[]; y: number[] }, wavelength: number, extra: object) => ({
    x: d.x, y: d.y, technique: t, libraries: (libs ?? []).filter(l => l.technique === t && !off.has(l.id)).map(l => l.id),
    tolerance: t === st.technique ? tol : TECH[t].tol, weights: wOf(t), wavelength, elements: t === 'vnir' || t === 'moss' ? null : [...elWords, ...(meteorite ? ['meteorite'] : []), ...(unusual && t === 'xrd' ? ['unusual'] : [])], ...extra,
  })
  // Reflectance to search with; only 1.7 to 2.6 µm when small amounts of clays, sulfates and carbonates are looked for (iron bands of the ground then do not count).
  const reflOf = async (s: Spectrum) => {
    const d = await reflectanceOf(s)
    if (!hydrated) return d
    const inside = d.x.map(v => v >= 1.7 && v <= 2.6)
    if (inside.filter(Boolean).length < 20) throw new Error('This spectrum has too few points between 1.7 and 2.6 µm for a search of the hydration bands')
    return { x: d.x.filter((_, i) => inside[i]), y: d.y.filter((_, i) => inside[i]) }
  }
  const ask = async (s: Spectrum): Promise<Answer> => {
    const r = await api<Answer>('/match', body(st.technique, vnir ? await reflOf(s) : dataOf(s), wlOf(s), {
      mixture: mixture && !vnir && !moss, auto_baseline: autoBase && !correctedOf(s) && !vnir && !moss,
      peaks: usePeaks && s.peaks.length ? s.peaks.map(p => [p.x, p.y]) : null,
    }))
    return { ...r, matches: niceNames(r.matches), mixture: isGlass(s, wlOf(s)) ? null : r.mixture && { ...r.mixture, components: niceNames(r.mixture.components.map(c => ({ ...c, alternatives: niceNames((c.alternatives ?? []).map(name => ({ name }))).map(a => a.name) }))), others: r.mixture.others.map(p => ({ ...p, components: niceNames(p.components) })) } }
  }
  const search = async (s = a) => {
    if (!s) return
    setBusy('Searching…')
    try {
      const r = await ask(s)
      st.set({ activeId: s.id, matchOf: { id: s.id, proc: s.proc, ran: settings, wl: wlOf(s) }, sample: r.sample, matches: r.matches, mixture: r.mixture, selMatch: r.mixture?.likely ? -1 : r.matches.length ? 0 : null })
      requestAnimationFrame(() => document.getElementById(r.mixture?.likely ? 'mi-mixture' : 'mi-results')?.scrollIntoView({ behavior: 'smooth', block: 'start' }))
    } catch (e) { st.fail(e) } finally { setBusy('') }
  }
  // Every spectrum of this technique, one row each.
  const searchAll = async () => {
    stop = false
    const rows: Row[] = [], show = () => setAll(table = { technique: st.technique, settings, total: group.length, rows: [...rows] })
    for (const s of group) {
      setBusy(`Searching ${rows.length + 1} of ${group.length}…`)
      const row: Row = { id: s.id, name: s.name, proc: s.proc, wl: wlOf(s), unclear: true, note: '', mixture: '' }
      try {
        const { matches: m, mixture: mix } = await ask(s)
        if (m.length) {
          const glass = isGlass(s, wlOf(s)), { close, weak, odds } = doubts(s.technique, m, libs ?? [], standard, glass)
          Object.assign(row, { odds: mix?.likely ? null : odds, best: { ...m[0], ref: undefined }, second: m[1] && { ...m[1], ref: undefined }, mixture: mixText(mix), unclear: m[0].peak === 0 || weak || glass, note: glass ? 'no sharp peaks, looks amorphous' : m[0].peak === 0 ? 'no peaks matched' : [weak && 'weak match', close && `close call with ${close.name}`].filter(Boolean).join(', ') })
        } else row.note = 'nothing found'
      } catch (e) { row.note = e instanceof Error ? e.message : String(e) } // one bad spectrum does not end the run
      rows.push(row)
      show()
      if (stop) break
    }
    setBusy('')
  }
  // Same sample measured by several techniques: a phase supported by more than one is far more credible.
  const crossId = async () => {
    setBusy('Cross-matching…')
    try {
      const lists: [Technique, Match[]][] = []
      for (const s of toCross) {
        const t = s.technique
        const r = await api<{ matches: Match[] }>('/match', body(t, t === 'vnir' ? await reflOf(s) : dataOf(s), wlOf(s), { n: 40, auto_baseline: autoBase && !correctedOf(s) && t !== 'vnir' }))
        lists.push([t, niceNames(r.matches)])
      }
      setCross({ ...combine(lists), from: toCross.map(s => s.name).join(' + ') })
    } catch (e) { st.fail(e) } finally { setBusy('') }
  }
  const importFolder = async () => {
    setBusy('Importing…')
    try {
      const r = await api<{ id: string; n: number }>('/libraries/import', { folder, technique: st.technique })
      await refresh()
      st.done(`Imported ${r.n} spectra as “${r.id}”.`)
    } catch (e) { st.fail(e) } finally { setBusy('') }
  }
  const addRef = async (h: Hit) => {
    try {
      const e = await api<{ name: string; x: number[]; y: number[] }>(`/libraries/entry?lib=${h.lib}&k=${h.k}`)
      st.addSpectrum(`${e.name} (${h.library}${h.info ? ' ' + h.info : ''})`, st.technique === 'xrd' ? forTube(e.x, wl) : e.x, e.y, undefined, a?.wl)
    } catch (err) { st.fail(err) }
  }
  const weight = (i: number, label: string) => (
    <label className="block text-xs">
      <span className="flex justify-between"><span>{label}</span><span className="tabular-nums text-slate-500">{w[i].toFixed(2)}</span></span>
      <input type="range" className="slider w-full" style={{ '--p': `${((w[i]) - (0)) / ((1) - (0)) * 100}%` } as React.CSSProperties} min={0} max={1} step={0.05} value={w[i]} onChange={e => setW(w.map((v, k) => (k === i ? +e.target.value : v)))} />
    </label>
  )

  return (
    <div className="space-y-2">
      <details className="card" open={mine.length <= 3}>
        <summary className="label cursor-pointer">{tech.label} libraries ({mine.reduce((n, l) => n + l.n, 0).toLocaleString()} entries)</summary>
        <div className="mt-1 space-y-1">
          {libs === null && <p className="text-xs text-slate-500">Loading libraries…</p>}
          {libs !== null && !mine.length && <p className="text-xs text-slate-500">No {tech.label} library installed{readOnly ? ' on this server.' : '. Use Download & build full libraries, or import a folder below.'}</p>}
          {mine.filter(l => !(l.id in OTHER)).map(libRow)}
          {others.length > 0 && (<>
            <label className="flex items-center gap-2 pt-1 text-xs font-medium" title={vnir ? 'Meteorite classes, returned lunar samples, spectra from spacecraft' : 'Pigments, polymers, organics and other non-mineral references'}>
              <input type="checkbox" checked={others.every(l => !off.has(l.id))} ref={el => { if (el) el.indeterminate = others.some(l => !off.has(l.id)) && others.some(l => off.has(l.id)) }}
                onChange={e => { const s = new Set(off); others.forEach(l => e.target.checked ? s.delete(l.id) : s.add(l.id)); setOff(s) }} />
              {vnir ? 'Meteorites, Moon, Mars and asteroids' : 'Other materials'} <span className="font-normal text-slate-500">(off by default for mineral ID)</span>
            </label>
            <div className="ml-4 space-y-1">{others.map(libRow)}</div>
          </>)}
          {readOnly
            ? <p className="text-[11px] text-slate-500">Hosted version: open libraries only. Run Wavenum on your own computer for the full RRUFF collections and your own imports.</p>
            : !inTauri && <BuildLibraries onDone={refresh} />}
          {st.technique !== 'xrd' && !readOnly && (
            <div className="flex gap-1 pt-1">
              <input className="field" aria-label="RRUFF folder" placeholder="Folder of RRUFF .txt files, e.g. D:\RRUFF\raman" value={folder} onChange={e => setFolder(e.target.value)} />
              <button className="btn" disabled={!folder || !!busy} onClick={importFolder}>Import</button>
            </div>
          )}
        </div>
      </details>

      <div className="card space-y-1.5">
        <div className="label">Matching engine</div>
        <label className="flex items-center justify-between gap-2 text-xs">Peak tolerance (± {tech.unit})
          <NumField step={st.technique === 'xrd' ? 0.05 : vnir ? 0.005 : moss ? 0.01 : 1} className="field !w-20" value={tol} min={tolMin} max={tolMax} aria-invalid={!tolOk} onValue={v => setTol(v)} />
        </label>
        {st.technique === 'xrd' && (
          <div className="flex items-center justify-between gap-2 text-xs"><span>Radiation{a?.wl && ', from the file'}</span>
            <Radiation wl={wl} onWl={setWl} title="Also used for the d-spacings in Peaks" />
          </div>
        )}
        <details open={!w.some(x => x > 0)}>
          <summary className="label cursor-pointer">Score weights</summary>
          <div className="mt-1 space-y-1.5">{weight(0, 'Cosine similarity')}{weight(1, st.technique === 'raman' || st.technique === 'ftir' || vnir ? 'Correlation of slopes' : 'Pearson correlation')}{weight(2, 'Peak matching')}</div>
        </details>
        {moss && <p className="text-[11px] text-slate-500">Finds the Mars rocks and soils whose spectrum looks most like yours, with their published mineral shares. To identify minerals, fit the sites in the Peaks tab.</p>}
        {!vnir && !moss && <label className="flex items-center gap-2 text-xs" title="Removes the background from a copy of the spectrum for the search only; for Raman it also follows strong fluorescence">
          <input type="checkbox" checked={autoBase && !corrected} disabled={corrected} onChange={e => setAutoBase(e.target.checked)} />
          Auto-baseline for the search {corrected && <span className="text-slate-500">(already corrected)</span>}
        </label>}
        {vnir && <p className="text-[11px] text-slate-500">Reflectance is compared as band depths after continuum removal, so brightness and slope do not count. Minerals without bands here (quartz, feldspar, opaque phases) are found poorly. In a soil or rock the strongest bands decide: of 562 laboratory mixtures, the first mineral was in the sample for 69 %. To find a few percent of a clay, sulfate or carbonate, divide by plain ground of the same kind first (Data panel, Arithmetic) and use the hydration bands only. Divided by different ground, wrong minerals can score above 95. For the class of a meteorite, tick the meteorite library above and untick the minerals.</p>}
        {vnir && <label className="flex items-center gap-2 text-xs" title="For small amounts in a dark or rusty ground: the iron bands of the ground do not count then. Works best on a spectrum divided by plain ground (Data panel, Arithmetic, ÷)"><input type="checkbox" checked={hydrated} onChange={e => setHydrated(e.target.checked)} /> Hydration bands only, 1.7–2.6 µm (clays, sulfates, carbonates)</label>}
        {!vnir && !moss && <label className="flex items-center gap-2 text-xs"><input type="checkbox" checked={mixture} onChange={e => setMixture(e.target.checked)} /> Look for a mixture (up to 4 minerals)</label>}
        {!vnir && !moss && <label className="flex items-center gap-2 text-xs"><input type="checkbox" checked={meteorite} onChange={e => setMeteorite(e.target.checked)} /> Meteorite minerals only</label>}
        {st.technique === 'xrd' && <label className="flex items-center gap-2 text-xs" title="For patterns measured in a diamond anvil cell, press or furnace. Otherwise structures above 0.5 GPa or 450 K, or from theory, are compared only for minerals without an ordinary one"><input type="checkbox" checked={unusual} onChange={e => setUnusual(e.target.checked)} /> Measured under pressure or heating</label>}
        {!vnir && !moss && <label className="flex items-center justify-between gap-2 text-xs" title="From EDS or EPMA, for example. Only references made of these elements are compared; H, He, Li, Be, B, C, N, O and F are always allowed, and references without a formula stay in">Elements in the sample
          <input className="field !w-40" value={elText} onChange={e => setElText(e.target.value)} placeholder="any, or e.g. Mg Fe Si" aria-invalid={elWrong.length > 0} />
        </label>}
        {!vnir && !moss && elWrong.length > 0 && <p role="alert" className="text-[11px] text-rose-600 dark:text-rose-400">Not an element symbol: {elWrong.join(', ')}</p>}
        <label className="flex items-center gap-2 text-xs"><input type="checkbox" checked={usePeaks} onChange={e => setUsePeaks(e.target.checked)} /> Use my Peak Analyzer peaks ({a?.peaks.length ?? 0})</label>
        {usePeaks && w.some(x => x > 0) && !w[2] && <p className="text-[11px] text-amber-700 dark:text-amber-400">Peak matching has no weight now, so your peaks do not count. Raise it under Score weights.</p>}
        {st.technique === 'ftir' && mine.some(l => l.id === 'rruff_ftir') && <p className="text-[11px] text-slate-500">The RRUFF infrared references are ATR spectra. In transmission (KBr) spectra strong bands lie higher, e.g. calcite 1420 instead of 1394 cm⁻¹{mine.some(l => l.id === 'kimmel_ftir') ? '; for those also tick the Kimmel Center library, which has KBr spectra.' : '.'}</p>}
        {mine.length > 0 && !picked && <p role="alert" className="text-[11px] text-rose-600 dark:text-rose-400">Tick at least one library to search.</p>}
        {!w.some(x => x > 0) && <p role="alert" className="text-[11px] text-rose-600 dark:text-rose-400">Set at least one weight above 0.</p>}
        {!tolOk && <p role="alert" className="text-[11px] text-rose-600 dark:text-rose-400">Peak tolerance must be between {tolMin} and {tolMax} {tech.unit}.</p>}
        <TransmittanceHint />
        <button className="btn btn-primary mt-2 w-full" disabled={!a || !ready} onClick={() => search()}>{busy || 'Identify'}</button>
        {group.length > 1 && (busy.startsWith('Searching ')
          ? <button className="btn w-full" onClick={() => { stop = true }}>Stop</button>
          : <button className="btn w-full" disabled={!ready} onClick={searchAll} title="Searches each spectrum with the settings above and lists the best match of each">Identify all {group.length} spectra</button>)}
        {!a && <p className="text-center text-[11px] text-slate-500">Load a spectrum first: drop a file or open an example in the Data panel.</p>}
        {toCross.length > 1 && (
          <button className="btn w-full" disabled={!!busy} onClick={crossId} title={`Matches one spectrum per technique of the same mineral and puts the lists together: ${toCross.map(s => s.name).join(', ')}`}>
            Cross-technique ID ({toCross.map(s => TECH[s.technique].label).join(' + ')})
          </button>
        )}
      </div>

      <div className="card space-y-1">
        <div className="label">Browse library</div>
        <input className="field" type="search" aria-label="Search the library" placeholder="Name, formula or sample number" value={q} onChange={e => setQ(e.target.value)} />
        {hits.length > 0 && (
          <ul className="max-h-40 overflow-y-auto text-xs">
            {hits.map(h => (
              <li key={h.lib + h.k} {...pressable(() => addRef(h))} title="Add this reference to the workspace"
                className="flex cursor-pointer justify-between gap-2 rounded px-1 py-0.5 hover:bg-slate-100 dark:hover:bg-slate-800">
                <span className="truncate"><b>{h.name}</b> <span className="text-slate-500">{h.formula}</span></span>
                <span className="shrink-0 text-[11px] text-slate-500">{h.info || h.library}</span>
              </li>
            ))}
          </ul>
        )}
        {q.trim().length >= 2 && found.q === q && !hits.length && <p className="text-[11px] text-slate-500">No {tech.label} reference matches “{q}”.</p>}
      </div>

      {cross && (
        <div id="mi-cross" className="card text-xs">
          <div className="mb-1 flex items-center"><span className="label flex-1">Several techniques together</span>
            <button className="text-slate-400 hover:text-rose-500" onClick={() => setCross(null)}><XIcon /></button></div>
          <p className="mb-1 break-words text-slate-500">From {cross.from}</p>
          {!cross.rows.length && <p className="text-slate-500">Nothing found.</p>}
          {cross.apart ? <p className="mb-1 text-amber-700 dark:text-amber-400">These spectra do not point to one mineral: they may be of different minerals or a mixture, or the mineral may be missing from a library. Identify each spectrum by itself.</p>
            : standard && cross.p !== null && <p className="mb-1 text-slate-500">Such a first mineral was right in {inTen(cross.p)} tests, if all these spectra are of one mineral that is in the libraries.</p>}
          {cross.rows.slice(0, 10).map(c => (
            <div key={c.key} className="flex items-baseline gap-2 border-t border-slate-200 py-0.5 dark:border-slate-800">
              <span className="flex-1 truncate font-semibold">{c.name}</span>
              <span className="tabular-nums text-[11px] text-slate-500">{cross.techs.map(t => `${TECH[t].label} ${c.by[t]?.toFixed(0) ?? '–'}`).join(' · ')}</span>
            </div>
          ))}
        </div>
      )}

      {all && all.technique === st.technique && all.rows.length > 0 && (
        <div id="mi-all" className="card text-xs">
          <div className="flex items-center"><span className="label flex-1">{all.rows.length < all.total ? `${all.rows.length} of ${all.total} spectra` : `All ${all.total} spectra`}</span>
            <button type="button" className="btn btn-plain !py-0.5 text-[11px]" title="Save this table as CSV" onClick={() => download(`wavenum_mineral_id_all.csv`, [csvHead(`Mineral ID, ${tech.label}`),
              'spectrum,best match,formula,library,reference,score %,right in tests %,group,group right in tests %,second match,score %,note,possible mixture (spectral weights or wt%)',
              ...all.rows.map(r => [r.name, r.best?.name ?? '', r.best?.formula ?? '', r.best?.library ?? '', r.best?.info ?? '', r.best?.score.toFixed(1) ?? '', r.odds ? (r.odds.p * 100).toFixed(0) : '', r.odds?.group?.name ?? '', r.odds?.group ? (r.odds.group.p * 100).toFixed(0) : '', r.second?.name ?? '', r.second?.score.toFixed(1) ?? '', r.note, r.mixture].map(cell).join(','))].join('\n'), 'text/csv')}>Save .csv</button>
            <button className="text-slate-400 hover:text-rose-500" aria-label="Close the table" onClick={() => setAll(table = null)}><XIcon /></button></div>
          <p className="text-[11px] text-slate-500">Best match of each spectrum: a first sorting, not a confirmed identification. Click a row to see all its candidates and the plot.</p>
          <p className="mt-1">{tally(all.rows)}</p>
          {all.settings !== settings && <p className="text-[11px] text-amber-700 dark:text-amber-400">Settings changed since this table was made.</p>}
          <ul className="mt-1 max-h-80 overflow-y-auto">
            {all.rows.map(r => {
              const s = group.find(x => x.id === r.id)
              return (
                <li key={r.id} {...(s && !busy ? pressable(() => search(s)) : {})} aria-current={own && r.id === a?.id}
                  className={`border-t border-slate-200 px-1 py-1 dark:border-slate-800 ${s ? 'cursor-pointer hover:bg-slate-100 dark:hover:bg-slate-800' : 'opacity-50'} ${own && r.id === a?.id ? 'bg-teal-500/10' : ''}`}>
                  <div className="truncate text-slate-500" title={r.name}>{r.name}</div>
                  <div className="flex items-baseline gap-2">
                    <span className="flex-1 truncate font-semibold">{r.best?.name ?? '—'}</span>
                    {r.odds && <span className="tabular-nums text-slate-500" title="How often such a match was right in tests">right {inTen(r.odds.p)}</span>}
                    {r.best && <span className="tabular-nums font-semibold text-teal-600 dark:text-teal-400">{r.best.score.toFixed(1)}%</span>}
                  </div>
                  {r.mixture && <div className="text-slate-500">Possible mixture: {r.mixture}</div>}
                  {(r.note || (s && (s.proc !== r.proc || wlOf(s) !== r.wl))) && <div className="text-[11px] text-amber-700 dark:text-amber-400">{[r.note, s && s.proc !== r.proc && 'processing changed since', s && wlOf(s) !== r.wl && 'radiation changed since'].filter(Boolean).join(', ')}</div>}
                </li>
              )
            })}
          </ul>
        </div>
      )}

      {searched && st.matches.length > 0 && (
        <p className="card text-xs text-slate-500">The last search was for “{searched.name}”.{' '}
          <button className="font-medium underline" onClick={() => st.set({ activeId: searched.id })}>Show its results</button></p>
      )}

      {own && st.mixture && (
        <div id="mi-mixture" className={`card text-xs ${st.mixture.likely ? '!border-amber-500' : ''}`}>
          <div className="label">{st.mixture.likely ? `Possible mixture of ${st.mixture.components.length} minerals` : 'Mixture search: one mineral fits about as well'}</div>
          {st.mixture.components.map(c => <div key={c.name}>
            <div className="flex justify-between"><span>{c.name}</span><span className="tabular-nums" title={c.weight != null ? `Share of the peak heights: ${(c.fraction * 100).toFixed(0)} %` : undefined}>{amount(c)}</span></div>
            {!!c.shift && <div className="ml-3 text-slate-500">{shiftText(c.shift, st.technique)}</div>}
            {st.mixture!.likely && !!c.alternatives?.length && <div className="ml-3 text-slate-500">or {c.alternatives.join(', ')}</div>}
          </div>)}
          {st.mixture.x && (st.selMatch === -1
            ? <p className="text-slate-500">The plot shows your spectrum above and the fit below, one colour per mineral. Click a candidate to compare a single mineral instead.</p>
            : <button type="button" className="btn my-1 w-full" onClick={() => { st.set({ selMatch: -1 }); dispatchEvent(new Event('wavenum:show-plot')) }}>Show the mixture fit in the plot</button>)}
          <div className="text-slate-500">R² {st.mixture.r2.toFixed(3)} vs {st.mixture.single_r2.toFixed(3)} for the best single phase. {st.technique === 'xrd' ? st.mixture.components[0].weight != null ? 'Weight percents are estimates from the peak heights and the reference intensity ratios (I/Ic) of the structures, within 1 point in six weighed mixtures of three fine powders, but up to 23 points off where grains lie flat or one mineral absorbs X-rays much more strongly than the others. They count only the minerals named, not glass or minerals that were missed. Use a Rietveld refinement for exact amounts.' : 'Fractions compare peak heights, not weight percent; use a Rietveld refinement for amounts.' : 'Fractions are spectral weights, not modal abundances.'}</div>
          {st.mixture.likely && shortXrd && <p className="text-amber-700 dark:text-amber-400">Short 2θ range: in tests with patterns from 20 to 40°, only 60 % of the minerals named were present (81 % from 5 to 80°). Measure a wider range or enter the elements in the sample.</p>}
          {st.mixture.others.length > 0 && <details className="mt-1">
            <summary className="cursor-pointer text-slate-500">Other combinations that fit</summary>
            {st.mixture.others.map(p => <div key={p.components.map(c => c.name).join()} className="flex justify-between gap-2"><span>{p.components.map(c => `${c.name} ${amount(c)}`).join(' + ')}</span><span className="tabular-nums text-slate-500">{p.score.toFixed(1)}%</span></div>)}
          </details>}
          {st.mixture.likely && <p className="text-slate-500">Match of this combination: {st.mixture.score.toFixed(1)}%. {st.technique === 'xrd' ? 'In tests with simulated patterns of one to four phases, about 3 of 4 minerals named were present; minerals with the same structure are easily confused. Check the peaks of each;' : 'In tests with one to four minerals, about 6 to 7 of 10 minerals named were present. Check the bands of each;'} entering the elements of the sample makes the result more reliable.</p>}
        </div>
      )}

      {own && st.matches.length > 0 && (
        <div id="mi-results" className="scroll-mt-2 space-y-1">
        <div className="px-1 text-[11px] text-slate-500">
          <div className="flex items-center justify-between"><div className="label !text-xs">Candidates</div>
            <button type="button" className="btn btn-plain !py-0.5 text-[11px]" title="Save the candidate list with its scores as a CSV table" onClick={() => {
              const head = 'rank,mineral,formula,crystal system,library,reference,score %,cosine,pearson r,peaks matched %'
              const rows = st.matches.map((m, i) => [i + 1, m.name, m.formula, m.system, m.library, m.info, m.score.toFixed(1), m.cosine.toFixed(3), m.pearson.toFixed(3), (m.peak * 100).toFixed(0)].map(cell).join(','))
              const name = (a?.name ?? 'spectrum').replace(/[^\w.-]+/g, '_')
              download(`${name}_mineral_id.csv`, [`# Wavenum ${__APP_VERSION__} Mineral ID, ${TECH[st.technique].label}, spectrum ${a?.name ?? ''}`, ...(st.mixture?.likely ? [`# possible mixture (spectral weights or wt%): ${mixText(st.mixture)}; R² ${st.mixture.r2.toFixed(3)}`] : odds ? [`# matches like the first one were right in ${(odds.p * 100).toFixed(0)} % of tests with minerals in the libraries${odds.group ? `; group ${odds.group.name}: ${(odds.group.p * 100).toFixed(0)} %` : ''}`] : []), head, ...rows].join('\n'), 'text/csv')
            }}>Save .csv</button></div>
          Match score: how closely the spectrum resembles each reference, not a probability{odds ? '; how often such a match was right is given with the first candidate' : ''}. It combines cos (cosine similarity), r ({st.technique === 'raman' || st.technique === 'ftir' || vnir ? 'correlation of the slopes' : 'Pearson correlation'}) and peaks (share of peaks matched).
          {(st.matchOf?.ran && (st.matchOf.ran !== settings || st.technique === 'xrd' && st.matchOf.wl !== wl) || a!.proc !== st.matchOf?.proc) && <p className="text-amber-700 dark:text-amber-400">{a!.proc !== st.matchOf?.proc ? 'Processing' : 'Settings'} changed since this search. Press Identify to update.</p>}
          {glass && <p id="mi-glass" className="text-amber-700 dark:text-amber-400">This pattern has no sharp peaks. It looks amorphous, like glass, or the crystals are only a few nanometres in size. The names below are not an identification.</p>}
          {!glass && st.matches[0].peak === 0 && <p className="text-amber-700 dark:text-amber-400">No peaks of this spectrum matched any reference, so these scores reflect overall shape only and are not an identification. Check the spectrum and its X and Y columns.</p>}
          {weak && !st.mixture?.likely && <p className="text-amber-700 dark:text-amber-400">Weak match: more often wrong than right in tests. Your mineral may be missing from the ticked libraries, or the {st.technique === 'xrd' ? 'pattern may be a mixture, be shifted or come from another X-ray tube than the one chosen' : 'spectrum may be a mixture (tick the mixture search above) or need a better baseline'}.</p>}
          {(st.matches[st.selMatch ?? 0]?.outside ?? 0) > 0.2 && <p className="text-amber-700 dark:text-amber-400">{st.matches[st.selMatch ?? 0].name}: this reference covers only {st.matches[st.selMatch ?? 0].ref.x[0]}–{st.matches[st.selMatch ?? 0].ref.x.at(-1)} cm⁻¹, so bands of your spectrum beyond that were not compared. Check them against the other candidates.</p>}
          {st.matches.filter(m => m.score >= 99.95).length > 2 && <p className="text-amber-700 dark:text-amber-400">Several candidates tie at 100%: lower the peak tolerance or give cosine or Pearson some weight.</p>}
        </div>
        <ol className="space-y-1">
          {st.matches.map((m, i) => (
            <li key={i} {...pressable(() => st.set({ selMatch: i }))} aria-pressed={i === st.selMatch}
              className={`card cursor-pointer !p-1.5 text-xs ${i === st.selMatch ? '!border-teal-500 bg-teal-500/10' : ''}`}>
              <div className="flex items-baseline gap-2">
                <span className="w-4 text-slate-500">{i + 1}</span>
                <span className="flex-1 truncate font-semibold">{m.name}</span>
                {tagOf(m.library, libs ?? []) && <span className="shrink-0 rounded-full bg-amber-100 px-1.5 text-[10px] font-medium text-amber-800 dark:bg-amber-900/40 dark:text-amber-300">{tagOf(m.library, libs ?? [])}</span>}
                <span className="tabular-nums font-semibold text-teal-600 dark:text-teal-400" title="Match score">{m.score.toFixed(1)}%</span>
              </div>
              <div className="ml-6 break-words text-slate-500">{[m.formula, m.system].filter(Boolean).join(' · ') || '—'}</div>
              <div className="ml-6 break-words text-[11px] text-slate-500">cos {m.cosine.toFixed(2)} · r {m.pearson.toFixed(2)} · peaks {(m.peak * 100).toFixed(0)}%{m.shift ? ` · ${shiftText(m.shift, st.technique)}` : ''}{(m.texture ?? 1) > 1 ? ' · layer lines raised, as for grains lying flat' : ''} · {m.library} {m.info}</div>
              {i === 0 && odds && !st.mixture?.likely && <div className="ml-6 text-slate-600 dark:text-slate-300" title="Measured with spectra of known minerals and the default weights, from the score and its lead over the next mineral">
                Such matches were right in {inTen(odds.p)} tests{odds.group && inTen(odds.group.p) !== inTen(odds.p) ? <> (the group, <b>{odds.group.name}</b>, in {inTen(odds.group.p)})</> : ''}, if your mineral is in the libraries{vnir ? ' and makes up most of the sample' : ''}.</div>}
              {i === 0 && close && <div className="ml-6 text-[11px] text-amber-700 dark:text-amber-400">Close call:{' '}
                <button type="button" className="font-medium underline" onClick={e => { e.stopPropagation(); st.set({ selMatch: st.matches.indexOf(close) }) }}>{close.name}</button>{' '}
                {close.score > m.score ? `scores ${(close.score - m.score).toFixed(1)} points more, but ${st.technique === 'raman' ? 'is a rarer mineral or fewer of its references fit' : 'is a rarer mineral'}` : m.score - close.score < 0.05 ? 'scores the same' : `scores within ${(m.score - close.score).toFixed(1)} points`}. {st.technique === 'xrd' ? 'Minerals of the same structure, such as augite and diopside, have nearly the same pattern: enter the elements measured (EDS) to decide.' : 'Select it to see its mirror plot and compare the main bands.'}
                <button type="button" className="mt-1 block min-h-9 font-medium underline md:hidden" onClick={e => { e.stopPropagation(); dispatchEvent(new Event('wavenum:show-plot')) }}>Open the plot</button></div>}
            </li>
          ))}
        </ol>
        </div>
      )}
      {own && st.selMatch != null && <button className="btn w-full" onClick={() => st.set({ selMatch: null })}>Close mirror plot</button>}
    </div>
  )
}
