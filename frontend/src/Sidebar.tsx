// Left sidebar: upload, spectra manager, arithmetic, session, pipeline stack. Author: Kishan Tiwari
import { useEffect, useRef, useState } from 'react'
import { DownIcon, UpIcon, XIcon } from './icons'
import { loadDigitizerFile } from './Digitizer'
import { RestoreOffer } from './Plot'
import { MOD, decimal, STEP_LABEL, TECH, api, csvHead, extent, num, parseJson, saveSessionFile, isTyping, inTauri, dataOf, download, TUBES, forTube, fromKa1, tubeOf, exampleFile, EXAMPLES, interp, newStep, WEB_LIMIT_MB, useActive, useStore, type Example, type StepType } from './store'

type Pending = { name: string; columns: string[]; data: number[][]; xi: number; yi: number }

export default function Sidebar() {
  const st = useStore()
  const active = useActive()
  const [pending, setPending] = useState<Pending[]>([])
  type Named = { name: string; x: number[]; y: number[] }
  const [picks, setPicks] = useState<{ file: string; spectra: Named[]; sel: number[] }[]>([])
  const [over, setOver] = useState(false)
  const [subId, setSubId] = useState('')
  const [subK, setSubK] = useState('1')
  const [op, setOp] = useState<'−' | '÷'>('−')
  const mine = st.spectra.filter(s => s.technique === st.technique)
  const [dragging, setDragging] = useState(false)
  const others = st.spectra.length - mine.length
  const examples = EXAMPLES
  // the tip belongs to the technique it was shown for, so switching technique hides it
  const [hint, setHint] = useState<{ tech: string; text: string } | null>(null)
  const exHint = hint?.tech === st.technique ? hint.text : ''
  const setExHint = (text: string) => setHint(text ? { tech: useStore.getState().technique, text } : null)

  const [loading, setLoading] = useState('')
  // Example files load exactly like a user's file: same parser, same column picker.
  const openExample = async (file: string) => {
    const ex = examples.find(e => e.file === file)
    if (!ex) return
    setLoading(ex.title)
    try {
      const f = await exampleFile(ex.file)
      if (ex.digitizer) {
        if (useStore.getState().technique !== ex.technique) st.setTechnique(ex.technique)
        setExHint(ex.learn)
        st.set({ tab: 'dig' })
        await loadDigitizerFile(f)
        return
      }
      if (useStore.getState().technique !== ex.technique) st.setTechnique(ex.technique)
      setExHint(ex.learn)
      await upload([f])
    } catch (e) { st.fail(e) } finally { setLoading('') }
  }

  const upload = async (files: FileList | File[]) => {
    const all = Array.from(files)
    // ENVI spectral library: a header and a data file, opened together
    const hdr = all.find(f => /\.hdr$/i.test(f.name)), base = (n: string) => n.toLowerCase().replace(/\.hdr$/, '').replace(/\.[^.]+$/, '')
    const data = hdr && all.find(f => f !== hdr && (base(f.name) === base(hdr.name) || all.length === 2))
    if (hdr && !data) st.fail(`${hdr.name}: select the data file (.sli) together with its header (.hdr)`)
    if (hdr && data) try {
      const { enviHeader, readEnviLibrary } = await import('./envi')
      const h = enviHeader(await hdr.text())
      if (!/spectral library/i.test(h['file type'] ?? '')) throw new Error('This is an image cube: open both files in the Map tab')
      const sp = await readEnviLibrary(h, data, useStore.getState().technique)
      if (!sp.length) throw new Error('No spectra found in this library')
      st.addSpectrum(sp[0].name, sp[0].x, sp[0].y)
      if (sp.length > 1) setPicks(p => [...p, { file: data.name, spectra: sp.slice(1), sel: [] }])
    } catch (e) { st.fail(`${data.name}: ${e instanceof Error ? e.message : e}`) }
    for (const f of all) {
      if (f === hdr || f === data) continue
      if (/^image\/|\/pdf$/.test(f.type) || /\.(png|jpe?g|tiff?|bmp|gif|webp|pdf)$/i.test(f.name)) { st.set({ tab: 'dig' }); await loadDigitizerFile(f); continue }  // a picture of a spectrum
      if (/\.(sli|img|bsq|bil|bip)$/i.test(f.name)) { st.fail(`${f.name}: select its header (.hdr) together with it`); continue }
      setLoading(f.name)
      try {
        if (f.name.toLowerCase().endsWith('.wavenum.json')) { st.loadSession(parseJson(await f.text())); continue }
        const fd = new FormData()
        fd.append('file', f)
        // specDB .mat files are often 100+ MB: read them in the browser instead of uploading (hosting limit ~4.5 MB)
        const browserMat = f.name.toLowerCase().endsWith('.mat') && !('__TAURI_INTERNALS__' in window)
        if (!inTauri && !browserMat && f.size > WEB_LIMIT_MB * 1e6)
          throw new Error(`${(f.size / 1e6).toFixed(1)} MB is more than the website accepts (${WEB_LIMIT_MB} MB). Crop or split the file, or use the Windows app, which has no limit.`)
        const t = browserMat
          ? { columns: [] as string[], data: [] as number[][], note: undefined, wavelength: undefined, spectra: await (await import('./specdb')).readSpecDB(await f.arrayBuffer()) }
          : await api<{ columns: string[]; data: number[][]; spectra?: Named[]; note?: string; wavelength?: number }>('/parse', fd)
        const name = f.name.replace(/\.[^.]+$/, '')
        if (t.spectra) {
          // specDB is an FTIR database: switch to FTIR, then plot the first spectrum so the file visibly loads
          if (useStore.getState().technique !== 'ftir') st.setTechnique('ftir')
          st.addSpectrum(t.spectra[0].name, t.spectra[0].x, t.spectra[0].y)
          if (t.spectra.length > 1) setPicks(p => [...p, { file: name, spectra: t.spectra!.slice(1), sel: [] }])
        }
        else if (t.columns.length === 2) {
          // wavenumbers (e.g. JCAMP, OPUS) become micrometres for reflectance
          const cm = useStore.getState().technique === 'vnir' && /cm|wavenumber/i.test(t.columns[0])
          // the scan of a diffractometer or a calculated powder pattern can only be XRD
          const xrd = t.columns[0].startsWith('2theta'), now = useStore.getState()
          if (xrd && now.technique !== 'xrd') st.setTechnique('xrd')
          const wl = t.wavelength ? fromKa1(t.wavelength) : undefined
          // a calculated pattern (CIF) is drawn for the radiation of the pattern it is opened beside
          const beside = useStore.getState().spectra.find(s => s.id === useStore.getState().activeId && s.technique === 'xrd')?.wl
          const calc = t.columns[0].startsWith('2theta (Cu')
          st.addSpectrum(name, cm ? t.data[0].map(v => 1e4 / v) : calc ? forTube(t.data[0], beside ?? now.wl) : t.data[0], t.data[1], undefined, calc ? beside : wl)
          if (wl && wl !== TUBES[0][1] && !t.note) st.done(`${f.name}: measured with ${tubeOf(wl)[0] || `${wl} Å`}, as noted in the file.`)
        }
        // Wavenum's all-spectra export: "<name> x, <name> y" column pairs, each its own spectrum
        else if (t.columns.length % 2 === 0 && t.columns.every((c, i) => c.endsWith(i % 2 ? ' y' : ' x') && c.slice(0, -2) === t.columns[i - (i % 2)].slice(0, -2)))
          for (let i = 0; i < t.columns.length; i += 2) st.addSpectrum(t.columns[i].slice(0, -2), t.data[i], t.data[i + 1])
        else setPending(p => [...p, { name, ...t, xi: 0, yi: 1 }])
        if (t.note && !(useStore.getState().technique === 'vnir' && t.note.includes('µm to cm'))) st.done(`${f.name}: ${t.note}`)
      } catch (e) { st.fail(`${f.name}: ${e instanceof Error ? e.message : e}`) } finally { setLoading('') }
    }
  }
  // files dropped anywhere in the window load too, unless the map tab takes them
  const up = useRef(upload)
  up.current = upload
  useEffect(() => {
    const over = (e: DragEvent) => { if (e.dataTransfer?.types.includes('Files')) e.preventDefault() }
    // a hint covers the window while files are dragged over it (enter/leave fire per element, hence the count)
    let depth = 0
    const enter = (e: DragEvent) => { if (e.dataTransfer?.types.includes('Files') && useStore.getState().tab !== 'map') setDragging(++depth > 0) }
    const leave = () => { depth = Math.max(0, depth - 1); if (!depth) setDragging(false) }
    const drop = (e: DragEvent) => {
      depth = 0; setDragging(false)
      if (e.defaultPrevented || !e.dataTransfer?.files.length) return
      e.preventDefault()
      if (useStore.getState().tab !== 'map') up.current(e.dataTransfer.files)
    }
    // Ctrl+V outside a text field: pasted columns (e.g. copied from Excel) load as a spectrum, a copied picture opens in the digitizer
    const paste = (e: ClipboardEvent) => {
      if (isTyping(e.target) || useStore.getState().help) return
      const files = e.clipboardData?.files, text = e.clipboardData?.getData('text/plain')
      // numbers first: Excel puts a picture of the cells beside them
      if (!text || !/\d[\s,;]+-?\d/.test(text)) { if (files?.length) { e.preventDefault(); up.current(files) } return }
      e.preventDefault()
      up.current([new File([text], 'pasted.txt', { type: 'text/plain' })])
    }
    addEventListener('dragover', over)
    addEventListener('dragenter', enter)
    addEventListener('dragleave', leave)
    addEventListener('drop', drop)
    addEventListener('paste', paste)
    return () => {
      removeEventListener('dragover', over); removeEventListener('dragenter', enter); removeEventListener('dragleave', leave)
      removeEventListener('drop', drop); removeEventListener('paste', paste)
    }
  }, [])
  const move = (i: number, d: number) => {
    if (!active) return
    const p = [...active.pipeline]
    const j = i + d
    if (j < 0 || j >= p.length) return
    ;[p[i], p[j]] = [p[j], p[i]]
    st.setPipeline(active.id, p)
  }

  // Arithmetic works on processed data, on the x grid of the first / active spectrum.
  const average = () => {
    const vis = mine.filter(s => s.visible).map(dataOf)
    if (vis.length < 2) return st.fail('Show at least two spectra to average')
    const x = vis[0].x
    const cols = vis.map(d => interp(d.x, d.y, x))
    const keep = x.map((_, i) => cols.every(c => !Number.isNaN(c[i])))
    if (keep.filter(Boolean).length < 2) return st.fail('The visible spectra have no common x range to average')
    st.addSpectrum(`average of ${vis.length}`, x.filter((_, i) => keep[i]), x.map((_, i) => cols.reduce((s, c) => s + c[i], 0) / cols.length).filter((_, i) => keep[i]), undefined, mine.find(s => s.visible)?.wl)
  }
  const subtract = () => {
    const b = mine.find(s => s.id === subId)
    const k = decimal(subK)
    if (!active || !b || !Number.isFinite(k)) return st.fail('Pick a second spectrum and a numeric factor')
    if (op === '÷' && !k) return st.fail('The factor cannot be 0 in a division')
    const a = dataOf(active), bi = interp(dataOf(b).x, dataOf(b).y, a.x)
    const y = a.y.map((v, i) => (op === '−' ? v - k * bi[i] : v / (k * bi[i])))
    const keep = y.map(Number.isFinite) // outside the common range, or divided by zero
    if (keep.filter(Boolean).length < 2) return st.fail(`“${active.name}” and “${b.name}” have no common x range`)
    st.addSpectrum(`${active.name} ${op} ${k === 1 ? '' : `${k}×`}${b.name}`, a.x.filter((_, i) => keep[i]), y.filter((_, i) => keep[i]), undefined, active.wl)
  }
  const saveSession = saveSessionFile
  // One wide CSV: each spectrum contributes its own x and y column pair (grids may differ).
  const exportAll = () => {
    const ds = mine.map(s => ({ name: s.name.replace(/,/g, ' '), ...dataOf(s) }))
    const n = Math.max(...ds.map(d => d.x.length))
    const rows = [csvHead(`${ds.length} ${TECH[st.technique].label} spectra, processed`), ds.map(d => `${d.name} x,${d.name} y`).join(',')]
    for (let i = 0; i < n; i++) rows.push(ds.map(d => (i < d.x.length ? `${num(d.x[i])},${num(d.y[i])}` : ',')).join(','))
    download(`wavenum_${st.technique}_all.csv`, rows.join('\n'), 'text/csv')
  }

  return (
    <aside className="flex w-full min-w-0 flex-1 flex-col gap-2.5 overflow-y-auto bg-slate-50 p-2.5 dark:bg-slate-950">
      {dragging && (
        <div aria-hidden className="pointer-events-none fixed inset-2 z-50 flex items-center justify-center rounded-2xl border-2 border-dashed border-teal-500 bg-teal-500/10 text-sm font-medium text-teal-700 backdrop-blur-[1px] dark:text-teal-300">
          Drop to open as {TECH[st.technique].label}
        </div>
      )}
      <label
        onDragOver={e => { e.preventDefault(); setOver(true) }} onDragLeave={() => setOver(false)}
        onDrop={e => { e.preventDefault(); setOver(false); upload(e.dataTransfer.files) }}
        className={`flex cursor-pointer flex-col items-center gap-0.5 rounded-xl border border-dashed p-3 text-center text-xs transition-colors ${over ? 'border-teal-500 bg-teal-500/10' : 'border-slate-300 bg-white hover:border-teal-500 dark:border-slate-700 dark:bg-slate-900'}`}>
        <svg aria-hidden="true" viewBox="0 0 24 24" className="mb-1 size-7 text-teal-700 dark:text-teal-500" fill="none" stroke="currentColor" strokeWidth="1.6" strokeLinecap="round" strokeLinejoin="round"><path d="M12 15V4m-4 4 4-4 4 4M4 14v4a2 2 0 0 0 2 2h12a2 2 0 0 0 2-2v-4" /></svg>
        <span className="text-[13px] font-semibold"><span className="pointer-coarse:hidden">Drop spectra here or click to browse</span><span className="hidden pointer-coarse:inline">Tap to choose spectrum files</span></span>
        <span className="text-slate-500">text · xlsx · JCAMP · SPC · SPA · SP · OPUS · WDF · ASP · ASD · XRDML · RAS(X) · RAW · BRML · UXD · RD · GSAS · CIF · specDB .mat</span>
        <span className="text-slate-500">loads as <b>{TECH[st.technique].label}</b> — switch technique first if needed</span>
        <input id="spectrum-file" type="file" multiple className="hidden" onChange={e => { if (e.target.files) upload(e.target.files); e.target.value = '' }} />
      </label>
      <RestoreOffer className="!mt-0 md:hidden" />
      {!inTauri && <p className="-mt-1 text-center text-[11px] text-slate-500">Free to use. Files are processed, not stored. <a className="underline" href={`${import.meta.env.BASE_URL}privacy.html`} target="_blank" rel="noopener noreferrer">Privacy</a></p>}

      {examples.length > 0 && (
        <div className="space-y-1">
          <select className="field" value="" onChange={e => { const v = e.target.value; if (v.startsWith('map:')) { st.set({ tab: 'map', mapExample: v.slice(4) }); setExHint(examples.find(x => x.file === v.slice(4))?.learn ?? '') } else if (v) openExample(v) }} title="Load a bundled example file">
            <option value="">{loading ? `Loading ${loading}…` : 'Open an example file…'}</option>
            {(['raman', 'ftir', 'xrd', 'vnir', 'moss'] as const).map(t => (
              <optgroup key={t} label={TECH[t].label}>
                {examples.filter(e => e.technique === t && !e.map).map(e => <option key={e.file} value={e.file}>{e.title}</option>)}
              </optgroup>
            ))}
            {examples.some(e => e.map) && (
              <optgroup label="Maps (open in the Map tab)">
                {examples.filter(e => e.map).map(e => <option key={e.file} value={'map:' + e.file}>{e.title}</option>)}
              </optgroup>
            )}
          </select>
          {exHint && <p className="text-[11px] text-slate-500">{exHint} <button className="text-slate-400 hover:text-rose-500" aria-label="Hide tip" title="Hide tip" onClick={() => setExHint('')}><XIcon className="h-3 w-3" /></button></p>}
        </div>
      )}

      {pending.map((p, k) => (
        <div key={k} className="card space-y-1 text-xs">
          <div className="font-medium">{p.name}: choose columns</div>
          {(['xi', 'yi'] as const).map(key => (
            <label key={key} className="flex items-center gap-2">{key === 'xi' ? 'X' : 'Y'}
              <select className="field" value={p[key]} onChange={e => setPending(a => a.map((q, i) => (i === k ? { ...q, [key]: +e.target.value } : q)))}>
                {p.columns.map((c, i) => <option key={i} value={i}>{c}</option>)}
              </select>
            </label>
          ))}
          <div className="flex gap-1">
            <button className="btn btn-primary flex-1" onClick={() => { st.addSpectrum(p.name, p.data[p.xi], p.data[p.yi]); setPending(a => a.filter((_, i) => i !== k)) }}>Add</button>
            <button className="btn" title="Add every other column as its own spectrum" onClick={() => { p.columns.forEach((c, i) => { if (i !== p.xi) st.addSpectrum(`${p.name} ${c}`, p.data[p.xi], p.data[i]) }); setPending(a => a.filter((_, i) => i !== k)) }}>All Y</button>
            <button className="btn" onClick={() => setPending(a => a.filter((_, i) => i !== k))}>Cancel</button>
          </div>
        </div>
      ))}

      {picks.map((p, k) => {
        const add = (idx: number[]) => { idx.forEach(i => st.addSpectrum(p.spectra[i].name, p.spectra[i].x, p.spectra[i].y)); setPicks(a => a.filter((_, i) => i !== k)) }
        return (
          <div key={k} className="card space-y-1 text-xs">
            <div className="font-medium">{p.file}: first spectrum plotted; {p.spectra.length} more to choose from</div>
            <select multiple size={8} className="field h-auto" aria-label="Spectra in the file"
              value={p.sel.map(String)} onChange={e => { const sel = Array.from(e.target.selectedOptions, o => +o.value); setPicks(a => a.map((q, i) => (i === k ? { ...q, sel } : q))) }}>
              {p.spectra.map((s, i) => <option key={i} value={i}>{s.name}</option>)}
            </select>
            <div className="flex gap-1">
              <button className="btn btn-primary flex-1" disabled={!p.sel.length} onClick={() => add(p.sel)}>Add {p.sel.length || ''} selected</button>
              <button className="btn" onClick={() => add(p.spectra.map((_, i) => i))}>All</button>
              <button className="btn" onClick={() => setPicks(a => a.filter((_, i) => i !== k))}>Cancel</button>
            </div>
          </div>
        )
      })}

      <div className="label" aria-live="polite">Spectra ({mine.length}){loading && <span className="font-normal text-teal-700 dark:text-teal-400"> · Loading {loading}…</span>}{others > 0 && <span className="normal-case"> · {others} in other techniques</span>}</div>
      <ul className="space-y-1">
        {mine.map(s => (
          <li key={s.id} onClick={() => st.set({ activeId: s.id })} onFocus={() => st.set({ activeId: s.id })}
            className={`flex items-center gap-1 rounded-md border px-1 py-0.5 ${s.id === st.activeId ? 'border-transparent bg-teal-500/15 dark:bg-teal-500/25' : 'border-transparent hover:bg-slate-100 dark:hover:bg-slate-800'}`}>
            <input type="checkbox" title="Show / hide (Alt+click: show only this one; again: show all)" aria-label={`Show ${s.name}`} checked={s.visible}
              onClick={e => { e.stopPropagation(); if (e.altKey) {
                e.preventDefault()
                // show only this one; Alt+click it again (when it is the only one shown) to show all
                const solo = mine.every(x => x.visible === (x.id === s.id))
                st.set({ spectra: st.spectra.map(x => (x.technique === s.technique ? { ...x, visible: solo || x.id === s.id } : x)) })
              } }}
              onChange={e => st.patch(s.id, { visible: e.target.checked })} />
            <input type="color" title="Colour" aria-label={`Colour of ${s.name}`} value={s.color} onClick={e => e.stopPropagation()} onChange={e => st.patch(s.id, { color: e.target.value })} className="mx-0.5 shrink-0" />
            <input className="min-w-0 flex-1 bg-transparent text-xs outline-none focus-visible:underline" aria-label="Rename spectrum" title={`Rename · ${s.x.length} points, ${extent(s.x).map(v => +v.toFixed(2)).join('–')} ${TECH[s.technique].unit}`} value={s.name} onChange={e => st.patch(s.id, { name: e.target.value })} />
            <button title="Remove (Delete key)" aria-label={`Remove ${s.name}`} className="row-act px-1 text-slate-400 hover:text-rose-500" onClick={e => { e.stopPropagation(); st.remove(s.id) }}><XIcon /></button>
          </li>
        ))}
      </ul>

      {mine.length > 0 && (
        <details>
          <summary className="label cursor-pointer">Arithmetic · session · export</summary>
          <div className="mt-1 space-y-1 text-xs">
            <button className="btn w-full" disabled={mine.filter(s => s.visible).length < 2} onClick={average}>Average visible spectra</button>
            <button className="btn w-full" disabled={!active} title="A copy with the same processing steps, to try other settings side by side"
              onClick={() => { if (!active) return; st.addSpectrum(`${active.name} copy`, active.x, active.y, undefined, active.wl); st.setPipeline(useStore.getState().activeId!, structuredClone(active.pipeline)) }}>Duplicate selected spectrum</button>
            <div className="flex items-center gap-1">
              <span className="shrink-0">Active</span>
              <select className="field !w-11" aria-label="Operation" title="Subtract, or divide (ratio to a neutral spectrum)" value={op} onChange={e => setOp(e.target.value as typeof op)}><option>−</option><option>÷</option></select>
              <input className="field !w-12" title="Scale factor" value={subK} onChange={e => setSubK(e.target.value)} />
              <span>×</span>
              <select className="field" value={subId} onChange={e => setSubId(e.target.value)}>
                <option value="">spectrum…</option>
                {mine.filter(s => s.id !== st.activeId).map(s => <option key={s.id} value={s.id}>{s.name}</option>)}
              </select>
              <button className="btn" disabled={!subId} onClick={subtract}>=</button>
            </div>
            <div className="grid grid-cols-2 gap-1">
              <button className="btn" onClick={saveSession}>Save session</button>
              <label className="btn cursor-pointer">Open session
                <input type="file" accept=".json" className="hidden" onChange={async e => {
                  const f = e.target.files?.[0]; e.target.value = ''
                  if (f) try { st.loadSession(parseJson(await f.text())) } catch (err) { st.fail(err) }
                }} />
              </label>
              <button className="btn col-span-2" onClick={exportAll}>Export all processed (.csv)</button>
              <button className="btn col-span-2" onClick={st.removeAll}>Remove all {TECH[st.technique].label} spectra</button>
            </div>
          </div>
        </details>
      )}

      {active && (
        <details open className="mt-1">
          <summary className="label cursor-pointer">Processing pipeline</summary>
          <ol className="mt-1 divide-y divide-slate-200 overflow-hidden rounded-xl bg-white shadow-sm shadow-black/5 dark:divide-slate-800 dark:bg-slate-900">
            {active.pipeline.map((step, i) => (
              <li key={step.id} className="flex items-center gap-1.5 px-2 py-1.5 text-xs">
                <input type="checkbox" checked={step.enabled} title="Enable / disable"
                  onChange={e => st.setPipeline(active.id, active.pipeline.map(s => (s.id === step.id ? { ...s, enabled: e.target.checked } : s)))} />
                <span className={`flex-1 truncate ${step.enabled ? '' : 'text-slate-400 line-through'}`}>{i + 1}. {STEP_LABEL[step.type]}</span>
                <button className="row-act px-0.5 hover:text-teal-500" title="Move up" onClick={() => move(i, -1)}><UpIcon className="h-3 w-3" /></button>
                <button className="row-act px-0.5 hover:text-teal-500" title="Move down" onClick={() => move(i, 1)}><DownIcon className="h-3 w-3" /></button>
                <button className="row-act px-0.5 text-slate-400 hover:text-rose-500" title="Remove step" onClick={() => st.setPipeline(active.id, active.pipeline.filter(s => s.id !== step.id))}><XIcon className="h-3 w-3" /></button>
              </li>
            ))}
          </ol>
          <div className="mt-1 flex gap-1">
            <select className="field" value="" onChange={e => { if (e.target.value) st.setPipeline(active.id, [...active.pipeline, newStep(e.target.value as StepType, active.x)]) }}>
              <option value="">+ Add step…</option>
              {(Object.keys(STEP_LABEL) as StepType[]).map(t => <option key={t} value={t}>{STEP_LABEL[t]}</option>)}
            </select>
            <button className="btn" disabled={!st.history.length} onClick={st.undo} title={`Undo the last change (${MOD}Z)`}>Undo</button>
          </div>
        </details>
      )}
    </aside>
  )
}
