// Wavenum shell: header + three-panel studio. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import { useEffect, useState } from 'react'
import { createPortal } from 'react-dom'
import { Analytics } from '@vercel/analytics/react'
import { MoonIcon, SunIcon, XIcon } from './icons'
import DigitizerPanel, { DigitizerCanvas } from './Digitizer'
import MineralId from './MineralId'
import MapPanel, { MapCanvas } from './MapTab'
import PcaPanel, { PcaCanvas } from './Pca'
import Peaks from './Peaks'
import Plot from './Plot'
import Preprocess from './Preprocess'
import Sidebar from './Sidebar'
import { MOD, TECH, api, inTauri, isTyping, refocus, saveSessionFile, useStore, type Technique } from './store'

declare const __APP_VERSION__: string
const TITLE = document.title
type Stats = Record<string, { spectra: number; libraries: number; phases: number }>

const TABS = [['pre', 'Preprocess'], ['peaks', 'Peaks'], ['id', 'Mineral ID'], ['pca', 'PCA'], ['map', 'Map'], ['dig', 'Digitizer']] as const

export default function App() {
  const st = useStore()
  const [stats, setStats] = useState<Stats | null>(null)
  useEffect(() => { api<Stats>('/stats').then(setStats).catch(() => {}) }, [])
  const ts = stats?.[st.technique]
  // below 1280 px not all three panels fit: phones show one panel, tablets the plot plus one side panel
  const [pane, setPane] = useState<'data' | 'plot' | 'tools'>(() => (st.spectra.length ? 'plot' : 'data'))
  const hasData = st.spectra.length > 0
  useEffect(() => { if (hasData) setPane(p => (p === 'data' ? 'plot' : p)) }, [hasData])
  const [toolsSeen, setToolsSeen] = useState(false)
  useEffect(() => { if (pane === 'tools') setToolsSeen(true) }, [pane])
  // the data lives only in this tab: warn before a reload or close throws it away
  useEffect(() => {
    if (!hasData || inTauri) return
    const warn = (e: BeforeUnloadEvent) => { e.preventDefault(); e.returnValue = '' }
    addEventListener('beforeunload', warn)
    return () => removeEventListener('beforeunload', warn)
  }, [hasData])
  useEffect(() => { dispatchEvent(new Event('resize')) }, [pane])
  useEffect(() => { const show = () => setPane('plot'); addEventListener('wavenum:show-plot', show); return () => removeEventListener('wavenum:show-plot', show) }, [])
  useEffect(() => { if (st.mapExample) setPane('tools') }, [st.mapExample]) // Plotly re-measures panels that became visible
  const sideCls = pane === 'data' ? 'flex' : 'hidden xl:flex'
  const plotCls = pane === 'plot' ? 'flex' : 'hidden md:flex'
  const toolCls = pane === 'tools' ? 'flex' : pane === 'plot' ? 'hidden md:flex' : 'hidden xl:flex'
  useEffect(() => { document.documentElement.classList.toggle('dark', st.dark) }, [st.dark])
  // the browser tab names the selected spectrum, so several open Wavenum tabs can be told apart
  const activeName = st.spectra.find(s => s.id === st.activeId)?.name
  useEffect(() => {
    document.title = activeName ? `${activeName} · Wavenum` : TITLE
    if (inTauri) import('@tauri-apps/api/window').then(w => w.getCurrentWindow().setTitle(activeName ? `${activeName} · Wavenum` : 'Wavenum')).catch(() => {})
  }, [activeName])
  useEffect(() => {
    if (!inTauri) return
    const f = (e: Event) => { if ((e.target as HTMLInputElement).type === 'file') refocus() }
    const types = ['change', 'cancel'] as const
    types.forEach(t => document.addEventListener(t, f, true))
    return () => types.forEach(t => document.removeEventListener(t, f, true))
  }, [])
  const themeClick = () => { const d = !st.dark; st.set({ dark: d }); try { localStorage.setItem('wavenum-theme', d ? 'dark' : 'light') } catch { /* storage blocked */ } }
  useEffect(() => {
    // Ctrl+O opens spectra. Ctrl+Z (Cmd+Z): bring back a removed spectrum, else undo the last processing change; text fields keep their own undo
    // Alt+Up/Down: previous/next spectrum; Delete: remove the active one (Undo brings it back)
    // Alt+Shift+Up/Down: move the active spectrum up or down the list; ?: open the manual
    const k = (e: KeyboardEvent) => {
      if (useStore.getState().help) return // the manual covers the window: no changes behind it
      const typing = isTyping(e.target) || (e.target as HTMLElement).closest('select')
      if (!typing && e.key === '?' && !e.ctrlKey && !e.metaKey && !e.altKey) { e.preventDefault(); useStore.getState().set({ help: true }); return }
      if (!typing && e.altKey && e.shiftKey && !e.ctrlKey && !e.metaKey && (e.key === 'ArrowUp' || e.key === 'ArrowDown')) {
        const s = useStore.getState()
        const idx = s.spectra.map((x, j) => (x.technique === s.technique ? j : -1)).filter(j => j >= 0)
        const p = idx.findIndex(j => s.spectra[j].id === s.activeId)
        const q = p + (e.key === 'ArrowUp' ? -1 : 1)
        if (p < 0 || q < 0 || q >= idx.length) return
        e.preventDefault()
        const spectra = [...s.spectra]
        ;[spectra[idx[p]], spectra[idx[q]]] = [spectra[idx[q]], spectra[idx[p]]]
        s.set({ spectra })
        return
      }
      if (!typing && !e.ctrlKey && !e.metaKey && !e.shiftKey && (e.key === 'Delete' || (e.altKey && (e.key === 'ArrowUp' || e.key === 'ArrowDown')))) {
        const s = useStore.getState()
        const mine = s.spectra.filter(x => x.technique === s.technique)
        const i = mine.findIndex(x => x.id === s.activeId)
        if (i < 0) return
        e.preventDefault()
        if (e.key === 'Delete') s.remove(mine[i].id)
        else s.set({ activeId: mine[Math.max(0, Math.min(mine.length - 1, i + (e.key === 'ArrowUp' ? -1 : 1)))].id })
        return
      }
      if (!(e.ctrlKey || e.metaKey) || e.shiftKey || e.altKey) return
      if (e.key.toLowerCase() === 's') { e.preventDefault(); if (useStore.getState().spectra.length) saveSessionFile(); return } // Ctrl+S: save session
      if (e.key.toLowerCase() === 'o') { e.preventDefault(); document.getElementById('spectrum-file')?.click(); return } // Ctrl+O: open spectra
      if (e.key.toLowerCase() !== 'z') return
      if (isTyping(e.target)) return
      const s = useStore.getState()
      // the latest action first: a step changed after the removal is undone before it
      if ((s.removed && s.history.length <= s.removed.steps) || (s.replaced && !s.history.length)) s.restore()
      else if (s.history.length) s.undo()
      else return
      e.preventDefault()
    }
    addEventListener('keydown', k)
    return () => removeEventListener('keydown', k)
  }, [])
  useEffect(() => {
    if (!st.removed && !st.replaced) return
    const t = setTimeout(() => st.set({ removed: null, replaced: null }), st.replaced ? 20000 : 8000)
    return () => clearTimeout(t)
  }, [st.removed, st.replaced])
  useEffect(() => {
    if (!st.error) return
    const t = setTimeout(() => st.set({ error: null }), 6000)
    return () => clearTimeout(t)
  }, [st.error])

  return (
    <div className="flex h-full flex-col">
      <header className="flex min-h-12 flex-wrap items-center gap-x-2 gap-y-1 glass border-b border-black/10 px-3 py-2 sm:gap-x-3 sm:px-4 dark:border-white/10">
        <h1 className="flex items-center gap-1.5 text-base font-bold tracking-tight"><img src={`${import.meta.env.BASE_URL}logo.svg`} alt="" width={24} height={24} className="h-6 w-6" />Wave<span className="-ml-1.5 text-teal-600 dark:text-teal-400">num</span></h1>
        <a href="https://github.com/kishangeo/Wavenum/releases" target="_blank" rel="noopener noreferrer" title="Release notes"
          className="rounded-full bg-slate-100 px-2 py-0.5 text-[10px] font-medium tabular-nums dark:bg-slate-800 text-slate-500 hover:text-teal-600 dark:border-slate-700">v{__APP_VERSION__}</a>
        <span className="hidden text-xs text-slate-500 2xl:inline">spectral processing · peak analysis · mineral identification</span>
        <span className="hidden text-xs text-slate-500 xl:inline">· created by <a href="https://kishangeo.github.io/" target="_blank" rel="noopener noreferrer" className="font-medium text-teal-600 underline-offset-2 hover:underline dark:text-teal-400">Kishan Tiwari</a></span>
        <div className="flex-1" />
        {ts && (
          <span className="hidden text-xs text-slate-500 lg:inline" title={`${TECH[st.technique].label} reference data: ${ts.spectra.toLocaleString()} spectra from ${ts.libraries} libraries, ${ts.phases.toLocaleString()} distinct mineral and phase names. Sources and citations: Mineral ID tab and Help.`}>
            <span className="2xl:hidden"><b className="font-semibold text-slate-700 dark:text-slate-300">{ts.spectra.toLocaleString(undefined, { notation: 'compact' })}</b> spectra · {ts.phases.toLocaleString(undefined, { notation: 'compact' })} phases</span>
            <span className="hidden 2xl:inline"><b className="font-semibold text-slate-700 dark:text-slate-300">{ts.spectra.toLocaleString()}</b> reference spectra · {ts.phases.toLocaleString()} phases · {ts.libraries} {ts.libraries === 1 ? 'library' : 'libraries'}</span>
          </span>
        )}
        {!inTauri && (
          <a className="btn btn-primary" href="https://apps.microsoft.com/detail/9MW3K9068R9X?mode=direct" target="_blank" rel="noopener noreferrer"
            title="Wavenum for Windows from the Microsoft Store: works offline with every reference library built in">
            <span className="sm:hidden">App</span><span className="hidden sm:inline">Windows app</span>
          </a>
        )}
        {inTauri && <UpdateCheck />}
        <button className="btn btn-plain" onClick={() => st.set({ help: true })}>Help</button>
        <div className="order-last flex w-full gap-0.5 rounded-lg bg-slate-100 p-0.5 sm:order-none sm:w-auto dark:bg-slate-800">
          {(Object.keys(TECH) as Technique[]).map(t => (
            <button key={t} aria-pressed={st.technique === t} onClick={() => st.setTechnique(t)} title={t === 'vnir' ? 'Reflectance, visible to shortwave infrared (remote sensing, planetary missions)' : undefined}
              className={`flex-1 rounded-md px-3 py-1 text-xs sm:flex-none font-medium transition-colors ${st.technique === t ? 'bg-white text-slate-900 shadow-sm shadow-black/10 dark:bg-slate-600 dark:text-white' : 'text-slate-600 hover:text-slate-900 dark:text-slate-300 dark:hover:text-white'}`}>{TECH[t].label}</button>
          ))}
        </div>
        <button className="btn btn-plain" aria-label={st.dark ? 'Light theme' : 'Dark theme'} onClick={themeClick}>{st.dark ? <><SunIcon /><span className="hidden sm:inline"> Light</span></> : <><MoonIcon /><span className="hidden sm:inline"> Dark</span></>}</button>
      </header>
      <div className="flex min-h-0 flex-1 gap-px bg-slate-200 dark:bg-slate-800">
        <div className={`${sideCls} w-full min-w-0 shrink-0 md:w-72`}><Sidebar /></div>
        <div className={`${plotCls} min-w-0 flex-1 bg-white dark:bg-[#1c1c1e]`}>
          {st.tab === 'dig' ? <DigitizerCanvas /> : st.tab === 'pca' ? <PcaCanvas /> : st.tab === 'map' ? <MapCanvas /> : <Plot />}
        </div>
        <aside className={`${toolCls} w-full shrink-0 flex-col bg-slate-100 md:w-88 dark:bg-slate-950`}>
          <nav role="tablist" aria-label="Tools" className="m-2 grid grid-cols-3 gap-1 rounded-lg bg-slate-200/70 p-0.5 dark:bg-slate-800">
            {TABS.map(([id, label]) => (
              <button key={id} role="tab" aria-selected={st.tab === id} onClick={() => st.set({ tab: id })}
                className={`flex-auto whitespace-nowrap min-h-11 rounded-md px-1 py-2 text-xs md:min-h-0 md:py-1.5 md:text-[11px] font-medium transition-colors sm:px-1 sm:text-xs ${st.tab === id ? 'bg-white text-slate-900 shadow-sm shadow-black/10 dark:bg-slate-600 dark:text-white' : 'text-slate-600 hover:text-slate-900 dark:text-slate-300 dark:hover:text-white'}`}>{label}</button>
            ))}
          </nav>
          {hasData && st.tab === 'pre' && (
            <button className="mx-2 -mt-1 mb-1 self-start text-left text-xs font-medium text-teal-700 hover:underline dark:text-teal-400" onClick={() => st.set({ tab: 'id' })}>Next: identify the mineral in Mineral ID →</button>
          )}
          <div key={st.tab} className="fade-in min-h-0 flex-1 overflow-y-auto p-2 pr-3">
            {st.tab === 'pre' && <Preprocess />}
            {st.tab === 'peaks' && <Peaks key={st.technique} />}
            {st.tab === 'id' && <MineralId />}
            {st.tab === 'pca' && <PcaPanel />}
            {st.tab === 'map' && <MapPanel />}
            {st.tab === 'dig' && <DigitizerPanel />}
          </div>
        </aside>
      </div>
      <nav className="glass-bar flex border-t border-black/10 xl:hidden dark:border-white/10" aria-label="Panels">
        {([['data', 'Data', 'M4 6h16M4 12h16M4 18h10'], ['plot', 'Plot', 'M3 17l4-6 3 4 4-10 3 8 4-3'], ['tools', 'Tools', 'M4 7h9m4 0h3M4 17h3m4 0h9M15 4v6M9 14v6']] as const).map(([id, label, d]) => (
          <button key={id} onClick={() => setPane(id)} aria-pressed={pane === id}
            className={`flex flex-1 flex-col items-center gap-0.5 pt-1.5 pb-[max(0.375rem,env(safe-area-inset-bottom))] relative text-[10px] font-medium ${id === 'plot' ? 'md:hidden' : ''} ${pane === id ? 'text-teal-600 dark:text-teal-400' : id === 'tools' && pane === 'plot' ? 'text-slate-500 md:text-teal-600 md:dark:text-teal-400' : 'text-slate-500'}`}><svg aria-hidden="true" viewBox="0 0 24 24" className="size-6" fill="none" stroke="currentColor" strokeWidth="1.8" strokeLinecap="round" strokeLinejoin="round"><path d={d} /></svg>{label}{id === 'tools' && hasData && !toolsSeen && <span aria-label="Mineral ID is in Tools" className="absolute top-1 left-1/2 ml-3 size-2 rounded-full bg-teal-500" />}</button>
        ))}
      </nav>
      {st.help && <Help version={__APP_VERSION__} onClose={() => st.set({ help: false })} />}
      {st.error && (
        <button type="button" role={st.ok ? 'status' : 'alert'} aria-live={st.ok ? 'polite' : 'assertive'} title="Dismiss" onClick={() => st.set({ error: null })}
          className="glass-bar fixed bottom-[4.5rem] left-1/2 z-50 flex max-w-[min(32rem,calc(100vw-1.5rem))] -translate-x-1/2 cursor-pointer items-center gap-2 rounded-2xl px-3.5 py-2.5 text-left text-xs shadow-xl ring-1 shadow-black/15 ring-black/10 xl:bottom-4 dark:ring-white/10">
            <svg aria-hidden="true" viewBox="0 0 24 24" className={`size-5 shrink-0 ${st.ok ? 'text-[#34c759] dark:text-[#30d158]' : 'text-[#ff3b30] dark:text-[#ff453a]'}`} fill="currentColor"><path d={`M12 2a10 10 0 1 0 0 20 10 10 0 0 0 0-20Z${st.ok ? 'm-1.6 14.6-4-4 1.5-1.5 2.5 2.5 5.7-5.7 1.5 1.5Z' : 'm-1 5h2v7h-2V7Zm0 9h2v2h-2v-2Z'}`} /></svg>
            <span className="min-w-0 break-words">{st.error}</span></button>
      )}
      {(st.removed || st.replaced) && !st.error && (
        <div role="status" aria-live="polite"
          className="glass-bar fixed bottom-[4.5rem] left-1/2 z-50 flex max-w-[min(32rem,calc(100vw-1.5rem))] -translate-x-1/2 items-center gap-3 rounded-2xl py-2 pr-2 pl-3.5 text-xs shadow-xl ring-1 shadow-black/15 ring-black/10 xl:bottom-4 dark:ring-white/10">
          <span className="min-w-0 truncate">{st.replaced ? st.replaced.why : `Removed “${st.removed!.s.name}”`}</span>
          <button type="button" className="btn btn-primary shrink-0" onClick={st.restore} title={`Undo (${MOD}Z)`}>Undo</button>
        </div>
      )}
      {!inTauri && location.hostname.endsWith('vercel.app') && <Analytics />}
    </div>
  )
}

const newer = (a: string, b: string) => {
  const x = a.split('.').map(Number), y = b.split('.').map(Number)
  for (let i = 0; i < 3; i++) if ((x[i] || 0) !== (y[i] || 0)) return (x[i] || 0) > (y[i] || 0)
  return false
}

// Desktop app: looks for a newer version at launch and on click (copies from the Microsoft Store ask the Store, others
// GitHub), and installs it without leaving Wavenum. "Later" keeps the window away at launch until the next version.
const invoke = <T,>(cmd: string, args?: Record<string, unknown>) => import('@tauri-apps/api/core').then(m => m.invoke<T>(cmd, args))
const LATER = 'wavenum-update-later'
const PAGE = /Windows/.test(navigator.userAgent) ? '' : 'Open the download page'  // the installer is for Windows
function UpdateCheck() {
  const [state, setState] = useState<'idle' | 'checking' | 'latest' | 'error'>('idle')
  const [v, setV] = useState<string | null>(null)  // the newer version; '' when the Store does not say which
  const [open, setOpen] = useState(false), [busy, setBusy] = useState(false), [why, setWhy] = useState('')
  const check = async (asked: boolean) => {
    setState('checking')
    try {
      const store = await invoke<boolean | null>('store_update')
      let found: string | null = store ? '' : null
      if (store === null) {
        const r = await fetch('https://api.github.com/repos/kishangeo/Wavenum/releases/latest')
        if (!r.ok) throw new Error()
        const tag = String((await r.json()).tag_name).replace(/^v/, '')
        if (newer(tag, __APP_VERSION__)) found = tag
      }
      setV(found); setState('latest')
      let later: string | null = null
      try { later = localStorage.getItem(LATER) } catch { /* storage blocked */ }
      if (found !== null && (asked || later !== (found || `after ${__APP_VERSION__}`))) setOpen(true)
    } catch { setState('error') }
  }
  useEffect(() => { check(false) }, [])
  const later = () => { try { localStorage.setItem(LATER, v || `after ${__APP_VERSION__}`) } catch { /* storage blocked */ } setOpen(false) }
  const install = () => {
    setBusy(true); setWhy('')
    // the open spectra are saved a second after the last change (store.ts): let that finish, Wavenum closes at the end
    new Promise(r => setTimeout(r, 1200)).then(() => invoke('install_update', { version: v || '' }))
      .then(() => setOpen(false), e => setWhy(String(e))).finally(() => setBusy(false))
  }
  useEffect(() => {
    if (!open || busy) return
    const k = (e: KeyboardEvent) => e.key === 'Escape' && setOpen(false)
    addEventListener('keydown', k)
    return () => removeEventListener('keydown', k)
  }, [open, busy])
  return (<>
    {v !== null
      ? <button className="btn btn-primary" onClick={() => setOpen(true)}>{busy ? 'Downloading update…' : v ? `Update to v${v}` : 'Update available'}</button>
      : <button className="btn btn-plain" onClick={() => check(true)} disabled={state === 'checking'} aria-live="polite"
          title="Check whether a newer version of Wavenum is available">
          {state === 'checking' ? 'Checking…' : state === 'latest' ? 'Up to date' : state === 'error' ? 'Offline: retry' : 'Check for updates'}
        </button>}
    {open && createPortal(
      <div className="fixed inset-0 z-50 flex items-center justify-center bg-black/30 p-4 backdrop-blur-sm" onClick={() => !busy && setOpen(false)}>
        <div role="dialog" aria-modal="true" aria-label="Update available" className="w-full max-w-md space-y-3 rounded-2xl bg-white p-5 text-sm shadow-2xl dark:bg-slate-900" onClick={e => e.stopPropagation()}>
          <p className="text-base font-semibold">{v ? `Wavenum ${v} is available` : 'A new version of Wavenum is available'}</p>
          <p>You have version {__APP_VERSION__}.{!PAGE && ' Wavenum closes to install the update and opens again when it is done. Your open spectra are kept: choose Restore then.'}</p>
          {why && <p role="alert" className="text-rose-600 dark:text-rose-400">{why}</p>}
          <div className="flex flex-wrap gap-2" aria-live="polite">
            <button autoFocus className="btn btn-primary" disabled={busy} onClick={install}>{busy ? 'Downloading…' : PAGE || 'Download and install'}</button>
            <a className="btn" href="https://github.com/kishangeo/Wavenum/releases/latest" target="_blank" rel="noopener noreferrer">What’s new</a>
            <button className="btn" disabled={busy} onClick={later}>Later</button>
          </div>
        </div>
      </div>, document.body)}
  </>)
}

/** In-app user manual (public/manual.html). Save as PDF uses the print dialog of the browser / webview. */
function Help({ version, onClose }: { version: string; onClose: () => void }) {
  const src = `${import.meta.env.BASE_URL}manual.html?v=${encodeURIComponent(version)}`
  let frame: HTMLIFrameElement | null = null
  useEffect(() => {
    const k = (e: KeyboardEvent) => e.key === 'Escape' && onClose()
    addEventListener('keydown', k)
    return () => removeEventListener('keydown', k)
  }, [onClose])
  return (
    <div className="fixed inset-0 z-50 flex items-center justify-center bg-black/30 p-4 backdrop-blur-sm overscroll-contain" onClick={onClose}>
      <div role="dialog" aria-modal="true" aria-label="User manual" className="flex h-full max-h-[95vh] w-full max-w-5xl flex-col overflow-hidden rounded-2xl bg-white shadow-2xl dark:bg-slate-900" onClick={e => e.stopPropagation()}>
        <div className="flex items-center gap-2 border-b border-slate-200 px-3 py-2 dark:border-slate-800">
          <span className="flex-1 text-sm font-semibold">Wavenum user manual · v{version}</span>
          <button className="btn btn-primary" onClick={() => frame?.contentWindow?.print()}>Save as PDF / print</button>
          <a className="btn" href={src} target="_blank" rel="noopener noreferrer">Open in new tab</a>
          <a className="hidden text-xs text-slate-500 underline sm:inline" href={`${import.meta.env.BASE_URL}privacy.html`} target="_blank" rel="noopener noreferrer">Privacy</a>
          <button className="btn" aria-label="Close" onClick={onClose}><XIcon /></button>
        </div>
        <iframe ref={el => { frame = el }} src={src} title="Wavenum user manual" className="min-h-0 flex-1 bg-white" />
      </div>
    </div>
  )
}

