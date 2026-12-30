// Wavenum state + API client. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import { create } from 'zustand'
import exampleList from '../../samples/examples/examples.json'
import type { SiteFit } from './moss'

export type Technique = 'raman' | 'xrd' | 'ftir' | 'vnir' | 'moss'

// Single place that defines what switching technique changes.
// dec: decimals of a band position; dist: default minimum distance between peaks
export const TECH: Record<Technique, { label: string; x: string; y: string; reversed: boolean; tol: number; unit: string; dec: number; dist: number }> = {
  raman: { label: 'Raman', x: 'Raman shift (cm⁻¹)', y: 'Intensity (a.u.)', reversed: false, tol: 8, unit: 'cm⁻¹', dec: 0, dist: 10 },
  xrd: { label: 'XRD', x: '2θ (°)', y: 'Intensity (counts)', reversed: false, tol: 0.2, unit: '°', dec: 2, dist: 0.3 },
  ftir: { label: 'FTIR', x: 'Wavenumber (cm⁻¹)', y: 'Absorbance', reversed: true, tol: 8, unit: 'cm⁻¹', dec: 0, dist: 10 },
  // visible to shortwave-infrared reflectance, as measured by planetary missions and field spectrometers
  vnir: { label: 'VNIR', x: 'Wavelength (µm)', y: 'Reflectance', reversed: false, tol: 0.02, unit: 'µm', dec: 2, dist: 0.03 },
  moss: { label: 'Mössbauer', x: 'Velocity (mm/s)', y: 'Counts', reversed: false, tol: 0.1, unit: 'mm/s', dec: 2, dist: 0.2 },
}

export type StepType = 'crop' | 'despike' | 'baseline' | 'smooth' | 'normalize' | 'derivative' | 'convert' | 'resample' | 'shift' | 'continuum'
export type Step = { id: string; type: StepType; enabled: boolean; params: Record<string, any> }
export type Peak = { x: number; y: number; fwhm?: number }
/** err: standard errors; null where the fit stopped at a limit, absent in Moessbauer fits and older sessions. */
export type FitRow = { center: number; height: number; fwhm: number; area: number; r2: number; err?: Record<'center' | 'height' | 'fwhm' | 'area', number | null> }
export type Fit = { x: number[]; fit: number[]; residual: number[]; components: number[][]; table: FitRow[]; r2: number; profile: string; names?: string[]; moss?: { sites: SiteFit[]; chi2: number } }
export type Proc = { x: number[]; y: number[]; baseline?: { x: number[]; y: number[]; input: number[] } }
// X-ray tubes: name, K-alpha weighted average (the XRD library is computed for Cu K-alpha 1.54184 A; used for
// matching) and K-alpha-1 (used for the d-spacings of the peak table)
export const TUBES: [string, number, number][] = [['Cu Kα', 1.54184, 1.5406], ['Cu Kα1', 1.5406, 1.5406], ['Co Kα', 1.79026, 1.78901],
  ['Mo Kα', 0.71073, 0.70932], ['Fe Kα', 1.93736, 1.93604], ['Cr Kα', 2.29100, 2.28976], ['Ag Kα', 0.56087, 0.55941]]
/** The tube of a wavelength; any other wavelength (synchrotron) is one line. */
export const tubeOf = (wl: number): [string, number, number] => TUBES.find(t => t[1] === wl) ?? ['', wl, wl]
/** K-alpha 1 as noted in a file -> the wavelength used here (the average of a known tube). */
export const fromKa1 = (w: number) => TUBES.find(t => Math.abs(t[2] - w) < 0.0015 || Math.abs(t[1] - w) < 0.0015)?.[1] ?? w
/** A pattern calculated for Cu K-alpha (library, CIF) as it looks with another wavelength; NaN where it has no lines. */
export const forTube = (x: number[], wl: number) => wl === TUBES[0][1] ? x : x.map(v => 360 / Math.PI * Math.asin(Math.sin(v * Math.PI / 360) * wl / TUBES[0][1]))

export type Spectrum = {
  id: string; name: string; color: string; visible: boolean; technique: Technique
  x: number[]; y: number[]; pipeline: Step[]; proc?: Proc; peaks: Peak[]; fit?: Fit
  wl?: number  // X-ray wavelength noted in its file; without one, that of the workspace counts
}
export type Match = {
  name: string; key: string; formula: string; system: string; info: string; library: string
  score: number; cosine: number; pearson: number; peak: number
  pairs: [number, number][]; ref_peaks: [number, number][]; ref: { x: number[]; y: number[] }
  shift?: number // cm-1 by which the bands of the sample lie above those of the reference
  texture?: number // XRD: layer lines of the reference raised this many times for grains lying flat
  outside?: number // part of the sample's signal beyond the ends of the reference, which was not compared
}
export type Combination = { score: number; r2: number; components: { name: string; fraction: number; weight?: number; alternatives?: string[]; shift?: number; y?: number[] }[] }
export type Mixture = Combination & { single_r2: number; gain: number; likely: boolean; others: Combination[]; x?: number[] } // x and the components' y: the fit, 1 at the top of the sum

// RRUFF glues the species suffix onto the name ("AllaniteCe"): show it the IMA way, "Allanite-(Ce)".
const EL = 'He|Li|Be|Ne|Na|Mg|Al|Si|Cl|Ar|Ca|Sc|Ti|Cr|Mn|Fe|Co|Ni|Cu|Zn|Ga|Ge|As|Se|Br|Kr|Rb|Sr|Zr|Nb|Mo|Tc|Ru|Rh|Pd|Ag|Cd|In|Sn|Sb|Te|Xe|Cs|Ba|La|Ce|Pr|Nd|Pm|Sm|Eu|Gd|Tb|Dy|Ho|Er|Tm|Yb|Lu|Hf|Ta|Re|Os|Ir|Pt|Au|Hg|Tl|Pb|Bi|Po|At|Rn|Fr|Ra|Ac|Th|Pa|OH|H|B|C|N|O|F|P|S|K|V|Y|I|W|U'
export const isElement = (s: string) => new RegExp(`^(?:${EL})$`).test(s)
const SUFFIX = new RegExp(`^([A-Z][a-z]{3,})((?:${EL})+)$`)
// a clickable row that the keyboard can reach too (Tab, then Enter or Space)
export const pressable = (fn: () => void) => ({
  role: 'button', tabIndex: 0, onClick: fn,
  onKeyDown: (e: { key: string; target: unknown; currentTarget: unknown; preventDefault: () => void }) => {
    if (e.target === e.currentTarget && (e.key === 'Enter' || e.key === ' ')) { e.preventDefault(); fn() }
  },
})
export const mineralName = (n: string) => n.replace(SUFFIX, (m, base, sfx) => (/^[IVX]+$/.test(sfx) ? m : `${base}-(${sfx})`))
export const niceNames = <T extends { name: string }>(v: T[]) => v.map(m => ({ ...m, name: mineralName(m.name) }))
export type Lib = { id: string; title: string; technique: Technique; kind: string; citation: string; n: number }
export type Fig = { font: string; size: number; xLabel: string; yLabel: string; ticks: 'outside' | 'inside'; legend: boolean; widthMm: number; heightMm: number; dpi: number; format: import('./exporter').ExportFormat }
export type Tab = 'pre' | 'peaks' | 'id' | 'pca' | 'map' | 'dig'

const COLORS = ['#007aff', '#ff3b30', '#34c759', '#ff9500', '#af52de', '#30b0c7', '#ff2d55', '#5856d6', '#a2845e', '#8e8e93']
const uid = () => Math.random().toString(36).slice(2, 9)

export const STEP_LABEL: Record<StepType, string> = {
  crop: 'Crop range', despike: 'Cosmic-ray despike', baseline: 'Baseline correction', smooth: 'Smoothing', normalize: 'Normalization',
  derivative: 'Derivative', convert: 'Unit conversion', resample: 'Resample / interpolate', shift: 'X calibration shift', continuum: 'Continuum removal',
}

// [min, max] without spreading (Math.min(...a) overflows the stack on long arrays)
export function extent(a: number[]): [number, number] {
  let lo = Infinity, hi = -Infinity
  for (const v of a) { if (v < lo) lo = v; if (v > hi) hi = v }
  return [lo, hi]
}

export function newStep(type: StepType, x: number[], enabled = true): Step {
  const [lo, hi] = extent(x)
  const params: Record<StepType, Record<string, any>> = {
    crop: { min: Math.floor(lo), max: Math.ceil(hi) }, despike: { threshold: 7, width: 3 },
    baseline: { method: 'als', lam: 6, p: 0.01, order: 3 }, smooth: { method: 'savgol', window: 9, order: 3 },
    normalize: { method: 'minmax' }, derivative: { order: 1, window: 11, poly: 3 },
    convert: { mode: 't2a', laser: 532 }, resample: { step: hi - lo < 20 ? 0.01 : 1 }, shift: { dx: 0 }, continuum: { as: 'depth' },
  }
  return { id: uid(), type, enabled, params: params[type] }
}

/** Steps from a file: unknown ones are refused (null), settings the file lacks get their defaults. */
export const readSteps = (steps: any, x: number[]): Step[] | null =>
  Array.isArray(steps) && steps.every(s => s?.type in STEP_LABEL && s.params && typeof s.params === 'object')
    ? steps.map(s => { const d = newStep(s.type, x, s.enabled !== false); return { ...d, params: { ...d.params, ...s.params } } }) : null

export const defaultPipeline = (x: number[], technique?: Technique): Step[] =>
  ((technique === 'moss' ? ['crop', 'smooth', 'normalize'] : technique === 'vnir' ? ['crop', 'despike', 'smooth', 'continuum', 'normalize'] : ['crop', 'despike', 'baseline', 'smooth', 'normalize']) as StepType[]).map(t => newStep(t, x, false))

// In the desktop app (Tauri) requests go to Rust commands; in the browser to the Python server.
export const inTauri = typeof window !== 'undefined' && '__TAURI_INTERNALS__' in window
const WEB = 'https://wavenum.vercel.app/app' // relative links (the manual) open from the web app in the desktop app

// Desktop app: the webview cannot open new tabs, so links leaving the app go to the system browser.
if (inTauri) document.addEventListener('click', e => {
  const a = (e.target as Element | null)?.closest?.('a[href]') as HTMLAnchorElement | null
  if (!a || a.hasAttribute('download') || (a.target !== '_blank' && a.origin === location.origin)) return
  e.preventDefault()
  const url = a.origin === location.origin ? WEB + a.pathname + a.search : a.href
  import('@tauri-apps/api/core').then(({ invoke }) => invoke('open_url', { url })).catch(err => useStore.getState().fail(err))
})
const COMMANDS: Record<string, string> = {
  '/process': 'process', '/peaks/find': 'peaks_find', '/peaks/fit': 'peaks_fit', '/peaks/mc': 'peaks_mc', '/libraries': 'libraries',
  '/libraries/search': 'libraries_search', '/libraries/entry': 'libraries_entry', '/libraries/import': 'libraries_import',
  '/match': 'match_spectrum', '/pca': 'pca', '/examples': 'examples', '/config': 'config', '/stats': 'stats', '/libraries/build': 'libraries_build', '/libraries/build/status': 'libraries_build_status',
}

async function viaTauri<T>(path: string, body?: unknown): Promise<T> {
  const { invoke } = await import('@tauri-apps/api/core')
  const [route, query] = path.split('?')
  try {
    if (route === '/parse') {
      const f = (body as FormData).get('file') as File
      return await invoke<T>('parse', new Uint8Array(await f.arrayBuffer()), { headers: { 'x-name': encodeURIComponent(f.name) } })
    }
    const cmd = COMMANDS[route]
    if (!cmd) throw new Error(`Not available in the desktop app: ${route}`)
    let req: any = body
    if (query) {
      req = Object.fromEntries(new URLSearchParams(query))
      if ('k' in req) req.k = Number(req.k)
    }
    return await invoke<T>(cmd, req === undefined ? {} : { req })
  } catch (e) {
    throw e instanceof Error ? e : new Error(String(e))
  }
}

/** Server capabilities: a hosted deployment is read-only (no library build or folder import). */
export type AppConfig = { read_only: boolean; desktop: boolean }
let configPromise: Promise<AppConfig> | null = null
export const appConfig = () => (configPromise ??= api<AppConfig>('/config').catch(() => ({ read_only: false, desktop: false })))

export type Example = { file: string; technique: Technique; title: string; learn: string; digitizer?: boolean; map?: boolean }
// the example list is built into the app, so the menu is there at once (no server round trip at start-up)
export const EXAMPLES = exampleList as Example[]

/** One bundled example as a File, from the Python server or the desktop app's resources. */
export async function exampleFile(name: string): Promise<File> {
  if (inTauri) {
    const { invoke } = await import('@tauri-apps/api/core')
    const buf = await invoke<ArrayBuffer>('example_file', { req: { name } })
    return new File([buf], name)
  }
  // served as static files: from the CDN on the website, by the local server otherwise
  const r = await fetch(`${import.meta.env.BASE_URL}examples/${encodeURIComponent(name)}`).catch(() => { throw new Error(OFFLINE) })
  if (!r.ok) throw new Error(`Could not load example ${name}`)
  return new File([await r.blob()], name)
}

/** Renishaw .wdf map -> binary map (u32 header length, JSON header, float32 spectra), from either backend. */
// the host refuses request bodies above about 4.5 MB
export const WEB_LIMIT_MB = 4.5
const OFFLINE = 'Cannot reach the Wavenum server. Check your internet connection and try again.'
// the server's message if it sent one; the host's own errors come bare, so say what happened and what to do
async function httpError(r: Response) {
  const detail = (await r.json().catch(() => null))?.detail
  if (typeof detail === 'string') return new Error(detail)
  if (Array.isArray(detail)) return new Error(`The server could not read the request: ${detail[0]?.msg ?? 'invalid data'}`)
  if (r.status === 413) return new Error(`Too large for the website (the limit per request is ${WEB_LIMIT_MB} MB). The Windows app has no limit.`)
  if (r.status >= 502 && r.status <= 504) return new Error('The server took too long or is busy. Try again in a moment; the Windows app runs without a server.')
  return new Error(`Server error ${r.status} ${r.statusText}`)
}

export async function mapBinary(f: File): Promise<ArrayBuffer> {
  if (inTauri) {
    const { invoke } = await import('@tauri-apps/api/core')
    return invoke<ArrayBuffer>('map_wdf', new Uint8Array(await f.arrayBuffer()), { headers: { 'x-name': encodeURIComponent(f.name) } })
  }
  const fd = new FormData()
  fd.append('file', f)
  if (f.size > WEB_LIMIT_MB * 1e6) throw new Error(`${(f.size / 1e6).toFixed(1)} MB is more than the website accepts (${WEB_LIMIT_MB} MB). Export the map as text, or use the Windows app, which has no limit.`)
  const r = await fetch('/api/map/wdf', { method: 'POST', body: fd }).catch(() => { throw new Error(OFFLINE) })
  if (!r.ok) throw await httpError(r)
  return r.arrayBuffer()
}


export async function api<T = any>(path: string, body?: unknown): Promise<T> {
  if (inTauri) return viaTauri<T>(path, body)
  const init: RequestInit = body === undefined ? {} : body instanceof FormData
    ? { method: 'POST', body }
    : { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) }
  const r = await fetch('/api' + path, init).catch(() => { throw new Error(OFFLINE) })
  if (!r.ok) throw await httpError(r)
  return r.json()
}

type State = {
  technique: Technique; dark: boolean; tab: Tab; mapExample?: string
  saved?: Saved | null  // autosaved session offered for restore at start-up
  spectra: Spectrum[]; activeId: string | null
  plotMode: 'overlay' | 'stacked'; showBaseline: boolean; peakEdit: boolean
  sample?: { x: number[]; y: number[] }  // what was compared (background removed, band depths), for the mirror plot
  matches: Match[]; mixture: Mixture | null; selMatch: number | null // -1: the fit of the mixture
  matchOf?: { id: string; proc?: Proc; ran?: string; wl?: number }  // the spectrum (its processing, search settings and wavelength) the matches belong to
  results: Partial<Record<Technique, Pick<State, 'activeId' | 'sample' | 'matches' | 'mixture' | 'selMatch' | 'matchOf'>>>  // of the other techniques, shown again on return
  working: number  // spectra being processed now
  wl: number  // X-ray wavelength for patterns that do not have their own (a TUBES weighted average, or any other)
  fig: Fig; hiddenCurves: string[]; history: { id: string; pipeline: Step[]; batch?: number }[]; error: string | null; ok?: boolean  // the message shown; ok = it reports a success
  help: boolean
  set: (p: Partial<State>) => void
  setTechnique: (t: Technique) => void
  addSpectrum: (name: string, x: number[], y: number[], technique?: Technique, wl?: number) => void
  patch: (id: string, p: Partial<Spectrum>) => void
  remove: (id: string) => void
  replaced?: { spectra: Spectrum[]; technique: Technique; activeId: string | null; fig: Fig; wl: number; why: string } | null  // what was open before a session file or Remove all replaced it, for Undo
  removed?: { s: Spectrum; i: number; active: boolean; steps: number } | null  // the last removed spectrum, kept briefly for Undo
  removeAll: () => void  // of the current technique
  restore: () => void
  setPipeline: (id: string, pipeline: Step[], batch?: number) => void
  undo: () => void
  applyToAll: () => void
  loadSession: (o: any) => void
  fail: (e: unknown) => void
  done: (msg: string) => void
}

// theme: the user's last choice, else the system setting (a preference only, no data)
const count = (n: number) => `${n} ${n === 1 ? 'spectrum' : 'spectra'}`
const savedDark = () => {
  try { const t = localStorage.getItem('wavenum-theme'); if (t) return t === 'dark' } catch { /* storage blocked */ }
  return !matchMedia?.('(prefers-color-scheme: light)').matches
}
const timers: Record<string, ReturnType<typeof setTimeout>> = {}
// what a pipeline does to the x axis: its offset, and any change of unit
const axisOf = (p: Step[]) => ({
  dx: p.reduce((s, q) => s + (q.enabled && q.type === 'shift' ? +q.params.dx || 0 : 0), 0),
  unit: JSON.stringify(p.filter(q => q.enabled && q.type === 'convert' && q.params.mode.startsWith('nm')).map(q => [q.params.mode, q.params.laser])),
})
/** Marked peaks after the processing changed: positions follow an x offset, heights are read from the new
 *  curve, widths (measured on the old one) go; a new x unit, or a crop, removes what no longer applies. */
function movedPeaks(peaks: Peak[], was: Step[], now: Step[], proc: Proc): Peak[] {
  const a = axisOf(was), b = axisOf(now)
  if (!peaks.length || a.unit !== b.unit) return []
  const x = peaks.map(p => p.x + b.dx - a.dx), y = interp(proc.x, proc.y, x)
  return x.map((v, i) => ({ x: v, y: y[i] })).filter(p => Number.isFinite(p.y))
}
let lastPush = 0
const processed = new Map<string, Step[]>()  // the pipeline each spectrum's processed data came from

export const useStore = create<State>((set, get) => {
  // Debounced so slider drags give a live preview without flooding the backend.
  // keepFit: a reopened session comes with fits that belong to this same processing
  const reprocess = (id: string, keepFit = false) => {
    clearTimeout(timers[id])
    timers[id] = setTimeout(async () => {
      const s = get().spectra.find(s => s.id === id)
      if (!s) return
      set(st => ({ working: st.working + 1 }))
      try {
        const proc = await api<Proc>('/process', { x: s.x, y: s.y, steps: s.pipeline })
        // a newer change is already being processed: its result counts, not this one
        if (get().spectra.find(x => x.id === id)?.pipeline !== s.pipeline) return
        const was = processed.get(id)
        processed.set(id, s.pipeline)
        const cur = get().spectra.find(x => x.id === id)!
        get().patch(id, keepFit ? { proc } : { proc, fit: undefined, peaks: was ? movedPeaks(cur.peaks, was, s.pipeline, proc) : cur.peaks })
      } catch (e) { get().fail(e) } finally { set(st => ({ working: st.working - 1 })) }
    }, 60)
  }
  return {
    technique: 'raman', dark: savedDark(), tab: 'pre', spectra: [], activeId: null,
    plotMode: 'overlay', showBaseline: false, peakEdit: false,
    matches: [], mixture: null, selMatch: null, results: {}, working: 0,
    fig: { font: 'Arial', size: 10, xLabel: '', yLabel: '', ticks: 'outside', legend: true, widthMm: 180, heightMm: 110, dpi: 600, format: 'png' },
    hiddenCurves: [], wl: TUBES[0][1],
    history: [], error: null, help: false,
    set: p => set(p),
    setTechnique: technique => set(st => {
      if (technique === st.technique) return {}
      const { activeId, sample, matches, mixture, selMatch, matchOf } = st, back = st.results[technique], has = (id?: string | null) => st.spectra.some(s => s.id === id && s.technique === technique)
      return {
        technique, results: { ...st.results, [st.technique]: { activeId, sample, matches, mixture, selMatch, matchOf } },
        ...(back && has(back.matchOf?.id) ? back : { matches: [], mixture: null, selMatch: null }),
        activeId: has(back?.activeId) ? back!.activeId : st.spectra.find(s => s.technique === technique)?.id ?? null,
      }
    }),
    addSpectrum: (name, x, y, technique, wl) => {
      const t = technique ?? get().technique
      if (t === 'vnir') {
        // fill values of deleted channels (-1.23e34, -999, 65535) and nanometres
        y = y.map(v => (v > -1 && v < 65535 ? v : NaN))
        if (extent(x.filter(Number.isFinite))[1] > 100) x = x.map(v => v / 1000)
      }
      // tables with columns of different lengths carry empty cells (null): keep the points where both are numbers
      if (x.some(v => !Number.isFinite(v)) || y.some(v => !Number.isFinite(v))) {
        const k = x.map((v, i) => Number.isFinite(v) && Number.isFinite(y[i]))
        x = x.filter((_, i) => k[i]); y = y.filter((_, i) => k[i])
      }
      if (x.length < 2) return get().fail(`“${name}” needs at least 2 points with both an x and a y value`)
      const id = uid()
      // the first colour no spectrum of this technique has yet; all taken: go round
      const same = get().spectra.filter(s => s.technique === t)
      const color = COLORS.find(c => !same.some(s => s.color === c)) ?? COLORS[same.length % COLORS.length]
      const names = new Set(get().spectra.map(s => s.name))
      for (let k = 2; names.has(name); k++) if (!names.has(`${name} (${k})`)) name = `${name} (${k})`
      set(st => ({
        spectra: [...st.spectra, { id, name, color, visible: true, technique: t, x, y, pipeline: defaultPipeline(x, t), peaks: [], ...(t === 'xrd' && wl ? { wl } : {}) }],
        activeId: id,
      }))
      reprocess(id)
    },
    patch: (id, p) => set(st => ({ spectra: st.spectra.map(s => (s.id === id ? { ...s, ...p } : s)) })),
    remove: id => set(st => {
      const i = st.spectra.findIndex(s => s.id === id)
      if (i < 0) return {}
      const spectra = st.spectra.filter(s => s.id !== id)
      return { spectra, replaced: null, removed: { s: st.spectra[i], i, active: st.activeId === id, steps: st.history.length },
        activeId: st.activeId === id ? spectra.find(s => s.technique === st.technique)?.id ?? null : st.activeId }
    }),
    removeAll: () => set(st => ({
      spectra: st.spectra.filter(s => s.technique !== st.technique), activeId: null, history: [], removed: null, matches: [], mixture: null, selMatch: null,
      replaced: { spectra: st.spectra, technique: st.technique, activeId: st.activeId, fig: st.fig, wl: st.wl, why: `Removed ${count(st.spectra.filter(s => s.technique === st.technique).length)}` },
    })),
    restore: () => set(st => {
      if (st.replaced) return { spectra: st.replaced.spectra, technique: st.replaced.technique, activeId: st.replaced.activeId, fig: st.replaced.fig, wl: st.replaced.wl, replaced: null, removed: null, history: [], matches: [], mixture: null, selMatch: null }
      const r = st.removed
      if (!r) return {}
      const spectra = [...st.spectra]
      spectra.splice(Math.min(r.i, spectra.length), 0, r.s)
      return { spectra, removed: null, activeId: r.active || !st.activeId ? r.s.id : st.activeId }
    }),
    setPipeline: (id, pipeline, batch) => {
      const old = get().spectra.find(s => s.id === id)
      if (!old) return
      // one undo entry per gesture: slider drags arrive as a burst of updates
      const now = Date.now()
      const h = get().history
      if (now - lastPush > 400 || h[h.length - 1]?.id !== id) set({ history: [...h.slice(-999), { id, pipeline: old.pipeline, batch }] })
      lastPush = now
      get().patch(id, { pipeline })
      reprocess(id)
    },
    undo: () => {
      // steps of spectra that have since been removed are skipped, so one click always undoes something
      const h = get().history.filter(x => get().spectra.some(s => s.id === x.id))
      const last = h[h.length - 1]
      if (!last) return set({ history: [] })
      const s = get().spectra.find(x => x.id === last.id)!
      const back = last.batch ? h.filter(x => x.batch === last.batch) : [last] // a batch is undone as one step
      // show the spectrum that changes
      set({ history: h.slice(0, -back.length), ...(s.technique === get().technique && !last.batch ? { activeId: s.id } : {}) })
      for (const x of back) { get().patch(x.id, { pipeline: x.pipeline }); reprocess(x.id) }
    },
    applyToAll: () => {
      const a = get().spectra.find(s => s.id === get().activeId)
      if (!a) return
      const batch = Date.now()
      for (const s of get().spectra) {
        if (s.id === a.id || s.technique !== a.technique) continue
        lastPush = 0
        get().setPipeline(s.id, a.pipeline.map(st => ({ ...st, id: uid(), params: { ...st.params } })), batch)
      }
    },
    loadSession: o => {
      if (o?.app !== 'Wavenum' || !Array.isArray(o.spectra)) throw new Error('Not a Wavenum session file')
      // check everything before touching what is open: a damaged file must not replace it
      const okWl = (w: any) => Number.isFinite(w) && w >= 0.1 && w <= 3
      const nums = (a: any) => Array.isArray(a) && a.length > 1 && a.every(Number.isFinite)
      const spectra: Spectrum[] = o.spectra.map((s: any, i: number) => {
        if (!nums(s?.x) || !nums(s.y) || s.x.length !== s.y.length) throw new Error(`The session file is damaged (spectrum ${i + 1} has no usable data); nothing was changed`)
        const fit = Array.isArray(s.fit?.table) && Array.isArray(s.fit.components) && nums(s.fit.x) ? { ...s.fit, moss: Array.isArray(s.fit.moss?.sites) ? s.fit.moss : undefined } : undefined
        return { ...s, id: uid(), name: String(s.name ?? `Spectrum ${i + 1}`), color: s.color ?? COLORS[i % COLORS.length], visible: s.visible !== false,
          technique: s.technique in TECH ? s.technique : 'raman', pipeline: readSteps(s.pipeline, s.x) ?? defaultPipeline(s.x, s.technique),
          peaks: Array.isArray(s.peaks) ? s.peaks : [], proc: undefined, fit, wl: okWl(s.wl) ? s.wl : undefined }
      })
      const before = get()
      const replaced = before.spectra.length ? { spectra: before.spectra, technique: before.technique, activeId: before.activeId, fig: before.fig, wl: before.wl, why: `The session replaced ${count(before.spectra.length)}` } : null
      const technique: Technique = o.technique in TECH ? o.technique : 'raman'
      set({ spectra, technique, wl: okWl(o.wl) ? o.wl : get().wl, fig: { ...get().fig, ...Object.fromEntries(Object.entries(o.fig ?? {}).filter(([k]) => k in get().fig)) }, history: [], removed: null, replaced, matches: [], mixture: null, selMatch: null,
        activeId: spectra.find(s => s.technique === technique)?.id ?? null })
      spectra.forEach(s => reprocess(s.id, true))
    },
    done: msg => set({ error: msg, ok: true }),
    fail: e => set({ ok: false, error: e instanceof Error ? e.message : String(e) }),
  }
})

/** Wavelength of a pattern, and setting it: for this pattern when it has its own, else for all that have none. */
export const useWl = () => {
  const st = useStore(), a = useActive()
  return [a?.wl ?? st.wl, (wl: number) => a?.wl ? st.patch(a.id, { wl }) : st.set({ wl })] as const
}
export const useActive = () => useStore(s => s.spectra.find(x => x.id === s.activeId && x.technique === s.technique))
// What analysis (peaks, fitting, matching) operates on: the processed data once available.
export const dataOf = (s: Spectrum) => s.proc ?? { x: s.x, y: s.y }
/** Is the spectrum still processed as it was when `s` was read? A reply computed from older data must not be used. */
export const sameProc = (s: Spectrum) => { const now = useStore.getState().spectra.find(x => x.id === s.id); return !!now && now.proc === s.proc && now.pipeline === s.pipeline }

// Linear interpolation of (x, y) at xi; x ascending. Outside the range -> NaN.
export function interp(x: number[], y: number[], xi: number[]): number[] {
  let j = 0
  return xi.map(v => {
    if (v < x[0] || v > x[x.length - 1]) return NaN
    while (j < x.length - 2 && x[j + 1] < v) j++
    const t = (v - x[j]) / (x[j + 1] - x[j] || 1)
    return y[j] + t * (y[j + 1] - y[j])
  })
}

/** Is a continuum-removal step on? Its band depths point up; the ratio and plain reflectance have bands pointing down. */
export const continuumOf = (s: Spectrum) => s.pipeline.filter(p => p.enabled && p.type === 'continuum').pop()?.params.as as 'depth' | 'ratio' | undefined
/** Reflectance before the continuum was removed (and before normalization), for band parameters and library search. */
export async function reflectanceOf(s: Spectrum) {
  const steps = s.pipeline.filter(p => !['continuum', 'normalize', 'baseline', 'derivative'].includes(p.type))
  return api<Proc>('/process', { x: s.x, y: s.y, steps })
}

/** FTIR data that look like transmittance: bands point down from a flat top. Libraries and Beer-Lambert need absorbance. */
export function looksTransmittance(s: Spectrum) {
  if (s.technique !== 'ftir' || s.pipeline.some(p => p.enabled && (p.type === 'convert' || p.type === 'derivative'))) return false
  const v = [...s.y].sort((a, b) => a - b), q = (f: number) => v[Math.floor(f * (v.length - 1))]
  return q(0.5) - q(0.02) > 2 * (q(0.98) - q(0.5))
}
/** Is the processed spectrum shown as transmittance? */
export const asTransmittance = (s: Spectrum) => looksTransmittance(s) || s.pipeline.filter(p => p.enabled && p.type === 'convert').pop()?.params.mode === 'a2t'

/** The shortcut key as this computer's keyboard names it. */
export const MOD = typeof navigator !== 'undefined' && /Mac|iPhone|iPad/.test(navigator.platform) ? '⌘' : 'Ctrl+'

/** Is this a field with its own text editing (and undo)? Checkboxes, sliders and colour pickers are not, so shortcuts still work after using them. */
export const isTyping = (t: EventTarget | null) =>
  t instanceof Element && !!t.closest('textarea, [contenteditable="true"], input:not([type=checkbox], [type=radio], [type=range], [type=color], [type=file], [type=button])')

declare const __APP_VERSION__: string
/** First line of an exported CSV: which Wavenum version made it and from what. */
export const csvHead = (what: string) => `# Wavenum ${__APP_VERSION__}, ${what}`

/** A number for a data export: 10 significant digits, which drops float noise such as 0.30000000000000004. */
export const num = (v: number) => (Number.isFinite(v) ? String(+v.toPrecision(10)) : '')

/** A number typed in a text box: decimal commas and the typographic minus count too; NaN when empty or not a number. */
export const decimal = (s: string) => (s.trim() === '' ? NaN : +s.trim().replace(',', '.').replace('−', '-'))

/** Fit region from its two boxes (blank = open end). High to low, as FTIR axes run, is fine. */
export function fitRange([a, b]: [string, string]) {
  const [xmin, xmax] = [a, b].map((s, i) => {
    if (s.trim() === '') return null
    const v = decimal(s)
    if (!Number.isFinite(v)) throw new Error(`The fit region ${i ? 'max' : 'min'} “${s}” is not a number`)
    return v
  })
  return xmin !== null && xmax !== null && xmin > xmax ? { xmin: xmax, xmax: xmin } : { xmin, xmax }
}

export const parseJson = (text: string) => {
  try { return JSON.parse(text) } catch { throw new Error('The file is damaged or incomplete (not valid JSON)') }
}

/** Save session: every spectrum with its steps, peaks and the figure settings, as a dated .wavenum.json file. */
export const saveSessionFile = () => download(`wavenum_session_${new Date().toLocaleDateString('sv')}.wavenum.json`, JSON.stringify(sessionOf(useStore.getState())), 'application/json')

export function download(name: string, text: string, type = 'text/plain') {
  // CSV gets a UTF-8 byte-order mark so Excel shows cm⁻¹, °, Å and R² correctly; Wavenum's readers skip it
  saveBlob(name, new Blob([type === 'text/csv' ? '\ufeff' + text : text], { type }))
}

/** Desktop: Windows leaves the keyboard outside the page after a file dialog, so shortcuts would need a click first. */
export const refocus = () => { if (inTauri) import('@tauri-apps/api/webview').then(w => w.getCurrentWebview().setFocus()).catch(() => {}) }

/** Save a file: a browser download on the website, a Save As dialog in the desktop app (its webview has no downloads). */
export async function saveBlob(name: string, blob: Blob) {
  if (inTauri) {
    try {
      const { invoke } = await import('@tauri-apps/api/core')
      const path = await invoke<string>('save_file', new Uint8Array(await blob.arrayBuffer()), { headers: { 'x-name': encodeURIComponent(name) } })
      if (path) useStore.getState().done(`Saved to ${path}`)
    } catch (e) { useStore.getState().fail(e) } finally { refocus() }
    return
  }
  const a = document.createElement('a')
  a.href = URL.createObjectURL(blob)
  a.download = name
  a.click()
  setTimeout(() => URL.revokeObjectURL(a.href), 2000)
}

// Autosave: the open spectra are kept on this computer (the browser's own storage, never uploaded) so a
// reload or crash loses nothing. Restore or Discard is offered on the empty screen; removing every spectrum clears it.
const idb = <T,>(mode: IDBTransactionMode, fn: (s: IDBObjectStore) => IDBRequest) => new Promise<T>((ok, no) => {
  const r = indexedDB.open('wavenum', 1)
  r.onupgradeneeded = () => r.result.createObjectStore('kv')
  r.onerror = () => no(r.error)
  r.onsuccess = () => {
    const q = fn(r.result.transaction('kv', mode).objectStore('kv'))
    q.onsuccess = () => ok(q.result as T)
    q.onerror = () => no(q.error)
  }
})
export const sessionOf = (s: State) => ({
  app: 'Wavenum', version: 1, technique: s.technique, fig: s.fig, wl: s.wl,
  spectra: s.spectra.map(({ id, proc, ...rest }) => rest),
})
export type Saved = ReturnType<typeof sessionOf> & { saved: number }
// read once at start-up, before anything new is written
export const lastSession: Promise<Saved | null> = typeof indexedDB === 'undefined' ? Promise.resolve(null)
  : idb<Saved | undefined>('readonly', s => s.get('session')).then(v => (v?.spectra?.length ? v : null)).catch(() => null)
export const discardSession = () => { useStore.setState({ saved: null }); return idb('readwrite', s => s.delete('session')).catch(() => undefined) }
lastSession.then(saved => useStore.setState({ saved }))
let saveTimer: ReturnType<typeof setTimeout> | undefined
useStore.subscribe((s, prev) => {
  if (s.spectra === prev.spectra && s.fig === prev.fig && s.wl === prev.wl && s.technique === prev.technique) return
  clearTimeout(saveTimer)
  if (!s.spectra.length) { if (prev.spectra.length) discardSession(); return }
  saveTimer = setTimeout(() => {
    lastSession.then(() => idb('readwrite', st => st.put({ ...sessionOf(useStore.getState()), saved: Date.now() }, 'session'))).catch(() => undefined)
  }, 1000)
})
