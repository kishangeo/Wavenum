// Centre canvas: Plotly chart, view modes, curve selector, data and figure export. Author: Kishan Tiwari
import Plotly from 'plotly.js-cartesian-dist-min'
import { useEffect, useRef, useState, type RefObject } from 'react'
import FigureExport, { usePopover } from './FigureExport'
import { ChevronDown } from './icons'
import { MOD, STEP_LABEL, TECH, asTransmittance, continuumOf, dataOf, discardSession, download, extent, num, useStore, type Spectrum } from './store'

declare const __APP_VERSION__: string

type S = ReturnType<typeof useStore.getState>
/** The selected library match, if it belongs to the spectrum that is selected. */
const matchOf = (st: S) => (st.tab === 'id' && st.selMatch != null && st.matchOf?.id === st.activeId ? st.matches[st.selMatch] : null)
/** The fit of the mixture search, when that is chosen instead of a single match. */
const mixOf = (st: S) => (st.tab === 'id' && st.selMatch === -1 && st.matchOf?.id === st.activeId && st.mixture?.x ? st.mixture : null)
export type Curve = { key: string; label: string; color: string; shown: boolean; spectrumId?: string }

const SITE = ['#34c759', '#ff9500', '#af52de', '#ff3b30', '#30b0c7', '#a2845e', '#ff2d55', '#5856d6']  // Mössbauer sites
export const ptToPx = (pt: number) => (pt * 96) / 72 // Plotly sizes text in CSS pixels
/** Touch screens: no Plotly toolbar (pinch and drag zoom and pan, double-tap resets). */
export const touch = () => matchMedia("(pointer: coarse)").matches

/** Every curve the current view can draw, with whether it is shown. Spectra use their own visibility;
 *  derived curves (baseline, fit, …) use the hidden-curves list. */
export function curvesOf(st: S): Curve[] {
  const hidden = new Set(st.hiddenCurves)
  const active = st.spectra.find(s => s.id === st.activeId && s.technique === st.technique)
  const match = matchOf(st)
  const c = (key: string, label: string, color: string): Curve => ({ key, label, color, shown: !hidden.has(key) })
  if (match && active) {
    return [
      { key: `spec:${active.id}`, label: active.name, color: active.color, shown: true, spectrumId: active.id },
      c('ref', `${match.name} (reference)`, '#f59e0b'), c('guides', 'Matched-peak guide lines', '#94a3b8'),
    ]
  }
  const mix = mixOf(st)
  if (mix && active) {
    const site = SITE.filter(x => x !== active.color)
    return [
      { key: `spec:${active.id}`, label: active.name, color: active.color, shown: true, spectrumId: active.id },
      c('mixfit', 'Mixture fit (sum)', '#94a3b8'), ...mix.components.map((p, i) => c(`mix${i}`, `${p.name} (reference)`, site[i % site.length])),
    ]
  }
  const out: Curve[] = st.spectra.filter(s => s.technique === st.technique)
    .map(s => ({ key: `spec:${s.id}`, label: s.name, color: s.color, shown: s.visible, spectrumId: s.id }))
  if (active?.visible) {
    if (st.showBaseline && active.proc?.baseline) out.push(c('prebase', continuumOf(active) ? 'Before continuum removal' : 'Before baseline', '#94a3b8'), c('baseline', continuumOf(active) ? 'Continuum' : 'Baseline', '#f59e0b'))
    if (active.fit) out.push(c('fit', 'Fit (sum)', '#64748b'), c('comps', 'Fitted components', '#8b5cf6'), c('resid', 'Residual panel', '#ef4444'))
    if (active.peaks.length) out.push(c('peaks', 'Peak markers and labels', active.color))
  }
  return out
}

// Pure: state -> Plotly figure. `print` forces a white publication theme.
export function figure(st: S, print: boolean) {
  const tech = TECH[st.technique]
  const dark = st.dark && !print
  const fg = dark ? '#e5e5ea' : '#1d1d1f', grid = dark ? '#2c2c2e' : '#e5e5ea', bg = dark ? '#1c1c1e' : '#ffffff'
  const show = new Map(curvesOf(st).map(c => [c.key, c.shown]))
  const on = (k: string) => show.get(k) !== false
  const active = st.spectra.find(s => s.id === st.activeId && s.technique === st.technique)
  const match = matchOf(st), mix = mixOf(st), mirror = !!active && !!(match || mix)
  const data: any[] = [], shapes: any[] = [], annotations: any[] = []
  let residual = false
  const fontPx = ptToPx(st.fig.size)

  if (active && (match || mix)) {
    // Mirror plot: sample up, reference inverted, guide lines at matched peaks.
    const d = st.sample ? st.sample : dataOf(active)
    const [lo, top] = extent(d.y), r = top - lo || 1
    data.push({ x: d.x, y: d.y.map(v => (v - lo) / r), name: st.sample && ['raman', 'ftir', 'xrd'].includes(st.technique) ? `${active.name} (background removed)` : active.name, meta: `spec:${active.id}`, line: { color: active.color, width: 1.5 } })
    if (mix) {
      const site = SITE.filter(c => c !== active.color)
      if (on('mixfit')) data.push({ x: mix.x, y: mix.x!.map((_, k) => -mix.components.reduce((a, c) => a + (c.y?.[k] ?? 0), 0)), name: 'mixture fit', meta: 'mixfit', line: { color: fg, width: 1.5, dash: 'dot' } })
      mix.components.forEach((c, i) => on(`mix${i}`) && data.push({ x: mix.x, y: c.y!.map(v => -v), name: c.name, meta: `mix${i}`, line: { color: site[i % site.length], width: 1.5 } }))
    }
    if (match && on('ref')) data.push({ x: match.ref.x, y: match.ref.y.map(v => -v), name: `${match.name} (reference)`, meta: 'ref', line: { color: '#f59e0b', width: 1.5 } })
    if (match && on('guides'))
      for (const [sx, rx] of match.pairs)
        shapes.push({ type: 'line', x0: sx, x1: rx, y0: 1, y1: on('ref') ? -1 : 0, line: { color: dark ? '#64748b' : '#94a3b8', width: 1, dash: 'dot' } })
    shapes.push({ type: 'line', xref: 'paper', x0: 0, x1: 1, y0: 0, y1: 0, line: { color: fg, width: 1 } })
  } else {
    const vis = st.spectra.filter(s => s.visible && s.technique === st.technique)
    let offset = 0
    for (const s of vis) {
      const d = dataOf(s)
      const [lo, hi] = extent(d.y)
      const off = st.plotMode === 'stacked' ? offset - lo : 0
      offset += (hi - lo) * 1.08
      data.push({ x: d.x, y: off ? d.y.map(v => v + off) : d.y, name: s.name, meta: `spec:${s.id}`, line: { color: s.color, width: s.id === st.activeId ? 1.8 : 1.2 } })
      if (s.id !== st.activeId) continue
      if (st.showBaseline && s.proc?.baseline) {
        const b = s.proc.baseline
        if (on('prebase')) data.push({ x: b.x, y: b.input.map(v => v + off), name: continuumOf(s) ? 'before continuum removal' : 'before baseline', meta: 'prebase', line: { color: '#94a3b8', width: 1 } })
        if (on('baseline')) data.push({ x: b.x, y: b.y.map(v => v + off), name: continuumOf(s) ? 'continuum' : 'baseline', meta: 'baseline', line: { color: '#f59e0b', width: 1.5, dash: 'dash' } })
      }
      if (s.fit) {
        const site = SITE.filter(c => c !== s.color) // no site in the colour of the spectrum itself
        if (on('comps'))
          s.fit.components.forEach((c, i) => data.push({
            x: s.fit!.x, y: c.map(v => v + off), name: s.fit!.names?.[i] ?? `peak ${i + 1}`, meta: 'comps', showlegend: !!s.fit!.names,
            line: { width: s.fit!.names ? 1.5 : 1, color: s.fit!.names ? site[i % site.length] : '#8b5cf6' }, fill: i === 0 || s.fit!.names ? 'none' : 'tonexty', fillcolor: 'rgba(139,92,246,0.12)', hoverinfo: 'skip',
          }))
        if (on('fit')) data.push({ x: s.fit.x, y: s.fit.fit.map(v => v + off), name: `fit (R² ${s.fit.r2.toFixed(4)})`, meta: 'fit', line: { color: fg, width: 1.5, dash: 'dash' } })
        if (on('resid')) {
          data.push({ x: s.fit.x, y: s.fit.residual, name: 'residual', meta: 'resid', yaxis: 'y2', line: { color: '#ef4444', width: 1 } })
          residual = true
        }
      }
      if (s.peaks.length && on('peaks'))
        data.push({
          x: s.peaks.map(p => p.x), y: s.peaks.map(p => p.y + off), mode: 'markers+text', name: 'peaks', meta: 'peaks', showlegend: false,
          text: s.peaks.map(p => p.x.toFixed(tech.dec)), textposition: 'top center',
          textfont: { size: fontPx * 0.8, color: fg }, marker: { color: s.color, size: 7, symbol: 'triangle-down' }, cliponaxis: false,
        })
    }
  }

  if (!print) {
    // a legend wider than the plot is cut off: long names lose their middle on screen
    const most = Math.floor((Math.min(innerWidth, 560) - 60) / (fontPx * 0.53)), tail = Math.ceil(most * 0.6)
    for (const t of data) if (t.name?.length > most) t.name = `${t.name.slice(0, most - tail - 1)}…${t.name.slice(-tail)}`
  }

  const axis = {
    color: fg, gridcolor: grid, zeroline: false, showline: true, linecolor: fg, mirror: true, automargin: true,
    ticks: st.fig.ticks, tickcolor: fg, showspikes: !print, spikemode: 'across', spikethickness: 1, spikedash: 'dot', spikecolor: fg,
  }
  // uirevision keeps the user's zoom across redraws; it must change whenever the plotted data change,
  // otherwise Plotly keeps stale axis ranges (e.g. after switching normalization on).
  const sig = st.spectra.filter(s => s.technique === st.technique)
    .map(s => `${s.id}:${s.visible}:${JSON.stringify(s.pipeline.map(p => [p.enabled, p.params]))}:${s.peaks.length}:${s.fit?.r2 ?? ''}:${s.proc ? 1 : 0}`).join('|')
  const legendOn = st.fig.legend && data.some(t => t.showlegend !== false)
  const layout = {
    paper_bgcolor: bg, plot_bgcolor: bg, font: { family: st.fig.font, size: fontPx, color: fg },
    modebar: { orientation: 'v', bgcolor: 'rgba(0,0,0,0)', color: fg + '80', activecolor: '#0071e3' }, margin: { l: 70, r: print || touch() ? 20 : 48, t: legendOn ? 44 : touch() ? 20 : 36, b: 55 }, showlegend: legendOn,
    // above the plot area, so it never covers a peak
    legend: { orientation: 'h', x: 1, xanchor: 'right', y: 1.01, yanchor: 'bottom', bgcolor: 'rgba(0,0,0,0)' },
    hovermode: 'x', shapes, annotations,
    uirevision: `${st.technique}|${mirror ? 'mirror' : st.plotMode}|${st.showBaseline}|${st.hiddenCurves.join(',')}|${sig}`,
    // with a residual panel the x axis (ticks, title) sits under that panel, not between the two
    xaxis: { ...axis, title: { text: st.fig.xLabel || tech.x }, autorange: tech.reversed ? 'reversed' : true, anchor: residual ? 'y2' : 'y' },
    yaxis: { ...axis, title: { text: mirror ? (st.technique === 'vnir' ? 'Normalized band depth' : 'Normalized intensity') : st.fig.yLabel || (active && asTransmittance(active) ? 'Transmittance' : active && st.technique === 'vnir' && continuumOf(active) ? (continuumOf(active) === 'depth' ? 'Band depth' : 'Reflectance / continuum') : tech.y) }, domain: residual ? [0.24, 1] : [0, 1] },
    ...(residual ? { yaxis2: { ...axis, domain: [0, 0.18], title: { text: 'Resid.' }, showspikes: false } } : {}),
  }
  return { data, layout }
}

function toCsv(s: Spectrum, sep: string) {
  const d = dataOf(s)
  // '#' lines record what was done, for methods sections; Wavenum and most programs skip them when reading the file back
  const steps = s.pipeline.filter(p => p.enabled).map(p => `${STEP_LABEL[p.type]} (${Object.entries(p.params).map(([k, v]) => `${k} ${v}`).join(', ')})`)
  return [`# Wavenum ${__APP_VERSION__}, ${TECH[s.technique].label} spectrum ${s.name}`, `# processing: ${steps.join('; ') || 'none (raw data)'}`,
    'x' + sep + 'y', ...d.x.map((x, i) => num(x) + sep + num(d.y[i]))].join('\n')
}

/** Show or hide one curve; spectra use their visibility flag, derived curves the hidden list. */
export function toggleCurve(key: string) {
  const st = useStore.getState()
  if (key.startsWith('spec:')) {
    const s = st.spectra.find(x => x.id === key.slice(5))
    if (s) st.patch(s.id, { visible: !s.visible })
    return
  }
  const h = new Set(st.hiddenCurves)
  h.has(key) ? h.delete(key) : h.add(key)
  st.set({ hiddenCurves: [...h] })
}

function Curves() {
  const st = useStore()
  const { open, setOpen, box } = usePopover()
  const curves = curvesOf(st)
  if (!curves.length) return null
  return (
    <div className="relative" ref={box}>
      <button className="btn btn-plain" onClick={() => setOpen(o => !o)} title="Choose what is drawn (and exported)">
        Curves ({curves.filter(c => c.shown).length}/{curves.length}) <ChevronDown className="h-3 w-3" />
      </button>
      {open && (
        <div className="card absolute right-0 z-30 mt-1 max-h-96 w-72 max-xl:fixed max-xl:left-2 max-xl:right-auto max-xl:top-28 max-xl:w-[min(24rem,calc(100vw-1rem))] space-y-0.5 overflow-y-auto text-xs shadow-lg">
          <div className="mb-1 flex gap-1">
            <button className="btn flex-1" onClick={() => curves.filter(c => !c.shown).forEach(c => toggleCurve(c.key))}>Show all</button>
            <button className="btn flex-1" onClick={() => curves.filter(c => c.shown && !c.spectrumId).forEach(c => toggleCurve(c.key))}>Hide extras</button>
          </div>
          {curves.map(c => (
            <label key={c.key} className="flex cursor-pointer items-center gap-2 rounded px-1 py-0.5 hover:bg-slate-100 dark:hover:bg-slate-800">
              <input type="checkbox" checked={c.shown} onChange={() => toggleCurve(c.key)} />
              <span className="h-2.5 w-2.5 shrink-0 rounded-sm" style={{ background: c.color }} />
              <span className="truncate">{c.label}</span>
            </label>
          ))}
        </div>
      )}
    </div>
  )
}

/** A button for something that cannot be undone: the first click asks again (for 4 s), the second does it. */
export function ConfirmButton({ label, ask, onConfirm, skip = false }: { label: string; ask: string; onConfirm: () => void; skip?: boolean }) {
  const [sure, setSure] = useState(false)
  useEffect(() => { if (!sure) return; const t = setTimeout(() => setSure(false), 4000); return () => clearTimeout(t) }, [sure])
  return <button className={`btn ${sure ? '!text-rose-600' : ''}`} onClick={() => { if (sure || skip) { setSure(false); onConfirm() } else setSure(true) }}>{sure ? ask : label}</button>
}

// the autosaved session from last time: restore or discard (shown only while nothing is open)
export function RestoreOffer({ className = '' }: { className?: string }) {
  const st = useStore()
  const prev = st.saved
  if (!prev || st.spectra.length) return null
  return (
    <div className={`mt-3 flex flex-col items-center gap-1.5 rounded-xl border border-slate-200 p-3 text-center text-xs dark:border-slate-700 ${className}`}>
      <span>Your last session ({prev.spectra.length} {prev.spectra.length === 1 ? 'spectrum' : 'spectra'}, {new Date(prev.saved).toLocaleString(undefined, { dateStyle: 'medium', timeStyle: 'short' })}) is saved on this computer.</span>
      <span className="flex gap-1">
        <button className="btn btn-primary" onClick={() => { st.loadSession(prev); st.set({ saved: null }) }}>Restore it</button>
        <ConfirmButton label="Discard" ask="Delete it for good?" onConfirm={discardSession} />
      </span>
    </div>
  )
}

/** 'responsive' follows window resizes only; panels opening or closing change a plot's size without one. */
export function useFollowSize(ref: RefObject<HTMLDivElement>) {
  useEffect(() => {
    const el = ref.current!
    const ro = new ResizeObserver(() => { if (el.offsetWidth && (el as any)._fullLayout) Plotly.Plots.resize(el) })
    ro.observe(el)
    return () => ro.disconnect()
  }, [])
}

export default function Plot() {
  const ref = useRef<HTMLDivElement>(null)
  const st = useStore()
  const active = st.spectra.find(s => s.id === st.activeId && s.technique === st.technique)

  const lastTech = useRef(st.technique)
  useEffect(() => {
    const { data, layout } = figure(st, false)
    // Plotly keeps a stale axis range when autorange flips between 'reversed' and true,
    // so start from a clean plot whenever the technique changes.
    if (lastTech.current !== st.technique) Plotly.purge(ref.current!)
    lastTech.current = st.technique
    Plotly.react(ref.current!, data, layout, { responsive: true, displaylogo: false, scrollZoom: true, displayModeBar: !touch() })
  }, [st.spectra, st.activeId, st.technique, st.dark, st.plotMode, st.showBaseline, st.matches, st.matchOf, st.selMatch, st.tab, st.fig, st.hiddenCurves])
  useFollowSize(ref)

  useEffect(() => {
    const el = ref.current as any
    // Manual peak editing: click near a marker removes it, elsewhere adds one at the local maximum.
    const onClick = (ev: any) => {
      const s = useStore.getState()
      const a = s.spectra.find(x => x.id === s.activeId && x.technique === s.technique)
      if (!a || !s.peakEdit || s.tab !== 'peaks') return
      const cx = ev.points[0].x as number
      const d = dataOf(a)
      const span = Math.abs(d.x[d.x.length - 1] - d.x[0])
      const tol = span / 150
      const near = a.peaks.find(p => Math.abs(p.x - cx) <= tol)
      if (near) return s.patch(a.id, { peaks: a.peaks.filter(p => p !== near) })
      let best = -1
      d.x.forEach((x, i) => { if (Math.abs(x - cx) <= tol && (best < 0 || d.y[i] > d.y[best])) best = i })
      if (best >= 0) s.patch(a.id, { peaks: [...a.peaks, { x: d.x[best], y: d.y[best] }].sort((p, q) => p.x - q.x) })
    }
    // Legend clicks go through the curve selector, so the display, the selector and exports agree.
    const onLegend = (ev: any) => {
      const key = ev.data?.[ev.curveNumber]?.meta
      if (key) toggleCurve(key)
      return false
    }
    el.on?.('plotly_click', onClick)
    el.on?.('plotly_legendclick', onLegend)
    el.on?.('plotly_legenddoubleclick', () => false)
    return () => { el.removeAllListeners?.('plotly_click'); el.removeAllListeners?.('plotly_legendclick'); el.removeAllListeners?.('plotly_legenddoubleclick') }
  }, [st.technique])

  return (
    <div className="flex h-full min-w-0 flex-1 flex-col">
      <div className="flex flex-wrap items-center gap-1 border-b border-slate-200 px-2 py-1 dark:border-slate-800">
        <div className="flex gap-0.5 rounded-lg bg-slate-200/70 p-0.5 dark:bg-slate-800">
          {(['overlay', 'stacked'] as const).map(m => (
            <button key={m} aria-pressed={st.plotMode === m} className={`rounded-md px-3 py-0.5 text-xs font-medium transition-colors ${st.plotMode === m ? 'bg-white text-slate-900 shadow-sm shadow-black/10 dark:bg-slate-600 dark:text-white' : 'text-slate-600 hover:text-slate-900 dark:text-slate-300 dark:hover:text-white'}`} onClick={() => st.set({ plotMode: m })}>{m === 'overlay' ? 'Overlay' : 'Stacked'}</button>
          ))}
        </div>
        <label className="ml-2 flex items-center gap-1 text-xs" title={st.technique === 'vnir' ? 'Show the continuum' : 'Show the baseline that is subtracted'}><input type="checkbox" checked={st.showBaseline} onChange={e => st.set({ showBaseline: e.target.checked })} /> {st.technique === 'vnir' ? 'Continuum' : 'Baseline'}</label>
        <div className="flex-1" />
        <Curves />
        <button className="btn btn-plain" disabled={!active} onClick={() => active && download(`${active.name}_processed.csv`, toCsv(active, ','), 'text/csv')}>Data .csv</button>
        <button className="btn btn-plain" disabled={!active} onClick={() => active && download(`${active.name}_processed.txt`, toCsv(active, '\t'))}>Data .txt</button>
        <FigureExport figure={print => figure(useStore.getState(), print)} filename={active?.name ?? 'wavenum'} />
      </div>
      <div className="relative min-h-0 flex-1">
        <div ref={ref} className="absolute inset-0" />
        {st.working > 0 && <span role="status" className="late absolute left-2 top-1 rounded-full bg-slate-200 px-2 py-0.5 text-xs dark:bg-slate-700">Processing…</span>}
        {!st.spectra.some(s => s.technique === st.technique) && (
          <div className="absolute inset-0 flex flex-col items-center justify-center gap-2 bg-white p-6 text-center dark:bg-[#1c1c1e]">
            <svg aria-hidden="true" viewBox="0 0 24 24" className="size-10 text-slate-300 dark:text-slate-600" fill="none" stroke="currentColor" strokeWidth="1.5" strokeLinecap="round" strokeLinejoin="round"><path d="M3 17l4-6 3 4 4-10 3 8 4-3" /></svg>
            <p className="text-sm font-semibold">No {TECH[st.technique].label} spectra yet</p>
            <p className="max-w-xs text-xs text-slate-500">Drop files anywhere in this window, open one, or paste copied columns ({MOD}V). To try Wavenum first, pick a file under “Open an example file…”.</p>
            <label htmlFor="spectrum-file" className="btn btn-primary cursor-pointer">Open a file</label>
            <RestoreOffer />
          </div>
        )}
      </div>
    </div>
  )
}
