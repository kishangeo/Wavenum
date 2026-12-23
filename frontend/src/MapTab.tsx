// Map tab: hyperspectral Raman / FTIR / XRD maps and element maps, after SpecXY's SpecMaps module.
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import { NumField } from './NumField'
import Plotly from 'plotly.js-cartesian-dist-min'
import { useEffect, useMemo, useRef, useState } from 'react'
import { create } from 'zustand'
import FigureExport from './FigureExport'
import { XIcon } from './icons'
import { axisPos,
  MAP_KINDS, METRICS, calc, classify, metricProblem, decodeBinaryMap, makeMask, meanSpectrum, metric, nearestPixel, newLayer, normalize01,
  parseMapImage, parseMapText, pixelSpectrum, profile, rectPixels, type CalcOp, type Layer, type MapKind, type MetricKind, type SpecMap,
} from './maps'
import { maficBands } from './bands'
import { background, overHull, unmix } from './unmix'
import { enviHeader, isEnviData, readEnviCube } from './envi'
import { ptToPx, touch, useFollowSize } from './Plot'
import Water from './Water'
import { EXAMPLES, TECH, csvHead, decimal, download, extent, num, exampleFile, mapBinary, useStore } from './store'

type Tool = 'pixel' | 'region' | 'line'
type MapState = {
  map: SpecMap | null; layers: Layer[]; active: string | null
  mask: { layer: string; lo: number; hi: number; on: boolean } | null
  colors: string; clip: boolean; log: boolean; tool: Tool
  clicks: [number, number][]; preview: { kind: 'spectrum' | 'profile'; title: string; x: number[]; y: number[] } | null
  undo: (Pick<MapState, 'map' | 'layers' | 'active' | 'mask'> & { why: string }) | null  // before the last replaced map or removed layer
  set: (p: Partial<MapState>) => void
}
const keepForUndo = (why: string) => { const { map, layers, active, mask } = useMap.getState(); return map ? { map, layers, active, mask, why } : null }
export const useMap = create<MapState>(set => ({
  map: null, layers: [], active: null, mask: null, colors: 'Viridis', clip: true, log: false, tool: 'pixel', clicks: [], preview: null, undo: null,
  set: p => set(p),
}))
const SCALES = ['Viridis', 'Cividis', 'Inferno', 'Plasma', 'Hot', 'Greys', 'RdBu', 'Jet']
const CLASS_COLORS = ['#007aff', '#ff3b30', '#34c759', '#ff9500', '#af52de', '#30b0c7', '#ff2d55', '#5856d6', '#a2845e', '#8e8e93']

function rangeOf(v: Float32Array, clip: boolean): [number, number] {
  const f = Array.from(v).filter(Number.isFinite).sort((a, b) => a - b)
  if (!f.length) return [0, 1]
  if (!clip) return [f[0], f[f.length - 1]]
  return [f[Math.floor(0.02 * (f.length - 1))], f[Math.ceil(0.98 * (f.length - 1))]]
}

/** Map figure: heatmap of the active layer, masked pixels blank, region / line overlays. */
function mapFigure(ms: MapState, dark: boolean, fig: ReturnType<typeof useStore.getState>['fig'], print: boolean) {
  const m = ms.map!, layer = ms.layers.find(l => l.id === ms.active)!
  const fg = dark && !print ? '#e5e5ea' : '#1d1d1f', bg = dark && !print ? '#1c1c1e' : '#ffffff'
  const mask = ms.mask?.on ? ms.layers.find(l => l.id === ms.mask!.layer) : null
  const keep = mask ? makeMask(mask.values, ms.mask!.lo, ms.mask!.hi) : null
  const isClass = layer.name.startsWith('Classes')
  const vals = layer.values.map((v, p) => (keep && !keep[p] ? NaN : ms.log && !isClass ? (v > 0 ? Math.log10(v) : NaN) : v))
  const [zmin, zmax] = isClass ? [0.5, extent(Array.from(vals).filter(Number.isFinite))[1] + 0.5] : rangeOf(vals, ms.clip)
  const z: (number | null)[][] = []
  for (let iy = 0; iy < m.ny; iy++) {
    const row: (number | null)[] = []
    for (let ix = 0; ix < m.nx; ix++) { const v = vals[iy * m.nx + ix]; row.push(Number.isFinite(v) ? v : null) }
    z.push(row)
  }
  const nClass = Math.round(zmax - 0.5)
  // one flat colour band per class
  const classScale = isClass ? Array.from({ length: nClass }, (_, i) => {
    const c = CLASS_COLORS[i % CLASS_COLORS.length]
    return [[i / nClass, c], [(i + 1) / nClass, c]]
  }).flat() : null
  const data: any[] = [{
    type: 'heatmap', x: m.x, y: m.y, z, zmin, zmax, colorscale: classScale ?? ms.colors, hoverongaps: false,
    colorbar: { title: { text: (ms.log && !isClass ? 'log₁₀ ' : '') + layer.name, side: 'right' }, outlinewidth: 0, tickfont: { color: fg }, ...(isClass ? { tickvals: Array.from({ length: Math.round(zmax - 0.5) }, (_, i) => i + 1) } : {}) },
    hovertemplate: 'x %{x}<br>y %{y}<br>%{z:.4g}<extra></extra>',
  }]
  const shapes: any[] = []
  const [a, b] = ms.clicks
  if (a && ms.tool === 'region') shapes.push(b ? { type: 'rect', x0: a[0], y0: a[1], x1: b[0], y1: b[1], line: { color: '#f8fafc', width: 2, dash: 'dot' } } : { type: 'circle', x0: a[0] - 0.3, x1: a[0] + 0.3, y0: a[1] - 0.3, y1: a[1] + 0.3, line: { color: '#f8fafc' } })
  if (a && ms.tool === 'line') shapes.push(b ? { type: 'line', x0: a[0], y0: a[1], x1: b[0], y1: b[1], line: { color: '#f8fafc', width: 2 } } : { type: 'circle', x0: a[0] - 0.3, x1: a[0] + 0.3, y0: a[1] - 0.3, y1: a[1] + 0.3, line: { color: '#f8fafc' } })
  const ax = { color: fg, showgrid: false, zeroline: false, showline: true, linecolor: fg, mirror: true, ticks: fig.ticks, automargin: true }
  const layout = {
    paper_bgcolor: bg, plot_bgcolor: bg, font: { family: fig.font, size: ptToPx(fig.size), color: fg }, modebar: { orientation: 'v', bgcolor: 'rgba(0,0,0,0)', color: fg + '80', activecolor: '#0071e3' }, margin: { l: 60, r: print || touch() ? 20 : 48, t: 30, b: 50 },
    title: { text: `${m.name}: ${layer.name}`, font: { size: ptToPx(fig.size) } },
    // a line or depth scan (one row) fills the plot instead of keeping equal X/Y scales
    xaxis: { ...ax, title: { text: fig.xLabel || (m.ny === 1 ? `Position along scan (${m.unit ?? 'µm'})` : `X (${m.unit ?? 'µm'})`) }, constrain: 'domain' },
    yaxis: m.ny === 1 ? { ...ax, title: { text: fig.yLabel }, showticklabels: false, ticks: '' }
      : { ...ax, title: { text: fig.yLabel || `Y (${m.unit ?? 'µm'})` }, scaleanchor: 'x', constrain: 'domain' },
    shapes, uirevision: m.name,
  }
  return { data, layout }
}

export function MapCanvas() {
  const ms = useMap()
  const dark = useStore(s => s.dark)
  const fig = useStore(s => s.fig)
  const ref = useRef<HTMLDivElement>(null)
  const pref = useRef<HTMLDivElement>(null)
  const ready = !!(ms.map && ms.layers.some(l => l.id === ms.active))
  useFollowSize(ref)

  useEffect(() => {
    if (!ref.current) return
    if (!ready) return void Plotly.purge(ref.current)
    const { data, layout } = mapFigure(ms, dark, fig, false)
    Plotly.react(ref.current, data, layout, { responsive: true, displaylogo: false, displayModeBar: !touch() })
  }, [ms.map, ms.layers, ms.active, ms.mask, ms.colors, ms.clip, ms.log, ms.clicks, ms.tool, dark, fig, ready])

  useEffect(() => {
    if (!pref.current) return
    const p = ms.preview
    if (!p) return void Plotly.purge(pref.current)
    const fg = dark ? '#e5e5ea' : '#1d1d1f', bg = dark ? '#1c1c1e' : '#ffffff', grid = dark ? '#2c2c2e' : '#e5e5ea'
    const tech = ms.map ? TECH[ms.map.technique] : TECH.raman
    const ax = { color: fg, gridcolor: grid, showline: true, linecolor: fg, mirror: true }
    Plotly.react(pref.current, [{ x: p.x, y: p.y, mode: 'lines', line: { color: '#0a84ff', width: 1.3 } }], {
      paper_bgcolor: bg, plot_bgcolor: bg, font: { size: 11, color: fg }, margin: { l: 55, r: 15, t: 26, b: 38 }, title: { text: p.title, font: { size: 12 } },
      xaxis: { ...ax, title: { text: p.kind === 'profile' ? 'Distance along line' : tech.x }, autorange: p.kind === 'spectrum' && tech.reversed ? 'reversed' : true },
      yaxis: { ...ax, title: { text: p.kind === 'profile' ? 'Value' : tech.y.replace(/ \(.*/, '') } },
    }, { responsive: true, displaylogo: false })
  }, [ms.preview, dark])

  // clicks on the map: pixel spectrum, region corners, or line ends
  useEffect(() => {
    const el = ref.current as any
    if (!el?.on) return
    const onClick = (ev: any) => {
      const s = useMap.getState()
      const m = s.map
      const pt = ev.points?.[0]
      if (!m || !pt) return
      const xy: [number, number] = [pt.x, pt.y]
      if (s.tool === 'pixel') {
        if (!m.axis) return
        const p = nearestPixel(m, xy[0], xy[1])
        const sp = pixelSpectrum(m, p)
        s.set({ clicks: [xy], preview: { kind: 'spectrum', title: `Pixel x ${num(m.x[p % m.nx])}, y ${num(m.y[Math.floor(p / m.nx)])}`, ...sp } })
        return
      }
      const clicks = s.clicks.length === 1 ? [s.clicks[0], xy] : [xy]
      s.set({ clicks })
      if (clicks.length < 2) return
      const [a, b] = clicks
      if (s.tool === 'region') {
        if (!m.axis) return
        const mask = s.mask?.on ? s.layers.find(l => l.id === s.mask!.layer) : null
        const keep = mask ? makeMask(mask.values, s.mask!.lo, s.mask!.hi) : null
        const px = rectPixels(m, a[0], a[1], b[0], b[1]).filter(p => !keep || keep[p])
        const mean = meanSpectrum(m, px)
        s.set({ preview: { kind: 'spectrum', title: `Region mean of ${mean.n} pixels`, x: mean.x, y: mean.y } })
      } else {
        const layer = s.layers.find(l => l.id === s.active)
        if (!layer) return
        const pr = profile(m, layer.values, a[0], a[1], b[0], b[1])
        s.set({ preview: { kind: 'profile', title: `Profile of ${layer.name}`, x: pr.d, y: pr.val } })
      }
    }
    el.on('plotly_click', onClick)
    return () => el.removeAllListeners?.('plotly_click')
  }, [ready])

  const st = useStore()
  const sendPreview = () => {
    const p = ms.preview, m = ms.map
    if (!p || !m) return
    if (p.kind === 'profile') return download(`${m.name}_profile.csv`, [csvHead(`profile across map ${m.name}`), 'distance,value', ...p.x.map((d, i) => `${num(d)},${num(p.y[i])}`)].join('\n'), 'text/csv')
    st.addSpectrum(`${m.name} ${p.title.toLowerCase()}`, p.x, p.y, m.technique)
    st.done(`Added “${p.title}” to the ${TECH[m.technique].label} workspace.`)
  }

  return (
    <div className="flex h-full min-w-0 flex-1 flex-col">
      {ready && (
        <div className="flex items-center gap-2 border-b border-slate-200 px-2 py-1 text-xs dark:border-slate-800">
          <span className="text-slate-500">Click mode:</span>
          {(['pixel', 'region', 'line'] as Tool[]).map(t => (
            <button key={t} className={`btn ${ms.tool === t ? 'btn-primary' : ''}`} onClick={() => ms.set({ tool: t, clicks: [] })}>
              {t === 'pixel' ? 'Pixel spectrum' : t === 'region' ? 'Region mean (2 corners)' : 'Line profile (2 ends)'}
            </button>
          ))}
          <div className="flex-1" />
          <FigureExport figure={print => mapFigure(useMap.getState(), dark, useStore.getState().fig, print)} filename={`${ms.map!.name}_${ms.layers.find(l => l.id === ms.active)?.name ?? 'map'}`} />
        </div>
      )}
      <div className="relative min-h-0 flex-1">
        <div ref={ref} className="absolute inset-0" />
        {!ready && (
          <div className="absolute inset-0 flex items-center justify-center p-6 text-center text-slate-400">
            Load a Raman, FTIR, XRD or reflectance map (or an element map) in the Map tab on the right, then add map types.
          </div>
        )}
      </div>
      {ms.preview && (
        <div className="relative h-56 shrink-0 border-t border-slate-200 dark:border-slate-800">
          <div ref={pref} className="absolute inset-0" />
          <div className="absolute right-2 top-1 flex gap-1">
            <button className="btn" onClick={sendPreview}>{ms.preview.kind === 'profile' ? 'Profile .csv' : 'Send to workspace'}</button>
            <button className="btn" title="Close" onClick={() => ms.set({ preview: null, clicks: [] })}><XIcon /></button>
          </div>
        </div>
      )}
    </div>
  )
}

const maficBandsCover = (x: number[]) => x[0] <= 0.7 && x[x.length - 1] >= 1.8

export default function MapPanel() {
  const st = useStore()
  const ms = useMap()
  const m = ms.map
  const [kind, setKind] = useState<MapKind>('auto')
  const [dims, setDims] = useState(['', ''])
  const [busy, setBusy] = useState('')
  const [mkRaw, setMk] = useState<MetricKind>('intensity')
  const vnir = m?.technique === 'vnir', raman = m?.technique === 'raman', mk = mkRaw === 'depth' && !vnir ? 'intensity' : mkRaw
  const [x1, setX1] = useState('')
  const [x2, setX2] = useState('')
  const [from, setFrom] = useState('') // range of classes and components; blank = whole spectrum
  const [to, setTo] = useState('')
  const [curved, setCurved] = useState(true) // background under the bands of a Raman map
  const [cal, setCal] = useState('1')
  const [norm, setNorm] = useState(false)
  const [calcA, setCalcA] = useState(''), [calcB, setCalcB] = useState(''), [op, setOp] = useState<CalcOp>('÷')
  const [k, setK] = useState(3)
  const examples = EXAMPLES.filter(x => x.map)

  const active = ms.layers.find(l => l.id === ms.active)

  const addLayer = (l: Layer) => {
    // e.g. a band window outside the map's axis: say so instead of drawing an empty map
    if (!l.values.some(v => Number.isFinite(v) && v !== 0)) {
      const ax = m?.axis
      return st.fail(`“${l.name}” has no values${ax ? `: check the positions against the map's axis (${axisPos(ax[0], ax[ax.length - 1] - ax[0])}–${axisPos(ax[ax.length - 1], ax[ax.length - 1] - ax[0])})` : ''}`)
    }
    st.set({ error: null }) // an earlier “outside the map” no longer applies
    ms.set({ layers: [...useMap.getState().layers, l], active: l.id })
  }

  // a new spectral map replaces the old one; a value grid becomes a layer of the current map when it fits
  const accept = (nm: SpecMap) => {
    const cur = useMap.getState().map
    if (!nm.axis) {
      if (cur && cur.nx === nm.nx && cur.ny === nm.ny) return addLayer(newLayer(nm.name, nm.cube!, 'imported grid'))
      const l = newLayer(nm.name, nm.cube!, 'imported grid')
      return ms.set({ undo: cur && keepForUndo(`“${nm.name}” (${nm.nx} × ${nm.ny}) does not fit “${cur.name}” (${cur.nx} × ${cur.ny}), so it was opened as a new map.`), map: { ...nm, cube: null }, layers: [l], active: l.id, mask: null, preview: null, clicks: [] })
    }
    const a = nm.axis
    const lo = a[0], hi = a[a.length - 1]
    const sum = metric(nm, 'total', lo, hi), span = `${axisPos(lo, hi - lo)}–${axisPos(hi, hi - lo)}`
    const total = nm.technique === 'vnir' ? newLayer('Mean reflectance', sum.map(v => v / (hi - lo)), `mean over ${span} µm`) : newLayer('Total intensity', sum, `integral ${span}, no baseline`)
    ms.set({ undo: cur && keepForUndo(`“${nm.name}” replaced “${cur.name}” and its map layers.`), map: nm, layers: [total], active: total.id, mask: null, preview: null, clicks: [] })
    setX1(axisPos(lo + (hi - lo) * 0.4, hi - lo))
    setX2(axisPos(lo + (hi - lo) * 0.6, hi - lo))
    setFrom(''); setTo('')
  }

  const load = async (f: File, others: File[] = []) => {
    setBusy(`Reading ${f.name}…`)
    try {
      const t = useStore.getState().technique, lower = f.name.toLowerCase()  // an example has just switched it
      const all = [f, ...others], hdr = all.find(q => /\.hdr$/i.test(q.name)), data = all.find(q => q !== hdr)
      if (hdr || isEnviData(lower)) {
        if (!hdr || !data) throw new Error(`An ENVI cube has two files: select the header (.hdr) and the data file together (${hdr ? 'the data file' : 'the .hdr file'} is missing)`)
        const r = await readEnviCube(data.name.replace(/\.[^.]+$/, ''), enviHeader(await hdr.text()), data, t, q => setBusy(`Reading ${data.name}… ${Math.round(100 * q)} %`))
        accept(r.map)
        if (r.note) st.done(`${data.name}: ${r.note}.`)
        return
      }
      if (/\.(png|jpe?g|tiff?|bmp|gif|webp)$/.test(lower)) accept(await parseMapImage(f.name.replace(/\.[^.]+$/, ''), f, t))
      else if (lower.endsWith('.wdf')) accept(decodeBinaryMap(await mapBinary(f), t))
      else accept(parseMapText(f.name.replace(/\.[^.]+$/, ''), await f.text(), t, kind, +dims[0] || undefined, +dims[1] || undefined))
    } catch (e) { st.fail(e) } finally { setBusy('') }
  }
  const loadExample = async (file: string) => {
    const ex = examples.find(e => e.file === file)
    if (!ex) return
    if (st.technique !== ex.technique) st.setTechnique(ex.technique)
    await load(await exampleFile(file))
  }
  // example chosen in the Data panel's list
  useEffect(() => {
    const f = st.mapExample
    if (f && examples.length) { st.set({ mapExample: undefined }); loadExample(f) }
  }, [st.mapExample, examples.length])
  const addMetric = () => {
    if (!m?.axis) return
    const a = decimal(x1), b = mk === 'intensity' || mk === 'quality' ? a : decimal(x2), c = decimal(cal)
    const problem = metricProblem(m.axis, mk, a, b)
    if (problem) return st.fail(problem)
    if (!Number.isFinite(c)) return st.fail('Enter the calibration factor as a number (1 = none)')
    let v = metric(m, mk, a, b)
    if (c !== 1) v = v.map(x => x * c)
    if (norm) v = normalize01(v)
    const label = mk === 'ratio' ? 'Ratio' : mk === 'logratio' ? 'Log ratio' : METRICS.find(q => q[0] === mk)![1].split(' ')[0]
    const where = mk === 'quality' ? '' : ['intensity'].includes(mk) ? `${a}` : ['ratio', 'logratio'].includes(mk) ? `${a}/${b}` : `${Math.min(a, b)}–${Math.max(a, b)}`
    addLayer(newLayer(`${label}${where && ' ' + where}${c !== 1 ? ` ×${c}` : ''}${norm ? ' (0–1)' : ''}`, v, METRICS.find(q => q[0] === mk)![2]))
  }
  // band I and II of every pixel; a few tenths of a millisecond each, so let the page breathe in between
  const addMafic = async () => {
    if (!m?.axis || !m.cube) return
    const n = m.nx * m.ny, s = m.axis.length, axis = Array.from(m.axis)
    if (!maficBandsCover(axis)) return st.fail('The map must cover at least 0.7–1.8 µm for band I, and up to 2.45 µm for band II')
    const names = ['Band I centre (µm)', 'Band I depth', 'Band II centre (µm)', 'Band II depth', 'Band area ratio II/I']
    const out = names.map(() => new Float32Array(n).fill(NaN))
    try {
      let t0 = performance.now()
      for (let p = 0; p < n; p++) {
        if (Number.isNaN(m.cube[p * s])) continue
        const { one, two } = maficBands(axis, Array.from(m.cube.subarray(p * s, (p + 1) * s)))
        if (one) { out[0][p] = one.center; out[1][p] = one.depth }
        if (two) { out[2][p] = two.center; out[3][p] = two.depth }
        if (one && two) out[4][p] = two.area / one.area
        if (performance.now() - t0 > 80) { setBusy(`Measuring bands… ${Math.round((100 * p) / n)} %`); await new Promise(r => setTimeout(r)); t0 = performance.now() }
      }
      if (useMap.getState().map !== m) return
      const found = names.map((q, i) => newLayer(q, out[i], 'straight-line continuum, band II to 2.45 µm')).filter(l => l.values.some(Number.isFinite))
      if (!found.length) return st.fail('No band near 1 or 2 µm in any pixel')
      ms.set({ layers: [...useMap.getState().layers, ...found], active: found[0].id })
      const share = (v: Float32Array) => { let a = 0, b = 0; for (let p = 0; p < n; p++) if (!Number.isNaN(m.cube![p * s])) { b++; if (Number.isFinite(v[p])) a++ } return Math.round((100 * a) / b) }
      st.done(`Added ${found.length} band maps (choose them under Maps). Band I was found in ${share(out[0])} % of the pixels, band II in ${share(out[2])} %.`)
    } finally { setBusy('') }
  }
  const doCalc = () => {
    const A = ms.layers.find(l => l.id === calcA), B = ms.layers.find(l => l.id === calcB)
    if (!A || !B) return st.fail('Choose two maps')
    addLayer(newLayer(`(${A.name}) ${op} (${B.name})`, calc(A.values, B.values, op), 'map calculator'))
  }
  const kept = () => {
    const mask = ms.mask?.on ? ms.layers.find(l => l.id === ms.mask!.layer) : null
    return mask ? makeMask(mask.values, ms.mask!.lo, ms.mask!.hi) : null
  }
  // height above the background under the bands (reflectance: band depth)
  const flat = (x: ArrayLike<number>, y: Float32Array) => {
    if (!(raman && curved)) return overHull(x, y, vnir)
    const z = background(x, y, 50)
    return z.map((v, i) => y[i] - v)
  }
  const progress = (what: string) => {
    let t0 = performance.now()
    return async (f: number) => {
      if (performance.now() - t0 < 80) return
      setBusy(`${what} ${Math.round(100 * f)} %`); await new Promise(q => setTimeout(q)); t0 = performance.now()
    }
  }
  const doUnmix = async () => {
    if (!m?.axis || !m.cube) return
    try {
      const ax = m.axis, cube = m.cube, s = ax.length, keep = kept()
      const a = from.trim() === '' ? ax[0] : decimal(from), b = to.trim() === '' ? ax[s - 1] : decimal(to)
      const problem = metricProblem(ax, 'area', a, b)
      if (problem) return st.fail(problem)
      const lo = Math.min(a, b), hi = Math.max(a, b)
      const i0 = ax.findIndex(v => v >= lo), i1 = s - [...ax].reverse().findIndex(v => v <= hi), x = Array.from(ax.subarray(i0, i1))
      if (x.length < 10) return st.fail('Unmixing needs at least 10 points in the range')
      const px: number[] = []
      for (let p = 0; p < m.nx * m.ny; p++) if ((!keep || keep[p]) && cube.subarray(p * s + i0, p * s + i1).every(Number.isFinite)) px.push(p)
      setBusy('Unmixing…')
      const r = await unmix(x, p => flat(x, cube.subarray(p * s + i0, p * s + i1)), px, m.nx * m.ny, k, progress('Unmixing…'))
      if (useMap.getState().map !== m) return
      const note = `non-negative matrix factorisation, ${k} components, ${axisPos(lo, hi - lo)}–${axisPos(hi, hi - lo)}`
      const add = [...r.share.map((v, i) => newLayer(`Component ${i + 1} of ${k} (%)`, v, `share of the signal; ${note}`)), newLayer(`Misfit of ${k} components (× noise)`, r.misfit, `near 1 where the components suffice; ${note}`)]
      ms.set({ layers: [...useMap.getState().layers, ...add], active: add[0].id })
      r.spectra.forEach((y, i) => {
        st.addSpectrum(`${m.name} component ${i + 1} of ${k}`, x, vnir ? y.map(v => 1 - v) : y, m.technique)
        st.patch(useStore.getState().activeId!, { color: CLASS_COLORS[i % CLASS_COLORS.length] })
      })
      const broad = r.broad.flatMap((b, i) => (b ? [i + 1] : []))
      const empty = Math.round((100 * px.filter(p => Number.isNaN(r.share[0][p])).length) / px.length)
      const bad = Math.round((100 * px.filter(p => r.misfit[p] > 1.5).length) / px.length)
      st.done(`${k} components added; their spectra are in the ${TECH[m.technique].label} workspace. ${bad ? `In ${bad} % of the pixels the misfit is over 1.5 × the noise${bad > 5 ? ': try more components' : ''}.` : 'They describe practically every pixel within the noise.'}${raman && broad.length ? ` Component ${broad.join(', ')} is very broad, so it is probably background${curved ? '' : ': try the curved background'}.` : ''}${empty ? ` ${empty} % of the pixels have no signal above the noise and stay empty.` : ''}${r.alike.map(([i, j]) => ` Components ${i + 1} and ${j + 1} have similar spectra: they may be one mineral, so also try fewer components.`).join('')}`)
    } catch (e) { st.fail(e) } finally { setBusy('') }
  }
  const doClassify = async () => {
    if (!m?.axis) return
    try {
      const keep = kept()
      const a = from.trim() === '' ? m.axis[0] : decimal(from), b = to.trim() === '' ? m.axis[m.axis.length - 1] : decimal(to)
      const problem = metricProblem(m.axis, 'area', a, b)
      if (problem) return st.fail(problem)
      setBusy('Classifying…')
      const r = await classify(m, k, a, b, keep, raman ? flat : undefined, progress('Classifying…'))
      if (useMap.getState().map !== m) return
      addLayer(newLayer(`Classes (k=${k})`, r.labels, `k-means on ${Math.min(a, b)}–${Math.max(a, b)}`))
      r.means.forEach((mean, i) => {
        if (!mean.n) return
        st.addSpectrum(`${m.name} class ${i + 1} mean (${mean.n} px)`, mean.x, mean.y, m.technique)
        st.patch(useStore.getState().activeId!, { color: CLASS_COLORS[i % CLASS_COLORS.length] }) // as on the map
      })
      st.done(`${k} classes added; their mean spectra are in the ${TECH[m.technique].label} workspace.`)
    } catch (e) { st.fail(e) } finally { setBusy('') }
  }
  const setMask = (p: Partial<NonNullable<MapState['mask']>>) => {
    const cur = ms.mask ?? (() => { const l = ms.layers[0]; const [lo, hi] = rangeOf(l.values, false); return { layer: l.id, lo, hi, on: false } })()
    let next = { ...cur, ...p }
    if (p.layer && p.layer !== cur.layer) { const [lo, hi] = rangeOf(ms.layers.find(l => l.id === p.layer)!.values, false); next = { ...next, lo, hi } }
    ms.set({ mask: next })
  }
  const stats = useMemo(() => active ? (() => { const f = Array.from(active.values).filter(Number.isFinite); const mean = f.reduce((t, v) => t + v, 0) / (f.length || 1); const [min, max] = extent(f); return { n: f.length, mean, min, max } })() : null, [active])
  const csv = (l: Layer) => {
    if (!m) return
    const rows = [csvHead(`map ${m.name}, layer ${l.name}`), 'x,y,' + l.name.replace(/,/g, ' ')]
    for (let iy = 0; iy < m.ny; iy++) for (let ix = 0; ix < m.nx; ix++) rows.push(`${num(m.x[ix])},${num(m.y[iy])},${num(l.values[iy * m.nx + ix])}`)
    download(`${m.name}_${l.name.replace(/[^\w.-]+/g, '_')}.csv`, rows.join('\n'), 'text/csv')
  }
  const field = (label: string, v: string, set: (s: string) => void, ph = '') => (
    <label className="flex items-center justify-between gap-2">{label}<input className="field !w-24" value={v} placeholder={ph} onChange={e => set(e.target.value)} /></label>
  )

  return (
    <div className="space-y-2 text-xs">
      <div className="card space-y-1.5">
        <div className="label">1 · Load a map</div>
        <label className="flex items-center justify-between gap-2">Read text as
          <select className="field !w-44" value={kind} onChange={e => setKind(e.target.value as MapKind)}>{MAP_KINDS.map(([v, l]) => <option key={v} value={v} title={l}>{l.split(':')[0]}</option>)}</select>
        </label>
        {kind === 'matrix' && <div className="flex gap-1">{field('nX', dims[0], v => setDims([v, dims[1]]), 'auto')}{field('nY', dims[1], v => setDims([dims[0], v]), 'auto')}</div>}
        <label className="btn btn-primary w-full cursor-pointer">{busy || 'Open map file (text, .wdf, ENVI, or image)'}
          <input type="file" multiple className="hidden" accept=".hdr,.img,.bsq,.bil,.bip,.raw,.cub,.qub,.txt,.csv,.dat,.tsv,.xy,.wdf,.png,.jpg,.jpeg,.tif,.tiff,.bmp" onChange={e => { const f = Array.from(e.target.files ?? []); e.target.value = ''; if (f.length) load(f[0], f.slice(1)) }} />
        </label>
        {examples.length > 0 && (
          <select className="field" value="" onChange={e => e.target.value && loadExample(e.target.value)}>
            <option value="">Open an example map…</option>
            {examples.map(e => <option key={e.file} value={e.file}>{e.title}</option>)}
          </select>
        )}
        <p className="text-[11px] text-slate-500">Spectral maps load as {TECH[st.technique].label}. A value grid or image of the same size is added as a layer (element maps from EPMA, EDS, LA-ICP-MS…).</p>
        {ms.undo && <p role="status" className="flex items-center gap-2 rounded-md bg-amber-50 p-1.5 text-amber-800 dark:bg-amber-950/50 dark:text-amber-300">
          <span className="min-w-0 flex-1 break-words">{ms.undo.why}</span>
          <button className="btn shrink-0" onClick={() => { const { why, ...before } = ms.undo!; ms.set({ ...before, undo: null, preview: null, clicks: [] }) }}>Undo</button></p>}
        {m && <p className="text-[11px] text-slate-600 dark:text-slate-300">{m.name}: {m.nx} × {m.ny} pixels{m.axis ? `, ${m.axis.length} points ${axisPos(m.axis[0], m.axis[m.axis.length - 1] - m.axis[0])}–${axisPos(m.axis[m.axis.length - 1], m.axis[m.axis.length - 1] - m.axis[0])}` : ', values only'}</p>}
      </div>

      {m?.axis && (
        <div className="card space-y-1.5">
          <div className="label">2 · Map type</div>
          <select className="field" value={mk} onChange={e => setMk(e.target.value as MetricKind)}>{METRICS.filter(q => vnir || q[0] !== 'depth').map(([v, l]) => <option key={v} value={v}>{l}</option>)}</select>
          <div className="flex gap-1">{field('x₁', x1, setX1)}{mk !== 'intensity' && mk !== 'quality' && field('x₂', x2, setX2)}</div>
          <div className="flex gap-1">{field('Calibration ×C', cal, setCal)}<label className="flex items-center gap-1"><input type="checkbox" checked={norm} onChange={e => setNorm(e.target.checked)} /> 0–1</label></div>
          <button className="btn btn-primary w-full" onClick={addMetric}>Add map</button>
          {vnir && <button className="btn w-full" disabled={!!busy} onClick={addMafic} title="Centre and depth of the 1 and 2 µm bands and their area ratio, for every pixel">Olivine and pyroxene band maps (1 and 2 µm)</button>}
          <p className="text-[11px] text-slate-500">{METRICS.find(q => q[0] === mk)?.[2]}. Click a pixel to see its spectrum and read off band positions.</p>
        </div>
      )}

      {m?.axis && m.technique === 'ftir' && (
        <Water onFactor={(k, [a, b]) => Math.min(a, b) < Math.min(m.axis![0], m.axis![m.axis!.length - 1]) || Math.max(a, b) > Math.max(m.axis![0], m.axis![m.axis!.length - 1])
          ? st.fail('The map does not cover the whole band, so no H₂O map was made')
          : addLayer(newLayer(`H₂O ppm ${Math.min(a, b)}–${Math.max(a, b)}`, metric(m, 'area', a, b).map(v => v * k), `integrated absorbance × ${k.toPrecision(4)} ppm per cm⁻²`))} />
      )}

      {ms.layers.length > 0 && (
        <div className="card space-y-1">
          <div className="label">Maps ({ms.layers.length})</div>
          {ms.layers.map(l => (
            <div key={l.id} className={`flex items-center gap-1 rounded px-1 ${l.id === ms.active ? 'bg-teal-500/10' : ''}`}>
              <label className="flex min-w-0 flex-1 cursor-pointer items-center gap-1">
                <input type="radio" name="map-layer" checked={l.id === ms.active} onChange={() => ms.set({ active: l.id })} />
                <span className="truncate" title={l.note}>{l.name}</span>
              </label>
              <button className="text-[11px] text-slate-500 hover:text-teal-500" aria-label={`Save ${l.name} as CSV`} onClick={() => csv(l)}>csv</button>
              <button className="text-slate-400 hover:text-rose-500" title="Remove" aria-label={`Remove ${l.name}`} onClick={() => { const rest = ms.layers.filter(x => x.id !== l.id); ms.set({ undo: keepForUndo(`Removed “${l.name}”.`), layers: rest, active: rest[0]?.id ?? null, mask: ms.mask?.layer === l.id ? null : ms.mask }) }}><XIcon className="h-3 w-3" /></button>
            </div>
          ))}
          {stats && <p className="text-[11px] text-slate-500">{stats.n} px · mean {stats.mean.toPrecision(4)} · range {stats.min.toPrecision(4)}–{stats.max.toPrecision(4)}</p>}
          <div className="grid grid-cols-2 gap-1 pt-1">
            <select className="field" value={ms.colors} onChange={e => ms.set({ colors: e.target.value })}>{SCALES.map(s => <option key={s}>{s}</option>)}</select>
            <div className="flex items-center gap-2">
              <label className="flex items-center gap-1" title="Colour range from the 2nd to 98th percentile"><input type="checkbox" checked={ms.clip} onChange={e => ms.set({ clip: e.target.checked })} /> 2–98%</label>
              <label className="flex items-center gap-1"><input type="checkbox" checked={ms.log} onChange={e => ms.set({ log: e.target.checked })} /> log</label>
            </div>
          </div>
        </div>
      )}

      {ms.layers.length > 1 && (
        <div className="card space-y-1">
          <div className="label">Map calculator</div>
          <div className="flex items-center gap-1">
            <select className="field" value={calcA} onChange={e => setCalcA(e.target.value)}><option value="">A…</option>{ms.layers.map(l => <option key={l.id} value={l.id}>{l.name}</option>)}</select>
            <select className="field !w-12" value={op} onChange={e => setOp(e.target.value as CalcOp)}>{(['+', '−', '×', '÷'] as CalcOp[]).map(o => <option key={o}>{o}</option>)}</select>
            <select className="field" value={calcB} onChange={e => setCalcB(e.target.value)}><option value="">B…</option>{ms.layers.map(l => <option key={l.id} value={l.id}>{l.name}</option>)}</select>
          </div>
          <button className="btn w-full" onClick={doCalc}>Add A {op} B</button>
        </div>
      )}

      {ms.layers.length > 0 && (
        <div className="card space-y-1">
          <div className="label">Mask (keep pixels in a value range)</div>
          <select className="field" value={ms.mask?.layer ?? ''} onChange={e => setMask({ layer: e.target.value })}><option value="" disabled>Map to filter on…</option>{ms.layers.map(l => <option key={l.id} value={l.id}>{l.name}</option>)}</select>
          {ms.mask && (
            <>
              <div className="flex gap-1">
                <label className="flex items-center gap-1">min<NumField className="field" value={ms.mask.lo} onValue={v => setMask({ lo: v })} /></label>
                <label className="flex items-center gap-1">max<NumField className="field" value={ms.mask.hi} onValue={v => setMask({ hi: v })} /></label>
              </div>
              <label className="flex items-center gap-2"><input type="checkbox" checked={ms.mask.on} onChange={e => setMask({ on: e.target.checked })} /> Apply (also to region means and classes)</label>
            </>
          )}
        </div>
      )}

      {m?.axis && (
        <div className="card space-y-1">
          <div className="label">Classes and components</div>
          <label className="flex items-center justify-between gap-2">Number<NumField min={2} max={10} className="field !w-16" value={k} onValue={v => setK(Math.max(2, Math.min(10, v || 2)))} /></label>
          <div className="flex gap-1">{field('From', from, setFrom, 'start')}{field('to', to, setTo, 'end')}</div>
          <button className="btn w-full" disabled={!!busy} onClick={doClassify}>Classify pixels</button>
          <p className="text-[11px] text-slate-500">Groups pixels by spectral shape ; each class mean goes to the workspace for identification.</p>
          {raman && <label className="flex items-center justify-between gap-2">Background
            <select className="field !w-40" value={curved ? 'curved' : 'straight'} onChange={e => setCurved(e.target.value === 'curved')} title="Curved removes fluorescence, but also part of bands wider than about 100 cm⁻¹, such as the carbon D band">
              <option value="curved">Curved (fluorescence)</option><option value="straight">Straight lines</option></select></label>}
          <button className="btn w-full" disabled={!!busy} onClick={doUnmix}>{busy.startsWith('Unmix') ? busy : 'Unmix into components'}</button>
          <p className="text-[11px] text-slate-500">Describes every pixel as a sum of component spectra, for pixels that hold more than one mineral. The shares are of the signal, not of volume. A component can still be a mixture if no pixel is nearly pure.</p>
        </div>
      )}
    </div>
  )
}
