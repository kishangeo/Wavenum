// Plot digitizer: calibrate the axes on an image / PDF page, click the curve and follow it (trace.ts).
import type React from 'react'
// Author: Kishan Tiwari
import { useEffect, useRef } from 'react'
import { CheckIcon, CircleIcon } from './icons'
import { create } from 'zustand'
import { MOD, TECH, decimal, useStore } from './store'
import { curveColor, snap, traceCurve } from './trace'

const NAMES = ['Xmin', 'Xmax', 'Ymin', 'Ymax'] as const
// everything is drawn from a canvas: a PDF page is one already, a picture is copied onto one
type D = {
  img: HTMLCanvasElement | null; name: string; pts: [number, number][]; vals: string[]
  color: [number, number, number] | null; tol: number; clicks: [number, number][]; curve: [number, number][]  // clicks on the curve and the curve in pixel coords
  noY: boolean  // no numbers on the y axis (a.u.): only x is calibrated
  set: (p: Partial<D>) => void
}
const useDig = create<D>(set => ({ img: null, name: 'digitized', pts: [], vals: ['', '', '', ''], color: null, tol: 60, clicks: [], curve: [], noY: false, set }))
const fresh = { color: null, clicks: [], curve: [] }

// Render one PDF page to a canvas with pdf.js (loaded only when a PDF is opened).
async function pdfPage(f: File, page: number): Promise<HTMLCanvasElement> {
  const pdfjs = await import('pdfjs-dist')
  pdfjs.GlobalWorkerOptions.workerSrc = (await import('pdfjs-dist/build/pdf.worker.min.mjs?url')).default
  const doc = await pdfjs.getDocument({ data: new Uint8Array(await f.arrayBuffer()) }).promise
  const p = await doc.getPage(Math.max(1, Math.min(page, doc.numPages)))
  const vp = p.getViewport({ scale: 300 / 72 })
  const c = document.createElement('canvas')
  c.width = Math.round(vp.width)
  c.height = Math.round(vp.height)
  await p.render({ canvasContext: g2(c), viewport: vp, intent: 'print' }).promise  // 'print' does not wait for the page to be painted, so it also finishes in a background tab
  return c
}

// these canvases exist to read pixels from: keep them in ordinary memory
const g2 = (c: HTMLCanvasElement) => c.getContext('2d', { willReadFrequently: true }) as CanvasRenderingContext2D

// A picture on a canvas, larger ones reduced to 16 megapixels: enough for a curve, and quick to search.
const drawn = (src: CanvasImageSource, w: number, h: number) => {
  const c = document.createElement('canvas'), s = Math.min(1, Math.sqrt(16e6 / (w * h)))
  c.width = Math.round(w * s); c.height = Math.round(h * s)
  const g = g2(c); g.fillStyle = '#fff'; g.fillRect(0, 0, c.width, c.height)  // transparent paper is white
  g.imageSmoothingQuality = 'high'; g.drawImage(src, 0, 0, c.width, c.height)
  return c
}

async function picture(f: File): Promise<HTMLCanvasElement> {
  if (/\.tiff?$/i.test(f.name) || f.type === 'image/tiff') {  // browsers do not open TIFF
    const u = await import('utif2'), b = await f.arrayBuffer(), page = u.decode(b)[0]
    if (!page) throw new Error('Could not load that TIFF file')
    u.decodeImage(b, page)
    const c = document.createElement('canvas')
    c.width = page.width; c.height = page.height
    g2(c).putImageData(new ImageData(new Uint8ClampedArray(u.toRGBA8(page)), page.width, page.height), 0, 0)
    return drawn(c, page.width, page.height)
  }
  const img = new Image(), url = URL.createObjectURL(f)
  try {
    await new Promise((ok, no) => { img.onload = ok; img.onerror = () => no(new Error('Could not load that image')); img.src = url })
    return drawn(img, img.naturalWidth, img.naturalHeight)
  } finally { URL.revokeObjectURL(url) }
}

let read: { of: HTMLCanvasElement; im: ImageData } | null = null  // the picture in use, read once
const pixels = (c: HTMLCanvasElement) => (read?.of === c ? read : (read = { of: c, im: g2(c).getImageData(0, 0, c.width, c.height) })).im
const points = (d: D) => (d.noY ? 2 : 4)

export function DigitizerCanvas() {
  const d = useDig()
  const ref = useRef<HTMLCanvasElement>(null)

  useEffect(() => {
    const c = ref.current
    if (!c || !d.img) return
    c.width = d.img.width; c.height = d.img.height
    const g = c.getContext('2d')!
    g.drawImage(d.img, 0, 0)
    const r = Math.max(4, c.width / 250)
    g.font = `${r * 3.5}px sans-serif`
    d.pts.forEach(([x, y], i) => {
      g.strokeStyle = g.fillStyle = '#e11d48'; g.lineWidth = r / 2.5
      g.beginPath(); g.moveTo(x - 2 * r, y); g.lineTo(x + 2 * r, y); g.moveTo(x, y - 2 * r); g.lineTo(x, y + 2 * r); g.stroke()
      g.fillText(NAMES[i], x + 2 * r, y - r)
    })
    if (d.curve.length) {
      g.strokeStyle = '#06b6d4'; g.lineWidth = r / 3
      g.beginPath(); d.curve.forEach(([x, y], i) => (i ? g.lineTo(x, y) : g.moveTo(x, y))); g.stroke()
    }
    g.strokeStyle = '#e11d48'; g.lineWidth = r / 3
    d.clicks.forEach(([x, y]) => { g.beginPath(); g.arc(x, y, r, 0, 7); g.stroke() })
  }, [d.img, d.pts, d.clicks, d.curve])

  const click = (e: React.MouseEvent<HTMLCanvasElement>) => {
    if (!d.img) return
    const c = ref.current!, b = c.getBoundingClientRect()
    const x = ((e.clientX - b.left) / b.width) * c.width, y = ((e.clientY - b.top) / b.height) * c.height
    const im = pixels(d.img), px = c.width / b.width  // picture pixels in one screen pixel
    if (d.pts.length < points(d)) return d.set({ pts: [...d.pts, snap(im, [x, y], d.pts.length < 2 ? 0 : 1, Math.ceil(5 * px))] })
    if (d.color) return d.set({ clicks: [...d.clicks, [x, y]] })
    const k = curveColor(im, Math.round(x), Math.round(y), Math.ceil(px) + 1)
    if (!k) return useStore.getState().fail(new Error('Only paper there: click on the curve itself.'))
    d.set({ ...k, clicks: [[x, y]] })
  }
  const step = !d.img ? `Open a picture of a spectrum (PNG, JPG, TIFF or PDF) in the Digitizer tab, drop it here, or paste it (${MOD}V).`
    : d.pts.length < points(d) ? `Click the ${NAMES[d.pts.length]} calibration point on the axis (${d.pts.length + 1}/${points(d)}).`
      : !d.color ? 'Now click on the curve, away from its labels.' : 'Where the trace leaves the curve, click the curve again. Then send it to the workspace.'

  return (
    <div className="flex h-full min-w-0 flex-1 flex-col">
      <div className="border-b border-slate-200 px-3 py-1.5 text-xs font-medium text-teal-700 dark:border-slate-800 dark:text-teal-400">{step}</div>
      <div className="min-h-0 flex-1 overflow-auto p-2">
        {d.img && <canvas ref={ref} onClick={click} className="max-w-full cursor-crosshair bg-white shadow" />}
      </div>
    </div>
  )
}

/** Load an image or PDF page into the digitizer (also used by the Example files menu). */
export async function loadDigitizerFile(f: File, page = 1) {
  try {
    const img = f.type === 'application/pdf' || f.name.toLowerCase().endsWith('.pdf') ? await pdfPage(f, page) : await picture(f)
    useDig.getState().set({ img, name: f.name.replace(/\.[^.]+$/, ''), pts: [], ...fresh })
  } catch (e) { useStore.getState().fail(e) }
}

export default function DigitizerPanel() {
  const d = useDig()
  const st = useStore()

  const load = (f: File, page = 1) => loadDigitizerFile(f, page)
  // re-trace whenever colour / tolerance / calibration changes
  useEffect(() => {
    if (d.img && d.pts.length >= points(d) && d.color) d.set({ curve: traceCurve(pixels(d.img), d.pts[0][0], d.pts[1][0], d.color, d.tol, d.clicks) })
  }, [d.img, d.pts, d.noY, d.color, d.tol, d.clicks])

  const v = d.vals.map(decimal), used = v.slice(0, points(d))
  // the first thing that still stands in the way, shown under the button
  const missing = !d.img ? '' : d.pts.length < points(d) ? `Click the ${NAMES[d.pts.length]} point on the image.`
    : Math.abs(d.pts[0][0] - d.pts[1][0]) < 1 ? 'Xmin and Xmax are at the same place along x: reset the points and click them again.'
      : !d.noY && Math.abs(d.pts[2][1] - d.pts[3][1]) < 1 ? 'Ymin and Ymax are at the same height: reset the points and click them again.'
        : used.some(n => !Number.isFinite(n)) ? `Type the ${NAMES[used.findIndex(n => !Number.isFinite(n))]} value as a number.`
          : v[0] === v[1] ? 'Xmin and Xmax have the same value.' : !d.noY && v[2] === v[3] ? 'Ymin and Ymax have the same value.'
            : !d.color ? 'Click the curve.' : d.curve.length <= 5 ? 'Too few points traced: raise the colour tolerance or click the curve again.' : ''
  const ready = !!d.img && !missing
  const send = () => {
    const [p0, p1, p2, p3] = d.pts
    const line = (p0[0] < p1[0]) === (v[0] < v[1]) ? d.curve : [...d.curve].reverse()  // x rising, also when the axis runs backwards
    const xs = line.map(([px]) => v[0] + ((px - p0[0]) / (p1[0] - p0[0])) * (v[1] - v[0]))
    const rows = line.map(q => q[1]), low = Math.max(...rows), high = Math.min(...rows)
    const ys = rows.map(py => (d.noY ? (low - py) / (low - high || 1) : v[2] + ((py - p2[1]) / (p3[1] - p2[1])) * (v[3] - v[2])))
    // the next curves of the same figure are numbered
    const n = (k: number) => (k === 1 ? `${d.name} (digitized)` : `${d.name} (digitized ${k})`)
    let k = 1; while (st.spectra.some(s => s.name === n(k))) k++
    st.addSpectrum(n(k), xs, ys)
    st.set({ tab: 'pre' })
  }
  const pageRef = useRef<HTMLInputElement>(null)

  return (
    <div className="space-y-2">
      <div className="card space-y-1.5 text-xs">
        <div className="label">1 · Image or PDF page</div>
        <div className="flex gap-1">
          <label className="btn btn-primary flex-1 cursor-pointer">Upload PNG / JPG / TIFF / PDF
            <input type="file" accept="image/*,.tif,.tiff,.pdf" className="hidden" onChange={e => { if (e.target.files?.[0]) load(e.target.files[0], +(pageRef.current?.value || 1)); e.target.value = '' }} />
          </label>
          <input ref={pageRef} type="number" min={1} defaultValue={1} title="PDF page" className="field !w-14" />
        </div>
      </div>
      <div className="card space-y-1.5 text-xs">
        <div className="label">2 · Axis calibration</div>
        <p className="text-slate-500">Click the points on the image in order, then type their axis values (linear axes). A click moves to the middle of the tick next to it.</p>
        {NAMES.slice(0, points(d)).map((n, i) => (
          <label key={n} className="flex items-center gap-2">
            <span className={`inline-flex w-14 shrink-0 items-center gap-1 whitespace-nowrap ${d.pts[i] ? 'text-teal-600 dark:text-teal-400' : 'text-slate-400'}`}>{d.pts[i] ? <CheckIcon className="h-3 w-3" /> : <CircleIcon className="h-3 w-3" />} {n}</span>
            <input className="field" aria-label={`${n} value`} placeholder={`${n} value`} value={d.vals[i]} onChange={e => d.set({ vals: d.vals.map((s, k) => (k === i ? e.target.value : s)) })} />
          </label>
        ))}
        <label className="flex items-center gap-2"><input type="checkbox" checked={d.noY} onChange={e => d.set({ noY: e.target.checked, pts: d.pts.slice(0, 2), ...fresh })} />No numbers on the y axis (a.u.): scale the curve 0 to 1</label>
        <button className="btn w-full" onClick={() => d.set({ pts: [], ...fresh })}>Reset points</button>
      </div>
      <div className="card space-y-1.5 text-xs">
        <div className="label">3 · Trace curve</div>
        <div className="flex items-center gap-2">Curve colour
          <span className="size-[1.125rem] rounded-full border border-dashed border-slate-400 dark:border-slate-500" style={{ background: d.color ? `rgb(${d.color.join(',')})` : 'transparent' }} />
          <span className="text-slate-500">{d.color ? `${d.curve.length} points` : 'click the curve'}</span>
        </div>
        <div className="flex gap-1">
          <button className="btn flex-1" disabled={d.clicks.length < 2} onClick={() => d.set({ clicks: d.clicks.slice(0, -1) })}>Undo last click</button>
          <button className="btn flex-1" disabled={!d.color} onClick={() => d.set(fresh)}>Another curve</button>
        </div>
        <label className="block">Colour tolerance: {d.tol}
          <input type="range" className="slider w-full" style={{ '--p': `${((d.tol) - (5)) / ((330) - (5)) * 100}%` } as React.CSSProperties} min={5} max={330} value={d.tol} onChange={e => d.set({ tol: +e.target.value })} />
        </label>
        <button className="btn btn-primary w-full" disabled={!ready} onClick={send}>Send to workspace as {TECH[st.technique].label}</button>
        {missing && <p role="status" className="text-slate-500">{missing}</p>}
      </div>
    </div>
  )
}
