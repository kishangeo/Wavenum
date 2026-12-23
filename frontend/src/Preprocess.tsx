// Preprocess tab: live parameter editors, presets, batch apply. Author: Kishan Tiwari
import { NumField } from './NumField'
import type React from 'react'
import { MOD, parseJson, readSteps, continuumOf, looksTransmittance, newStep, STEP_LABEL, download, useActive, useStore, type Step } from './store'

function Slider(p: { label: string; value: number; min: number; max: number; step: number; fmt?: (v: number) => string; on: (v: number) => void }) {
  return (
    <label className="block text-xs">
      <span className="flex justify-between"><span>{p.label}</span><span className="tabular-nums text-slate-500">{p.fmt ? p.fmt(p.value) : p.value}</span></span>
      <input type="range" className="slider w-full" style={{ '--p': `${((p.value) - (p.min)) / ((p.max) - (p.min)) * 100}%` } as React.CSSProperties} min={p.min} max={p.max} step={p.step} value={p.value} onChange={e => p.on(+e.target.value)} />
    </label>
  )
}

function Select(p: { value: string; options: [string, string][]; on: (v: string) => void }) {
  return (
    <select className="field" value={p.value} onChange={e => p.on(e.target.value)}>
      {p.options.map(([v, l]) => <option key={v} value={v}>{l}</option>)}
    </select>
  )
}

// the crop step leaves the spectrum whole when fewer than 5 points fall in the range (processing.crop)
function CropCheck({ min, max }: { min: number; max: number }) {
  const a = useActive()
  if (!a?.x.length) return null
  let n = 0, lo = Infinity, hi = -Infinity
  for (const v of a.x) { if (v >= min && v <= max) n++; if (v < lo) lo = v; if (v > hi) hi = v }
  if (n >= 5) return null
  return <p className="text-[11px] text-rose-600 dark:text-rose-400">{min >= max ? 'The start of the range must be below its end.' : `No data in this range (the spectrum runs from ${+lo.toFixed(1)} to ${+hi.toFixed(1)}), so the crop is skipped.`}</p>
}

function Params({ step, set }: { step: Step; set: (params: Record<string, any>) => void }) {
  const um = useStore(s => s.technique === 'vnir'), raman = useStore(s => s.technique === 'raman')
  const q = step.params
  const up = (k: string) => (v: number | string) => set({ ...q, [k]: v })
  switch (step.type) {
    case 'crop':
      return (<>
        <div className="flex items-center gap-1 text-xs">
          <NumField step="any" className="field" value={q.min} onValue={v => up('min')(v)} /> to
          <NumField step="any" className="field" value={q.max} onValue={v => up('max')(v)} />
        </div>
        <CropCheck min={q.min} max={q.max} />
      </>)
    case 'despike':
      return (<>
        <Slider label="Threshold (modified Z)" value={q.threshold} min={3} max={25} step={0.5} on={up('threshold')} />
        <Slider label="Kernel half-width (points)" value={q.width} min={1} max={10} step={1} on={up('width')} />
      </>)
    case 'baseline':
      return (<>
        <Select value={q.method} on={up('method')} options={[['als', 'Asymmetric least squares (ALS)'], ...(raman || q.method === 'curved' ? [['curved', 'Fluorescence (arPLS, automatic)'] as [string, string]] : []), ['airpls', 'airPLS'], ['poly', 'Polynomial (iterative)'], ['rubberband', 'Rubberband (convex hull)']]} />
        {(q.method === 'als' || q.method === 'airpls') && <Slider label="Smoothness λ" value={q.lam} min={2} max={9} step={0.1} fmt={v => `10^${v.toFixed(1)}`} on={up('lam')} />}
        {q.method === 'als' && <Slider label="Asymmetry p" value={q.p} min={0.001} max={0.1} step={0.001} fmt={v => v.toFixed(3)} on={up('p')} />}
        {q.method === 'curved' && <p className="text-[11px] text-slate-500">Follows strong fluorescence without settings; Mineral ID uses the same. Bands wider than about 100 cm⁻¹, such as the carbon D band, lose part of their height: use ALS for those.</p>}
        {q.method === 'poly' && <Slider label="Polynomial order" value={q.order} min={1} max={9} step={1} on={up('order')} />}
      </>)
    case 'smooth':
      return (<>
        <Select value={q.method} on={up('method')} options={[['savgol', 'Savitzky–Golay'], ['moving', 'Moving average']]} />
        <Slider label="Window (points)" value={q.window} min={3} max={51} step={2} on={up('window')} />
        {q.method === 'savgol' && <Slider label="Polynomial order" value={q.order} min={1} max={5} step={1} on={up('order')} />}
      </>)
    case 'normalize':
      return <Select value={q.method} on={up('method')} options={[['minmax', 'Min–Max (0–1)'], ['vector', 'Vector (L2)'], ['area', 'Area'], ['snv', 'Standard normal variate (SNV)']]} />
    case 'continuum':
      return (<>
        <Select value={q.as} on={up('as')} options={[['depth', 'Band depth, 1 − R/Rc (bands point up)'], ['ratio', 'Ratio R/Rc (bands point down)']]} />
        <p className="text-[11px] text-slate-500">Divides reflectance by its upper convex hull (Clark & Roush 1984). Band depth is what Peaks works on.</p>
      </>)
    case 'derivative':
      return (<>
        <Select value={String(q.order)} on={v => up('order')(+v)} options={[['1', 'First derivative'], ['2', 'Second derivative']]} />
        <Slider label="Savitzky–Golay window (points)" value={q.window} min={5} max={51} step={2} on={up('window')} />
      </>)
    case 'convert':
      return (<>
        <Select value={q.mode} on={up('mode')} options={[['t2a', 'Transmittance → absorbance'], ['a2t', 'Absorbance → %transmittance'], ['nm2shift', 'Wavelength (nm) → Raman shift'], ['nm2wn', 'Wavelength (nm) → wavenumber']]} />
        {q.mode === 'nm2shift' && (
          <label className="flex items-center justify-between gap-2 text-xs">Laser (nm)
            <NumField min={1} className="field !w-24" value={q.laser} onValue={v => up('laser')(v)} />
          </label>
        )}
      </>)
    case 'resample':
      return (
        <label className="flex items-center justify-between gap-2 text-xs">Step (x units)
          <NumField step={um ? 0.001 : 0.1} min={um ? 0.0001 : 0.001} className="field !w-24" value={q.step} onValue={v => up('step')(v)} />
        </label>
      )
    case 'shift':
      return (<>
        <Slider label="Offset added to x" value={q.dx} min={um ? -0.05 : -30} max={um ? 0.05 : 30} step={um ? 0.001 : 0.1} fmt={v => v.toFixed(um ? 3 : 1)} on={up('dx')} />
        <p className="text-[11px] text-slate-500">{um ? 'Calibrate against a wavelength standard.' : 'Calibrate against a standard, e.g. Si at 520.7 cm⁻¹.'}</p>
      </>)
  }
}

/** Offers the conversion when an FTIR spectrum looks like transmittance (shown where it matters). */
export function TransmittanceHint() {
  const st = useStore(), a = useActive()
  if (!a || !looksTransmittance(a)) return null
  return (
    <p className="rounded-md bg-amber-50 p-1.5 text-xs text-amber-800 dark:bg-amber-950/50 dark:text-amber-300">
      This spectrum looks like transmittance (bands point down). Mineral ID, peak fitting and H₂O need absorbance.{' '}
      <button className="font-semibold underline" onClick={() => st.setPipeline(a.id, [newStep('convert', a.x), ...a.pipeline])}>Convert to absorbance</button>
    </p>
  )
}

/** Absorption bands point down in reflectance: peak finding and fitting need band depths. */
export function ContinuumHint() {
  const st = useStore(), a = useActive()
  if (!a || a.technique !== 'vnir' || continuumOf(a) === 'depth') return null
  const on = () => {
    const i = a.pipeline.findIndex(s => s.type === 'continuum'), step = { ...newStep('continuum', a.x), enabled: true }
    st.setPipeline(a.id, i < 0 ? [...a.pipeline, step] : a.pipeline.map((s, k) => (k === i ? { ...step, id: s.id } : s)))
  }
  return (
    <p className="rounded-md bg-amber-50 p-1.5 text-xs text-amber-800 dark:bg-amber-950/50 dark:text-amber-300">
      Absorption bands point down in reflectance, so peaks cannot be found yet.{' '}
      <button className="font-semibold underline" onClick={on}>Remove the continuum</button>
    </p>
  )
}

export default function Preprocess() {
  const st = useStore()
  const a = useActive()
  if (!a) return <p className="text-xs text-slate-500">Load a spectrum to start preprocessing.</p>
  const setStep = (id: string, p: Partial<Step>) => st.setPipeline(a.id, a.pipeline.map(s => (s.id === id ? { ...s, ...p } : s)))

  const loadPreset = async (f: File) => {
    try {
      const steps = readSteps(parseJson(await f.text())?.steps, a.x)
      if (!steps) throw new Error('Not a Wavenum preset')
      st.setPipeline(a.id, steps)
    } catch (e) { st.fail(e) }
  }

  return (
    <div className="space-y-2">
      <TransmittanceHint />
      {a.pipeline.map((step, i) => (
        <div key={step.id} className={`card space-y-1.5 ${step.enabled ? '' : 'opacity-60'}`}>
          <label className="flex items-center gap-2 text-xs font-semibold">
            <input type="checkbox" checked={step.enabled} onChange={e => setStep(step.id, { enabled: e.target.checked })} />
            {i + 1}. {STEP_LABEL[step.type]}
          </label>
          <Params step={step} set={params => setStep(step.id, { params, enabled: true })} />
        </div>
      ))}
      <div className="grid grid-cols-2 gap-1">
        <button className="btn" disabled={!st.history.length} onClick={st.undo} title={`Undo the last change (${MOD}Z)`}>Undo</button>
        <button className="btn" disabled={st.spectra.filter(s => s.technique === a.technique).length < 2} title="Give every spectrum of this technique these steps (Undo reverts all of them)" onClick={st.applyToAll}>Batch apply to all</button>
        <button className="btn" onClick={() => download('wavenum_preset.json', JSON.stringify({ app: 'Wavenum', steps: a.pipeline.map(({ id, ...s }) => s) }, null, 2), 'application/json')}>Save preset</button>
        <label className="btn cursor-pointer">Load preset
          <input type="file" accept=".json" className="hidden" onChange={e => { if (e.target.files?.[0]) loadPreset(e.target.files[0]); e.target.value = '' }} />
        </label>
      </div>
      <p className="text-[11px] text-slate-500">Steps run top to bottom on the raw data, which is never modified. Reorder or remove steps in the left sidebar.</p>
    </div>
  )
}
