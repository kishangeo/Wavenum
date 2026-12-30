// X-ray radiation of a pattern: a tube, or any other wavelength (synchrotron). Author: Kishan Tiwari
import { NumField } from './NumField'
import { TUBES } from './store'

export function Radiation({ wl, onWl, title }: { wl: number; onWl: (wl: number) => void; title?: string }) {
  const known = TUBES.some(t => t[1] === wl)
  return (
    <span className="flex items-center gap-1" title={title}>
      {!known && <NumField className="field !w-24" aria-label="Wavelength (Å)" step={0.0001} min={0.1} max={3} value={wl} onValue={v => { if (v >= 0.1 && v <= 3) onWl(v) }} />}
      <select className={`field ${known ? '!w-44' : '!w-24'}`} aria-label="Radiation" value={known ? wl : 0} onChange={e => onWl(+e.target.value || 0.5)}>
        {TUBES.map(([n, v]) => <option key={n} value={v}>{n} ({v} Å)</option>)}
        <option value={0}>Other (Å)</option>
      </select>
    </span>
  )
}
