// Number input that lets the field be empty or half-typed while editing. Author: Kishan Tiwari
import { useState, type InputHTMLAttributes } from 'react'

const kept = new Map<string, unknown>()
/** useState that outlives the tab: panels unmount when another tab is picked, their settings should not be lost. */
export function useKept<T>(key: string, initial: T) {
  const [v, setV] = useState<T>(kept.has(key) ? kept.get(key) as T : initial)
  return [v, (n: T) => { kept.set(key, n); setV(n) }] as const
}

type P = Omit<InputHTMLAttributes<HTMLInputElement>, 'value' | 'onChange' | 'type'> & { value: number | string; onValue: (v: number) => void }

/** Reports only complete numbers; an empty field shows empty (not "0") until it loses focus, and on leaving, a value outside min/max is pulled into range. */
export function NumField({ value, onValue, onBlur, ...p }: P) {
  const [draft, setDraft] = useState<string | null>(null)
  return (
    <input type="number" {...p} value={draft ?? value}
      onChange={e => { const s = e.target.value; setDraft(s); if (s !== '' && Number.isFinite(+s)) onValue(+s) }}
      onBlur={e => {
        setDraft(null)
        const v = +value, lo = p.min != null ? +p.min : -Infinity, hi = p.max != null ? +p.max : Infinity
        if (Number.isFinite(v) && (v < lo || v > hi)) onValue(Math.min(hi, Math.max(lo, v)))
        onBlur?.(e)
      }} />
  )
}
