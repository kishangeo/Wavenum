// Number input that lets the field be empty or half-typed while editing. Author: Kishan Tiwari
import { useState, type InputHTMLAttributes } from 'react'

type P = Omit<InputHTMLAttributes<HTMLInputElement>, 'value' | 'onChange' | 'type'> & { value: number | string; onValue: (v: number) => void }

/** Reports only complete numbers; an empty field shows empty (not "0") until it loses focus. */
export function NumField({ value, onValue, onBlur, ...p }: P) {
  const [draft, setDraft] = useState<string | null>(null)
  return (
    <input type="number" {...p} value={draft ?? value}
      onChange={e => { const s = e.target.value; setDraft(s); if (s !== '' && Number.isFinite(+s)) onValue(+s) }}
      onBlur={e => { setDraft(null); onBlur?.(e) }} />
  )
}
