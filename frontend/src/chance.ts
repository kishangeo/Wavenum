// How often a match like this one was right in tests, and the group the mineral belongs to. Author: Kishan Tiwari
import type { Match, Technique } from './store'
import list from './mineral_groups.txt?raw'

const GROUP = new Map(list.trim().split('\n').flatMap(l => { const [g, v] = l.split(': '); return v.trim().split(' ').map(k => [k, g.trim()] as const) }))

// Logistic curves on the score and its lead over the next mineral (points, -4 to 10): constant, score, lead; first for the
// mineral, then for its group when two of the first five candidates belong to it. From 942 Raman (324 of shocked meteorites), 602 FTIR,
// 800 reflectance and 995 XRD searches (695 measured RRUFF patterns, 300 calculated ones without their own structure); manuscript/validation/chance_fit.py
const CURVE: Partial<Record<Technique, number[][]>> = {
  raman: [[-3.58, 0.053, 0.13], [-1.6, 0.054, 0.07]],
  ftir: [[-6.57, 0.063, 0.45], [-20.8, 0.286, 0.03]],
  vnir: [[-18.78, 0.189, 0.38], [-12.21, 0.156, 0.14]],
  xrd: [[-2.47, 0.031, 0.33], [1.04, 0.031, 0.31]],
}
/** What a point of score counts when the lists of several techniques are put together; tested by cross_rules.py. */
const WORTH: Partial<Record<Technique, number>> = { raman: 0.053, ftir: 0.063, vnir: 0.189, xrd: 0.087 }

/** Share of right answers among matches like the first one; needs the default weights. */
export function chance(t: Technique, ms: Match[]) {
  const c = CURVE[t], [top, next] = ms
  if (!c || !top?.peak) return null
  const lead = next ? Math.max(-4, Math.min(10, top.score - next.score)) : 10
  const [p, q] = c.map(([a, b, d]) => 1 / (1 + Math.exp(-a - b * top.score - d * lead)))
  const group = GROUP.get(top.key)
  return { p, group: group && ms.slice(0, 5).filter(m => GROUP.get(m.key) === group).length > 1 ? { name: group, p: Math.max(p, q) } : null }
}
/** "about 8 of 10" */
export const inTen = (p: number) => p > 0.95 ? 'more than 9 of 10' : p < 0.1 ? 'fewer than 1 of 10' : `about ${Math.max(1, Math.min(9, Math.round(p * 10)))} of 10`

export type Combined = { key: string; name: string; e: number; by: Partial<Record<Technique, number>> }
/** One order from the lists of several techniques. Each list counts by how many points a mineral lies behind its first one, weighted by
 * what a point is worth there (WORTH); a mineral missing from a list counts as 10 points below its last one. p: share of right answers
 * for the first mineral, by its lead. apart: even the first mineral lies far behind in some list, as in 97 % or more of the pairs of
 * spectra of different minerals and 2 to 9 % of those of one mineral (cross_agree.py). manuscript/validation/cross_rules.py, cross_fit.py: 278 pairs or triples of measured spectra. */
export function combine(lists: [Technique, Match[]][]): { rows: Combined[]; techs: Technique[]; p: number | null; apart: boolean } {
  const acc = new Map<string, Combined>()
  const used = lists.filter(([, ms]) => ms.length)
  for (const [t, ms] of used) for (const m of ms) {
    const c = acc.get(m.key) ?? { key: m.key, name: m.name, e: 0, by: {} }
    c.by[t] = Math.max(c.by[t] ?? -Infinity, m.score)
    acc.set(m.key, c)
  }
  const rows = [...acc.values()]
  for (const [t, ms] of used) {
    const v = ms.map(m => m.score), top = Math.max(...v), low = Math.min(...v) - 10
    for (const c of rows) c.e += (WORTH[t] ?? 0.06) * ((c.by[t] ?? low) - top)
  }
  rows.sort((a, b) => b.e - a.e)
  const tested = used.length > 1 && used.every(([t]) => t === 'raman' || t === 'ftir' || t === 'xrd')
  return { rows, techs: used.map(([t]) => t), apart: used.length > 1 && rows[0].e < -1.25, p: tested && rows.length > 1 ? 1 / (1 + Math.exp(-0.06 - 2.09 * Math.min(2, rows[0].e - rows[1].e))) : null }
}
