// How often a match like this one was right in tests, and the group the mineral belongs to. Author: Kishan Tiwari
import type { Match, Technique } from './store'
import list from './mineral_groups.txt?raw'

const GROUP = new Map(list.trim().split('\n').flatMap(l => { const [g, v] = l.split(': '); return v.trim().split(' ').map(k => [k, g.trim()] as const) }))

// Logistic curves on the score and its lead over the next mineral (points, -4 to 10): constant, score, lead; first for the
// mineral, then for its group when two of the first five candidates belong to it. From 942 Raman (324 of shocked meteorites), 602 FTIR,
// 800 reflectance and 300 calculated XRD searches without the specimen itself; manuscript/validation/chance_fit.py
const CURVE: Partial<Record<Technique, number[][]>> = {
  raman: [[-3.58, 0.053, 0.13], [-1.6, 0.054, 0.07]],
  ftir: [[-6.57, 0.063, 0.45], [-20.8, 0.286, 0.03]],
  vnir: [[-18.78, 0.189, 0.38], [-12.21, 0.156, 0.14]],
  xrd: [[-7.79, 0.087, 0.26], [-9.52, 0.134, 0.27]],
}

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
