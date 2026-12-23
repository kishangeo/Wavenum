// Chooses the line shape and the number of peaks of a fit by the Bayesian information criterion (Schwarz 1978):
// a peak or a shape has to lower the misfit by more than its extra parameters are worth.
// Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import type { Fit } from './store'

export const PROFILES = ['lorentzian', 'gaussian', 'voigt'] as const
export type Found = { profile: string; centers: number[]; fit: Fit; bic: number; added: number; dropped: number }

/** Share of the points that are independent: smoothing makes neighbours agree, so their difference is then much
 *  smaller than the difference of points 15 apart. 1 for white noise. */
export function independent(r: number[]) {
  const mid = (lag: number) => r.slice(lag).map((v, i) => Math.abs(v - r[i])).sort((a, b) => a - b)[(r.length - lag) >> 1] ?? 0
  const near = mid(1), far = mid(15)
  return far > 0 ? Math.min(1, (near / far) ** 2) : 1
}
export function bic(f: Fit, share = 1) {
  const n = f.x.length, m = Math.max(2, n * share), rss = f.residual.reduce((t, v) => t + v * v, 0)
  return m * Math.log(Math.max(rss, 1e-300) / n) + (2 + 3 * f.table.length) * Math.log(m)
}

/** `fit(centers, profile)` runs the fit engine; `missed(f, centers)` gives the place of a band the fit left out.
 *  Stops after `budget` ms with the best so far. */
export async function autoFit(start: number[], fit: (centers: number[], profile: string) => Promise<Fit>, missed: (f: Fit, centers: number[]) => number | null,
                              tick: (fits: number) => void = () => {}, budget = 60000): Promise<Found & { early: boolean }> {
  const t0 = Date.now(), late = () => Date.now() - t0 > budget
  let fits = 0, early = false
  const run = async (c: number[], p: string) => { const f = await fit(c, p); tick(++fits); return f }
  const first = await Promise.all(PROFILES.map(p => run([...start], p)))
  const share = Math.max(...first.map(f => independent(f.residual))) // one value for all, or the criterion could not be compared
  const score = first.map(f => bic(f, share)), i = score.indexOf(Math.min(...score))
  let profile: string = PROFILES[i], centers = [...start], f = first[i], b = score[i], added = 0, dropped = 0
  const widest = 3 * Math.max(...f.table.map(r => r.fwhm))
  while (added < 10) {
    const m = missed(f, centers)
    if (m === null) break
    if (late()) { early = true; break }
    const c = [...centers, m].sort((p, q) => p - q), g = await run(c, profile).catch(() => null)
    // 10: very strong evidence (Kass & Raftery 1995); a much broader "peak" is a curved background
    if (!g || !(bic(g, share) < b - 10) || g.table.some(r => r.fwhm > widest)) break
    centers = c; f = g; b = bic(g, share); added++
  }
  // peaks that the data do not need, the weakest first
  while (centers.length > 1) {
    const t = f.table.map((r, j) => [r.err?.area ? r.area / r.err.area : 0, j]).sort((p, q) => p[0] - q[0])[0]
    if (t[0] * Math.sqrt(share) >= 3) break // its standard error counts every point as independent
    if (late()) { early = true; break }
    const c = f.table.filter((_, j) => j !== t[1]).map(r => r.center), g = await run(c, profile).catch(() => null)
    if (!g || !(bic(g, share) < b + 2)) break
    centers = c; f = g; b = bic(g, share); dropped++
  }
  // another shape may be better with the final peaks
  if (added || dropped) {
    if (late()) early = true
    else for (const [p, g] of await Promise.all(PROFILES.filter(p => p !== profile).map(async p => [p, await run(centers, p).catch(() => null)] as const)))
      if (g && bic(g, share) < b) { profile = p; f = g; b = bic(g, share) }
  }
  return { profile, centers, fit: f, bic: b, added, dropped, early }
}
