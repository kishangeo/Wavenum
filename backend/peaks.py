"""Peak finding and Gaussian / Lorentzian / Voigt fitting.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
"""

import time

import numpy as np
from scipy.optimize import leastsq
from scipy.signal import find_peaks, peak_widths
from scipy.special import wofz

PROFILES = ('gaussian', 'lorentzian', 'voigt')


def find(x, y, prominence=0.05, height=0.0, distance=10.0):
    """prominence/height are fractions of the spectrum's intensity range; distance is in x units."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x, kind='stable'); x, y = x[o], y[o]  # FTIR axes run high to low
    rng = float(y.max() - y.min()) or 1.0
    step = float(np.median(np.abs(np.diff(x)))) or 1.0
    idx, _ = find_peaks(y, prominence=prominence * rng, height=y.min() + height * rng,
                        distance=max(1, round(distance / step)))
    w = peak_widths(y, idx, rel_height=0.5)[0] * (x[idx + 1] - x[idx - 1]) / 2  # the spacing at the peak: axes can be uneven
    return [dict(x=float(x[i]), y=float(y[i]), fwhm=float(wi)) for i, wi in zip(idx, w)]


def fit(x, y, centers, profile='lorentzian', xmin=None, xmax=None, max_shift=None):
    """Fit one profile per centre plus a linear background over [xmin, xmax].

    max_shift: limit on how far each centre may move from the given one (SpecXY-style), instead of the default window."""
    if profile not in PROFILES:
        raise ValueError(f'Unknown profile {profile}')
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x, kind='stable'); x, y = x[o], y[o]  # FTIR axes run high to low
    m = (x >= (xmin if xmin is not None else -np.inf)) & (x <= (xmax if xmax is not None else np.inf))
    x, y = x[m], y[m]
    centers = sorted(c for c in centers if len(x) and x[0] <= c <= x[-1])
    if not centers:
        raise ValueError('No peaks inside the fit range')
    if len(x) < 4 * len(centers) + 2:
        raise ValueError('Too few data points in the fit range')
    step = float(np.median(np.diff(x)))
    span = x[-1] - x[0]
    starts, wins = [], []
    for c in centers:
        gaps = [abs(c - o) for o in centers if o != c]
        sig = min(max(3 * step, span / 50), (max(min(gaps) / 2, step) if gaps else span))
        starts.append((c, sig, max(float(np.interp(c, x, y) - y.min()), 1e-9)))
        wins.append(max_shift if max_shift else max(3 * sig, 5 * step))
    # From one start, 16 % of the fits of several overlapping peaks stopped in a poorer minimum (730 simulated spectra);
    # with a narrower start and one with the widths read from the data, 3 %.
    read = [(c, min(_half_width(x, y, c), 1.5 * s), h) for c, s, h in starts]
    go = lambda st, effort: _solve(x, y, centers, profile, st, wins, effort)
    a = go(starts, 10)
    for b in (go([(c, s / 3, h) for c, s, h in starts], 10), go(read, 10)):
        if b[0]['r2'] > a[0]['r2'] + 1e-6 * (1 - a[0]['r2']):
            a = b
    best, p, settled = a
    if not settled:  # the full effort only for the better one: a poor start can creep on for many seconds
        more = go([(c, s, a / (2.5 * s)) for c, s, a in p[2:].reshape(-1, 3)], 100)[0]
        best = more if more['r2'] > best['r2'] else best
    # hardly better than a straight line (peaks as high as the noise gain about 0.02, a dip under 0.001)
    dx, dy = x - x.mean(), y - y.mean()
    total = float(dy @ dy)
    left = total - float(dx @ dy) ** 2 / float(dx @ dx)
    if left > 1e-12 * total and (1 - best['r2']) * total > 0.999 * left:
        raise ValueError('No band that points up was found at the marked positions. Convert transmittance to absorbance, or mark other peaks.')
    return best


def _half_width(x, y, c):
    """Half the width of the band at c, at half its height above the median, on its steeper side."""
    i = int(np.argmin(abs(x - c)))
    j = max(0, i - 3)
    i = a = b = j + int(np.argmax(y[j:i + 4]))
    half = (y[i] + np.median(y)) / 2
    while a > 0 and y[a] > half:
        a -= 1
    while b < len(x) - 1 and y[b] > half:
        b += 1
    return float(max(min(x[i] - x[a], x[b] - x[i]), np.median(np.diff(x))))


def _shape(profile, x, c, s, a):
    """Gaussian / Lorentzian / Voigt (gamma = sigma, as in lmfit) with amplitude = area."""
    if profile == 'gaussian':
        return a / (s * np.sqrt(2 * np.pi)) * np.exp(-((x - c) ** 2) / (2 * s * s))
    if profile == 'lorentzian':
        return a / np.pi * s / ((x - c) ** 2 + s * s)
    return a * wofz((x - c + 1j * s) / (s * np.sqrt(2))).real / (s * np.sqrt(2 * np.pi))


def _height_fwhm(profile, s, a):
    if profile == 'gaussian':
        return a / (s * np.sqrt(2 * np.pi)), 2.3548200 * s
    if profile == 'lorentzian':
        return a / (np.pi * s), 2 * s
    return a * wofz(1j / np.sqrt(2)).real / (s * np.sqrt(2 * np.pi)), 1.0692 * s + np.sqrt(0.8664 * s * s + 5.545083 * s * s)


def _jac(profile, xs, p):
    """d model / d p for p = [slope, intercept, (center, sigma, area) per peak], exact."""
    n = (len(p) - 2) // 3
    J = np.empty((len(xs), len(p)))
    J[:, 0], J[:, 1] = xs, 1
    for i in range(n):
        c, sg, a = p[2 + 3 * i:5 + 3 * i]
        d = xs - c
        if profile == 'gaussian':
            g = np.exp(-d * d / (2 * sg * sg)) / (sg * np.sqrt(2 * np.pi))
            J[:, 2 + 3 * i], J[:, 3 + 3 * i], J[:, 4 + 3 * i] = a * g * d / sg ** 2, a * g * (d * d / sg ** 3 - 1 / sg), g
        elif profile == 'voigt':  # w'(z) = -2 z w(z) + 2i / sqrt(pi)
            z = (d + 1j * sg) / (sg * np.sqrt(2))
            w = wofz(z)
            dw = -2 * z * w + 2j / np.sqrt(np.pi)
            k = 1 / (sg * np.sqrt(2 * np.pi))
            J[:, 2 + 3 * i] = a * k * (dw * (-1 / (sg * np.sqrt(2)))).real
            J[:, 3 + 3 * i] = a * k * ((dw * (-d / (sg * sg * np.sqrt(2)))).real - w.real / sg)
            J[:, 4 + 3 * i] = k * w.real
        else:
            D = d * d + sg * sg
            J[:, 2 + 3 * i], J[:, 3 + 3 * i], J[:, 4 + 3 * i] = a / np.pi * sg * 2 * d / D ** 2, a / np.pi * (d * d - sg * sg) / D ** 2, sg / (np.pi * D)
    return J


def _errors(profile, xs, residual, p, lo, hi):
    """Standard errors of each peak's center, height, FWHM and area from the covariance matrix s^2 (J'J)^-1, with s^2
    the residual variance: they hold for independent noise and the right number of peaks. None where a parameter
    stopped at its limit (its error is then not defined) or the data do not constrain the peak at all."""
    p, lo, hi = (np.asarray(v, float) for v in (p, lo, hi))
    J = _jac(profile, xs, p)
    size = np.sqrt((J ** 2).sum(0))
    free = size > 0
    for i in range(2, len(p), 3):
        free[i] &= min(p[i] - lo[i], hi[i] - p[i]) > 1e-3 * (hi[i] - lo[i])
        free[i + 1] &= lo[i + 1] * 1.001 < p[i + 1] < hi[i + 1] * 0.999
        free[i + 2] &= p[i + 2] > 0
    k = np.flatnonzero(free)
    cov = np.full((len(p), len(p)), np.nan)
    try:
        A = J[:, k] / size[k]
        cov[np.ix_(k, k)] = np.linalg.inv(A.T @ A) / np.outer(size[k], size[k]) * float((residual ** 2).sum()) / max(len(xs) - len(k), 1)
    except np.linalg.LinAlgError:
        pass
    out = []
    for i in range(2, len(p), 3):
        c, s, a = i, i + 1, i + 2
        h, w = _height_fwhm(profile, p[s], p[a])
        g = np.array([-h / p[s], h / p[a] if p[a] > 0 else np.nan])
        var = dict(center=cov[c, c], height=g @ cov[np.ix_([s, a], [s, a])] @ g, fwhm=cov[s, s] * (w / p[s]) ** 2, area=cov[a, a])
        lost = var['area'] > (100 * p[a]) ** 2  # no peak to speak of
        out.append({q: float(np.sqrt(v)) if v >= 0 and not (lost and q != 'area') else None for q, v in var.items()})
    return out


def _solve(xs, ys, cs, profile, starts, wins, effort):
    """Least squares straight on scipy, with exact derivatives. lmfit, used before, gives the same result but took up to
    95 % of the time for itself, and it fails when two requests fit at the same moment (it parses expressions).
    starts: (center, sigma, height) per peak; wins: how far each centre may move; effort: evaluations per parameter.
    Returns the fit, its parameters and whether it settled."""
    n = len(cs)
    step = float(np.median(np.diff(xs)))
    span = xs[-1] - xs[0]
    lo, hi, p0 = [-np.inf, -np.inf], [np.inf, np.inf], [0.0, float(ys.min())]
    for c, (c0, sig, h), w in zip(cs, starts, wins):
        sig = min(max(sig, step / 4), span / 2)
        lo += [c - w, step / 4, 0]
        hi += [c + w, span / 2, np.inf]
        p0 += [min(max(c0, c - w), c + w), sig, h * sig * 2.5]

    def model(p):
        return p[0] * xs + p[1] + sum(_shape(profile, xs, *p[2 + 3 * i:5 + 3 * i]) for i in range(n))

    # lmfit's method: Levenberg-Marquardt on unbounded variables u, bounds by the MINUIT transforms
    # (lo + (sin u + 1)(hi - lo)/2, or lo - 1 + sqrt(u^2 + 1) for a lower bound only). The trust-region
    # solvers with hard bounds stopped in poorer minima about half the time.
    lo, hi = np.array(lo), np.array(hi)
    two, one = np.isfinite(lo) & np.isfinite(hi), np.isfinite(lo) & ~np.isfinite(hi)

    def par(u):
        q = u.copy()
        q[two] = lo[two] + (np.sin(u[two]) + 1) * (hi[two] - lo[two]) / 2
        q[one] = lo[one] - 1 + np.sqrt(u[one] ** 2 + 1)
        return q

    def dpar(u):
        g = np.ones_like(u)
        g[two] = np.cos(u[two]) * (hi[two] - lo[two]) / 2
        g[one] = u[one] / np.sqrt(u[one] ** 2 + 1)
        return g

    q0 = np.array(p0, float)
    u0 = q0.copy()
    u0[two] = np.arcsin(np.clip(2 * (q0[two] - lo[two]) / (hi[two] - lo[two]) - 1, -1, 1))
    u0[one] = np.sqrt(np.maximum(q0[one] - lo[one] + 1, 1) ** 2 - 1)
    u, _, _, _, ier = leastsq(lambda u: model(par(u)) - ys, u0, Dfun=lambda u: _jac(profile, xs, par(u)) * dpar(u),
                maxfev=effort * (len(p0) + 1), full_output=True)  # full_output: no warning at maxfev
    p = par(u)
    best = model(p)
    ss_tot = float(((ys - ys.mean()) ** 2).sum()) or 1.0
    r2 = 1 - float(((ys - best) ** 2).sum()) / ss_tot
    table, err = [], _errors(profile, xs, ys - best, p, lo, hi)
    for i in range(n):
        c, sg, a = p[2 + 3 * i:5 + 3 * i]
        h, fw = _height_fwhm(profile, sg, a)
        table.append(dict(center=float(c), height=float(h), fwhm=float(fw), area=float(a), r2=r2, err=err[i]))
    bg = p[0] * xs + p[1]
    return dict(x=xs.tolist(), fit=best.tolist(), residual=(ys - best).tolist(), background=bg.tolist(),
                components=[(_shape(profile, xs, *p[2 + 3 * i:5 + 3 * i]) + bg).tolist() for i in range(n)],
                table=table, r2=r2, profile=profile), p, ier in (1, 2, 3, 4)


def _mc_run(job):
    """One Monte Carlo run: bounded effort (an unconverged run just scores a lower R2)."""
    xs, ys, cs, profile, starts, max_shift = job
    try:
        return _solve(xs, ys, cs, profile, starts, [max_shift] * len(cs), 100)[0]
    except Exception:
        return None


def mc_fit(x, y, centers, profile='lorentzian', xmin=None, xmax=None, runs=100, max_shift=5.0, seed=1, base=True, budget=None):
    """Monte Carlo peak deconvolution (after SpecXY, Gies et al. 2024): repeat the fit from random starts
    (centre within +-max_shift, width x0.5-2, height x0.5-1.5) and return every run plus the best fit, so the
    spread of equally good solutions can be seen. Run 0 uses the ordinary start values; base=False skips it
    (later batches of a run split over several requests). budget: stop starting new runs after this many
    seconds and return the runs done so far (the website's requests have a time limit)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x, kind='stable'); x, y = x[o], y[o]  # FTIR axes run high to low
    m = (x >= (xmin if xmin is not None else -np.inf)) & (x <= (xmax if xmax is not None else np.inf))
    xs, ys = x[m], y[m]
    first = fit(xs, ys, centers, profile, max_shift=max_shift) if base else None
    cs = sorted(c for c in centers if len(xs) and xs[0] <= c <= xs[-1])
    if not cs:
        raise ValueError('No peaks inside the fit range')
    step = float(np.median(np.diff(xs)))
    span = xs[-1] - xs[0]
    rng = np.random.default_rng(seed)
    jobs = []
    for _ in range(int(runs) - (1 if base else 0)):
        starts = []
        for c in cs:
            gaps = [abs(c - o) for o in cs if o != c]
            sig = min(max(3 * step, span / 50), (max(min(gaps) / 2, step) if gaps else span))
            c0 = c + rng.uniform(-max_shift, max_shift)
            h = max(float(np.interp(c0, xs, ys) - ys.min()), 1e-9)
            starts.append((c0, sig * rng.uniform(0.5, 2), h * rng.uniform(0.5, 1.5)))
        jobs.append((xs, ys, cs, profile, starts, max_shift))
    t0 = time.monotonic()
    results = []
    for j in jobs:  # ~0.1-3 s each; worker processes cost more than they save
        if budget and results and time.monotonic() - t0 > budget:
            break
        results.append(_mc_run(j))
    bare = lambda t: [{q: v for q, v in r.items() if q != 'err'} for r in t]  # the runs' own spread is what counts there
    out = [dict(r2=first['r2'], table=bare(first['table']))] if first else []
    best = first
    for r in results:
        if r is None:
            continue
        out.append(dict(r2=r['r2'], table=bare(r['table'])))
        if best is None or r['r2'] > best['r2']:
            best = r
    if best is None:
        raise ValueError('No Monte Carlo run converged')
    return dict(best=best, runs=out, centers=cs, max_shift=max_shift)


if __name__ == '__main__':  # self-check
    xs = np.linspace(300, 600, 601)

    def lor(c, h, w):
        return h / (1 + ((xs - c) / (w / 2)) ** 2)

    ys = lor(464, 100, 8) + lor(500, 40, 12) + 5 + np.random.default_rng(0).normal(0, 0.3, xs.size)
    pk = find(xs, ys, prominence=0.1, distance=10)
    assert [round(p['x']) for p in pk] == [464, 500], pk
    r = fit(xs, ys, [p['x'] for p in pk], 'lorentzian')
    t = r['table']
    assert abs(t[0]['center'] - 464) < 0.2 and abs(t[0]['fwhm'] - 8) < 0.5 and abs(t[1]['fwhm'] - 12) < 1, t
    assert r['r2'] > 0.995
    # standard errors: the values miss the truth by a few of them at most; none for a peak that is not there
    e = t[0]['err']
    assert abs(t[0]['center'] - 464) < 4 * e['center'] < 0.1 and abs(t[0]['fwhm'] - 8) < 4 * e['fwhm'] < 0.2, t
    down = fit(xs, ys - 60 * np.exp(-((xs - 560) / 8) ** 2), [464, 500, 560], 'lorentzian')['table']
    assert down[2]['err']['center'] is None and down[0]['err']['center'], down
    small = fit(xs, ys * 1e-9, [464, 500], 'lorentzian')['table'][0]['err']  # the same whatever the intensity unit
    assert abs(small['center'] / e['center'] - 1) < 0.01, small
    mc = mc_fit(xs, ys, [462, 502], 'lorentzian', runs=20, max_shift=6)
    assert 'err' in mc['best']['table'][0] and 'err' not in mc['runs'][0]['table'][0]
    assert len(mc['runs']) >= 15 and mc['best']['r2'] >= r['r2'] - 1e-6
    cs = [run['table'][0]['center'] for run in mc['runs']]
    assert max(cs) - min(cs) < 1 and all(abs(run['table'][1]['center'] - 502) <= 6 + 1e-9 for run in mc['runs'])
    # the first start alone stops at R2 = 0.937 here
    stuck = lor(378, 36, 15) + lor(392, 78, 3) + lor(508, 90, 15) + lor(525, 81, 5)
    assert fit(xs, stuck, [377, 390, 506, 525], 'lorentzian')['r2'] > 0.9999
    assert fit(xs, ys, [464, 464.1, 500], 'lorentzian')['r2'] > 0.99  # two marks on one band
    for args, says in (((xs, -ys, [464]), 'points up'), ((xs, ys, [464], 'lorentzian', 700), 'inside the fit range')):
        try:
            fit(*args)
            raise SystemExit('fitted: ' + says)
        except ValueError as e:
            assert says in str(e), e
    for prof in ('gaussian', 'voigt'):
        assert fit(xs, ys, [464, 500], prof)['r2'] > 0.9
    nb = mc_fit(xs, ys, [462, 502], 'lorentzian', runs=5, max_shift=6, seed=2, base=False)
    assert len(nb['runs']) == 5 and nb['best']['r2'] > 0.99
    # FTIR order (high to low x) with a region gives the same fit
    rd = fit(xs[::-1], ys[::-1], [464, 500], 'lorentzian', xmin=400)
    assert abs(rd['table'][0]['center'] - t[0]['center']) < 0.01, rd['table']
    assert len(mc_fit(xs[::-1], ys[::-1], [462, 502], 'lorentzian', xmin=400, runs=3, max_shift=6)['runs']) >= 2
    print('peaks ok')
    # fast Monte Carlo path converges for every profile
    for prof in ('gaussian', 'lorentzian', 'voigt'):
        r = _mc_run((xs, ys, [464.0, 500.0], prof, [(463.0, 4.0, 90.0), (501.0, 6.0, 40.0)], 6))
        assert r and r['r2'] > 0.95, prof
