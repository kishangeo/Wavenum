"""Library search: cosine + Pearson + shift-tolerant peak matching, optional two-phase mixture check.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
"""
from itertools import combinations

import numpy as np
from pybaselines import Baseline
from scipy.ndimage import uniform_filter1d
from scipy.optimize import nnls
from scipy.signal import find_peaks

import library as L
from processing import background

# Wavelength the XRD library was computed at: pymatgen's 'CuKa', the weighted K-alpha average.
CU_KA = 1.54184
PREFILTER = 300  # ponytail: peak scoring only for the best N by first-pass score; raise if recall matters
POOL, SECOND, FIRST = 12, 5, 3  # mixture check: phases of the sample, phases of each residual, phases subtracted


def peak_score(sample, ref, tol):
    """sample/ref: arrays [[pos, intensity], ...]. Intensity-weighted fraction of ref peaks found in
    the sample and of sample peaks explained by the ref, combined as a harmonic mean.
    Returns (score 0-1, [[sample_pos, ref_pos], ...])."""
    if len(sample) == 0 or len(ref) == 0:
        return 0.0, []
    d = np.abs(sample[:, None, 0] - ref[None, :, 0])
    hit = d <= tol
    a = ref[hit.any(0), 1].sum() / ref[:, 1].sum()
    b = sample[hit.any(1), 1].sum() / sample[:, 1].sum()
    pairs = [[float(sample[d[:, j].argmin(), 0]), float(ref[j, 0])] for j in np.flatnonzero(hit.any(0))]
    return (2 * a * b / (a + b) if a + b else 0.0), pairs


def _sample_peaks(x, y, n=15):
    rng = (y.max() - y.min()) or 1.0
    idx, pr = find_peaks(y, prominence=0.04 * rng)
    keep = np.argsort(pr['prominences'])[::-1][:n]
    return np.array(sorted([x[idx[k]], y[idx[k]] - y.min()] for k in keep)).reshape(-1, 2)


def _combine(cos, pear, peak, w):
    tot = sum(w) or 1.0
    return 100 * (w[0] * cos + w[1] * max(pear, 0) + w[2] * peak) / tot


def _match_spectra(x, y, technique, lib_ids, tol, w, peaks):
    g = L.grid(technique)
    r = L.to_grid(x, y, technique)
    if r is None:
        raise ValueError('Spectrum does not overlap the library range')
    row, lo, hi = r
    q = row.astype(np.float32) / 255
    i0, i1 = np.searchsorted(g, lo), np.searchsorted(g, hi) + 1
    sp = peaks if peaks is not None else _sample_peaks(g[i0:i1], q[i0:i1])
    # Blur sample and references over ~the tolerance window so that the correlation scores
    # survive calibration drift instead of collapsing on sharp, slightly shifted peaks.
    blur = 2 * max(1, round(tol / 2 / L.GRIDS[technique][2])) + 1
    q = q.copy()
    q[i0:i1] = uniform_filter1d(q[i0:i1], blur, mode='nearest')
    c1, c2 = np.concatenate([[0], np.cumsum(q)]), np.concatenate([[0], np.cumsum(q * q)])
    cands = []
    libs = {lid: L.load(lid) for lid in lib_ids}  # once: L.load checks the file on disk at every call
    for lid in lib_ids:
        meta, M = libs[lid]
        if meta['kind'] != 'spectra' or meta['technique'] != technique:
            continue
        ent = meta['entries']
        Mf = uniform_filter1d(M[:, i0:i1].astype(np.float32) / 255, blur, axis=1, mode='nearest')
        # overlap of each entry's valid range with the sample's
        a = np.maximum(np.searchsorted(g, [e['lo'] for e in ent]), i0)
        b = np.minimum(np.searchsorted(g, [e['hi'] for e in ent]) + 1, i1)
        n = np.maximum(b - a, 0).astype(np.float32)
        sq, sqq = c1[b] - c1[a], c2[b] - c2[a]          # sample sums over each overlap
        # reference sums over the same overlap as the sample sums, or the blur leaks reference
        # intensity outside it and cosine/Pearson can exceed 1 (wide tolerance)
        part = np.flatnonzero((a > i0) | (b < i1))  # only rows that do not cover the whole sample range
        if len(part):
            j = np.arange(i0, i1)
            Mf[part] *= (j >= a[part, None]) & (j < b[part, None])
        sm, smm, smq = Mf.sum(1, dtype=np.float64), np.einsum('ij,ij->i', Mf, Mf, dtype=np.float64), Mf @ q[i0:i1]
        with np.errstate(divide='ignore', invalid='ignore'):
            cos = smq / np.sqrt(smm * sqq)
            pear = (n * smq - sm * sq) / np.sqrt((n * smm - sm ** 2) * (n * sqq - sq ** 2))
        # a very wide blur flattens rows and the Pearson denominator cancels: keep both in [-1, 1]
        cos, pear = np.clip(cos, -1, 1), np.clip(pear, -1, 1)
        ok = (n >= max(100, 0.25 * (i1 - i0))) & np.isfinite(cos) & np.isfinite(pear)
        for k in np.flatnonzero(ok):
            cands.append((float(cos[k]), float(pear[k]), lid, int(k)))
    cands.sort(key=lambda c: -(w[0] * c[0] + w[1] * max(c[1], 0)))
    out = []
    # with no weight on the correlations there is no first-pass ranking: score the peaks of every candidate
    for cos, pear, lid, k in (cands[:PREFILTER] if w[0] + w[1] > 0 else cands):
        meta, M = libs[lid]
        e = meta['entries'][k]
        rp = np.array([p for p in e['peaks'] if lo <= p[0] <= hi]).reshape(-1, 2)
        sps = sp[(sp[:, 0] >= e['lo']) & (sp[:, 0] <= e['hi'])] if len(sp) else sp
        ps, pairs = peak_score(sps, rp, tol)
        # reference is shown only where it overlaps the sample
        j0, j1 = max(np.searchsorted(g, e['lo']), i0), min(np.searchsorted(g, e['hi']) + 1, i1)
        out.append(dict(name=e['name'], formula=e['formula'], system=e['system'], info=e['info'],
                        library=meta['title'], score=_combine(cos, pear, ps, w), cosine=cos, pearson=pear,
                        peak=ps, pairs=pairs, ref_peaks=e['peaks'],
                        # part of the sample's signal (squared) that this reference does not cover: not compared
                        outside=round(float(1 - (c2[j1] - c2[j0]) / (c2[-1] or 1)), 3), _lid=lid, _k=k, _range=(j0, j1)))
    return out, g, q, (i0, i1)


def _col(t, rng, blur):
    """Reference row of a candidate over the sample range, blurred like the sample."""
    row = L.load(t['_lid'])[1][t['_k'], rng[0]:rng[1]].astype(float) / 255
    return uniform_filter1d(row, blur, mode='nearest')


def _mixture(res, g, rng, x, y, technique, lib_ids, tol, w):
    """Two-phase check. Candidates: the best phases of the sample plus the best phases of what each of
    the three best single phases leaves unexplained. Every pair is fitted by non-negative least squares
    and scored like a single reference (cosine, Pearson, peaks) with the fitted sum as the reference;
    the best pair is compared with the best single phase."""
    i0, i1 = rng
    gg = g[i0:i1]
    # blurred over twice the tolerance so a small shift does not leave a fake residual
    blur = 2 * max(1, round(tol / L.GRIDS[technique][2])) + 1
    qraw = L.to_grid(x, y, technique)[0][i0:i1].astype(float) / 255
    b = uniform_filter1d(qraw, blur, mode='nearest')
    ss = float(b @ b) or 1.0
    sp = _sample_peaks(gg, qraw)
    pool = _distinct(list(res), POOL)
    first = pool[:FIRST]
    names = {t['name'].lower() for t in pool}
    cols = {}

    def col(t):
        if t['name'] not in cols:
            cols[t['name']] = _col(t, rng, blur)
        return cols[t['name']]

    def rpk(t, k=1.0):
        return [[p[0], p[1] * k] for p in t['ref_peaks'] if gg[0] <= p[0] <= gg[-1]]

    def score(fit, rp):
        nf = float(np.linalg.norm(fit) * np.linalg.norm(b))
        cos = float(fit @ b) / nf if nf else 0.0
        pear = float(np.corrcoef(fit, b)[0, 1]) if fit.std() and b.std() else 0.0
        return _combine(cos, pear, peak_score(sp, np.array(rp, float).reshape(-1, 2), tol)[0], w)

    single_r2 = single = 0.0
    for t in first:
        c = col(t)
        k, r = nnls(c[:, None], b)
        single_r2 = max(single_r2, 1 - r ** 2 / ss)
        single = max(single, score(c, rpk(t)))
        left = np.clip(b - k[0] * c, 0, None)
        if left.max() > 0.15 * b.max():
            try:
                res2 = _match_spectra(gg, left, technique, lib_ids, tol, w, None)[0]
            except ValueError:
                continue
            for t2 in _distinct(res2, SECOND):
                if t2['name'].lower() not in names:
                    names.add(t2['name'].lower())
                    pool.append(t2)
    best = None
    for t1, t2 in combinations(pool, 2):
        c1, c2 = col(t1), col(t2)
        k, r = nnls(np.column_stack([c1, c2]), b)
        if k.min() <= 0:
            continue
        v = score(k[0] * c1 + k[1] * c2, rpk(t1, k[0]) + rpk(t2, k[1]))
        if best is None or v > best[0]:
            best = (v, t1, t2, k, 1 - r ** 2 / ss)
    if best is None:
        return None
    v, t1, t2, k, r2 = best
    ev = []  # the peaks of each phase must be present in what the other phase leaves unexplained
    for ta, tb, kb in ((t1, t2, k[1]), (t2, t1, k[0])):
        left = np.clip(b - kb * col(tb), 0, None)
        ev.append(peak_score(_sample_peaks(gg, left), np.array(rpk(ta), float).reshape(-1, 2), tol)[0])
    f = k / k.sum()
    gain = (v - single) / 100
    return dict(r2=r2, single_r2=single_r2, gain=gain, second_peak=min(ev),
                components=[dict(name=t1['name'], fraction=float(f[0])), dict(name=t2['name'], fraction=float(f[1]))],
                likely=bool(gain > 0.04 and f.min() > 0.1 and min(ev) >= 0.6))


def _match_xrd(x, y, lib_ids, tol, w, peaks, wavelength):
    yn = (y - y.min()) / ((y.max() - y.min()) or 1.0)
    sp = peaks if peaks is not None else _sample_peaks(x, yn, n=25)
    out = []
    for lid in lib_ids:
        meta, _ = L.load(lid)
        if meta['kind'] != 'peaks' or meta['technique'] != 'xrd':
            continue
        for e in meta['entries']:
            rp = np.array(e['peaks'], float).reshape(-1, 2)
            if abs(wavelength - CU_KA) > 1e-4 and len(rp):  # re-map 2-theta via d-spacing
                s = np.sin(np.radians(rp[:, 0] / 2)) * wavelength / CU_KA
                rp = rp[s < 1]
                rp[:, 0] = 2 * np.degrees(np.arcsin(s[s < 1]))
            rp = rp[(rp[:, 0] >= x[0]) & (rp[:, 0] <= x[-1])]
            ps, pairs = peak_score(sp, rp, tol)
            out.append((ps, pairs, rp, e, meta['title']))
    out.sort(key=lambda t: -t[0])
    res = []
    for ps, pairs, rp, e, title in out[:PREFILTER]:
        ref = (rp[:, 1, None] * np.exp(-0.5 * ((x[None, :] - rp[:, 0, None]) / 0.08) ** 2)).sum(0)
        m = ref.max() or 1.0
        ref = ref / m
        cos = float(ref @ yn / (np.linalg.norm(ref) * np.linalg.norm(yn) or 1.0))
        pear = float(np.corrcoef(ref, yn)[0, 1]) if ref.std() else 0.0
        res.append(dict(name=e['name'], formula=e['formula'], system=e['system'], info=e['info'], library=title,
                        score=_combine(cos, pear, ps, w), cosine=cos, pearson=pear, peak=ps, pairs=pairs,
                        ref_peaks=rp.tolist(), ref=dict(x=x.tolist(), y=ref.tolist())))
    return res


_depths = {}  # (library, its time stamp, range) -> band depths of every reference


def _depth_rows(lid, i0, i1):
    """Band depths of every reference over the sample's range; the continuum depends on that range."""
    meta, M = L.load(lid)
    key = (lid, id(M), i0, i1)
    if key not in _depths:
        g = L.grid('vnir')
        D = np.zeros((len(M), i1 - i0), np.float32)
        for k, e in enumerate(meta['entries']):
            a, b = max(np.searchsorted(g, e['lo']), i0), min(np.searchsorted(g, e['hi']) + 1, i1)
            if b - a > 20:
                D[k, a - i0:b - i0] = L.band_depth(g[a:b], M[k, a:b])
        while len(_depths) >= 8:
            _depths.pop(next(iter(_depths)))
        _depths[key] = D
    return _depths[key]


def _match_vnir(x, y, lib_ids, tol, w, peaks, n):
    """Reflectance: compared as band depths (continuum removed over the shared range), so brightness,
    grain size and slope do not decide. Scores as for the other spectra: cosine, Pearson, band positions."""
    g = L.grid('vnir')
    r = L.to_grid(x, y, 'vnir')
    if r is None:
        raise ValueError('Spectrum does not overlap the library range (0.35-4 µm)')
    _, lo, hi = r
    i0, i1 = np.searchsorted(g, lo), np.searchsorted(g, hi) + 1
    gg = g[i0:i1]
    q = L.band_depth(gg, np.interp(gg, x, y))
    if q.max() < 0.01:
        raise ValueError('No absorption band deeper than 1 % in this spectrum, so there is nothing to identify')
    sp = peaks if peaks is not None else _sample_peaks(gg, q)
    blur = 2 * max(1, round(tol / 2 / L.GRIDS['vnir'][2])) + 1
    qb = uniform_filter1d(q, blur, mode='nearest')
    cands, m, loaded = [], i1 - i0, {}
    c1, c2 = np.concatenate([[0], np.cumsum(qb)]), np.concatenate([[0], np.cumsum(qb * qb)])
    for lid in lib_ids:
        meta, _ = L.load(lid)
        if meta['kind'] != 'spectra' or meta['technique'] != 'vnir':
            continue
        D, ent = _depth_rows(lid, i0, i1), meta['entries']
        loaded[lid] = (meta, D)  # each L.load checks the file on disk
        a = np.maximum(np.searchsorted(g, [e['lo'] for e in ent]), i0) - i0
        b = np.minimum(np.searchsorted(g, [e['hi'] for e in ent]) + 1, i1) - i0
        ok = np.flatnonzero((b - a >= max(21, 0.8 * m)) & (D.max(1) >= 0.01))
        if not len(ok):
            continue
        a, b = a[ok], b[ok]
        # all references at once; band depth is 0 at both ends of a reference, so blurring over its edge changes nothing
        B = uniform_filter1d(D[ok].astype(float), blur, axis=1, mode='nearest')
        j = np.arange(m)
        B *= (j >= a[:, None]) & (j < b[:, None])
        nn, su, suu = b - a, c1[b] - c1[a], c2[b] - c2[a]
        sv, svv, suv = B.sum(1), np.einsum('ij,ij->i', B, B), B @ qb
        with np.errstate(divide='ignore', invalid='ignore'):
            cos = suv / np.sqrt(suu * svv)
            pear = (nn * suv - su * sv) / np.sqrt((nn * suu - su ** 2) * (nn * svv - sv ** 2))
        cos, pear = np.clip(np.nan_to_num(cos), -1, 1), np.clip(np.nan_to_num(pear), -1, 1)
        cands += [(float(c), float(p), lid, int(k), int(u), int(v)) for c, p, k, u, v in zip(cos, pear, ok, a, b)]
    cands.sort(key=lambda c: -(w[0] * c[0] + w[1] * max(c[1], 0)))
    out = []
    for cos, pear, lid, k, a, b in (cands[:PREFILTER] if w[0] + w[1] > 0 else cands):
        meta, D = loaded[lid]
        e, d = meta['entries'][k], D[k].astype(float)
        rp = _sample_peaks(gg[a:b], d[a:b])
        rp[:, 1] *= 100 / (d.max() or 1.0)
        sps = sp[(sp[:, 0] >= gg[a]) & (sp[:, 0] <= gg[b - 1])] if len(sp) else sp
        ps, pairs = peak_score(sps, rp, tol)
        out.append(dict(name=e['name'], formula=e['formula'], system=e['system'], info=e['info'], library=meta['title'],
                        score=_combine(cos, pear, ps, w), cosine=cos, pearson=pear, peak=ps, pairs=pairs, ref_peaks=rp.tolist(),
                        ref=dict(x=gg[a:b].tolist(), y=(d[a:b] / (d.max() or 1.0)).round(4).tolist())))
    return dict(matches=_distinct(out, n), mixture=None, sample=dict(x=gg.tolist(), y=(q / q.max()).round(4).tolist()))


def _distinct(res, n):
    res.sort(key=lambda r: -r['score'])
    seen, top = set(), []
    for r in res:
        if r['name'].lower() not in seen:
            seen.add(r['name'].lower())
            top.append(r)
        if len(top) == n:
            break
    return top


def match(x, y, technique, lib_ids, tol=8.0, weights=(0.4, 0.2, 0.4), mixture=False, peaks=None,
          wavelength=CU_KA, n=10, auto_baseline=False):
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x)
    x, y = x[o], y[o]
    if auto_baseline and len(y) > 20 and technique != 'vnir':  # search copy only; the workspace spectrum is untouched
        y = y - (background(x, y) if technique == 'raman' else Baseline(x_data=x).asls(y, lam=1e6, p=0.01)[0])
    if technique == 'moss' and np.median(y) - y.min() > y.max() - np.median(y):
        y = y.max() - y  # transmission: absorption points down, the references point up
    peaks = np.array(peaks, float).reshape(-1, 2) if peaks else None
    if technique == 'vnir':
        return _match_vnir(x, y, lib_ids, tol, weights, peaks, n)
    if technique == 'xrd':
        return dict(matches=_distinct(_match_xrd(x, y, lib_ids, tol, weights, peaks, wavelength), n), mixture=None)
    res, g, q, rng = _match_spectra(x, y, technique, lib_ids, tol, weights, peaks)
    top = _distinct(res, n)
    mix = _mixture(res, g, rng, x, y, technique, lib_ids, tol, weights) if mixture and top else None
    for t in top:
        _, M = L.load(t.pop('_lid'))
        j0, j1 = t.pop('_range')
        ry = M[t.pop('_k'), j0:j1].astype(float)
        t['ref'] = dict(x=g[j0:j1].tolist(), y=(ry / (ry.max() or 1.0)).round(4).tolist())
    out = dict(matches=top, mixture=mix)
    if technique == 'moss':
        out['sample'] = dict(x=x.tolist(), y=((y - y.min()) / ((y.max() - y.min()) or 1.0)).round(4).tolist())
    return out


if __name__ == '__main__':
    # Self-check: scores stay within 0-100 % and correlations within [-1, 1], even for an absurd tolerance.
    from pathlib import Path
    d = np.genfromtxt(Path(__file__).parent.parent / 'samples/examples/quartz_raman.csv', delimiter=',', skip_header=1)
    libs = [l['id'] for l in L.list_libraries() if l['technique'] == 'raman']
    for tol in (8, 99999):
        ms = match(d[:, 0], d[:, 1], 'raman', libs, tol)['matches']
        assert ms and all(0 <= m['score'] <= 100 and abs(m['pearson']) <= 1 and abs(m['cosine']) <= 1 for m in ms), tol
    assert match(d[:, 0], d[:, 1], 'raman', libs, 8)['matches'][0]['name'].lower().startswith('quartz')
    strong = d[:, 1] + 30 * d[:, 1].max() * np.exp(-((d[:, 0] - 700) / 500) ** 2)  # fluorescence 30 times the bands
    assert match(d[:, 0], strong, 'raman', libs, 8, auto_baseline=True)['matches'][0]['name'].lower().startswith('quartz')
    c = np.genfromtxt(Path(__file__).parent.parent / 'samples/examples/graphite_cm_raman.csv', delimiter=',', skip_header=1)
    for m in match(c[:, 0], c[:, 1], 'raman', libs, 8, auto_baseline=True)['matches']:  # G band beyond the end of some references
        assert (m['outside'] > 0.5) == (m['ref']['x'][-1] < 1560), (m['name'], m['outside'], m['ref']['x'][-1])
    olivine = L.load('usgs_splib07_vnir')
    k = next(i for i, e in enumerate(olivine[0]['entries']) if e['info'].startswith('KI3054 Fo66'))
    r = match(L.grid('vnir')[10:431], olivine[1][k][10:431] / 255 * (1 + 0.3 * L.grid('vnir')[10:431]), 'vnir', ['usgs_splib07_vnir'], 0.02)
    assert r['matches'][0]['name'] == 'Olivine' and r['matches'][0]['score'] > 90 and max(r['sample']['y']) == 1, r['matches'][0]
    print('matching self-check OK')
