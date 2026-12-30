"""Library search: cosine + Pearson + shift-tolerant peak matching, optional two-phase mixture check.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
"""
import re
from pathlib import Path

import numpy as np
from pybaselines import Baseline
from scipy.ndimage import uniform_filter1d
from scipy.signal import find_peaks, peak_widths
from scipy.sparse import csr_matrix

import library as L
from processing import background, despike

# Wavelength the XRD library was computed at: pymatgen's 'CuKa', the weighted K-alpha average.
CU_KA = 1.54184
XRD_RANGE = np.array([4.0, 90.0])  # of the library patterns (build_library.py), 2theta for Cu Ka
PREFILTER = 300  # ponytail: peak scoring only for the best N by first-pass score; raise if recall matters
# mixture search: most phases, phases of the sample, phases of each residual, combinations taken further and
# subtracted at each step, combinations reported
MOST, POOL, SECOND, BEAM, FIRST, REPORT = 4, 30, 8, 20, 8, 5


def _names(file):
    """The minerals of a list, as written and by the name used to compare."""
    return frozenset(k for n in (Path(__file__).parent / file).read_text(encoding='utf-8').split() for k in (n, L.phase_key(n)))


COMMON_BONUS = 0.02  # Raman and XRD: a common mineral goes before a rare one that scores up to this much better,
RAMAN_LIST = 2  # times this much in the list of matches for Raman (not in mixtures)
COMMON = _names('common_minerals.txt')
# minerals named by Rubin and Ma (2017), Meteoritic minerals and their origins, doi:10.1016/j.chemer.2017.01.005, that the libraries hold
METEORITIC = _names('meteorite_minerals.txt')
FTIR_HIGH = 0.3  # weight of FTIR bands above 1800 cm-1, where adsorbed water and C-H of organic traces add bands
SHIFT_COST = 0.005  # per cm-1 a reference is moved to fit the calibration of the sample
ELEMENTS = set("""H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr
Nb Mo Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th U""".split())
LIGHT = set('H He Li Be B C N O F'.split())  # hardly seen by EDS: never used to exclude a phase


def _listed(name, names):
    """Whether a list holds a mineral, also with a suffix such as in Allanite-(Ce)."""
    n = re.sub('[^a-z]', '', L.phase_key(name))
    return n in names or re.sub('(ce|la|nd|y|ca|na|k|mg|fe)$', '', n) in names


def is_common(name):
    """Common rock-forming, ore, alteration and meteorite minerals."""
    return _listed(name, COMMON)


def _bonus(technique, names):
    return COMMON_BONUS * np.array([is_common(n) for n in names], float) if technique in ('raman', 'xrd') else np.zeros(len(names))


def elements_of(formula):
    """Elements of a formula, without light ones and traces (fewer than 0.15 atoms)."""
    return {e for e, n in re.findall(r'([A-Z][a-z]?)(\d*\.?\d*)', formula or '')
            if e in ELEMENTS - LIGHT and (n in ('', '.') or float(n) >= 0.15)}


def _tells(technique, e):
    """Whether a Raman reference can point to a mineral. One without a band (only the rise beside the laser line) and the
    rare-earth glass standards (GlassDy ...) fit what is left of any background."""
    return technique != 'raman' or (any(p[0] >= e['lo'] + 20 for p in e['peaks']) and not re.fullmatch('Glass[A-Z][a-z]?', e['name']))


GASES = re.compile(r'(He|Ne|Ar|Kr|Xe|H|N|O|F)2?')  # as whole formulas: solid only near absolute zero or under pressure


def _allowed(meta, elements):
    """Which entries consist of the given elements only; entries without a formula stay. Structures under pressure,
    at high temperature or from theory ('cond') count only for minerals without an ordinary entry, or when the word
    'unusual' is among the elements; frozen gases in XRD only with that word. The word 'meteorite' there leaves only minerals known from meteorites."""
    entries, own = meta['entries'], meta['id'].startswith('user_')  # own libraries stay
    known = set(elements or ())
    meteorite = 'meteorite' in known and not own
    normal = set() if 'unusual' in known else {e['name'] for e in entries if not e.get('cond')}
    frozen = meta['technique'] == 'xrd' and 'unusual' not in known and not own
    known -= {'meteorite', 'unusual'}
    return np.array([(not e.get('cond') or e['name'] not in normal) and (not known or elements_of(e['formula']) <= known)
                     and (not meteorite or _listed(e['name'], METEORITIC) or _listed(e['name'].split('(')[0], METEORITIC))
                     and (own or _tells(meta['technique'], e)) and not (frozen and GASES.fullmatch(e['formula'] or ''))
                     for e in entries], bool)


def _shifts(tol, technique):
    """Grid steps by which a reference may move to meet the calibration of the sample."""
    n = min(round(tol / L.GRIDS[technique][2]) // 2, 4) if technique in ('raman', 'ftir') else 0
    return 2 * np.arange(-n, n + 1)


def _shift(v, s):
    """Rows moved by s points; what comes in from the side is 0."""
    out = np.zeros_like(v)
    if s > 0:
        out[..., s:] = v[..., :-s]
    elif s < 0:
        out[..., :s] = v[..., -s:]
    else:
        out[...] = v
    return out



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


def _high(technique, i0, i1):
    """Weight of each grid point: FTIR bands above 1800 cm-1 (water, organic traces) count less."""
    return np.where(L.grid(technique)[i0:i1] > 1800, FTIR_HIGH, 1).astype(np.float32) if technique == 'ftir' else np.ones(i1 - i0, np.float32)


def _match_spectra(x, y, technique, lib_ids, tol, w, peaks, elements=None):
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
    slopes = technique in ('raman', 'ftir')
    q = np.sqrt(q) if slopes else q.copy()  # square root: weak bands count too, one strong band does not decide alone
    q[i0:i1] = uniform_filter1d(q[i0:i1], blur, mode='nearest')
    # Raman and FTIR: the sample moved against the references, as one column per shift
    sh = _shifts(tol, technique) if slopes else np.zeros(1, int)
    qs = np.stack([_shift(q[i0:i1], -k) for k in sh], 1)
    h = _high(technique, i0, i1)
    dq = np.gradient(qs, axis=0) * h[:, None]
    qs = qs * h[:, None]
    c3 = np.concatenate([np.zeros((1, len(sh))), np.cumsum(qs.astype(float) ** 2, 0)])
    cost = SHIFT_COST * np.abs(sh) * L.GRIDS[technique][2]
    c1, c2 = np.concatenate([[0], np.cumsum(q)]), np.concatenate([[0], np.cumsum(q * q)])
    cands = []
    libs = {lid: L.load(lid) for lid in lib_ids}  # once: L.load checks the file on disk at every call
    for lid in lib_ids:
        meta, M = libs[lid]
        if meta['kind'] != 'spectra' or meta['technique'] != technique:
            continue
        ent = meta['entries']
        Mf = M[:, i0:i1].astype(np.float32) / 255
        Mf = uniform_filter1d(np.sqrt(Mf) if slopes else Mf, blur, axis=1, mode='nearest')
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
        if slopes:
            a2 = np.clip(a - i0, 0, i1 - i0)
            b2 = np.clip(b - i0, a2, i1 - i0)
            ps = _slopes(Mf, dq, a2, b2, h)
            Mf *= h
        sm, smm, smq = Mf.sum(1, dtype=np.float64), np.einsum('ij,ij->i', Mf, Mf, dtype=np.float64), Mf @ q[i0:i1]
        with np.errstate(divide='ignore', invalid='ignore'):
            if slopes:
                cs = (Mf @ qs) / np.sqrt(smm[:, None] * (c3[b2] - c3[a2]))
                best = np.nan_to_num(cs + ps - 2 * cost, nan=-9).argmax(1)
                r = np.arange(len(Mf))
                cos, pear, moved = cs[r, best] - cost[best], ps[r, best] - cost[best], sh[best]
            else:
                cos, moved = smq / np.sqrt(smm * sqq), np.zeros(len(Mf), int)
                pear = (n * smq - sm * sq) / np.sqrt((n * smm - sm ** 2) * (n * sqq - sq ** 2))
        # a very wide blur flattens rows and the Pearson denominator cancels: keep both in [-1, 1]
        cos, pear = np.clip(cos, -1, 1), np.clip(pear, -1, 1)
        ok = (n >= max(100, 0.25 * (i1 - i0))) & np.isfinite(cos) & np.isfinite(pear) & _allowed(meta, elements)
        for k in np.flatnonzero(ok):
            cands.append((float(cos[k]), float(pear[k]), lid, int(k), int(moved[k])))
    cands.sort(key=lambda c: -(w[0] * c[0] + w[1] * max(c[1], 0)))
    out = []
    # with no weight on the correlations there is no first-pass ranking: score the peaks of every candidate
    for cos, pear, lid, k, moved in (cands[:PREFILTER] if w[0] + w[1] > 0 else cands):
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
                        # cm-1 by which the bands of the sample lie above those of the reference
                        shift=float(moved * L.GRIDS[technique][2]),
                        # part of the sample's signal that this reference does not cover: not compared
                        outside=round(float(1 - (c2[j1] - c2[j0]) / (c2[-1] or 1)), 3), _lid=lid, _k=k, _range=(j0, j1)))
    return out, g, q, (i0, i1)


def _slopes(Mf, dq, a, b, h=1):
    """Correlation of the slopes of every (blurred) reference with those of the samples dq (points x samples),
    over the overlap [a, b) of each reference. Slopes ignore what is left of the background. h: weight of each point,
    already in dq."""
    D = np.gradient(Mf, axis=1) * h
    a = np.clip(a, 0, D.shape[1])
    b = np.clip(b, a, D.shape[1])
    j = np.arange(D.shape[1])
    part = np.flatnonzero((a > 0) | (b < D.shape[1]))
    D[part] *= (j > a[part, None]) & (j < b[part, None] - 1)  # the step at the end of a reference is not a band
    c = np.concatenate([np.zeros((1, dq.shape[1])), np.cumsum(dq.astype(float) ** 2, 0)])
    with np.errstate(divide='ignore', invalid='ignore'):
        return (D @ dq) / np.sqrt(np.einsum('ij,ij->i', D, D, dtype=np.float64)[:, None] * (c[b] - c[a]))


def _search(Y, technique, lib_ids, rng, blur, sh, allowed, y):
    """Best phases for each row of Y (what is left of the sample): lists of (name, library, entry, shift).
    A phase has to cover at least 80 % of the signal of the whole sample y."""
    i0, i1 = rng
    g = L.grid(technique)
    Q = uniform_filter1d(np.sqrt(Y), blur, axis=1, mode='nearest')
    V = np.stack([_shift(q, -k) for q in Q for k in sh], 1)
    h = _high(technique, i0, i1)
    dV = np.gradient(V, axis=0) * h[:, None]
    V = V * h[:, None]
    cost = SHIFT_COST * np.abs(sh) * L.GRIDS[technique][2]
    c = np.concatenate([np.zeros((1, V.shape[1])), np.cumsum(V.astype(float) ** 2, 0)])
    s2 = np.concatenate([[0], np.cumsum(y.astype(float) ** 2)])
    found = [[] for _ in Y]
    for lid in lib_ids:
        meta, M = L.load(lid)
        if meta['kind'] != 'spectra' or meta['technique'] != technique:
            continue
        ent = meta['entries']
        lo = np.clip(np.searchsorted(g, [e['lo'] for e in ent]) - i0, 0, i1 - i0)
        hi = np.clip(np.searchsorted(g, [e['hi'] for e in ent]) + 1 - i0, lo, i1 - i0)
        rows = np.flatnonzero(((s2[hi] - s2[lo]) / (s2[-1] or 1) >= 0.8) & allowed[lid])
        if not len(rows):
            continue
        lo, hi = lo[rows], hi[rows]
        Mf = uniform_filter1d(np.sqrt(M[rows, i0:i1].astype(np.float32) / 255), blur, axis=1, mode='nearest')
        ds = _slopes(Mf, dV, lo, hi, h)
        Mf *= h
        with np.errstate(divide='ignore', invalid='ignore'):
            S = (Mf @ V) / np.sqrt(np.einsum('ij,ij->i', Mf, Mf, dtype=np.float64)[:, None] * (c[hi] - c[lo]))
        S = np.nan_to_num(S + ds, nan=-9, posinf=-9).reshape(len(rows), len(Y), len(sh)) - 2 * cost + 2 * _bonus(technique, [ent[k]['name'] for k in rows])[:, None, None]
        best = S.argmax(2)
        S = S.max(2)
        for j, f in enumerate(found):
            f += [(-float(S[k, j]), ent[rows[k]]['name'], lid, int(rows[k]), int(sh[best[k, j]]))
                  for k in np.argsort(-S[:, j], kind='stable')[:200]]
    out = []
    for f in found:
        seen, top = set(), []
        for v, *t in sorted(f, key=lambda t: t[0]):
            if v >= 0 or len(top) == POOL:
                break
            if L.phase_key(t[0]) not in seen:
                seen.add(L.phase_key(t[0]))
                top.append(tuple(t))
        out.append(top)
    return out


def _spectra_mixture(rng, x, y, technique, lib_ids, tol, elements=None):
    i0, i1 = rng
    blur = 2 * max(1, round(tol / 2 / L.GRIDS[technique][2])) + 1
    sh = _shifts(tol, technique)
    allowed = {lid: _allowed(L.load(lid)[0], elements) for lid in lib_ids}
    yq = L.to_grid(x, y, technique)[0][i0:i1].astype(np.float32) / 255
    out = _mixture(yq, lambda pool: _bonus(technique, [t[0] for t in pool]), lambda a: uniform_filter1d(a, blur, axis=-1, mode='nearest'),
                    lambda Y: _search(Y, technique, lib_ids, rng, blur, sh, allowed, yq),
                    lambda t: _shift(L.load(t[1])[1][t[2], i0:i1].astype(np.float32) / 255, t[3]), _few_bands, second=0.035 if technique == 'ftir' else 0.06, h=_high(technique, i0, i1))
    return _drawn(out, L.grid(technique)[i0:i1], L.GRIDS[technique][2])


def _drawn(mix, x, step):
    """Adds the x axis of the fit, and gives shifts in its unit."""
    if mix:
        mix['x'] = x.round(4).tolist()
        for c in mix['components']:
            c['shift'] = round(float(c['shift'] * step), 4)
    return mix


FEW_BANDS = 0.03  # Raman and FTIR: score taken off a combination for a phase with a single band, half of it for two


def _few_bands(r):
    """What a phase costs: one with few strong bands can explain any leftover. r: its spectrum."""
    p = r[1:-1][(r[1:-1] > r[:-2]) & (r[1:-1] >= r[2:]) & (r[1:-1] > 0.03)].astype(float)
    return FEW_BANDS * float((p ** 2).sum() / p.sum() ** 2) if len(p) else FEW_BANDS


XRD_STEP = 0.04  # degrees 2-theta
FEW = 0.06  # XRD: score taken off a phase with a single reflection in the range, half of it for two


def _gauss(x, fwhm):
    return np.exp(-4 * np.log(2) * (x / fwhm) ** 2)


def _xrd_mixture(x, y, lib_ids, tol, wavelength, elements=None):
    """Mixture search in a powder pattern. The references are lists of reflections, drawn with the width of the
    sample's own peaks after both are broadened by the tolerance."""
    g = np.arange(x[0], x[-1], XRD_STEP)
    k = np.arange(-round(2 * tol / XRD_STEP), round(2 * tol / XRD_STEP) + 1) * XRD_STEP
    if len(g) < max(100, len(k)):
        return None
    kern = _gauss(k, tol)
    yq = np.convolve(np.interp(g, x, y), kern / kern.sum(), 'same')
    noise = np.median(np.abs(np.diff(yq, prepend=yq[0])))
    yq = yq - np.median(yq) if np.median(yq) > 0 else yq
    yq = np.clip(yq - 3 * noise, 0, None)
    yq = (yq / (yq.max() or 1)).astype(np.float32)
    top = find_peaks(yq, height=0.05)[0]
    if not len(top):
        return None
    width = float(np.clip(np.median(peak_widths(yq, top)[0]) * XRD_STEP, tol, 5 * tol))
    th, amp, own, ent = [], [], [], []
    for lid in lib_ids:
        meta, _ = L.load(lid)
        if meta['kind'] != 'peaks' or meta['technique'] != 'xrd':
            continue
        ks, R, I = _lines_within(lid, meta, elements, wavelength, g[0], g[-1])
        row, at = np.nonzero(~np.isnan(R))
        have, row = np.unique(row, return_inverse=True)  # those with a line in the range
        th.append(R[have[row], at]); amp.append(np.sqrt(I[have[row], at])); own.append(row + len(ent))
        ent += [(meta['entries'][j]['name'], lid, int(j)) for j in ks[have]]
    if not ent:
        return None
    th, amp, own = map(np.concatenate, (th, amp, own))
    w2 = width * 2 ** 0.5  # the square root of a Gaussian peak is wider
    norm = np.bincount(own, amp ** 2)
    for d in range(1, 12):  # overlapping reflections
        near = own[d:] == own[:-d]
        norm += 2 * np.bincount(own[d:], near * amp[d:] * amp[:-d] * _gauss(th[d:] - th[:-d], w2 * 2 ** 0.5), len(ent))
    # a phase with one or two strong reflections in the range can explain any single peak: weak evidence
    lines = np.bincount(own, amp ** 2) ** 2 / np.bincount(own, amp ** 4)  # effective number of reflections
    common = _bonus('xrd', [e[0] for e in ent]) - FEW / lines
    extra = {e[1:]: c for e, c in zip(ent, common)}
    kern2 = _gauss(np.arange(-round(1.5 * w2 / XRD_STEP), round(1.5 * w2 / XRD_STEP) + 1) * XRD_STEP, w2)
    if len(kern2) > len(g):
        return None
    drawn = csr_matrix((amp, (own, np.round((th - g[0]) / XRD_STEP).astype(int))), (len(ent), len(g)))
    sh = np.array([-1, 0, 1]) * round(tol / 4 / XRD_STEP)

    def search(Y):
        out, Q = [], np.sqrt(Y)
        V = np.array([np.convolve(q, kern2, 'same')[np.clip(np.arange(len(g)) + s, 0, len(g) - 1)] for q in Q for s in sh])
        for q, S in zip(Q, (drawn @ V.T).T.reshape(len(Q), len(sh), -1)):
            by, S = S.argmax(0), S.max(0) / np.sqrt(norm) / (np.linalg.norm(q) * np.linalg.norm(kern2) or 1) + common
            seen, best = set(), []
            for n in np.argsort(-S, kind='stable')[:400]:
                name = L.phase_key(ent[n][0])
                if len(best) < POOL and S[n] > 0 and name not in seen:
                    seen.add(name)
                    best.append((*ent[n], float(sh[by[n]] * XRD_STEP)))
            out.append(best)
        return out

    per = {}  # reference -> weight that gives a drawn pattern of height 1

    def row(t):
        e = L.load(t[1])[0]['entries'][t[2]]
        rp = _reflections(e, wavelength, g[0], g[-1])
        f = (rp[:, 1, None] * _gauss(g - rp[:, 0, None] - t[3], width)).sum(0)
        per[t] = 1 / (f.max() or 1) / e['rir'] if e.get('rir') else np.nan  # matrix-flushing method (Chung 1974)
        return (f / (f.max() or 1)).astype(np.float32)

    # 0.05 is passed by 93-94 % of simulated 60:40 patterns, 42-47 % of 85:15 and 5-6 % of pure ones (two draws of 200 each)
    return _drawn(_mixture(yq, lambda pool: np.array([extra[t[1:3]] for t in pool]), lambda a: a, search, row, second=0.05, take=(2, 1), per=per), g, 1)


def _mixture(yq, bonus, smooth, search, row, cost=lambda r: 0.0, second=0.06, take=(1, 0.6), h=1, per=None):
    """Phases of a mixture, up to MOST. Phases are added one at a time: candidates are the best phases of the
    sample and of what the best combinations so far leave unexplained, after `take` times their fit is taken out (twice for XRD,
    where grain orientation leaves parts of the strong peaks that would hide a weak phase). Every
    combination is fitted by least squares and scored like a single reference (cosine of the square roots and
    correlation of the slopes; h: weight of each point), less the cost of every phase. Another phase counts only when it raises the score clearly:
    the second by more than `second`, which 84 % of two-phase Raman mixtures pass and about 1 in 10 pure spectra from other laboratories."""
    qs = smooth(np.sqrt(yq))
    qd = np.gradient(qs) * h
    qs = qs * h
    qs, qd = qs / np.linalg.norm(qs), qd / (np.linalg.norm(qd) or 1)
    b = smooth(yq).astype(float)

    def score(fit):
        f = smooth(np.sqrt(fit))
        d = np.gradient(f, axis=1) * h
        f = f * h
        with np.errstate(divide='ignore', invalid='ignore'):
            return np.nan_to_num((f @ qs) / np.linalg.norm(f, axis=1) + (d @ qd) / np.linalg.norm(d, axis=1)) / 2

    pool = search(yq[None])[0]
    if not pool:
        return None
    C = np.array([row(t) for t in pool])
    common = bonus(pool)
    costs = np.array([cost(r) for r in C])
    v = score(C) + common - costs
    B = smooth(C).astype(float)
    levels = [[(float(v[k]), (int(k),), np.array([B[k] @ b / (B[k] @ B[k] or 1)])) for k in np.argsort(-v, kind='stable')]]
    for m in range(2, MOST + 1):
        fits = [w.astype(np.float32) @ C[list(c)] for _, c, w in levels[-1][:FIRST]]
        left = [u for f in fits for u in (np.clip(yq - q * f, 0, None) for q in take) if u.max() > 0.03]
        if left:
            have = set(pool)
            new = [t for t in dict.fromkeys(t for r in search(np.array(left)) for t in r[:SECOND]) if t not in have]
            if new:
                pool += new
                common = bonus(pool)
                C = np.vstack([C, [row(t) for t in new]])
                costs = np.array([cost(r) for r in C])
                B = smooth(C).astype(float)
        names = [L.phase_key(t[0]) for t in pool]
        start = [(i,) for i in range(len(pool))] if m == 2 else [c for _, c, _ in levels[-1][:BEAM]]
        cand = sorted({tuple(sorted(c + (j,))) for c in start for j in range(len(pool)) if names[j] not in {names[i] for i in c}})
        if not cand:
            break
        I, G, r = np.array(cand), B @ B.T, B @ b
        A = G[I[:, :, None], I[:, None, :]] + 1e-6 * np.diag(G).mean() * np.eye(m)
        W = np.linalg.solve(A, r[I][:, :, None])[:, :, 0]
        ok = (W > 0.03 * np.abs(W).sum(1, keepdims=True)).all(1)
        I, W = I[ok], W[ok]
        if not len(I):
            break
        v = np.concatenate([score(np.einsum('ij,ijk->ik', W[t:t + 400].astype(np.float32), C[I[t:t + 400]])) for t in range(0, len(I), 400)]) + common[I].mean(1) - costs[I].sum(1)
        levels.append([(float(v[z]), tuple(int(i) for i in I[z]), W[z]) for z in np.argsort(-v, kind='stable')[:2 * BEAM]])
    if len(levels) < 2:
        return None
    names = [L.phase_key(t[0]) for t in pool]
    plain = lambda t: t[0] - common[list(t[1])].mean()  # noqa: E731  score without the bonus
    gain = [plain(levels[k][0]) - plain(levels[k - 1][0]) for k in range(1, len(levels))]
    k = 0  # phases beyond the first that count
    while k < len(gain) and gain[k] > (0.025 if k else second):
        k += 1
    level = levels[max(k, 1)]
    ss = float(b @ b) or 1.0

    def describe(v, c, w):
        o = np.argsort(-w, kind='stable')
        parts = [dict(name=pool[c[i]][0], fraction=float(w[i] / w.sum())) for i in o]
        if per:
            m = np.array([w[i] * per[pool[c[i]]] for i in o])
            for part, q in zip(parts, m / m.sum()):
                if np.isfinite(q):  # known only when it is for all of them
                    part['weight'] = float(q)
        return dict(score=100 * v, r2=float(1 - ((b - w @ B[list(c)]) ** 2).sum() / ss), components=parts)

    best, seen = [], set()
    for v, c, w in level:
        key = frozenset(names[i] for i in c)
        if key not in seen and len(best) < REPORT:
            seen.add(key)
            best.append(describe(plain((v, c)) + costs[list(c)].sum(), c, w))
    top = {names[i]: i for i in level[0][1]}
    for part in best[0]['components']:  # phases that fit nearly as well in place of this one
        rest, alt = set(top) - {L.phase_key(part['name'])}, []
        for v, c, _ in level[1:]:
            other = {names[i]: pool[i][0] for i in c}
            if v > level[0][0] - 0.02 and rest < set(other) and L.phase_key(part['name']) not in other:
                name = next(other[q] for q in other if q not in rest)
                if L.phase_key(name) not in map(L.phase_key, alt) and len(alt) < 3:
                    alt.append(name)
        part['alternatives'] = alt
    _, c, w = level[0]  # the fit, to be drawn: 1 at the top of the sum
    o, fit = np.argsort(-w, kind='stable'), w @ C[list(c)]
    for part, i in zip(best[0]['components'], o):
        part.update(shift=pool[c[i]][3], y=(w[i] * C[c[i]] / (fit.max() or 1)).astype(float).round(4).tolist())
    single = max(1 - ((b - (B[i] @ b) / (B[i] @ B[i] or 1) * B[i]) ** 2).sum() / ss for i in range(len(pool)))
    return dict(best[0], single_r2=float(single), gain=gain[0], others=best[1:], likely=k > 0)


def _reflections(e, wavelength, lo, hi):
    """Reflections of a reference within lo to hi, for the wavelength of the sample (the library has Cu Ka)."""
    rp = np.array(e['peaks'], float).reshape(-1, 2)
    if abs(wavelength - CU_KA) > 1e-4 and len(rp):  # re-map 2-theta via d-spacing
        s = np.sin(np.radians(rp[:, 0] / 2)) * wavelength / CU_KA
        rp = rp[s < 1]
        rp[:, 0] = 2 * np.degrees(np.arcsin(s[s < 1]))
    return rp[(rp[:, 0] >= lo) & (rp[:, 0] <= hi)]


ZERO_STEP, ZERO_COST = 0.02, 10.0  # zero-point shifts tried in XRD (°), and points taken off the score per degree
_lines = {}  # library -> (its entries, positions and intensities of all lines, one row per entry, unused places NaN and 0)


def _line_rows(lid, entries):
    if lid not in _lines or _lines[lid][0] is not entries:
        P = np.full((len(entries), max([len(e['peaks']) for e in entries] + [1]), 2), np.nan)
        for k, e in enumerate(entries):
            P[k, :len(e['peaks'])] = np.array(e['peaks'], float).reshape(-1, 2)
        _lines[lid] = (entries, P[:, :, 0], np.nan_to_num(P[:, :, 1]))
    return _lines[lid][1:]


def _lines_within(lid, meta, elements, wavelength, lo, hi):
    """The references that may be searched, as rows of their library, with their lines from lo to hi for the wavelength of the sample."""
    ks = np.flatnonzero(_allowed(meta, elements))
    R, I = (v[ks] for v in _line_rows(lid, meta['entries']))
    with np.errstate(invalid='ignore'):
        if abs(wavelength - CU_KA) > 1e-4:  # re-map 2-theta via d-spacing
            R = 2 * np.degrees(np.arcsin(np.sin(np.radians(R / 2)) * wavelength / CU_KA))
        R = np.where((R >= lo) & (R <= hi), R, np.nan)
    return ks, R, np.where(np.isnan(R), 0, I)


def _first_scores(sp, R, I, tol):
    """peak_score of many references at once (rows of positions R, NaN where unused, and intensities I), at its best
    with the lines in place or moved by 0.6 of the tolerance either way: the first choice allows for a zero-point error."""
    if not len(sp):
        return np.zeros(len(R))
    s, best = sp[np.argsort(sp[:, 0], kind='stable')], np.full(len(R), -np.inf)
    own, at = np.nonzero(~np.isnan(R))
    p, h = R[own, at], I[own, at]
    with np.errstate(divide='ignore', invalid='ignore'):
        for z in (0, -0.6 * tol, 0.6 * tol):
            i, j = _spans(np.searchsorted(s[:, 0], p + z - tol - 1e-6), np.searchsorted(s[:, 0], p + z + tol + 1e-6))  # only the pairs close by
            hit = np.abs(p[i] - s[j, 0] + z) <= tol
            line, peak = np.zeros(len(p), bool), np.zeros((len(R), len(s)), bool)
            line[i[hit]] = peak[own[i[hit]], j[hit]] = True
            a = np.bincount(own, h * line, len(R)) / np.bincount(own, h, len(R))
            b = peak @ s[:, 1] / s[:, 1].sum()
            best = np.maximum(best, np.nan_to_num(2 * a * b / (a + b)) - abs(z) * ZERO_COST / 100)
    return best


def _spans(a, b):
    """Every whole number from a[i] up to b[i], for all i in one go: (i, number)."""
    m = np.maximum(b - a, 0)
    i = np.repeat(np.arange(len(m)), m)
    return i, np.arange(len(i)) + np.repeat(a - np.cumsum(m) + m, m)


def _narrow(wavelength):
    """Lines crowd towards 0 with short wavelengths (Mo, synchrotron) and are as much narrower: the scale for widths and shifts."""
    return min(1.0, wavelength / CU_KA)


def _drawn_lines(x, rp, z, k=1.0):
    """Sum of reflections moved by z; each line only where it is above 1e-21 of its height."""
    i, j = _spans(*(np.searchsorted(x, rp[:, 0] + z + d * k) for d in (-0.8, 0.8)))
    return np.bincount(j, rp[i, 1] * np.exp(-0.5 * ((x[j] - rp[i, 0] - z) / (0.08 * k)) ** 2), len(x))


def _zero(sp, rp, tol, k=1.0):
    """Zero-point shift within the tolerance that brings the lines of a reference closest to those of the sample."""
    n = round(min(tol, 0.2) / ZERO_STEP)
    z = np.arange(-n, n + 1) * ZERO_STEP * k
    if not len(sp) or not len(rp):
        return 0.0
    d = rp[None, :, None, 0] + z[:, None, None] - sp[None, None, :, 0]
    fit = (np.sqrt(np.maximum(rp[None, :, None, 1] * sp[None, None, :, 1], 0)) * np.exp(-0.5 * (d / (0.08 * k)) ** 2)).sum((1, 2))
    return round(float(z[fit.argmax()]), 2 if k == 1 else 4)


TEXTURE, TEXTURE_COST = (1, 4, 16), 5.0  # grains lying flat raise the layer lines of a reference this many times; points off per step


def _layers(rp, first, k=1.0):
    """Which reflections are orders of the first one (001, 002, ...), as sheets lying flat in the holder enhance them:
    the sine of theta is a whole multiple of that of the first line, to 0.06 degrees 2-theta."""
    s = np.sin(np.radians(rp[:, 0] / 2))
    return np.abs(s / first - np.rint(s / first)) * first / np.sqrt(1 - s * s) * 360 / np.pi < 0.06 * k


def _match_xrd(x, y, lib_ids, tol, w, peaks, wavelength, elements=None):
    yn = (y - y.min()) / ((y.max() - y.min()) or 1.0)
    sp = peaks if peaks is not None else _sample_peaks(x, yn, n=25)
    out = []
    for lid in lib_ids:
        meta, _ = L.load(lid)
        if meta['kind'] != 'peaks' or meta['technique'] != 'xrd':
            continue
        ks, R, I = _lines_within(lid, meta, elements, wavelength, x[0], x[-1])
        out += [(p, meta['entries'][k], meta['title']) for p, k in zip(_first_scores(sp, R, I, tol), ks)]
    out.sort(key=lambda t: -t[0])
    res = []
    yc, base = yn - yn.mean(), np.median(yn)
    # square roots, as for Raman and FTIR: weak lines count too; the background and twice its scatter are taken off first
    yq = np.sqrt(np.clip(yn - base - 2 * 1.4826 * np.median(np.abs(yn - base)), 0, None))
    yl, ylen, seen = np.linalg.norm(yq), np.linalg.norm(yc), yq > 0
    k = _narrow(wavelength)
    for _, e, title in out[:PREFILTER]:
        rp = _reflections(e, wavelength, x[0], x[-1])
        best = None
        flat = _layers(rp, np.sin(np.radians(min(p[0] for p in e['peaks']) / 2)) * wavelength / CU_KA, k) if len(rp) else np.zeros(0, bool)
        for z in dict.fromkeys((0.0, _zero(sp, rp, tol, k))):
            plain, layer = _drawn_lines(x, rp[~flat], z, k), _drawn_lines(x, rp[flat], z, k)
            pp, pl, ll, py, ly = plain @ plain, plain @ layer, layer @ layer, plain @ yc, layer @ yc
            for step, f in enumerate(TEXTURE):
                lines = rp * np.c_[np.ones(len(rp)), np.where(flat, f, 1)]
                ref = plain + f * layer
                total = ref.sum()
                cos = float(np.sqrt(ref[seen]) @ yq[seen] / (np.sqrt(total) * yl or 1.0))
                pear = float((py + f * ly) / (np.sqrt(max(pp + 2 * f * pl + f * f * ll - total ** 2 / len(x), 0)) * ylen or 1.0))
                ps, pairs = peak_score(sp, lines + [z, 0], tol)
                score = max(0.0, _combine(cos, pear, ps, w) - ZERO_COST * abs(z) / k - TEXTURE_COST * step)
                if best is None or score > best['score']:
                    # shift: degrees by which the lines of the sample lie above those of the reference
                    best = dict(name=e['name'], formula=e['formula'], system=e['system'], info=e['info'], library=title, score=score,
                                cosine=cos, pearson=pear, peak=ps, pairs=[[a, b - z] for a, b in pairs], shift=z, texture=f,
                                ref_peaks=rp)
                    if not z and f == 1:
                        shown = ref / (ref.max(initial=0) or 1.0)  # drawn where the reference has its lines
        res.append(dict(best, ref=shown))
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
    grain size and slope do not decide. Scores as for Raman and FTIR: cosine of the square roots (weak bands count too),
    correlation of the slopes, band positions."""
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
    qb = uniform_filter1d(np.sqrt(np.maximum(q, 0)), blur, mode='nearest')
    wide = 2 * blur - 1  # slopes: smoother, or noise decides where bands are weak (lunar soils)
    dq = np.gradient(uniform_filter1d(q, wide, mode='nearest'))
    cands, m, loaded = [], i1 - i0, {}
    c1, c2 = np.concatenate([[0], np.cumsum(dq * dq)]), np.concatenate([[0], np.cumsum(qb * qb)])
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
        j = np.arange(m)
        inside = (j >= a[:, None]) & (j < b[:, None])
        F = D[ok].astype(float)
        B = uniform_filter1d(np.sqrt(np.maximum(F, 0)), blur, axis=1, mode='nearest') * inside
        G = np.gradient(uniform_filter1d(F, wide, axis=1, mode='nearest'), axis=1) * inside
        with np.errstate(divide='ignore', invalid='ignore'):
            cos = B @ qb / np.sqrt((c2[b] - c2[a]) * np.einsum('ij,ij->i', B, B))
            pear = G @ dq / np.sqrt((c1[b] - c1[a]) * np.einsum('ij,ij->i', G, G))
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


def _agree(keys, scores):
    """Points by which a mineral goes up the list because other references of it score nearly as well as its best one:
    half a point each, less the further they lie below, 1.5 at most. The same spectrum in two libraries counts once."""
    by = {}
    for k, s in zip(keys, scores):
        by.setdefault(k, []).append(s)
    out = {}
    for k, v in by.items():
        v = np.sort(v)[::-1]
        out[k] = 0.5 * min(float(np.exp((v[1:] - v[0]) / 2)[v[:-1] - v[1:] > 1e-4].sum()), 3.0)
    return out


def _distinct(res, n, technique=''):
    b = 100 * (RAMAN_LIST if technique == 'raman' else 1) * _bonus(technique, [r['name'] for r in res])
    for r in res:
        r['key'] = L.phase_key(r['name'])
    if technique == 'raman':  # reflectance, FTIR and XRD do not gain
        agree = _agree([r['key'] for r in res], [r['score'] for r in res])
        b = b + [agree[r['key']] for r in res]
    res = [res[i] for i in np.argsort([-r['score'] - v for r, v in zip(res, b)], kind='stable')]
    seen, top = set(), []
    for r in res:
        if r['key'] not in seen:
            seen.add(r['key'])
            top.append(r)
        if len(top) == n:
            break
    return top


def _noise(y):
    """Noise of a spectrum (standard deviation), from the difference between each point and the mean of its neighbours."""
    return float(np.median(np.abs(y[1:-1] - (y[:-2] + y[2:]) / 2)) / 0.6745 / 1.5 ** 0.5)


def match(x, y, technique, lib_ids, tol=8.0, weights=None, mixture=False, peaks=None,
          wavelength=CU_KA, n=10, auto_baseline=False, elements=None):
    weights = weights or {'raman': (0.1, 0.8, 0.1), 'ftir': (0.4, 0.6, 0), 'vnir': (0.4, 0.6, 0)}.get(technique, (0.4, 0.2, 0.4))
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x)
    x, y = x[o], y[o]
    if technique == 'xrd':  # beyond the range of the references every peak would count as unexplained
        lo, hi = 2 * np.degrees(np.arcsin(np.minimum(np.sin(np.radians(XRD_RANGE) / 2) * wavelength / CU_KA, 1))) + (-1e-6, 1e-6)
        inside = (x >= lo) & (x <= hi)
        if inside.sum() > 20:
            x, y = x[inside], y[inside]
            peaks = [p for p in peaks if lo <= p[0] <= hi] if peaks else None
    if technique == 'ftir' and len(y) > 2:
        y[0], y[-1] = y[1], y[-2]  # as in L.to_grid, before the baseline
    if technique == 'raman':
        y = despike(x, y, {})[1]  # one cosmic ray would shrink every band
    cut = auto_baseline and len(y) > 20 and technique != 'vnir'
    noise = _noise(y) if technique == 'raman' and len(y) > 20 else 0.0
    if cut:  # search copy only; the workspace spectrum is untouched
        if technique == 'raman':
            y = np.clip(y - background(x, y), 0, None)  # cut, not lifted by its deepest dip: the square root would enlarge that
        else:  # stiffer for FTIR, whose bands are broad
            y = y - Baseline(x_data=x).asls(y, lam=1e8 if technique == 'ftir' else 1e6, p=0.01)[0]
    if technique == 'moss' and np.median(y) - y.min() > y.max() - np.median(y):
        y = y.max() - y  # transmission: absorption points down, the references point up
    peaks = np.array(peaks, float).reshape(-1, 2) if peaks else None
    if technique == 'vnir':
        return _match_vnir(x, y, lib_ids, tol, weights, peaks, n)
    # what was compared, 0 to 1, for the mirror plot; left out when it is the spectrum as sent
    sample = dict(x=x.tolist(), y=((y - y.min()) / (np.ptp(y) or 1.0)).round(4).tolist()) if cut or technique == 'moss' else None
    if technique == 'xrd':
        top = _distinct(_match_xrd(x, y, lib_ids, tol, weights, peaks, wavelength, elements), n, technique)
        for t in top:
            t.update(ref=dict(x=x.tolist(), y=t['ref'].tolist()), ref_peaks=t['ref_peaks'].tolist())
        return dict(sample=sample, matches=top,
                    mixture=_xrd_mixture(x, y, lib_ids, tol, wavelength, elements) if mixture else None)
    res, g, q, rng = _match_spectra(x, y, technique, lib_ids, tol, weights, peaks, elements)
    top = _distinct(res, n, technique)
    if noise:  # mixtures in Raman: twice the noise is taken off, or its square root looks like a second mineral
        y = np.clip(y - (2 * noise if cut else y.min() + 5 * noise), 0, None)  # noise reaches about 3 times below its mean
    mix = _spectra_mixture(rng, x, y, technique, lib_ids, tol, elements) if mixture and top else None
    for t in top:
        _, M = L.load(t.pop('_lid'))
        j0, j1 = t.pop('_range')
        ry = M[t.pop('_k'), j0:j1].astype(float)
        t['ref'] = dict(x=g[j0:j1].tolist(), y=(ry / (ry.max() or 1.0)).round(4).tolist())
    return dict(matches=top, mixture=mix, sample=sample)


if __name__ == '__main__':
    # Self-check: scores stay within 0-100 % and correlations within [-1, 1], even for an absurd tolerance.
    d = np.genfromtxt(Path(__file__).parent.parent / 'samples/examples/quartz_raman.csv', delimiter=',', skip_header=1)
    libs = [l['id'] for l in L.list_libraries() if l['technique'] == 'raman' and not l['id'].startswith('user_')]
    for tol in (8, 99999):
        ms = match(d[:, 0], d[:, 1], 'raman', libs, tol)['matches']
        assert ms and all(0 <= m['score'] <= 100 and abs(m['pearson']) <= 1 and abs(m['cosine']) <= 1 for m in ms), tol
    assert match(d[:, 0], d[:, 1], 'raman', libs, 8)['matches'][0]['name'].lower().startswith('quartz')
    strong = d[:, 1] + 30 * d[:, 1].max() * np.exp(-((d[:, 0] - 700) / 500) ** 2)  # fluorescence 30 times the bands
    r = match(d[:, 0], strong, 'raman', libs, 8, auto_baseline=True)
    assert r['matches'][0]['name'].lower().startswith('quartz')
    assert abs(r['sample']['x'][int(np.argmax(r['sample']['y']))] - 464) < 5  # drawn without the fluorescence
    c = np.genfromtxt(Path(__file__).parent.parent / 'samples/examples/graphite_cm_raman.csv', delimiter=',', skip_header=1)
    for m in match(c[:, 0], c[:, 1], 'raman', libs, 8, auto_baseline=True)['matches']:  # G band beyond the end of some references
        assert (m['outside'] > 0.5) == (m['ref']['x'][-1] < 1560), (m['name'], m['outside'], m['ref']['x'][-1])
    hit = d[:, 1].copy()
    hit[[90, 91, 700]] += np.array([4, 1, 7]) * hit.max()  # cosmic rays
    assert match(d[:, 0], hit, 'raman', libs, 8, auto_baseline=True)['matches'][0]['name'].lower().startswith('quartz')
    xm = {e['name']: e['peaks'] for e in L.load('cod_minerals_xrd')[0]['entries'][::-1]}
    xt = np.arange(5, 80, 0.02)
    yt = 50 + sum(f * _gauss(xt[:, None] - np.array(xm[n])[:, 0] - 0.03, 0.12) @ np.array(xm[n])[:, 1] for n, f in (('Quartz', 9), ('Calcite', 6), ('Hematite', 4)))
    m = match(xt, yt, 'xrd', ['cod_minerals_xrd'], 0.2, mixture=True)['mixture']
    assert m['likely'] and [c['name'] for c in m['components']] == ['Quartz', 'Calcite', 'Hematite'], m
    rir = {e['name']: e['rir'] for e in L.load('cod_minerals_xrd')[0]['entries'][::-1] if 'rir' in e}
    true = np.array([9 / rir['Quartz'], 6 / rir['Calcite'], 4 / rir['Hematite']])
    assert np.abs([c['weight'] for c in m['components']] - true / true.sum()).max() < 0.05, (m['components'], true / true.sum())
    off = 50 + _gauss(xt[:, None] - np.array(xm['Quartz'])[:, 0] - 0.16, 0.12) @ np.array(xm['Quartz'])[:, 1]  # zero point 0.16° off
    top = match(xt, off, 'xrd', ['cod_minerals_xrd'], 0.2)['matches'][0]
    assert top['name'].startswith('Quartz') and abs(top['shift'] - 0.16) < 0.03 and top['score'] > 90, (top['name'], top['shift'], top['score'])
    assert len({L.phase_key(n) for n in ('Barite', 'Baryte', 'Barite (Wards)')}) == 1 and L.phase_key('AllaniteCe') == L.phase_key('Allanite-(Ce)')
    assert L.phase_key('Monazite') == L.phase_key('Monazite-(Ce)') != L.phase_key('Monazite-(La)') and is_common('Monazite-(La)')
    assert L.phase_key('Muscovite-2M1') == L.phase_key('Muscovite') and L.phase_key('Spodumene-II') != L.phase_key('Spodumene')  # polytypes are one mineral, high-pressure forms are not
    assert L.phase_key('Antarcticite (Sr)') != L.phase_key('Antarcticite') and L.phase_key('Diamond') != L.phase_key('Lonsdaleite')
    assert _listed('Baryte', METEORITIC) and _listed('Apatite-(CaF)', METEORITIC) and 'Baryte' in {h['name'] for h in L.search('barite', 'raman')}
    ag = _agree(['a', 'a', 'a', 'b'], [80, 78, 80, 81])  # the second 80 is a copy
    assert abs(ag['a'] - 0.5 * np.exp(-1)) < 1e-9 and ag['b'] == 0 and _agree(['a'] * 9, 80 - np.arange(9) / 100)['a'] == 1.5
    assert abs(_noise(np.random.default_rng(0).normal(5, 0.1, 4000)) - 0.1) < 0.01 and _noise(np.arange(9.0)) == 0
    fx = np.arange(400.0, 4001, 2)
    pad = 0.5 + _gauss(fx - 1000, 40)
    pad[[0, -1]] = 0  # ends not measured, as in RRUFF infrared files
    assert L.to_grid(fx, pad, 'ftir')[0][[0, 100, -1]].max() == 0
    one = np.exp(-((np.arange(500) - 200) / 5.0) ** 2)
    assert abs(_few_bands(one) - FEW_BANDS) < 1e-9 and abs(_few_bands(one + one[::-1]) - FEW_BANDS / 2) < 1e-6
    assert is_common('Quartz') and is_common('AllaniteCe') and not is_common('Petersenite-(Ce)')
    assert elements_of('Mg1.8 Fe0.2 Si O4 H0.1') == {'Mg', 'Fe', 'Si'} and elements_of('CaMg(CO3)2') == {'Ca', 'Mg'}
    moved = match(d[:, 0] + 6, d[:, 1], 'raman', ['rruff_raman_excellent'], 8)['matches'][0]  # spectrometer 6 cm-1 off
    assert moved['name'].lower().startswith('quartz') and moved['shift'] in (4, 8), (moved['name'], moved['shift'])
    G = np.arange(200, 1201, 1.0)
    ref = {}
    for want in ('Quartz', 'Calcite', 'Hematite'):  # measured references: mixed and searched without their own entry they would still win
        meta, M = L.load('rruff_raman_excellent')
        k = next(i for i, e in enumerate(meta['entries']) if e['name'] == want and e['lo'] <= 200 and e['hi'] >= 1200)
        ref[want] = np.interp(G, L.grid('raman'), M[k] / 255.0)
    for part in (['Quartz'], ['Quartz', 'Calcite'], ['Quartz', 'Calcite', 'Hematite']):
        mix = match(G, sum(ref[p] for p in part), 'raman', libs, 8, mixture=True)['mixture']
        assert mix['likely'] == (len(part) > 1) and (len(part) == 1 or {c['name'] for c in mix['components']} == set(part)), (part, mix)
    assert all(elements_of(m['formula']) <= {'Ca'} for m in match(G, ref['Calcite'], 'raman', libs, 8, elements=['Ca'])['matches'])
    names = [m['name'] for m in match(G, ref['Calcite'], 'raman', libs, 8, elements=['meteorite', 'Ca'])['matches']]
    assert names[0] == 'Calcite' and all(_listed(n.split('(')[0], METEORITIC) for n in names), names
    two = dict(id='x', technique='xrd', entries=[dict(name='Quartz', formula='SiO2'), dict(name='Quartz', formula='SiO2', cond='6 GPa'), dict(name='Seifertite', formula='SiO2', cond='6 GPa'), dict(name='Nitrogen', formula='N2')])
    raman = [dict(name=n, lo=88.0, peaks=[[at, 100.0]]) for n, at in (('Miersite', 94.0), ('GlassDy', 990.0), ('Quartz', 464.0), ('Glassy', 500.0))]
    assert [_tells('raman', e) for e in raman] == [False, False, True, True] and _tells('ftir', raman[0])
    assert _allowed(two, None).tolist() == [True, False, True, False] and _allowed(two, ['unusual', 'Si', 'N']).all()
    mica = np.array([[8.88, 1], [17.81, 1], [19.9, 1], [26.85, 1]])  # muscovite 002, 004, 110, 006
    assert _layers(mica, np.sin(np.radians(4.44))).tolist() == [True, True, False, True]
    olivine = L.load('usgs_splib07_vnir')
    k = next(i for i, e in enumerate(olivine[0]['entries']) if e['info'].startswith('KI3054 Fo66'))
    r = match(L.grid('vnir')[10:431], olivine[1][k][10:431] / 255 * (1 + 0.3 * L.grid('vnir')[10:431]), 'vnir', ['usgs_splib07_vnir'], 0.02)
    assert r['matches'][0]['name'] == 'Olivine' and r['matches'][0]['score'] > 90 and max(r['sample']['y']) == 1, r['matches'][0]
    print('matching self-check OK')
