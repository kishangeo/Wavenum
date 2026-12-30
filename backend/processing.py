"""File parsing and the non-destructive preprocessing pipeline.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
"""
import io
import re
from collections import Counter

import numpy as np
from pybaselines import Baseline
from scipy.linalg import solveh_banded
from scipy.signal import savgol_filter

import formats


# ---------------------------------------------------------------- parsing
def _rows_from_text(text):
    lines = text.replace('"', '').splitlines()
    # decimal commas, told from the number rows themselves: a full stop in a header line says nothing
    comma = [_comma_row(ln) for ln in lines]
    if any(comma):
        lines = [ln.replace(',', '.') if c else re.sub(r',\s*', ' ', ln) if re.search(r'[;\t]', ln) else ln for ln, c in zip(lines, comma)]
    return [_cells(ln) for ln in lines]


def _comma_row(ln):
    """'100,5;1,0': numbers separated by ';' or tab, at least one of them with a decimal comma."""
    cells = [t.strip() for t in re.split(r'[;\t]', ln) if t.strip()]
    return len(cells) > 1 and ',' in ln and all(re.fullmatch(r'[-+]?\d+(,\d+)?([eE][-+]?\d+)?', t) for t in cells)


def _decode(raw):
    """UTF-16 (with its byte-order mark, e.g. Excel's "Unicode text"), UTF-8, else Latin-1."""
    if raw[:2] in (b'\xff\xfe', b'\xfe\xff'):
        return raw.decode('utf-16', errors='replace')
    try:
        return raw.decode('utf-8-sig')
    except UnicodeDecodeError:
        return raw.decode('latin-1')


DECIMAL_COMMA = re.compile(r'[-+]?\d+,\d+(\s+[-+]?\d+(,\d+)?)+')


def _cells(ln):
    """Lines with , ; or tab split on those only, so header names may contain spaces ("quartz x") and empty
    cells stay in place (''); other lines split on whitespace."""
    ln = ln.strip('\r\n ')
    if not re.search(r'[,;\t]', ln):
        return ln.split()
    if DECIMAL_COMMA.fullmatch(ln.strip()):  # "100,5 1,2": decimal commas, columns separated by spaces
        return ln.replace(',', '.').split()
    cells = [t.strip() for t in re.split(r'[,;\t]', ln)]
    if any(re.search(r'\s', t) for t in cells):  # numbers separated by spaces as well ("100 1;", "100, 1 5")
        mixed = [t for t in re.split(r'[,;\s]+', ln) if t]
        if all(_to_float(t) is not None for t in mixed):
            return mixed
    return cells


def _to_float(tok):
    try:
        return float(tok)
    except (TypeError, ValueError):
        return None


def parse_table(rows):
    """rows: list of token lists. Finds the numeric block, skipping metadata/header lines. Empty cells
    read as missing (null in JSON), so tables whose columns differ in length keep every value; columns
    or rows with no value at all are dropped. Mirrors wavenum-core formats::parse_table."""
    def trim(r):
        while r and r[-1] in ('', None):
            r = r[:-1]
        return r
    gappy = [any(t in ('', None) for t in r) for r in rows]
    num = [[np.nan if t in ('', None) else _to_float(t) for t in trim(list(r))] for r in rows]
    is_num = [len(r) >= 2 and all(v is not None for v in r) and sum(not np.isnan(v) for v in r) >= 2 for r in num]
    if not any(is_num):
        raise ValueError('No columns of numbers found. Wavenum reads text tables (two or more columns of numbers, e.g. .csv or .txt), Excel workbooks and the instrument formats listed in the open box.')
    # column count: the most common among complete rows (rows with empty cells may be cut short)
    full = [len(r) for r, ok, g in zip(num, is_num, gappy) if ok and not g] or [max(len(r) for r, ok in zip(num, is_num) if ok)]
    ncol = Counter(full).most_common(1)[0][0]
    keep = [i for i, ok in enumerate(is_num) if ok and (len(num[i]) == ncol or (gappy[i] and len(num[i]) < ncol))]
    header = trim(list(rows[keep[0] - 1])) if keep[0] > 0 else []
    cols = [str(h) for h in header] if len(header) == ncol else [f'Column {i + 1}' for i in range(ncol)]
    data = np.array([num[i] + [np.nan] * (ncol - len(num[i])) for i in keep], float)
    data[~np.isfinite(data)] = np.nan
    data = data[np.isfinite(data).any(axis=1)]
    used = np.isfinite(data).any(axis=0)
    cols = [c for c, u in zip(cols, used) if u]
    names = [str(h) for h in header if h not in ('', None)]
    if len(header) != ncol and len(names) == len(cols):  # doubled separators in the data but not in the header
        cols = names
    return dict(columns=cols, data=[[v if np.isfinite(v) else None for v in col] for col in data[:, used].T.tolist()])


def parse_file(name, raw):
    reader = formats.reader_for(name)
    if reader in (formats.read_raw, formats.read_sp) and raw[:3] not in (b'RAW', b'PEP') and b'\0' not in raw[:2000]:
        reader = None  # a text table that is called .raw or .sp
    if reader is None and formats.is_gsas(raw):
        reader = formats.read_gsas
    if reader:
        try:
            t, w = reader(raw), formats.wavelength_of(name, raw)
            return dict(t, wavelength=w) if w else t
        except ValueError:
            raise
        except Exception as e:  # corrupt or unexpected variant of a binary format
            raise ValueError(f'Could not read {name}: {e}')
    if name.lower().endswith('.xls'):
        raise ValueError('Old .xls workbooks are not supported; save the file as .xlsx')
    if name.lower().endswith(('.xlsx', '.xlsm')):
        import openpyxl
        wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
        # the first sheet with columns of numbers; a note says so when there are others
        found, t, err = [], None, None
        for ws in wb.worksheets:
            try:
                r = parse_table([['' if v is None else v for v in r] for r in ws.iter_rows(values_only=True)])
            except ValueError as e:
                err = err or e
                continue
            found.append(ws.title)
            t = t or r
        wb.close()
        if t is None:
            raise err or ValueError('Workbook has no sheets')
        if len(found) > 1:
            t['note'] = f'Opened sheet “{found[0]}”. Not opened: ' + ', '.join(f'“{n}”' for n in found[1:])
        return t
    t, w = parse_table(_rows_from_text(_decode(raw))), formats.wavelength_of(name, raw)
    return dict(t, wavelength=w) if w else t


# ---------------------------------------------------------------- steps
def crop(x, y, p):
    m = (x >= p.get('min', -np.inf)) & (x <= p.get('max', np.inf))
    return (x[m], y[m]) if m.sum() >= 5 else (x, y)


def despike(x, y, p):
    """Cosmic-ray removal. A spike is a run of up to `width` points that starts with an outlying up-jump
    (modified Z-score of the first difference > threshold, Whitaker & Hayes 2018) and stands on flat ground:
    the steps just outside it, and from one side to the other, are at most 5 % of its height plus noise.
    Real bands, however sharp, have wings. Of all widths the one with the flattest ground is taken, so that
    the part of a cosmic ray that spills into the next point goes too. A straight line replaces the points."""
    thr, width = float(p.get('threshold', 7)), int(p.get('width', 3))
    y = np.asarray(y, float)
    n = len(y)
    if n < 5:
        return x, y
    d = np.diff(y)
    e = np.abs(d - np.median(d))
    if not e.any():
        return x, y
    slack = 1.5 * np.median(e) / 0.6745
    noise = (np.median(e) or np.median(e[e > 0])) / 0.6745  # coarse steps: most differences may be equal
    out = y.copy()
    i = 1
    while i < n - 1:
        end, flattest = 0, np.inf
        if out[i] - out[i - 1] > thr * noise:
            for b in range(i + 1, min(i + width, n - 1) + 1):
                h = out[i:b].max() - max(out[i - 1], out[b])
                step = max(abs(out[i - 1] - out[i - 2]) if i > 1 else 0.0,
                           abs(out[b + 1] - out[b]) if b < n - 1 else 0.0, abs(out[b] - out[i - 1]))
                if h > thr * noise and step < 0.05 * h + slack and step / h < flattest:
                    end, flattest = b, step / h
        if end:
            out[i:end] = out[i - 1] + (out[end] - out[i - 1]) * np.arange(1, end - i + 1) / (end - i + 1)
            i = end
        i += 1
    return x, out


def background(x, y, length=50.0):
    """Background of a Raman spectrum with fluorescence, as frontend/src/unmix.ts has it for maps: smooth over `length`
    (cm-1), whatever the point spacing. Asymmetrically reweighted penalised least squares (arPLS; Baek et al. 2015,
    Analyst 140, 250) in three passes; a polynomial is taken off first where that leaves clearly less."""
    y = np.asarray(y, float)
    n, span = len(y), abs(float(x[-1] - x[0]))
    if n < 5 or not span > 0:
        return np.zeros(n)
    lam = (length / (span / (n - 1))) ** 4
    ab = np.zeros((3, n))  # lam D'D, upper bands
    ab[2, :-2] += lam
    ab[2, 1:-1] += 4 * lam
    ab[2, 2:] += lam
    ab[1, 1:-1] -= 2 * lam
    ab[1, 2:] -= 2 * lam
    ab[0, 2:] += lam

    def passes(r):
        w = np.ones(n)
        for _ in range(3):
            for _ in range(30):
                a = ab.copy()
                a[2] += w
                z = solveh_banded(a, w * r, check_finite=False)
                d = r - z
                below = d[d < 0]
                if len(below) < 2 or not below.std() > 0:
                    break
                m, s = below.mean(), below.std()
                v = 1 / (1 + np.exp(np.minimum(50, 2 * (d - 2 * s + m) / s)))
                change, w0 = ((v - w) ** 2).sum(), (w ** 2).sum()
                w = v
                if change < 1e-4 * w0:
                    break
            r = r - z
        return r

    m = min(200, n)
    b = np.arange(n) * m // n
    t = np.bincount(b, y, m) / np.bincount(b, minlength=m)
    Q = np.linalg.qr(np.vander(np.linspace(-1, 1, m), min(20, int(span // (3.2 * length))) + 1))[0]
    for _ in range(30):
        z = Q @ (Q.T @ t)
        t = np.minimum(t, z)
    q = (np.arange(n) + 0.5) * m / n - 0.5
    a = np.clip(np.floor(q).astype(int), 0, m - 2)
    plain, bent = passes(y), passes(y - (z[a] + (q - a) * (z[a + 1] - z[a])))
    return y - (bent if np.abs(bent).sum() < 0.7 * np.abs(plain).sum() else plain)


def baseline(x, y, p):
    if len(y) < 5:  # too short to tell a background from the signal
        return x, y
    fit = Baseline(x_data=x)
    method = p.get('method', 'als')
    lam = 10 ** float(p.get('lam', 6))
    if method == 'als':
        b = fit.asls(y, lam=lam, p=float(p.get('p', 0.01)))[0]
    elif method == 'airpls':
        b = fit.airpls(y, lam=lam)[0]
    elif method == 'curved':
        b = background(x, y)
    elif method == 'poly':
        b = fit.imodpoly(y, poly_order=int(p.get('order', 3)))[0]
    else:  # rubberband: lower convex hull
        b = _rubberband(x, y)
    return x, y - b, b


def continuum(x, y, p):
    """Continuum removal for reflectance spectra: band depth 1 - R/Rc (bands point up) or the ratio R/Rc."""
    from library import continuum as hull
    if len(y) < 5 or not (np.diff(x) > 0).all() or y.max() <= 0:
        return x, y
    c = hull(x, y)
    r = np.where(c > 0, y / np.where(c > 0, c, 1), 1.0)
    return x, (r if p.get('as') == 'ratio' else 1 - r), c


def _rubberband(x, y):
    hull = []  # lower convex hull, monotone chain
    for i in np.argsort(x):
        while len(hull) >= 2:
            a, b = hull[-2], hull[-1]
            if (x[b] - x[a]) * (y[i] - y[a]) - (y[b] - y[a]) * (x[i] - x[a]) <= 0:
                hull.pop()
            else:
                break
        hull.append(i)
    return np.interp(x, x[hull], y[hull])


def smooth(x, y, p):
    w = int(p.get('window', 9)) | 1  # force odd
    w = min(w, len(y) - (1 - len(y) % 2))
    if w < 3:
        return x, y
    if p.get('method', 'savgol') == 'savgol':
        return x, savgol_filter(y, w, min(int(p.get('order', 3)), w - 1))
    pad = np.pad(y, w // 2, mode='edge')
    return x, np.convolve(pad, np.ones(w) / w, mode='valid')


def normalize(x, y, p):
    method = p.get('method', 'minmax')
    if method == 'minmax':
        r = y.max() - y.min()
        return x, (y - y.min()) / r if r else y
    if method == 'vector':
        n = np.linalg.norm(y)
        return x, y / n if n else y
    if method == 'area':
        a = abs(np.trapezoid(y, x))
        return x, y / a if a else y
    s = y.std()  # snv
    return x, (y - y.mean()) / s if s else y


def derivative(x, y, p):
    """Savitzky-Golay derivative (order 1 or 2) with respect to x."""
    w = min(int(p.get('window', 11)) | 1, len(y) - (1 - len(y) % 2))
    order = int(p.get('order', 1))
    if w < 5:
        return x, y
    poly = max(int(p.get('poly', 3)), order + 1)

    def d(v, n):  # derivative by point number
        return savgol_filter(v, w, poly, deriv=n)
    # chain rule, so the result is right on unevenly spaced axes too (grating spectrometers, nm -> Raman shift)
    x1 = d(x, 1)
    if not (x1 > 0).all():  # repeated x values
        return x, savgol_filter(y, w, poly, deriv=order, delta=float(np.median(np.diff(x))) or 1.0)
    return x, d(y, 1) / x1 if order == 1 else (d(y, 2) * x1 - d(y, 1) * d(x, 2)) / x1 ** 3


def convert(x, y, p):
    """Unit conversions. t2a/a2t: transmittance <-> absorbance (%T if values exceed 1.5).
    nm2shift: wavelength (nm) -> Raman shift for the given laser. nm2wn: wavelength (nm) -> cm-1."""
    mode = p.get('mode', 't2a')
    if mode == 't2a':
        t = y / 100 if np.nanmax(y) > 1.5 else y
        return x, -np.log10(np.clip(t, 1e-6, None))
    if mode == 'a2t':
        return x, 100 * 10 ** (-y)
    if mode == 'nm2shift' and not float(p.get('laser', 532)) > 0:
        return x, y  # wavelength still being typed
    if mode in ('nm2shift', 'nm2wn'):
        ok = x > 0
        nx = (1e7 / float(p.get('laser', 532)) if mode == 'nm2shift' else 0) - 1e7 / x[ok]
        nx = nx if mode == 'nm2shift' else -nx
        o = np.argsort(nx)
        return nx[o], y[ok][o]
    return x, y


def resample(x, y, p):
    """Linear interpolation onto an evenly spaced x grid."""
    step = float(p.get('step', 1))
    if step <= 0 or step > x[-1] - x[0] or (x[-1] - x[0]) / step > 2_000_000:
        return x, y
    nx = np.arange(x[0], x[-1] + step * 1e-6, step)  # never past the data
    return nx, np.interp(nx, x, y)


def shift(x, y, p):
    """Calibration offset added to the x axis."""
    return x + float(p.get('dx', 0)), y


STEPS = dict(crop=crop, despike=despike, baseline=baseline, smooth=smooth, normalize=normalize,
             derivative=derivative, continuum=continuum, convert=convert, resample=resample, shift=shift)


def run_pipeline(x, y, steps):
    """Apply enabled steps in order. Returns dict(x, y, baseline?) where baseline is the
    curve estimated by the last baseline step plus the signal it was estimated on."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    o = np.argsort(x)
    x, y = x[o], y[o]
    out = {}
    for s in steps:
        if not s.get('enabled', True) or s['type'] not in STEPS:
            continue
        before = y
        r = STEPS[s['type']](x, y, s.get('params', {}))
        x, y = r[0], r[1]
        if len(r) == 3:
            out['baseline'] = dict(x=x.tolist(), y=r[2].tolist(), input=before.tolist())
    out.update(x=x.tolist(), y=y.tolist())
    return out


if __name__ == '__main__':  # self-check
    xs = np.linspace(100, 1800, 1701)
    peak = 100 / (1 + ((xs - 464) / 5) ** 2)
    ys = peak + 0.02 * xs + 50
    ys[700] += 500  # cosmic ray
    r = run_pipeline(xs, ys, [
        dict(type='crop', params=dict(min=200, max=1500)),
        dict(type='despike', params=dict(threshold=7, width=3)),
        dict(type='baseline', params=dict(method='als', lam=6, p=0.01)),
        dict(type='smooth', params=dict(method='savgol', window=7, order=3)),
        dict(type='normalize', params=dict(method='minmax')),
    ])
    rx, ry = np.array(r['x']), np.array(r['y'])
    assert rx[0] >= 200 and rx[-1] <= 1500
    assert abs(rx[ry.argmax()] - 464) < 2, rx[ry.argmax()]
    assert ry[np.abs(rx - 800).argmin()] < 0.05, 'spike or baseline survived'
    sharp = 100 / (1 + ((xs - 464) / 6) ** 2) + np.random.default_rng(0).normal(0, 0.5, xs.size)
    assert np.allclose(despike(xs, sharp, {})[1][350:380], sharp[350:380]), 'despike damaged a real peak'
    calcite = np.r_[np.zeros(20), 2, 3, 5, 11, 68, 100, 20, 5, 3, 2, 1, np.zeros(20)]  # as sharp as real bands get
    assert (despike(None, calcite, {})[1] == calcite).all(), 'despike damaged a sharp band'
    spill = sharp.copy()
    spill[500:502] += 300, 60  # a cosmic ray that spills into the next point
    assert np.abs(despike(xs, spill, {})[1] - sharp).max() < 5, 'part of a spike left'
    for m in ('airpls', 'curved', 'poly', 'rubberband'):
        b = run_pipeline(xs, peak + 0.02 * xs + 50, [dict(type='baseline', params=dict(method=m))])
        assert abs(np.array(b['x'])[np.argmax(b['y'])] - 464) < 2, m
    strong = peak + 4000 * np.exp(-((xs - 800) / 450) ** 2) + np.random.default_rng(0).normal(0, 1, xs.size)
    left = strong - background(xs, strong)
    assert abs(xs[left.argmax()] - 464) < 2 and np.abs(left[np.abs(xs - 464) > 100]).mean() < 2, 'strong fluorescence survived'
    t = parse_file('all.csv', b'a x,a y,b x,b y\n100,1,100,2\n200,3,,\n')  # columns of different lengths
    assert t['columns'][3] == 'b y' and t['data'][1] == [1, 3] and t['data'][3] == [2, None], t
    for raw, want in ((b'100 1;\n200 2;\n', [[100, 200], [1, 2]]), (b'100.0, 1.0 5.0\n200.0, 2.0 6.0\n', [[100, 200], [1, 2], [5, 6]]),
                      (b'100,5 1,2\n101,5 2\n', [[100.5, 101.5], [1.2, 2]]), (b'x\ty\n\t100\t\t1\n\t200\t\t2\n', [[100, 200], [1, 2]])):
        t = parse_file('m.txt', raw)
        assert t['data'] == want and (raw[:1] != b'x' or t['columns'] == ['x', 'y']), t
    import openpyxl  # uneven columns in a workbook
    wb, buf = openpyxl.Workbook(), io.BytesIO()
    for r in (['a x', 'a y', 'b x', 'b y'], [100, 1, 100, 2], [200, 3], [300, 5]):
        wb.active.append(r)
    wb.save(buf)
    t = parse_file('u.xlsx', buf.getvalue())
    assert t['data'][1] == [1, 3, 5] and t['data'][3] == [2, None, None], t
    for raw in (b'# Probe 3, 12.05.2026\nShift, cm-1;Int\n100,5;1,5\n101,5;2\n', 'Shift cm-1\tInt\n100.5\t1.5\n101.5\t2\n'.encode('utf-16'),
                b'"Shift cm-1","Int"\n"100.5","1.5"\n"101.5","2"\n'):
        t = parse_file('m.csv', raw)
        assert t['data'] == [[100.5, 101.5], [1.5, 2]] and t['columns'] == ['Shift cm-1', 'Int'], t
    xu = np.concatenate([np.linspace(100, 200, 200), np.linspace(202, 600, 200)])  # uneven axis
    for order, want in ((1, 800), (2, 2)):
        d = run_pipeline(xu, xu ** 2, [dict(type='derivative', params=dict(order=order, window=7))])
        assert abs(np.interp(400, d['x'], d['y']) - want) < 1e-6 * want, d
    xs2 = np.linspace(100, 200, 201)
    d1 = run_pipeline(xs2, xs2 ** 2, [dict(type='derivative', params=dict(order=1, window=7))])
    assert abs(d1['y'][100] - 2 * xs2[100]) < 1e-6
    assert abs(run_pipeline(xs2, np.full(201, 10.0), [dict(type='convert', params=dict(mode='t2a'))])['y'][0] - 1) < 1e-9
    sh = run_pipeline([532.0, 550.0, 600.0], [1, 2, 3], [dict(type='convert', params=dict(mode='nm2shift', laser=532))])
    assert abs(sh['x'][0]) < 1e-9 and abs(sh['x'][1] - 615.2) < 0.1, sh['x']
    lam = np.linspace(0.4, 2.5, 421)  # a sloping continuum with one 20 % band at 1.9 um
    refl = (0.3 + 0.1 * lam) * (1 - 0.2 * np.exp(-(((lam - 1.9) / 0.05) ** 2)))
    cr = run_pipeline(lam, refl, [dict(type='continuum', params={'as': 'depth'})])
    assert abs(max(cr['y']) - 0.2) < 1e-3 and abs(cr['x'][int(np.argmax(cr['y']))] - 1.9) < 0.006 and min(cr['y']) > -1e-12, max(cr['y'])
    assert abs(min(run_pipeline(lam, refl, [dict(type='continuum', params={'as': 'ratio'})])['y']) - 0.8) < 1e-3
    rs = run_pipeline([0, 1, 4], [0, 1, 4], [dict(type='resample', params=dict(step=0.5)), dict(type='shift', params=dict(dx=2))])
    assert len(rs['x']) == 9 and rs['x'][0] == 2 and rs['y'][3] == 1.5
    for s in (dict(type='convert', params=dict(mode='nm2shift', laser=0)), dict(type='resample', params=dict(step=5000)), dict(type='baseline', params={})):
        assert run_pipeline([1, 2, 4], [3, 1, 2], [s]) == dict(x=[1, 2, 4], y=[3, 1, 2]), s  # impossible settings leave the data alone
    assert parse_file('s.ras', b'*RAS_INT_START\n10 5 1\n11 7 1\n12 6 1\n*RAS_INT_END')['data'][1] == [5, 7, 6]
    assert parse_file('s.raw', b'10 5\n11 7\n12 6\n')['data'][1] == [5, 7, 6]
    t = parse_file('a.txt', b'# meta line\nShift;Int\n100,5;1,0\n101,5;2,0\n102,5;3,0\n')
    assert t['columns'] == ['Shift', 'Int'] and t['data'][0][0] == 100.5, t
    print('processing ok')
