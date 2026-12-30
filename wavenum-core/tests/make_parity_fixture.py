"""Record reference outputs from the Python backend for the Rust parity test.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
Run from the repository root:  python wavenum-core/tests/make_parity_fixture.py
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'backend'))
import analysis  # noqa: E402
import library as L  # noqa: E402
import matching  # noqa: E402
import peaks  # noqa: E402
import processing  # noqa: E402

out = {}


def lor(x, c, h, w):
    return h / (1 + ((x - c) / (w / 2)) ** 2)


def noise(n, seed):
    return np.random.default_rng(seed).normal(0, 1, n)


# --- formats
fmt = {}
for p in sorted((ROOT / 'samples' / 'formats').glob('*')):
    try:
        t = processing.parse_file(p.name, p.read_bytes())
    except Exception as e:  # noqa: BLE001
        continue
    x, y = np.array(t['data'][0]), np.array(t['data'][-1])
    fmt[p.name] = dict(n=len(x), xmin=float(x.min()), xmax=float(x.max()), ymin=float(y.min()), ymax=float(y.max()),
                       ymean=float(y.mean()))
out['formats'] = fmt

# --- bundled example files (samples/examples): every column, so the column picker is covered too
ex = {}
for p in sorted((ROOT / 'samples' / 'examples').glob('*')):
    if p.suffix.lower() not in ('.txt', '.csv', '.xy', '.xlsx', '.jdx', '.xrdml', '.cif') or p.name == 'README.txt':
        continue
    t = processing.parse_file(p.name, p.read_bytes())
    cols = [np.array(c) for c in t['data']]
    ex[p.name] = dict(columns=t['columns'], n=len(cols[0]), xmin=float(cols[0].min()), xmax=float(cols[0].max()),
                      ymax=[float(c.max()) for c in cols[1:]], ysum=[float(c.sum()) for c in cols[1:]])
out['examples'] = ex

# --- pipeline
x = np.arange(100, 1801, 1.0)
y = lor(x, 464, 100, 10) + lor(x, 1086, 60, 8) + 0.03 * x + 40 * np.exp(-((x - 900) / 500) ** 2) + noise(len(x), 1)
y[700] += 400
pipes = {
    'als': [dict(type='baseline', params=dict(method='als', lam=6, p=0.01))],
    'curved': [dict(type='baseline', params=dict(method='curved'))],
    'airpls': [dict(type='baseline', params=dict(method='airpls', lam=6))],
    'poly': [dict(type='baseline', params=dict(method='poly', order=3))],
    'rubberband': [dict(type='baseline', params=dict(method='rubberband'))],
    'despike': [dict(type='despike', params=dict(threshold=7, width=3))],
    'savgol': [dict(type='smooth', params=dict(method='savgol', window=11, order=3))],
    'continuum': [dict(type='continuum', params={'as': 'ratio'})],
    'moving': [dict(type='smooth', params=dict(method='moving', window=9))],
    'deriv2': [dict(type='derivative', params=dict(order=2, window=15, poly=3))],
    'snv': [dict(type='normalize', params=dict(method='snv'))],
    'area': [dict(type='normalize', params=dict(method='area'))],
    'vector': [dict(type='normalize', params=dict(method='vector'))],
    'full': [dict(type='crop', params=dict(min=150, max=1700)), dict(type='despike', params={}),
             dict(type='baseline', params=dict(method='als', lam=6, p=0.01)),
             dict(type='smooth', params=dict(method='savgol', window=9, order=3)),
             dict(type='normalize', params=dict(method='minmax'))],
}
out['pipeline_input'] = dict(x=x.tolist(), y=y.tolist())
out['pipeline'] = {k: processing.run_pipeline(x, y, v)['y'] for k, v in pipes.items()}
out['pipeline_steps'] = pipes

# --- peaks
xp = np.arange(300, 700, 0.5)
yp = lor(xp, 400, 30, 10) + lor(xp, 464, 100, 8) + lor(xp, 480, 45, 12) + lor(xp, 620, 15, 20) + 2 + 0.4 * noise(len(xp), 2)
out['peaks_input'] = dict(x=xp.tolist(), y=yp.tolist())
out['find'] = peaks.find(xp, yp, prominence=0.05, height=0.0, distance=5)
out['fit'] = {prof: peaks.fit(xp, yp, [400, 464, 480, 620], prof)['table'] for prof in ('lorentzian', 'gaussian', 'voigt')}

# --- library top peaks recomputed from stored rows
lib_checks = {}
for lid in ('rod_raman', 'rruff_ftir', 'starter'):
    try:
        meta, M = L.load(lid)
    except FileNotFoundError:
        continue
    lib_checks[lid] = {str(k): L.top_peaks(M[k], meta['technique']) for k in range(0, len(meta['entries']), max(1, len(meta['entries']) // 40))}
out['top_peaks'] = lib_checks

# --- matching
libs = [l['id'] for l in L.list_libraries()]
g = np.arange(100, 1800, 1.0)
qz = lor(g, 466, 100, 12) + lor(g, 208, 25, 12) + lor(g, 130, 25, 12) + lor(g, 357, 8, 12)
cc = lor(g, 1086, 100, 12) + lor(g, 282, 30, 12) + lor(g, 713, 12, 12) + lor(g, 156, 15, 12)
fo = lor(g, 824, 85, 10) + lor(g, 856, 100, 10) + lor(g, 920, 15, 10) + lor(g, 965, 15, 10)
queries = {
    'quartz': dict(x=g, y=qz + 0.5 * noise(len(g), 3), technique='raman', mixture=True),
    'fo_cal': dict(x=g, y=fo + 0.7 * cc + 0.5 * noise(len(g), 4), technique='raman', mixture=True),
    'three': dict(x=g, y=qz + 0.7 * cc + 0.6 * fo + 0.5 * noise(len(g), 7), technique='raman', mixture=True),
    'noisy': dict(x=g, y=qz + 0.7 * cc + 100 + 6 * noise(len(g), 12), technique='raman', mixture=True),
    'noisy_bg': dict(x=g, y=qz + 0.7 * cc + 100 + 0.2 * g + 6 * noise(len(g), 13), technique='raman', mixture=True, auto_baseline=True),
    'spikes': dict(x=g, y=qz + 0.5 * noise(len(g), 9) + 500 * (g == 612) + 150 * (g == 613) + 300 * (g == 1400), technique='raman', auto_baseline=True),
    'moved': dict(x=g + 6, y=qz + 0.5 * noise(len(g), 8), technique='raman'),
    'elements': dict(x=g, y=fo + 0.7 * cc + 0.5 * noise(len(g), 4), technique='raman', mixture=True, elements=['Ca', 'Mg', 'Si', 'Fe']),
    'meteorite': dict(x=g, y=fo + 0.7 * cc + 0.5 * noise(len(g), 4), technique='raman', mixture=True, elements=['meteorite']),
    'quartz_peaks': dict(x=g, y=qz + 0.5 * noise(len(g), 3), technique='raman', weights=[0.0, 0.0, 1.0]),
    'quartz_bg': dict(x=g, y=qz + 200 + 0.1 * g + 0.5 * noise(len(g), 5), technique='raman', auto_baseline=True),
    'quartz_fluorescent': dict(x=g, y=qz + 30 * np.max(qz) * np.exp(-((g - 900) / 700) ** 2) + 0.5 * noise(len(g), 6), technique='raman', auto_baseline=True),
}
meta, M = L.load('rruff_ftir')
gf = L.grid('ftir')
k = next(i for i, e in enumerate(meta['entries']) if e['name'] == 'Calcite')
e = meta['entries'][k]
m = (gf >= e['lo']) & (gf <= e['hi'])
queries['ftir_calcite'] = dict(x=gf[m] + 2, y=M[k][m] / 255.0, technique='ftir')
queries['ftir_background'] = dict(x=gf[m], y=M[k][m] / 255.0 + 0.8 * (gf[m] / 4000) ** 2 + 0.1, technique='ftir', auto_baseline=True)
kq = next(i for i, e in enumerate(meta['entries']) if e['name'] == 'Quartz' and e['hi'] > 3900)
queries['ftir_mixture'] = dict(x=gf[m], y=(M[k][m] * 0.6 + M[kq][m] * 0.4) / 255.0, technique='ftir', mixture=True)
meta, _ = L.load('cod_minerals_xrd')
e = next(e for e in meta['entries'] if e['name'] == 'Forsterite')
xx = np.arange(10, 80, 0.02)
rp = np.array(e['peaks'])
queries['xrd_fo'] = dict(x=xx, y=(rp[:, 1, None] * np.exp(-0.5 * ((xx[None, :] - rp[:, 0, None] - 0.13) / 0.07) ** 2)).sum(0)
                         + 0.5 * noise(len(xx), 6) + 5, technique='xrd', tolerance=0.2)
ys = 60.0 + 0.5 * noise(len(xx), 11)
for name, f in (('Forsterite', 1000), ('Magnetite', 600), ('Calcite', 400)):
    rp = np.array(next(e for e in meta['entries'] if e['name'] == name)['peaks'])
    ys = ys + f / 100 * (rp[:, 1, None] * np.exp(-0.5 * ((xx[None, :] - rp[:, 0, None] - 0.03) / 0.05) ** 2)).sum(0)
rs = matching._reflections(dict(peaks=rp.tolist()), 0.4133, 2, 25)  # synchrotron: narrow lines at small angles
xs = np.arange(2, 25, 0.005)
queries['xrd_short'] = dict(x=xs, y=(rs[:, 1, None] * np.exp(-0.5 * ((xs[None, :] - rs[:, 0, None] - 0.01) / 0.02) ** 2)).sum(0)
                            + 0.5 * noise(len(xs), 8) + 5, technique='xrd', tolerance=0.2, wavelength=0.4133)
queries['xrd_three'] = dict(x=xx, y=ys, technique='xrd', tolerance=0.2, mixture=True, elements=['Mg', 'Si', 'Fe', 'Ca'])
xw = np.arange(2, 130, 0.02)  # beyond the references, 4 to 90 degrees
queries['xrd_wide'] = dict(x=xw, y=np.interp(xw, xx, ys, 60, 60) + sum(500 * np.exp(-0.5 * ((xw - c) / 0.05) ** 2) for c in (3.1, 95.2, 101.7, 118.4)),
                           technique='xrd', tolerance=0.2, mixture=True, auto_baseline=True)
meta, M = L.load('usgs_splib07_vnir')
gv = L.grid('vnir')
for k, e in enumerate(meta['entries']):
    if e['info'].startswith(('KI3054 Fo66', 'CM9')) or (e['name'], e['lo'] < 0.5) == ('Jarosite', True) and 'vnir_Jarosite' not in queries:
        m = (gv >= max(e['lo'], 0.4)) & (gv <= min(e['hi'], 2.5))
        queries['vnir_' + e['name']] = dict(x=gv[m], y=M[k][m] / 255.0, technique='vnir', tolerance=0.02)
mres = {}
for name, qd in queries.items():
    kw = dict(tol=qd.get('tolerance', 8.0), mixture=qd.get('mixture', False), auto_baseline=qd.get('auto_baseline', False), wavelength=qd.get('wavelength', matching.CU_KA),
              weights=qd.get('weights', [0.4, 0.6, 0] if qd['technique'] in ('ftir', 'vnir') else [0.4, 0.2, 0.4]), elements=qd.get('elements'))
    r = matching.match(qd['x'], qd['y'], qd['technique'], libs, **kw)
    mres[name] = dict(
        query=dict(x=np.asarray(qd['x']).tolist(), y=np.asarray(qd['y']).tolist(), technique=qd['technique'], **kw),
        top=[dict(name=t['name'], score=t['score']) for t in r['matches'][:5]],
        sample=None if not r.get('sample') else [len(r['sample']['y']), sum(r['sample']['y'])],
        mixture=None if r['mixture'] is None else dict(names=[c['name'] for c in r['mixture']['components']],
                                                       weights=[c.get('weight') for c in r['mixture']['components']],
                                                       shifts=[c['shift'] for c in r['mixture']['components']],
                                                       areas=[sum(c['y']) for c in r['mixture']['components']], n=len(r['mixture']['x']),
                                                       alternatives=[c['alternatives'] for c in r['mixture']['components']],
                                                       likely=r['mixture']['likely']))
out['match'] = mres
out['libraries'] = libs
out['library_technique'] = {l['id']: l['technique'] for l in L.list_libraries()}

# --- PCA
sp = [dict(x=g.tolist(), y=(qz * s + noise(len(g), 10 + i)).tolist()) for i, s in enumerate((1, 0.8, 1.2))]
sp += [dict(x=g.tolist(), y=(cc * s + noise(len(g), 20 + i)).tolist()) for i, s in enumerate((1, 1.3, 0.9))]
r = analysis.pca(sp, clusters=2)
out['pca'] = dict(spectra=sp, explained=r['explained'], clusters=r['clusters'])

dest = Path(__file__).with_name('fixtures') / 'parity.json'
dest.parent.mkdir(exist_ok=True)
dest.write_text(json.dumps(out))
print('wrote', dest, round(dest.stat().st_size / 1e6, 1), 'MB;', len(fmt), 'format files;', len(mres), 'match queries')
