"""Spectra of lunar sites from the Moon Mineralogy Mapper (M3, a NASA instrument on ISRO's Chandrayaan-1), level 2 reflectance.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

The strips are gigabytes each but stored line by line, so only the lines around each site are fetched, by HTTP range requests.
    python backend/m3_moon.py index    strips over each site, from the Orbital Data Explorer (databases/raw/m3/strips.json)
    python backend/m3_moon.py fetch    spectra around each site (databases/raw/m3/patches/*.npz); run again to resume
"""
import csv
import http.client
import json
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import numpy as np

RAW = Path(__file__).resolve().parent.parent / 'databases' / 'raw' / 'm3'
HOST, BASE = 'planetarydata.jpl.nasa.gov', '/img/data/m3/'
_t = threading.local()


def get(path, a, n):
    """Bytes a..a+n-1 of a file in the archive; waits longer and longer when the server is busy."""
    for wait in (30, 60, 120, 240, 0):
        try:
            if getattr(_t, 'c', None) is None:
                _t.c = http.client.HTTPSConnection(HOST, timeout=90)
            _t.c.request('GET', BASE + path, headers={'Range': f'bytes={a}-{a + n - 1}'})
            r = _t.c.getresponse()
            if r.status != 206:
                raise OSError(f'HTTP {r.status} {path}')
            b = r.read()
            if len(b) == n:
                return b
            raise OSError(f'{len(b)} of {n} bytes {path}')
        except (OSError, http.client.HTTPException) as e:
            _t.c, err = None, e
            time.sleep(wait)
    raise err


def loc(s, line, n=1):
    """Longitude and latitude of n lines of a strip, shape (n, samples)."""
    a = np.frombuffer(get(s['loc'], line * s['ns'] * 24, n * s['ns'] * 24), '<f8').reshape(n, 3, s['ns'])
    return a[:, 0] % 360, a[:, 1]


# name, latitude, longitude (IAU Gazetteer of Planetary Nomenclature; landing sites from the mission reports), kind of terrain
SITES = [('Apollo 11 site', .6741, 23.4732, 'mare'), ('Apollo 12 site', -3.0128, 336.5781, 'mare'), ('Apollo 14 site', -3.6459, 342.5281, 'highland'),
         ('Apollo 15 site', 26.1324, 3.6333, 'mare'), ('Apollo 16 site', -8.9734, 15.5011, 'highland'), ('Apollo 17 site', 20.1911, 30.7723, 'mare'),
         ('Luna 16 site', -.5137, 56.3638, 'mare'), ('Luna 20 site', 3.7863, 56.6242, 'highland'), ('Luna 24 site', 12.7145, 62.2129, 'mare'),
         ("Chang'e 3 site", 44.1214, 340.4884, 'mare'), ("Chang'e 4 site", -45.4446, 177.5991, 'mare'), ("Chang'e 5 site", 43.06, 308.08, 'mare'),
         ("Chang'e 6 site", -41.63, 206.02, 'mare'), ('Chandrayaan-3 site', -69.3734, 32.3198, 'highland'),
         ('Mare Imbrium', 34.7244, 345.0914, 'mare'), ('Mare Serenitatis', 27.2879, 18.3596, 'mare'), ('Mare Tranquillitatis', 8.3487, 30.8346, 'mare'),
         ('Mare Crisium', 16.1774, 59.1037, 'mare'), ('Mare Fecunditatis', -7.835, 53.6691, 'mare'), ('Mare Nectaris', -15.1852, 34.6021, 'mare'),
         ('Mare Humorum', -24.4785, 321.4284, 'mare'), ('Mare Nubium', -20.5894, 342.7128, 'mare'), ('Mare Frigoris', 57.5923, 359.9936, 'mare'),
         ('Oceanus Procellarum', 20.6714, 303.3226, 'mare'), ('Mare Orientale', -19.8655, 265.3297, 'mare'), ('Mare Moscoviense', 27.2816, 148.1225, 'mare'),
         ('Mare Ingenii', -33.2458, 164.8268, 'mare'), ('Mare Smythii', -1.7088, 87.0495, 'mare'), ('Mare Marginis', 12.7019, 86.5153, 'mare'),
         ('Mare Vaporum', 13.2, 4.09, 'mare'), ('Mare Cognitum', -10.5308, 337.6856, 'mare'),
         ('Aristarchus crater', 23.7299, 312.5099, 'crater'), ('Copernicus crater', 9.6209, 339.9214, 'crater'), ('Kepler crater', 8.121, 321.9913, 'crater'),
         ('Tycho crater', -43.2958, 348.7847, 'crater'), ('Bullialdus crater', -20.7477, 337.7368, 'crater'), ('Theophilus crater', -11.4524, 26.2847, 'crater'),
         ('Tsiolkovskiy crater', -20.3789, 128.9715, 'crater'), ('Jackson crater', 22.05, 196.6814, 'crater'), ('Giordano Bruno crater', 35.9686, 102.8933, 'crater'),
         ('Proclus crater', 16.0878, 46.8943, 'crater'), ('Langrenus crater', -8.8604, 61.038, 'crater'), ('King crater', 4.9617, 120.4943, 'crater'),
         ('Aristillus crater', 33.8808, 1.2075, 'crater'), ('Eratosthenes crater', 14.4737, 348.6838, 'crater'), ('Finsen crater', -42.2914, 182.2795, 'crater'),
         ('Hausen crater', -65.1105, 271.5095, 'crater'), ('Ohm crater', 18.3205, 246.2242, 'crater'), ('Necho crater', -5.2483, 123.2445, 'crater'),
         ('Stevinus crater', -32.4902, 54.1372, 'crater'), ('Petavius crater', -25.3914, 60.7776, 'crater'), ('Alphonsus crater', -13.3879, 357.1537, 'crater')]
HALF = 30  # pixels (140 m) each side of the site


def km(lo, la, lon, lat):
    return 30.32 * np.hypot(((lo - lon + 180) % 360 - 180) * np.cos(np.radians(lat)), la - lat)


def index():
    """Strips over each site: identifiers and latitude range from the Orbital Data Explorer, image size from the volume index."""
    size = {}
    for r in csv.reader(open(RAW / 'L2_INDEX.TAB', encoding='ascii', errors='replace')):
        r = [v.strip() for v in r]
        l2 = r[4].rsplit('/', 1)[0]
        size[r[2]] = {'id': r[2][:18], 'ns': int(r[13]), 'nl': int(r[14]), 'nb': int(r[15]), 'temp': float(r[39]),
                      'loc': f"CH1M3_0003/{l2[:-2]}L1B/{r[23]}", 'rfl': f'CH1M3_0004/{l2}/{r[2]}.IMG'}
    out = {}
    for name, lat, lon, _ in SITES:
        d, e = .05, .05 / np.cos(np.radians(lat))
        u = ('https://oderest.rsl.wustl.edu/live2/?output=JSON&target=moon&query=product&results=mpf&ihid=CH1-ORB&iid=M3&pt=REFIMG&limit=60'
             f'&minlat={lat - d:.3f}&maxlat={lat + d:.3f}&westernlon={(lon - e) % 360:.3f}&easternlon={(lon + e) % 360:.3f}')
        P = json.load(urlopen(u, timeout=60))['ODEResults'].get('Products')
        P = P['Product'] if isinstance(P, dict) else []
        P = [p for p in (P if isinstance(P, list) else [P]) if p['pdsid'][:3] == 'M3G' and p['pdsid'] in size]  # global mode, 85 bands
        out[name] = [size[p['pdsid']] | {'lat': [float(p['Minimum_latitude']), float(p['Maximum_latitude'])]} for p in P]
        print(name, len(out[name]), flush=True)
    json.dump(out, open(RAW / 'strips.json', 'w'))


def patch(s, lat, lon):
    """Reflectance (bands, lines, samples) around a site in one strip and its distance in km, or a reason why not."""
    a, b = s['lat']
    per = s['nl'] / (b - a)  # lines per degree
    down = True  # the first line is the northern end, unless the first look says otherwise
    line = (b - lat) * per
    for k in range(6):
        i = int(np.clip(line, HALF, s['nl'] - HALF - 1))
        lo, la = loc(s, i)
        d = km(lo[0], la[0], lon, lat)
        j = int(d.argmin())
        off = lat - la[0, j]
        if k == 0 and abs(off) > 1.5:
            down, line = False, (lat - a) * per
            continue
        if abs(off) * 30.32 < .15 or abs(off * per) < 1:
            break
        line = i - off * per * (1 if down else -1)
    if d[j] > .5 or not HALF <= j < s['ns'] - HALF:
        return f'{d[j]:.1f} km away, sample {j}'
    n = 2 * HALF + 1
    a = np.frombuffer(get(s['rfl'], (i - HALF) * s['ns'] * s['nb'] * 4, n * s['ns'] * s['nb'] * 4), '<f4').reshape(n, s['nb'], s['ns'])
    return a[:, :, j - HALF:j + HALF + 1].transpose(1, 0, 2), round(float(d[j]), 2)


def fetch(only='', most=3):
    strips = json.load(open(RAW / 'strips.json'))
    (RAW / 'patches').mkdir(exist_ok=True)

    def one(site):
        name, lat, lon, _ = site
        have, log = 0, []
        for s in strips[name]:
            f = RAW / 'patches' / f"{name}_{s['id']}.npz"
            if have == most:
                break
            if not f.exists():
                p = patch(s, lat, lon)
                if isinstance(p, str):
                    log.append(p)
                    continue
                if np.mean((p[0][5:80] > 0) & (p[0][5:80] < 1)) < .95:
                    log.append('missing values')
                    continue
                np.savez_compressed(f, r=p[0], km=p[1], temp=s['temp'])
            have += 1
        print(f'{name}: {have} of {len(strips[name])} strips', log[:3] or '', flush=True)
    with ThreadPoolExecutor(2) as pool:  # two connections: the archive answers 503 to more
        list(pool.map(one, [s for s in SITES if only in s[0]]))


if __name__ == '__main__':
    {'index': index, 'fetch': fetch}[sys.argv[1]](*sys.argv[2:])
