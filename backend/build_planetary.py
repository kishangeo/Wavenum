"""Reflectance libraries of minerals, meteorites, lunar samples and planetary surfaces, from open mission and laboratory archives.

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

Usage:  python backend/build_planetary.py [relab] [mars] [surfaces] [moon] [jaxa]      (raw files: databases/raw, see the functions)
"""
import html
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import library as L  # noqa: E402

RAW = Path(__file__).resolve().parent.parent / 'databases' / 'raw'
RELAB = ('RELAB, Brown University (NASA Planetary Data System, urn:nasa:pds:relab, public). Pieters & Hiroi (2004) LPSC 35, 1720; '
         'Milliken et al. (2016) LPSC 47, 2058. Name the investigators of the samples when you publish.')
# treated or mixed samples do not stand for their class
TREATED = re.compile(r'altered|heat|irradiat|laser|shock|mix|\bmixed|%|\+|sugar|epoxy|coat|dope|separat|residue|leach|washed|acid|fusion crust|weathered ext|'
                     r'metal|troilite|dehydrat|hydrated at|pellet of|coarse frac|depleted|enriched|wet |cooled|temperature|deg ?c|\bK\b.*temp|polish|\dC \d+ days', re.I)
CLASSES = [  # pattern in the description (or name) -> class shown as the name of the match
    (r'\bLL ?[3-7]?\b|\bLL chondrite', 'LL ordinary chondrite'), (r'\bL ?[3-7]\b|\bL chondrite', 'L ordinary chondrite'), (r'\bH ?[3-7]\b|\bH chondrite', 'H ordinary chondrite'),
    (r'\bCM ?\d?\b', 'CM carbonaceous chondrite'), (r'\bCI ?\d?\b', 'CI carbonaceous chondrite'), (r'\bCV ?\d?\b', 'CV carbonaceous chondrite'), (r'\bCO ?\d?\b', 'CO carbonaceous chondrite'),
    (r'\bCK ?\d?\b', 'CK carbonaceous chondrite'), (r'\bCR ?\d?\b', 'CR carbonaceous chondrite'), (r'\bC[HB] ?\d?\b', 'CH/CB carbonaceous chondrite'), (r'\bC2\b', 'C2 carbonaceous chondrite'),
    (r'enstatite chondrite|\bE[HL]? ?[3-7]\b', 'Enstatite chondrite'), (r'\bR ?[3-6]\b|R chondrite', 'R chondrite'), (r'howardite', 'Howardite'), (r'eucrite', 'Eucrite'), (r'diogenite', 'Diogenite'),
    (r'ureilite', 'Ureilite'), (r'aubrite', 'Aubrite'), (r'acapulco', 'Acapulcoite'), (r'lodranite', 'Lodranite'), (r'angrite', 'Angrite'), (r'brachinite', 'Brachinite'), (r'winonaite', 'Winonaite'),
    (r'shergottite', 'Shergottite (Mars)'), (r'nakhlite', 'Nakhlite (Mars)'), (r'chassignite|NWA ?2737', 'Chassignite (Mars)'), (r'mesosiderite', 'Mesosiderite'), (r'pallasite', 'Pallasite'), (r'\biron\b', 'Iron meteorite')]
# Martian meteorites whose class is not in the description. LAP 04840 is filed under Mars but is an R chondrite.
MARS = [(r'ALHA ?77005|EETA ?79001|Y-984028|Shergotty|Zagami|LEW ?88516|QUE ?94201|Los Angeles', 'Shergottite (Mars)'), (r'Nakhla|Lafayette', 'Nakhlite (Mars)'),
        (r'Chassigny', 'Chassignite (Mars)'), (r'ALH ?84001', 'Orthopyroxenite (Mars)'), (r'NWA ?7034', 'Regolith breccia (Mars)'), (r'LAP ?04840', 'R chondrite')]
NUMBER = re.compile(r'[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?')
GROUPS = ['Olivine', 'Pyroxene', 'Orthopyroxene', 'Clinopyroxene', 'Plagioclase', 'Feldspar', 'Smectite', 'Serpentine', 'Chlorite', 'Mica', 'Amphibole', 'Garnet', 'Spinel', 'Zeolite', 'Bronzite', 'Hypersthene', 'Fassaite',
          'Ferrihydrite', 'Limonite', 'Palagonite', 'Maghemite', 'Schwertmannite', 'Hornblende', 'Labradorite', 'Bytownite', 'Oligoclase', 'Andesine', 'Tourmaline', 'Allophane', 'Imogolite', 'Hisingerite', 'Beidellite', 'Apatite']
# minerals that _minerals.json lacks, named as in the USGS library where that has them
MORE = ['Copiapite', 'Saponite', 'Ferrosaponite', 'Halloysite', 'Hectorite', 'Chrysotile', 'Buddingtonite', 'Chrysocolla', 'Stilbite', 'Clinoptilolite', 'Voltaite', 'Thomsonite', 'Sinjarite', 'Bilinite', 'Misenite',
        'Neotocite', 'Minnesotaite', 'Pumpellyite', 'Wustite', 'Feroxyhyte']
# misspellings, older names, varieties and short forms used by RELAB
ALIAS = dict(roemerite='Romerite', clinochrysotile='Chrysotile', montmorillionite='Montmorillonite', monomorillonite='Montmorillonite', clinochore='Clinochlore', clinoptitolite='Clinoptilolite', aragonit='Aragonite', hematit='Hematite',
             attapulgite='Palygorskite', feroxyhite='Feroxyhyte', kutnahorite='Kutnohorite', nitre='Niter', ripidolite='Chlorite', ureyite='Kosmochlor', peridot='Olivine',
             opx='Orthopyroxene', cpx='Clinopyroxene', clinpyroxene='Clinopyroxene', clinopyroxe='Clinopyroxene')
# RELAB doubts the name itself, or the sample holds more than one mineral
DOUBT = re.compile(r'(?<!soaked)\?|\(not |impur|possibl[ey]|rich soil|\bminor\b|inclusions? of|with some|ite & |ite/|ite-\w+ite\b|Orthopyroxene Hedenbergite', re.I)
# RELAB's own classification: Silicate (Ino), Pyroxene Clinopyroxene Diopside, free text
FILED = re.compile(r'(?:Silicate|Carbonate|Sulfate|Sulfide|Oxide|Hydroxide|Phosphate|Halide|Nitrate|Titanate|Element)\s*(?:\(\w+\))?\s*,\s*([^,]+)')
# not used then: rocks, reacted or impure samples, and names that contradict the classification
UNFIT = re.compile(r'anorthosite|websterite|harzburgite|serpentinite|amphibolite|\bcum\b|\bsoil|\breacted|annealed|oxidized|contaminat|\bsome\b|rich in|GPa|analog|condensed|unknown green|^Px\b|PYX168| or | / ', re.I)
# their spectrum shows another mineral (gypsum, copiapite, pyroxene, siderite, prehnite, tremolite, dolomite, hydrocerussite, pyrophyllite, goethite, hematite, chlorite, serpentine) or lacks the bands of the named one
WRONG = re.compile(r'(?:SPT128|PP-01|Copiapite \(orange\)|MAG116|OLV015|OLV101|WAR-8884|WAR-0482|PYX011|PYX127|PYX132|MEL106|12501 PbCO3|SPT114A|Wards Hornblnd|SPI113|MIN003)(?!\w)')
CATION, HYDRATE = dict(Mg='Magnesium', Na='Sodium', K='Potassium', Ca='Calcium', Fe='Iron', Al='Aluminum'), {'': '', '4': ' tetrahydrate', '6': ' hexahydrate', '9': ' nonahydrate', 'n': ' hydrate'}
WORD = re.compile(r"[A-Za-z][a-z]+(?:-\([A-Za-z]+\))?|\b[CO]PX\b")


def _meta():
    """Sample data from the PDS4 labels, cached in relab/meta.json."""
    p = RAW / 'relab' / 'meta.json'
    n = sum(1 for _ in (RAW / 'relab' / 'data_reflectance').glob('bdr*/*.xml'))
    if p.exists():
        m = json.loads(p.read_text())
        if len(m) == n:
            return m
    keep = {'specimen_id', 'specimen_name', 'specimen_description', 'specimen_type', 'material_type', 'specimen_min_size', 'specimen_max_size'}

    def one(f):
        g = dict(file=f.parent.name + '/' + f.stem)
        for a, b in re.findall(r'<(?:speclib:)?(\w+)[^>]*>([^<]*)(?=<)', f.read_text('utf-8', 'replace')):
            if a in keep and a not in g:
                g[a] = re.sub(r'\s+', ' ', html.unescape(b)).strip()
        return g
    with ThreadPoolExecutor(16) as pool:  # thousands of small files: waiting for the disk, not computing
        out = list(pool.map(one, sorted((RAW / 'relab' / 'data_reflectance').glob('bdr*/*.xml'))))
    p.write_text(json.dumps(out))
    return out


def _tab(path):
    a = [ln.split() for ln in path.read_text('latin-1').splitlines()]
    a = np.array([[float(v) for v in r[:2]] for r in a if len(r) >= 2 and NUMBER.fullmatch(r[0]) and NUMBER.fullmatch(r[1])])
    if len(a) < 30:
        return None
    x, y = a[:, 0] / 1000, a[:, 1]
    ok = (x >= 0.35) & (x <= 4.0) & (y > 0) & (y < 3)
    return (x[ok], y[ok]) if ok.sum() >= 30 else None


def _size(g):
    a, b = g.get('specimen_min_size', ''), g.get('specimen_max_size', '')
    return f'{a or 0}-{b} µm' if b not in ('', '0') else ''


def _namer(names):
    """Function: title of a RELAB sample -> name of the mineral, or None. names: mineral -> [formula, crystal system]."""
    element = {n for n, (f, _) in names.items() if re.fullmatch(r'[A-Z][a-z]?\d*', f) and n not in ('graphite', 'sulfur')}
    known = {n.lower(): n for n in GROUPS + MORE} | ALIAS | {n: n.capitalize() for n in names if len(n) > 3 and n not in element | {'silica', 'glass', 'water'}}
    salt = re.compile(rf"\b(?:{'|'.join(n for n in element if n.isalpha() and n not in ('iron', 'calcium', 'copper'))}) (?:sulfate|nitrate|carbonate|chloride|oxalate|oxide)(?: \w*hydrate)?\b", re.I)
    salt2 = re.compile(r'(?<!Oxidized )(Calcium|(?:Iron|Copper) \(I+\)) (nitrate|chloride|oxalate)( \w*hydrate)?\b', re.I)  # calcium carbonate is calcite, iron oxide says too little
    salt3 = re.compile(r'Salt crystals of (perchlorate|nitrate) ([A-Z][a-z]?)\(?(?:ClO4|NO3)\)?(\d?)-?([n\d]?)')

    def mineral(title):
        if DOUBT.search(title) or WRONG.match(title):
            return None
        title = re.sub(r'\b([A-Z][a-z]+)-([a-z]+)', lambda w: w[1] + w[2] if (w[1] + w[2]).lower() in known else w[0], title)  # Ferro-alluaudite
        hits = [w for w in WORD.finditer(title) if w.group(0).lower() in known]
        if not hits:  # Lead Sulfate is not lead
            s = salt.search(title)
            if s:
                return s.group(0).capitalize()
            if s := salt2.search(title):
                return s[1].replace(' (', '(') + (' ' + s[2] + (s[3] or '')).lower()
            s = salt3.search(title)  # Salt crystals of perchlorate Fe(ClO4)3-nH2O
            return s and CATION[s[2]] + ('(' + 'I' * int(s[3]) + ')' if s[2] == 'Fe' else '') + f' {s[1]}' + HYDRATE[s[4]]
        best = hits[0]
        for w in hits[1:]:  # Pyroxene Clinopyroxene Hedenbergite, Olivine (Fayalite): group first, then the mineral
            if known[best.group(0).lower()] not in GROUPS or title[best.end():w.start()].strip(' (;'):
                break
            best = w
        return known[best.group(0).lower()]
    for title, want in (('Lead Sulfate', 'Lead sulfate'), ('Magnesium Chloride Hexahydrate- MgCl2 hexahydrate', 'Magnesium chloride hexahydrate'), ('Glen Silver Pit rock- Beidellite', 'Beidellite'),
                        ('Sublimed Sulfur Powder', 'Sulfur'), ('Iron Oxide- Ferrihydrite aged longer', 'Ferrihydrite'), ('Pyroxene Clinopyroxene Hedenbergite- JA #7208 HED', 'Hedenbergite'), ('Olivine (Fayalite)', 'Fayalite'),
                        ('28nm serpentine w/o magnetite', 'Serpentine'), ('Laihunite (Olivine Ferrifayalite)', 'Laihunite'), ('Ferro-alluaudite P14', 'Ferroalluaudite'), ('Na-Montmorillonite SWy-1', 'Montmorillonite'), ('Wustite B (Magnetite impurity)', None), ('SC-1-1 CPX (not pyroxene)', None), ('Illite/Smectite', None),
                        ('Roemerite 93825', 'Romerite'), ('Mg-copiapite MC13', 'Copiapite'), ('Clinochore- CLI101', 'Clinochlore'), ('DH-213 CPX', 'Clinopyroxene'), ('Iron (III) Chloride Hexahydrate- FeCl3 hexahydrate (JB1638a)', 'Iron(III) chloride hexahydrate'),
                        ('Cupric Chloride Copper (II) Chloride Dihydrate- CuCl2', 'Copper(II) chloride dihydrate'), ('Salt crystals of perchlorate Mg(ClO4)2', 'Magnesium perchlorate'), ('Salt crystals of perchlorate Fe(ClO4)3-nH2O', 'Iron(III) perchlorate hydrate'),
                        ('Salt crystals of nitrate Na(NO3)', 'Sodium nitrate'), ('Salt crystals of perchlorate Ca(ClO4)2-4H2O', 'Calcium perchlorate tetrahydrate'), ('Possible saponite <45 um', None), ('PYX102', None)):
        assert mineral(title) == want, (title, mineral(title))

    def filed(title, desc):
        """Name from RELAB's classification, for samples with only a number as title."""
        if any(p.search(t) for p in (DOUBT, UNFIT, WRONG) for t in (title, desc)):
            return None
        m = FILED.match(desc)
        field = m[1] if m else desc.split(',')[0].strip()
        return mineral(field) if m or field.lower() in known else None
    for title, desc, want in (('PYX102', 'Silicate (Ino), Pyroxene Clinopyroxene Diopside , Locality unknown', 'Diopside'), ('OLV105', 'Silicate (Neso), Olivine , Knebelite- Highland Bell Mine', 'Olivine'), ('BE-21', 'Dolomite', 'Dolomite'), ('Alb 75', 'Silicate (Tecto), Plagioclase; Albite ,', 'Albite'), ('AZ-03', 'Phosphate, Apatite Vanadinite, From ASU', 'Vanadinite'),
                              ('H2N80', 'Silicate (Neso), Olivine Hortonolite Reacted , in a 1M solution', None), ('S13', 'Siderite / Fe-rich Dolomite', None), ('TR-4', 'Spectroscopy of clay minerals', None), ('Websterite', 'Silicate (Ino), Enstatite Orthopyroxene', None)):
        assert filed(title, desc) == want, (title, filed(title, desc))
    return lambda title, desc='': mineral(title) or filed(title, desc)


def build_relab():
    names = json.loads((L.LIB_DIR / '_minerals.json').read_text('utf-8'))
    mineral = _namer(names)
    minerals, meteorites, lunar = [], [], []
    for g in _meta():
        name, desc, kind = g.get('specimen_name', ''), g.get('specimen_description', ''), g.get('specimen_type', '')
        both = f'{name}, {desc}'
        if TREATED.search(both):
            continue
        t = None
        info = ', '.join(v for v in (re.sub(r'\s*\(.*', '', name)[:60], _size(g), g.get('specimen_id', ''), g['file'].split('/')[1]) if v)
        if 'Meteorite' in kind:
            head = desc[:70] if desc else name
            cls = 'Lunar meteorite' if kind == 'Lunar Meteorite' or 'lunar' in head.lower() else next((c for p, c in CLASSES if re.search(p, head, 0 if len(p) < 30 and p[0] == '\\' else re.I)), None)
            if cls is None and kind == 'Mars Meteorite':
                cls = next((c for p, c in MARS if re.search(p, both)), 'Martian meteorite')
            if name.startswith('Mars Meteorite ('):  # Mars Meteorite (Allan Hills ALHA77005): Pyroxene -> ALHA77005 Pyroxene
                info = info.replace('Mars Meteorite', re.sub(r'^Mars Meteorite \((?:[^)]* )?([^ )]+)\):? *', r'\1 ', name)[:80], 1)
            elif 'LAP04840' in desc:
                info = info.replace('Mars Meteorite:', 'LAP04840', 1)
            sub = re.search(r'\b(?:LL|L|H|C[MIVOKRHB]|E[HL]?|R) ?\d(?:\.\d+)?(?:-\d)?\b', head)
            if cls:
                meteorites.append((g, cls, (sub.group(0) + ', ' if sub else '') + info))
        elif kind == 'Returned Lunar Sample':
            d = desc.lower()
            cls = 'Lunar highland sample' if d.startswith('highland') else 'Lunar mare sample' if d.startswith('mare,') else 'Lunar breccia' if 'breccia' in d else 'Lunar basalt' if 'basalt' in d else 'Lunar impact melt' if 'impact melt' in d else None
            if cls:
                lunar.append((g, cls, info))
        elif g.get('material_type') == 'Mineral':
            m = mineral(name, desc)
            if m:
                minerals.append((g, m, info))
    for lid, title, rows in (('relab_minerals_vnir', 'RELAB minerals (reflectance)', minerals), ('relab_meteorites_vnir', 'RELAB meteorites (reflectance)', meteorites),
                             ('relab_lunar_vnir', 'RELAB lunar samples (reflectance)', lunar)):
        items = []
        with ThreadPoolExecutor(16) as pool:
            data = list(pool.map(lambda r: _tab(RAW / 'relab' / 'data_reflectance' / (r[0]['file'] + '.tab')), rows))
        for (g, n, info), d in zip(rows, data):
            if d is None or d[0].min() > 0.9 or d[0].max() < 2.0 or L.band_depth(*d).max() < 0.01:
                continue
            f, s = names.get(n.lower(), ['', ''])
            items.append(dict(name=n, info=info, formula=f, system=s, x=d[0], y=d[1]))
        print(lid, L.save_spectra(lid, title, 'vnir', RELAB, items), 'spectra,', len({i['name'] for i in items}), 'names')


def _fold(counts, vel, g):
    """Fold one temperature window: the two halves of the triangular sweep, with the folding point fitted, on the velocity grid g."""
    y, ch = counts.astype(float).copy(), np.arange(512)
    y[0] = y[1]
    flat = lambda a: a - np.polyval(np.polyfit(g, a, 3), g)  # noqa: E731

    def half(s):
        v = np.interp(ch + s, ch, vel)
        return np.interp(g, v[8:250], y[8:250]), np.interp(g, v[262:504][::-1], y[262:504][::-1])
    shifts = np.arange(-4, 4, 0.1)
    s = min(shifts, key=lambda s: ((flat(half(s)[0]) - flat(half(s)[1])) ** 2).sum())
    return sum(half(s))


def mer_spectra():
    """Folded 14.4 keV spectra of every target with published iron fractions: Spirit (a) and Opportunity (b)."""
    import csv
    D, g, out = RAW / 'mer', np.arange(-10.6, 10.6, 0.05), []
    num = lambda t: float(t) if re.fullmatch(r'\s*-?[\d.]+\s*', t or '') else 0.0  # noqa: E731
    for r, rover in (('a', 'Spirit'), ('b', 'Opportunity')):
        vel = np.array([[num(t) for t in row] for row in csv.reader(open(next((D / f'{r}_calib').rglob('*surface.csv')), encoding='latin-1'))])
        obs = {x[0][2:11]: x for x in csv.reader(open(D / f'{r}_obs.csv', encoding='latin-1')) if len(x) > 7}
        rows = list(csv.reader(open(D / 'fe' / f'mer{r}_mb_pct_total_fe.csv', encoding='latin-1')))
        head = rows[2]
        files = {}
        for f in (D / r).rglob('*.csv'):
            files.setdefault(int(f.parent.name[3:]), []).append(f)
        for x in rows:
            m = len(x) > 30 and re.match(r'\s*[AB](\d{3,4})(\w)\w\d \((.*)\)', x[1])
            if not m or int(m.group(1)) not in files:
                continue
            fs, target = files[int(m.group(1))], re.sub(r'\W', '', m.group(3).split('_')[-1]).lower()
            same = [f for f in fs if f.name[2:11] in obs and target[:5] in re.sub(r'\W', '', obs[f.name[2:11]][7]).lower()]
            total = np.zeros(len(g))
            for f in same or fs:
                c = np.array([[num(t) for t in row] for row in csv.reader(open(f))])
                if c.shape[0] != 512:
                    continue
                for w in range(c.shape[1]):
                    if c[:, w].sum() > 5e5 and vel[10, w] < -5:
                        total += _fold(c[:, w], vel[:, w], g)
            if total.max() > 0:
                pct = {head[k].strip(): num(x[k]) for k in range(2, 36, 2) if head[k].strip()}
                out.append(dict(rover=rover, sol=int(m.group(1)), kind='rock' if m.group(2) == 'R' else 'soil', target=m.group(3).replace('_', ' '), pct=pct,
                                x=g + 0.11, y=total))  # velocity relative to metallic iron: rhodium source + 0.11 mm/s
    return out


def build_mars_moss():
    full = {'Ol': 'olivine', 'Px': 'pyroxene', 'Ilm': 'ilmenite', 'Chr': 'chromite', 'Mt': 'magnetite', 'npOx': 'ferric oxide (npOx)', 'Fe3Sulfate': 'Fe3+ sulfate', 'Sulfate': 'Fe3+ sulfate', 'Jar': 'jarosite',
            'Fe3D3': 'Fe3+ (Fe3D3)', 'Pyr/Mar': 'pyrite/marcasite', 'Py/Mar': 'pyrite/marcasite', 'Hm': 'hematite', 'Gt': 'goethite', 'a-Fe': 'kamacite', 'Tr': 'troilite'}
    items = []
    for s in mer_spectra():
        p = sorted(((v, full[k]) for k, v in s['pct'].items() if k in full and v > 0), reverse=True)
        items.append(dict(name=f"{s['target']} (Mars {s['kind']})", formula=', '.join(f'{n} {v:.0f}' for v, n in p) + ' % of Fe', system='', info=f"{s['rover']}, sol {s['sol']}", x=s['x'], y=s['y']))
    print('mars_moessbauer', L.save_spectra('mars_moessbauer', 'Mars rovers, Mössbauer spectra with published iron fractions', 'moss',
          'NASA Planetary Data System (public): MER MIMOS II summed spectra (G. Klingelhöfer) and iron in phases (R. V. Morris); Morris et al. (2006, 2008) JGR Planets.', items))


def build_surfaces():
    """CRISM type spectra: minerals identified from Mars orbit (Viviano-Beck et al. 2014)."""
    items = []
    for f in sorted((RAW / 'crism_mica').glob('*.tab')):
        a = np.array([[float(v) for v in ln.split(',')[:2]] for ln in f.read_text().splitlines() if ln.strip()])
        ok = (a[:, 1] > 0) & (a[:, 1] < 5) & ((a[:, 0] < 1.0) | (a[:, 0] > 1.05))  # not the detector join
        n = f.stem.replace('crism_typespec_', '').replace('_', ' ')
        n = {'hcp': 'High-calcium pyroxene', 'lcp': 'Low-calcium pyroxene', 'hydrox fe sulf': 'Hydroxylated Fe sulfate', 'mono hyd sulf': 'Monohydrated sulfate', 'poly hyd sulf': 'Polyhydrated sulfate',
             'al smectite': 'Al smectite', 'fe smectite': 'Fe smectite', 'mg smectite': 'Mg smectite', 'co2 ice': 'CO2 ice', 'h2o ice': 'H2O ice', 'fe ca carbonate': 'Fe/Ca carbonate', 'mg carbonate': 'Mg carbonate',
             'fe olivine': 'Fe olivine', 'mg olivine': 'Mg olivine'}.get(n, n.capitalize())
        items.append(dict(name=f'{n} (Mars, CRISM)', info='type spectrum, ratioed I/F', x=a[ok, 0], y=a[ok, 1]))
    print('crism_types_vnir', L.save_spectra('crism_types_vnir', 'CRISM type spectra: minerals seen from Mars orbit', 'vnir',
          'Viviano-Beck et al. (2014) JGR Planets 119, 1403, doi:10.1002/2014JE004627; NASA Planetary Data System (public).', items))


def moon_spectra():
    """Per M3 strip: the soil at the site (median of 1.5 km) and the 25 pixels within 4 km with the strongest 1 um band."""
    from m3_moon import SITES
    kinds = {n: k for n, _, _, k in SITES}
    h = (RAW / 'm3' / 'rfl.hdr').read_text()
    w = np.array([float(v) for v in re.search(r'(?im)^wavelength\s*=\s*\{([^}]*)\}', h)[1].split(',')]) / 1000
    use = (w > .54) & (w < 2.55)  # noisy below; heat from the surface can remain above
    at = lambda r, c: r[np.abs(w - c) < .03].mean(0)
    for f in sorted((RAW / 'm3' / 'patches').glob('*.npz')):
        site, strip = f.stem.rsplit('_', 1)
        r = np.load(f)['r'].astype(float)
        r[(r <= 0) | (r > 1)] = np.nan
        soil = np.nanmedian(r[:, 25:36, 25:36].reshape(len(w), -1), axis=1)
        depth = 1 - at(r, .95) / (at(r, .75) + (at(r, 1.55) - at(r, .75)) * .25)
        depth[np.isnan(r[use]).any(0)] = -1
        fresh = np.nanmedian(r[:, *np.unravel_index(np.argsort(depth, axis=None)[-25:], depth.shape)], axis=1)
        # named by terrain: another pass over the same place was the best match in only 13 % of tests, so the place is a detail
        for what, y in (('soil', soil), ('fresh rock', fresh)):
            ok = use & np.isfinite(y)
            if ok.sum() > 60:
                yield dict(name=f'Lunar {kinds[site]} {what}, from orbit', x=w[ok], y=y[ok], info=f'{site}, {strip}')


def build_moon():
    print('m3_moon_vnir', L.save_spectra('m3_moon_vnir', 'Moon from orbit: landing sites, maria and craters (M3 on Chandrayaan-1)', 'vnir',
          'Moon Mineralogy Mapper (NASA) on Chandrayaan-1 (ISRO), level 2 reflectance CH1-ORB-L-M3-4-L2-REFLECTANCE-V1.0, NASA Planetary Data System; '
          'Green et al. 2011, J. Geophys. Res. 116, E00G19, doi 10.1029/2011JE003797', moon_spectra()))


def build_jaxa():
    """Asteroids: Ryugu grains (Hayabusa2, MicrOmega) and Itokawa (Hayabusa, NIRS). Terms of reuse not confirmed: kept on this computer."""
    items = []
    for f in sorted((RAW / 'jaxa' / 'ryugu_micromega').rglob('*.csv')):
        t = f.read_text().splitlines()
        if not t or not t[0].startswith('Wavelength (micron),Reflectance'):
            continue
        a = np.array([[float(v) for v in ln.split(',')[:2]] for ln in t[1:] if re.match(r'[\d.]+,-?[\d.]', ln)])
        ok = np.isfinite(a[:, 1]) & (a[:, 1] > 0)
        if ok.sum() > 100:
            items.append(dict(name='Ryugu grain (C-type asteroid)', info=f"{f.relative_to(RAW / 'jaxa' / 'ryugu_micromega').parts[0]}, MicrOmega", x=a[ok, 0], y=a[ok, 1]))
    x, day = 2.2478 - 0.02356 * np.arange(64), {}  # stored from long to short wavelength
    files = sorted((RAW / 'jaxa' / 'itokawa_td').rglob('*.fit'))
    with ThreadPoolExecutor(16) as pool:
        data = list(pool.map(Path.read_bytes, files))
    for f, b in zip(files, data):
        if len(b) >= 5760 + 256:
            y = np.frombuffer(b, '>f4', 64, 5760).astype(float)
            if np.isfinite(y).all() and (y[8:60] > 0).all():
                day.setdefault(f.parent.name, []).append(y / y[30])
    for d, v in day.items():
        if len(v) < 100:
            continue
        for k, part in enumerate(np.array_split(np.array(v), max(1, len(v) // 500))):
            y = np.median(part, 0)[2:60]
            items.append(dict(name='Itokawa (S-type asteroid)', info=f'Hayabusa NIRS, {d}, median of {len(part)} spectra ({k + 1})', x=x[2:60], y=y))
    print('jaxa_asteroids_vnir', L.save_spectra('jaxa_asteroids_vnir', 'Asteroids Ryugu and Itokawa (JAXA)', 'vnir', 'JAXA/ISAS DARTS and Astromaterials Science Research Group: Hayabusa2 returned samples '
          '(MicrOmega, IAS/CNES) and Hayabusa NIRS (Abe et al. 2006 Science 312, 1334).', items), len(day), 'days of Itokawa')


if __name__ == '__main__':
    steps = dict(relab=build_relab, mars=build_mars_moss, surfaces=build_surfaces, moon=build_moon, jaxa=build_jaxa)
    for name in (sys.argv[1:] or list(steps)):
        steps[name]()
