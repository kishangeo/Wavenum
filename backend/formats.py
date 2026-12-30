"""Instrument / exchange file readers. Each returns dict(columns=[...], data=[[x...],[y...]]).

Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

Text tables (.txt .csv .xy .xye .dat .asc .dpt .prn, RRUFF .txt) and .xlsx are handled in processing.py.
Here: JCAMP-DX (.jdx .dx .jcm), Galactic/Thermo SPC (.spc), Nicolet OMNIC (.spa), Bruker OPUS
(.0 .1 ...), PerkinElmer (.sp), Renishaw WiRE (.wdf), Agilent (.asp), ASD (.asd), PANalytical (.xrdml), Rigaku (.ras .rasx),
Bruker/Siemens (.uxd .raw .brml), Philips PC-APD (.rd), GSAS (.gss .gsa .fxye, known by their BANK line) and crystal structures (.cif -> computed powder pattern).
Files holding several spectra (maps, multi-file SPC) yield the first one.
"""
import io
import os
import re
import struct
import tempfile
import zipfile
import xml.etree.ElementTree as ET

import numpy as np


def _xy(x, y, xname='x', yname='y'):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    if ok.sum() < 3:
        raise ValueError('No usable data points in file')
    return dict(columns=[xname, yname], data=[x[ok].tolist(), y[ok].tolist()])


def _first_of(t, n, more=''):
    if n > 1:
        t['note'] = f'This file holds {n} spectra; the first one was opened.{more}'
    return t


MICRONS = ('MICROMETERS', 'MICROMETRES', 'MICROMETER', 'MICROMETRE', 'MICRONS', 'MICRON', 'UM')


def _with_tempfile(raw, suffix, fn):
    """Some reader libraries only take a path."""
    fd, path = tempfile.mkstemp(suffix=suffix)
    try:
        with os.fdopen(fd, 'wb') as f:
            f.write(raw)
        return fn(path)
    finally:
        os.unlink(path)


def read_jcamp(raw):
    import jcamp
    text = raw.decode('latin-1')
    d = jcamp.read(text.splitlines())
    # a compound (LINK) file holds its spectra as blocks
    blocks = [b for b in [d, *d.get('children', [])] if len(b.get('x', ())) and len(b.get('y', ()))]
    if not blocks:
        raise ValueError('JCAMP file has no XY data block')
    d = blocks[0]
    x, y, xu = np.asarray(d['x'], float), np.asarray(d['y'], float), str(d.get('xunits', 'x'))
    if xu.strip().upper() in MICRONS:  # older infrared files, e.g. from the NIST WebBook
        ok = x > 0
        t = _xy(1e4 / x[ok], y[ok], '1/CM', str(d.get('yunits', 'y')))
        t['note'] = 'The x axis was converted from µm to cm⁻¹.'
        return t
    return _first_of(_xy(x, y, xu, str(d.get('yunits', 'y'))), len(blocks))


def read_spc(raw):
    """Galactic SPC: new format (version byte 0x4B) and the old one (0x4D), with evenly spaced x."""
    ftflgs, fversn = raw[:2]
    old = fversn == 0x4D
    if old:
        fexp, fnpts, ffirst, flast = struct.unpack_from('<hfff', raw, 2)
        fnpts, pos = int(fnpts), 224
        step = (32 + (2 if ftflgs & 0x01 else 4) * fnpts) if fnpts > 0 else len(raw)
        fnsub = (len(raw) - pos) // step if ftflgs & 0x04 else 1
        ftflgs &= 0x07
    elif fversn == 0x4B:
        fexp, fnpts, ffirst, flast, fnsub = struct.unpack_from('<biddi', raw, 3)
        pos = 512
    else:
        raise ValueError(f'This kind of SPC file ({fversn:#x}) is not read; save it as JCAMP-DX or text')
    xyxys, txvals, y16 = ftflgs & 0x40, ftflgs & 0x80, ftflgs & 0x01
    x = None
    if txvals and not xyxys:
        x = np.frombuffer(raw, '<f4', fnpts, pos)
        pos += 4 * fnpts
    subexp = struct.unpack_from('<b', raw, pos + 1)[0]
    n = fnpts
    if xyxys:
        n = struct.unpack_from('<i', raw, pos + 16)[0]
    pos += 32
    if xyxys:
        x = np.frombuffer(raw, '<f4', n, pos)
        pos += 4 * n
    exp = subexp if (ftflgs & 0x04) or xyxys else fexp
    if exp == -128:  # 0x80: IEEE float Y
        y = np.frombuffer(raw, '<f4', n, pos).astype(float)
    elif y16:
        y = np.frombuffer(raw, '<i2', n, pos) * 2.0 ** (exp - 16)
    else:
        y = np.frombuffer(raw, '<i4', n, pos)
        if old:  # the two halves of each number are swapped
            y = np.frombuffer(raw, '<u2', 2 * n, pos).reshape(-1, 2)[:, ::-1].tobytes()
            y = np.frombuffer(y, '<i4')
        y = y * 2.0 ** (exp - 32)
    if x is None:
        x = np.linspace(ffirst, flast, n)
    return _first_of(_xy(x, y), fnsub)


def read_sp(raw):
    """PerkinElmer .sp: nested blocks of type (int16), size (int32) and content; -29838 holds the first and last x,
    -29828 the ordinates (float64 behind a six-byte head)."""
    if raw[:4] != b'PEPE':
        raise ValueError('This kind of .sp file is not read; save it as JCAMP-DX or text')
    pos, ends, y = 44, None, None
    while pos + 6 <= len(raw) and (ends is None or y is None):
        kind, size = struct.unpack_from('<hi', raw, pos)
        pos += 6
        if kind == 120:  # the data set, which holds the other blocks
            continue
        if size < 0:
            break
        if kind == -29838:
            ends = struct.unpack_from('<dd', raw, pos + 2)
        elif kind == -29828:
            y = np.frombuffer(raw, '<f8', (size - 6) // 8, pos + 6)
        pos += size
    if ends is None or y is None:
        raise ValueError('No spectrum in this .sp file')
    return _xy(np.linspace(*ends, len(y)), y, 'cm-1', 'Intensity')


def read_spa(raw):
    """Nicolet OMNIC .spa: section table at 304 (16-byte entries: uint16 type, uint32 offset, uint32 size).
    Type 2 = spectrum header (points @+4, first/last x @+16/+20), type 3 = float32 intensities."""
    n_sec = struct.unpack_from('<H', raw, 294)[0]
    hdr = data = None
    for i in range(n_sec):
        typ, off, size = struct.unpack_from('<HII', raw, 304 + 16 * i)
        if typ == 2 and hdr is None:
            hdr = off
        if typ == 3 and data is None:
            data = (off, size)
    if hdr is None or data is None:
        raise ValueError('Not a readable OMNIC .spa file')
    n = struct.unpack_from('<I', raw, hdr + 4)[0]
    first, last = struct.unpack_from('<ff', raw, hdr + 16)
    n = min(n, data[1] // 4)
    return _xy(np.linspace(first, last, n), np.frombuffer(raw, '<f4', n, data[0]), 'Wavenumber', 'Intensity')


def is_asd(raw):
    return re.match(rb'ASD|asd|as[2-8]', raw[:3]) is not None


def read_asd(raw):
    """ASD (FieldSpec, TerraSpec) .asd: 484-byte header, the spectrum, then for file version 2 and later the white
    reference taken with it. Raw counts divided by that reference give reflectance."""
    if not is_asd(raw) or len(raw) < 484:
        raise ValueError('Not an ASD spectrometer file')
    x0, dx = struct.unpack_from('<2f', raw, 191)
    kind, n = raw[186], struct.unpack_from('<H', raw, 204)[0]
    dt = {0: '<f4', 1: '<i4', 2: '<f8'}.get(raw[199])
    if dt is None or not dx > 0:
        raise ValueError('Unknown data format in this ASD file')
    size = np.dtype(dt).itemsize
    y, x = np.frombuffer(raw, dt, n, 484).astype(float), x0 + dx * np.arange(n)
    names = {1: 'Reflectance', 2: 'Counts', 4: 'Counts', 6: 'Transmittance', 8: 'Absorbance'}
    if kind in (0, 1):
        o = 484 + n * size  # reference: flag (2 bytes), two times (8 + 8), description (length + text), values
        if len(raw) >= o + 20 and raw[2:3].isdigit() and struct.unpack_from('<H', raw, o)[0]:
            o += 20 + struct.unpack_from('<H', raw, o + 18)[0]
            if len(raw) >= o + n * size:
                ref = np.frombuffer(raw, dt, n, o).astype(float)
                if (ref > 0).mean() > 0.5:
                    return _xy(x, np.divide(y, ref, out=np.full(n, np.nan), where=ref > 0), 'Wavelength (nm)', 'Reflectance')
        if kind == 0 or np.nanmax(y) > 10:
            t = _xy(x, y, 'Wavelength (nm)', 'Counts')
            t['note'] = 'This ASD file holds raw counts without a white reference, not reflectance.'
            return t
    t = _xy(x, y, 'Wavelength (nm)', names.get(kind, 'Value'))
    if kind in (2, 4):
        t['note'] = f"This ASD file is {'a radiance' if kind == 2 else 'an irradiance'} measurement (uncalibrated counts), not reflectance."
    return t


def read_opus(raw):
    if is_asd(raw):  # older ASD files are numbered too (.000, .001 ...)
        return read_asd(raw)

    def go(path):
        from brukeropus import read_opus as _read
        f = _read(path)
        if not f.is_opus:
            raise ValueError('Not a Bruker OPUS file')
        keys = list(f.all_data_keys)
        # absorbance, Raman, transmittance, reflectance, then single-channel sample spectrum
        key = next((k for k in ('a', 'ra', 't', 'r', 'sm') if k in keys),
                   next((k for k in keys if not k.startswith('ig')), None))
        if key is None:
            raise ValueError('No spectrum block found in OPUS file')
        d = getattr(f, key)
        return _xy(d.x, d.y, 'Wavenumber', getattr(d, 'label', key))
    return _with_tempfile(raw, '.0', go)


def read_wdf(raw):
    def go(path):
        from renishawWiRE import WDFReader
        r = WDFReader(path)
        try:
            s = np.asarray(r.spectra, float)
            s = s.reshape(-1, s.shape[-1])
            # first spectrum that is not all zero (depth series can start with an empty one); maps -> Map tab
            k = next((i for i in range(len(s)) if np.any(s[i] != 0)), 0)
            return _first_of(_xy(r.xdata, s[k], 'Raman shift', 'Counts'), len(s), ' Open it in the Map tab to see all of them.')
        finally:
            r.close()
    return _with_tempfile(raw, '.wdf', go)


def read_asp(raw):
    """Agilent .asp: point count, first x, last x, three more header lines, then one Y per line."""
    v = [float(t) for t in raw.decode('latin-1').split()]
    n = int(v[0])
    return _xy(np.linspace(v[1], v[2], n), v[6:6 + n], 'Wavenumber', 'Intensity')


def read_xrdml(raw):
    root = ET.fromstring(raw)
    ns = re.match(r'\{.*\}', root.tag)
    ns = ns.group(0) if ns else ''

    def nums(el):
        return np.array((el.text or '').split(), float)
    found = []
    for scan in root.iter(f'{ns}scan'):
        pos = next((p for p in scan.iter(f'{ns}positions') if p.get('axis') == '2Theta'), None)
        y_el = scan.find(f'.//{ns}intensities')
        raw_counts = scan.find(f'.//{ns}counts') if y_el is None else None
        if pos is not None and (y_el is not None or raw_counts is not None):
            found.append((scan, pos, y_el, raw_counts))
    if not found:
        raise ValueError('No 2Theta scan with intensities in XRDML file')
    scan, pos, y_el, raw_counts = found[0]
    y = nums(y_el if y_el is not None else raw_counts)
    att = scan.find(f'.//{ns}beamAttenuationFactors')
    if raw_counts is not None and att is not None:  # <counts> are as detected, behind the attenuator
        a = nums(att)
        if len(a) == len(y):
            y = y * a
    lst = pos.find(f'{ns}listPositions')
    if lst is not None:
        x = nums(lst)
    else:
        x = np.linspace(float(pos.find(f'{ns}startPosition').text), float(pos.find(f'{ns}endPosition').text), len(y))
    return _first_of(_xy(x, y, '2theta', 'Counts'), len(found))


def read_ras(raw):
    """Rigaku .ras: 'x y attenuation' rows between *RAS_INT_START and *RAS_INT_END."""
    m = re.search(r'\*RAS_INT_START(.*?)\*RAS_INT_END', raw.decode('latin-1'), re.S)
    if not m:
        raise ValueError('No intensity block in .ras file')
    return _first_of(_attenuated(m.group(1)), raw.count(b'*RAS_INT_START'))


def _attenuated(text):
    a = np.array([ln.split()[:3] for ln in text.strip().splitlines()], float)
    return _xy(a[:, 0], a[:, 1] * (a[:, 2] if a.shape[1] > 2 else 1), '2theta', 'Counts')


def _members(raw, pattern):
    """The matching files of a zip archive, in the order of their numbers, with a reader."""
    z = zipfile.ZipFile(io.BytesIO(raw))
    names = [n for n in z.namelist() if re.search(pattern, n)]
    names.sort(key=lambda n: [int(d) for d in re.findall(r'\d+', n)])

    def read(n):
        if z.getinfo(n).file_size > 200e6:
            raise ValueError('The scan in this file is too large')
        return z.read(n)
    return names, read


def read_rasx(raw):
    """Rigaku .rasx: a zip archive with 'x y attenuation' rows in Data0/Profile0.txt."""
    names, read = _members(raw, r'(^|/)Profile\d+\.txt$')
    if not names:
        raise ValueError('No profile in .rasx file')
    return _first_of(_attenuated(read(names[0]).decode('utf-8-sig')), len(names))


def read_brml(raw):
    """Bruker DIFFRAC .brml: a zip archive with one RawData<n>.xml per range. A Datum row holds one step; the
    RawDataView elements say which of its columns are the angles and which the counts."""
    names, read = _members(raw, r'(^|/)RawData\d+\.xml$')
    xsi = '{http://www.w3.org/2001/XMLSchema-instance}type'
    found, frames = [], False
    for name in names:
        for route in ET.fromstring(read(name)).iter('DataRoute'):
            cx, cy = None, []
            for v in route.iter('RawDataView'):
                start, kind = int(v.get('Start', 0)), v.get(xsi, '')
                fields = [f.get('FieldName') for f in v.iter('FieldDefinitions')]
                if 'TwoTheta' in fields and cx is None:
                    cx = start + fields.index('TwoTheta')
                r = v.find('Recording')
                frames |= kind == 'ExternallyRecordedRawDataView'
                if kind == 'RecordedRawDataView' and v.get('Length') == '1' and r is not None:
                    cy.append((not re.search('count', r.get('LogicName', '') + r.get('Category', ''), re.I), start))
            rows = [d.text.split(',') for d in route.iter('Datum') if d.text]
            if cx is not None and cy and len(rows) > 2:
                found.append((rows, cx, min(cy)[1]))
                break
        if found:
            break
    if not found:
        raise ValueError('This file holds two-dimensional detector frames, not a scan; integrate them in DIFFRAC.EVA and save the result as .xy' if frames
                         else 'No 2theta scan in this .brml file; save it as .xy in DIFFRAC.EVA')
    rows, cx, cy = found[0]
    return _first_of(_xy([r[cx] for r in rows], [r[cy] for r in rows], '2theta', 'Counts'), len(names))


def read_raw(raw):
    """Bruker .raw: 'RAW1.01' (DIFFRACplus) and 'RAW4.00' (DIFFRAC.EVA)."""
    u32, f64 = (lambda o: struct.unpack_from('<I', raw, o)[0]), (lambda o: struct.unpack_from('<d', raw, o)[0])
    if raw[:7] == b'RAW1.01':
        o, ranges = 712, u32(12)
        n, start, step, size = u32(o + 4), f64(o + 16), f64(o + 176), 4
        data = o + u32(o) + u32(o + 256)
    elif raw[:4] == b'RAW4':
        o, ranges = 61, 1
        while u32(o) not in (0, 160):  # blocks of remarks, each with its type and length
            if u32(o + 4) < 8:
                raise ValueError('damaged header')
            o += u32(o + 4)
        n, start, step, size = u32(o + 88), f64(o + 72), f64(o + 80), u32(o + 136)
        data = o + 160 + u32(o + 140)
        p = data + n * size
        while p + 160 <= len(raw) and u32(p + 136):  # further ranges follow, built the same way
            ranges, p = ranges + 1, p + 160 + u32(p + 140) + u32(p + 88) * u32(p + 136)
    else:
        raise ValueError('This kind of .raw file is not read here. Save the scan as .xy, .uxd or .ras in the program of the diffractometer; image cubes (.raw with .hdr) open in Maps')
    if size < 4 or not 0 < step < 90 or data + n * size > len(raw):
        raise ValueError('No 2theta scan in this .raw file; save it as .xy in DIFFRAC.EVA')
    y = np.ndarray(n, '<f4', raw, data, size)
    return _first_of(_xy(start + step * np.arange(n), y, '2theta', 'Counts'), ranges)


def read_uxd(raw):
    """Bruker/Siemens UXD: '_START', '_STEPSIZE' keywords then counts (or 2theta/count pairs), once per range."""
    kv, rows, ranges, last, inside = {}, [], 0, '', False
    for ln in raw.decode('latin-1').splitlines():
        ln = ln.strip()
        if ln.startswith('_'):
            inside = False
            k, _, v = ln[1:].partition('=')
            if not rows:  # keywords after the first range belong to the next one
                last = k.strip().upper()
                try:
                    kv[last] = float(v)
                except ValueError:
                    pass
        elif ln and ln[0] in '-.0123456789':
            ranges += not inside
            inside = True
            if ranges == 1:
                rows.append([float(t) for t in ln.split()])
    v = np.array([t for r in rows for t in r])
    if last not in ('COUNTS', 'CPS') and rows and all(len(r) == 2 for r in rows):
        return _first_of(_xy(v[0::2], v[1::2], '2theta', 'Counts'), ranges)
    if 'START' not in kv or 'STEPSIZE' not in kv:
        raise ValueError('UXD file without _START and _STEPSIZE')
    return _first_of(_xy(kv['START'] + kv['STEPSIZE'] * np.arange(len(v)), v, '2theta', 'Counts'), ranges)


def read_cif(raw):
    """Crystal structure -> computed Cu K-alpha powder pattern, as a profile (pymatgen if installed, else crystal.py)."""
    try:
        import pymatgen  # noqa: F401  (optional: pip install -r requirements-xrd.txt)
    except ImportError:
        from crystal import cif_profile
        text = raw.decode('utf-8', 'replace') if isinstance(raw, (bytes, bytearray)) else raw
        x, y = cif_profile(text)
        return _xy(x, y, '2theta (Cu Ka, computed)', 'Intensity')

    def go(path):
        import warnings
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
        from pymatgen.io.cif import CifParser
        warnings.filterwarnings('ignore')
        s = CifParser(path, occupancy_tolerance=100).parse_structures(primitive=False)[0]
        pat = XRDCalculator('CuKa').get_pattern(s, two_theta_range=(4, 90))
        x = np.arange(4, 90, 0.02)
        y = (np.asarray(pat.y)[:, None] * np.exp(-0.5 * ((x[None, :] - np.asarray(pat.x)[:, None]) / 0.06) ** 2)).sum(0)
        return _xy(x, y, '2theta (Cu Ka, computed)', 'Intensity')
    return _with_tempfile(raw, '.cif', go)


def read_specdb(raw):
    """specDB MATLAB project (.mat v7.3 = HDF5): data2save.DB holds x_signal / y_signal per entry and
    data2save.Meta.SampleName the names. Grids differ between entries, so this returns a list of spectra;
    entries with several y rows (spot maps) give their mean, as specDB plots them."""
    import io
    import h5py
    h = h5py.File(io.BytesIO(raw), 'r')
    try:
        db, meta = h['data2save/DB'], h['data2save/Meta']
    except KeyError:
        raise ValueError('Not a specDB file (no data2save.DB); only specDB .mat files are supported')
    out = []
    for i in range(db['x_signal'].shape[0]):
        x, y = (np.asarray(h[db[k][i, 0]][()], float) for k in ('x_signal', 'y_signal'))
        x = x.ravel()
        if x.size < 3 or y.size % x.size:
            continue
        rows = y.reshape(-1, x.size)
        name = ''.join(map(chr, h[meta['SampleName'][i, 0]][()].ravel())) or f'spectrum {i + 1}'
        if len(rows) > 1:
            name += f' (mean of {len(rows)})'
        y = rows.mean(0)
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() >= 3:
            out.append(dict(name=name, x=x[ok].tolist(), y=y[ok].tolist()))
    if not out:
        raise ValueError('No spectra found in specDB file')
    return dict(columns=[], data=[], spectra=out)


def read_rd(raw):
    """Philips PC-APD, versions 3 and 5: step, start and end of the scan, then ten times the square root of the counts."""
    if raw[:4] not in (b'V3RD', b'V5RD'):
        raise ValueError('not a scan of Philips PC-APD')
    step, start, end = struct.unpack_from('<3d', raw, 214)
    at = 250 if raw[:2] == b'V3' else 810
    if not (0 < step < 90 and start < end <= 180):
        raise ValueError('no 2theta scan in this .rd file')
    v = np.frombuffer(raw, '<u2', min(round((end - start) / step) + 1, (len(raw) - at) // 2), at).astype(int)
    return _xy(start + step * np.arange(len(v)), v * v // 100, '2theta', 'Counts')


def is_gsas(raw):
    return re.search(rb'(?m)^BANK +\d+ +\d+ +\d+ +[A-Z]', raw[:4000]) is not None


def read_gsas(raw):
    """GSAS powder data with constant wavelength: the first bank, as counts (STD), counts and errors (ESD) or 2theta, counts (FXY, FXYE)."""
    lines = raw.decode('latin-1').splitlines()
    banks = [i for i, ln in enumerate(lines) if ln.startswith('BANK')] + [len(lines)]
    h = lines[banks[0]].split()
    kind = h[9].upper() if len(h) > 9 else 'STD'
    if not h[4].startswith('CONS') or kind not in ('STD', 'ESD', 'FXY', 'FXYE'):
        raise ValueError(f'GSAS files of the kind {h[4]} {kind} are not read here; only patterns with constant wavelength and steps')
    body = [ln for ln in lines[banks[0] + 1:banks[1]] if ln.strip() and ln[0] != '#']
    if kind.startswith('FXY'):  # positions in hundredths of a degree
        rows = np.array([[float(t) for t in ln.split()[:2]] for ln in body])
        x, y = rows[:, 0] / 100, rows[:, 1]
    else:  # ten fields of 8 characters; in STD the first two count the detectors
        skip = 2 if kind == 'STD' else 0
        cells = [ln[i + skip:i + 8] for ln in body for i in range(0, 80, 8)]
        y = np.array([float(c) for c in cells if c.strip()])[::1 if skip else 2][:int(h[2])]
        x = (float(h[5]) + float(h[6]) * np.arange(len(y))) / 100
    return _first_of(_xy(x, y, '2theta', 'Counts'), len(banks) - 1)


READERS = {'.jdx': read_jcamp, '.dx': read_jcamp, '.jcm': read_jcamp, '.jcamp': read_jcamp, '.spc': read_spc,
           '.sp': read_sp, '.spa': read_spa, '.wdf': read_wdf, '.asp': read_asp, '.xrdml': read_xrdml, '.ras': read_ras,
           '.rasx': read_rasx, '.uxd': read_uxd, '.brml': read_brml, '.raw': read_raw, '.rd': read_rd, '.asd': read_asd, '.cif': read_cif, '.mat': read_specdb}


def wavelength_of(name, raw):
    """X-ray wavelength (K-alpha 1, in angstrom) noted in a diffractometer file, or None."""
    ext, w = os.path.splitext(name.lower())[1], None
    tag = {'.xrdml': '<kAlpha1', '.ras': 'WAVE_LENGTH_ALPHA1', '.uxd': '_WL1', '.rasx': '<WavelengthKalpha1', '.brml': '<WaveLengthAlpha1'}.get(ext)
    try:
        if ext == '.raw' and raw[:7] == b'RAW1.01':
            w = struct.unpack_from('<d', raw, 624)[0]
        elif ext == '.rd':
            w = struct.unpack_from('<d', raw, 94)[0]
        elif ext == '.raw' and raw[:4] == b'RAW4':
            o = 61
            while (k := struct.unpack_from('<II', raw, o))[0] not in (0, 160):
                o += max(k[1], 8)
            w = struct.unpack_from('<d', raw, o + 112)[0]
        else:
            if ext in ('.rasx', '.brml'):
                names, read = _members(raw, r'(^|/)MesurementConditions\d+\.xml$' if ext == '.rasx' else r'(^|/)RawData\d+\.xml$')
                raw = read(names[0])
            elif tag is None and b'Anode:' in raw[:2000]:  # the head line of an .xy file from DIFFRAC.EVA
                tag, raw = 'Wavelength:', raw[:2000]
            m = tag and re.search(re.escape(tag) + r'[^\d]{0,60}(\d+\.\d+)', raw.decode('latin-1'))
            w = float(m[1]) if m else None
    except (struct.error, IndexError, KeyError, ValueError, zipfile.BadZipFile):
        return None
    return round(w, 6) if w and 0.1 < w < 3 else None


def reader_for(name):
    ext = os.path.splitext(name.lower())[1]
    if re.fullmatch(r'\.\d+', ext):  # Bruker OPUS files are numbered: .0, .1, ...
        return read_opus
    return READERS.get(ext)


if __name__ == '__main__':  # self-check against the sample files, if present
    import sys
    from pathlib import Path
    d = Path(__file__).resolve().parent.parent / 'samples' / 'formats'
    for p in sorted(d.glob('*')):
        fn = reader_for(p.name)
        if fn is None:
            continue
        r = fn(p.read_bytes())
        x, y = np.array(r['data'])
        assert len(x) > 50 and np.ptp(y) > 0, p.name
        print(f'{p.name:32} n={len(x):6} x={x.min():.1f}..{x.max():.1f} y={y.min():.3g}..{y.max():.3g} {r["columns"]}')
    # synthetic round-trips for formats without a sample file
    xr = b'<xrdMeasurements xmlns="http://www.xrdml.com/XRDMeasurement/1.5"><xrdMeasurement><scan><dataPoints>' \
         b'<positions axis="2Theta" unit="deg"><startPosition>10</startPosition><endPosition>20</endPosition></positions>' \
         b'<intensities unit="counts">1 2 3 9 3 2 1 1 1 1 1</intensities></dataPoints></scan></xrdMeasurement></xrdMeasurements>'
    assert wavelength_of('a.xrdml', b'<usedWavelength intended="K-Alpha 1"><kAlpha1 unit="Angstrom">1.7890100</kAlpha1>') == 1.78901
    assert wavelength_of('a.xrdml', xr) is None and wavelength_of('a.txt', b'10 1.5406\n11 2\n') is None
    assert wavelength_of('a.xy', b"'Id: \"s\" Anode: \"Co\" Wavelength: \"1.78897\" X: \"4.7\"\n20 4\n") == 1.78897
    assert wavelength_of('a.uxd', b"_WL_UNIT='A'\n_WL1=0.709300\n") == 0.7093
    assert wavelength_of('a.ras', b'*MEAS_COND_XG_WAVE_LENGTH_ALPHA1 "1.540593"\r\n') == 1.540593
    # old SPC: 32-bit numbers with swapped halves; PerkinElmer blocks
    y = [3 << 20, -(5 << 20), 7]
    o = struct.pack('<BBhfff', 0, 0x4D, 32, 3, 4000, 3998) + bytes(240) + b''.join(struct.pack('<hH', v >> 16, v & 0xFFFF) for v in y)
    r = read_spc(o)
    assert r['data'] == [[4000, 3999, 3998], y] and 'note' not in r, r
    o = struct.pack('<hi', -29838, 18) + bytes(2) + struct.pack('<dd', 4000, 3998) + struct.pack('<hi', -29828, 30) + bytes(6) + struct.pack('<3d', .1, .2, .3)
    r = read_sp(b'PEPE' + bytes(40) + struct.pack('<hi', 120, len(o)) + o)
    assert r['data'] == [[4000, 3999, 3998], [.1, .2, .3]], r
    r = read_xrdml(xr)
    assert r['data'][0][3] == 13 and r['data'][1][3] == 9
    r = read_ras(b'*RAS_INT_START\n10.0 5 1\n10.1 7 2\n10.2 6 1\n*RAS_INT_END\n')
    assert r['data'][1] == [5, 14, 6]

    def zipped(**files):
        b = io.BytesIO()
        with zipfile.ZipFile(b, 'w', zipfile.ZIP_DEFLATED) as z:
            for k, v in files.items():
                z.writestr(k.replace('_', '/') + ('.txt' if 'Profile' in k else '.xml'), v)
        return b.getvalue()
    r = read_rasx(zipped(Data1_Profile0='50 1 1\n51 1 1\n52 1 1', Data0_Profile0='\ufeff10.0\t5\t1\r\n10.1\t7\t2\r\n10.2\t6\t1\r\n'))
    assert r['data'] == [[10, 10.1, 10.2], [5, 14, 6]] and '2 spectra' in r['note'], r
    view = '<RawDataView xsi:type="%s" Start="%d" Length="1">%s</RawDataView>'
    brml = ('<RawData xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"><DataRoute>%s<DataViews>'
            + view % ('VaryingRawDataView', 2, '<Varying><FieldDefinitions FieldName="TwoTheta"/><FieldDefinitions FieldName="Theta"/></Varying>')
            + view % ('RecordedRawDataView', 4, '<Recording LogicName="Time" Category="Time"/>')
            + view % ('RecordedRawDataView', 5, '<Recording LogicName="ScanCounter"/>') + '%s</DataViews></DataRoute></RawData>')
    r = read_brml(zipped(Experiment0_RawData0=brml % ('<Datum>1,1,10,5,.2,7</Datum><Datum>1,1,11,5.5,.2,9</Datum><Datum>1,1,12,6,.2,8</Datum>', '')))
    assert r['data'] == [[10, 11, 12], [7, 9, 8]] and 'note' not in r, r
    try:
        read_brml(zipped(Experiment0_RawData0=brml % ('<Datum>1,1,10,5,.2,7</Datum>', view % ('ExternallyRecordedRawDataView', 0, ''))))
        raise AssertionError('frames were opened as a scan')
    except ValueError as e:
        assert 'detector frames' in str(e), e

    def raw1(n, start, y):
        h = bytearray(304)
        struct.pack_into('<IIdd', h, 0, 304, n, start / 2, start)
        struct.pack_into('<d', h, 176, 0.5)
        return bytes(h) + np.array(y, '<f4').tobytes()
    r = read_raw(b'RAW1.01\0' + struct.pack('<II', 1, 2) + bytes(696) + raw1(3, 10, [1, 5, 2]) + raw1(3, 50, [9, 9, 9]))
    assert r['data'] == [[10, 10.5, 11], [1, 5, 2]] and '2 spectra' in r['note'], r

    def raw4(start, y):
        h = bytearray(180)  # 160 and a further block of 20
        struct.pack_into('<ddI', h, 72, start, 0.5, len(y))
        struct.pack_into('<II', h, 136, 8, 20)
        return bytes(h) + b''.join(struct.pack('<fI', v, 1) for v in y)
    head = b'RAW4.00\0' + bytes(53) + struct.pack('<II', 10, 12) + b'USER'
    r = read_raw(head + raw4(10, [1, 5, 2]) + raw4(50, [9, 9, 9]))
    assert r['data'] == [[10, 10.5, 11], [1, 5, 2]] and '2 spectra' in r['note'], r
    assert 'note' not in read_raw(head + raw4(10, [1, 5, 2]))
    r = read_uxd(b'_STEPSIZE = 0.5\n_START = 10\n_COUNTS\n1 2 3 4\n5 6\n')
    assert r['data'][0][-1] == 12.5 and r['data'][1][-1] == 6
    # several ranges / scans / blocks: the first one, with a note
    r = read_uxd(b'_STEPSIZE=0.5\n_START=10\n_COUNTS\n1 2\n3 4\n_STEPSIZE=1\n_START=50\n_COUNTS\n9 9\n9 9\n')
    assert r['data'] == [[10, 10.5, 11, 11.5], [1, 2, 3, 4]] and '2 spectra' in r['note'], r
    rd = lambda v, at: v + bytes(90) + struct.pack('<d', 1.54056) + bytes(112) + struct.pack('<3d', 0.5, 10, 12) + bytes(at - 238) + struct.pack('<5H', 0, 10, 20, 100, 124)  # noqa: E731
    for v, at in ((b'V3RD', 250), (b'V5RD', 810)):
        r = read_rd(rd(v, at))
        assert r['data'] == [[10, 10.5, 11, 11.5, 12], [0, 1, 4, 100, 153]] and wavelength_of('a.RD', rd(v, at)) == 1.54056
    for kind, body in ((b'', b' 1   153 1   161 1    21'), (b' ESD', b'     153    12.4     161    12.7      21     4.6'), (b' FXYE', b'500 153 12.4\n502 161 12.7\n504 21 4.6')):
        g = b'title\nBANK    1       3       1 CONST        500.00      2.00     0.000     0.000' + kind + b'\n' + body + b'\n'
        assert is_gsas(g) and np.allclose(read_gsas(g)['data'], [[5, 5.02, 5.04], [153, 161, 21]]), kind
    r = read_uxd(b'_START=10\n_2THETACOUNTS\n10 5\n11 7\n12 6\n')
    assert r['data'] == [[10, 11, 12], [5, 7, 6]] and 'note' not in r, r

    def asd(kind, y, ref=None):
        h = bytearray(484)
        h[:3], h[186], h[199] = b'as7', kind, 2
        struct.pack_into('<2f', h, 191, 350.0, 1.0)
        struct.pack_into('<H', h, 204, len(y))
        tail = struct.pack('<H', 0) + bytes(18) if ref is None else struct.pack('<H', 0xFFFF) + bytes(16) + struct.pack('<H', 3) + b'ref' + np.array(ref, '<f8').tobytes()
        return bytes(h) + np.array(y, '<f8').tobytes() + tail
    r = read_asd(asd(1, [10, 20, 30], [100, 100, 60]))
    assert r['data'] == [[350, 351, 352], [0.1, 0.2, 0.5]] and r['columns'][1] == 'Reflectance' and 'note' not in r, r
    assert 'raw counts' in read_opus(asd(0, [10, 20, 30]))['note'] and 'radiance' in read_asd(asd(2, [1, 2, 3]))['note']

    def scan(a, b, y, att=b''):
        return (b'<scan><dataPoints><positions axis="2Theta"><startPosition>%d</startPosition><endPosition>%d</endPosition></positions>'
                b'%s<counts>%s</counts></dataPoints></scan>' % (a, b, att, y))
    r = read_xrdml(b'<m xmlns="http://x">' + scan(10, 12, b'1 3 1', b'<beamAttenuationFactors>1 100 1</beamAttenuationFactors>') + scan(50, 52, b'7 7 7') + b'</m>')
    assert r['data'] == [[10, 11, 12], [1, 300, 1]] and '2 spectra' in r['note'], r

    def jdx(unit, pts):
        return f'##TITLE=t\n##JCAMP-DX=4.24\n##DATA TYPE=INFRARED SPECTRUM\n##XUNITS={unit}\n##YUNITS=ABSORBANCE\n##XYPOINTS=(XY..XY)\n' + '\n'.join(f'{a} {b}' for a, b in pts) + '\n##END=\n'
    r = read_jcamp(jdx('MICROMETERS', [(2.5, 1), (5, 2), (10, 3)]).encode())
    assert r['data'][0] == [4000, 2000, 1000] and 'µm' in r['note'], r
    r = read_jcamp(('##TITLE=l\n##JCAMP-DX=4.24\n##DATA TYPE=LINK\n##BLOCKS=3\n' + jdx('1/CM', [(400, 1), (500, 2), (600, 3)]) + jdx('1/CM', [(700, 1), (800, 2), (900, 3)]) + '##END=\n').encode())
    assert r['data'][0] == [400, 500, 600] and '2 spectra' in r['note'], r
    print('formats ok')
