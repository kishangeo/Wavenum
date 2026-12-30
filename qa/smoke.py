"""Functional check of the interface through a WebDriver (safaridriver on macOS, WebKitWebDriver on Linux): loads the
examples and checks what is identified. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

    python qa/smoke.py http://127.0.0.1:4445 http://localhost:8765/      website in Safari
    python qa/smoke.py http://127.0.0.1:4445 --app target/release/wavenum   Linux desktop app
    python qa/smoke.py --windows target/release/wavenum.exe   Windows desktop app (needs the websockets package; own temporary profile)
"""
import base64
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.error
import urllib.request

WIN = sys.argv[1] == '--windows'
DRIVER = sys.argv[1]
APP = sys.argv[3] if sys.argv[2] == '--app' else None
HELP = r'''
if (!window.__seen) { window.__seen = new Set(); addEventListener('error', e => __seen.add('error: ' + e.message)); addEventListener('unhandledrejection', e => __seen.add('rejected: ' + e.reason));
  new MutationObserver(() => document.querySelectorAll('[role=alert]').forEach(a => __seen.add(a.textContent))).observe(document.body, { childList: true, subtree: true }) }
const zz = ms => new Promise(r => setTimeout(r, ms));
const until = async (f, ms = 30000) => { for (let t = 0; t < ms; t += 200) { const v = f(); if (v) return v; await zz(200) } throw new Error('timed out: ' + f + ' | messages: ' + [...__seen].join(' | ')) };
const btn = t => [...document.querySelectorAll('button')].find(b => b.textContent.trim().startsWith(t));
const click = async t => { await until(() => btn(t) && !btn(t).disabled); btn(t).click(); await zz(300) };
const pick = async v => { const e = await until(() => [...document.querySelectorAll('select')].find(s => [...s.options].some(o => o.value === v)));
  Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, 'value').set.call(e, v); e.dispatchEvent(new Event('change', { bubbles: true })); await zz(2000) };
const identify = async () => { await click('Mineral ID'); await click('Identify'); await until(() => [...document.querySelectorAll('button')].some(b => b.textContent.trim() === 'Identify') && document.querySelector('#mi-results li')); await zz(300);
  return document.querySelector('#mi-results li').innerText.replace(/\s+/g, ' ').slice(0, 40) };
// what a user does: click the four axis points, type their values, click the curve, send it; returns the strongest band
const digitize = async file => { const old = document.querySelector('canvas'); if (old) old.width = 1;  // so that the wait below is for the new picture
  await pick(file); const c = await until(() => document.querySelector('canvas'), 15000); await until(() => c.width > 1000);
  const at = async (x, y) => { const b = c.getBoundingClientRect(); c.dispatchEvent(new MouseEvent('click', { bubbles: true, clientX: b.left + x * b.width, clientY: b.top + y * b.height })); await zz(200) };
  await at(0.165, 0.88); await at(0.959, 0.88); await at(0.12, 0.8727); await at(0.12, 0.0795); await at(271.5 / 1200, 119 / 675);
  for (const [n, v] of [['Xmin', 200], ['Xmax', 1400], ['Ymin', 0], ['Ymax', 1200]]) { const e = document.querySelector(`[aria-label="${n} value"]`);
    Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(e, v); e.dispatchEvent(new Event('input', { bubbles: true })) }
  await zz(300); if (btn('Send to workspace').disabled) throw new Error(card(/Trace curve/)); await click('Send to workspace'); await zz(1500);
  const t = document.querySelector('.js-plotly-plot').data.at(-1); let m = 0; t.y.forEach((v, i) => { if (v > t.y[m]) m = i }); return `${t.x.length} points, band at ${t.x[m].toFixed(1)}, height ${t.y[m].toFixed(0)}` };
// two stacked black curves in a frame, without numbers on the y axis, as an uncompressed grey TIFF, pasted; one click follows the lower one
const stacked = async () => { const W = 1200, H = 800, g = new Uint8Array(W * H).fill(255), box = (a, b, c, d) => { for (let y = b; y <= d; y++) g.fill(0, y * W + a, y * W + c + 1) };
  box(100, 50, 1100, 52); box(100, 700, 1100, 702); box(100, 50, 102, 700); box(1098, 50, 1100, 700); box(100, 700, 102, 715); box(1098, 700, 1100, 715); box(496, 180, 500, 235); box(504, 180, 508, 235);
  const low = x => 650 - 400 / (1 + ((x - 502) / 8) ** 2) - 3 * Math.sin(x * 7), up = x => 160 - 60 / (1 + ((x - 800) / 10) ** 2);
  for (const f of [low, up]) for (let x = 105; x < 1096; x++) { const a = f(x), b = f(x + 1); box(x, Math.round(Math.min(a, b)), x + 1, Math.round(Math.max(a, b)) + 1) }
  const t = [[256, W], [257, H], [258, 8], [259, 1], [262, 1], [273, 122], [277, 1], [278, H], [279, W * H]], h = new DataView(new ArrayBuffer(122)); h.setUint16(0, 0x4949); h.setUint16(2, 42, true); h.setUint32(4, 8, true); h.setUint16(8, t.length, true);
  t.forEach(([k, v], i) => { h.setUint16(10 + 12 * i, k, true); h.setUint16(12 + 12 * i, 4, true); h.setUint32(14 + 12 * i, 1, true); h.setUint32(18 + 12 * i, v, true) });
  await click('Digitizer'); await click('Peaks'); const d = new DataTransfer(); d.items.add(new File([h, g], 'stacked.tif')); document.body.dispatchEvent(new ClipboardEvent('paste', { bubbles: true, cancelable: true, clipboardData: d }));
  const c = await until(() => { const c = document.querySelector('canvas'); return c && c.width === W && c.height === H && c }); await zz(300); const no = () => [...document.querySelectorAll('label')].find(l => /No numbers/.test(l.textContent)).querySelector('input'); if (!no().checked) no().click(); await zz(300);
  const at = async (x, y) => { const b = c.getBoundingClientRect(); c.dispatchEvent(new MouseEvent('click', { bubbles: true, clientX: b.left + x / W * b.width, clientY: b.top + y / H * b.height })); await zz(300) };
  await at(104, 710); await at(1096, 710); for (const [n, v] of [['Xmin', 200], ['Xmax', 1200]]) { const e = document.querySelector(`[aria-label="${n} value"]`); Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(e, v); e.dispatchEvent(new Event('input', { bubbles: true })) }
  await at(800, 652); await click('Send to workspace'); await zz(1500); const q = document.querySelector('.js-plotly-plot').data.at(-1); let m = 0; q.y.forEach((v, i) => { if (v > q.y[m]) m = i }); const near = q.y.filter((v, i) => Math.abs(q.x[i] - 900) < 20);
  return `${q.x.length > 970 ? 'whole curve' : q.x.length + ' points'}, height ${q.y[m].toFixed(2)}, ${Math.max(...near) < 0.03 ? 'flat' : 'not flat'} beside it, band ${Math.abs(q.x[m] - 601.8) < 2 ? 'in place' : 'at ' + q.x[m].toFixed(1)}` };
// a newer version is announced and its download fails: the window says so and nothing else opens
const update = async () => { const real = window.fetch; window.fetch = (u, o) => String(u).includes('api.github.com') ? Promise.resolve(new Response('{"tag_name":"v9.9.9"}')) : real(u, o);
  try { (await until(() => btn('Up to date') || btn('Offline: retry') || btn('Check for updates') || btn('Update'))).click(); const w = await until(() => document.querySelector('[role=dialog][aria-label="Update available"]')); const t = w.innerText.split('\n')[0];
    await click('Download and install'); const e = await until(() => w.querySelector('[role=alert]')); const r = `${t}: ${e.innerText}`; await click('Later'); return r + (document.querySelector('[role=dialog]') ? ' still open' : '') } finally { window.fetch = real } };
// exports the figure as PDF and returns the text written into it; the file is caught as it is made, so no Save dialog opens
const pdfText = async () => { const Real = Blob; const file = new Promise(done => { window.Blob = class extends Real {
    constructor(p, o) { super(p, o); if (o?.type === 'application/pdf') { window.Blob = Real; done(super.arrayBuffer()); this.arrayBuffer = () => new Promise(() => {}) } } } });
  await click('Figure export'); await pick('pdf'); await click('Export PDF');
  const t = new TextDecoder('latin1').decode(await Promise.race([file, zz(20000).then(() => { throw new Error('no PDF: ' + [...__seen]) })]));
  return [...t.matchAll(/\((.*?)\) Tj/g)].map(m => m[1]).join('|') };
const card = re => [...document.querySelectorAll('.card')].find(c => re.test(c.innerText))?.innerText.replace(/\s+/g, ' ');
'''


class Edge:
    """The app's WebView2 window over its debugging port, answering the few WebDriver calls used below."""
    def __init__(self, exe, port=9333):
        from websockets.sync.client import connect
        # a profile of its own, so the user's saved session and settings are neither read nor changed
        self.dir = tempfile.mkdtemp(prefix='wavenum-smoke-')
        self.p = subprocess.Popen([os.path.abspath(exe)], env=dict(os.environ, WEBVIEW2_USER_DATA_FOLDER=self.dir,
                                  WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS=f'--remote-debugging-port={port}'))
        for _ in range(180):
            try:
                pages = json.load(urllib.request.urlopen(f'http://127.0.0.1:{port}/json', timeout=5))
                url = next(p['webSocketDebuggerUrl'] for p in pages if p['type'] == 'page')
                break
            except (OSError, StopIteration):
                time.sleep(0.5)
        else:
            print('exit code', self.p.poll(), '(None: still running)')
            print(subprocess.run(['tasklist', '/fi', 'imagename eq msedgewebview2.exe'], capture_output=True, text=True).stdout)
            self.p.kill()
            raise SystemExit('The window did not open its debugging port')
        self.ws, self.n = connect(url, max_size=None).__enter__(), 0

    def send(self, method, **params):
        self.n += 1
        self.ws.send(json.dumps(dict(id=self.n, method=method, params=params)))
        while (m := json.loads(self.ws.recv(timeout=150))).get('id') != self.n:
            pass
        if 'error' in m:
            raise SystemExit(f"{method}: {m['error']}")
        return m['result']

    def call(self, method, path, body=None):
        if path.endswith('/execute/async'):
            r = self.send('Runtime.evaluate', expression=f"new Promise(z => (function () {{ {body['script']} }})(z))", awaitPromise=True, returnByValue=True)
            return r['result'].get('value', str(r.get('exceptionDetails')))
        if path.endswith('/screenshot'):
            return self.send('Page.captureScreenshot')['data']
        if method == 'DELETE':
            self.p.terminate()
            self.p.wait(20)
            time.sleep(2)  # the browser processes let go of the profile
            shutil.rmtree(self.dir, ignore_errors=True)


def call(method, path, body=None):
    r = urllib.request.Request(DRIVER + path, method=method, data=None if body is None else json.dumps(body).encode(),
                               headers={'Content-Type': 'application/json'})
    try:
        return json.loads(urllib.request.urlopen(r, timeout=150).read())['value']
    except urllib.error.HTTPError as e:
        raise SystemExit(f'{path}: {e.read().decode()[:500]}')


edge = Edge(sys.argv[2]) if WIN else None
if edge:
    call = edge.call  # noqa: F811
caps = {'webkitgtk:browserOptions': {'binary': APP}} if APP else {'browserName': 'safari'}
S = '' if WIN else '/session/' + call('POST', '/session', {'capabilities': {'alwaysMatch': caps}})['sessionId']
failed = 0
try:
    call('POST', S + '/timeouts', {'script': 100000})
    if not APP and not WIN:
        call('POST', S + '/window/rect', {'width': 1440, 'height': 900})
        call('POST', S + '/url', {'url': sys.argv[2]})
    time.sleep(4)
    for name, code, want in (
        ('browser', 'return navigator.userAgent', 'Edg' if WIN else 'WebKit'),
        # the browser alone, without any Wavenum code: can it read a small canvas back? (drawn by the graphics card, which virtual Macs lack, or by the processor)
        ('canvas', 'const t = o => { try { const c = document.createElement("canvas"); c.width = c.height = 20; const g = c.getContext("2d", o); g.fillStyle = "#123456"; g.fillRect(0, 0, 20, 20); return [...g.getImageData(5, 5, 1, 1).data].join() + " " + c.toDataURL().slice(0, 15) } catch (e) { return String(e) } }; return "default: " + t() + "; processor: " + t({ willReadFrequently: true })', 'processor: 18,52,86,255'),
        ('raman', 'await pick("quartz_raman.csv"); return identify()', 'Quartz'),
        ('choose', 'await click("Peaks"); await click("Find peaks"); await zz(1500); await click("Choose profile"); await until(() => /describe the data best/.test(document.body.innerText)); return document.body.innerText.match(/.*describe the data best.*/)[0]', '10 Lorentzian'),
        ('carbon', 'await pick("graphite_cm_raman.csv"); const top = await identify(); const li = [...document.querySelectorAll("#mi-results li")].find(e => /Scheelite|Jeanbandyite/.test(e.innerText)); (li.querySelector("[role=button], button") || li).click(); await zz(500); return top + " | " + document.querySelector("#mi-results").innerText.match(/.*covers only.*/)[0]', '1 Graphite'),
        ('fluorescence', 'await pick("quartz_raman.csv"); const f = document.querySelector("input[type=file]"), d = new DataTransfer(), l = ["shift,intensity"]; for (let x = 100; x <= 1400; x += 2) l.push(x + "," + (3000 * Math.exp(-(((x - 700) / 500) ** 2)) + [[128, 40, 12], [206, 50, 25], [464, 100, 9], [355, 8, 15]].reduce((t, [c, h, w]) => t + h / (1 + ((x - c) / (w / 2)) ** 2), 0)).toFixed(3)); d.items.add(new File([l.join(String.fromCharCode(10))], "fluorescent.csv")); f.files = d.files; f.dispatchEvent(new Event("change", { bubbles: true })); await until(() => /^fluorescent/.test(document.title)); const r = await identify(), c = document.querySelector(".js-plotly-plot").data[0]; return Math.abs(c.x[c.y.indexOf(Math.max(...c.y))] - 464) < 5 ? r : "still drawn with the background"', 'Quartz'),  # 30 times the bands
        ('mixture', 'const f = document.querySelector("input[type=file]"), d = new DataTransfer(), l = ["shift,intensity"]; for (let x = 100; x <= 1400; x += 2) l.push(x + "," + [[128, 25, 12], [206, 30, 25], [464, 60, 9], [355, 5, 15], [154, 12, 12], [281, 25, 14], [712, 9, 8], [1086, 60, 8], [824, 50, 10], [856, 60, 10], [920, 9, 10], [964, 9, 10]].reduce((t, [c, h, w]) => t + h / (1 + ((x - c) / (w / 2)) ** 2), 0).toFixed(3)); d.items.add(new File([l.join(String.fromCharCode(10))], "three_minerals.csv")); f.files = d.files; f.dispatchEvent(new Event("change", { bubbles: true })); await until(() => /^three_minerals/.test(document.title)); await click("Mineral ID"); const at = t => [...document.querySelectorAll("label")].find(e => e.textContent.includes(t)).querySelector("input"); await until(() => at("Look for a mixture")); at("Look for a mixture").click(); const e = at("Elements in the sample"), set = v => { Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, "value").set.call(e, v); e.dispatchEvent(new Event("input", { bubbles: true })) }; set("si, ca mg"); await zz(300); await identify(); const t = document.querySelector("#mi-mixture").innerText.replace(/\\s+/g, " "); set(""); at("Look for a mixture").click(); return /of 3 minerals/i.test(t) && ["quartz", "calcite", "forsterite"].every(m => t.toLowerCase().includes(m)) ? "three: " + t : "wrong: " + t', 'three:'),
        ('identify all', 'await click("Mineral ID"); await click("Identify all"); await until(() => btn("Identify all") && document.querySelector("#mi-all"), 90000); const rows = [...document.querySelectorAll("#mi-all li")].map(e => e.innerText.replace(/\\s+/g, " ")); return ([/quartz_raman.* Quartz/, /graphite.* Graphite/, /fluorescent.* Quartz/].every(m => rows.some(r => m.test(r))) ? "all: " : "wrong: ") + rows.join(" | ")', 'all:'),
        ('cross', 'await pick("alpha_quartz.cif"); await click("Mineral ID"); await click("Cross-technique ID"); const t = (await until(() => document.querySelector("#mi-cross"), 60000)).innerText.replace(/\\s+/g, " "); return t', 'of 10 tests, if all these spectra are of one mineral that is in the libraries. Quartz Raman'),
        ('diffractometer', 'const h = new DataView(new ArrayBuffer(1016 + 4 * 601)); [..."RAW1.01"].forEach((c, i) => h.setUint8(i, c.charCodeAt(0))); h.setUint32(12, 1, true); h.setUint32(712, 304, true); h.setUint32(716, 601, true); h.setFloat64(728, 20, true); h.setFloat64(888, 0.02, true); for (let i = 0; i < 601; i++) h.setFloat32(1016 + 4 * i, 10 + 900 * Math.exp(-(((20 + 0.02 * i - 26.64) / 0.1) ** 2)), true); const f = document.querySelector("input[type=file]"), d = new DataTransfer(); d.items.add(new File([h.buffer], "bruker_scan.raw")); f.files = d.files; f.dispatchEvent(new Event("change", { bubbles: true })); const c = await until(() => document.querySelector(".js-plotly-plot").data.find(c => c.name === "bruker_scan")); return "line at " + c.x[c.y.indexOf(Math.max(...c.y))].toFixed(2) + "; curves " + document.querySelector(".js-plotly-plot").data.map(c => c.name + " " + c.x[c.y.indexOf(Math.max(...c.y))].toFixed(2)).join()', 'line at 26.64'),
        ('radiation', 'const P = [[20.865,176],[26.653,900],[36.557,67],[39.494,68],[40.308,30],[42.465,48],[45.813,32],[50.168,122],[54.903,39],[59.982,91],[67.776,58],[68.188,70],[68.339,44],[75.696,31]].map(([p, h]) => [360 / Math.PI * Math.asin(Math.sin(p * Math.PI / 360) * 1.79026 / 1.54184), h]), y = []; for (let i = 0; i <= 4000; i++) y.push(Math.round(20 + P.reduce((t, [c, h]) => t + h * Math.exp(-0.5 * ((10 + i * 0.02 - c) / 0.06) ** 2), 0))); const f = document.querySelector("input[type=file]"), d = new DataTransfer(); d.items.add(new File([`<x><usedWavelength intended="K-Alpha 1"><kAlpha1 unit="Angstrom">1.78901</kAlpha1></usedWavelength><scan><dataPoints><positions axis="2Theta"><startPosition>10</startPosition><endPosition>90</endPosition></positions><intensities>${y.join(" ")}</intensities></dataPoints></scan></x>`], "cobalt_scan.xrdml")); f.files = d.files; f.dispatchEvent(new Event("change", { bubbles: true })); await until(() => /^cobalt_scan/.test(document.title)); const r = await identify(); return (/Quartz/.test(r) ? "right: " : "wrong: ") + r + " | " + document.querySelector("select[aria-label=Radiation]").selectedOptions[0].text.replace(/^Co K/, r.includes("Quartz") ? "found, Co K" : "Co K")', 'found, Co Kα'),
        # the last spectrum removed on every tab: a hook after an early return once left an empty window on Peaks (textContent: a small window hides the list)
        ('emptied', 'for (const t of ["Preprocess", "Peaks", "Mineral ID", "PCA", "Digitizer"]) for (const [k, f] of [["Raman", "quartz_raman.csv"], ["XRD", "quartz_sample.xrdml"], ["VNIR", "pyroxene_reflectance_usgs.csv"], ["Mössbauer", "adirondack_moessbauer_mars.csv"]]) { await click(k); await pick(f); await click(t); for (let b; (b = document.querySelector("[aria-label^=\\"Remove \\"][title*=Delete]")); ) { b.click(); await zz(150) } if (!btn(t)) throw new Error("empty window: " + t + ", " + k) } return document.body.textContent.match(/Spectra \\(\\d+\\)/)[0] + ", all tabs there"', 'Spectra (0), all tabs there'),
        ('ftir', 'await pick("calcite_ftir_descending.jdx"); return identify()', 'Calcite'),
        ('xrd', 'await pick("alpha_quartz.cif"); return identify()', 'Quartz'),
        ('meteorite', 'await pick("alpha_quartz.cif"); await click("Mineral ID"); const at = () => [...document.querySelectorAll("label")].find(e => e.textContent.includes("Meteorite minerals only")).querySelector("input"); await until(at); at().click(); await zz(300); const r = await identify(), t = document.querySelector("#mi-results").innerText; at().click(); return r + (/\\bQuartz/.test(r) && /graphite/i.test(t) && !/berlinite/i.test(t) ? " | meteorite" : " | not limited: " + t.replace(/\\s+/g, " ").slice(0, 200))', 'meteorite'),
        ('xrd mixture', 'const f = document.querySelector("input[type=file]"), d = new DataTransfer(), P = [[20.865,176],[26.653,900],[36.557,67],[39.494,68],[40.308,30],[42.465,48],[45.813,32],[50.168,122],[54.903,39],[59.982,91],[67.776,58],[68.188,70],[68.339,44],[75.696,31],[23.071,50],[29.423,600],[35.996,85],[39.439,125],[43.191,94],[47.151,40],[47.544,128],[48.543,137],[56.607,26],[57.444,69],[60.717,39],[61.048,18],[61.425,22],[64.712,51],[65.669,29],[70.301,18],[72.955,22],[24.148,113],[33.145,400],[35.642,296],[40.863,73],[49.461,154],[54.051,189],[57.556,36],[62.442,132],[64.022,128],[69.565,14],[71.889,48],[75.481,32]], l = ["2theta,intensity"]; for (let x = 10; x <= 78; x += 0.03) l.push(x.toFixed(3) + "," + P.reduce((t, [c, h]) => t + h * Math.exp(-2.77 * ((x - c - 0.03) / 0.12) ** 2), 50).toFixed(1)); d.items.add(new File([l.join(String.fromCharCode(10))], "three_phases.csv")); f.files = d.files; f.dispatchEvent(new Event("change", { bubbles: true })); await until(() => /^three_phases/.test(document.title)); await click("Mineral ID"); const at = () => [...document.querySelectorAll("label")].find(e => e.textContent.includes("Look for a mixture")).querySelector("input"); await until(at); at().click(); await zz(300); await identify(); const t = (await until(() => document.querySelector("#mi-mixture"))).innerText.replace(/\\s+/g, " "); at().click(); return /≈\\d+ wt%/.test(t) && ["quartz", "calcite", "hematite"].every(m => t.toLowerCase().includes(m) && document.querySelector(".js-plotly-plot").data.some(c => c.name.toLowerCase() === m && Math.min(...c.y) < -0.1)) ? "phases: " + t : "wrong: " + t', 'phases:'),
        ('glass', 'const f = document.querySelector("input[type=file]"), d = new DataTransfer(), l = ["SampleIdent glass", "BANK    1    4251     426 CONST        500.00      2.00     0.000     0.000"]; let r = ""; for (let i = 0; i < 4251; i++) { r += " 1" + String(Math.round(900 * Math.exp(-(((i * 0.02 - 17) / 5) ** 2)) + 100 + 9 * Math.sin(i * 1.7))).padStart(6); if (r.length === 80) { l.push(r); r = "" } } l.push(r); d.items.add(new File([l.join(String.fromCharCode(10))], "glass.gss")); f.files = d.files; f.dispatchEvent(new Event("change", { bubbles: true })); await until(() => /^glass/.test(document.title)); await identify(); return (await until(() => document.querySelector("#mi-glass"))).textContent', 'looks amorphous'),
        ('reflectance', 'await pick("pyroxene_reflectance_usgs.csv"); return identify()', 'Hypersthene'),
        ('disagree', 'await click("Cross-technique ID"); return await until(() => (document.querySelector("#mi-cross")?.innerText.match(/These spectra do not point to one mineral/) || [])[0], 60000)', 'do not point to one mineral'),
        ('odds and group', 'await click("Mineral ID"); await until(() => document.querySelector("#mi-results li")); return document.querySelector("#mi-results li").innerText.replace(/\\s+/g, " ").match(/Such matches.*?of 10\\)/)[0]', 'the group, pyroxene, in more than 9 of 10'),
        # another range gives another list, and the list is still there after a look at another technique
        ('hydration bands', 'const list = () => document.querySelector("#mi-results")?.innerText, box = () => [...document.querySelectorAll("label")].find(e => /Hydration bands only/.test(e.textContent)).querySelector("input"), a = list(); box().click(); await zz(300); const r = await identify(), b = list(); await click("Raman"); await zz(500); await click("VNIR"); await until(list); const kept = list() === b; box().click(); return (a !== b ? "narrower, " : "the same, ") + (kept ? "kept: " : "lost: ") + r', 'narrower, kept: '),
        ('bands', 'await click("Peaks"); await until(() => card(/Band area ratio/)); return card(/Band area ratio/).slice(0, 150)', '0.914'),
        ('fit', 'await click("Remove the continuum"); await zz(1000); await click("Find peaks"); await click("Fit 2"); await until(() => /R² 0\\.9/.test(document.body.innerText) || card(/Peak table/).includes("R²")); return card(/Peak table/)', '± 0.0'),  # with standard errors
        ('moessbauer', 'await pick("adirondack_moessbauer_mars.csv"); await click("Peaks"); const e = document.querySelector("[aria-label=\\"Start from a set of sites\\"]"); Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, "value").set.call(e, "1"); e.dispatchEvent(new Event("change", { bubbles: true })); await click("Fit 5"); await until(() => card(/^Result/)); return card(/^Result/)', 'Olivine 44.5'),
        ('excel', 'await click("Raman"); await pick("multi_minerals_raman.xlsx"); return card(/choose columns/)', 'choose columns'),
        ('map', 'await pick("map:raman_map_quartz_calcite.txt"); return [...document.querySelectorAll("p")].find(p => /pixels/.test(p.textContent)).textContent', '40 × 30'),
        ('unmix', 'await click("Unmix into"); await until(() => /components added/.test(document.body.innerText)); const t = document.body.innerText.match(/.*components added.*/)[0]; return ((/In (\\d+) %/.exec(t) || [0, 0])[1] <= 5 ? "good fit: " : "") + t', 'good fit'),
        ('classes', 'await click("Classify pixels"); await until(() => /classes added/.test(document.body.innerText)); return document.body.innerText.match(/.*classes added.*/)[0]', 'classes added'),
        ('png', 'return digitize("hematite_raman_figure.png")', 'band at 29'),  # hematite 292 cm-1
        ('pdf', 'return digitize("hematite_raman_figure.pdf")', 'band at 29'),
        ('stacked tiff', 'return stacked()', 'whole curve, height 1.00, flat beside it, band in place'),
        ('paste cells', 'const d = new DataTransfer(); d.items.add(new File([new Uint8Array(9)], "image.png", { type: "image/png" })); d.setData("text/plain", Array.from({ length: 40 }, (_, i) => `${200 + i}\\t${i % 7}`).join(String.fromCharCode(10))); document.body.dispatchEvent(new ClipboardEvent("paste", { bubbles: true, cancelable: true, clipboardData: d })); await until(() => /^pasted/.test(document.title)); return document.title', 'pasted'),  # Excel adds a picture of the cells
        *([('update', 'return update()', 'Wavenum 9.9.9 is available: Could not download the update. Check your internet connection and try again.')] if WIN else []),
        ('pdf labels', 'await click("XRD"); await click("Preprocess"); return pdfText()', '2|q| '),  # 2 theta: q in the Symbol font
        ('painted', 'return String(await Promise.race([new Promise(r => requestAnimationFrame(() => r(true))), zz(3000).then(() => false)]))', ''),  # is the window drawn at all? (screenshots)
    ):
        got = call('POST', S + '/execute/async', {'args': [], 'script':
              f'const done = arguments[arguments.length - 1]; (async () => {{ {HELP} {code} }})().then(done, e => done("ERROR " + e))'})
        ok = want in str(got) and not str(got).startswith('ERROR')
        failed += not ok
        print('ok  ' if ok else 'FAIL', name, '|', got, flush=True)
        open(f'smoke_{name}.png', 'wb').write(base64.b64decode(call('GET', S + '/screenshot')))
finally:
    call('DELETE', S)
sys.exit(1 if failed else 0)
