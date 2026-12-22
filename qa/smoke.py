"""Functional check of the interface through a WebDriver (safaridriver on macOS, WebKitWebDriver on Linux): loads the
examples and checks what is identified. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

    python qa/smoke.py http://127.0.0.1:4445 http://localhost:8765/      website in Safari
    python qa/smoke.py http://127.0.0.1:4445 --app target/release/wavenum   Linux desktop app
"""
import base64
import json
import sys
import time
import urllib.error
import urllib.request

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
const identify = async () => { await click('Mineral ID'); await click('Identify'); await until(() => btn('Identify') && document.querySelector('#mi-results li')); await zz(300);
  return document.querySelector('#mi-results li').innerText.replace(/\s+/g, ' ').slice(0, 40) };
// what a user does: click the four axis points, type their values, click the curve, send it; returns the strongest band
const digitize = async file => { await pick(file); const c = await until(() => document.querySelector('canvas'), 15000); await until(() => c.width > 1000);
  const at = async (x, y) => { const b = c.getBoundingClientRect(); c.dispatchEvent(new MouseEvent('click', { bubbles: true, clientX: b.left + x * b.width, clientY: b.top + y * b.height })); await zz(200) };
  await at(0.165, 0.88); await at(0.959, 0.88); await at(0.12, 0.8727); await at(0.12, 0.0795); await at(271.5 / 1200, 119 / 675);
  for (const [n, v] of [['Xmin', 200], ['Xmax', 1400], ['Ymin', 0], ['Ymax', 1200]]) { const e = document.querySelector(`[aria-label="${n} value"]`);
    Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(e, v); e.dispatchEvent(new Event('input', { bubbles: true })) }
  await zz(300); if (btn('Send to workspace').disabled) throw new Error(card(/Trace curve/)); await click('Send to workspace'); await zz(1500);
  const t = document.querySelector('.js-plotly-plot').data.at(-1); let m = 0; t.y.forEach((v, i) => { if (v > t.y[m]) m = i }); return `${t.x.length} points, band at ${t.x[m].toFixed(1)}, height ${t.y[m].toFixed(0)}` };
const card = re => [...document.querySelectorAll('.card')].find(c => re.test(c.innerText))?.innerText.replace(/\s+/g, ' ');
'''


def call(method, path, body=None):
    r = urllib.request.Request(DRIVER + path, method=method, data=None if body is None else json.dumps(body).encode(),
                               headers={'Content-Type': 'application/json'})
    try:
        return json.loads(urllib.request.urlopen(r, timeout=150).read())['value']
    except urllib.error.HTTPError as e:
        raise SystemExit(f'{path}: {e.read().decode()[:500]}')


caps = {'webkitgtk:browserOptions': {'binary': APP}} if APP else {'browserName': 'safari'}
S = '/session/' + call('POST', '/session', {'capabilities': {'alwaysMatch': caps}})['sessionId']
failed = 0
try:
    call('POST', S + '/timeouts', {'script': 100000})
    if not APP:
        call('POST', S + '/window/rect', {'width': 1440, 'height': 900})
        call('POST', S + '/url', {'url': sys.argv[2]})
    time.sleep(4)
    for name, code, want in (
        ('browser', 'return navigator.userAgent', 'WebKit'),
        # the browser alone, without any Wavenum code: can it read a small canvas back? (drawn by the graphics card, which virtual Macs lack, or by the processor)
        ('canvas', 'const t = o => { try { const c = document.createElement("canvas"); c.width = c.height = 20; const g = c.getContext("2d", o); g.fillStyle = "#123456"; g.fillRect(0, 0, 20, 20); return [...g.getImageData(5, 5, 1, 1).data].join() + " " + c.toDataURL().slice(0, 15) } catch (e) { return String(e) } }; return "default: " + t() + "; processor: " + t({ willReadFrequently: true })', 'processor: 18,52,86,255'),
        ('raman', 'await pick("quartz_raman.csv"); return identify()', 'Quartz'),
        ('ftir', 'await pick("calcite_ftir_descending.jdx"); return identify()', 'Calcite'),
        ('xrd', 'await pick("alpha_quartz.cif"); return identify()', 'Quartz'),
        ('reflectance', 'await pick("pyroxene_reflectance_usgs.csv"); return identify()', 'Hypersthene'),
        ('bands', 'await click("Peaks"); await until(() => card(/Band area ratio/)); return card(/Band area ratio/).slice(0, 150)', '0.914'),
        ('fit', 'await click("Remove the continuum"); await zz(1000); await click("Find peaks"); await click("Fit 2"); await until(() => /R² 0\\.9/.test(document.body.innerText) || card(/Peak table/).includes("R²")); return card(/Peak table/)', 'R²'),
        ('moessbauer', 'await pick("adirondack_moessbauer_mars.csv"); await click("Peaks"); const e = document.querySelector("[aria-label=\\"Start from a set of sites\\"]"); Object.getOwnPropertyDescriptor(HTMLSelectElement.prototype, "value").set.call(e, "1"); e.dispatchEvent(new Event("change", { bubbles: true })); await click("Fit 5"); await until(() => card(/^Result/)); return card(/^Result/)', 'Olivine 44.5'),
        ('excel', 'await click("Raman"); await pick("multi_minerals_raman.xlsx"); return card(/choose columns/)', 'choose columns'),
        ('map', 'await pick("map:raman_map_quartz_calcite.txt"); return [...document.querySelectorAll("p")].find(p => /pixels/.test(p.textContent)).textContent', '40 × 30'),
        ('png', 'return digitize("hematite_raman_figure.png")', 'band at 29'),  # hematite 292 cm-1
        ('pdf', 'return digitize("hematite_raman_figure.pdf")', 'band at 29'),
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
