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
// which stage of reading a PDF stops, when it does
const pdfStages = async () => { const out = [], url = re => performance.getEntriesByType('resource').map(e => e.name).find(n => re.test(n));
  const step = async (name, p) => { const v = await Promise.race([Promise.resolve(p).then(v => ({ v }), e => ({ e: String(e) })), zz(6000).then(() => ({ e: 'no answer' }))]); out.push(name + ': ' + (v.e ?? 'ok')); if (v.e) throw 0; return v.v };
  try { const lib = await step('library', import(url(/pdf-.*js$/))), w = url(/worker.*mjs$/); const r = await step('worker file', fetch(w)); out.push(r.status + ' ' + r.headers.get('content-type'));
    const pdf = lib.getDocument ? lib : Object.values(lib).find(v => v?.getDocument); pdf.GlobalWorkerOptions.workerSrc = w;
    const data = await (await fetch('/examples/hematite_raman_figure.pdf')).arrayBuffer();
    const doc = await step('document', pdf.getDocument({ data: new Uint8Array(data), verbosity: 1 }).promise), page = await step('page', doc.getPage(1)), vp = page.getViewport({ scale: 1 });
    await step('operators', page.getOperatorList({ intent: 'print' })); const c = document.createElement('canvas'); c.width = vp.width; c.height = vp.height;
    await step('render', page.render({ canvasContext: c.getContext('2d'), viewport: vp, intent: 'print' }).promise);
    const im = new Image(); const u = c.toDataURL(); out.push('data URL ' + u.slice(0, 24) + ' ' + u.length); im.src = u; await step('image', new Promise((a, b) => { im.onload = a; im.onerror = () => b('failed') })) } catch (e) { if (e) out.push(String(e)) }
  return out.join('; ') };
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
        # the browser alone, without any Wavenum code: can it read a small canvas back? (drawn by the graphics card or by the processor)
        ('canvas', 'const t = o => { try { const c = document.createElement("canvas"); c.width = c.height = 20; const g = c.getContext("2d", o); g.fillStyle = "#123456"; g.fillRect(0, 0, 20, 20); return [...g.getImageData(5, 5, 1, 1).data].join() + " " + c.toDataURL().slice(0, 15) } catch (e) { return String(e) } }; return "default: " + t() + "; processor: " + t({ willReadFrequently: true })', 'default: 18,52,86,255'),
        ('raman', 'await pick("quartz_raman.csv"); return identify()', 'Quartz'),
        ('ftir', 'await pick("calcite_ftir_descending.jdx"); return identify()', 'Calcite'),
        ('xrd', 'await pick("alpha_quartz.cif"); return identify()', 'Quartz'),
        ('reflectance', 'await pick("pyroxene_reflectance_usgs.csv"); return identify()', 'Hypersthene'),
        ('bands', 'await click("Peaks"); await until(() => card(/Band area ratio/)); return card(/Band area ratio/).slice(0, 150)', '0.914'),
        ('fit', 'await click("Remove the continuum"); await zz(1000); await click("Find peaks"); await click("Fit 2"); await until(() => /R² 0\\.9/.test(document.body.innerText) || card(/Peak table/).includes("R²")); return card(/Peak table/)', 'R²'),
        ('excel', 'await click("Raman"); await pick("multi_minerals_raman.xlsx"); return card(/choose columns/)', 'choose columns'),
        ('map', 'await pick("map:raman_map_quartz_calcite.txt"); return [...document.querySelectorAll("p")].find(p => /pixels/.test(p.textContent)).textContent', '40 × 30'),
        ('png', 'await pick("hematite_raman_figure.png"); const c = await until(() => document.querySelector("canvas"), 10000); await zz(500); return c.width + " px, colours " + new Set(c.getContext("2d").getImageData(0, 0, c.width, c.height).data).size', 'px'),
        ('pdf', 'await pick("hematite_raman_figure.pdf"); let c; try { c = await until(() => document.querySelector("canvas"), 10000) } catch (e) { throw e + " | " + await pdfStages() } await until(() => c.width > 1000); await zz(500); return c.width + " px, colours " + new Set(c.getContext("2d").getImageData(0, 0, c.width, c.height).data).size', '1'),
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
