"""Takes the pictures of the program for the website, the README and the manuscript from the Windows app, so they always show the
current version. Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>

    python qa/shots.py --windows target/release/wavenum.exe     (run it again after the version number is raised for a release)
"""
import base64
import io
import sys
from pathlib import Path

from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
exec((ROOT / 'qa/smoke.py').read_text(encoding='utf-8').split('\nedge = ')[0])  # HELP and Edge; the checks themselves are not run

HELP += r'''
const step = async t => { const b = await until(() => [...document.querySelectorAll('input[title="Enable / disable"]')].find(e => e.parentElement.textContent.includes(t))); if (!b.checked) b.click(); await zz(1500) };
const type = async (label, v) => { const e = await until(() => document.querySelector(`[aria-label="${label}"]`)); Object.getOwnPropertyDescriptor(HTMLInputElement.prototype, 'value').set.call(e, v); e.dispatchEvent(new Event('input', { bubbles: true })); await zz(200) };
const clear = async () => { for (let b; (b = document.querySelector('[aria-label^="Remove "]')); ) { b.click(); await zz(200) } };
const theme = async dark => { const b = document.querySelector(`[aria-label="${dark ? 'Dark' : 'Light'} theme"]`); if (b) b.click(); await zz(1500) };
const results = () => { document.querySelector('#mi-results').scrollIntoView({ block: 'start' }); return zz(500) };
const top = re => { const c = [...document.querySelectorAll('.card')].find(c => re.test(c.innerText)); c.scrollIntoView({ block: 'start' }); return zz(500) };
'''
QUARTZ = 'await pick("quartz_raman.csv"); await step("despike"); await step("Baseline"); await click("Mineral ID"); await identify(); await results(); await zz(1500);'
SITE, OG, README, ESI = (1440, 860, 2000 / 1440), (1200, 630, 1), (1512, 793, 1), (1512, 820, 2)
A = ROOT / 'site/public/assets'
SHOTS = [  # code, size, file
    ('await theme(true);' + QUARTZ, SITE, A / 'shots/mineral-id.webp'),
    ('', OG, A / 'og.jpg'),
    ('await theme(false); await results();', ESI, ROOT / 'manuscript/figures/esi_fig2_screenshot.jpg'),
    ('', README, ROOT / 'docs/screenshot.jpg'),
    ('await theme(true); await clear(); await pick("graphite_cm_raman.csv"); await step("Baseline"); await click("Peaks"); await type("Fit region start", 1000); await type("Fit region end", 1800); await click("Find peaks"); await zz(1000); await click("Choose profile");'
     'await until(() => /describe the data best/.test(document.body.innerText)); await zz(2500);', SITE, A / 'shots/peaks.webp'),
    ('await click("Run 100 fits"); await until(() => btn("All runs"), 60000); await top(/Monte Carlo/); await zz(1500);', SITE, A / 'shots/monte-carlo.webp'),
    ('await clear(); await pick("multi_minerals_raman.xlsx"); (await until(() => document.querySelector(`[title^="Add every other"]`))).click(); await zz(1500); await click("PCA"); await click("Run PCA"); await zz(2500);', SITE, A / 'shots/pca.webp'),
    ('await clear(); await pick("quartz_sample.xrdml"); await click("Mineral ID"); await identify(); await results(); await zz(1500);', SITE, A / 'shots/xrd.webp'),
    ('await pick("map:raman_map_quartz_calcite.txt"); await zz(2500);', SITE, A / 'shots/map.webp'),
    ('await pick("hematite_raman_figure.png"); const c = await until(() => document.querySelector("canvas")); await until(() => c.width > 1000);'
     'const at = async (x, y) => { const b = c.getBoundingClientRect(); c.dispatchEvent(new MouseEvent("click", { bubbles: true, clientX: b.left + x * b.width, clientY: b.top + y * b.height })); await zz(300) };'
     'await at(0.165, 0.88); await at(0.959, 0.88); await at(0.12, 0.8727); await at(0.12, 0.0795); for (const [n, v] of [["Xmin", 200], ["Xmax", 1400], ["Ymin", 0], ["Ymax", 1200]]) await type(n + " value", v);'
     'await at(271.5 / 1200, 119 / 675); await zz(1500);', SITE, A / 'shots/digitizer.webp'),
]

if __name__ == '__main__':
    app, bad = Edge(sys.argv[2]), 0
    try:
        time.sleep(4)
        for code, (w, h, k), out in SHOTS:
            app.send('Emulation.setDeviceMetricsOverride', width=w, height=h, deviceScaleFactor=k, mobile=False)
            got = app.call('POST', '/execute/async', {'script': f'const done = arguments[0]; (async () => {{ {HELP} await zz(1500); {code} document.activeElement?.blur(); await until(() => !/Removed [“"]|describe the data best/.test(document.body.innerText)); await zz(500) }})().then(() => done("ok"), e => done("ERROR " + e))'})
            bad += got != 'ok'
            im = Image.open(io.BytesIO(base64.b64decode(app.send('Page.captureScreenshot')['data']))).convert('RGB')
            if len(sys.argv) > 3:  # a folder to look at first
                out = Path(sys.argv[3]) / out.name
            im.save(out, quality=88 if out.suffix == '.jpg' else 82, dpi=(300, 300))
            print(got, im.size, out, flush=True)
    finally:
        app.call('DELETE', '')
    sys.exit(1 if bad else 0)
