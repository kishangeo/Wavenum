// Build step for the Wavenum website (run by Vercel from the root vercel.json, which serves this site at /
// and the app at /app/; safe to run locally).
// Writes the version line under the buttons and the "Release notes" section of public/index.html
// from ../CHANGELOG.md, between their marker comments (so they need no JavaScript; running it
// again replaces them). Author: Kishan Tiwari <kishantiwari@iitkgp.ac.in>
import { readFileSync, writeFileSync } from "node:fs";
import { dirname, join } from "node:path";
import { fileURLToPath } from "node:url";

const here = dirname(fileURLToPath(import.meta.url));
const esc = (s) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
const nice = (d) => new Date(d + "T00:00:00Z").toLocaleDateString("en-GB", { day: "numeric", month: "long", year: "numeric", timeZone: "UTC" });
// Release notes: "## X.Y.Z (YYYY-MM-DD)" followed by "- " lines; `code` becomes <code>.
const releases = [];
for (const block of readFileSync(join(here, "..", "CHANGELOG.md"), "utf8").replace(/\r\n/g, "\n").split(/^## /m).slice(1)) {
  const [head, ...rest] = block.split("\n");
  const m = head.match(/^(\d+\.\d+\.\d+)\s*\((\d{4}-\d{2}-\d{2})\)/);
  if (m) releases.push({ version: m[1], date: m[2], items: rest.filter((l) => l.startsWith("- ")).map((l) => esc(l.slice(2).trim()).replace(/`([^`]+)`/g, "<code>$1</code>").replace(/\*\*([^*]+)\*\*/g, "<strong>$1</strong>")) });
}
if (!releases.length) throw new Error("no releases found in CHANGELOG.md");
const file = join(here, "public", "index.html");
let html = readFileSync(file, "utf8");
const put = (name, inner) => {
  const re = new RegExp(`(<!-- ${name}:start[^>]*-->)[^]*?(<!-- ${name}:end -->)`);
  if (!re.test(html)) throw new Error(`index.html has no ${name} markers`);
  html = html.replace(re, (_, a, b) => `${a}${inner}${b}`);
};
const r0 = releases[0];
put("VERSION", `\n        <p class="version-line">Version ${r0.version}, ${nice(r0.date)}. <a href="#releases">What's new</a></p>\n        `);
put("RELEASES", releases.map((r, i) => `
      <article class="release${i === 0 ? " latest" : ""}">
        <header><h3>${r.version}${i === 0 ? ' <span class="tag">Latest</span>' : ""}</h3><time datetime="${r.date}">${nice(r.date)}</time> <a class="small" href="https://github.com/kishangeo/Wavenum/releases/tag/v${r.version}">On GitHub</a></header>
        <ul>${r.items.map((x) => `\n          <li>${x}</li>`).join("")}
        </ul>
      </article>`).join("") + "\n      ");
html = html.replace(/"softwareVersion": "[^"]*"/, `"softwareVersion": "${r0.version}"`);
html = html.replace(/\(Version \d+\.\d+\.\d+\)\. Zenodo/, `(Version ${r0.version}). Zenodo`).replace(/version   = \{[^}]*\}/, `version   = {${r0.version}}`);
writeFileSync(file, html);
console.log(`Website: version ${r0.version}, ${releases.length} releases in the notes`);
