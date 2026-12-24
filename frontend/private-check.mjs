// The installer packs every file of databases/library: stop when private or licence-restricted libraries are there.
import { readdirSync } from 'node:fs'
const found = readdirSync(new URL('../databases/library/', import.meta.url)).filter(f => /^(user_|jaxa_)/.test(f))
if (found.length) { console.error('Move these out of databases/library before building an installer: ' + found.join(', ')); process.exit(1) }
