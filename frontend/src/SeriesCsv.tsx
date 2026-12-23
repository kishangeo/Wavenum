// CSV button of a result card: the active spectrum and every other visible one. Author: Kishan Tiwari
import { csvHead, download, num, useStore, type Spectrum } from './store'

type Cell = string | number
export default function SeriesCsv({ a, name, what, head, rows, many }: {
  a: Spectrum; name: string; what: string; head: string[]
  /** The table rows of one spectrum; none leaves it out. */
  rows: (s: Spectrum) => Cell[][]
  /** Only shown for two or more spectra. */
  many?: boolean
}) {
  const list = useStore(s => s.spectra).filter(s => s.technique === a.technique && (s.visible || s.id === a.id))
  const save = () => {
    const lines = list.flatMap(s => rows(s).map(r => [s.name, ...r].map(v => (typeof v === 'number' ? num(v) : v.replace(/,/g, ' '))).join(',')))
    download(list.length > 1 ? `wavenum_${name}_all.csv` : `${a.name}_${name}.csv`, [csvHead(what), ['spectrum', ...head].join(','), ...lines].join('\n'), 'text/csv')
  }
  if (many && list.length < 2) return null
  return <button className="btn" title={list.length > 1 ? 'Rows for each visible spectrum' : 'Save as a CSV table'} onClick={save}>{list.length > 1 ? `All ${list.length} (CSV)` : 'CSV'}</button>
}
