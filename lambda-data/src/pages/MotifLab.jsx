import { useEffect, useMemo, useRef, useState } from 'react'
import { BarChart, Bar, XAxis, YAxis, CartesianGrid, Tooltip, ResponsiveContainer, LabelList } from 'recharts'
import ToolBar from '../components/ToolBar.jsx'
import Footer from '../components/Footer.jsx'
import { parseFasta, parseMotifs, analyze, toCsv, splitFasta } from '../lib/motifs.js'
import { series, chart, axisProps, gridProps, tooltipStyle, fmt } from '../lib/chartTheme.js'

const DEFAULT_MOTIFS = 'ATTTTTGCA GGGGG ATGATGATG TAGT CGCGCGCGCG TTATC GCAGT TTTTCTTTT ATTATTATTA AGGTTCCA'

export default function MotifLab() {
  const [fastaText, setFastaText] = useState('')
  const [motifText, setMotifText] = useState(DEFAULT_MOTIFS)
  const [bothStrands, setBothStrands] = useState(false)
  const [error, setError] = useState('')
  const [copied, setCopied] = useState(false)
  const [selected, setSelected] = useState(null)
  const [view, setView] = useState('chart')
  const fileRef = useRef(null)

  useEffect(() => {
    let alive = true
    fetch('/sample-test1.fasta').then((r) => r.text()).then((t) => { if (alive && !fastaText) setFastaText(t) }).catch(() => {})
    return () => { alive = false }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [])

  const result = useMemo(() => {
    setError('')
    try {
      const records = parseFasta(fastaText)
      if (!records.length) return null
      const motifs = parseMotifs(motifText)
      return analyze(records, motifs, { bothStrands })
    } catch (e) {
      setError(e.message)
      return null
    }
  }, [fastaText, motifText, bothStrands])

  const totals = useMemo(() => (result ? result.motifs.map((m) => ({ motif: m, count: result.totals[m] })) : []), [result])
  const totalBases = result ? result.records.reduce((a, r) => a + r.length, 0) : 0
  const meanGc = result && result.records.length ? result.records.reduce((a, r) => a + r.gc * r.length, 0) / totalBases : 0
  const selectedRecord = result?.records.find((r) => r.id === selected) ?? result?.records[0]

  function onFile(file) {
    if (!file) return
    file.text().then((t) => { setFastaText(t); setSelected(null) })
  }

  function onDrop(e) {
    e.preventDefault()
    onFile(e.dataTransfer.files?.[0])
  }

  async function copyCsv() {
    if (!result) return
    try {
      await navigator.clipboard.writeText(toCsv(result))
      setCopied(true)
      setTimeout(() => setCopied(false), 1500)
    } catch {
      setError('Copy is blocked in this browser. Use Download instead.')
    }
  }

  function download(name, text) {
    const url = URL.createObjectURL(new Blob([text], { type: 'text/plain' }))
    const a = document.createElement('a')
    a.href = url
    a.download = name
    a.click()
    setTimeout(() => URL.revokeObjectURL(url), 1000)
  }

  return (
    <div className="tool">
      <ToolBar />
      <header className="tool__head">
        <div className="col">
          <p className="eyebrow eyebrow--coral">Lambda Labs · Bioinformatics</p>
          <h1 className="h-tool">Count motifs across every record in a FASTA file.</h1>
          <p className="lede body-dim">
            Paste or drop a FASTA file, list the motifs you care about, and get counts and positions per record.
            IUPAC ambiguity codes work. Everything runs in your browser.
          </p>
        </div>
      </header>

      <main className="tool__body">
        <div className="col">
          <div className="grid-main-side">
            <section className="sheet">
              <div className="sheet__head">
                <span className="sheet__title">Sequences (FASTA)</span>
                <div className="row">
                  <button type="button" className="btn btn--line btn--sm" onClick={() => fetch('/sample-test1.fasta').then((r) => r.text()).then(setFastaText)}>Load sample (50 records)</button>
                  <button type="button" className="btn btn--line btn--sm" onClick={() => fileRef.current?.click()}>Upload file</button>
                  <input ref={fileRef} type="file" accept=".fa,.fasta,.fna,.txt" className="sr-only" aria-label="Upload FASTA file" onChange={(e) => onFile(e.target.files?.[0])} />
                </div>
              </div>
              <label htmlFor="fasta" className="sr-only">FASTA text</label>
              <textarea
                id="fasta"
                value={fastaText}
                onChange={(e) => { setFastaText(e.target.value); setSelected(null) }}
                onDrop={onDrop}
                onDragOver={(e) => e.preventDefault()}
                rows={10}
                spellCheck={false}
                placeholder=">seq1&#10;ATGCGATATAGCGC"
                style={{ font: '13px/1.5 var(--font-mono)', border: '1px solid var(--paper-line)', borderRadius: 12, padding: 12, resize: 'vertical', color: 'var(--text)', background: '#FAFAF7' }}
              />
            </section>

            <section className="sheet">
              <span className="sheet__title">Motifs</span>
              <label htmlFor="motifs" className="note">One per line, or separated by spaces or commas. R, Y, N and the other IUPAC codes are allowed.</label>
              <textarea
                id="motifs"
                value={motifText}
                onChange={(e) => setMotifText(e.target.value)}
                rows={6}
                spellCheck={false}
                style={{ font: '13px/1.5 var(--font-mono)', border: '1px solid var(--paper-line)', borderRadius: 12, padding: 12, resize: 'vertical', color: 'var(--text)', background: '#FAFAF7' }}
              />
              <label className="row" style={{ gap: 8, fontSize: 14 }}>
                <input type="checkbox" checked={bothStrands} onChange={(e) => setBothStrands(e.target.checked)} />
                Also count the reverse complement
              </label>
              {error ? <p role="alert" style={{ color: '#B42318', fontSize: 14 }}>{error}</p> : null}
            </section>
          </div>

          {result ? (
            <>
              <div className="grid-4">
                <div className="tile"><span className="tile__label">Records</span><span className="tile__value">{fmt.int(result.records.length)}</span></div>
                <div className="tile"><span className="tile__label">Bases</span><span className="tile__value">{fmt.int(totalBases)}</span></div>
                <div className="tile"><span className="tile__label">Mean GC</span><span className="tile__value">{fmt.pct(meanGc)}</span></div>
                <div className="tile"><span className="tile__label">Motif hits</span><span className="tile__value">{fmt.int(Object.values(result.totals).reduce((a, b) => a + b, 0))}</span></div>
              </div>

              <section className="sheet">
                <div className="sheet__head">
                  <div>
                    <div className="sheet__title">Total hits per motif</div>
                    <div className="sheet__sub">Across all records{bothStrands ? ', both strands' : ''}. Overlapping matches count separately.</div>
                  </div>
                  <div className="row">
                    <button type="button" className="btn btn--line btn--sm" onClick={() => setView(view === 'chart' ? 'table' : 'chart')}>{view === 'chart' ? 'Table' : 'Chart'}</button>
                    <button type="button" className="btn btn--line btn--sm" onClick={copyCsv}>{copied ? 'Copied' : 'Copy CSV'}</button>
                    <button type="button" className="btn btn--ink btn--sm" onClick={() => download('motif_counts.csv', toCsv(result))}>Download CSV</button>
                  </div>
                </div>
                {view === 'chart' ? (
                  <ResponsiveContainer width="100%" height={Math.max(220, 36 * totals.length + 40)}>
                    <BarChart data={totals} layout="vertical" margin={{ left: 8, right: 48, top: 4, bottom: 4 }} barCategoryGap={8}>
                      <CartesianGrid {...gridProps} horizontal={false} vertical />
                      <XAxis type="number" {...axisProps} allowDecimals={false} />
                      <YAxis type="category" dataKey="motif" width={120} tick={{ ...axisProps.tick, fontFamily: chart.mono }} axisLine={false} tickLine={false} />
                      <Tooltip {...tooltipStyle} cursor={{ fill: 'rgba(11,15,31,0.04)' }} formatter={(v) => [fmt.int(v), 'hits']} />
                      <Bar dataKey="count" fill={series[0]} radius={[0, 4, 4, 0]} barSize={18} isAnimationActive={false}>
                        <LabelList dataKey="count" position="right" style={{ fill: chart.text, fontSize: 12, fontFamily: chart.font }} />
                      </Bar>
                    </BarChart>
                  </ResponsiveContainer>
                ) : (
                  <div className="table-wrap">
                    <table className="table">
                      <thead><tr><th>Motif</th><th className="num">Hits</th><th className="num">Records with a hit</th></tr></thead>
                      <tbody>
                        {totals.map((t) => (
                          <tr key={t.motif}><td className="mono">{t.motif}</td><td className="num">{fmt.int(t.count)}</td><td className="num">{fmt.int(result.records.filter((r) => r.counts[t.motif].count + r.counts[t.motif].revCount > 0).length)}</td></tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                )}
              </section>

              <div className="grid-main-side">
                <section className="sheet">
                  <div className="sheet__head">
                    <div>
                      <div className="sheet__title">Counts per record</div>
                      <div className="sheet__sub">Click a record to see where each motif lands.</div>
                    </div>
                  </div>
                  <div className="table-wrap" style={{ maxHeight: 480, overflowY: 'auto' }}>
                    <table className="table">
                      <thead>
                        <tr><th>Record</th><th className="num">Length</th><th className="num">GC</th>{result.motifs.map((m) => <th key={m} className="num mono">{m}</th>)}</tr>
                      </thead>
                      <tbody>
                        {result.records.map((r) => (
                          <tr key={r.id} onClick={() => setSelected(r.id)} style={{ cursor: 'pointer', background: selectedRecord?.id === r.id ? 'var(--blue-tint)' : undefined }}>
                            <td><button type="button" onClick={() => setSelected(r.id)} style={{ all: 'unset', cursor: 'pointer', fontWeight: 600 }}>{r.id}</button></td>
                            <td className="num">{fmt.int(r.length)}</td>
                            <td className="num">{fmt.pct(r.gc, 0)}</td>
                            {result.motifs.map((m) => <td key={m} className="num">{r.counts[m].count + r.counts[m].revCount || <span className="muted">·</span>}</td>)}
                          </tr>
                        ))}
                      </tbody>
                    </table>
                  </div>
                </section>

                <section className="sheet">
                  {selectedRecord ? (
                    <>
                      <div className="sheet__head">
                        <div>
                          <div className="sheet__title">{selectedRecord.id}</div>
                          <div className="sheet__sub">{fmt.int(selectedRecord.length)} bp · GC {fmt.pct(selectedRecord.gc)}</div>
                        </div>
                        <button type="button" className="btn btn--line btn--sm" onClick={() => { const f = splitFasta(parseFasta(fastaText)).find((x) => x.name === `${selectedRecord.id}.fasta`); if (f) download(f.name, f.text) }}>Download record</button>
                      </div>
                      <PositionMap record={selectedRecord} motifs={result.motifs} />
                      <div className="stack" style={{ gap: 8 }}>
                        {result.motifs.map((m, i) => {
                          const c = selectedRecord.counts[m]
                          const all = [...c.positions.map((p) => `${p}`), ...c.revPositions.map((p) => `${p} (rev)`)]
                          return (
                            <div key={m} className="row" style={{ gap: 10, alignItems: 'flex-start', fontSize: 13 }}>
                              <i style={{ width: 10, height: 10, borderRadius: 2, background: series[i % series.length], marginTop: 5, flex: '0 0 auto' }} />
                              <span className="mono" style={{ minWidth: 110 }}>{m}</span>
                              <span className="muted" style={{ minWidth: 0 }}>{all.length ? all.join(', ') : 'no hits'}</span>
                            </div>
                          )
                        })}
                      </div>
                    </>
                  ) : null}
                </section>
              </div>
            </>
          ) : (
            <section className="sheet"><p className="muted">Paste a FASTA sequence to begin.</p></section>
          )}
        </div>
      </main>
      <Footer />
    </div>
  )
}

// One lane per motif, ticks where it occurs along the record. Colour by motif in fixed order,
// with the motif name on each lane so identity never depends on colour alone.
function PositionMap({ record, motifs }) {
  const w = 600
  const left = 96
  const laneH = 18
  const h = motifs.length * laneH + 24
  const x = (p) => left + ((p - 1) / Math.max(1, record.length - 1)) * (w - left - 4)
  return (
    <svg viewBox={`0 0 ${w} ${h}`} width="100%" role="img" aria-label={`Positions of ${motifs.length} motifs along ${record.id}`} style={{ display: 'block' }}>
      <line x1={left} y1={h - 12} x2={w - 4} y2={h - 12} stroke={chart.axis} />
      <text x={left} y={h - 1} fontSize="10" fill={chart.textSecondary} fontFamily={chart.mono}>1</text>
      <text x={w - 4} y={h - 1} fontSize="10" fill={chart.textSecondary} fontFamily={chart.mono} textAnchor="end">{record.length}</text>
      {motifs.map((m, i) => {
        const y = i * laneH + 4
        const c = record.counts[m]
        return (
          <g key={m}>
            <text x={left - 8} y={y + 12} fontSize="9" fill={chart.textSecondary} fontFamily={chart.mono} textAnchor="end">{m.length > 10 ? `${m.slice(0, 9)}…` : m}</text>
            <line x1={left} y1={y + 8} x2={w - 4} y2={y + 8} stroke={chart.grid} />
            {c.positions.map((p) => <rect key={`f${p}`} x={x(p) - 1.5} y={y + 2} width="3" height="12" rx="1" fill={series[i % series.length]} />)}
            {c.revPositions.map((p) => <rect key={`r${p}`} x={x(p) - 1.5} y={y + 2} width="3" height="12" rx="1" fill={series[i % series.length]} opacity="0.45" />)}
          </g>
        )
      })}
    </svg>
  )
}
