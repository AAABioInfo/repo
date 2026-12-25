import { useEffect, useMemo, useRef, useState } from 'react'
import {
  ResponsiveContainer, ComposedChart, Line, Area, XAxis, YAxis, CartesianGrid, Tooltip, Legend, ReferenceLine,
} from 'recharts'
import ToolBar from '../components/ToolBar.jsx'
import { forecast, detectSeason } from '../lib/forecast.js'
import { parseSeries, nextLabels } from '../lib/csv.js'
import { series, chart, axisProps, gridProps, tooltipStyle, fmt } from '../lib/chartTheme.js'
import '../components/demo/demo.css'

const SAMPLES = [
  { id: 'retail', label: 'Retail revenue, monthly (sample data)', file: '/sample-retail-monthly.csv' },
  { id: 'signups', label: 'Product sign-ups, weekly (sample data)', file: '/sample-signups-weekly.csv' },
]
const SEASON_OPTIONS = [1, 4, 7, 12, 13, 24, 52]
const LEVELS = [0.8, 0.9, 0.95]

function compact(n) {
  const a = Math.abs(n)
  if (a >= 1e6) return `${(n / 1e6).toFixed(2)}M`
  if (a >= 1e4) return `${(n / 1e3).toFixed(1)}k`
  return fmt.num(n, a < 10 ? 2 : 0)
}

export default function Demo() {
  const [source, setSource] = useState(null) // { name, text }
  const [valueField, setValueField] = useState('')
  const [horizonInput, setHorizonInput] = useState('')
  const [season, setSeason] = useState('auto')
  const [level, setLevel] = useState(0.9)
  const [error, setError] = useState('')
  const [copied, setCopied] = useState(false)
  const [over, setOver] = useState(false)
  const fileRef = useRef(null)

  async function loadSample(s) {
    try {
      const res = await fetch(s.file)
      if (!res.ok) throw new Error(`Could not load ${s.label}.`)
      setSource({ name: s.label, text: await res.text() })
      setValueField(''); setHorizonInput(''); setSeason('auto'); setError('')
    } catch (e) { setError(e.message) }
  }

  function loadFile(file) {
    if (!file) return
    const reader = new FileReader()
    reader.onload = () => {
      setSource({ name: file.name, text: String(reader.result) })
      setValueField(''); setHorizonInput(''); setSeason('auto'); setError('')
    }
    reader.onerror = () => setError(`Could not read ${file.name}.`)
    reader.readAsText(file)
  }

  useEffect(() => { loadSample(SAMPLES[0]) }, [])

  const parsed = useMemo(() => {
    if (!source) return null
    try { return parseSeries(source.text, { valueField: valueField || undefined }) }
    catch (e) { return { error: e.message } }
  }, [source, valueField])

  const detected = useMemo(() => (parsed && !parsed.error ? detectSeason(parsed.values) : 1), [parsed])
  const seasonLength = season === 'auto' ? detected : Number(season)
  const defaultHorizon = seasonLength > 1 ? seasonLength : 12
  const horizon = Math.min(52, Math.max(1, Number(horizonInput) || defaultHorizon))

  const result = useMemo(() => {
    if (!parsed || parsed.error) return null
    try { return forecast(parsed.values, { horizon, seasonLength, level }) }
    catch (e) { return { error: e.message } }
  }, [parsed, horizon, seasonLength, level])

  const rows = useMemo(() => {
    if (!parsed || parsed.error || !result || result.error) return []
    const { labels, values } = parsed
    const future = nextLabels(labels, horizon)
    const out = values.map((v, i) => ({ label: labels[i], actual: v, fitted: result.fitted[i] }))
    const last = out[out.length - 1]
    last.forecast = last.actual; last.band = [last.actual, last.actual]
    result.forecast.forEach((f, i) => out.push({ label: future[i], forecast: f.point, band: [f.lower, f.upper], lower: f.lower, upper: f.upper }))
    return out
  }, [parsed, result, horizon])

  const forecastRows = rows.filter((r) => r.lower != null)

  // Whole numbers for big series, one decimal for small ones, the same across every cell.

  const tableDecimals = forecastRows.length && Math.abs(forecastRows[0].forecast) >= 100 ? 0 : 1
  const lastActualLabel = parsed && !parsed.error ? parsed.labels[parsed.labels.length - 1] : null
  const total = forecastRows.reduce((s, r) => s + r.forecast, 0)
  const shownError = error || parsed?.error || result?.error

  async function copyCsv() {
    const text = ['period,point,lower,upper', ...forecastRows.map((r) => `${r.label},${r.forecast.toFixed(2)},${r.lower.toFixed(2)},${r.upper.toFixed(2)}`)].join('\n')
    try { await navigator.clipboard.writeText(text); setCopied(true); setTimeout(() => setCopied(false), 1800) }
    catch { setError('Copy was blocked by the browser. Select the table and copy it instead.') }
  }

  return (
    <div className="tool">
      <ToolBar />
      <div className="tool__head">
        <div className="col">
          <p className="eyebrow eyebrow--blue">Live demo</p>
          <h1 className="h-tool">Forecast any series in your browser</h1>
          <p className="body-dim" style={{ maxWidth: 640, fontSize: 17 }}>
            Drop in a CSV with a date column and a number column. The model fits and forecasts right here in the page. Nothing is uploaded anywhere.
          </p>
        </div>
      </div>

      <div className="tool__body">
        <div className="col">
          <section className="sheet">
            <div className="demo-source">
              <label
                className={`drop demo-drop${over ? ' is-over' : ''}`}
                onDragOver={(e) => { e.preventDefault(); setOver(true) }}
                onDragLeave={() => setOver(false)}
                onDrop={(e) => { e.preventDefault(); setOver(false); loadFile(e.dataTransfer.files?.[0]) }}
              >
                <input ref={fileRef} type="file" accept=".csv,text/csv" onChange={(e) => loadFile(e.target.files?.[0])} />
                <strong>Drop a CSV here, or click to choose one</strong>
                <span className="note">Header row required. Monthly, weekly or daily rows work best.</span>
              </label>
              <div className="demo-samples">
                <span className="note">Or start with sample data:</span>
                {SAMPLES.map((s) => (
                  <button key={s.id} type="button" className="btn btn--line" onClick={() => loadSample(s)}>{s.label}</button>
                ))}
              </div>
            </div>

            {shownError && <div className="demo-error" role="alert">{shownError}</div>}

            {parsed && !parsed.error && (
              <>
                <div className="demo-file">
                  <span>Loaded <strong>{source.name}</strong></span>
                  <span>·</span>
                  <span>{parsed.values.length} rows</span>
                  <span>·</span>
                  <span>label column <strong>{parsed.labelField}</strong></span>
                </div>
                <div className="controls">
                  <div className="control">
                    <label htmlFor="f-col">Value column</label>
                    <select id="f-col" value={parsed.valueField} onChange={(e) => setValueField(e.target.value)}>
                      {parsed.columns.map((c) => <option key={c} value={c}>{c}</option>)}
                    </select>
                  </div>
                  <div className="control">
                    <label htmlFor="f-horizon">Horizon (periods)</label>
                    <input id="f-horizon" type="number" min="1" max="52" value={horizonInput === '' ? horizon : horizonInput} onChange={(e) => setHorizonInput(e.target.value)} style={{ width: 120 }} />
                  </div>
                  <div className="control">
                    <label htmlFor="f-season">Season length</label>
                    <select id="f-season" value={season} onChange={(e) => setSeason(e.target.value)}>
                      <option value="auto">Auto ({detected === 1 ? 'none' : detected})</option>
                      {SEASON_OPTIONS.map((s) => <option key={s} value={s}>{s === 1 ? 'None' : s}</option>)}
                    </select>
                  </div>
                  <div className="control">
                    <label htmlFor="f-level">Confidence</label>
                    <select id="f-level" value={level} onChange={(e) => setLevel(Number(e.target.value))}>
                      {LEVELS.map((l) => <option key={l} value={l}>{Math.round(l * 100)}%</option>)}
                    </select>
                  </div>
                </div>
              </>
            )}
          </section>

          {result && !result.error && forecastRows.length > 0 && (
            <>
              <div className="grid-4">
                <div className="tile">
                  <span className="tile__label">Season detected</span>
                  <span className="tile__value">{result.seasonLength === 1 ? 'None' : result.seasonLength}</span>
                  <span className="tile__delta">{result.method === 'holt-winters' ? 'Holt-Winters, additive' : 'Holt linear trend'}</span>
                </div>
                <div className="tile">
                  <span className="tile__label">Holdout MAPE</span>
                  <span className="tile__value">{result.metrics.mape == null ? 'n/a' : fmt.pct(result.metrics.mape)}</span>
                  <span className="tile__delta">last {Math.max(result.seasonLength, 4)} periods held out</span>
                </div>
                <div className="tile">
                  <span className="tile__label">Next period</span>
                  <span className="tile__value">{compact(forecastRows[0].forecast)}</span>
                  <span className="tile__delta">{forecastRows[0].label} · {compact(forecastRows[0].lower)} to {compact(forecastRows[0].upper)}</span>
                </div>
                <div className="tile">
                  <span className="tile__label">Total over horizon</span>
                  <span className="tile__value">{compact(total)}</span>
                  <span className="tile__delta">{horizon} periods · {parsed.valueField}</span>
                </div>
              </div>

              <section className="sheet">
                <div className="sheet__head">
                  <div>
                    <div className="sheet__title">{parsed.valueField}: actual, fitted and forecast</div>
                    <div className="sheet__sub">Shaded band is the {Math.round(level * 100)}% prediction interval. It widens with distance from today.</div>
                  </div>
                  <span className="demo-method">{result.method} · season {result.seasonLength} · horizon {horizon}</span>
                </div>
                <div className="demo-chart">
                  <ResponsiveContainer width="100%" height="100%">
                    <ComposedChart data={rows} margin={{ top: 16, right: 24, bottom: 8, left: 8 }}>
                      <CartesianGrid {...gridProps} />
                      <XAxis dataKey="label" {...axisProps} minTickGap={28} />
                      <YAxis {...axisProps} tickFormatter={compact} width={64} />
                      <Tooltip {...tooltipStyle} formatter={(v, name) => (Array.isArray(v) ? [`${compact(v[0])} to ${compact(v[1])}`, 'Interval'] : [compact(v), name])} />
                      <Legend verticalAlign="bottom" height={36} wrapperStyle={{ paddingTop: 8 }} iconType="plainline" formatter={(v) => ({ actual: 'Actual', fitted: 'Fitted', forecast: 'Forecast', band: `${Math.round(level * 100)}% interval` }[v] ?? v)} />
                      <Area type="monotone" dataKey="band" stroke="none" fill={chart.band} isAnimationActive={false} legendType="rect" connectNulls={false} />
                      <Line type="monotone" dataKey="fitted" stroke="#A7ADC6" strokeWidth={1.25} strokeDasharray="4 4" dot={false} isAnimationActive={false} />
                      <Line type="monotone" dataKey="actual" stroke={series[0]} strokeWidth={2} dot={false} activeDot={{ r: 5, stroke: chart.surface, strokeWidth: 2 }} isAnimationActive={false} />
                      <Line type="monotone" dataKey="forecast" stroke={series[1]} strokeWidth={2} dot={false} activeDot={{ r: 5, stroke: chart.surface, strokeWidth: 2 }} isAnimationActive={false} />
                      {lastActualLabel && (
                        <ReferenceLine x={lastActualLabel} stroke={chart.axis} strokeDasharray="3 4" label={{ value: 'today', position: 'top', fill: chart.textSecondary, fontSize: 11, fontFamily: chart.mono }} />
                      )}
                    </ComposedChart>
                  </ResponsiveContainer>
                </div>
              </section>

              <section className="sheet">
                <div className="sheet__head">
                  <div className="sheet__title">Forecast table</div>
                  <button type="button" className="btn btn--line btn--sm" onClick={copyCsv}>{copied ? 'Copied' : 'Copy as CSV'}</button>
                </div>
                <div className="table-wrap">
                  <table className="table">
                    <thead>
                      <tr><th>Period</th><th className="num">Point</th><th className="num">Lower</th><th className="num">Upper</th></tr>
                    </thead>
                    <tbody>
                      {forecastRows.map((r) => (
                        <tr key={r.label}>
                          <td className="mono demo-period">{r.label}</td>
                          <td className="num">{fmt.num(r.forecast, tableDecimals)}</td>
                          <td className="num">{fmt.num(r.lower, tableDecimals)}</td>
                          <td className="num">{fmt.num(r.upper, tableDecimals)}</td>
                        </tr>
                      ))}
                    </tbody>
                  </table>
                </div>
              </section>
            </>
          )}
        </div>
      </div>
    </div>
  )
}
