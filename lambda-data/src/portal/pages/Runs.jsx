import { useMemo, useState } from 'react'
import { ResponsiveContainer, BarChart, Bar, XAxis, YAxis, CartesianGrid, Tooltip, LabelList } from 'recharts'
import { series, chart, axisProps, gridProps, tooltipStyle, fmt } from '../../lib/chartTheme.js'
import { runs } from '../data/mock.js'
import Chip from '../components/Chip.jsx'

const types = ['all', ...new Set(runs.map((r) => r.type))]
const statuses = ['all', 'succeeded', 'running', 'failed']

function metricText(r) {
  if (r.metric == null) return '—'
  return r.metricName === 'MAPE' ? fmt.pct(r.metric) : fmt.num(r.metric, 3)
}

// Five deterministic folds around the holdout metric.
function folds(r) {
  if (r.metric == null) return []
  const offsets = [-0.004, 0.002, -0.001, 0.005, -0.002]
  const scale = r.metricName === 'MAPE' ? 1 : 2.5
  return offsets.map((o, i) => ({ fold: `Fold ${i + 1}`, score: Math.max(0, r.metric + o * scale) }))
}

export default function Runs() {
  const [type, setType] = useState('all')
  const [status, setStatus] = useState('all')
  const [q, setQ] = useState('')
  const [sort, setSort] = useState({ key: 'trainedAt', dir: 'desc' })
  const [selectedId, setSelectedId] = useState(null)

  const rows = useMemo(() => {
    const needle = q.trim().toLowerCase()
    const filtered = runs.filter((r) =>
      (type === 'all' || r.type === type)
      && (status === 'all' || r.status === status)
      && (!needle || `${r.model} ${r.version} ${r.id} ${r.triggeredBy}`.toLowerCase().includes(needle)),
    )
    const dir = sort.dir === 'asc' ? 1 : -1
    return [...filtered].sort((a, b) => {
      const av = a[sort.key]
      const bv = b[sort.key]
      if (av == null && bv == null) return 0
      if (av == null) return 1
      if (bv == null) return -1
      return (av > bv ? 1 : av < bv ? -1 : 0) * dir
    })
  }, [type, status, q, sort])

  const selected = runs.find((r) => r.id === selectedId) ?? null

  function toggleSort(key) {
    setSort((s) => (s.key === key ? { key, dir: s.dir === 'asc' ? 'desc' : 'asc' } : { key, dir: 'desc' }))
  }

  const arrow = (key) => (sort.key === key ? (sort.dir === 'asc' ? ' ▲' : ' ▼') : '')

  return (
    <>
      <div className="portal__head">
        <div>
          <h1>Model runs</h1>
          <p>Every training run, with holdout accuracy. Click a row for details.</p>
        </div>
      </div>

      <div className="sheet sheet--tight">
        <div className="controls">
          <div className="control">
            <label htmlFor="runs-type">Model type</label>
            <select id="runs-type" value={type} onChange={(e) => setType(e.target.value)}>
              {types.map((t) => <option key={t} value={t}>{t === 'all' ? 'All types' : t}</option>)}
            </select>
          </div>
          <div className="control">
            <label htmlFor="runs-status">Status</label>
            <select id="runs-status" value={status} onChange={(e) => setStatus(e.target.value)}>
              {statuses.map((s) => <option key={s} value={s}>{s === 'all' ? 'All statuses' : s}</option>)}
            </select>
          </div>
          <div className="control" style={{ flex: '1 1 220px' }}>
            <label htmlFor="runs-q">Search</label>
            <input id="runs-q" type="search" value={q} onChange={(e) => setQ(e.target.value)} placeholder="Model, version, run id, who triggered it" />
          </div>
          <span className="note">{rows.length} of {runs.length} runs</span>
        </div>
      </div>

      <div className="runs-layout">
        <div className="sheet sheet--tight">
          <div className="table-wrap">
            <table className="table">
              <thead>
                <tr>
                  <th>Run</th>
                  <th>Model</th>
                  <th>Type</th>
                  <th className="sortable" onClick={() => toggleSort('trainedAt')} aria-sort={sort.key === 'trainedAt' ? (sort.dir === 'asc' ? 'ascending' : 'descending') : 'none'}>Trained{arrow('trainedAt')}</th>
                  <th>Status</th>
                  <th className="num sortable" onClick={() => toggleSort('metric')} aria-sort={sort.key === 'metric' ? (sort.dir === 'asc' ? 'ascending' : 'descending') : 'none'}>Metric{arrow('metric')}</th>
                </tr>
              </thead>
              <tbody>
                {rows.map((r) => (
                  <tr key={r.id} className={`is-clickable${r.id === selectedId ? ' is-selected' : ''}`} onClick={() => setSelectedId(r.id === selectedId ? null : r.id)}>
                    <td className="mono">{r.id}</td>
                    <td><div style={{ display: 'flex', flexDirection: 'column' }}><span>{r.model}</span><span className="mono muted">{r.version}</span></div></td>
                    <td>{r.type}</td>
                    <td>{fmt.date(r.trainedAt)}</td>
                    <td><Chip kind={r.status} /></td>
                    <td className="num" style={{ whiteSpace: 'nowrap' }}>{r.metric == null ? '—' : `${r.metricName} ${metricText(r)}`}</td>
                  </tr>
                ))}
                {rows.length === 0 && <tr><td colSpan="6" className="empty">No runs match these filters.</td></tr>}
              </tbody>
            </table>
          </div>
        </div>

        {selected ? (
          <div className="sheet">
            <div className="sheet__head">
              <div>
                <div className="sheet__title">{selected.model} {selected.version}</div>
                <div className="sheet__sub">Run {selected.id}</div>
              </div>
              <button type="button" className="btn btn--line btn--xs" onClick={() => setSelectedId(null)}>Close</button>
            </div>
            <dl className="kv">
              <dt>Status</dt><dd><Chip kind={selected.status} /></dd>
              <dt>Type</dt><dd>{selected.type}</dd>
              <dt>Trained</dt><dd>{new Date(selected.trainedAt).toLocaleString('en-US', { dateStyle: 'medium', timeStyle: 'short' })}</dd>
              <dt>Holdout</dt><dd>{selected.metric == null ? '—' : `${selected.metricName} ${metricText(selected)}`}</dd>
              <dt>Rows</dt><dd>{fmt.int(selected.rows)}</dd>
              <dt>Duration</dt><dd>{selected.minutes == null ? 'in progress' : `${selected.minutes} min`}</dd>
              <dt>Triggered by</dt><dd>{selected.triggeredBy}</dd>
            </dl>
            {selected.metric != null ? (
              <div className="stack">
                <span className="sheet__sub">Cross-validation, {selected.metricName} per fold</span>
                <ResponsiveContainer width="100%" height={180}>
                  <BarChart data={folds(selected)} margin={{ top: 18, right: 8, left: 0, bottom: 0 }} barCategoryGap="35%">
                    <CartesianGrid {...gridProps} />
                    <XAxis dataKey="fold" {...axisProps} />
                    <YAxis width={44} tickFormatter={(v) => (selected.metricName === 'MAPE' ? fmt.pct(v, 0) : fmt.num(v, 2))} domain={selected.metricName === 'MAPE' ? [0, 'auto'] : [0.7, 1]} {...axisProps} />
                    <Tooltip {...tooltipStyle} formatter={(v) => [selected.metricName === 'MAPE' ? fmt.pct(v) : fmt.num(v, 3), selected.metricName]} />
                    <Bar dataKey="score" fill={series[0]} radius={[4, 4, 0, 0]} isAnimationActive={false}>
                      <LabelList dataKey="score" position="top" formatter={(v) => (selected.metricName === 'MAPE' ? fmt.pct(v) : fmt.num(v, 3))} style={{ fill: chart.textSecondary, fontSize: 11, fontFamily: chart.font }} />
                    </Bar>
                  </BarChart>
                </ResponsiveContainer>
              </div>
            ) : (
              <p className="note">{selected.status === 'failed' ? 'This run failed before scoring. Check the pipeline log for the error.' : 'Scores appear once the run finishes.'}</p>
            )}
          </div>
        ) : (
          <div className="sheet"><div className="empty">Select a run to see its details and per-fold scores.</div></div>
        )}
      </div>
    </>
  )
}
