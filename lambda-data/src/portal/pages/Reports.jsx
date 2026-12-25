import { useState } from 'react'
import { fmt } from '../../lib/chartTheme.js'
import { reports as initial, monthly, weekly, alerts, runs, org } from '../data/mock.js'
import Chip from '../components/Chip.jsx'

const periods = ['Week of 21 Dec 2026', 'December 2026', 'Q4 2026', 'Full year 2026']
const kinds = ['Weekly demand forecast pack', 'Monthly revenue by channel', 'Churn risk list, B2B accounts', 'Data quality summary', 'Model performance review']

function csvEscape(v) {
  const s = String(v ?? '')
  return /[",\n]/.test(s) ? `"${s.replace(/"/g, '""')}"` : s
}

// Builds a small CSV for the report from the mock data. Real reports come from the warehouse.
function buildCsv(report) {
  const lines = [[`${org.name}: ${report.title}`], [`Period: ${report.period}`], [`Generated: ${new Date(report.generatedAt).toISOString()}`], []]
  const t = report.title.toLowerCase()
  if (t.includes('revenue')) {
    lines.push(['month', 'web', 'retail', 'wholesale', 'total', 'orders'])
    monthly.forEach((m) => lines.push([m.month, m.web, m.retail, m.wholesale, m.revenue, m.orders]))
  } else if (t.includes('demand') || t.includes('model performance')) {
    lines.push(['week', 'actual', 'forecast', 'lower', 'upper', 'abs_pct_error'])
    weekly.forEach((w) => lines.push([w.week, w.actual, w.forecast, w.lower, w.upper, w.ape.toFixed(4)]))
  } else if (t.includes('data quality')) {
    lines.push(['id', 'severity', 'table', 'rule', 'detected_at', 'rows', 'status'])
    alerts.forEach((a) => lines.push([a.id, a.severity, a.table, a.rule, a.detectedAt, a.rows, a.status]))
  } else {
    lines.push(['run_id', 'model', 'version', 'type', 'trained_at', 'status', 'metric_name', 'metric'])
    runs.forEach((r) => lines.push([r.id, r.model, r.version, r.type, r.trainedAt, r.status, r.metricName, r.metric ?? '']))
  }
  return lines.map((row) => row.map(csvEscape).join(',')).join('\n')
}

function download(report) {
  const csv = buildCsv(report)
  const blob = new Blob([csv], { type: 'text/csv;charset=utf-8' })
  const url = URL.createObjectURL(blob)
  const a = document.createElement('a')
  a.href = url
  a.download = `${report.id}-${report.title.toLowerCase().replace(/[^a-z0-9]+/g, '-')}.csv`
  document.body.appendChild(a)
  a.click()
  a.remove()
  setTimeout(() => URL.revokeObjectURL(url), 1000)
}

export default function Reports() {
  const [reports, setReports] = useState(initial)
  const [period, setPeriod] = useState(periods[1])
  const [kind, setKind] = useState(kinds[0])

  function request(e) {
    e.preventDefault()
    const n = reports.length + 56 + 1
    setReports((list) => [
      { id: `rep-${String(n).padStart(3, '0')}`, title: kind, period, format: kind.includes('list') ? 'XLSX' : 'PDF', generatedAt: null, sizeKb: null, queued: true },
      ...list,
    ])
  }

  return (
    <>
      <div className="portal__head">
        <div>
          <h1>Reports</h1>
          <p>Generated from the warehouse after each refresh. In this demo build, Download produces a CSV extract of the same data.</p>
        </div>
      </div>

      <form className="sheet sheet--tight" onSubmit={request}>
        <div className="controls">
          <div className="control">
            <label htmlFor="rep-kind">Report</label>
            <select id="rep-kind" value={kind} onChange={(e) => setKind(e.target.value)}>
              {kinds.map((k) => <option key={k} value={k}>{k}</option>)}
            </select>
          </div>
          <div className="control">
            <label htmlFor="rep-period">Period</label>
            <select id="rep-period" value={period} onChange={(e) => setPeriod(e.target.value)}>
              {periods.map((p) => <option key={p} value={p}>{p}</option>)}
            </select>
          </div>
          <button type="submit" className="btn btn--ink">Request a new report</button>
        </div>
      </form>

      <div className="grid-3">
        {reports.map((r) => (
          <div key={r.id} className="sheet">
            <div className="row spread">
              <Chip kind={r.queued ? 'queued' : r.format} />
              <span className="mono muted">{r.id}</span>
            </div>
            <div className="sheet__title">{r.title}</div>
            <div className="sheet__sub">{r.period}</div>
            <div className="note">
              {r.queued ? 'Queued. Ready after the next refresh.' : `${fmt.date(r.generatedAt)} · ${fmt.int(r.sizeKb)} KB`}
            </div>
            <div className="row" style={{ marginTop: 'auto' }}>
              <button type="button" className="btn btn--line btn--sm" onClick={() => download(r)} disabled={r.queued}>Download</button>
            </div>
          </div>
        ))}
      </div>
    </>
  )
}
