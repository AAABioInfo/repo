import { useState } from 'react'
import { fmt } from '../../lib/chartTheme.js'
import { alerts as initial } from '../data/mock.js'
import Chip, { chipMap } from '../components/Chip.jsx'

const order = ['critical', 'serious', 'warning', 'good']
const explain = {
  critical: 'Blocks the nightly refresh. Dashboards hold yesterday\'s numbers until fixed.',
  serious: 'Refresh runs, but affected rows are quarantined and excluded from models.',
  warning: 'Refresh runs with the rows included. Worth a look this week.',
  good: 'Check passed. Shown so you can see what is monitored.',
}

export default function Alerts() {
  const [alerts, setAlerts] = useState(initial)

  function setStatus(id, status) {
    setAlerts((list) => list.map((a) => (a.id === id ? { ...a, status } : a)))
  }

  const counts = order.map((sev) => ({ sev, open: alerts.filter((a) => a.severity === sev && a.status !== 'resolved').length, total: alerts.filter((a) => a.severity === sev).length }))
  const sorted = [...alerts].sort((a, b) => {
    const s = (a.status === 'resolved') - (b.status === 'resolved')
    if (s) return s
    const o = order.indexOf(a.severity) - order.indexOf(b.severity)
    return o || b.detectedAt.localeCompare(a.detectedAt)
  })

  return (
    <>
      <div className="portal__head">
        <div>
          <h1>Data quality</h1>
          <p>Checks run on every source table after each load. Acknowledge what you have seen, resolve what is fixed.</p>
        </div>
      </div>

      <div className="grid-4">
        {counts.map((c) => (
          <div key={c.sev} className="tile">
            <span className="tile__label">{chipMap[c.sev].label}</span>
            <span className="tile__value">{c.open}</span>
            <span className="tile__delta">open of {c.total} this month</span>
          </div>
        ))}
      </div>

      <div className="sheet sheet--tight">
        <div className="table-wrap">
          <table className="table">
            <thead>
              <tr><th>Severity</th><th>Table</th><th>Rule</th><th>Detected</th><th className="num">Rows</th><th>Status</th><th>Actions</th></tr>
            </thead>
            <tbody>
              {sorted.map((a) => (
                <tr key={a.id}>
                  <td><Chip kind={a.severity} /></td>
                  <td className="mono">{a.table}</td>
                  <td>{a.rule}</td>
                  <td>{new Date(a.detectedAt).toLocaleString('en-US', { dateStyle: 'medium', timeStyle: 'short' })}</td>
                  <td className="num">{fmt.int(a.rows)}</td>
                  <td><Chip kind={a.status} /></td>
                  <td>
                    <div className="row">
                      {a.status === 'open' && <button type="button" className="btn btn--line btn--xs" onClick={() => setStatus(a.id, 'acknowledged')}>Acknowledge</button>}
                      {a.status !== 'resolved' && <button type="button" className="btn btn--ink btn--xs" onClick={() => setStatus(a.id, 'resolved')}>Resolve</button>}
                      {a.status === 'resolved' && <button type="button" className="btn btn--line btn--xs" onClick={() => setStatus(a.id, 'open')}>Reopen</button>}
                    </div>
                  </td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      <div className="sheet">
        <div className="sheet__title">What each severity means</div>
        <dl className="kv">
          {order.map((sev) => (
            <div key={sev} style={{ display: 'contents' }}>
              <dt style={{ textTransform: 'none', letterSpacing: 0, fontFamily: 'inherit', fontSize: 'inherit', paddingTop: 0 }}><Chip kind={sev} /></dt>
              <dd>{explain[sev]}</dd>
            </div>
          ))}
        </dl>
      </div>
    </>
  )
}
