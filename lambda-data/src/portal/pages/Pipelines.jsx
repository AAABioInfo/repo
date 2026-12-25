import { useEffect, useRef, useState } from 'react'
import { fmt } from '../../lib/chartTheme.js'
import { pipelines as initial } from '../data/mock.js'
import Chip from '../components/Chip.jsx'
import Sparkline from '../components/Sparkline.jsx'

const when = (iso) => new Date(iso).toLocaleString('en-US', { month: 'short', day: 'numeric', hour: 'numeric', minute: '2-digit' })

export default function Pipelines() {
  const [pipes, setPipes] = useState(initial)
  const timers = useRef([])

  useEffect(() => () => timers.current.forEach(clearTimeout), [])

  function runNow(id) {
    setPipes((list) => list.map((p) => (p.id === id ? { ...p, status: 'running' } : p)))
    const t = setTimeout(() => {
      setPipes((list) => list.map((p) => (p.id === id ? {
        ...p,
        status: 'succeeded',
        lastRun: new Date().toISOString(),
        history: [...p.history.slice(1), p.history[p.history.length - 1]],
      } : p)))
    }, 2000)
    timers.current.push(t)
  }

  const counts = {
    succeeded: pipes.filter((p) => p.status === 'succeeded').length,
    warning: pipes.filter((p) => p.status === 'warning').length,
    failed: pipes.filter((p) => p.status === 'failed').length,
    running: pipes.filter((p) => p.status === 'running').length,
  }

  return (
    <>
      <div className="portal__head">
        <div>
          <h1>Pipelines</h1>
          <p>Internal. Scheduled loads and training jobs for every engagement. Sparklines show run time over the last 30 runs.</p>
        </div>
      </div>

      <div className="grid-4">
        <div className="tile"><span className="tile__label">Healthy</span><span className="tile__value">{counts.succeeded}</span></div>
        <div className="tile"><span className="tile__label">Warning</span><span className="tile__value">{counts.warning}</span></div>
        <div className="tile"><span className="tile__label">Failed</span><span className="tile__value">{counts.failed}</span></div>
        <div className="tile"><span className="tile__label">Running</span><span className="tile__value">{counts.running}</span></div>
      </div>

      <div className="sheet sheet--tight">
        <div className="table-wrap">
          <table className="table">
            <thead>
              <tr><th>Pipeline</th><th>Schedule</th><th>Status</th><th>Last run</th><th>Next run</th><th className="num">Last duration</th><th className="num">Rows</th><th>Run time, 30 runs</th><th>Owner</th><th>Actions</th></tr>
            </thead>
            <tbody>
              {pipes.map((p) => (
                <tr key={p.id}>
                  <td className="mono">{p.name}</td>
                  <td>{p.schedule}</td>
                  <td><Chip kind={p.status} /></td>
                  <td>{when(p.lastRun)}</td>
                  <td>{when(p.nextRun)}</td>
                  <td className="num">{p.minutes} min</td>
                  <td className="num">{fmt.int(p.rows)}</td>
                  <td><Sparkline values={p.history} label={`${p.name} run time over the last 30 runs, ${Math.min(...p.history)} to ${Math.max(...p.history)} minutes`} /></td>
                  <td>{p.owner}</td>
                  <td><button type="button" className="btn btn--line btn--xs" onClick={() => runNow(p.id)} disabled={p.status === 'running'}>{p.status === 'running' ? 'Running…' : 'Run now'}</button></td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>
    </>
  )
}
