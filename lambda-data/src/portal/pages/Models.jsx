import { useState } from 'react'
import { fmt } from '../../lib/chartTheme.js'
import { registry as initial } from '../data/mock.js'
import Chip from '../components/Chip.jsx'

const stages = ['production', 'staging', 'archived']
const metricText = (m) => (m.metricName === 'MAPE' ? fmt.pct(m.metric) : fmt.num(m.metric, 3))

export default function Models() {
  const [models, setModels] = useState(initial)

  function setStage(id, stage) {
    setModels((list) => list.map((m) => {
      if (m.id === id) return { ...m, stage, endpoint: stage === 'archived' ? null : (m.endpoint ?? `https://api.northwind.example/v1/${m.name}`) }
      // Promoting to production demotes the current production version of the same model to staging.
      if (stage === 'production' && m.stage === 'production' && m.name === list.find((x) => x.id === id)?.name) return { ...m, stage: 'staging' }
      return m
    }))
  }

  const live = models.filter((m) => m.stage !== 'archived').sort((a, b) => a.name.localeCompare(b.name) || stages.indexOf(a.stage) - stages.indexOf(b.stage))

  return (
    <>
      <div className="portal__head">
        <div>
          <h1>Model registry</h1>
          <p>Internal. Every model version with its stage, owner and serving endpoint. Promote moves a staging version to production and demotes the one it replaces.</p>
        </div>
      </div>

      <div className="sheet sheet--tight">
        <div className="sheet__head"><div className="sheet__title">Live versions</div><div className="sheet__sub">{live.length} in production or staging</div></div>
        <div className="table-wrap">
          <table className="table">
            <thead>
              <tr><th>Model</th><th>Version</th><th>Stage</th><th>Framework</th><th className="num">Metric</th><th>Last trained</th><th>Owner</th></tr>
            </thead>
            <tbody>
              {live.map((m) => (
                <tr key={m.id}>
                  <td>{m.name}</td>
                  <td className="mono">{m.version}</td>
                  <td><Chip kind={m.stage} /></td>
                  <td>{m.framework}</td>
                  <td className="num">{m.metricName} {metricText(m)}</td>
                  <td>{fmt.date(m.lastTrained)}</td>
                  <td>{m.owner}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      </div>

      {stages.map((stage) => {
        const group = models.filter((m) => m.stage === stage)
        return (
          <div key={stage} className="stage-group">
            <h2><Chip kind={stage} /> <span className="muted" style={{ fontWeight: 500, fontSize: 14 }}>{group.length} {group.length === 1 ? 'model' : 'models'}</span></h2>
            {group.length === 0 ? <div className="sheet"><div className="empty">Nothing in {stage}.</div></div> : (
              <div className="grid-3">
                {group.map((m) => (
                  <div key={m.id} className="sheet">
                    <div className="row spread">
                      <span className="sheet__title">{m.name}</span>
                      <span className="mono muted">{m.version}</span>
                    </div>
                    <div className="sheet__sub">{m.task}</div>
                    <dl className="kv">
                      <dt>Framework</dt><dd>{m.framework}</dd>
                      <dt>{m.metricName}</dt><dd>{metricText(m)}</dd>
                      <dt>Owner</dt><dd>{m.owner}</dd>
                      <dt>Trained</dt><dd>{fmt.date(m.lastTrained)}</dd>
                      <dt>Endpoint</dt><dd className="mono">{m.endpoint ?? 'not served'}</dd>
                    </dl>
                    <div className="row" style={{ marginTop: 'auto' }}>
                      {stage === 'staging' && <button type="button" className="btn btn--ink btn--xs" onClick={() => setStage(m.id, 'production')}>Promote to production</button>}
                      {stage === 'archived' && <button type="button" className="btn btn--line btn--xs" onClick={() => setStage(m.id, 'staging')}>Restore to staging</button>}
                      {stage !== 'archived' && <button type="button" className="btn btn--danger btn--xs" onClick={() => setStage(m.id, 'archived')}>Archive</button>}
                    </div>
                  </div>
                ))}
              </div>
            )}
          </div>
        )
      })}
    </>
  )
}
