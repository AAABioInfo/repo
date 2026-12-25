import { useState } from 'react'

// Wraps a chart with a Chart / Table toggle. `columns` is [{ key, label, render?, num? }], `rows` the data.
export default function ChartOrTable({ title, sub, columns, rows, children, legend }) {
  const [view, setView] = useState('chart')
  return (
    <div className="sheet">
      <div className="sheet__head">
        <div>
          <div className="sheet__title">{title}</div>
          {sub && <div className="sheet__sub">{sub}</div>}
        </div>
        <div className="row">
          {legend}
          <button type="button" className="btn btn--line btn--sm" onClick={() => setView(view === 'chart' ? 'table' : 'chart')} aria-pressed={view === 'table'}>
            {view === 'chart' ? 'Table' : 'Chart'}
          </button>
        </div>
      </div>
      {view === 'chart' ? children : (
        <div className="table-wrap">
          <table className="table">
            <thead>
              <tr>{columns.map((c) => <th key={c.key} className={c.num ? 'num' : undefined}>{c.label}</th>)}</tr>
            </thead>
            <tbody>
              {rows.map((r, i) => (
                <tr key={r.id ?? i}>
                  {columns.map((c) => <td key={c.key} className={c.num ? 'num' : undefined}>{c.render ? c.render(r[c.key], r) : r[c.key]}</td>)}
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}
    </div>
  )
}
