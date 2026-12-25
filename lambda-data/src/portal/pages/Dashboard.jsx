import { Link } from 'react-router-dom'
import { ResponsiveContainer, ComposedChart, Bar, LineChart, Line, Area, XAxis, YAxis, CartesianGrid, Tooltip } from 'recharts'
import { series, chart, axisProps, gridProps, tooltipStyle, fmt } from '../../lib/chartTheme.js'
import { org, monthly, channels, weekly, kpis, alerts, runs } from '../data/mock.js'
import { useAuth } from '../auth.jsx'
import StatTile from '../components/StatTile.jsx'
import Chip from '../components/Chip.jsx'
import ChartOrTable from '../components/ChartOrTable.jsx'
import Legend from '../components/Legend.jsx'

const revenueColumns = [
  { key: 'month', label: 'Month', render: (v) => fmt.month(v) },
  ...channels.map((c) => ({ key: c.key, label: c.label, num: true, render: (v) => fmt.usd(v) })),
  { key: 'revenue', label: 'Total', num: true, render: (v) => fmt.usd(v) },
]

const weeklyColumns = [
  { key: 'week', label: 'Week of', render: (v) => fmt.date(v) },
  { key: 'actual', label: 'Actual units', num: true, render: (v) => fmt.int(v) },
  { key: 'forecast', label: 'Forecast', num: true, render: (v) => fmt.int(v) },
  { key: 'lower', label: 'Low', num: true, render: (v) => fmt.int(v) },
  { key: 'upper', label: 'High', num: true, render: (v) => fmt.int(v) },
  { key: 'ape', label: 'Abs. error', num: true, render: (v) => fmt.pct(v) },
]

export default function Dashboard() {
  const { user } = useAuth()
  const openAlerts = alerts.filter((a) => a.status !== 'resolved')
  const latestRuns = [...runs].sort((a, b) => b.trainedAt.localeCompare(a.trainedAt)).slice(0, 5)
  const orgName = user?.role === 'admin' ? org.name : (user?.org ?? org.name)

  return (
    <>
      <div className="portal__head">
        <div>
          <h1>Dashboard</h1>
          <p>{orgName} · data refreshed nightly, last run {new Date(org.lastRefresh).toLocaleString('en-US', { dateStyle: 'medium', timeStyle: 'short' })}</p>
        </div>
        <Link to="/portal/reports" className="btn btn--ink btn--sm">Reports</Link>
      </div>

      <div className="grid-4">
        {kpis.map((k) => <StatTile key={k.label} {...k} />)}
      </div>

      <div className="grid-main-side">
        <ChartOrTable
          title="Monthly revenue by channel"
          sub="Last 18 months, USD"
          columns={revenueColumns}
          rows={monthly.map((m) => ({ ...m, id: m.month }))}
          legend={<Legend items={channels.map((c, i) => ({ label: c.label, color: series[i] }))} />}
        >
          <ResponsiveContainer width="100%" height={320}>
            <ComposedChart data={monthly} margin={{ top: 8, right: 8, left: 0, bottom: 0 }} barCategoryGap="30%">
              <CartesianGrid {...gridProps} />
              <XAxis dataKey="month" tickFormatter={fmt.month} interval={2} {...axisProps} />
              <YAxis tickFormatter={(v) => `$${Math.round(v / 1000)}k`} width={56} {...axisProps} />
              <Tooltip {...tooltipStyle} formatter={(v, name) => [fmt.usd(v), name]} labelFormatter={(l) => fmt.month(l)} />
              {channels.map((c, i) => (
                <Bar key={c.key} dataKey={c.key} name={c.label} stackId="rev" fill={series[i]} stroke={chart.surface} strokeWidth={2} radius={i === channels.length - 1 ? [4, 4, 0, 0] : 0} isAnimationActive={false} />
              ))}
            </ComposedChart>
          </ResponsiveContainer>
        </ChartOrTable>

        <div className="sheet">
          <div className="sheet__head">
            <div>
              <div className="sheet__title">Open data-quality alerts</div>
              <div className="sheet__sub">{openAlerts.length} needing attention</div>
            </div>
            <Link to="/portal/alerts" className="link-arrow" style={{ fontSize: 14 }}>All alerts →</Link>
          </div>
          <ul style={{ listStyle: 'none', margin: 0, padding: 0, display: 'flex', flexDirection: 'column', gap: 12 }}>
            {openAlerts.map((a) => (
              <li key={a.id} style={{ display: 'flex', flexDirection: 'column', gap: 4, paddingBottom: 12, borderBottom: '1px solid var(--paper-line)' }}>
                <div className="row spread">
                  <Chip kind={a.severity} />
                  <span className="mono muted">{a.table}</span>
                </div>
                <span style={{ fontSize: 14 }}>{a.rule}</span>
                <span className="note">{fmt.int(a.rows)} rows · {fmt.date(a.detectedAt)}</span>
              </li>
            ))}
            {openAlerts.length === 0 && <li className="empty">No open alerts.</li>}
          </ul>
        </div>
      </div>

      <div className="grid-main-side">
        <ChartOrTable
          title="Weekly demand, actual vs forecast"
          sub="Last 12 weeks, units. Shaded band is the 80% forecast interval."
          columns={weeklyColumns}
          rows={weekly.map((w) => ({ ...w, id: w.week }))}
          legend={<Legend items={[{ label: 'Actual', color: series[0] }, { label: 'Forecast', color: series[1], dashed: true }]} />}
        >
          <ResponsiveContainer width="100%" height={300}>
            <ComposedChart data={weekly} margin={{ top: 8, right: 8, left: 0, bottom: 0 }}>
              <CartesianGrid {...gridProps} />
              <XAxis dataKey="week" tickFormatter={fmt.date} {...axisProps} />
              <YAxis tickFormatter={(v) => `${Math.round(v / 1000)}k`} width={44} domain={['dataMin - 2000', 'dataMax + 2000']} {...axisProps} />
              <Tooltip {...tooltipStyle} formatter={(v, name) => (Array.isArray(v) ? [`${fmt.int(v[0])} to ${fmt.int(v[1])}`, name] : [fmt.int(v), name])} labelFormatter={(l) => `Week of ${fmt.date(l)}`} />
              <Area dataKey="band" name="80% interval" fill={chart.band} stroke="none" isAnimationActive={false} />
              <Line dataKey="forecast" name="Forecast" stroke={series[1]} strokeWidth={2} strokeDasharray="6 5" dot={false} isAnimationActive={false} />
              <Line dataKey="actual" name="Actual" stroke={series[0]} strokeWidth={2} dot={{ r: 3, fill: chart.surface, strokeWidth: 2 }} activeDot={{ r: 5 }} isAnimationActive={false} />
            </ComposedChart>
          </ResponsiveContainer>
        </ChartOrTable>

        <div className="sheet">
          <div className="sheet__head">
            <div>
              <div className="sheet__title">Latest model runs</div>
              <div className="sheet__sub">Most recent five</div>
            </div>
            <Link to="/portal/runs" className="link-arrow" style={{ fontSize: 14 }}>All runs →</Link>
          </div>
          <div className="table-wrap">
            <table className="table">
              <thead>
                <tr><th>Model</th><th className="num">Holdout</th></tr>
              </thead>
              <tbody>
                {latestRuns.map((r) => (
                  <tr key={r.id}>
                    <td><div style={{ display: 'flex', flexDirection: 'column', gap: 4 }}><span>{r.model} <span className="mono muted">{r.version}</span></span><span className="row" style={{ gap: 8 }}><Chip kind={r.status} /><span className="note">{fmt.date(r.trainedAt)}</span></span></div></td>
                    <td className="num" style={{ whiteSpace: 'nowrap' }}>{r.metric == null ? '—' : `${r.metricName} ${r.metricName === 'MAPE' ? fmt.pct(r.metric) : fmt.num(r.metric, 3)}`}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      </div>
    </>
  )
}
