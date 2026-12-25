// Chart palette for the app's light surfaces (#F0F7F3 paper, #FFFFFF cards).
// Validated with the dataviz palette checker: all hard checks pass; gold sits
// below 3:1 on paper, so every chart that uses it also carries direct labels
// or a table view (the "relief rule").
export const series = ['#1F9E85', '#C9951C', '#2F5BFF', '#D4588A']

export const status = {
  good: '#1B8A3A',
  warning: '#B7791F',
  serious: '#D1562E',
  critical: '#B42318',
}

export const chart = {
  text: '#0F2322',
  textSecondary: '#4C6763',
  grid: '#D5E6DF',
  axis: '#BFD3CC',
  surface: '#FFFFFF',
  band: 'rgba(31, 158, 133, 0.16)',
  font: "'Manrope', system-ui, sans-serif",
  mono: "'JetBrains Mono', ui-monospace, monospace",
}

export const axisProps = {
  tick: { fill: chart.textSecondary, fontSize: 12, fontFamily: chart.font },
  axisLine: { stroke: chart.axis },
  tickLine: false,
}

export const gridProps = { stroke: chart.grid, strokeDasharray: '2 4', vertical: false }

export const tooltipStyle = {
  contentStyle: {
    background: '#0B2A2B',
    border: '1px solid #1F5250',
    borderRadius: 12,
    color: '#F0F7F3',
    fontFamily: chart.font,
    fontSize: 13,
  },
  labelStyle: { color: '#A6C8C0', fontFamily: chart.mono, fontSize: 11, letterSpacing: '0.08em' },
  itemStyle: { color: '#F0F7F3' },
  cursor: { stroke: '#A6C8C0', strokeDasharray: '3 4' },
}

export const fmt = {
  int: (n) => Number(n).toLocaleString('en-US', { maximumFractionDigits: 0 }),
  num: (n, d = 1) => Number(n).toLocaleString('en-US', { maximumFractionDigits: d }),
  pct: (n, d = 1) => `${(Number(n) * 100).toFixed(d)}%`,
  usd: (n) => Number(n).toLocaleString('en-US', { style: 'currency', currency: 'USD', maximumFractionDigits: 0 }),
  date: (iso) => new Date(iso).toLocaleDateString('en-US', { month: 'short', day: 'numeric' }),
  month: (iso) => new Date(iso).toLocaleDateString('en-US', { month: 'short', year: '2-digit' }),
}
