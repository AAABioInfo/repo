// Chart palette for the app's light surfaces (#F5F4EF paper, #FFFFFF cards).
// Validated with the dataviz palette checker: all hard checks pass; coral sits
// below 3:1 on paper, so every chart that uses it also carries direct labels
// or a table view (the "relief rule").
export const series = ['#2F5BFF', '#FF6A3D', '#0E9F8A', '#8B5CF6']

export const status = {
  good: '#1B8A3A',
  warning: '#B7791F',
  serious: '#D1562E',
  critical: '#B42318',
}

export const chart = {
  text: '#1A1D2B',
  textSecondary: '#5B6078',
  grid: '#E3E1D8',
  axis: '#C9C7BE',
  surface: '#FFFFFF',
  band: 'rgba(47, 91, 255, 0.14)',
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
    background: '#0B0F1F',
    border: '1px solid #262D4A',
    borderRadius: 12,
    color: '#F5F4EF',
    fontFamily: chart.font,
    fontSize: 13,
  },
  labelStyle: { color: '#A7ADC6', fontFamily: chart.mono, fontSize: 11, letterSpacing: '0.08em' },
  itemStyle: { color: '#F5F4EF' },
  cursor: { stroke: '#A7ADC6', strokeDasharray: '3 4' },
}

export const fmt = {
  int: (n) => Number(n).toLocaleString('en-US', { maximumFractionDigits: 0 }),
  num: (n, d = 1) => Number(n).toLocaleString('en-US', { maximumFractionDigits: d }),
  pct: (n, d = 1) => `${(Number(n) * 100).toFixed(d)}%`,
  usd: (n) => Number(n).toLocaleString('en-US', { style: 'currency', currency: 'USD', maximumFractionDigits: 0 }),
  date: (iso) => new Date(iso).toLocaleDateString('en-US', { month: 'short', day: 'numeric' }),
  month: (iso) => new Date(iso).toLocaleDateString('en-US', { month: 'short', year: '2-digit' }),
}
