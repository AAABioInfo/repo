import { fmt } from '../../lib/chartTheme.js'

function format(value, kind) {
  if (kind === 'usd') return Math.abs(value) >= 1e6 ? `$${(value / 1e6).toFixed(2)}M` : fmt.usd(value)
  if (kind === 'pct') return fmt.pct(value)
  return fmt.int(value)
}

export default function StatTile({ label, value, kind = 'int', delta, kindDelta = 'pct', vs, lowerIsBetter = false }) {
  const hasDelta = typeof delta === 'number'
  const up = delta > 0
  const good = lowerIsBetter ? !up : up
  const deltaText = kindDelta === 'abs' ? `${up ? '+' : ''}${fmt.int(delta)}` : `${up ? '+' : ''}${(delta * 100).toFixed(1)}%`
  return (
    <div className="tile">
      <span className="tile__label">{label}</span>
      <span className="tile__value">{format(value, kind)}</span>
      {hasDelta && (
        <span className={`tile__delta ${good ? 'tile__delta--up' : 'tile__delta--down'}`}>
          <span aria-hidden="true">{up ? '▲' : '▼'}</span>
          <span>{deltaText} {vs}</span>
        </span>
      )}
    </div>
  )
}
