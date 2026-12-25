export function ArrowRight({ size = 18 }) {
  return (
    <svg width={size} height={size} viewBox="0 0 24 24" aria-hidden="true">
      <path d="M5 12h14M13 6l6 6-6 6" stroke="currentColor" strokeWidth="2.4" fill="none" strokeLinecap="round" strokeLinejoin="round" />
    </svg>
  )
}

const glyphs = {
  trend: { tint: 'var(--blue-tint)', stroke: 'var(--blue)', d: 'M13 29 L20 20 L25 25 L31 15' },
  cloud: { tint: 'var(--blue-tint)', stroke: 'var(--blue)', d: 'M14 27a6 6 0 0 1 1-12 8 8 0 0 1 15 2 5 5 0 0 1 0 10z' },
  forecast: { tint: 'var(--coral-tint)', stroke: 'var(--coral-deep)', d: 'M13 30 L19 22 L24 26 L31 14 M26 14h5v5' },
  spark: { tint: '#1e2748', stroke: 'var(--coral)', d: 'M22 12v20M12 22h20M15 15l14 14M29 15L15 29' },
}

export function ServiceIcon({ name }) {
  const g = glyphs[name] ?? glyphs.trend
  return (
    <svg width="44" height="44" viewBox="0 0 44 44" aria-hidden="true">
      <circle cx="22" cy="22" r="21" fill={g.tint} />
      <path d={g.d} stroke={g.stroke} strokeWidth="2.6" fill="none" strokeLinecap="round" strokeLinejoin="round" />
    </svg>
  )
}
