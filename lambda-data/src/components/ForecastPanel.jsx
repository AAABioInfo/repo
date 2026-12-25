// Decorative hero panel: a demand history with a forecast band. Swap for a live chart when the frame has one.
export default function ForecastPanel() {
  return (
    <div className="panel">
      <div className="panel__head">
        <span className="mono-label">Demand forecast · next 12 weeks</span>
        <span className="panel__tag">model v3</span>
      </div>
      <svg viewBox="0 0 400 190" width="100%" height="190" role="img" aria-label="Illustrative chart: historical demand with a forecast band rising to the right">
        <g stroke="var(--ink-line)" strokeWidth="1">
          <line x1="0" y1="40" x2="400" y2="40" /><line x1="0" y1="90" x2="400" y2="90" /><line x1="0" y1="140" x2="400" y2="140" />
        </g>
        <path d="M250 150 L270 118 L300 96 L330 80 L360 58 L400 40 L400 112 L360 118 L330 128 L300 136 L270 146 L250 150 Z" fill="var(--blue)" opacity="0.18" />
        <polyline points="0,150 30,138 60,144 90,120 120,128 150,104 180,112 210,92 250,104" fill="none" stroke="var(--blue-soft)" strokeWidth="3" strokeLinecap="round" strokeLinejoin="round" />
        <polyline points="250,104 270,96 300,82 330,70 360,58 400,46" fill="none" stroke="var(--coral)" strokeWidth="3" strokeDasharray="7 7" strokeLinecap="round" />
        <line x1="250" y1="20" x2="250" y2="170" stroke="var(--ink-line-2)" strokeDasharray="3 5" />
        <circle cx="250" cy="104" r="7" fill="var(--ink)" stroke="var(--coral)" strokeWidth="3" />
        <text x="258" y="28" fill="var(--muted-on-ink)" fontFamily="var(--font-mono)" fontSize="11">today</text>
      </svg>
      <div className="panel__stats">
        <div className="stat"><span className="mono-label">Sources</span><span className="stat__value">CRM + ERP</span></div>
        <div className="stat"><span className="mono-label">Refresh</span><span className="stat__value">Nightly</span></div>
        <div className="stat"><span className="mono-label">Runs on</span><span className="stat__value">Your cloud</span></div>
      </div>
    </div>
  )
}
