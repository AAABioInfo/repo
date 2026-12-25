import { pipeline } from '../data/site.js'

export default function Ticker() {
  const loop = [...pipeline, ...pipeline]
  return (
    <section className="band band--coral ticker" aria-label="How the work flows">
      <div className="ticker__track">
        {loop.map((step, i) => (
          <span key={i} aria-hidden={i >= pipeline.length ? 'true' : undefined}>
            <span>{step}</span><span aria-hidden="true">→</span>
          </span>
        ))}
      </div>
    </section>
  )
}
