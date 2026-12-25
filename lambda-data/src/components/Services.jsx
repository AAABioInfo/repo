import { ServiceIcon } from './Icons.jsx'
import { services } from '../data/site.js'

export default function Services() {
  return (
    <section id="services" className="col section">
      <div className="services__head">
        <div className="services__intro">
          <p className="eyebrow eyebrow--blue">What we do</p>
          <h2 className="h-section">Four ways in. One outcome: decisions you can defend.</h2>
        </div>
        <p className="services__aside body-dim">
          Start wherever the pain is. Most clients begin with exploration and grow into models and a long-term strategy partner.
        </p>
      </div>
      <div className="grid-2">
        {services.map((s, i) => (
          <article key={s.id} className={`card${s.dark ? ' card--ink' : ''}`}>
            <div className="card__top">
              <span className="card__index">{String(i + 1).padStart(2, '0')}</span>
              <ServiceIcon name={s.icon} />
            </div>
            <h3 className="h-card">{s.title}</h3>
            <p className="body-dim">{s.body}</p>
          </article>
        ))}
      </div>
    </section>
  )
}
