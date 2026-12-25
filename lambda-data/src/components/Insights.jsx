import { ArrowRight } from './Icons.jsx'
import { articles } from '../data/site.js'

export default function Insights() {
  return (
    <section id="insights" className="col section">
      <div className="insights__head">
        <div>
          <p className="eyebrow eyebrow--blue">Insights</p>
          <h2 className="h-section" style={{ fontSize: 'clamp(32px, 3.6vw, 44px)' }}>From the knowledge center</h2>
        </div>
        <a href="#insights" className="link-arrow">All articles <ArrowRight size={16} /></a>
      </div>
      <div className="grid-2">
        {articles.map((a) => (
          <a key={a.id} href={a.href} className="card card--link">
            <span className="card__index">{a.category} · {a.date}</span>
            <h3 className="h-card" style={{ fontSize: 24 }}>{a.title}</h3>
            <p className="body-dim">{a.summary}</p>
          </a>
        ))}
      </div>
    </section>
  )
}
