import { Link } from 'react-router-dom'
import { ArrowRight } from './Icons.jsx'

const products = [
  {
    to: '/demo',
    eyebrow: 'Try it now',
    title: 'Forecast any series in your browser',
    body: 'Drop in a CSV of monthly or weekly numbers. Get a seasonal forecast with a confidence band in seconds, no sign-up, nothing leaves your machine.',
    cta: 'Open the forecast demo',
  },
  {
    to: '/portal',
    eyebrow: 'For clients',
    title: 'One portal for every engagement',
    body: 'Dashboards that refresh nightly, every model run with its accuracy, data-quality alerts before they become board questions, and reports to download.',
    cta: 'See the client portal',
  },
  {
    to: '/labs/motifs',
    eyebrow: 'Lambda Labs',
    title: 'Sequence motif analysis',
    body: 'From our bioinformatics practice: paste or upload FASTA, pick motifs, and count occurrences per record with positions, instantly.',
    cta: 'Open the motif lab',
  },
]

export default function Products() {
  return (
    <section id="products" className="band band--paper" style={{ borderTop: '1px solid var(--paper-line)' }}>
      <div className="col section" style={{ paddingTop: 96 }}>
        <div className="services__head">
          <div className="services__intro">
            <p className="eyebrow eyebrow--coral">Software, not just slides</p>
            <h2 className="h-section">Tools you can use today.</h2>
          </div>
          <p className="services__aside body-dim">Everything we build for clients runs as software. These three are open for anyone to try.</p>
        </div>
        <div className="grid-3">
          {products.map((p) => (
            <Link key={p.to} to={p.to} className="card" style={{ gap: 14 }}>
              <span className="card__index">{p.eyebrow}</span>
              <h3 className="h-card" style={{ fontSize: 24 }}>{p.title}</h3>
              <p className="body-dim">{p.body}</p>
              <span className="link-arrow" style={{ marginTop: 'auto' }}>{p.cta} <ArrowRight size={16} /></span>
            </Link>
          ))}
        </div>
      </div>
    </section>
  )
}
