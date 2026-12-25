import { approach } from '../data/site.js'

export default function Approach() {
  return (
    <section id="approach" className="band band--ink section">
      <div className="col split">
        <div className="split__lead">
          <p className="eyebrow eyebrow--coral">Why Lambda-Data</p>
          <h2 className="h-section">Senior people. Your cloud. No black boxes.</h2>
          <p className="body-dim-ink" style={{ fontSize: 17, maxWidth: 480 }}>
            We work as a partner inside your team, not a vendor outside it. Everything we build runs in accounts you
            control, with documentation your own staff can pick up.
          </p>
        </div>
        <ol className="split__body approach__list">
          {approach.map((a, i) => (
            <li key={a.title} className="approach__item">
              <span className="approach__num">{String(i + 1).padStart(2, '0')}</span>
              <div className="approach__text">
                <h3>{a.title}</h3>
                <p className="body-dim-ink">{a.body}</p>
              </div>
            </li>
          ))}
        </ol>
      </div>
    </section>
  )
}
