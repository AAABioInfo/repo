import { ArrowRight } from './Icons.jsx'
import ForecastPanel from './ForecastPanel.jsx'
import { brand } from '../data/site.js'

export default function Hero() {
  return (
    <div className="col hero" id="top">
      <div className="hero__copy">
        <p className="eyebrow eyebrow--rule eyebrow--coral">{brand.tagline}</p>
        <h1 className="h-display">
          Your data has a signal.<br />
          <span className="gradient-text">We find it.</span>
        </h1>
        <p className="lede lede--dim">
          Lambda-Data standardizes your data, pulls out the insights that matter, and models where your
          business is heading next. Cloud pipelines, predictive models and plain-language strategy, built
          around how you actually operate.
        </p>
        <div className="hero__actions">
          <a href="#contact" className="btn btn--coral">Let's get started <ArrowRight /></a>
          <a href="#services" className="btn btn--ghost">See what we do</a>
        </div>
      </div>

      <div className="hero__panel">
        <ForecastPanel />
        <p className="hero__caption">Illustrative dashboard. Every engagement ships a live one.</p>
      </div>

      <svg className="hero__lambda" aria-hidden="true" viewBox="0 0 200 260">
        <path d="M30 20 L150 240 M98 150 L30 240" stroke="var(--paper)" strokeWidth="30" strokeLinecap="round" fill="none" />
      </svg>
    </div>
  )
}
