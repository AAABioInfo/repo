import { ArrowRight } from './Icons.jsx'
import ForecastPanel from './ForecastPanel.jsx'
import { brand } from '../data/site.js'

export default function Hero() {
  return (
    <div className="col hero" id="top">
      <div className="hero__copy">
        <p className="eyebrow eyebrow--rule eyebrow--gold">{brand.tagline}</p>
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
          <a href="#contact" className="btn btn--gold">Let's get started <ArrowRight /></a>
          <a href="#services" className="btn btn--ghost">See what we do</a>
        </div>
      </div>

      <div className="hero__panel">
        <ForecastPanel />
        <p className="hero__caption">Illustrative dashboard. Every engagement ships a live one.</p>
      </div>

      <svg className="hero__honeycomb" aria-hidden="true">
        <defs>
          <pattern id="hex" width="56" height="97" patternUnits="userSpaceOnUse" patternTransform="scale(1.1)">
            <path d="M28 0 L56 16 L56 48 L28 64 L0 48 L0 16 Z M28 64 L56 80 L56 112 M28 64 L0 80 L0 112" fill="none" stroke="var(--sea-soft)" strokeWidth="1" />
          </pattern>
        </defs>
        <rect width="100%" height="100%" fill="url(#hex)" />
      </svg>
      <svg className="hero__lambda" aria-hidden="true" viewBox="200 180 640 640">
        <path d="M367 248 H415 C462 248 488 276 510 330 L676 712 C694 752 716 760 762 760" fill="none" stroke="var(--paper)" strokeWidth="60" strokeLinejoin="round" />
        <path d="M349 764 L393 764 L560 442 L514 428 Z" fill="var(--paper)" />
      </svg>
    </div>
  )
}
