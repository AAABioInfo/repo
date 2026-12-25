import { useState } from 'react'
import { brand } from '../data/site.js'

// onSubmit: wire this to your form backend (API route, Formspree, SES, etc.). It receives { name, email, message }.
export default function Contact({ onSubmit }) {
  const [sent, setSent] = useState(false)

  function handleSubmit(e) {
    e.preventDefault()
    const data = Object.fromEntries(new FormData(e.currentTarget))
    if (onSubmit) onSubmit(data)
    setSent(true)
  }

  return (
    <section id="contact" className="band band--ink contact">
      <div className="col split contact__inner">
        <div className="split__lead">
          <p className="eyebrow eyebrow--coral">Start here</p>
          <h2 className="h-contact">Tell us what you're trying to decide.</h2>
          <p className="body-dim-ink" style={{ fontSize: 17, maxWidth: 460 }}>
            A 30-minute call. You bring the question, we bring a first read on what your data can already answer.
          </p>
          <div className="contact__lines">
            <a href={`mailto:${brand.email}`}>{brand.email}</a>
            <a href={brand.phoneHref}>{brand.phone}</a>
          </div>
        </div>

        <form className="form" onSubmit={handleSubmit}>
          {sent ? (
            <div className="form__done" role="status">
              <h3>Thanks. We'll reply within one business day.</h3>
              <p className="body-dim-ink">Your message is on its way to {brand.email}.</p>
            </div>
          ) : (
            <>
              <div className="form__row">
                <div className="field">
                  <label htmlFor="c-name">Name</label>
                  <input id="c-name" name="name" type="text" autoComplete="name" required />
                </div>
                <div className="field">
                  <label htmlFor="c-email">Work email</label>
                  <input id="c-email" name="email" type="email" autoComplete="email" required />
                </div>
              </div>
              <div className="field">
                <label htmlFor="c-msg">What are you trying to decide?</label>
                <textarea id="c-msg" name="message" rows="4" />
              </div>
              <button type="submit" className="btn btn--coral" style={{ alignSelf: 'flex-start' }}>Request a call</button>
            </>
          )}
        </form>
      </div>
    </section>
  )
}
