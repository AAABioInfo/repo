import Logo from './Logo.jsx'
import { brand, navLinks } from '../data/site.js'

export default function Footer() {
  return (
    <footer className="band band--ink footer">
      <div className="col footer__inner">
        <a href="#top" className="brand brand--sm"><Logo size={22} />{brand.name}</a>
        <div className="footer__links">
          {navLinks.map((l) => <a key={l.href} href={l.href}>{l.label}</a>)}
          <a href="#contact">Contact</a>
        </div>
        <span>© {brand.year} {brand.name}. {brand.location}.</span>
      </div>
    </footer>
  )
}
